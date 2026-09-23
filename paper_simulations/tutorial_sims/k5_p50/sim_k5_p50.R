library(factorverse)
library(coda)

# -- Resolve this script's own directory, so it runs from any machine / wd --
script_dir <- local({
   args <- commandArgs(trailingOnly = FALSE)
   f <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
   for (i in seq_len(sys.nframe())) if (!is.null(o <- sys.frame(i)$ofile)) f <- o
   if (length(f) && nzchar(f[1])) dirname(normalizePath(f[1])) else getwd()
})

out_dir   <- file.path(script_dir, "fits")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

N         <- 200
B         <- 200
base_seed <- 42
K         <- 5
P         <- 50

# ── Sparse block-loading structure for (K=5, P=50) ───────────────────────────
# Each factor loads on a disjoint block of 10 variables:
#   factor 1 -> vars 1-10, ..., factor 5 -> vars 41-50. 80% sparse per column.

make_block_lambda <- function(P, K, val) {
   Lambda <- matrix(0, nrow = P, ncol = K)
   block <- P / K                       # 10 variables per factor
   for (h in seq_len(K)) {
      rows <- ((h - 1) * block + 1):(h * block)
      Lambda[rows, h] <- val
   }
   Lambda
}

sigma_unequal <- rep(c(0.1, 0.1, 0.1, 0.5, 0.5), length.out = P)
sigma_equal   <- rep(1, P)

# Set 1: lambda=1, Sigma=I    Set 2: lambda=1, Sigma uneq
# Set 3: lambda=5, Sigma=I    Set 4: lambda=5, Sigma uneq
param_sets <- list(
   list(Lambda = make_block_lambda(P, K, 1), Sigma = diag(sigma_equal)),
   list(Lambda = make_block_lambda(P, K, 1), Sigma = diag(sigma_unequal)),
   list(Lambda = make_block_lambda(P, K, 5), Sigma = diag(sigma_equal)),
   list(Lambda = make_block_lambda(P, K, 5), Sigma = diag(sigma_unequal))
)

param_sets <- lapply(param_sets, function(p) {
   p$Omega <- tcrossprod(p$Lambda) + p$Sigma
   p
})

# ── SNR check (run before the full simulation) ───────────────────────────────

cat("\n── Signal-to-noise ratios (K=5, P=50, sparse blocks) ──\n")
for (p_idx in seq_along(param_sets)) {
   p      <- param_sets[[p_idx]]
   signal <- diag(tcrossprod(p$Lambda))
   noise  <- diag(p$Sigma)
   snr    <- signal / noise
   cat(sprintf("\nParameter set %d (lambda=%g per block):\n", p_idx, max(abs(p$Lambda))))
   cat(sprintf("  loaded vars: %d of %d (%.0f%% sparse)\n",
               sum(signal > 0), P, 100 * mean(signal == 0)))
   loaded_snr <- snr[signal > 0]
   cat(sprintf("  SNR (loaded vars): [%.2f, %.2f], mean %.2f\n",
               min(loaded_snr), max(loaded_snr), mean(loaded_snr)))
}
cat("\n")

# ── Core functions ────────────────────────────────────────────────────────────

generate_data <- function(params, N, seed = NULL) {
   if (!is.null(seed)) set.seed(seed)
   L <- chol(params$Omega)
   Z <- matrix(rnorm(N * nrow(params$Lambda)), nrow = N)
   Z %*% L
}

# Returns point estimates plus per-entry Omega credible intervals (for coverage),
# plus sampler wall-clock time and (optionally) ESS of the Omega entries.
# Lambda draws: fit$posterior$Lambda  (P x K x ndraws)
# Sigma draws : fit$posterior$Sigma   (P x ndraws)
fit_fn <- function(dat, method, k0 = 5, probs = c(0.025, 0.975),
                   compute_ess = FALSE) {
   # Time only the sampler call (wall-clock seconds)
   t <- system.time({
      fit <- run_rcpp_model(
         method          = method,
         dat             = dat,
         k0              = k0,
         chains          = 1,
         nrun            = 16000,
         burn            = 8000,
         verbose         = FALSE,
         save_rds        = FALSE,
         keep_fit        = FALSE,
         keep_posterior  = TRUE,
         keep_Lambda_hat = TRUE
      )
   })
   time_sec <- unname(t["elapsed"])
   
   Pp <- ncol(dat)
   Lambda_draws <- fit$posterior$Lambda    # P x K x ndraws
   Sigma_draws  <- fit$posterior$Sigma     # P x ndraws
   ndraws <- dim(Lambda_draws)[3]
   
   # Reconstruct Omega at every posterior draw
   Omega_draws <- array(0, dim = c(Pp, Pp, ndraws))
   for (d in seq_len(ndraws)) {
      Ld <- matrix(Lambda_draws[, , d], nrow = Pp)   # P x K
      Omega_draws[, , d] <- tcrossprod(Ld) + diag(Sigma_draws[, d])
   }
   
   Omega_hat  <- apply(Omega_draws, c(1, 2), mean)
   Lambda_hat <- fit$Lambda_hat
   Sigma_hat  <- rowMeans(Sigma_draws)
   Omega_lo   <- apply(Omega_draws, c(1, 2), quantile, probs = probs[1])
   Omega_hi   <- apply(Omega_draws, c(1, 2), quantile, probs = probs[2])
   
   # ESS: effectiveSize on each unique Omega entry's chain, averaged over entries
   ess_mean <- NA_real_
   if (compute_ess) {
      ut_idx <- which(upper.tri(matrix(0, Pp, Pp), diag = TRUE), arr.ind = TRUE)
      ess_vals <- numeric(nrow(ut_idx))
      for (e in seq_len(nrow(ut_idx))) {
         chain <- Omega_draws[ut_idx[e, 1], ut_idx[e, 2], ]
         ess_vals[e] <- tryCatch(as.numeric(coda::effectiveSize(chain)),
                                 error = function(err) NA_real_)
      }
      ess_mean <- mean(ess_vals, na.rm = TRUE)
   }
   ess_per_sec <- if (compute_ess) ess_mean / time_sec else NA_real_
   
   list(Lambda_hat = Lambda_hat, Sigma_hat = Sigma_hat, Omega_hat = Omega_hat,
        Omega_lo = Omega_lo, Omega_hi = Omega_hi,
        time_sec = time_sec, ess_mean = ess_mean, ess_per_sec = ess_per_sec)
}

run_simulation <- function(param_sets, N, B = 200, method, base_seed = 42, k0 = 5,
                           ess_reps = 20) {
   results <- vector("list", length(param_sets) * B)
   idx <- 1L
   
   for (p_idx in seq_along(param_sets)) {
      params     <- param_sets[[p_idx]]
      Omega_true <- params$Omega
      Pp <- nrow(Omega_true)
      ut      <- upper.tri(Omega_true, diag = TRUE)    # unique entries (symmetric)
      offdiag <- upper.tri(Omega_true, diag = FALSE)
      dg      <- diag(TRUE, Pp)
      # Resume: reuse a finished param set (each rep reseeds, so results are identical)
      ckpt <- file.path(out_dir, "checkpoints",
                        sprintf("sim_%s_%d_%d_set%d.rds", method, K, P, p_idx))
      if (file.exists(ckpt)) {
         results[idx:(idx + B - 1L)] <- readRDS(ckpt)
         idx <- idx + B
         cat(sprintf("  Param set %d/%d: loaded from checkpoint\n", p_idx, length(param_sets)))
         next
      }
      
      cat(sprintf("  Param set %d/%d ...\n", p_idx, length(param_sets)))
      
      for (b in seq_len(B)) {
         dat    <- generate_data(params, N, seed = base_seed + p_idx * B + b)
         result <- fit_fn(dat, method = method, k0 = k0,
                          compute_ess = (b <= ess_reps))
         
         diff_Omega  <- result$Omega_hat - Omega_true
         diff_LLt    <- tcrossprod(result$Lambda_hat) - tcrossprod(params$Lambda)
         diff_sigma2 <- result$Sigma_hat - diag(params$Sigma)
         
         # RV on loading outer products (rotation-invariant)
         LLt_hat  <- tcrossprod(result$Lambda_hat)
         LLt_true <- tcrossprod(params$Lambda)
         denom    <- sqrt(sum(LLt_hat^2) * sum(LLt_true^2))
         rv_LLt   <- if (denom > 0) sum(LLt_hat * LLt_true) / denom else 0
         
         # Coverage: does each entry's 95% CI contain the true Omega entry?
         covered <- (result$Omega_lo <= Omega_true) & (Omega_true <= result$Omega_hi)
         width   <- result$Omega_hi - result$Omega_lo
         
         results[[idx]] <- data.frame(
            param_set     = p_idx, b = b,
            mse_Omega     = mean(diff_Omega^2),
            aabias_Omega  = mean(abs(diff_Omega)),
            mabias_Omega  = max(abs(diff_Omega)),
            mse_LLt       = mean(diff_LLt^2),       # on Lambda Lambda' (identifiable)
            aabias_LLt    = mean(abs(diff_LLt)),
            mabias_LLt    = max(abs(diff_LLt)),
            mse_sigma2    = mean(diff_sigma2^2),
            aabias_sigma2 = mean(abs(diff_sigma2)),
            mabias_sigma2 = max(abs(diff_sigma2)),
            rv_LLt        = rv_LLt,
            cover_Omega         = mean(covered[ut]),       # ~0.95 if calibrated
            cover_Omega_diag    = mean(covered[dg]),       # variances
            cover_Omega_offdiag = if (any(offdiag)) mean(covered[offdiag]) else NA,  # covariances
            ci_width_Omega      = mean(width[ut]),         # mean 95% CI width
            time_sec      = result$time_sec,
            ess_mean      = result$ess_mean,
            ess_per_sec   = result$ess_per_sec
         )
         idx <- idx + 1L
      }
      dir.create(dirname(ckpt), recursive = TRUE, showWarnings = FALSE)
      saveRDS(results[(idx - B):(idx - 1L)], ckpt)
   }
   
   do.call(rbind, results)
}

# ── Full run ─────────────────────────────────────────────────────────────────
# "mgps", "ssl", "dl", "hs", "bass", "mnl"
methods <- c("mgps", "ssl", "dl", "hs", "bass", "mnl")

# Optional: restrict to a subset of methods, e.g. Rscript sim_*.R bass mnl
cli_methods <- commandArgs(trailingOnly = TRUE)
if (length(cli_methods)) methods <- cli_methods

for (method in methods) {
   cat(sprintf("\n── %s | K=%d, P=%d (sparse blocks) ──\n", toupper(method), K, P))
   
   results <- run_simulation(
      param_sets = param_sets,
      N          = N,
      B          = B,
      method     = method,
      base_seed  = base_seed,
      k0         = K
   )
   
   fname <- file.path(out_dir, sprintf("sim_%s_%d_%d.rds", method, K, P))
   saveRDS(results, fname)
   unlink(file.path(out_dir, "checkpoints", sprintf("sim_%s_%d_%d_set*.rds", method, K, P)))
   cat(sprintf("  Saved: %s\n", fname))
}

