library(stats)

# ============================================================
#  Classical ML factor analysis (factanal) baseline
#  Same data/seeds/param sets as the Bayesian sims.
#  Reconstructs Omega = Lambda Lambda' + diag(Sigma) on the
#  ORIGINAL data scale so mse_Omega is comparable to the
#  Bayesian results. No coverage. Reports mse_Omega only.
# ============================================================

N         <- 200
B         <- 200
base_seed <- 42

# -- Resolve this script's own directory, so it runs from any machine / wd --
script_dir <- local({
   args <- commandArgs(trailingOnly = FALSE)
   f <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
   for (i in seq_len(sys.nframe())) if (!is.null(o <- sys.frame(i)$ofile)) f <- o
   if (length(f) && nzchar(f[1])) dirname(normalizePath(f[1])) else getwd()
})

base_out <- script_dir

make_block_lambda <- function(P, K, val) {
   Lambda <- matrix(0, nrow = P, ncol = K)
   block <- P / K
   for (h in seq_len(K)) {
      rows <- ((h - 1) * block + 1):(h * block)
      Lambda[rows, h] <- val
   }
   Lambda
}

sigma_unequal_vec <- function(P) rep(c(0.1, 0.1, 0.1, 0.5, 0.5), length.out = P)
sigma_equal_vec   <- function(P) rep(1, P)

make_param_sets <- function(K, P) {
   if (K == 1) {
      Lam1 <- matrix(rep(1, P), ncol = 1)
      Lam5 <- matrix(rep(5, P), ncol = 1)
      ps <- list(
         list(Lambda = Lam1, Sigma = diag(sigma_equal_vec(P))),
         list(Lambda = Lam1, Sigma = diag(sigma_unequal_vec(P))),
         list(Lambda = Lam5, Sigma = diag(sigma_equal_vec(P))),
         list(Lambda = Lam5, Sigma = diag(sigma_unequal_vec(P)))
      )
   } else {
      ps <- list(
         list(Lambda = make_block_lambda(P, K, 1), Sigma = diag(sigma_equal_vec(P))),
         list(Lambda = make_block_lambda(P, K, 1), Sigma = diag(sigma_unequal_vec(P))),
         list(Lambda = make_block_lambda(P, K, 5), Sigma = diag(sigma_equal_vec(P))),
         list(Lambda = make_block_lambda(P, K, 5), Sigma = diag(sigma_unequal_vec(P)))
      )
   }
   lapply(ps, function(p) { p$Omega <- tcrossprod(p$Lambda) + p$Sigma; p })
}

generate_data <- function(params, N, seed = NULL) {
   if (!is.null(seed)) set.seed(seed)
   L <- chol(params$Omega)
   Z <- matrix(rnorm(N * nrow(params$Lambda)), nrow = N)
   Z %*% L
}

# factanal on correlation scale -> rescale to data scale by column SDs
fit_factanal <- function(dat, K) {
   Pp  <- ncol(dat)
   sds <- apply(dat, 2, sd)
   fa <- tryCatch(
      factanal(x = dat, factors = K, rotation = "none", scores = "none"),
      error = function(e) NULL
   )
   if (is.null(fa)) {
      return(list(Omega_hat = matrix(NA, Pp, Pp), ok = FALSE))
   }
   Lam_corr   <- matrix(as.numeric(fa$loadings), nrow = Pp, ncol = K)
   uniq_corr  <- as.numeric(fa$uniquenesses)
   Lambda_hat <- Lam_corr * sds          # back to data scale
   Sigma_hat  <- uniq_corr * (sds^2)
   Omega_hat  <- tcrossprod(Lambda_hat) + diag(Sigma_hat)
   list(Omega_hat = Omega_hat, ok = TRUE)
}

run_fa_scenario <- function(K, P, out_dir) {
   dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
   param_sets <- make_param_sets(K, P)
   results <- vector("list", length(param_sets) * B)
   idx <- 1L
   cat(sprintf("\n== factanal | K=%d, P=%d ==\n", K, P))
   for (p_idx in seq_along(param_sets)) {
      params     <- param_sets[[p_idx]]
      Omega_true <- params$Omega
      cat(sprintf("  Param set %d/%d ...\n", p_idx, length(param_sets)))
      for (b in seq_len(B)) {
         dat <- generate_data(params, N, seed = base_seed + p_idx * B + b)
         res <- fit_factanal(dat, K)
         if (!res$ok) {
            results[[idx]] <- data.frame(param_set = p_idx, b = b,
                                         mse_Omega = NA, converged = FALSE)
            idx <- idx + 1L; next
         }
         diff_Omega <- res$Omega_hat - Omega_true
         results[[idx]] <- data.frame(
            param_set = p_idx, b = b,
            mse_Omega = mean(diff_Omega^2),
            converged = TRUE
         )
         idx <- idx + 1L
      }
   }
   out <- do.call(rbind, results)
   fname <- file.path(out_dir, sprintf("sim_factanal_%d_%d.rds", K, P))
   saveRDS(out, fname)
   cat(sprintf("  Saved: %s\n", fname))
   
   for (p_idx in 1:4) {
      sub <- out[out$param_set == p_idx & out$converged, ]
      cat(sprintf("  [factanal set %d] mse_Omega: mean %.4f / med %.4f / sd %.4f  (n_ok=%d/%d)\n",
                  p_idx, mean(sub$mse_Omega), median(sub$mse_Omega),
                  sd(sub$mse_Omega), nrow(sub), B))
   }
   invisible(out)
}

run_fa_scenario(1,  5, file.path(base_out, "k1_p5",  "fits"))
run_fa_scenario(2, 10, file.path(base_out, "k2_p10", "fits"))
run_fa_scenario(5, 50, file.path(base_out, "k5_p50", "fits"))
run_fa_scenario(10, 200, file.path(base_out, "k10_p200", "fits"))

