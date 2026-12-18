#' Simulation tools for Bayesian factor model benchmarking
#'
#' Functions to reproduce the simulation studies in the factorverse tutorial
#' paper, or to design new ones. The design generates data from
#' \eqn{X_i = \Lambda b_i + \epsilon_i}, with block-sparse loadings (each
#' factor loading on a disjoint block of \code{P/K} variables), and evaluates
#' point-estimation accuracy, credible-interval coverage, and computational
#' efficiency (wall-clock time and effective sample size) for any of the
#' factorverse samplers.
#'
#' The functions are:
#' \itemize{
#'   \item \code{\link{sim_lambda}} — build a block-sparse loading matrix
#'   \item \code{\link{sim_params}} — build the parameter sets (Lambda, Sigma, Omega)
#'   \item \code{\link{sim_data}} — generate one dataset from a parameter set
#'   \item \code{\link{sim_fit}} — fit one dataset with one method, with timing/ESS
#'   \item \code{\link{sim_replicate}} — simulate and fit one replicate (one row of metrics)
#'   \item \code{\link{sim_run}} — the full replicate loop across sets and methods
#'   \item \code{\link{sim_summarize}} — MSE, coverage, and efficiency tables
#' }
#'
#' @name sim_tools
NULL


#' Build a block-sparse loading matrix
#'
#' Constructs a \code{P x K} loading matrix in which each factor loads on a
#' disjoint block of \code{P/K} variables, with loading value \code{val} on
#' the block and zero elsewhere. When \code{K = 1} the block spans all
#' \code{P} variables, reproducing the dense single-factor loading vector.
#' \code{P} must be divisible by \code{K}.
#'
#' @param P Number of observed variables.
#' @param K Number of factors.
#' @param val Loading value placed on each factor's block (e.g. 1 or 5).
#'
#' @return A numeric \code{P x K} matrix.
#' @export
#'
#' @examples
#' sim_lambda(P = 5, K = 1, val = 1)     # dense vector, all 5 load on factor 1
#' sim_lambda(P = 10, K = 2, val = 5)    # two disjoint blocks of 5
sim_lambda <- function(P, K, val) {
   if (P %% K != 0) {
      stop("P must be divisible by K so each factor gets an equal-sized block.")
   }
   Lambda <- matrix(0, nrow = P, ncol = K)
   block  <- P / K
   for (h in seq_len(K)) {
      rows <- ((h - 1) * block + 1):(h * block)
      Lambda[rows, h] <- val
   }
   Lambda
}


#' Build the simulation parameter sets
#'
#' Crosses the loading magnitudes in \code{lambdas} with the two residual
#' variance structures \code{sigma_equal} and \code{sigma_unequal} to produce
#' a list of parameter sets, each containing \code{Lambda}, \code{Sigma}, and
#' the implied marginal covariance \eqn{\Omega = \Lambda \Lambda^\top + \Sigma}.
#' With the defaults this reproduces the four-set design used throughout the
#' tutorial paper (\eqn{\lambda \in \{1, 5\}} times equal/unequal residual
#' variance).
#'
#' @param P Number of observed variables.
#' @param K Number of factors.
#' @param lambdas Numeric vector of loading magnitudes to cross with the
#'   residual variance structures. Default \code{c(1, 5)}.
#' @param sigma_equal Length-\code{P} vector of residual variances for the
#'   "equal" structure. Default \code{rep(1, P)}.
#' @param sigma_unequal Length-\code{P} vector of residual variances for the
#'   "unequal" structure. Default recycles \code{c(0.1, 0.1, 0.1, 0.5, 0.5)}
#'   to length \code{P}, matching the paper's design.
#'
#' @return A list of parameter sets, each a list with elements \code{Lambda},
#'   \code{Sigma} (a \code{P x P} diagonal matrix), and \code{Omega}. Sets are
#'   ordered lambda-major: \code{(lambdas[1], equal)}, \code{(lambdas[1],
#'   unequal)}, \code{(lambdas[2], equal)}, \code{(lambdas[2], unequal)}, ...
#' @export
#'
#' @examples
#' ps <- sim_params(P = 10, K = 2)
#' length(ps)          # 4 parameter sets
#' ps[[1]]$Omega        # true covariance for set 1
sim_params <- function(P, K,
                       lambdas = c(1, 5),
                       sigma_equal = rep(1, P),
                       sigma_unequal = rep(c(0.1, 0.1, 0.1, 0.5, 0.5), length.out = P)) {
   if (length(sigma_equal) != P || length(sigma_unequal) != P) {
      stop("sigma_equal and sigma_unequal must have length P.")
   }
   sigma_list <- list(equal = sigma_equal, unequal = sigma_unequal)
   
   param_sets <- list()
   idx <- 1L
   for (lam in lambdas) {
      for (sig_name in names(sigma_list)) {
         Lambda <- sim_lambda(P, K, lam)
         Sigma  <- diag(sigma_list[[sig_name]], nrow = P)
         Omega  <- tcrossprod(Lambda) + Sigma
         param_sets[[idx]] <- list(Lambda = Lambda, Sigma = Sigma, Omega = Omega,
                                   lambda = lam, sigma_type = sig_name)
         idx <- idx + 1L
      }
   }
   param_sets
}


#' Generate one dataset from a parameter set
#'
#' Draws \code{N} independent observations from
#' \eqn{N_P(0, \Omega)} via a Cholesky factorization of \code{params$Omega}.
#'
#' @param params A parameter set as returned by an element of
#'   \code{\link{sim_params}} (must contain \code{Omega}).
#' @param N Sample size.
#' @param seed Optional integer seed for reproducibility.
#'
#' @return An \code{N x P} numeric data matrix.
#' @export
#'
#' @examples
#' ps <- sim_params(P = 5, K = 1)
#' dat <- sim_data(ps[[1]], N = 200, seed = 1)
#' dim(dat)
sim_data <- function(params, N, seed = NULL) {
   if (!is.null(seed)) set.seed(seed)
   L <- chol(params$Omega)
   Z <- matrix(stats::rnorm(N * nrow(params$Lambda)), nrow = N)
   Z %*% L
}


#' Fit one dataset with one factorverse method, recording timing and ESS
#'
#' Fits \code{method} to \code{dat} with a single chain via
#' \code{\link[factorverse]{run_rcpp_model}} and summarizes the posterior of
#' \eqn{\Omega = \Lambda\Lambda^t + \Sigma}: the posterior mean
#' (\code{Omega_hat}, the elementwise mean over draws) and equal-tailed
#' credible bounds for every entry. Optionally computes the effective sample
#' size (ESS, \code{coda::effectiveSize}) of the \eqn{\Omega} draws, averaged
#' over its unique entries or over a random subsample of them.
#'
#' The draws of \eqn{\Omega} are processed one row at a time, so the full
#' \code{P x P x ndraws} array is never stored.
#'
#' @section Random numbers:
#' The chain seed is drawn from the current RNG stream by
#' \code{run_rcpp_model} (see there). When \code{ess_subsample} is smaller than
#' the number of unique entries, the subsample is then drawn with
#' \code{sample.int}, after the fit. Both are therefore determined by the
#' RNG state on entry (in the simulations, by the data seed).
#'
#' @param dat An \code{N x P} data matrix.
#' @param method One of the factorverse methods, e.g. \code{"mgps"},
#'   \code{"ssl"}, \code{"dl"}, \code{"hs"}, \code{"bass"}, \code{"mnl"}.
#' @param k0 Number of factors to fit.
#' @param probs Credible interval tail probabilities. Default
#'   \code{c(0.025, 0.975)} for a 95% interval.
#' @param nrun,burn Total Gibbs iterations and burn-in. Defaults
#'   \code{16000}/\code{8000} match the paper.
#' @param compute_time Logical; whether to report the sampler wall-clock time
#'   (the C++ sampler call only). Default \code{TRUE}. When \code{FALSE},
#'   \code{time_sec} and \code{ess_per_sec} are \code{NA}.
#' @param compute_ess Logical; whether to compute ESS for this fit. Default
#'   \code{FALSE}.
#' @param ess_subsample Number of unique \eqn{\Omega} entries to subsample for
#'   ESS. \code{NULL} (default) uses all unique entries.
#' @param streaming,streaming_threshold Ignored since 0.2.0 (summaries are
#'   always computed row by row); kept for backward compatibility.
#'
#' @return A list with \code{Lambda_hat} (P x K posterior mean of the loadings
#'   from the single chain), \code{Sigma_hat}, \code{Omega_hat},
#'   \code{Omega_lo}, \code{Omega_hi}, \code{time_sec}, \code{ess_mean},
#'   \code{ess_per_sec}, and \code{chain_seed}.
#' @export
sim_fit <- function(dat, method, k0, probs = c(0.025, 0.975),
                    nrun = 16000, burn = 8000,
                    compute_time = TRUE,
                    compute_ess = FALSE, ess_subsample = NULL,
                    streaming = NULL, streaming_threshold = 50) {

   Pp <- ncol(dat)
   fit <- run_rcpp_model(
      method = method, dat = dat, k0 = k0, chains = 1,
      nrun = nrun, burn = burn, verbose = FALSE,
      save_rds = FALSE, keep_fit = FALSE,
      keep_posterior = TRUE, keep_Lambda_hat = TRUE, keep_scores = FALSE
   )
   time_sec <- if (compute_time) sum(fit$time_sec) else NA_real_

   n_ut <- Pp * (Pp + 1) / 2
   sel <- NULL
   if (compute_ess) {
      n_take <- if (is.null(ess_subsample)) n_ut else min(ess_subsample, n_ut)
      sel    <- if (n_take < n_ut) sample.int(n_ut, n_take) else seq_len(n_ut)
   }

   summ <- omega_draw_summaries(fit$posterior$Lambda, fit$posterior$Sigma,
                                probs = probs, ess_entries = sel)

   ess_mean <- NA_real_
   if (compute_ess) {
      ess_vals <- apply(summ$ess_chains, 1, function(chain)
         tryCatch(as.numeric(coda::effectiveSize(chain)),
                  error = function(e) NA_real_))
      ess_mean <- mean(ess_vals, na.rm = TRUE)
   }
   ess_per_sec <- if (compute_ess) ess_mean / time_sec else NA_real_

   list(Lambda_hat = fit$Lambda_hat,
        Sigma_hat  = rowMeans(fit$posterior$Sigma),
        Omega_hat  = fit$Omega_hat,
        Omega_lo   = summ$lo, Omega_hi = summ$hi,
        time_sec = time_sec, ess_mean = ess_mean, ess_per_sec = ess_per_sec,
        chain_seed = fit$seeds[1])
}


#' Simulate and fit one replicate, returning one row of metrics
#'
#' Generates the dataset for replicate \code{b} of parameter set \code{p_idx}
#' with seed \code{base_seed + p_idx * B + b}, fits \code{method} with
#' \code{\link{sim_fit}}, and returns the recovery, coverage, and efficiency
#' metrics used in the paper, together with the data seed, chain seed, and
#' sampler time. Because the seed depends only on the design position, the
#' result does not depend on the order in which replicates are run (or on
#' how many run in parallel).
#'
#' Metric definitions: \code{mse_Omega} is the mean of the squared errors of
#' \code{Omega_hat} over all \code{P^2} entries (off-diagonal entries count
#' twice); coverage and interval width are averaged over the unique entries
#' (upper triangle including the diagonal), and separately over the diagonal
#' and the off-diagonal entries.
#'
#' @param params A parameter set (an element of \code{\link{sim_params}}).
#' @param method Factorverse method.
#' @param k0 Number of factors to fit.
#' @param N Sample size.
#' @param p_idx,b Parameter-set index and replicate number.
#' @param B Number of replicates per set in the design (enters the seed).
#' @param base_seed Base seed. Default \code{42}.
#' @param nrun,burn Passed to \code{\link{sim_fit}}.
#' @param compute_ess,ess_subsample Passed to \code{\link{sim_fit}}.
#' @return A one-row data frame.
#' @export
sim_replicate <- function(params, method, k0, N, p_idx, b, B, base_seed = 42,
                          nrun = 16000, burn = 8000,
                          compute_ess = FALSE, ess_subsample = NULL) {
   data_seed <- base_seed + p_idx * B + b
   dat    <- sim_data(params, N, seed = data_seed)
   result <- sim_fit(dat, method = method, k0 = k0, nrun = nrun, burn = burn,
                     compute_ess = compute_ess, ess_subsample = ess_subsample)
   Omega_true <- params$Omega
   P <- nrow(Omega_true)
   ut      <- upper.tri(Omega_true, diag = TRUE)
   offdiag <- upper.tri(Omega_true, diag = FALSE)
   dg      <- diag(TRUE, P)

   diff_Omega  <- result$Omega_hat - Omega_true
   LLt_hat     <- tcrossprod(result$Lambda_hat)
   LLt_true    <- tcrossprod(params$Lambda)
   diff_LLt    <- LLt_hat - LLt_true
   diff_sigma2 <- result$Sigma_hat - diag(params$Sigma)
   denom  <- sqrt(sum(LLt_hat^2) * sum(LLt_true^2))
   rv_LLt <- if (denom > 0) sum(LLt_hat * LLt_true) / denom else 0
   covered <- (result$Omega_lo <= Omega_true) & (Omega_true <= result$Omega_hi)
   width   <- result$Omega_hi - result$Omega_lo

   data.frame(
      param_set     = p_idx, b = b, method = method,
      data_seed     = data_seed, chain_seed = result$chain_seed,
      mse_Omega     = mean(diff_Omega^2),
      aabias_Omega  = mean(abs(diff_Omega)),
      mabias_Omega  = max(abs(diff_Omega)),
      mse_LLt       = mean(diff_LLt^2),
      aabias_LLt    = mean(abs(diff_LLt)),
      mabias_LLt    = max(abs(diff_LLt)),
      mse_sigma2    = mean(diff_sigma2^2),
      aabias_sigma2 = mean(abs(diff_sigma2)),
      mabias_sigma2 = max(abs(diff_sigma2)),
      rv_LLt        = rv_LLt,
      cover_Omega         = mean(covered[ut]),
      cover_Omega_diag    = mean(covered[dg]),
      cover_Omega_offdiag = if (any(offdiag)) mean(covered[offdiag]) else NA_real_,
      ci_width_Omega      = mean(width[ut]),
      time_sec      = result$time_sec,
      ess_mean      = result$ess_mean,
      ess_per_sec   = result$ess_per_sec,
      stringsAsFactors = FALSE
   )
}


#' Run a full simulation study
#'
#' Builds the parameter sets, generates \code{B} datasets per set, fits every
#' method in \code{methods} to every dataset with \code{\link{sim_replicate}},
#' and returns per-replicate recovery, coverage, and efficiency metrics.
#' Reproduces any scenario from the tutorial paper by setting \code{K},
#' \code{P}, \code{N}, and \code{B}. If \code{out_dir} is supplied, one
#' \code{.rds} file per method is saved as it completes. (The paper's own
#' rerun pipeline, with per-replicate checkpointing and parallel workers, is
#' \code{run_all.R} in the source repository.)
#'
#' @param P,K Number of variables and factors.
#' @param N Sample size per dataset. Default \code{200}.
#' @param B Number of replicate datasets per parameter set. Default \code{1}.
#' @param methods Character vector of factorverse methods to fit.
#' @param lambdas,sigma_equal,sigma_unequal Passed to \code{\link{sim_params}}.
#' @param base_seed Integer base seed; replicate \code{b} of set \code{p_idx}
#'   uses seed \code{base_seed + p_idx * B + b}. Default \code{42}.
#' @param nrun,burn Passed to \code{\link{sim_fit}}.
#' @param record_time Ignored since 0.2.0 (sampler time is always recorded).
#' @param ess_reps Number of replicates per parameter set on which to compute
#'   ESS (the first \code{ess_reps} of each set). \code{0} disables ESS.
#'   Default \code{20}.
#' @param ess_subsample Passed to \code{\link{sim_fit}}.
#' @param streaming,streaming_threshold Ignored since 0.2.0.
#' @param out_dir Optional directory. If supplied, saves
#'   \code{sim_<method>_<K>_<P>.rds} after each method completes.
#' @param verbose Logical; print per-set and per-method progress.
#' @param print_every Print a progress line every \code{print_every}
#'   replicates within a parameter set. \code{0} disables it. Default \code{0}.
#'
#' @return A data frame with one row per (parameter set, replicate, method).
#' @importFrom utils flush.console
#' @export
sim_run <- function(P, K, N = 200, B = 1, methods,
                    lambdas = c(1, 5),
                    sigma_equal = rep(1, P),
                    sigma_unequal = rep(c(0.1, 0.1, 0.1, 0.5, 0.5), length.out = P),
                    base_seed = 42, nrun = 16000, burn = 8000,
                    record_time = TRUE,
                    ess_reps = 20, ess_subsample = NULL,
                    streaming = NULL, streaming_threshold = 50,
                    out_dir = NULL, verbose = TRUE, print_every = 0) {

   param_sets <- sim_params(P, K, lambdas, sigma_equal, sigma_unequal)
   if (!is.null(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
   all_results <- list()

   for (method in methods) {
      if (verbose) { cat(sprintf("\n== %s | K=%d, P=%d ==\n", toupper(method), K, P)); flush.console() }
      method_results <- vector("list", length(param_sets) * B)
      idx <- 1L
      for (p_idx in seq_along(param_sets)) {
         params <- param_sets[[p_idx]]
         if (verbose) { cat(sprintf("  Param set %d/%d\n", p_idx, length(param_sets))); flush.console() }
         for (b in seq_len(B)) {
            row <- sim_replicate(params, method = method, k0 = K, N = N,
                                 p_idx = p_idx, b = b, B = B, base_seed = base_seed,
                                 nrun = nrun, burn = burn,
                                 compute_ess = (ess_reps > 0 && b <= ess_reps),
                                 ess_subsample = ess_subsample)
            row$lambda     <- params$lambda
            row$sigma_type <- params$sigma_type
            method_results[[idx]] <- row
            idx <- idx + 1L
            if (print_every > 0 && b %% print_every == 0) {
               cat(sprintf("    rep %d/%d  [%.2fs]\n", b, B, row$time_sec))
               flush.console()
            }
         }
      }
      method_df <- do.call(rbind, method_results)
      all_results[[method]] <- method_df
      if (!is.null(out_dir)) {
         fname <- file.path(out_dir, sprintf("sim_%s_%d_%d.rds", method, K, P))
         saveRDS(method_df, fname)
         if (verbose) cat(sprintf("  Saved: %s\n", fname))
      }
   }
   out <- do.call(rbind, all_results)
   rownames(out) <- NULL
   out
}


#' Summarize simulation results
#'
#' Produces the three summary tables reported in the tutorial paper: MSE
#' (mean/median/SD by parameter set and method), coverage (empirical coverage
#' and interval width by parameter set and method), and computational
#' efficiency (mean fit time, mean ESS, and ESS per second).
#'
#' @param results A data frame as returned by \code{\link{sim_run}}.
#'
#' @return A list with three data frames: \code{mse}, \code{coverage}, and
#'   \code{efficiency}.
#' @export
#'
#' @examples
#' \dontrun{
#' res <- sim_run(P = 5, K = 1, B = 20, methods = c("mgps", "dl"))
#' out <- sim_summarize(res)
#' out$mse
#' out$coverage
#' out$efficiency
#' }
sim_summarize <- function(results) {
   
   mse <- stats::aggregate(
      cbind(mse_Omega) ~ param_set + method, data = results,
      FUN = function(x) c(mean = mean(x), median = stats::median(x), sd = stats::sd(x))
   )
   mse <- do.call(data.frame, mse)
   names(mse) <- c("param_set", "method", "mean", "median", "sd")
   
   coverage <- stats::aggregate(
      cbind(cover_Omega, cover_Omega_diag, cover_Omega_offdiag, ci_width_Omega) ~
         param_set + method,
      data = results, FUN = mean, na.action = stats::na.pass
   )
   names(coverage) <- c("param_set", "method",
                        "cover_all", "cover_diag", "cover_offdiag", "ci_width")
   
   eff_n_ess <- stats::aggregate(
      ess_mean ~ param_set + method, data = results,
      FUN = function(x) sum(!is.na(x)), na.action = stats::na.pass
   )
   names(eff_n_ess)[3] <- "n_ess"
   
   eff_means <- stats::aggregate(
      cbind(time_sec, ess_mean, ess_per_sec) ~ param_set + method,
      data = results, FUN = function(x) mean(x, na.rm = TRUE), na.action = stats::na.pass
   )
   names(eff_means) <- c("param_set", "method", "time_mean", "ess_mean", "ess_per_sec")
   
   efficiency <- merge(eff_means, eff_n_ess, by = c("param_set", "method"))
   efficiency <- efficiency[order(efficiency$param_set, efficiency$method), ]
   
   mse        <- mse[order(mse$param_set, mse$method), ]
   coverage   <- coverage[order(coverage$param_set, coverage$method), ]
   
   list(mse = mse, coverage = coverage, efficiency = efficiency)
}