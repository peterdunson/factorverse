#' @useDynLib factorverse, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @import Rcpp
#' @import abind
#' @title Run Bayesian Factor Model via Rcpp
#' @description
#' Runs one of the factorverse Gibbs samplers (implemented in C++ via
#' RcppArmadillo) for one or more chains and assembles the posterior draws.
#'
#' @section Random numbers:
#' One integer seed per chain is drawn from the caller's RNG stream with
#' \code{sample.int(.Machine$integer.max, chains)}; chain \code{i} then runs
#' after \code{set.seed(seeds[i])}. All sampler randomness goes through R's
#' RNG, so \code{set.seed(s); fit_bfm(...)} is reproducible. On exit the
#' caller's \code{.Random.seed} is restored to its state just after the chain
#' seeds were drawn: a fit advances the caller's stream by exactly those
#' \code{chains} draws, independently of how long the chains run.
#'
#' @param method Character. Model method: one of \code{"mgps"}, \code{"ssl"},
#'   \code{"hs"}, \code{"bass"}, \code{"dl"}, \code{"mnl"}.
#' @param dat Numeric matrix or data frame with only numeric columns
#'   (observations in rows, variables in columns). Missing values are not
#'   allowed. Data are used as supplied: they are not centered or scaled.
#' @param output_subdir Character. Directory for the RDS file when
#'   \code{save_rds = TRUE} (default: working directory).
#' @param chains Integer. Number of chains, run one after another (default: 4).
#' @param nrun Integer. Total MCMC iterations per chain (default: 16000).
#' @param burn Integer. Burn-in iterations per chain; must be less than
#'   \code{nrun} (default: 8000).
#' @param prop Numeric. Proportion threshold used by the factor-adaptation step.
#' @param eps Numeric. Loading magnitude threshold used by the adaptation step.
#' @param k0 Integer. Number of factors; \code{0} uses
#'   \code{floor(3 * log(P))}. Must not exceed the number of variables.
#' @param adapt Logical. Whether to adapt the number of factors (default: FALSE).
#' @param loading_threshold Numeric. Post-processing applied to
#'   \code{Lambda_hat} only: loadings with absolute value below the threshold
#'   are set to 0 in each chain's \code{Lambda_hat}, and factors that are zero
#'   in every chain are removed from \code{Lambda_hat} and from the stored
#'   draws. \code{Omega_hat} is computed before this step. 0 disables it
#'   (default).
#' @param verbose Logical. Print progress messages.
#' @param save_rds Logical. Save the result as an RDS file (default: FALSE).
#' @param keep_fit Logical. Return the per-chain sampler output in
#'   \code{$fit}. When \code{keep_posterior = TRUE} the draws themselves are
#'   returned only once, pooled in \code{$posterior}, and \code{$fit} holds
#'   the remaining per-chain output (see Value).
#' @param keep_posterior Logical. Return the pooled draws in \code{$posterior}.
#' @param keep_Lambda_hat Logical. Return the per-chain posterior means of the
#'   loadings in \code{$Lambda_hat}.
#' @param keep_scores Logical. Keep the factor-score draws (\code{b}). Set to
#'   \code{FALSE} to save memory when only \eqn{\Lambda} and \eqn{\Sigma} are
#'   needed; \code{$posterior$b} is then \code{NULL} (default: TRUE).
#'
#' @return A list with elements
#' \describe{
#'   \item{\code{posterior}}{(if \code{keep_posterior}) draws pooled over
#'     chains: \code{Lambda} (P x K x draws), \code{b} (n x K x draws),
#'     \code{Sigma} (P x draws, residual variances) and \code{K_samps}. Chain
#'     \code{c} occupies draws \code{((c-1)*S + 1):(c*S)}, where \code{S} is
#'     the number of retained draws per chain.}
#'   \item{\code{Omega_hat}}{P x P elementwise posterior mean of
#'     \eqn{\Lambda\Lambda^t + \mathrm{diag}(\Sigma)} over all pooled draws.
#'     This is invariant to rotations and sign changes of \eqn{\Lambda}, so it
#'     is comparable across chains and methods.}
#'   \item{\code{Lambda_hat}}{(if \code{keep_Lambda_hat}) posterior mean of the
#'     loadings computed separately for each chain: a P x K matrix when
#'     \code{chains = 1}, and a P x K x chains array otherwise. These means
#'     are \strong{not} rotation- or sign-aligned: \eqn{\Lambda} is identified
#'     only up to an orthogonal rotation, so different chains (and draws
#'     within a chain, for K > 1) can explore differently rotated solutions,
#'     and averaging over them is not meaningful. Align them before comparing
#'     them, or use \code{Omega_hat}.}
#'   \item{\code{seeds}}{integer vector of the chain seeds.}
#'   \item{\code{time_sec}}{numeric vector of sampler wall-clock seconds per
#'     chain (the C++ sampler call only).}
#'   \item{\code{chains}, \code{method}}{the number of chains and the method.}
#'   \item{\code{fit}}{(if \code{keep_fit}) a list with one element per
#'     chain: the sampler's own output, i.e. \code{Lambda_hat} (that chain's
#'     posterior mean of the loadings, before \code{loading_threshold}) and
#'     any method-specific output (SSL \code{Theta_samps}, BASS
#'     \code{Z_samps} and \code{Pi_samps}, MNL \code{theta_accept}). The
#'     draw arrays \code{Lambda_samps}, \code{b_samps}, \code{Sigma_samps}
#'     and \code{K_samps} are included here only when
#'     \code{keep_posterior = FALSE}; otherwise they are in
#'     \code{$posterior}, where chain \code{c} is draws
#'     \code{((c-1)*S + 1):(c*S)}.}
#' }
#' @export
run_rcpp_model <- function(method,
                           dat,
                           output_subdir   = "",
                           chains          = 4,
                           nrun            = 16000,
                           burn            = 8000,
                           prop            = 1,
                           eps             = 1e-3,
                           k0              = 0,
                           adapt           = FALSE,
                           loading_threshold = 0,
                           verbose         = TRUE,
                           save_rds        = FALSE,
                           keep_fit        = TRUE,
                           keep_posterior  = TRUE,
                           keep_Lambda_hat = TRUE,
                           keep_scores     = TRUE) {

   # 1. Validate arguments ---------------------------------------------------
   methods_ok <- c("mgps", "ssl", "hs", "bass", "dl", "mnl")
   if (!is.character(method) || length(method) != 1L || is.na(method))
      stop("'method' must be a single string, one of: ",
           paste(methods_ok, collapse = ", "), call. = FALSE)
   method <- tolower(method)
   if (!method %in% methods_ok)
      stop(sprintf("Unknown method '%s'. Use one of: %s.", method,
                   paste(methods_ok, collapse = ", ")), call. = FALSE)

   X <- validate_data(dat)
   n <- nrow(X)
   p <- ncol(X)

   is_count <- function(x) is.numeric(x) && length(x) == 1L && !is.na(x) &&
      is.finite(x) && x == round(x)
   if (!is_count(chains) || chains < 1)
      stop("'chains' must be a positive whole number.", call. = FALSE)
   if (!is_count(nrun) || nrun < 2)
      stop("'nrun' must be a whole number of at least 2.", call. = FALSE)
   if (!is_count(burn) || burn < 0)
      stop("'burn' must be a non-negative whole number.", call. = FALSE)
   if (burn >= nrun)
      stop(sprintf("'burn' (%d) must be less than 'nrun' (%d).", burn, nrun),
           call. = FALSE)
   if (!is_count(k0) || k0 < 0)
      stop("'k0' must be a non-negative whole number (0 = automatic).",
           call. = FALSE)
   if (k0 > p)
      stop(sprintf("'k0' (%d) cannot exceed the number of variables (%d).",
                   k0, p), call. = FALSE)
   if (k0 == 0 && floor(log(p) * 3) < 1)
      stop("With k0 = 0 the automatic choice floor(3*log(P)) is 0; ",
           "supply k0 explicitly.", call. = FALSE)
   if (!is.numeric(loading_threshold) || length(loading_threshold) != 1L ||
       is.na(loading_threshold) || loading_threshold < 0)
      stop("'loading_threshold' must be a single non-negative number.",
           call. = FALSE)
   chains <- as.integer(chains); nrun <- as.integer(nrun)
   burn <- as.integer(burn); k0 <- as.integer(k0)

   output_dir <- if (nzchar(output_subdir)) output_subdir else getwd()
   if (save_rds && !dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

   fn_name <- paste0("linear", toupper(method), "_cpp")

   # 2. Chain seeds from the caller's stream; restore the stream on exit -----
   seeds <- sample.int(.Machine$integer.max, chains)
   saved_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
   on.exit(assign(".Random.seed", saved_seed, envir = globalenv()), add = TRUE)

   # 3. Run chains (sequentially) ---------------------------------------------
   res_list <- vector("list", chains)
   time_sec <- numeric(chains)
   for (i in seq_len(chains)) {
      set.seed(seeds[i])
      if (verbose)
         cat(sprintf("Chain %d/%d (seed=%d)\n", i, chains, seeds[i]))
      tm <- system.time(
         res_list[[i]] <- do.call(fn_name, list(
            X       = X,
            nrun    = nrun,
            burn    = burn,
            prop    = prop,
            eps     = eps,
            k0      = k0,
            adapt   = adapt,
            verbose = verbose
         ))
      )
      time_sec[i] <- unname(tm["elapsed"])
      if (!keep_scores) res_list[[i]]$b_samps <- NULL
   }

   # 4. Number of factors kept -----------------------------------------------
   all_K <- unlist(lapply(res_list, `[[`, "K_samps"))
   if (adapt) {
      K_effective <- if (length(all_K) > 0) max(all_K, na.rm = TRUE) else 0
   } else {
      K_effective <- if (k0 > 0) k0 else floor(log(p) * 3)
   }
   trim <- function(a) {
      if (!is.null(a) && K_effective > 0 && K_effective < dim(a)[2])
         a[, seq_len(K_effective), , drop = FALSE] else a
   }
   for (i in seq_len(chains)) {
      res_list[[i]]$Lambda_samps <- trim(res_list[[i]]$Lambda_samps)
      if (keep_scores) res_list[[i]]$b_samps <- trim(res_list[[i]]$b_samps)
   }

   # 5. Per-chain posterior means of the loadings (not aligned) --------------
   Lambda_hat <- lapply(res_list, function(r) rowMeans(r$Lambda_samps, dims = 2))
   Lambda_hat <- array(unlist(Lambda_hat),
                       dim = c(p, K_effective, chains))

   # 6. Pool draws and compute Omega_hat (rotation invariant) ----------------
   all_Lambda <- abind(lapply(res_list, `[[`, "Lambda_samps"), along = 3)
   all_Sigma  <- do.call(cbind, lapply(res_list, `[[`, "Sigma_samps"))
   all_b <- if (keep_scores) abind(lapply(res_list, `[[`, "b_samps"), along = 3) else NULL
   Omega_hat <- omega_posterior_mean(all_Lambda, all_Sigma)
   # From here on only the pooled draws are used. Free the per-chain copies
   # unless they are the only copy returned (keep_fit without keep_posterior),
   # so the draws are never stored twice (for MNL at N = 200, K = 5 and
   # 4 x 8000 draws the scores alone are 256 MB per copy).
   if (!(keep_fit && !keep_posterior))
      res_list <- lapply(res_list, function(r) {
         r[c("Lambda_samps", "b_samps", "Sigma_samps", "K_samps")] <- NULL
         r
      })

   # 7. Optional thresholding of Lambda_hat ----------------------------------
   if (loading_threshold > 0 && K_effective > 0) {
      Lambda_hat[abs(Lambda_hat) < loading_threshold] <- 0
      keep_k <- which(apply(Lambda_hat != 0, 2, any))
      if (length(keep_k) < K_effective) {
         if (verbose) cat(sprintf("Post-processing: pruning %d all-zero factor(s)\n",
                                  K_effective - length(keep_k)))
         Lambda_hat <- Lambda_hat[, keep_k, , drop = FALSE]
         all_Lambda <- all_Lambda[, keep_k, , drop = FALSE]
         if (keep_scores) all_b <- all_b[, keep_k, , drop = FALSE]
      }
   }
   if (chains == 1L) Lambda_hat <- matrix(Lambda_hat, nrow = p)

   # 8. Assemble -------------------------------------------------------------
   result <- list()
   if (keep_fit)        result$fit        <- res_list
   if (keep_posterior)  result$posterior  <- list(Lambda  = all_Lambda,
                                                  b       = all_b,
                                                  Sigma   = all_Sigma,
                                                  K_samps = all_K)
   if (keep_Lambda_hat) result$Lambda_hat <- Lambda_hat
   result$Omega_hat <- Omega_hat
   result$seeds     <- seeds
   result$time_sec  <- time_sec
   result$chains    <- chains
   result$method    <- method

   if (save_rds) {
      k_str <- if (adapt) "auto" else ifelse(k0 > 0, as.character(k0), "auto")
      fname <- sprintf("fit_cpp_%s_k%s.rds", toupper(method), k_str)
      saveRDS(result, file = file.path(output_dir, fname))
   }

   invisible(result)
}


#' @title Fit a Bayesian Factor Model
#' @description
#' Fits a Bayesian factor model with the chosen loading or score prior. A
#' convenient front end to \code{\link{run_rcpp_model}}; the two are
#' interchangeable and take the same arguments.
#' @param method Prior to use: one of \code{"mgps"}, \code{"ssl"}, \code{"dl"},
#'   \code{"hs"}, \code{"bass"}, \code{"mnl"}.
#' @param dat An n x P numeric data matrix (rows are observations, columns
#'   variables), without missing values. Data are not standardized.
#' @param k0 Number of factors to fit.
#' @param ... Further arguments passed to \code{\link{run_rcpp_model}}
#'   (e.g. \code{nrun}, \code{burn}, \code{chains}, \code{save_rds},
#'   \code{verbose}).
#' @return A fitted model object; see \code{\link{run_rcpp_model}}. In
#'   particular \code{$Omega_hat} is the rotation-invariant posterior mean of
#'   the marginal covariance, and \code{$Lambda_hat} holds per-chain loading
#'   means that are not rotation- or sign-aligned.
#' @examples
#' set.seed(1)
#' ps  <- sim_params(P = 5, K = 1)
#' dat <- sim_data(ps[[1]], N = 100, seed = 1)
#' fit <- fit_bfm("mgps", dat, k0 = 1, chains = 1, nrun = 200, burn = 100,
#'                verbose = FALSE)
#' round(fit$Omega_hat, 2)
#' @export
fit_bfm <- function(method, dat, k0, ...) {
   if (missing(k0)) stop("'k0' (number of factors) must be supplied.", call. = FALSE)
   run_rcpp_model(method = method, dat = dat, k0 = k0, ...)
}


#' @keywords internal
# Coerce and check the data matrix.
validate_data <- function(dat) {
   if (is.data.frame(dat)) {
      bad <- !vapply(dat, is.numeric, logical(1))
      if (any(bad))
         stop("'dat' has non-numeric column(s): ",
              paste(names(dat)[bad], collapse = ", "), call. = FALSE)
      dat <- as.matrix(dat)
   }
   if (!is.matrix(dat) || !is.numeric(dat))
      stop("'dat' must be a numeric matrix or a data frame of numeric columns.",
           call. = FALSE)
   if (nrow(dat) < 2 || ncol(dat) < 1)
      stop("'dat' must have at least 2 rows and 1 column.", call. = FALSE)
   if (anyNA(dat))
      stop(sprintf(paste("'dat' contains %d missing value(s). The samplers need",
                         "complete data: remove or impute them first."),
                   sum(is.na(dat))), call. = FALSE)
   if (any(!is.finite(dat)))
      stop("'dat' contains infinite values.", call. = FALSE)
   storage.mode(dat) <- "double"
   dat
}


#' @keywords internal
# Elementwise posterior mean of Lambda Lambda^t + diag(Sigma) over draws.
# Lambda: P x K x D array; Sigma: P x D matrix. Uses
#   sum_d Lambda_d Lambda_d^t = M M^t,  M = [Lambda_1, ..., Lambda_D] (P x KD).
omega_posterior_mean <- function(Lambda, Sigma) {
   P <- dim(Lambda)[1]
   D <- dim(Lambda)[3]
   M <- matrix(Lambda, nrow = P)
   out <- tcrossprod(M) / D
   diag(out) <- diag(out) + rowMeans(Sigma)
   out
}
