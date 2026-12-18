#' @keywords internal
# Visit the posterior draws of Omega = Lambda Lambda^t + diag(Sigma) one row
# at a time, for the unique (upper-triangular, diagonal included) entries.
#
# For each row i, FUN(i, js, Om) is called with js = i:P and Om the
# length(js) x D matrix of draws of Omega[i, js]. Only one such row block is
# held in memory at a time (at most P x D numbers), so the full P x P x D
# array is never built. Returns the list of FUN results, one per row.
omega_row_apply <- function(Lambda, Sigma, FUN) {
   P <- dim(Lambda)[1]
   K <- dim(Lambda)[2]
   D <- dim(Lambda)[3]
   # Per-factor P x D matrices of loading draws (one copy of the draws in all)
   Lk <- lapply(seq_len(K), function(k) matrix(Lambda[, k, ], nrow = P, ncol = D))
   out <- vector("list", P)
   for (i in seq_len(P)) {
      js <- i:P
      Om <- matrix(0, nrow = length(js), ncol = D)
      for (k in seq_len(K))
         Om <- Om + Lk[[k]][js, , drop = FALSE] * rep(Lk[[k]][i, ], each = length(js))
      Om[1, ] <- Om[1, ] + Sigma[i, ]
      out[[i]] <- FUN(i, js, Om)
   }
   out
}


#' @keywords internal
# Unique-entry index of Omega in the order used throughout the simulations:
# which(upper.tri(., diag = TRUE), arr.ind = TRUE), i.e. column-major over
# the upper triangle. Returns a two-column matrix (row, col).
omega_unique_index <- function(P) {
   which(upper.tri(matrix(0, P, P), diag = TRUE), arr.ind = TRUE)
}


#' @keywords internal
# Equal-tailed credible bounds of every Omega entry, plus the draw vectors of
# selected unique entries (for ESS). `ess_entries` indexes rows of
# omega_unique_index(P). Returns list(lo, hi, ess_chains), lo/hi P x P.
omega_draw_summaries <- function(Lambda, Sigma, probs = c(0.025, 0.975),
                                 ess_entries = NULL) {
   P <- dim(Lambda)[1]
   D <- dim(Lambda)[3]
   lo <- hi <- matrix(0, P, P)
   ut <- omega_unique_index(P)
   ess_chains <- NULL
   if (length(ess_entries)) {
      ess_chains <- matrix(0, nrow = length(ess_entries), ncol = D)
      sel_i <- ut[ess_entries, 1]
      sel_j <- ut[ess_entries, 2]
   }
   omega_row_apply(Lambda, Sigma, function(i, js, Om) {
      q <- apply(Om, 1, stats::quantile, probs = probs, names = FALSE)
      q <- matrix(q, nrow = length(probs))
      lo[i, js] <<- q[1, ]; lo[js, i] <<- q[1, ]
      hi[i, js] <<- q[2, ]; hi[js, i] <<- q[2, ]
      if (length(ess_entries)) {
         hit <- which(sel_i == i)
         if (length(hit))
            ess_chains[hit, ] <<- Om[sel_j[hit] - i + 1L, , drop = FALSE]
      }
      NULL
   })
   list(lo = lo, hi = hi, ess_chains = ess_chains)
}


#' @title Convergence of the Marginal Covariance Across Chains
#' @description
#' Computes split R-hat for every unique entry of the marginal covariance
#' \eqn{\Omega = \Lambda\Lambda^t + \mathrm{diag}(\Sigma)} from a fit with
#' two or more chains. \eqn{\Omega} is invariant to rotations and sign changes
#' of \eqn{\Lambda}, so unlike the loadings it is comparable across chains.
#'
#' Two versions are reported for each entry: \code{rhat}, the rank-normalized
#' split R-hat of Vehtari et al. (2021) from \code{\link[posterior]{rhat}}
#' (the maximum of the bulk and folded-tail versions), and \code{rhat_basic},
#' the classic split R-hat from \code{\link[posterior]{rhat_basic}}.
#'
#' Draws are processed one row of \eqn{\Omega} at a time, so memory stays
#' bounded at high dimension.
#'
#' @param fit A fit from \code{\link{fit_bfm}} or \code{\link{run_rcpp_model}}
#'   with \code{chains >= 2} and \code{keep_posterior = TRUE}.
#' @return A data frame with one row per unique entry of \eqn{\Omega} and
#'   columns \code{i}, \code{j}, \code{rhat}, \code{rhat_basic}. Summarize it
#'   with, e.g., \code{median(conv$rhat)} and \code{max(conv$rhat)}.
#' @references Vehtari, A., Gelman, A., Simpson, D., Carpenter, B. and
#'   Buerkner, P.-C. (2021). Rank-normalization, folding, and localization: an
#'   improved R-hat for assessing convergence of MCMC. \emph{Bayesian
#'   Analysis} 16(2), 667-718.
#' @examples
#' \donttest{
#' ps  <- sim_params(P = 5, K = 1)
#' dat <- sim_data(ps[[1]], N = 100, seed = 1)
#' fit <- fit_bfm("mgps", dat, k0 = 1, chains = 2, nrun = 400, burn = 200,
#'                verbose = FALSE)
#' conv <- bfm_convergence(fit)
#' c(median = median(conv$rhat), max = max(conv$rhat))
#' }
#' @export
bfm_convergence <- function(fit) {
   if (is.null(fit$posterior) || is.null(fit$posterior$Lambda))
      stop("fit has no posterior draws; refit with keep_posterior = TRUE.",
           call. = FALSE)
   n_chains <- fit$chains
   if (is.null(n_chains)) n_chains <- length(fit$seeds)
   if (is.null(n_chains) || n_chains < 2)
      stop("R-hat needs at least 2 chains; refit with chains >= 2.", call. = FALSE)
   D <- dim(fit$posterior$Lambda)[3]
   if (D %% n_chains != 0)
      stop("Number of draws is not a multiple of the number of chains.",
           call. = FALSE)
   S <- D / n_chains
   res <- omega_row_apply(fit$posterior$Lambda, fit$posterior$Sigma,
                          function(i, js, Om) {
      r  <- numeric(length(js))
      rb <- numeric(length(js))
      for (e in seq_along(js)) {
         m <- matrix(Om[e, ], nrow = S, ncol = n_chains)
         r[e]  <- posterior::rhat(m)
         rb[e] <- posterior::rhat_basic(m, split = TRUE)
      }
      data.frame(i = i, j = js, rhat = r, rhat_basic = rb)
   })
   out <- do.call(rbind, res)
   rownames(out) <- NULL
   out
}
