#' factorverse: Tools for Bayesian Factor Modeling via Stan and Rcpp
#'
#' The factorverse package provides functions to fit Bayesian factor models using
#' both Rcpp and Stan implementations. It includes utilities for evaluating model fits,
#' managing simulations, and running samplers with different shrinkage priors.
#'
#' Key functions include:
#' \itemize{
#'   \item \code{\link{run_rcpp_model}} — Fit Bayesian factor models via Rcpp.
#'   \item \code{\link{run_stan_model}} — Fit Bayesian factor models via Stan.
#'   \item \code{\link{analyze_factor_fits}} — Evaluate and compare model fits.
#'   \item \code{\link{score_correlation}} — Compute correlation scores for fits.
#'   \item \code{\link{summarize_fit_diagnostics}} — Summarize convergence diagnostics.
#'   \item \code{\link{lambda_by_sample}} — Extract factor loadings by MCMC sample.
#'   \item \code{\link{residuals_by_sample}} — Compute residuals by MCMC sample.
#' }
#'
#' For detailed examples of each function, see their individual help pages.
#'
#' @name factorverse
#' @docType package
#' @keywords internal
"_PACKAGE"
