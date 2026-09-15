#' factorverse: Tools for Bayesian Factor Modeling via Rcpp
#'
#' The factorverse package fits Bayesian factor models with a range of
#' shrinkage and sparsity priors on the loading matrix, using Gibbs samplers
#' implemented in C++ via RcppArmadillo. It also provides utilities for
#' simulating from a known truth, evaluating covariance recovery and interval
#' calibration, and diagnosing fits to real data.
#'
#' Key functions include:
#' \itemize{
#'   \item \code{\link{fit_bfm}} — Fit a Bayesian factor model (main interface).
#'   \item \code{\link{run_rcpp_model}} — The underlying sampler driver.
#'   \item \code{\link{sim_run}} — Run a full replicated simulation study.
#'   \item \code{\link{sim_summarize}} — Collapse a study into summary tables.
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
