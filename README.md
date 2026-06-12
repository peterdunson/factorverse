# factorverse

**Tools for Bayesian Factor Modeling via Rcpp**

---

## Installation

```r
# Requires the devtools package
devtools::install_github("peterdunson/factorverse-package")

# From CRAN (when published)
install.packages("factorverse")
```

---

## Overview

`factorverse` fits Bayesian factor models with a range of shrinkage and
sparsity priors on the loading matrix, using Gibbs samplers implemented in C++
via `RcppArmadillo`. All methods share a single, consistent interface, so
switching priors is a one-word change. The package also ships simulation and
evaluation tools for studying covariance recovery against a known truth, and
diagnostics for real-data fits.

Available methods: `"mgps"` (multiplicative gamma process shrinkage), `"ssl"`
(spike-and-slab LASSO), `"dl"` (Dirichlet–Laplace), `"hs"` (horseshoe),
`"bass"` (Bayesian structured sparsity), and `"mnl"` (mass-nonlocal score).

---

## Quickstart

```r
library(factorverse)

# 1. Simulate data from a known factor model (returns data + true Omega)
Lambda <- matrix(0, 12, 3)
for (k in 1:3) Lambda[((k - 1) * 4 + 1):(k * 4), k] <- 1.2
Sigma  <- diag(rep(0.3, 12))

sim <- simulate_factor_data(Lambda, Sigma, n = 300, seed = 42)

# 2. Fit a model (Dirichlet–Laplace prior)
fit <- fit_bfm(
  method = "dl", dat = sim$dat, k0 = 3,
  chains = 1, nrun = 10000, burn = 5000,
  save_rds = FALSE, verbose = FALSE
)

# 3. Evaluate covariance recovery against the truth
omega_mse(fit, sim$Omega)        # mean squared error of Omega-hat
omega_coverage(fit, sim$Omega)   # 95% credible-interval coverage and width
```

To use your own data, replace `sim$dat` with an `n × P` numeric matrix (rows
are observations, columns variables) and drop the truth-based evaluation in
step 3, relying instead on the posterior summaries from the fit.

---

## Fitting Models

- **`fit_bfm(method, dat, k0, ...)`**
  Fit a Bayesian factor model with the chosen prior. The main user-facing
  interface; forwards to `run_rcpp_model`.
```r
  fit <- fit_bfm(
    method = "ssl", dat = Y, k0 = 5,
    chains = 4, nrun = 10000, burn = 5000
  )
```

- **`run_rcpp_model(method, dat, ..., chains = 4, nrun = 16000, burn = 8000)`**
  The underlying sampler driver. Equivalent to `fit_bfm`; exposes the full set
  of arguments (factor count, adaptation, post-processing thresholds, output
  options).

The returned object contains the posterior draws in `$posterior` (the loadings
`Lambda`, scores `b`, residual variances `Sigma`, and per-iteration factor
count) and the posterior-mean loadings in `$Lambda_hat`.

---

## Simulation & Evaluation

- **`simulate_factor_data(Lambda, Sigma, n, seed = NULL)`**
  Generate data from a known factor model. Returns the data matrix and the true
  covariance `Omega = Lambda Lambda' + Sigma`.
```r
  sim <- simulate_factor_data(Lambda, Sigma, n = 200, seed = 1)
```

- **`omega_mse(fits, Omega_true, method = c("posterior_mean", "plugin"))`**
  Mean squared error of the estimated covariance against the truth, for one fit
  or a list of fits. Reports error over all entries and split by
  diagonal/off-diagonal.
```r
  omega_mse(fit, sim$Omega)
  omega_mse(list(DL = fit1, MGPS = fit2), sim$Omega)
```

- **`omega_coverage(fits, Omega_true, level = 0.95)`**
  Empirical coverage and mean width of posterior credible intervals for the
  entries of `Omega`, split by diagonal (variances) and off-diagonal
  (covariances).
```r
  omega_coverage(fit, sim$Omega)
```

- **`run_omega_study(Lambda, Sigma, n, B = 200, methods, ...)`**
  Replicated study driver: simulates `B` datasets, fits each method to every
  one, and records per-replicate MSE and coverage against the truth.
```r
  study <- run_omega_study(
    Lambda, Sigma, n = 200, B = 100,
    methods = c("dl", "mgps"), nrun = 10000, burn = 5000
  )
```

- **`summarize_omega_study(study_df, metrics = NULL)`**
  Collapse the per-replicate output of `run_omega_study` into mean, median, and
  standard deviation of each metric, one row per method.
```r
  summarize_omega_study(study)
```

---

## Real-Data Diagnostics

- **`analyze_factor_fits(Y, fits, fit_labels = NULL, n_perm = 1000, plot = TRUE, side_by_side = FALSE)`**
  Compare residual correlation structure across multiple fits against a
  permutation null.
```r
  analyze_factor_fits(Y, fits = list(SSL = fit1, HS = fit2))
```

- **`score_correlation(Y, fit, label = "Model")`**
  Summarize residual–residual, factor–residual, and factor–factor correlations
  for one fit.
```r
  score_correlation(Y, fit, label = "SSL Model")
```

- **`bfm_convergence(fit)`**
  Compute R̂ and bulk/tail effective sample sizes for the loadings, residual
  variances, and linear predictors.
```r
  conv_df <- bfm_convergence(fit)
```

- **`lambda_by_sample(Y, fit)`**
  Assess loading sparsity and covariance-reconstruction error across posterior
  draws.
```r
  lambda_stats <- lambda_by_sample(Y, fit)
```

- **`residuals_by_sample(Y, fit, n_perm = 1000)`**
  Per-draw residual diagnostics: Shapiro–Wilk p-values, Wasserstein distances
  to the null, skewness, and kurtosis.
```r
  res_stats <- residuals_by_sample(Y, fit, n_perm = 500)
```

- **`summarize_fit_diagnostics(data_matrix, fits, n_perm = 1000, prob_seq = seq(0.1, 0.9, 0.1), null_sd = 0.02)`**
  Aggregate quantile-MSE and normality metrics across fits.
```r
  diag_df <- summarize_fit_diagnostics(Y, fits = list(SSL = fit1, HS = fit2))
```

- **`summarize_normality(mat)`**
  Column-wise Shapiro–Wilk tests; returns min and median p-values.
```r
  norm_stats <- summarize_normality(Y)
```

---

## Documentation & Vignettes

```r
help(package = "factorverse")
browseVignettes("factorverse")
```

---

## License

This project is licensed under the MIT License.
