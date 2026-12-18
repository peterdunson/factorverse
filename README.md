# factorverse

**Tools for Bayesian Factor Modeling via Rcpp**

---

## Installation

```r
# Requires the devtools package
devtools::install_github("peterdunson/factorverse")
```

The package compiles C++ via `Rcpp`/`RcppArmadillo`, so a C++17 toolchain must
be present before installing:

- **macOS** — Xcode command line tools (`xcode-select --install`)
- **Windows** — [Rtools](https://cran.r-project.org/bin/windows/Rtools/), matched to your R version
- **Linux** — `g++` (e.g. `build-essential` on Debian/Ubuntu)

No other system libraries are required.

---

## Reproducing the paper

This repository reproduces the simulation study (Tables 6–17) of
*Tutorial for Bayesian Factor Models*. **Step-by-step instructions for a
clean rerun are in [RUNNING.md](RUNNING.md).** In short:

```sh
git clone https://github.com/peterdunson/factorverse.git
cd factorverse
git checkout v0.2.0
Rscript -e 'renv::restore()'                 # pinned environment (renv.lock, R 4.5.1)
Rscript run_all.R --full --workers 4         # all simulations, resumable
Rscript run_all.R --rhat --workers 4         # 4-chain R-hat check
Rscript run_all.R                            # rebuild the tables from results/v0.2.0
Rscript run_all.R --help
```

New fits are written to `results/v0.2.0/`, one row per replicate, each
recording the git commit, package and R versions, data seed, chain seed and
sampler time. Runs are checkpointed per replicate and resume where they
stopped; `--workers N` parallelizes over replicates without changing any
result. Besides Tables 6–17 the table step writes paired MSE differences with
Monte Carlo standard errors, replicate-level SDs of ESS and ESS/sec, and an
R-hat summary.

### The published (v0.1.0) results

The tables in the first submission were built from fits made in June 2026,
before the BASS, MNL and DL sampler fixes listed in [NEWS.md](NEWS.md). Those
fits are kept unchanged under `paper_simulations/tutorial_sims/*/fits/` (tag
`v0.1.0-june-fits`), and their tables can still be rebuilt:

```sh
Rscript run_all.R --results-dir paper_simulations/tutorial_sims   # -> results/tables_v0.1.0/
```

### Seeds

Every dataset is drawn after

```r
set.seed(base_seed + p_idx * B + b)
```

with `base_seed = 42`, `p_idx` the parameter set (1–4), `B` the replicate count
for the scenario (200, or 100 for `K=10,P=200`), and `b` the replicate index.
The chain seed is then drawn from the RNG stream right after data generation.
Both depend only on the design position, not on execution order or the number
of workers. The `factanal` baseline uses the same datasets.

### What will and will not reproduce exactly

**MSE, coverage and ESS** are deterministic given the seeds on the recorded
platform (see `results/v0.2.0/run_info.txt`). They may differ slightly across
BLAS libraries, compilers, or CPU architectures: floating-point results of the
linear algebra can differ in the last bits, and MCMC chains amplify such
differences.

**Time and ESS/sec** depend on the hardware and on machine load, including
the number of parallel workers. Expect the same ordering of methods and the
same order of magnitude, not the same digits.

---

## Overview

`factorverse` fits Bayesian factor models with a range of shrinkage and
sparsity priors on the loading matrix, using Gibbs samplers implemented in C++
via `RcppArmadillo`. All methods share a single, consistent interface, so
switching priors is a one-word change. The package also ships simulation and
evaluation tools for studying covariance recovery, calibration, and
computational efficiency against a known truth, and diagnostics for real-data
fits.

Available methods: `"mgps"` (multiplicative gamma process shrinkage), `"ssl"`
(spike-and-slab LASSO), `"dl"` (Dirichlet–Laplace), `"hs"` (horseshoe),
`"bass"` (Bayesian structured sparsity), and `"mnl"` (mass-nonlocal score).

---

## Quickstart

```r
library(factorverse)

# 1. Build a block-sparse loading matrix and simulate data from it
Lambda <- sim_lambda(P = 12, K = 3, val = 1.2)
Sigma  <- diag(rep(0.3, 12))
Omega  <- tcrossprod(Lambda) + Sigma

dat <- sim_data(list(Lambda = Lambda, Sigma = Sigma, Omega = Omega),
                N = 300, seed = 42)

# 2. Fit a model (Dirichlet–Laplace prior)
fit <- fit_bfm(
  method = "dl", dat = dat, k0 = 3,
  chains = 1, nrun = 10000, burn = 5000,
  save_rds = FALSE, verbose = FALSE
)

# 3. Evaluate covariance recovery against the truth
omega_mse(fit, Omega)        # mean squared error of Omega-hat
omega_coverage(fit, Omega)   # 95% credible-interval coverage and width
```

To use your own data, replace `dat` with an `n × P` numeric matrix (rows are
observations, columns variables) and drop the truth-based evaluation in step
3, relying instead on the posterior summaries from the fit.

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

The returned object contains

- `$posterior`: the draws pooled over chains (loadings `Lambda`, scores `b`,
  residual variances `Sigma`, per-iteration factor count `K_samps`);
- `$Omega_hat`: the elementwise posterior mean of
  `Lambda Lambda^t + diag(Sigma)` over all draws. It is invariant to rotations
  and sign flips of the loadings, so it is the estimate to compare across
  chains and methods;
- `$Lambda_hat`: the posterior-mean loadings **of each chain** (a `P x K`
  matrix for one chain, a `P x K x chains` array otherwise). These are not
  rotation- or sign-aligned across chains;
- `$seeds` and `$time_sec`: the chain seeds and per-chain sampler times.

The chain seeds are drawn from your RNG stream, so `set.seed(1); fit_bfm(...)`
is reproducible, and fitting leaves your stream exactly where those draws left
it. Data are used as supplied (not centered or scaled) and must be complete.

---

## Simulation & Evaluation

Simulation designs use block-sparse loadings: each factor loads on a disjoint
block of `P/K` variables (`K = 1` reduces to a single dense loading vector).
The design and evaluation tools are built around this structure, letting you
reproduce the package's own simulation studies at any `(K, P, N)`, or build a
custom design.

- **`sim_lambda(P, K, val)`**
  Build a `P x K` block-sparse loading matrix with loading value `val`.
```r
  Lambda <- sim_lambda(P = 10, K = 2, val = 5)
```

- **`sim_params(P, K, lambdas = c(1, 5), sigma_equal, sigma_unequal)`**
  Build a list of parameter sets crossing loading magnitudes with residual
  variance structures (defaults reproduce the package's four-set design), each
  containing `Lambda`, `Sigma`, and the implied `Omega`.
```r
  param_sets <- sim_params(P = 10, K = 2)
  param_sets[[1]]$Omega
```

- **`sim_data(params, N, seed = NULL)`**
  Generate one dataset from a parameter set (an element of `sim_params()`, or
  any list with `Lambda`, `Sigma`, `Omega`).
```r
  dat <- sim_data(param_sets[[1]], N = 200, seed = 1)
```

- **`sim_fit(dat, method, k0, ...)`**
  Fit one dataset with one method, returning point estimates, credible
  intervals for `Omega`, wall-clock fit time, and (optionally) effective
  sample size (ESS). The draws of `Omega` are summarized one row at a time,
  so large runs never hold a full `P x P x ndraws` array in memory.
```r
  fit_info <- sim_fit(dat, method = "dl", k0 = 2, compute_ess = TRUE)
```

- **`sim_run(P, K, N = 200, B = 1, methods, ...)`**
  The full replicate-loop driver: builds the parameter sets, generates `B`
  datasets per set, fits every method to every dataset, and returns
  per-replicate recovery, coverage, and efficiency metrics. Reproduces any
  scenario from the package's simulation studies by setting `K`, `P`, `N`,
  and `B`; saves one `.rds` file per method as it completes if `out_dir` is
  supplied, so progress survives an interruption. Timing is recorded by
  default (`record_time = TRUE`); ESS is computed on the first `ess_reps`
  replicates of each parameter set (`ess_reps = 20` by default, set to `0` to
  disable).
```r
  study <- sim_run(
    P = 10, K = 2, N = 200, B = 100,
    methods = c("dl", "mgps"),
    nrun = 10000, burn = 5000
  )
```

- **`sim_summarize(results)`**
  Collapse the per-replicate output of `sim_run()` into the three summary
  tables used throughout the package's simulation results: `mse`
  (mean/median/SD), `coverage` (empirical coverage and interval width), and
  `efficiency` (mean fit time, mean ESS, and ESS per second).
```r
  tables <- sim_summarize(study)
  tables$mse
  tables$coverage
  tables$efficiency
```

- **`omega_mse(fits, Omega_true, method = c("posterior_mean", "plugin"))`**
  Mean squared error of the estimated covariance against the truth, for one
  already-fitted model or a list of fits. Reports error over all entries and
  split by diagonal/off-diagonal.
```r
  omega_mse(fit, Omega)
  omega_mse(list(DL = fit1, MGPS = fit2), Omega)
```

- **`omega_coverage(fits, Omega_true, level = 0.95)`**
  Empirical coverage and mean width of posterior credible intervals for the
  entries of `Omega`, split by diagonal (variances) and off-diagonal
  (covariances), for one already-fitted model or a list of fits.
```r
  omega_coverage(fit, Omega)
```

`omega_mse()`/`omega_coverage()` evaluate a model you've already fit, useful
for a one-off check against a validation truth. `sim_run()`/`sim_summarize()`
handle the full replicated-study workflow (many datasets, many methods, one
call) and are what the package's own simulation studies use.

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
  Split R̂ across chains for every unique entry of `Omega` (rank-normalized
  `posterior::rhat`, and the classic split R̂). Needs `chains >= 2`.
```r
  fit  <- fit_bfm("dl", Y, k0 = 3, chains = 4)
  conv <- bfm_convergence(fit)
  c(median = median(conv$rhat), max = max(conv$rhat))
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
