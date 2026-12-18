# factorverse 0.2.0

Revision release for the journal resubmission. Every simulation fit is
regenerated with this version; fits from 0.1.0 (tag `v0.1.0-june-fits`)
are kept, unchanged, under `paper_simulations/tutorial_sims/k*/fits/`.

## Sampler fixes since the June 2026 fits (af46b3b)

* **BASS**: corrected the full conditionals.
  * The sparse/dense indicator `z_k` now uses the correct marginal
    log-densities (sparse: `lgamma(a+1/2) - lgamma(a) + a log(delta) -
    (a+1/2) log(delta + lambda^2/2)`; dense: `+1/2 log(omega) -
    lambda^2 omega / 2`). The indicator probability is computed so that it
    cannot overflow.
  * The shape parameters for `delta` (`a+b`), `omega` (`c + P b` sparse,
    `c + P/2` dense), `rho` (`c+d`), `eta` (`e + K d`) and `gamma` (`e+f`)
    are corrected.
  * Dense factors redraw `delta` from its prior and set `theta = omega`.
* **MNL**: corrected the full conditionals.
  * The `phi` rate is `(df + tau lambda^2)/2`; it was `df/2 + tau lambda^2`.
  * `delta_h` uses `b2` for `h > 0`.
  * `theta` is updated with a Metropolis-Hastings step (Beta proposal)
    instead of an incorrect conjugate draw.
  * `psi` starts at 1.
  * The acceptance rate is returned as `theta_accept`.
* **DL**: fixed the GIG sampler.
  * The ratio-of-uniforms mode for `lambda < 1` had a sign error, so the
    draws of `phi` (and of `tau` when K = 1) came from the wrong
    distribution.
  * Small `omega` with `|lambda| < 1` now uses Hörmann-Leydold's
    sampler, and `chi`/`psi` are clamped away from zero.
* **All samplers**: every Gamma draw now goes through R's RNG
  (`R::rgamma`). Previously, starting values used `arma::randg`, which
  draws from `std::mt19937_64` and `std::gamma_distribution`, whose output
  differs between C++ standard libraries (libc++ on macOS, libstdc++ on
  Linux). This change alters the draws for MGPS, SSL, DL, HS and BASS
  relative to 0.1.0, even for the same seed.
* **Memory**: draws are stored with `K` columns (or `P` when `k0 = 0`
  turns on adaptation) instead of always `P`. At P = 200 this saves about
  2.5 GB per stored array. It does not change any draw.
* **Build**: `src/Makevars` fixes the compiler flags. OpenMP is off
  (`-DARMA_DONT_USE_OPENMP`), and the optimization level is R's default.
  No sampler uses OpenMP, but on macOS Armadillo used to enable its own
  internal OpenMP whenever `-fopenmp` came from a user `~/.R/Makevars`.

## Interface changes

* `run_rcpp_model()` / `fit_bfm()` return:
  * `Omega_hat`: the posterior mean of `Lambda Lambda' + Sigma` over all
    chains and draws, computed before thresholding.
  * `Lambda_hat`, now per chain: a P x K matrix for one chain, or a
    P x K x chains array. It is not rotation- or sign-aligned across
    chains, so do not average it.
  * `seeds`, `time_sec`, `chains` and `method`.
* The caller's RNG stream is restored after a fit. A fit uses exactly one
  `sample.int()` draw from it (the per-chain seeds), so code that follows
  a fit sees the same random numbers no matter which method was run.
* Argument validation:
  * `data` must be numeric, with no missing or infinite values.
  * `chains`, `nrun` and `burn` must be counts with `burn < nrun`.
  * `k0` must lie in `0..P`.
  * `method` must be one of the six samplers.
* New argument `keep_scores = TRUE`. `save_rds` now defaults to `FALSE`.
* MNL no longer returns its element-wise posterior median `Lambda_hat` or
  `b_hat`. It returns the posterior mean, like the other samplers.
* `bfm_convergence()` is rewritten. It returns the split rank-normalized
  R-hat (`posterior::rhat`), plus the classic split R-hat, for every
  unique entry of Omega, and needs at least 2 chains. `posterior` is a
  new dependency.
* New `sim_replicate()`: one replicate of the simulation study, with a
  fixed data seed (`base_seed + p_idx * B + b`) and its chain seed
  recorded. `sim_run()` and the paper pipeline use it.
* `sim_fit()` no longer forms the P x P x D array of Omega draws, so
  memory stays bounded at P = 200.

## Reproduction pipeline

* `run_all.R` is rewritten on top of `paper_simulations/pipeline.R`:
  * Options are passed explicitly.
  * Every replicate is checkpointed, so an interrupted run resumes.
  * `--workers N` runs replicates in parallel, and the results are
    identical for any N.
  * `--scenario` and `--methods` select what to run.
  * Every fit carries metadata (commit, version, seeds, timings).
  * A run refuses to start on a dirty tree and writes
    `run_info.txt`.
* New outputs: paired MSE differences with Monte Carlo SEs; standard
  deviations of ESS and ESS/sec; an R-hat check (`--rhat`: 4 chains,
  5 replicates per scenario and set, all methods).
* `factanal` uses the same datasets as the Bayesian methods. It is not
  run at (K, P) = (10, 200).
* Added a testthat suite and a complete `renv` setup (R 4.5.1).

## Known issue

* MNL's `Omega_hat` shrinks the off-diagonal entries toward zero. At
  K = 1, P = 5, N = 2000 it recovers about 0.30 for a true covariance of
  0.64, while the diagonal is accurate. The `theta` MH step accepts about
  2% of proposals. The accuracy test for this case is skipped with an
  explanation, pending a review of the MNL sampler.
