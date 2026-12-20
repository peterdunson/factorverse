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
  * The authors' reference code is at <https://github.com/y1jHuang/BFMAN>.
    The link in earlier versions (`y1jHuang/nonloc_sparse_bayes`) is dead.
    The history of that code, by commit date:
    * 15 Apr 2025: first commit, with the `Beta(1, 5)` prior for `theta`, a
      conjugate `theta` draw, `psi` fixed at 1, and a single random-walk MH
      step for each score;
    * 16 Jul 2025: `psi = 1/(3 theta)`;
    * 9 Aug 2026: MH step for `theta` in place of the conjugate draw;
    * 13 Dec 2026: exact joint update of `Z` and the scores (`eta`) in place
      of the single MH step.
  * Our exact score draw and the random-walk step for `theta` (both below)
    were derived independently. The score and `theta` updates match the
    authors' current ones in purpose: they target the same full conditionals.
  * The `phi` rate is `(df + tau lambda^2)/2`; it was `df/2 + tau lambda^2`.
  * `delta_h` uses `b2` for `h > 0`.
  * `theta` is updated with Metropolis-Hastings steps instead of an
    incorrect conjugate draw. Each sweep makes two:
    * first, an independence step with the `Beta(a + n1, b + n - n1)`
      proposal, the same step as in the authors' code since 9 Aug 2026;
    * then a random-walk step on `logit(theta)`, whose step size is tuned
      during burn-in towards 44% acceptance and then fixed.
    * With the first step alone, `theta` could get stuck when the loadings
      are large relative to the noise. On parameter set 3 (`lambda = 5`,
      `Sigma = I`) about half of the chains accepted no proposal at all,
      which left `Lambda` about `1/sqrt(2)` too small. At (K, P) = (1, 5)
      the estimated covariances were 0.80 of the truth, with split R-hat
      about 1.5. With both steps the ratio is 0.97 and R-hat about 1.005
      (the sample covariance gives 1.00).
    * On one-factor Gaussian data (N = 2000) the effective sample size of
      `theta` is 764 per 8000 draws with both steps, against 644 (Beta step
      only) and 349 (random walk only).
    * Each step alone remains available as an internal option.
  * `psi` starts at 1.
  * `theta_accept` is returned: the share of post-burn-in sweeps in which
    `theta` moved, per factor.
  * **The score update is now exact.** For each (i, k), `Z_ik` is drawn with
    `b_ik` integrated out (unchanged), and `b_ik` is then drawn exactly from
    its full conditional `x^2 exp(-a (x + d/a)^2)`, by rejection sampling
    with acceptance rate 1/2.
    * Version 0.1.0 followed the authors' code as it was before 13 Dec 2026
      and made a single random-walk MH proposal from the previous `b_ik`,
      after drawing all of `Z`. Once `b_ik` has been integrated out
      to draw `Z_ik`, that is not a valid MCMC update. When `Z_ik` switches
      from 0 to 1 the chain starts at `b = 0`, where the target density is
      essentially zero, so the first proposal is accepted almost surely and
      newly active scores are pure noise.
    * The old update shrank the estimated covariances by about half. On
      one-factor Gaussian data (`Lambda = 0.8`, `Sigma = 0.5 I`, N = 2000)
      it recovered about 0.32 for a true covariance of 0.64; the exact
      update recovers about 0.65. On data simulated from the MNL model
      itself it recovered 0.45, against 0.65 with the exact update.
    * The acceptance rate of the Beta step for `theta` rises from about 2%
      to 60-70%.
    * The single MH step remains available for comparison as an internal
      option. The diagnostics are in `paper_simulations/diagnostics/`.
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
* The draws are stored only once.
  * With `keep_posterior = TRUE` (the default) they are pooled in
    `$posterior`, and each `$fit[[c]]` keeps only that chain's
    `Lambda_hat` and the method-specific output (`theta_accept`,
    `Theta_samps`, `Z_samps`, `Pi_samps`).
  * The per-chain copies of `Lambda_samps`, `b_samps`, `Sigma_samps` and
    `K_samps` are returned in `$fit` only when `keep_posterior = FALSE`.
  * Chain `c` is draws `((c-1)*S + 1):(c*S)` of `$posterior`.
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

* On parameter set 3 (`lambda = 5`, `Sigma = I`) at (K, P) = (2, 10), MNL
  chains of 16000 iterations can still disagree about individual entries of
  Omega. Over 50 groups of 4 chains the median split R-hat averages 1.17 and
  the largest 1.38.
  * This is not the stuck `theta` described above, which moves in at least 84%
    of sweeps in every chain. The cause has not been identified.
  * The covariances are still recovered on average (0.98 of the truth; the
    sample covariance gives 0.99).
  * The internal rescaling move (`rescale`) does not remove it, and is not
    the default. See `paper_simulations/diagnostics/`.
