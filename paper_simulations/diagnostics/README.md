# MNL sampler diagnostics

These scripts document how the MNL sampler was checked and changed for
factorverse 0.2.0. They are not part of the paper's simulation study
(`run_all.R`) and never write to `results/`.

They use internal options of `factorverse:::linearMNL_cpp`, none of which
`fit_bfm()` exposes:

| Option | Values |
|---|---|
| `b_update` | `"exact"` (default) or `"mh1"` (a single MH proposal, as in the authors' code before 13 Dec 2026) |
| `theta_update` | `"both"` (default: the Beta step, then the logit step), `"beta"` (independence MH only, as in the authors' code since 9 Aug 2026) or `"logit"` (random walk on logit(theta) only) |
| `rescale` | `FALSE` (default) or `TRUE` |
| `diagnostics` | `TRUE` returns the theta draws, the fraction of nonzero scores, and acceptance rates (per theta step) |

The scripts other than `theta_update_check.R` and `mnl_rv_check.R` set
`theta_update` explicitly to `"beta"` or `"logit"`, so their results do not
depend on the default.

## Running

Run the scripts from the repository root, with factorverse installed from
this checkout. With the renv library active, install it like this:

```sh
Rscript -e 'install.packages(".", repos = NULL, type = "source")'
Rscript paper_simulations/diagnostics/validate_exact.R  --workers 4
Rscript paper_simulations/diagnostics/mnl_experiments.R --workers 4
Rscript paper_simulations/diagnostics/mnl_kgt1.R        --workers 4
Rscript paper_simulations/diagnostics/set3_long.R       --workers 4
Rscript paper_simulations/diagnostics/rescale_check.R   --workers 4
Rscript paper_simulations/diagnostics/theta_update_check.R --workers 4
Rscript paper_simulations/diagnostics/mnl_rv_check.R    --workers 4
```

* Each script prints its summary and writes CSV files to
  `paper_simulations/diagnostics/output/`. Use `--out DIR` to write
  elsewhere.
* `common.R` holds the shared setup. It stops with instructions if the
  installed package lacks the internal options.
* The data are either generated in the script or are the paper's own
  datasets (`sim_data()` with the pipeline's seeds `42 + p_idx * B + b`).

Approximate run times with 4 workers on an 8-core Apple silicon Mac:

| Script | Time |
|---|---|
| `validate_exact.R` | 5 s |
| `mnl_experiments.R` | 2 min |
| `mnl_kgt1.R` | 1.5 min |
| `set3_long.R` | 1 min |
| `rescale_check.R` | 5 min |
| `theta_update_check.R` | 8 min |
| `mnl_rv_check.R` | 8 min |

## What each script shows

| Script | Question |
|---|---|
| `validate_exact.R` | Does the exact draw of a score given Z = 1 follow its target, `x^2 exp(-a (x + d/a)^2)`? It runs KS tests of 1e5 draws against the numerically normalized density at 8 values of (a, d), and checks that the p-values of 40 replicates are uniform. |
| `mnl_experiments.R` | Is MNL's covariance shrinkage a sampler error or misspecification? K = 1, P = 5, N = 2000 and 200. Data with Gaussian scores and data from the MNL model itself. Score update `"mh1"` vs `"exact"`, theta update `"beta"` vs `"logit"`. 11 datasets per cell. |
| `mnl_kgt1.R` | Does the exact update fix K > 1? `"mh1"` vs `"exact"` vs MGPS on the paper's (2, 10) and (5, 50) data, parameter sets 1 and 3. |
| `set3_long.R` | Convergence with chain length (16k, 64k, 256k) on the paper's (1, 5) set 3 data, comparing the two halves of each chain. |
| `rescale_check.R` | Does the rescaling move preserve the posterior (invariance at set 1)? Does it, or the logit theta update, fix mixing on set 3? |
| `theta_update_check.R` | Is `"both"` at least as good as `"logit"` on set 3 (4 chains per fit at 16k and 64k, then 40 chains per dataset at 16k)? How do the three theta updates compare on K = 1 Gaussian data, N = 2000? |
| `mnl_rv_check.R` | Scenarios 1 and 2 of Huang, Zorzetto and De Vito (arXiv:2412.00304v2, Tables 1 and 2), 50 replicates: RV coefficients of Lambda Lambda' and eta eta', and theta, for `"exact"`, `"mh1"` and MGPS. |

## Why RV is not enough

The RV coefficient does not change when a matrix is multiplied by a positive
constant: RV(cA, B) = RV(A, B) for any c > 0. An estimate of Lambda Lambda'
that is half its true size everywhere therefore has the same RV as a correct
one, so RV does not detect the shrinkage caused by `"mh1"`. The relevant check
is covariance recovery: compare the estimated covariances (the off-diagonal
entries of Omega = Lambda Lambda' + Sigma) with their true values. In
`output/mnl_rv_check.csv`, `cov_ratio` is the regression slope of the estimated
on the true covariances (1 = recovered).

## Findings (December 2026)

* **The score update was a sampler error.** The old update of a score
  given Z = 1 (also the authors' until 13 Dec 2026) is one random-walk MH
  proposal from the previous value, made after Z was redrawn with the score
  integrated out. That is not a valid
  MCMC step: a score switching from Z = 0 to 1 starts at 0 and receives an
  N(0, 1) value unrelated to the data.
  * It shrank the covariances by about half on Gaussian data: 0.32 against
    0.65 with the exact update, over 10 datasets at N = 2000.
  * It also failed on data from the MNL model itself: 0.45 against 0.65.
* **The exact update is now the default.**
* **On parameter set 3 (lambda = 5), chains can get stuck in theta.** The
  independence Beta proposal for theta sometimes accepts nothing for the
  whole run. The scale of the scores then stays fixed, and Lambda is about
  1/sqrt(2) too small.
  * The rescaling move does not help, because it leaves theta unchanged.
  * The random-walk theta update on the logit scale (`theta_update = "logit"`)
    removes the problem. See `rescale_check.R` for the comparison.
* **The default now makes both theta steps per sweep** (`"both"`).
  See `theta_update_check.R`.
  * On set 3 no chain gets stuck, and the Beta step accepts about 78% of its
    proposals once the logit step has moved theta out of the stuck state.
  * Against `"logit"` on set 3, theta ESS is about 20% higher. The Omega ratio,
    Omega ESS and R-hat do not differ beyond Monte Carlo error.
  * On K = 1 Gaussian data, theta ESS is 764 (`"both"`), 644 (`"beta"`) and 349
    (`"logit"`). Omega ESS is about the same for all three (1990, 2045, 1884).
* **At (2, 10) on set 3, R-hat stays above 1.1 at 16k iterations** for both
  `"logit"` and `"both"` (median over entries about 1.2). No chain is
  stuck in theta there; these scripts do not identify the cause.
* **The RV coefficient does not show the score-update error.**
  See `mnl_rv_check.R`.
  * RV ignores scale. On Huang et al.'s Scenarios 1 and 2, `"exact"` and
    `"mh1"` have nearly the same RV, but `"mh1"` recovers covariances at 0.51
    and 0.49 of their true size (`"exact"`: 0.94 and 0.92).
  * `"mh1"` also underestimates theta by about a third. `"exact"` recovers it.
  * In Scenario 2 a perfect fit would reach only about 0.97 for both RVs,
    because the data fix psi = 0.5 while the model sets psi = 1/(3 theta).
  * `"exact"` chains end more often in a solution whose factors do not match
    the true ones (11 and 17 of 50 fits, against 1 and 8 for `"mh1"`). The
    covariances are not affected much, but individual factors and theta are.
