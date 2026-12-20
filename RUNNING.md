# Rerunning the simulation study (factorverse 0.2.0)

This is the procedure for regenerating every fit behind Tables 6–17, plus the
revision outputs (paired MSE differences, ESS SDs, R-hat check), on a clean
Apple silicon Mac. Commands are run from Terminal in the repository root
unless stated otherwise.

The June 2026 fits used for the first submission stay where they were
(`paper_simulations/tutorial_sims/k*/fits/`, tag `v0.1.0-june-fits`).
Nothing below overwrites them.

## 1. Toolchain (once per machine)

1. **Xcode Command Line Tools** (C/C++ compiler):

   ```sh
   xcode-select --install
   ```

2. **R 4.5.1** via [rig](https://github.com/r-lib/rig). It installs the
   CRAN build of R and can keep several versions side by side.

   ```sh
   brew install --cask rig      # or download the rig .pkg from its GitHub releases
   rig add 4.5.1
   rig default 4.5.1
   R --version                  # should report 4.5.1
   ```

3. **GNU Fortran 14.2** from CRAN
   (<https://mac.r-project.org/tools/>, `gfortran-14.2-universal.pkg`). It
   installs into `/opt/gfortran`. factorverse links against R's LAPACK and
   needs the Fortran runtime (`$(FLIBS)`).

4. **gettext** from CRAN's macOS library recipes:

   ```sh
   sudo Rscript -e 'source("https://mac.R-project.org/bin/install.R"); install.libs("gettext")'
   ```

   Some locked package versions have no current CRAN macOS binary, so renv
   builds them from source. data.table is one of them, and its source build
   needs `libintl.h`.

   **Do not install Homebrew's `libomp`.** If `/opt/homebrew/opt/libomp`
   exists, data.table's configure script compiles against it, and the result
   then fails to load ("symbol not found ... `___kmpc_dispatch_deinit`").

You do **not** need a `~/.R/Makevars`. Any existing one is ignored for this
project: `.Rprofile` sets `R_MAKEVARS_USER=/dev/null`, and the pipeline
installs factorverse with the same setting. The compiler flags come only from
`src/Makevars`:

* R's default optimization level (`-O2` on the CRAN build).
* No OpenMP. The samplers are single-threaded, and
  `-DARMA_DONT_USE_OPENMP` stops Armadillo from enabling its own threading.

`run_info.txt` records the exact compiler and flags of every run.

## 2. Get the code and restore the package library

```sh
git clone https://github.com/peterdunson/factorverse.git
cd factorverse
git checkout v0.2.0
Rscript -e 'renv::restore(prompt = FALSE)'
```

* Starting R in the repository root activates renv through `.Rprofile`. If
  renv is not installed yet, the bootstrap installs the version recorded in
  `renv.lock` (1.2.4).
* The restore installs the locked versions of the roughly 80 packages, and
  takes about 10 minutes when several have to be built from source.
* Afterwards, `renv::status()` may list some packages (knitr, ggplot2,
  testthat, ...) as "recorded but not used". That is expected with the
  explicit snapshot type and is harmless.

## 3. Check the installation

```sh
Rscript -e 'testthat::test_local()'
```

* This takes about 15 seconds.
* The expected result is `FAIL 0` with no skips.
* The tests compile the package from the checkout, so a passing run also
  confirms that the toolchain works.

## 4. Run the simulations

Each scenario is a separate command, so the scenarios can be started,
stopped and resumed independently. Use one terminal and run them one after
another (or in `tmux` / `screen`, since the large scenarios take hours):

```sh
Rscript run_all.R --full --scenario k1_p5    --workers N --no-tables
Rscript run_all.R --full --scenario k2_p10   --workers N --no-tables
Rscript run_all.R --full --scenario k5_p50   --workers N --no-tables
Rscript run_all.R --full --scenario k10_p200 --workers N --no-tables
```

Then run the multi-chain R-hat check: 4 chains on replicates 1–5 of every
scenario, set and method.

```sh
Rscript run_all.R --rhat --workers N --no-tables
```

`--scenario` also works with `--rhat`. For example, start with the small
scenarios:

```sh
Rscript run_all.R --rhat --scenario k1_p5,k2_p10,k5_p50 --workers N --no-tables
```

What these commands do:

* **Refuses a dirty checkout.** A `--full` or `--rhat` run will not start if
  tracked files have uncommitted changes. It also refuses to add fits from a
  different commit to an existing results directory.
* **Reinstalls factorverse.** Each run installs factorverse from the checkout
  into the renv library before it starts.
* **Writes `run_info.txt`.** Each run appends to `results/v0.2.0/run_info.txt`:
  * at the start: the commit, command, options, `sessionInfo()` and
    `Sys.info()`;
  * at the end: the finish time and status.
* **Saves every replicate.** Each replicate is written as soon as it finishes.
  When all replicates of a method and set are done, they are consolidated into
  a single `set<k>.rds`.

### Resuming

If a run is interrupted (Ctrl-C, sleep, power loss), rerun **the same
command**. It skips finished sets and replicates and carries on. The worker
count may differ between the two runs, because results do not depend on it
(only timings do).

### Choosing `--workers`

Each worker is a forked R process that runs one replicate at a time.

| Run | Peak memory per worker |
|---|---|
| (1,5), (2,10) | ~0.2 GB |
| (5,50) | ~0.5 GB |
| (10,200) | ~1.0 GB |
| R-hat check at (10,200): 4 chains in one worker | ~1.9 GB |

These were measured on the development Mac (peak RSS, `nrun = 16000`). Leave
about 4 GB for macOS and other applications. Suggested worker counts:

| RAM | (1,5) – (5,50) | (10,200) and `--rhat` |
|---|---|---|
| 8 GB  | 4 | 2 |
| 16 GB | number of performance cores | 4–6 |
| 32 GB or more | number of performance cores | number of performance cores |

To get the number of performance cores:

```sh
sysctl -n hw.perflevel0.physicalcpu
```

Using more workers than performance cores slows every fit down, because the
extra workers land on efficiency cores. Fewer workers never change the
results.

**Timings depend on the worker count.** Wall time and ESS/sec are measured
per fit, so they depend on how loaded the machine is. Keep the same
`--workers` for every method within a scenario, and avoid other heavy work
during the runs. Otherwise the efficiency tables compare methods under
different conditions.

### Expected run time

These estimates combine three measurements from the development Mac
(8-core Apple silicon, 8 GB):

* the June 2026 per-fit sampler times. MNL's are rescaled for the exact
  score update (0.2.0), timed against the old update on the same data
  (16000 iterations, one fit, N = 200):

  | Scenario | Old update | Exact update | Ratio |
  |---|---|---|---|
  | (1,5) | 0.4 s | 0.5 s | ×1.25 |
  | (2,10) | 1.1 s | 1.2 s | ×1.09 |
  | (5,50) | 11.4 s | 9.4 s | ×0.82 |
  | (10,200) | 135 s | 91 s | ×0.67 |

  The exact update computes each residual once instead of twice, so it is
  faster at larger K. The default `theta` update (two MH steps per factor
  and sweep) adds no measurable time: its second step costs about 0.02 s per
  fit at K = 10.
* the measured post-processing cost per fit (credible intervals for every
  unique entry of Omega, plus ESS on the first 20 or 10 replicates): about
  1 s at (5,50) and about 12 s at (10,200);
* about 9 ms per Omega entry for `posterior::rhat`.

With N workers the wall time is at best the total divided by N. That holds
only while N is at most the number of performance cores and RAM allows it.
A newer Mac should be faster.

| | Sequential | 4 workers | 8 workers |
|---|---|---|---|
| `--full` k1_p5    | ~0.4 h  | ~0.1 h  | < 0.1 h |
| `--full` k2_p10   | ~0.95 h | ~0.25 h | ~0.15 h |
| `--full` k5_p50   | ~7.5 h  | ~2 h    | ~1 h |
| `--full` k10_p200 | ~29 h   | ~7.5 h  | ~4 h |
| `--rhat` (all)    | ~11.5 h | ~3 h    | ~1.7 h |
| **Total**         | **~49 h** | **~13 h** | **~7 h** |

* **MNL is still the largest cost at (10,200):** about 10.7 of the 21
  sampler hours (16 of 26 with the old score update).
* **R-hat at (10,200):** about half of the R-hat time is `posterior::rhat`
  itself, about 3 minutes per 4-chain fit for the 20,100 unique entries of
  Omega.

## 5. Build the tables

```sh
Rscript run_all.R                # tables from results/v0.2.0/
Rscript run_all.R --ess-sd       # same, with SD columns in the efficiency tables
```

Table building only reads fits and never runs a sampler. To rebuild the
first-submission tables from the June fits (written to
`results/tables_v0.1.0/`):

```sh
Rscript run_all.R --results-dir paper_simulations/tutorial_sims
```

To compare new tables with the published numbers:

```sh
Rscript tools/compare_to_paper.R main-56.tex results/v0.2.0/tables
```

## 6. Where everything goes

```
results/v0.2.0/
  run_info.txt                                  one block per --full/--rhat run
  fits/<scenario>/<method>/set<k>.rds           one row per replicate: metrics,
                                                data/chain seeds, sampler time,
                                                commit, R and package versions
  fits/<scenario>/<method>/set<k>_reps/         per-replicate checkpoints
                                                (deleted once set<k>.rds exists)
  rhat/<scenario>/<method>/set<k>.rds           R-hat check, one row per replicate
  tables/table06_mse_k1_p5.{tex,csv} ... table17_time_k10_p200.{tex,csv}
  tables/paired_mse_diffs_all.csv               every method pair, with MCSEs
  tables/paired_mse_headline.{csv,tex}          the comparisons quoted in the paper
  tables/ess_sd.csv                             SD of ESS and ESS/sec over replicates
  tables/rhat_summary.{csv,tex}                 median/max split R-hat
  tables/session_info.txt
```

* **Size:** the whole directory is a few MB. The fits store summaries, not
  draws.
* **Git:** `results/v0.2.0/` is not ignored, so the new fits can be
  committed.

## 7. Short test run (minutes)

Before starting the long runs on a new machine, a small end-to-end run
checks the whole pipeline. It writes to a scratch directory and uses a
reduced design, which `run_info.txt` flags as a test run.

```sh
Rscript run_all.R --full --rhat --B 2 --nrun 400 --burn 200 --workers 2 \
    --results-dir /tmp/fv_smoke
ls /tmp/fv_smoke/tables
rm -rf /tmp/fv_smoke
```

## Reproducibility

* **Deterministic on one platform.** MSE, coverage and ESS are deterministic
  given the seeds on the platform recorded in `run_info.txt`.
* **May differ across platforms.** They may differ slightly with other BLAS
  libraries, compilers or CPU architectures: floating-point linear algebra
  can differ in the last bits, and MCMC chains amplify such differences.
* **Seeds.** Every Gamma draw uses R's RNG, so a given platform gives
  identical draws for identical seeds. Each fit stores its data seed
  (`42 + p_idx * B + b`) and chain seed, so any replicate can be refit on
  its own with `sim_replicate()`.
