#!/usr/bin/env Rscript
#
# run_all.R ── single entry point for the simulation study of "Tutorial for
#              Bayesian Factor Models" (Tables 6-17 and the revision outputs).
#
# Usage
#   Rscript run_all.R [options]
#
#   With no options, rebuilds the tables from the fits in results/v0.2.0/.
#
#   --full                 Run the simulations (all six methods, plus the
#                          factanal baseline where estimable), then build the
#                          tables. Resumable: rerun the same command after an
#                          interruption and finished work is skipped.
#   --rhat                 Run the multi-chain R-hat check
#                          (paper_simulations/rhat_check.R): 4 chains on the
#                          first 5 replicates of every scenario, set and method.
#   --scenario S           k1_p5, k2_p10, k5_p50, k10_p200, or all (default);
#                          a comma-separated list also works.
#   --methods M            Comma-separated subset of mgps, ssl, dl, hs, bass,
#                          mnl, fa (default: all).
#   --workers N            Parallel worker processes (default 1). Results do
#                          not depend on N; wall-clock times do (see RUNNING.md).
#   --results-dir DIR      Where fits are written and read (default
#                          results/v0.2.0). The legacy June fits can be
#                          tabulated with --results-dir paper_simulations/tutorial_sims.
#   --tables-dir DIR       Where tables go (default <results-dir>/tables).
#   --ess-sd               Add replicate-level SD columns to the efficiency
#                          tables (the SDs are always written to ess_sd.csv).
#   --no-tables            Skip the table-building step.
#   --no-install           Do not reinstall factorverse from this checkout
#                          before a --full/--rhat run.
#   --allow-dirty          Allow --full/--rhat from a checkout with uncommitted
#                          changes to tracked files (for test runs only).
#   --B N, --nrun N, --burn N
#                          Override the design, for quick test runs only.
#   --rhat-reps N, --rhat-chains N
#                          Override the R-hat check (defaults 5 and 4).
#   --help                 Show this message.
#
# A --full or --rhat run refuses to start from a modified checkout, installs
# factorverse from the checkout (ignoring ~/.R/Makevars), and appends the
# commit, options, sessionInfo() and Sys.info() to <results-dir>/run_info.txt,
# plus the end time when it finishes.
#
# Outputs (under <results-dir>)
#   fits/<scenario>/<method>/set<k>.rds    one row per replicate, with commit,
#                                          versions, seeds and sampler time
#   rhat/<scenario>/<method>/set<k>.rds    R-hat check, one row per replicate
#   tables/table<NN>_<kind>_<scenario>.{tex,csv}   Tables 6-17
#   tables/paired_mse_diffs_all.csv, paired_mse_headline.{csv,tex}
#   tables/ess_sd.csv, rhat_summary.{csv,tex}, session_info.txt
#
# ── Seeds ───────────────────────────────────────────────────────────────────
# Each dataset is drawn after
#
#     set.seed(base_seed + p_idx * B + b)
#
# with base_seed = 42, p_idx the parameter set (1-4), B the replicate count for
# the scenario (200, or 100 for K=10/P=200), and b the replicate (1..B). The
# chain seed is then drawn from the RNG stream right after data generation
# (sample.int inside run_rcpp_model), and the chain runs after set.seed(chain
# seed). Both seeds therefore depend only on the design position, not on the
# execution order or the number of workers; both are stored with each fit.
# The factanal baseline uses the same datasets (same seeds and B).
#
# ── Reproducibility ─────────────────────────────────────────────────────────
# MSE, coverage and ESS values are deterministic given the seeds on the
# recorded platform (see run_info.txt). They may differ slightly across BLAS
# libraries, compilers, or CPU architectures, because floating-point results
# of the linear algebra can differ in the last bits and MCMC chains amplify
# such differences. Wall-clock time and ESS/sec depend on the hardware and on
# machine load (including the number of parallel workers).

repo_root <- local({
   args <- commandArgs(trailingOnly = FALSE)
   f <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
   for (i in seq_len(sys.nframe())) if (!is.null(o <- sys.frame(i)$ofile)) f <- o
   if (length(f) && nzchar(f[1])) dirname(normalizePath(f[1])) else getwd()
})

source(file.path(repo_root, "paper_simulations", "pipeline.R"))

args <- commandArgs(trailingOnly = TRUE)
opts <- tryCatch(parse_args(args), error = function(e) {
   message("Error: ", conditionMessage(e)); quit(status = 2)
})
if (opts$help) {
   hdr <- readLines(file.path(repo_root, "run_all.R"))
   cat(sub("^# ?", "", hdr[2:(which(grepl("^# Outputs", hdr))[1] - 1)]), sep = "\n")
   quit(status = 0)
}

pipeline_main(opts, repo_root,
              command = paste(c("Rscript run_all.R", args), collapse = " "))
