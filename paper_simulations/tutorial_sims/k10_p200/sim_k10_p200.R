#!/usr/bin/env Rscript
#
# sim_k10_p200.R ── run the k10_p200 scenario of the simulation study.
#
# Since 0.2.0 this is a thin wrapper around the shared pipeline
# (paper_simulations/pipeline.R); it is equivalent to
#
#   Rscript run_all.R --full --scenario k10_p200 [options]
#
# and accepts the same options (--methods, --workers, --results-dir, ...).
# New fits go to results/v0.2.0/; the June fits in fits/ next to this script
# are the published v0.1.0 results and are never overwritten.

this <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
repo_root <- normalizePath(file.path(dirname(this), "..", "..", ".."))
source(file.path(repo_root, "paper_simulations", "pipeline.R"))
args <- commandArgs(trailingOnly = TRUE)
opts <- parse_args(c(args, "--scenario", "k10_p200"))
opts$full <- TRUE
pipeline_main(opts, repo_root,
              command = paste(c("Rscript paper_simulations/tutorial_sims/k10_p200/sim_k10_p200.R", args),
                              collapse = " "))
