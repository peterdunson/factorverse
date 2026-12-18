#!/usr/bin/env Rscript
#
# paper_simulations/rhat_check.R ── multi-chain convergence check.
#
# For each scenario, parameter set, and method, fits the first `rhat_reps`
# replicates (default 5) of the simulation design with `rhat_chains` chains
# (default 4) of the paper's length (16,000 iterations, 8,000 burn-in), and
# reports split R-hat over the unique entries of Omega (bfm_convergence():
# rank-normalized posterior::rhat, plus the classic split R-hat). The datasets
# are the same as in the main simulation: replicate b of set p uses data seed
# 42 + p * B + b with the scenario's B; the four chain seeds are drawn from
# the RNG stream right after the data are generated.
#
# Output: <results_dir>/rhat/<scenario>/<method>/set<k>.rds (one row per
# replicate), checkpointed per replicate like the main simulation. The summary
# table (rhat_summary.csv/.tex) is written by the table-building step.
#
# Usually run through run_all.R:
#   Rscript run_all.R --rhat --workers 4
# It can also be run on its own with the same options:
#   Rscript paper_simulations/rhat_check.R --workers 4 --scenario k1_p5

rhat_one <- function(sc, method, p_idx, b, B, opts, meta, params) {
   ds  <- data_seed(p_idx, b, B)
   dat <- factorverse::sim_data(params, sc$N, seed = ds)
   fit <- factorverse::run_rcpp_model(
      method = method, dat = dat, k0 = sc$K, chains = opts$rhat_chains,
      nrun = opts$nrun, burn = opts$burn, verbose = FALSE, save_rds = FALSE,
      keep_fit = FALSE, keep_posterior = TRUE, keep_Lambda_hat = FALSE,
      keep_scores = FALSE)
   t0 <- proc.time()[["elapsed"]]
   conv <- factorverse::bfm_convergence(fit)
   data.frame(scenario = sc$name, K = sc$K, P = sc$P, N = sc$N, B = B,
              nrun = opts$nrun, burn = opts$burn, method = method,
              param_set = p_idx, b = b, data_seed = ds,
              chains = opts$rhat_chains,
              chain_seeds = paste(fit$seeds, collapse = ";"),
              n_entries = nrow(conv),
              median_rhat = median(conv$rhat), max_rhat = max(conv$rhat),
              prop_rhat_gt_1.01 = mean(conv$rhat > 1.01),
              median_rhat_basic = median(conv$rhat_basic),
              max_rhat_basic = max(conv$rhat_basic),
              sampler_sec = sum(fit$time_sec),
              rhat_sec = proc.time()[["elapsed"]] - t0,
              commit = meta$commit, dirty = meta$dirty,
              factorverse = meta$factorverse, r_version = meta$r_version,
              stringsAsFactors = FALSE)
}

# Run (or resume) the R-hat check for one method in one scenario. All
# (set, replicate) pairs are farmed out together so that workers stay busy.
run_rhat_method <- function(sc, method, opts, meta, results_dir) {
   B <- scenario_B(sc, opts)
   reps <- seq_len(min(opts$rhat_reps, B))
   params <- scenario_params(sc)
   base <- file.path(results_dir, "rhat", sc$name, method)
   tasks <- list()
   for (p_idx in seq_along(params)) {
      set_file <- file.path(base, sprintf("set%d.rds", p_idx))
      if (file.exists(set_file)) next
      rep_dir <- file.path(base, sprintf("set%d_reps", p_idx))
      for (b in setdiff(reps, done_reps(rep_dir)))
         tasks[[length(tasks) + 1]] <- list(p_idx = p_idx, b = b, rep_dir = rep_dir)
   }
   tag <- sprintf("R-hat %s %s", sc$name, toupper(method))
   cat(sprintf("[%s] %s  %d fit(s) of %d chains to run on %d worker(s)\n",
               format(Sys.time(), "%H:%M:%S"), tag, length(tasks),
               opts$rhat_chains, opts$workers))
   failed <- run_tasks(tasks, function(t) {
      row <- rhat_one(sc, method, t$p_idx, t$b, B, opts, meta, params[[t$p_idx]])
      save_atomic(row, rep_file(t$rep_dir, t$b))
      cat(sprintf("  [%s set %d rep %d] median R-hat %.4f, max %.4f (sampler %.1fs, R-hat %.1fs)\n",
                  tag, t$p_idx, t$b, row$median_rhat, row$max_rhat, row$sampler_sec, row$rhat_sec))
   }, opts$workers)
   if (length(failed))
      stop(sprintf("%d R-hat fit(s) of %s failed; finished ones are saved. Rerun to resume.",
                   length(failed), tag), call. = FALSE)
   for (p_idx in seq_along(params)) {
      set_file <- file.path(base, sprintf("set%d.rds", p_idx))
      if (!file.exists(set_file))
         consolidate_set(file.path(base, sprintf("set%d_reps", p_idx)), set_file, length(reps))
   }
   invisible(TRUE)
}

run_rhat <- function(opts, meta, results_dir) {
   for (sc_name in opts$scenarios) {
      sc <- SCENARIOS[[sc_name]]
      for (m in scenario_methods(sc, opts, include_fa = FALSE))
         run_rhat_method(sc, m, opts, meta, results_dir)
   }
   invisible(TRUE)
}

# ── Standalone use ─────────────────────────────────────────────────────────
if (sys.nframe() == 0L) {
   this <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
   repo_root <- dirname(dirname(this))
   source(file.path(repo_root, "paper_simulations", "pipeline.R"))
   opts <- parse_args(commandArgs(trailingOnly = TRUE))
   opts$rhat <- TRUE; opts$full <- FALSE
   pipeline_main(opts, repo_root,
                 command = paste(c("Rscript paper_simulations/rhat_check.R",
                                   commandArgs(trailingOnly = TRUE)), collapse = " "))
}
