# paper_simulations/pipeline.R ── shared code for the simulation rerun.
#
# Sourced by run_all.R, paper_simulations/rhat_check.R,
# paper_simulations/tutorial_sims/factanal_sim.R and the per-scenario
# wrappers sim_k*_p*.R. It defines:
#   * the design (SCENARIOS, METHODS, seeds),
#   * command-line parsing shared by those scripts,
#   * provenance (git commit, dirty check, run_info.txt, package install),
#   * the checkpointed, optionally parallel replicate runner,
#   * the table builders (Tables 6-17, paired MSE differences, ESS SDs,
#     R-hat summary).
#
# Seeds. Replicate b of parameter set p in a scenario with B replicates per
# set uses data seed  base_seed + p * B + b  (base_seed = 42). The chain seed
# is then drawn from the RNG stream right after the data are generated
# (sample.int inside run_rcpp_model), so it too is fixed by the design
# position. Each replicate sets its own seed, so results do not depend on the
# order in which replicates run or on the number of parallel workers.

# ── Design ─────────────────────────────────────────────────────────────────
BASE_SEED <- 42
METHODS   <- c("mgps", "ssl", "dl", "hs", "bass", "mnl")
LABELS    <- c(mgps = "MGPS", ssl = "SSL", dl = "DL", hs = "HS",
               bass = "BASS", mnl = "MNL", fa = "FA")

SCENARIOS <- list(
   k1_p5    = list(name = "k1_p5",    K = 1,  P = 5,   N = 200, B = 200,
                   ess_reps = 20, ess_subsample = NULL, fa = TRUE,
                   tables = c(mse = 6,  cov = 7,  time = 8)),
   k2_p10   = list(name = "k2_p10",   K = 2,  P = 10,  N = 200, B = 200,
                   ess_reps = 20, ess_subsample = NULL, fa = TRUE,
                   tables = c(mse = 9,  cov = 10, time = 11)),
   k5_p50   = list(name = "k5_p50",   K = 5,  P = 50,  N = 200, B = 200,
                   ess_reps = 20, ess_subsample = NULL, fa = TRUE,
                   tables = c(mse = 12, cov = 13, time = 14)),
   # factanal is not estimable at P = N = 200, so no FA baseline here.
   k10_p200 = list(name = "k10_p200", K = 10, P = 200, N = 200, B = 100,
                   ess_reps = 10, ess_subsample = 500, fa = FALSE,
                   tables = c(mse = 15, cov = 16, time = 17),
                   dec = list(mse = 3))
)

NRUN_DEFAULT <- 16000
BURN_DEFAULT <- 8000
RHAT_REPS_DEFAULT   <- 5
RHAT_CHAINS_DEFAULT <- 4

# Parameter sets of a scenario (identical to the original per-scenario
# scripts: lambda in {1, 5} x residual variances {equal, unequal}).
scenario_params <- function(sc) factorverse::sim_params(P = sc$P, K = sc$K)

data_seed <- function(p_idx, b, B, base_seed = BASE_SEED) base_seed + p_idx * B + b


# ── Command line ───────────────────────────────────────────────────────────
DEFAULT_OPTS <- list(
   full = FALSE, rhat = FALSE, tables = TRUE,
   scenario = "all", methods = NULL, workers = 1L,
   results_dir = NULL, tables_dir = NULL,
   ess_sd = FALSE, allow_dirty = FALSE, allow_mixed_commits = FALSE,
   install = TRUE,
   B = NULL, nrun = NRUN_DEFAULT, burn = BURN_DEFAULT,
   rhat_reps = RHAT_REPS_DEFAULT, rhat_chains = RHAT_CHAINS_DEFAULT,
   help = FALSE)

parse_args <- function(args, defaults = DEFAULT_OPTS) {
   o <- defaults
   flags <- c("--full" = "full", "--rhat" = "rhat", "--ess-sd" = "ess_sd",
              "--allow-dirty" = "allow_dirty",
              "--allow-mixed-commits" = "allow_mixed_commits",
              "--help" = "help", "-h" = "help")
   negs  <- c("--no-tables" = "tables", "--no-install" = "install")
   vals  <- c("--scenario" = "scenario", "--methods" = "methods",
              "--workers" = "workers", "--results-dir" = "results_dir",
              "--tables-dir" = "tables_dir", "--B" = "B", "--nrun" = "nrun",
              "--burn" = "burn", "--rhat-reps" = "rhat_reps",
              "--rhat-chains" = "rhat_chains")
   i <- 1L
   while (i <= length(args)) {
      a <- args[i]; v <- NULL
      if (grepl("=", a, fixed = TRUE)) { v <- sub("^[^=]*=", "", a); a <- sub("=.*$", "", a) }
      if (a %in% names(flags)) { o[[flags[[a]]]] <- TRUE
      } else if (a %in% names(negs)) { o[[negs[[a]]]] <- FALSE
      } else if (a %in% names(vals)) {
         if (is.null(v)) { i <- i + 1L
            if (i > length(args)) stop(sprintf("Option %s needs a value.", a), call. = FALSE)
            v <- args[i] }
         o[[vals[[a]]]] <- v
      } else stop(sprintf("Unknown option '%s'. See --help.", a), call. = FALSE)
      i <- i + 1L
   }
   num <- function(x, nm) {
      if (is.null(x)) return(NULL)
      y <- suppressWarnings(as.integer(x))
      if (is.na(y) || y < 1) stop(sprintf("--%s must be a positive integer.", nm), call. = FALSE)
      y
   }
   o$workers <- num(o$workers, "workers"); o$B <- num(o$B, "B")
   o$nrun <- num(o$nrun, "nrun"); o$burn <- num(o$burn, "burn")
   o$rhat_reps <- num(o$rhat_reps, "rhat-reps"); o$rhat_chains <- num(o$rhat_chains, "rhat-chains")
   if (o$burn >= o$nrun) stop("--burn must be less than --nrun.", call. = FALSE)
   if (o$rhat_chains < 2) stop("--rhat-chains must be at least 2.", call. = FALSE)
   sc <- strsplit(o$scenario, ",", fixed = TRUE)[[1]]
   if (identical(sc, "all")) sc <- names(SCENARIOS)
   bad <- setdiff(sc, names(SCENARIOS))
   if (length(bad)) stop(sprintf("Unknown --scenario %s. Use one of: %s, all.",
                                 paste(bad, collapse = ","),
                                 paste(names(SCENARIOS), collapse = ", ")), call. = FALSE)
   o$scenarios <- sc
   if (!is.null(o$methods)) {
      m <- tolower(strsplit(o$methods, ",", fixed = TRUE)[[1]])
      if (identical(m, "all")) m <- NULL
      bad <- setdiff(m, c(METHODS, "fa"))
      if (length(bad)) stop(sprintf("Unknown --methods %s. Use: %s, fa, all.",
                                    paste(bad, collapse = ","),
                                    paste(METHODS, collapse = ", ")), call. = FALSE)
      o$methods <- m
   }
   o
}

# Methods to run in a scenario: the requested ones (default all six plus FA
# where FA is part of the design).
scenario_methods <- function(sc, opts, include_fa = TRUE) {
   m <- if (is.null(opts$methods)) c(METHODS, if (include_fa && sc$fa) "fa") else opts$methods
   if (!sc$fa) m <- setdiff(m, "fa")
   if (!include_fa) m <- setdiff(m, "fa")
   m
}

# Effective design values for a scenario, honoring the test overrides.
scenario_B <- function(sc, opts) if (is.null(opts$B)) sc$B else opts$B
design_is_default <- function(opts)
   is.null(opts$B) && opts$nrun == NRUN_DEFAULT && opts$burn == BURN_DEFAULT


# ── Provenance ─────────────────────────────────────────────────────────────
git_info <- function(repo_root) {
   run <- function(...) tryCatch(
      suppressWarnings(system2("git", c("-C", shQuote(repo_root), ...),
                               stdout = TRUE, stderr = TRUE)),
      error = function(e) character())
   commit <- run("rev-parse", "HEAD")
   if (!length(commit) || !is.null(attr(commit, "status")))
      return(list(commit = "unknown", dirty = NA, status = character(), describe = ""))
   status <- run("status", "--porcelain", "--untracked-files=no")
   desc <- run("describe", "--tags", "--always", "--dirty")
   list(commit = commit[1], dirty = length(status) > 0, status = status,
        describe = if (length(desc)) desc[1] else "")
}

# Refuse to run from a modified checkout (tracked files only: untracked files,
# such as results written during an earlier part of the run, do not count).
check_clean <- function(gi, opts) {
   if (opts$allow_dirty) return(invisible(TRUE))
   if (identical(gi$commit, "unknown"))
      stop("Not a git checkout, so the commit cannot be recorded. Run from a ",
           "clone (git checkout v0.2.0), or pass --allow-dirty for a test run.",
           call. = FALSE)
   if (isTRUE(gi$dirty))
      stop("The git working tree has uncommitted changes to tracked files:\n  ",
           paste(gi$status, collapse = "\n  "),
           "\nCommit or stash them so the results can be tied to one commit ",
           "(or pass --allow-dirty for a test run).", call. = FALSE)
   invisible(TRUE)
}

# Every --full/--rhat invocation on one results directory must use the same
# commit; a resume from a different commit would mix code versions.
check_same_commit <- function(results_dir, gi, opts) {
   f <- file.path(results_dir, "run_info.txt")
   if (!file.exists(f) || opts$allow_mixed_commits) return(invisible(TRUE))
   prev <- unique(sub("^commit: *([^ ]+).*$", "\\1",
                      grep("^commit: ", readLines(f), value = TRUE)))
   prev <- setdiff(prev, gi$commit)
   if (length(prev))
      stop(sprintf(paste("%s was started from commit %s but this checkout is %s.",
                         "Resume from the same commit, use a new --results-dir,",
                         "or pass --allow-mixed-commits."),
                   results_dir, paste(prev, collapse = ", "), gi$commit), call. = FALSE)
   invisible(TRUE)
}

# Install the package from this checkout, ignoring ~/.R/Makevars, so the run
# uses exactly the code (and compiler flags in src/Makevars) of this commit.
install_from_checkout <- function(repo_root) {
   cat("Installing factorverse from this checkout (R_MAKEVARS_USER=/dev/null) ...\n")
   rbin <- file.path(R.home("bin"), "R")
   lib  <- .libPaths()[1]
   out <- system2(rbin, c("CMD", "INSTALL", "--preclean", "--no-multiarch",
                          paste0("--library=", shQuote(lib)), shQuote(repo_root)),
                  stdout = TRUE, stderr = TRUE,
                  env = c("R_MAKEVARS_USER=/dev/null"))
   st <- attr(out, "status")
   if (!is.null(st) && st != 0) {
      cat(tail(out, 40), sep = "\n")
      stop("Installing factorverse from the checkout failed.", call. = FALSE)
   }
   invisible(lib)
}

load_factorverse <- function(repo_root) {
   suppressPackageStartupMessages(library(factorverse))
   want <- unname(read.dcf(file.path(repo_root, "DESCRIPTION"), fields = "Version")[1, 1])
   have <- as.character(utils::packageVersion("factorverse"))
   if (!identical(want, have))
      stop(sprintf("Installed factorverse is %s but this checkout is %s. Run without --no-install.",
                   have, want), call. = FALSE)
   invisible(have)
}

run_meta <- function(gi) {
   list(commit = gi$commit, dirty = isTRUE(gi$dirty),
        factorverse = as.character(utils::packageVersion("factorverse")),
        r_version = R.version.string)
}

write_run_info_start <- function(results_dir, gi, opts, command, what) {
   dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
   f <- file.path(results_dir, "run_info.txt")
   mk <- path.expand("~/.R/Makevars")
   si <- Sys.info()
   lines <- c(
      sprintf("==== run started %s (%s) ====", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), what),
      sprintf("commit: %s (dirty: %s; describe: %s)", gi$commit,
              if (isTRUE(gi$dirty)) "YES" else "no", gi$describe),
      if (isTRUE(gi$dirty)) paste("  modified:", gi$status),
      sprintf("factorverse: %s, installed from this checkout: %s",
              as.character(utils::packageVersion("factorverse")),
              if (opts$install) "yes" else "no (--no-install)"),
      sprintf("command: %s", command),
      sprintf("options: scenarios=%s methods=%s workers=%d results_dir=%s B=%s nrun=%d burn=%d rhat_reps=%d rhat_chains=%d allow_dirty=%s",
              paste(opts$scenarios, collapse = ","),
              if (is.null(opts$methods)) "all" else paste(opts$methods, collapse = ","),
              opts$workers, results_dir, if (is.null(opts$B)) "design" else opts$B,
              opts$nrun, opts$burn, opts$rhat_reps, opts$rhat_chains, opts$allow_dirty),
      if (!design_is_default(opts)) "NOTE: B/nrun/burn differ from the paper's design (test run).",
      sprintf("~/.R/Makevars: %s (ignored for the install: R_MAKEVARS_USER=/dev/null)",
              if (file.exists(mk)) "present" else "absent"),
      "Sys.info():", paste0("  ", names(si), ": ", si),
      sprintf("CPU cores: %s", parallel::detectCores()),
      "sessionInfo():", paste0("  ", utils::capture.output(utils::sessionInfo())), "")
   cat(lines, file = f, sep = "\n", append = TRUE)
   invisible(f)
}

write_run_info_end <- function(results_dir, status = "complete") {
   cat(sprintf("==== run finished %s (status: %s) ====\n\n",
               format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), status),
       file = file.path(results_dir, "run_info.txt"), append = TRUE)
}


# ── Checkpointed, parallel task runner ─────────────────────────────────────
save_atomic <- function(obj, path) {
   dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
   tmp <- paste0(path, ".tmp", Sys.getpid())
   saveRDS(obj, tmp)
   if (!file.rename(tmp, path)) stop("could not write ", path, call. = FALSE)
   invisible(path)
}

# Run fun(task) for each task, on `workers` forked processes. Each task saves
# its own output, so completed work survives a crash. Returns the indices of
# failed tasks (with their error messages printed).
run_tasks <- function(tasks, fun, workers) {
   if (!length(tasks)) return(integer())
   wrap <- function(t) tryCatch({ fun(t); TRUE },
                                error = function(e) conditionMessage(e))
   res <- if (workers > 1L && .Platform$OS.type == "unix") {
      parallel::mclapply(tasks, wrap, mc.cores = workers,
                         mc.preschedule = FALSE, mc.set.seed = FALSE)
   } else lapply(tasks, wrap)
   failed <- which(!vapply(res, isTRUE, logical(1)))
   for (i in failed) cat(sprintf("  FAILED task %d: %s\n", i, as.character(res[[i]])[1]))
   failed
}

rep_file <- function(dir, b) file.path(dir, sprintf("rep_%04d.rds", b))
done_reps <- function(dir) {
   f <- list.files(dir, pattern = "^rep_[0-9]+\\.rds$")
   as.integer(sub("^rep_([0-9]+)\\.rds$", "\\1", f))
}

# Combine a finished set's replicate files into one set file.
consolidate_set <- function(rep_dir, set_file, B) {
   reps <- done_reps(rep_dir)
   if (!all(seq_len(B) %in% reps)) return(FALSE)
   d <- do.call(rbind, lapply(seq_len(B), function(b) readRDS(rep_file(rep_dir, b))))
   rownames(d) <- NULL
   save_atomic(d, set_file)
   unlink(rep_dir, recursive = TRUE)
   TRUE
}


# ── One replicate of the main simulation ───────────────────────────────────
fit_factanal <- function(dat, K) {
   P <- ncol(dat)
   sds <- apply(dat, 2, stats::sd)
   fa <- tryCatch(stats::factanal(x = dat, factors = K, rotation = "none",
                                  scores = "none"),
                  error = function(e) NULL)
   if (is.null(fa)) return(list(Omega_hat = matrix(NA_real_, P, P), ok = FALSE))
   # factanal works on the correlation scale; return to the data scale
   L   <- matrix(as.numeric(fa$loadings), nrow = P, ncol = K) * sds
   Sig <- as.numeric(fa$uniquenesses) * sds^2
   list(Omega_hat = tcrossprod(L) + diag(Sig, nrow = P), ok = TRUE)
}

one_replicate <- function(sc, method, p_idx, b, B, opts, meta, params) {
   t0 <- proc.time()[["elapsed"]]
   if (method == "fa") {
      ds  <- data_seed(p_idx, b, B)
      dat <- factorverse::sim_data(params, sc$N, seed = ds)
      res <- fit_factanal(dat, sc$K)
      row <- data.frame(param_set = p_idx, b = b, method = "fa",
                        data_seed = ds, chain_seed = NA_integer_,
                        mse_Omega = if (res$ok) mean((res$Omega_hat - params$Omega)^2) else NA_real_,
                        converged = res$ok, time_sec = NA_real_,
                        stringsAsFactors = FALSE)
   } else {
      row <- factorverse::sim_replicate(
         params, method = method, k0 = sc$K, N = sc$N, p_idx = p_idx, b = b,
         B = B, base_seed = BASE_SEED, nrun = opts$nrun, burn = opts$burn,
         compute_ess = b <= sc$ess_reps, ess_subsample = sc$ess_subsample)
   }
   cbind(data.frame(scenario = sc$name, K = sc$K, P = sc$P, N = sc$N, B = B,
                    nrun = opts$nrun, burn = opts$burn,
                    stringsAsFactors = FALSE),
         row,
         data.frame(total_sec = proc.time()[["elapsed"]] - t0,
                    commit = meta$commit, dirty = meta$dirty,
                    factorverse = meta$factorverse, r_version = meta$r_version,
                    stringsAsFactors = FALSE))
}

fits_dir <- function(results_dir, sc, method) file.path(results_dir, "fits", sc$name, method)

# Run (or resume) every set of one method in one scenario.
run_method <- function(sc, method, opts, meta, results_dir) {
   B <- scenario_B(sc, opts)
   params <- scenario_params(sc)
   base <- fits_dir(results_dir, sc, method)
   for (p_idx in seq_along(params)) {
      set_file <- file.path(base, sprintf("set%d.rds", p_idx))
      rep_dir  <- file.path(base, sprintf("set%d_reps", p_idx))
      tag <- sprintf("%s %s set %d", sc$name, toupper(method), p_idx)
      if (file.exists(set_file)) { cat(sprintf("[%s] done, skipping\n", tag)); next }
      todo <- setdiff(seq_len(B), done_reps(rep_dir))
      cat(sprintf("[%s] %s  %d of %d replicates to run on %d worker(s)\n",
                  format(Sys.time(), "%H:%M:%S"), tag, length(todo), B, opts$workers))
      failed <- run_tasks(todo, function(b) {
         row <- one_replicate(sc, method, p_idx, b, B, opts, meta, params[[p_idx]])
         save_atomic(row, rep_file(rep_dir, b))
         cat(sprintf("  [%s] rep %d/%d  sampler %.2fs\n", tag, b, B,
                     if (is.na(row$time_sec)) 0 else row$time_sec))
      }, opts$workers)
      if (length(failed))
         stop(sprintf("%d replicate(s) of %s failed; finished replicates are saved. Rerun the same command to resume.",
                      length(failed), tag), call. = FALSE)
      if (!consolidate_set(rep_dir, set_file, B))
         stop(sprintf("%s: replicate files incomplete after running", tag), call. = FALSE)
      cat(sprintf("[%s] %s  saved %s\n", format(Sys.time(), "%H:%M:%S"), tag, set_file))
   }
   invisible(TRUE)
}

# Disk use: fits store one summary row per replicate (no draws). Measured
# ~170 bytes per row in a compressed set<k>.rds; the per-replicate
# checkpoints (~1 KB each) exist only until their set is consolidated.
disk_estimate_mb <- function(methods, B) {
   n_rows <- length(methods) * 4 * B
   c(final = n_rows * 170 / 1e6, peak = (n_rows * 170 + B * 1000) / 1e6)
}

run_simulations <- function(opts, meta, results_dir) {
   for (sc_name in opts$scenarios) {
      sc <- SCENARIOS[[sc_name]]
      ms <- scenario_methods(sc, opts)
      est <- disk_estimate_mb(ms, scenario_B(sc, opts))
      cat(sprintf("%s: %d method(s) x 4 sets x %d replicates; estimated disk use %.2f MB (peak %.2f MB while checkpointing).\n",
                  sc$name, length(ms), scenario_B(sc, opts), est[["final"]], est[["peak"]]))
      for (m in ms) run_method(sc, m, opts, meta, results_dir)
   }
   invisible(TRUE)
}


# ── Loading results ────────────────────────────────────────────────────────
# New layout: <results_dir>/fits/<scenario>/<method>/set<k>.rds.
# Legacy layout (the June fits): <dir>/<scenario>/fits/sim_<method>_<K>_<P>.rds,
# e.g. --results-dir paper_simulations/tutorial_sims.
is_legacy_dir <- function(results_dir)
   length(Sys.glob(file.path(results_dir, "*", "fits", "sim_*_*_*.rds"))) > 0 &&
   !dir.exists(file.path(results_dir, "fits"))

load_method <- function(results_dir, sc, method, legacy) {
   if (legacy) {
      stem <- if (method == "fa") "factanal" else method
      f <- file.path(results_dir, sc$name, "fits", sprintf("sim_%s_%d_%d.rds", stem, sc$K, sc$P))
      if (!file.exists(f)) return(NULL)
      d <- as.data.frame(readRDS(f))
      if (method == "fa" && sc$name == "k10_p200") return(NULL)
   } else {
      fs <- Sys.glob(file.path(fits_dir(results_dir, sc, method), "set*.rds"))
      if (!length(fs)) return(NULL)
      d <- do.call(rbind, lapply(fs, readRDS))
      incomplete <- setdiff(1:4, d$param_set)
      if (length(incomplete))
         warning(sprintf("%s %s: no results yet for set(s) %s", sc$name, method,
                         paste(incomplete, collapse = ",")), call. = FALSE)
   }
   d$method <- LABELS[[method]]
   d
}

TABLE_COLS <- c("param_set", "b", "method", "data_seed", "mse_Omega",
                "cover_Omega", "cover_Omega_diag", "cover_Omega_offdiag",
                "ci_width_Omega", "time_sec", "ess_mean", "ess_per_sec", "commit")

load_scenario <- function(results_dir, sc, legacy) {
   ms <- c(METHODS, if (sc$fa) "fa")
   ds <- Filter(Negate(is.null), lapply(ms, function(m) load_method(results_dir, sc, m, legacy)))
   if (!length(ds)) return(NULL)
   ds <- lapply(ds, function(d) {
      for (cc in setdiff(TABLE_COLS, names(d))) d[[cc]] <- NA
      d[, TABLE_COLS]
   })
   x <- do.call(rbind, ds)
   rownames(x) <- NULL
   x$method <- factor(x$method, levels = unname(LABELS[c(METHODS, "fa")]))
   x
}


# ── Table builders ─────────────────────────────────────────────────────────
SET_LAB <- c(
   "1 ($\\lambda{=}1$, $\\boldsymbol{\\Sigma}{=}\\boldsymbol{I}$)",
   "2 ($\\lambda{=}1$, $\\boldsymbol{\\Sigma}$ uneq.)",
   "3 ($\\lambda{=}5$, $\\boldsymbol{\\Sigma}{=}\\boldsymbol{I}$)",
   "4 ($\\lambda{=}5$, $\\boldsymbol{\\Sigma}$ uneq.)")
SET_TXT <- c("1 (lam=1, Sig=I)", "2 (lam=1, Sig uneq)",
             "3 (lam=5, Sig=I)", "4 (lam=5, Sig uneq)")

block_decimals <- function(x) {
   x <- as.numeric(unlist(x))
   x <- abs(x[is.finite(x) & x != 0])
   if (!length(x)) return(3L)
   m <- min(x)
   int_digits <- if (m >= 1) floor(log10(m)) + 1 else 0
   max(0L, as.integer(3 - int_digits))
}

build_mse <- function(x) {
   x <- droplevels(x[!is.na(x$mse_Omega), ])
   a <- aggregate(mse_Omega ~ param_set + method, x, function(v)
      c(Mean = mean(v), Median = median(v), SD = sd(v)))
   out <- data.frame(a[, 1:2], as.data.frame(a$mse_Omega))
   out[order(out$param_set, out$method), ]
}

build_cov <- function(x) {
   x <- droplevels(x[x$method != "FA", ])
   a <- aggregate(cbind(cover_Omega, cover_Omega_diag, cover_Omega_offdiag,
                        ci_width_Omega) ~ param_set + method, x, mean,
                  na.action = na.pass)
   names(a)[3:6] <- c("Cover_all", "Cover_diag", "Cover_offdiag", "CI_width")
   a[order(a$param_set, a$method), ]
}

ess_summary <- function(x) {
   x <- droplevels(x[x$method != "FA" & !is.na(x$ess_mean), ])
   if (!nrow(x)) return(NULL)
   a <- do.call(rbind, lapply(split(x, list(x$param_set, x$method), drop = TRUE), function(d)
      data.frame(param_set = d$param_set[1], method = d$method[1], n = nrow(d),
                 ESS = mean(d$ess_mean), ESS_SD = sd(d$ess_mean),
                 ESS_per_sec = mean(d$ess_per_sec), ESS_per_sec_SD = sd(d$ess_per_sec),
                 ESS_per_sec_MCSE = sd(d$ess_per_sec) / sqrt(nrow(d)))))
   a[order(a$param_set, a$method), ]
}

build_time <- function(x, with_sd = FALSE) {
   x <- droplevels(x[x$method != "FA", ])
   tm <- aggregate(time_sec ~ param_set + method, x, mean)
   names(tm)[3] <- "Time_s"
   es <- ess_summary(x)
   a <- merge(tm, es[, c("param_set", "method", "ESS", "ESS_SD", "ESS_per_sec", "ESS_per_sec_SD")],
              by = c("param_set", "method"))
   if (!with_sd) a$ESS_SD <- a$ESS_per_sec_SD <- NULL
   a[order(a$param_set, a$method), ]
}

# Paired differences of mse_Omega between two methods on the same datasets.
paired_diff <- function(x, m1, m2, set) {
   a <- x[x$method == m1 & x$param_set == set, ]
   b <- x[x$method == m2 & x$param_set == set, ]
   if (!nrow(a) || !nrow(b)) return(NULL)
   key <- if (all(c("data_seed") %in% names(x)) && !anyNA(a$data_seed) && !anyNA(b$data_seed))
      "data_seed" else "b"
   m <- merge(a[, c(key, "mse_Omega")], b[, c(key, "mse_Omega")], by = key)
   m <- m[is.finite(m$mse_Omega.x) & is.finite(m$mse_Omega.y), ]
   if (nrow(m) < 2) return(NULL)
   d <- m$mse_Omega.x - m$mse_Omega.y
   data.frame(param_set = set, method1 = m1, method2 = m2, B = length(d),
              mean1 = mean(m$mse_Omega.x), mean2 = mean(m$mse_Omega.y),
              mean_diff = mean(d), sd_diff = sd(d), mcse = sd(d) / sqrt(length(d)),
              z = mean(d) / (sd(d) / sqrt(length(d))), frac_method1_lower = mean(d < 0),
              stringsAsFactors = FALSE)
}

all_pairs <- function(x, sc_name) {
   ms <- levels(droplevels(x$method))
   out <- list()
   for (s in sort(unique(x$param_set)))
      for (i in seq_along(ms)) for (j in seq_along(ms)) if (i < j) {
         r <- paired_diff(x, ms[i], ms[j], s)
         if (!is.null(r)) out[[length(out) + 1]] <- cbind(scenario = sc_name, r)
      }
   do.call(rbind, out)
}

HEADLINE <- list(
   list("k1_p5",    1, "MGPS", "SSL"),
   list("k1_p5",    3, "DL",   "HS"),
   list("k2_p10",   1, "DL",   "MGPS"),
   list("k2_p10",   3, "DL",   "MGPS"),
   list("k5_p50",   3, "DL",   "BASS"),
   list("k10_p200", 3, "DL",   "BASS"))

fmt_cells <- function(blk, cols, fixed = NULL, dec_override = NULL) {
   free <- setdiff(cols, names(fixed))
   dec_free <- if (!is.null(dec_override)) as.integer(dec_override)
      else if (length(free)) block_decimals(blk[[free[1]]]) else 3L
   lapply(cols, function(cn) {
      dec <- if (!is.null(fixed) && cn %in% names(fixed)) fixed[[cn]] else dec_free
      formatC(blk[[cn]], format = "f", digits = dec)
   })
}

SPEC <- list(
   mse  = list(cols = c("Mean", "Median", "SD"),
               head = "Set & Method & Mean & Median & SD", lab = "sim_results"),
   cov  = list(cols = c("Cover_all", "Cover_diag", "Cover_offdiag", "CI_width"),
               head = paste("Set & Method & Cover (all) & Cover (diag) &",
                            "Cover (off-diag) & CI width"),
               fixed = c(Cover_all = 3, Cover_diag = 3, Cover_offdiag = 3, CI_width = 2),
               lab = "sim_coverage"),
   time = list(cols = c("Time_s", "ESS", "ESS_per_sec"),
               head = "Set & Method & Time (s) & ESS & ESS/sec",
               fixed = c(ESS = 1, ESS_per_sec = 1), lab = "sim_timing"),
   time_sd = list(cols = c("Time_s", "ESS", "ESS_SD", "ESS_per_sec", "ESS_per_sec_SD"),
                  head = "Set & Method & Time (s) & ESS & SD & ESS/sec & SD",
                  fixed = c(ESS = 1, ESS_SD = 1, ESS_per_sec = 1, ESS_per_sec_SD = 1),
                  lab = "sim_timing"))

CAPTION <- list(
   mse = paste("Mean, median, and standard deviation of the mean squared error",
               "of $\\widehat{\\boldsymbol{\\Omega}}$ across $B=%d$ replicates,",
               "for each method and parameter set in the $(K,P)=(%d,%d)$ scenario."),
   cov = paste("Empirical coverage of nominal $95\\%%$ credible intervals",
               "averaged over subsets of parameters (all, diagonal,",
               "off-diagonal) of $\\boldsymbol{\\Omega}$ across $B=%d$",
               "replicates, for each method and parameter set in the",
               "$(K,P)=(%d,%d)$ scenario."),
   time = paste("Computational efficiency in the $(K,P)=(%d,%d)$ scenario:",
                "mean sampler wall-clock time, mean effective sample size (ESS)",
                "for $\\boldsymbol{\\Omega}$, and ESS per second, for each",
                "method and parameter set%s. ESS was computed on $%d$",
                "replicates per set."))

render_tex <- function(tab, sp, sc, caption, dec_override = NULL) {
   nm <- length(unique(tab$method))
   big <- sc$P >= 50
   align <- paste0("ll", strrep("r", length(sp$cols)))
   L <- c("\\begin{table}[ht]", "\\centering",
          if (big) c("\\footnotesize", "\\setlength{\\tabcolsep}{4pt}",
                     "\\renewcommand{\\arraystretch}{0.9}") else "\\small",
          sprintf("\\begin{tabular}{%s}", align), "\\hline",
          paste(sp$head, "\\\\"), "\\hline")
   for (p in sort(unique(tab$param_set))) {
      blk <- tab[tab$param_set == p, ]
      cells <- fmt_cells(blk, sp$cols, sp$fixed, dec_override)
      L <- c(L, sprintf("\\multirow{%d}{*}{%s}", nm, SET_LAB[p]))
      for (i in seq_len(nrow(blk)))
         L <- c(L, sprintf(" & %-4s & %s \\\\", as.character(blk$method[i]),
                           paste(vapply(cells, `[`, "", i), collapse = " & ")))
      L <- c(L, "\\hline")
   }
   c(L, "\\end{tabular}", sprintf("\\caption{%s}", caption),
     sprintf("\\label{tab:%s_%d_%d}", sp$lab, sc$K, sc$P), "\\end{table}")
}

render_console <- function(tab, sp, title, dec_override = NULL) {
   cat(sprintf("\n── %s ──\n", title))
   hdr <- strsplit(gsub("Set & Method & ", "", sp$head), " & ")[[1]]
   for (p in sort(unique(tab$param_set))) {
      blk <- tab[tab$param_set == p, ]
      cat(sprintf("\n  Set %s\n", SET_TXT[p]))
      cells <- fmt_cells(blk, sp$cols, sp$fixed, dec_override)
      cat(sprintf("    %-6s", ""), sprintf("%12s", hdr), "\n")
      for (i in seq_len(nrow(blk)))
         cat(sprintf("    %-6s", as.character(blk$method[i])),
             sprintf("%12s", vapply(cells, `[`, "", i)), "\n")
   }
}

write_csv <- function(d, path) { utils::write.csv(d, path, row.names = FALSE); basename(path) }

headline_tex <- function(h) {
   f <- function(v, d = 3) formatC(v, format = "g", digits = d)
   L <- c("\\begin{table}[ht]", "\\centering", "\\small",
          "\\begin{tabular}{llrrrrr}", "\\hline",
          "Scenario & Comparison & $B$ & Mean diff. & SD of diff. & MCSE & $z$ \\\\", "\\hline")
   for (i in seq_len(nrow(h)))
      L <- c(L, sprintf("$(%d,%d)$, set %d & %s $-$ %s & %d & %s & %s & %s & %.2f \\\\",
                        h$K[i], h$P[i], h$param_set[i], h$method1[i], h$method2[i], h$B[i],
                        f(h$mean_diff[i]), f(h$sd_diff[i]), f(h$mcse[i]), h$z[i]))
   c(L, "\\hline", "\\end{tabular}",
     paste0("\\caption{Paired differences in the mean squared error of ",
            "$\\widehat{\\boldsymbol{\\Omega}}$ between two methods fitted to the same ",
            "datasets: mean and standard deviation of the per-replicate differences, ",
            "Monte Carlo standard error (SD$/\\sqrt{B}$), and $z$ = mean/MCSE. ",
            "Negative values favor the first method.}"),
     "\\label{tab:paired_mse}", "\\end{table}")
}

# R-hat results: <results_dir>/rhat/<scenario>/<method>/set<k>.rds
load_rhat <- function(results_dir) {
   fs <- Sys.glob(file.path(results_dir, "rhat", "*", "*", "set*.rds"))
   if (!length(fs)) return(NULL)
   do.call(rbind, lapply(fs, readRDS))
}

rhat_summary <- function(r) {
   a <- do.call(rbind, lapply(split(r, list(r$scenario, r$param_set, r$method), drop = TRUE), function(d)
      data.frame(scenario = d$scenario[1], param_set = d$param_set[1],
                 method = LABELS[[d$method[1]]], chains = d$chains[1], reps = nrow(d),
                 median_of_median_rhat = median(d$median_rhat),
                 max_of_max_rhat = max(d$max_rhat),
                 mean_prop_rhat_gt_1.01 = mean(d$prop_rhat_gt_1.01),
                 median_of_median_rhat_basic = median(d$median_rhat_basic),
                 max_of_max_rhat_basic = max(d$max_rhat_basic),
                 stringsAsFactors = FALSE)))
   a$method <- factor(a$method, levels = unname(LABELS[METHODS]))
   a[order(match(a$scenario, names(SCENARIOS)), a$param_set, a$method), ]
}

rhat_tex <- function(a) {
   L <- c("\\begin{table}[ht]", "\\centering", "\\footnotesize",
          "\\begin{tabular}{llrrr}", "\\hline",
          "Scenario, set & Method & Median $\\hat R$ & Max $\\hat R$ & Share $\\hat R>1.01$ \\\\", "\\hline")
   for (i in seq_len(nrow(a))) {
      sc <- SCENARIOS[[a$scenario[i]]]
      L <- c(L, sprintf("$(%d,%d)$, set %d & %s & %.3f & %.3f & %.3f \\\\", sc$K, sc$P,
                        a$param_set[i], as.character(a$method[i]),
                        a$median_of_median_rhat[i], a$max_of_max_rhat[i],
                        a$mean_prop_rhat_gt_1.01[i]))
   }
   c(L, "\\hline", "\\end{tabular}",
     sprintf(paste0("\\caption{Split $\\hat R$ (rank-normalized; Vehtari et al., 2021) of the unique entries of ",
                    "$\\boldsymbol{\\Omega}$ from %d chains, on %d replicates per scenario and set: ",
                    "median over replicates of the per-fit median, maximum over replicates of the ",
                    "per-fit maximum, and mean share of entries with $\\hat R > 1.01$.}"),
             a$chains[1], max(a$reps)),
     "\\label{tab:rhat}", "\\end{table}")
}

build_tables <- function(results_dir, tables_dir, opts, quiet = FALSE) {
   legacy <- is_legacy_dir(results_dir)
   dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
   written <- character(); pairs <- list(); essl <- list(); commits <- character()
   if (!quiet) cat(sprintf("\nBuilding tables from %s (%s layout) into %s\n",
                           results_dir, if (legacy) "legacy v0.1.0" else "v0.2.0", tables_dir))
   for (sc in SCENARIOS) {
      x <- load_scenario(results_dir, sc, legacy)
      if (is.null(x)) { if (!quiet) cat(sprintf("  %s: no results, skipped\n", sc$name)); next }
      if ("commit" %in% names(x)) commits <- union(commits, unique(stats::na.omit(x$commit)))
      B <- max(table(x$param_set[x$method != "FA"], x$method[x$method != "FA"]))
      tabs <- list(mse = build_mse(x), cov = build_cov(x),
                   time = build_time(x, with_sd = opts$ess_sd))
      ess_n <- max(aggregate(ess_mean ~ param_set + method, x[!is.na(x$ess_mean), ], length)$ess_mean)
      for (kind in c("mse", "cov", "time")) {
         num <- unname(sc$tables[[kind]])
         sp  <- SPEC[[if (kind == "time" && opts$ess_sd) "time_sd" else kind]]
         dec <- if (!is.null(sc$dec)) sc$dec[[kind]] else NULL
         cap <- switch(kind,
            mse  = sprintf(CAPTION$mse, B, sc$K, sc$P),
            cov  = sprintf(CAPTION$cov, B, sc$K, sc$P),
            time = sprintf(CAPTION$time, sc$K, sc$P,
                           if (opts$ess_sd) ", with replicate-level standard deviations" else "",
                           ess_n))
         if (!quiet) render_console(tabs[[kind]], sp,
                                    sprintf("Table %d, (K,P) = (%d,%d)", num, sc$K, sc$P), dec)
         stem <- file.path(tables_dir, sprintf("table%02d_%s_%s", num, kind, sc$name))
         writeLines(render_tex(tabs[[kind]], sp, sc, cap, dec), paste0(stem, ".tex"))
         csv <- tabs[[kind]]; csv$param_set <- SET_TXT[csv$param_set]
         written <- c(written, basename(paste0(stem, ".tex")), write_csv(csv, paste0(stem, ".csv")))
      }
      ap <- all_pairs(x, sc$name)
      if (!is.null(ap)) pairs[[sc$name]] <- cbind(ap[, 1, drop = FALSE], K = sc$K, P = sc$P, ap[, -1])
      e <- ess_summary(x)
      if (!is.null(e)) essl[[sc$name]] <- cbind(scenario = sc$name, e)
   }
   if (length(pairs)) {
      pa <- do.call(rbind, pairs); rownames(pa) <- NULL
      written <- c(written, write_csv(pa, file.path(tables_dir, "paired_mse_diffs_all.csv")))
      hl <- do.call(rbind, lapply(HEADLINE, function(h) {
         x <- load_scenario(results_dir, SCENARIOS[[h[[1]]]], legacy)
         if (is.null(x)) return(NULL)
         r <- paired_diff(x, h[[3]], h[[4]], h[[2]])
         if (is.null(r)) return(NULL)
         cbind(scenario = h[[1]], K = SCENARIOS[[h[[1]]]]$K, P = SCENARIOS[[h[[1]]]]$P, r)
      }))
      if (!is.null(hl)) {
         written <- c(written, write_csv(hl, file.path(tables_dir, "paired_mse_headline.csv")))
         writeLines(headline_tex(hl), file.path(tables_dir, "paired_mse_headline.tex"))
         written <- c(written, "paired_mse_headline.tex")
         if (!quiet) { cat("\n── Paired MSE differences (headline) ──\n")
            print(hl[, c("scenario", "param_set", "method1", "method2", "B",
                         "mean_diff", "sd_diff", "mcse", "z")], digits = 4, row.names = FALSE) }
      }
   }
   if (length(essl)) {
      es <- do.call(rbind, essl); rownames(es) <- NULL
      es$param_set <- SET_TXT[es$param_set]
      written <- c(written, write_csv(es, file.path(tables_dir, "ess_sd.csv")))
   }
   r <- if (legacy) NULL else load_rhat(results_dir)
   if (!is.null(r)) {
      a <- rhat_summary(r)
      written <- c(written, write_csv(a, file.path(tables_dir, "rhat_summary.csv")))
      writeLines(rhat_tex(a), file.path(tables_dir, "rhat_summary.tex"))
      written <- c(written, "rhat_summary.tex")
      if (!quiet) { cat("\n── Split R-hat over unique Omega entries ──\n")
         print(a[, c("scenario", "param_set", "method", "reps", "median_of_median_rhat",
                     "max_of_max_rhat")], digits = 4, row.names = FALSE) }
   }
   writeLines(c(sprintf("Generated: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
                sprintf("Results directory: %s (%s layout)", normalizePath(results_dir),
                        if (legacy) "legacy v0.1.0" else "v0.2.0"),
                sprintf("Commit(s) recorded in the fits: %s",
                        if (length(commits)) paste(commits, collapse = ", ") else "not recorded (legacy fits)"),
                "", "Timing columns (Time, ESS/sec) are hardware-dependent. All other columns",
                "are deterministic given the seeds on the recorded platform, and may differ",
                "slightly across BLAS libraries, compilers, or CPU architectures.", "",
                utils::capture.output(utils::sessionInfo())),
              file.path(tables_dir, "session_info.txt"))
   written <- c(written, "session_info.txt")
   if (length(commits) > 1)
      warning("Fits in ", results_dir, " come from more than one commit: ",
              paste(commits, collapse = ", "), call. = FALSE)
   if (!quiet) cat(sprintf("\nWrote %d files to %s\n", length(written), tables_dir))
   invisible(written)
}


# ── Driver ─────────────────────────────────────────────────────────────────
`%||%` <- function(a, b) if (is.null(a)) b else a

pipeline_main <- function(opts, repo_root, command) {
   results_dir <- opts$results_dir %||% file.path(repo_root, "results", "v0.2.0")
   legacy <- dir.exists(results_dir) && is_legacy_dir(results_dir)
   tables_dir <- opts$tables_dir %||%
      (if (legacy) file.path(repo_root, "results", "tables_v0.1.0") else file.path(results_dir, "tables"))

   if (opts$full || opts$rhat) {
      if (legacy) stop(results_dir, " holds the legacy v0.1.0 fits; never write new fits there.",
                       call. = FALSE)
      gi <- git_info(repo_root)
      check_clean(gi, opts)
      check_same_commit(results_dir, gi, opts)
      if (opts$install) install_from_checkout(repo_root)
      load_factorverse(repo_root)
      meta <- run_meta(gi)
      if (!design_is_default(opts))
         cat("NOTE: B/nrun/burn differ from the paper's design: this is a test run.\n")
      what <- paste(c(if (opts$full) "simulations", if (opts$rhat) "R-hat check"), collapse = " + ")
      write_run_info_start(results_dir, gi, opts, command, what)
      status <- "interrupted or failed (rerun the same command to resume)"
      on.exit(write_run_info_end(results_dir, status), add = TRUE)
      cat(sprintf("Commit %s%s | results in %s | %d worker(s)\n", gi$commit,
                  if (isTRUE(gi$dirty)) " (DIRTY)" else "", results_dir, opts$workers))
      if (opts$full) run_simulations(opts, meta, results_dir)
      if (opts$rhat) {
         source(file.path(repo_root, "paper_simulations", "rhat_check.R"), local = globalenv())
         run_rhat(opts, meta, results_dir)
      }
      status <- "complete"
   }
   if (opts$tables) {
      if (!dir.exists(results_dir)) stop("No results directory ", results_dir,
                                         ". Run with --full first, or pass --results-dir.",
                                         call. = FALSE)
      build_tables(results_dir, tables_dir, opts)
   }
   invisible(TRUE)
}
