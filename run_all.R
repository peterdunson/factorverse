#!/usr/bin/env Rscript
#
# run_all.R ── single entry point for reproducing the simulation results and
#              Tables 6-17 of "Tutorial for Bayesian Factor Models".
#
# Usage
#   Rscript run_all.R            Rebuild Tables 6-17 from the saved fits in
#                                paper_simulations/tutorial_sims/*/fits/.
#                                Takes about a second. This is the default.
#
#   Rscript run_all.R --full     Re-run every simulation from scratch, then
#                                rebuild the tables. The saved fits record
#                                roughly 34 hours of sampler time on the
#                                original machine (0.3h + 0.9h + 6.7h + 26.1h
#                                for the four scenarios), so budget well over
#                                a day. OVERWRITES the saved fits.
#
#   Rscript run_all.R --help     Show this message.
#
# Output (written to results/, created if absent)
#   results/tables/tableNN_<kind>_<scenario>.tex   LaTeX matching the paper
#   results/tables/tableNN_<kind>_<scenario>.csv   full precision, for diffing
#   results/session_info.txt                       R and package versions
#
# ── Seeds ───────────────────────────────────────────────────────────────────
# Every dataset is drawn from a seed fixed by its position in the design:
#
#     set.seed(base_seed + p_idx * B + b)
#
# with base_seed = 42, p_idx the parameter set (1-4), B the replicate count
# for the scenario (200, or 100 for K=10/P=200), and b the replicate (1..B).
# The seed therefore depends only on the design, not on execution order, so
# replicates are reproducible individually and in any order. factanal_sim.R
# uses the identical scheme, so the classical FA baseline sees exactly the
# same datasets as the Bayesian methods.
#
# Sampler randomness is seeded the same way within each fit.
#
# ── What will NOT match exactly on another machine ──────────────────────────
# The MSE and coverage tables (6, 7, 9, 10, 12, 13, 15, 16) are deterministic
# given the seeds and should reproduce exactly.
#
# The timing tables (8, 11, 14, 17) will NOT. "Time (s)" is wall-clock and
# "ESS/sec" is derived from it, so both track CPU, memory bandwidth, BLAS
# implementation and machine load. Expect the same ordering of methods and
# the same order of magnitude, not the same digits. The ESS column itself is
# deterministic; only its per-second normalisation is not.
#
# A handful of cells in the paper's typeset tables differ from these outputs
# in the final digit, because those tables were rounded twice during
# typesetting (e.g. 0.02748 -> 0.0275 -> 0.028). The CSVs carry full
# precision and are the authoritative comparison.

suppressWarnings(suppressMessages({
   ok <- require(factorverse, quietly = TRUE)
}))

# ── Locate the repo root, so the script runs from any working directory ─────
repo_root <- local({
   args <- commandArgs(trailingOnly = FALSE)
   f <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
   for (i in seq_len(sys.nframe())) if (!is.null(o <- sys.frame(i)$ofile)) f <- o
   if (length(f) && nzchar(f[1])) dirname(normalizePath(f[1])) else getwd()
})

args      <- commandArgs(trailingOnly = TRUE)
opt_full  <- "--full" %in% args
opt_help  <- any(c("--help", "-h") %in% args)

if (opt_help) {
   cat(paste(readLines(file.path(repo_root, "run_all.R"), n = 46)[2:46],
             collapse = "\n"), "\n")
   quit(status = 0)
}

if (!ok) {
   stop("The 'factorverse' package is not installed. From the repo root run:\n",
        "  R CMD INSTALL .\n",
        "or, with renv, restore the pinned environment first:\n",
        "  Rscript -e 'renv::restore()'", call. = FALSE)
}

sim_root <- file.path(repo_root, "paper_simulations", "tutorial_sims")
out_dir  <- file.path(repo_root, "results", "tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── The design: four scenarios, each contributing three tables ──────────────
METHODS <- c("mgps", "ssl", "dl", "hs", "bass", "mnl")
LABELS  <- c(mgps = "MGPS", ssl = "SSL", dl = "DL",
             hs = "HS", bass = "BASS", mnl = "MNL")

SET_LAB <- c(
   "1 ($\\lambda{=}1$, $\\boldsymbol{\\Sigma}{=}\\boldsymbol{I}$)",
   "2 ($\\lambda{=}1$, $\\boldsymbol{\\Sigma}$ uneq.)",
   "3 ($\\lambda{=}5$, $\\boldsymbol{\\Sigma}{=}\\boldsymbol{I}$)",
   "4 ($\\lambda{=}5$, $\\boldsymbol{\\Sigma}$ uneq.)")

SET_TXT <- c("1 (lam=1, Sig=I)", "2 (lam=1, Sig uneq)",
             "3 (lam=5, Sig=I)", "4 (lam=5, Sig uneq)")

SCENARIOS <- list(
   list(dir = "k1_p5",    K = 1,  P = 5,   B = 200, ess_reps = 20, fa = TRUE,
        script = "sim_k1_p5.R",    tables = c(mse = 6,  cov = 7,  time = 8)),
   list(dir = "k2_p10",   K = 2,  P = 10,  B = 200, ess_reps = 20, fa = TRUE,
        script = "sim_k2_p10.R",   tables = c(mse = 9,  cov = 10, time = 11)),
   list(dir = "k5_p50",   K = 5,  P = 50,  B = 200, ess_reps = 20, fa = TRUE,
        script = "sim_k5_p50.R",   tables = c(mse = 12, cov = 13, time = 14)),
   list(dir = "k10_p200", K = 10, P = 200, B = 100, ess_reps = 10, fa = FALSE,
        script = "sim_k10_p200.R", tables = c(mse = 15, cov = 16, time = 17),
        # Table 15 is set to three decimals throughout in the manuscript,
        # including its high-signal blocks where the block rule would give two.
        dec = list(mse = 3)))

# ── Number formatting ───────────────────────────────────────────────────────
# The paper prints each block to roughly three significant figures: the number
# of decimals is set by the magnitude of the smallest value in the block, so a
# block of small values gets 3 decimals and a block in the tens gets 1.
block_decimals <- function(x) {
   x <- as.numeric(unlist(x))
   x <- abs(x[is.finite(x) & x != 0])
   if (!length(x)) return(3L)
   m <- min(x)
   int_digits <- if (m >= 1) floor(log10(m)) + 1 else 0
   max(0L, as.integer(3 - int_digits))
}

fmt_block <- function(x, dec = NULL) {
   if (is.null(dec)) dec <- block_decimals(x)
   formatC(x, format = "f", digits = dec)
}

# ── Load one scenario's fits ────────────────────────────────────────────────
load_scenario <- function(sc) {
   fits_dir <- file.path(sim_root, sc$dir, "fits")
   read_one <- function(stem, label) {
      f <- file.path(fits_dir, sprintf("sim_%s_%d_%d.rds", stem, sc$K, sc$P))
      if (!file.exists(f)) {
         warning(sprintf("missing fit file: %s", f), call. = FALSE)
         return(NULL)
      }
      d <- as.data.frame(readRDS(f))
      d$method <- label
      d
   }
   bayes <- do.call(rbind, lapply(METHODS, function(m) {
      d <- read_one(m, LABELS[[m]])
      if (is.null(d)) NULL else
         d[, c("param_set", "method", "mse_Omega", "cover_Omega",
               "cover_Omega_diag", "cover_Omega_offdiag", "ci_width_Omega",
               "time_sec", "ess_mean", "ess_per_sec")]
   }))
   fa <- if (sc$fa) {
      d <- read_one("factanal", "FA")
      if (is.null(d)) NULL else d[, c("param_set", "method", "mse_Omega")]
   } else NULL
   list(bayes = bayes, fa = fa)
}

# ── The three table builders ────────────────────────────────────────────────
# Aggregation rules, verified against the published tables:
#   MSE      mean / median / sd of mse_Omega over all B replicates
#   Coverage mean of each coverage column and of ci_width over all B
#   Timing   time  = mean over ALL B replicates
#            ESS   = mean of ess_mean over the replicates where it was computed
#            ESS/s = mean of the PER-REPLICATE ess_per_sec (not ESS / time)

build_mse <- function(d) {
   x <- d$bayes[, c("param_set", "method", "mse_Omega")]
   if (!is.null(d$fa)) x <- rbind(x, d$fa)
   meths <- c(unname(LABELS), if (!is.null(d$fa)) "FA")
   x$method <- factor(x$method, levels = meths)
   a <- aggregate(mse_Omega ~ param_set + method, x, function(v)
      c(Mean = mean(v), Median = median(v), SD = sd(v)))
   out <- data.frame(a[, 1:2], as.data.frame(a$mse_Omega))
   out[order(out$param_set, out$method), ]
}

build_cov <- function(d) {
   x <- d$bayes
   x$method <- factor(x$method, levels = unname(LABELS))
   a <- aggregate(cbind(cover_Omega, cover_Omega_diag, cover_Omega_offdiag,
                        ci_width_Omega) ~ param_set + method, x, mean)
   names(a)[3:6] <- c("Cover_all", "Cover_diag", "Cover_offdiag", "CI_width")
   a[order(a$param_set, a$method), ]
}

build_time <- function(d) {
   x <- d$bayes
   x$method <- factor(x$method, levels = unname(LABELS))
   tm <- aggregate(time_sec ~ param_set + method, x, mean)
   es <- aggregate(cbind(ess_mean, ess_per_sec) ~ param_set + method,
                   x[!is.na(x$ess_mean), ], mean)
   a <- merge(tm, es, by = c("param_set", "method"))
   names(a)[3:5] <- c("Time_s", "ESS", "ESS_per_sec")
   a[order(a$param_set, a$method), ]
}

# ── Rendering ───────────────────────────────────────────────────────────────
# Columns whose decimals follow the block rule, vs. those fixed by the paper.
SPEC <- list(
   mse  = list(cols = c("Mean", "Median", "SD"),
               head = "Set & Method & Mean & Median & SD",
               align = "llrrr", fixed = NULL, lab = "sim_results"),
   cov  = list(cols = c("Cover_all", "Cover_diag", "Cover_offdiag", "CI_width"),
               head = paste("Set & Method & Cover (all) & Cover (diag) &",
                            "Cover (off-diag) & CI width"),
               align = "llrrrr",
               fixed = c(Cover_all = 3, Cover_diag = 3,
                         Cover_offdiag = 3, CI_width = 2),
               lab = "sim_coverage"),
   time = list(cols = c("Time_s", "ESS", "ESS_per_sec"),
               head = "Set & Method & Time (s) & ESS & ESS/sec",
               align = "llrrr",
               fixed = c(ESS = 1, ESS_per_sec = 1), lab = "sim_timing"))

# Format one parameter-set block. Columns listed in sp$fixed use the decimals
# the paper fixed for them; the rest share a single block-wide choice driven by
# the smallest value in the FIRST of those columns (Mean for the MSE tables,
# Time for the timing tables), which is how the published tables are set.
fmt_cells <- function(blk, sp, dec_override = NULL) {
   free <- setdiff(sp$cols, names(sp$fixed))
   dec_free <- if (!is.null(dec_override)) as.integer(dec_override)
      else if (length(free)) block_decimals(blk[[free[1]]]) else 3L
   lapply(sp$cols, function(cn) {
      dec <- if (!is.null(sp$fixed) && cn %in% names(sp$fixed))
         sp$fixed[[cn]] else dec_free
      formatC(blk[[cn]], format = "f", digits = dec)
   })
}

render_console <- function(tab, kind, num, sc) {
   sp <- SPEC[[kind]]
   ov <- if (!is.null(sc$dec)) sc$dec[[kind]] else NULL
   cat(sprintf("\n── Table %d ── %s, (K,P) = (%d,%d) ──\n",
               num, switch(kind, mse = "MSE of Omega-hat",
                           cov = "Coverage of 95% CIs",
                           time = "Computational efficiency"), sc$K, sc$P))
   for (p in sort(unique(tab$param_set))) {
      blk <- tab[tab$param_set == p, ]
      cat(sprintf("\n  Set %s\n", SET_TXT[p]))
      cells <- fmt_cells(blk, sp, ov)
      hdr <- strsplit(gsub("Set & Method & ", "", sp$head), " & ")[[1]]
      cat(sprintf("    %-6s", ""), sprintf("%12s", hdr), "\n")
      for (i in seq_len(nrow(blk)))
         cat(sprintf("    %-6s", as.character(blk$method[i])),
             sprintf("%12s", vapply(cells, `[`, "", i)), "\n")
   }
}

render_tex <- function(tab, kind, num, sc, caption) {
   sp <- SPEC[[kind]]
   ov <- if (!is.null(sc$dec)) sc$dec[[kind]] else NULL
   nm <- length(unique(tab$method))
   big <- sc$P >= 50
   L <- c("\\begin{table}[ht]", "\\centering",
          if (big) c("\\footnotesize", "\\setlength{\\tabcolsep}{4pt}",
                     "\\renewcommand{\\arraystretch}{0.9}") else "\\small",
          sprintf("\\begin{tabular}{%s}", sp$align), "\\hline",
          paste(sp$head, "\\\\"), "\\hline")
   for (p in sort(unique(tab$param_set))) {
      blk <- tab[tab$param_set == p, ]
      cells <- fmt_cells(blk, sp, ov)
      L <- c(L, sprintf("\\multirow{%d}{*}{%s}", nm, SET_LAB[p]))
      for (i in seq_len(nrow(blk)))
         L <- c(L, sprintf(" & %-4s & %s \\\\", as.character(blk$method[i]),
                           paste(vapply(cells, `[`, "", i), collapse = " & ")))
      L <- c(L, "\\hline")
   }
   c(L, "\\end{tabular}", sprintf("\\caption{%s}", caption),
     sprintf("\\label{tab:%s_%d_%d}", sp$lab, sc$K, sc$P), "\\end{table}")
}

CAPTION <- list(
   mse = paste("Mean, median, and standard deviation of the mean squared error",
               "of $\\widehat{\\boldsymbol{\\Omega}}$ across $B=%d$ replicates,",
               "for each method and parameter set in the $(K,P)=(%d,%d)$",
               "scenario."),
   cov = paste("Empirical coverage of nominal $95\\%%$ credible intervals",
               "averaged over subsets of parameters (all, diagonal,",
               "off-diagonal) of $\\boldsymbol{\\Omega}$ across $B=%d$",
               "replicates, for each method and parameter set in the",
               "$(K,P)=(%d,%d)$ scenario."),
   time = paste("Computational efficiency in the $(K,P)=(%d,%d)$ scenario:",
                "mean wall-clock fit time, mean effective sample size (ESS)",
                "for $\\boldsymbol{\\Omega}$, and ESS per second, for each",
                "method and parameter set. ESS was computed on $%d$",
                "replicates per set."))

# ── Optionally re-run everything ────────────────────────────────────────────
if (opt_full) {
   cat("\n=== FULL RERUN ===\n")
   cat("This re-runs every simulation and overwrites the saved fits.\n")
   cat("Expect well over 24 hours on a single machine.\n\n")
   for (sc in SCENARIOS) {
      f <- file.path(sim_root, sc$dir, sc$script)
      cat(sprintf("[%s] %s ...\n", format(Sys.time(), "%H:%M:%S"), sc$script))
      source(f, chdir = TRUE, local = new.env())
   }
   cat(sprintf("[%s] factanal_sim.R ...\n", format(Sys.time(), "%H:%M:%S")))
   source(file.path(sim_root, "factanal_sim.R"), chdir = TRUE,
          local = new.env())
   cat("\nSimulations complete. Building tables.\n")
} else {
   cat("\n=== FAST MODE ===\n")
   cat("Rebuilding Tables 6-17 from the saved fits.\n")
   cat("Use --full to re-run the simulations from scratch (>24h).\n")
}

# ── Build, print and write every table ──────────────────────────────────────
written <- character()
for (sc in SCENARIOS) {
   d <- load_scenario(sc)
   if (is.null(d$bayes)) {
      warning(sprintf("scenario %s has no fits; skipping", sc$dir),
              call. = FALSE)
      next
   }
   tabs <- list(mse = build_mse(d), cov = build_cov(d), time = build_time(d))
   for (kind in c("mse", "cov", "time")) {
      num <- unname(sc$tables[[kind]])
      cap <- if (kind == "time")
         sprintf(CAPTION[[kind]], sc$K, sc$P, sc$ess_reps)
      else sprintf(CAPTION[[kind]], sc$B, sc$K, sc$P)

      render_console(tabs[[kind]], kind, num, sc)

      stem <- file.path(out_dir, sprintf("table%02d_%s_%s", num, kind, sc$dir))
      writeLines(render_tex(tabs[[kind]], kind, num, sc, cap),
                 paste0(stem, ".tex"))
      csv <- tabs[[kind]]
      csv$param_set <- SET_TXT[csv$param_set]
      write.csv(csv, paste0(stem, ".csv"), row.names = FALSE)
      written <- c(written, paste0(basename(stem), c(".tex", ".csv")))
   }
}

# ── Provenance ──────────────────────────────────────────────────────────────
si <- file.path(repo_root, "results", "session_info.txt")
writeLines(c(
   sprintf("Generated: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
   sprintf("Mode: %s", if (opt_full) "--full (simulations re-run)"
           else "fast (tables rebuilt from saved fits)"),
   "", "Timing columns (Tables 8, 11, 14, 17) are hardware-dependent and are",
   "not expected to reproduce exactly. All other columns are deterministic",
   "given the seeds documented at the top of run_all.R.", "",
   capture.output(sessionInfo())), si)

cat(sprintf("\n\nWrote %d files to %s\n", length(written),
            sub(paste0(repo_root, "/"), "", out_dir, fixed = TRUE)))
cat(sprintf("Session info: %s\n",
            sub(paste0(repo_root, "/"), "", si, fixed = TRUE)))
cat("\nReminder: Tables 8, 11, 14 and 17 report wall-clock time and ESS/sec,\n")
cat("which depend on hardware and will differ from the published values.\n")
