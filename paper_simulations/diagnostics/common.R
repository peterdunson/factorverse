# paper_simulations/diagnostics/common.R ── shared setup for the MNL sampler
# diagnostics. Sourced by the scripts in this folder; run them from the
# repository root, e.g.
#
#   Rscript paper_simulations/diagnostics/mnl_experiments.R --workers 4
#
# Options understood by every script:
#   --workers N   parallel worker processes (default 4; forked, Unix only)
#   --out DIR     output folder (default paper_simulations/diagnostics/output)

suppressMessages({
   library(factorverse)
   library(parallel)
   library(coda)
})

diag_opts <- local({
   a <- commandArgs(trailingOnly = TRUE)
   val <- function(flag, default) {
      i <- match(flag, a)
      if (is.na(i) || i == length(a)) default else a[i + 1]
   }
   list(workers = as.integer(val("--workers", 4)),
        out     = val("--out", file.path("paper_simulations", "diagnostics", "output")))
})
dir.create(diag_opts$out, recursive = TRUE, showWarnings = FALSE)

# The scripts use internal sampler options added in factorverse 0.2.0; stop
# early, with instructions, if the installed package predates them.
local({
   if (!exists("mnl_theta_chain_cpp", envir = asNamespace("factorverse"), inherits = FALSE))
      stop("The installed factorverse (", as.character(packageVersion("factorverse")),
           ") lacks the internal MNL options these diagnostics use. Install the ",
           "package from this checkout first, from the repository root:\n",
           "  Rscript -e 'install.packages(\".\", repos = NULL, type = \"source\")'",
           call. = FALSE)
})

cat(sprintf("factorverse %s from %s | %d worker(s) | output in %s\n",
            packageVersion("factorverse"), dirname(find.package("factorverse")),
            diag_opts$workers, diag_opts$out))

# Run fun over a list of tasks on the workers; stop on any error.
run_parallel <- function(tasks, fun) {
   res <- mclapply(tasks, fun, mc.cores = diag_opts$workers,
                   mc.preschedule = FALSE, mc.set.seed = FALSE)
   bad <- vapply(res, function(r) inherits(r, "try-error") || is.null(r), TRUE)
   if (any(bad)) stop("Task(s) failed:\n", paste(unique(unlist(res[bad])), collapse = "\n"),
                      call. = FALSE)
   res
}

# Posterior mean of Omega from P x K x D loadings and P x D residual variances.
omega_hat <- function(Lambda, Sigma)
   factorverse:::omega_posterior_mean(Lambda, Sigma)

# Regression slope of the estimated on the true off-diagonal entries:
# 1 = covariances recovered on average, < 1 = shrunk towards zero.
offdiag_ratio <- function(Oh, O) {
   off <- upper.tri(O)
   sum(Oh[off] * O[off]) / sum(O[off]^2)
}

# The paper's datasets: replicate b of parameter set p_idx (B = 200 for the
# K = 1, 2 and 5 scenarios), exactly as sim_replicate() generates them.
paper_data <- function(K, P, p_idx, b, N = 200, B = 200) {
   pr <- sim_params(P = P, K = K)[[p_idx]]
   list(X = sim_data(pr, N = N, seed = 42 + p_idx * B + b), params = pr)
}

write_out <- function(df, name) {
   f <- file.path(diag_opts$out, name)
   utils::write.csv(df, f, row.names = FALSE)
   cat("wrote", f, "\n")
}
