# set3_long.R ── convergence of MNL with chain length on the paper's
# (K, P) = (1, 5) parameter set 3 (lambda = 5, Sigma = I), replicates 1-4,
# for four sampler variants: the single MH score step ("mh1", the authors' code
# before 13 Dec 2026); the exact update; the exact update with the rescaling
# move; and the exact update with the random-walk theta update on the logit
# scale. The off-diagonal ratio (regression slope of estimated on true
# covariances) is computed separately on the first and second halves of the
# post-burn-in draws: a converged chain gives the same value in both.
#
#   Rscript paper_simulations/diagnostics/set3_long.R [--workers N]
source(file.path("paper_simulations", "diagnostics", "common.R"))

variants <- data.frame(b = c("mh1", "exact", "exact", "exact"),
                       theta = c("beta", "beta", "beta", "logit"),
                       rescale = c(FALSE, FALSE, TRUE, FALSE), stringsAsFactors = FALSE)
grid <- merge(expand.grid(rep = 1:4, nrun = c(16000, 64000, 256000)), variants)
out <- do.call(rbind, run_parallel(split(grid, seq_len(nrow(grid))), function(g) {
   d <- paper_data(1, 5, 3, g$rep)
   O <- d$params$Omega
   set.seed(7 + g$rep)
   thin <- g$nrun / 16000                       # 8000 stored draws in every run
   f <- factorverse:::linearMNL_cpp(d$X, g$nrun, g$nrun / 2, thin = thin, k0 = 1,
                                    verbose = FALSE, b_update = g$b, theta_update = g$theta,
                                    rescale = g$rescale, diagnostics = TRUE)
   D <- dim(f$Lambda_samps)[3]
   h <- list(seq_len(D / 2), (D / 2 + 1):D)
   rat <- vapply(h, function(ix)
      offdiag_ratio(omega_hat(f$Lambda_samps[, 1, ix, drop = FALSE], f$Sigma_samps[, ix]), O), 0)
   data.frame(g, ratio_1st_half = rat[1], ratio_2nd_half = rat[2],
              theta_1st = mean(f$theta_samps[h[[1]]]), theta_2nd = mean(f$theta_samps[h[[2]]]),
              samplecov_ratio = offdiag_ratio(cov(d$X), O))
}))
write_out(out, "set3_long.csv")
print(aggregate(cbind(ratio_1st_half, ratio_2nd_half, theta_1st, theta_2nd, samplecov_ratio) ~
                   b + theta + rescale + nrun, out, function(v) round(mean(v), 3)), row.names = FALSE)
