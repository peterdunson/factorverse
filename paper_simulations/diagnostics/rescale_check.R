# rescale_check.R ── validates the MNL rescaling move (internal option
# rescale = TRUE of linearMNL_cpp; exact score update in every arm) and
# compares it with the theta update, which turned out to be what limits
# mixing on parameter set 3.
#
# (a) Invariance: on the paper's (K, P) = (1, 5) and (2, 10) set 1 data
#     (replicate 1), 8 long chains with and without the move (nrun 100000,
#     burn 20000, thin 10). The posterior means of every unique entry of
#     Omega must agree within Monte Carlo error. Both arms use
#     theta_update = "beta". The MCSE of each arm is the
#     standard deviation of its 8 chain means / sqrt(8): at (2, 10) the
#     chains differ from each other by more than their ESS-based standard
#     errors (in both arms), so per-chain ESS would understate the error.
#     The chi-square column measures that: for 8 chains that agree it is
#     about 7 (its degrees of freedom).
# (b) Mixing: on the paper's (1, 5) and (2, 10) set 3 data (lambda = 5),
#     replicates 1-5, 4 chains of 16000 (burn 8000) and of 64000 (burn 32000,
#     thin 4), for theta_update = "beta" and "logit", each with and
#     without the move: off-diagonal ratio (regression slope of estimated on
#     true covariances), split R-hat from bfm_convergence(), acceptance rates
#     of the move and of theta, and sampler time per chain.
#     theta_update_check.R compares "logit" with "both".
#
#   Rscript paper_simulations/diagnostics/rescale_check.R [--workers N]
source(file.path("paper_simulations", "diagnostics", "common.R"))

omega_entries <- function(Lambda, Sigma) {
   P <- dim(Lambda)[1]; ut <- which(upper.tri(diag(P), diag = TRUE))
   vapply(seq_len(dim(Lambda)[3]), function(d) {
      L <- matrix(Lambda[, , d], P)
      o <- tcrossprod(L); diag(o) <- diag(o) + Sigma[, d]; o[ut]
   }, numeric(length(ut)))
}

# ── (a) invariance ──────────────────────────────────────────────────────────
inv_cases <- list(k1_p5_set1 = c(1, 5, 1), k2_p10_set1 = c(2, 10, 1))
inv_tasks <- expand.grid(chain = 1:8, rescale = c(FALSE, TRUE), case = names(inv_cases),
                         stringsAsFactors = FALSE)
inv <- run_parallel(split(inv_tasks, seq_len(nrow(inv_tasks))), function(g) {
   cs <- inv_cases[[g$case]]
   d <- paper_data(cs[1], cs[2], cs[3], 1)
   set.seed(500 + g$chain)
   f <- factorverse:::linearMNL_cpp(d$X, 100000, 20000, thin = 10, k0 = cs[1],
                                    verbose = FALSE, rescale = g$rescale,
                                    theta_update = "beta")
   om <- omega_entries(f$Lambda_samps, f$Sigma_samps)
   list(g = g, mean = rowMeans(om),
        se_ess = apply(om, 1, sd) / sqrt(effectiveSize(mcmc(t(om)))),
        accept = if (g$rescale) mean(f$rescale_accept) else NA)
})
inv_df <- do.call(rbind, lapply(names(inv_cases), function(cn) {
   arm <- function(r) {
      x <- Filter(function(z) z$g$case == cn && z$g$rescale == r, inv)
      M <- sapply(x, `[[`, "mean"); SE <- sapply(x, `[[`, "se_ess")
      w <- 1 / SE^2; mw <- rowSums(M * w) / rowSums(w)
      list(mean = rowMeans(M), mcse = apply(M, 1, sd) / sqrt(ncol(M)),
           chi2 = rowSums(w * (M - mw)^2),               # chain agreement vs ESS-based SEs
           accept = mean(vapply(x, `[[`, 0, "accept")))
   }
   a0 <- arm(FALSE); a1 <- arm(TRUE)
   data.frame(case = cn, entry = seq_along(a0$mean),
              mean_no_rescale = a0$mean, mean_rescale = a1$mean,
              mcse_no_rescale = a0$mcse, mcse_rescale = a1$mcse,
              z = (a1$mean - a0$mean) / sqrt(a0$mcse^2 + a1$mcse^2),
              chain_chi2_no_rescale = a0$chi2, chain_chi2_rescale = a1$chi2,
              rescale_accept = a1$accept)
}))
write_out(inv_df, "rescale_invariance.csv")
cat("\n(a) Invariance: 8 chains x 80000 post-burn-in iterations per arm (thin 10)\n")
for (cn in names(inv_cases)) {
   x <- inv_df[inv_df$case == cn, ]
   cat(sprintf(paste0("  %-12s %d entries: max |difference| %.4f, median MCSE %.4f, max |z| %.2f, ",
                      "share |z| > 2: %.2f (about 0.05 expected); chain-agreement chi2(7) median ",
                      "%.1f without / %.1f with rescale; rescale acceptance %.2f\n"),
               cn, nrow(x), max(abs(x$mean_rescale - x$mean_no_rescale)),
               median(c(x$mcse_no_rescale, x$mcse_rescale)), max(abs(x$z)), mean(abs(x$z) > 2),
               median(x$chain_chi2_no_rescale), median(x$chain_chi2_rescale), x$rescale_accept[1]))
}

# ── (b) mixing on set 3 ─────────────────────────────────────────────────────
mix_tasks <- expand.grid(chain = 1:4, nrun = c(16000, 64000), rescale = c(FALSE, TRUE),
                         theta = c("beta", "logit"), rep = 1:5, sc = c("k1_p5", "k2_p10"),
                         stringsAsFactors = FALSE)
mix <- run_parallel(split(mix_tasks, seq_len(nrow(mix_tasks))), function(g) {
   KP <- if (g$sc == "k1_p5") c(1, 5) else c(2, 10)
   d <- paper_data(KP[1], KP[2], 3, g$rep)
   set.seed(1000 * g$rep + 10 * g$chain + g$nrun / 16000)
   tm <- system.time(
      f <- factorverse:::linearMNL_cpp(d$X, g$nrun, g$nrun / 2, thin = g$nrun / 16000,
                                       k0 = KP[1], verbose = FALSE, rescale = g$rescale,
                                       theta_update = g$theta))[3]
   list(g = g, Lambda = f$Lambda_samps, Sigma = f$Sigma_samps, sec = unname(tm),
        theta_acc = mean(f$theta_accept),
        accept = if (g$rescale) mean(f$rescale_accept) else NA,
        step = if (g$rescale) mean(f$rescale_step) else NA)
})
key <- vapply(mix, function(m) paste(m$g$sc, m$g$rep, m$g$theta, m$g$rescale, m$g$nrun), "")
mix_df <- do.call(rbind, lapply(split(mix, key), function(ms) {
   g <- ms[[1]]$g
   KP <- if (g$sc == "k1_p5") c(1, 5) else c(2, 10)
   O <- paper_data(KP[1], KP[2], 3, g$rep)$params$Omega
   fit <- list(posterior = list(Lambda = abind::abind(lapply(ms, `[[`, "Lambda"), along = 3),
                                Sigma  = do.call(cbind, lapply(ms, `[[`, "Sigma"))),
               chains = length(ms))
   cv <- bfm_convergence(fit)
   data.frame(scenario = g$sc, rep = g$rep, theta_update = g$theta, rescale = g$rescale,
              nrun = g$nrun,
              offdiag_ratio = offdiag_ratio(omega_hat(fit$posterior$Lambda, fit$posterior$Sigma), O),
              chain_ratio_min = min(vapply(ms, function(m) offdiag_ratio(omega_hat(m$Lambda, m$Sigma), O), 0)),
              chain_ratio_max = max(vapply(ms, function(m) offdiag_ratio(omega_hat(m$Lambda, m$Sigma), O), 0)),
              rhat_median = median(cv$rhat), rhat_max = max(cv$rhat),
              theta_acc_min = min(vapply(ms, `[[`, 0, "theta_acc")),
              accept = mean(vapply(ms, `[[`, 0, "accept")),
              step = mean(vapply(ms, `[[`, 0, "step")),
              sec_per_chain = mean(vapply(ms, `[[`, 0, "sec")))
}))
mix_df <- mix_df[order(mix_df$scenario, mix_df$nrun, mix_df$theta_update, mix_df$rescale,
                       mix_df$rep), ]
write_out(mix_df, "rescale_mixing.csv")
cat("\n(b) Mixing on parameter set 3 (paper data, replicates 1-5, 4 chains each):\n")
options(width = 200)
print(mix_df[, setdiff(names(mix_df), "step")], digits = 3, row.names = FALSE)
cat("\nMeans over replicates:\n")
mix_df$samplecov_ratio <- vapply(seq_len(nrow(mix_df)), function(i) {
   KP <- if (mix_df$scenario[i] == "k1_p5") c(1, 5) else c(2, 10)
   d <- paper_data(KP[1], KP[2], 3, mix_df$rep[i]); offdiag_ratio(cov(d$X), d$params$Omega)
}, 0)
mix_df$chains_disagree <- mix_df$chain_ratio_max - mix_df$chain_ratio_min > 0.05
print(aggregate(cbind(offdiag_ratio, samplecov_ratio, rhat_median, rhat_max, chains_disagree,
                      theta_acc_min, accept, sec_per_chain) ~
                   scenario + nrun + theta_update + rescale, mix_df, function(v) round(mean(v), 3),
                na.action = na.pass), row.names = FALSE)
