# theta_update_check.R ── compares the MNL theta updates (internal option
# theta_update of linearMNL_cpp): "beta" (independence MH, as in the authors'
# code since 9 Aug 2026), "logit" (random walk on logit(theta)) and "both" (one
# step of each per sweep). Exact score update, no rescaling move.
#
# (a) Set 3: the paper's (K, P) = (1, 5) and (2, 10) set 3 data (lambda = 5),
#     replicates 1-5, 4 chains of 16000 (burn 8000) and of 64000 (burn 32000,
#     thin 4), "logit" and "both". Same data and seeds as part (b) of
#     rescale_check.R, which has the "beta" results.
# (b) K = 1 Gaussian data of mnl_experiments.R (Lambda = 0.8, Sigma = 0.5 I,
#     N = 2000), replicates 1-10, one chain of 16000 (burn 8000), all three.
#
# (c) The set 3 comparison of "logit" and "both" again at 16000 iterations, with
#     40 chains per dataset and update (seeds not used in (a)). At (2, 10)
#     the chains of one fit can disagree, so the 4-chain results in (a) are too
#     noisy to rank the two. Differences are averaged over the 5 datasets, with
#     standard errors from the spread between chains (ESS) or between the 10
#     groups of 4 chains (R-hat).
#
# ESS is coda::effectiveSize. In (a) it is summed over the 4 chains, then
# averaged over the factors (theta) or the unique entries (Omega); it does not
# see disagreement between chains, so read it together with R-hat. At 64000
# iterations it is computed from the 8000 stored draws per chain.
#
#   Rscript paper_simulations/diagnostics/theta_update_check.R [--workers N]
source(file.path("paper_simulations", "diagnostics", "common.R"))
options(width = 200)

omega_ess <- function(Lambda, Sigma) {
   P <- dim(Lambda)[1]; ut <- which(upper.tri(diag(P), diag = TRUE))
   om <- vapply(seq_len(dim(Lambda)[3]), function(d) {
      L <- matrix(Lambda[, , d], P)
      o <- tcrossprod(L); diag(o) <- diag(o) + Sigma[, d]; o[ut]
   }, numeric(length(ut)))
   unname(effectiveSize(mcmc(t(om))))
}
mnl <- function(X, nrun, thin, K, theta)
   factorverse:::linearMNL_cpp(X, nrun, nrun / 2, thin = thin, k0 = K, verbose = FALSE,
                               theta_update = theta, diagnostics = TRUE)

# ── (a) set 3 ───────────────────────────────────────────────────────────────
scen <- list(k1_p5 = c(1, 5), k2_p10 = c(2, 10))
tasks <- expand.grid(chain = 1:4, nrun = c(16000, 64000), theta = c("logit", "both"),
                     rep = 1:5, sc = names(scen), stringsAsFactors = FALSE)
res <- run_parallel(split(tasks, seq_len(nrow(tasks))), function(g) {
   KP <- scen[[g$sc]]
   d <- paper_data(KP[1], KP[2], 3, g$rep)
   set.seed(1000 * g$rep + 10 * g$chain + g$nrun / 16000)
   tm <- system.time(f <- mnl(d$X, g$nrun, g$nrun / 16000, KP[1], g$theta))[3]
   list(g = g, Lambda = f$Lambda_samps, Sigma = f$Sigma_samps, sec = unname(tm),
        acc_beta = f$theta_accept_beta, acc_logit = f$theta_accept_logit,
        ess_theta = unname(effectiveSize(mcmc(f$theta_samps))),
        ess_omega = omega_ess(f$Lambda_samps, f$Sigma_samps))
})
key <- vapply(res, function(m) paste(m$g$sc, m$g$rep, m$g$theta, m$g$nrun), "")
set3 <- do.call(rbind, lapply(split(res, key), function(ms) {
   g <- ms[[1]]$g; KP <- scen[[g$sc]]
   d <- paper_data(KP[1], KP[2], 3, g$rep); O <- d$params$Omega
   fit <- list(posterior = list(Lambda = abind::abind(lapply(ms, `[[`, "Lambda"), along = 3),
                                Sigma  = do.call(cbind, lapply(ms, `[[`, "Sigma"))),
               chains = length(ms))
   cv <- bfm_convergence(fit)
   total <- function(el) rowSums(matrix(vapply(ms, `[[`, ms[[1]][[el]], el), ncol = length(ms)))
   acc <- function(el) unlist(lapply(ms, `[[`, el))
   et <- total("ess_theta"); eo <- total("ess_omega")
   data.frame(scenario = g$sc, nrun = g$nrun, theta_update = g$theta, rep = g$rep,
              offdiag_ratio = offdiag_ratio(omega_hat(fit$posterior$Lambda, fit$posterior$Sigma), O),
              samplecov_ratio = offdiag_ratio(cov(d$X), O),
              rhat_median = median(cv$rhat), rhat_max = max(cv$rhat),
              acc_beta = mean(acc("acc_beta")), acc_beta_min = min(acc("acc_beta")),
              acc_logit = mean(acc("acc_logit")), acc_logit_min = min(acc("acc_logit")),
              theta_ess = mean(et), omega_ess = mean(eo), omega_ess_min = min(eo),
              sec_per_chain = mean(vapply(ms, `[[`, 0, "sec")))
}))
set3 <- set3[order(set3$scenario, set3$nrun, set3$theta_update, set3$rep), ]
write_out(set3, "theta_update_set3.csv")
cat("\n(a) Parameter set 3, 4 chains per fit:\n")
print(set3, digits = 3, row.names = FALSE)
cat("\nMeans over replicates 1-5:\n")
print(aggregate(cbind(offdiag_ratio, samplecov_ratio, rhat_median, rhat_max, acc_beta, acc_logit,
                      theta_ess, omega_ess, omega_ess_min, sec_per_chain) ~
                   theta_update + nrun + scenario, set3, function(v) signif(mean(v), 4),
                na.action = na.pass), row.names = FALSE)

# ── (b) K = 1 Gaussian data ─────────────────────────────────────────────────
P <- 5
Omega <- tcrossprod(matrix(0.8, P, 1)) + diag(0.5, P)
tasks <- expand.grid(theta = c("beta", "logit", "both"), rep = 1:10, stringsAsFactors = FALSE)
k1 <- do.call(rbind, run_parallel(split(tasks, seq_len(nrow(tasks))), function(g) {
   set.seed(100 + 1000 * g$rep)                 # the datasets of mnl_experiments.R
   X <- matrix(rnorm(2000 * P), 2000) %*% chol(Omega)
   set.seed(101 + g$rep)
   tm <- system.time(f <- mnl(X, 16000, 1, 1, g$theta))[3]
   data.frame(theta_update = g$theta, rep = g$rep,
              offdiag_ratio = offdiag_ratio(omega_hat(f$Lambda_samps, f$Sigma_samps), Omega),
              theta_mean = mean(f$theta_samps),
              acc_beta = f$theta_accept_beta[1], acc_logit = f$theta_accept_logit[1],
              theta_ess = unname(effectiveSize(mcmc(f$theta_samps[, 1]))),
              omega_ess = mean(omega_ess(f$Lambda_samps, f$Sigma_samps)), sec = unname(tm))
}))
k1 <- k1[order(k1$theta_update, k1$rep), ]
write_out(k1, "theta_update_k1.csv")
cat("\n(b) K = 1 Gaussian data, N = 2000: mean (sd) over 10 datasets\n")
print(aggregate(cbind(offdiag_ratio, theta_mean, acc_beta, acc_logit, theta_ess, omega_ess, sec) ~
                   theta_update, k1, function(v) sprintf("%.3f (%.3f)", mean(v), sd(v)),
                na.action = na.pass), row.names = FALSE)

# ── (c) set 3, 40 chains per dataset and update ─────────────────────────────
# One task = one group of 4 chains; only summaries are returned, to save memory.
tasks <- expand.grid(group = 1:10, theta = c("logit", "both"), rep = 1:5, sc = names(scen),
                     stringsAsFactors = FALSE)
res <- run_parallel(split(tasks, seq_len(nrow(tasks))), function(g) {
   KP <- scen[[g$sc]]; P <- KP[2]
   d <- paper_data(KP[1], P, 3, g$rep)
   ut <- which(upper.tri(diag(P), diag = TRUE))
   ids <- (g$group - 1) * 4 + 1:4
   om <- array(0, c(8000, length(ut), 4))
   ch <- do.call(rbind, lapply(1:4, function(i) {
      set.seed(1e6 + 1000 * g$rep + ids[i] + if (g$theta == "both") 500 else 0)
      f <- mnl(d$X, 16000, 1, KP[1], g$theta)
      for (s in 1:8000) {
         o <- tcrossprod(matrix(f$Lambda_samps[, , s], P))
         diag(o) <- diag(o) + f$Sigma_samps[, s]
         om[s, , i] <<- o[ut]
      }
      Oh <- matrix(0, P, P); Oh[ut] <- colMeans(om[, , i])
      eo <- effectiveSize(mcmc(om[, , i]))
      data.frame(scenario = g$sc, rep = g$rep, theta_update = g$theta, chain = ids[i],
                 offdiag_ratio = offdiag_ratio(Oh, d$params$Omega),
                 theta_ess = mean(effectiveSize(mcmc(f$theta_samps))),
                 omega_ess = mean(eo), omega_ess_min = min(eo),
                 theta_moved_min = min(f$theta_accept))
   }))
   r <- vapply(seq_along(ut), function(e) posterior::rhat(om[, e, ]), 0)
   list(chains = ch,
        rhat = data.frame(scenario = g$sc, rep = g$rep, theta_update = g$theta,
                          group = g$group, rhat_median = median(r), rhat_max = max(r)))
})
chains <- do.call(rbind, lapply(res, `[[`, "chains"))
rh     <- do.call(rbind, lapply(res, `[[`, "rhat"))
write_out(chains, "theta_update_set3_chains.csv")
write_out(rh, "theta_update_set3_rhat.csv")
# mean over datasets of (both - logit), SE from the within-dataset spread
compare <- function(df, v, sc) {
   df <- df[df$scenario == sc, ]
   st <- function(th, fn) tapply(df[[v]][df$theta_update == th], df$rep[df$theta_update == th], fn)
   vm <- function(x) var(x) / length(x)
   diff <- mean(st("both", mean) - st("logit", mean))
   se <- sqrt(sum(st("both", vm) + st("logit", vm))) / 5
   data.frame(scenario = sc, measure = v, logit = mean(st("logit", mean)),
              both = mean(st("both", mean)), difference = diff, se = se, z = diff / se)
}
cmp <- do.call(rbind, lapply(names(scen), function(sc) rbind(
   do.call(rbind, lapply(c("offdiag_ratio", "theta_ess", "omega_ess", "omega_ess_min",
                           "theta_moved_min"), function(v) compare(chains, v, sc))),
   compare(rh, "rhat_median", sc), compare(rh, "rhat_max", sc))))
write_out(cmp, "theta_update_set3_compare.csv")
cat("\n(c) Set 3, 16000 iterations, 40 chains per dataset and update (ESS per chain):\n")
print(cmp, digits = 3, row.names = FALSE)
cat("smallest share of sweeps in which theta moved, any chain and factor:",
    format(min(chains$theta_moved_min), digits = 3), "\n")
