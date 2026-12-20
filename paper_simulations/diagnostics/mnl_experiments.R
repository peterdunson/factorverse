# mnl_experiments.R ── separates sampler error from misspecification for MNL.
#
# One factor, P = 5, Lambda = 0.8, Sigma = 0.5 I (Omega: diagonal 1.14,
# off-diagonal 0.64), N = 2000 and 200, nrun 16000, burn 8000, k0 = 1.
#   data "gauss": Gaussian scores (the data of tests/testthat/test-accuracy.R
#                 for replicate 0, seed 100)
#   data "mnl":   scores from the MNL model itself: Z_i ~ Bernoulli(0.3),
#                 b_i | Z_i = 1 ~ pMOM with psi = 1/(3 * 0.3) (E b^2 = 1)
# Sampler variants (internal options of linearMNL_cpp):
#   b     "mh1" (one random-walk MH proposal, as in the authors' code before
#         13 Dec 2026) or "exact"
#   theta "beta" (independence MH, Beta proposal, as in the authors' code since
#         9 Aug 2026) or "logit" (random walk)
# Replicate 0 is the primary dataset; replicates 1-10 are further datasets.
#
#   Rscript paper_simulations/diagnostics/mnl_experiments.R [--workers N]
source(file.path("paper_simulations", "diagnostics", "common.R"))

P <- 5
Lambda <- matrix(0.8, P, 1)
Sigma  <- diag(0.5, P)
Omega  <- tcrossprod(Lambda) + Sigma
off <- upper.tri(Omega)
ut  <- which(upper.tri(Omega, diag = TRUE))

# pMOM(psi): b = sqrt(psi) * z, with z^2 ~ chi^2_3 and a random sign
rpmom <- function(n, psi) sqrt(rchisq(n, 3)) * sample(c(-1, 1), n, TRUE) * sqrt(psi)

make_data <- function(type, N, seed) {
   set.seed(seed)
   if (type == "gauss")
      return(matrix(rnorm(N * P), N) %*% chol(Omega))
   Z <- rbinom(N, 1, 0.3)
   b <- numeric(N)
   b[Z == 1] <- rpmom(sum(Z), 1 / (3 * 0.3))
   b %*% t(Lambda) + matrix(rnorm(N * P), N) %*% sqrt(Sigma)
}

run_one <- function(cfg) {
   X <- make_data(cfg$data, cfg$N, cfg$data_seed)
   set.seed(cfg$chain_seed)
   tm <- system.time(
      f <- factorverse:::linearMNL_cpp(X, nrun = 16000, burn = 8000, k0 = 1,
                                       verbose = FALSE, b_update = cfg$b,
                                       theta_update = cfg$theta, diagnostics = TRUE))[3]
   L <- f$Lambda_samps[, 1, ]
   om <- vapply(seq_len(ncol(L)), function(d) {
      o <- tcrossprod(L[, d]); diag(o) <- diag(o) + f$Sigma_samps[, d]; o[ut]
   }, numeric(length(ut)))
   Oh <- matrix(0, P, P); Oh[ut] <- rowMeans(om); Oh[lower.tri(Oh)] <- t(Oh)[lower.tri(Oh)]
   S <- cov(X)
   data.frame(data = cfg$data, N = cfg$N, b = cfg$b, theta_upd = cfg$theta,
              rep = cfg$rep, data_seed = cfg$data_seed,
              diag_hat = mean(diag(Oh)), off_hat = mean(Oh[off]),
              max_abs_err = max(abs(Oh - Omega)),
              diag_samplecov = mean(diag(S)), off_samplecov = mean(S[off]),
              theta_mean = mean(f$theta_samps), theta_acc = f$theta_accept[1],
              theta_ess = unname(effectiveSize(mcmc(f$theta_samps[, 1]))),
              zfrac = mean(f$zfrac_samps), b_acc = f$b_accept,
              theta_step = f$theta_step[1],
              ess_omega = mean(effectiveSize(mcmc(t(om)))), sec = unname(tm))
}

grid <- expand.grid(data = c("gauss", "mnl"), N = c(2000, 200), b = c("mh1", "exact"),
                    theta = c("beta", "logit"), rep = 0:10, stringsAsFactors = FALSE)
grid$data_seed  <- ifelse(grid$data == "gauss", 100, 200) + 1000 * grid$rep
grid$chain_seed <- 101 + grid$rep
out <- do.call(rbind, run_parallel(split(grid, seq_len(nrow(grid))), run_one))
write_out(out, "mnl_experiments.csv")

options(width = 200)
p <- out[out$rep == 0, ]
p <- p[order(p$data, -p$N, p$theta_upd, p$b), ]
cat("\nPrimary datasets (rep 0). Truth: diagonal 1.14, off-diagonal 0.64.\n")
print(p[, c("data", "N", "b", "theta_upd", "diag_hat", "off_hat", "diag_samplecov",
            "off_samplecov", "theta_mean", "theta_acc", "theta_ess", "zfrac",
            "ess_omega", "sec")], digits = 3, row.names = FALSE)
cat("\nReplicates 1-10: mean (sd) over datasets\n")
r <- out[out$rep > 0, ]
ag <- aggregate(cbind(diag_hat, off_hat, off_samplecov, max_abs_err, theta_mean,
                      theta_acc, theta_ess, zfrac, ess_omega) ~ data + N + b + theta_upd,
                r, function(v) sprintf("%.3f (%.3f)", mean(v), sd(v)))
print(ag[order(ag$data, -ag$N, ag$theta_upd, ag$b), ], row.names = FALSE)
