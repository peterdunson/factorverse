# With N = 2000 observations from a one-factor model, every method should
# recover the marginal covariance closely. The tolerances are a few times the
# sampling error of the sample covariance at this N (mean absolute error of
# cov(dat) itself is about 0.05 here, maximum about 0.08).

accuracy_fit <- function(m) {
   P <- 5
   Lambda <- matrix(0.8, P, 1)
   Sigma  <- diag(0.5, P)
   Omega  <- tcrossprod(Lambda) + Sigma
   set.seed(100)
   dat <- matrix(rnorm(2000 * P), 2000) %*% chol(Omega)
   set.seed(101)
   fit <- fit_bfm(m, dat, k0 = 1, chains = 1, nrun = 1500, burn = 750,
                  verbose = FALSE, keep_fit = FALSE)
   list(err = abs(fit$Omega_hat - Omega), fit = fit)
}

# MNL is included: with the single MH score step of the authors' code before
# 13 Dec 2026 (internal option b_update = "mh1") it recovers covariances of about
# 0.30 for a truth of 0.64 here; the exact score draw (the default) fixes this. See
# test-mnl-internal.R and paper_simulations/diagnostics/.
for (m in METHODS_ALL) {
   test_that(sprintf("%s recovers Omega (K = 1, P = 5, N = 2000)", m), {
      skip_on_cran()
      r <- accuracy_fit(m)
      expect_lt(max(r$err), 0.15)
      expect_lt(mean(r$err), 0.08)
   })
}
