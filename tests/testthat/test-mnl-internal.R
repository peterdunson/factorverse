# Internal MNL sampler options (not reachable from fit_bfm / run_rcpp_model):
# b_update = "mh1" (the single MH proposal of the authors' code before 13 Dec 2026),
# theta_update ("beta", "logit", "both"), rescale, diagnostics. The default path
# is also covered by test-mnl.R, test-accuracy.R and test-determinism.R.

test_that("exact score sampler matches its target density (KS)", {
   # Target: f(x) propto x^2 exp(-a (x + d/a)^2) = x^2 N(x; m, s^2), m = -d/a,
   # s^2 = 1/(2a). Closed-form CDF with u = (x - m)/s:
   #   F = [(m^2 + s^2) Phi(u) - (2 m s + s^2 u) phi(u)] / (m^2 + s^2)
   cdf <- function(a, d) {
      m <- -d / a; s <- 1 / sqrt(2 * a)
      function(x) {
         u <- (x - m) / s
         ((m^2 + s^2) * pnorm(u) - (2 * m * s + s^2 * u) * dnorm(u)) / (m^2 + s^2)
      }
   }
   pairs <- list(c(3.65, -2.5), c(1, 0), c(1, -20), c(400, 300))
   for (k in seq_along(pairs)) {
      a <- pairs[[k]][1]; d <- pairs[[k]][2]
      set.seed(20 + k)
      x <- factorverse:::mnl_rpos_b_exact_cpp(2e4, a, d)
      expect_gt(stats::ks.test(x, cdf(a, d))$p.value, 0.001)
   }
})

test_that("internal options are validated and diagnostics are opt-in", {
   set.seed(1)
   X <- matrix(rnorm(100 * 4), 100)
   f <- factorverse:::linearMNL_cpp(X, 40, 20, k0 = 1, verbose = FALSE)
   expect_null(f$theta_samps)
   expect_null(f$b_accept)
   g <- factorverse:::linearMNL_cpp(X, 40, 20, k0 = 1, verbose = FALSE,
                                    b_update = "exact", theta_update = "logit",
                                    diagnostics = TRUE)
   expect_equal(dim(g$theta_samps), c(20L, 1L))
   expect_equal(dim(g$zfrac_samps), c(20L, 1L))
   expect_true(all(g$theta_samps > 0 & g$theta_samps < 1))
   expect_error(factorverse:::linearMNL_cpp(X, 40, 20, k0 = 1, verbose = FALSE,
                                            b_update = "nope"), "b_update")
   expect_error(factorverse:::linearMNL_cpp(X, 40, 20, k0 = 1, verbose = FALSE,
                                            theta_update = "nope"), "theta_update")
})

# CDF of the theta full conditional at fixed n1 = sum(Z_k), S = sum(b_k^2), from
# the density theta^(a-1+2.5 n1) (1-theta)^(b-1+n-n1) exp(-1.5 theta S), a = 1,
# b = 5, normalized numerically on a logit grid (trapezoidal rule in theta).
theta_cdf <- function(n1, n, S) {
   g <- plogis(seq(-14, 14, length.out = 20001))
   l <- 2.5 * n1 * log(g) + (4 + n - n1) * log1p(-g) - 1.5 * g * S
   w <- exp(l - max(l))
   cum <- c(0, cumsum((w[-1] + w[-length(w)]) / 2 * diff(g)))
   stats::approxfun(g, cum / max(cum), yleft = 0, yright = 1)
}
# (n1, n, S): typical; small counts, where dropping the Jacobian of the logit
# transform would shift the distribution visibly
theta_cases <- list(c(60, 200, 200), c(3, 10, 40))
theta_ks_p <- function(option, case) {
   set.seed(5)
   x <- factorverse:::mnl_theta_chain_cpp(202000, 2000, case[1], case[2], case[3], option)
   x <- x[seq(1, length(x), by = 40)]            # thinned to near independence
   suppressWarnings(stats::ks.test(x, theta_cdf(case[1], case[2], case[3]))$p.value)
}
theta_fit <- function(option) {
   P <- 5
   Omega <- tcrossprod(matrix(0.8, P, 1)) + diag(0.5, P)
   set.seed(100)
   dat <- matrix(rnorm(2000 * P), 2000) %*% chol(Omega)
   set.seed(101)
   f <- factorverse:::linearMNL_cpp(dat, 1500, 750, k0 = 1, verbose = FALSE,
                                    theta_update = option, diagnostics = TRUE)
   f$max_err <- max(abs(factorverse:::omega_posterior_mean(f$Lambda_samps, f$Sigma_samps) - Omega))
   f
}

test_that("theta_update = 'beta' targets the theta full conditional", {
   skip_on_cran()
   for (case in theta_cases) expect_gt(theta_ks_p("beta", case), 0.001)
   f <- theta_fit("beta")
   expect_lt(f$max_err, 0.15)
   expect_gt(f$theta_accept_beta, 0.4)
   expect_true(is.na(f$theta_accept_logit))
   expect_equal(f$theta_accept, f$theta_accept_beta)
})

test_that("theta_update = 'logit' targets the theta full conditional", {
   skip_on_cran()
   for (case in theta_cases) expect_gt(theta_ks_p("logit", case), 0.001)
   f <- theta_fit("logit")
   expect_lt(f$max_err, 0.15)
   # the step size is tuned towards 44% acceptance during burn-in
   expect_true(f$theta_accept_logit > 0.3 && f$theta_accept_logit < 0.6)
   expect_true(is.na(f$theta_accept_beta))
   expect_equal(f$theta_accept, f$theta_accept_logit)
})

test_that("theta_update = 'both' targets the theta full conditional and does not get stuck", {
   skip_on_cran()
   for (case in theta_cases) expect_gt(theta_ks_p("both", case), 0.001)
   f <- theta_fit("both")
   expect_lt(f$max_err, 0.15)
   expect_gt(f$theta_accept_beta, 0.4)
   expect_true(f$theta_accept_logit > 0.3 && f$theta_accept_logit < 0.6)
   # theta_accept counts the sweeps in which either step moved theta
   expect_gte(f$theta_accept, max(f$theta_accept_beta, f$theta_accept_logit))
   # As on parameter set 3: the Beta proposal sits away from the full
   # conditional, so that step alone never moves.
   stuck <- c(150, 200, 360)
   set.seed(5)
   expect_equal(var(factorverse:::mnl_theta_chain_cpp(5000, 0, stuck[1], stuck[2], stuck[3],
                                                      "beta")), 0)
   expect_gt(theta_ks_p("both", stuck), 0.001)
})

test_that("b_update = 'mh1' reproduces the reference implementation's shrinkage", {
   skip_on_cran()
   # Same data as test-accuracy.R, where the default (exact) update recovers
   # Omega. The single MH score step (the authors' code before 13 Dec 2026)
   # shrinks the covariances by about half while the diagonal stays close. This
   # documents why "mh1" is not the default.
   P <- 5
   Lambda <- matrix(0.8, P, 1)
   Sigma  <- diag(0.5, P)
   Omega  <- tcrossprod(Lambda) + Sigma
   set.seed(100)
   dat <- matrix(rnorm(2000 * P), 2000) %*% chol(Omega)
   set.seed(101)
   f <- factorverse:::linearMNL_cpp(dat, 1500, 750, k0 = 1, verbose = FALSE,
                                    b_update = "mh1")
   Oh <- factorverse:::omega_posterior_mean(f$Lambda_samps, f$Sigma_samps)
   off <- upper.tri(Omega)
   expect_lt(mean(Oh[off]) / mean(Omega[off]), 0.65)
   expect_lt(max(abs(diag(Oh) - diag(Omega))), 0.2)
})

test_that("rescale move: acceptance is reported and Omega is recovered", {
   skip_on_cran()
   P <- 5
   Lambda <- matrix(0.8, P, 1)
   Omega  <- tcrossprod(Lambda) + diag(0.5, P)
   set.seed(100)
   dat <- matrix(rnorm(2000 * P), 2000) %*% chol(Omega)
   set.seed(101)
   f <- factorverse:::linearMNL_cpp(dat, 1500, 750, k0 = 1, verbose = FALSE,
                                    rescale = TRUE)
   expect_true(f$rescale_accept > 0.1 && f$rescale_accept < 0.8)
   expect_gt(f$rescale_step, 0)
   Oh <- factorverse:::omega_posterior_mean(f$Lambda_samps, f$Sigma_samps)
   expect_lt(max(abs(Oh - Omega)), 0.15)
   g <- factorverse:::linearMNL_cpp(dat, 40, 20, k0 = 1, verbose = FALSE)
   expect_null(g$rescale_accept)
})
