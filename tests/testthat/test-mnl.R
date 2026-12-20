test_that("MNL runs, returns per-chain mean loadings and no median summaries", {
   dat <- small_data(N = 50, P = 6, K = 2)
   set.seed(4)
   fit <- quick_fit("mnl", dat, 2, chains = 2, nrun = 60, burn = 30)
   raw <- fit$fit[[1]]
   expect_true(all(c("Lambda_hat", "theta_accept") %in% names(raw)))
   expect_false("b_hat" %in% names(raw))
   # raw Lambda_hat is the posterior mean of the chain (as for the other samplers);
   # chain 1's draws are the first nrun - burn = 30 pooled draws
   expect_equal(raw$Lambda_hat, unname(apply(fit$posterior$Lambda[, , 1:30], c(1, 2), mean)))
   expect_length(raw$theta_accept, 2)
   expect_true(all(raw$theta_accept >= 0 & raw$theta_accept <= 1))
   # MNL scores are exactly zero when the latent indicator is off
   expect_true(any(fit$posterior$b == 0))
   expect_equal(dim(fit$Lambda_hat), c(6, 2, 2))
})

test_that("MNL with a single factor works", {
   dat <- small_data(N = 40, P = 5, K = 1)
   fit <- quick_fit("mnl", dat, 1)
   expect_equal(dim(fit$Lambda_hat), c(5, 1))
   expect_true(all(is.finite(fit$Omega_hat)))
})
