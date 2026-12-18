for (m in METHODS_ALL) {
   test_that(sprintf("%s: same seed gives identical output", m), {
      dat <- small_data(N = 40, P = 6, K = 2)
      set.seed(2024); a <- quick_fit(m, dat, 2, chains = 2)
      set.seed(2024); b <- quick_fit(m, dat, 2, chains = 2)
      a$time_sec <- b$time_sec <- NULL
      a$fit <- b$fit <- NULL
      expect_identical(a, b)
      set.seed(2025); d <- quick_fit(m, dat, 2, chains = 2)
      expect_false(identical(a$posterior$Lambda, d$posterior$Lambda))
   })
}

test_that("fitting restores the caller's RNG state after drawing chain seeds", {
   dat <- small_data()
   set.seed(77); fit <- quick_fit("bass", dat, 2, chains = 3)
   after <- .Random.seed
   set.seed(77); seeds <- sample.int(.Machine$integer.max, 3)
   expect_identical(fit$seeds, seeds)
   expect_identical(after, .Random.seed)
})

test_that("chain draws equal a direct sampler call with the chain seed", {
   dat <- small_data()
   set.seed(5); fit <- quick_fit("ssl", dat, 2, chains = 2, nrun = 50, burn = 25)
   set.seed(fit$seeds[2])
   raw <- factorverse:::linearSSL_cpp(X = dat, nrun = 50L, burn = 25L, k0 = 2L,
                                      verbose = FALSE)
   expect_equal(c(raw$Lambda_samps), c(fit$posterior$Lambda[, , 26:50]))
})

test_that("sim_replicate is reproducible and order-independent", {
   ps <- sim_params(P = 5, K = 1)
   r1 <- sim_replicate(ps[[3]], "mgps", 1, N = 40, p_idx = 3, b = 2, B = 5,
                       nrun = 40, burn = 20)
   set.seed(999); runif(10)   # disturb the global stream
   r2 <- sim_replicate(ps[[3]], "mgps", 1, N = 40, p_idx = 3, b = 2, B = 5,
                       nrun = 40, burn = 20)
   r1$time_sec <- r2$time_sec <- NULL
   expect_identical(r1, r2)
})
