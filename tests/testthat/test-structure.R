for (m in METHODS_ALL) for (ch in 1:2) {
   test_that(sprintf("%s output structure with chains = %d", m, ch), {
      N <- 40; P <- 6; K <- 2; nrun <- 40; burn <- 20; S <- nrun - burn
      dat <- small_data(N = N, P = P, K = K)
      set.seed(1)
      fit <- quick_fit(m, dat, K, chains = ch, nrun = nrun, burn = burn)

      expect_named(fit, c("fit", "posterior", "Lambda_hat", "Omega_hat", "seeds",
                          "time_sec", "chains", "method"), ignore.order = TRUE)
      expect_equal(fit$chains, ch)
      expect_length(fit$seeds, ch)
      expect_length(fit$time_sec, ch)
      expect_true(all(fit$time_sec >= 0))
      expect_length(fit$fit, ch)

      po <- fit$posterior
      expect_equal(dim(po$Lambda), c(P, K, ch * S))
      expect_equal(dim(po$b), c(N, K, ch * S))
      expect_equal(dim(po$Sigma), c(P, ch * S))
      expect_length(po$K_samps, ch * S)
      expect_true(all(po$Sigma > 0))
      expect_false(anyNA(po$Lambda))

      # Lambda_hat: per-chain posterior means, never pooled
      if (ch == 1) {
         expect_true(is.matrix(fit$Lambda_hat))
         expect_equal(dim(fit$Lambda_hat), c(P, K))
         expect_equal(fit$Lambda_hat, apply(po$Lambda, c(1, 2), mean),
                      ignore_attr = TRUE)
      } else {
         expect_equal(dim(fit$Lambda_hat), c(P, K, ch))
         for (c in seq_len(ch)) {
            idx <- ((c - 1) * S + 1):(c * S)
            expect_equal(fit$Lambda_hat[, , c],
                         apply(po$Lambda[, , idx, drop = FALSE], c(1, 2), mean),
                         ignore_attr = TRUE)
         }
      }

      # Omega_hat: elementwise posterior mean of Lambda Lambda' + diag(Sigma)
      om <- matrix(0, P, P)
      for (d in seq_len(ch * S))
         om <- om + tcrossprod(matrix(po$Lambda[, , d], P)) + diag(po$Sigma[, d])
      expect_equal(fit$Omega_hat, om / (ch * S), tolerance = 1e-10)
      expect_true(isSymmetric(fit$Omega_hat))
   })
}

test_that("keep_* switches drop the corresponding elements", {
   dat <- small_data()
   fit <- quick_fit("hs", dat, 2, keep_fit = FALSE, keep_Lambda_hat = FALSE,
                    keep_scores = FALSE)
   expect_null(fit$fit)
   expect_null(fit$Lambda_hat)
   expect_null(fit$posterior$b)
   expect_false(is.null(fit$Omega_hat))
   fit2 <- quick_fit("hs", dat, 2, keep_posterior = FALSE)
   expect_null(fit2$posterior)
})

test_that("draws are stored once: in $posterior, or in $fit without it", {
   dat <- small_data()
   draws <- c("Lambda_samps", "b_samps", "Sigma_samps", "K_samps")
   for (m in c("ssl", "bass", "mnl")) {
      set.seed(8)
      a <- quick_fit(m, dat, 2, chains = 2)
      for (ch in a$fit) {
         expect_false(any(draws %in% names(ch)))
         expect_true("Lambda_hat" %in% names(ch))
      }
      # method-specific per-chain output is kept
      extra <- switch(m, ssl = "Theta_samps", bass = c("Z_samps", "Pi_samps"),
                      mnl = "theta_accept")
      expect_true(all(extra %in% names(a$fit[[1]])))
      # without $posterior, $fit carries the (only) copy of the draws
      set.seed(8)
      b <- quick_fit(m, dat, 2, chains = 2, keep_posterior = FALSE)
      expect_true(all(draws %in% names(b$fit[[2]])))
      S <- dim(b$fit[[1]]$Lambda_samps)[3]
      expect_identical(unname(b$fit[[2]]$Lambda_samps),
                       unname(a$posterior$Lambda[, , S + seq_len(S)]))
      expect_identical(a$Omega_hat, b$Omega_hat)
   }
})

test_that("k0 = 0 uses floor(3 log P) factors", {
   dat <- small_data(P = 6)
   fit <- quick_fit("mgps", dat, 0)
   expect_equal(ncol(fit$Lambda_hat), floor(3 * log(6)))
})

test_that("bfm_convergence returns split R-hat for every unique Omega entry", {
   dat <- small_data(N = 50, P = 4, K = 1)
   set.seed(2)
   fit <- quick_fit("mgps", dat, 1, chains = 3, nrun = 80, burn = 40)
   conv <- bfm_convergence(fit)
   expect_equal(nrow(conv), 4 * 5 / 2)
   expect_named(conv, c("i", "j", "rhat", "rhat_basic"))
   expect_true(all(conv$i <= conv$j))
   expect_true(all(is.finite(conv$rhat)) && all(conv$rhat > 0.9))
   # matches posterior::rhat on the reconstructed draws of one entry
   S <- 40
   draws <- vapply(seq_len(3 * S), function(d) {
      L <- matrix(fit$posterior$Lambda[, , d], 4)
      (tcrossprod(L) + diag(fit$posterior$Sigma[, d]))[2, 3]
   }, numeric(1))
   expect_equal(conv$rhat[conv$i == 2 & conv$j == 3],
                posterior::rhat(matrix(draws, S, 3)))
   one <- quick_fit("mgps", dat, 1, chains = 1)
   expect_error(bfm_convergence(one), "at least 2 chains")
})

test_that("sim_replicate records seeds and metrics", {
   ps <- sim_params(P = 5, K = 1)
   row <- sim_replicate(ps[[1]], "dl", k0 = 1, N = 50, p_idx = 2, b = 3, B = 10,
                        nrun = 60, burn = 30, compute_ess = TRUE)
   expect_equal(row$data_seed, 42 + 2 * 10 + 3)
   set.seed(row$data_seed); invisible(sim_data(ps[[1]], 50))
   expect_equal(row$chain_seed, sample.int(.Machine$integer.max, 1))
   expect_true(all(c("mse_Omega", "cover_Omega", "time_sec", "ess_mean",
                     "ess_per_sec") %in% names(row)))
   expect_true(row$ess_mean > 0)
})
