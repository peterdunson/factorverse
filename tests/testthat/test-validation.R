test_that("bad method is rejected", {
   dat <- small_data()
   expect_error(quick_fit("pca", dat, 2), "Unknown method 'pca'")
   expect_error(quick_fit(c("mgps", "dl"), dat, 2), "single string")
   expect_error(quick_fit(NA_character_, dat, 2), "single string")
   expect_error(quick_fit(3, dat, 2), "single string")
})

test_that("method name is case-insensitive", {
   dat <- small_data()
   expect_silent(fit <- quick_fit("MGPS", dat, 2))
   expect_equal(fit$method, "mgps")
})

test_that("bad k0 is rejected", {
   dat <- small_data(P = 6)
   expect_error(quick_fit("mgps", dat, -1), "non-negative whole number")
   expect_error(quick_fit("mgps", dat, 1.5), "non-negative whole number")
   expect_error(quick_fit("mgps", dat, NA), "non-negative whole number")
   expect_error(quick_fit("mgps", dat, c(1, 2)), "non-negative whole number")
   expect_error(quick_fit("mgps", dat, 7), "cannot exceed the number of variables")
   expect_error(fit_bfm("mgps", dat), "'k0' \\(number of factors\\) must be supplied")
})

test_that("burn must be smaller than nrun, and iteration counts must be counts", {
   dat <- small_data()
   expect_error(quick_fit("mgps", dat, 2, nrun = 50, burn = 50), "must be less than 'nrun'")
   expect_error(quick_fit("mgps", dat, 2, nrun = 50, burn = 80), "must be less than 'nrun'")
   expect_error(quick_fit("mgps", dat, 2, nrun = 50.5, burn = 10), "'nrun'")
   expect_error(quick_fit("mgps", dat, 2, nrun = 50, burn = -1), "'burn'")
   expect_error(quick_fit("mgps", dat, 2, chains = 0), "'chains'")
})

test_that("non-numeric data are rejected", {
   dat <- small_data()
   chr <- matrix(as.character(dat), nrow = nrow(dat))
   expect_error(quick_fit("mgps", chr, 2), "numeric matrix")
   df <- as.data.frame(dat); df$grp <- factor(rep(c("a", "b"), length.out = nrow(df)))
   expect_error(quick_fit("mgps", df, 2), "non-numeric column\\(s\\): grp")
   expect_error(quick_fit("mgps", list(1, 2), 2), "numeric matrix")
   expect_error(quick_fit("mgps", dat[1, , drop = FALSE], 2), "at least 2 rows")
})

test_that("a numeric data frame is accepted", {
   dat <- small_data()
   expect_silent(fit <- quick_fit("dl", as.data.frame(dat), 2))
   expect_equal(dim(fit$Omega_hat), c(ncol(dat), ncol(dat)))
})

test_that("missing and infinite values are rejected with a clear message", {
   dat <- small_data()
   dat_na <- dat; dat_na[3, 2] <- NA; dat_na[5, 1] <- NA
   expect_error(quick_fit("mgps", dat_na, 2), "contains 2 missing value\\(s\\)")
   dat_inf <- dat; dat_inf[1, 1] <- Inf
   expect_error(quick_fit("mgps", dat_inf, 2), "infinite")
})

test_that("validation errors do not consume random numbers", {
   dat <- small_data()
   set.seed(3); before <- .Random.seed
   try(quick_fit("mgps", dat, -1), silent = TRUE)
   expect_identical(.Random.seed, before)
})
