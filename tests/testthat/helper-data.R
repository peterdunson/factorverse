# Small datasets shared by the tests.
METHODS_ALL <- c("mgps", "ssl", "dl", "hs", "bass", "mnl")

small_data <- function(N = 60, P = 6, K = 2, seed = 11) {
   ps <- sim_params(P = P, K = K)
   sim_data(ps[[1]], N = N, seed = seed)
}

quick_fit <- function(method, dat, k0, chains = 1, nrun = 60, burn = 30, ...) {
   fit_bfm(method, dat, k0 = k0, chains = chains, nrun = nrun, burn = burn,
           verbose = FALSE, ...)
}
