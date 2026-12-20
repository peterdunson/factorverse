# validate_exact.R ── checks the exact draw of an MNL score given Z = 1.
#
# Target density: f(x) propto x^2 exp(-a (x + d/a)^2), i.e. x^2 N(x; m, s^2)
# with m = -d/a, s^2 = 1/(2a). For each (a, d) pair, 1e5 draws are compared
# with the numerically normalized density (adaptive quadrature on a fine grid)
# by a KS test; then 40 independent replicates per pair are tested against
# the closed-form CDF, and the 40 p-values are checked for uniformity.
#
#   Rscript paper_simulations/diagnostics/validate_exact.R
source(file.path("paper_simulations", "diagnostics", "common.R"))

pairs <- rbind(c(3.65, -2.5),   # typical of K = 1, P = 5, Lambda = 0.8, Sigma = 0.5
               c(1, 0),         # d = 0 (symmetric, bimodal)
               c(1, 1e-4),      # d near 0
               c(0.5, -1e-3),
               c(1, -20),       # d/a = -20 (m = +20)
               c(0.05, 2),      # d/a = 40, wide
               c(400, 300),     # very narrow
               c(2, 1))

cdf_closed <- function(a, d) {
   m <- -d / a; s <- 1 / sqrt(2 * a)
   function(x) {
      u <- (x - m) / s
      ((m^2 + s^2) * pnorm(u) - (2 * m * s + s^2 * u) * dnorm(u)) / (m^2 + s^2)
   }
}

cdf_numeric <- function(a, d) {
   m <- -d / a; s <- 1 / sqrt(2 * a)
   logf <- function(x) -a * (x - m)^2 + 2 * log(abs(x))
   ref  <- logf(m + sign(m + (m == 0)) * s)              # scale for stability
   f    <- function(x) exp(logf(x) - ref)
   lo <- min(m, 0) - 12 * s - 12 * sqrt(1 / a)
   hi <- max(m, 0) + 12 * s + 12 * sqrt(1 / a)
   brk  <- sort(unique(c(seq(lo, hi, length.out = 4001), 0, m)))
   cell <- vapply(seq_len(length(brk) - 1), function(i)
      integrate(f, brk[i], brk[i + 1], rel.tol = 1e-10)$value, 0)
   approxfun(brk, c(0, cumsum(cell)) / sum(cell), yleft = 0, yright = 1)
}

single <- do.call(rbind, run_parallel(seq_len(nrow(pairs)), function(r) {
   a <- pairs[r, 1]; d <- pairs[r, 2]
   Fn <- cdf_numeric(a, d)
   set.seed(r)
   x <- factorverse:::mnl_rpos_b_exact_cpp(1e5, a, d)
   kt <- suppressWarnings(ks.test(x, Fn))
   m <- -d / a; s2 <- 1 / (2 * a)
   data.frame(a = a, d = d, d_over_a = d / a, n = length(x),
              KS_D = unname(kt$statistic), KS_p = kt$p.value,
              mean_draw = mean(x), mean_exact = (m^3 + 3 * m * s2) / (m^2 + s2),
              frac_pos = mean(x > 0), frac_pos_exact = 1 - Fn(0))
}))
cat("\nOne run of 1e5 draws per pair, against the numerically normalized density:\n")
print(single, digits = 4, row.names = FALSE)

reps <- do.call(rbind, run_parallel(seq_len(nrow(pairs)), function(r) {
   a <- pairs[r, 1]; d <- pairs[r, 2]; Fc <- cdf_closed(a, d)
   p <- vapply(1:40, function(k) {
      set.seed(5000 + 100 * r + k)
      ks.test(factorverse:::mnl_rpos_b_exact_cpp(1e5, a, d), Fc)$p.value
   }, 0)
   data.frame(a = a, d = d, reps = 40, share_p_below_0.05 = mean(p < 0.05),
              uniformity_p = ks.test(p, "punif")$p.value)
}))
cat("\n40 replicates of 1e5 draws per pair (closed-form CDF): KS p-values should be uniform\n")
print(reps, digits = 3, row.names = FALSE)

write_out(single, "validate_exact_single.csv")
write_out(reps, "validate_exact_replicates.csv")
