# mnl_rv_check.R ── Scenarios 1 and 2 of Huang, Zorzetto and De Vito
# (arXiv:2412.00304v2, Tables 1 and 2) for MNL with the exact and the "mh1"
# score update, and for MGPS.
#
# Data (n = 100, p = 20, k = 3; 50 replicates per scenario):
#   Scenario 1: theta_h = 0.4 for all h; Scenario 2: theta = (0.8, 0.6, 0.4)
#   Z_ih ~ Bern(theta_h); eta_ih = 0 if Z_ih = 0, else pMOM(psi = 0.5)
#   Lambda_jh ~ N(0, 1); sigma_j^2 ~ Unif(0, 1); y_i ~ N(Lambda eta_i, Sigma)
# Every quantity, Lambda and Sigma included, is redrawn in each replicate.
# The fitted model differs from this design in one respect: it sets
# psi_h = 1 / (3 theta_h), while the data have psi = 0.5 for every theta_h.
#
# Seeds as in the pipeline: data seed 42 + scenario * 50 + b, then one
# sample.int() draw for the chain seed, the same for all three fits.
# Fits: one chain, k0 = 3 (true k), 16000 iterations, burn-in 8000, default
# theta update.
#
# RV coefficients between a true and an estimated configuration matrix S, S0
# (S = posterior mean over draws of Lambda Lambda' or eta eta'):
#   rv_*      tr(S S0) / sqrt(tr(S^2) tr(S0^2)), the coefficient of Robert and
#             Escoufier (1976) for S = X X' (no centring), as in sim_replicate()
#   rv_ref_*  the convention of the authors' code (y1jHuang/BFMAN, mdl.R), which
#             passes the matrices S and S0 themselves to FactoMineR::coeffRV():
#             the same formula applied to X X' with X = S column-centred. It is
#             closer to 1. (The authors use posterior medians of Lambda and eta
#             to form S, estimate k, and run 25000 iterations.)
#
#   rv_unit_* as rv_*, against the truth rescaled to the fitted models' unit
#             score variance: Lambda V Lambda' and eta V^-1 eta', with
#             V = diag(3 psi theta_h).
#   ceiling_* rv_* of that rescaled truth itself, i.e. what a perfect fit would
#             get. It is 1 in Scenario 1 (V is a multiple of I) and below 1 in
#             Scenario 2, where the relative scale of the factors differs
#             between the data (psi fixed) and the models (unit variance).
#
# cov_ratio: RV ignores scale, so it cannot see covariances that are shrunk by a
# common factor. cov_ratio is the regression slope of the off-diagonal entries
# of the posterior mean of Lambda Lambda' on the true covariances
# Lambda diag(3 psi theta_h) Lambda' (the data have Var(eta_h) = 3 psi theta_h =
# 1.5 theta_h, the fitted models have Var(eta_h) = 1). 1 = recovered.
#
# theta: the factors of a fit have no fixed order, so each draw is matched to
# the true factors by the permutation with the largest total |cosine| between
# loading columns. match_cos is the mean |cosine| of the matched columns: near
# 1, the fitted factors are the true ones; lower values mean rotated or mixed
# factors, for which theta_h has no direct counterpart.
#
#   Rscript paper_simulations/diagnostics/mnl_rv_check.R [--workers N]
source(file.path("paper_simulations", "diagnostics", "common.R"))
options(width = 200)

N <- 100; P <- 20; K <- 3; B <- 50; PSI <- 0.5
NRUN <- 16000; BURN <- 8000
theta_true <- list(c(0.4, 0.4, 0.4), c(0.8, 0.6, 0.4))

# Exact pMOM(psi) draws: density x^2 exp(-x^2 / (2 psi)) / sqrt(2 pi psi^3)
rpmom <- function(n, psi) sample(c(-1, 1), n, TRUE) * sqrt(psi * rchisq(n, 3))

make_data <- function(sc, b) {
   data_seed <- 42 + sc * B + b
   set.seed(data_seed)
   Lambda <- matrix(rnorm(P * K), P)
   sigma2 <- runif(P)
   Z   <- sapply(theta_true[[sc]], function(th) rbinom(N, 1, th))
   eta <- Z * matrix(rpmom(N * K, PSI), N)
   Y   <- eta %*% t(Lambda) + matrix(rnorm(N * P), N) %*% diag(sqrt(sigma2))
   list(Y = Y, Lambda = Lambda, eta = eta, zfrac = colMeans(Z), data_seed = data_seed,
        chain_seed = sample.int(.Machine$integer.max, 1))
}

rv <- function(S, S0) sum(S * S0) / sqrt(sum(S^2) * sum(S0^2))
rv_ref <- function(S, S0) {
   cp <- function(M) tcrossprod(scale(M, center = TRUE, scale = FALSE))
   rv(cp(S), cp(S0))
}
# Posterior mean of A A' for an m x K x D array of draws of A
mean_tcrossprod <- function(A) tcrossprod(matrix(A, dim(A)[1])) / dim(A)[3]

perms <- rbind(c(1, 2, 3), c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), c(3, 2, 1))
# For each draw, the fitted column matched to each true column (D x K), and the
# |cosines| of the matched pairs (D x K)
match_draws <- function(A, A0) {
   D  <- dim(A)[3]
   X  <- matrix(A, dim(A)[1])
   X  <- sweep(X, 2, pmax(sqrt(colSums(X^2)), 1e-12), "/")
   X0 <- sweep(A0, 2, sqrt(colSums(A0^2)), "/")
   C  <- array(abs(crossprod(X, X0)), c(K, D, K))          # fitted, draw, true
   score <- apply(perms, 1, function(p) C[p[1], , 1] + C[p[2], , 2] + C[p[3], , 3])
   idx <- perms[max.col(score, ties.method = "first"), , drop = FALSE]
   list(idx = idx, cos = sapply(1:K, function(h) C[cbind(idx[, h], seq_len(D), h)]))
}

run_one <- function(g) {
   d  <- make_data(g$sc, g$b)
   L0 <- tcrossprod(d$Lambda); E0 <- tcrossprod(d$eta)
   set.seed(d$chain_seed)
   f <- if (g$method == "mgps") {
      factorverse:::linearMGPS_cpp(d$Y, NRUN, BURN, k0 = K, verbose = FALSE)
   } else {
      factorverse:::linearMNL_cpp(d$Y, NRUN, BURN, k0 = K, verbose = FALSE, diagnostics = TRUE,
                                  b_update = sub("mnl_", "", g$method))
   }
   V  <- 3 * PSI * theta_true[[g$sc]]
   L1 <- d$Lambda %*% (V * t(d$Lambda)); E1 <- d$eta %*% (t(d$eta) / V)
   LL <- mean_tcrossprod(f$Lambda_samps); EE <- mean_tcrossprod(f$b_samps)
   m  <- match_draws(f$Lambda_samps, d$Lambda)
   D  <- nrow(m$idx)
   aligned <- function(x) if (is.null(x)) rep(NA_real_, K) else
      vapply(1:K, function(h) mean(x[cbind(seq_len(D), m$idx[, h])]), 0)
   th <- aligned(f$theta_samps); zf <- aligned(f$zfrac_samps)
   data.frame(scenario = g$sc, rep = g$b, method = g$method,
              data_seed = d$data_seed, chain_seed = d$chain_seed,
              rv_LLt = rv(LL, L0), rv_etaetat = rv(EE, E0),
              rv_ref_LLt = rv_ref(LL, L0), rv_ref_etaetat = rv_ref(EE, E0),
              rv_unit_LLt = rv(LL, L1), rv_unit_etaetat = rv(EE, E1),
              ceiling_LLt = rv(L1, L0), ceiling_etaetat = rv(E1, E0),
              cov_ratio = offdiag_ratio(LL, L1),
              match_cos = mean(m$cos),
              theta_1 = th[1], theta_2 = th[2], theta_3 = th[3],
              zfrac_1 = zf[1], zfrac_2 = zf[2], zfrac_3 = zf[3],
              data_zfrac_1 = d$zfrac[1], data_zfrac_2 = d$zfrac[2], data_zfrac_3 = d$zfrac[3],
              theta_moved_min = if (g$method == "mgps") NA else min(f$theta_accept))
}

tasks <- expand.grid(method = c("mnl_exact", "mnl_mh1", "mgps"), b = 1:B, sc = 1:2,
                     stringsAsFactors = FALSE)
out <- do.call(rbind, run_parallel(split(tasks, seq_len(nrow(tasks))), run_one))
write_out(out, "mnl_rv_check.csv")

iqr <- function(v) sprintf("%.3f [%.3f, %.3f]", median(v), quantile(v, 0.25), quantile(v, 0.75))
cat("\nRV coefficients, median [Q1, Q3] over", B, "replicates\n")
print(aggregate(cbind(rv_LLt, rv_etaetat, rv_ref_LLt, rv_ref_etaetat) ~ method + scenario, out, iqr),
      row.names = FALSE)
cat("\nRV against the truth at unit score variance, and the ceiling of rv_* for a perfect fit\n")
print(aggregate(cbind(rv_unit_LLt, rv_unit_etaetat, ceiling_LLt, ceiling_etaetat) ~
                   method + scenario, out, iqr), row.names = FALSE)
cat("\nCovariance scale (1 = recovered) and matching of the factors to the true ones\n")
print(aggregate(cbind(cov_ratio, match_cos) ~ method + scenario, out, iqr), row.names = FALSE)

fits <- out[out$method != "mgps", ]
long <- do.call(rbind, lapply(1:K, function(h) data.frame(
   fits[, c("scenario", "method", "rep", "match_cos")], factor = h,
   truth = vapply(fits$scenario, function(s) theta_true[[s]][h], 0),
   data_fraction = fits[[paste0("data_zfrac_", h)]],
   theta = fits[[paste0("theta_", h)]], zfrac = fits[[paste0("zfrac_", h)]])))
cat("\nPosterior mean of theta_h (matched to the true factors), median [Q1, Q3]:\n")
print(aggregate(cbind(theta, zfrac, data_fraction) ~ truth + factor + method + scenario, long, iqr),
      row.names = FALSE)
cat("\nMNL fits whose factors do not match the true ones (match_cos < 0.95), of", B, "\n")
print(aggregate(cbind(unmatched = match_cos < 0.95) ~ method + scenario, fits, sum), row.names = FALSE)
w <- merge(fits[fits$method == "mnl_exact", ], fits[fits$method == "mnl_mh1", ],
           by = c("scenario", "rep"), suffixes = c("_exact", "_mh1"))
m <- merge(fits[fits$method == "mnl_exact", ], out[out$method == "mgps", ],
           by = c("scenario", "rep"), suffixes = c("_exact", "_mgps"))
pd <- function(x) sprintf("%+.4f (%.4f)", mean(x), sd(x) / sqrt(length(x)))
cat("\nPaired RV differences, mean (SE) over replicates:\n")
for (s in 1:2) {
   a <- w[w$scenario == s, ]; b <- m[m$scenario == s, ]
   cat(sprintf("  Scenario %d: exact - mh1  LLt %s  etaetat %s | exact - mgps  LLt %s  etaetat %s\n", s,
               pd(a$rv_LLt_exact - a$rv_LLt_mh1), pd(a$rv_etaetat_exact - a$rv_etaetat_mh1),
               pd(b$rv_LLt_exact - b$rv_LLt_mgps), pd(b$rv_etaetat_exact - b$rv_etaetat_mgps)))
}
