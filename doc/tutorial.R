## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  message = FALSE,
  warning = FALSE,
  fig.width = 7,
  fig.height = 4.6,
  fig.align = "center",
  dpi = 150,
  out.width = "100%"
)
set.seed(42)

library(ggplot2)

theme_fv <- function() {
  theme_minimal(base_size = 12) +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(color = "grey45", margin = margin(b = 8)),
      axis.title = element_text(color = "grey35"),
      axis.text = element_text(color = "grey45"),
      strip.text = element_text(face = "bold", size = 12, color = "grey25"),
      legend.position = "right",
      legend.title = element_text(color = "grey35", size = 10),
      plot.margin = margin(10, 14, 10, 10)
    )
}

fv_fill <- function(limits = NULL, name = NULL) {
  scale_fill_gradient2(
    low = "#3690c0", mid = "#fff7ec", high = "#b30000",
    midpoint = 0, limits = limits, name = name,
    guide = guide_colorbar(barheight = unit(3.2, "cm"), barwidth = unit(0.35, "cm"))
  )
}

melt_mat <- function(M, value_name = "value") {
  df <- expand.grid(row = seq_len(nrow(M)), col = seq_len(ncol(M)))
  df[[value_name]] <- as.vector(M)
  df
}

heat <- function(M, digits = 1, label = TRUE, limits = NULL, label_size = 3) {
  P <- nrow(M); Kc <- ncol(M)
  g <- ggplot(melt_mat(M), aes(col, row, fill = value)) +
    geom_tile(color = "white", linewidth = 0.8)
  if (label) g <- g + geom_text(aes(label = sprintf(paste0("%.", digits, "f"), value)),
                                size = label_size, color = "grey15")
  g +
    scale_y_reverse(breaks = seq_len(P), expand = c(0, 0)) +
    scale_x_continuous(breaks = seq_len(Kc), position = "top", expand = c(0, 0)) +
    fv_fill(limits = limits) +
    coord_equal() +
    theme_fv()
}

## ----library------------------------------------------------------------------
library(factorverse)

## ----simulate-----------------------------------------------------------------
n <- 300
P <- 12
K <- 3

# Block-sparse loadings: factor k loads on variables (4k-3):(4k)
Lambda <- matrix(0, P, K)
for (k in 1:K) Lambda[((k - 1) * 4 + 1):(k * 4), k] <- 1.2

Sigma <- diag(rep(0.3, P))

sim   <- simulate_factor_data(Lambda, Sigma, n = n, seed = 42)
dat   <- sim$dat
Omega <- sim$Omega

## ----true-lambda, fig.width = 4.5, fig.height = 6, out.width = "55%", fig.cap = "True block-sparse loading matrix."----
heat(Lambda, digits = 1, limits = c(-1.2, 1.2)) +
  labs(title = "True loadings \u039B", x = "Factor", y = "Variable")

## ----true-omega, fig.width = 6.5, fig.height = 6, out.width = "75%", fig.cap = "True covariance, three blocks on a noise floor."----
heat(Omega, digits = 1, limits = c(-max(Omega), max(Omega)), label_size = 2.5) +
  labs(title = "True covariance \u03A9", x = NULL, y = NULL)

## ----emp-corr, fig.width = 6.5, fig.height = 6, out.width = "75%", fig.cap = "Empirical correlation of the simulated sample."----
heat(cor(dat), digits = 2, limits = c(-1, 1), label_size = 2.3) +
  labs(title = "Empirical correlation", x = NULL, y = NULL)

## ----fit----------------------------------------------------------------------
fit <- fit_bfm(
  method   = "dl",
  dat      = dat,
  k0       = K,
  chains   = 1,
  nrun     = 10000,
  burn     = 5000,
  save_rds = FALSE,
  verbose  = FALSE
)

## ----loadings-----------------------------------------------------------------
Lambda_hat <- fit$Lambda_hat

# Match estimated columns to true columns, then fix signs
cost  <- abs(crossprod(Lambda, Lambda_hat))        # K x K similarity
perm  <- apply(cost, 1, which.max)
Lambda_hat <- Lambda_hat[, perm, drop = FALSE]
for (k in seq_len(K)) {
  if (sum(Lambda_hat[, k] * Lambda[, k]) < 0) Lambda_hat[, k] <- -Lambda_hat[, k]
}

## ----loadings-plot, fig.width = 6, fig.height = 6, out.width = "65%", fig.cap = "Estimated loadings (left) recover the true block pattern (right)."----
lim_l <- max(abs(c(Lambda, Lambda_hat)))
cmp_l <- rbind(
  data.frame(melt_mat(Lambda_hat), panel = "Estimated"),
  data.frame(melt_mat(Lambda),     panel = "True")
)

ggplot(cmp_l, aes(col, row, fill = value)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", value)), size = 2.8, color = "grey15") +
  facet_wrap(~ panel) +
  scale_y_reverse(breaks = 1:P, expand = c(0, 0)) +
  scale_x_continuous(breaks = 1:K, position = "top", expand = c(0, 0)) +
  fv_fill(limits = c(-lim_l, lim_l)) +
  coord_equal() +
  labs(title = "Loading recovery", x = "Factor", y = "Variable") +
  theme_fv()

## ----omega--------------------------------------------------------------------
omega_mse(fit, Omega)

## ----omega-compare, fig.width = 9, fig.height = 5, fig.cap = "Estimated covariance (left) recovers the true block structure (right)."----
Lambda_draws <- fit$posterior$Lambda
Sigma_draws  <- fit$posterior$Sigma
ndraws       <- dim(Lambda_draws)[3]

Omega_draws <- array(0, dim = c(P, P, ndraws))
for (d in seq_len(ndraws)) {
  Ld <- matrix(Lambda_draws[, , d], nrow = P)
  Omega_draws[, , d] <- tcrossprod(Ld) + diag(Sigma_draws[, d])
}
Omega_hat <- apply(Omega_draws, c(1, 2), mean)

lim <- max(abs(c(Omega, Omega_hat)))
cmp <- rbind(
  data.frame(melt_mat(Omega_hat), panel = "Estimated"),
  data.frame(melt_mat(Omega),     panel = "True")
)

ggplot(cmp, aes(col, row, fill = value)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.1f", value)), size = 2, color = "grey15") +
  facet_wrap(~ panel) +
  scale_y_reverse(breaks = 1:P, expand = c(0, 0)) +
  scale_x_continuous(breaks = 1:P, position = "top", expand = c(0, 0)) +
  fv_fill(limits = c(-lim, lim)) +
  coord_equal() +
  labs(x = NULL, y = NULL, title = "Covariance recovery") +
  theme_fv()

## ----coverage-----------------------------------------------------------------
omega_coverage(fit, Omega)

## ----coverage-bar, fig.width = 6, fig.height = 3.6, out.width = "70%", fig.cap = "Empirical coverage of nominal 95% credible intervals."----
cov <- omega_coverage(fit, Omega)
cov_df <- data.frame(
  group = factor(c("All entries", "Variances", "Covariances"),
                 levels = c("All entries", "Variances", "Covariances")),
  coverage = c(cov$cover_all, cov$cover_diag, cov$cover_offdiag)
)

ggplot(cov_df, aes(coverage, group, fill = group)) +
  geom_col(width = 0.6) +
  geom_vline(xintercept = 0.95, linetype = "dashed", color = "grey40") +
  geom_text(aes(label = sprintf("%.0f%%", 100 * coverage)),
            hjust = -0.15, size = 3.6, color = "grey25") +
  annotate("text", x = 0.95, y = 3.6, label = "nominal 95%",
           size = 3, color = "grey40", vjust = -0.4) +
  scale_x_continuous(limits = c(0, 1.05), labels = scales::percent,
                     expand = c(0, 0)) +
  scale_fill_manual(values = c("#3690c0", "#74a9cf", "#fdae61"), guide = "none") +
  labs(title = "Credible-interval coverage", x = NULL, y = NULL) +
  theme_fv() +
  theme(axis.text.y = element_text(size = 11, color = "grey25"))

## ----study, eval = FALSE------------------------------------------------------
# study <- run_omega_study(
#   Lambda  = Lambda,
#   Sigma   = Sigma,
#   n       = n,
#   B       = 100,
#   methods = c("dl", "mgps"),
#   nrun    = 10000, burn = 5000
# )
# summarize_omega_study(study)

## ----other-method, eval = FALSE-----------------------------------------------
# fit_hs <- fit_bfm(
#   method = "hs", dat = dat, k0 = K,
#   chains = 1, nrun = 10000, burn = 5000,
#   save_rds = FALSE, verbose = FALSE
# )

## ----real-data, eval = FALSE--------------------------------------------------
# fit <- fit_bfm(
#   method = "dl", dat = X, k0 = 3,
#   chains = 1, nrun = 16000, burn = 8000,
#   save_rds = FALSE, verbose = FALSE
# )

