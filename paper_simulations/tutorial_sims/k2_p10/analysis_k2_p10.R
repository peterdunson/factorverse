# -- Resolve this script's own directory, so it runs from any machine / wd --
script_dir <- local({
   args <- commandArgs(trailingOnly = FALSE)
   f <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
   for (i in seq_len(sys.nframe())) if (!is.null(o <- sys.frame(i)$ofile)) f <- o
   if (length(f) && nzchar(f[1])) dirname(normalizePath(f[1])) else getwd()
})

setwd(script_dir)

library(ggplot2)
library(tidyr)
library(dplyr)

K <- 2
P <- 10
methods <- c("mgps", "ssl", "dl", "hs", "bass", "mnl")

# ── Load fits ────────────────────────────────────────────────────────────────

results <- lapply(methods, function(m) {
   fname <- file.path("fits", sprintf("sim_%s_%d_%d.rds", m, K, P))
   if (!file.exists(fname)) { warning(sprintf("Missing: %s", fname)); return(NULL) }
   df <- readRDS(fname); df$method <- m; df
})
results <- do.call(rbind, results)
results$method <- factor(results$method, levels = methods)

set_label <- c("lambda=1, Sigma=I", "lambda=1, Sigma uneq",
               "lambda=5, Sigma=I", "lambda=5, Sigma uneq")

# ═══════════════════════════════════════════════════════════════════════════
#  PART 1: Point-estimate metrics (MSE on Omega and LambdaLambda', RV)
#  Both Omega and LambdaLambda' are rotation-invariant, so both are valid at K=2.
# ═══════════════════════════════════════════════════════════════════════════

cat("\n========== POINT-ESTIMATE RECOVERY ==========\n")
for (ps in sort(unique(results$param_set))) {
   cat(sprintf("\n══ Set %d [%s] ══\n", ps, set_label[ps]))
   for (m in methods) {
      r <- results[results$param_set == ps & results$method == m, ]
      if (nrow(r) == 0) next
      cat(sprintf("  [%s]  mse_Omega: mean %.4f / med %.4f   mse_LLt: mean %.4f   rv_LLt: mean %.4f\n",
                  toupper(m), mean(r$mse_Omega), median(r$mse_Omega),
                  mean(r$mse_LLt), mean(r$rv_LLt)))
   }
}

# ═══════════════════════════════════════════════════════════════════════════
#  PART 2: COVERAGE — calibration table + plots (target 0.95)
# ═══════════════════════════════════════════════════════════════════════════

cat("\n========== COVERAGE OF OMEGA (target 0.95) ==========\n")
cover_tbl <- results |>
   group_by(param_set, method) |>
   summarise(
      cover_all     = mean(cover_Omega),
      cover_diag    = mean(cover_Omega_diag),
      cover_offdiag = mean(cover_Omega_offdiag, na.rm = TRUE),
      ci_width      = mean(ci_width_Omega),
      .groups = "drop"
   ) |>
   arrange(param_set, method)

print(as.data.frame(cover_tbl), digits = 3)


cover_long <- cover_tbl |>
   pivot_longer(c(cover_all, cover_diag, cover_offdiag),
                names_to = "target", values_to = "coverage") |>
   mutate(target = recode(target,
                          cover_all     = "All entries",
                          cover_diag    = "Diagonal (variances)",
                          cover_offdiag = "Off-diag (covariances)"))

p_cover <- ggplot(cover_long, aes(x = method, y = coverage, fill = target)) +
   geom_col(position = "dodge", alpha = 0.85) +
   geom_hline(yintercept = 0.95, linetype = "dashed", color = "red") +
   facet_wrap(~ param_set, nrow = 1,
              labeller = labeller(param_set = function(x) paste0("Set ", x))) +
   coord_cartesian(ylim = c(0, 1)) +
   labs(x = NULL, y = "Empirical coverage", fill = NULL,
        title = "Coverage of Omega 95% credible intervals (K=2, P=10; dashed = 0.95)") +
   theme_minimal() +
   theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
print(p_cover)

p_width <- results |>
   ggplot(aes(x = method, y = ci_width_Omega, fill = method)) +
   geom_boxplot(alpha = 0.7, outlier.size = 0.4) +
   facet_wrap(~ param_set, nrow = 1, scales = "free_y",
              labeller = labeller(param_set = function(x) paste0("Set ", x))) +
   labs(x = NULL, y = "Mean 95% CI width (Omega)",
        title = "Credible-interval width by method (K=2, P=10)") +
   theme_minimal() +
   theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
print(p_width)

# ═══════════════════════════════════════════════════════════════════════════
#  PART 3: MSE boxplots (Omega, LambdaLambda', Sigma)
# ═══════════════════════════════════════════════════════════════════════════

p_mse <- results |>
   pivot_longer(c(mse_Omega, mse_LLt, mse_sigma2),
                names_to = "metric", values_to = "value") |>
   mutate(metric = recode(metric,
                          mse_Omega  = "MSE (Omega)",
                          mse_LLt    = "MSE (Lambda Lambda')",
                          mse_sigma2 = "MSE (Sigma)")) |>
   ggplot(aes(x = method, y = value, fill = method)) +
   geom_boxplot(alpha = 0.7, outlier.size = 0.4) +
   facet_grid(metric ~ param_set, scales = "free_y",
              labeller = labeller(param_set = function(x) paste0("Set ", x))) +
   labs(x = NULL, y = NULL, title = "Recovery MSE by method (K=2, P=10, sparse blocks)") +
   theme_minimal() +
   theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
print(p_mse)

# ═══════════════════════════════════════════════════════════════════════════
#  PART 3b: COMPUTATIONAL EFFICIENCY — wall-clock time and ESS per second
# ═══════════════════════════════════════════════════════════════════════════

cat("\n========== COMPUTATIONAL EFFICIENCY ==========\n")
# time_sec recorded on all replicates; ess_mean / ess_per_sec only on the
# replicates where compute_ess was TRUE (NA elsewhere), so use na.rm = TRUE.
eff_tbl <- results |>
   group_by(param_set, method) |>
   summarise(
      time_mean    = mean(time_sec, na.rm = TRUE),
      time_sd      = sd(time_sec, na.rm = TRUE),
      ess_mean     = mean(ess_mean, na.rm = TRUE),
      ess_per_sec  = mean(ess_per_sec, na.rm = TRUE),
      n_ess        = sum(!is.na(ess_mean)),
      .groups = "drop"
   ) |>
   arrange(param_set, method)

print(as.data.frame(eff_tbl), digits = 4)

cat("\nReading guide:\n")
cat("  time_mean    -> mean wall-clock seconds per fit (all replicates)\n")
cat("  ess_mean     -> effective sample size of Omega entries, averaged over entries\n")
cat("  ess_per_sec  -> ess_mean / time_sec, the efficiency metric (higher is better)\n")
cat("  n_ess        -> number of replicates ESS was computed on\n")

p_time <- eff_tbl |>
   ggplot(aes(x = method, y = time_mean, fill = method)) +
   geom_col(alpha = 0.8) +
   facet_wrap(~ param_set, nrow = 1,
              labeller = labeller(param_set = function(x) paste0("Set ", x))) +
   labs(x = NULL, y = "Mean wall-clock time (s)",
        title = "Computational time by method (K=2, P=10)") +
   theme_minimal() +
   theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
print(p_time)

p_ess <- eff_tbl |>
   ggplot(aes(x = method, y = ess_per_sec, fill = method)) +
   geom_col(alpha = 0.8) +
   facet_wrap(~ param_set, nrow = 1,
              labeller = labeller(param_set = function(x) paste0("Set ", x))) +
   labs(x = NULL, y = "ESS per second",
        title = "Sampling efficiency (ESS/sec) by method (K=2, P=10)") +
   theme_minimal() +
   theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
print(p_ess)

# ═══════════════════════════════════════════════════════════════════════════
#  PART 4: DATA VISUALIZATION ("understand what we are simulating")
# ═══════════════════════════════════════════════════════════════════════════

# Rebuild the param sets (must match the simulation script exactly)
make_block_lambda <- function(P, K, val) {
   Lambda <- matrix(0, nrow = P, ncol = K)
   block <- P / K
   for (h in seq_len(K)) {
      rows <- ((h - 1) * block + 1):(h * block)
      Lambda[rows, h] <- val
   }
   Lambda
}
sigma_unequal <- rep(c(0.1, 0.1, 0.1, 0.5, 0.5), length.out = P)
sigma_equal   <- rep(1, P)
param_sets <- list(
   list(Lambda = make_block_lambda(P, K, 1), Sigma = diag(sigma_equal)),
   list(Lambda = make_block_lambda(P, K, 1), Sigma = diag(sigma_unequal)),
   list(Lambda = make_block_lambda(P, K, 5), Sigma = diag(sigma_equal)),
   list(Lambda = make_block_lambda(P, K, 5), Sigma = diag(sigma_unequal))
)
param_sets <- lapply(param_sets, function(p) { p$Omega <- tcrossprod(p$Lambda) + p$Sigma; p })

mat_to_long <- function(M, name) {
   df <- as.data.frame(as.table(as.matrix(M)))
   names(df) <- c("row", "col", "value")
   df$row <- factor(df$row, levels = rev(levels(df$row)))
   df$set <- name
   df
}

# --- 4a. True loading matrix (block structure) for the lambda=5 case ---------
lam_long <- mat_to_long(param_sets[[3]]$Lambda, "Lambda (lambda=5)")
p_lambda <- ggplot(lam_long, aes(col, row, fill = value)) +
   geom_tile(color = "white") +
   geom_text(aes(label = sprintf("%.0f", value)), size = 3) +
   scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
   labs(x = "Factor", y = "Variable", fill = "loading",
        title = "True loading matrix: block-sparse (factor 1 -> vars 1-5, factor 2 -> vars 6-10)") +
   theme_minimal() + theme(axis.text = element_text(size = 8))
print(p_lambda)

# --- 4b. True Omega heatmaps for all 4 sets ----------------------------------
omega_long <- do.call(rbind, lapply(seq_along(param_sets), function(i)
   mat_to_long(param_sets[[i]]$Omega, paste0("Set ", i, ": ", set_label[i]))))
p_omega <- ggplot(omega_long, aes(col, row, fill = value)) +
   geom_tile(color = "white") +
   facet_wrap(~ set, nrow = 1) +
   scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
   labs(x = NULL, y = NULL, fill = "Omega",
        title = "True covariance Omega = Lambda Lambda' + Sigma (block structure visible)") +
   theme_minimal() +
   theme(axis.text = element_text(size = 6), legend.position = "right")
print(p_omega)

# --- 4c. True vs sample covariance for the high-signal set -------------------
demo_set <- 3
set.seed(123)
dat_demo <- matrix(rnorm(200 * P), nrow = 200) %*% chol(param_sets[[demo_set]]$Omega)
S_sample <- cov(dat_demo)
cmp_long <- rbind(
   mat_to_long(param_sets[[demo_set]]$Omega, "True Omega"),
   mat_to_long(S_sample,                     "Sample covariance (N=200)")
)
p_cmp <- ggplot(cmp_long, aes(col, row, fill = value)) +
   geom_tile(color = "white") +
   facet_wrap(~ set, nrow = 1) +
   scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
   labs(x = NULL, y = NULL, fill = "",
        title = sprintf("Set %d (%s): truth vs one sample", demo_set, set_label[demo_set])) +
   theme_minimal() + theme(axis.text = element_text(size = 6))
print(p_cmp)



cat("\n========== POINT-ESTIMATE RECOVERY ==========\n")
for (ps in sort(unique(results$param_set))) {
   cat(sprintf("\n══ Set %d [%s] ══\n", ps, set_label[ps]))
   for (m in methods) {
      r <- results[results$param_set == ps & results$method == m, ]
      if (nrow(r) == 0) next
      cat(sprintf("  [%s]  mse_Omega: mean %.4f / med %.4f / sd %.4f\n",
                  toupper(m), mean(r$mse_Omega), median(r$mse_Omega), sd(r$mse_Omega)))
   }
}
