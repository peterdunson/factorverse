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

K <- 1
P <- 5
methods <- c("mgps", "ssl", "dl", "hs", "bass", "mnl")   # add "mnl" if you ran it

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




#  PART 1: Point-estimate metrics (MSE, RV) per method x set


cat("\n========== POINT-ESTIMATE RECOVERY ==========\n")
for (ps in sort(unique(results$param_set))) {
   cat(sprintf("\n══ Set %d [%s] ══\n", ps, set_label[ps]))
   for (m in methods) {
      r <- results[results$param_set == ps & results$method == m, ]
      if (nrow(r) == 0) next
      cat(sprintf("  [%s]  mse_Omega: mean %.4f / med %.4f   rv_LLt: mean %.4f\n",
                  toupper(m), mean(r$mse_Omega), median(r$mse_Omega), mean(r$rv_LLt)))
   }
}




#  PART 2: COVERAGE — calibration table + plots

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

cat("\nReading guide:\n")
cat("  cover ~0.95          -> well calibrated\n")
cat("  cover << 0.95        -> overconfident (intervals too narrow)\n")
cat("  cover ~1.00 + wide   -> underconfident (intervals too wide)\n")
cat("  diag vs offdiag      -> often variances covered better than covariances\n")

# Coverage plot: method on x, faceted by set; reference line at 0.95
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
        title = "Coverage of Omega 95% credible intervals (dashed = nominal 0.95)") +
   theme_minimal() +
   theme(axis.text.x = element_text(angle = 45, hjust = 1),
         legend.position = "bottom")
print(p_cover)

# CI width plot: shows the precision side of calibration
p_width <- results |>
   ggplot(aes(x = method, y = ci_width_Omega, fill = method)) +
   geom_boxplot(alpha = 0.7, outlier.size = 0.4) +
   facet_wrap(~ param_set, nrow = 1, scales = "free_y",
              labeller = labeller(param_set = function(x) paste0("Set ", x))) +
   labs(x = NULL, y = "Mean 95% CI width (Omega)",
        title = "Credible-interval width by method") +
   theme_minimal() +
   theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
print(p_width)



#  PART 3: MSE boxplots (point-estimate recovery)

p_mse <- results |>
   pivot_longer(c(mse_Omega, mse_sigma2), names_to = "metric", values_to = "value") |>
   mutate(metric = recode(metric, mse_Omega = "MSE (Omega)", mse_sigma2 = "MSE (Sigma)")) |>
   ggplot(aes(x = method, y = value, fill = method)) +
   geom_boxplot(alpha = 0.7, outlier.size = 0.4) +
   facet_grid(metric ~ param_set, scales = "free_y",
              labeller = labeller(param_set = function(x) paste0("Set ", x))) +
   labs(x = NULL, y = NULL, title = "Recovery MSE by method (K=1, P=5)") +
   theme_minimal() +
   theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
print(p_mse)



#  PART 3b: COMPUTATIONAL EFFICIENCY — wall-clock time and ESS per second

cat("\n========== COMPUTATIONAL EFFICIENCY ==========\n")
# time_sec recorded on all replicates; ess_mean / ess_per_sec only on the
# replicates where compute_ess was TRUE (NA elsewhere), so use na.rm = TRUE.
eff_tbl <- results |>
   group_by(param_set, method) |>
   summarise(
      time_mean    = mean(time_sec, na.rm = TRUE),
      time_sd      = sd(time_sec, na.rm = TRUE),
      n_ess        = sum(!is.na(ess_mean)),
      ess_mean     = mean(ess_mean, na.rm = TRUE),
      ess_per_sec  = mean(ess_per_sec, na.rm = TRUE),
      .groups = "drop"
   ) |>
   arrange(param_set, method)

print(as.data.frame(eff_tbl), digits = 4)

cat("\nReading guide:\n")
cat("  time_mean    -> mean wall-clock seconds per fit (all replicates)\n")
cat("  ess_mean     -> effective sample size of Omega entries, averaged over entries\n")
cat("  ess_per_sec  -> ess_mean / time_sec, the efficiency metric (higher is better)\n")
cat("  n_ess        -> number of replicates ESS was computed on\n")

# Efficiency plots: mean fit time and ESS/sec by method, faceted by set
p_time <- eff_tbl |>
   ggplot(aes(x = method, y = time_mean, fill = method)) +
   geom_col(alpha = 0.8) +
   facet_wrap(~ param_set, nrow = 1,
              labeller = labeller(param_set = function(x) paste0("Set ", x))) +
   labs(x = NULL, y = "Mean wall-clock time (s)",
        title = "Computational time by method (K=1, P=5)") +
   theme_minimal() +
   theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
print(p_time)

p_ess <- eff_tbl |>
   ggplot(aes(x = method, y = ess_per_sec, fill = method)) +
   geom_col(alpha = 0.8) +
   facet_wrap(~ param_set, nrow = 1,
              labeller = labeller(param_set = function(x) paste0("Set ", x))) +
   labs(x = NULL, y = "ESS per second",
        title = "Sampling efficiency (ESS/sec) by method (K=1, P=5)") +
   theme_minimal() +
   theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
print(p_ess)



#  PART 4: DATA VISUALIZATION understand what we are simulating
#  These rebuild the true params and show the structure + a sample dataset.

# Rebuild the 4 param sets (must match the simulation script exactly)
param_sets <- list(
   list(Lambda = matrix(rep(1, P), ncol = 1), Sigma = diag(c(1,1,1,1,1))),
   list(Lambda = matrix(rep(1, P), ncol = 1), Sigma = diag(c(0.1,0.1,0.1,0.5,0.5))),
   list(Lambda = matrix(rep(5, P), ncol = 1), Sigma = diag(c(1,1,1,1,1))),
   list(Lambda = matrix(rep(5, P), ncol = 1), Sigma = diag(c(0.1,0.1,0.1,0.5,0.5)))
)
param_sets <- lapply(param_sets, function(p) { p$Omega <- tcrossprod(p$Lambda) + p$Sigma; p })

# Helper: turn a matrix into a long data frame for heatmap plotting
mat_to_long <- function(M, name) {
   df <- as.data.frame(as.table(as.matrix(M)))
   names(df) <- c("row", "col", "value")
   df$row <- factor(df$row, levels = rev(levels(df$row)))  # so row 1 is at top
   df$set <- name
   df
}

# --- 4a. True Omega heatmaps for all 4 sets (what the methods try to recover) ---
omega_long <- do.call(rbind, lapply(seq_along(param_sets), function(i)
   mat_to_long(param_sets[[i]]$Omega, paste0("Set ", i, ": ", set_label[i]))))

p_omega <- ggplot(omega_long, aes(col, row, fill = value)) +
   geom_tile(color = "white") +
   geom_text(aes(label = sprintf("%.1f", value)), size = 3) +
   facet_wrap(~ set, nrow = 1) +
   scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
   labs(x = NULL, y = NULL, fill = "Omega",
        title = "True covariance Omega = Lambda Lambda' + Sigma (the estimand)") +
   theme_minimal() +
   theme(axis.text = element_text(size = 8), legend.position = "right")
print(p_omega)

# --- 4b. True vs sample covariance for one set (shows the noise the methods face) ---
demo_set <- 3   # lambda=5, Sigma=I (high signal, the interesting one)
set.seed(123)
dat_demo <- {
   L <- chol(param_sets[[demo_set]]$Omega)
   matrix(rnorm(200 * P), nrow = 200) %*% L
}
S_sample <- cov(dat_demo)

cmp_long <- rbind(
   mat_to_long(param_sets[[demo_set]]$Omega, "True Omega"),
   mat_to_long(S_sample,                     "Sample covariance (N=200)")
)
p_cmp <- ggplot(cmp_long, aes(col, row, fill = value)) +
   geom_tile(color = "white") +
   geom_text(aes(label = sprintf("%.1f", value)), size = 3) +
   facet_wrap(~ set, nrow = 1) +
   scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
   labs(x = NULL, y = NULL, fill = "",
        title = sprintf("Set %d (%s): truth vs one sample", demo_set, set_label[demo_set])) +
   theme_minimal() + theme(axis.text = element_text(size = 8))
print(p_cmp)

# --- 4c. Coverage illustration: one method's CIs vs truth on Omega entries ----
# Pick MGPS, set 3, recompute one fit's intervals so a reader SEES coverage.
if (requireNamespace("factorverse", quietly = TRUE)) {
   library(factorverse)
   set.seed(42 + 3 * 200 + 1)
   L <- chol(param_sets[[3]]$Omega)
   dat1 <- matrix(rnorm(200 * P), nrow = 200) %*% L
   fit <- run_rcpp_model(method = "mgps", dat = dat1, k0 = 1, chains = 1,
                         nrun = 16000, burn = 8000, verbose = FALSE,
                         save_rds = FALSE, keep_posterior = TRUE, keep_Lambda_hat = TRUE)
   Ld <- fit$posterior$Lambda; Sd <- fit$posterior$Sigma; nd <- dim(Ld)[3]
   Om <- array(0, c(P, P, nd))
   for (d in 1:nd) Om[,,d] <- tcrossprod(matrix(Ld[,,d], P)) + diag(Sd[,d])
   
   ut <- which(upper.tri(diag(P), diag = TRUE), arr.ind = TRUE)
   ci_df <- data.frame(
      entry = sprintf("(%d,%d)", ut[,1], ut[,2]),
      truth = param_sets[[3]]$Omega[upper.tri(diag(P), diag = TRUE)],
      lo    = apply(Om, c(1,2), quantile, 0.025)[upper.tri(diag(P), diag = TRUE)],
      hi    = apply(Om, c(1,2), quantile, 0.975)[upper.tri(diag(P), diag = TRUE)],
      est   = apply(Om, c(1,2), mean)[upper.tri(diag(P), diag = TRUE)]
   )
   ci_df$covered <- ci_df$lo <= ci_df$truth & ci_df$truth <= ci_df$hi
   
   p_ci <- ggplot(ci_df, aes(x = entry)) +
      geom_errorbar(aes(ymin = lo, ymax = hi, color = covered), width = 0.3) +
      geom_point(aes(y = est, color = covered)) +
      geom_point(aes(y = truth), shape = 4, size = 3, stroke = 1.2) +
      scale_color_manual(values = c(`TRUE` = "steelblue", `FALSE` = "red")) +
      labs(x = "Omega entry (i,j)", y = "value",
           title = "MGPS 95% CIs (bars), posterior mean (dot), truth (X) — set 3",
           color = "covered") +
      theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
   print(p_ci)
} else {
   cat("\n(Skipping coverage illustration: factorverse not loaded.)\n")
}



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
