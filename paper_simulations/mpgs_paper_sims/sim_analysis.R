setwd("/Users/peterdunson/Documents/factorverse/paper_simulations/mpgs_paper_sims")

library(ggplot2)
library(tidyr)
library(dplyr)

results <- readRDS("sim_results_mgps_v2.rds")

# ── Summary tables ────────────────────────────────────────────────────────────

for (ps in sort(unique(results$param_set))) {
   r <- results[results$param_set == ps, ]
   cat(sprintf("\nParameter set %d:\n", ps))
   cat("Means:\n")
   cat(sprintf("  mse_Omega: %.4f, aabias_Omega: %.4f, mabias_Omega: %.4f\n",
               mean(r$mse_Omega), mean(r$aabias_Omega), mean(r$mabias_Omega)))
   cat(sprintf("  mse_LLt: %.4f, aabias_LLt: %.4f, mabias_LLt: %.4f\n",
               mean(r$mse_LLt), mean(r$aabias_LLt), mean(r$mabias_LLt)))
   cat(sprintf("  mse_sigma2: %.4f, aabias_sigma2: %.4f, mabias_sigma2: %.4f\n",
               mean(r$mse_sigma2), mean(r$aabias_sigma2), mean(r$mabias_sigma2)))
   cat("Medians:\n")
   cat(sprintf("  mse_Omega: %.4f, aabias_Omega: %.4f, mabias_Omega: %.4f\n",
               median(r$mse_Omega), median(r$aabias_Omega), median(r$mabias_Omega)))
   cat(sprintf("  mse_LLt: %.4f, aabias_LLt: %.4f, mabias_LLt: %.4f\n",
               median(r$mse_LLt), median(r$aabias_LLt), median(r$mabias_LLt)))
   cat(sprintf("  mse_sigma2: %.4f, aabias_sigma2: %.4f, mabias_sigma2: %.4f\n",
               median(r$mse_sigma2), median(r$aabias_sigma2), median(r$mabias_sigma2)))
}

# ── Grouped summary table (one row per param_set) ────────────────────────────

results |>
   group_by(param_set) |>
   summarise(
      mean_mse_Omega     = mean(mse_Omega),
      mean_mse_LLt       = mean(mse_LLt),
      mean_mse_sigma2    = mean(mse_sigma2),
      mean_aabias_Omega  = mean(aabias_Omega),
      mean_aabias_LLt    = mean(aabias_LLt),
      mean_aabias_sigma2 = mean(aabias_sigma2),
      sd_mse_Omega       = sd(mse_Omega),
      sd_mse_LLt         = sd(mse_LLt),
      sd_mse_sigma2      = sd(mse_sigma2)
   ) |>
   print()

# ── MSE boxplots ──────────────────────────────────────────────────────────────

results |>
   pivot_longer(cols = c(mse_Omega, mse_LLt, mse_sigma2),
                names_to = "metric", values_to = "value") |>
   mutate(metric = recode(metric,
                          mse_Omega  = "MSE (Omega)",
                          mse_LLt    = "MSE (Lambda Lambda')",
                          mse_sigma2 = "MSE (Sigma)")) |>
   ggplot(aes(x = factor(param_set), y = value)) +
   geom_boxplot(fill = "steelblue", alpha = 0.7) +
   facet_wrap(~ metric, scales = "free_y") +
   labs(x = "Parameter Set", y = NULL,
        title = "MGPS Recovery: MSE") +
   theme_minimal()

# ── Average absolute bias boxplots ────────────────────────────────────────────

results |>
   pivot_longer(cols = c(aabias_Omega, aabias_LLt, aabias_sigma2),
                names_to = "metric", values_to = "value") |>
   mutate(metric = recode(metric,
                          aabias_Omega  = "Avg Abs Bias (Omega)",
                          aabias_LLt    = "Avg Abs Bias (Lambda Lambda')",
                          aabias_sigma2 = "Avg Abs Bias (Sigma)")) |>
   ggplot(aes(x = factor(param_set), y = value)) +
   geom_boxplot(fill = "darkorange", alpha = 0.7) +
   facet_wrap(~ metric, scales = "free_y") +
   labs(x = "Parameter Set", y = NULL,
        title = "MGPS Recovery: Average Absolute Bias") +
   theme_minimal()

# ── Maximum absolute bias boxplots ────────────────────────────────────────────

results |>
   pivot_longer(cols = c(mabias_Omega, mabias_LLt, mabias_sigma2),
                names_to = "metric", values_to = "value") |>
   mutate(metric = recode(metric,
                          mabias_Omega  = "Max Abs Bias (Omega)",
                          mabias_LLt    = "Max Abs Bias (Lambda Lambda')",
                          mabias_sigma2 = "Max Abs Bias (Sigma)")) |>
   ggplot(aes(x = factor(param_set), y = value)) +
   geom_boxplot(fill = "firebrick", alpha = 0.7) +
   facet_wrap(~ metric, scales = "free_y") +
   labs(x = "Parameter Set", y = NULL,
        title = "MGPS Recovery: Maximum Absolute Bias") +
   theme_minimal()