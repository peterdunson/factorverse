library(factorverse)
# Step 1: manually specify parameter sets
param_sets <- list(
   # (K=1, P=5): lambda=1, Sigma=I
   list(Lambda = matrix(c(1,1,1,1,1), ncol=1),
        Sigma  = diag(c(1,1,1,1,1))),
   
   # (K=1, P=5): lambda=1, Sigma unequal
   list(Lambda = matrix(c(1,1,1,1,1), ncol=1),
        Sigma  = diag(c(0.1,0.1,0.1,0.5,0.5))),
   
   # (K=1, P=5): lambda=5, Sigma=I
   list(Lambda = matrix(c(5,5,5,5,5), ncol=1),
        Sigma  = diag(c(1,1,1,1,1))),
   
   # (K=1, P=5): lambda=5, Sigma unequal
   list(Lambda = matrix(c(5,5,5,5,5), ncol=1),
        Sigma  = diag(c(0.1,0.1,0.1,0.5,0.5)))
)

# compute Omega for each
param_sets <- lapply(param_sets, function(p) {
   p$Omega <- tcrossprod(p$Lambda) + p$Sigma
   p
})

# Step 2: generate one dataset from fixed params
generate_data <- function(params, N, seed = NULL) {
   if (!is.null(seed)) set.seed(seed)
   
   L   <- chol(params$Omega)
   Z   <- matrix(rnorm(N * nrow(params$Lambda)), nrow = N)
   dat <- Z %*% L
   
   dat
}

# Step 3: fit one dataset
fit_fn <- function(dat, method = "mgps") {
   fit <- run_rcpp_model(
      method          = method,
      dat             = dat,
      chains          = 1,
      nrun            = 16000,
      burn            = 8000,
      verbose         = FALSE,
      save_rds        = FALSE,
      keep_fit        = FALSE,
      keep_posterior  = TRUE,
      keep_Lambda_hat = TRUE
   )
   
   Lambda_hat <- fit$Lambda_hat
   Sigma_hat  <- rowMeans(fit$posterior$Sigma)
   Omega_hat  <- tcrossprod(Lambda_hat) + diag(Sigma_hat)
   
   list(Lambda_hat = Lambda_hat, Sigma_hat = Sigma_hat, Omega_hat = Omega_hat)
}

# Step 4: run simulation over manually specified parameter sets
run_simulation <- function(param_sets, N, B = 200, method = "mgps", base_seed = 42) {
   results <- vector("list", length(param_sets) * B)
   idx <- 1L
   
   for (p_idx in seq_along(param_sets)) {
      params <- param_sets[[p_idx]]
      cat(sprintf("Parameter set %d/%d ...\n", p_idx, length(param_sets)))
      
      for (b in seq_len(B)) {
         dat    <- generate_data(params, N, seed = base_seed + p_idx * B + b)
         cat(sprintf("  Replicate %d/%d ...\n", b, B))
         result <- fit_fn(dat, method = method)
         
         diff_Omega   <- result$Omega_hat - params$Omega
         mse_Omega    <- mean(diff_Omega^2)
         aabias_Omega <- mean(abs(diff_Omega))
         mabias_Omega <- max(abs(diff_Omega))
         
         diff_LLt   <- tcrossprod(result$Lambda_hat) - tcrossprod(params$Lambda)
         mse_LLt    <- mean(diff_LLt^2)
         aabias_LLt <- mean(abs(diff_LLt))
         mabias_LLt <- max(abs(diff_LLt))
         
         diff_sigma2   <- result$Sigma_hat - diag(params$Sigma)
         mse_sigma2    <- mean(diff_sigma2^2)
         aabias_sigma2 <- mean(abs(diff_sigma2))
         mabias_sigma2 <- max(abs(diff_sigma2))
         
         results[[idx]] <- data.frame(
            param_set    = p_idx, b = b,
            mse_Omega    = mse_Omega,
            aabias_Omega = aabias_Omega,
            mabias_Omega = mabias_Omega,
            mse_LLt      = mse_LLt,
            aabias_LLt   = aabias_LLt,
            mabias_LLt   = mabias_LLt,
            mse_sigma2    = mse_sigma2,
            aabias_sigma2 = aabias_sigma2,
            mabias_sigma2 = mabias_sigma2
         )
         idx <- idx + 1L
      }
   }
   
   do.call(rbind, results)
}

# TEST RUN
results_test <- run_simulation(
   param_sets = param_sets[1],
   N          = 200,
   B          = 10,
   method     = "mgps",
   base_seed  = 42
)
#TEST OUTPUT
print(results_test)

round(colMeans(results_test[, 3:11]), 4)
round(apply(results_test[, 3:11], 2, median), 4)


# TEST RUN 2

results_test2 <- run_simulation(
   param_sets = param_sets[2],
   N          = 200,
   B          = 10,
   method     = "mgps",
   base_seed  = 42
)

round(colMeans(results_test2[, 3:11]), 4)
round(apply(results_test2[, 3:11], 2, median), 4)





# run for mgps
results <- run_simulation(
   param_sets = param_sets,
   N          = 200,
   B          = 200,
   method     = "mgps",
   base_seed  = 42
)

saveRDS(results, "sim_results_mgps_v2.rds")
