#' @import abind
#' @import transport
#' @import moments
#' @importFrom pheatmap pheatmap
#' @importFrom dplyr mutate
#' @importFrom purrr map list_rbind
#' @importFrom dplyr %>%
#' @importFrom MASS ginv

#' @title Analyze Bayesian Factor Model Fits
#' @description
#' Visualizes and summarizes correlation structure for multiple fitted Bayesian factor models.
#' Computes quantile-MSE and RMSE for original, null, and residualized correlations.
#' @param Y Data matrix (n x p).
#' @param fits List of fitted model objects.
#' @param fit_labels Optional labels for the fits.
#' @param n_perm Number of permutations for null distribution (default: 1000).
#' @param plot Logical; whether to plot results (default: TRUE).
#' @param side_by_side Logical; plot side-by-side (default: FALSE).
#' @export
analyze_factor_fits <- function(Y,
                                fits,
                                fit_labels = NULL,
                                n_perm     = 1000,
                                plot       = TRUE,
                                side_by_side = FALSE) {
   # Helper to grab the lower‐triangle of a matrix
   get_offdiag <- function(M) M[lower.tri(M)]
   
   # Permutation null sampler
   permute_null_corrs <- function(M) {
      unlist(replicate(n_perm, {
         Mp <- apply(M, 2, sample)
         get_offdiag(cor(Mp, use = "pairwise.complete.obs"))
      }, simplify = FALSE))
   }
   
   # Quantile targets for a near-zero Normal
   where_to  <- seq(0.1, 0.9, by = 0.1)
   qnorm_ref <- qnorm(where_to, mean = 0, sd = 0.02)
   
   # --- compute once: original correlations + null
   cor_orig  <- cor(Y)
   aa        <- get_offdiag(cor_orig)
   corr_mat  <- cor_orig
   lt_idx    <- which(lower.tri(corr_mat), arr.ind = TRUE)
   lt_vals   <- corr_mat[lt_idx]
   n_top <- min(10, length(lt_vals))
   ord_aa <- order(abs(lt_vals), decreasing = TRUE)[1:n_top]
   top10_aa  <- data.frame(
      Var1 = colnames(corr_mat)[lt_idx[ord_aa, "row"]],
      Var2 = colnames(corr_mat)[lt_idx[ord_aa, "col"]],
      Corr = lt_vals[ord_aa]
   )
   cat("Top", n_top, "original correlations:\n")
   print(top10_aa)
   perm_aa   <- permute_null_corrs(Y)
   null_curve<- density(perm_aa)
   
   # Original quantile‐MSE
   q_aa        <- quantile(aa,      probs = where_to)
   mse_aa      <- mean((q_aa - qnorm_ref)^2)
   rmse_aa <- sqrt(mse_aa)
   q_perm_aa   <- quantile(perm_aa, probs = where_to)
   mse_perm_aa <- mean((q_perm_aa - qnorm_ref)^2)
   rmse_perm_aa <- sqrt(mse_perm_aa)
   cat(sprintf("Original correlation quantile MSE = %.7f, RMSE = %.7f\n", mse_aa, rmse_aa))
   
   cat(sprintf("Permutation null quantile MSE = %.7f, RMSE = %.7f\n", mse_perm_aa, rmse_perm_aa))
   
   if (is.null(fit_labels)) fit_labels <- paste0("Fit ", seq_along(fits))
   
   if (plot) {
      if (side_by_side) {
         # Grid: 1 original + each fit
         n    <- length(fits) + 1
         rows <- ceiling(sqrt(n)); cols <- ceiling(n/rows)
         op   <- par(mfrow = c(rows, cols), mar = c(4,4,2,1))
         
         # Original
         hist(aa, breaks = 20, freq = FALSE,
              xlim = c(-1,1), ylim = c(0,10),
              col  = "grey", border = "black",
              xlab = "Correlation", main = "Original")
         lines(null_curve, col = "blue", lwd = 2)
         legend("topright",
                legend = c(sprintf("RMSE = %.4f", rmse_aa),
                           "Null"),
                col    = c("black", "blue"),
                lwd    = c(2, 2),
                bty    = "n",
                cex    = 0.7,
                seg.len = 1,
                x.intersp = 0.5,
                y.intersp = 0.8)
         
         # Each fit
         for (i in seq_along(fits)) {
            fit   <- fits[[i]]
            label <- fit_labels[i]
            L     <- as.matrix(fit$Lambda_hat)
            L     <- apply(L, 2, function(x) {
               col_norm <- sqrt(sum(x^2))
               if (col_norm == 0) x else x / col_norm
            })
            eta    <- safe_factor_scores(Y, L)
            resid  <- Y - eta %*% t(L)

            bb      <- get_offdiag(cor(resid))
            corr_mat_r <- cor(resid, use = "pairwise.complete.obs")
            lt_idx_r   <- which(lower.tri(corr_mat_r), arr.ind = TRUE)
            lt_vals_r  <- corr_mat_r[lt_idx_r]
            n_top_r <- min(10, length(lt_vals_r))
            ord_bb  <- order(abs(lt_vals_r), decreasing = TRUE)[1:n_top_r]
            top10_bb   <- data.frame(
               Var1 = colnames(corr_mat_r)[lt_idx_r[ord_bb, "row"]],
               Var2 = colnames(corr_mat_r)[lt_idx_r[ord_bb, "col"]],
               Corr = lt_vals_r[ord_bb]
            )
            cat(sprintf("[%s] Top 10 residual correlations:\n", label))
            print(top10_bb)
            
            # Residual quantile‐MSE
            q_bb        <- quantile(bb,      probs = where_to)
            mse_bb      <- mean((q_bb - qnorm_ref)^2)
            rmse_bb <- sqrt(mse_bb)
            cat(sprintf("[%s] residual quantile MSE = %.7f\n, RMSE = %.7f\n",   label, mse_bb, rmse_bb))
            
            hist(bb, breaks = 40, freq = FALSE,
                 xlim = c(-1,1), ylim = c(0,10),
                 col  = "salmon", border = "black",
                 xlab = "Correlation",
                 main = paste("Residuals:", label))
            lines(null_curve, col = "blue", lwd = 2)
            legend("topright",
                   legend = c(sprintf("RMSE = %.4f", rmse_bb),
                              "Null"),
                   col    = c("salmon", "blue"),
                   lwd    = c(2, 2),
                   bty    = "n",
                   cex    = 0.7,
                   seg.len = 1,
                   x.intersp = 0.5,
                   y.intersp = 0.8)
         }
         par(op)
         
      } else {
         # Separate original + residual per fit
         for (i in seq_along(fits)) {
            fit   <- fits[[i]]
            label <- fit_labels[i]
            L     <- as.matrix(fit$Lambda_hat)
            L     <- apply(L, 2, function(x) {
               col_norm <- sqrt(sum(x^2))
               if (col_norm == 0) x else x / col_norm
            })
            eta    <- safe_factor_scores(Y, L)
            resid  <- Y - eta %*% t(L)

            bb      <- get_offdiag(cor(resid))
            corr_mat_r <- cor(resid, use = "pairwise.complete.obs")
            lt_idx_r   <- which(lower.tri(corr_mat_r), arr.ind = TRUE)
            lt_vals_r  <- corr_mat_r[lt_idx_r]
            n_top_r <- min(10, length(lt_vals_r))
            ord_bb  <- order(abs(lt_vals_r), decreasing = TRUE)[1:n_top_r]
            top10_bb   <- data.frame(
               Var1 = colnames(corr_mat_r)[lt_idx_r[ord_bb, "row"]],
               Var2 = colnames(corr_mat_r)[lt_idx_r[ord_bb, "col"]],
               Corr = lt_vals_r[ord_bb]
            )
            cat(sprintf("[%s] Top 10 residual correlations:\n", label))
            print(top10_bb)
            # Residual quantile‐MSE
            q_bb        <- quantile(bb,      probs = where_to)
            mse_bb      <- mean((q_bb - qnorm_ref)^2)
            rmse_bb <- sqrt(mse_bb)
            cat(sprintf("[%s] residual quantile MSE = %.7f\n, RMSE = %.7f\n",   label, mse_bb, rmse_bb))
            
            op <- par(mfrow = c(1,2), mar = c(4,4,2,1))
            # Original
            hist(aa, breaks = 20, freq = FALSE,
                 xlim = c(-1,1), ylim = c(0,10),
                 col  = "grey", border = "black",
                 xlab = "Correlation", main = "Original")
            lines(null_curve, col = "blue", lwd = 2)
            legend("topright",
                   legend = c(sprintf("RMSE = %.4f", rmse_aa),
                              "Null"),
                   col    = c("black", "blue"),
                   lwd    = c(2, 2),
                   bty    = "n",
                   cex    = 0.7,
                   seg.len = 1,
                   x.intersp = 0.5,
                   y.intersp = 0.8)
            # Residual
            hist(bb, breaks = 40, freq = FALSE,
                 xlim = c(-1,1), ylim = c(0,10),
                 col  = "salmon", border = "black",
                 xlab = "Correlation", main = paste("Residuals:",label))
            lines(null_curve, col = "blue", lwd = 2)
            legend("topright",
                   legend = c(sprintf("RMSE = %.4f", rmse_bb),
                              "Null"),
                   col    = c("salmon", "blue"),
                   lwd    = c(2, 2),
                   bty    = "n",
                   cex    = 0.7,
                   seg.len = 1,
                   x.intersp = 0.5,
                   y.intersp = 0.8)
            par(op)
         }
      }
   }
   
   invisible(NULL)
}

#' @title Visualize Correlations for a Single Factor Model
#' @description
#' Plots and summarizes residual, factor-residual, and factor-factor correlations for a single fitted model.
#' @param Y Data matrix.
#' @param fit Fitted model object.
#' @param label Character; label for plots.
#' @return List of correlation matrices.
#' @export
score_correlation <- function(Y, fit, label = "Model") {
   Y_mat  <- as.matrix(Y)

   # Get loadings matrix (Lambda)
   L <- as.matrix(fit$Lambda_hat)
   L_norm <- apply(L, 2, function(x) {
      col_norm <- sqrt(sum(x^2))
      if (col_norm == 0) {
         warning("Column of loadings has zero norm; using original values", call. = FALSE)
         x
      } else {
         x / col_norm
      }
   })

   # Compute factor scores (η) and residuals (ε)
   eta   <- safe_factor_scores(Y_mat, L_norm)
   resid <- Y_mat - eta %*% t(L_norm)
   
   # Helper to safely plot a histogram if data isn't all identical
   safe_hist <- function(vals, main, xlab, col, border, breaks = 20) {
      vals <- as.numeric(vals)
      if (length(vals) > 1 && length(unique(vals)) > 1) {
         hist(vals, breaks = breaks, main = main, xlab = xlab, col = col, border = border)
      } else {
         plot.new()
         title(main = main)
         mtext("No variation to plot", side = 3)
      }
   }
   # Helper to safely plot pheatmap if not all values are the same
   safe_pheatmap <- function(mat, ...) {
      vals <- as.numeric(mat)
      if (length(vals) > 1 && length(unique(vals)) > 1) {
         pheatmap::pheatmap(mat, ...)
      } else {
         plot.new()
         title(main = list(...)$main)
         mtext("No variation to plot", side = 3)
      }
   }
   
   # 1) Residual–Residual (ε-ε) correlations
   cor_eps <- cor(resid, use = "pairwise.complete.obs")
   safe_pheatmap(
      cor_eps,
      cluster_rows = FALSE,
      cluster_cols = FALSE,
      main         = paste(label, "Residual Correlations (ε-ε)"),
      color        = correlation_color_scale(),
      breaks       = seq(-1, 1, length.out = 51)
   )
   if (ncol(resid) > 1) {
      safe_hist(
         cor_eps[lower.tri(cor_eps)],
         main = paste(label, "Off-diag ε-ε Correlations"),
         xlab = "Correlation",
         col = "salmon",
         border = "white"
      )
   }
   
   # 2) Factor–Residual (η-ε) correlations
   cor_b_eps <- cor(eta, resid, use = "pairwise.complete.obs")
   safe_pheatmap(
      cor_b_eps,
      cluster_rows = FALSE,
      cluster_cols = FALSE,
      main         = paste(label, "Factor–Residual Correlations (η-ε)"),
      color        = correlation_color_scale(),
      breaks       = seq(-1, 1, length.out = 51)
   )
   safe_hist(
      as.numeric(cor_b_eps),
      main = paste(label, "η–ε Correlations Distribution"),
      xlab = "Correlation",
      col = "lightgreen",
      border = "white",
      breaks = 30
   )
   
   # 3) Factor–Factor (η–η) correlations **across all people**
   cor_eta <- cor(eta, use = "pairwise.complete.obs")
   # Only plot pheatmap if matrix is not 1x1 and not all values are the same
   if (ncol(eta) > 1 && length(unique(as.numeric(cor_eta))) > 1) {
      safe_pheatmap(
         cor_eta,
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         main         = paste(label, "Factor–Factor Correlations (η–η)"),
         color        = correlation_color_scale(),
         breaks       = seq(-1, 1, length.out = 51)
      )
   } else if (ncol(eta) > 1) {
      plot.new()
      title(main = paste(label, "Factor–Factor (η–η) Correlations"))
      mtext("No variation to plot", side = 3)
   }
   if (ncol(eta) > 1 && length(unique(as.numeric(cor_eta))) > 1) {
      safe_hist(
         cor_eta[lower.tri(cor_eta)],
         main = paste(label, "Off-diag η–η Correlations"),
         xlab = "Correlation",
         col = "skyblue",
         border = "darkblue",
         breaks = 25
      )
   }
   
   # Print summary of the correlations
   if (ncol(resid) > 1) {
      cat(sprintf("\n[%s] Max abs off-diag ε-ε: %.3f\n", label, max(abs(cor_eps[lower.tri(cor_eps)]))))
   }
   if (length(cor_b_eps) > 0) {
      cat(sprintf("[%s] Max abs η-ε: %.3f\n", label, max(abs(cor_b_eps))))
   }
   if (ncol(eta) > 1 && length(unique(as.numeric(cor_eta))) > 1) {
      cat(sprintf("[%s] Max abs off-diag η–η: %.3f\n", label, max(abs(cor_eta[lower.tri(cor_eta)]))))
   }
   
   invisible(list(
      resid_cor         = cor_eps,
      factor_resid_cor  = cor_b_eps,
      factor_factor_cor = cor_eta
   ))
}





#' @title Summarize Residual Diagnostics by Posterior Sample
#' @description
#' Computes residuals, normality tests, Wasserstein distances, skewness and kurtosis for posterior draws.
#' @param Y Data matrix.
#' @param fit Fitted model object.
#' @param n_perm Number of permutations for null distribution.
#' @return List of data frames and statistics.
#' @export
residuals_by_sample <- function(Y, fit, n_perm){
   # Calculate residuals
   n_samp <- dim(fit$posterior$Lambda)[3]
   sub_samp <- sample(n_samp, 100)
   
   residuals <- map(sub_samp, function(x){
      return(Y - fit$posterior$Eta[,,x] %*% t(fit$posterior$Lambda[,,x]))
   })
   
   # Tests of normality - expand
   norm_stats <- map(residuals, function(res){
      p_vals <- apply(res, 2, function(col){
         return(shapiro.test(col)$p.value)
      })
      return(data.frame(Variate = paste0("Var ", 1:length(p_vals)),
                        PVal = p_vals))
   }) %>% 
      list_rbind() %>%
      mutate(Sample = row_number())
   
   # Wasserstein distances to null
   null_vals <- build_null_correlations(Y, n_perm = n_perm)
   wass_dists <- map(residuals, function(res){
      res_cors <- get_off_diagonal(cor(res, use = "pairwise.complete.obs"))
      return(wasserstein1d(null_vals, res_cors))
   }) %>% unlist()
   
   # Test of zero skewness
   skew_pvals <- map(residuals, function(res){
      p_vals <- apply(res, 2, function(col){
         return(agostino.test(col)$p.value)
      })
      return(data.frame(Variate = paste0("Var ", 1:length(p_vals)),
                        PVal = p_vals))
   }) %>% 
      list_rbind() %>%
      mutate(Sample = row_number())
   
   # Empirical Kurtosis calculation
   kurt_vals <- map(residuals, function(res){
      empiric <- apply(res, 2, function(col){
         return(kurtosis(col))
      })
      return(data.frame(Variate = paste0("Var ", 1:length(empiric)),
                        Kurtosis = empiric))
   }) %>% 
      list_rbind() %>%
      mutate(Sample = row_number())
   
   return(list(Normality = norm_stats, 
               Wasser = wass_dists, 
               Skew = skew_pvals, 
               Kurtosis = kurt_vals))
}


#' @title Summarize Convergence Diagnostics for Bayesian Factor Model
#' @description
#' Computes Rhat, bulk/tail effective sample sizes for main model quantities.
#' @param fit Fitted model object (with $fit and $posterior elements).
#' @return Data frame summarizing convergence metrics.
#' @export
bfm_convergence <- function(fit){
   chains <- fit$fit
   n_chains <- length(chains)
   n_samp <- dim(chains[[1]]$Sigma_samps)[2]
   
   lin_preds <- map(1:n_chains, function(c){
      output <- map(1:n_samp, function(s){
         return(chains[[c]]$Eta_samps[,,s] %*% t(chains[[c]]$Lambda_samps[,,s]))
      }) %>% abind(along = 3)
      return(output)
   }) %>% abind(along = 4)
   
   sigmas <- map(1:n_chains, function(c){
      output <- map(1:n_samp, function(s){
         return(chains[[c]]$Sigma_samps[,s])
      }) %>% abind(along = 2)
   }) %>% abind(along = 3)
   
   covar <- map(1:n_chains, function(c){
      output <- map(1:n_samp, function(s){
         L = chains[[c]]$Lambda_samps[,,s]
         return(L %*% t(L))
      }) %>% abind(along = 3)
   }) %>% abind(along = 4)
   
   N <- dim(lin_preds)[1]
   M <- dim(lin_preds)[2]
   
   rhats_lp <- matrix(NA, nrow = N, ncol = M)
   bess_lp <- matrix(NA, nrow = N, ncol = M)
   tess_lp <- matrix(NA, nrow = N, ncol = M)
   
   rhats_sig <- rep(NA, M)
   bess_sig <- rep(NA, M)
   tess_sig <- rep(NA, M)
   
   rhats_cov <- matrix(NA, nrow = M, ncol = M)
   bess_cov <- matrix(NA, nrow = M, ncol = M)
   tess_cov <- matrix(NA, nrow = M, ncol = M)
   
   for(m in 1:M){
      rhats_sig[m] <- Rhat(sigmas[m,,])
      bess_sig[m] <- ess_bulk(sigmas[m,,])
      tess_sig[m] <- ess_tail(sigmas[m,,])
      for(n in 1:N){
         rhats_lp[n,m] <- Rhat(lin_preds[n,m,,])
         bess_lp[n,m] <- ess_bulk(lin_preds[n,m,,])
         tess_lp[n,m] <- ess_tail(lin_preds[n,m,,])
      }
      for(mp in 1:M){
         rhats_cov[m, mp] <- Rhat(covar[m,mp,,])
         bess_cov[m, mp] <- ess_bulk(covar[m,mp,,])
         tess_cov[m, mp] <- ess_tail(covar[m,mp,,])
      }
   }
   
   lp_meas <- data.frame(Summary = c(rep("Median", 3), c("Max", "Min", "Min")),
                         Measure = rep(c("Rhat", "Bulk ESS", "Tail ESS"), 2), 
                         Value = c(median(rhats_lp), median(bess_lp), median(tess_lp), 
                                   max(rhats_lp), min(bess_lp), min(tess_lp)))
   
   sig_meas <- data.frame(Summary = c(rep("Median", 3), c("Max", "Min", "Min")),
                          Measure = rep(c("Rhat", "Bulk ESS", "Tail ESS"), 2), 
                          Value = c(median(rhats_sig), median(bess_sig), median(tess_sig), 
                                    max(rhats_sig), min(bess_sig), min(tess_sig)))
   
   cov_meas <- data.frame(Summary = c(rep("Median", 3), c("Max", "Min", "Min")),
                          Measure = rep(c("Rhat", "Bulk ESS", "Tail ESS"), 2), 
                          Value = c(median(rhats_cov), median(bess_cov), median(tess_cov), 
                                    max(rhats_cov), min(bess_cov), min(tess_cov)))
   
   return(rbind(lp_meas %>% mutate(Quantity = "Linear Predictor"), 
                sig_meas %>% mutate(Quantity = "Sigma"), 
                cov_meas %>% mutate(Quantity = "Covariance")))
}


#' @title Summarize Posterior Sparsity and Covariance Error
#' @description
#' Computes elementwise sparsity of Lambda, and diagonal/off-diagonal covariance error for posterior draws.
#' @param Y Data matrix.
#' @param fit Fitted model object.
#' @return List with data frames of sparsity and covariance errors.
#' @export
lambda_by_sample <- function(Y, fit){
   n_samp <- dim(fit$posterior$Lambda)[3]
   sub_samp <- sample(n_samp, 100)
   n <- nrow(Y)
   
   # Use sample covariance
   data_cov <- cov(Y)  # or: t(Y) %*% Y / (n - 1)
   
   sparsity <- map(sub_samp, function(x){
      L <- fit$posterior$Lambda[,,x]
      return(mean(abs(L) < 1e-8))  # Use abs() for sparsity check
   }) %>% unlist()
   sparse_df = data.frame(Sample = 1:length(sparsity), 
                          Sparsity = sparsity)
   
   cov_dist <- map(sub_samp, function(x){
      L <- fit$posterior$Lambda[,,x]
      # FIX 2: Sigma is already σ², don't square it again
      Sig_sq <- fit$posterior$Sigma[,x]
      
      # Model covariance: Σ = ΛΛ' + diag(σ²)
      model_cov <- L %*% t(L) + diag(Sig_sq)
      diff <- abs(data_cov - model_cov)
      return(diff)
   })
   
   cov_diag <- map(1:length(cov_dist), function(x){
      mat_err = cov_dist[[x]]
      errs = diag(mat_err)
      return(data.frame(Max = max(errs),
                        Median = median(errs),
                        Sample = x))
   }) %>% list_rbind()
   
   cov_off_diag <- map(1:length(cov_dist), function(x){
      mat_err = cov_dist[[x]]
      errs = get_off_diagonal(mat_err)
      return(data.frame(Max = max(errs),
                        Median = median(errs),
                        Sample = x))
   }) %>% list_rbind()
   
   return(list(Cov_Off_Diagonal = cov_off_diag,
               Cov_Diagonal = cov_diag,
               Sparse = sparse_df))
}


#' @title Summarize Matrix Normality (Columnwise Shapiro-Wilk)
#' @description
#' Computes Shapiro-Wilk normality test p-values for each column of a matrix. Returns min and median p-value.
#' @param mat Numeric matrix.
#' @return List with \code{min_pvalue} and \code{median_pvalue}.
#' @export
summarize_normality <- function(mat) {
   pvals <- apply(mat, 2, function(col) {
      n <- length(col)
      if (n < 3) {
         return(NA_real_)
      }
      # Subsample if too large
      if (n > 5000) {
         col <- sample(col, 5000)
      }
      shapiro.test(col)$p.value
   })
   
   list(
      min_pvalue    = min(pvals, na.rm = TRUE),
      median_pvalue = median(pvals, na.rm = TRUE)
   )
}



#' @title Summarize Fit Diagnostics Across Models
#' @description
#' For a set of Bayesian factor model fits, computes quantile-MSE distances to null, and normality statistics on scores and residuals.
#' @param data_matrix Data matrix used for model fitting.
#' @param fits Named list of fitted model objects.
#' @param n_perm Number of permutations for empirical null (default: 1000).
#' @param prob_seq Quantiles for scoring (default: \code{seq(0.1, 0.9, by = 0.1)}).
#' @param null_sd Numeric. Reference normal SD for quantile-MSE (default: 0.02).
#' @return Data frame of diagnostics for each model.
#' @export
summarize_fit_diagnostics <- function(data_matrix,
                                      fits,
                                      n_perm   = 1000,
                                      prob_seq = seq(0.1, 0.9, by = 0.1),
                                      null_sd  = 0.02) {
   # 1) build empirical null once
   null_vals    <- build_null_correlations(data_matrix, n_perm = n_perm)
   null_quant   <- quantile(null_vals, probs = prob_seq)
   
   # 2) loop over each fit
   stats_list <- lapply(names(fits), function(fit_name) {
      fit      <- fits[[fit_name]]
      Lmat     <- as.matrix(fit$Lambda_hat)
      # normalize each loading vector
      Lnorm    <- apply(Lmat, 2, function(col) col / sqrt(sum(col^2)))
      # factor scores:  η = Y L (LᵀL)⁻¹
      scores   <- data_matrix %*% Lnorm %*% solve(crossprod(Lnorm))
      # residuals:  ε = Y − η Lᵀ
      residuals <- data_matrix - scores %*% t(Lnorm)
      
      # 3) get off‑diag correlations
      corr_scores   <- get_off_diagonal(cor(scores,   use = "pairwise.complete.obs"))
      corr_resid    <- get_off_diagonal(cor(residuals, use = "pairwise.complete.obs"))
      
      # 4) quantile‑MSE distances vs empirical null
      q_scores <- quantile(corr_scores, probs = prob_seq)
      q_resid  <- quantile(corr_resid,  probs = prob_seq)
      dist_scores <- mean((q_scores - null_quant)^2)
      dist_resid  <- mean((q_resid  - null_quant)^2)
      
      # 5) normality summaries
      norm_scores <- summarize_normality(scores)
      norm_resid  <- summarize_normality(residuals)
      
      # 6) pack into a named vector
      c(
         corr_dist_scores   = dist_scores,
         corr_dist_residual = dist_resid,
         score_min_pvalue   = norm_scores$min_pvalue,
         score_med_pvalue   = norm_scores$median_pvalue,
         resid_min_pvalue   = norm_resid$min_pvalue,
         resid_med_pvalue   = norm_resid$median_pvalue
      )
   })
   
   # 7) assemble results
   stats_df <- do.call(rbind, stats_list)
   rownames(stats_df) <- names(fits)
   as.data.frame(stats_df)
}





#' @keywords internal
correlation_color_scale <- function(n = 50) {
   # Standardized color scale for correlation matrices: -1 = blue, 0 = white, 1 = red
   colorRampPalette(c("blue", "white", "red"))(n)
}

#' @keywords internal
safe_factor_scores <- function(Y, L) {
   # Safely compute factor scores η = Y L (LᵀL)⁻¹
   # Uses generalized inverse if standard solve fails
   crossprod_L <- crossprod(L)
   inv_L <- tryCatch(
      solve(crossprod_L),
      error = function(e) {
         warning("Matrix LᵀL is singular; using generalized inverse", call. = FALSE)
         ginv(crossprod_L)
      }
   )
   Y %*% L %*% inv_L
}

#' @keywords internal
get_off_diagonal <- function(M) {
   M[lower.tri(M)]
}

#' @keywords internal
build_null_correlations <- function(data_matrix, n_perm = 1000) {
   replicate(n_perm, {
      shuffled <- apply(data_matrix, 2, sample)
      get_off_diagonal(cor(shuffled, use = "pairwise.complete.obs"))
   }) %>%
      as.numeric()
}





# ============================================================
#  Simulation evaluation: metrics against a known true Omega
# ============================================================

#' @title Simulate Data from a Factor Model
#' @description
#' Generates data from a known factor model, returning the data matrix and the
#' true marginal covariance Omega = Lambda Lambda' + Sigma. Useful for building
#' reproducible simulation studies.
#' @param Lambda True loading matrix (P x K).
#' @param Sigma True residual covariance: either a length-P vector of variances
#'   or a P x P diagonal matrix.
#' @param n Number of observations to generate.
#' @param seed Optional integer seed for reproducibility.
#' @return A list with \code{dat} (n x P data matrix) and \code{Omega} (the true
#'   P x P covariance).
#' @export
simulate_factor_data <- function(Lambda, Sigma, n, seed = NULL) {
   if (!is.null(seed)) set.seed(seed)
   Lambda <- as.matrix(Lambda)
   P <- nrow(Lambda)
   if (is.matrix(Sigma)) Sigma_mat <- Sigma else Sigma_mat <- diag(Sigma, P)
   Omega <- tcrossprod(Lambda) + Sigma_mat
   Z   <- matrix(rnorm(n * P), nrow = n)
   dat <- Z %*% chol(Omega)
   list(dat = dat, Omega = Omega)
}

#' @keywords internal
# Reconstruct an estimated Omega from a single fit.
#  method = "posterior_mean": average Lambda Lambda' + diag(Sigma) over draws
#  method = "plugin":         Lambda_hat Lambda_hat' + diag(mean Sigma)
reconstruct_omega <- function(fit, method = c("posterior_mean", "plugin")) {
   method <- match.arg(method)
   if (method == "plugin") {
      L <- as.matrix(fit$Lambda_hat)
      Sig <- rowMeans(fit$posterior$Sigma)
      return(tcrossprod(L) + diag(Sig))
   }
   Lambda_draws <- fit$posterior$Lambda      # P x K x ndraws
   Sigma_draws  <- fit$posterior$Sigma       # P x ndraws
   P      <- dim(Lambda_draws)[1]
   ndraws <- dim(Lambda_draws)[3]
   Omega_sum <- matrix(0, P, P)
   for (d in seq_len(ndraws)) {
      Ld <- matrix(Lambda_draws[, , d], nrow = P)
      Omega_sum <- Omega_sum + tcrossprod(Ld) + diag(Sigma_draws[, d])
   }
   Omega_sum / ndraws
}

#' @keywords internal
# Per-draw Omega array (P x P x ndraws), used for coverage.
omega_draws_array <- function(fit) {
   Lambda_draws <- fit$posterior$Lambda
   Sigma_draws  <- fit$posterior$Sigma
   P      <- dim(Lambda_draws)[1]
   ndraws <- dim(Lambda_draws)[3]
   out <- array(0, dim = c(P, P, ndraws))
   for (d in seq_len(ndraws)) {
      Ld <- matrix(Lambda_draws[, , d], nrow = P)
      out[, , d] <- tcrossprod(Ld) + diag(Sigma_draws[, d])
   }
   out
}

#' @title Mean Squared Error of the Estimated Covariance
#' @description
#' Computes the mean squared error of the estimated marginal covariance
#' \eqn{\widehat{\Omega}} against a known true \eqn{\Omega}, for one fit or a
#' list of fits. Intended for simulation studies where the truth is known.
#' @param fits A single fitted model object or a (optionally named) list of them.
#' @param Omega_true The true P x P covariance matrix.
#' @param method How to reconstruct \eqn{\widehat{\Omega}}: \code{"posterior_mean"}
#'   (default; averages over posterior draws) or \code{"plugin"} (uses the
#'   posterior-mean loadings and residual variances).
#' @return A data frame with one row per fit and columns \code{fit},
#'   \code{mse_all}, \code{mse_diag}, \code{mse_offdiag}.
#' @export
omega_mse <- function(fits, Omega_true,
                      method = c("posterior_mean", "plugin")) {
   method <- match.arg(method)
   if (!is.null(fits$posterior) || !is.null(fits$Lambda_hat)) fits <- list(fits)
   labels <- names(fits); if (is.null(labels)) labels <- paste0("Fit ", seq_along(fits))
   
   dg <- diag(TRUE, nrow(Omega_true))
   od <- upper.tri(Omega_true, diag = FALSE)
   
   rows <- lapply(seq_along(fits), function(i) {
      Omega_hat <- reconstruct_omega(fits[[i]], method = method)
      diff2 <- (Omega_hat - Omega_true)^2
      data.frame(
         fit         = labels[i],
         mse_all     = mean(diff2),
         mse_diag    = mean(diff2[dg]),
         mse_offdiag = mean(diff2[od]),
         stringsAsFactors = FALSE
      )
   })
   do.call(rbind, rows)
}

#' @title Credible-Interval Coverage of the Estimated Covariance
#' @description
#' Computes empirical coverage and mean width of posterior credible intervals
#' for the entries of \eqn{\Omega} against a known truth, for one fit or a list
#' of fits. Coverage is reported over all unique entries and split into the
#' diagonal (variances) and off-diagonal (covariances).
#' @param fits A single fitted model object or a (optionally named) list of them.
#' @param Omega_true The true P x P covariance matrix.
#' @param level Nominal credible level (default 0.95).
#' @return A data frame with one row per fit and columns \code{fit},
#'   \code{cover_all}, \code{cover_diag}, \code{cover_offdiag}, \code{ci_width}.
#' @export
omega_coverage <- function(fits, Omega_true, level = 0.95) {
   if (!is.null(fits$posterior) || !is.null(fits$Lambda_hat)) fits <- list(fits)
   labels <- names(fits); if (is.null(labels)) labels <- paste0("Fit ", seq_along(fits))
   
   a    <- (1 - level) / 2
   ut   <- upper.tri(Omega_true, diag = TRUE)
   dg   <- diag(TRUE, nrow(Omega_true))
   od   <- upper.tri(Omega_true, diag = FALSE)
   
   rows <- lapply(seq_along(fits), function(i) {
      Od <- omega_draws_array(fits[[i]])
      lo <- apply(Od, c(1, 2), quantile, probs = a)
      hi <- apply(Od, c(1, 2), quantile, probs = 1 - a)
      covered <- (lo <= Omega_true) & (Omega_true <= hi)
      width   <- hi - lo
      data.frame(
         fit           = labels[i],
         cover_all     = mean(covered[ut]),
         cover_diag    = mean(covered[dg]),
         cover_offdiag = mean(covered[od]),
         ci_width      = mean(width[ut]),
         stringsAsFactors = FALSE
      )
   })
   do.call(rbind, rows)
}




#' @title Run a Replicated Omega Recovery Study
#' @description
#' Convenience driver that, for a single parameter configuration, generates
#' \code{B} datasets, fits one or more methods to each, and records the
#' per-replicate Omega MSE (and optionally coverage) against the known truth.
#' Intended to reproduce the structure of the simulation study in a single call.
#' @param Lambda True loading matrix (P x K).
#' @param Sigma True residual covariance: a length-P variance vector or P x P
#'   diagonal matrix.
#' @param n Number of observations per dataset.
#' @param B Number of replicate datasets (default 200).
#' @param methods Character vector of method names passed to
#'   \code{run_rcpp_model} (e.g. \code{c("dl", "mgps")}).
#' @param k0 Number of factors to fit (defaults to \code{ncol(Lambda)}).
#' @param base_seed Integer base seed; replicate \code{b} uses
#'   \code{base_seed + b} (default 42).
#' @param coverage Logical; also compute credible-interval coverage
#'   (default TRUE).
#' @param ... Additional arguments forwarded to \code{run_rcpp_model}
#'   (e.g. \code{nrun}, \code{burn}).
#' @return A data frame with one row per (method, replicate), containing the
#'   MSE columns from \code{omega_mse} and, if requested, the coverage columns
#'   from \code{omega_coverage}, plus a \code{replicate} index.
#' @export
run_omega_study <- function(Lambda, Sigma, n, B = 200, methods,
                            k0 = NULL, base_seed = 42,
                            coverage = TRUE, ...) {
   Lambda <- as.matrix(Lambda)
   if (is.null(k0)) k0 <- ncol(Lambda)
   
   all_rows <- vector("list", B)
   for (b in seq_len(B)) {
      sim <- simulate_factor_data(Lambda, Sigma, n = n, seed = base_seed + b)
      fits <- lapply(methods, function(m) {
         run_rcpp_model(method = m, dat = sim$dat, k0 = k0,
                        save_rds = FALSE, verbose = FALSE, ...)
      })
      names(fits) <- methods
      
      mse_b <- omega_mse(fits, sim$Omega)
      if (coverage) {
         cov_b <- omega_coverage(fits, sim$Omega)
         row_b <- merge(mse_b, cov_b, by = "fit")
      } else {
         row_b <- mse_b
      }
      row_b$replicate <- b
      all_rows[[b]] <- row_b
   }
   do.call(rbind, all_rows)
}

#' @title Summarize a Replicated Omega Recovery Study
#' @description
#' Collapses the per-replicate output of \code{run_omega_study} (or any data
#' frame with a \code{fit} column and numeric metric columns) into the mean,
#' median, and standard deviation of each metric across replicates, one row per
#' method. Reproduces the summary format of the simulation tables.
#' @param study_df Data frame with a \code{fit} column and numeric metric
#'   columns (e.g. the output of \code{run_omega_study}).
#' @param metrics Character vector of column names to summarize. Defaults to all
#'   numeric columns except \code{replicate}.
#' @return A data frame with one row per method and, for each metric, columns
#'   \code{<metric>_mean}, \code{<metric>_median}, \code{<metric>_sd}.
#' @export
summarize_omega_study <- function(study_df, metrics = NULL) {
   if (is.null(metrics)) {
      num_cols <- names(study_df)[vapply(study_df, is.numeric, logical(1))]
      metrics  <- setdiff(num_cols, "replicate")
   }
   methods <- unique(study_df$fit)
   
   rows <- lapply(methods, function(m) {
      sub <- study_df[study_df$fit == m, , drop = FALSE]
      out <- data.frame(fit = m, stringsAsFactors = FALSE)
      for (met in metrics) {
         v <- sub[[met]]
         out[[paste0(met, "_mean")]]   <- mean(v,   na.rm = TRUE)
         out[[paste0(met, "_median")]] <- median(v, na.rm = TRUE)
         out[[paste0(met, "_sd")]]     <- sd(v,     na.rm = TRUE)
      }
      out
   })
   do.call(rbind, rows)
}
