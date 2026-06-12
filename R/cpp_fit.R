#' @useDynLib factorverse, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @import Rcpp
#' @import abind
#' @title Run Bayesian Factor Model via Rcpp
#' @description
#' Wrapper to compile and run Bayesian factor model samplers implemented in C++ via Rcpp.
#' Selects the appropriate sampler, loads and processes the data, and manages multiple chains.
#' @param method Character. Model method: one of \code{"mgps"}, \code{"ssl"}, \code{"hs"}, \code{"bass"}, \code{"dl"}, \code{"mnl"}.
#' @param dat Numeric matrix or data.frame. The data matrix to model (already loaded in R; not a file path).
#' @param project_dir Character. Base directory for project files (default: working directory).
#' @param output_subdir Character. Subdirectory for saving results (optional).
#' @param chains Integer. Number of chains to run (default: 4).
#' @param nrun Integer. Total MCMC iterations (default: 16000).
#' @param burn Integer. Burn-in iterations per chain (default: 8000).
#' @param prop Numeric. Proposal parameter for sampler.
#' @param eps Numeric. Tolerance parameter.
#' @param k0 Integer. Number of factors (0 for auto).
#' @param adapt Logical. Whether to adapt the number of factors (default: FALSE).
#' @param loading_threshold Numeric. Post-processing step. First, any individual loading in the posterior mean matrix with an absolute value below this threshold is set to 0. Second, any factor (column) that is now entirely zero is removed from the final output. Set to 0 to disable (default is 0).
#' @param verbose Logical. Print progress messages.
#' @param save_rds Logical. Save fit object as RDS file.
#' @param keep_fit Logical. Return full fit list.
#' @param keep_posterior Logical. Return posterior draws.
#' @param keep_Lambda_hat Logical. Return posterior mean of loadings.
#' @return A list containing (optionally) \code{$fit} (all chains), \code{$posterior} (draws), \code{$Lambda_hat} (posterior mean).
#' @export
run_rcpp_model <- function(method,
                           dat,
                           output_subdir   = "",
                           chains          = 4,
                           nrun            = 16000,
                           burn            = 8000,
                           prop            = 1,
                           eps             = 1e-3,
                           k0              = 0,
                           adapt           = FALSE,
                           loading_threshold = 0,
                           verbose         = TRUE,
                           save_rds        = TRUE,
                           keep_fit        = TRUE,
                           keep_posterior  = TRUE,
                           keep_Lambda_hat = TRUE) {
   
   # 1. Validate method
   method <- tolower(method)
   stopifnot(method %in% c("mgps","ssl","hs","bass","dl","mnl"))
   
   # Set output directory
   output_dir <- if (nzchar(output_subdir)) output_subdir else getwd()
   if (save_rds && !dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
   
   X <- as.matrix(dat)
   p <- ncol(X)
   
   # 5. Build the sampler function name
   fn_name <- paste0("linear", toupper(method), "_cpp")
   
   # 6. Run chains
   res_list <- vector("list", chains)
   seeds    <- sample.int(.Machine$integer.max, chains)
   
   for (i in seq_len(chains)) {
      set.seed(seeds[i])
      if (verbose)
         cat(sprintf("Chain %d/%d (seed=%d)\n", i, chains, seeds[i]))
      
      res_list[[i]] <- do.call(fn_name, list(
         X       = X,
         nrun    = nrun,
         burn    = burn,
         prop    = prop,
         eps     = eps,
         k0      = k0,
         adapt   = adapt,
         verbose = verbose
      ))
   }
   
   # 7. Bind draws across chains
   all_Lambda <- abind(lapply(res_list, `[[`, "Lambda_samps"), along = 3)
   all_b    <- abind(lapply(res_list, `[[`, "b_samps"),    along = 3)
   all_Sigma  <- abind(lapply(res_list, `[[`, "Sigma_samps"),  along = 2)
   all_K      <- unlist(lapply(res_list, `[[`, "K_samps"))
   
   # 8. Post-processing: Trim empty and weak factors
   # Step 8.1: Determine the number of factors used and trim empty columns
   if (adapt) {
      K_effective <- if (length(all_K) > 0) max(all_K, na.rm = TRUE) else 0
   } else {
      K_effective <- if (k0 > 0) k0 else floor(log(p) * 3)
   }
   
   if (K_effective > 0 && K_effective < ncol(all_Lambda)) {
      all_Lambda <- all_Lambda[, 1:K_effective, , drop = FALSE]
      all_b    <- all_b[, 1:K_effective, , drop = FALSE]
   }
   
   # Calculate initial posterior mean
   Lambda_hat <- apply(all_Lambda, c(1,2), mean)
   
   # Step 8.2: Set small loadings to zero, then prune any all-zero factors
   if (loading_threshold > 0 && ncol(Lambda_hat) > 0) {
      
      # Step 1: Set individual loadings below the threshold to zero
      Lambda_hat[abs(Lambda_hat) < loading_threshold] <- 0
      
      # Step 2: Identify and remove any columns that are now entirely zero
      is_all_zero <- colSums(Lambda_hat != 0) == 0
      factors_to_keep <- which(!is_all_zero)
      
      if (length(factors_to_keep) < ncol(Lambda_hat)) {
         if(verbose) cat(sprintf("Post-processing: Pruning %d all-zero factor(s)\n",
                                 ncol(Lambda_hat) - length(factors_to_keep)))
         
         all_Lambda <- all_Lambda[, factors_to_keep, , drop = FALSE]
         all_b    <- all_b[, factors_to_keep, , drop = FALSE]
         Lambda_hat <- Lambda_hat[, factors_to_keep, drop = FALSE]
      }
   }
   
   # 9. Assemble final results
   posterior  <- list(Lambda  = all_Lambda,
                      b     = all_b,
                      Sigma   = all_Sigma,
                      K_samps = all_K)
   
   # 10. Save results (conditionally)
   k_str <- if (adapt) "auto" else ifelse(k0 > 0, as.character(k0), "auto")
   fname <- sprintf("fit_cpp_%s_k%s.rds",
                    toupper(method),
                    k_str)
   
   result <- list()
   if (keep_fit)        result$fit        <- res_list
   if (keep_posterior)  result$posterior  <- posterior
   if (keep_Lambda_hat) result$Lambda_hat <- Lambda_hat
   
   if (save_rds) {
      saveRDS(result,
              file = file.path(output_dir, fname))
   }
   
   invisible(result)
}


#' @title Fit a Bayesian Factor Model
#' @description
#' Fits a Bayesian factor model with the chosen loading or score prior. A
#' convenient front end to \code{\link{run_rcpp_model}}; the two are
#' interchangeable and take the same arguments.
#' @param method Prior to use: one of \code{"mgps"}, \code{"ssl"}, \code{"dl"},
#'   \code{"hs"}, \code{"bass"}, \code{"mnl"}.
#' @param dat An n x P data matrix (rows are observations, columns variables).
#' @param k0 Number of factors to fit.
#' @param ... Further arguments passed to \code{\link{run_rcpp_model}}
#'   (e.g. \code{nrun}, \code{burn}, \code{chains}, \code{save_rds},
#'   \code{verbose}).
#' @return A fitted model object; see \code{\link{run_rcpp_model}}.
#' @export
fit_bfm <- function(method, dat, k0, ...) {
   run_rcpp_model(method = method, dat = dat, k0 = k0, ...)
}
