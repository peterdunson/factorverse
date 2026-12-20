# mnl_kgt1.R ── MNL with the single MH score step ("mh1", the authors' code
# before 13 Dec 2026) and the exact score update, against MGPS, on the paper's
# (K, P) = (2, 10) and (5, 50) datasets, parameter sets 1 and 3, replicates 1-5
# (N = 200, nrun 16000, burn 8000).
#
# Both MNL variants use theta_update = "beta", the MH step for theta in the
# authors' code since 9 Aug 2026, so that only the score update differs.
# theta_update_check.R covers theta.
#
# offdiag_ratio is the regression slope of estimated on true off-diagonal
# entries of Omega (1 = recovered on average, < 1 = shrunk).
#
#   Rscript paper_simulations/diagnostics/mnl_kgt1.R [--workers N]
source(file.path("paper_simulations", "diagnostics", "common.R"))

grid <- expand.grid(sc = c("k2_p10", "k5_p50"), set = c(1, 3), rep = 1:5,
                    method = c("mnl_mh1", "mnl_exact", "mgps"), stringsAsFactors = FALSE)
out <- do.call(rbind, run_parallel(split(grid, seq_len(nrow(grid))), function(g) {
   KP <- if (g$sc == "k2_p10") c(2, 10) else c(5, 50)
   d <- paper_data(KP[1], KP[2], g$set, g$rep)
   set.seed(7 + g$rep)
   f <- if (g$method == "mgps") {
      factorverse:::linearMGPS_cpp(d$X, 16000, 8000, k0 = KP[1], verbose = FALSE)
   } else {
      factorverse:::linearMNL_cpp(d$X, 16000, 8000, k0 = KP[1], verbose = FALSE,
                                  b_update = sub("mnl_", "", g$method),
                                  theta_update = "beta")
   }
   Oh <- omega_hat(f$Lambda_samps[, 1:KP[1], , drop = FALSE], f$Sigma_samps)
   O <- d$params$Omega
   data.frame(g, mse = mean((Oh - O)^2), mse_samplecov = mean((cov(d$X) - O)^2),
              offdiag_ratio = offdiag_ratio(Oh, O),
              theta_acc = if (is.null(f$theta_accept)) NA else mean(f$theta_accept))
}))
write_out(out, "mnl_kgt1.csv")
print(aggregate(cbind(mse, mse_samplecov, offdiag_ratio, theta_acc) ~ sc + set + method,
                out, function(v) round(mean(v), 4), na.action = na.pass), row.names = FALSE)
