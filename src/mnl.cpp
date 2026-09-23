// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>
using namespace arma;

// ============================================================================
//  linearMNL_cpp : Sparse Bayesian Factor Model with Mass-Nonlocal Scores
//  (BFMAN, Huang, Zorzetto, De Vito 2025)
//  Faithful C++ port of the reference R implementation (y1jHuang/nonloc_sparse_bayes).
//  Factor scores denoted b (package convention; = eta in the reference paper).
//
//  Fidelity vs. reference R:
//   - Z update marginalizes b (closed-form t), NOT pMOM-at-current-b
//   - b update: a, b_coef defined exactly as reference; random-walk MH (M=2, step=1)
//   - psi = 1/(3*theta), deterministic per factor (NOT sampled)
//   - theta: MH step with Beta(a_theta=1 + n_k, b_theta=5 + n - n_k) proposal
//   - Z initialized to ALL ONES, b to ZERO, psi to ONE (reference init)
//   - Lambda_hat / b_hat summarized by the MEDIAN over draws (reference)
// ============================================================================

// ---- pos_eta target (reference func_lib.R):  log pi(x) = -a*(x + d/a)^2 + log(x^2)
//      (d here is the reference's "b" coefficient; renamed to avoid clashing
//       with the score matrix b used in this package)
inline double log_pos_b(double x, double a, double d) {
   return -a * std::pow(x + d/a, 2) + std::log(x*x + 1e-300);
}

// ---- Random-walk MH on the score posterior. Mirrors reference MH(M=2, step_size=1).
inline double mh_b(double init, double a, double d, int M = 2, double step = 1.0) {
   double cur = init;
   for (int m = 1; m < M; ++m) {
      double cand = R::rnorm(cur, step);
      double logr = log_pos_b(cand, a, d) - log_pos_b(cur, a, d);
      if (std::log(R::runif(0.0, 1.0)) <= logr) cur = cand;
   }
   return cur;
}

// ---- MGPS local shrinkage phi_jh ~ Gamma((df+1)/2, (df + tau_h*lambda_jh^2)/2)
inline arma::mat phi_mg_posterior(const arma::mat& Lambda,
                                  const arma::vec& tau,
                                  double df) {
   int P = Lambda.n_rows, K = Lambda.n_cols;
   if (K == 0) return arma::zeros<arma::mat>(P, 0);
   arma::mat phi(P, K);
   arma::mat Lambda_sq = arma::square(Lambda);
   arma::mat rate_phi  = (df + (Lambda_sq.each_row() % tau.t())) / 2.0;
   for (int j = 0; j < P; ++j)
      for (int h = 0; h < K; ++h)
         phi(j,h) = R::rgamma((df + 1.0)/2.0, 1.0 / rate_phi(j,h));
   return phi;
}

// ---- MGPS global multipliers delta_h (recompute tau after each; reference order)
inline arma::vec delta_mg_posterior(const arma::mat& Lambda,
                                    const arma::mat& phi,
                                    arma::vec delta,
                                    int K, int P,
                                    double a1, double b1,
                                    double a2, double b2) {
   if (K == 0) return arma::zeros<arma::vec>(0);
   arma::vec tau = arma::cumprod(delta);
   arma::rowvec phiLambda = arma::sum(phi % arma::square(Lambda), 0); // length K
   for (int h = 0; h < K; ++h) {
      double ad = (h == 0) ? a1 + 0.5 * P * K
      : a2 + 0.5 * P * (K - h);
      arma::rowvec tau_sub = tau.subvec(h, K-1).t();
      double bd = ((h == 0) ? b1 : b2)
         + 0.5 / delta(h) * arma::dot(tau_sub, phiLambda.subvec(h, K-1));
      delta(h) = R::rgamma(ad, 1.0 / bd);
      tau = arma::cumprod(delta);
   }
   return delta;
}

// ============================================================================
//  Main driver
// ============================================================================
// [[Rcpp::export]]
Rcpp::List linearMNL_cpp(const arma::mat& X,
                         int nrun, int burn,
                         int thin=1,
                         double prop=1.0,
                         double eps=1e-3,
                         int k0=0,
                         bool verbose=true,
                         bool dump=false,
                         std::string filename="samps.Rds",
                         int buffer=10000,
                         bool adapt=false) {
   if (nrun <= burn) Rcpp::stop("nrun must exceed burn");
   int n = X.n_rows, P = X.n_cols;
   int Npost = (nrun - burn) / thin;
   
   int K_max = P;
   int K = (k0 > 0) ? k0 : std::min(K_max, (int)std::floor(std::log((double)P) * 3.0));
   
   // --- hyperparameters (reference values) ---
   double a_sigma = 1.0, b_sigma = 0.3;
   double a1 = 2.1, b1 = 1.0;
   double a2 = 3.1, b2 = 1.0;
   double df = 3.0;
   double a_theta = 1.0, b_theta = 5.0;
   
   // --- initialization (reference: Z all ones, b zero) ---
   arma::umat Z = arma::ones<arma::umat>(n, K);
   arma::mat  b = arma::zeros<arma::mat>(n, K);
   arma::mat  Lambda = arma::zeros<arma::mat>(P, K);
   
   arma::vec  Sigma_inv(P);
   for (int j = 0; j < P; ++j) Sigma_inv(j) = R::rgamma(a_sigma, 1.0 / b_sigma);
   
   arma::mat  phi(P, K);
   for (int j = 0; j < P; ++j)
      for (int h = 0; h < K; ++h)
         phi(j,h) = R::rgamma(df/2.0, 2.0/df);
   
   arma::vec  delta(K);
   delta(0) = R::rgamma(a1, 1.0 / b1);
   for (int h = 1; h < K; ++h) delta(h) = R::rgamma(a2, 1.0 / b2);
   arma::vec  tau = arma::cumprod(delta);
   
   arma::vec  theta(K, arma::fill::value(0.5));
   arma::vec  psi = arma::ones<arma::vec>(K);   // reference init

   // --- storage ---
   arma::cube Lambda_samps(P, K_max, Npost, arma::fill::zeros);
   arma::cube b_samps(n, K_max, Npost, arma::fill::zeros);
   arma::mat  Sigma_samps(P, Npost);
   arma::vec  K_samps(Npost);
   arma::vec  theta_accept(K, arma::fill::zeros);   // post-burn-in MH acceptances
   int idx = 0;
   
   for (int it = 1; it <= nrun; ++it) {
      
      // ===== 1. Update Z (marginal over b; reference t-formula) =====
      for (int i = 0; i < n; ++i) {
         for (int k = 0; k < K; ++k) {
            double a = 1.0 / psi(k);
            for (int j = 0; j < P; ++j)
               a += Sigma_inv(j) * Lambda(j,k) * Lambda(j,k);
            double d = 0.0;  // reference "b" coefficient
            for (int j = 0; j < P; ++j) {
               double r = X(i,j);
               for (int l = 0; l < K; ++l)
                  if (l != k) r -= Lambda(j,l) * b(i,l);
                  d += r * Sigma_inv(j) * Lambda(j,k);
            }
            double t    = std::pow(a * psi(k), -1.5) * (1.0 + d*d/a) * std::exp(d*d/(2.0*a));
            double prob = 1.0 - (1.0 - theta(k)) / (1.0 - theta(k) + theta(k) * t);
            if (std::isnan(prob))
               Rcpp::stop("linearMNL_cpp: P(Z=1) is NaN at iteration %d, subject i=%d, factor k=%d (1-based)",
                          it, i + 1, k + 1);
            if (prob < 0.0) prob = 0.0;
            if (prob > 1.0) prob = 1.0;
            Z(i,k) = R::rbinom(1, prob);
         }
      }
      
      // ===== 2. Update b (MH where Z=1, else exact 0) =====
      for (int i = 0; i < n; ++i) {
         for (int k = 0; k < K; ++k) {
            if (Z(i,k) == 0) { b(i,k) = 0.0; continue; }
            double a = 1.0 / psi(k);
            for (int j = 0; j < P; ++j)
               a += Sigma_inv(j) * Lambda(j,k) * Lambda(j,k);
            a *= 0.5;
            double d = 0.0;
            for (int j = 0; j < P; ++j) {
               double r = 0.0;
               for (int l = 0; l < K; ++l)
                  if (l != k) r += Lambda(j,l) * b(i,l);
                  r -= X(i,j);
                  d += Lambda(j,k) * Sigma_inv(j) * r;
            }
            d *= 0.5;
            b(i,k) = mh_b(b(i,k), a, d, 2, 1.0);
         }
      }
      
      // ===== 3. Update theta (MH, Beta proposal), then psi = 1/(3 theta) =====
      for (int k = 0; k < K; ++k) {
         double sumZ = arma::accu(Z.col(k));
         double S    = arma::accu(arma::square(b.col(k)));   // scores from step 2
         double cand = R::rbeta(a_theta + sumZ, b_theta + (double)n - sumZ);
         double logr = -1.5 * S * (cand - theta(k));
         if (sumZ > 0) logr += 1.5 * sumZ * (std::log(cand) - std::log(theta(k)));
         if (std::log(R::runif(0.0, 1.0)) <= logr) {
            theta(k) = cand;
            if (it > burn) theta_accept(k) += 1.0;
         }
      }
      psi = 1.0 / (3.0 * theta);
      
      // ===== 4. Update Lambda (row by row) =====
      arma::mat bt_b = b.t() * b;
      for (int j = 0; j < P; ++j) {
         arma::mat Dinv = arma::diagmat(phi.row(j).t() % tau);
         arma::mat prec = Dinv + Sigma_inv(j) * bt_b;
         prec = 0.5 * (prec + prec.t());
         prec.diag() += 1e-8;
         arma::mat covL = arma::inv_sympd(prec);
         arma::vec mean = Sigma_inv(j) * covL * (b.t() * X.col(j));
         arma::mat chL  = arma::chol(covL, "lower");
         Lambda.row(j)  = (mean + chL * arma::randn<arma::vec>(K)).t();
      }
      
      // ===== 5. Update phi, delta, tau =====
      phi   = phi_mg_posterior(Lambda, tau, df);
      delta = delta_mg_posterior(Lambda, phi, delta, K, P, a1, b1, a2, b2);
      tau   = arma::cumprod(delta);
      
      // ===== 6. Update Sigma_inv =====
      arma::mat resid = X - b * Lambda.t();
      for (int j = 0; j < P; ++j) {
         double rate = b_sigma + 0.5 * arma::accu(arma::square(resid.col(j)));
         Sigma_inv(j) = R::rgamma(a_sigma + 0.5 * n, 1.0 / rate);
      }
      
      // ===== save =====
      if (it > burn && ((it - burn) % thin) == 0) {
         Lambda_samps.slice(idx).cols(0, K-1) = Lambda;
         b_samps.slice(idx).cols(0, K-1)      = b;
         Sigma_samps.col(idx)                 = 1.0 / Sigma_inv;
         K_samps(idx)                         = K;
         ++idx;
      }
      
      if (verbose) {
         int step = (nrun >= 10) ? nrun / 10 : 1;
         if (it % step == 0) Rcpp::Rcout << "iter " << it << " / " << nrun << "\n";
      }
   }
   
   // --- posterior summaries: MEDIAN over draws (reference) ---
   arma::mat Lambda_hat(P, K_max, arma::fill::zeros);
   arma::mat b_hat(n, K_max, arma::fill::zeros);
   for (int j = 0; j < P; ++j)
      for (int k = 0; k < K; ++k)
         Lambda_hat(j,k) = arma::median(arma::vec(Lambda_samps.tube(j,k)));
   for (int i = 0; i < n; ++i)
      for (int k = 0; k < K; ++k)
         b_hat(i,k) = arma::median(arma::vec(b_samps.tube(i,k)));
   
   return Rcpp::List::create(
      Rcpp::Named("Lambda_samps") = Lambda_samps,
      Rcpp::Named("b_samps")      = b_samps,
      Rcpp::Named("Sigma_samps")  = Sigma_samps,
      Rcpp::Named("K_samps")      = K_samps,
      Rcpp::Named("Lambda_hat")   = Lambda_hat,
      Rcpp::Named("b_hat")        = b_hat,
      Rcpp::Named("theta_accept") = theta_accept / (double)(nrun - burn)
   );
}
