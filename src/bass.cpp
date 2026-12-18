// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>
#include "factorverse_rng.h"
using namespace arma;

// ---- 3-level Structured Shrinkage Prior (Zhao et al. 2016) ----

// Sample theta with sparse/dense mixture
inline arma::mat sample_theta(const arma::mat& lambda,
                              const arma::mat& delta,
                              const arma::vec& phi,
                              const arma::uvec& z,
                              double a) {
   if (lambda.n_cols == 0) return arma::zeros<arma::mat>(lambda.n_rows, 0);
   int P = lambda.n_rows, K = lambda.n_cols;
   arma::mat out(P, K);
   for(int k=0; k<K; ++k) {
      if (z(k) == 1) {  // Sparse factor: element-wise TPB
         for(int p=0; p<P; ++p)
            out(p,k) = R::rgamma(a + 0.5, 1.0/(delta(p,k) + 0.5 * std::pow(lambda(p,k),2)));
      } else {  // Dense factor: all elements = phi_h
         out.col(k).fill(phi(k));
      }
   }
   return out;
}

// Sample z_h indicators
inline arma::uvec sample_z(const arma::mat& lambda,
                           const arma::mat& delta,
                           const arma::vec& phi,
                           double pi,
                           double a) {
   int K = lambda.n_cols, P = lambda.n_rows;
   arma::uvec out(K);
   // log Gamma(a+1/2) - log Gamma(a): constant in the sparse marginal
   const double lg_const = R::lgammafn(a + 0.5) - R::lgammafn(a);

   for(int k=0; k<K; ++k) {
      // Log scores for z_h=1 (sparse) vs z_h=0 (dense); the (2*pi)^(-1/2)
      // factor is common to both and omitted
      double log_sparse = std::log(pi);
      double log_dense = std::log(1.0 - pi);

      for(int p=0; p<P; ++p) {
         double lam2 = std::pow(lambda(p,k), 2);
         // Sparse: N(0, 1/theta) with theta ~ Ga(a, delta_{jh}) integrated out
         log_sparse += lg_const + a * std::log(delta(p,k))
            - (a + 0.5) * std::log(delta(p,k) + 0.5*lam2);
         // Dense: N(0, 1/phi_h), phi_h a precision
         log_dense += 0.5 * std::log(phi(k)) - 0.5 * lam2 * phi(k);
      }

      // P(z_h=1) = logistic(log_sparse - log_dense), evaluated without overflow
      double diff = log_sparse - log_dense;
      double prob_sparse;
      if (diff >= 0) {
         prob_sparse = 1.0 / (1.0 + std::exp(-diff));
      } else {
         double ed = std::exp(diff);
         prob_sparse = ed / (1.0 + ed);
      }
      out(k) = (R::runif(0, 1) < prob_sparse) ? 1 : 0;
   }
   return out;
}

// Sample pi (mixture proportion)
inline double sample_pi(const arma::uvec& z) {
   int K = z.n_elem;
   int n_sparse = arma::accu(z);  // number of sparse factors
   // Beta(1,1) prior -> Beta(1 + n_sparse, 1 + K - n_sparse) posterior
   return R::rbeta(1.0 + n_sparse, 1.0 + K - n_sparse);
}

// Sparse factors: delta_{jh} ~ Ga(a + b, phi_h + theta_{jh}).
// Dense factors are left unchanged here; they are redrawn from the prior
// after the omega update in the main loop.
inline arma::mat sample_delta(const arma::mat& delta,
                              const arma::mat& theta,
                              const arma::vec& phi,
                              const arma::uvec& z,
                              double a,
                              double b) {
   if (theta.n_cols == 0) return arma::zeros<arma::mat>(theta.n_rows, 0);
   int P = theta.n_rows, K = theta.n_cols;
   arma::mat out = delta;
   for(int k=0;k<K;++k) {
      if (z(k) != 1) continue;
      for(int p=0;p<P;++p)
         out(p,k) = R::rgamma(a + b, 1.0/(phi(k) + theta(p,k)));
   }
   return out;
}

// Sparse factors: phi_h ~ Ga(c + P*b, tau_h + sum_j delta_{jh}).
// Dense factors:  phi_h ~ Ga(c + P/2, tau_h + sum_j lambda_{jh}^2 / 2),
// with delta integrated out.
inline arma::vec sample_omega(const arma::mat& delta,
                              const arma::mat& lambda,
                              const arma::vec& tau,
                              const arma::uvec& z,
                              double b,
                              double c) {
   if (delta.n_cols == 0) return arma::zeros<arma::vec>(0);
   int K = delta.n_cols, P = delta.n_rows;
   arma::vec out(K);
   for(int k=0;k<K;++k) {
      if (z(k) == 1)
         out(k) = R::rgamma(c + P * b, 1.0/(tau(k) + accu(delta.col(k))));
      else
         out(k) = R::rgamma(c + 0.5 * P, 1.0/(tau(k) + 0.5 * accu(square(lambda.col(k)))));
   }
   return out;
}

inline arma::vec sample_rho(const arma::vec& phi, double c, double d, double eta_h) {
   if (phi.n_elem == 0) return arma::zeros<arma::vec>(0);
   int K = phi.n_elem;
   arma::vec out(K);
   for(int k=0;k<K;++k)
      out(k) = R::rgamma(c + d, 1.0/(eta_h + phi(k)));
   return out;
}

inline double sample_eta(const arma::vec& tau, double d, double e, double gamma) {
   int K = tau.n_elem;
   return R::rgamma(e + K * d, 1.0/(gamma + accu(tau)));
}

inline double sample_gamma(double eta_h, double e, double f, double nu) {
   return R::rgamma(e + f, 1.0/(nu + eta_h));
}

// ---- Linear Factor Model Updates (unchanged) ----
inline arma::mat b_lin(const arma::mat& lambda,
                         const arma::vec& ps,
                         int K,
                         const arma::mat& X) {
   if (K == 0) return arma::zeros<arma::mat>(X.n_rows, 0);
   int n = X.n_rows;
   arma::mat Lps = lambda.each_col() % ps;
   arma::mat V   = eye<arma::mat>(K,K) + Lps.t()*lambda;
   V = 0.5*(V + V.t()); V.diag() += 1e-8;
   arma::mat S = inv(trimatu(chol(V)));
   arma::mat Vb = S * S.t();
   return X*Lps*Vb + randn<arma::mat>(n,K)*S.t();
}

inline arma::mat lam_lin(const arma::mat& b,
                         const arma::mat& theta,
                         const arma::vec& ps,
                         int K,
                         const arma::mat& X) {
   if (K == 0) return arma::zeros<arma::mat>(X.n_cols, 0);
   int P = X.n_cols;
   arma::mat out(P,K);
   if (K==1) {
      double e2    = dot(b.col(0), b.col(0));
      arma::vec Mj = theta.col(0) + ps * e2;
      Mj.for_each([](double &x){ if (x<1e-8||std::isnan(x)) x=1e-8; });
      arma::vec sd = 1.0/sqrt(Mj);
      arma::vec mu = (X.t()*b.col(0)) % ps % (sd%sd);
      out.col(0)   = mu + sd % randn<arma::vec>(P);
   } else {
      arma::mat b2 = b.t()*b;
      for(int p=0;p<P;++p) {
         arma::mat Mj = diagmat(theta.row(p).t()) + ps(p)*b2;
         Mj = 0.5*(Mj + Mj.t()); Mj.diag() += 1e-8;
         arma::mat L    = trimatu(chol(Mj));
         arma::mat Linv = inv(L);
         arma::vec m    = ps(p)*b.t()*X.col(p);
         out.row(p)     = (Linv*randn<arma::vec>(K)
                              + Linv*Linv.t()*m).t();
      }
   }
   return out;
}

inline arma::vec sig_lin(const arma::mat& lambda,
                         const arma::mat& b,
                         int K,
                         const arma::mat& X,
                         double as,
                         double bs) {
   arma::mat R  = X - b*lambda.t();
   arma::rowvec bp = bs + 0.5*sum(square(R));
   arma::vec out(X.n_cols);
   for(int p=0;p<out.n_elem;++p)
      out(p) = R::rgamma(as + 0.5*X.n_rows, 1.0/bp(p));
   return out;
}

// ---- Driver: linearBASS_cpp (3-level prior with sparse/dense mixture) ----
// [[Rcpp::export]]
Rcpp::List linearBASS_cpp(const arma::mat& X,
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
   int n     = X.n_rows, P = X.n_cols;
   int Npost = (nrun - burn)/thin;

   // K settings: K_max for storage, K for current number of factors
   int K_max = P;
   int K = (k0 > 0) ? k0 : std::min(K_max, (int)std::floor(std::log(P) * 3.0));
   // Draw storage: K_max columns only when K can grow (adapt); otherwise
   // exactly K, which avoids allocating P x P x Npost cubes at fixed K
   const int K_store = adapt ? K_max : K;
   if (adapt && k0 > 0) K = k0;

   // Annealing parameters for adaptation probability
   const double b0 = 1.0;
   const double b1 = 0.0005;

   // -- hyperparameters for TPB prior (horseshoe at all levels) --
   double a=0.5, b_hyp=0.5, c=0.5, d=0.5, e=0.5, f=0.5;
   double nu = 1.0;

   // -- noise prior
   double as=1.0, bs=0.3;

   // --- Init
   arma::vec ps   = fv_rgamma_vec(P, as, 1.0/bs);
   arma::mat lambda = arma::randn<arma::mat>(P,K);
   arma::mat b    = randn<arma::mat>(n,K);

   // 3-level prior init
   arma::mat theta = arma::ones<arma::mat>(P,K);
   arma::mat delta = arma::ones<arma::mat>(P,K);
   arma::vec omega   = arma::ones<arma::vec>(K);
   arma::vec rho   = arma::ones<arma::vec>(K);
   double    eta_h   = 1.0;
   double    gamma   = 1.0;

   // Sparse/dense mixture init
   arma::uvec z(K); z.fill(1);  // Start with all sparse
   double pi = 0.5;  // Uniform prior mean

   // storage
   arma::cube Lambda_samps(P, K_store, Npost, arma::fill::zeros);
   arma::cube b_samps(n, K_store, Npost, arma::fill::zeros);
   arma::mat Sigma_samps(P, Npost);
   arma::vec K_samps(Npost);
   arma::mat Z_samps(K_store, Npost, arma::fill::zeros);
   arma::vec Pi_samps(Npost);
   int idx = 0;

   // progress bar
   Rcpp::Function txtpb("txtProgressBar"), setpb("setTxtProgressBar");
   SEXP pb = verbose ? txtpb(Rcpp::_["style"]=3) : R_NilValue;

   for(int i=1;i<=nrun;++i){
      // 1. likelihood updates
      b    = b_lin(lambda, ps, K, X);
      lambda = lam_lin(b, theta, ps, K, X);
      ps     = sig_lin(lambda, b, K, X, as, bs);

      // 2. Three-level TPB prior updates with sparse/dense mixture
      z     = sample_z(lambda, delta, omega, pi, a);
      pi    = sample_pi(z);
      theta = sample_theta(lambda, delta, omega, z, a);
      delta = sample_delta(delta, theta, omega, z, a, b_hyp);
      omega   = sample_omega(delta, lambda, rho, z, b_hyp, c);
      // Dense factors: redraw delta from its prior given the new omega, and
      // set theta = omega so the next loadings update uses the current value
      for(int k=0; k<K; ++k) {
         if (z(k) == 1) continue;
         for(int p=0; p<P; ++p)
            delta(p,k) = R::rgamma(b_hyp, 1.0/omega(k));
         theta.col(k).fill(omega(k));
      }
      rho   = sample_rho(omega, c, d, eta_h);
      eta_h = sample_eta(rho, d, e, gamma);
      gamma = sample_gamma(eta_h, e, f, nu);

      // 3. Adaptive block
      if (adapt) {
         double prob = 1.0 / exp(b0 + b1 * i);
         if (R::runif(0, 1) < prob) {
            arma::vec lind = arma::conv_to<arma::vec>::from(arma::sum(arma::abs(lambda) < eps, 0).t()) / P;
            arma::uvec redundant_cols = arma::find(lind >= prop);
            int num = redundant_cols.n_elem;

            if ((i > 20) && (num == 0) && arma::all(lind < 0.995) && (K < K_max)) { // Grow
               K++;
               lambda.insert_cols(K-1, arma::randn<arma::vec>(P));
               b.insert_cols(K-1, arma::randn<arma::vec>(n));
               theta.insert_cols(K-1, arma::ones<arma::vec>(P));
               delta.insert_cols(K-1, arma::ones<arma::vec>(P));
               omega.insert_rows(K-1, 1); omega(K-1) = 1.0;
               rho.insert_rows(K-1, 1); rho(K-1) = 1.0;
               z.insert_rows(K-1, 1); z(K-1) = 1;  // New factor starts sparse
            } else if (num > 0) { // Prune
               int K_new = std::max(1, K - num);
               lambda.shed_cols(redundant_cols);
               b.shed_cols(redundant_cols);
               theta.shed_cols(redundant_cols);
               delta.shed_cols(redundant_cols);
               omega.shed_rows(redundant_cols);
               rho.shed_rows(redundant_cols);
               z.shed_rows(redundant_cols);
               K = K_new;
            }
         }
      }

      // 4. Store
      if(i>burn && ((i-burn)%thin)==0){
         Lambda_samps.slice(idx).cols(0, K-1) = lambda;
         b_samps.slice(idx).cols(0, K-1)    = b;
         Sigma_samps.col(idx)                 = 1.0/ps;
         K_samps(idx)                         = K;
         Z_samps.submat(0, idx, K-1, idx)     = arma::conv_to<arma::vec>::from(z);
         Pi_samps(idx)                        = pi;
         ++idx;
      }
      if(verbose && pb!=R_NilValue && i%(nrun/100)==0)
         setpb(pb, double(i)/double(nrun));
   }

   if(verbose) Rcpp::Function("close")(pb);

   arma::mat Lambda_hat = arma::mean(Lambda_samps, 2);
   return Rcpp::List::create(
      Rcpp::Named("Lambda_samps") = Lambda_samps,
      Rcpp::Named("b_samps")    = b_samps,
      Rcpp::Named("Sigma_samps")  = Sigma_samps,
      Rcpp::Named("K_samps")      = K_samps,
      Rcpp::Named("Z_samps")      = Z_samps,
      Rcpp::Named("Pi_samps")     = Pi_samps,
      Rcpp::Named("Lambda_hat")   = Lambda_hat
   );
}


