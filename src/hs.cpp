// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>
#include "factorverse_rng.h"
using namespace arma;

// ---- Horseshoe prior updates ----
// Sample tau_global^2 (Polson/Scott trick)
inline double update_tau2_global(const arma::mat& lambda,
                                 const arma::mat& tau2_local,
                                 double xi_global) {
   if (lambda.n_cols == 0) return 1.0;
   double sum_term = accu(square(lambda) / tau2_local);
   int P = lambda.n_rows, K = lambda.n_cols;
   double shape = 0.5 * (P*K + 1.0);
   double rate  = 0.5 * sum_term + 1.0 / xi_global;
   return 1.0 / R::rgamma(shape, 1.0 / rate);
}

// Sample xi_global (Polson/Scott)
inline double update_xi_global(double tau2_global) {
   return 1.0 / R::rgamma(1.0, 1.0 + 1.0 / tau2_global);
}

// Sample tau2_local (P x K matrix, Polson/Scott trick)
inline arma::mat update_tau2_local(const arma::mat& lambda,
                                   double tau2_global,
                                   const arma::mat& xi_local) {
   if (lambda.n_cols == 0) return arma::zeros<arma::mat>(lambda.n_rows, 0);
   int P = lambda.n_rows, K = lambda.n_cols;
   arma::mat out(P, K);
   for(int i=0; i<P; ++i) {
      for(int p=0; p<K; ++p) {
         double shape = 1.0;
         double rate  = std::pow(lambda(i,p),2)/(2.0*tau2_global) + 1.0/xi_local(i,p);
         out(i,p) = 1.0 / R::rgamma(shape, 1.0 / rate);
      }
   }
   return out;
}

// Sample xi_local (P x K matrix, Polson/Scott trick)
inline arma::mat update_xi_local(const arma::mat& tau2_local) {
   if (tau2_local.n_cols == 0) return arma::zeros<arma::mat>(tau2_local.n_rows, 0);
   int P = tau2_local.n_rows, K = tau2_local.n_cols;
   arma::mat out(P, K);
   for(int i=0; i<P; ++i)
      for(int p=0; p<K; ++p)
         out(i,p) = 1.0 / R::rgamma(1.0, 1.0 + 1.0 / tau2_local(i,p));
   return out;
}

// ---- Linear Factor Model Updates ----
inline arma::mat b_lin(const arma::mat& lambda,
                         const arma::vec& ps,
                         int K,
                         const arma::mat& X) {
   if (K == 0) return arma::zeros<arma::mat>(X.n_rows, 0);
   int n = X.n_rows;
   arma::mat Lps = lambda.each_col() % ps;
   arma::mat V = eye<arma::mat>(K,K) + Lps.t()*lambda;
   V = 0.5*(V + V.t()); V.diag() += 1e-8;
   arma::mat S = inv(trimatu(chol(V)));
   arma::mat Vb = S * S.t();
   return X*Lps*Vb + randn<arma::mat>(n,K)*S.t();
}

inline arma::mat lam_lin(const arma::mat& b,
                         const arma::mat& Plam,
                         const arma::vec& ps,
                         int K,
                         const arma::mat& X) {
   if (K == 0) return arma::zeros<arma::mat>(X.n_cols, 0);
   int P = X.n_cols;
   arma::mat out(P,K);
   if (K == 1) {
      double e2 = dot(b.col(0), b.col(0));
      arma::vec Mj = Plam.col(0) + ps * e2;
      Mj.for_each([](double &x){ if (x < 1e-8 || std::isnan(x)) x = 1e-8; });
      arma::vec sd = 1.0 / sqrt(Mj);
      arma::vec mu = (X.t()*b.col(0)) % ps % (sd%sd);
      arma::vec z  = randn<arma::vec>(P);
      out.col(0)   = mu + sd % z;
   } else {
      arma::mat b2 = b.t()*b;
      for(int p=0; p<P; ++p){
         arma::mat Mj = diagmat(Plam.row(p).t()) + ps(p)*b2;
         Mj = 0.5*(Mj + Mj.t());
         Mj.diag() += 1e-8;
         arma::mat L = trimatu(chol(Mj));
         arma::mat Linv = inv(L);
         arma::vec m = ps(p) * b.t()*X.col(p);
         out.row(p) = (Linv*randn<arma::vec>(K) + Linv*Linv.t()*m).t();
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
   arma::mat R = X - b * lambda.t();
   arma::rowvec bp = bs + 0.5*sum(square(R));
   arma::vec out(X.n_cols);
   for(int p=0; p<out.n_elem; ++p)
      out(p) = R::rgamma(as + 0.5*X.n_rows, 1.0/bp(p));
   return out;
}

// ---- Driver: linearHS_cpp ----
// [[Rcpp::export]]
Rcpp::List linearHS_cpp(const arma::mat& X,
                        int nrun,
                        int burn,
                        int thin=1,
                        double prop=1.0,
                        double eps=1e-3,
                        int k0=0,
                        bool verbose=true,
                        bool dump=false,
                        std::string filename="samps.Rds",
                        int buffer=10000,
                        bool adapt=false) {
   if(nrun <= burn) Rcpp::stop("nrun must exceed burn");
   int n = X.n_rows, P = X.n_cols;
   int Npost = (nrun - burn)/thin;
   
   // K settings
   int K_max = P;
   int K = (k0 > 0) ? k0 : std::min(K_max, (int)std::floor(std::log(P) * 3.0));
   // Draw storage: K_max columns only when K can grow (adapt); otherwise
   // exactly K, which avoids allocating P x P x Npost cubes at fixed K
   const int K_store = adapt ? K_max : K;
   if (adapt && k0 > 0) K = k0;
   
   // Annealing parameters for adaptation probability
   const double b0 = 1.0;
   const double b1 = 0.0005;
   
   // --- Hyperparameters ---
   const double as = 1.0, bs = 0.3; // residual prior
   
   // --- Init ---
   arma::mat lambda = arma::zeros<arma::mat>(P,K);
   arma::vec ps = fv_rgamma_vec(P, as, 1.0/bs);
   arma::mat b = randn<arma::mat>(n,K);
   arma::mat tau2_local = arma::ones<arma::mat>(P,K);
   arma::mat xi_local   = arma::ones<arma::mat>(P,K);
   double tau2_global   = 1.0;
   double xi_global     = 1.0;
   
   // --- Storage ---
   arma::cube Lambda_samps(P, K_store, Npost, arma::fill::zeros);
   arma::cube b_samps(n, K_store, Npost, arma::fill::zeros);
   arma::mat  Sigma_samps(P,Npost);
   arma::vec K_samps(Npost);
   int idx = 0;
   
   // --- Progress bar ---
   Rcpp::Function txtpb("txtProgressBar"), setpb("setTxtProgressBar");
   SEXP pb = verbose ? txtpb(Rcpp::_["style"]=3) : R_NilValue;
   
   for(int i=1; i<=nrun; ++i){
      // 1. likelihood updates
      b    = b_lin(lambda, ps, K, X);
      arma::mat Plam = 1.0 / (tau2_global * tau2_local);
      lambda = lam_lin(b, Plam, ps, K, X);
      ps     = sig_lin(lambda, b, K, X, as, bs);
      
      // 2. Horseshoe prior updates
      tau2_local = update_tau2_local(lambda, tau2_global, xi_local);
      xi_local   = update_xi_local(tau2_local);
      tau2_global = update_tau2_global(lambda, tau2_local, xi_global);
      xi_global   = update_xi_global(tau2_global);
      
      // 3. Adaptive block - EXACTLY matches infinitefactor
      if (adapt) {
         double prob = 1.0 / exp(b0 + b1 * i);
         if (R::runif(0, 1) < prob) {
            arma::vec lind = arma::conv_to<arma::vec>::from(arma::sum(arma::abs(lambda) < eps, 0).t()) / P;
            arma::uvec redundant_cols = arma::find(lind >= prop);
            int num = redundant_cols.n_elem;
            
            if ((i > 20) && (num == 0) && arma::all(lind < 0.995) && (K < K_max)) { // Grow
               K++;
               lambda.insert_cols(K-1, arma::zeros<arma::vec>(P));
               b.insert_cols(K-1, arma::randn<arma::vec>(n));
               tau2_local.insert_cols(K-1, arma::ones<arma::vec>(P));
               xi_local.insert_cols(K-1, arma::ones<arma::vec>(P));
            } else if (num > 0) { // Prune
               int K_new = std::max(1, K - num);
               lambda.shed_cols(redundant_cols);
               b.shed_cols(redundant_cols);
               tau2_local.shed_cols(redundant_cols);
               xi_local.shed_cols(redundant_cols);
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
         ++idx;
      }
      
      // 5. Progress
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
      Rcpp::Named("Lambda_hat")   = Lambda_hat
   );
}
