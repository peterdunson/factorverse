// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>
#include "factorverse_rng.h"
using namespace arma;

// ---- MGPS prior initialization (for startup only) ----
// sample local shrinkage psipk ∼ Gamma(df/2, df/2)
inline arma::mat psi_mg(int P, int K, double df) {
   if (K == 0) return arma::zeros<arma::mat>(P, 0);
   arma::mat out(P,K);
   double shape = df/2.0, scale = 1.0/(df/2.0);
   for(int p=0;p<P;++p)
      for(int k=0;k<K;++k)
         out(p,k) = R::rgamma(shape, scale);
   return out;
}

// sample global multipliers δ₁ ∼ Gamma(ad1, bd1), δₕ ∼ Gamma(ad2, bd2)
inline arma::vec del_mg(int K,
                        double ad1, double bd1,
                        double ad2, double bd2) {
   if (K == 0) return arma::zeros<arma::vec>(0);
   arma::vec delta(K);
   delta(0) = R::rgamma(ad1, 1.0/bd1);
   for(int k=1; k<K; ++k)
      delta(k) = R::rgamma(ad2, 1.0/bd2);
   return delta;
}

// ---- MGPS posterior updates (CORRECTED) ----
// Update phi_jh from full conditional posterior
// phi_jh | rest ~ Gamma((nu+1)/2, (nu + tau_h * lambda_jh^2)/2)
inline arma::mat phi_mg_posterior(const arma::mat& lambda,
                                  const arma::vec& tauk,
                                  double df) {
   int P = lambda.n_rows;
   int K = lambda.n_cols;
   if (K == 0) return arma::zeros<arma::mat>(P, 0);
   
   arma::mat psipk(P, K);
   arma::mat lambda_sq = arma::square(lambda);
   arma::mat shape_mat = lambda_sq.each_row() % tauk.t();
   
   for(int p = 0; p < P; ++p) {
      for(int k = 0; k < K; ++k) {
         double shape = df/2.0 + 0.5;
         double rate = df/2.0 + shape_mat(p,k)/2.0;
         psipk(p,k) = R::rgamma(shape, 1.0/rate);
      }
   }
   return psipk;
}

// Update delta from full conditional posterior
// Key: recompute tauk after EACH delta update
inline arma::vec delta_mg_posterior(const arma::mat& lambda,
                                    const arma::mat& psipk,
                                    arma::vec tauk, // pass by value - we modify it
                                    arma::vec delta, // pass current delta
                                    int K,
                                    double ad1, double bd1,
                                    double ad2, double bd2) {
   if (K == 0) return arma::zeros<arma::vec>(0);
   int P = lambda.n_rows;
   arma::mat matr = psipk % arma::square(lambda);
   
   // Update delta_1
   double shape1 = ad1 + 0.5 * P * K;
   double rate1 = bd1 + 0.5 / delta(0) * arma::sum(tauk.t() % arma::sum(matr, 0));
   delta(0) = R::rgamma(shape1, 1.0/rate1);
   tauk = arma::cumprod(delta); // Recompute tauk immediately!
   
   // Update delta_k for k >= 2
   for(int k = 1; k < K; ++k) {
      double shapek = ad2 + 0.5 * P * (K - k);
      arma::vec tauk_sub = tauk.subvec(k, K-1);
      double ratek = bd2 + 0.5 / delta(k) * arma::sum(tauk_sub.t() % arma::sum(matr.cols(k, K-1), 0));
      delta(k) = R::rgamma(shapek, 1.0/ratek);
      tauk = arma::cumprod(delta); // Recompute tauk after each update!
   }
   
   return delta;
}

// build Plam = psipk % τh, with τh = cumprod(delta)
inline arma::mat plm_mg(const arma::mat& psipk,
                        const arma::vec& tauk) {
   if (psipk.n_cols == 0) return arma::zeros<arma::mat>(psipk.n_rows, 0);
   return psipk.each_row() % tauk.t();
}

// ---- Linear Factor Model Updates ----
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
                         const arma::mat& Plam,
                         const arma::vec& ps,
                         int K,
                         const arma::mat& X) {
   if (K == 0) return arma::zeros<arma::mat>(X.n_cols, 0);
   int P = X.n_cols;
   arma::mat out(P,K);
   if (K==1) {
      double e2    = dot(b.col(0), b.col(0));
      arma::vec Mj = Plam.col(0) + ps * e2;
      Mj.for_each([](double &x){ if (x<1e-8||std::isnan(x)) x=1e-8; });
      arma::vec sd = 1.0/sqrt(Mj);
      arma::vec mu = (X.t()*b.col(0)) % ps % (sd%sd);
      out.col(0)   = mu + sd % randn<arma::vec>(P);
   } else {
      arma::mat b2 = b.t()*b;
      for(int p=0;p<P;++p) {
         arma::mat Mj = diagmat(Plam.row(p).t())
         + ps(p)*b2;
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

// ---- Driver: linearMGPS_cpp (MGPS prior) ----
// [[Rcpp::export]]
Rcpp::List linearMGPS_cpp(const arma::mat& X,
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
   
   // hyperparameters for MGPS
   double as=1.0, bs=0.3;     // residual
   double df=3.0;             // t_{pk}
   double ad1=2.1, bd1=1.0;   // δ₁
   double ad2=3.1, bd2=1.0;   // δₖ>1
   
   // init (sample from priors to start)
   arma::vec ps     = fv_rgamma_vec(P, as, 1.0/bs);
   arma::mat lambda = arma::ones<arma::mat>(P,K);
   arma::mat b    = randn<arma::mat>(n,K);
   arma::mat psipk  = fv_rgamma_mat(P, K, df/2.0, 2.0/df);
   arma::vec delta  = del_mg(K, ad1, bd1, ad2, bd2);
   arma::vec tauk   = cumprod(delta);
   arma::mat Plam   = plm_mg(psipk, tauk);
   
   // storage
   arma::cube Lambda_samps(P, K_store, Npost, arma::fill::zeros);
   arma::cube b_samps(n, K_store, Npost, arma::fill::zeros);
   arma::mat Sigma_samps(P, Npost);
   arma::vec K_samps(Npost);
   int idx = 0;
   
   // progress bar
   Rcpp::Function txtpb("txtProgressBar"), setpb("setTxtProgressBar");
   SEXP pb = verbose ? txtpb(Rcpp::_["style"]=3) : R_NilValue;
   
   for(int i=1;i<=nrun;++i){
      // likelihood updates
      b    = b_lin(lambda,ps,K,X);
      lambda = lam_lin(b,Plam,ps,K,X);
      ps     = sig_lin(lambda,b,K,X,as,bs);
      
      // MGPS POSTERIOR updates
      psipk = phi_mg_posterior(lambda, tauk, df);
      delta = delta_mg_posterior(lambda, psipk, tauk, delta, K, ad1, bd1, ad2, bd2);
      tauk  = cumprod(delta);
      Plam  = plm_mg(psipk, tauk);
      
      // Adaptive block with decreasing probability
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
               psipk.insert_cols(K-1, fv_rgamma_vec(P, df/2.0, 2.0/df));
               delta.insert_rows(K-1, 1);
               delta(K-1) = R::rgamma(ad2, 1.0/bd2);
            } else if (num > 0) { // Prune
               int K_new = std::max(1, K - num);
               lambda.shed_cols(redundant_cols);
               b.shed_cols(redundant_cols);
               psipk.shed_cols(redundant_cols);
               delta.shed_rows(redundant_cols);
               K = K_new;
            }
            tauk = cumprod(delta);
            Plam = plm_mg(psipk, tauk);
         }
      }
      
      if(verbose && pb!=R_NilValue && i%(nrun/100)==0)
         setpb(pb, double(i)/double(nrun));
      
      if(i>burn && ((i-burn)%thin)==0){
         Lambda_samps.slice(idx).cols(0, K-1) = lambda;
         b_samps.slice(idx).cols(0, K-1)    = b;
         Sigma_samps.col(idx)                 = 1.0/ps;
         K_samps(idx)                         = K;
         ++idx;
      }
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

