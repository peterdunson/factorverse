// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>
#include "factorverse_rng.h"
using namespace arma;

// ---- SSL prior helpers ----
inline arma::umat sample_z(const arma::mat& Lambda,
                           double lambda0,
                           double lambda1,
                           double theta){
   if (Lambda.n_cols == 0) return arma::zeros<arma::umat>(Lambda.n_rows, 0);
   int P = Lambda.n_rows, K = Lambda.n_cols;
   arma::umat Z(P,K);
   for(int i=0;i<P;++i){
      for(int p=0;p<K;++p){
         double lp0 = std::log(1-theta)
         - lambda0 * std::abs(Lambda(i,p));
         double lp1 = std::log(theta)
            - lambda1 * std::abs(Lambda(i,p));
         double m   = std::max(lp0, lp1);
         double w0  = std::exp(lp0 - m),
            w1  = std::exp(lp1 - m);
         Z(i,p)     = (R::runif(0,1) < w1/(w0+w1));
      }
   }
   return Z;
}

inline arma::mat sample_w(const arma::mat& Lambda,
                          const arma::umat& Z,
                          double lambda0,
                          double lambda1){
   if (Lambda.n_cols == 0) return arma::zeros<arma::mat>(Lambda.n_rows, 0);
   int P = Lambda.n_rows, K = Lambda.n_cols;
   arma::mat W(P,K);
   for(int i=0;i<P;++i){
      for(int p=0;p<K;++p){
         double a  = Z(i,p)? lambda1 : lambda0;
         double ab = std::abs(Lambda(i,p));
         if (ab < 1e-8) ab = 1e-8;
         double mu = a / ab;          // IG mean
         double lam = a * a;          // IG shape
         // draw nu ~ InverseGaussian(mu, lam)
         double v = R::rnorm(0,1); v *= v;
         double x = mu + (mu*mu*v)/(2*lam)
            - (mu/(2*lam))*std::sqrt(4*mu*lam*v + mu*mu*v*v);
         double u = R::runif(0,1);
         double nu = (u <= mu/(mu+x)) ? x : (mu*mu)/x;
         W(i,p) = nu; // nu = 1/w = prior precision (lam_lin expects precision)
      }
   }
   return W;
}

// ---- Linear Factor Model Updates (unchanged) ----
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
                         const arma::mat& W,
                         const arma::vec& ps,
                         int K,
                         const arma::mat& X) {
   if (K == 0) return arma::zeros<arma::mat>(X.n_cols, 0);
   int P = X.n_cols;
   arma::mat out(P,K);
   if (K == 1) {
      // 1×1 matrix path: W.col(0) + ps * sum(b^2)
      double e2 = dot(b.col(0), b.col(0));
      arma::vec Mj = W.col(0) + ps * e2;
      Mj.for_each([](double &x){
         if (x < 1e-8 || std::isnan(x)) x = 1e-8;
      });
      arma::vec sd = 1.0 / sqrt(Mj);
      arma::vec mu = (X.t()*b.col(0)) % ps % (sd%sd);
      arma::vec z  = randn<arma::vec>(P);
      out.col(0)   = mu + sd % z;
   } else {
      arma::mat b2 = b.t()*b;
      for(int p=0; p<P; ++p){
         arma::mat Mj = diagmat(W.row(p).t()) + ps(p)*b2;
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

// ---- Driver: linearSSL_cpp ----
// [[Rcpp::export]]
Rcpp::List linearSSL_cpp(const arma::mat& X,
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
   
   // --- Hyperparameters (SSL) ---
   const double lambda0_init = 1.0;    // ladder start (near lambda1)
   const double lambda0_max  = 20.0;   // ladder top (old fixed value)
   double lambda0 = lambda0_init;      // mutable, ramped over burn-in
   const double lambda1 = 0.2;
   double theta = 0.5;            // init at 0.5
   const double a_theta = 1.0;    // Beta(1, P): P-scaled sparsity prior (Rockova & George 2018)
   const double b_theta = double(P);
   const double as=1.0, bs=0.3;
   
   // --- Init ---
   arma::mat lambda = arma::zeros<arma::mat>(P,K),
      b    = randn<arma::mat>(n,K);
   arma::vec ps     = fv_rgamma_vec(P, as, 1.0/bs);
   arma::umat Z     = arma::zeros<arma::umat>(P,K);
   arma::mat  W     = arma::ones<arma::mat>(P,K) * (1.0/lambda1);
   
   // --- Storage ---
   arma::cube Lambda_samps(P, K_store, Npost, arma::fill::zeros);
   arma::cube b_samps(n, K_store, Npost, arma::fill::zeros);
   arma::mat  Sigma_samps(P,Npost);
   arma::vec K_samps(Npost);
   arma::vec Theta_samps(Npost);
   int idx = 0;
   
   // --- Progress bar ---
   Rcpp::Function txtpb("txtProgressBar"), setpb("setTxtProgressBar");
   SEXP pb = verbose ? txtpb(Rcpp::_["style"]=3) : R_NilValue;
   
   for(int i=1; i<=nrun; ++i){
      // ladder: ramp lambda0 over burn-in, then hold fixed for sampling
      if (i <= burn) {
         double frac = double(i) / double(burn);
         lambda0 = lambda0_init + frac * (lambda0_max - lambda0_init);
      } else {
         lambda0 = lambda0_max;
      }
      
      // 1. likelihood updates
      b    = b_lin(lambda, ps, K, X);
      lambda = lam_lin(b, W, ps, K, X);
      ps     = sig_lin(lambda, b, K, X, as, bs);
      

      // 2. SSL prior updates
      Z = sample_z(lambda, lambda0, lambda1, theta);
      // adaptive theta: Beta(a + #slab, b + #spike) full conditional
      {
         double n_slab = (double)arma::accu(Z);
         double n_tot  = (double)(Z.n_rows * Z.n_cols);
         theta = R::rbeta(a_theta + n_slab, b_theta + (n_tot - n_slab));
      }
      W = sample_w(lambda, Z, lambda0, lambda1);
      
      // 3. Adaptive Block 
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
               Z.insert_cols(K-1, arma::zeros<arma::uvec>(P));
               W.insert_cols(K-1, arma::ones<arma::vec>(P) * (1.0/lambda1));
            } else if (num > 0) { // Prune
               int K_new = std::max(1, K - num);
               lambda.shed_cols(redundant_cols);
               b.shed_cols(redundant_cols);
               Z.shed_cols(redundant_cols);
               W.shed_cols(redundant_cols);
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
         Theta_samps(idx) = theta;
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
      Rcpp::Named("Theta_samps") = Theta_samps,
      Rcpp::Named("Lambda_hat")   = Lambda_hat
   );
}

