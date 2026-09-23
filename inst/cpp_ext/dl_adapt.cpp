// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>
using namespace arma;

// ---- Generalized inverse Gaussian sampler ----
// GIG(lam, chi, psi): density proportional to x^(lam-1) exp(-(psi*x + chi/x)/2).
// Ratio-of-uniforms without mode shift on the standardized density
// y^(lam-1) exp(-omega*(y + 1/y)/2), rescaled by alpha = sqrt(chi/psi).
// For |lam| < 1 and small omega, where acceptance in that method collapses,
// uses the rejection sampler of Hormann & Leydold (2014, Stat. Comput. 24).

// Standardized GIG, lam >= 0: ratio-of-uniforms without mode shift
static double gig_std_rou(double lam, double omega) {
   double t    = std::sqrt((lam-1)*(lam-1) + omega*omega);
   // mode of the standardized density: (lam-1+t)/omega = omega/(t - (lam-1))
   double mode = (lam >= 1) ? (t + (lam-1))/omega : omega/(t - (lam-1));
   double cons = 0.5*(lam-1)*std::log(mode) - 0.25*omega*(mode + 1.0/mode);
   double maxp = ((lam+1) + std::sqrt((lam+1)*(lam+1) + omega*omega)) / omega;
   double eq   = 0.5*(lam+1)*std::log(maxp) - 0.25*omega*(maxp + 1.0/maxp) - cons;
   double ext  = std::exp(eq), U, L, prop;
   do {
      U = ext * R::runif(0,1);
      L = R::runif(0,1);
      prop = U/L;
   } while (std::log(L) > 0.5*(lam-1)*std::log(prop)
               - 0.25*omega*(prop + 1.0/prop) - cons);
   return prop;
}

// Standardized GIG, 0 <= lam < 1 and small omega: Hormann & Leydold (2014)
static double gig_std_hl(double lam, double omega) {
   double t  = std::sqrt((lam-1)*(lam-1) + omega*omega);
   double xm = omega/(t - (lam-1));          // mode
   double x0 = omega/(1.0 - lam);
   double xs = 2.0/omega;
   double k0 = std::exp((lam-1)*std::log(xm) - 0.5*omega*(xm + 1.0/xm));
   double A0 = k0 * x0, k1, A1, k2, A2;
   if (x0 >= xs) {
      k1 = 0.0; A1 = 0.0;
      k2 = std::pow(x0, lam-1);
      A2 = k2 * 2.0 * std::exp(-omega*x0/2.0) / omega;
   } else {
      k1 = std::exp(-omega);
      A1 = (lam == 0.0) ? k1 * (std::log(2.0) - 2.0*std::log(omega))
                        : k1 / lam * (std::pow(xs, lam) - std::pow(x0, lam));
      k2 = std::pow(xs, lam-1);
      A2 = k2 * 2.0 * std::exp(-1.0) / omega;
   }
   double Atot = A0 + A1 + A2;
   while (true) {
      double V = Atot * R::runif(0,1), X, hx;
      if (V <= A0) {
         X  = x0 * V / A0;
         hx = k0;
      } else if ((V -= A0) <= A1) {
         if (lam == 0.0) {
            X  = omega * std::exp(std::exp(omega) * V);
            hx = k1 / X;
         } else {
            X  = std::pow(std::pow(x0, lam) + lam / k1 * V, 1.0/lam);
            hx = k1 * std::pow(X, lam-1);
         }
      } else {
         V -= A1;
         double a = std::max(x0, xs);
         X  = -2.0/omega * std::log(std::exp(-omega/2.0 * a) - omega/(2.0*k2) * V);
         hx = k2 * std::exp(-omega/2.0 * X);
      }
      double U = R::runif(0,1) * hx;
      if (std::log(U) <= (lam-1)*std::log(X) - omega/2.0*(X + 1.0/X))
         return X;
   }
}

static double rgig(double lam, double chi, double psi) {
   const double tiny = std::numeric_limits<double>::min();
   if (chi < tiny) chi = tiny;   // chi = 0 gives an improper GIG for lam <= 0
   if (psi < tiny) psi = tiny;
   double omega = std::sqrt(chi) * std::sqrt(psi);
   double alpha = std::sqrt(chi) / std::sqrt(psi);
   double l = std::abs(lam);
   double y = (l < 1.0 && omega < std::min(0.5, (2.0/3.0)*std::sqrt(1.0 - l)))
              ? gig_std_hl(l, omega) : gig_std_rou(l, omega);
   return std::max((lam < 0) ? alpha / y : alpha * y, tiny);
}

// ---- Inverse Gaussian sampler ----
// Michael, Schucany, Haas (1976)
static double rinvgauss(double mu, double lambda) {
   double v = R::rnorm(0.0, 1.0);
   double y = v * v;
   double x = mu + (mu * mu * y) / (2.0 * lambda)
      - (mu / (2.0 * lambda)) * std::sqrt(4.0 * mu * lambda * y + mu * mu * y * y);
   double z = R::runif(0.0, 1.0);
   return (z <= mu / (mu + x)) ? x : (mu * mu / x);
}

// ---- DL prior updates ----
inline arma::mat psi_dl(const arma::mat& lambda,
                        const arma::mat& phi,
                        double tau) {
   if (lambda.n_cols == 0) return arma::zeros<arma::mat>(lambda.n_rows, 0);
   int P = lambda.n_rows, K = lambda.n_cols;
   arma::mat out(P,K);
   for (int p=0; p<P; ++p) {
      for (int k=0; k<K; ++k) {
         double mu = phi(p,k) * tau / (std::abs(lambda(p,k)) + 1e-10);
         out(p,k) = 1.0 / rinvgauss(mu, 1.0);
      }
   }
   return out;
}

inline double tau_dl(const arma::mat& lambda,
                     const arma::mat& phi,
                     double a) {
   if (lambda.n_cols == 0) return 1.0;
   double num = 0.0;
   for (int p=0; p<lambda.n_rows; ++p)
      for (int k=0; k<lambda.n_cols; ++k)
         num += std::abs(lambda(p,k)) / phi(p,k);
   return rgig(a*lambda.n_rows*lambda.n_cols - lambda.n_rows*lambda.n_cols,
               2.0*num, 1.0);
}

inline arma::mat phi_dl(const arma::mat& lambda, double a) {
   if (lambda.n_cols == 0) return arma::zeros<arma::mat>(lambda.n_rows, 0);
   int P = lambda.n_rows, K = lambda.n_cols;
   arma::mat phi(P, K);
   for (int p = 0; p < P; ++p) {
      arma::vec T(K);
      for (int k = 0; k < K; ++k)
         T(k) = rgig(a - 1.0, 2.0 * std::abs(lambda(p,k)), 1.0);
      double Tsum = arma::sum(T);
      if (Tsum > 0) {
         phi.row(p) = (T / Tsum).t();
      } else {
         phi.row(p).fill(1.0/K);
      }
   }
   return phi;
}

// log full conditional of concentration a over a grid (up to constant)
inline arma::vec log_post_a(const arma::vec& a_grid,
                            const arma::mat& phi,
                            double tau,
                            int P, int K) {
   arma::vec logp(a_grid.n_elem);
   arma::mat logphi = arma::log(phi + 1e-300);
   arma::vec rowsum_logphi(P);
   for (int p = 0; p < P; ++p) rowsum_logphi(p) = arma::sum(logphi.row(p));
   for (arma::uword g = 0; g < a_grid.n_elem; ++g) {
      double a = a_grid(g);
      double lp = 0.0;
      for (int p = 0; p < P; ++p)
         lp += std::lgamma(K * a) - K * std::lgamma(a) + (a - 1.0) * rowsum_logphi(p);
      double shape = P * K * a;
      lp += shape * std::log(0.5) - std::lgamma(shape) + (shape - 1.0) * std::log(tau);
      logp(g) = lp;
   }
   return logp;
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
         arma::mat Mj = diagmat(Plam.row(p).t()) + ps(p)*b2;
         Mj = 0.5*(Mj + Mj.t()); Mj.diag() += 1e-8;
         arma::mat L = trimatu(chol(Mj));
         arma::mat Linv = inv(L);
         arma::vec m = ps(p)*b.t()*X.col(p);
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
   arma::mat R  = X - b*lambda.t();
   arma::rowvec bp = bs + 0.5*sum(square(R));
   arma::vec out(X.n_cols);
   for(int p=0;p<out.n_elem;++p)
      out(p) = R::rgamma(as + 0.5*X.n_rows, 1.0/bp(p));
   return out;
}

// ---- Driver: linearDL_cpp (DL prior) ----
// [[Rcpp::export]]
Rcpp::List linearDL_cpp(const arma::mat& X,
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
   int Npost = (nrun - burn)/thin;
   
   // K settings
   int K_max = P;
   int K = (k0 > 0) ? k0 : std::min(K_max, (int)std::floor(std::log(P) * 3.0));
   if (adapt && k0 > 0) K = k0;
   
   // Annealing parameters for adaptation probability
   const double b0 = 1.0;
   const double b1 = 0.0005;
   
   // hyperparameters
   double as=1.0, bs=0.3;
   arma::vec a_grid = { 0.5, 0.25, 0.1, 0.05, 1.0/P };  // concentration grid
   double a = 1.0/P;  // initial concentration; resampled each iteration
   
   // init
   arma::vec ps = randg<arma::vec>(P, distr_param(as,1.0/bs));
   arma::mat lambda = arma::ones<arma::mat>(P,K);
   arma::mat b = randn<arma::mat>(n,K);
   arma::mat phi = arma::ones<arma::mat>(P,K) / double(K);
   double tau = 1.0;
   arma::mat psi = arma::ones<arma::mat>(P,K);
   arma::mat phitau = phi * tau;                 // phi_pk * tau
   arma::mat var_lam = psi % (phitau % phitau);  // psi * (phi*tau)^2  = paper variance
   var_lam.transform([](double v){ return (v < 1e-10 || !std::isfinite(v)) ? 1e-10 : v; });
   arma::mat Plam = 1.0 / var_lam;               // precision = 1 / variance
   Plam.transform([](double v){ return std::isfinite(v) ? v : 1e10; });
   
   // storage
   arma::cube Lambda_samps(P, K_max, Npost, arma::fill::zeros);
   arma::cube b_samps(n, K_max, Npost, arma::fill::zeros);
   arma::mat Sigma_samps(P, Npost);
   arma::vec K_samps(Npost);
   arma::vec a_samps(Npost);
   int idx = 0;
   
   // progress bar
   Rcpp::Function txtpb("txtProgressBar"), setpb("setTxtProgressBar");
   SEXP pb = verbose ? txtpb(Rcpp::_["style"]=3) : R_NilValue;
   
   for(int i=1;i<=nrun;++i){
      // likelihood updates
      b = b_lin(lambda, ps, K, X);
      lambda = lam_lin(b, Plam, ps, K, X);
      ps = sig_lin(lambda, b, K, X, as, bs);
      
      // DL prior updates
      psi = psi_dl(lambda, phi, tau);
      tau = tau_dl(lambda, phi, a);
      phi = phi_dl(lambda, a);
      {
         arma::vec lp = log_post_a(a_grid, phi, tau, P, K);
         lp -= lp.max();
         arma::vec w = arma::exp(lp);
         w /= arma::sum(w);
         double u = R::runif(0,1), cum = 0.0;
         for (arma::uword g = 0; g < w.n_elem; ++g) {
            cum += w(g);
            if (u <= cum) { a = a_grid(g); break; }
         }
      }
      arma::mat phitau_l = phi * tau;                    // phi_pk * tau
      arma::mat var_lam_l = psi % (phitau_l % phitau_l); // psi * (phi*tau)^2
      var_lam_l.transform([](double v){ return (v < 1e-10 || !std::isfinite(v)) ? 1e-10 : v; });
      Plam = 1.0 / var_lam_l;                            // precision = 1/variance
      Plam.transform([](double v){ return std::isfinite(v) ? v : 1e10; });
      
      // Adaptive block - EXACTLY matches infinitefactor
      if (adapt) {
         double prob = 1.0 / exp(b0 + b1 * i);
         if (R::runif(0, 1) < prob) {
            arma::vec lind = arma::conv_to<arma::vec>::from(arma::sum(arma::abs(lambda) < eps, 0).t()) / P;
            arma::uvec redundant_cols = arma::find(lind >= prop);
            int num = redundant_cols.n_elem;
            
            if ((i > 20) && (num == 0) && arma::all(lind < 0.995) && (K < K_max)) { // Grow
               K++;
               lambda.insert_cols(K-1, arma::ones<arma::vec>(P));
               b.insert_cols(K-1, arma::randn<arma::vec>(n));
               psi.insert_cols(K-1, arma::ones<arma::vec>(P));
               phi.insert_cols(K-1, arma::ones<arma::vec>(P) / (double)K);
               phi = phi.each_col() / arma::sum(phi, 1); // Re-normalize rows
            } else if (num > 0) { // Prune
               int K_new = std::max(1, K - num);
               lambda.shed_cols(redundant_cols);
               b.shed_cols(redundant_cols);
               phi.shed_cols(redundant_cols);
               psi.shed_cols(redundant_cols);
               K = K_new;
               if (K > 0) {
                  phi = phi.each_col() / arma::sum(phi, 1); // Re-normalize rows
               }
            }
         }
      }
      
      if(verbose && pb!=R_NilValue && i%(nrun/100)==0)
         setpb(pb, double(i)/double(nrun));
      
      if(i>burn && ((i-burn)%thin)==0){
         Lambda_samps.slice(idx).cols(0, K-1) = lambda;
         b_samps.slice(idx).cols(0, K-1)    = b;
         Sigma_samps.col(idx)                 = 1.0/ps;
         K_samps(idx)                         = K;
         a_samps(idx) = a;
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
      Rcpp::Named("Lambda_hat")   = Lambda_hat,
      Rcpp::Named("a_samps")      = a_samps
   );
}
