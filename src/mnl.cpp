// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>
#include "factorverse_rng.h"
using namespace arma;

// ============================================================================
//  linearMNL_cpp : Sparse Bayesian Factor Model with Mass-Nonlocal Scores
//  (BFMAN, Huang, Zorzetto, De Vito 2025)
//  C++ port of the authors' R implementation ("the reference" below):
//  https://github.com/y1jHuang/BFMAN
//  (Earlier versions of this file cited y1jHuang/nonloc_sparse_bayes; that link
//  is dead.) Factor scores denoted b (package convention; = eta in the paper).
//
//  History of the reference code (dates of the commits in its repository):
//   - 15 Apr 2025: first commit. theta ~ Beta(1, 5) prior with a conjugate Beta
//     draw, psi fixed at 1; all Z drawn first, then each score refreshed by one
//     random-walk MH proposal (MH(M=2, step_size=1)).
//   - 16 Jul 2025: psi = 1/(3*theta) added.
//   - 9 Aug 2026: the conjugate theta draw replaced by an independence MH step
//     with the same Beta distribution as proposal.
//   - 13 Dec 2026: the single MH score step replaced by a joint update of Z and
//     eta, factor by factor, with an exact draw of the scores.
//  This file was first ported from the version before 9 Aug 2026.
//
//  Comparison with the reference:
//   - Z update marginalizes b (closed-form t), NOT pMOM-at-current-b
//   - b update (exact since 0.2.0): Z_ik and b_ik are updated together for each
//     (i, k): Z_ik with b_ik integrated out, then an EXACT draw of
//     b_ik | Z_ik = 1 from its full conditional x^2 exp(-a (x + d/a)^2)
//     (rpos_b_exact). This was derived independently of the reference's update
//     of 13 Dec 2026 and matches it in purpose: both draw (Z, score) exactly
//     from their joint full conditional. The algorithms differ (rejection
//     sampling here, a direct draw there).
//     Up to 0.1.0 this file used the reference's earlier score step, a single
//     random-walk MH proposal from the previous b_ik after drawing all Z. That
//     is not a valid MCMC update: once b_ik is integrated out to draw Z_ik, the
//     previous b_ik no longer has the right conditional distribution, so a
//     kernel that only leaves b_ik | Z_ik invariant does not preserve the
//     joint. In particular, when Z_ik switches 0 -> 1 the chain starts from
//     b_ik = 0, where the target density is ~0, so the first N(0,1) proposal
//     is accepted almost surely and newly active scores are pure noise. The
//     result is a stationary distribution with Lambda shrunk towards zero:
//     on one-factor Gaussian data (Lambda = 0.8, Sigma = 0.5 I, N = 2000) the
//     single MH step recovers covariances of about 0.32 for a truth of 0.64,
//     the exact draw about 0.65. The single MH step remains available as the
//     internal option b_update = "mh1" (see paper_simulations/diagnostics/).
//   - psi = 1/(3*theta), deterministic per factor (NOT sampled)
//   - theta (since 0.2.0): two MH steps per sweep on the same full conditional
//     (theta_update = "both"):
//       1. independence MH with the Beta(a_theta=1 + n_k, b_theta=5 + n - n_k)
//          proposal; this is the same step as the reference's of 9 Aug 2026;
//       2. random-walk MH on logit(theta), step size tuned during burn-in
//          towards 44% acceptance and then fixed. This step was derived
//          independently and has no counterpart in the reference.
//     The update matches the reference's in purpose: both target the theta full
//     conditional implied by psi = 1/(3*theta), which is not a Beta.
//     Each step leaves theta | Z, b invariant, so their composition does too.
//     Step 1 proposes from the prior x Bernoulli part of the full conditional
//     and ignores its pMOM factor theta^(1.5 n_k) exp(-1.5 theta S_k), with
//     S_k = sum_i b_ik^2. When the two disagree, step 1 alone can accept
//     nothing for a whole run, which happened in about half of the chains on
//     the paper's parameter set 3 (lambda = 5, Sigma = I). Step 2 moves theta
//     out of that state, after which step 1 accepts normally (about 78%).
//     Step 1 adds larger jumps: theta ESS is about twice that of step 2 alone
//     on N = 2000 Gaussian data. Either step alone is available as the
//     internal options theta_update = "beta" and "logit" (comparison:
//     paper_simulations/diagnostics/theta_update_check.R).
//   - Z initialized to ALL ONES, b to ZERO, psi to ONE (reference init)
//   - Per-chain Lambda_hat is the posterior MEAN over stored draws, as in the
//     other five samplers. (The reference's posterior-median summaries of
//     Lambda and b were removed in 0.2.0: the R wrapper never used them.)
// ============================================================================

// ---- pos_eta target (reference func_lib.R):  log pi(x) = -a*(x + d/a)^2 + log(x^2)
//      (d here is the reference's "b" coefficient; renamed to avoid clashing
//       with the score matrix b used in this package)
inline double log_pos_b(double x, double a, double d) {
   return -a * std::pow(x + d/a, 2) + std::log(x*x + 1e-300);
}

// ---- Random-walk MH on the score posterior. Mirrors MH(M=2, step_size=1), the
//      reference's score step before 13 Dec 2026. Used only with b_update = "mh1".
inline double mh_b(double init, double a, double d, int M = 2, double step = 1.0) {
   double cur = init;
   for (int m = 1; m < M; ++m) {
      double cand = R::rnorm(cur, step);
      double logr = log_pos_b(cand, a, d) - log_pos_b(cur, a, d);
      if (std::log(R::runif(0.0, 1.0)) <= logr) cur = cand;
   }
   return cur;
}

// ---- Exact draw from the score full conditional given Z = 1:
//      pi(x) propto x^2 exp(-a (x + d/a)^2) = x^2 N(x; m, s^2),
//      with m = -d/a and s^2 = 1/(2a). Writing x = s (mu + z), mu = m/s,
//      the target in z is (mu + z)^2 phi(z). Since (mu + z)^2 <= 2 mu^2 + 2 z^2,
//      the envelope 2 (mu^2 phi(z) + z^2 phi(z)) -- a mixture of N(0,1) (weight
//      mu^2 / (mu^2 + 1)) and the Maxwell density z^2 phi(z) (z = +-sqrt(chi^2_3))
//      -- dominates it, and each proposal is accepted with probability
//      (mu + z)^2 / (2 (mu^2 + z^2)); the overall acceptance rate is exactly 1/2.
//      Used only with b_update = "exact" (internal option).
inline double rpos_b_exact(double a, double d) {
   const double s  = 1.0 / std::sqrt(2.0 * a);
   const double mu = (-d / a) / s;
   const double w  = 1.0 / (1.0 + 1.0 / (mu * mu));   // mu^2 / (mu^2 + 1); 0 if mu = 0
   for (;;) {
      double z;
      if (R::unif_rand() < w) {
         z = R::norm_rand();
      } else {
         z = std::sqrt(R::rchisq(3.0));
         if (R::unif_rand() < 0.5) z = -z;
      }
      const double den = 2.0 * (mu * mu + z * z);
      if (den <= 0.0) continue;
      if (R::unif_rand() * den <= (mu + z) * (mu + z)) return s * (mu + z);
   }
}

// Internal: n exact draws, for validating rpos_b_exact against the density.
// [[Rcpp::export]]
Rcpp::NumericVector mnl_rpos_b_exact_cpp(int n, double a, double d) {
   Rcpp::NumericVector out(n);
   for (int i = 0; i < n; ++i) out[i] = rpos_b_exact(a, d);
   return out;
}

// ---- log of the theta full conditional (up to a constant):
//      Beta(a_t, b_t) prior x Bernoulli(theta)^Z x prod_{Z=1} pMOM(b; psi = 1/(3 theta))
//      = theta^(a_t - 1 + n1 + 1.5 n1) (1 - theta)^(b_t - 1 + n - n1) exp(-1.5 theta S)
inline double log_post_theta(double th, double n1, double n, double S,
                             double a_t, double b_t) {
   return (a_t - 1.0 + 2.5 * n1) * std::log(th) +
          (b_t - 1.0 + n - n1) * std::log1p(-th) - 1.5 * th * S;
}

// ---- theta step 1: independence MH with proposal Beta(a_t + n1, b_t + n - n1).
//      The proposal cancels the prior and Bernoulli terms of the target, so
//      log r = 1.5 n1 log(th_c / th) - 1.5 S (th_c - th).
//      Updates th in place; returns whether the proposal was accepted.
inline bool theta_step_beta(double& th, double n1, double n, double S,
                            double a_t, double b_t) {
   const double cand = R::rbeta(a_t + n1, b_t + n - n1);
   double logr = -1.5 * S * (cand - th);
   if (n1 > 0) logr += 1.5 * n1 * (std::log(cand) - std::log(th));
   if (std::log(R::runif(0.0, 1.0)) <= logr) { th = cand; return true; }
   return false;
}

// ---- theta step 2: random-walk MH on eta = logit(theta), eta_c = eta + s N(0,1).
//      The target density of eta is that of theta times the Jacobian
//      d theta / d eta = theta (1 - theta), so
//      log r =   (a_t - 1 + 2.5 n1)    [log th_c - log th]
//              + (b_t - 1 + n - n1)    [log(1 - th_c) - log(1 - th)]
//              - 1.5 S (th_c - th)
//              + log[th_c (1 - th_c)] - log[th (1 - th)]          (Jacobian)
//            =   (a_t + 2.5 n1) log(th_c / th)
//              + (b_t + n - n1) log((1 - th_c) / (1 - th)) - 1.5 S (th_c - th).
//      With adapt_it > 0 (the iteration number, during burn-in only) the log
//      step size is adapted towards 44% acceptance (Robbins-Monro).
inline bool theta_step_logit(double& th, double n1, double n, double S,
                             double a_t, double b_t, double& log_step, int adapt_it) {
   const double eta   = std::log(th) - std::log1p(-th);
   const double eta_c = eta + std::exp(log_step) * R::norm_rand();
   const double th_c  = 1.0 / (1.0 + std::exp(-eta_c));
   if (th_c <= 0.0 || th_c >= 1.0) return false;
   const double logr = log_post_theta(th_c, n1, n, S, a_t, b_t)
                     - log_post_theta(th,   n1, n, S, a_t, b_t)
                     + (std::log(th_c) + std::log1p(-th_c))
                     - (std::log(th)   + std::log1p(-th));
   const bool acc = std::log(R::unif_rand()) <= logr;
   if (acc) th = th_c;
   if (adapt_it > 0) {
      const double pr = (logr >= 0.0) ? 1.0 : std::exp(logr);
      log_step += (pr - 0.44) / std::pow((double)adapt_it, 0.6);
   }
   return acc;
}

// Internal: a chain of theta updates at fixed n1 = sum(Z_k), n and S = sum(b_k^2),
// for validating the update options against the full conditional of theta.
// [[Rcpp::export]]
Rcpp::NumericVector mnl_theta_chain_cpp(int nrun, int burn, double n1, double n, double S,
                                        std::string theta_update, double theta_init = 0.5,
                                        double a_theta = 1.0, double b_theta = 5.0) {
   if (theta_update != "both" && theta_update != "beta" && theta_update != "logit")
      Rcpp::stop("theta_update must be \"both\", \"beta\" or \"logit\"");
   if (nrun <= burn) Rcpp::stop("nrun must exceed burn");
   double th = theta_init, log_step = std::log(0.5);
   Rcpp::NumericVector out(nrun - burn);
   for (int it = 1; it <= nrun; ++it) {
      if (theta_update != "logit") theta_step_beta(th, n1, n, S, a_theta, b_theta);
      if (theta_update != "beta")
         theta_step_logit(th, n1, n, S, a_theta, b_theta, log_step, (it <= burn) ? it : 0);
      if (it > burn) out[it - burn - 1] = th;
   }
   return out;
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
                         bool adapt=false,
                         std::string b_update="exact",
                         std::string theta_update="both",
                         double theta_step=0.5,
                         bool diagnostics=false,
                         bool rescale=false,
                         double rescale_step=0.1) {
   // Internal options (not reachable from run_rcpp_model/fit_bfm):
   //   b_update     "exact" (default) exact draw of b | Z = 1 (rpos_b_exact),
   //                         with Z_ik and b_ik updated together for each (i, k);
   //                "mh1"   the reference's score step before 13 Dec 2026: one
   //                         random-walk MH proposal from the previous b, Z for
   //                         all (i,k) first.
   //                         Not a valid MCMC update (see the header); kept for
   //                         comparison only.
   //   theta_update "both" (default) theta_step_beta, then theta_step_logit;
   //                "beta"  independence MH only (as the reference since 9 Aug 2026);
   //                "logit" random-walk MH on logit(theta) only.
   //                         The random-walk step size starts at theta_step and
   //                         is adapted during burn-in.
   //   diagnostics  return theta_samps, zfrac_samps, b_accept, theta_step and the
   //                         acceptance rate of each theta step (NA if not run).
   //   rescale      add, once per sweep and factor, an MH move along the
   //                         likelihood-invariant direction Lambda[,k] -> c Lambda[,k],
   //                         b[,k] -> b[,k] / c (zero scores, Z and theta fixed),
   //                         log c ~ N(0, s_k^2); s_k starts at rescale_step and is
   //                         adapted during burn-in towards 40% acceptance. Returns
   //                         rescale_accept and rescale_step when TRUE.
   if (nrun <= burn) Rcpp::stop("nrun must exceed burn");
   if (b_update != "mh1" && b_update != "exact")
      Rcpp::stop("b_update must be \"mh1\" or \"exact\"");
   if (theta_update != "both" && theta_update != "beta" && theta_update != "logit")
      Rcpp::stop("theta_update must be \"both\", \"beta\" or \"logit\"");
   const bool b_exact = (b_update == "exact");
   const bool th_beta  = (theta_update != "logit");
   const bool th_logit = (theta_update != "beta");
   int n = X.n_rows, P = X.n_cols;
   int Npost = (nrun - burn) / thin;
   
   int K_max = P;
   int K = (k0 > 0) ? k0 : std::min(K_max, (int)std::floor(std::log((double)P) * 3.0));
   // Draw storage holds exactly K columns (MNL does not adapt K)
   const int K_store = K;
   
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
   arma::cube Lambda_samps(P, K_store, Npost, arma::fill::zeros);
   arma::cube b_samps(n, K_store, Npost, arma::fill::zeros);
   arma::mat  Sigma_samps(P, Npost);
   arma::vec  K_samps(Npost);
   // post-burn-in theta moves: sweeps in which theta changed, and acceptances per step
   arma::vec  theta_accept(K, arma::fill::zeros);
   arma::vec  theta_acc_beta(K, arma::fill::zeros), theta_acc_logit(K, arma::fill::zeros);
   arma::mat  theta_samps, zfrac_samps;
   if (diagnostics) {
      theta_samps.set_size(Npost, K);
      zfrac_samps.set_size(Npost, K);
   }
   double b_prop = 0.0, b_acc = 0.0;                 // post-burn-in, "mh1" only
   arma::vec log_th_step(K, arma::fill::value(std::log(theta_step)));
   arma::vec log_rs_step(K, arma::fill::value(std::log(rescale_step)));
   arma::vec rescale_accept(K, arma::fill::zeros);
   int idx = 0;
   
   for (int it = 1; it <= nrun; ++it) {
      
      if (b_exact) {
      // ===== 1-2 ("exact"). For each (i,k): Z_ik with b_ik integrated out,
      //       then b_ik | Z_ik exactly. Same a, d and t as the "mh1" branch.
      for (int i = 0; i < n; ++i) {
         for (int k = 0; k < K; ++k) {
            double A = 1.0 / psi(k);
            for (int j = 0; j < P; ++j)
               A += Sigma_inv(j) * Lambda(j,k) * Lambda(j,k);
            double B = 0.0;
            for (int j = 0; j < P; ++j) {
               double r = X(i,j);
               for (int l = 0; l < K; ++l)
                  if (l != k) r -= Lambda(j,l) * b(i,l);
               B += r * Sigma_inv(j) * Lambda(j,k);
            }
            double t    = std::pow(A * psi(k), -1.5) * (1.0 + B*B/A) * std::exp(B*B/(2.0*A));
            double prob = 1.0 - (1.0 - theta(k)) / (1.0 - theta(k) + theta(k) * t);
            if (std::isnan(prob))
               Rcpp::stop("linearMNL_cpp: P(Z=1) is NaN at iteration %d, subject i=%d, factor k=%d (1-based)",
                          it, i + 1, k + 1);
            if (prob < 0.0) prob = 0.0;
            if (prob > 1.0) prob = 1.0;
            Z(i,k) = R::rbinom(1, prob);
            // a = A/2 and d = -B/2 in the parameterization of log_pos_b
            b(i,k) = (Z(i,k) == 0) ? 0.0 : rpos_b_exact(0.5 * A, -0.5 * B);
         }
      }
      } else {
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
            const double b_old = b(i,k);
            b(i,k) = mh_b(b_old, a, d, 2, 1.0);
            if (diagnostics && it > burn) { b_prop += 1.0; if (b(i,k) != b_old) b_acc += 1.0; }
         }
      }
      }  // end "mh1"
      
      // ===== 3. Update theta (one or two MH steps), then psi = 1/(3 theta) =====
      for (int k = 0; k < K; ++k) {
         const double sumZ = arma::accu(Z.col(k));
         const double S    = arma::accu(arma::square(b.col(k)));   // scores from step 2
         bool acc_b = false, acc_l = false;
         if (th_beta)
            acc_b = theta_step_beta(theta(k), sumZ, (double)n, S, a_theta, b_theta);
         if (th_logit)
            acc_l = theta_step_logit(theta(k), sumZ, (double)n, S, a_theta, b_theta,
                                     log_th_step(k), (it <= burn) ? it : 0);
         if (it > burn) {
            if (acc_b) theta_acc_beta(k)  += 1.0;
            if (acc_l) theta_acc_logit(k) += 1.0;
            if (acc_b || acc_l) theta_accept(k) += 1.0;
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
      
      // ===== 4b. Rescaling move (internal option) =====
      // Target terms that change under (Lambda[,k], b_nz[,k]) -> (c Lambda[,k], b_nz[,k]/c):
      //   MGPS prior  prod_j N(lambda_jk; 0, 1/(phi_jk tau_k))
      //     -> log ratio -(tau_k/2) sum_j phi_jk lambda_jk^2 (c^2 - 1)
      //   pMOM prior  prod_{i: b_ik != 0} b_ik^2 psi_k^{-3/2} exp(-b_ik^2 / (2 psi_k))
      //     -> log ratio -2 n_k log c - (S_k / (2 psi_k)) (c^{-2} - 1),  S_k = sum b_ik^2
      //   Jacobian of the map: c^P c^{-n_k}  -> (P - n_k) log c
      // The likelihood depends on Lambda b' only and is unchanged; log c is drawn
      // from a distribution symmetric about 0, so the reverse move (1/c) has the
      // same proposal density. Total: log r = -(tau_k/2) L_k (c^2 - 1)
      //   - (S_k/(2 psi_k)) (c^{-2} - 1) + (P - 3 n_k) log c.
      if (rescale) {
         for (int k = 0; k < K; ++k) {
            double Lk = 0.0;
            for (int j = 0; j < P; ++j) Lk += phi(j,k) * Lambda(j,k) * Lambda(j,k);
            double Sk = 0.0, nk = 0.0;
            for (int i = 0; i < n; ++i)
               if (b(i,k) != 0.0) { Sk += b(i,k) * b(i,k); nk += 1.0; }
            const double logc = std::exp(log_rs_step(k)) * R::norm_rand();
            const double c2   = std::exp(2.0 * logc);
            const double logr = -0.5 * tau(k) * Lk * (c2 - 1.0)
                                - (Sk / (2.0 * psi(k))) * (1.0 / c2 - 1.0)
                                + ((double)P - 3.0 * nk) * logc;
            if (std::log(R::unif_rand()) <= logr) {
               const double c = std::exp(logc);
               Lambda.col(k) *= c;
               b.col(k)      /= c;
               if (it > burn) rescale_accept(k) += 1.0;
            }
            if (it <= burn) {
               double pr = (logr >= 0.0) ? 1.0 : std::exp(logr);
               log_rs_step(k) += (pr - 0.40) / std::pow((double)it, 0.6);
            }
         }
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
         if (diagnostics) {
            theta_samps.row(idx) = theta.t();
            zfrac_samps.row(idx) = arma::mean(arma::conv_to<arma::mat>::from(Z), 0);
         }
         ++idx;
      }
      
      if (verbose) {
         int step = (nrun >= 10) ? nrun / 10 : 1;
         if (it % step == 0) Rcpp::Rcout << "iter " << it << " / " << nrun << "\n";
      }
   }
   
   arma::mat Lambda_hat = arma::mean(Lambda_samps, 2);

   Rcpp::List out = Rcpp::List::create(
      Rcpp::Named("Lambda_samps") = Lambda_samps,
      Rcpp::Named("b_samps")      = b_samps,
      Rcpp::Named("Sigma_samps")  = Sigma_samps,
      Rcpp::Named("K_samps")      = K_samps,
      Rcpp::Named("Lambda_hat")   = Lambda_hat,
      Rcpp::Named("theta_accept") = theta_accept / (double)(nrun - burn)
   );
   if (diagnostics) {
      out.push_back(theta_samps, "theta_samps");
      out.push_back(zfrac_samps, "zfrac_samps");
      out.push_back((b_prop > 0.0) ? b_acc / b_prop : NA_REAL, "b_accept");
      out.push_back(arma::exp(log_th_step), "theta_step");
      if (!th_beta)  theta_acc_beta.fill(NA_REAL);
      if (!th_logit) theta_acc_logit.fill(NA_REAL);
      out.push_back(theta_acc_beta  / (double)(nrun - burn), "theta_accept_beta");
      out.push_back(theta_acc_logit / (double)(nrun - burn), "theta_accept_logit");
   }
   if (rescale) {
      out.push_back(rescale_accept / (double)(nrun - burn), "rescale_accept");
      out.push_back(arma::exp(log_rs_step), "rescale_step");
   }
   return out;
}
