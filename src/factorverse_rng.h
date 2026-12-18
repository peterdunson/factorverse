// Helpers that draw through R's RNG only.
//
// arma::randg() draws with std::gamma_distribution, whose algorithm is
// implementation-defined (libc++ on macOS and libstdc++ on Linux give
// different streams from the same seed). These helpers use R::rgamma instead,
// so every draw in the samplers goes through R's RNG and is reproducible from
// set.seed() independently of the C++ standard library.
#ifndef FACTORVERSE_RNG_H
#define FACTORVERSE_RNG_H

#include <RcppArmadillo.h>

// n independent Gamma(shape, scale) draws (scale parameterization, as in
// arma::distr_param(shape, scale) and R::rgamma).
inline arma::vec fv_rgamma_vec(arma::uword n, double shape, double scale) {
   arma::vec out(n);
   for (arma::uword i = 0; i < n; ++i) out(i) = R::rgamma(shape, scale);
   return out;
}

// nrow x ncol matrix of Gamma(shape, scale) draws, filled column-major.
inline arma::mat fv_rgamma_mat(arma::uword nrow, arma::uword ncol,
                               double shape, double scale) {
   arma::mat out(nrow, ncol);
   for (arma::uword j = 0; j < ncol; ++j)
      for (arma::uword i = 0; i < nrow; ++i)
         out(i, j) = R::rgamma(shape, scale);
   return out;
}

#endif
