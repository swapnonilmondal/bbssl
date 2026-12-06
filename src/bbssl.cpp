#include <Rcpp.h>
#include "fit_core.h"

// Rcpp boundary: validate shapes before passing pointers to the numerical core.
// All random inputs are sampled in R; the C++ core is deterministic.
// [[Rcpp::export(name = ".bbssl_optimize_cpp", rng = false)]]
Rcpp::List bbssl_optimize_cpp(Rcpp::NumericVector y, Rcpp::NumericMatrix X,
                             Rcpp::NumericVector weights, double sigma2,
                             double lambda0, double lambda1, double theta,
                             Rcpp::NumericVector mu, int maxit, double tol,
                             bool intercept) {
  const int n = X.nrow();
  const int p = X.ncol();
  if (y.size() != n || weights.size() != n || mu.size() != p) {
    Rcpp::stop("Optimizer dimensions do not match.");
  }
  const bbssl::FitResult fit = bbssl::fit_core(
    y.begin(), X.begin(), weights.begin(), n, p, sigma2, lambda0, lambda1,
    theta, mu.begin(), maxit, tol, intercept, []() { Rcpp::checkUserInterrupt(); });
  return Rcpp::List::create(Rcpp::Named("beta") = fit.beta,
                            Rcpp::Named("intercept") = fit.intercept,
                            Rcpp::Named("iterations") = fit.iterations,
                            Rcpp::Named("converged") = fit.converged);
}
