#include <Rcpp.h>
#include <vector>
#include "coordinate_solver.h"

// Coordinate descent using a weighted residual and analytic derivative
// brackets. All numerical work is deterministic; draws are generated in R.
// [[Rcpp::export(name = ".bbssl_optimize_cpp", rng = false)]]
Rcpp::List bbssl_optimize_cpp(Rcpp::NumericVector y,
                              Rcpp::NumericMatrix X,
                              Rcpp::NumericVector weights,
                              double sigma2,
                              double lambda0,
                              double lambda1,
                              double theta,
                              Rcpp::NumericVector mu,
                              int maxit,
                              double tol) {
  const int n = X.nrow();
  const int p = X.ncol();
  const double* x = X.begin();
  const bbssl::Prior prior(lambda0, lambda1, theta);
  Rcpp::NumericVector beta(p);
  std::vector<double> w(n), residual(n), curvature(p);
  std::vector<bbssl::CoordinateSolver> solvers;
  solvers.reserve(p);

  // Store r_i = w_i*(y_i - x_i' beta)/sigma2, so each score is a dot
  // product over contiguous memory without per-coordinate R allocations.
  for (int i = 0; i < n; ++i) {
    w[i] = weights[i] / sigma2;
    residual[i] = w[i] * y[i];
  }
  for (int j = 0; j < p; ++j) {
    const double* column = x + static_cast<std::size_t>(j) * n;
    double A = 0.0;
    for (int i = 0; i < n; ++i) {
      A += w[i] * column[i] * column[i];
    }
    if (!std::isfinite(A)) Rcpp::stop("Non-finite weighted curvature.");
    curvature[j] = A;
    solvers.emplace_back(A, prior, tol);
  }

  bool converged = false;
  int iterations = 0;
  for (int iteration = 0; iteration < maxit; ++iteration) {
    iterations = iteration + 1;
    double max_change = 0.0;
    double max_beta = 0.0;
    for (int j = 0; j < p; ++j) {
      const double* column = x + static_cast<std::size_t>(j) * n;
      double score = 0.0;
      for (int i = 0; i < n; ++i) score += column[i] * residual[i];
      score += curvature[j] * (beta[j] - mu[j]);
      const double updated = solvers[j].minimize(score, mu[j], prior);
      if (!std::isfinite(updated)) Rcpp::stop("Non-finite coefficient update.");
      const double change = updated - beta[j];
      max_change = std::max(max_change, std::abs(change));
      max_beta = std::max(max_beta, std::abs(updated));
      // Skip the residual update entirely when a coefficient is unchanged.
      if (change != 0.0) {
        for (int i = 0; i < n; ++i) residual[i] -= change * w[i] * column[i];
        beta[j] = updated;
      }
    }
    if (max_change <= tol * (1.0 + max_beta)) {
      converged = true;
      break;
    }
    Rcpp::checkUserInterrupt();
  }

  return Rcpp::List::create(Rcpp::Named("beta") = beta,
                            Rcpp::Named("iterations") = iterations,
                            Rcpp::Named("converged") = converged);
}
