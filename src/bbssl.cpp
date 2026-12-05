#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

using namespace Rcpp;

namespace {

inline double log_mixture_prior(double z, double mu, double lambda0,
                                double lambda1, double theta) {
  const double distance = std::abs(z - mu);
  const double a = std::log(theta) + std::log(lambda1 / 2.0) - lambda1 * distance;
  const double b = std::log1p(-theta) + std::log(lambda0 / 2.0) - lambda0 * distance;
  const double m = std::max(a, b);
  return m + std::log(std::exp(a - m) + std::exp(b - m));
}

inline double coordinate_objective(double z, double A, double c,
                                   double mu, double lambda0,
                                   double lambda1, double theta) {
  return 0.5 * A * z * z - c * z -
    log_mixture_prior(z, mu, lambda0, lambda1, theta);
}

double golden_section_min(double lower, double upper, double A, double c,
                          double mu, double lambda0, double lambda1,
                          double theta) {
  const double ratio = (std::sqrt(5.0) - 1.0) / 2.0;
  const double tolerance = std::pow(std::numeric_limits<double>::epsilon(), 0.25);
  double left = upper - ratio * (upper - lower);
  double right = lower + ratio * (upper - lower);
  double f_left = coordinate_objective(left, A, c, mu, lambda0, lambda1, theta);
  double f_right = coordinate_objective(right, A, c, mu, lambda0, lambda1, theta);

  for (int iteration = 0; iteration < 128; ++iteration) {
    if ((upper - lower) <= tolerance * (1.0 + std::abs(left) + std::abs(right))) {
      break;
    }
    if (f_left <= f_right) {
      upper = right;
      right = left;
      f_right = f_left;
      left = upper - ratio * (upper - lower);
      f_left = coordinate_objective(left, A, c, mu, lambda0, lambda1, theta);
    } else {
      lower = left;
      left = right;
      f_left = f_right;
      right = lower + ratio * (upper - lower);
      f_right = coordinate_objective(right, A, c, mu, lambda0, lambda1, theta);
    }
  }
  return 0.5 * (lower + upper);
}

double coordinate_min(double A, double c, double mu, double lambda0,
                      double lambda1, double theta) {
  if (!std::isfinite(A) || A <= std::numeric_limits<double>::epsilon()) {
    return mu;
  }

  const double center = c / A;
  const double radius = std::max(
    std::max(8.0 / std::sqrt(A), 4.0 * lambda0 / A),
    std::max(std::abs(mu) * 0.25, 1e-6));
  const double lower = std::min(center, mu) - radius;
  const double upper = std::max(center, mu) + radius;
  const int grid_size = 81;
  const double step = (upper - lower) / static_cast<double>(grid_size - 1);
  std::vector<double> grid(grid_size);
  std::vector<double> values(grid_size);
  std::vector<double> candidates;
  candidates.reserve(grid_size + 3);
  candidates.push_back(lower);
  candidates.push_back(upper);
  candidates.push_back(mu);

  for (int i = 0; i < grid_size; ++i) {
    grid[i] = lower + step * i;
    values[i] = coordinate_objective(grid[i], A, c, mu,
                                     lambda0, lambda1, theta);
  }
  for (int i = 1; i < grid_size - 1; ++i) {
    if (values[i] <= values[i - 1] && values[i] <= values[i + 1]) {
      candidates.push_back(grid[i]);
      candidates.push_back(golden_section_min(
        grid[i - 1], grid[i + 1], A, c, mu, lambda0, lambda1, theta));
    }
  }

  double best = candidates[0];
  double best_value = coordinate_objective(best, A, c, mu,
                                           lambda0, lambda1, theta);
  for (std::size_t i = 1; i < candidates.size(); ++i) {
    const double value = coordinate_objective(candidates[i], A, c, mu,
                                              lambda0, lambda1, theta);
    if (value < best_value) {
      best = candidates[i];
      best_value = value;
    }
  }
  return best;
}

} // namespace

// Coordinate descent and one-dimensional mixture-prior searches run in C++
// to avoid repeated R closure and vector-allocation overhead.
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
  const int n = y.size();
  const int p = X.ncol();
  Rcpp::NumericVector beta(p);
  Rcpp::NumericVector residual = Rcpp::clone(y);
  Rcpp::NumericVector A(p);
  bool converged = false;
  int iterations = 0;

  for (int j = 0; j < p; ++j) {
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
      const double x = X(i, j);
      sum += weights[i] * x * x;
    }
    A[j] = sum / sigma2;
  }

  for (int iteration = 0; iteration < maxit; ++iteration) {
    iterations = iteration + 1;
    double max_change = 0.0;
    for (int j = 0; j < p; ++j) {
      double c = 0.0;
      for (int i = 0; i < n; ++i) {
        const double x = X(i, j);
        const double partial = residual[i] + x * beta[j];
        c += weights[i] * x * partial;
      }
      c /= sigma2;
      const double updated = coordinate_min(A[j], c, mu[j],
                                            lambda0, lambda1, theta);
      max_change = std::max(max_change, std::abs(updated - beta[j]));

      for (int i = 0; i < n; ++i) {
        const double x = X(i, j);
        const double partial = residual[i] + x * beta[j];
        residual[i] = partial - x * updated;
      }
      beta[j] = updated;
    }
    double max_beta = 0.0;
    for (int j = 0; j < p; ++j) {
      max_beta = std::max(max_beta, std::abs(beta[j]));
    }
    if (max_change <= tol * (1.0 + max_beta)) {
      converged = true;
      break;
    }
    if ((iteration & 15) == 15) Rcpp::checkUserInterrupt();
  }

  return Rcpp::List::create(
    Rcpp::Named("beta") = beta,
    Rcpp::Named("iterations") = iterations,
    Rcpp::Named("converged") = converged
  );
}
