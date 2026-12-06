#ifndef BBSSL_FIT_CORE_H
#define BBSSL_FIT_CORE_H

#include "coordinate_solver.h"
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace bbssl {

struct FitResult {
  std::vector<double> beta;
  double intercept = 0.0;
  int iterations = 0;
  bool converged = false;
};

// X is column-major. With an intercept, profile it out using the weighted
// means of y and each column of X. This avoids constructing a centered copy
// of the whole design for every bootstrap draw.
template <typename Interrupt>
FitResult fit_core(const double* y, const double* X, const double* weights,
                   int n, int p, double sigma2, double lambda0, double lambda1,
                   double theta, const double* mu, int maxit, double tol,
                   bool intercept, Interrupt check_interrupt) {
  if (n < 2 || p < 1 || maxit < 1 || !std::isfinite(tol) || tol <= 0.0 ||
      !std::isfinite(sigma2) || sigma2 <= 0.0 ||
      !std::isfinite(lambda0) || !std::isfinite(lambda1) ||
      lambda0 <= lambda1 || lambda1 <= 0.0 || !std::isfinite(theta) ||
      theta <= 0.0 || theta >= 1.0) {
    throw std::invalid_argument("Invalid optimizer dimensions or parameters.");
  }
  const Prior prior(lambda0, lambda1, theta);
  FitResult fit;
  fit.beta.assign(p, 0.0);
  std::vector<double> w(n), residual(n), curvature(p), x_mean(p, 0.0);
  std::vector<CoordinateSolver> solvers;
  solvers.reserve(p);

  double weight_sum = 0.0;
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(y[i]) || !std::isfinite(weights[i]) || weights[i] < 0.0) {
      throw std::invalid_argument("Response and weights must be finite; weights must be nonnegative.");
    }
    weight_sum += weights[i];
    w[i] = weights[i] / sigma2;
    if (!std::isfinite(w[i])) throw std::runtime_error("Non-finite scaled weight.");
  }
  if (!(weight_sum > 0.0) || !std::isfinite(weight_sum)) {
    throw std::invalid_argument("Weights must have a finite positive sum.");
  }
  double y_mean = 0.0;
  if (intercept) {
    for (int i = 0; i < n; ++i) y_mean += (weights[i] / weight_sum) * y[i];
  }
  for (int i = 0; i < n; ++i) {
    residual[i] = w[i] * (y[i] - y_mean);
    if (!std::isfinite(residual[i])) throw std::runtime_error("Non-finite weighted residual.");
  }
  for (int j = 0; j < p; ++j) {
    if (!std::isfinite(mu[j])) throw std::invalid_argument("Prior centers must be finite.");
    const double* column = X + static_cast<std::size_t>(j) * n;
    if (intercept) {
      for (int i = 0; i < n; ++i) x_mean[j] += (weights[i] / weight_sum) * column[i];
    }
    double A = 0.0;
    for (int i = 0; i < n; ++i) {
      const double x = column[i] - x_mean[j];
      A += w[i] * x * x;
    }
    if (!std::isfinite(A)) throw std::runtime_error("Non-finite weighted curvature.");
    curvature[j] = A;
    solvers.emplace_back(A, prior, tol);
  }

  // residual[i] = w_i * (centered_y_i - centered_x_i' beta) / sigma2.
  // Update it incrementally; a coefficient equal to its previous value costs
  // no residual-update pass over the observations.
  for (int iteration = 0; iteration < maxit; ++iteration) {
    fit.iterations = iteration + 1;
    double max_change = 0.0;
    double max_beta = 0.0;
    for (int j = 0; j < p; ++j) {
      const double* column = X + static_cast<std::size_t>(j) * n;
      double score = 0.0;
      for (int i = 0; i < n; ++i) score += (column[i] - x_mean[j]) * residual[i];
      score += curvature[j] * (fit.beta[j] - mu[j]);
      const double updated = solvers[j].minimize(score, mu[j], prior);
      if (!std::isfinite(updated)) throw std::runtime_error("Non-finite coefficient update.");
      const double change = updated - fit.beta[j];
      max_change = std::max(max_change, std::abs(change));
      max_beta = std::max(max_beta, std::abs(updated));
      if (change != 0.0) {
        for (int i = 0; i < n; ++i) {
          residual[i] -= change * w[i] * (column[i] - x_mean[j]);
        }
        fit.beta[j] = updated;
      }
    }
    if (max_change <= tol * (1.0 + max_beta)) {
      fit.converged = true;
      break;
    }
    check_interrupt();
  }

  if (intercept) {
    fit.intercept = y_mean;
    for (int j = 0; j < p; ++j) fit.intercept -= x_mean[j] * fit.beta[j];
  }
  if (!std::isfinite(fit.intercept)) throw std::runtime_error("Non-finite intercept.");
  return fit;
}

}  // namespace bbssl
#endif
