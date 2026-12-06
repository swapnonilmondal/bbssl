#include "../src/fit_core.h"
#include <iostream>
#include <stdexcept>
#include <vector>

void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

// Independent objective calculation using the two log densities directly.
double objective(const std::vector<double>& beta, double intercept,
                 const std::vector<double>& y, const std::vector<double>& X,
                 const std::vector<double>& w, const std::vector<double>& mu,
                 double sigma2, double lambda0, double lambda1, double theta) {
  double ans = 0.0;
  const std::size_t n = y.size();
  for (std::size_t i = 0; i < n; ++i) {
    double residual = y[i] - intercept;
    for (std::size_t j = 0; j < beta.size(); ++j) residual -= X[j * n + i] * beta[j];
    ans += w[i] * residual * residual / (2.0 * sigma2);
  }
  for (std::size_t j = 0; j < beta.size(); ++j) {
    const double a = std::log(1.0 - theta) + std::log(lambda0 / 2.0) -
      lambda0 * std::abs(beta[j] - mu[j]);
    const double b = std::log(theta) + std::log(lambda1 / 2.0) -
      lambda1 * std::abs(beta[j] - mu[j]);
    const double m = std::max(a, b);
    ans -= m + std::log(std::exp(a - m) + std::exp(b - m));
  }
  return ans;
}

double profiled_intercept(const std::vector<double>& beta,
                          const std::vector<double>& y,
                          const std::vector<double>& X,
                          const std::vector<double>& w) {
  double numerator = 0.0, denominator = 0.0;
  for (std::size_t i = 0; i < y.size(); ++i) {
    double residual = y[i];
    for (std::size_t j = 0; j < beta.size(); ++j) residual -= X[j * y.size() + i] * beta[j];
    numerator += w[i] * residual;
    denominator += w[i];
  }
  return numerator / denominator;
}

int main() {
  const std::vector<double> X = {-2, -1, 0, 1, 2, 4, 1, -1, 2, 0, -2, 1};
  const std::vector<double> y = {-2, 1, 5, 3, 7, 10};
  const std::vector<double> w = {0.5, 2, 0.25, 1, 0.75, 1.5};
  const std::vector<double> mu = {0.1, -0.1};
  int scenarios = 0;
  for (bool intercept : {false, true}) {
    for (double spike : {2.0, 40.0}) {
      const auto fit = bbssl::fit_core(y.data(), X.data(), w.data(), 6, 2,
        1.0, spike, 0.2, 0.4, mu.data(), 500, 1e-10, intercept, []() {});
      require(fit.converged, "Coordinate descent did not converge.");
      require(fit.beta.size() == 2, "Wrong coefficient dimension.");
      const double expected_intercept = intercept ? profiled_intercept(fit.beta, y, X, w) : 0.0;
      require(std::abs(fit.intercept - expected_intercept) < 1e-10,
              "Weighted intercept normal equation failed.");
      const double actual = objective(fit.beta, fit.intercept, y, X, w, mu,
                                      1.0, spike, 0.2, 0.4);
      // Dense independent one-coordinate searches, including the prior center.
      for (std::size_t j = 0; j < fit.beta.size(); ++j) {
        auto candidate = fit.beta;
        double best = actual;
        for (int k = 0; k <= 20000; ++k) {
          candidate[j] = -5.0 + 10.0 * k / 20000.0;
          const double a = intercept ? profiled_intercept(candidate, y, X, w) : 0.0;
          best = std::min(best, objective(candidate, a, y, X, w, mu, 1.0, spike, 0.2, 0.4));
        }
        candidate[j] = mu[j];
        const double a = intercept ? profiled_intercept(candidate, y, X, w) : 0.0;
        best = std::min(best, objective(candidate, a, y, X, w, mu, 1.0, spike, 0.2, 0.4));
        require(actual <= best + 1e-8, "Independent coordinate reference gave a lower objective.");
      }
      ++scenarios;
    }
  }
  const auto limited = bbssl::fit_core(y.data(), X.data(), w.data(), 6, 2,
    1.0, 8.0, 0.2, 0.4, mu.data(), 1, 1e-10, true, []() {});
  require(!limited.converged && limited.iterations == 1, "Incorrect iteration limit flag.");
  auto bad = w;
  bad[0] = -1.0;
  bool rejected = false;
  try {
    bbssl::fit_core(y.data(), X.data(), bad.data(), 6, 2, 1.0, 8.0, 0.2,
                    0.4, mu.data(), 10, 1e-6, true, []() {});
  } catch (const std::invalid_argument&) {
    rejected = true;
  }
  require(rejected, "Negative weight was not rejected.");
  std::cout << scenarios << " objective/intercept scenarios passed; iteration-limit and invalid-weight checks passed.\n";
}
