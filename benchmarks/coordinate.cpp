#include "../src/coordinate_solver.h"
#include "previous_solver.h"
#include <chrono>
#include <iostream>
#include <random>
#include <vector>

struct Case {
  double A, c, mu, l0, l1, theta;
  bbssl::Prior prior;
  bbssl::CoordinateSolver solver;
  Case(double a, double b, double m, double spike, double slab, double th)
      : A(a), c(b), mu(m), l0(spike), l1(slab), theta(th),
        prior(spike, slab, th), solver(a, prior, 1e-6) {}
};
int main() {
  const int n = 200000;
  std::mt19937 rng(123);
  std::uniform_real_distribution<double> unif(0, 1);
  std::normal_distribution<double> normal;
  std::vector<Case> cases;
  cases.reserve(n);
  for (int i = 0; i < n; ++i) {
    const double A = std::exp(std::log(20.0) + unif(rng) * std::log(100.0));
    const double l0 = std::exp(std::log(5.0) + unif(rng) * std::log(100.0));
    const double l1 = 0.1;
    const double theta = 0.02 + 0.96 * unif(rng);
    const double mu = (unif(rng) < .5 ? -1 : 1) * -std::log(1 - unif(rng)) / l0;
    const double c = A * mu + normal(rng) * (i % 5 ? std::sqrt(A) : A);
    cases.emplace_back(A, c, mu, l0, l1, theta);
  }
  std::vector<double> a(n), b(n);
  auto start = std::chrono::steady_clock::now();
  for (int i = 0; i < n; ++i) {
    const Case& k = cases[i];
    a[i] = old::coordinate_min(k.A, k.c, k.mu, k.l0, k.l1, k.theta);
  }
  auto mid = std::chrono::steady_clock::now();
  for (int i = 0; i < n; ++i) {
    const Case& k = cases[i];
    b[i] = k.solver.minimize(k.c - k.A * k.mu, k.mu, k.prior);
  }
  auto end = std::chrono::steady_clock::now();
  double more = 0, less = 0, largest_loss = 0, largest_gain = 0;
  for (int i = 0; i < n; ++i) {
    const Case& k = cases[i];
    const double v1 = old::coordinate_objective(a[i], k.A, k.c, k.mu, k.l0, k.l1, k.theta);
    const double v2 = old::coordinate_objective(b[i], k.A, k.c, k.mu, k.l0, k.l1, k.theta);
    if (v2 > v1 + 1e-8) { ++more; largest_loss = std::max(largest_loss, v2-v1); }
    if (v2 < v1 - 1e-8) { ++less; largest_gain = std::max(largest_gain, v1-v2); }
  }
  const double old_s = std::chrono::duration<double>(mid-start).count();
  const double new_s = std::chrono::duration<double>(end-mid).count();
  std::cout << "Coordinate updates: " << n << "\nOld grid search seconds: " << old_s
            << "\nNew derivative solver seconds: " << new_s << "\nSpeedup: " << old_s/new_s
            << "\nHigher objective (>1e-8): " << more << "\nLower objective (>1e-8): " << less
            << "\nLargest loss: " << largest_loss << "\nLargest gain: " << largest_gain << '\n';
}
