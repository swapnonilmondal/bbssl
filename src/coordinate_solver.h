#ifndef BBSSL_COORDINATE_SOLVER_H
#define BBSSL_COORDINATE_SOLVER_H

#include <algorithm>
#include <cmath>
#include <limits>

namespace bbssl {

inline double logistic(double x) {
  if (x >= 0.0) return 1.0 / (1.0 + std::exp(-x));
  const double e = std::exp(x);
  return e / (1.0 + e);
}

inline double softplus(double x) {
  return std::max(x, 0.0) + std::log1p(std::exp(-std::abs(x)));
}

// Constants shared by every coordinate and bootstrap draw's inner iterations.
struct Prior {
  const double lambda0, lambda1, delta, log_odds, q0, log_normalizer;

  Prior(double spike, double slab, double theta)
      : lambda0(spike), lambda1(slab), delta(spike - slab),
        log_odds(std::log1p(-theta) - std::log(theta) +
                 std::log(spike) - std::log(slab)),
        q0(logistic(log_odds)), log_normalizer(softplus(log_odds)) {}

  double spike_probability(double t) const {
    return logistic(log_odds - delta * t);
  }

  // Negative log-prior difference relative to t = 0, excluding lambda1*t.
  double penalty_difference(double t) const {
    const double u = delta * t;
    if (u < 1.0) return -std::log1p(q0 * std::expm1(-u));
    const double a = log_odds - u;
    if (a >= 0.0) {
      return u + std::log1p(std::exp(-log_odds)) - std::log1p(std::exp(-a));
    }
    return log_normalizer - softplus(a);
  }
};

// For t = |beta - mu|, the best direction is sign(c - A*mu).
// Up to a constant, the objective is
//   A*t^2/2 - d*t + lambda1*t + softplus(L) - softplus(L - delta*t),
// where d = |c - A*mu| and L is the log prior spike/slab density ratio at mu.
// Its derivative has at most two turning points, calculated once per draw.
class CoordinateSolver {
  double A_, first_end_, last_start_, root_tol_;
  bool convex_;

  double derivative(double t, double h, const Prior& prior) const {
    return (A_ * t - h) + prior.delta * prior.spike_probability(t);
  }

  // Minimize on an interval where the derivative is increasing. A safeguarded
  // Newton step accelerates the search; bisection keeps the root bracketed.
  double increasing_min(double lo, double hi, double h, const Prior& prior) const {
    if (hi <= lo || derivative(lo, h, prior) >= 0.0) return lo;
    if (derivative(hi, h, prior) <= 0.0) return hi;
    double t = hi;
    for (int k = 0; k < 128; ++k) {
      const double q = prior.spike_probability(t);
      const double f = (A_ * t - h) + prior.delta * q;
      if (f == 0.0) return t;
      if (f > 0.0) hi = t;
      else lo = t;
      const double eps = root_tol_ * (1.0 + std::abs(t));
      if (hi - lo <= eps) return lo + (hi - lo) / 2.0;
      const double slope = A_ - (prior.delta * q) * (prior.delta * (1.0 - q));
      double next = lo + (hi - lo) / 2.0;
      if (slope > 0.0 && std::isfinite(slope)) {
        const double step = f / slope;
        if (std::abs(step) <= eps) return t;
        const double proposed = t - step;
        // Reject steps that leave the bracket. Periodic bisection guarantees
        // progress even for unusually flat derivatives near a turning point.
        if (k % 8 != 7 && proposed > lo && proposed < hi) next = proposed;
      }
      t = next;
    }
    return lo + (hi - lo) / 2.0;
  }

  double objective(double t, double h, const Prior& prior) const {
    return t * (0.5 * A_ * t - h) + prior.penalty_difference(t);
  }

 public:
  CoordinateSolver(double A, const Prior& prior, double tol)
      : A_(A), first_end_(0.0), last_start_(0.0),
        root_tol_(std::max(4.0 * std::numeric_limits<double>::epsilon(),
                           std::min(1e-10, tol * 0.01))), convex_(true) {
    if (A <= 0.0 || !std::isfinite(A)) return;
    // Curvature = A - delta^2*q*(1-q). If it can be negative, its two
    // zeros separate the increasing, decreasing, and increasing pieces.
    const double ratio = std::sqrt(A) / prior.delta;
    if (ratio >= 0.5) return;
    convex_ = false;
    const double q_hi = 0.5 * (1.0 + std::sqrt(1.0 - 4.0 * ratio * ratio));
    // q_lo = (A/delta^2)/q_hi; logit(q_lo) is evaluated without cancellation.
    const double logit_lo = std::log(A) - 2.0 * std::log(prior.delta) -
                            2.0 * std::log(q_hi);
    first_end_ = (prior.log_odds + logit_lo) / prior.delta;
    last_start_ = (prior.log_odds - logit_lo) / prior.delta;
  }

  double minimize(double centered_score, double mu, const Prior& prior) const {
    if (A_ <= 0.0) return mu;
    const double d = std::abs(centered_score);
    // The effective penalty is always at least lambda1.
    if (d <= prior.lambda1) return mu;
    const double h = d - prior.lambda1;
    const double lo = std::max(0.0, (d - prior.lambda0) / A_);
    const double hi = h / A_;
    if (!std::isfinite(hi) || !std::isfinite(d)) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    double t = 0.0;
    // The score is negative before lo and positive after hi. Outside the
    // concave region the objective is convex and needs only one root search.
    if (convex_ || first_end_ >= hi || last_start_ <= lo) {
      t = increasing_min(lo, hi, h, prior);
    } else {
      // A concave interval has no interior minimum. Compare the minima of
      // the two convex pieces with the cusp and the right endpoint.
      double best = 0.0;
      auto consider = [&](double candidate) {
        const double value = objective(candidate, h, prior);
        if (value < best) {
          t = candidate;
          best = value;
        }
      };
      if (first_end_ >= lo) {
        consider(increasing_min(lo, std::min(hi, first_end_), h, prior));
      } else {
        consider(lo);
      }
      if (last_start_ <= hi) {
        consider(increasing_min(std::max(lo, last_start_), hi, h, prior));
      } else {
        consider(hi);
      }
    }
    return mu + std::copysign(t, centered_score);
  }
};

}  // namespace bbssl

#endif
