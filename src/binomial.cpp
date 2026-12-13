#include "optio/binomial.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <limits>
#include <vector>

namespace optio {
namespace {

// One step of a tree: the log of the up and down moves and the risk neutral up probability.
// A NaN p marks a tree that cannot be built.
struct Step {
  double log_up;
  double log_down;
  double p;
};

Step cox_ross_rubinstein(const Contract& c, double sigma, double dt) noexcept {
  const double move = sigma * std::sqrt(dt);  // ln u
  const double u = std::exp(move);
  const double d = 1.0 / u;
  const double p = (std::exp((c.rate - c.dividend) * dt) - d) / (u - d);
  return {move, -move, p};
}

// Peizer-Pratt method 2 inversion for an n step tree, n odd. -expm1 keeps 1 - e^{-x} accurate
// when z is near 0, where p is near 1/2.
double peizer_pratt(double z, double n) noexcept {
  const double a = z / (n + 1.0 / 3.0 + 0.1 / (n + 1.0));
  return 0.5 + std::copysign(0.5 * std::sqrt(-std::expm1(-a * a * (n + 1.0 / 6.0))), z);
}

Step leisen_reimer(const Contract& c, double sigma, int steps, double dt) noexcept {
  // d1 and d2 written as m +- v/2 without sigma squared, as in black_scholes.cpp.
  const double v = sigma * std::sqrt(c.expiry);
  const double m = (std::log(c.spot) - std::log(c.strike) + (c.rate - c.dividend) * c.expiry) / v;
  const double n = static_cast<double>(steps);
  const double p = peizer_pratt(m - 0.5 * v, n);       // h(d2)
  const double p_star = peizer_pratt(m + 0.5 * v, n);  // h(d1)
  const double drift = (c.rate - c.dividend) * dt;
  // u = e^{drift} p' / p and d = e^{drift} (1 - p') / (1 - p), taken in log space. Outside
  // (0, 1) the logs are NaN or infinite, which the caller rejects through p and the range.
  return {drift + std::log(p_star) - std::log(p), drift + std::log1p(-p_star) - std::log1p(-p),
          p_star > 0.0 && p_star < 1.0 ? p : std::numeric_limits<double>::quiet_NaN()};
}

}  // namespace

double binomial_price(const Contract& c, double sigma, int steps, Exercise exercise,
                      Tree tree) noexcept {
  constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
  if (!is_valid(c) || !(sigma > 0.0) || !(c.expiry > 0.0) || steps < 1 ||
      steps > kMaxBinomialSteps) {
    return kNaN;
  }
  const bool leisen_reimer_tree = tree == Tree::LeisenReimer;
  if (leisen_reimer_tree && steps % 2 == 0) ++steps;  // Peizer-Pratt needs an odd count

  const double dt = c.expiry / steps;
  const Step s =
      leisen_reimer_tree ? leisen_reimer(c, sigma, steps, dt) : cox_ross_rubinstein(c, sigma, dt);
  if (!(s.p > 0.0 && s.p < 1.0)) return kNaN;  // the tree would allow arbitrage
  // Spot at the node with j up moves after i steps is e^{ln S + j ln u + (i - j) ln d}.
  // Computing it in log space means u^j can never overflow while d^(i-j) underflows (inf * 0).
  // The check keeps the outermost nodes, and values discounted at a negative rate, finite.
  const double log_s = std::log(c.spot);
  const double n_steps = static_cast<double>(steps);
  const double highest = log_s + std::max({n_steps * s.log_up, n_steps * s.log_down, 0.0});
  const double lowest = log_s + std::min({n_steps * s.log_up, n_steps * s.log_down, 0.0});
  if (!(highest + std::max(-c.rate, 0.0) * c.expiry <= 700.0 && lowest >= -700.0)) {
    return kNaN;
  }
  const double disc = std::exp(-c.rate * dt);
  const double disc_up = disc * s.p;
  const double disc_down = disc * (1.0 - s.p);
  const double up_over_down = std::exp(s.log_up - s.log_down);
  const bool call = c.type == OptionType::Call;
  const bool american = exercise == Exercise::American;
  const auto payoff = [&](double spot) {
    return std::max(call ? spot - c.strike : c.strike - spot, 0.0);
  };

  // values[j] = option value at the node with j up-moves. Start at expiry.
  const auto n = static_cast<std::size_t>(steps);
  std::vector<double> values(n + 1);
  for (std::size_t j = 0; j <= n; ++j) {
    const double ups = static_cast<double>(j);
    values[j] = payoff(std::exp(log_s + ups * s.log_up + (n_steps - ups) * s.log_down));
  }
  // Roll back one time step at a time, overwriting in place.
  for (std::size_t step = n; step-- > 0;) {
    // Spot at node (step, 0) is S d^step. Moving up one node multiplies it by u / d.
    double spot = std::exp(log_s + static_cast<double>(step) * s.log_down);
    for (std::size_t j = 0; j <= step; ++j) {
      double v = disc_up * values[j + 1] + disc_down * values[j];
      if (american) v = std::max(v, payoff(spot));
      values[j] = v;
      spot *= up_over_down;
    }
  }
  return values[0];
}

}  // namespace optio
