#include "optio/binomial.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace optio {

double binomial_price(const Contract& c, double sigma, int steps, Exercise exercise) noexcept {
  constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
  if (!is_valid(c) || !(sigma > 0.0) || !(c.expiry > 0.0) || steps < 1 ||
      steps > kMaxBinomialSteps) {
    return kNaN;
  }

  const double dt = c.expiry / steps;
  const double move = sigma * std::sqrt(dt);  // ln u
  // Spot at the node with j up moves after n steps is S u^(2j - n) = e^{ln S + (2j - n) ln u}.
  // Computing it in log space means u^j can never overflow while d^(n-j) underflows (inf * 0).
  // The check keeps the outermost nodes, and values discounted at a negative rate, finite.
  const double log_s = std::log(c.spot);
  const double width = move * steps;
  if (!(log_s + width + std::max(-c.rate, 0.0) * c.expiry <= 700.0 && log_s - width >= -700.0)) {
    return kNaN;
  }
  const double u = std::exp(move);
  const double d = 1.0 / u;
  const double p = (std::exp((c.rate - c.dividend) * dt) - d) / (u - d);
  if (!(p > 0.0 && p < 1.0)) return kNaN;  // the tree would allow arbitrage
  const double disc = std::exp(-c.rate * dt);
  const double disc_up = disc * p;
  const double disc_down = disc * (1.0 - p);
  const bool call = c.type == OptionType::Call;
  const bool american = exercise == Exercise::American;
  const auto payoff = [&](double spot) {
    return std::max(call ? spot - c.strike : c.strike - spot, 0.0);
  };

  // values[j] = option value at the node with j up-moves. Start at expiry.
  const auto n = static_cast<std::size_t>(steps);
  std::vector<double> values(n + 1);
  for (std::size_t j = 0; j <= n; ++j) {
    const double ups = 2.0 * static_cast<double>(j) - static_cast<double>(n);
    values[j] = payoff(std::exp(log_s + ups * move));
  }
  // Roll back one time step at a time, overwriting in place.
  for (std::size_t step = n; step-- > 0;) {
    // Spot at node (step, 0) is S d^step; moving up one node multiplies by u / d = u^2.
    double spot = std::exp(log_s - static_cast<double>(step) * move);
    const double u2 = u * u;
    for (std::size_t j = 0; j <= step; ++j) {
      double v = disc_up * values[j + 1] + disc_down * values[j];
      if (american) v = std::max(v, payoff(spot));
      values[j] = v;
      spot *= u2;
    }
  }
  return values[0];
}

}  // namespace optio
