#include "optio/implied_vol.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

#include "optio/black_scholes.hpp"

namespace optio {

namespace {

// Corrado and Miller (1996) closed form approximation of implied volatility, applied to the
// forward adjusted inputs S' = S e^{-qT} and X = K e^{-rT}:
//
//   sigma sqrt(T) ~= sqrt(2 pi) / (S' + X) * [ C - (S' - X) / 2
//                                             + sqrt((C - (S' - X) / 2)^2 - (S' - X)^2 / pi) ]
//
// It extends Brenner and Subrahmanyam (exact only at the money) to strikes away from the money.
// Puts are converted to calls with put call parity first. If the square root's argument is
// negative (deep in or out of the money) it is clamped to zero: the guess is then rougher, but
// the safeguarded iteration still converges from it.
double initial_guess(const Contract& c, double market_price) noexcept {
  const double s = c.spot * std::exp(-c.dividend * c.expiry);
  const double x = c.strike * std::exp(-c.rate * c.expiry);
  const double call = c.type == OptionType::Call ? market_price : market_price + s - x;
  const double half_gap = 0.5 * (s - x);
  const double a = call - half_gap;
  const double disc = std::max(a * a - (s - x) * (s - x) / std::numbers::pi, 0.0);
  const double total_vol = std::sqrt(2.0 * std::numbers::pi) / (s + x) * (a + std::sqrt(disc));
  return total_vol / std::sqrt(c.expiry);
}

}  // namespace

const char* to_string(IvStatus status) noexcept {
  switch (status) {
    case IvStatus::Ok:
      return "ok";
    case IvStatus::InvalidInput:
      return "invalid input";
    case IvStatus::BelowIntrinsic:
      return "price at or below the no arbitrage lower bound";
    case IvStatus::AboveUpperBound:
      return "price at or above the no arbitrage upper bound";
    case IvStatus::NoConvergence:
      return "did not converge";
  }
  return "unknown";
}

IvResult implied_vol(const Contract& c, double market_price, const IvOptions& o) noexcept {
  IvResult result;
  // A converged sigma pinned at the top of the bracket means the true root is above sigma_max.
  const auto finish = [&o](double sigma, IvResult& r) {
    r.status = sigma >= o.sigma_max * (1.0 - 1e-9) ? IvStatus::AboveUpperBound : IvStatus::Ok;
    r.sigma = r.status == IvStatus::Ok ? sigma : 0.0;
    return r;
  };
  // Comparisons are written so that NaN options fail them.
  const bool options_ok = o.sigma_max > 0.0 && o.sigma_max <= std::numeric_limits<double>::max() &&
                          o.price_tolerance >= 0.0 && o.sigma_tolerance >= 0.0 &&
                          o.max_iterations >= 1;
  if (!is_valid(c) || c.expiry <= 0.0 || !std::isfinite(market_price) || !options_ok) {
    return result;
  }

  const PriceBounds bounds = bs_bounds(c);
  if (market_price <= bounds.lower) {
    result.status = IvStatus::BelowIntrinsic;
    return result;
  }
  if (market_price >= bounds.upper) {
    result.status = IvStatus::AboveUpperBound;
    return result;
  }

  // Bracket [0, sigma_max]. price(0) is the lower bound, which is below the target. The upper
  // end is not evaluated up front: if the root lies above sigma_max the iteration converges onto
  // sigma_max and is reported as AboveUpperBound below, which saves one evaluation per solve.
  double lo = 0.0;
  double hi = o.sigma_max;
  double sigma = initial_guess(c, market_price);
  if (!(sigma > lo && sigma < hi)) sigma = 0.5 * (lo + hi);

  for (int i = 1; i <= o.max_iterations; ++i) {
    const PriceAndGreeks pg = bs_price_and_greeks(c, sigma);
    result.iterations = i;
    const double diff = pg.price - market_price;
    if (std::fabs(diff) <= o.price_tolerance) return finish(sigma, result);
    // Price is increasing in sigma, so the sign of diff says which side the root is on.
    if (diff > 0.0) {
      hi = sigma;
    } else {
      lo = sigma;
    }
    if (hi - lo <= o.sigma_tolerance) return finish(0.5 * (lo + hi), result);
    const double vega = pg.greeks.vega;
    const double newton = vega > 1e-12 ? sigma - diff / vega : lo - 1.0;  // force bisection
    sigma = (newton > lo && newton < hi) ? newton : 0.5 * (lo + hi);
  }
  result.status = IvStatus::NoConvergence;
  return result;
}

}  // namespace optio
