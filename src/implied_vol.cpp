#include "optio/implied_vol.hpp"

#include <cmath>
#include <numbers>

#include "optio/black_scholes.hpp"

namespace optio {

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
  if (!is_valid(c) || c.expiry <= 0.0 || !std::isfinite(market_price)) return result;

  const PriceBounds bounds = bs_bounds(c);
  if (market_price <= bounds.lower) {
    result.status = IvStatus::BelowIntrinsic;
    return result;
  }
  if (market_price >= bounds.upper) {
    result.status = IvStatus::AboveUpperBound;
    return result;
  }

  // Bracket: price(lo) < target always holds (lo -> lower bound). If price(hi) is still below
  // the target the vol is above sigma_max; treat that as above the usable range.
  double lo = 0.0;
  double hi = o.sigma_max;
  if (bs_price(c, hi) < market_price) {
    result.status = IvStatus::AboveUpperBound;
    result.iterations = 1;
    return result;
  }

  // Starting guess: Brenner-Subrahmanyam, exact for an at-the-money-forward option:
  //   C ~= 0.4 * S e^{-qT} * sigma * sqrt(T)  ->  sigma ~= sqrt(2 pi / T) * C / (S e^{-qT}).
  // Clamped into the bracket; any guess works, a good one saves iterations.
  const double forward_spot = c.spot * std::exp(-c.dividend * c.expiry);
  double sigma = std::sqrt(2.0 * std::numbers::pi / c.expiry) * market_price / forward_spot;
  if (!(sigma > lo && sigma < hi)) sigma = 0.5 * (lo + hi);

  for (int i = 1; i <= o.max_iterations; ++i) {
    const PriceAndGreeks pg = bs_price_and_greeks(c, sigma);
    result.iterations = i;
    const double diff = pg.price - market_price;
    if (std::fabs(diff) <= o.price_tolerance) {
      result.status = IvStatus::Ok;
      result.sigma = sigma;
      return result;
    }
    // Price is increasing in sigma, so the sign of diff says which side the root is on.
    if (diff > 0.0) {
      hi = sigma;
    } else {
      lo = sigma;
    }
    if (hi - lo <= o.sigma_tolerance) {
      result.status = IvStatus::Ok;
      result.sigma = 0.5 * (lo + hi);
      return result;
    }
    const double vega = pg.greeks.vega;
    const double newton = vega > 1e-12 ? sigma - diff / vega : lo - 1.0;  // force bisection
    sigma = (newton > lo && newton < hi) ? newton : 0.5 * (lo + hi);
  }
  result.status = IvStatus::NoConvergence;
  return result;
}

}  // namespace optio
