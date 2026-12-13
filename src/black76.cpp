#include "optio/black76.hpp"

#include <cmath>

#include "optio/black_scholes.hpp"

namespace optio {

bool is_valid(const FuturesContract& f) noexcept { return is_valid(as_black_scholes(f)); }

PriceBounds b76_bounds(const FuturesContract& f) noexcept { return bs_bounds(as_black_scholes(f)); }

PriceAndGreeks b76_price_and_greeks(const FuturesContract& f, double sigma) noexcept {
  PriceAndGreeks out = bs_price_and_greeks(as_black_scholes(f), sigma);
  // Black Scholes rho moves r with q held fixed. Here q is r and F is fixed, so only the
  // discount factor e^{-rT} responds. The deterministic limit keeps rho at 0 like the rest.
  if (sigma * std::sqrt(f.expiry) > 0.0) out.greeks.rho = -f.expiry * out.price;
  return out;
}

double b76_price(const FuturesContract& f, double sigma) noexcept {
  return bs_price(as_black_scholes(f), sigma);
}

}  // namespace optio
