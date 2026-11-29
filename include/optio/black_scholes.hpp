#pragma once
// Black-Scholes-Merton closed form for EUROPEAN options with a continuous dividend yield.
//
//   d1 = (ln(S/K) + (r - q + sigma^2/2) T) / (sigma sqrt(T)),   d2 = d1 - sigma sqrt(T)
//   call = S e^{-qT} N(d1) - K e^{-rT} N(d2)
//   put  = K e^{-rT} N(-d2) - S e^{-qT} N(-d1)
//
// Degenerate inputs (T == 0 or sigma == 0) return the deterministic limit: the discounted
// payoff of the forward, max(S e^{-qT} - K e^{-rT}, 0) for a call.

#include "optio/types.hpp"

namespace optio {

/// Sensitivities of the option price. Units are the raw mathematical derivatives:
struct Greeks {
  double delta = 0.0;  ///< dV/dS
  double gamma = 0.0;  ///< d2V/dS2
  double vega = 0.0;   ///< dV/dsigma, per 1.00 of vol (divide by 100 for "per vol point")
  double theta = 0.0;  ///< dV/dt as calendar time passes, per YEAR (divide by 365 for per day)
  double rho = 0.0;    ///< dV/dr, per 1.00 of rate (divide by 100 for "per 1%")
};

struct PriceAndGreeks {
  double price = 0.0;
  Greeks greeks;
};

/// European price. Precondition: is_valid(c), and sigma is finite and >= 0. Within it the
/// result is finite and lies within bs_bounds(c), for any sigma up to the largest double.
[[nodiscard]] double bs_price(const Contract& c, double sigma) noexcept;

/// European price plus all five Greeks from one evaluation of d1/d2.
/// For T == 0 or sigma == 0 the Greeks are those of the deterministic payoff (delta is
/// e^{-qT} or 0, the rest 0), because the closed forms divide by sigma sqrt(T).
/// Same precondition as bs_price. No output is NaN. Gamma and theta can be infinite when
/// sigma sqrt(T) is so small that the true value is beyond the largest double.
[[nodiscard]] PriceAndGreeks bs_price_and_greeks(const Contract& c, double sigma) noexcept;

/// No-arbitrage bounds for a European price, independent of volatility:
///   call: max(S e^{-qT} - K e^{-rT}, 0) <= C <= S e^{-qT}
///   put:  max(K e^{-rT} - S e^{-qT}, 0) <= P <= K e^{-rT}
/// The lower bound is the sigma -> 0 limit and the upper bound the sigma -> infinity limit.
struct PriceBounds {
  double lower = 0.0;
  double upper = 0.0;
};
[[nodiscard]] PriceBounds bs_bounds(const Contract& c) noexcept;

}  // namespace optio
