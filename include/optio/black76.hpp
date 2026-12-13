#pragma once
// Black 76 closed form for EUROPEAN options on a futures or forward price F.
//
//   d1 = (ln(F/K) + sigma^2 T / 2) / (sigma sqrt(T)),   d2 = d1 - sigma sqrt(T)
//   call = e^{-rT} (F N(d1) - K N(d2))
//   put  = e^{-rT} (K N(-d2) - F N(-d1))
//
// This is Black Scholes Merton with spot F and dividend yield q = r: then S e^{-qT} = F e^{-rT}
// and the drift r - q is exactly zero. The functions below price that equivalent contract with
// bs_price_and_greeks, so the two models share one implementation. Price, delta, gamma, vega
// and theta come out unchanged. Only rho differs, because in Black 76 the forward stays fixed
// when the rate moves, so only the discount factor responds: rho = -T V.

#include "optio/black_scholes.hpp"
#include "optio/types.hpp"

namespace optio {

/// One European option on a futures or forward price, plus the rate it is discounted at.
struct FuturesContract {
  OptionType type = OptionType::Call;
  double forward = 0.0;  ///< F: futures or forward price for delivery at expiry, > 0
  double strike = 0.0;   ///< K: exercise price, > 0
  double expiry = 0.0;   ///< T: time to expiry in years, >= 0
  double rate = 0.0;     ///< r: risk-free rate used to discount the payoff
};

/// The Black Scholes contract with the same price for every sigma: spot F, dividend yield r.
/// Pass it to implied_vol to get the Black 76 implied vol, or to binomial_price for an
/// American option on the futures price (the tree then has zero drift).
[[nodiscard]] constexpr Contract as_black_scholes(const FuturesContract& f) noexcept {
  return {f.type, f.forward, f.strike, f.expiry, f.rate, f.rate};
}

/// True iff is_valid(as_black_scholes(f)): kMinPrice <= forward, strike <= kMaxPrice,
/// 0 <= expiry <= kMaxExpiry and |rate| <= kMaxRate. NaN fails every comparison.
[[nodiscard]] bool is_valid(const FuturesContract& f) noexcept;

/// European price. Precondition: is_valid(f), and sigma is finite and >= 0. Within it the
/// result is finite and lies within b76_bounds(f), for any sigma up to the largest double.
[[nodiscard]] double b76_price(const FuturesContract& f, double sigma) noexcept;

/// European price plus all five Greeks from one evaluation of d1/d2. Units as in Greeks, with
/// the forward in place of spot:
///   delta = dV/dF, gamma = d2V/dF2, vega = dV/dsigma,
///   theta = dV/dt as calendar time passes with F held fixed,
///   rho   = dV/dr with F held fixed, which is exactly -T V.
/// For T == 0 or sigma == 0 the Greeks are those of the deterministic payoff (delta is
/// e^{-rT} or 0, the rest 0), as in bs_price_and_greeks. Same precondition as b76_price, and
/// the same guarantees: no output is NaN, gamma and theta can be infinite.
[[nodiscard]] PriceAndGreeks b76_price_and_greeks(const FuturesContract& f, double sigma) noexcept;

/// No arbitrage bounds, independent of volatility:
///   call: e^{-rT} max(F - K, 0) <= C <= e^{-rT} F
///   put:  e^{-rT} max(K - F, 0) <= P <= e^{-rT} K
[[nodiscard]] PriceBounds b76_bounds(const FuturesContract& f) noexcept;

}  // namespace optio
