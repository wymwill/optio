#pragma once
// Implied volatility: the sigma at which bs_price(c, sigma) equals an observed market price.
//
// Algorithm: safeguarded Newton-Raphson.
//   * The BS price is strictly increasing in sigma (vega > 0), so a root is unique and a
//     bracket [lo, hi] with price(lo) < target < price(hi) always contains it.
//   * Each step tries Newton (sigma -= (price - target) / vega). If that step leaves the
//     bracket, or vega is too small to trust (deep in/out of the money), it bisects instead.
//   * Every evaluation shrinks the bracket, so the solver can never diverge: worst case it is
//     bisection, best case Newton's quadratic convergence.
//   * The starting guess is the Corrado Miller (1996) approximation, so most solves need 3 or 4
//     price evaluations. `iterations` counts every one of them.

#include "optio/types.hpp"

namespace optio {

enum class IvStatus {
  Ok,
  InvalidInput,     ///< contract fails is_valid(), expiry == 0, price not finite, or bad options
  BelowIntrinsic,   ///< price <= lower no-arbitrage bound: no sigma >= 0 produces it
  AboveUpperBound,  ///< price >= upper no-arbitrage bound: would need infinite sigma
  NoConvergence,    ///< hit max_iterations (should not happen with default settings)
};

struct IvResult {
  IvStatus status = IvStatus::InvalidInput;
  double sigma = 0.0;  ///< valid only when status == Ok
  int iterations = 0;  ///< price evaluations used
};

/// Valid options: sigma_max finite and > 0, both tolerances >= 0, max_iterations >= 1.
/// Anything else makes implied_vol return InvalidInput.
struct IvOptions {
  double price_tolerance = 1e-10;  ///< stop when |model price - target| <= this
  double sigma_tolerance = 1e-12;  ///< or when the bracket is narrower than this
  double sigma_max = 10.0;         ///< 1000% vol: upper end of the initial bracket
  int max_iterations = 100;
};

/// Never crashes and never returns NaN, for any input. sigma is 0 unless status is Ok.
[[nodiscard]] IvResult implied_vol(const Contract& c, double market_price,
                                   const IvOptions& options = {}) noexcept;

[[nodiscard]] const char* to_string(IvStatus status) noexcept;

}  // namespace optio
