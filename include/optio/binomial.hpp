#pragma once
// Cox-Ross-Rubinstein binomial tree. Prices AMERICAN options (early exercise allowed), which
// have no closed form, and European options as a cross-check against Black-Scholes.
//
//   dt = T / steps,  u = e^{sigma sqrt(dt)},  d = 1 / u,  p = (e^{(r - q) dt} - d) / (u - d)
//
// Values are rolled back from expiry: V = e^{-r dt} (p V_up + (1 - p) V_down), and for an
// American option V = max(V, intrinsic) at every node. Error versus the true price shrinks
// roughly like 1 / steps (with an odd/even oscillation).

#include "optio/types.hpp"

namespace optio {

enum class Exercise { European, American };

/// Upper limit on steps. 100,000 steps is about 5e9 node updates, several seconds of work.
inline constexpr int kMaxBinomialSteps = 100'000;

/// Returns NaN unless all of these hold:
///   * is_valid(c), sigma > 0, expiry > 0 and 1 <= steps <= kMaxBinomialSteps
///   * the tree is arbitrage-free (0 < p < 1), which holds when sigma sqrt(dt) > |r - q| dt
///   * every node and value fits in a double: with w = sigma sqrt(T steps), the log of the
///     widest node, ln S + w + max(-r, 0) T <= 700 and ln S - w >= -700
/// Otherwise the result is finite and >= 0. O(steps^2) time, O(steps) memory.
[[nodiscard]] double binomial_price(const Contract& c, double sigma, int steps,
                                    Exercise exercise) noexcept;

}  // namespace optio
