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

/// Precondition: is_valid(c), sigma > 0, expiry > 0, steps >= 1, and the tree must be
/// arbitrage-free (0 < p < 1), which holds when sigma sqrt(dt) > |r - q| dt. Returns NaN if not.
/// O(steps^2) time, O(steps) memory.
[[nodiscard]] double binomial_price(const Contract& c, double sigma, int steps,
                                    Exercise exercise) noexcept;

}  // namespace optio
