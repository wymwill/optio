#pragma once
// Binomial trees. They price AMERICAN options (early exercise allowed), which have no closed
// form, and European options as a cross-check against Black-Scholes. Two trees share one
// rollback and differ only in the up move u, the down move d and the up probability p.
//
// Cox-Ross-Rubinstein (1979), dt = T / steps:
//   u = e^{sigma sqrt(dt)},  d = 1 / u,  p = (e^{(r - q) dt} - d) / (u - d)
// Its error versus the true price shrinks roughly like 1 / steps, with an odd/even oscillation
// because the strike falls at a different place between nodes as steps changes.
//
// Leisen-Reimer (1996), steps odd, with d1 and d2 as in Black-Scholes:
//   p = h(d2),  p' = h(d1),  u = e^{(r - q) dt} p' / p,  d = e^{(r - q) dt} (1 - p') / (1 - p)
// h is the Peizer-Pratt inversion (method 2), which maps a normal quantile z to the binomial
// probability whose CDF at the middle node of an n step tree is about N(z):
//   h(z) = 1/2 + sign(z) sqrt(1/4 - 1/4 exp(-(z / (n + 1/3 + 0.1 / (n + 1)))^2 (n + 1/6)))
// The tree is centred on the strike, so the European error shrinks like 1 / steps^2 with no
// oscillation. p is in (0, 1) by construction, so the tree is always arbitrage-free.
//
// Values are rolled back from expiry: V = e^{-r dt} (p V_up + (1 - p) V_down), and for an
// American option V = max(V, intrinsic) at every node.

#include "optio/types.hpp"

namespace optio {

enum class Exercise { European, American };

enum class Tree { CoxRossRubinstein, LeisenReimer };

/// Upper limit on steps. 100,000 steps is about 5e9 node updates, several seconds of work.
inline constexpr int kMaxBinomialSteps = 100'000;

/// Returns NaN unless all of these hold:
///   * is_valid(c), sigma > 0, expiry > 0 and 1 <= steps <= kMaxBinomialSteps
///   * the tree is arbitrage-free (0 < p < 1). For Cox-Ross-Rubinstein this holds when
///     sigma sqrt(dt) > |r - q| dt. For Leisen-Reimer it needs 0 < h(d1), h(d2) < 1 in double
///     precision, which fails only when |d1| or |d2| exceeds about 6 sqrt(steps)
///   * every node and value fits in a double: with ln u and ln d as above, n = steps,
///     ln S + max(n ln u, n ln d, 0) + max(-r, 0) T <= 700 and
///     ln S + min(n ln u, n ln d, 0) >= -700
/// Otherwise the result is finite and >= 0. Leisen-Reimer needs an odd step count, so an even
/// one is raised by one (steps = 100 prices a 101 step tree). O(steps^2) time, O(steps)
/// memory.
[[nodiscard]] double binomial_price(const Contract& c, double sigma, int steps, Exercise exercise,
                                    Tree tree = Tree::CoxRossRubinstein) noexcept;

}  // namespace optio
