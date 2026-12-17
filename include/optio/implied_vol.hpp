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

#include <span>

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

/// Views over the inputs of implied_vol_batch, one span per field. Every span must have the same
/// length as the output.
struct IvBatch {
  std::span<const OptionType> type;
  std::span<const double> spot;
  std::span<const double> strike;
  std::span<const double> expiry;
  std::span<const double> rate;
  std::span<const double> dividend;
  std::span<const double> price;  ///< the market price to invert
};

/// out[i] = implied_vol(contract i, price[i], options), solved many at a time.
///
/// Same algorithm, bracket, starting guess, stopping rules and statuses as implied_vol. The
/// contracts are taken in blocks, and the safeguarded Newton step runs on every unfinished
/// contract of a block in lockstep. Each step is one branch free pass over the block in which
/// per lane masks choose between Newton and bisection and mark the lanes that have converged,
/// so the compiler can vectorize it. After each step the unfinished lanes are packed to the
/// front of the block, so a lane that needs 16 evaluations does not make its neighbours run 16.
///
/// Inside the step the price and vega come from the fast exp and N in fast_math.hpp, which agree
/// with the scalar price to about 1e-14 times spot. Everything the scalar solver computes once
/// per contract (validation, bounds, discount factors, ln(S/K), the starting guess) uses the
/// same standard library calls as the scalar solver, so every status decided before the
/// iteration is identical. After it, sigma agrees with the scalar result to within the price
/// tolerance plus that 1e-14 times spot, divided by vega. On the benchmark set and the test grid
/// the status and the evaluation count equal the scalar solver's on every row
/// (tests/implied_vol_batch_test.cpp and optio_bench check it).
///
/// Any input is allowed, as for implied_vol: an invalid row gets InvalidInput, never NaN.
/// Precondition: every span has out.size() elements. No allocation.
void implied_vol_batch(const IvBatch& in, std::span<IvResult> out,
                       const IvOptions& options = {}) noexcept;

/// The implied vol of an AMERICAN option: the sigma at which
/// binomial_price(c, sigma, steps, Exercise::American, Tree::LeisenReimer) equals market_price.
///
/// The tree has no closed form vega, so the step is a secant through the last two evaluations
/// instead of Newton, with the safeguards of implied_vol around it:
///   * A bracket [lo, hi] starts at [0, sigma_max]. Each evaluation moves one end onto sigma,
///     so the bracket shrinks with every evaluation and the solver cannot diverge.
///   * A step that leaves the bracket, or a secant slope that is not positive, becomes a
///     bisection. Before there are two evaluations the slope is the Black Scholes vega.
///   * It stops when |tree price - target| <= price_tolerance, or when the bracket is narrower
///     than sigma_tolerance. `iterations` counts every tree evaluation.
///   * The starting guess is the European implied vol of the same price, one call to
///     implied_vol that is not counted in `iterations`. An American price is at least the
///     European price, so that guess lies at or a little above the root.
///
/// Statuses:
///   * InvalidInput as for implied_vol, or steps outside [1, kMaxBinomialSteps], or the tree
///     could not be built at any sigma the solver tried
///   * BelowIntrinsic when market_price <= max(immediate exercise value, European lower bound),
///     or when the tree price stays above the target down to the bottom of the bracket
///   * AboveUpperBound when market_price >= the American upper bound (S max(1, e^{-qT}) for a
///     call, K max(1, e^{-rT}) for a put), or when the root lies above sigma_max
///   * Ok only when the root is bracketed by two tree evaluations, one on each side, or one
///     evaluation hits the price within price_tolerance
///
/// Where binomial_price returns NaN because the tree cannot be built at sigma, the solver takes
/// sigma to lie below the root when |ln(S/K) + (r - q)T| >= v^2 / 2 with v = sigma sqrt(T), the
/// side where moneyness and not vol sets the price, and above the root otherwise.
///
/// Even steps are raised by one, as binomial_price does. Each evaluation costs O(steps^2) and
/// allocates one array of steps + 1 doubles inside binomial_price. Never NaN, never throws.
[[nodiscard]] IvResult american_implied_vol(const Contract& c, double market_price, int steps,
                                            const IvOptions& options = {}) noexcept;

[[nodiscard]] const char* to_string(IvStatus status) noexcept;

}  // namespace optio
