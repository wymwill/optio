#pragma once
// Standard normal distribution helpers.

#include <cmath>
#include <numbers>

namespace optio {

/// Density n(x) = exp(-x^2 / 2) / sqrt(2 pi).
[[nodiscard]] inline double norm_pdf(double x) noexcept {
  return std::exp(-0.5 * x * x) * (std::numbers::inv_sqrtpi / std::numbers::sqrt2);
}

/// Cumulative N(x). Written with erfc, not 1 + erf, so deep tails keep full relative precision
/// (1 + erf(x) cancels catastrophically for very negative x).
[[nodiscard]] inline double norm_cdf(double x) noexcept {
  return 0.5 * std::erfc(-x / std::numbers::sqrt2);
}

}  // namespace optio
