#pragma once
// exp, log and the normal CDF written as straight line arithmetic, so a loop that calls them
// can be vectorized. The standard library versions are opaque calls and block SIMD.
//
// Used by the batch pricer only. The scalar pricer keeps the exact std:: functions.
// Accuracy is measured in tests/fast_math_test.cpp against the std:: versions.

#include <bit>
#include <cstdint>
#include <numbers>

namespace optio::fast {

namespace detail {

// Adding then subtracting 1.5 * 2^52 rounds a double to the nearest integer without a call,
// for |x| < 2^51. Written out because std::nearbyint is not vectorized everywhere.
inline constexpr double kShifter = 0x1.8p52;

}  // namespace detail

/// e^x with a relative error below 2e-16 for x in [-708, 709]. Inputs outside that range are
/// clamped to it, so the result never overflows to infinity or underflows to a denormal.
/// NaN returns NaN.
///
/// Method: write x = k ln2 + r with |r| <= ln2 / 2, so e^x = 2^k e^r. The split of ln2 into a
/// high and a low part (Cody and Waite) keeps r exact to double precision. e^r is a degree 13
/// Taylor polynomial, and 2^k is built directly in the exponent bits. There is no conversion
/// from double to integer, which would be undefined behavior for NaN.
inline double exp(double x) noexcept {
  x = x < -708.0 ? -708.0 : x;
  x = x > 709.0 ? 709.0 : x;
  constexpr double ln2_hi = 0x1.62e42fefa3800p-1;
  constexpr double ln2_lo = 0x1.ef35793c76730p-45;
  // shifted = 1.5 * 2^52 + k exactly, where k = round(x log2(e)). Its low mantissa bits hold
  // 2^51 + k, so the low 12 bits of its pattern plus 1023 are k + 1023 (2^51 vanishes modulo
  // 2^12): the biased exponent of 2^k. Shifting left by 52 drops every other bit.
  const double shifted = x * std::numbers::log2e + detail::kShifter;
  const double k = shifted - detail::kShifter;
  const double r = (x - k * ln2_hi) - k * ln2_lo;
  double p = 1.0 / 6227020800.0;  // 1 / 13!
  p = p * r + 1.0 / 479001600.0;
  p = p * r + 1.0 / 39916800.0;
  p = p * r + 1.0 / 3628800.0;
  p = p * r + 1.0 / 362880.0;
  p = p * r + 1.0 / 40320.0;
  p = p * r + 1.0 / 5040.0;
  p = p * r + 1.0 / 720.0;
  p = p * r + 1.0 / 120.0;
  p = p * r + 1.0 / 24.0;
  p = p * r + 1.0 / 6.0;
  p = p * r + 0.5;
  p = p * r + 1.0;
  p = p * r + 1.0;
  const std::uint64_t biased = (std::bit_cast<std::uint64_t>(shifted) + 1023) << 52;
  return p * std::bit_cast<double>(biased);
}

/// Natural log with a relative error below 2e-16. Precondition: x is positive, finite and not
/// denormal (true for spot / strike of any valid contract).
///
/// Method: split x = 2^e m with m in [sqrt(1/2), sqrt(2)), then log m = 2 atanh(s) with
/// s = (m - 1) / (m + 1), |s| <= 0.172, summed as an odd series in s up to s^23.
inline double log(double x) noexcept {
  const auto bits = std::bit_cast<std::uint64_t>(x);
  double e = static_cast<double>(static_cast<std::int64_t>(bits >> 52) - 1023);
  double m = std::bit_cast<double>((bits & 0x000FFFFFFFFFFFFFULL) | 0x3FF0000000000000ULL);
  const bool high = m > std::numbers::sqrt2;
  m = high ? 0.5 * m : m;
  e = high ? e + 1.0 : e;
  const double s = (m - 1.0) / (m + 1.0);
  const double s2 = s * s;
  double p = 1.0 / 23.0;
  p = p * s2 + 1.0 / 21.0;
  p = p * s2 + 1.0 / 19.0;
  p = p * s2 + 1.0 / 17.0;
  p = p * s2 + 1.0 / 15.0;
  p = p * s2 + 1.0 / 13.0;
  p = p * s2 + 1.0 / 11.0;
  p = p * s2 + 1.0 / 9.0;
  p = p * s2 + 1.0 / 7.0;
  p = p * s2 + 1.0 / 5.0;
  p = p * s2 + 1.0 / 3.0;
  p = p * s2 + 1.0;
  constexpr double ln2_hi = 0x1.62e42fefa3800p-1;
  constexpr double ln2_lo = 0x1.ef35793c76730p-45;
  return e * ln2_hi + (2.0 * s * p + e * ln2_lo);
}

/// Standard normal CDF N(x) with an absolute error below 1e-15 everywhere. The relative error
/// is below 1e-12 for x > -4 and grows to about 1e-8 in the far left tail, where N(x) < 1e-4.
///
/// Method: Hart's (1968) double precision rational approximation, in the form published by
/// Graeme West, "Better approximations to cumulative normal functions" (2005). Both of its
/// branches (|x| below or above 7.07) are computed and one is selected, so there is no branch.
inline double norm_cdf(double x) noexcept {
  double a = x < 0.0 ? -x : x;
  a = a > 37.0 ? 37.0 : a;  // N(-37) is below 1e-299, any larger |x| gives the same result
  const double e = fast::exp(-0.5 * a * a);

  double num = 3.52624965998911e-02;
  num = num * a + 0.700383064443688;
  num = num * a + 6.37396220353165;
  num = num * a + 33.912866078383;
  num = num * a + 112.079291497871;
  num = num * a + 221.213596169931;
  num = num * a + 220.206867912376;
  double den = 8.83883476483184e-02;
  den = den * a + 1.75566716318264;
  den = den * a + 16.064177579207;
  den = den * a + 86.7807322029461;
  den = den * a + 296.564248779674;
  den = den * a + 637.333633378831;
  den = den * a + 793.826512519948;
  den = den * a + 440.413735824752;
  const double near = e * num / den;

  double cf = a + 0.65;  // continued fraction for the far tail
  cf = a + 4.0 / cf;
  cf = a + 3.0 / cf;
  cf = a + 2.0 / cf;
  cf = a + 1.0 / cf;
  const double far = e / cf / 2.506628274631;

  const double tail = a < 7.07106781186547 ? near : far;  // N(-|x|)
  return x > 0.0 ? 1.0 - tail : tail;
}

}  // namespace optio::fast
