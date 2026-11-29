#pragma once
// Inputs shared by every pricer. All rates and volatilities are annualised and continuously
// compounded; time is in years (e.g. 30 calendar days = 30.0 / 365.0).

namespace optio {

enum class OptionType { Call, Put };

/// One European or American vanilla option plus the market it is priced in.
struct Contract {
  OptionType type = OptionType::Call;
  double spot = 0.0;      ///< S: current price of the underlying, > 0
  double strike = 0.0;    ///< K: exercise price, > 0
  double expiry = 0.0;    ///< T: time to expiry in years, >= 0
  double rate = 0.0;      ///< r: risk-free rate (0.05 = 5%)
  double dividend = 0.0;  ///< q: continuous dividend yield (0.02 = 2%)
};

// The input domain. Far wider than any real market, and narrow enough that every intermediate
// the pricers compute stays a finite double: |qT| and |rT| are at most 500, so S e^{-qT} and
// K e^{-rT} lie between 1e-268 and 1e268, and ln(S / K) is finite. Inside it no pricer returns
// NaN (tests/robustness_test.cpp checks this with randomized hostile inputs).
inline constexpr double kMinPrice = 1e-50;   ///< smallest spot and strike
inline constexpr double kMaxPrice = 1e50;    ///< largest spot and strike
inline constexpr double kMaxRate = 5.0;      ///< largest |rate| and |dividend| (500% a year)
inline constexpr double kMaxExpiry = 100.0;  ///< longest expiry, in years

/// True iff kMinPrice <= spot, strike <= kMaxPrice, 0 <= expiry <= kMaxExpiry and
/// |rate|, |dividend| <= kMaxRate. NaN and infinities fail every one of these comparisons.
[[nodiscard]] bool is_valid(const Contract& c) noexcept;

}  // namespace optio
