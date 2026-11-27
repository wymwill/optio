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

/// True iff spot and strike are positive and expiry is non-negative and every field is finite.
[[nodiscard]] bool is_valid(const Contract& c) noexcept;

}  // namespace optio
