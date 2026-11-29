#include "optio/batch.hpp"

#include <algorithm>
#include <cmath>

#include "optio/fast_math.hpp"

namespace optio {

void bs_price_batch(const ContractBatch& in, std::span<double> out) noexcept {
  const std::size_t n = out.size();
  const OptionType* __restrict__ type = in.type.data();
  const double* __restrict__ spot = in.spot.data();
  const double* __restrict__ strike = in.strike.data();
  const double* __restrict__ expiry = in.expiry.data();
  const double* __restrict__ rate = in.rate.data();
  const double* __restrict__ dividend = in.dividend.data();
  const double* __restrict__ sigma = in.sigma.data();
  double* __restrict__ result = out.data();

  for (std::size_t i = 0; i < n; ++i) {
    const double t = expiry[i];
    const double s = spot[i] * fast::exp(-dividend[i] * t);  // S e^{-qT}
    const double k = strike[i] * fast::exp(-rate[i] * t);    // K e^{-rT}
    // w = +1 for a call, -1 for a put. Both payoffs are w (S' N(w d1) - K' N(w d2)), which is
    // the scalar formula exactly, because negating a double is exact.
    const double w = type[i] == OptionType::Call ? 1.0 : -1.0;
    const double vol_sqrt_t = sigma[i] * std::sqrt(t);
    const bool degenerate = !(vol_sqrt_t > 0.0);
    const double denom = degenerate ? 1.0 : vol_sqrt_t;  // keep the unused lane finite
    // Same d1 and d2 as bs_price_and_greeks, which avoids sigma^2 (see black_scholes.cpp).
    const double m = (fast::log(spot[i] / strike[i]) + (rate[i] - dividend[i]) * t) / denom;
    const double half = 0.5 * vol_sqrt_t;
    const double d1 = m + half;
    const double d2 = m - half;
    const double diffusion = w * (s * fast::norm_cdf(w * d1) - k * fast::norm_cdf(w * d2));
    const double intrinsic = w * (s - k);
    result[i] = std::max(degenerate ? intrinsic : diffusion, 0.0);
  }
}

}  // namespace optio
