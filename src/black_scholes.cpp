#include "optio/black_scholes.hpp"

#include <algorithm>
#include <cmath>

#include "optio/normal.hpp"

namespace optio {

bool is_valid(const Contract& c) noexcept {
  return std::isfinite(c.spot) && std::isfinite(c.strike) && std::isfinite(c.expiry) &&
         std::isfinite(c.rate) && std::isfinite(c.dividend) && c.spot > 0.0 && c.strike > 0.0 &&
         c.expiry >= 0.0;
}

namespace {

// Discounted spot and strike: S e^{-qT} and K e^{-rT}. Every formula below uses these.
struct Discounted {
  double spot;
  double strike;
  double df_q;  // e^{-qT}
  double df_r;  // e^{-rT}
};

Discounted discount(const Contract& c) noexcept {
  const double df_q = std::exp(-c.dividend * c.expiry);
  const double df_r = std::exp(-c.rate * c.expiry);
  return {c.spot * df_q, c.strike * df_r, df_q, df_r};
}

}  // namespace

PriceBounds bs_bounds(const Contract& c) noexcept {
  const Discounted d = discount(c);
  if (c.type == OptionType::Call) return {std::max(d.spot - d.strike, 0.0), d.spot};
  return {std::max(d.strike - d.spot, 0.0), d.strike};
}

PriceAndGreeks bs_price_and_greeks(const Contract& c, double sigma) noexcept {
  const Discounted disc = discount(c);
  const bool call = c.type == OptionType::Call;
  const double vol_sqrt_t = sigma * std::sqrt(c.expiry);

  if (vol_sqrt_t <= 0.0) {
    // Deterministic limit: the forward ends exactly where it is expected to.
    const double intrinsic = call ? disc.spot - disc.strike : disc.strike - disc.spot;
    PriceAndGreeks out;
    out.price = std::max(intrinsic, 0.0);
    if (intrinsic > 0.0) out.greeks.delta = call ? disc.df_q : -disc.df_q;
    return out;
  }

  const double d1 =
      (std::log(c.spot / c.strike) + (c.rate - c.dividend + 0.5 * sigma * sigma) * c.expiry) /
      vol_sqrt_t;
  const double d2 = d1 - vol_sqrt_t;
  const double pdf_d1 = norm_pdf(d1);
  const double sqrt_t = std::sqrt(c.expiry);

  PriceAndGreeks out;
  Greeks& g = out.greeks;
  // Gamma and vega are the same for calls and puts (put-call parity is linear in S, sigma-free).
  g.gamma = disc.df_q * pdf_d1 / (c.spot * vol_sqrt_t);
  g.vega = disc.spot * pdf_d1 * sqrt_t;
  const double time_decay = -disc.spot * pdf_d1 * sigma / (2.0 * sqrt_t);

  if (call) {
    const double nd1 = norm_cdf(d1);
    const double nd2 = norm_cdf(d2);
    out.price = disc.spot * nd1 - disc.strike * nd2;
    g.delta = disc.df_q * nd1;
    g.theta = time_decay - c.rate * disc.strike * nd2 + c.dividend * disc.spot * nd1;
    g.rho = c.expiry * disc.strike * nd2;
  } else {
    const double nmd1 = norm_cdf(-d1);
    const double nmd2 = norm_cdf(-d2);
    out.price = disc.strike * nmd2 - disc.spot * nmd1;
    g.delta = -disc.df_q * nmd1;
    g.theta = time_decay + c.rate * disc.strike * nmd2 - c.dividend * disc.spot * nmd1;
    g.rho = -c.expiry * disc.strike * nmd2;
  }
  // Rounding can push a deep out-of-the-money price a hair below zero.
  out.price = std::max(out.price, 0.0);
  return out;
}

double bs_price(const Contract& c, double sigma) noexcept {
  return bs_price_and_greeks(c, sigma).price;
}

}  // namespace optio
