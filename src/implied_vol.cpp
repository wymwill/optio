#include "optio/implied_vol.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>

#include "optio/binomial.hpp"
#include "optio/black_scholes.hpp"
#include "optio/fast_math.hpp"

namespace optio {

namespace {

// Corrado and Miller (1996) closed form approximation of implied volatility, applied to the
// forward adjusted inputs S' = S e^{-qT} and X = K e^{-rT}:
//
//   sigma sqrt(T) ~= sqrt(2 pi) / (S' + X) * [ C - (S' - X) / 2
//                                             + sqrt((C - (S' - X) / 2)^2 - (S' - X)^2 / pi) ]
//
// It extends Brenner and Subrahmanyam (exact only at the money) to strikes away from the money.
// Puts are converted to calls with put call parity first. If the square root's argument is
// negative (deep in or out of the money) it is clamped to zero: the guess is then rougher, but
// the safeguarded iteration still converges from it. s and x are the discounted spot and
// strike, computed by the caller exactly as bs_bounds computes them.
double initial_guess(OptionType type, double s, double x, double expiry,
                     double market_price) noexcept {
  const double call = type == OptionType::Call ? market_price : market_price + s - x;
  const double half_gap = 0.5 * (s - x);
  const double a = call - half_gap;
  const double disc = std::max(a * a - (s - x) * (s - x) / std::numbers::pi, 0.0);
  const double total_vol = std::sqrt(2.0 * std::numbers::pi) / (s + x) * (a + std::sqrt(disc));
  return total_vol / std::sqrt(expiry);
}

// Comparisons are written so that NaN options fail them.
bool options_ok(const IvOptions& o) noexcept {
  return o.sigma_max > 0.0 && o.sigma_max <= std::numeric_limits<double>::max() &&
         o.price_tolerance >= 0.0 && o.sigma_tolerance >= 0.0 && o.max_iterations >= 1;
}

// A converged sigma pinned at the top of the bracket means the true root is above sigma_max.
bool pinned_at_cap(double sigma, const IvOptions& o) noexcept {
  return sigma >= o.sigma_max * (1.0 - 1e-9);
}

}  // namespace

const char* to_string(IvStatus status) noexcept {
  switch (status) {
    case IvStatus::Ok:
      return "ok";
    case IvStatus::InvalidInput:
      return "invalid input";
    case IvStatus::BelowIntrinsic:
      return "price at or below the no arbitrage lower bound";
    case IvStatus::AboveUpperBound:
      return "price at or above the no arbitrage upper bound";
    case IvStatus::NoConvergence:
      return "did not converge";
  }
  return "unknown";
}

IvResult implied_vol(const Contract& c, double market_price, const IvOptions& o) noexcept {
  IvResult result;
  const auto finish = [&o](double sigma, IvResult& r) {
    r.status = pinned_at_cap(sigma, o) ? IvStatus::AboveUpperBound : IvStatus::Ok;
    r.sigma = r.status == IvStatus::Ok ? sigma : 0.0;
    return r;
  };
  if (!is_valid(c) || c.expiry <= 0.0 || !std::isfinite(market_price) || !options_ok(o)) {
    return result;
  }

  const PriceBounds bounds = bs_bounds(c);
  if (market_price <= bounds.lower) {
    result.status = IvStatus::BelowIntrinsic;
    return result;
  }
  if (market_price >= bounds.upper) {
    result.status = IvStatus::AboveUpperBound;
    return result;
  }

  // Bracket [0, sigma_max]. price(0) is the lower bound, which is below the target. The upper
  // end is not evaluated up front: if the root lies above sigma_max the iteration converges onto
  // sigma_max and is reported as AboveUpperBound below, which saves one evaluation per solve.
  double lo = 0.0;
  double hi = o.sigma_max;
  const double s = c.spot * std::exp(-c.dividend * c.expiry);
  const double x = c.strike * std::exp(-c.rate * c.expiry);
  double sigma = initial_guess(c.type, s, x, c.expiry, market_price);
  if (!(sigma > lo && sigma < hi)) sigma = 0.5 * (lo + hi);

  for (int i = 1; i <= o.max_iterations; ++i) {
    const PriceAndGreeks pg = bs_price_and_greeks(c, sigma);
    result.iterations = i;
    const double diff = pg.price - market_price;
    if (std::fabs(diff) <= o.price_tolerance) return finish(sigma, result);
    // Price is increasing in sigma, so the sign of diff says which side the root is on.
    if (diff > 0.0) {
      hi = sigma;
    } else {
      lo = sigma;
    }
    if (hi - lo <= o.sigma_tolerance) return finish(0.5 * (lo + hi), result);
    const double vega = pg.greeks.vega;
    const double newton = vega > 1e-12 ? sigma - diff / vega : lo - 1.0;  // force bisection
    sigma = (newton > lo && newton < hi) ? newton : 0.5 * (lo + hi);
  }
  result.status = IvStatus::NoConvergence;
  return result;
}

namespace {

// binomial_price returned NaN at sigma. True when sigma is presumed below the root: d1 and d2
// have the same sign, |m| >= v^2 / 2 with m = ln(S/K) + (r - q)T and v = sigma sqrt(T), so the
// price sits near its zero vol limit. Otherwise vol dominates and sigma is presumed above it.
// For a huge sigma v * v is infinite, which correctly gives false.
bool unbuilt_tree_is_below_root(const Contract& c, double sigma) noexcept {
  const double v = sigma * std::sqrt(c.expiry);
  const double m = std::log(c.spot / c.strike) + (c.rate - c.dividend) * c.expiry;
  return std::fabs(m) >= 0.5 * v * v;
}

}  // namespace

IvResult american_implied_vol(const Contract& c, double market_price, int steps,
                              const IvOptions& o) noexcept {
  IvResult result;
  if (!is_valid(c) || c.expiry <= 0.0 || !std::isfinite(market_price) || !options_ok(o) ||
      steps < 1 || steps > kMaxBinomialSteps) {
    return result;
  }

  // An American option is worth at least immediate exercise and at least the European option,
  // and at most the spot (a call) or the strike (a put), each taken at its largest over the
  // life of the option, which matters only for a negative dividend yield or rate.
  const bool call = c.type == OptionType::Call;
  const PriceBounds european = bs_bounds(c);
  const double exercise_now = std::max(call ? c.spot - c.strike : c.strike - c.spot, 0.0);
  if (market_price <= std::max(exercise_now, european.lower)) {
    result.status = IvStatus::BelowIntrinsic;
    return result;
  }
  if (market_price >= std::max(european.upper, call ? c.spot : c.strike)) {
    result.status = IvStatus::AboveUpperBound;
    return result;
  }

  // The bracket ends start at 0 and sigma_max, which are never priced. An end counts as
  // evaluated once a finite tree price lands on that side of the target.
  double lo = 0.0;
  double hi = o.sigma_max;
  bool lo_evaluated = false;
  bool hi_evaluated = false;
  bool any_finite = false;
  const IvResult european_iv = implied_vol(c, market_price, o);
  double sigma = european_iv.status == IvStatus::Ok ? european_iv.sigma : 0.5 * (lo + hi);
  if (!(sigma > lo && sigma < hi)) sigma = 0.5 * (lo + hi);
  // The previous finite evaluation, for the secant.
  double prev_sigma = 0.0;
  double prev_diff = 0.0;
  bool have_prev = false;

  const auto finish = [&](double root) {
    if (!any_finite) {
      result.status = IvStatus::InvalidInput;
    } else if (!lo_evaluated) {
      result.status = IvStatus::BelowIntrinsic;
    } else if (!hi_evaluated) {
      result.status = IvStatus::AboveUpperBound;
    } else {
      result.status = IvStatus::Ok;
    }
    result.sigma = result.status == IvStatus::Ok ? root : 0.0;
    return result;
  };

  for (int i = 1; i <= o.max_iterations; ++i) {
    const double price = binomial_price(c, sigma, steps, Exercise::American, Tree::LeisenReimer);
    result.iterations = i;
    double slope = 0.0;
    double diff = 0.0;
    if (std::isfinite(price)) {
      any_finite = true;
      diff = price - market_price;
      if (std::fabs(diff) <= o.price_tolerance) {
        lo_evaluated = hi_evaluated = true;  // a hit brackets the root on its own
        return finish(sigma);
      }
      if (diff > 0.0) {
        hi = sigma;
        hi_evaluated = true;
      } else {
        lo = sigma;
        lo_evaluated = true;
      }
      // Secant through the last two finite evaluations, or the Black Scholes vega at first.
      slope = have_prev && sigma != prev_sigma ? (diff - prev_diff) / (sigma - prev_sigma)
                                               : bs_price_and_greeks(c, sigma).greeks.vega;
      prev_sigma = sigma;
      prev_diff = diff;
      have_prev = true;
    } else if (unbuilt_tree_is_below_root(c, sigma)) {
      lo = sigma;
    } else {
      hi = sigma;
    }
    if (hi - lo <= o.sigma_tolerance) return finish(0.5 * (lo + hi));
    // A slope of 0, negative or NaN fails the test and forces bisection, as does a NaN price.
    const double step = slope > 1e-12 ? sigma - diff / slope : lo - 1.0;
    sigma = (step > lo && step < hi) ? step : 0.5 * (lo + hi);
  }
  result.status = IvStatus::NoConvergence;
  return result;
}

namespace {

// Contracts solved together. 256 lanes of state take 26 KB, which stays in the L1 cache.
constexpr std::size_t kBlock = 256;

// The state of every unfinished contract in a block, one array per field. Lane j of every
// array belongs to the same contract, and row[j] says which row of the batch that is.
struct Lanes {
  // Fixed per contract.
  std::array<double, kBlock> s;          // S e^{-qT}
  std::array<double, kBlock> x;          // K e^{-rT}
  std::array<double, kBlock> w;          // +1 for a call, -1 for a put
  std::array<double, kBlock> sqrt_t;     // sqrt(T)
  std::array<double, kBlock> m_num;      // ln(S / K) + (r - q) T, the numerator of m
  std::array<double, kBlock> target;     // market price
  std::array<double, kBlock> intrinsic;  // w (S e^{-qT} - K e^{-rT}), the price at zero vol
  // Changed by every step.
  std::array<double, kBlock> lo;
  std::array<double, kBlock> hi;
  std::array<double, kBlock> sigma;   // where the next step evaluates the price
  std::array<double, kBlock> result;  // the answer if this step finished the lane
  std::array<double, kBlock> done;    // 1 if this step finished the lane, else 0
  std::array<std::size_t, kBlock> row;
};

// Validates rows [begin, end) like implied_vol does, writes the result of every row that needs
// no iteration and loads the others into the lanes. Returns the number of lanes loaded.
std::size_t load(const IvBatch& in, std::size_t begin, std::size_t end, const IvOptions& o,
                 Lanes& l, std::span<IvResult> out) noexcept {
  const bool usable = options_ok(o);
  std::size_t m = 0;
  for (std::size_t i = begin; i < end; ++i) {
    const Contract c{in.type[i],   in.spot[i], in.strike[i],
                     in.expiry[i], in.rate[i], in.dividend[i]};
    const double price = in.price[i];
    out[i] = IvResult{};
    if (!usable || !is_valid(c) || c.expiry <= 0.0 || !std::isfinite(price)) continue;
    // The same discounting and bounds as bs_bounds, so the statuses below are identical.
    const double s = c.spot * std::exp(-c.dividend * c.expiry);
    const double x = c.strike * std::exp(-c.rate * c.expiry);
    const bool call = c.type == OptionType::Call;
    if (price <= std::max(call ? s - x : x - s, 0.0)) {
      out[i].status = IvStatus::BelowIntrinsic;
      continue;
    }
    if (price >= (call ? s : x)) {
      out[i].status = IvStatus::AboveUpperBound;
      continue;
    }
    const double w = call ? 1.0 : -1.0;
    double guess = initial_guess(c.type, s, x, c.expiry, price);
    if (!(guess > 0.0 && guess < o.sigma_max)) guess = 0.5 * o.sigma_max;
    l.s[m] = s;
    l.x[m] = x;
    l.w[m] = w;
    l.sqrt_t[m] = std::sqrt(c.expiry);
    l.m_num[m] = std::log(c.spot / c.strike) + (c.rate - c.dividend) * c.expiry;
    l.target[m] = price;
    l.intrinsic[m] = w * (s - x);
    l.lo[m] = 0.0;
    l.hi[m] = o.sigma_max;
    l.sigma[m] = guess;
    l.row[m] = i;
    ++m;
  }
  return m;
}

// One safeguarded Newton step on lanes [0, m), the scalar loop body of implied_vol written
// without branches. Every choice is a select, so the compiler can vectorize the loop.
//
// Apple clang 21 vectorizes this loop only when asked: its cost model says two lanes at a time
// would not pay, but measured on the benchmark set the vectorized loop takes about 80 ns per
// solve against about 105 ns without it. GCC does not know the pragma, hence the guard.
void step(Lanes& l, std::size_t m, const IvOptions& o) noexcept {
  const double price_tolerance = o.price_tolerance;
  const double sigma_tolerance = o.sigma_tolerance;
#if defined(__clang__)
#pragma clang loop vectorize(enable)
#endif
  for (std::size_t j = 0; j < m; ++j) {
    const double sigma = l.sigma[j];
    const double s = l.s[j];
    const double w = l.w[j];
    const double sqrt_t = l.sqrt_t[j];
    // Price and vega as bs_price_and_greeks computes them, with the fast exp and N.
    const double v = sigma * sqrt_t;
    const bool degenerate = !(v > 0.0);
    const double mm = l.m_num[j] / (degenerate ? 1.0 : v);
    const double half = 0.5 * v;
    const double d1 = mm + half;
    const double d2 = mm - half;
    const double diffusion = w * (s * fast::norm_cdf(w * d1) - l.x[j] * fast::norm_cdf(w * d2));
    const double price = std::max(degenerate ? l.intrinsic[j] : diffusion, 0.0);
    const double pdf = fast::exp(-0.5 * d1 * d1) * (std::numbers::inv_sqrtpi / std::numbers::sqrt2);
    const double vega = degenerate ? 0.0 : s * pdf * sqrt_t;

    const double diff = price - l.target[j];
    const bool hit = std::fabs(diff) <= price_tolerance;
    const double lo = diff > 0.0 ? l.lo[j] : sigma;
    const double hi = diff > 0.0 ? sigma : l.hi[j];
    const double mid = 0.5 * (lo + hi);
    const bool narrow = hi - lo <= sigma_tolerance;
    const bool trust = vega > 1e-12;
    const double newton = trust ? sigma - diff / (trust ? vega : 1.0) : lo - 1.0;
    l.result[j] = hit ? sigma : mid;
    l.done[j] = hit || narrow ? 1.0 : 0.0;
    l.lo[j] = lo;
    l.hi[j] = hi;
    l.sigma[j] = newton > lo && newton < hi ? newton : mid;
  }
}

// Writes the result of every lane after `iterations` evaluations (NoConvergence for a lane
// still running, which a later step overwrites) and packs the unfinished lanes to the front.
// The write position only advances past a lane that is still running, so there is no branch.
std::size_t settle(Lanes& l, std::size_t m, int iterations, const IvOptions& o,
                   std::span<IvResult> out) noexcept {
  std::size_t kept = 0;
  for (std::size_t j = 0; j < m; ++j) {
    const bool finished = l.done[j] != 0.0;
    const bool above = pinned_at_cap(l.result[j], o);
    IvResult& r = out[l.row[j]];
    r.status =
        !finished ? IvStatus::NoConvergence : (above ? IvStatus::AboveUpperBound : IvStatus::Ok);
    r.sigma = finished && !above ? l.result[j] : 0.0;
    r.iterations = iterations;
    l.s[kept] = l.s[j];
    l.x[kept] = l.x[j];
    l.w[kept] = l.w[j];
    l.sqrt_t[kept] = l.sqrt_t[j];
    l.m_num[kept] = l.m_num[j];
    l.target[kept] = l.target[j];
    l.intrinsic[kept] = l.intrinsic[j];
    l.lo[kept] = l.lo[j];
    l.hi[kept] = l.hi[j];
    l.sigma[kept] = l.sigma[j];
    l.row[kept] = l.row[j];
    kept += finished ? std::size_t{0} : std::size_t{1};
  }
  return kept;
}

}  // namespace

void implied_vol_batch(const IvBatch& in, std::span<IvResult> out, const IvOptions& o) noexcept {
  Lanes lanes;
  const std::size_t n = out.size();
  for (std::size_t begin = 0; begin < n; begin += kBlock) {
    std::size_t m = load(in, begin, std::min(begin + kBlock, n), o, lanes, out);
    for (int i = 1; i <= o.max_iterations && m > 0; ++i) {
      step(lanes, m, o);
      m = settle(lanes, m, i, o, out);
    }
  }
}

}  // namespace optio
