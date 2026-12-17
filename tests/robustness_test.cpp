#include <doctest/doctest.h>

#include <algorithm>
#include <array>
#include <bit>
#include <climits>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <limits>
#include <random>
#include <span>
#include <string_view>
#include <vector>

#include "optio/batch.hpp"
#include "optio/binomial.hpp"
#include "optio/black76.hpp"
#include "optio/black_scholes.hpp"
#include "optio/fast_math.hpp"
#include "optio/implied_vol.hpp"
#include "optio/normal.hpp"

// Seeded randomized robustness test. Every public function gets a mix of ordinary inputs and
// hostile ones: zero, negative zero, denormals, huge values, the domain limits and one step
// past them, infinities and NaN. Each call must return without crashing or undefined behavior
// (the Debug build runs this under ASan and UBSan), and the result must honor the function's
// documented contract:
//
//   * inside the input domain (is_valid, sigma finite and >= 0) no output is NaN and prices lie
//     within the no arbitrage bounds
//   * outside it, implied_vol says InvalidInput and binomial_price returns NaN, the two
//     functions with a failure channel. The closed form functions state the domain as a
//     precondition, so for them only the absence of a crash or undefined behavior is checked.

using namespace optio;

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kDenorm = std::numeric_limits<double>::denorm_min();
constexpr double kDblMin = std::numeric_limits<double>::min();
constexpr double kDblMax = std::numeric_limits<double>::max();

const std::array kSpecial = {0.0,
                             -0.0,
                             kDenorm,
                             1e-310,
                             kDblMin,
                             1e-300,
                             kMinPrice,
                             1e-12,
                             0.5,
                             1.0,
                             kMaxRate,
                             100.0,
                             1e6,
                             kMaxPrice,
                             1e300,
                             kDblMax,
                             -kDenorm,
                             -1e-310,
                             -1.0,
                             -kMaxRate,
                             -100.0,
                             -kDblMax,
                             kInf,
                             -kInf,
                             kNaN,
                             kMaxExpiry,
                             std::nextafter(kMinPrice, 0.0),
                             std::nextafter(kMaxPrice, kInf),
                             std::nextafter(kMaxRate, kInf),
                             std::nextafter(kMaxExpiry, kInf)};

// std::mt19937_64's output sequence is fixed by the standard, unlike std:: distributions, so
// the same seed gives the same inputs on every platform. Everything below uses raw bits only.
class Fuzz {
 public:
  explicit Fuzz(std::uint64_t seed) : rng_(seed) {}

  std::uint64_t bits() { return rng_(); }
  std::size_t index(std::size_t n) { return static_cast<std::size_t>(bits() % n); }
  double unit() { return static_cast<double>(bits() >> 11) * 0x1.0p-53; }  // [0, 1)

  /// Any double: a special value, a random magnitude anywhere in the double range, or a raw
  /// bit pattern (which also yields denormals and NaN payloads).
  double wild() {
    switch (index(3)) {
      case 0:
        return kSpecial[index(kSpecial.size())];
      case 1: {
        const double magnitude =
            std::ldexp(0.5 + 0.5 * unit(), static_cast<int>(index(2100)) - 1074);
        return (bits() & 1) != 0 ? -magnitude : magnitude;
      }
      default:
        return std::bit_cast<double>(bits());
    }
  }

  /// Half the time an ordinary value from [lo, hi), otherwise wild().
  double field(double lo, double hi) {
    return (bits() & 1) != 0 ? lo + (hi - lo) * unit() : wild();
  }

  Contract contract() {
    Contract c;
    c.type = (bits() & 1) != 0 ? OptionType::Call : OptionType::Put;
    c.spot = field(5.0, 500.0);
    c.strike = field(5.0, 500.0);
    c.expiry = field(0.0, 3.0);
    c.rate = field(-0.02, 0.1);
    c.dividend = field(0.0, 0.08);
    return c;
  }

 private:
  std::mt19937_64 rng_;
};

/// is_valid restated from its documentation, field by field.
bool documented_valid(const Contract& c) {
  const auto price_ok = [](double x) {
    return std::isfinite(x) && x >= kMinPrice && x <= kMaxPrice;
  };
  const auto rate_ok = [](double x) { return std::isfinite(x) && std::fabs(x) <= kMaxRate; };
  return price_ok(c.spot) && price_ok(c.strike) && std::isfinite(c.expiry) && c.expiry >= 0.0 &&
         c.expiry <= kMaxExpiry && rate_ok(c.rate) && rate_ok(c.dividend);
}

bool valid_sigma(double sigma) { return std::isfinite(sigma) && sigma >= 0.0; }

// Scale for comparing prices: S e^{-qT} + K e^{-rT}, the size of the larger payoff leg.
double price_scale(const Contract& c) {
  return c.spot * std::exp(-c.dividend * c.expiry) + c.strike * std::exp(-c.rate * c.expiry);
}

void check_closed_form(const Contract& c, double sigma) {
  const PriceAndGreeks pg = bs_price_and_greeks(c, sigma);
  const double price = bs_price(c, sigma);
  if (!is_valid(c) || !valid_sigma(sigma)) return;  // precondition violated: no crash is enough

  const PriceBounds b = bs_bounds(c);
  REQUIRE(std::isfinite(b.lower));
  REQUIRE(std::isfinite(b.upper));
  CHECK(b.lower >= 0.0);
  CHECK(b.lower <= b.upper);

  const Greeks& g = pg.greeks;
  REQUIRE(std::isfinite(pg.price));
  CHECK(price == pg.price);
  const double tol = 1e-12 * price_scale(c);
  CHECK(pg.price >= b.lower - tol);
  CHECK(pg.price <= b.upper + tol);
  // Delta is bounded by e^{-qT}. Vega and rho are finite products of finite factors. Gamma and
  // theta are never NaN but may be infinite when the true value exceeds the largest double.
  CHECK(std::isfinite(g.delta));
  CHECK(std::fabs(g.delta) <= std::exp(-c.dividend * c.expiry) * (1.0 + 1e-12));
  CHECK(!std::isnan(g.gamma));
  CHECK(g.gamma >= 0.0);
  CHECK(std::isfinite(g.vega));
  CHECK(g.vega >= 0.0);
  CHECK(!std::isnan(g.theta));
  CHECK(std::isfinite(g.rho));
}

// Black 76 on a futures contract built from the same fields: spot becomes the forward.
void check_black76(const Contract& c, double sigma) {
  const FuturesContract f{c.type, c.spot, c.strike, c.expiry, c.rate};
  CHECK(is_valid(f) == documented_valid(as_black_scholes(f)));
  const PriceAndGreeks pg = b76_price_and_greeks(f, sigma);
  const double price = b76_price(f, sigma);
  if (!is_valid(f) || !valid_sigma(sigma)) return;  // precondition violated: no crash is enough

  const PriceBounds b = b76_bounds(f);
  REQUIRE(std::isfinite(pg.price));
  CHECK(price == pg.price);
  const double tol = 1e-12 * price_scale(as_black_scholes(f));
  CHECK(pg.price >= b.lower - tol);
  CHECK(pg.price <= b.upper + tol);
  CHECK(std::isfinite(pg.greeks.delta));
  CHECK(!std::isnan(pg.greeks.gamma));
  CHECK(std::isfinite(pg.greeks.vega));
  CHECK(!std::isnan(pg.greeks.theta));
  CHECK(std::isfinite(pg.greeks.rho));
  CHECK(pg.greeks.rho <= 0.0);
}

// Returns the target it solved for, so the batch solver can be given the same one.
double check_implied_vol(Fuzz& fuzz, const Contract& c) {
  // Target: the price at some vol (the solvable case), a bound, or anything at all.
  double target = 0.0;
  switch (fuzz.index(4)) {
    case 0:
      target = is_valid(c) ? bs_price(c, 2.0 * fuzz.unit()) : fuzz.wild();
      break;
    case 1:
      target = is_valid(c) ? bs_bounds(c).lower : fuzz.wild();
      break;
    case 2:
      target = is_valid(c) ? bs_bounds(c).upper : fuzz.wild();
      break;
    default:
      target = fuzz.wild();
  }
  IvOptions options;
  const bool hostile_options = fuzz.index(8) == 0;
  if (hostile_options) {
    options.price_tolerance = fuzz.wild();
    options.sigma_tolerance = fuzz.wild();
    options.sigma_max = fuzz.wild();
    options.max_iterations = std::array{INT_MIN, -1, 0, 1, 2, 5, 100}[fuzz.index(7)];
  }
  const IvResult iv = implied_vol(c, target, options);

  const bool options_ok = std::isfinite(options.sigma_max) && options.sigma_max > 0.0 &&
                          options.price_tolerance >= 0.0 && options.sigma_tolerance >= 0.0 &&
                          options.max_iterations >= 1;
  const auto s = static_cast<int>(iv.status);
  REQUIRE(s >= static_cast<int>(IvStatus::Ok));
  REQUIRE(s <= static_cast<int>(IvStatus::NoConvergence));
  CHECK(std::string_view(to_string(iv.status)) != "unknown");
  CHECK(!std::isnan(iv.sigma));
  CHECK(iv.iterations >= 0);
  if (!is_valid(c) || c.expiry <= 0.0 || !std::isfinite(target) || !options_ok) {
    CHECK(iv.status == IvStatus::InvalidInput);
  }
  if (iv.status == IvStatus::Ok) {
    CHECK(iv.sigma >= 0.0);
    CHECK(iv.sigma <= options.sigma_max);
    CHECK(iv.iterations >= 1);
    CHECK(iv.iterations <= options.max_iterations);
  } else {
    CHECK(iv.sigma == 0.0);
  }
  // With the default options the safeguarded iteration always ends within its budget.
  if (!hostile_options) CHECK(iv.status != IvStatus::NoConvergence);
  return target;
}

// The Peizer-Pratt inversion, restated from optio/binomial.hpp.
double peizer_pratt(double z, double n) {
  const double a = z / (n + 1.0 / 3.0 + 0.1 / (n + 1.0));
  return 0.5 + std::copysign(0.5 * std::sqrt(1.0 - std::exp(-a * a * (n + 1.0 / 6.0))), z);
}

void check_binomial(Fuzz& fuzz, const Contract& c, double sigma) {
  constexpr std::array kSteps = {INT_MIN, -1, 0, 1, 2, 3, 7, 25, 64, kMaxBinomialSteps + 1,
                                 INT_MAX};
  const int steps = kSteps[fuzz.index(kSteps.size())];
  // One draw picks both, so adding the tree did not change the inputs of later rounds.
  const std::uint64_t pick = fuzz.bits();
  const Exercise exercise = (pick & 1) != 0 ? Exercise::American : Exercise::European;
  const Tree tree = (pick & 2) != 0 ? Tree::LeisenReimer : Tree::CoxRossRubinstein;
  const double v = binomial_price(c, sigma, steps, exercise, tree);
  CHECK((std::isnan(v) || (std::isfinite(v) && v >= 0.0)));

  const bool inputs_ok = is_valid(c) && valid_sigma(sigma) && sigma > 0.0 && c.expiry > 0.0;
  if (!inputs_ok || steps < 1 || steps > kMaxBinomialSteps) {
    CHECK(std::isnan(v));
    return;
  }
  // Inside the documented domain, with a margin so rounding at its edge cannot flip the
  // decision, the tree must produce a number.
  const int n = tree == Tree::LeisenReimer && steps % 2 == 0 ? steps + 1 : steps;
  const double dt = c.expiry / n;
  const double drift = (c.rate - c.dividend) * dt;
  bool arbitrage_free = false;
  double log_up = 0.0;
  double log_down = 0.0;
  if (tree == Tree::CoxRossRubinstein) {
    log_up = sigma * std::sqrt(dt);
    log_down = -log_up;
    arbitrage_free = log_up > 1e-6 && log_up > 1.01 * std::fabs(drift);
  } else {
    const double vol = sigma * std::sqrt(c.expiry);
    const double m = (std::log(c.spot / c.strike) + (c.rate - c.dividend) * c.expiry) / vol;
    const double d1 = m + 0.5 * vol;
    const double d2 = m - 0.5 * vol;
    const double limit = 5.0 * std::sqrt(static_cast<double>(n));
    arbitrage_free = std::fabs(d1) < limit && std::fabs(d2) < limit;
    if (arbitrage_free) {
      const double p = peizer_pratt(d2, n);
      const double p_star = peizer_pratt(d1, n);
      log_up = drift + std::log(p_star / p);
      log_down = drift + std::log((1.0 - p_star) / (1.0 - p));
    }
  }
  const double log_s = std::log(c.spot);
  const double highest = std::max({n * log_up, n * log_down, 0.0});
  const double lowest = std::min({n * log_up, n * log_down, 0.0});
  const bool in_range =
      log_s + highest + std::max(-c.rate, 0.0) * c.expiry <= 690.0 && log_s + lowest >= -690.0;
  if (arbitrage_free && in_range) CHECK(!std::isnan(v));
}

}  // namespace

TEST_SUITE("robustness") {
  TEST_CASE("hostile inputs to every public function, seeded") {
    Fuzz fuzz(20261129);
    constexpr int kRounds = 60'000;
    std::vector<OptionType> type;
    std::vector<double> spot, strike, expiry, rate, dividend, sigma, iv_target;
    std::vector<Contract> contracts;
    int valid_contracts = 0;

    for (int round = 0; round < kRounds; ++round) {
      const Contract c = fuzz.contract();
      const double vol = fuzz.field(0.0, 2.0);
      CAPTURE(round);
      CAPTURE(c.spot);
      CAPTURE(c.strike);
      CAPTURE(c.expiry);
      CAPTURE(c.rate);
      CAPTURE(c.dividend);
      CAPTURE(vol);

      CHECK(is_valid(c) == documented_valid(c));
      if (is_valid(c)) ++valid_contracts;
      check_closed_form(c, vol);
      check_black76(c, vol);
      iv_target.push_back(check_implied_vol(fuzz, c));
      check_binomial(fuzz, c, vol);

      // Collect every contract for the batch, valid or not.
      type.push_back(c.type);
      spot.push_back(c.spot);
      strike.push_back(c.strike);
      expiry.push_back(c.expiry);
      rate.push_back(c.rate);
      dividend.push_back(c.dividend);
      sigma.push_back(vol);
      contracts.push_back(c);
    }

    // The batch over everything: rows that break the precondition give unspecified values but
    // must not crash or trip the sanitizers. Valid rows must equal the scalar price.
    std::vector<double> out(contracts.size(), -1.0);
    bs_price_batch({type, spot, strike, expiry, rate, dividend, sigma}, out);
    int batch_checked = 0;
    for (std::size_t i = 0; i < out.size(); ++i) {
      if (!is_valid(contracts[i]) || !valid_sigma(sigma[i])) continue;
      CAPTURE(i);
      REQUIRE(std::isfinite(out[i]));
      CHECK(std::fabs(out[i] - bs_price(contracts[i], sigma[i])) <=
            1e-12 * price_scale(contracts[i]));
      ++batch_checked;
    }
    // The batch implied vol over every row with the default options: the same status as the
    // scalar solver on every row, never NaN, and the same sigma within the price tolerance plus
    // the error of the fast price (1e-13 times the payoff scale here), turned into a sigma error
    // through vega. A spot of 1e18 makes the second term far larger than the first.
    std::vector<IvResult> ivs(contracts.size());
    implied_vol_batch({type, spot, strike, expiry, rate, dividend, iv_target}, ivs);
    int iv_solved = 0;
    for (std::size_t i = 0; i < ivs.size(); ++i) {
      const IvResult scalar = implied_vol(contracts[i], iv_target[i]);
      CAPTURE(i);
      CAPTURE(contracts[i].spot);
      CAPTURE(contracts[i].strike);
      CAPTURE(contracts[i].expiry);
      CAPTURE(iv_target[i]);
      CAPTURE(scalar.sigma);
      REQUIRE(ivs[i].status == scalar.status);
      CHECK(!std::isnan(ivs[i].sigma));
      if (scalar.status != IvStatus::Ok) {
        CHECK(ivs[i].sigma == 0.0);
        continue;
      }
      const double vega = bs_price_and_greeks(contracts[i], scalar.sigma).greeks.vega;
      const double price_error = 2.5e-10 + 1e-13 * price_scale(contracts[i]);
      CHECK(std::fabs(ivs[i].sigma - scalar.sigma) <= std::max(1e-11, price_error / vega));
      ++iv_solved;
    }
    MESSAGE(kRounds << " rounds, " << valid_contracts << " valid contracts, " << batch_checked
                    << " batch rows checked against the scalar price, " << iv_solved
                    << " implied vols solved by both solvers");
    CHECK(valid_contracts > kRounds / 20);
  }

  TEST_CASE("American implied vol on hostile inputs, seeded") {
    // Its own seed, so the rounds of the test above keep their inputs. Small trees keep the run
    // short under the sanitizers.
    Fuzz fuzz(20261217);
    constexpr int kRounds = 20'000;
    constexpr std::array kSteps = {INT_MIN, -1, 0, 1, 2, 7, 25, kMaxBinomialSteps + 1};
    int solved = 0;
    for (int round = 0; round < kRounds; ++round) {
      const Contract c = fuzz.contract();
      const int steps = kSteps[fuzz.index(kSteps.size())];
      const bool steps_ok = steps >= 1 && steps <= kMaxBinomialSteps;
      double target = 0.0;
      switch (fuzz.index(3)) {
        case 0:
          target = is_valid(c) && steps_ok ? binomial_price(c, 2.0 * fuzz.unit(), steps,
                                                            Exercise::American, Tree::LeisenReimer)
                                           : fuzz.wild();
          break;
        case 1:
          target = is_valid(c) ? bs_price(c, 2.0 * fuzz.unit()) : fuzz.wild();
          break;
        default:
          target = fuzz.wild();
      }
      IvOptions options;
      const bool hostile_options = fuzz.index(8) == 0;
      if (hostile_options) {
        options.price_tolerance = fuzz.wild();
        options.sigma_tolerance = fuzz.wild();
        options.sigma_max = fuzz.wild();
        options.max_iterations = std::array{INT_MIN, -1, 0, 1, 2, 5, 100}[fuzz.index(7)];
      }
      CAPTURE(round);
      CAPTURE(c.spot);
      CAPTURE(c.strike);
      CAPTURE(c.expiry);
      CAPTURE(c.rate);
      CAPTURE(c.dividend);
      CAPTURE(steps);
      CAPTURE(target);
      const IvResult iv = american_implied_vol(c, target, steps, options);

      const bool options_ok = std::isfinite(options.sigma_max) && options.sigma_max > 0.0 &&
                              options.price_tolerance >= 0.0 && options.sigma_tolerance >= 0.0 &&
                              options.max_iterations >= 1;
      const auto s = static_cast<int>(iv.status);
      REQUIRE(s >= static_cast<int>(IvStatus::Ok));
      REQUIRE(s <= static_cast<int>(IvStatus::NoConvergence));
      CHECK(!std::isnan(iv.sigma));
      CHECK(iv.iterations >= 0);
      if (!is_valid(c) || c.expiry <= 0.0 || !std::isfinite(target) || !options_ok || !steps_ok) {
        CHECK(iv.status == IvStatus::InvalidInput);
      }
      if (iv.status == IvStatus::Ok) {
        CHECK(iv.sigma > 0.0);
        CHECK(iv.sigma <= options.sigma_max);
        CHECK(iv.iterations >= 1);
        CHECK(iv.iterations <= options.max_iterations);
        ++solved;
      } else {
        CHECK(iv.sigma == 0.0);
      }
      if (!hostile_options) CHECK(iv.status != IvStatus::NoConvergence);
    }
    MESSAGE(kRounds << " rounds, " << solved << " American implied vols solved");
    CHECK(solved > kRounds / 50);
  }

  TEST_CASE("math helpers on hostile inputs") {
    Fuzz fuzz(7);
    for (int i = 0; i < 200'000; ++i) {
      const double x = fuzz.wild();
      CAPTURE(x);
      const double pdf = norm_pdf(x);
      const double cdf = norm_cdf(x);
      const double fcdf = fast::norm_cdf(x);
      const double fexp = fast::exp(x);
      const double flog = fast::log(x);
      if (std::isnan(x)) {
        CHECK(std::isnan(fexp));  // NaN goes through instead of turning into a number
        continue;
      }
      CHECK((pdf >= 0.0 && pdf <= 0.4));
      CHECK((cdf >= 0.0 && cdf <= 1.0));
      CHECK((fcdf >= 0.0 && fcdf <= 1.0));
      CHECK(std::isfinite(fexp));
      CHECK(fexp > 0.0);
      if (std::isnormal(x) && x > 0.0) CHECK(std::isfinite(flog));
    }
  }

  TEST_CASE("the cases the randomized test found, pinned down") {
    // A rate of -1.3e115 made K e^{-rT} infinite and the price NaN. It is now out of domain.
    const Contract wild_rate{OptionType::Call, 357.0, 119.0, 0.76, -1.3e115, 0.07};
    CHECK(!is_valid(wild_rate));
    CHECK(implied_vol(wild_rate, 10.0).status == IvStatus::InvalidInput);
    CHECK(std::isnan(binomial_price(wild_rate, 0.2, 10, Exercise::European)));

    // sigma^2 overflowed for sigma = 1e300 and gave a put a price of 0, below intrinsic.
    const Contract put{OptionType::Put, 50.0, 100.0, 1.0, 0.0, 0.0};
    CHECK(bs_price(put, 1e300) == doctest::Approx(100.0));
    CHECK(bs_price(put, kDblMax) == doctest::Approx(100.0));

    // S * sigma sqrt(T) underflowed to 0 and gamma was 0 / 0.
    const Contract tiny{OptionType::Call, kMinPrice, 2.0 * kMinPrice, 1.0, 0.0, 0.0};
    CHECK(bs_price_and_greeks(tiny, 1e-300).greeks.gamma == 0.0);

    // u^j overflowed while d^(n - j) underflowed, and the tree returned inf * 0 = NaN.
    const Contract wide{OptionType::Call, 100.0, 100.0, 100.0, 0.0, 0.0};
    const double tree = binomial_price(wide, 5.0, 100, Exercise::American);
    CHECK(std::isfinite(tree));
    CHECK(tree == doctest::Approx(100.0).epsilon(1e-9));  // worth all of S at 500% vol

    // A step count that would allocate gigabytes, and options the solver cannot use.
    CHECK(std::isnan(binomial_price(put, 0.2, INT_MAX, Exercise::European)));
    IvOptions nan_cap;
    nan_cap.sigma_max = kNaN;
    CHECK(implied_vol(put, 55.0, nan_cap).status == IvStatus::InvalidInput);
    CHECK(std::isnan(fast::exp(kNaN)));
  }

  TEST_CASE("every status, and an out of range one, has a description") {
    CHECK(std::string_view(to_string(static_cast<IvStatus>(99))) == "unknown");
  }
}
