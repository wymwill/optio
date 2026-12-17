#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <limits>

#include "grid.hpp"
#include "optio/binomial.hpp"
#include "optio/black_scholes.hpp"
#include "optio/implied_vol.hpp"

using namespace optio;

namespace {

double american(const Contract& c, double sigma, int steps) {
  return binomial_price(c, sigma, steps, Exercise::American, Tree::LeisenReimer);
}

// The bounds american_implied_vol checks before it iterates, restated from its documentation.
double american_lower(const Contract& c) {
  const bool call = c.type == OptionType::Call;
  return std::max(std::max(call ? c.spot - c.strike : c.strike - c.spot, 0.0), bs_bounds(c).lower);
}

double american_upper(const Contract& c) {
  return std::max(bs_bounds(c).upper, c.type == OptionType::Call ? c.spot : c.strike);
}

}  // namespace

TEST_SUITE("American implied volatility") {
  TEST_CASE("round trip on the whole grid: tree price at sigma, solve, get sigma back") {
    constexpr int kSteps = 101;
    int solved = 0;
    int skipped = 0;
    int unbuilt = 0;
    int max_iterations = 0;
    int total_iterations = 0;
    for (const auto& [c, sigma] : test::grid()) {
      const double price = american(c, sigma, kSteps);
      // At 101 steps the tree cannot be built for the shortest, lowest vol contracts away from
      // the money, where |d2| exceeds about 6 sqrt(101). binomial_price says so with NaN.
      if (std::isnan(price)) {
        ++unbuilt;
        continue;
      }
      // As for the European round trip, a price within 1e-9 times spot of a bound carries no
      // vol information. Deep in the money puts that are exercised at once land on the lower one.
      if (price - american_lower(c) < 1e-9 * c.spot || american_upper(c) - price < 1e-9 * c.spot) {
        ++skipped;
        continue;
      }
      const IvResult iv = american_implied_vol(c, price, kSteps);
      CAPTURE(c.type);
      CAPTURE(c.strike);
      CAPTURE(c.expiry);
      CAPTURE(c.rate);
      CAPTURE(c.dividend);
      CAPTURE(sigma);
      REQUIRE(iv.status == IvStatus::Ok);
      CHECK(std::fabs(american(c, iv.sigma, kSteps) - price) <= 1e-10);
      // Turn the price tolerance into a sigma tolerance through the tree's own vega.
      const double h = 1e-5;
      const double vega =
          (american(c, sigma + h, kSteps) - american(c, sigma - h, kSteps)) / (2 * h);
      CHECK(std::fabs(iv.sigma - sigma) <= std::max(1e-8, 2e-10 / vega));
      max_iterations = std::max(max_iterations, iv.iterations);
      total_iterations += iv.iterations;
      ++solved;
    }
    MESSAGE("solved " << solved << " of 960 grid contracts (" << skipped << " at a bound, "
                      << unbuilt << " with no tree), "
                      << static_cast<double>(total_iterations) / solved
                      << " tree evaluations on average, " << max_iterations << " at worst");
    CHECK(solved > 700);
    CHECK(max_iterations <= 30);
  }

  TEST_CASE("an at the money American put converges in a few evaluations") {
    const Contract put{OptionType::Put, 100, 100, 1, 0.05, 0.0};
    const IvResult iv = american_implied_vol(put, american(put, 0.2, 501), 501);
    REQUIRE(iv.status == IvStatus::Ok);
    CHECK(iv.sigma == doctest::Approx(0.2).epsilon(1e-9));
    CHECK(iv.iterations <= 5);
  }

  TEST_CASE("the American vol of an American price is below the European vol of that price") {
    // Early exercise adds value, so a European option needs more vol to reach the same price.
    const Contract put{OptionType::Put, 100, 110, 1, 0.06, 0.0};
    const double price = american(put, 0.3, 301);
    const IvResult am = american_implied_vol(put, price, 301);
    const IvResult eu = implied_vol(put, price);
    REQUIRE(am.status == IvStatus::Ok);
    REQUIRE(eu.status == IvStatus::Ok);
    CHECK(am.sigma == doctest::Approx(0.3).epsilon(1e-9));
    CHECK(eu.sigma > am.sigma + 0.01);
  }

  TEST_CASE("a call without dividends is never exercised early, so both vols agree") {
    const Contract call{OptionType::Call, 100, 95, 1, 0.05, 0.0};
    const double price = american(call, 0.25, 1001);
    const IvResult am = american_implied_vol(call, price, 1001);
    REQUIRE(am.status == IvStatus::Ok);
    CHECK(am.sigma == doctest::Approx(0.25).epsilon(1e-9));
    // The European vol of the same price differs only by the tree's error at 1001 steps.
    CHECK(implied_vol(call, price).sigma == doctest::Approx(0.25).epsilon(1e-4));
  }

  TEST_CASE("a price above the European upper bound still has an American vol") {
    // Above K e^{-rT} no European put can reach the price, but an American put can.
    const Contract put{OptionType::Put, 50, 100, 2, 0.3, 0.0};
    const double price = american(put, 1.5, 201);
    REQUIRE(price > bs_bounds(put).upper);
    CHECK(implied_vol(put, price).status == IvStatus::AboveUpperBound);
    const IvResult am = american_implied_vol(put, price, 201);
    REQUIRE(am.status == IvStatus::Ok);
    CHECK(am.sigma == doctest::Approx(1.5).epsilon(1e-8));
  }

  TEST_CASE("prices outside the American bounds have no vol") {
    const Contract put{OptionType::Put, 80, 100, 1, 0.05, 0.0};
    CHECK(american_implied_vol(put, 20.0, 101).status == IvStatus::BelowIntrinsic);
    CHECK(american_implied_vol(put, 19.0, 101).status == IvStatus::BelowIntrinsic);
    CHECK(american_implied_vol(put, 0.0, 101).status == IvStatus::BelowIntrinsic);
    CHECK(american_implied_vol(put, 100.0, 101).status == IvStatus::AboveUpperBound);
    CHECK(american_implied_vol(put, 1e6, 101).status == IvStatus::AboveUpperBound);
    const Contract call{OptionType::Call, 100, 90, 1, 0.05, 0.02};
    CHECK(american_implied_vol(call, bs_bounds(call).lower, 101).status ==
          IvStatus::BelowIntrinsic);
    CHECK(american_implied_vol(call, 100.0, 101).status == IvStatus::AboveUpperBound);
  }

  TEST_CASE("a price below the tree's zero vol limit is reported, not solved") {
    // With q well above r a put is worth most if exercised at about 9.2 years. Its zero vol
    // value there, 100 (e^{-0.05 t} - e^{-0.2 t}) = 47.2, is above both the payoff now (0) and
    // the European lower bound (35.0), so a price of 40 lies inside the bounds checked up front
    // but below every price the tree can produce.
    const Contract put{OptionType::Put, 100, 100, 20, 0.05, 0.2};
    REQUIRE(american_lower(put) < 40.0);
    REQUIRE(american(put, 0.05, 101) > 40.0);
    const IvResult iv = american_implied_vol(put, 40.0, 101);
    CHECK(iv.status == IvStatus::BelowIntrinsic);
    CHECK(iv.sigma == 0.0);
    CHECK(iv.iterations > 0);
  }

  TEST_CASE("a vol above sigma_max is reported, not clamped") {
    const Contract put{OptionType::Put, 100, 100, 0.1, 0.0, 0.0};
    const double price = american(put, 15.0, 101);
    REQUIRE(price < american_upper(put));
    const IvResult iv = american_implied_vol(put, price, 101);
    CHECK(iv.status == IvStatus::AboveUpperBound);
    CHECK(iv.sigma == 0.0);

    IvOptions tight;
    tight.sigma_max = 1.0;
    const Contract call{OptionType::Call, 100, 110, 0.5, 0.02, 0.04};
    CHECK(american_implied_vol(call, american(call, 2.0, 101), 101, tight).status ==
          IvStatus::AboveUpperBound);
    const IvResult inside = american_implied_vol(call, american(call, 0.9, 101), 101, tight);
    REQUIRE(inside.status == IvStatus::Ok);
    CHECK(inside.sigma == doctest::Approx(0.9).epsilon(1e-9));
  }

  TEST_CASE("an even step count is raised by one, as the tree does") {
    const Contract put{OptionType::Put, 100, 105, 0.5, 0.03, 0.01};
    const double price = american(put, 0.35, 101);
    const IvResult even = american_implied_vol(put, price, 100);
    const IvResult odd = american_implied_vol(put, price, 101);
    REQUIRE(odd.status == IvStatus::Ok);
    CHECK(even.status == odd.status);
    CHECK(even.sigma == odd.sigma);
    CHECK(even.iterations == odd.iterations);
  }

  TEST_CASE("invalid inputs are reported, not solved") {
    const Contract good{OptionType::Put, 100, 100, 1, 0.05, 0.0};
    const double price = american(good, 0.2, 101);
    for (const int steps : {0, -1, kMaxBinomialSteps + 1}) {
      CHECK(american_implied_vol(good, price, steps).status == IvStatus::InvalidInput);
    }
    CHECK(american_implied_vol(good, std::numeric_limits<double>::quiet_NaN(), 101).status ==
          IvStatus::InvalidInput);
    Contract expired = good;
    expired.expiry = 0.0;
    CHECK(american_implied_vol(expired, price, 101).status == IvStatus::InvalidInput);
    IvOptions bad;
    bad.max_iterations = 0;
    const IvResult r = american_implied_vol(good, price, 101, bad);
    CHECK(r.status == IvStatus::InvalidInput);
    CHECK(r.sigma == 0.0);
    CHECK(r.iterations == 0);
  }
}
