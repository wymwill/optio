#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

#include "grid.hpp"
#include "optio/black_scholes.hpp"
#include "optio/implied_vol.hpp"

using namespace optio;

TEST_SUITE("implied volatility") {
  TEST_CASE("round trip: price at sigma, solve, get sigma back, on the whole grid") {
    int solved = 0;
    int max_iterations = 0;
    int total_iterations = 0;
    for (const auto& [c, sigma] : test::grid()) {
      const PriceAndGreeks pg = bs_price_and_greeks(c, sigma);
      const PriceBounds b = bs_bounds(c);
      // A price indistinguishable from a bound in double precision carries no vol information
      // (e.g. a 2-week 60-strike call at 5% vol is worth intrinsic to 15 digits). Skip those.
      if (pg.price - b.lower < 1e-9 * c.spot || b.upper - pg.price < 1e-9 * c.spot) continue;
      const IvResult iv = implied_vol(c, pg.price);
      CAPTURE(c.strike);
      CAPTURE(c.expiry);
      CAPTURE(sigma);
      REQUIRE(iv.status == IvStatus::Ok);
      // The solver stops on price error; turn that into a sigma error through vega.
      const double sigma_tol = std::max(1e-8, 1e-9 / pg.greeks.vega);
      CHECK(iv.sigma == doctest::Approx(sigma).epsilon(sigma_tol));
      CHECK(bs_price(c, iv.sigma) == doctest::Approx(pg.price).epsilon(1e-9));
      max_iterations = std::max(max_iterations, iv.iterations);
      total_iterations += iv.iterations;
      ++solved;
    }
    CHECK(solved > 700);
    MESSAGE("solved " << solved << " cases, " << static_cast<double>(total_iterations) / solved
                      << " evaluations on average, " << max_iterations << " at worst");
    CHECK(max_iterations <= 25);
  }

  TEST_CASE("an at-the-money option converges in a few Newton steps") {
    const Contract c{OptionType::Call, 100, 100, 0.5, 0.03, 0.0};
    const IvResult iv = implied_vol(c, bs_price(c, 0.25));
    REQUIRE(iv.status == IvStatus::Ok);
    CHECK(iv.sigma == doctest::Approx(0.25).epsilon(1e-10));
    CHECK(iv.iterations <= 5);
  }

  TEST_CASE("prices outside the no-arbitrage bounds have no implied vol") {
    const Contract call{OptionType::Call, 100, 90, 1, 0.05, 0.0};
    const PriceBounds b = bs_bounds(call);
    CHECK(implied_vol(call, b.lower).status == IvStatus::BelowIntrinsic);
    CHECK(implied_vol(call, b.lower - 1.0).status == IvStatus::BelowIntrinsic);
    CHECK(implied_vol(call, b.upper).status == IvStatus::AboveUpperBound);
    CHECK(implied_vol(call, 1e6).status == IvStatus::AboveUpperBound);
    const Contract put{OptionType::Put, 100, 90, 1, 0.05, 0.0};
    CHECK(implied_vol(put, 0.0).status == IvStatus::BelowIntrinsic);
  }

  TEST_CASE("invalid inputs are reported, not solved") {
    const Contract good{OptionType::Call, 100, 100, 1, 0.05, 0.0};
    CHECK(implied_vol(good, std::numeric_limits<double>::quiet_NaN()).status ==
          IvStatus::InvalidInput);
    Contract expired = good;
    expired.expiry = 0.0;
    CHECK(implied_vol(expired, 5.0).status == IvStatus::InvalidInput);
    Contract bad_spot = good;
    bad_spot.spot = -1.0;
    CHECK(implied_vol(bad_spot, 5.0).status == IvStatus::InvalidInput);
  }

  TEST_CASE("very high but finite vol is still found") {
    const Contract c{OptionType::Put, 100, 100, 0.1, 0.0, 0.0};
    const IvResult iv = implied_vol(c, bs_price(c, 4.0));
    REQUIRE(iv.status == IvStatus::Ok);
    CHECK(iv.sigma == doctest::Approx(4.0).epsilon(1e-8));
  }

  TEST_CASE("a vol above sigma_max is reported, not clamped") {
    const Contract c{OptionType::Put, 100, 100, 0.1, 0.0, 0.0};
    const double price = bs_price(c, 15.0);
    REQUIRE(price < bs_bounds(c).upper);
    const IvResult iv = implied_vol(c, price);
    CHECK(iv.status == IvStatus::AboveUpperBound);
    CHECK(iv.sigma == 0.0);
    CHECK(iv.iterations > 0);

    IvOptions tight;
    tight.sigma_max = 1.0;
    const Contract call{OptionType::Call, 100, 110, 0.5, 0.02, 0.0};
    CHECK(implied_vol(call, bs_price(call, 2.0), tight).status == IvStatus::AboveUpperBound);
    const IvResult inside = implied_vol(call, bs_price(call, 0.9), tight);
    REQUIRE(inside.status == IvStatus::Ok);
    CHECK(inside.sigma == doctest::Approx(0.9).epsilon(1e-9));
  }

  TEST_CASE("every status has a description") {
    for (const IvStatus s : {IvStatus::Ok, IvStatus::InvalidInput, IvStatus::BelowIntrinsic,
                             IvStatus::AboveUpperBound, IvStatus::NoConvergence}) {
      CHECK(std::string(to_string(s)).size() > 1);
    }
  }
}
