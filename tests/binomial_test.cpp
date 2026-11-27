#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>

#include "grid.hpp"
#include "optio/binomial.hpp"
#include "optio/black_scholes.hpp"

using namespace optio;

TEST_SUITE("binomial tree") {
  TEST_CASE("European tree converges to Black-Scholes") {
    const Contract c{OptionType::Call, 100, 105, 1, 0.05, 0.02};
    const double exact = bs_price(c, 0.25);
    const double err_100 = std::fabs(binomial_price(c, 0.25, 100, Exercise::European) - exact);
    const double err_2000 = std::fabs(binomial_price(c, 0.25, 2000, Exercise::European) - exact);
    CHECK(err_2000 < 5e-3);
    CHECK(err_2000 < err_100);
  }

  TEST_CASE("European tree matches Black-Scholes on the grid (2000 steps)") {
    for (const auto& [c, sigma] : test::grid()) {
      if (c.expiry < 0.25 || sigma < 0.2) continue;  // keep the tree arbitrage-free and fast
      const double tree = binomial_price(c, sigma, 2000, Exercise::European);
      CAPTURE(c.strike);
      CAPTURE(sigma);
      CHECK(tree == doctest::Approx(bs_price(c, sigma)).epsilon(2e-3));
    }
  }

  TEST_CASE("Hull Example 21.1: 5-step American put") {
    // S=50, K=50, r=10%, vol=40%, T=5 months, 5 steps: the tree gives 4.49.
    const Contract put{OptionType::Put, 50, 50, 5.0 / 12.0, 0.10, 0.0};
    CHECK(binomial_price(put, 0.4, 5, Exercise::American) == doctest::Approx(4.49).epsilon(1e-3));
  }

  TEST_CASE("an American call on a non-dividend stock is never exercised early") {
    const Contract call{OptionType::Call, 100, 95, 1, 0.05, 0.0};
    CHECK(binomial_price(call, 0.3, 500, Exercise::American) ==
          doctest::Approx(binomial_price(call, 0.3, 500, Exercise::European)).epsilon(1e-12));
  }

  TEST_CASE("early exercise has value: American >= European, and >= intrinsic") {
    for (const auto& [c, sigma] : test::grid()) {
      if (c.expiry < 0.25 || sigma < 0.2) continue;
      const double am = binomial_price(c, sigma, 300, Exercise::American);
      const double eu = binomial_price(c, sigma, 300, Exercise::European);
      const double intrinsic =
          std::max(c.type == OptionType::Call ? c.spot - c.strike : c.strike - c.spot, 0.0);
      CHECK(am >= eu - 1e-12);
      CHECK(am >= intrinsic - 1e-12);
    }
    // A deep in-the-money put with positive rates is strictly worth more American.
    const Contract put{OptionType::Put, 60, 100, 1, 0.05, 0.0};
    CHECK(binomial_price(put, 0.2, 500, Exercise::American) >
          binomial_price(put, 0.2, 500, Exercise::European) + 1.0);
  }

  TEST_CASE("invalid inputs return NaN") {
    const Contract c{OptionType::Call, 100, 100, 1, 0.05, 0.0};
    CHECK(std::isnan(binomial_price(c, 0.0, 100, Exercise::European)));
    CHECK(std::isnan(binomial_price(c, 0.2, 0, Exercise::European)));
    Contract expired = c;
    expired.expiry = 0.0;
    CHECK(std::isnan(binomial_price(expired, 0.2, 100, Exercise::European)));
    // Tiny vol with a big rate: u is too close to the drift, p >= 1, the tree is invalid.
    Contract drift = c;
    drift.rate = 0.5;
    CHECK(std::isnan(binomial_price(drift, 0.01, 10, Exercise::European)));
  }
}
