#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>
#include <initializer_list>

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

  TEST_CASE("Leisen-Reimer converges to Black-Scholes at second order, without oscillation") {
    const Contract c{OptionType::Call, 100, 105, 1, 0.05, 0.02};
    const double exact = bs_price(c, 0.25);
    double previous = 0.0;
    for (const int steps : {51, 103, 207, 415}) {
      const double lr = binomial_price(c, 0.25, steps, Exercise::European, Tree::LeisenReimer);
      const double crr = binomial_price(c, 0.25, steps, Exercise::European);
      const double err = std::fabs(lr - exact);
      CAPTURE(steps);
      CHECK(err < std::fabs(crr - exact));  // better than CRR at the same steps
      CHECK(lr < exact);                    // approaches from one side on this contract
      // Doubling the steps divides a 1 / steps^2 error by 4. Allow 3.5 for the odd counts.
      if (previous > 0.0) CHECK(err < previous / 3.5);
      previous = err;
    }
    CHECK(std::fabs(binomial_price(c, 0.25, 101, Exercise::European, Tree::LeisenReimer) - exact) <
          1e-4);
  }

  TEST_CASE("Leisen-Reimer matches Black-Scholes on the whole grid (501 steps)") {
    // Unlike CRR it needs no cut on short expiries or low vols: p is always in (0, 1).
    for (const auto& [c, sigma] : test::grid()) {
      const double tree = binomial_price(c, sigma, 501, Exercise::European, Tree::LeisenReimer);
      CAPTURE(c.strike);
      CAPTURE(c.expiry);
      CAPTURE(sigma);
      CHECK(std::fabs(tree - bs_price(c, sigma)) < 1e-4);
    }
  }

  TEST_CASE("Leisen-Reimer raises an even step count by one") {
    const Contract put{OptionType::Put, 100, 110, 0.5, 0.03, 0.01};
    for (const Exercise ex : {Exercise::European, Exercise::American}) {
      CHECK(binomial_price(put, 0.3, 100, ex, Tree::LeisenReimer) ==
            binomial_price(put, 0.3, 101, ex, Tree::LeisenReimer));
      CHECK(binomial_price(put, 0.3, 2, ex, Tree::LeisenReimer) ==
            binomial_price(put, 0.3, 3, ex, Tree::LeisenReimer));
    }
  }

  TEST_CASE("Leisen-Reimer American exercise") {
    for (const auto& [c, sigma] : test::grid()) {
      const double am = binomial_price(c, sigma, 301, Exercise::American, Tree::LeisenReimer);
      const double eu = binomial_price(c, sigma, 301, Exercise::European, Tree::LeisenReimer);
      const double intrinsic =
          std::max(c.type == OptionType::Call ? c.spot - c.strike : c.strike - c.spot, 0.0);
      CHECK(am >= eu - 1e-12);
      CHECK(am >= intrinsic - 1e-12);
    }
    const Contract call{OptionType::Call, 100, 95, 1, 0.05, 0.0};
    CHECK(binomial_price(call, 0.3, 501, Exercise::American, Tree::LeisenReimer) ==
          doctest::Approx(binomial_price(call, 0.3, 501, Exercise::European, Tree::LeisenReimer))
              .epsilon(1e-12));
    // The two trees agree on an American put (S = K = 100, T = 1, r = 5%, vol = 20%). At
    // 20,000 steps they give 6.09036 and 6.09033, both rising towards about 6.0904, and
    // Leisen-Reimer at 1001 steps is closer than CRR at 2000.
    const Contract put{OptionType::Put, 100, 100, 1, 0.05, 0.0};
    const double lr = binomial_price(put, 0.2, 1001, Exercise::American, Tree::LeisenReimer);
    const double crr = binomial_price(put, 0.2, 2000, Exercise::American);
    CHECK(lr == doctest::Approx(6.0904).epsilon(1e-4));
    CHECK(std::fabs(lr - 6.0904) < std::fabs(crr - 6.0904));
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
    // At 10% vol CRR still fails (0.1 sqrt(0.1) < 0.5 / 10), but Leisen-Reimer, whose p is in
    // (0, 1) by construction, prices it. d2 is about 4.9, far inside 6 sqrt(11).
    CHECK(std::isnan(binomial_price(drift, 0.1, 10, Exercise::European)));
    CHECK(binomial_price(drift, 0.1, 10, Exercise::European, Tree::LeisenReimer) ==
          doctest::Approx(bs_price(drift, 0.1)).epsilon(1e-3));
    for (const int steps : {0, -1, kMaxBinomialSteps + 1}) {
      CHECK(std::isnan(binomial_price(c, 0.2, steps, Exercise::European, Tree::LeisenReimer)));
    }
    CHECK(std::isnan(binomial_price(c, -0.2, 11, Exercise::American, Tree::LeisenReimer)));
    // |d2| far beyond 6 sqrt(steps): h(d2) rounds to exactly 1 and the tree cannot be built.
    const Contract far{OptionType::Call, 1e40, 1e-40, 0.01, 0.0, 0.0};
    CHECK(std::isnan(binomial_price(far, 0.01, 11, Exercise::European, Tree::LeisenReimer)));
  }
}
