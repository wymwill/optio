#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>
#include <utility>

#include "grid.hpp"
#include "optio/black_scholes.hpp"
#include "optio/normal.hpp"

using namespace optio;

namespace {

Contract make(OptionType type, double s, double k, double t, double r, double q = 0.0) {
  return {type, s, k, t, r, q};
}

}  // namespace

TEST_SUITE("normal distribution") {
  TEST_CASE("known values") {
    CHECK(norm_cdf(0.0) == doctest::Approx(0.5).epsilon(1e-15));
    CHECK(norm_cdf(1.96) == doctest::Approx(0.9750021048517795).epsilon(1e-14));
    CHECK(norm_pdf(0.0) == doctest::Approx(0.3989422804014327).epsilon(1e-15));
  }
  TEST_CASE("symmetry N(x) + N(-x) == 1") {
    for (double x = -8.0; x <= 8.0; x += 0.25) {
      CHECK(norm_cdf(x) + norm_cdf(-x) == doctest::Approx(1.0).epsilon(1e-15));
    }
  }
  TEST_CASE("the far left tail keeps relative precision") {
    // N(-10) = 7.6198530241605e-24. 1 + erf(x) would return exactly 0 here.
    CHECK(norm_cdf(-10.0) == doctest::Approx(7.619853024160527e-24).epsilon(1e-12));
  }
}

TEST_SUITE("black-scholes") {
  TEST_CASE("textbook reference values (S=K=100, T=1, r=5%, vol=20%)") {
    const auto call = bs_price_and_greeks(make(OptionType::Call, 100, 100, 1, 0.05), 0.2);
    CHECK(call.price == doctest::Approx(10.450583572185565).epsilon(1e-12));
    CHECK(call.greeks.delta == doctest::Approx(0.6368306511756191).epsilon(1e-12));
    CHECK(call.greeks.gamma == doctest::Approx(0.018762017345846895).epsilon(1e-12));
    CHECK(call.greeks.vega == doctest::Approx(37.52403469169379).epsilon(1e-12));
    const auto put = bs_price_and_greeks(make(OptionType::Put, 100, 100, 1, 0.05), 0.2);
    CHECK(put.price == doctest::Approx(5.573526022256971).epsilon(1e-12));
    CHECK(put.greeks.delta == doctest::Approx(0.6368306511756191 - 1.0).epsilon(1e-12));
  }

  TEST_CASE("Hull, Options Futures and Other Derivatives, Example 15.6") {
    // S=42, K=40, r=10%, vol=20%, T=0.5: c = 4.76, p = 0.81 (to the cent).
    CHECK(bs_price(make(OptionType::Call, 42, 40, 0.5, 0.1), 0.2) ==
          doctest::Approx(4.76).epsilon(0.001));
    CHECK(bs_price(make(OptionType::Put, 42, 40, 0.5, 0.1), 0.2) ==
          doctest::Approx(0.81).epsilon(0.005));
  }

  TEST_CASE("put-call parity: C - P = S e^{-qT} - K e^{-rT} on the whole grid") {
    for (const auto& [c, sigma] : test::grid()) {
      if (c.type == OptionType::Put) continue;
      Contract put = c;
      put.type = OptionType::Put;
      const double lhs = bs_price(c, sigma) - bs_price(put, sigma);
      const double rhs =
          c.spot * std::exp(-c.dividend * c.expiry) - c.strike * std::exp(-c.rate * c.expiry);
      CHECK(lhs == doctest::Approx(rhs).epsilon(1e-10).scale(c.spot));
    }
  }

  TEST_CASE("prices respect the no-arbitrage bounds") {
    for (const auto& [c, sigma] : test::grid()) {
      const double price = bs_price(c, sigma);
      const PriceBounds b = bs_bounds(c);
      CHECK(price >= b.lower - 1e-12);
      CHECK(price <= b.upper + 1e-12);
    }
  }

  TEST_CASE("the closed-form Greeks match central finite differences on the whole grid") {
    for (const auto& [c, sigma] : test::grid()) {
      const Greeks g = bs_price_and_greeks(c, sigma).greeks;
      const auto bumped = [&](auto field, double h) {
        Contract up = c;
        Contract down = c;
        field(up) += h;
        field(down) -= h;
        return std::pair{bs_price(up, sigma), bs_price(down, sigma)};
      };
      // Bump size scales with the typical move, sigma sqrt(T): a fixed 0.1% bump is far too
      // coarse for a 2-week 5%-vol option, whose gamma is concentrated in a tiny spot range.
      const double hs = 1e-3 * c.spot * sigma * std::sqrt(c.expiry);
      const auto [s_up, s_down] = bumped([](Contract& x) -> double& { return x.spot; }, hs);
      const double mid = bs_price(c, sigma);
      CAPTURE(c.strike);
      CAPTURE(c.expiry);
      CAPTURE(sigma);
      CHECK(g.delta == doctest::Approx((s_up - s_down) / (2 * hs)).epsilon(1e-5).scale(1));
      CHECK(g.gamma ==
            doctest::Approx((s_up - 2 * mid + s_down) / (hs * hs)).epsilon(1e-3).scale(1e-3));

      const double hv = 1e-5;
      const double vega_fd = (bs_price(c, sigma + hv) - bs_price(c, sigma - hv)) / (2 * hv);
      CHECK(g.vega == doctest::Approx(vega_fd).epsilon(1e-5).scale(1e-2));

      const double hr = 1e-6;
      const auto [r_up, r_down] = bumped([](Contract& x) -> double& { return x.rate; }, hr);
      CHECK(g.rho == doctest::Approx((r_up - r_down) / (2 * hr)).epsilon(1e-5).scale(1e-2));

      // Theta is dV/dt as time passes, i.e. MINUS the derivative with respect to expiry.
      const double ht = std::min(1e-5, c.expiry / 4);
      const auto [t_up, t_down] = bumped([](Contract& x) -> double& { return x.expiry; }, ht);
      CHECK(g.theta == doctest::Approx(-(t_up - t_down) / (2 * ht)).epsilon(1e-4).scale(1e-1));
    }
  }

  TEST_CASE("gamma and vega are identical for a call and a put") {
    for (const auto& [c, sigma] : test::grid()) {
      Contract other = c;
      other.type = c.type == OptionType::Call ? OptionType::Put : OptionType::Call;
      const Greeks a = bs_price_and_greeks(c, sigma).greeks;
      const Greeks b = bs_price_and_greeks(other, sigma).greeks;
      CHECK(a.gamma == doctest::Approx(b.gamma).epsilon(1e-12));
      CHECK(a.vega == doctest::Approx(b.vega).epsilon(1e-12));
    }
  }

  TEST_CASE("at expiry the price is the payoff") {
    CHECK(bs_price(make(OptionType::Call, 105, 100, 0, 0.05), 0.2) == 5.0);
    CHECK(bs_price(make(OptionType::Call, 95, 100, 0, 0.05), 0.2) == 0.0);
    CHECK(bs_price(make(OptionType::Put, 95, 100, 0, 0.05), 0.2) == 5.0);
    const auto g = bs_price_and_greeks(make(OptionType::Put, 95, 100, 0, 0.05), 0.2).greeks;
    CHECK(g.delta == -1.0);
    CHECK(g.gamma == 0.0);
  }

  TEST_CASE("zero volatility gives the discounted forward payoff") {
    const Contract c = make(OptionType::Call, 100, 100, 1, 0.05);
    CHECK(bs_price(c, 0.0) == doctest::Approx(100.0 - 100.0 * std::exp(-0.05)));
    CHECK(bs_price(c, 0.0) == doctest::Approx(bs_bounds(c).lower));
  }

  TEST_CASE("price increases with volatility (vega > 0) and approaches the upper bound") {
    const Contract c = make(OptionType::Call, 100, 120, 1, 0.02, 0.01);
    double previous = bs_price(c, 0.01);
    for (double sigma = 0.02; sigma < 5.0; sigma += 0.05) {
      const double price = bs_price(c, sigma);
      CHECK(price > previous);
      previous = price;
    }
    CHECK(bs_price(c, 50.0) == doctest::Approx(bs_bounds(c).upper).epsilon(1e-6));
  }
}
