#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

#include "grid.hpp"
#include "optio/black76.hpp"
#include "optio/black_scholes.hpp"
#include "optio/implied_vol.hpp"
#include "optio/normal.hpp"

using namespace optio;

namespace {

FuturesContract make(OptionType type, double f, double k, double t, double r) {
  return {type, f, k, t, r};
}

// The shared grid as futures contracts: its spot of 100 becomes the forward. The grid repeats
// every contract for two dividend yields, which Black 76 does not have, so keep one copy.
struct FuturesCase {
  FuturesContract contract;
  double sigma;
};

std::vector<FuturesCase> futures_grid() {
  std::vector<FuturesCase> out;
  for (const auto& [c, sigma] : test::grid()) {
    if (c.dividend != 0.0) continue;
    out.push_back({{c.type, c.spot, c.strike, c.expiry, c.rate}, sigma});
  }
  return out;
}

// Black 76 written out from the textbook formula, independent of the library's code path.
double textbook(const FuturesContract& f, double sigma) {
  const double v = sigma * std::sqrt(f.expiry);
  const double d1 = (std::log(f.forward / f.strike) + 0.5 * v * v) / v;
  const double d2 = d1 - v;
  const double df = std::exp(-f.rate * f.expiry);
  if (f.type == OptionType::Call) {
    return df * (f.forward * norm_cdf(d1) - f.strike * norm_cdf(d2));
  }
  return df * (f.strike * norm_cdf(-d2) - f.forward * norm_cdf(-d1));
}

}  // namespace

TEST_SUITE("black 76") {
  TEST_CASE("reference values (F = K = 100, T = 1, r = 5%, vol = 20%)") {
    const auto call = b76_price_and_greeks(make(OptionType::Call, 100, 100, 1, 0.05), 0.2);
    CHECK(call.price == doctest::Approx(7.57708214642728).epsilon(1e-12));
    CHECK(call.greeks.delta == doctest::Approx(0.5135001229824934).epsilon(1e-12));
    CHECK(call.greeks.gamma == doctest::Approx(0.018879647164532515).epsilon(1e-12));
    CHECK(call.greeks.vega == doctest::Approx(37.75929432906503).epsilon(1e-12));
    CHECK(call.greeks.theta == doctest::Approx(-3.3970753255851394).epsilon(1e-12));
    CHECK(call.greeks.rho == doctest::Approx(-7.57708214642728).epsilon(1e-12));
    // At the money forward a call and a put are worth the same.
    CHECK(b76_price(make(OptionType::Put, 100, 100, 1, 0.05), 0.2) ==
          doctest::Approx(call.price).epsilon(1e-12));
  }

  TEST_CASE("Haug, Black 76 example (F = K = 19, T = 0.75, r = 10%, vol = 28%)") {
    // c = p = 1.7011 to four decimals.
    CHECK(b76_price(make(OptionType::Call, 19, 19, 0.75, 0.10), 0.28) ==
          doctest::Approx(1.7011).epsilon(1e-4));
    CHECK(b76_price(make(OptionType::Put, 19, 19, 0.75, 0.10), 0.28) ==
          doctest::Approx(1.7011).epsilon(1e-4));
  }

  TEST_CASE("Hull, Black's model put on a futures price (F = K = 20, T = 4 months, r = 9%)") {
    // p = 1.12 to the cent.
    CHECK(b76_price(make(OptionType::Put, 20, 20, 4.0 / 12.0, 0.09), 0.25) ==
          doctest::Approx(1.12).epsilon(0.005));
  }

  TEST_CASE("equals the textbook formula on the whole grid") {
    for (const auto& [f, sigma] : futures_grid()) {
      CHECK(b76_price(f, sigma) == doctest::Approx(textbook(f, sigma)).epsilon(1e-12).scale(1e-12));
    }
  }

  TEST_CASE("put call parity: C - P = e^{-rT} (F - K) on the whole grid") {
    for (const auto& [f, sigma] : futures_grid()) {
      if (f.type == OptionType::Put) continue;
      FuturesContract put = f;
      put.type = OptionType::Put;
      const double lhs = b76_price(f, sigma) - b76_price(put, sigma);
      const double rhs = std::exp(-f.rate * f.expiry) * (f.forward - f.strike);
      CHECK(lhs == doctest::Approx(rhs).epsilon(1e-10).scale(f.forward));
    }
  }

  TEST_CASE("prices respect the no arbitrage bounds") {
    for (const auto& [f, sigma] : futures_grid()) {
      const double price = b76_price(f, sigma);
      const PriceBounds b = b76_bounds(f);
      const double df = std::exp(-f.rate * f.expiry);
      const bool call = f.type == OptionType::Call;
      const double payoff = call ? f.forward - f.strike : f.strike - f.forward;
      CHECK(b.lower == doctest::Approx(df * std::max(payoff, 0.0)));
      CHECK(b.upper == doctest::Approx(df * (call ? f.forward : f.strike)));
      CHECK(price >= b.lower - 1e-12);
      CHECK(price <= b.upper + 1e-12);
    }
  }

  TEST_CASE("the closed form Greeks match central finite differences on the whole grid") {
    for (const auto& [f, sigma] : futures_grid()) {
      const Greeks g = b76_price_and_greeks(f, sigma).greeks;
      const auto bumped = [&](auto field, double h) {
        FuturesContract up = f;
        FuturesContract down = f;
        field(up) += h;
        field(down) -= h;
        return std::pair{b76_price(up, sigma), b76_price(down, sigma)};
      };
      const double hf = 1e-3 * f.forward * sigma * std::sqrt(f.expiry);
      const auto [f_up, f_down] =
          bumped([](FuturesContract& x) -> double& { return x.forward; }, hf);
      const double mid = b76_price(f, sigma);
      CAPTURE(f.strike);
      CAPTURE(f.expiry);
      CAPTURE(sigma);
      CHECK(g.delta == doctest::Approx((f_up - f_down) / (2 * hf)).epsilon(1e-5).scale(1));
      CHECK(g.gamma ==
            doctest::Approx((f_up - 2 * mid + f_down) / (hf * hf)).epsilon(1e-3).scale(1e-3));

      const double hv = 1e-5;
      const double vega_fd = (b76_price(f, sigma + hv) - b76_price(f, sigma - hv)) / (2 * hv);
      CHECK(g.vega == doctest::Approx(vega_fd).epsilon(1e-5).scale(1e-2));

      // Rho holds the forward fixed while the rate moves, so only the discount factor changes.
      const double hr = 1e-6;
      const auto [r_up, r_down] = bumped([](FuturesContract& x) -> double& { return x.rate; }, hr);
      CHECK(g.rho == doctest::Approx((r_up - r_down) / (2 * hr)).epsilon(1e-5).scale(1e-2));

      const double ht = std::min(1e-5, f.expiry / 4);
      const auto [t_up, t_down] =
          bumped([](FuturesContract& x) -> double& { return x.expiry; }, ht);
      CHECK(g.theta == doctest::Approx(-(t_up - t_down) / (2 * ht)).epsilon(1e-4).scale(1e-1));
    }
  }

  TEST_CASE("rho is minus T times the price") {
    for (const auto& [f, sigma] : futures_grid()) {
      const PriceAndGreeks pg = b76_price_and_greeks(f, sigma);
      CHECK(pg.greeks.rho == doctest::Approx(-f.expiry * pg.price).epsilon(1e-15));
    }
  }

  TEST_CASE("matches Black Scholes on the equivalent contract, except for rho") {
    for (const auto& [f, sigma] : futures_grid()) {
      const Contract c = as_black_scholes(f);
      CHECK(c.spot == f.forward);
      CHECK(c.dividend == f.rate);
      const PriceAndGreeks a = b76_price_and_greeks(f, sigma);
      const PriceAndGreeks b = bs_price_and_greeks(c, sigma);
      CHECK(a.price == b.price);
      CHECK(a.greeks.delta == b.greeks.delta);
      CHECK(a.greeks.gamma == b.greeks.gamma);
      CHECK(a.greeks.vega == b.greeks.vega);
      CHECK(a.greeks.theta == b.greeks.theta);
    }
  }

  TEST_CASE("implied vol on the equivalent contract recovers the Black 76 vol") {
    const FuturesContract f = make(OptionType::Call, 80, 85, 0.5, 0.03);
    const IvResult iv = implied_vol(as_black_scholes(f), b76_price(f, 0.35));
    REQUIRE(iv.status == IvStatus::Ok);
    CHECK(iv.sigma == doctest::Approx(0.35).epsilon(1e-10));
  }

  TEST_CASE("at expiry and at zero vol the price is the discounted payoff of the forward") {
    CHECK(b76_price(make(OptionType::Call, 105, 100, 0, 0.05), 0.2) == 5.0);
    CHECK(b76_price(make(OptionType::Put, 95, 100, 0, 0.05), 0.2) == 5.0);
    CHECK(b76_price(make(OptionType::Call, 95, 100, 0, 0.05), 0.2) == 0.0);
    const FuturesContract f = make(OptionType::Call, 110, 100, 1, 0.05);
    CHECK(b76_price(f, 0.0) == doctest::Approx(10.0 * std::exp(-0.05)));
    const Greeks g = b76_price_and_greeks(f, 0.0).greeks;
    CHECK(g.delta == doctest::Approx(std::exp(-0.05)));
    CHECK(g.gamma == 0.0);
    CHECK(g.vega == 0.0);
    CHECK(g.theta == 0.0);
    CHECK(g.rho == 0.0);
  }

  TEST_CASE("is_valid follows the Black Scholes domain") {
    CHECK(is_valid(make(OptionType::Call, 100, 100, 1, 0.05)));
    CHECK(!is_valid(make(OptionType::Call, 0.0, 100, 1, 0.05)));
    CHECK(!is_valid(make(OptionType::Call, 100, 100, -1, 0.05)));
    CHECK(!is_valid(make(OptionType::Call, 100, 100, 1, kMaxRate * 2)));
    CHECK(!is_valid(make(OptionType::Call, 100, 100, 1, std::nan(""))));
  }
}
