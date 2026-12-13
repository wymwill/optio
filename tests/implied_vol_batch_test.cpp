#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <limits>
#include <vector>

#include "grid.hpp"
#include "optio/black_scholes.hpp"
#include "optio/implied_vol.hpp"

using namespace optio;

namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

struct Rows {
  std::vector<OptionType> type;
  std::vector<double> spot, strike, expiry, rate, dividend, price;

  void add(const Contract& c, double target) {
    type.push_back(c.type);
    spot.push_back(c.spot);
    strike.push_back(c.strike);
    expiry.push_back(c.expiry);
    rate.push_back(c.rate);
    dividend.push_back(c.dividend);
    price.push_back(target);
  }
  [[nodiscard]] std::size_t size() const { return price.size(); }
  [[nodiscard]] Contract contract(std::size_t i) const {
    return {type[i], spot[i], strike[i], expiry[i], rate[i], dividend[i]};
  }
  [[nodiscard]] IvBatch view() const { return {type, spot, strike, expiry, rate, dividend, price}; }
};

// Every grid contract priced at its vol, at both bounds, just inside both bounds, beyond them
// and at NaN, plus contracts outside the domain. Each status the solver can return appears.
Rows whole_grid() {
  Rows rows;
  for (const auto& [c, sigma] : test::grid()) {
    const PriceBounds b = bs_bounds(c);
    rows.add(c, bs_price(c, sigma));
    rows.add(c, b.lower);
    rows.add(c, b.upper);
    rows.add(c, b.lower + 1e-6 * c.spot);
    rows.add(c, b.upper - 1e-6 * c.spot);
    rows.add(c, b.lower - 1.0);
    rows.add(c, kNaN);
  }
  rows.add({OptionType::Call, 100, 100, 0.0, 0.05, 0.0}, 5.0);    // expired
  rows.add({OptionType::Put, -1.0, 100, 1.0, 0.05, 0.0}, 5.0);    // negative spot
  rows.add({OptionType::Put, 100, 100, 1.0, kNaN, 0.0}, 5.0);     // NaN rate
  rows.add({OptionType::Call, 100, 100, 1.0, 0.05, 1e300}, 5.0);  // dividend out of domain
  return rows;
}

std::vector<IvResult> solve(const Rows& rows, const IvOptions& options = {}) {
  std::vector<IvResult> out(rows.size());
  implied_vol_batch(rows.view(), out, options);
  return out;
}

}  // namespace

TEST_SUITE("batch implied volatility") {
  TEST_CASE("matches the scalar solver's status and sigma on the whole grid") {
    const Rows rows = whole_grid();
    const std::vector<IvResult> batch = solve(rows);
    int solved = 0;
    int same_iterations = 0;
    double worst_sigma = 0.0;
    double worst_price = 0.0;
    for (std::size_t i = 0; i < rows.size(); ++i) {
      const Contract c = rows.contract(i);
      const IvResult scalar = implied_vol(c, rows.price[i]);
      const IvResult& b = batch[i];
      CAPTURE(i);
      CAPTURE(c.strike);
      CAPTURE(c.expiry);
      CAPTURE(rows.price[i]);
      REQUIRE(b.status == scalar.status);
      CHECK(!std::isnan(b.sigma));
      CHECK(std::abs(b.iterations - scalar.iterations) <= 1);
      if (b.iterations == scalar.iterations) ++same_iterations;
      if (scalar.status != IvStatus::Ok) {
        CHECK(b.sigma == 0.0);
        continue;
      }
      // Both stop once the price is within 1e-10 of the target, so the sigmas agree within
      // twice that price error turned into a sigma error through vega, or within the bracket
      // width when the solver stopped on that instead.
      const double vega = bs_price_and_greeks(c, scalar.sigma).greeks.vega;
      const double sigma_error = std::fabs(b.sigma - scalar.sigma);
      CHECK(sigma_error <= std::max(1e-11, 2.5e-10 / vega));
      const double price_error = std::fabs(bs_price(c, b.sigma) - rows.price[i]);
      CHECK(price_error <= 1e-10 + 1e-13 * c.spot);
      worst_sigma = std::max(worst_sigma, sigma_error);
      worst_price = std::max(worst_price, price_error);
      ++solved;
    }
    CHECK(solved > 2'000);
    MESSAGE(rows.size() << " rows, " << solved << " solved, worst sigma difference " << worst_sigma
                        << ", worst price error " << worst_price << ", " << same_iterations
                        << " with the same evaluation count");
  }

  TEST_CASE("larger batches than one block give the same results row by row") {
    // Odd lengths and a shift, so blocks end in the middle of the grid at different places.
    const Rows rows = whole_grid();
    const std::vector<IvResult> whole = solve(rows);
    for (const std::size_t offset : {std::size_t{1}, std::size_t{255}, std::size_t{999}}) {
      Rows shifted;
      for (std::size_t i = offset; i < rows.size(); ++i) {
        shifted.add(rows.contract(i), rows.price[i]);
      }
      const std::vector<IvResult> out = solve(shifted);
      for (std::size_t i = 0; i < out.size(); ++i) {
        CAPTURE(i);
        CHECK(out[i].status == whole[i + offset].status);
        CHECK(out[i].sigma == whole[i + offset].sigma);
        CHECK(out[i].iterations == whole[i + offset].iterations);
      }
    }
  }

  TEST_CASE("options are applied as in the scalar solver") {
    const Rows rows = whole_grid();
    IvOptions tight;
    tight.sigma_max = 1.0;
    IvOptions few;
    few.max_iterations = 2;
    IvOptions loose;
    loose.price_tolerance = 1e-4;
    loose.sigma_tolerance = 1e-6;
    for (const IvOptions& o : {tight, few, loose}) {
      const std::vector<IvResult> out = solve(rows, o);
      for (std::size_t i = 0; i < rows.size(); ++i) {
        const IvResult scalar = implied_vol(rows.contract(i), rows.price[i], o);
        CAPTURE(i);
        CHECK(out[i].status == scalar.status);
        CHECK(std::abs(out[i].iterations - scalar.iterations) <= 1);
        if (scalar.status == IvStatus::Ok) {
          CHECK(out[i].sigma == doctest::Approx(scalar.sigma).epsilon(1e-6));
        }
      }
    }
  }

  TEST_CASE("unusable options make every row InvalidInput") {
    const Rows rows = whole_grid();
    IvOptions nan_cap;
    nan_cap.sigma_max = kNaN;
    IvOptions no_iterations;
    no_iterations.max_iterations = 0;
    IvOptions negative_tolerance;
    negative_tolerance.price_tolerance = -1.0;
    for (const IvOptions& o : {nan_cap, no_iterations, negative_tolerance}) {
      for (const IvResult& r : solve(rows, o)) {
        CHECK(r.status == IvStatus::InvalidInput);
        CHECK(r.sigma == 0.0);
        CHECK(r.iterations == 0);
      }
    }
  }

  TEST_CASE("a vol above sigma_max is reported, not clamped") {
    Rows rows;
    const Contract c{OptionType::Put, 100, 100, 0.1, 0.0, 0.0};
    rows.add(c, bs_price(c, 15.0));
    rows.add(c, bs_price(c, 4.0));
    const std::vector<IvResult> out = solve(rows);
    CHECK(out[0].status == IvStatus::AboveUpperBound);
    CHECK(out[0].sigma == 0.0);
    REQUIRE(out[1].status == IvStatus::Ok);
    CHECK(out[1].sigma == doctest::Approx(4.0).epsilon(1e-8));
  }

  TEST_CASE("an empty batch writes nothing") {
    const Rows rows;
    std::vector<IvResult> out;
    implied_vol_batch(rows.view(), out);
    CHECK(out.empty());
  }
}
