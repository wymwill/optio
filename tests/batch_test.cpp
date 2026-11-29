#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "grid.hpp"
#include "optio/batch.hpp"
#include "optio/black_scholes.hpp"

using namespace optio;

namespace {

// The grid as a structure of arrays, plus the degenerate cases the batch handles without a
// branch: zero expiry and zero vol, in and out of the money.
struct Columns {
  std::vector<OptionType> type;
  std::vector<double> spot, strike, expiry, rate, dividend, sigma;

  void add(const Contract& c, double vol) {
    type.push_back(c.type);
    spot.push_back(c.spot);
    strike.push_back(c.strike);
    expiry.push_back(c.expiry);
    rate.push_back(c.rate);
    dividend.push_back(c.dividend);
    sigma.push_back(vol);
  }
  [[nodiscard]] Contract contract(std::size_t i) const {
    return {type[i], spot[i], strike[i], expiry[i], rate[i], dividend[i]};
  }
  [[nodiscard]] ContractBatch view() const {
    return {type, spot, strike, expiry, rate, dividend, sigma};
  }
};

Columns grid_columns() {
  Columns cols;
  for (const auto& [c, vol] : test::grid()) cols.add(c, vol);
  for (const OptionType type : {OptionType::Call, OptionType::Put}) {
    for (const double strike : {90.0, 100.0, 110.0}) {
      cols.add({type, 100.0, strike, 0.0, 0.05, 0.0}, 0.2);   // expired
      cols.add({type, 100.0, strike, 1.0, 0.05, 0.02}, 0.0);  // zero vol
    }
  }
  return cols;
}

}  // namespace

TEST_SUITE("batch pricing") {
  TEST_CASE("equals bs_price element by element on the grid and degenerate cases") {
    const Columns cols = grid_columns();
    std::vector<double> out(cols.spot.size(), -1.0);
    bs_price_batch(cols.view(), out);
    double worst = 0.0;
    for (std::size_t i = 0; i < out.size(); ++i) {
      const double expected = bs_price(cols.contract(i), cols.sigma[i]);
      CAPTURE(i);
      // Same formula, but exp, log and N come from fast_math.hpp, whose absolute errors are
      // around 1e-16. Scaled by spot that leaves the price within about 1e-14 of the scalar one.
      const double error = std::fabs(out[i] - expected) / cols.spot[i];
      worst = std::max(worst, error);
      CHECK(error <= 1e-14);
    }
    MESSAGE("worst batch error " << worst << " times spot");
  }

  TEST_CASE("an empty batch writes nothing") {
    const Columns cols;
    std::vector<double> out;
    bs_price_batch(cols.view(), out);
    CHECK(out.empty());
  }
}
