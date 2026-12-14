// Optio against QuantLib on the 960 contract grid.
//
// tests/data/quantlib_reference.csv is written by tools/quantlib_check.py with the QuantLib
// Python package and committed, so this test needs no QuantLib to run. Each row holds the
// grid contract and three QuantLib prices: the European closed form, and the American price
// from a Leisen Reimer tree with 401 and with 4001 steps.

#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "grid.hpp"
#include "optio/binomial.hpp"
#include "optio/black_scholes.hpp"

using namespace optio;

namespace {

struct Row {
  Contract contract;
  double sigma = 0.0;
  double european = 0.0;
  double american_lr401 = 0.0;
  double american_lr4001 = 0.0;
};

// Parses the reference file. Returns an empty vector if it cannot be read or a line is
// malformed, so the row count check below fails with a clear message.
std::vector<Row> read_reference() {
  std::ifstream file(OPTIO_TEST_DATA_DIR "/quantlib_reference.csv");
  std::vector<Row> rows;
  std::string line;
  if (!std::getline(file, line)) return {};  // header
  while (std::getline(file, line)) {
    std::vector<std::string> fields;
    std::stringstream stream(line);
    std::string field;
    while (std::getline(stream, field, ',')) fields.push_back(field);
    if (fields.size() != 10 || (fields[0] != "call" && fields[0] != "put")) return {};
    double v[9];
    for (std::size_t i = 0; i < 9; ++i) {
      char* end = nullptr;
      v[i] = std::strtod(fields[i + 1].c_str(), &end);
      if (end == fields[i + 1].c_str() || *end != '\0') return {};
    }
    Row r;
    r.contract = {
        fields[0] == "call" ? OptionType::Call : OptionType::Put, v[0], v[1], v[2], v[3], v[4]};
    r.sigma = v[5];
    r.european = v[6];
    r.american_lr401 = v[7];
    r.american_lr4001 = v[8];
    rows.push_back(r);
  }
  return rows;
}

}  // namespace

TEST_SUITE("quantlib") {
  TEST_CASE("the reference file holds the test grid, in order") {
    const std::vector<Row> rows = read_reference();
    const std::vector<test::Case> cases = test::grid();
    REQUIRE(rows.size() == cases.size());
    for (std::size_t i = 0; i < rows.size(); ++i) {
      const Contract& a = rows[i].contract;
      const Contract& b = cases[i].contract;
      CAPTURE(i);
      CHECK(a.type == b.type);
      CHECK(a.spot == b.spot);
      CHECK(a.strike == b.strike);
      CHECK(a.expiry == b.expiry);
      CHECK(a.rate == b.rate);
      CHECK(a.dividend == b.dividend);
      CHECK(rows[i].sigma == cases[i].sigma);
    }
  }

  TEST_CASE("European price equals the QuantLib closed form") {
    const std::vector<Row> rows = read_reference();
    REQUIRE(rows.size() == 960);
    double worst = 0.0;
    for (const Row& r : rows) {
      const double diff = std::fabs(bs_price(r.contract, r.sigma) - r.european);
      worst = std::max(worst, diff);
      CAPTURE(r.contract.strike);
      CAPTURE(r.contract.expiry);
      CAPTURE(r.sigma);
      CHECK(diff <= 1e-12 * r.contract.spot);
    }
    MESSAGE("largest European difference " << worst);
  }

  TEST_CASE("American Leisen Reimer price against the QuantLib trees") {
    const std::vector<Row> rows = read_reference();
    REQUIRE(rows.size() == 960);
    double worst_same = 0.0;
    double worst_fine = 0.0;
    for (const Row& r : rows) {
      const double optio =
          binomial_price(r.contract, r.sigma, 401, Exercise::American, Tree::LeisenReimer);
      const double same = std::fabs(optio - r.american_lr401);
      const double fine = std::fabs(optio - r.american_lr4001);
      worst_same = std::max(worst_same, same);
      worst_fine = std::max(worst_fine, fine);
      CAPTURE(r.contract.type == OptionType::Call);
      CAPTURE(r.contract.strike);
      CAPTURE(r.contract.expiry);
      CAPTURE(r.contract.rate);
      CAPTURE(r.contract.dividend);
      CAPTURE(r.sigma);
      CHECK(same <= 1e-10 * r.contract.spot);  // the same tree, so only rounding differs
      CHECK(fine <= 2e-4 * r.contract.spot);   // the tree error at 401 steps
    }
    MESSAGE("largest American difference, same 401 step tree " << worst_same);
    MESSAGE("largest American difference, against 4001 steps " << worst_fine);
  }
}
