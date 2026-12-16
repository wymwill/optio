// Reading an option chain and recovering its smile.
//
// tests/data/synthetic_chain.csv is written by tools/make_chain.py from a known smile and
// committed. It is synthetic, not market data. Each mid is the Black Scholes price at the vol in
// its true_vol column, so solving the mids must give that column back.

#include <doctest/doctest.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <random>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "optio/black_scholes.hpp"
#include "optio/chain.hpp"
#include "optio/implied_vol.hpp"

using namespace optio;

namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();

const ChainLayout kPlain = {0, 1, 2, 3, 4, 5};  // strike,type,expiry,bid,ask

// A chain read into columns, solved with implied_vol_batch.
struct Chain {
  double spot = 0.0;
  double rate = 0.0;
  double dividend = 0.0;
  std::vector<OptionType> type;
  std::vector<double> strike, expiry, bid, ask, mid, true_vol;
  std::vector<IvResult> iv;

  void add(const ChainQuote& q, double vol) {
    type.push_back(q.type);
    strike.push_back(q.strike);
    expiry.push_back(q.expiry);
    bid.push_back(q.bid);
    ask.push_back(q.ask);
    mid.push_back(chain_mid(q.bid, q.ask));
    true_vol.push_back(vol);
  }
  [[nodiscard]] std::size_t size() const { return type.size(); }
  [[nodiscard]] Contract contract(std::size_t i) const {
    return {type[i], spot, strike[i], expiry[i], rate, dividend};
  }
  void solve() {
    const std::vector<double> spots(size(), spot), rates(size(), rate), divs(size(), dividend);
    iv.assign(size(), IvResult{});
    implied_vol_batch({type, spots, strike, expiry, rates, divs, mid}, iv);
  }
};

// The vol of a test smile, quadratic in log moneyness, steeper for short expiries.
double test_smile(double spot, double rate, double dividend, double strike, double expiry) {
  const double k = std::log(strike / (spot * std::exp((rate - dividend) * expiry)));
  return 0.2 + 0.03 * std::exp(-expiry) - 0.08 / std::sqrt(expiry) * k +
         0.3 / std::sqrt(expiry) * k * k;
}

// Text of a chain priced from test_smile with columns in an unusual order and an extra column,
// as a file from another program might have. Every quote is mid +- a half spread.
std::vector<std::string> synthetic_lines(double spot, double rate, double dividend) {
  std::vector<std::string> lines = {"# made in the test", "Ask, Bid ,TYPE,note,Expiry,Strike"};
  char text[256];
  for (const double expiry : {0.05, 0.2, 0.75, 2.0}) {
    for (double strike = 60.0; strike <= 140.0; strike += 4.0) {
      const double vol = test_smile(spot, rate, dividend, strike, expiry);
      for (const OptionType type : {OptionType::Call, OptionType::Put}) {
        const double price = bs_price({type, spot, strike, expiry, rate, dividend}, vol);
        const double half = 0.005 + 0.02 * price;
        if (price - half < 0.005) continue;
        std::snprintf(text, sizeof text, "%.17g,%.17g,%s,x,%.17g,%.17g\r", price + half,
                      price - half, type == OptionType::Call ? "C" : "p", expiry, strike);
        lines.emplace_back(text);
      }
    }
  }
  return lines;
}

double parse_double(const std::string& text) {
  char* end = nullptr;
  const double x = std::strtod(text.c_str(), &end);
  return end == text.c_str() || *end != '\0' ? kNaN : x;
}

}  // namespace

TEST_SUITE("option chain") {
  TEST_CASE("comments and blank lines are skipped") {
    CHECK(is_chain_comment(""));
    CHECK(is_chain_comment("  \t\r"));
    CHECK(is_chain_comment("# note"));
    CHECK(is_chain_comment("   #indented"));
    CHECK_FALSE(is_chain_comment("strike,type"));
    CHECK_FALSE(is_chain_comment(" 100,call,1,2,3"));
  }

  TEST_CASE("the header names the five columns once each, in any order") {
    ChainLayout layout;
    REQUIRE(parse_chain_header("strike,type,expiry,bid,ask", layout));
    CHECK(layout.strike == 0);
    CHECK(layout.type == 1);
    CHECK(layout.expiry == 2);
    CHECK(layout.bid == 3);
    CHECK(layout.ask == 4);
    CHECK(layout.fields == 5);

    REQUIRE(parse_chain_header(" ASK ,volume,Bid,Expiry,\tType,strike,open interest\r", layout));
    CHECK(layout.ask == 0);
    CHECK(layout.bid == 2);
    CHECK(layout.expiry == 3);
    CHECK(layout.type == 4);
    CHECK(layout.strike == 5);
    CHECK(layout.fields == 7);

    const ChainLayout before = layout;
    CHECK_FALSE(parse_chain_header("strike,type,expiry,bid", layout));          // no ask
    CHECK_FALSE(parse_chain_header("strike,type,expiry,bid,ask,bid", layout));  // bid twice
    CHECK_FALSE(parse_chain_header("strikes,type,expiry,bid,ask", layout));     // misspelt
    CHECK_FALSE(parse_chain_header("strike;type;expiry;bid;ask", layout));      // not commas
    CHECK_FALSE(parse_chain_header("", layout));
    CHECK_FALSE(parse_chain_header(std::string(kMaxChainLine + 1, ','), layout));  // too long
    CHECK_FALSE(parse_chain_header(std::string(kMaxChainFields, ','), layout));    // too many
    CHECK(layout.fields == before.fields);  // unchanged after every failure
    CHECK(layout.ask == before.ask);
  }

  TEST_CASE("a row is read by the header's layout") {
    ChainQuote q;
    REQUIRE(parse_chain_row("105, put ,0.25,3.1,3.3", kPlain, q));
    CHECK(q.type == OptionType::Put);
    CHECK(q.strike == 105.0);
    CHECK(q.expiry == 0.25);
    CHECK(q.bid == 3.1);
    CHECK(q.ask == 3.3);
    REQUIRE(parse_chain_row("95,C,1e-1,1.5,2\r", kPlain, q));
    CHECK(q.type == OptionType::Call);
    CHECK(q.expiry == 0.1);

    ChainLayout layout;
    REQUIRE(parse_chain_header("ask,note,bid,expiry,type,strike", layout));
    REQUIRE(parse_chain_row("2.5,anything at all,2.25,0.5,P,90", layout, q));
    CHECK(q.type == OptionType::Put);
    CHECK(q.strike == 90.0);
    CHECK(q.expiry == 0.5);
    CHECK(q.bid == 2.25);
    CHECK(q.ask == 2.5);
  }

  TEST_CASE("a malformed row is rejected and leaves the quote unchanged") {
    ChainQuote q;
    REQUIRE(parse_chain_row("100,call,1,2,3", kPlain, q));
    for (const char* bad : {
             "100,call,1,2",        // a field short
             "100,call,1,2,3,4",    // a field over
             "100,straddle,1,2,3",  // unknown type
             "100,,1,2,3",          // empty type
             "100,call,1,,3",       // empty bid
             "100x,call,1,2,3",     // trailing text
             "1 00,call,1,2,3",     // space inside a number
             "100,call,1,2,3,",     // trailing comma is an extra field
             "",                    // empty line
         }) {
      CAPTURE(bad);
      CHECK_FALSE(parse_chain_row(bad, kPlain, q));
    }
    CHECK_FALSE(parse_chain_row("1" + std::string(80, '0') + ",call,1,2,3", kPlain, q));
    CHECK_FALSE(parse_chain_row("100,call,1,2,3", ChainLayout{}, q));  // no header read
    CHECK(q.strike == 100.0);
    CHECK(q.ask == 3.0);
  }

  TEST_CASE("random lines never crash the parser") {
    // Lines built from the characters a chain uses plus a few hostile ones, under the
    // sanitizers in CI. mt19937_64 is used for raw bits only, so every platform runs the same.
    std::mt19937_64 rng(20261216);
    using namespace std::string_view_literals;
    const std::string_view alphabet = "0123456789.,-+eEnaifcClLpPtus #\t\r\0x"sv;
    ChainLayout layout;
    REQUIRE(parse_chain_header("strike,type,expiry,bid,ask", layout));
    int rows = 0;
    int headers = 0;
    std::string line;
    for (int round = 0; round < 20000; ++round) {
      // Half the lines are random, half are a valid row with a few characters replaced.
      if (round % 2 == 0) {
        line.clear();
        const std::size_t length = rng() % 48;
        for (std::size_t i = 0; i < length; ++i) line += alphabet[rng() % alphabet.size()];
      } else {
        line = "100,call,0.5,2.5,2.7";
        for (std::uint64_t k = rng() % 4; k > 0; --k) {
          line[rng() % line.size()] = alphabet[rng() % alphabet.size()];
        }
      }
      ChainQuote q;
      if (parse_chain_row(line, layout, q)) {
        ++rows;
        CHECK((q.type == OptionType::Call || q.type == OptionType::Put));
        const double mid = chain_mid(q.bid, q.ask);
        CHECK((std::isnan(mid) || (mid >= q.bid && mid <= q.ask)));
      }
      ChainLayout other;
      if (parse_chain_header(line, other)) ++headers;
      (void)is_chain_comment(line);
    }
    MESSAGE("random lines that parsed as rows ", rows, ", as headers ", headers);
  }

  TEST_CASE("the mid needs 0 <= bid <= ask") {
    CHECK(chain_mid(1.0, 1.5) == 1.25);
    CHECK(chain_mid(0.0, 0.1) == 0.05);
    CHECK(chain_mid(2.0, 2.0) == 2.0);
    for (const auto& [bid, ask] :
         {std::pair{1.5, 1.0}, std::pair{-0.1, 1.0}, std::pair{kNaN, 1.0}, std::pair{1.0, kNaN},
          std::pair{1.0, kInf}, std::pair{-kInf, 1.0}}) {
      CAPTURE(bid);
      CAPTURE(ask);
      CHECK(std::isnan(chain_mid(bid, ask)));
    }
  }

  TEST_CASE("a smile priced into a chain is recovered from the text") {
    Chain chain;
    chain.spot = 100.0;
    chain.rate = 0.03;
    chain.dividend = 0.015;
    const std::vector<std::string> lines = synthetic_lines(chain.spot, chain.rate, chain.dividend);
    ChainLayout layout;
    bool have_header = false;
    for (const std::string& line : lines) {
      if (is_chain_comment(line)) continue;
      if (!have_header) {
        REQUIRE(parse_chain_header(line, layout));
        have_header = true;
        continue;
      }
      ChainQuote q;
      REQUIRE(parse_chain_row(line, layout, q));
      chain.add(q, test_smile(chain.spot, chain.rate, chain.dividend, q.strike, q.expiry));
    }
    REQUIRE(chain.size() > 120);
    chain.solve();
    // Deep in the money quotes near expiry have a vega near 1e-6, so a price inside the solver's
    // 1e-10 tolerance can sit 1e-4 away in vol. The bound is the scalar round trip test's.
    double worst_scaled = 0.0;
    double worst_price = 0.0;
    int below_1e8 = 0;
    for (std::size_t i = 0; i < chain.size(); ++i) {
      CAPTURE(i);
      REQUIRE(chain.iv[i].status == IvStatus::Ok);
      const double err = std::abs(chain.iv[i].sigma - chain.true_vol[i]);
      const double vega = bs_price_and_greeks(chain.contract(i), chain.true_vol[i]).greeks.vega;
      worst_scaled = std::max(worst_scaled, err / std::max(1e-8, 1e-9 / vega));
      worst_price = std::max(
          worst_price, std::abs(bs_price(chain.contract(i), chain.iv[i].sigma) - chain.mid[i]));
      if (err < 1e-8) ++below_1e8;
    }
    MESSAGE("rows ", chain.size(), ", within 1e-8 in vol ", below_1e8,
            ", largest error over max(1e-8, 1e-9 / vega) ", worst_scaled,
            ", largest repricing error ", worst_price);
    CHECK(worst_scaled < 1.0);
    CHECK(worst_price < 1e-9);
  }

  TEST_CASE("bad quotes in a chain are reported, not solved") {
    Chain chain;
    chain.spot = 100.0;
    chain.rate = 0.02;
    const Contract c{OptionType::Call, chain.spot, 100.0, 0.5, chain.rate, 0.0};
    const double price = bs_price(c, 0.25);
    chain.add({OptionType::Call, 100.0, 0.5, price - 0.1, price + 0.1}, 0.25);  // fine
    chain.add({OptionType::Call, 100.0, 0.5, price + 0.1, price - 0.1}, 0.0);   // crossed
    chain.add({OptionType::Call, 100.0, 0.5, -1.0, price}, 0.0);                // negative bid
    chain.add({OptionType::Call, 100.0, 0.5, 0.0, 0.0}, 0.0);                   // no bid or ask
    chain.add({OptionType::Call, 100.0, 0.5, 101.0, 102.0}, 0.0);               // above spot
    chain.add({OptionType::Call, -5.0, 0.5, 1.0, 2.0}, 0.0);                    // bad strike
    chain.add({OptionType::Put, 100.0, kNaN, 1.0, 2.0}, 0.0);                   // bad expiry
    chain.solve();
    CHECK(chain.iv[0].status == IvStatus::Ok);
    CHECK(chain.iv[0].sigma == doctest::Approx(0.25).epsilon(1e-9));
    CHECK(chain.iv[1].status == IvStatus::InvalidInput);
    CHECK(chain.iv[2].status == IvStatus::InvalidInput);
    CHECK(chain.iv[3].status == IvStatus::BelowIntrinsic);
    CHECK(chain.iv[4].status == IvStatus::AboveUpperBound);
    CHECK(chain.iv[5].status == IvStatus::InvalidInput);
    CHECK(chain.iv[6].status == IvStatus::InvalidInput);
    for (std::size_t i = 1; i < chain.size(); ++i) CHECK(chain.iv[i].sigma == 0.0);
  }

  TEST_CASE("the committed synthetic chain gives back its smile") {
    std::ifstream file(OPTIO_TEST_DATA_DIR "/synthetic_chain.csv");
    REQUIRE(file);
    Chain chain;
    chain.spot = 100.0;  // stated in the file's comment and in tools/make_chain.py
    chain.rate = 0.04;
    chain.dividend = 0.01;
    ChainLayout layout;
    bool have_header = false;
    int true_vol_column = -1;
    std::string line;
    while (std::getline(file, line)) {
      if (is_chain_comment(line)) continue;
      if (!have_header) {
        REQUIRE(parse_chain_header(line, layout));
        REQUIRE(line == "strike,type,expiry,bid,ask,true_vol");
        true_vol_column = 5;
        have_header = true;
        continue;
      }
      ChainQuote q;
      REQUIRE(parse_chain_row(line, layout, q));
      REQUIRE(layout.fields == true_vol_column + 1);
      const double vol = parse_double(line.substr(line.rfind(',') + 1));
      REQUIRE(std::isfinite(vol));
      chain.add(q, vol);
    }
    REQUIRE(chain.size() == 194);
    chain.solve();
    double worst = 0.0;
    double worst_price = 0.0;
    for (std::size_t i = 0; i < chain.size(); ++i) {
      CAPTURE(i);
      REQUIRE(chain.iv[i].status == IvStatus::Ok);
      worst = std::max(worst, std::abs(chain.iv[i].sigma - chain.true_vol[i]));
      // The file holds 8 decimals, so the mid is the model price to 1e-8.
      worst_price = std::max(
          worst_price, std::abs(bs_price(chain.contract(i), chain.true_vol[i]) - chain.mid[i]));
    }
    MESSAGE("rows ", chain.size(), ", largest vol error ", worst, ", largest mid error ",
            worst_price);
    CHECK(worst_price < 1e-8);
    CHECK(worst < 1e-7);
  }
}
