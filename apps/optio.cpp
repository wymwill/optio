// Command-line pricer.
//
//   optio --type call --spot 100 --strike 105 --expiry 0.5 --rate 0.04 --div 0.01 --vol 0.25
//   optio --type put  --spot 100 --strike 95  --expiry 0.25 --rate 0.04 --market 2.10
//   optio ... --vol 0.3 --american 1000
//   optio ... --vol 0.3 --american 1001 --tree lr
//   optio --model black76 --type call --forward 80 --strike 85 --expiry 0.5 --rate 0.03 --vol 0.35
//
// --vol prints the price and Greeks. --market solves for implied volatility and then prints
// the Greeks at that vol. --american N adds a binomial price with N steps, from the
// Cox-Ross-Rubinstein tree by default or the Leisen-Reimer tree with --tree lr. The default
// model is Black-Scholes on a spot price. --model black76 prices an option on a futures price
// given by --forward, and its rho holds the forward fixed.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <optional>
#include <string_view>

#include "optio/binomial.hpp"
#include "optio/black76.hpp"
#include "optio/black_scholes.hpp"
#include "optio/implied_vol.hpp"

namespace {

int usage() {
  std::fputs(
      "usage: optio [--model bs] --type call|put --spot S --strike K --expiry T [--rate r]\n"
      "             [--div q] (--vol sigma | --market price)\n"
      "             [--american steps [--tree crr|lr]]\n"
      "       optio --model black76 --type call|put --forward F --strike K --expiry T\n"
      "             [--rate r] (--vol sigma | --market price)\n"
      "             [--american steps [--tree crr|lr]]\n"
      "  T in years, r/q/sigma as decimals (0.05 = 5%)\n"
      "  lr is Leisen-Reimer, which raises an even step count by one\n",
      stderr);
  return 2;
}

bool parse_double(const char* text, double& out) {
  char* end = nullptr;
  out = std::strtod(text, &end);
  return end != text && *end == '\0';
}

}  // namespace

int main(int argc, char** argv) {
  optio::Contract c;
  std::optional<double> vol;
  std::optional<double> market;
  int american_steps = 0;
  optio::Tree tree = optio::Tree::CoxRossRubinstein;
  bool have_tree = false;
  bool black76 = false;
  bool have_spot = false;
  bool have_forward = false;
  bool have_div = false;
  bool have_strike = false;
  bool have_expiry = false;

  for (int i = 1; i < argc; ++i) {
    const std::string_view arg = argv[i];
    if (i + 1 >= argc) return usage();
    const char* value = argv[++i];
    double x = 0.0;
    if (arg == "--type") {
      if (std::strcmp(value, "call") == 0) {
        c.type = optio::OptionType::Call;
      } else if (std::strcmp(value, "put") == 0) {
        c.type = optio::OptionType::Put;
      } else {
        return usage();
      }
      continue;
    }
    if (arg == "--model") {
      if (std::strcmp(value, "bs") == 0) {
        black76 = false;
      } else if (std::strcmp(value, "black76") == 0) {
        black76 = true;
      } else {
        return usage();
      }
      continue;
    }
    if (arg == "--tree") {
      if (std::strcmp(value, "crr") == 0) {
        tree = optio::Tree::CoxRossRubinstein;
      } else if (std::strcmp(value, "lr") == 0) {
        tree = optio::Tree::LeisenReimer;
      } else {
        return usage();
      }
      have_tree = true;
      continue;
    }
    if (arg == "--american") {
      char* end = nullptr;
      const long steps = std::strtol(value, &end, 10);
      if (end == value || *end != '\0' || steps < 1 || steps > optio::kMaxBinomialSteps) {
        return usage();
      }
      american_steps = static_cast<int>(steps);
      continue;
    }
    if (!parse_double(value, x)) return usage();
    if (arg == "--spot") {
      c.spot = x;
      have_spot = true;
    } else if (arg == "--forward") {
      c.spot = x;
      have_forward = true;
    } else if (arg == "--strike") {
      c.strike = x;
      have_strike = true;
    } else if (arg == "--expiry") {
      c.expiry = x;
      have_expiry = true;
    } else if (arg == "--rate") {
      c.rate = x;
    } else if (arg == "--div") {
      c.dividend = x;
      have_div = true;
    } else if (arg == "--vol") {
      vol = x;
    } else if (arg == "--market") {
      market = x;
    } else {
      return usage();
    }
  }
  // Black 76 takes a forward and no dividend yield, Black-Scholes a spot and no forward.
  const bool have_underlying =
      black76 ? have_forward && !have_spot && !have_div : have_spot && !have_forward;
  if (!have_underlying || !have_strike || !have_expiry || vol.has_value() == market.has_value() ||
      (have_tree && american_steps == 0)) {
    return usage();
  }
  const optio::FuturesContract futures{c.type, c.spot, c.strike, c.expiry, c.rate};
  // Black 76 is Black-Scholes on this contract, so implied vol and the tree reuse it.
  if (black76) c = optio::as_black_scholes(futures);
  if (!optio::is_valid(c)) return usage();

  if (market) {
    const optio::IvResult iv = optio::implied_vol(c, *market);
    if (iv.status != optio::IvStatus::Ok) {
      std::fprintf(stderr, "no implied vol, %s\n", optio::to_string(iv.status));
      return 1;
    }
    std::printf("implied vol  %.6f  (%.4f%%, %d iterations)\n", iv.sigma, iv.sigma * 100,
                iv.iterations);
    vol = iv.sigma;
  }
  if (!(std::isfinite(*vol) && *vol >= 0.0)) return usage();

  const optio::PriceAndGreeks pg =
      black76 ? optio::b76_price_and_greeks(futures, *vol) : optio::bs_price_and_greeks(c, *vol);
  std::printf("european     %.6f\n", pg.price);
  std::printf("delta        %.6f\n", pg.greeks.delta);
  std::printf("gamma        %.6f\n", pg.greeks.gamma);
  std::printf("vega         %.6f  (%.6f per vol point)\n", pg.greeks.vega, pg.greeks.vega / 100);
  std::printf("theta        %.6f  (%.6f per day)\n", pg.greeks.theta, pg.greeks.theta / 365);
  std::printf("rho          %.6f  (%.6f per 1%%)\n", pg.greeks.rho, pg.greeks.rho / 100);
  if (american_steps > 0) {
    const bool lr = tree == optio::Tree::LeisenReimer;
    if (lr && american_steps % 2 == 0) ++american_steps;  // what binomial_price will use
    const double am =
        optio::binomial_price(c, *vol, american_steps, optio::Exercise::American, tree);
    const double eu =
        optio::binomial_price(c, *vol, american_steps, optio::Exercise::European, tree);
    std::printf("american     %.6f  (%s with %d steps, early exercise premium %.6f)\n", am,
                lr ? "Leisen-Reimer" : "CRR", american_steps, am - eu);
  }
  return 0;
}
