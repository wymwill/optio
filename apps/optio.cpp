// Command-line pricer.
//
//   optio --type call --spot 100 --strike 105 --expiry 0.5 --rate 0.04 --div 0.01 --vol 0.25
//   optio --type put  --spot 100 --strike 95  --expiry 0.25 --rate 0.04 --market 2.10
//   optio ... --vol 0.3 --american 1000
//
// --vol prints the Black-Scholes price and Greeks. --market solves for implied volatility and
// then prints the Greeks at that vol. --american N adds a CRR binomial price with N steps.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <optional>
#include <string_view>

#include "optio/binomial.hpp"
#include "optio/black_scholes.hpp"
#include "optio/implied_vol.hpp"

namespace {

int usage() {
  std::fputs(
      "usage: optio --type call|put --spot S --strike K --expiry T [--rate r] [--div q]\n"
      "             (--vol sigma | --market price) [--american steps]\n"
      "  T in years, r/q/sigma as decimals (0.05 = 5%)\n",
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
  bool have_spot = false;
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
    } else if (arg == "--vol") {
      vol = x;
    } else if (arg == "--market") {
      market = x;
    } else {
      return usage();
    }
  }
  if (!have_spot || !have_strike || !have_expiry || vol.has_value() == market.has_value() ||
      !optio::is_valid(c)) {
    return usage();
  }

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

  const optio::PriceAndGreeks pg = optio::bs_price_and_greeks(c, *vol);
  std::printf("european     %.6f\n", pg.price);
  std::printf("delta        %.6f\n", pg.greeks.delta);
  std::printf("gamma        %.6f\n", pg.greeks.gamma);
  std::printf("vega         %.6f  (%.6f per vol point)\n", pg.greeks.vega, pg.greeks.vega / 100);
  std::printf("theta        %.6f  (%.6f per day)\n", pg.greeks.theta, pg.greeks.theta / 365);
  std::printf("rho          %.6f  (%.6f per 1%%)\n", pg.greeks.rho, pg.greeks.rho / 100);
  if (american_steps > 0) {
    const double am = optio::binomial_price(c, *vol, american_steps, optio::Exercise::American);
    std::printf("american     %.6f  (CRR with %d steps, early exercise premium %.6f)\n", am,
                american_steps,
                am - optio::binomial_price(c, *vol, american_steps, optio::Exercise::European));
  }
  return 0;
}
