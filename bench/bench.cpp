// Throughput benchmark: how long one pricing call takes, on a fixed random set of contracts.
//
//   optio_bench          full run (writes a markdown table to stdout)
//   optio_bench --quick  short smoke run for CI
//
// Method: generate N contracts up front (deterministic seed, so every run prices the same
// inputs), warm up once, then time R repetitions over the whole batch with steady_clock and
// report the MEDIAN ns per call. Results are summed into a checksum that is printed, so the
// compiler cannot delete the work. Per-call time is batch time / N, which hides the cost of
// reading the clock (~20-40 ns) that timing every call individually would add.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>

#include "optio/binomial.hpp"
#include "optio/black_scholes.hpp"
#include "optio/implied_vol.hpp"

namespace {

// xorshift64*: tiny, fast, identical on every platform (unlike std:: distributions).
struct Rng {
  std::uint64_t state;
  double uniform(double lo, double hi) {
    state ^= state >> 12;
    state ^= state << 25;
    state ^= state >> 27;
    const std::uint64_t x = state * 0x2545F4914F6CDD1DULL;
    return lo + (hi - lo) * static_cast<double>(x >> 11) * 0x1.0p-53;
  }
};

struct Input {
  optio::Contract contract;
  double sigma;
  double price;  // BS price at sigma, the target for implied vol
};

std::vector<Input> make_inputs(std::size_t n) {
  Rng rng{0x9E3779B97F4A7C15ULL};
  std::vector<Input> out;
  out.reserve(n);
  while (out.size() < n) {
    Input in;
    in.contract.type = rng.uniform(0, 1) < 0.5 ? optio::OptionType::Call : optio::OptionType::Put;
    in.contract.spot = 100.0;
    in.contract.strike = rng.uniform(70, 130);
    in.contract.expiry = rng.uniform(0.05, 2.0);
    in.contract.rate = rng.uniform(0.0, 0.06);
    in.contract.dividend = rng.uniform(0.0, 0.03);
    in.sigma = rng.uniform(0.1, 0.8);
    in.price = optio::bs_price(in.contract, in.sigma);
    const optio::PriceBounds b = optio::bs_bounds(in.contract);
    if (in.price - b.lower > 1e-6 && b.upper - in.price > 1e-6) out.push_back(in);
  }
  return out;
}

template <typename F>
double median_ns_per_call(const std::vector<Input>& inputs, int reps, double& checksum, F f) {
  for (const Input& in : inputs) checksum += f(in);  // warm-up: caches, branch predictors
  std::vector<double> samples;
  for (int r = 0; r < reps; ++r) {
    const auto start = std::chrono::steady_clock::now();
    double sum = 0.0;
    for (const Input& in : inputs) sum += f(in);
    const auto stop = std::chrono::steady_clock::now();
    checksum += sum;
    samples.push_back(std::chrono::duration<double, std::nano>(stop - start).count() /
                      static_cast<double>(inputs.size()));
  }
  std::sort(samples.begin(), samples.end());
  return samples[samples.size() / 2];
}

}  // namespace

int main(int argc, char** argv) {
  const bool quick = argc > 1 && std::strcmp(argv[1], "--quick") == 0;
  const std::size_t n = quick ? 2'000 : 100'000;
  const int reps = quick ? 3 : 11;
  const auto inputs = make_inputs(n);
  const std::vector<Input> tree_inputs(inputs.begin(), inputs.begin() + (quick ? 50 : 1'000));
  double checksum = 0.0;
  int iv_iterations = 0;
  int iv_worst = 0;

  const double t_price = median_ns_per_call(inputs, reps, checksum, [](const Input& in) {
    return optio::bs_price(in.contract, in.sigma);
  });
  const double t_greeks = median_ns_per_call(inputs, reps, checksum, [](const Input& in) {
    const auto pg = optio::bs_price_and_greeks(in.contract, in.sigma);
    return pg.price + pg.greeks.delta + pg.greeks.gamma + pg.greeks.vega + pg.greeks.theta +
           pg.greeks.rho;
  });
  const double t_iv = median_ns_per_call(inputs, reps, checksum, [&](const Input& in) {
    const auto iv = optio::implied_vol(in.contract, in.price);
    iv_iterations += iv.iterations;
    iv_worst = std::max(iv_worst, iv.iterations);
    return iv.sigma;
  });
  const double t_tree = median_ns_per_call(tree_inputs, reps, checksum, [](const Input& in) {
    return optio::binomial_price(in.contract, in.sigma, 500, optio::Exercise::American);
  });

  // Accuracy check on the same inputs: the solver must recover every sigma.
  double worst_iv_error = 0.0;
  for (const Input& in : inputs) {
    worst_iv_error = std::max(
        worst_iv_error, std::fabs(optio::implied_vol(in.contract, in.price).sigma - in.sigma));
  }
  const double avg_iterations = static_cast<double>(iv_iterations) /
                                static_cast<double>(n * static_cast<std::size_t>(reps + 1));

  std::printf("| operation | ns / call | calls / sec |\n|---|---:|---:|\n");
  const auto row = [](const char* name, double ns) {
    std::printf("| %s | %.1f | %.2fM |\n", name, ns, 1e3 / ns);
  };
  row("Black-Scholes price", t_price);
  row("price + 5 Greeks", t_greeks);
  row("implied vol (safeguarded Newton)", t_iv);
  std::printf("| American put/call, CRR 500 steps | %.0f | %.1fK |\n", t_tree, 1e6 / t_tree);
  std::printf(
      "\n%zu contracts, median of %d runs. implied vol: %.2f price evaluations on "
      "average, %d at worst, worst sigma error %.2e. checksum %.6e\n",
      n, reps, avg_iterations, iv_worst, worst_iv_error, checksum);
  return worst_iv_error < 1e-6 ? 0 : 1;
}
