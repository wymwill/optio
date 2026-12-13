// Throughput benchmark: how long one pricing call takes, on a fixed random set of contracts.
//
//   optio_bench          full run (writes markdown tables to stdout)
//   optio_bench --quick  short smoke run for CI
//
// Method: generate N contracts up front (deterministic seed, so every run prices the same
// inputs), warm up once, then time R repetitions over the whole batch with steady_clock and
// report the MEDIAN ns per call. Results are summed into a checksum that is printed, so the
// compiler cannot delete the work. Per-call time is batch time / N, which hides the cost of
// reading the clock (~20-40 ns) that timing every call individually would add.
//
// A convergence table prices European options with both binomial trees at several step
// counts and reports the largest error against the closed form and the median ns per price.
//
// A second table times every call on its own to get the latency distribution (p50, p99,
// p99.9, max). Those numbers include one clock read and are limited by the clock's
// resolution, both of which are measured and printed. Nothing is subtracted.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <initializer_list>
#include <span>
#include <thread>
#include <vector>

#include "optio/batch.hpp"
#include "optio/batch_pool.hpp"
#include "optio/binomial.hpp"
#include "optio/black76.hpp"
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
  optio::FuturesContract futures;  // the same option on the forward S e^{(r - q) T}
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
    const optio::Contract& c = in.contract;
    in.futures = {c.type, c.spot * std::exp((c.rate - c.dividend) * c.expiry), c.strike, c.expiry,
                  c.rate};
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

using Clock = std::chrono::steady_clock;

// The same inputs as a structure of arrays, for the batch API.
struct Columns {
  std::vector<optio::OptionType> type;
  std::vector<double> spot, strike, expiry, rate, dividend, sigma, out;

  explicit Columns(const std::vector<Input>& inputs) {
    for (const Input& in : inputs) {
      type.push_back(in.contract.type);
      spot.push_back(in.contract.spot);
      strike.push_back(in.contract.strike);
      expiry.push_back(in.contract.expiry);
      rate.push_back(in.contract.rate);
      dividend.push_back(in.contract.dividend);
      sigma.push_back(in.sigma);
    }
    out.resize(inputs.size());
  }
  [[nodiscard]] optio::ContractBatch view() const {
    return {type, spot, strike, expiry, rate, dividend, sigma};
  }
};

// The same inputs and their prices as implied vol batch columns.
struct IvColumns {
  std::vector<optio::OptionType> type;
  std::vector<double> spot, strike, expiry, rate, dividend, price;
  std::vector<optio::IvResult> out;

  explicit IvColumns(const std::vector<Input>& inputs) {
    for (const Input& in : inputs) {
      type.push_back(in.contract.type);
      spot.push_back(in.contract.spot);
      strike.push_back(in.contract.strike);
      expiry.push_back(in.contract.expiry);
      rate.push_back(in.contract.rate);
      dividend.push_back(in.contract.dividend);
      price.push_back(in.price);
    }
    out.resize(inputs.size());
  }
  [[nodiscard]] optio::IvBatch view() const {
    return {type, spot, strike, expiry, rate, dividend, price};
  }
};

// Median ns per solve of one implied_vol_batch call over the whole set.
double iv_batch_ns_per_solve(IvColumns& cols, int reps, double& checksum) {
  optio::implied_vol_batch(cols.view(), cols.out);  // warm up
  std::vector<double> samples;
  for (int r = 0; r < reps; ++r) {
    const auto start = Clock::now();
    optio::implied_vol_batch(cols.view(), cols.out);
    const auto stop = Clock::now();
    for (const optio::IvResult& v : cols.out) checksum += v.sigma;
    samples.push_back(std::chrono::duration<double, std::nano>(stop - start).count() /
                      static_cast<double>(cols.out.size()));
  }
  std::sort(samples.begin(), samples.end());
  return samples[samples.size() / 2];
}

// Median ns per contract of one bs_price_batch call over the whole set.
double batch_ns_per_contract(Columns& cols, int reps, double& checksum) {
  optio::bs_price_batch(cols.view(), cols.out);  // warm up
  std::vector<double> samples;
  for (int r = 0; r < reps; ++r) {
    const auto start = Clock::now();
    optio::bs_price_batch(cols.view(), cols.out);
    const auto stop = Clock::now();
    for (const double v : cols.out) checksum += v;
    samples.push_back(std::chrono::duration<double, std::nano>(stop - start).count() /
                      static_cast<double>(cols.out.size()));
  }
  std::sort(samples.begin(), samples.end());
  return samples[samples.size() / 2];
}

// Median ns per call of f() over reps calls, after one warm up call. With idle true each
// call waits 1 ms first, long enough for pool workers to stop spinning and go to sleep.
template <typename F>
double median_call_ns(int reps, bool idle, F f) {
  f();
  std::vector<double> samples;
  for (int r = 0; r < reps; ++r) {
    if (idle) std::this_thread::sleep_for(std::chrono::milliseconds(1));
    const auto start = Clock::now();
    f();
    const auto stop = Clock::now();
    samples.push_back(std::chrono::duration<double, std::nano>(stop - start).count());
  }
  std::sort(samples.begin(), samples.end());
  return samples[samples.size() / 2];
}

// The first n rows of cols.
optio::ContractBatch prefix(const Columns& cols, std::size_t n) {
  return {std::span(cols.type).first(n),   std::span(cols.spot).first(n),
          std::span(cols.strike).first(n), std::span(cols.expiry).first(n),
          std::span(cols.rate).first(n),   std::span(cols.dividend).first(n),
          std::span(cols.sigma).first(n)};
}

// Median ns per contract of pool.price on the first n rows. A pool of 1 thread calls
// bs_price_batch directly, so its row is the single thread baseline.
double pool_ns_per_contract(optio::BatchPool& pool, Columns& cols, std::size_t n, int reps,
                            bool idle, double& checksum) {
  const optio::ContractBatch in = prefix(cols, n);
  const std::span<double> out = std::span(cols.out).first(n);
  const double ns = median_call_ns(reps, idle, [&] { pool.price(in, out); });
  for (const double v : out) checksum += v;
  return ns / static_cast<double>(n);
}

// Largest |tree - Black-Scholes| over the inputs, European exercise.
double tree_max_error(const std::vector<Input>& inputs, int steps, optio::Tree tree) {
  double worst = 0.0;
  for (const Input& in : inputs) {
    const double v =
        optio::binomial_price(in.contract, in.sigma, steps, optio::Exercise::European, tree);
    worst = std::max(worst, std::fabs(v - in.price));
  }
  return worst;
}

struct TreeRow {
  int steps;
  double crr_error, crr_ns, lr_error, lr_ns;
};

struct Percentiles {
  double p50, p99, p999, max;
};

Percentiles percentiles(std::vector<double>& ns) {
  std::sort(ns.begin(), ns.end());
  const auto at = [&ns](double q) {
    return ns[std::min(ns.size() - 1,
                       static_cast<std::size_t>(q * static_cast<double>(ns.size())))];
  };
  return {at(0.50), at(0.99), at(0.999), ns.back()};
}

// Times each call individually. One sample per input after a warm up pass.
template <typename F>
Percentiles per_call_latency(const std::vector<Input>& inputs, double& checksum, F f) {
  for (const Input& in : inputs) checksum += f(in);
  std::vector<double> ns;
  ns.reserve(inputs.size());
  for (const Input& in : inputs) {
    const auto start = Clock::now();
    const double v = f(in);
    const auto stop = Clock::now();
    checksum += v;
    ns.push_back(std::chrono::duration<double, std::nano>(stop - start).count());
  }
  return percentiles(ns);
}

// Cost of the two clock reads around an empty body, and the smallest nonzero tick seen.
struct ClockInfo {
  double overhead_ns;
  double resolution_ns;
};

ClockInfo measure_clock(std::size_t n) {
  std::vector<double> ns;
  ns.reserve(n);
  double resolution = 1e9;
  for (std::size_t i = 0; i < n; ++i) {
    const auto start = Clock::now();
    const auto stop = Clock::now();
    const double d = std::chrono::duration<double, std::nano>(stop - start).count();
    ns.push_back(d);
    if (d > 0.0) resolution = std::min(resolution, d);
  }
  return {percentiles(ns).p50, resolution};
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
  Columns cols(inputs);
  const double t_batch = batch_ns_per_contract(cols, reps, checksum);
  const double t_greeks = median_ns_per_call(inputs, reps, checksum, [](const Input& in) {
    const auto pg = optio::bs_price_and_greeks(in.contract, in.sigma);
    return pg.price + pg.greeks.delta + pg.greeks.gamma + pg.greeks.vega + pg.greeks.theta +
           pg.greeks.rho;
  });
  const double t_b76 = median_ns_per_call(inputs, reps, checksum, [](const Input& in) {
    return optio::b76_price(in.futures, in.sigma);
  });
  const double t_b76_greeks = median_ns_per_call(inputs, reps, checksum, [](const Input& in) {
    const auto pg = optio::b76_price_and_greeks(in.futures, in.sigma);
    return pg.price + pg.greeks.delta + pg.greeks.gamma + pg.greeks.vega + pg.greeks.theta +
           pg.greeks.rho;
  });
  const double t_iv = median_ns_per_call(inputs, reps, checksum, [&](const Input& in) {
    const auto iv = optio::implied_vol(in.contract, in.price);
    iv_iterations += iv.iterations;
    iv_worst = std::max(iv_worst, iv.iterations);
    return iv.sigma;
  });
  IvColumns iv_cols(inputs);
  const double t_iv_batch = iv_batch_ns_per_solve(iv_cols, reps, checksum);
  const double t_tree = median_ns_per_call(tree_inputs, reps, checksum, [](const Input& in) {
    return optio::binomial_price(in.contract, in.sigma, 500, optio::Exercise::American);
  });
  const double t_lr = median_ns_per_call(tree_inputs, reps, checksum, [](const Input& in) {
    return optio::binomial_price(in.contract, in.sigma, 501, optio::Exercise::American,
                                 optio::Tree::LeisenReimer);
  });

  // Error against steps for both trees, European so the closed form is the exact answer.
  // Odd step counts, because Leisen-Reimer needs them, and CRR gets the same counts.
  const std::vector<Input> conv_inputs(inputs.begin(), inputs.begin() + (quick ? 10 : 200));
  const std::vector<int> conv_steps =
      quick ? std::vector<int>{11, 51, 201}
            : std::vector<int>{11, 25, 51, 101, 201, 401, 801, 1601, 3201};
  const int conv_reps = quick ? 1 : 5;
  std::vector<TreeRow> conv;
  for (const int steps : conv_steps) {
    TreeRow row{steps, 0, 0, 0, 0};
    for (const optio::Tree tree : {optio::Tree::CoxRossRubinstein, optio::Tree::LeisenReimer}) {
      const double err = tree_max_error(conv_inputs, steps, tree);
      const double ns = median_ns_per_call(conv_inputs, conv_reps, checksum, [&](const Input& in) {
        return optio::binomial_price(in.contract, in.sigma, steps, optio::Exercise::European, tree);
      });
      (tree == optio::Tree::LeisenReimer ? row.lr_error : row.crr_error) = err;
      (tree == optio::Tree::LeisenReimer ? row.lr_ns : row.crr_ns) = ns;
    }
    conv.push_back(row);
  }

  const Percentiles l_price = per_call_latency(
      inputs, checksum, [](const Input& in) { return optio::bs_price(in.contract, in.sigma); });
  const Percentiles l_greeks = per_call_latency(inputs, checksum, [](const Input& in) {
    const auto pg = optio::bs_price_and_greeks(in.contract, in.sigma);
    return pg.price + pg.greeks.delta + pg.greeks.gamma + pg.greeks.vega + pg.greeks.theta +
           pg.greeks.rho;
  });
  const Percentiles l_iv = per_call_latency(inputs, checksum, [](const Input& in) {
    return optio::implied_vol(in.contract, in.price).sigma;
  });
  const ClockInfo clock = measure_clock(n);

  // Multithreaded batch. Every pool is built once, outside the timing, with min_parallel 0 so
  // that even small batches go to the workers and the break even size is visible.
  const unsigned all_cores = std::max(std::thread::hardware_concurrency(), 1U);
  std::vector<unsigned> thread_counts{1, 2, 4};
  if (all_cores > 4) thread_counts.push_back(all_cores);
  const std::vector<std::size_t> sweep_sizes =
      quick ? std::vector<std::size_t>{256, 2'000}
            : std::vector<std::size_t>{256, 1'024, 2'048, 4'096, 8'192, 16'384, 32'768, 100'000};
  const int pool_reps = quick ? 5 : 101;
  std::vector<double> scaling;                                 // ns per contract on the whole batch
  std::vector<std::vector<double>> sweep(sweep_sizes.size());  // [size][thread count], hot
  std::vector<std::vector<double>> cold(sweep_sizes.size());   // the same after 1 ms idle
  for (const unsigned t : thread_counts) {
    optio::BatchPool pool(t, 0);
    scaling.push_back(pool_ns_per_contract(pool, cols, n, reps * 5, false, checksum));
    for (std::size_t i = 0; i < sweep_sizes.size(); ++i) {
      sweep[i].push_back(
          pool_ns_per_contract(pool, cols, sweep_sizes[i], pool_reps, false, checksum));
      cold[i].push_back(
          pool_ns_per_contract(pool, cols, sweep_sizes[i], pool_reps, true, checksum));
    }
  }

  // Accuracy check on the same inputs: both solvers must recover every sigma, and the batch
  // must agree with the scalar solver on status and evaluation count.
  double worst_iv_error = 0.0;
  double worst_batch_error = 0.0;
  std::size_t batch_mismatches = 0;
  int batch_evaluations = 0;
  for (std::size_t i = 0; i < inputs.size(); ++i) {
    const Input& in = inputs[i];
    const optio::IvResult scalar = optio::implied_vol(in.contract, in.price);
    const optio::IvResult& batch = iv_cols.out[i];
    worst_iv_error = std::max(worst_iv_error, std::fabs(scalar.sigma - in.sigma));
    worst_batch_error = std::max(worst_batch_error, std::fabs(batch.sigma - in.sigma));
    if (batch.status != scalar.status || batch.iterations != scalar.iterations) ++batch_mismatches;
    batch_evaluations += batch.iterations;
  }
  const double avg_iterations = static_cast<double>(iv_iterations) /
                                static_cast<double>(n * static_cast<std::size_t>(reps + 1));

  std::printf("| operation | ns / call | calls / sec |\n|---|---:|---:|\n");
  const auto row = [](const char* name, double ns) {
    std::printf("| %s | %.1f | %.2fM |\n", name, ns, 1e3 / ns);
  };
  row("Black-Scholes price", t_price);
  row("Black-Scholes price, batch", t_batch);
  row("price + 5 Greeks", t_greeks);
  row("Black 76 price", t_b76);
  row("Black 76 price + 5 Greeks", t_b76_greeks);
  row("implied vol (safeguarded Newton)", t_iv);
  row("implied vol, batch", t_iv_batch);
  std::printf("| American put/call, CRR 500 steps | %.0f | %.1fK |\n", t_tree, 1e6 / t_tree);
  std::printf("| American put/call, Leisen-Reimer 501 steps | %.0f | %.1fK |\n", t_lr, 1e6 / t_lr);
  std::printf(
      "\n| European, %zu contracts, steps | CRR max error | CRR ns | Leisen-Reimer max error | "
      "Leisen-Reimer ns |\n|---|---:|---:|---:|---:|\n",
      conv_inputs.size());
  for (const TreeRow& r : conv) {
    std::printf("| %d | %.2e | %.0f | %.2e | %.0f |\n", r.steps, r.crr_error, r.crr_ns, r.lr_error,
                r.lr_ns);
  }
  // The fewest listed steps that reach each target, so equal accuracy is read off one row.
  std::printf(
      "\n| max error target | CRR steps | CRR ns | Leisen-Reimer steps | Leisen-Reimer ns | "
      "speedup |\n|---|---:|---:|---:|---:|---:|\n");
  for (const double target : {1e-2, 1e-3, 1e-4}) {
    const auto first = [&](bool lr) {
      return std::find_if(conv.begin(), conv.end(), [&](const TreeRow& r) {
        return (lr ? r.lr_error : r.crr_error) <= target;
      });
    };
    const auto crr = first(false);
    const auto lr = first(true);
    std::printf("| %.0e |", target);
    if (crr == conv.end()) {
      std::printf(" > %d | | ", conv.back().steps);
    } else {
      std::printf(" %d | %.0f | ", crr->steps, crr->crr_ns);
    }
    if (lr == conv.end()) {
      std::printf("> %d | | |\n", conv.back().steps);
    } else if (crr == conv.end()) {
      std::printf("%d | %.0f | |\n", lr->steps, lr->lr_ns);
    } else {
      std::printf("%d | %.0f | %.0f |\n", lr->steps, lr->lr_ns, crr->crr_ns / lr->lr_ns);
    }
  }
  std::printf("\n| latency per call (ns) | p50 | p99 | p99.9 | max |\n|---|---:|---:|---:|---:|\n");
  const auto lrow = [](const char* name, const Percentiles& p) {
    std::printf("| %s | %.0f | %.0f | %.0f | %.0f |\n", name, p.p50, p.p99, p.p999, p.max);
  };
  lrow("Black-Scholes price", l_price);
  lrow("price + 5 Greeks", l_greeks);
  lrow("implied vol", l_iv);
  std::printf(
      "\n| batch of %zu, threads | ns / contract | contracts / sec | speedup |\n"
      "|---|---:|---:|---:|\n",
      n);
  for (std::size_t j = 0; j < thread_counts.size(); ++j) {
    std::printf("| %u | %.2f | %.1fM | %.2f |\n", thread_counts[j], scaling[j], 1e3 / scaling[j],
                scaling[0] / scaling[j]);
  }
  const auto sweep_table = [&](const char* title, const std::vector<std::vector<double>>& t) {
    std::printf("\n| %s, ns / contract |", title);
    for (const unsigned c : thread_counts) std::printf(" %u thr |", c);
    std::printf("\n|---|");
    for (std::size_t j = 0; j < thread_counts.size(); ++j) std::printf("---:|");
    std::printf("\n");
    for (std::size_t i = 0; i < sweep_sizes.size(); ++i) {
      std::printf("| %zu |", sweep_sizes[i]);
      for (const double v : t[i]) std::printf(" %.2f |", v);
      std::printf("\n");
    }
  };
  sweep_table("batch size, back to back calls", sweep);
  sweep_table("batch size, after 1 ms idle", cold);
  std::printf(
      "\nlatency samples include one clock read pair, median overhead %.1f ns, clock resolution "
      "%.1f ns. nothing is subtracted.\n",
      clock.overhead_ns, clock.resolution_ns);
  std::printf(
      "\n%zu contracts, median of %d runs. implied vol: %.2f price evaluations on "
      "average, %d at worst, worst sigma error %.2e. checksum %.6e\n",
      n, reps, avg_iterations, iv_worst, worst_iv_error, checksum);
  std::printf(
      "implied vol batch: %.2f price evaluations on average, worst sigma error %.2e, %zu rows "
      "whose status or evaluation count differs from the scalar solver\n",
      static_cast<double>(batch_evaluations) / static_cast<double>(n), worst_batch_error,
      batch_mismatches);
  return worst_iv_error < 1e-6 && worst_batch_error < 1e-6 ? 0 : 1;
}
