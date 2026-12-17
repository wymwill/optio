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
// An American implied vol row prices the first contracts with a 201 step Leisen-Reimer tree and
// times american_implied_vol recovering their vols, counting tree evaluations per solve.
//
// A chain row times `optio chain`'s work without the file: parsing CSV quote lines held in
// memory with parse_chain_row, taking each mid and solving them all with implied_vol_batch.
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
#include <string>
#include <thread>
#include <utility>
#include <vector>

#if defined(__APPLE__)
#include <sys/sysctl.h>
#elif defined(__linux__)
#include <unistd.h>
#endif

#include "optio/batch.hpp"
#include "optio/batch_pool.hpp"
#include "optio/binomial.hpp"
#include "optio/black76.hpp"
#include "optio/black_scholes.hpp"
#include "optio/chain.hpp"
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

// The benchmark contracts as the lines of an option chain on one underlying (spot 100, rate 3%,
// dividend 1.5%), with each quote 1% either side of the Black Scholes price at the contract's
// vol, so the mid is that price. The columns are sized once and reused by every pass.
struct ChainText {
  static constexpr double kRate = 0.03;
  static constexpr double kDividend = 0.015;
  std::vector<std::string> lines;
  std::vector<double> sigma;  // the vol each quote was priced at
  optio::ChainLayout layout;
  std::vector<optio::OptionType> type;
  std::vector<double> spot, strike, expiry, rate, dividend, mid;
  std::vector<optio::IvResult> out;

  explicit ChainText(const std::vector<Input>& inputs) {
    const bool ok = optio::parse_chain_header("strike,type,expiry,bid,ask", layout);
    (void)ok;
    char text[160];
    for (const Input& in : inputs) {
      const optio::Contract& c = in.contract;
      const double price =
          optio::bs_price({c.type, 100.0, c.strike, c.expiry, kRate, kDividend}, in.sigma);
      std::snprintf(text, sizeof text, "%.17g,%s,%.17g,%.17g,%.17g", c.strike,
                    c.type == optio::OptionType::Call ? "call" : "put", c.expiry, 0.99 * price,
                    1.01 * price);
      lines.emplace_back(text);
      sigma.push_back(in.sigma);
    }
    const std::size_t n = lines.size();
    type.resize(n);
    spot.assign(n, 100.0);
    strike.resize(n);
    expiry.resize(n);
    rate.assign(n, kRate);
    dividend.assign(n, kDividend);
    mid.resize(n);
    out.resize(n);
  }
  // Parses every line into the columns. Returns the number of lines that failed to parse.
  std::size_t parse() {
    std::size_t bad = 0;
    for (std::size_t i = 0; i < lines.size(); ++i) {
      optio::ChainQuote q;
      if (!optio::parse_chain_row(lines[i], layout, q)) ++bad;
      type[i] = q.type;
      strike[i] = q.strike;
      expiry[i] = q.expiry;
      mid[i] = optio::chain_mid(q.bid, q.ask);
    }
    return bad;
  }
  void solve() { optio::implied_vol_batch({type, spot, strike, expiry, rate, dividend, mid}, out); }
};

// Median ns per row of parsing the chain, and of parsing and solving it, over reps passes.
std::pair<double, double> chain_ns_per_row(ChainText& chain, int reps, double& checksum,
                                           std::size_t& bad_rows) {
  bad_rows = chain.parse();  // warm up
  chain.solve();
  std::vector<double> parse_samples;
  std::vector<double> total_samples;
  const double n = static_cast<double>(chain.lines.size());
  for (int r = 0; r < reps; ++r) {
    const auto start = Clock::now();
    bad_rows += chain.parse();
    const auto parsed = Clock::now();
    chain.solve();
    const auto stop = Clock::now();
    for (const optio::IvResult& v : chain.out) checksum += v.sigma;
    parse_samples.push_back(std::chrono::duration<double, std::nano>(parsed - start).count() / n);
    total_samples.push_back(std::chrono::duration<double, std::nano>(stop - start).count() / n);
  }
  std::sort(parse_samples.begin(), parse_samples.end());
  std::sort(total_samples.begin(), total_samples.end());
  return {parse_samples[parse_samples.size() / 2], total_samples[total_samples.size() / 2]};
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

// Data cache sizes in bytes, 0 where the system does not report one. On Apple silicon these
// are the fastest cores (perflevel0), which the single thread run lands on, and the system
// level cache is not reported, so there is no L3.
struct CacheSizes {
  std::size_t l1, l2, l3;
};

#if defined(__APPLE__)
std::size_t sysctl_size(const char* name) {
  std::uint64_t value = 0;
  std::size_t len = sizeof(value);
  if (sysctlbyname(name, &value, &len, nullptr, 0) != 0) return 0;
  return static_cast<std::size_t>(value);
}
#endif

CacheSizes cache_sizes() {
#if defined(__APPLE__)
  const auto first = [](const char* a, const char* b) {
    const std::size_t v = sysctl_size(a);
    return v != 0 ? v : sysctl_size(b);
  };
  return {first("hw.perflevel0.l1dcachesize", "hw.l1dcachesize"),
          first("hw.perflevel0.l2cachesize", "hw.l2cachesize"), sysctl_size("hw.l3cachesize")};
#elif defined(__linux__) && defined(_SC_LEVEL1_DCACHE_SIZE)
  const auto conf = [](int name) {
    const long v = sysconf(name);
    return v > 0 ? static_cast<std::size_t>(v) : std::size_t{0};
  };
  return {conf(_SC_LEVEL1_DCACHE_SIZE), conf(_SC_LEVEL2_CACHE_SIZE), conf(_SC_LEVEL3_CACHE_SIZE)};
#else
  return {0, 0, 0};
#endif
}

// A column whose first element sits on a 128 byte boundary, the cache line on Apple silicon
// and two lines on x86. at(k) is the column shifted k elements past that boundary.
template <typename T>
class AlignedColumn {
 public:
  explicit AlignedColumn(std::size_t n) : storage_(n + kPad) {
    const auto addr = reinterpret_cast<std::uintptr_t>(storage_.data());
    offset_ = (kAlign - addr % kAlign) % kAlign / sizeof(T);
  }
  T* at(std::size_t k) { return storage_.data() + offset_ + k; }

 private:
  static constexpr std::size_t kAlign = 128;
  static constexpr std::size_t kPad = 2 * kAlign / sizeof(T);
  std::vector<T> storage_;
  std::size_t offset_ = 0;
};

// The benchmark contracts repeated to n rows, in 128 byte aligned columns. The values repeat
// every inputs.size() rows but every row has its own address, so the memory traffic is real,
// and the batch loop has no branches, so repeated values do not help it.
struct SweepColumns {
  AlignedColumn<optio::OptionType> type;
  AlignedColumn<double> spot, strike, expiry, rate, dividend, sigma, out;

  SweepColumns(const std::vector<Input>& inputs, std::size_t n)
      : type(n), spot(n), strike(n), expiry(n), rate(n), dividend(n), sigma(n), out(n) {
    // Fill a few elements past n too, so the shifted view reads initialized values.
    for (std::size_t i = 0; i < n + 4; ++i) {
      const Input& in = inputs[i % inputs.size()];
      type.at(0)[i] = in.contract.type;
      spot.at(0)[i] = in.contract.spot;
      strike.at(0)[i] = in.contract.strike;
      expiry.at(0)[i] = in.contract.expiry;
      rate.at(0)[i] = in.contract.rate;
      dividend.at(0)[i] = in.contract.dividend;
      sigma.at(0)[i] = in.sigma;
      out.at(0)[i] = 0.0;
    }
  }
  // The first n rows with every column starting `shift` bytes past a 128 byte boundary.
  optio::ContractBatch view(std::size_t n, std::size_t shift) {
    const std::size_t d = shift / sizeof(double);
    return {{type.at(shift / sizeof(optio::OptionType)), n},
            {spot.at(d), n},
            {strike.at(d), n},
            {expiry.at(d), n},
            {rate.at(d), n},
            {dividend.at(d), n},
            {sigma.at(d), n}};
  }
  std::span<double> output(std::size_t n, std::size_t shift) {
    return {out.at(shift / sizeof(double)), n};
  }
};

// One sample of ns per contract of price() on n rows. It makes enough calls to price at
// least `work` contracts, so even a batch of 1 is timed well above the clock tick, after one
// untimed call that brings the rows back into the caches the previous sample evicted.
template <typename F>
double sweep_sample(std::size_t n, std::size_t work, double& checksum, const std::span<double> out,
                    F price) {
  const std::size_t calls = std::max<std::size_t>(1, work / n);
  price();
  const auto start = Clock::now();
  for (std::size_t c = 0; c < calls; ++c) price();
  const auto stop = Clock::now();
  checksum += out[0] + out[n - 1];
  return std::chrono::duration<double, std::nano>(stop - start).count() /
         static_cast<double>(calls * n);
}

double median(std::vector<double> v) {
  std::sort(v.begin(), v.end());
  return v[v.size() / 2];
}

struct SweepRow {
  std::size_t n;
  double aligned, shifted, pooled;
};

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
  ChainText chain(inputs);
  std::size_t chain_bad_rows = 0;
  const auto [t_chain_parse, t_chain] = chain_ns_per_row(chain, reps, checksum, chain_bad_rows);
  std::size_t chain_unsolved = 0;
  double worst_chain_error = 0.0;
  for (std::size_t i = 0; i < chain.out.size(); ++i) {
    if (chain.out[i].status != optio::IvStatus::Ok) {
      ++chain_unsolved;
    } else {
      worst_chain_error =
          std::max(worst_chain_error, std::fabs(chain.out[i].sigma - chain.sigma[i]));
    }
  }
  const double t_tree = median_ns_per_call(tree_inputs, reps, checksum, [](const Input& in) {
    return optio::binomial_price(in.contract, in.sigma, 500, optio::Exercise::American);
  });
  const double t_lr = median_ns_per_call(tree_inputs, reps, checksum, [](const Input& in) {
    return optio::binomial_price(in.contract, in.sigma, 501, optio::Exercise::American,
                                 optio::Tree::LeisenReimer);
  });

  // American implied vol: the first contracts priced American with a Leisen-Reimer tree of
  // kAmSteps steps, kept only when that price is clear of the American bounds, then solved.
  constexpr int kAmSteps = 201;
  std::vector<Input> am_inputs;
  for (const Input& in : tree_inputs) {
    const optio::Contract& c = in.contract;
    Input am = in;
    am.price = optio::binomial_price(c, in.sigma, kAmSteps, optio::Exercise::American,
                                     optio::Tree::LeisenReimer);
    const bool call = c.type == optio::OptionType::Call;
    const double lower = std::max(std::max(call ? c.spot - c.strike : c.strike - c.spot, 0.0),
                                  optio::bs_bounds(c).lower);
    if (am.price - lower > 1e-6) am_inputs.push_back(am);
  }
  int am_iterations = 0;
  int am_worst = 0;
  const double t_am_iv = median_ns_per_call(am_inputs, reps, checksum, [&](const Input& in) {
    const auto iv = optio::american_implied_vol(in.contract, in.price, kAmSteps);
    am_iterations += iv.iterations;
    am_worst = std::max(am_worst, iv.iterations);
    return iv.sigma;
  });
  std::size_t am_unsolved = 0;
  double worst_am_error = 0.0;
  for (const Input& in : am_inputs) {
    const optio::IvResult iv = optio::american_implied_vol(in.contract, in.price, kAmSteps);
    if (iv.status != optio::IvStatus::Ok) {
      ++am_unsolved;
    } else {
      worst_am_error = std::max(worst_am_error, std::fabs(iv.sigma - in.sigma));
    }
  }
  const double am_avg_iterations =
      static_cast<double>(am_iterations) /
      static_cast<double>(am_inputs.size() * static_cast<std::size_t>(reps + 1));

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

  // Cache sweep. One thread on 128 byte aligned columns, the same columns shifted 8 bytes off
  // that boundary, and a pool of every core with its default cutoff, at batch sizes from 1 to
  // 10 million, so the working set walks out of each cache level in turn.
  std::vector<std::size_t> cache_sizes_n;
  for (std::size_t s = 1; s <= (quick ? std::size_t{1} << 14 : std::size_t{1} << 23); s *= 2) {
    cache_sizes_n.push_back(s);
  }
  if (!quick) cache_sizes_n.push_back(10'000'000);
  const std::size_t sweep_work = quick ? std::size_t{1} << 12 : std::size_t{1} << 20;
  const int sweep_reps = quick ? 3 : 7;
  std::vector<SweepRow> cache_rows;
  {
    SweepColumns sc(inputs, *std::max_element(cache_sizes_n.begin(), cache_sizes_n.end()));
    optio::BatchPool pool(all_cores);
    // Samples are taken in rounds, every size and variant once per round, and the variants
    // swap order every round. A laptop's clock drifts over a run of this length, so timing
    // each size to completion before the next would turn the drift into a false trend
    // against size. The first round only warms up.
    std::vector<std::vector<double>> samples(cache_sizes_n.size() * 3);
    for (int round = 0; round <= sweep_reps; ++round) {
      for (std::size_t i = 0; i < cache_sizes_n.size(); ++i) {
        const std::size_t s = cache_sizes_n[i];
        for (int v = 0; v < 3; ++v) {
          const int variant = round % 2 == 0 ? v : 2 - v;
          const std::size_t shift = variant == 1 ? 8 : 0;
          const optio::ContractBatch in = sc.view(s, shift);
          const std::span<double> out = sc.output(s, shift);
          const double ns = variant == 2 ? sweep_sample(s, sweep_work, checksum, out,
                                                        [&] { pool.price(in, out); })
                                         : sweep_sample(s, sweep_work, checksum, out,
                                                        [&] { optio::bs_price_batch(in, out); });
          if (round > 0) samples[i * 3 + static_cast<std::size_t>(variant)].push_back(ns);
        }
      }
    }
    for (std::size_t i = 0; i < cache_sizes_n.size(); ++i) {
      cache_rows.push_back({cache_sizes_n[i], median(samples[i * 3]), median(samples[i * 3 + 1]),
                            median(samples[i * 3 + 2])});
    }
  }
  const CacheSizes caches = cache_sizes();
  constexpr std::size_t kBytesPerContract = sizeof(optio::OptionType) + 7 * sizeof(double);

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
  row("option chain, parse rows", t_chain_parse);
  row("option chain, parse and solve", t_chain);
  std::printf("| American put/call, CRR 500 steps | %.0f | %.1fK |\n", t_tree, 1e6 / t_tree);
  std::printf("| American put/call, Leisen-Reimer 501 steps | %.0f | %.1fK |\n", t_lr, 1e6 / t_lr);
  std::printf("| American implied vol, Leisen-Reimer %d steps | %.0f | %.1fK |\n", kAmSteps,
              t_am_iv, 1e6 / t_am_iv);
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
      "\n| cache sweep, contracts | working set KB | 1 thr aligned ns / contract | 1 thr 8 bytes "
      "off | %u thr aligned |\n|---:|---:|---:|---:|---:|\n",
      all_cores);
  for (const SweepRow& r : cache_rows) {
    std::printf("| %zu | %.1f | %.2f | %.2f | %.2f |\n", r.n,
                static_cast<double>(r.n * kBytesPerContract) / 1024.0, r.aligned, r.shifted,
                r.pooled);
  }
  std::printf("\n%zu bytes per contract. data caches:", kBytesPerContract);
  const std::pair<const char*, std::size_t> levels[] = {
      {"L1", caches.l1}, {"L2", caches.l2}, {"L3", caches.l3}};
  for (const auto& [name, bytes] : levels) {
    if (bytes == 0) {
      std::printf(" %s not reported.", name);
    } else {
      std::printf(" %s %zu KB holds %zu contracts.", name, bytes / 1024, bytes / kBytesPerContract);
    }
  }
  std::printf("\n");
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
  std::printf(
      "option chain: %zu rows, %zu failed to parse, %zu not solved, worst sigma error %.2e\n",
      chain.lines.size(), chain_bad_rows, chain_unsolved, worst_chain_error);
  std::printf(
      "american implied vol: %zu contracts, %.2f tree evaluations on average, %d at worst, %zu "
      "not solved, worst sigma error %.2e\n",
      am_inputs.size(), am_avg_iterations, am_worst, am_unsolved, worst_am_error);
  return worst_iv_error < 1e-6 && worst_batch_error < 1e-6 && chain_bad_rows == 0 &&
                 chain_unsolved == 0 && worst_chain_error < 1e-6 && am_unsolved == 0 &&
                 worst_am_error < 1e-6
             ? 0
             : 1;
}
