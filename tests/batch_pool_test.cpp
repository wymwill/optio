#include <doctest/doctest.h>

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <span>
#include <vector>

#include "grid.hpp"
#include "optio/batch.hpp"
#include "optio/batch_pool.hpp"

using namespace optio;

namespace {

// The grid repeated until it has at least n rows, as a structure of arrays.
struct Columns {
  std::vector<OptionType> type;
  std::vector<double> spot, strike, expiry, rate, dividend, sigma;

  explicit Columns(std::size_t n) {
    const auto cases = test::grid();
    for (std::size_t i = 0; i < n; ++i) {
      const auto& [c, vol] = cases[i % cases.size()];
      type.push_back(c.type);
      spot.push_back(c.spot);
      strike.push_back(c.strike);
      expiry.push_back(c.expiry);
      rate.push_back(c.rate);
      dividend.push_back(c.dividend);
      sigma.push_back(vol);
    }
  }
  [[nodiscard]] ContractBatch view() const {
    return {type, spot, strike, expiry, rate, dividend, sigma};
  }
};

// Bit for bit equality, so even the sign of a zero must match. An empty vector may hand out a
// null data(), and memcmp with a null pointer is undefined even for a length of 0 (glibc
// declares both pointers nonnull, so UBSan with GCC reports it), hence the empty case first.
bool same_bits(std::span<const double> a, std::span<const double> b) {
  if (a.size() != b.size()) return false;
  return a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0;
}

}  // namespace

TEST_SUITE("batch pool") {
  TEST_CASE("equals the single thread batch bit for bit for any size and thread count") {
    const std::size_t sizes[] = {0, 1, 2, 15, 16, 17, 31, 100, 961, 4'099, 20'000};
    for (const unsigned threads : {1U, 2U, 3U, 4U, 8U, 16U}) {
      // min_parallel 0 sends even the smallest batches to the workers.
      BatchPool pool(threads, 0);
      CHECK(pool.threads() == threads);
      for (const std::size_t n : sizes) {
        CAPTURE(threads);
        CAPTURE(n);
        const Columns cols(n);
        std::vector<double> expected(n, -1.0);
        bs_price_batch(cols.view(), expected);
        std::vector<double> out(n, -2.0);
        pool.price(cols.view(), out);
        CHECK(same_bits(out, expected));
      }
    }
  }

  TEST_CASE("an output that does not start on a cache line still matches") {
    const std::size_t n = 5'000;
    const Columns cols(n);
    std::vector<double> expected(n);
    bs_price_batch(cols.view(), expected);
    std::vector<double> storage(n + 16, -3.0);
    BatchPool pool(4, 0);
    for (std::size_t shift = 0; shift < 16; ++shift) {
      CAPTURE(shift);
      const std::span<double> out(storage.data() + shift, n);
      pool.price(cols.view(), out);
      CHECK(same_bits(out, expected));
    }
  }

  TEST_CASE("chunk boundaries fall on cache lines of the output") {
    const std::size_t n = 10'000;
    std::vector<double> storage(n + 16);
    for (std::size_t shift = 0; shift < 16; ++shift) {
      const double* out = storage.data() + shift;
      for (const unsigned threads : {2U, 3U, 4U, 7U, 15U}) {
        CAPTURE(shift);
        CAPTURE(threads);
        std::size_t previous = 0;
        for (unsigned k = 1; k < threads; ++k) {
          const std::size_t b = BatchPool::chunk_begin(out, n, threads, k);
          CHECK(b >= previous);
          CHECK(b <= n);
          if (b < n) {
            CHECK(reinterpret_cast<std::uintptr_t>(out + b) % BatchPool::kCacheLine == 0);
          }
          previous = b;
        }
        CHECK(BatchPool::chunk_begin(out, n, threads, 0) == 0);
        CHECK(BatchPool::chunk_begin(out, n, threads, threads) == n);
      }
    }
  }

  TEST_CASE("a batch below min_parallel runs on the caller alone and still matches") {
    const Columns cols(500);
    std::vector<double> expected(500);
    bs_price_batch(cols.view(), expected);
    BatchPool pool(4, 1'000);
    std::vector<double> out(500);
    pool.price(cols.view(), out);
    CHECK(same_bits(out, expected));
  }

  TEST_CASE("the default cutoff is kMinPerThread contracts per thread") {
    const std::size_t cutoff = BatchPool::kMinPerThread * 4;
    BatchPool pool(4);
    for (const std::size_t n : {cutoff - 1, cutoff, cutoff + 1}) {
      CAPTURE(n);
      const Columns cols(n);
      std::vector<double> expected(n);
      bs_price_batch(cols.view(), expected);
      std::vector<double> out(n);
      pool.price(cols.view(), out);
      CHECK(same_bits(out, expected));
    }
  }

  TEST_CASE("zero threads means one, and many calls in a row reuse the same workers") {
    BatchPool none(0);
    CHECK(none.threads() == 1);
    const Columns cols(3'000);
    std::vector<double> expected(3'000);
    bs_price_batch(cols.view(), expected);
    BatchPool pool(4, 0);
    std::vector<double> out(3'000);
    for (int call = 0; call < 200; ++call) {
      out.assign(out.size(), -1.0);
      pool.price(cols.view(), out);
      REQUIRE(same_bits(out, expected));
    }
  }
}
