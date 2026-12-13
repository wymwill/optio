#include "optio/batch_pool.hpp"

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <span>
#include <thread>

namespace optio {

BatchPool::BatchPool(unsigned threads, std::size_t min_parallel)
    : threads_(std::max(threads, 1U)), min_parallel_(min_parallel) {
  workers_.reserve(threads_ - 1);
  for (unsigned k = 1; k < threads_; ++k) workers_.emplace_back(&BatchPool::worker, this, k);
}

BatchPool::BatchPool(unsigned threads)
    : BatchPool(threads, kMinPerThread * std::max(threads, 1U)) {}

BatchPool::~BatchPool() {
  stop_ = true;
  generation_.fetch_add(1, std::memory_order_release);
  generation_.notify_all();
  for (std::thread& t : workers_) t.join();
}

std::size_t BatchPool::chunk_begin(const double* out, std::size_t n, unsigned threads,
                                   unsigned k) noexcept {
  if (k == 0) return 0;
  if (k >= threads) return n;
  // k n / threads without overflowing k n.
  const std::size_t ideal = n / threads * k + n % threads * k / threads;
  const auto base = reinterpret_cast<std::uintptr_t>(out);
  const std::uintptr_t addr = base + ideal * sizeof(double);
  const std::uintptr_t aligned = (addr + (kCacheLine - 1)) & ~std::uintptr_t{kCacheLine - 1};
  return std::min<std::size_t>((aligned - base) / sizeof(double), n);
}

void BatchPool::run_chunk(unsigned k) const noexcept {
  const ContractBatch& in = *job_in_;
  const std::size_t n = job_out_.size();
  const std::size_t begin = chunk_begin(job_out_.data(), n, threads_, k);
  const std::size_t count = chunk_begin(job_out_.data(), n, threads_, k + 1) - begin;
  if (count == 0) return;
  const ContractBatch part{in.type.subspan(begin, count),   in.spot.subspan(begin, count),
                           in.strike.subspan(begin, count), in.expiry.subspan(begin, count),
                           in.rate.subspan(begin, count),   in.dividend.subspan(begin, count),
                           in.sigma.subspan(begin, count)};
  bs_price_batch(part, job_out_.subspan(begin, count));
}

void BatchPool::worker(unsigned k) noexcept {
  std::uint64_t seen = 0;
  for (;;) {
    // Sleeps until generation_ differs from seen. The acquire pairs with the caller's release,
    // so the job written before the bump is visible here.
    generation_.wait(seen, std::memory_order_acquire);
    seen = generation_.load(std::memory_order_acquire);
    if (stop_) return;
    run_chunk(k);
    if (remaining_.fetch_sub(1, std::memory_order_acq_rel) == 1) remaining_.notify_one();
  }
}

void BatchPool::price(const ContractBatch& in, std::span<double> out) noexcept {
  if (workers_.empty() || out.size() < min_parallel_) {
    bs_price_batch(in, out);
    return;
  }
  job_in_ = &in;
  job_out_ = out;
  remaining_.store(threads_ - 1, std::memory_order_relaxed);
  generation_.fetch_add(1, std::memory_order_release);
  generation_.notify_all();
  run_chunk(0);
  // Every worker writes its chunk before its acq_rel decrement, so once the count reads 0
  // with acquire, the whole output is visible to the caller.
  for (unsigned left = remaining_.load(std::memory_order_acquire); left != 0;
       left = remaining_.load(std::memory_order_acquire)) {
    remaining_.wait(left, std::memory_order_acquire);
  }
}

}  // namespace optio
