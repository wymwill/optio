#pragma once
// bs_price_batch split across a small fixed pool of threads.
//
// The threads are created once, in the constructor, and sleep between calls. A call to price
// publishes the job, wakes the workers, prices the first chunk on the calling thread and waits
// for the rest. It creates no thread, takes no lock and allocates nothing.
//
// Each thread runs bs_price_batch on its own contiguous chunk, so the result is bit for bit
// the single thread result (tests/batch_pool_test.cpp checks it).
//
// False sharing. A cache line is the unit the cores keep coherent, so two cores writing
// different doubles in the same line still fight over it, and the line bounces between their
// caches on every write. Every chunk boundary is rounded up to a multiple of kCacheLine bytes
// of the output address, so no output line is written by two threads. The shared control
// state (the job and the counters) is written by one thread at a time, once per call, and the
// two counters live on separate lines.

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <span>
#include <thread>
#include <vector>

#include "optio/batch.hpp"

namespace optio {

class BatchPool {
 public:
  /// Bytes per cache line assumed for the output chunks and the control state. 128 is the
  /// line size on Apple silicon and covers the 64 byte lines and pair prefetch of x86.
  static constexpr std::size_t kCacheLine = 128;

  /// By default a batch smaller than kMinPerThread times threads() runs on the calling thread
  /// alone, because waking sleeping workers then costs more than it saves. docs/BENCHMARKS.md
  /// measures the break even size on workers that were asleep. It lies between 256 and 1,024
  /// contracts for 2 and 4 threads and between 1,024 and 2,048 for 15, so the default cutoff
  /// (512, 1,024 and 3,840) sits at or above it.
  static constexpr std::size_t kMinPerThread = 256;

  /// Starts threads - 1 workers, the calling thread being the last one. 0 is treated as 1,
  /// which starts none. Batches below min_parallel run on the calling thread alone (0 sends
  /// every batch to the workers). Construction is the only place this class allocates, and
  /// like std::thread it throws std::system_error if the system cannot start a thread.
  BatchPool(unsigned threads, std::size_t min_parallel);
  /// The same with min_parallel = kMinPerThread * threads().
  explicit BatchPool(unsigned threads);
  ~BatchPool();
  BatchPool(const BatchPool&) = delete;
  BatchPool& operator=(const BatchPool&) = delete;

  /// Same contract and same result as bs_price_batch(in, out), bit for bit.
  /// One call at a time per pool: price must not be called concurrently on the same pool.
  void price(const ContractBatch& in, std::span<double> out) noexcept;

  /// Total threads used for a large batch, the caller included.
  [[nodiscard]] unsigned threads() const noexcept { return threads_; }

  /// First index of chunk k (0 <= k <= threads) of an output of n doubles at out. Chunk 0
  /// starts at 0 and chunk `threads` at n. Every other boundary is k n / threads rounded up
  /// so that out + begin is a multiple of kCacheLine, then capped at n.
  [[nodiscard]] static std::size_t chunk_begin(const double* out, std::size_t n, unsigned threads,
                                               unsigned k) noexcept;

 private:
  void run_chunk(unsigned k) const noexcept;
  void worker(unsigned k) noexcept;

  unsigned threads_;
  std::size_t min_parallel_;
  std::vector<std::thread> workers_;

  // The current job, written by the caller before it bumps generation_.
  const ContractBatch* job_in_ = nullptr;
  std::span<double> job_out_;
  bool stop_ = false;

  // Bumped by the caller to start a job. Workers sleep on it.
  alignas(kCacheLine) std::atomic<std::uint64_t> generation_{0};
  // Workers still running the current job. The caller sleeps on it.
  alignas(kCacheLine) std::atomic<unsigned> remaining_{0};
};

}  // namespace optio
