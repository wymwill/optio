# Benchmark method

How `bench/bench.cpp` measures the numbers in the README.

1. It generates 100,000 contracts from a fixed seed with a small handwritten xorshift
   generator, so every run on every platform prices the same inputs. Contracts priced within
   `1e-6` of a no arbitrage bound are skipped because their implied vol is not well defined.
2. It runs each operation once over the whole batch to warm the caches and branch predictors.
3. It times 11 passes over the batch with `std::chrono::steady_clock` and reports the
   **median** time per call (batch time divided by batch size).
4. It sums every result into a printed checksum, so the optimizer cannot remove the work.
5. It solves implied vol again for every contract and exits with code 1 if any recovered
   sigma is off by more than `1e-6`.

## Why time the batch

Reading the clock costs tens of nanoseconds, about as much as one pricing call, so timing
each call on its own would mostly measure the clock. The tradeoff is that batch timing gives
the mean cost per call within a pass, not a latency distribution per call (p99, max). For a
pure function with no I/O and no allocation the mean is the number that matters. A latency
sensitive service would need the distribution.

## Caveats

* Laptop numbers move by about 10 to 20 percent between runs because of frequency scaling and
  background load. Compare runs on the same machine, plugged in.
* The batch is random, so the branch predictor sees a realistic mix of calls and puts and of
  contracts in and out of the money. A batch of identical contracts would look faster.
* `optio_bench --quick` runs 2,000 contracts and 3 passes. CI uses it only as a smoke test.
