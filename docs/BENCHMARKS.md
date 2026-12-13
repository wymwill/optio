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
the mean cost per call within a pass, not a latency distribution per call. The next section
covers the distribution.

## Latency per call

A second pass times every call on its own with two reads of `steady_clock` around it, one
sample per contract, and reports p50, p99, p99.9 and max. Read them with three things in mind.

* **Clock resolution.** On Apple silicon `steady_clock` is driven by a 24 MHz counter, so
  every sample is a whole number of 41.7 ns ticks. A 43 ns price shows up as one or two ticks.
  The benchmark measures the smallest nonzero tick and prints it next to the table. On x86
  Linux the clock resolves single nanoseconds and the rows become smooth.
* **Clock overhead.** The benchmark also times back to back clock reads with nothing between
  them and prints the median. On Apple silicon it is below one tick, so it prints 0. Nothing is
  subtracted from the samples, so every number is an upper bound on the call itself.
* **Max is the machine, not the code.** A single sample can include an interrupt or a context
  switch, which costs microseconds. p99.9 is the highest percentile worth comparing between
  runs.

Batch timing answers how much work per second the code can do. Per call percentiles answer
how long one request can wait, which is what a trading system cares about.

## Before and after the robustness change

The robustness work (input domain in `is_valid`, d1 without sigma squared, gamma reordered,
the tree in log space) was timed against the commit before it. The laptop was on battery and
throttling, so the same binary moved by up to 2.7 times between runs and medians of separate
runs were not comparable. Instead both binaries ran back to back seven times, alternating
which went first, and each pair gives a ratio of new time to old time.

| Operation | Old, median ns | New, median ns | Median ratio new / old | Ratio range |
|---|---:|---:|---:|---:|
| Black Scholes price | 47.9 | 51.1 | 0.95 | 0.70 to 1.10 |
| Black Scholes price, batch | 25.8 | 28.2 | 0.98 | 0.70 to 1.19 |
| Price and 5 Greeks | 47.7 | 51.8 | 0.96 | 0.70 to 1.18 |
| Implied vol | 266.7 | 265.8 | 0.90 | 0.65 to 1.16 |
| American option, CRR with 500 steps | 176,987 | 142,714 | 0.91 | 0.75 to 1.06 |

Every ratio range spans 1, so there is no measurable change. The tree now takes one `exp` per
node in place of two `pow` calls, which may make it slightly faster, but these runs cannot
show that. Implied vol needs the same 3.83 evaluations on average and 16 at worst, and the
checksum is identical, so the results did not change. The README table was measured plugged
in and was not replaced by these throttled runs.

## Before and after the charts and v1.1.0

Version 1.1.0 adds `tools/plot.py` and the README charts and changes no library code. Three
runs of `./build/release/optio_bench` before and after the change, median of the three, on
battery power.

| Operation | Before, ns | After, ns |
|---|---:|---:|
| Black Scholes price | 41.8 | 40.9 |
| Black Scholes price, batch | 22.7 | 22.5 |
| Price and 5 Greeks | 43.1 | 41.6 |
| Implied vol | 213.4 | 213.5 |
| American option, CRR with 500 steps | 129,674 | 128,607 |

Latency per call was 42, 84 and 84 ns (p50, p99, p99.9) for the price both times, 42, 84 and
125 ns for price and Greeks both times, and 208, 542 and 875 ns before against 208, 542 and
834 ns after for implied vol. The checksum, 3.83 evaluations on average and 16 at worst are
identical, so every difference is run to run noise. The README table now shows the after runs.

## Before and after Black 76

Black 76 adds two rows to the throughput table, the price and the price with Greeks, timed on
the same 100,000 contracts written as options on the forward `S e^{(r - q) T}`, so every
Black 76 price equals the Black Scholes price of the same row.

The before runs taken nine days earlier measured 40.9 ns for the price, 22.4 for the batch,
41.2 for the Greeks, 212.2 for implied vol and 127,413 for the tree. Every row came out about a
third faster after the change, including code it does not touch, so those runs do not compare.
The commit before the change was rebuilt in a separate worktree, and the old and new binaries
ran alternately three times each in the same session. Median of the three.

| Operation | Before, ns | After, ns |
|---|---:|---:|
| Black Scholes price | 27.3 | 27.2 |
| Black Scholes price, batch | 14.7 | 14.6 |
| Price and 5 Greeks | 27.1 | 27.5 |
| Black 76 price | | 27.6 |
| Black 76 price and 5 Greeks | | 28.4 |
| Implied vol | 139.5 | 139.9 |
| American option, CRR with 500 steps | 83,903 | 83,931 |

Latency per call was 41, 42 and 84 ns (p50, p99, p99.9) for the price in both, 41, 42 and 83
before against 41, 42 and 84 after for price and Greeks, and 125, 375 and 542 ns for implied vol
in both. Implied vol needs 3.83 evaluations on average and 16 at worst in both. The checksum
changed only because it now also sums the Black 76 rows. Black 76 costs 0.4 ns more than
Black Scholes for the price and 0.9 ns more with Greeks, because it computes the same discount
factor twice and then recomputes rho. The README table and the latency chart now show the
after runs.

## Charts

`make plots` redraws the three README charts. The price, delta and gamma charts are
deterministic, since each point is one call to the `optio` CLI. The latency chart is one
`optio_bench` run, so its tail bars move between runs like the table does.

## Caveats

* Laptop numbers move by about 10 to 20 percent between runs because of frequency scaling and
  background load. Compare runs on the same machine, plugged in.
* The batch is random, so the branch predictor sees a realistic mix of calls and puts and of
  contracts in and out of the money. A batch of identical contracts would look faster.
* `optio_bench --quick` runs 2,000 contracts and 3 passes. CI uses it only as a smoke test.
