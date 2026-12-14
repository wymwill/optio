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
   sigma is off by more than `1e-6`, from the scalar solver or from the batch solver. It also
   prints how many rows of the batch differ from the scalar solver in status or in evaluation
   count.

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

## Multithreaded batch

`optio_bench` builds one `BatchPool` for 1, 2, 4 and all hardware threads, outside the timing
and with the cutoff set to 0, so every batch goes to the workers. A pool of 1 thread calls
`bs_price_batch` directly, so its row is the single thread baseline. It then times one call
per sample and reports the median.

* **Scaling.** The whole 100,000 contract batch, 55 samples per thread count.
* **Back to back calls.** The first n contracts, 101 calls in a row. The workers finished the
  previous call microseconds earlier and are still spinning inside `std::atomic::wait`, so
  waking them is cheap. This is the best case, a pool fed without pause.
* **After 1 ms idle.** The same, with a 1 ms sleep before every call. The workers have gone to
  sleep in the kernel and each call pays to wake them. This is the case that sets the cutoff.
  The sleep also lets the core slow down, which is why even 1 thread is slower at 256 contracts.

### False sharing

Cores keep their caches coherent one line at a time, 128 bytes on Apple silicon and 64 on x86.
When two cores write different doubles that sit in the same line, each write takes the line
away from the other core, so the line moves back and forth between their caches even though
the data does not overlap. That is false sharing, and it can make threads slower than one.
`BatchPool` avoids it on the output by rounding every chunk edge up to a 128 byte boundary of
the output address, so each line of the output is written by exactly one thread, whatever
the alignment of the array. The inputs are only read, and lines that are only read can sit in
many caches at once. The two shared counters are each on their own line, and the job is
written once per call by the caller before any worker reads it.

### Results

Three runs of `./build/release/optio_bench`, median of the three for every cell, on battery at
2% charge. The CPU was throttling, and the single thread time moved from 22 to 30 ns per
contract within one run, so compare columns within a row, not runs on different days.

| Batch of 100,000, threads | ns per contract | Contracts per second | Speedup |
|---|---:|---:|---:|
| 1 | 23.07 | 43.3M | 1.00 |
| 2 | 11.25 | 88.9M | 2.00 |
| 4 | 5.74 | 174.2M | 3.91 |
| 15 | 4.26 | 234.7M | 5.43 |

Back to back calls, ns per contract.

| Batch size | 1 thread | 2 threads | 4 threads | 15 threads |
|---:|---:|---:|---:|---:|
| 256 | 25.06 | 12.70 | 7.16 | 233.56 |
| 1,024 | 28.08 | 14.49 | 7.53 | 42.85 |
| 2,048 | 29.87 | 14.49 | 7.37 | 25.11 |
| 4,096 | 30.13 | 15.11 | 7.28 | 16.47 |
| 8,192 | 29.28 | 15.09 | 7.62 | 12.19 |
| 16,384 | 25.14 | 14.77 | 7.92 | 9.89 |
| 32,768 | 22.47 | 12.63 | 7.55 | 6.83 |
| 100,000 | 22.44 | 11.25 | 5.65 | 3.77 |

After 1 ms idle, ns per contract.

| Batch size | 1 thread | 2 threads | 4 threads | 15 threads |
|---:|---:|---:|---:|---:|
| 256 | 50.13 | 144.21 | 146.32 | 299.48 |
| 1,024 | 29.58 | 22.62 | 21.44 | 40.49 |
| 2,048 | 29.17 | 18.41 | 14.38 | 24.35 |
| 4,096 | 29.27 | 16.65 | 10.73 | 16.10 |
| 8,192 | 29.57 | 15.69 | 9.08 | 11.92 |
| 16,384 | 29.12 | 15.45 | 8.22 | 9.98 |
| 32,768 | 23.33 | 14.85 | 8.04 | 8.85 |
| 100,000 | 22.63 | 11.58 | 6.67 | 4.38 |

* With workers awake, 2 and 4 threads pay off at every size measured, down to 256 contracts.
  15 threads do not pay off until about 2,048, because waking 14 threads costs tens of
  microseconds. A call of 256 contracts takes about 60
* With workers asleep, threads do not pay off at 256 contracts for any count. 2 and 4 threads
  win from 1,024 and 15 threads from 2,048. The break even size is therefore between 256 and
  1,024 for 2 and 4 threads and between 1,024 and 2,048 for 15
* The default cutoff, 256 contracts per thread, gives 512, 1,024 and 3,840 for 2, 4 and 15
  threads, at or above every measured break even
* 15 threads reach only 5.4 times one thread. This M5 Pro has 5 performance and 10 efficiency
  cores, the chunks are equal, and the call ends when the slowest core finishes

### Before and after

The change adds `BatchPool` and the new benchmark tables and does not touch the code behind
the existing rows. Three runs before and three after, median of the three.

| Operation | Before, ns | After, ns |
|---|---:|---:|
| Black Scholes price | 28.2 | 37.1 |
| Black Scholes price, batch | 15.5 | 18.8 |
| Price and 5 Greeks | 28.9 | 34.7 |
| Black 76 price | 29.6 | 35.2 |
| Black 76 price and 5 Greeks | 31.0 | 39.3 |
| Implied vol | 153.4 | 197.0 |
| American option, CRR with 500 steps | 96,001 | 127,410 |

Every row is slower after by 19 to 33 percent, including the tree, which shares no code with
the batch. Within each set the slowest run was up to 1.65 times the fastest, and the battery
stayed at 2% throughout, so this is throttling and not the change. Latency per call was 41,
42 and 84 ns (p50, p99, p99.9) before against 42, 84 and 84 after for the price, and 166, 417
and 667 before against 208, 542 and 834 after for implied vol, which moved with the throughput
rows. Implied vol needs 3.83 evaluations on average and 16 at worst in both. The README table
for the single thread rows still shows the Black 76 runs.

## Binomial trees

`optio_bench` times the American price for both trees on the first 1,000 contracts, CRR with
500 steps and Leisen Reimer with 501, the nearest odd count. It then prices the first 200
contracts as European options with both trees at 11, 25, 51, 101, 201, 401, 801, 1601 and
3201 steps. Leisen Reimer needs odd counts and CRR gets the same ones. For each count it
reports the largest absolute error against the Black Scholes price, which is exact for a
European option, and the median ns per price over 5 timed passes after a warm up. The errors
do not depend on the machine, so they are identical in every run.

A last table takes three error targets, `1e-2`, `1e-3` and `1e-4`, and shows the fewest
listed steps with which each tree reaches it, with the time and the ratio of the two times.
The step counts form a grid, so a tree may reach a target with fewer steps than the table
shows. CRR reaches only `1e-2` within 3201 steps.

### Results

Three runs of `./build/release/optio_bench`, plugged in, median of the three for every time.

| Steps | CRR max error | CRR ns | Leisen Reimer max error | Leisen Reimer ns |
|---:|---:|---:|---:|---:|
| 11 | `7.83e-01` | 95 | `1.16e-02` | 114 |
| 25 | `3.37e-01` | 206 | `2.42e-03` | 219 |
| 51 | `1.47e-01` | 433 | `6.01e-04` | 450 |
| 101 | `8.78e-02` | 949 | `1.56e-04` | 1,001 |
| 201 | `3.74e-02` | 2,578 | `3.96e-05` | 2,579 |
| 401 | `2.15e-02` | 8,457 | `9.99e-06` | 8,454 |
| 801 | `1.08e-02` | 31,294 | `2.51e-06` | 31,258 |
| 1601 | `4.70e-03` | 120,212 | `6.29e-07` | 120,086 |
| 3201 | `2.53e-03` | 472,586 | `1.57e-07` | 472,239 |

| Max error target | CRR steps | CRR ns | Leisen Reimer steps | Leisen Reimer ns | Speedup |
|---|---:|---:|---:|---:|---:|
| `1e-2` | 1601 | 120,212 | 25 | 219 | 549 |
| `1e-3` | more than 3201 | | 51 | 450 | |
| `1e-4` | more than 3201 | | 201 | 2,579 | |

* The two trees cost the same per step to within run to run noise. They share one rollback
  and differ only in three numbers computed before it
* The European rollback runs at about 0.09 ns per node update at 3201 steps. Compiled with
  `-Rpass=loop-vectorize`, clang reports the European version of that loop vectorized with
  width 2 and the American version, which checks early exercise at every node, not vectorized
* From 11 to 101 steps Leisen Reimer took 13 to 52 ns more per price than CRR. Its setup
  makes a few more `log`, `exp` and `expm1` calls. From 201 steps on the two are within noise

### Before and after

The change adds the Leisen Reimer tree, moves the CRR tree onto the shared rollback and adds
the new rows and tables. Three runs before and three after, median of the three, plugged in.

| Operation | Before, ns | After, ns |
|---|---:|---:|
| Black Scholes price | 30.8 | 31.4 |
| Black Scholes price, batch | 14.8 | 14.8 |
| Price and 5 Greeks | 27.0 | 27.2 |
| Black 76 price | 27.6 | 27.4 |
| Black 76 price and 5 Greeks | 28.3 | 28.2 |
| Implied vol | 141.2 | 141.6 |
| American option, CRR with 500 steps | 83,508 | 83,609 |
| American option, Leisen Reimer with 501 steps | | 84,032 |

Every existing row moved by 2 percent or less, so the shared rollback costs CRR nothing
measurable. Latency per call was 41, 42 and 83 ns (p50, p99, p99.9) for the price in both, 41,
42 and 125 before against 41, 42 and 84 after for price and Greeks, and 125, 375 and 542 before
against 125, 334 and 542 after for implied vol. Implied vol needs 3.83 evaluations on average
and 16 at worst in both. The checksum changed because it now also sums the new tree rows.
The README table for the other rows still shows the Black 76 runs.

## Batch implied vol

`optio_bench` passes the same 100,000 contracts and their prices to `implied_vol_batch` in one
call as a structure of arrays and times 11 such calls after a warm up. It reports the median
time divided by 100,000, so the row is ns per solve and compares directly with the scalar row.

### How it works

The batch takes the rows 256 at a time. A first pass checks each row exactly as `implied_vol`
does and writes the result of every row that needs no iteration (invalid input, a price at or
beyond a bound). The other rows become lanes, with their discounted spot and strike, `ln(S/K)`
and starting guess computed once with the same standard library calls as the scalar solver.

Then the block steps in lockstep. One step is one pass over the unfinished lanes that prices
each at its current sigma with the fast `exp` and N, shrinks its bracket and picks the Newton
step or the midpoint with a select instead of a branch. A second pass writes each lane's
result and packs the unfinished lanes to the front, moving the write position only past a
lane that is still running. The next step runs over fewer lanes. Without the packing every
lane would run as many steps as the slowest lane of its block.

Compiled with `-Rpass=loop-vectorize`, Apple clang 21 reports the step loop vectorized with
width 2 only because of `#pragma clang loop vectorize(enable)` on it. Without the pragma its
cost model leaves the loop scalar. The pragma is guarded to clang, since GCC does not know it.

### Choices that were measured

These came from a temporary harness that counted evaluations per block and timed the scalar
solver and the batch on the same 100,000 contracts, 11 passes and the median, in three rounds,
with the library source changed by hand for each variant. The harness is not part of the repository, so treat them as the
reason for the choices, not as results to reproduce.

* On the benchmark set the slowest lane of a block of 256 needs 7 to 16 evaluations, 12 in
  the median block, while the average is 3.83. Without the packing the steps would price 3.1
  times as many lanes
* Without the pragma the batch took 101 to 105 ns per solve, with it 77 to 85 ns
* Blocks of 32, 64 and 128 lanes took 103 to 111 ns, blocks of 256, 512 and 1,024 took 84 to
  87 ns. 256 lanes of state take 26 KB, small enough for the L1 cache
* Using the fast `exp` and `log` in the setup pass as well took 81 to 83 ns against about 84,
  too little to give up identical statuses at the bounds, so the setup keeps the standard
  library

### Results

Three runs of `./build/release/optio_bench`, plugged in, median of the three.

| Operation | ns per solve | Solves per second |
|---|---:|---:|
| Implied vol, one call per contract | 140.6 | 7.1M |
| Implied vol, batch of 100,000 | 86.6 | 11.5M |

The batch is 1.62 times faster. Both need 3.83 price evaluations on average and 16 at worst,
both recover every sigma within `6.53e-07`, and all 100,000 rows have the same status and the
same evaluation count in the batch as in the scalar solver.

### Before and after

The change adds the batch solver and its benchmark row and moves the starting guess and the
option checks of the scalar solver into helpers it shares with the batch. Three runs before
and three after, median of the three, plugged in.

| Operation | Before, ns | After, ns |
|---|---:|---:|
| Black Scholes price | 29.9 | 31.5 |
| Black Scholes price, batch | 14.8 | 14.9 |
| Price and 5 Greeks | 26.7 | 26.9 |
| Black 76 price | 27.4 | 27.4 |
| Black 76 price and 5 Greeks | 27.7 | 28.2 |
| Implied vol | 138.7 | 140.6 |
| Implied vol, batch | | 86.6 |
| American option, CRR with 500 steps | 83,576 | 82,491 |
| American option, Leisen Reimer with 501 steps | 87,865 | 82,834 |

The scalar implied vol moved by 1.4 percent and the other rows by 5 percent or less in either
direction, which is run to run noise. The first after run had a Black Scholes price of 37.2 ns
and the other two 31.5 and 30.7. Latency per call was 41, 42 and 84 ns (p50, p99, p99.9)
before against 41, 42 and 83 after for the price, and 125, 334 and 541 before against 125, 334
and 542 after for implied vol. The checksum changed because it now also sums the batch
sigmas. The README table for the other rows still shows the Black 76 runs.

## Charts

`make plots` redraws the three README charts. The price, delta and gamma charts are
deterministic, since each point is one call to the `optio` CLI. The latency chart is one
`optio_bench` run, so its tail bars move between runs like the table does.

## Before and after the QuantLib cross check

The QuantLib cross check adds a test, a data file and a Python tool and changes no library or
benchmark code. Three runs of `./build/release/optio_bench` before and after, median of the
three, on battery power with the machine throttled, so every row is about twice the README
table. The README table was not replaced by these runs.

| Operation | Before, ns | After, ns |
|---|---:|---:|
| Black Scholes price | 54.4 | 54.9 |
| Black Scholes price, batch | 30.1 | 29.9 |
| Price and 5 Greeks | 56.0 | 55.8 |
| Implied vol | 270.1 | 276.8 |
| Implied vol, batch | 180.2 | 184.3 |
| American option, CRR with 500 steps | 153,403 | 151,730 |
| American option, Leisen Reimer with 501 steps | 155,485 | 153,056 |

The fastest after run was much quicker on implied vol and the trees (217.7 ns and 93,556 ns),
which shows how far the machine state moved between runs. The batch implied vol needs 3.83
evaluations on average and differs from the scalar solver on no row in every run, so every
difference is run to run noise.

## Caveats

* Laptop numbers move by about 10 to 20 percent between runs because of frequency scaling and
  background load. Compare runs on the same machine, plugged in.
* The batch is random, so the branch predictor sees a realistic mix of calls and puts and of
  contracts in and out of the money. A batch of identical contracts would look faster.
* `optio_bench --quick` runs 2,000 contracts and 3 passes. CI uses it only as a smoke test.
