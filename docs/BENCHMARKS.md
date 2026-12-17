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
   count. It also exits with code 1 if a row of the option chain benchmark fails to parse, is
   not solved or is off by more than `1e-6`.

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

## Cache and memory

### Method

`optio_bench` builds one set of columns for 10 million contracts, the 100,000 benchmark
contracts repeated. Every row has its own address, so the memory traffic is real, and the
batch loop has no branches, so repeated values do not make it faster. Each column starts on a
128 byte boundary, the cache line on Apple silicon. The sweep times `bs_price_batch` on the
first n rows for n = 1, 2, 4 and so on to 8,388,608, then 10,000,000, in three variants.

* One thread on the aligned columns
* One thread on the same columns shifted 8 bytes past the boundary
* A `BatchPool` of every core with its default cutoff, so a small batch stays on the calling
  thread as it would in use

A sample makes enough calls to price at least 1,048,576 contracts, so a batch of 1 is timed
over a million calls and a batch above a million over one call. One untimed call before each
sample brings the rows back into whatever cache holds them. The bench reports the median of 7
samples per cell.

The samples are taken in rounds. Each round takes one sample of every size and variant, and
the variants swap order every round. A first version timed each size to completion before
the next, and its times rose at the largest sizes. Run with the sizes in reverse order, 10
million contracts came out as the fastest row at 23.4 ns and the slowdown moved to whichever
sizes ran last. On battery the clock frequency steps down during a run, and finishing one size
before the next turns those steps into a false trend against size. The rounds spread the steps
over every cell.

The bench prints the cache sizes the system reports. On macOS it reads `hw.perflevel0`, the
fastest cores, where a single thread runs. On Linux it reads `sysconf`. A contract takes 60
bytes, six input doubles, the 4 byte option type and the output double.

### Results

Three runs of `./build/release/optio_bench` on battery, median of the three. The M5 Pro
reports a 128 KB L1 data cache (2,184 contracts) and a 16 MB L2 shared by the 5 fastest cores
(279,620 contracts), and no L3.

| Contracts | Working set KB | 1 thread, aligned, ns | 1 thread, 8 bytes off, ns | 15 threads, ns |
|---:|---:|---:|---:|---:|
| 1 | 0.1 | 52.17 | 52.21 | 54.32 |
| 2 | 0.1 | 33.01 | 33.05 | 33.20 |
| 4 | 0.2 | 32.07 | 32.05 | 32.25 |
| 8 | 0.5 | 30.61 | 30.60 | 30.50 |
| 16 | 0.9 | 29.88 | 29.90 | 29.82 |
| 32 | 1.9 | 29.59 | 29.59 | 29.38 |
| 64 | 3.8 | 29.47 | 29.48 | 29.18 |
| 128 | 7.5 | 29.15 | 29.15 | 29.18 |
| 256 | 15.0 | 29.19 | 29.59 | 29.05 |
| 512 | 30.0 | 29.17 | 29.15 | 28.64 |
| 1,024 | 60.0 | 29.18 | 29.18 | 28.56 |
| 2,048 | 120.0 | 29.15 | 29.16 | 28.65 |
| 4,096 | 240.0 | 29.17 | 29.79 | 20.11 |
| 8,192 | 480.0 | 28.81 | 29.12 | 11.51 |
| 16,384 | 960.0 | 28.65 | 29.05 | 7.74 |
| 32,768 | 1,920 | 28.87 | 29.21 | 5.84 |
| 65,536 | 3,840 | 28.85 | 29.20 | 4.80 |
| 131,072 | 7,680 | 28.84 | 29.23 | 4.27 |
| 262,144 | 15,360 | 28.99 | 29.30 | 3.94 |
| 524,288 | 30,720 | 28.94 | 29.26 | 3.84 |
| 1,048,576 | 61,440 | 29.02 | 29.31 | 3.91 |
| 2,097,152 | 122,880 | 28.97 | 29.29 | 3.87 |
| 4,194,304 | 245,760 | 33.51 | 33.89 | 3.91 |
| 8,388,608 | 491,520 | 32.57 | 29.32 | 3.22 |
| 10,000,000 | 585,938 | 31.75 | 29.33 | 3.00 |

* **No cache cliff.** From 8 contracts to 2 million the single thread time stays between 28.7
  and 30.6 ns, with no step at 2,184 contracts where L1 runs out or at 279,620 where L2 runs
  out. At 29 ns for 60 bytes one thread streams about 2 GB per second. The loop reads eight
  arrays front to back, the pattern the hardware prefetcher handles best, and it spends far
  longer on `exp`, `log` and the normal CDF than the next line takes to arrive
* **The rows above 29 ns are the clock.** The three runs put 4 million contracts at 28.95,
  33.54 and 33.51 ns and 10 million at 31.86, 28.98 and 31.75. The values sit on a few levels,
  about 25.5, 29 and 33.5 ns, which is what frequency steps look like, and a different size
  lands on the higher level in each run
* **Fixed cost per call.** One contract takes 52 ns, about 23 ns more than the floor, which
  is the call itself and the scalar tail the vector loop leaves. From 16 contracts on that cost
  is spread thin enough to stay within 5% of the floor
* **Alignment.** Shifted 8 bytes, every 16 byte vector load in 8 straddles two 128 byte lines.
  Inside L1 the two columns match within 0.02 ns at every size but 256, where the shifted one
  took 0.4 ns longer. From 4,096 to 2 million contracts the shifted
  columns took 1.0 to 2.1% longer in every row, and the variants alternate order each round,
  so this is not an ordering effect. The library takes spans and allocates nothing, so there
  is nothing to change in it. The benchmark allocates its columns aligned, and `batch.hpp`
  says so for callers
* **Threads.** The pool keeps getting faster up to 10 million contracts, where 3.00 ns per
  contract is about 20 GB per second. Memory bandwidth is not the limit at that rate, and the
  working set leaving the combined 32 MB of L2 on the three core clusters shows no step either.
  Below 3,840 contracts, the default cutoff for 15 threads, the pool runs on the calling
  thread and matches the single thread column

### Software prefetch, tried and not kept

The batch loop was changed by hand to work in blocks of 16 contracts, one 128 byte line of
doubles, and to issue `__builtin_prefetch` for all eight arrays a fixed distance ahead at the
start of each block. Two distances were tried, 256 and 2,048 contracts ahead, which is 2 KB
and 16 KB per array. clang still vectorized the inner loop with width 2. The two builds and
the unchanged one ran alternately three times each, with the first version of the sweep that
timed each size to completion. Median of the three, one thread, aligned, ns per contract.

| Contracts | No prefetch | 256 ahead | 2,048 ahead |
|---:|---:|---:|---:|
| 1 | 40.49 | 55.31 | 55.17 |
| 256 | 23.25 | 23.06 | 23.06 |
| 2,048 | 23.22 | 23.01 | 23.24 |
| 65,536 | 22.98 | 25.58 | 25.85 |
| 1,048,576 | 23.08 | 28.78 | 29.02 |
| 10,000,000 | 33.62 | 33.28 | 33.57 |

* At 1 contract the block loop and the bounds check added 15 ns to every call
* Inside L1 the difference was 0.21 ns or less, within noise
* Beyond L1 both distances were slower. Those runs predate the rounds, so part of that gap may
  be frequency steps, but no size got more than about 1% faster, and the hardware prefetcher
  already keeps up with a loop that consumes 2 GB per second
* The batch code is unchanged

These builds lived in a scratch copy of the repository and are not part of it, so treat the
table as the reason for the choice, not as a result to reproduce.

### Before and after

The change adds the sweep to `optio_bench` and the cache chart to `tools/plot.py`, and changes
no library code. Three runs before and three after, median of the three, on battery. The
machine throttled in two of the three after runs, so the medians moved. The fastest run of
each set is shown too, and those agree within 4% on every row.

| Operation | Before, median ns | After, median ns | Before, fastest | After, fastest |
|---|---:|---:|---:|---:|
| Black Scholes price | 46.0 | 59.6 | 41.1 | 40.8 |
| Black Scholes price, batch | 25.0 | 32.6 | 22.5 | 22.4 |
| Price and 5 Greeks | 46.1 | 59.8 | 41.1 | 41.2 |
| Black 76 price | 46.4 | 60.7 | 41.6 | 41.8 |
| Black 76 price and 5 Greeks | 47.8 | 62.6 | 42.7 | 42.9 |
| Implied vol | 242.4 | 312.6 | 215.3 | 215.5 |
| Implied vol, batch | 139.9 | 178.0 | 125.9 | 121.9 |
| American option, CRR with 500 steps | 142,235 | 160,330 | 127,410 | 127,395 |
| American option, Leisen Reimer with 501 steps | 142,354 | 142,988 | 128,075 | 127,945 |

Latency per call was 42, 84 and 125 ns (p50, p99, p99.9) before against 42, 84 and 84 after
for the price, and 250, 667 and 1,042 before against 209, 625 and 958 after for implied vol.
Implied vol needs 3.83 evaluations on average and 16 at worst in both, and the batch solver
differs from the scalar one on no row. The checksum changed because it now also sums the
sweep outputs. A full run takes about a minute now against about 15 seconds before, almost
all of it the sweep. The README table for the other rows still shows the Black 76 runs.

## Option chain

`optio_bench` times what `optio chain` does with a file, except reading it. The 100,000
benchmark contracts become the lines of one chain on spot 100 with rate 3% and dividend 1.5%,
each line holding the strike, type, expiry and a bid and ask 1% either side of the Black
Scholes price at the contract's vol, written with 17 digits. Every pass parses all lines with
`parse_chain_row` into columns that were sized once, takes each mid with `chain_mid` and
solves the mids with one call to `implied_vol_batch`. The clock is read before the parse,
between the parse and the solve, and after the solve, and each row of the table is the median
of 11 passes divided by 100,000.

### Results

Three runs of `./build/release/optio_bench`, median of the three, on battery power, in the
same session as the before and after table below. The machine ran about 1.5 times slower than
for the README table, so the batch implied vol row of the same runs is shown next to it.

| Operation | ns per row | Rows per second |
|---|---:|---:|
| Parse a quote line and take the mid | 149.2 | 6.7M |
| Parse and solve | 276.5 | 3.6M |
| Implied vol, batch, on the benchmark prices | 125.8 | 7.9M |

* Solving takes about 127 ns per row, the parse and solve row less the parse row, which is
  the batch implied vol row. A row of the chain is the same kind of contract as a benchmark
  contract
* Parsing costs more than solving. Each line is split on commas and its four numbers are
  copied to a buffer and read with `strtod`. These runs did not time the parts of the parse
  separately
* All 100,000 rows parse and solve, and the worst vol error is `3.85e-07`, on a low vega row
  where the solver stops on the price tolerance

### Before and after

The change adds the chain parser, the `optio chain` command and the two chain rows, and
changes no pricing or solver code. Three runs before and three after, median of the three, on
battery power, so every row is about 1.5 times the README table.

| Operation | Before, ns | After, ns |
|---|---:|---:|
| Black Scholes price | 40.7 | 40.5 |
| Black Scholes price, batch | 22.4 | 22.5 |
| Price and 5 Greeks | 41.1 | 40.8 |
| Black 76 price | 41.9 | 41.5 |
| Black 76 price and 5 Greeks | 43.0 | 42.5 |
| Implied vol | 217.3 | 215.6 |
| Implied vol, batch | 127.0 | 125.8 |
| Option chain, parse | | 149.2 |
| Option chain, parse and solve | | 276.5 |
| American option, CRR with 500 steps | 127,464 | 127,457 |
| American option, Leisen Reimer with 501 steps | 127,967 | 127,947 |

Every row moved by 1.2 percent or less, which is run to run noise. Latency per call was the
same in all six runs, 42, 84 and 84 ns (p50, p99, p99.9) for the price and 208, 542 and 833
or 834 ns for implied vol. The checksum changed because it now also sums the chain sigmas. The
README table for the other rows still shows the earlier, plugged in runs.

## American implied vol

`optio_bench` prices the first 1,000 benchmark contracts (50 with `--quick`) as American
options with the Leisen Reimer tree at 201 steps and keeps those whose price is more than
`1e-6` above the American lower bound, the larger of the payoff now and the European lower
bound. That leaves 988. It times `american_implied_vol` on them at the same step count, 11
passes after a warm up, and reports the median ns per solve, the tree evaluations per solve on
average and at worst, the rows not solved and the worst vol error. It exits with code 1 if any
row is not solved or is off by more than `1e-6`.

### Results

Three runs of `./build/release/optio_bench`, median of the three, on battery power. The three
runs took 75,659, 84,436 and 110,133 ns per solve as the machine slowed down over the session.

| Operation | ns per solve | Solves per second |
|---|---:|---:|
| American implied vol, Leisen Reimer with 201 steps | 84,436 | 11.8K |

* Every run needs 3.71 tree evaluations on average and 10 at worst, solves all 988 rows and
  recovers every vol within `5.50e-08`
* The fastest run took 75,659 ns, about 20,400 ns per evaluation. A 201 step tree updates
  about 20,300 nodes, so this matches the cost per node of the American tree rows of that run
* The starting guess is the European implied vol of the American price. Early exercise only
  adds value, so that guess sits at or just above the root and the secant has little to do.
  The first step uses the Black Scholes vega, which is close to the tree's for most contracts
* On the 960 contract test grid at 101 steps, 781 contracts solve with 3.4 evaluations on
  average and 19 at worst. The grid reaches further from the money and to lower vols than the
  benchmark set

### Before and after

The change adds `american_implied_vol`, its tests and its benchmark row and changes no existing
pricing or solver code. Three runs before and three after, median of the three, on battery
power. The machine was much slower in the second and third after runs than in any before run,
which moves every row, including rows whose code did not change.

| Operation | Before, ns | After, ns |
|---|---:|---:|
| Black Scholes price | 41.3 | 54.0 |
| Black Scholes price, batch | 25.0 | 29.5 |
| Price and 5 Greeks | 46.0 | 55.0 |
| Black 76 price | 46.6 | 54.7 |
| Black 76 price and 5 Greeks | 47.8 | 56.9 |
| Implied vol | 240.6 | 267.0 |
| Implied vol, batch | 138.9 | 178.9 |
| Option chain, parse | 165.4 | 219.2 |
| Option chain, parse and solve | 308.2 | 399.4 |
| American option, CRR with 500 steps | 142,261 | 185,348 |
| American option, Leisen Reimer with 501 steps | 134,686 | 160,763 |
| American implied vol, Leisen Reimer with 201 steps | | 84,436 |

The first run of each set was the fastest in that set, and those two agree closely. Before it
gave 41.3, 22.4, 41.3, 217.1 and 127,914 ns for the price, the
batch, the Greeks, implied vol and the Leisen Reimer tree, and after it gave 40.7, 22.5, 40.8,
215.2 and 127,919 ns, all within 1.5 percent. Implied vol needs 3.83 evaluations on average and
16 at worst in all six runs, and the batch solver differs from the scalar one on no row. The
checksum changed because it now also sums the American implied vols. The README tables for
the other rows still show the earlier runs.

## Charts

`make plots` redraws the five README charts. The price, delta and gamma charts are
deterministic, since each point is one call to the `optio` CLI, and so is the smile chart,
which is one call to `optio chain` on the committed synthetic chain. The latency and cache charts
come from one `optio_bench` run, so its tail bars move between runs like the table does.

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
