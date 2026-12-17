# Optio

[![CI](https://github.com/wymwill/optio/actions/workflows/ci.yml/badge.svg)](https://github.com/wymwill/optio/actions/workflows/ci.yml)
[![C++20](https://img.shields.io/badge/C%2B%2B-20-blue.svg)](https://en.cppreference.com/w/cpp/20)

Optio is a C++20 option pricing library. It computes Black Scholes Merton prices and all five
Greeks in about 28 ns, prices options on futures with Black 76 at the same speed, prices arrays
of contracts with SIMD in about 15 ns each and splits them across a fixed thread pool, solves for implied volatility with a solver that
cannot diverge, one at a time or many at once with SIMD, reads an option chain from a CSV file and solves the vol of every quote, prices American early exercise with two binomial trees and inverts the American tree price to an implied vol. Every formula is checked against textbook
values, no arbitrage identities and finite differences, and every number in this README is
reproduced by one command.

## Design in one page

* **Closed form for European options.** d1, d2, N(d1), N(d2) and n(d1) are computed once and
  shared by the price and all five Greeks
* **Black 76 for options on futures.** It is Black Scholes with the forward as spot and a
  dividend yield equal to the rate, so it reuses that code and only rho is computed apart,
  because in Black 76 the forward stays fixed when the rate moves
* **A batch API built for SIMD.** One array per field, no branches in the loop, and its own
  `exp`, `log` and normal CDF written as plain arithmetic, so the compiler vectorizes the
  whole loop. It matches the scalar price to within `1e-14` times spot
* **A thread pool for big batches.** `BatchPool` starts its threads once and lets them sleep
  between calls, so a call creates no thread, takes no lock and allocates nothing. Each thread
  prices one contiguous chunk whose edges fall on cache line boundaries of the output, so no
  two threads write the same line and the result is bit for bit the single thread result
* **Implied vol that always converges.** Price rises strictly with vol, so the solver keeps a
  bracket around the root and only takes a Newton step that stays inside it. Otherwise it
  bisects. It starts from the Corrado Miller approximation, so most solves need 3 or 4 price
  evaluations. Prices outside the no arbitrage bounds return a reason instead of a number
* **Batch implied vol in lockstep.** `implied_vol_batch` runs the same safeguarded Newton step
  on 256 contracts at a time with no branches, so clang vectorizes it, and per lane masks pick
  Newton or bisection and mark the lanes that have converged. After each step the unfinished
  lanes move to the front, so one slow contract does not make its neighbours wait. It gives the
  same status as the scalar solver on every row tested
* **Implied vol from an option chain.** `optio chain FILE.csv` reads the strike, type, expiry,
  bid and ask of every quote, finding the columns by name in the header, and solves the vol of
  every mid in one call to `implied_vol_batch`. The parser splits each line into views and
  allocates nothing, and a crossed or negative quote is reported instead of solved
* **Binomial trees for American options.** Cox Ross Rubinstein and Leisen Reimer share one
  rollback in one array, with early exercise checked at every node. Leisen Reimer uses the
  Peizer Pratt inversion to center the tree on the strike, so its European error falls like 1
  over steps squared instead of 1 over steps. Neither tree calls the closed form price, so
  comparing them is a real test
* **Implied vol for American options.** `american_implied_vol` inverts the American price of
  the Leisen Reimer tree. The tree has no closed form vega, so it takes secant steps inside the
  same shrinking bracket as the European solver and bisects when a step would leave it. It
  starts from the European implied vol of the same price, so the 988 benchmark contracts need
  3.71 tree evaluations on average
* **No exceptions and no global state.** Failures are return values and every function is pure
* **A stated input domain.** Spot and strike from `1e-50` to `1e50`, rates and dividends up to
  500% a year either way, expiries up to 100 years. Inside it no function returns NaN, and a
  seeded randomized test throws zero, denormal, huge, infinite and NaN inputs at every public
  function to prove it

```
               market price                           vol
                    |                                  |
                    v                                  v
          +--------------------+   sigma    +---------------------+
          |   implied_vol()    |----------->| bs_price_and_greeks |---> price, delta, gamma,
          | safeguarded Newton |<-----------|  closed form (BSM)  |     vega, theta, rho
          +--------------------+ price, vega +---------------------+
                                                       ^
                                                       | cross check (European)
                                            +---------------------+
                                            |  binomial_price()   |---> American price,
                                            |  CRR or LR, O(N^2)  |     early exercise premium
                                            +---------------------+
```

The components and data flow are described in [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md).

## Verified results

| Gate | Claim | How it is checked |
|---|---|---|
| Reference prices | Match published values | Hull Examples 15.6 and 21.1, plus a 12 digit reference (S = K = 100, T = 1, r = 5%, vol = 20%) |
| Put call parity | Holds to `1e-10` | 480 call and put pairs, in and out of the money, 1 week to 3 years, negative rates, dividends |
| Batch pricing | Equals the scalar price | 972 contracts within `1e-14` times spot, and fast `exp`, `log` and N checked against the standard library |
| Multithreaded batch | Equals the single thread batch exactly | 1 to 16 threads on 11 batch sizes, outputs shifted off the cache line, chunk edges on cache lines, bit for bit, plus a local ThreadSanitizer run |
| Greeks | Equal the true derivatives | Every closed form Greek against central finite differences on 960 contracts |
| Black 76 | Matches references, parity and derivatives | Haug and Hull examples, the textbook formula and put call parity on 480 contracts, all five Greeks against finite differences |
| Implied vol | Always converges | Round trip on 816 grid cases, 5.2 price evaluations on average, 18 at worst, counting every one |
| Batch implied vol | Matches the scalar solver | 6,724 grid rows at, inside and beyond the bounds, the same status on every row and the same evaluation count, 2,330 solved with sigma within the stopping tolerance, plus 60,000 random rows |
| American implied vol | Recovers the vol it was priced at | Round trip on 781 grid contracts at 101 steps, the tree price at the solved vol within `1e-10` of the target, 3.4 tree evaluations on average and 19 at worst, prices the tree cannot reach reported by status, plus 20,000 seeded hostile rounds |
| Option chain | Recovers the smile it was priced from | A synthetic 194 quote chain within `3.5e-8` in vol, a second smile in the test within `max(1e-8, 1e-9 / vega)`, bad quotes reported by status, and 20,000 random lines parsed without a crash under the sanitizers |
| American exercise | American at least European, at least intrinsic | Both binomial trees on the grid, and an American call without dividends equals the European one |
| Leisen Reimer tree | Converges like 1 over steps squared | Error falls by more than 3.5 each time the steps double, and it is within `1e-4` of Black Scholes on all 960 grid contracts at 501 steps |
| QuantLib | Agrees with an independent library | All 960 grid contracts against QuantLib 1.44, European within `6.4e-14` and the American Leisen Reimer tree within `1.7e-9` of QuantLib's tree at the same steps |
| Robustness | No NaN, crash or undefined behavior on hostile inputs | 60,000 seeded random rounds of ordinary, zero, denormal, huge, infinite and NaN inputs to every public function, 7,921 of them inside the domain |
| Safety | No memory errors or undefined behavior | Full suite under AddressSanitizer and UndefinedBehaviorSanitizer in CI |

Every test and its tolerance is listed in [docs/VERIFICATION.md](docs/VERIFICATION.md).

## Cross check against QuantLib

[tools/quantlib_check.py](tools/quantlib_check.py) prices the 960 contract test grid with the
QuantLib Python package and writes
[tests/data/quantlib_reference.csv](tests/data/quantlib_reference.csv), which is committed.
`tests/quantlib_test.cpp` compares Optio with every row on every test run. `make quantlib`
prints the largest differences.

| Comparison | Largest difference | Tolerance in the test |
|---|---:|---:|
| European, `bs_price` against QuantLib's closed form | `6.4e-14` | `1e-12` times spot |
| American, Leisen Reimer 401 steps against QuantLib's Leisen Reimer 401 steps | `1.7e-9` | `1e-10` times spot |
| American, Leisen Reimer 401 steps against QuantLib's Leisen Reimer 4001 steps | `0.018` | `2e-4` times spot |

* Spot is 100 throughout, and prices on the grid reach about 132
* The first two rows are the same formula and the same tree written by two independent
  programs, so what remains is rounding
* The last row is the tree error of 401 steps against a ten times finer tree. Its worst case is
  a three year put with strike 150 at 150% vol, a price of about 115, and the median over the
  grid is `2.9e-6`
* QuantLib measures time in whole days, so the script prices an equivalent one year contract
  with the rate, dividend and variance scaled by the expiry. The price depends only on those
  products, so it is the same. The details are in
  [docs/VERIFICATION.md](docs/VERIFICATION.md)

## Quick start

```bash
git clone https://github.com/wymwill/optio.git
cd optio
make test        # Release build and tests
make sanitize    # Debug build and tests under ASan and UBSan
make bench       # the throughput table below
make plots       # redraw the charts below into docs/images
make quantlib    # the differences against QuantLib
make chain       # implied vols of the synthetic option chain
```

Optio needs CMake 3.25 or newer and a C++20 compiler. CI tests Apple clang and GCC. doctest is
fetched at configure time and there are no other dependencies. `make plots` also needs Python 3
with matplotlib and numpy. Rebuilding the QuantLib reference file needs the QuantLib Python
package, and the tests do not.

## Command line pricer

Price a put with its Greeks, plus the American price from a 1000 step tree.

```bash
./build/release/optio --type put --spot 100 --strike 95 --expiry 0.5 --rate 0.04 --div 0.01 \
                      --vol 0.3 --american 1000
```
```
european     5.336526
delta        -0.336079
gamma        0.017143
vega         25.714507  (0.257145 per vol point)
theta        -6.492655  (-0.017788 per day)
rho          -19.472191  (-0.194722 per 1%)
american     5.420308  (CRR with 1000 steps, early exercise premium 0.083488)
```

`--tree lr` uses the Leisen Reimer tree instead. It needs an odd step count and raises an
even one by one. At 101 steps it is already within 0.0015 of the 1000 step CRR price above,
while CRR at 101 steps is 0.014 away.

```bash
./build/release/optio --type put --spot 100 --strike 95 --expiry 0.5 --rate 0.04 --div 0.01 \
                      --vol 0.3 --american 101 --tree lr
```
```
american     5.421322  (Leisen-Reimer with 101 steps, early exercise premium 0.084829)
```

The first six lines are the same as above and are left out.

Price a call on a futures price with Black 76. `--forward` replaces `--spot`, there is no
dividend yield, and rho holds the forward fixed. `--market` and `--american` work here too.

```bash
./build/release/optio --model black76 --type call --forward 80 --strike 85 --expiry 0.5 \
                      --rate 0.03 --vol 0.35
```
```
european     5.778640
delta        0.445034
gamma        0.019704
vega         22.068864  (0.220689 per vol point)
theta        -7.550743  (-0.020687 per day)
rho          -2.889320  (-0.028893 per 1%)
```

Solve for implied vol from a market price.

```bash
./build/release/optio --type call --spot 100 --strike 105 --expiry 0.25 --rate 0.04 --market 3.10
```
```
implied vol  0.237206  (23.7206%, 3 iterations)
```

Solve the implied vol of every quote in an option chain. The file is CSV with a header that
names the columns strike, type, expiry, bid and ask in any order, and other columns are
ignored. Spot, rate and dividend come from the flags and apply to every row. The output is CSV
too, one row per quote, with the mid, its implied vol and a status. A crossed quote or a mid
outside the no arbitrage bounds keeps its row with an empty vol and the reason.

```bash
./build/release/optio chain tests/data/synthetic_chain.csv --spot 100 --rate 0.04 --div 0.01
```
```
strike,type,expiry,bid,ask,mid,iv,status
70,call,0.1,29.88707619,30.51105753,30.19906686,0.44462931,ok
72.5,call,0.1,27.42306631,27.99726967,27.71016799,0.40759876,ok
72.5,put,0.1,0.01049026,0.0309042,0.02069723,0.40759875,ok
75,call,0.1,24.96092168,25.48538474,25.22315321,0.37478229,ok
```

The first four of 194 rows are shown, and `194 quotes, 194 solved` goes to standard error.
**This chain is synthetic, not market data.** [tools/make_chain.py](tools/make_chain.py)
prices every quote from a smile it defines and keeps that vol in a `true_vol` column, so the
output can be checked. The 72.5 call and put above were both priced at a vol of 0.4075987522.
Over all 194 rows the largest difference between the solved and the true vol is `3.5e-8`
(`tests/chain_test.cpp`), and the smile chart below compares every row.

## Performance

Measured with `make bench` on 100,000 random contracts (strikes 70 to 130, 2.5 weeks to 2
years, vol 10% to 80%). Each figure is the median of 11 timed passes after a warm up, built
in Release with `-O3 -mcpu=native` on an Apple M5 Pro with Apple clang 21, on battery power.
Each row shows the median of three consecutive runs.

| Operation | ns per call | Calls per second |
|---|---:|---:|
| Black Scholes price | 27.2 | 36.8M |
| Black Scholes price, batch of 100,000 (SIMD) | 14.6 | 68.3M |
| Price and 5 Greeks | 27.5 | 36.4M |
| Black 76 price | 27.6 | 36.2M |
| Black 76 price and 5 Greeks | 28.4 | 35.2M |
| Implied vol (safeguarded Newton) | 139.9 | 7.1M |
| Implied vol, batch of 100,000 (SIMD) | 86.6 | 11.5M |
| American option, CRR with 500 steps | 83,931 | 11.9K |
| American option, Leisen Reimer with 501 steps | 84,032 | 11.9K |

* These times are about a third lower than the table for v1.1.0, with no change to that code.
  The v1.1.0 commit rebuilt and run alternately with this one in the same session gave the
  same times row for row, so the difference is the state of the machine, not the code
* Price alone and price with Greeks cost the same. They are one function, and the cost is in
  the transcendental calls (`exp`, `log`, `erfc`), not the extra multiplications
* Black 76 costs 0.4 ns more than Black Scholes for the price and 0.9 ns more with Greeks. It
  runs the same code on the equivalent contract, which computes the discount factor twice, and
  then recomputes rho
* The batch is 1.86 times faster than one call at a time. Removing the branches on call or
  put saved 13% (43.0 to 37.4 ns in an earlier session). Replacing the library calls to `exp`,
  `log` and `erfc`, which block vectorization, with inline versions let clang emit NEON code
  two contracts at a time
* Implied vol averages 3.8 price evaluations on this batch, about 37 ns each including the
  bracket logic. In an earlier session the Corrado Miller starting guess brought it down from
  384.5 ns and 6.1 evaluations with the older Brenner Subrahmanyam guess
* The batch implied vol row comes from later runs, in which the scalar solver took 140.6 ns,
  so the batch is 1.62 times faster. Both need 3.83 price evaluations on average and give the
  same status and evaluation count on all 100,000 contracts. clang runs the step on two
  contracts at a time. The setup that runs once per contract keeps the exact standard library
  `exp` and `log`, so every status decided before the iteration is the scalar solver's. The
  details are in [docs/BENCHMARKS.md](docs/BENCHMARKS.md)
* The tree does 125,000 node updates at 500 steps, about 0.67 ns each
* The Leisen Reimer row comes from later runs, in which CRR with 500 steps took 83,609 ns. The
  two trees share the rollback, so a step costs the same in both. The gain is in accuracy, in
  the next section
* The input domain checks and the overflow safe formulas cost nothing measurable. In seven
  paired runs of the old and new code the median time ratio was between 0.90 and 0.98 for
  every row, inside the run to run noise. The comparison is in
  [docs/BENCHMARKS.md](docs/BENCHMARKS.md)

### Binomial trees, error against steps

Both trees price the first 200 benchmark contracts as European options, where the Black
Scholes price is the exact answer, at the same odd step counts. The error is the largest
absolute error over the 200 contracts, with spot at 100. Errors are deterministic and times
are the median of three runs of `make bench`, plugged in.

| Steps | CRR max error | CRR ns | Leisen Reimer max error | Leisen Reimer ns |
|---:|---:|---:|---:|---:|
| 11 | 0.78 | 95 | 0.0116 | 114 |
| 25 | 0.34 | 206 | 0.0024 | 219 |
| 51 | 0.15 | 433 | 0.00060 | 450 |
| 101 | 0.088 | 949 | 0.00016 | 1,001 |
| 201 | 0.037 | 2,578 | 0.000040 | 2,579 |
| 401 | 0.021 | 8,457 | 0.000010 | 8,454 |
| 801 | 0.011 | 31,294 | 0.0000025 | 31,258 |
| 1601 | 0.0047 | 120,212 | 0.00000063 | 120,086 |
| 3201 | 0.0025 | 472,586 | 0.00000016 | 472,239 |

* Leisen Reimer error falls by about 4 each time the steps double, which is 1 over steps
  squared. CRR error falls by about 2, which is 1 over steps, and on any one contract it
  oscillates because the strike lands at a different place between nodes as steps change
* A step costs the same in both trees. A European price takes about 0.09 ns per node update
  at 3201 steps, and clang reports that loop vectorized, two doubles at a time. The American
  loop checks early exercise at every node, clang reports it not vectorized, and it takes
  0.67 ns per node above
* At equal accuracy Leisen Reimer is far faster. For a worst error below 0.01 CRR needs 1601
  steps and 120 microseconds, Leisen Reimer 25 steps and 219 ns, about 550 times less. For
  0.001 Leisen Reimer needs 51 steps (450 ns) and for 0.0001 it needs 201 steps (2.6
  microseconds). CRR does not reach 0.001 within 3201 steps, the largest count measured
* For American options the gain is smaller. Early exercise adds a kink in the value along a
  boundary the tree cannot center on, so both trees converge like 1 over steps. On the at the
  money put in the tests (S = K = 100, T = 1, r = 5%, vol = 20%) the `optio` CLI gives
  6.090358 with Leisen Reimer at 20,001 steps and 6.090333 with CRR at 20,000. Leisen Reimer
  at 1001 steps gives 6.090082 and CRR at 2000 steps 6.089990, so half the steps land a little
  closer

The method is in [docs/BENCHMARKS.md](docs/BENCHMARKS.md).

### Option chain

`make bench` also times the work of `optio chain` without the file read, on the 100,000
benchmark contracts written as quote lines. These are the median of three runs on battery
power in a later session, when the machine ran about 1.5 times slower than for the table above
and the batch implied vol row took 125.8 ns.

| Operation | ns per row | Rows per second |
|---|---:|---:|
| Parse a quote line and take the mid | 149.2 | 6.7M |
| Parse and solve with `implied_vol_batch` | 276.5 | 3.6M |

* Reading the text costs more than solving it. Each row's four numbers go through `strtod`
* Adding the chain changed no other row by more than 1.2%. The before and after table is in
  [docs/BENCHMARKS.md](docs/BENCHMARKS.md)

### American implied vol

`make bench` prices the first 1,000 benchmark contracts as American options with a 201 step
Leisen Reimer tree, keeps the 988 whose price is more than `1e-6` above the American lower
bound, and times `american_implied_vol` recovering their vols at the same step count. These are
the median of three runs on battery in one session, with the machine slowing from run to run.

| Operation | ns per solve | Solves per second |
|---|---:|---:|
| American implied vol, Leisen Reimer with 201 steps | 84,436 | 11.8K |
| American option price, Leisen Reimer with 501 steps, same runs | 160,763 | 6.2K |

* A solve needs 3.71 tree evaluations on average and 10 at worst, and all 988 vols come back
  within `5.5e-8`
* The time is almost all tree. In the fastest run the solve took 75,659 ns, which is 3.71
  evaluations of about 20,400 ns each, while the European implied vol that gives the starting
  guess takes about 215 ns
* The cost grows with the square of the steps, like the tree. The before and after table is in
  [docs/BENCHMARKS.md](docs/BENCHMARKS.md)

### Latency per call

The same 100,000 contracts timed one call at a time, which gives the distribution instead of
the mean. These samples include the clock read, and the clock on Apple silicon ticks every
41.7 ns, so the price rows show whole ticks. Implied vol is long enough to measure well.

| Operation | p50 ns | p99 ns | p99.9 ns |
|---|---:|---:|---:|
| Black Scholes price | 41 | 42 | 84 |
| Price and 5 Greeks | 41 | 42 | 84 |
| Implied vol | 125 | 375 | 542 |

* The tail of implied vol comes from contracts far from the money, where Newton steps leave
  the bracket and the solver bisects
* The single worst call in each run lands between about 0.2 and 17 microseconds. That is the
  operating system interrupting the thread, not the code, and it moves from run to run

The method and its caveats are in [docs/BENCHMARKS.md](docs/BENCHMARKS.md).

### Multithreaded batch

`BatchPool` on the same 100,000 contracts, from `make bench`. These runs were taken on battery
at 2% charge with the CPU visibly throttled, so the absolute times are slower than the table
above. Each figure is the median of three runs, and within a run all thread counts share the
same machine state, so the speedups are the part to compare.

| Threads | ns per contract | Contracts per second | Speedup |
|---|---:|---:|---:|
| 1 | 23.07 | 43.3M | 1.00 |
| 2 | 11.25 | 88.9M | 2.00 |
| 4 | 5.74 | 174.2M | 3.91 |
| 15 (all cores) | 4.26 | 234.7M | 5.43 |

* Up to 4 threads the speedup is close to linear. The M5 Pro has 5 performance cores and 10
  efficiency cores, and every thread gets an equal chunk, so with 15 threads the call waits for
  the slower efficiency cores
* Threads do not pay off below about 1,000 contracts. After 1 ms idle the workers are asleep,
  and 256 contracts take 50 ns each on one thread against 144 ns on 2 threads and 299 ns on 15.
  At 1,024 contracts 2 and 4 threads already win (22.6 and 21.4 ns against 29.6), and 15
  threads win from 2,048 (24.4 against 29.2). By default a batch below 256 contracts per
  thread stays on the calling thread
* The full sweep over batch sizes, for workers that are still awake and for workers that were
  asleep, is in [docs/BENCHMARKS.md](docs/BENCHMARKS.md)

### Batch size and the caches

`make bench` also prices batches of 1 to 10 million contracts, doubling each time, to see what
happens as the arrays outgrow each cache. A contract takes 60 bytes (six input doubles, the
option type and the output), so the 128 KB L1 data cache of a performance core holds 2,184
contracts and its 16 MB L2 holds 279,620. macOS reports no L3. The rows below are the median
of three runs on battery, which ran slower than the table above.

| Contracts | Working set | 1 thread, aligned, ns | 1 thread, 8 bytes off, ns | 15 threads, ns |
|---:|---:|---:|---:|---:|
| 1 | 60 B | 52.17 | 52.21 | 54.32 |
| 2 | 120 B | 33.01 | 33.05 | 33.20 |
| 64 | 3.8 KB | 29.47 | 29.48 | 29.18 |
| 2,048 | 120 KB | 29.15 | 29.16 | 28.65 |
| 32,768 | 1.9 MB | 28.87 | 29.21 | 5.84 |
| 262,144 | 15 MB | 28.99 | 29.30 | 3.94 |
| 2,097,152 | 120 MB | 28.97 | 29.29 | 3.87 |
| 10,000,000 | 572 MB | 31.75 | 29.33 | 3.00 |

![Batch ns per contract against batch size](docs/images/cache.png)

* There is no step where L1 or L2 runs out. One thread reads about 2 GB per second, while each
  contract spends about 29 ns on `exp`, `log` and the normal CDF, so the hardware prefetcher
  has every line in place long before the loop needs it. The batch is bound by arithmetic, not
  by memory
* The few points that rise above 29 ns sit on fixed levels, about 25.5, 29 and 33.5 ns, that
  come from the clock frequency on battery, and which sizes land on them changes from run to
  run. In one test the sizes ran largest first and 10 million contracts was the fastest row
* Small batches pay a fixed cost per call. One contract takes 52 ns and two take 33 ns each,
  and from 16 contracts on the time is within 5% of the floor
* Columns that start 8 bytes past a 128 byte boundary were 1 to 2% slower than aligned ones
  at every size from 4,096 to 2 million contracts. Inside L1 they matched at every size but
  256. The benchmark
  allocates its columns aligned, and callers who allocate their own can do the same
* 15 threads reach 3.0 ns per contract at 10 million, about 20 GB per second, and are still
  getting faster, so memory bandwidth does not limit the pool either. Below the default cutoff
  of 3,840 contracts the pool runs on the calling thread, which is why its column matches one
  thread there
* Software prefetch added 15 ns to a call of one contract and made no size more than about 1%
  faster, so it was not kept. The measurements are in [docs/BENCHMARKS.md](docs/BENCHMARKS.md)

## Charts

`make plots` builds Release and runs [tools/plot.py](tools/plot.py), which calls the `optio`
command line pricer once per point and parses what it prints, runs `optio chain` once for the
smile chart, then runs `optio_bench` once for the latency chart and the cache chart above.
The PNGs are written to `docs/images/`.

![Call and put price and delta against spot](docs/images/price_delta.png)

Price approaches the payoff as the option goes deep in or out of the money, and delta moves
from 0 to 1 for the call and from minus 1 to 0 for the put, steepest near the strike.

![Gamma against spot at four expiries](docs/images/gamma.png)

Gamma peaks near the strike and the peak grows sharply as expiry shrinks, which is why short
dated options near the money are the hardest to hedge.

![Latency percentiles per call](docs/images/latency.png)

The latency chart comes from a single run, so its tail values can differ slightly from the
table above, which takes the median of three runs.

![Implied vol of every quote in the synthetic chain against its smile](docs/images/smile.png)

`optio chain` solves every quote of the synthetic chain and the points land on the smile the
chain was priced from. Where a strike has both a call and a put quote, the two land on the
same point, as put call parity says they must. Again, the chain is synthetic, made by
[tools/make_chain.py](tools/make_chain.py), and not market data.

## Layout

```
include/optio/   types, normal, fast_math, black_scholes, black76, batch, batch_pool,
                 implied_vol, binomial, chain
src/             implementations
apps/            optio command line pricer
bench/           optio_bench throughput benchmark
tools/           plot.py, draws the README charts from the CLI and the benchmark
                 quantlib_check.py, writes the QuantLib reference prices
                 make_chain.py, writes the synthetic option chain
tests/           unit and property tests, shared contract grid, data/ for the QuantLib prices
                 and the synthetic chain
docs/            architecture, verification, benchmarks, images/ for the charts
```

## Documentation

| Doc | Contents |
|---|---|
| [Architecture](docs/ARCHITECTURE.md) | Components, data flow, error handling and build |
| [Verification](docs/VERIFICATION.md) | Every test, its tolerance and why |
| [Benchmarks](docs/BENCHMARKS.md) | How the numbers are measured and their caveats |

## Disclaimer

Educational code. Black Scholes assumes constant volatility and frictionless trading, while
real markets have a volatility smile, jumps and transaction costs. Not investment advice.
