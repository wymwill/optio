# Optio

[![CI](https://github.com/wymwill/optio/actions/workflows/ci.yml/badge.svg)](https://github.com/wymwill/optio/actions/workflows/ci.yml)
[![C++20](https://img.shields.io/badge/C%2B%2B-20-blue.svg)](https://en.cppreference.com/w/cpp/20)

Optio is a C++20 option pricing library. It computes Black Scholes Merton prices and all five
Greeks in about 42 ns, prices arrays of contracts with SIMD in about 23 ns each, solves for implied volatility with a solver that cannot diverge, and
prices American early exercise with a binomial tree. Every formula is checked against textbook
values, no arbitrage identities and finite differences, and every number in this README is
reproduced by one command.

## Design in one page

* **Closed form for European options.** d1, d2, N(d1), N(d2) and n(d1) are computed once and
  shared by the price and all five Greeks
* **A batch API built for SIMD.** One array per field, no branches in the loop, and its own
  `exp`, `log` and normal CDF written as plain arithmetic, so the compiler vectorizes the
  whole loop. It matches the scalar price to within `1e-14` times spot
* **Implied vol that always converges.** Price rises strictly with vol, so the solver keeps a
  bracket around the root and only takes a Newton step that stays inside it. Otherwise it
  bisects. It starts from the Corrado Miller approximation, so most solves need 3 or 4 price
  evaluations. Prices outside the no arbitrage bounds return a reason instead of a number
* **Binomial tree for American options.** Cox Ross Rubinstein, rolled back in one array, with
  early exercise checked at every node. It is independent of the closed form, so comparing
  the two is a real test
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
                                            |  CRR tree, O(N^2)   |     early exercise premium
                                            +---------------------+
```

The components and data flow are described in [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md).

## Verified results

| Gate | Claim | How it is checked |
|---|---|---|
| Reference prices | Match published values | Hull Examples 15.6 and 21.1, plus a 12 digit reference (S = K = 100, T = 1, r = 5%, vol = 20%) |
| Put call parity | Holds to `1e-10` | 480 call and put pairs, in and out of the money, 1 week to 3 years, negative rates, dividends |
| Batch pricing | Equals the scalar price | 972 contracts within `1e-14` times spot, and fast `exp`, `log` and N checked against the standard library |
| Greeks | Equal the true derivatives | Every closed form Greek against central finite differences on 960 contracts |
| Implied vol | Always converges | Round trip on 816 grid cases, 5.2 price evaluations on average, 18 at worst, counting every one |
| American exercise | American at least European, at least intrinsic | Binomial tree on the grid, and an American call without dividends equals the European one |
| Robustness | No NaN, crash or undefined behavior on hostile inputs | 60,000 seeded random rounds of ordinary, zero, denormal, huge, infinite and NaN inputs to every public function, 7,921 of them inside the domain |
| Safety | No memory errors or undefined behavior | Full suite under AddressSanitizer and UndefinedBehaviorSanitizer in CI |

Every test and its tolerance is listed in [docs/VERIFICATION.md](docs/VERIFICATION.md).

## Quick start

```bash
git clone https://github.com/wymwill/optio.git
cd optio
make test        # Release build and tests
make sanitize    # Debug build and tests under ASan and UBSan
make bench       # the throughput table below
make plots       # redraw the charts below into docs/images
```

Optio needs CMake 3.25 or newer and a C++20 compiler. CI tests Apple clang and GCC. doctest is
fetched at configure time and there are no other dependencies. `make plots` also needs Python 3
with matplotlib and numpy.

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

Solve for implied vol from a market price.

```bash
./build/release/optio --type call --spot 100 --strike 105 --expiry 0.25 --rate 0.04 --market 3.10
```
```
implied vol  0.237206  (23.7206%, 3 iterations)
```

## Performance

Measured with `make bench` on 100,000 random contracts (strikes 70 to 130, 2.5 weeks to 2
years, vol 10% to 80%). Each figure is the median of 11 timed passes after a warm up, built
in Release with `-O3 -mcpu=native` on an Apple M5 Pro with Apple clang 21, on battery power.
Each row shows the median of three consecutive runs, which agreed within 3%.

| Operation | ns per call | Calls per second |
|---|---:|---:|
| Black Scholes price | 40.9 | 24.4M |
| Black Scholes price, batch of 100,000 (SIMD) | 22.5 | 44.4M |
| Price and 5 Greeks | 41.6 | 24.0M |
| Implied vol (safeguarded Newton) | 213.5 | 4.7M |
| American option, CRR with 500 steps | 128,607 | 7.8K |

* Price alone and price with Greeks cost the same. They are one function, and the cost is in
  the transcendental calls (`exp`, `log`, `erfc`), not the extra multiplications
* The batch is 1.82 times faster than one call at a time. Removing the branches on call or
  put saved 13% (43.0 to 37.4 ns). Replacing the library calls to `exp`, `log` and `erfc`,
  which block vectorization, with inline versions let clang emit NEON code two contracts at a
  time, which took it to 22.5 ns
* Implied vol averages 3.8 price evaluations on this batch, about 56 ns each including the
  bracket logic. The Corrado Miller starting guess brought it down from 384.5 ns and 6.1
  evaluations with the older Brenner Subrahmanyam guess
* The tree does 125,000 node updates at 500 steps, about 1.03 ns each
* The input domain checks and the overflow safe formulas cost nothing measurable. In seven
  paired runs of the old and new code the median time ratio was between 0.90 and 0.98 for
  every row, inside the run to run noise. The comparison is in
  [docs/BENCHMARKS.md](docs/BENCHMARKS.md)

### Latency per call

The same 100,000 contracts timed one call at a time, which gives the distribution instead of
the mean. These samples include the clock read, and the clock on Apple silicon ticks every
41.7 ns, so the price rows show whole ticks. Implied vol is long enough to measure well.

| Operation | p50 ns | p99 ns | p99.9 ns |
|---|---:|---:|---:|
| Black Scholes price | 42 | 84 | 84 |
| Price and 5 Greeks | 42 | 84 | 84 |
| Implied vol | 208 | 542 | 834 |

* The tail of implied vol comes from contracts far from the money, where Newton steps leave
  the bracket and the solver bisects
* The single worst call in each run lands between about 3 and 21 microseconds. That is the
  operating system interrupting the thread, not the code, and it moves from run to run

The method and its caveats are in [docs/BENCHMARKS.md](docs/BENCHMARKS.md).

## Charts

`make plots` builds Release and runs [tools/plot.py](tools/plot.py), which calls the `optio`
command line pricer once per point and parses what it prints, then runs `optio_bench` once for
the latency chart. The PNGs are written to `docs/images/`.

![Call and put price and delta against spot](docs/images/price_delta.png)

Price approaches the payoff as the option goes deep in or out of the money, and delta moves
from 0 to 1 for the call and from minus 1 to 0 for the put, steepest near the strike.

![Gamma against spot at four expiries](docs/images/gamma.png)

Gamma peaks near the strike and the peak grows sharply as expiry shrinks, which is why short
dated options near the money are the hardest to hedge.

![Latency percentiles per call](docs/images/latency.png)

The latency chart comes from a single run, so its tail values can differ slightly from the
table above, which takes the median of three runs.

## Layout

```
include/optio/   types, normal, fast_math, black_scholes, batch, implied_vol, binomial
src/             implementations
apps/            optio command line pricer
bench/           optio_bench throughput benchmark
tools/           plot.py, draws the README charts from the CLI and the benchmark
tests/           unit and property tests, shared contract grid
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
