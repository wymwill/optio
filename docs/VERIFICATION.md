# Verification

How each claim in the README is checked. Everything runs in `ctest`, under sanitizers in
Debug, on every push.

## Test grid

`tests/grid.hpp` builds 960 contracts. It covers calls and puts, strikes from 60 to 150 around
a spot of 100, expiries from one week to three years, rates of minus 1, 0 and 5 percent,
dividend yields of 0 and 3 percent, and volatilities from 5 to 150 percent. The property tests
below run on all of it.

## Black Scholes Merton

`tests/black_scholes_test.cpp`

| Check | Tolerance |
|---|---|
| Reference values (S = K = 100, T = 1, r = 5%, vol = 20%) for price, delta, gamma and vega | `1e-12` relative |
| Hull, Example 15.6 (call 4.76, put 0.81) | to the cent |
| Put call parity on 480 pairs | `1e-10` times spot |
| Price inside the no arbitrage bounds | `1e-12` |
| Delta, gamma, vega, theta and rho against central finite differences | `1e-5` to `1e-3` |
| Gamma and vega equal for a call and a put | `1e-12` |
| T = 0 returns the payoff and sigma = 0 returns the discounted forward payoff | exact |
| Price strictly increasing in vol and approaching the upper bound | strict |
| Symmetry and known values of N(x), and N(x) at x = minus 10 to 12 digits | `1e-12` to `1e-15` |

The finite difference bump for spot scales with sigma times the square root of T, the size of
a typical move. A fixed bump is too coarse for short dated, low vol options, whose gamma is
concentrated in a narrow range of spot.

## Black 76

`tests/black76_test.cpp`. The grid below is the shared grid with its spot of 100 taken as the
forward and one copy of each contract, since Black 76 has no dividend yield, which leaves 480
contracts.

| Check | Tolerance |
|---|---|
| Reference values (F = K = 100, T = 1, r = 5%, vol = 20%) for price and all five Greeks | `1e-12` relative |
| Haug, Black 76 example (F = K = 19, T = 0.75, r = 10%, vol = 28%, call and put 1.7011) | four decimals |
| Hull, put on a futures price (F = K = 20, T = 4 months, r = 9%, vol = 25%, put 1.12) | to the cent |
| Price against the textbook formula written out in the test | `1e-12` relative |
| Put call parity `C - P = e^{-rT} (F - K)` on 240 pairs | `1e-10` times the forward |
| Bounds equal `e^{-rT}` times the payoff and the forward or strike, and the price lies inside them | `1e-12` |
| Delta, gamma, vega, theta and rho against central finite differences, with F held fixed | `1e-5` to `1e-3` |
| Rho equals minus T times the price | `1e-15` relative |
| Price, delta, gamma, vega and theta equal Black Scholes on the equivalent contract | exact |
| Implied vol of the equivalent contract recovers the Black 76 vol | `1e-10` |
| T = 0 returns the payoff and sigma = 0 the discounted forward payoff with deterministic Greeks | exact |
| `is_valid` accepts and rejects as the Black Scholes domain does | exact |

The reference values for the first row and the two published examples were also computed
independently in Python from the same formula.

## Batch pricing

`tests/batch_test.cpp`

| Check | Result |
|---|---|
| `bs_price_batch` against `bs_price` on the 960 grid contracts plus 12 expired and zero vol cases | equal within `1e-14` times spot, worst measured `2.8e-16` |
| Empty batch | writes nothing |

`tests/fast_math_test.cpp`

| Check | Result |
|---|---|
| `fast::exp` against `std::exp` from `-708` to `709` | relative error `2.2e-16` |
| `fast::log` against `std::log` from `1e-300` to `1e300` | relative error `3.3e-16` |
| `fast::norm_cdf` against the `erfc` version from `-40` to `40` | absolute error `2.2e-16` |
| Relative error of `fast::norm_cdf` for x between `-4` and `0` | `2.6e-13` |
| Relative error of `fast::norm_cdf` in the far left tail | up to `8.9e-9`, where N(x) is below `1e-4` so the absolute error stays below `2.2e-16` |

The far tail is why the scalar pricer keeps `erfc`. For a batch of prices the absolute error is
what matters, and it is at the last bit.

`tests/batch_pool_test.cpp`

| Check | Result |
|---|---|
| `BatchPool::price` against `bs_price_batch` for 1, 2, 3, 4, 8 and 16 threads on 11 batch sizes from 0 to 20,000 | equal bit for bit, compared with `memcmp` |
| The same output shifted by 0 to 15 doubles, so it starts at every offset within a cache line | equal bit for bit |
| Chunk edges for 2, 3, 4, 7 and 15 threads and 16 output offsets | increasing, inside the batch and on a 128 byte boundary |
| Batches just below, at and above the default cutoff, and below an explicit one | equal bit for bit |
| 200 calls in a row on one pool | equal bit for bit every time |

The suite also passes under ThreadSanitizer, which is not one of the CI presets. It was run
locally with this command, then `optio_tests -ts="batch pool"` in that build folder.

```bash
cmake -S . -B build/tsan -DCMAKE_BUILD_TYPE=Debug -DOPTIO_SANITIZE=OFF -DCMAKE_CXX_FLAGS="-fsanitize=thread -O1" -DCMAKE_EXE_LINKER_FLAGS="-fsanitize=thread" && cmake --build build/tsan --target optio_tests
```

## Implied volatility

`tests/implied_vol_test.cpp`

| Check | Result |
|---|---|
| Round trip on the grid (price at sigma, solve, compare) | 816 cases solved, sigma error below `max(1e-8, 1e-9 / vega)` |
| Price evaluations on the grid, counting every one | 5.2 on average, 18 at worst when it falls back to bisection |
| Convergence at the money | 5 evaluations or fewer |
| Prices at or beyond the no arbitrage bounds | reported as `BelowIntrinsic` or `AboveUpperBound` |
| NaN price, expired or invalid contract, or unusable options such as a NaN `sigma_max` | reported as `InvalidInput` |
| 400% vol | recovered to `1e-8` |
| A vol above `sigma_max` (1500% with the default 1000% cap) | reported as `AboveUpperBound`, never clamped to the cap |

Grid points whose price equals a bound to within `1e-9` times spot are skipped, because in
double precision such a price carries no information about vol.

`tests/implied_vol_batch_test.cpp`

The rows are every grid contract priced at its vol, at its lower and upper bound, `1e-6` times
spot inside each bound, below the lower bound and at NaN, plus four contracts outside the
domain. That is 6,724 rows, and every status the solver can return appears.

| Check | Result |
|---|---|
| `implied_vol_batch` against `implied_vol` on all 6,724 rows | the same status on every row and the same evaluation count on every row, measured |
| Sigma of the 2,330 solved rows | within `max(1e-11, 2.5e-10 / vega)` of the scalar sigma, worst `1.4e-7` on a low vega row |
| Price at the batch sigma | within `1e-10` of the target, plus `1e-13` times spot |
| The same rows shifted by 1, 255 and 999, so blocks of 256 end at other rows | identical results row by row |
| `sigma_max` of 1, `max_iterations` of 2, loose tolerances | the same status as the scalar solver, evaluation count within one |
| NaN `sigma_max`, no iterations allowed, a negative tolerance | every row `InvalidInput` with sigma 0 and no evaluations |
| A vol above `sigma_max` | `AboveUpperBound`, and 400% vol recovered to `1e-8` |
| Empty batch | writes nothing |

The test allows the evaluation count to differ by one, because the batch prices with the fast
`exp` and N. A contract whose final price error lands within about `1e-14` of the tolerance
could stop one step apart. On these rows none does.

## American implied volatility

`tests/american_iv_test.cpp`

| Check | Result |
|---|---|
| Round trip on the grid (American Leisen Reimer price at 101 steps, solve, compare) | 781 contracts solved, the tree price at the solved vol within `1e-10` of the target and the vol within `max(1e-8, 2e-10 / vega)`, with vega the tree's own by central difference |
| Tree evaluations on the grid, counting every one | 3.4 on average, 19 at worst |
| At the money put, 501 steps | 5 evaluations or fewer, vol within `1e-9` relative |
| Put with early exercise value | the American vol recovered, and the European vol of the same price above it by more than 0.01 |
| Call without dividends at 1001 steps | the American vol recovered, and the European vol within `1e-4` of it |
| A put price above `K e^{-rT}`, which no European put reaches | `implied_vol` says `AboveUpperBound` and `american_implied_vol` recovers 150% vol |
| Prices at or beyond the American bounds | `BelowIntrinsic` or `AboveUpperBound` |
| A put price inside the bounds but below every price the tree can give (q above r, 20 years) | `BelowIntrinsic`, sigma 0 |
| A vol above `sigma_max`, with the default cap and a cap of 1 | `AboveUpperBound`, never clamped |
| An even step count | the same result as the next odd count |
| Steps out of range, NaN price, expired contract, no iterations allowed | `InvalidInput` with sigma 0 and no evaluations |

Of the 960 grid contracts, 167 have an American price within `1e-9` times spot of a bound, most
of them deep in the money puts that the tree exercises at once, and are skipped as in the
European round trip. 12 more are short, low vol contracts away from the money for which a 101
step Leisen Reimer tree cannot be built, so there is no price to invert.

## Option chain

`tests/chain_test.cpp`, plus `optio_chain_cli` in ctest

`tests/data/synthetic_chain.csv` is synthetic, not market data. `tools/make_chain.py` writes
it from a smile chosen in that script, quadratic in log moneyness with skew and curvature that
shrink like 1 over the square root of expiry. It has 194 quotes on spot 100, rate 4% and
dividend 1%, at four expiries from 0.1 to 1 year and strikes from 70 to 130. Each bid and ask
is the Black Scholes price at the smile's vol minus and plus a half spread of one cent plus 1%
of the price, written with 8 decimals, so each mid is that price to within `1e-8`. Quotes whose
bid would fall below one cent are left out. The file keeps the true vol in an extra column,
which `optio chain` ignores.

| Check | Result |
|---|---|
| The committed chain solved with `implied_vol_batch` | all 194 rows `Ok`, largest vol error `3.5e-8`, largest mid error against the model price `4.9e-9` |
| A second smile priced in the test, written with 17 digits, columns in another order, an extra column, `C` and `p` as types and CRLF line ends | all 153 rows `Ok`, the vol within `max(1e-8, 1e-9 / vega)` and 148 of them within `1e-8`, and the price at the recovered vol within `7.7e-11` of the mid |
| The header | the five names once each, in any order and any case, with other columns ignored, and a missing, repeated or misspelt name, another separator, an empty line, a line over 4,096 characters or over 64 fields rejected |
| Rows | spaces, tabs and `\r` trimmed, and a missing or extra field, an unknown or empty type, an empty number, text after a number or a space inside it, a number over 63 characters and a layout with no header rejected, leaving the quote unchanged |
| The mid | `(bid + ask) / 2` when `0 <= bid <= ask` and ask is finite, otherwise NaN |
| Bad quotes in a solved chain | crossed and negative quotes and an invalid strike or expiry give `InvalidInput`, a zero quote `BelowIntrinsic`, a quote above spot for a call `AboveUpperBound`, and every one sigma 0 |
| 20,000 seeded random lines, half random characters including NUL, half a valid row with a few characters replaced | no crash under the sanitizers, and every row that parses has a valid type and a mid between bid and ask or NaN |
| `optio chain` on the committed file | prints `194 quotes, 194 solved` |

The five rows of the second smile that miss `1e-8` are puts at 0.05 years with strikes from
124 to 140, deep in the money, with vega from `4e-4` down to `6e-7`. The solver stops when the
price is within `1e-10` of the mid, and at a vega of `6e-7` that leaves about `2.7e-5` in vol,
so these quotes say almost nothing about vol. It is the same bound as the scalar round trip
test.

## Binomial tree

`tests/binomial_test.cpp`

| Check | Result |
|---|---|
| European tree converges to Black Scholes | error falls with steps, below `5e-3` at 2000 steps |
| European tree against Black Scholes on the grid (2000 steps) | within `2e-3` relative |
| Hull, Example 21.1 (5 step American put) | 4.49 |
| American call without dividends equals the European call | `1e-12` |
| American at least European, and at least intrinsic, on the grid | holds everywhere |
| Deep in the money American put carries an early exercise premium | above 1.0 |
| Invalid trees, trees open to arbitrage, more than 100,000 steps, or nodes beyond the double range | return NaN |
| Leisen Reimer converges at second order (51, 103, 207 and 415 steps) | error falls by more than 3.5 each time the steps double, approaches from one side, beats CRR at every count, below `1e-4` at 101 steps |
| Leisen Reimer against Black Scholes on the whole grid (501 steps), short expiries and low vols included | within `1e-4` absolute |
| Leisen Reimer with an even step count | equals the next odd count exactly |
| Leisen Reimer American at least European, and at least intrinsic, on the grid | holds everywhere |
| Leisen Reimer American call without dividends equals the European call | `1e-12` |
| American put, S = K = 100, T = 1, r = 5%, vol = 20% | Leisen Reimer at 1001 steps within `1e-4` relative of 6.0904 and closer than CRR at 2000 steps |
| A low vol and high drift that break CRR (p at least 1) | Leisen Reimer still prices it, within `1e-3` of Black Scholes |
| Leisen Reimer with \|d2\| far beyond 6 sqrt(steps), a negative vol or a step count out of range | return NaN |

## QuantLib cross check

`tests/quantlib_test.cpp` against `tests/data/quantlib_reference.csv`

The reference file is written by `tools/quantlib_check.py` with the QuantLib Python package
(version 1.44) and committed, so the test runs without QuantLib. It holds the 960 grid
contracts in grid order and three QuantLib prices for each. The European price comes from
`AnalyticEuropeanEngine`. The American price comes from `BinomialVanillaEngine` with the
Leisen Reimer tree at 401 steps and at 4001 steps.

| Check | Result |
|---|---|
| The file holds the grid of `tests/grid.hpp`, in order | every field equal exactly |
| `bs_price` against the QuantLib closed form on all 960 contracts | within `1e-12` times spot, largest difference `6.4e-14` |
| American Leisen Reimer at 401 steps against the QuantLib tree with the same steps | within `1e-10` times spot, largest difference `1.7e-9` |
| American Leisen Reimer at 401 steps against the QuantLib tree with 4001 steps | within `2e-4` times spot, largest difference `0.018` |

The 401 step comparison is the same tree built by two independent programs, so the only
difference left is rounding, which adds up over 401 steps of rollback. The 4001 step
comparison measures how far 401 steps are from the converged American price. Its largest
difference is the put with strike 150, three years, rate 5%, dividend 3% and vol 150%, a
price of about 115, so the error is about `1.6e-4` of the price. The median over the grid is
`2.9e-6`.

QuantLib counts time between dates, so it cannot hold an expiry of 0.02 years directly. The
script prices the equivalent contract with an expiry of exactly one year (365 days under
Actual/365 Fixed), rate `r T`, dividend yield `q T` and vol `sigma sqrt(T)`. With constant
parameters the European and American prices depend on r, q and sigma only through `r T`,
`q T` and `sigma^2 T`, so the price is unchanged, and the tree is unchanged too, because its
moves, probability and discount per step depend only on the same products.

`make quantlib` runs the test in Release and prints the three largest differences. To rebuild
the reference file, which takes about three minutes, run this from the repository root.

```bash
python3 -m pip install --user QuantLib && python3 tools/quantlib_check.py
```

## Robustness

`tests/robustness_test.cpp`

A seeded randomized test. `std::mt19937_64` is used for raw bits only, because its output is
fixed by the standard while the standard distributions differ between libraries, so every
platform runs the same inputs. Each contract field is an ordinary value half the time.
Otherwise it is a special value (zero, negative zero, denormals, the smallest normal double,
the domain limits and the next double past each, `1e300`, the largest double, infinities and
NaN), a random magnitude anywhere in the double range, or a raw random bit pattern.

| Check | Result |
|---|---|
| `is_valid` against its documented rule | equal on all 60,000 contracts |
| `bs_bounds`, `bs_price` and `bs_price_and_greeks` inside the domain, any finite sigma | no NaN, price within the bounds to `1e-12` times the payoff scale, delta within `e^{-qT}`, vega and rho finite |
| `is_valid`, `b76_bounds`, `b76_price` and `b76_price_and_greeks` on the same fields as a futures contract | `is_valid` follows the documented rule, and inside the domain no NaN, price within the bounds, rho finite and at most 0 |
| `implied_vol` with any contract, target and options | a valid status, never NaN, `InvalidInput` for anything outside the domain, never `NoConvergence` with the default options |
| `binomial_price` with either tree and step counts from `INT_MIN` to `INT_MAX` | NaN or a finite price at least 0, and a number whenever the documented conditions hold |
| `bs_price_batch` on all rows, valid or not | no crash or sanitizer report, valid rows equal the scalar price to `1e-12` times the payoff scale |
| `implied_vol_batch` on all rows with their implied vol targets, valid or not | the same status as `implied_vol` on every row, never NaN, and on the 1,610 solved rows sigma within the price tolerance plus `1e-13` times the payoff scale, divided by vega |
| `american_implied_vol` on 20,000 rounds of its own seed, with step counts from `INT_MIN` to past the limit, tree prices, European prices and wild targets, and hostile options | a valid status, never NaN, `InvalidInput` for anything outside the domain, sigma inside `(0, sigma_max]` when solved, never `NoConvergence` with the default options, 484 solved |
| `norm_pdf`, `norm_cdf`, `fast::exp`, `fast::log`, `fast::norm_cdf` on 200,000 hostile values | results in range, NaN passes through `fast::exp` as NaN |

Out of 60,000 rounds, 7,921 contracts land inside the domain and 6,241 of those also get a
valid sigma, so each is compared between the batch and the scalar price. The sigma bound of the
batch implied vol has the payoff scale term because a spot as large as `6e18` makes the fast
price's error far larger than the `1e-10` price tolerance. The whole test runs in about 1
second under the sanitizers.

It found five real problems, each now pinned by a fixed test case.

* `fast::exp` converted NaN to an integer, which is undefined behavior and stopped the run
  under UndefinedBehaviorSanitizer. It now builds 2^k from the bits directly
* `is_valid` accepted any finite rate, so a rate of `-1.3e115` made `K e^{-rT}` infinite and
  the price NaN. `is_valid` now enforces the input domain in `optio/types.hpp`
* d1 used sigma squared, which overflows for sigma above about `1e154` and priced a put below
  intrinsic. d1 and d2 are now `m + v/2` and `m - v/2` with `v = sigma sqrt(T)`, the same
  value without the square
* Gamma divided by `S v`, which underflows to 0 for a tiny v, giving 0 / 0
* The tree computed node spots as `u^j d^(n-j)`, which is infinity times 0 for a wide tree. It
  now works in log space and returns NaN for trees whose nodes cannot fit in a double, and it
  rejects step counts above 100,000 instead of trying to allocate gigabytes

Each fix was checked by reverting it alone and watching the test fail.

## Benchmark accuracy gate

`optio_bench` solves implied vol again for all 100,000 benchmark contracts and exits with a
nonzero code if any recovered sigma is off by more than `1e-6`, from the scalar solver or from
the batch solver. It also exits with a nonzero code if `american_implied_vol` leaves any of its
benchmark contracts unsolved or off by more than `1e-6`. CI runs it in Release on every
push.
