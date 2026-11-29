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

## Batch pricing

`tests/batch_test.cpp`

| Check | Result |
|---|---|
| `bs_price_batch` against `bs_price` on the 960 grid contracts plus 12 expired and zero vol cases | equal within `1e-14` times spot, worst measured `3.2e-16` |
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

## Implied volatility

`tests/implied_vol_test.cpp`

| Check | Result |
|---|---|
| Round trip on the grid (price at sigma, solve, compare) | 816 cases solved, sigma error below `max(1e-8, 1e-9 / vega)` |
| Price evaluations on the grid, counting every one | 5.2 on average, 18 at worst when it falls back to bisection |
| Convergence at the money | 5 evaluations or fewer |
| Prices at or beyond the no arbitrage bounds | reported as `BelowIntrinsic` or `AboveUpperBound` |
| NaN price, expired or invalid contract | reported as `InvalidInput` |
| 400% vol | recovered to `1e-8` |
| A vol above `sigma_max` (1500% with the default 1000% cap) | reported as `AboveUpperBound`, never clamped to the cap |

Grid points whose price equals a bound to within `1e-9` times spot are skipped, because in
double precision such a price carries no information about vol.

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
| Invalid trees or trees open to arbitrage | return NaN |

## Benchmark accuracy gate

`optio_bench` solves implied vol again for all 100,000 benchmark contracts and exits with a
nonzero code if any recovered sigma is off by more than `1e-6`. CI runs it in Release on every
push.
