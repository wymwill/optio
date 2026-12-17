# Architecture

Optio is a small library with two front ends. Every function is pure. There is no global
state and no I/O inside the library. Only the binomial tree allocates, and `BatchPool`, which
allocates and starts its threads once when it is constructed and never again.

## Components

| Component | Header | Role |
|---|---|---|
| Contract types | `optio/types.hpp` | `Contract` (type, S, K, T, r, q), the input domain and its validation |
| Normal distribution | `optio/normal.hpp` | `norm_pdf` and `norm_cdf`, using `erfc` for tail precision |
| Black Scholes Merton | `optio/black_scholes.hpp` | European price, five Greeks and no arbitrage bounds |
| Black 76 | `optio/black76.hpp` | `FuturesContract`, price, five Greeks and bounds for options on futures |
| Fast math | `optio/fast_math.hpp` | `exp`, `log` and N(x) as inline arithmetic so loops vectorize |
| Batch pricing | `optio/batch.hpp` | Black Scholes prices for a structure of arrays, vectorized |
| Batch pool | `optio/batch_pool.hpp` | The batch split across a fixed pool of threads |
| Implied volatility | `optio/implied_vol.hpp` | Safeguarded Newton solver with a status for every failure, one contract or a structure of arrays, and a bracketed secant solver that inverts the American Leisen Reimer tree |
| Binomial trees | `optio/binomial.hpp` | Cox Ross Rubinstein and Leisen Reimer pricers for American and European exercise |
| Option chain | `optio/chain.hpp` | Reads the header and quote lines of a CSV option chain and takes each quote's mid |

```
             apps/optio.cpp (CLI)          bench/optio_bench (throughput)
                     \                       /
                      v                     v
   +--------------------------------------------------------------+
   |                          liboptio                            |
   |                                                              |
   |   implied_vol ---------> black_scholes <-------- binomial    |
   |   (root finding)         (closed form)        (cross check)  |
   |                                ^                             |
   |                             black76                          |
   |                         (options on futures)                 |
   |          \                    |                    /         |
   |           +------------> normal, types <----------+          |
   +--------------------------------------------------------------+
```

Dependencies only point down. `batch_pool` calls `batch`. `chain` needs only `types`, and the
CLI passes what it reads to `implied_vol_batch`. `implied_vol` and `black76` call `black_scholes`, `american_implied_vol` also calls `binomial`, and every module uses
`types` and `normal`. The binomial tree is deliberately independent of the closed form, so
comparing the two is a real test and not a tautology.

## Data flow

**Price and Greeks.** `bs_price_and_greeks` discounts spot and strike once, computes d1 and
d2, evaluates N(d1), N(d2) and n(d1) once and derives all six outputs from them. `bs_price`
is the same call returning only the price, so the two can never disagree.

**Black 76.** An option on a futures price F is a Black Scholes option with spot F and a
dividend yield equal to the rate, because then `S e^{-qT}` is `F e^{-rT}` and the drift `r - q`
is exactly zero. `as_black_scholes` builds that contract and `b76_price_and_greeks` prices it
with `bs_price_and_greeks`, so price, delta, gamma, vega and theta come from the same code and
cannot disagree with the Black Scholes path. Rho is the one exception. Black Scholes rho moves
the rate with the dividend yield held fixed, while Black 76 holds the forward fixed, so only
the discount factor moves and rho is `-T V`. The same equivalent contract gives the Black 76
implied vol through `implied_vol` and an American option on the futures price through
`binomial_price`, whose tree then has zero drift.

**Batch pricing.** `bs_price_batch` takes one span per field and writes one price per
contract. Calls and puts share one formula through a sign w, and the degenerate cases are
selected instead of branched on, so every element runs the same instructions. The library
`exp`, `log` and `erfc` are opaque calls that stop the compiler from vectorizing, so the batch
uses the versions in `fast_math.hpp`. `exp` reduces its argument by multiples of ln2 and uses
a polynomial. `log` reads the exponent bits and sums an atanh series. N(x) is Hart's rational
approximation with both branches computed and one selected. clang reports the loop as
vectorized, two doubles per NEON instruction on Apple silicon. The scalar functions keep the
standard library, so they stay exact in the far tails.

**Batch pool.** `BatchPool` starts `threads - 1` workers in its constructor and the calling
thread does the last share of the work. A call to `price` stores the job, bumps an atomic
generation counter and wakes the workers with `std::atomic::notify_all`, prices chunk 0 itself
and then sleeps on a second atomic counter until every worker has finished. The waits use
C++20 `std::atomic::wait`, which spins briefly and then sleeps in the kernel, so there is no
mutex, no condition variable and no allocation per call. Chunk k starts at `k n / threads`
rounded up to the next 128 byte boundary of the output address, so each cache line of the
output belongs to exactly one thread. Every chunk runs `bs_price_batch`, so the result is bit
for bit the single thread result. A batch below 256 contracts per thread is priced on the
calling thread alone, because waking the workers would cost more than it saves.

**Implied volatility.** `implied_vol` validates the inputs and rejects prices outside the no
arbitrage bounds. It then iterates on `bs_price_and_greeks`. The price gives the error, vega
gives the Newton step, and the sign of the error shrinks a bracket that always contains the
root. A Newton step that would leave the bracket becomes a bisection step. The first guess
comes from the Corrado Miller approximation on forward adjusted inputs. The upper end of the
bracket is never priced up front. If the true vol is above `sigma_max`, the iteration converges
onto the cap and the solver reports `AboveUpperBound`.

**Batch implied volatility.** `implied_vol_batch` takes one span per field plus the prices and
writes one `IvResult` per row. It loads up to 256 rows into a block of lanes on the stack,
checking and discounting each with the same code as `implied_vol`, so no allocation happens.
Then every unfinished lane takes the same safeguarded Newton step in one branch free loop,
with masks in place of the scalar solver's branches, and the price and vega come from
`fast_math.hpp` so clang vectorizes it. After each step a second loop writes each lane's
result and packs the lanes still running to the front, so the next step only touches those.

**American implied volatility.** `american_implied_vol` inverts the American price of the
Leisen Reimer tree at a given step count. The tree has no closed form vega, so the step is a
secant through the last two tree evaluations, and the first step uses the Black Scholes vega.
The safeguards are those of `implied_vol`. A bracket starting at `[0, sigma_max]` shrinks with
every evaluation, and a step that leaves it, or a slope that is not positive, becomes a
bisection. The starting guess is the European implied vol of the same price, which costs one
closed form solve and lies at or a little above the root, since early exercise only adds value.
Prices at or outside the American bounds are rejected before any tree is built. A root counts
as found only when one evaluation hits the price or two evaluations bracket it, so a price the
tree cannot reach is reported as `BelowIntrinsic` or `AboveUpperBound` and never returned as a
vol. Where the tree cannot be built at a trial vol, the solver decides from d1 and d2 which side
of the root that vol lies on.

**Option chain.** `optio chain FILE.csv --spot S` reads the file line by line in the CLI.
`parse_chain_header` finds the strike, type, expiry, bid and ask columns by name in the first
line that is not blank or a comment, and `parse_chain_row` reads each later line by that
layout. Both work on a line in memory and split it into views on a stack array, so they
neither allocate nor do I/O, and each number is copied to a 64 byte buffer for `strtod`.
`chain_mid` turns a crossed or negative quote into NaN, which the solver reports as
`InvalidInput`. The CLI fills one column per field with the spot, rate and dividend from its
flags, solves every mid in one call to `implied_vol_batch` and prints one CSV row per quote,
with the status of each and an empty vol where there is none. A row that cannot be parsed
stops the run with its line number, since guessing at a broken file would hide the problem.

**American exercise.** `binomial_price` writes the terminal payoffs into one array and rolls
them back in place. For American exercise it takes the larger of holding and exercising at
every node. Node spots are computed in log space as `exp(ln S + j ln u + (n - j) ln d)`, so
no power of u can overflow while a power of d underflows. The two trees differ only in ln u,
ln d and the up probability p, computed once before the rollback. Cox Ross Rubinstein takes
`ln u = sigma sqrt(dt)` and `d = 1 / u`. Leisen Reimer takes p and p' from the Peizer Pratt
inversion of d2 and d1 over an odd number of steps, which puts the strike on the middle node
at expiry, so its European error falls like 1 over steps squared. Its p lies in (0, 1) by
construction, so unlike Cox Ross Rubinstein it never fails for a low vol and a high drift.
For European exercise clang vectorizes the rollback.

## Error handling

The library never throws. Functions with a natural failure mode report it in their return
value. `implied_vol`, `implied_vol_batch` and `american_implied_vol` return an `IvStatus` (`InvalidInput`, `BelowIntrinsic`,
`AboveUpperBound` or `NoConvergence`), and `binomial_price` returns NaN for inputs that would
make the tree invalid, open to arbitrage or too wide for a double. The closed form functions
document their preconditions and handle the degenerate limits (T = 0 and sigma = 0)
explicitly.

Every function shares one input domain, defined next to `Contract` in `optio/types.hpp` and
enforced by `is_valid`. Spot and strike lie between `1e-50` and `1e50`, rate and dividend
within 5 either way and expiry between 0 and 100 years. Those limits keep `S e^{-qT}`,
`K e^{-rT}` and `ln(S/K)` finite, so inside the domain no result is NaN for any finite sigma.
The formulas are arranged so huge or tiny values cannot meet as infinity minus infinity or
zero over zero. d1 is written without sigma squared, and gamma divides by S before dividing
by sigma sqrt(T). `implied_vol`, `american_implied_vol` and `binomial_price` check the domain themselves. The closed
form pricers leave it to the caller, which keeps the check out of the hot path.

## Build

CMake presets cover Debug (AddressSanitizer and UndefinedBehaviorSanitizer) and Release
(`-O3` with native CPU tuning), with `-Wall -Wextra -Wpedantic -Wconversion -Wshadow`. CI adds
`-Werror` and runs both configurations on macOS with Apple clang and on Ubuntu with GCC, plus
a clang format check. The `Makefile` wraps the presets.
