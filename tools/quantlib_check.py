#!/usr/bin/env python3
"""Price the 960 contract test grid with QuantLib and write tests/data/quantlib_reference.csv.

The grid is the one in tests/grid.hpp, in the same order. For every contract the file holds

* european        QuantLib AnalyticEuropeanEngine (Black Scholes Merton closed form)
* american_lr401  QuantLib BinomialVanillaEngine, Leisen Reimer tree with 401 steps
* american_lr4001 the same tree with 4001 steps, a much finer answer

tests/quantlib_test.cpp compares Optio against every column.

QuantLib measures time between dates, so an expiry of 0.02 years (7.3 days) cannot be set
directly. The script prices an equivalent contract instead, with expiry exactly 1 year
(365 days under Actual/365 Fixed) and rate r T, dividend yield q T and volatility
sigma sqrt(T). A European or American price with constant parameters depends on r, q and
sigma only through r T, q T and sigma^2 T, so the price is the same. The tree is the same tree
too, because its up move, down move, probability and discount per step depend only on those
products.

Run it from the repository root. It needs the QuantLib Python package
(python3 -m pip install --user QuantLib) and takes a few minutes, almost all of it in the
4001 step trees.
"""

import csv
import math
import pathlib
import sys

import QuantLib as ql

OUT = pathlib.Path(__file__).resolve().parent.parent / "tests" / "data" / "quantlib_reference.csv"
COARSE_STEPS = 401
FINE_STEPS = 4001


def grid():
    """The contracts of tests/grid.hpp, in the same nested loop order."""
    for typ in ("call", "put"):
        for strike in (60.0, 90.0, 100.0, 110.0, 150.0):
            for expiry in (0.02, 0.25, 1.0, 3.0):
                for rate in (-0.01, 0.0, 0.05):
                    for dividend in (0.0, 0.03):
                        for sigma in (0.05, 0.2, 0.6, 1.5):
                            yield typ, 100.0, strike, expiry, rate, dividend, sigma


def prices(typ, spot, strike, expiry, rate, dividend, sigma):
    today = ql.Date(1, ql.January, 2026)
    ql.Settings.instance().evaluationDate = today
    maturity = today + 365
    day_count = ql.Actual365Fixed()

    def flat(r):
        return ql.YieldTermStructureHandle(ql.FlatForward(today, r, day_count))

    process = ql.BlackScholesMertonProcess(
        ql.QuoteHandle(ql.SimpleQuote(spot)),
        flat(dividend * expiry),
        flat(rate * expiry),
        ql.BlackVolTermStructureHandle(
            ql.BlackConstantVol(today, ql.NullCalendar(), sigma * math.sqrt(expiry), day_count)
        ),
    )
    payoff = ql.PlainVanillaPayoff(ql.Option.Call if typ == "call" else ql.Option.Put, strike)

    european = ql.VanillaOption(payoff, ql.EuropeanExercise(maturity))
    european.setPricingEngine(ql.AnalyticEuropeanEngine(process))

    american = ql.VanillaOption(payoff, ql.AmericanExercise(today, maturity))
    out = [european.NPV()]
    for steps in (COARSE_STEPS, FINE_STEPS):
        american.setPricingEngine(ql.BinomialVanillaEngine(process, "lr", steps))
        out.append(american.NPV())
    return out


def main():
    OUT.parent.mkdir(parents=True, exist_ok=True)
    rows = list(grid())
    with OUT.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            ["type", "spot", "strike", "expiry", "rate", "dividend", "sigma",
             "european", f"american_lr{COARSE_STEPS}", f"american_lr{FINE_STEPS}"]
        )
        for i, row in enumerate(rows):
            values = prices(*row)
            writer.writerow([*(repr(x) if isinstance(x, float) else x for x in row),
                             *("%.17g" % v for v in values)])
            if (i + 1) % 96 == 0:
                print(f"{i + 1} of {len(rows)}", file=sys.stderr)
    print(f"QuantLib {ql.__version__}, wrote {len(rows)} rows to {OUT}")


if __name__ == "__main__":
    main()
