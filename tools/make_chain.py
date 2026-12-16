#!/usr/bin/env python3
"""Write a synthetic option chain priced from a known volatility smile.

    python3 tools/make_chain.py     # rewrites tests/data/synthetic_chain.csv

The chain is NOT market data. Every quote is the Black Scholes price at the vol given by
smile() below, plus and minus a half spread, so the mid of each quote is that price to within
the 8 decimals written. The file keeps the true vol in an extra column, which `optio chain`
ignores, so tests/chain_test.cpp and tools/plot.py can check that the smile is recovered.
Uses only the standard library.
"""

import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "tests" / "data" / "synthetic_chain.csv"

SPOT = 100.0
RATE = 0.04
DIV = 0.01
EXPIRIES = [0.1, 0.25, 0.5, 1.0]
STRIKES = [70.0 + 2.5 * i for i in range(25)]  # 70 to 130


def forward(expiry):
    return SPOT * math.exp((RATE - DIV) * expiry)


def smile(strike, expiry):
    """The vol the chain is priced at: a quadratic in log moneyness ln(K / F).

    The at the money level falls from about 22% at short expiries towards 18%, and the skew
    and curvature shrink like 1 over the square root of expiry, as in equity index smiles.
    """
    k = math.log(strike / forward(expiry))
    atm = 0.18 + 0.04 * math.exp(-2.0 * expiry)
    skew = -0.06 / math.sqrt(expiry)
    curvature = 0.4 / math.sqrt(expiry)
    return atm + skew * k + curvature * k * k


def norm_cdf(x):
    return 0.5 * math.erfc(-x / math.sqrt(2.0))


def bs_price(kind, strike, expiry, vol):
    s = SPOT * math.exp(-DIV * expiry)
    x = strike * math.exp(-RATE * expiry)
    total = vol * math.sqrt(expiry)
    d1 = math.log(s / x) / total + 0.5 * total
    d2 = d1 - total
    if kind == "call":
        return s * norm_cdf(d1) - x * norm_cdf(d2)
    return x * norm_cdf(-d2) - s * norm_cdf(-d1)


def half_spread(price):
    """One cent plus 1% of the price either side, wider for dearer options as in real quotes."""
    return 0.01 + 0.01 * price


def rows():
    """Every quote whose bid is at least one cent. Far out of the money ones are left out."""
    for expiry in EXPIRIES:
        for strike in STRIKES:
            vol = smile(strike, expiry)
            for kind in ("call", "put"):
                price = bs_price(kind, strike, expiry, vol)
                h = half_spread(price)
                if price - h >= 0.01:
                    yield strike, kind, expiry, price - h, price + h, vol


def main():
    lines = [
        "# Synthetic option chain, not market data. Written by tools/make_chain.py.",
        f"# Spot {SPOT:g}, rate {RATE:g}, dividend {DIV:g}. Each mid is the Black Scholes price",
        "# at true_vol, a smile chosen in that script.",
        "strike,type,expiry,bid,ask,true_vol",
    ]
    for strike, kind, expiry, bid, ask, vol in rows():
        lines.append(f"{strike:g},{kind},{expiry:g},{bid:.8f},{ask:.8f},{vol:.10f}")
    OUT.write_text("\n".join(lines) + "\n")
    print(f"wrote {len(lines) - 4} quotes to {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
