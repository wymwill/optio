#!/usr/bin/env python3
"""Draw the README charts by driving the optio command line pricer and optio_bench.

    make plots                      # builds Release first, then runs this script
    python3 tools/plot.py           # same, if build/release already exists

Writes three PNGs to docs/images/:

* price_delta.png  call and put price and delta against spot
* gamma.png        gamma against spot at several expiries
* latency.png      p50, p99 and p99.9 per call latency from one optio_bench run

Every point on the first two charts is one call to ./build/release/optio, parsed from its
text output, so the charts show exactly what the CLI prints. Needs matplotlib and numpy.
"""

import argparse
import re
import subprocess
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent

# The contract every curve shares, apart from what the chart varies.
STRIKE = 100.0
EXPIRY = 0.5
RATE = 0.04
DIV = 0.01
VOL = 0.25
SPOTS = np.arange(60.0, 140.0 + 0.5, 1.0)
GAMMA_EXPIRIES = [0.05, 0.25, 1.0, 2.0]

# PNG metadata without the matplotlib version, so reruns produce identical files.
SAVE = {"dpi": 150, "metadata": {"Software": None}}


def run_cli(cli, kind, spot, expiry):
    """Return the CLI's european price, delta and gamma for one contract."""
    args = [
        str(cli),
        "--type", kind,
        "--spot", repr(float(spot)),
        "--strike", repr(STRIKE),
        "--expiry", repr(float(expiry)),
        "--rate", repr(RATE),
        "--div", repr(DIV),
        "--vol", repr(VOL),
    ]
    out = subprocess.run(args, check=True, capture_output=True, text=True).stdout
    fields = {}
    for line in out.splitlines():
        parts = line.split()
        if len(parts) >= 2:
            fields[parts[0]] = float(parts[1])
    return fields["european"], fields["delta"], fields["gamma"]


def plot_price_delta(cli, out_dir):
    fig, (ax_price, ax_delta) = plt.subplots(1, 2, figsize=(10, 4))
    for kind, colour in (("call", "tab:blue"), ("put", "tab:orange")):
        rows = [run_cli(cli, kind, s, EXPIRY) for s in SPOTS]
        ax_price.plot(SPOTS, [r[0] for r in rows], color=colour, label=kind)
        ax_delta.plot(SPOTS, [r[1] for r in rows], color=colour, label=kind)
    intrinsic_call = np.maximum(SPOTS - STRIKE, 0.0)
    intrinsic_put = np.maximum(STRIKE - SPOTS, 0.0)
    ax_price.plot(SPOTS, intrinsic_call, color="tab:blue", ls=":", lw=1, label="call payoff")
    ax_price.plot(SPOTS, intrinsic_put, color="tab:orange", ls=":", lw=1, label="put payoff")
    ax_price.set_title("Price")
    ax_delta.set_title("Delta")
    ax_delta.axhline(0.0, color="grey", lw=0.5)
    for ax in (ax_price, ax_delta):
        ax.set_xlabel("Spot")
        ax.axvline(STRIKE, color="grey", lw=0.5, ls="--")
        ax.grid(alpha=0.3)
        ax.legend(frameon=False)
    fig.suptitle(
        f"Black Scholes, K = {STRIKE:g}, T = {EXPIRY:g}, r = {RATE:.0%}, q = {DIV:.0%}, "
        f"vol = {VOL:.0%}"
    )
    fig.tight_layout()
    fig.savefig(out_dir / "price_delta.png", **SAVE)
    plt.close(fig)


def plot_gamma(cli, out_dir):
    fig, ax = plt.subplots(figsize=(7, 4))
    for expiry in GAMMA_EXPIRIES:
        gammas = [run_cli(cli, "call", s, expiry)[2] for s in SPOTS]
        unit = "year" if expiry == 1.0 else "years"
        ax.plot(SPOTS, gammas, label=f"T = {expiry:g} {unit}")
    ax.axvline(STRIKE, color="grey", lw=0.5, ls="--")
    ax.set_xlabel("Spot")
    ax.set_ylabel("Gamma")
    ax.set_title(f"Gamma, K = {STRIKE:g}, r = {RATE:.0%}, q = {DIV:.0%}, vol = {VOL:.0%}")
    ax.grid(alpha=0.3)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(out_dir / "gamma.png", **SAVE)
    plt.close(fig)


def run_bench(bench):
    """Run optio_bench once and return its latency rows and clock resolution."""
    out = subprocess.run([str(bench)], check=True, capture_output=True, text=True).stdout
    rows = {}
    in_latency = False
    for line in out.splitlines():
        if line.startswith("| latency per call"):
            in_latency = True
            continue
        if in_latency:
            if not line.startswith("|"):
                break
            cells = [c.strip() for c in line.strip("|").split("|")]
            if cells[0].startswith("---"):
                continue
            rows[cells[0]] = [float(c) for c in cells[1:4]]  # p50, p99, p99.9
    match = re.search(r"clock resolution ([0-9.]+) ns", out)
    if not rows or match is None:
        sys.exit("could not parse the optio_bench latency table")
    return rows, float(match.group(1))


def plot_latency(bench, out_dir):
    rows, resolution = run_bench(bench)
    labels = list(rows)
    quantiles = ["p50", "p99", "p99.9"]
    x = np.arange(len(labels))
    width = 0.26
    fig, ax = plt.subplots(figsize=(7, 4))
    for i, q in enumerate(quantiles):
        values = [rows[name][i] for name in labels]
        bars = ax.bar(x + (i - 1) * width, values, width, label=q)
        ax.bar_label(bars, fmt="%.0f", fontsize=8, padding=2)
    ax.set_xticks(x, [name.replace("Black-Scholes", "Black Scholes") for name in labels])
    ax.set_yscale("log")
    ax.set_ylim(10, 5000)
    ticks = [10, 20, 50, 100, 200, 500, 1000, 2000, 5000]
    ax.set_yticks(ticks, [f"{t:,}" for t in ticks])
    ax.minorticks_off()
    ax.set_ylabel("ns per call (log scale)")
    ax.set_title(f"Latency per call, one optio_bench run, clock tick {resolution:.1f} ns")
    ax.grid(axis="y", alpha=0.3)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(out_dir / "latency.png", **SAVE)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--build-dir", default=str(ROOT / "build" / "release"))
    parser.add_argument("--out-dir", default=str(ROOT / "docs" / "images"))
    parser.add_argument("--skip-bench", action="store_true", help="do not redraw latency.png")
    args = parser.parse_args()

    build = Path(args.build_dir)
    cli, bench = build / "optio", build / "optio_bench"
    for exe in (cli, bench):
        if not exe.exists():
            sys.exit(f"{exe} not found, build first with: make build")
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    plot_price_delta(cli, out_dir)
    plot_gamma(cli, out_dir)
    if not args.skip_bench:
        plot_latency(bench, out_dir)
    print(f"wrote charts to {out_dir}")


if __name__ == "__main__":
    main()
