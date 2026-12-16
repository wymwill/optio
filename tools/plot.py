#!/usr/bin/env python3
"""Draw the README charts by driving the optio command line pricer and optio_bench.

    make plots                      # builds Release first, then runs this script
    python3 tools/plot.py           # same, if build/release already exists

Writes five PNGs to docs/images/:

* price_delta.png  call and put price and delta against spot
* gamma.png        gamma against spot at several expiries
* smile.png        implied vol of every quote in the synthetic chain, from `optio chain`,
                   against the smile tools/make_chain.py priced it from
* latency.png      p50, p99 and p99.9 per call latency from one optio_bench run
* cache.png        batch ns per contract against batch size, from the same optio_bench run

Every point on the first two charts is one call to ./build/release/optio, parsed from its
text output, so the charts show exactly what the CLI prints. The smile chart is one call to
`optio chain` on tests/data/synthetic_chain.csv, which is synthetic, not market data. Needs
matplotlib and numpy.
"""

import argparse
import csv
import io
import re
import subprocess
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402
import numpy as np  # noqa: E402

import make_chain  # noqa: E402  (tools/make_chain.py, next to this script)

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


def plot_smile(cli, out_dir):
    chain = make_chain.OUT
    args = [
        str(cli), "chain", str(chain),
        "--spot", repr(make_chain.SPOT),
        "--rate", repr(make_chain.RATE),
        "--div", repr(make_chain.DIV),
    ]
    out = subprocess.run(args, check=True, capture_output=True, text=True).stdout
    rows = [r for r in csv.DictReader(io.StringIO(out)) if r["status"] == "ok"]
    if not rows:
        sys.exit("optio chain solved no quotes")
    fig, ax = plt.subplots(figsize=(8, 4.5))
    for expiry, colour in zip(make_chain.EXPIRIES, ("tab:blue", "tab:orange", "tab:green",
                                                     "tab:red")):
        strikes = np.linspace(min(make_chain.STRIKES), max(make_chain.STRIKES), 200)
        true = [make_chain.smile(k, expiry) for k in strikes]
        ax.plot(strikes, true, color=colour, lw=1, alpha=0.6)
        for kind, marker in (("call", "o"), ("put", "x")):
            pts = [r for r in rows if float(r["expiry"]) == expiry and r["type"] == kind]
            ax.scatter([float(r["strike"]) for r in pts], [float(r["iv"]) for r in pts],
                       color=colour, marker=marker, s=18,
                       label=f"T = {expiry:g} {'year' if expiry == 1.0 else 'years'}"
                       if kind == "call" else None)
    ax.plot([], [], color="grey", lw=1, label="smile the chain was priced from")
    ax.scatter([], [], color="grey", marker="o", s=18, label="calls")
    ax.scatter([], [], color="grey", marker="x", s=18, label="puts")
    ax.axvline(make_chain.SPOT, color="grey", lw=0.5, ls="--")
    ax.set_xlabel("Strike")
    ax.set_ylabel("Implied vol of the mid")
    ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
    ax.set_title(f"Smile recovered by optio chain from {len(rows)} synthetic quotes, spot "
                 f"{make_chain.SPOT:g}")
    ax.grid(alpha=0.3)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(out_dir / "smile.png", **SAVE)
    plt.close(fig)


def run_bench(bench):
    """Run optio_bench once and return its text output."""
    return subprocess.run([str(bench)], check=True, capture_output=True, text=True).stdout


def parse_table(out, header):
    """Return the rows of the markdown table whose header line starts with header."""
    rows = []
    inside = False
    for line in out.splitlines():
        if line.startswith(header):
            inside = True
            continue
        if inside:
            if not line.startswith("|"):
                break
            cells = [c.strip() for c in line.strip("|").split("|")]
            if not cells[0].startswith("---"):
                rows.append(cells)
    return rows


def parse_latency(out):
    """Return the latency rows and the clock resolution of one optio_bench output."""
    rows = {r[0]: [float(c) for c in r[1:4]] for r in parse_table(out, "| latency per call")}
    match = re.search(r"clock resolution ([0-9.]+) ns", out)
    if not rows or match is None:
        sys.exit("could not parse the optio_bench latency table")
    return rows, float(match.group(1))


def plot_latency(out, out_dir):
    rows, resolution = parse_latency(out)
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


def plot_cache(out, out_dir):
    table = parse_table(out, "| cache sweep")
    header = next(line for line in out.splitlines() if line.startswith("| cache sweep"))
    threads = re.search(r"\| (\d+) thr aligned \|$", header)
    if not table or threads is None:
        sys.exit("could not parse the optio_bench cache sweep table")
    sizes = np.array([float(r[0]) for r in table])
    fig, ax = plt.subplots(figsize=(8, 4.5))
    series = (
        (2, "1 thread, 128 byte aligned", "tab:blue", "-"),
        (3, "1 thread, 8 bytes off", "tab:orange", "--"),
        (4, f"{threads.group(1)} threads, pool with default cutoff", "tab:green", "-"),
    )
    for col, label, colour, style in series:
        ax.plot(sizes, [float(r[col]) for r in table], style, color=colour, marker=".",
                label=label)
    for level, kb, contracts in re.findall(r"(L\d) (\d+) KB holds (\d+) contracts", out):
        ax.axvline(float(contracts), color="grey", lw=0.8, ls=":")
        size = f"{int(kb) // 1024} MB" if int(kb) >= 1024 else f"{kb} KB"
        ax.text(float(contracts) * 1.08, 0.97, f"{level} full\n{size}", fontsize=8,
                va="top", transform=ax.get_xaxis_transform())
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    ticks = [1, 2, 5, 10, 20, 50]
    ax.set_yticks(ticks, [str(t) for t in ticks])
    ax.minorticks_off()
    ax.set_ylim(1, 80)
    ax.set_xlabel("Contracts per batch (log scale)")
    ax.set_ylabel("ns per contract (log scale)")
    ax.set_title("Black Scholes batch, one optio_bench run")
    ax.grid(alpha=0.3)
    ax.legend(frameon=False, loc="lower left")
    fig.tight_layout()
    fig.savefig(out_dir / "cache.png", **SAVE)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--build-dir", default=str(ROOT / "build" / "release"))
    parser.add_argument("--out-dir", default=str(ROOT / "docs" / "images"))
    parser.add_argument(
        "--skip-bench", action="store_true", help="do not redraw latency.png and cache.png"
    )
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
    plot_smile(cli, out_dir)
    if not args.skip_bench:
        out = run_bench(bench)
        plot_latency(out, out_dir)
        plot_cache(out, out_dir)
    print(f"wrote charts to {out_dir}")


if __name__ == "__main__":
    main()
