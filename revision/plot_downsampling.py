#!/usr/bin/env python3
"""Supplementary Figure S2. Plot a histogram from aggregate draw counts."""
import argparse
from decimal import Decimal, ROUND_HALF_UP
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter


def read(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    sets = read(args.results / "observed_sets.csv")
    s4 = next(row for row in sets if row["selection"] == "S4")
    shared, union = int(s4["shared"]), int(s4["union"])
    observed = shared / union
    draws = read(args.results / "downsampling_draws.csv")
    scores = np.array([int(r["shared"]) / int(r["union"]) for r in draws])
    median = float(np.median(scores))
    # Width 1/32 places the exact S4 score at a bin boundary.
    edges = np.arange(union + 1) / union
    counts, _ = np.histogram(scores, bins=edges)
    if (len(scores) != 1000 or counts.sum() != len(scores) or (shared, union) not in ((9,32),(10,32))
            or scores.min() < 0.15 or scores.max() >= 0.8):
        raise ValueError("Check the input or revise the axis limits before plotting.")
    args.out.mkdir(parents=True, exist_ok=False)
    ink, highlight = "#152D42", "#A1390C"
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "pdf.fonttype": 42, "axes.spines.right": False,
                         "axes.spines.top": False, "axes.linewidth": 0.8,
                         "axes.edgecolor": ink, "axes.labelcolor": ink,
                         "xtick.color": ink, "ytick.color": ink})
    fig, ax = plt.subplots(figsize=(7.1, 4.05))
    fig.subplots_adjust(left=0.110, right=0.965, bottom=0.180, top=0.96)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#DEE5EA", linewidth=0.6)
    ax.bar(edges[:-1], counts, np.diff(edges), align="edge", color="#5085A2",
           linewidth=0.65, edgecolor="white")
    ax.set_xlim(0.15, 0.80)
    top = int(50*np.ceil(max(counts)/50)) + 8
    ax.set_ylim(0, top*1.21)
    ax.set_xticks(np.arange(4, 17,2)/20)
    ax.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.set_yticks(range(0,top,50))
    ax.tick_params(axis="both", labelsize=9, direction="out", length=3, pad=4)
    ax.set_xlabel("Jaccard similarity to the full S0 list", labelpad=8, fontsize=11)
    ax.set_ylabel("Number of draws", labelpad=9, fontsize=11)
    ax.vlines(observed, 0, top, colors=highlight, linewidth=1.8, zorder=4)
    ax.vlines(median, 0, top, colors=ink, linewidth=1.55, linestyles=(0, (4, 2)), zorder=4)
    for x, color, name in [(observed, highlight, "Observed S4"), (median, ink, "Median of draws")]:
        ax.text(x, top*1.015, f"{name}\n{Decimal(str(x)).quantize(Decimal(1)/1000, rounding=ROUND_HALF_UP)}", ha="center", va="bottom", color=color,
                fontsize=10, weight="semibold", linespacing=1.25)
    target = args.out / "Supplementary_Figure_S2"
    fig.savefig(target.with_suffix(".png"), dpi=600, facecolor="white")
    fig.savefig(target.with_suffix(".pdf"), facecolor="white", metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    main()
