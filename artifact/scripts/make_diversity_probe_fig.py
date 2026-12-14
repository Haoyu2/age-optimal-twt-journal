#!/usr/bin/env python3
"""Model-level diversity sweep (results_diversity_probe.csv from
scratch/twt-diversity-probe.cc; schedule cost sum_i a_i T_i, no packet
simulation): how the gain of Harmonic-Greedy depends on the spread of the
energy floors (budget spread B), on the spread and shape of the AoI weights
(W; two-level as in the paper's skew, or geometric) and on the load L (the
density at the energy floors).

Usage: python3 contrib/aoi-twt/journal/scripts/make_diversity_probe_fig.py
Writes ../review/diversity-probe.png (a working figure for the review notes,
not a figure of the article).
"""

import csv
import os
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, os.pardir, "review", "diversity-probe.png")
BS = [1, 1.75, 2, 4, 8, 16, 32]
WS = [1, 2, 4, 8, 16, 64]
# one hue, light to dark, for the ordered load levels
LOAD_COLORS = {"0.9": "#9ecae1", "1.2": "#4292c6", "1.8": "#2171b5", "2.5": "#08306b"}


def main():
    d = defaultdict(list)
    for r in csv.DictReader(open(os.path.join(HERE, "results_diversity_probe.csv"), newline="")):
        d[(r["shape"], r["n"], r["L"], float(r["B"]), float(r["W"]))].append(r)

    def gain(key, a, b):
        rs = d[key]
        return sum(100 * (1 - float(r[a]) / float(r[b])) for r in rs) / len(rs)

    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6))
    ax = axes[0]
    for L, color in LOAD_COLORS.items():
        ys = [gain(("two", "30", L, B, 8.0), "hg", "eg") for B in BS]
        ax.plot(range(len(BS)), ys, "o-", color=color, linewidth=2, markersize=5, label=f"load L = {L}")
        ax.annotate(f"load L={L}", (len(BS) - 1, ys[-1]), xytext=(5, 0), textcoords="offset points",
                    va="center", fontsize=8, color="0.2", annotation_clip=False)
    ax.axvline(1, color="0.4", linestyle=":", linewidth=1)
    ax.annotate("paper:\n1.75x", (1, 50), xytext=(4, 0), textcoords="offset points", fontsize=8, color="0.3")
    ax.set_title("Gain over Energy-greedy vs. budget spread\n(30 stations, weights 1 and 8)", fontsize=9)
    ax.set_xlabel("spread of the energy floors, max/min")
    ax.set_ylabel("lower schedule cost than Energy-greedy [%]")

    ax = axes[1]
    ys = [gain(("two", "30", "0.9", B, 8.0), "hg", "ei") for B in BS]
    ax.plot(range(len(BS)), ys, "o-", color="#2171b5", linewidth=2, markersize=5)
    ax.axvline(1, color="0.4", linestyle=":", linewidth=1)
    ax.annotate("paper:\n1.75x", (1, 50), xytext=(4, 0), textcoords="offset points", fontsize=8, color="0.3")
    ax.set_title("Gain over Equal-interval vs. budget spread\n(energy-limited, L = 0.9; here H-G = Energy-greedy)", fontsize=9)
    ax.set_xlabel("spread of the energy floors, max/min")
    ax.set_ylabel("lower schedule cost than Equal-interval [%]")
    for a in axes[:2]:
        a.set_xticks(range(len(BS)))
        a.set_xticklabels([f"{b:g}x" for b in BS])
        a.set_ylim(-2, 66)

    ax = axes[2]
    for shape, color, marker, label in (("two", "#2171b5", "o", "two-level weights (1 and W)"),
                                        ("geo", "#d95f02", "s", "geometric spread (1 ... W)")):
        ys = [gain((shape, "30", "1.8", 1.0, W), "hg", "eg") for W in WS]
        ax.plot(range(len(WS)), ys, marker + "-", color=color, linewidth=2, markersize=5, label=label)
    ax.axvline(3, color="0.4", linestyle=":", linewidth=1)
    ax.annotate("paper:\n8x", (3, 12), xytext=(4, 0), textcoords="offset points", fontsize=8, color="0.3")
    ax.set_xticks(range(len(WS)))
    ax.set_xticklabels([f"{w:g}x" for w in WS])
    ax.set_ylim(-2, 34)
    ax.set_title("Gain over Energy-greedy vs. weight spread\n(uniform budgets, L = 1.8, 30 stations)", fontsize=9)
    ax.set_xlabel("spread of the AoI weights, max/min")
    ax.set_ylabel("lower schedule cost than Energy-greedy [%]")
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    for a in axes:
        a.grid(axis="y", color="0.9")
        a.set_axisbelow(True)
        for side in ("top", "right"):
            a.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT, dpi=140)
    print(f"wrote {os.path.relpath(OUT)}")


if __name__ == "__main__":
    main()
