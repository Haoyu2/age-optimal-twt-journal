#!/usr/bin/env python3
"""Budget-spread experiment (results_budget_spread.csv from
run_budget_spread_sweep.py): gain in weighted mean AoI of Harmonic-Greedy
over Equal-interval (left) and over Energy-greedy (right) against the spread
of the stations' energy floors, one curve per load (the schedule density if
every station sat on its floor). Markers are means over the 5 alignments of
floors with stations, bars their range; dashed curves are Harmonic-Greedy
without line 4. Loads differ by marker as well as by shade.

Usage: python3 contrib/aoi-twt/journal/scripts/make_budget_spread_fig.py
Writes ../figures/budget_spread.pdf.
"""

import csv
import os
from collections import defaultdict

import figstyle as fs
from figstyle import plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, os.pardir, "figures", "budget_spread.pdf")
SPREADS = [1, 1.75, 2, 4, 8, 16]
# one hue, light to dark, for the ordered loads; a marker each for grayscale
LOADS = [("0.9", "#8ab8f0", "o"), ("1.2", "#257de0", "s"), ("1.8", "#0d3d7a", "^")]


def load():
    d = defaultdict(dict)
    for r in csv.DictReader(open(os.path.join(HERE, "results_budget_spread.csv"), newline="")):
        if r["study"] == "spread" and r["aoi_ms"] not in ("", "None"):
            d[(r["L"], float(r["B"]), r["seed"])][r["scheduler"]] = float(r["aoi_ms"])
    return d


def gains(d, L, B, ours, base):
    return [100 * (1 - v[ours] / v[base]) for (l, b, _), v in d.items()
            if l == L and b == B and ours in v and base in v]


def curve(ax, d, L, color, marker, ours, base, **kw):
    ys, lo, hi = [], [], []
    for B in SPREADS:
        g = gains(d, L, B, ours, base)
        m = sum(g) / len(g)
        ys.append(m)
        lo.append(max(0.0, m - min(g)))
        hi.append(max(0.0, max(g) - m))
    ax.errorbar(SPREADS, ys, yerr=[lo, hi], color=color, marker=marker, markersize=3.8,
                linewidth=1.2, capsize=1.6, elinewidth=0.7, **kw)
    return ys


def main():
    d = load()
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(fs.COL, 1.55), sharey=True)
    for L, color, marker in LOADS:
        curve(a1, d, L, color, marker, "HarmonicGreedy", "EqualInterval", label=f"load {L}")
        curve(a2, d, L, color, marker, "HarmonicGreedy", "EnergyGreedy")
        if L != "0.9":
            curve(a2, d, L, color, marker, "HarmonicGreedy-noline4", "EnergyGreedy",
                  linestyle=(0, (3, 2)), markerfacecolor="white", markeredgewidth=0.7)
    a1.set_title("over Equal-interval", pad=3)
    a2.set_title("over Energy-greedy", pad=3)
    a1.set_ylabel("lower AoI [%]")
    for ax in (a1, a2):
        ax.set_xscale("log", base=2)
        ax.set_xticks([1, 2, 4, 8, 16])
        ax.set_xticklabels(["1", "2", "4", "8", "16"])
        ax.set_xlim(0.85, 19)
        ax.set_ylim(-3, 66)
        ax.set_yticks([0, 20, 40, 60])
        ax.minorticks_off()
        fs.grid(ax)
        ax.set_xlabel("budget spread (max/min floor)", labelpad=1.5)
    a1.legend(loc="upper left", handlelength=1.8)
    # the dashed curves of the right panel, named where they run
    a2.annotate("dashed: without line 4", (0.03, 0.97), xycoords="axes fraction", va="top",
                fontsize=fs.TICK, color=fs.MUTED)
    fig.subplots_adjust(left=0.12, right=0.995, bottom=0.235, top=0.89, wspace=0.08)
    fs.save(fig, OUT)
    print(f"wrote {os.path.relpath(OUT)}")


if __name__ == "__main__":
    main()
