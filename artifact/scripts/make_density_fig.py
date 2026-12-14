#!/usr/bin/env python3
"""Density-target sensitivity (results_density.csv from run_density_sweep.py):
per regime, the weighted mean AoI of Harmonic-Greedy at density target
rho* relative to its value at the paper's default 0.9, and how often the
certified fallback fired (earliest-fit failed at that target).

Usage: python3 contrib/aoi-twt/journal/scripts/make_density_fig.py
Writes ../figures/density.pdf and prints the numbers used in the text.
"""

import csv
import os
from collections import defaultdict

import figstyle as fs
from figstyle import plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, os.pardir, "figures", "density.pdf")
# the two mild-weight regimes without fading (loose, tight) do not move with the target (ratio 1 at
# every target, checked below) and share one curve
LABELS = {"loose": "het., mild (both)", "skew": "het., skew",
          "fading": "het., fade+mild", "fadingskew": "het., fade+skew",
          "ubind": "unif., skew", "ubindfade": "unif., fade+skew"}


def main():
    data = defaultdict(lambda: defaultdict(list))   # regime -> target -> [(aoi, duty, fallback)]
    for r in csv.DictReader(open(os.path.join(HERE, "results_density.csv"), newline="")):
        if r["aoi_ms"] in ("", "None"):
            continue
        data[r["regime"]][float(r["target"])].append((float(r["aoi_ms"]), float(r["duty"]), int(r["fallback"])))
    for t in data["tight"]:
        ref = sum(a for a, _, _ in data["tight"][0.9]) / len(data["tight"][0.9])
        assert abs(sum(a for a, _, _ in data["tight"][t]) / len(data["tight"][t]) / ref - 1) < 5e-4
        ref = sum(a for a, _, _ in data["loose"][0.9]) / len(data["loose"][0.9])
        assert abs(sum(a for a, _, _ in data["loose"][t]) / len(data["loose"][t]) / ref - 1) < 5e-4
    fig, ax = plt.subplots(figsize=(fs.COL, 2.1))
    for k, (reg, label) in enumerate(LABELS.items()):
        if reg not in data:
            continue
        ts = sorted(data[reg])
        ref = sum(a for a, _, _ in data[reg][0.9]) / len(data[reg][0.9])
        ys = [sum(a for a, _, _ in data[reg][t]) / len(data[reg][t]) / ref for t in ts]
        fb = [sum(f for _, _, f in data[reg][t]) for t in ts]
        # curves that coincide stay visible: later ones are drawn thinner
        # and with smaller markers on top of the earlier ones
        flat = reg == "loose"   # drawn first, wide and with open markers, so curves on it show
        line, = ax.plot(ts, ys, marker=fs.SERIES_MARKERS[k], markersize=6.5 if flat else 4.2,
                        linewidth=2.4 if flat else 1.2, color=fs.SERIES[k],
                        markerfacecolor="white" if flat else fs.SERIES[k],
                        markeredgecolor=fs.SERIES[k] if flat else "white",
                        markeredgewidth=1.0 if flat else 0.4, label=label, zorder=3 + k)
        for t, y, f in zip(ts, ys, fb):
            if f:
                ax.plot([t], [y], marker="x", markersize=7, color=line.get_color(), linestyle="none")
        best = min(ts, key=lambda t: sum(a for a, _, _ in data[reg][t]) / len(data[reg][t]))
        print(f"{reg:11s} best target {best}  AoI(0.9)/AoI(best) {ref / (sum(a for a, _, _ in data[reg][best]) / len(data[reg][best])):.3f}  "
              f"fallbacks by target {dict(zip(ts, fb))}  "
              f"AoI rel to 0.9 at 0.5/0.8/1.0: {ys[0]:.2f}/{ys[ts.index(0.8)]:.2f}/{ys[-1]:.2f}")
    ax.axvline(0.9, color=fs.MUTED, linewidth=0.7, linestyle=(0, (1, 2)), zorder=1)
    ax.annotate("default", (0.9, 1.205), xytext=(-3, 0), textcoords="offset points", ha="right", va="top",
                fontsize=fs.TICK, color=fs.MUTED)
    ax.set_xlabel(r"density target $\rho^\star$")
    ax.set_ylabel(r"AoI relative to $\rho^\star = 0.9$")
    ax.set_ylim(0.94, 1.22)
    fs.grid(ax)
    fig.legend(*ax.get_legend_handles_labels(), loc="lower center", ncol=3, columnspacing=1.0,
               handlelength=1.8, handletextpad=0.5)
    fig.subplots_adjust(left=0.135, right=0.985, top=0.969, bottom=0.384)
    fs.save(fig, OUT)
    print(f"wrote {os.path.relpath(OUT)}")


if __name__ == "__main__":
    main()
