#!/usr/bin/env python3
"""AoI-energy frontier of the budget sweep (results_energy.csv from
run_energy_sweep.py): weighted mean AoI against the mean awake fraction,
one curve per scheduler over the budget scales 0.5x to 6x (the sleep
current does not affect either axis, so the two sleep-current rows of a seed
count once).

Usage: python3 contrib/aoi-twt/journal/scripts/make_pareto_fig.py
Writes ../figures/pareto.pdf.
"""

import csv
import os
from collections import defaultdict

import figstyle as fs
from figstyle import plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, os.pardir, "figures", "pareto.pdf")
ORDER = ["EqualInterval", "EnergyGreedy", "HarmonicGreedy"]
ci95 = fs.mean_ci   # mean and 95% Student-t half-width, as in every table


def main():
    # sched -> scale -> seed -> (aoi, duty): the two sleep-current rows of a
    # seed are the same run on both axes and count once
    seeds = defaultdict(lambda: defaultdict(dict))
    for r in csv.DictReader(open(os.path.join(HERE, "results_energy.csv"), newline="")):
        if r["aoi_ms"] in ("", "None"):
            continue
        seeds[r["scheduler"]][float(r["budgetScale"])][r["seed"]] = (float(r["aoi_ms"]), float(r["duty"]))
    pts = {s: {b: list(v.values()) for b, v in by.items()} for s, by in seeds.items()}
    fig, ax = plt.subplots(figsize=(fs.COL, 1.8))
    for sched in ORDER:
        color, marker, dash, label = fs.SCHED[sched]
        scales = sorted(pts[sched])
        duty = [sum(d for _, d in pts[sched][b]) / len(pts[sched][b]) for b in scales]
        stats = [ci95([a for a, _ in pts[sched][b]]) for b in scales]
        # Energy-greedy coincides with one of the other two at every budget:
        # open markers on a dotted line keep it visible on top of them
        open_marker = sched == "EnergyGreedy"
        ax.errorbar(duty, [m for m, _ in stats], yerr=[h for _, h in stats], color=color, marker=marker,
                    linestyle=dash, label=label, markersize=5.5 if open_marker else 4,
                    markerfacecolor="none" if open_marker else color, markeredgewidth=0.9,
                    zorder=4 if open_marker else 3)
        if sched == "HarmonicGreedy":
            # budget scale of each point; scales whose points coincide share a label
            groups = []
            for b, x, (m, _) in zip(scales, duty, stats):
                if groups and abs(x - groups[-1][1]) < 0.004 and abs(m - groups[-1][2]) < 1.5:
                    groups[-1][0].append(b)
                else:
                    groups.append([[b], x, m])
            for k, (bs, x, m) in enumerate(groups):
                text = f"{bs[0]:g}" if len(bs) == 1 else f"{bs[0]:g}\u2013{bs[-1]:g}"
                last = k == len(groups) - 1   # the last label goes below its point, clear of the one before
                ax.annotate(text + r"$\times$", (x, m), textcoords="offset points",
                            xytext=(0, -6) if last else (-4, -4), ha="center" if last else "right",
                            va="top", fontsize=fs.TICK, color=fs.MUTED)
    ax.set_xlabel("mean awake fraction")
    ax.set_ylabel("weighted mean AoI [ms]")
    ax.set_xlim(0.01, 0.105)
    ax.set_ylim(0, 82)
    fs.grid(ax, "both")
    ax.legend(loc="upper right")
    fig.subplots_adjust(left=0.115, right=0.985, top=0.975, bottom=0.211)
    fs.save(fig, OUT)
    print(f"wrote {os.path.relpath(OUT)}")


if __name__ == "__main__":
    main()
