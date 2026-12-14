#!/usr/bin/env python3
"""The two main-text figures carried over from the conference version, in
the article's figure style:

  validation.pdf  measured time-average AoI of one station against the
                  renewal model, by per-SP loss probability; conference
                  data ../paper/valgrid.csv (single station, no scheduler)
  scaling.pdf     weighted mean AoI against the number of stations for the
                  three schedulers; results_scaling.csv, re-run with the
                  scheduler of this article (run_scaling_sweep.py)

Usage: python3 contrib/aoi-twt/journal/scripts/make_carried_figs.py
Writes ../figures/validation.pdf and ../figures/scaling.pdf.
"""

import csv
import os
from collections import defaultdict

import figstyle as fs
from figstyle import plt

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.join(HERE, os.pardir, os.pardir, "paper")
FIGS = os.path.join(HERE, os.pardir, "figures")


def validation():
    pts = defaultdict(lambda: ([], []))  # e -> (measured, predicted)
    for row in csv.DictReader(open(os.path.join(PAPER, "valgrid.csv"), newline="")):
        if row["measured_ms"] in ("None", ""):
            continue
        pts[float(row["e"])][0].append(float(row["measured_ms"]))
        pts[float(row["e"])][1].append(float(row["predicted_ms"]))
    es = sorted(pts)
    meas = [fs.mean_ci(pts[e][0]) for e in es]
    pred = [sum(pts[e][1]) / len(pts[e][1]) for e in es]
    fig, ax = plt.subplots(figsize=(fs.COL, 1.7))
    ax.plot(es, pred, color=fs.INK, linewidth=1.0, linestyle=(0, (4, 2)),
            label=r"model: $\delta + T(1/p - 1/2)$")
    ax.errorbar(es, [m for m, _ in meas], yerr=[h for _, h in meas], linestyle="none", marker="s",
                color=fs.BLUE, markeredgecolor="white", markeredgewidth=0.4, markersize=4.5,
                label="measured (ns-3), 95% CI", zorder=3)
    ax.set_xlabel("per-SP loss probability $e$ ($p = 1 - e$)")
    ax.set_ylabel("time-average AoI [ms]")
    fs.grid(ax)
    ax.legend(loc="upper left")
    fig.subplots_adjust(left=0.13, right=0.985, top=0.975, bottom=0.222)
    out = os.path.join(FIGS, "validation.pdf")
    fs.save(fig, out)
    print(f"wrote {os.path.relpath(out)}")


def scaling():
    data = defaultdict(lambda: defaultdict(list))
    for row in csv.DictReader(open(os.path.join(HERE, "results_scaling.csv"), newline="")):
        if row["aoi_ms"] in ("None", ""):
            continue
        data[row["scheduler"]][int(row["n"])].append(float(row["aoi_ms"]))
    fig, ax = plt.subplots(figsize=(fs.COL, 1.7))
    # Equal-interval and Energy-greedy coincide from N = 20 on. The curves
    # are drawn from the widest to the thinnest, with open markers of
    # decreasing size, so that both stay visible where they overlap.
    look = {"EqualInterval": (2.8, 6.6), "EnergyGreedy": (1.7, 5.0), "HarmonicGreedy": (0.9, 3.0)}
    for z, sched in enumerate(("EqualInterval", "EnergyGreedy", "HarmonicGreedy")):
        if sched not in data:
            continue
        color, marker, _, label = fs.SCHED[sched]
        width, size = look[sched]
        ns = sorted(data[sched])
        ms = [fs.mean_ci(data[sched][n]) for n in ns]
        solid = sched == "HarmonicGreedy"
        ax.errorbar(ns, [m for m, _ in ms], yerr=[h for _, h in ms], color=color, marker=marker,
                    linewidth=width, markersize=size, markerfacecolor=color if solid else "white",
                    markeredgewidth=0.9, label=label, zorder=3 + z)
        for n, (m, _) in zip(ns, ms):
            print(f"{sched} N={n}: {m:.2f}")
    ax.set_xlabel("number of stations $N$")
    ax.set_ylabel("weighted mean AoI [ms]")
    ax.set_xticks([10, 20, 30, 40, 50])
    ax.set_ylim(0, 85)
    fs.grid(ax)
    ax.legend(loc="upper left")
    fig.subplots_adjust(left=0.115, right=0.985, top=0.975, bottom=0.222)
    out = os.path.join(FIGS, "scaling.pdf")
    fs.save(fig, out)
    print(f"wrote {os.path.relpath(out)}")


if __name__ == "__main__":
    validation()
    scaling()
