#!/usr/bin/env python3
"""Fig. regimes of the journal: weighted mean AoI by regime from
results_regimes.csv (10 seeds, 300 s, four schedulers incl. the local
search), mean with 95% CI.

Usage: python3 contrib/aoi-twt/journal/scripts/make_regimes_fig.py
Writes ../figures/regimes.pdf.
"""

import csv
import math
import os
from collections import defaultdict

import matplotlib

matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, os.pardir, "figures", "regimes.pdf")
T95 = {1: 12.71, 2: 4.30, 3: 3.18, 4: 2.78, 5: 2.57, 6: 2.45, 7: 2.36, 8: 2.31, 9: 2.26, 10: 2.23}


def ci95(xs):
    m = sum(xs) / len(xs)
    if len(xs) < 2:
        return m, 0.0
    sd = math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) - 1))
    return m, T95.get(len(xs) - 1, 1.96) * sd / math.sqrt(len(xs))


def main():
    data = defaultdict(lambda: defaultdict(list))
    for r in csv.DictReader(open(os.path.join(HERE, "results_regimes.csv"), newline="")):
        if r["aoi_ms"] not in ("", "None"):
            data[r["regime"]][r["scheduler"]].append(float(r["aoi_ms"]))
    regimes = ["skew", "fadingskew", "ubind", "ubindfade"]
    labels = ["het-budget\nskew", "het-budget\nfade+skew", "uniform\nskew", "uniform\nfade+skew"]
    scheds = [("EqualInterval", "tab:gray", "Equal-interval"),
              ("EnergyGreedy", "tab:orange", "Energy-greedy"),
              ("HarmonicGreedy", "tab:blue", "Harmonic-Greedy"),
              ("LocalSearch", "tab:green", "Local search")]
    width = 0.8 / len(scheds)
    fig, ax = plt.subplots(figsize=(4.6, 2.15))
    for off, (sched, color, label) in enumerate(scheds):
        ms = [ci95(data[r][sched]) for r in regimes]
        ax.bar([i + (off - (len(scheds) - 1) / 2) * width for i in range(len(regimes))],
               [m for m, _ in ms], width * 0.95, yerr=[h for _, h in ms], color=color,
               label=label, capsize=2)
    ax.set_xticks(range(len(regimes)))
    ax.set_xticklabels(labels, fontsize=7)
    ax.set_ylabel("weighted mean AoI [ms]")
    ax.set_ylim(top=ax.get_ylim()[1] * 1.3)
    ax.legend(frameon=False, fontsize=7, ncol=2, loc="upper center", columnspacing=1.2, handletextpad=0.5)
    ax.grid(axis="y", alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT)
    print(f"wrote {os.path.relpath(OUT)}")


if __name__ == "__main__":
    main()
