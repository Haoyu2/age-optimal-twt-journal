#!/usr/bin/env python3
"""Mixed-modulation decomposition figure (main text) from
results_mixedmcs.csv (run_mixedmcs_sweep.py): N in {20, 50}, the two
equal-interval layouts (uniform slots as in the conference paper, compact
offsets), Energy-greedy and Harmonic-Greedy; mean with 95% CI over seeds.

Usage: python3 contrib/aoi-twt/journal/scripts/make_mixedmcs_fig.py
Writes ../figures/mixedmcs.pdf and prints the numbers used in the text.
"""

import csv
import os
from collections import defaultdict

import figstyle as fs
from figstyle import plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, os.pardir, "figures", "mixedmcs.pdf")
ARMS = [("EqualInterval-slots", fs.LIGHT_GRAY, "Equal-interval, uniform slots"),
        ("EqualInterval-compact", fs.GRAY, "Equal-interval, compact"),
        ("EnergyGreedy", fs.ORANGE, "Energy-greedy"),
        ("HarmonicGreedy", fs.BLUE, "Harmonic-Greedy")]
ci95 = fs.mean_ci


def main():
    data = defaultdict(lambda: defaultdict(list))
    for r in csv.DictReader(open(os.path.join(HERE, "results_mixedmcs.csv"), newline="")):
        if r["aoi_ms"] not in ("", "None"):
            data[int(r["n"])][r["arm"]].append(float(r["aoi_ms"]))
    ns = sorted(data)
    width = 0.8 / len(ARMS)
    fig, ax = plt.subplots(figsize=(fs.COL, 1.7))
    for off, (arm, color, label) in enumerate(ARMS):
        ms = [ci95(data[n][arm]) for n in ns]
        xs = [i + (off - (len(ARMS) - 1) / 2) * width for i in range(len(ns))]
        ax.bar(xs, [m for m, _ in ms], width * 0.88, yerr=[h for _, h in ms], color=color, label=label,
               error_kw={"elinewidth": 0.7, "capsize": 1.5, "ecolor": fs.INK})
        for x, (m, h) in zip(xs, ms):
            ax.annotate(f"{m:.1f}", (x, m + h), xytext=(0, 1.5), textcoords="offset points",
                        ha="center", va="bottom", fontsize=fs.TICK)
    for n in ns:
        m = {arm: ci95(data[n][arm])[0] for arm, _, _ in ARMS}
        print(f"N={n}: " + "  ".join(f"{arm} {m[arm]:.2f}" for arm, _, _ in ARMS)
              + f"  | EG vs compact {100 * (1 - m['EnergyGreedy'] / m['EqualInterval-compact']):.1f}%"
              f"  HG vs EG {100 * (1 - m['HarmonicGreedy'] / m['EnergyGreedy']):.1f}%"
              f"  HG vs compact {100 * (1 - m['HarmonicGreedy'] / m['EqualInterval-compact']):.1f}%"
              f"  HG vs slots {100 * (1 - m['HarmonicGreedy'] / m['EqualInterval-slots']):.1f}%"
              f"  slots vs compact {100 * (1 - m['EqualInterval-compact'] / m['EqualInterval-slots']):.1f}%")
    ax.set_xticks(range(len(ns)))
    ax.set_xticklabels([f"$N={n}$" for n in ns])
    ax.tick_params(axis="x", length=0)
    ax.set_ylabel("weighted mean AoI [ms]")
    ax.set_ylim(0, 45)
    fs.grid(ax)
    ax.legend(loc="upper left", handlelength=1.2, handleheight=0.8)
    fig.subplots_adjust(left=0.12, right=0.99, top=0.975, bottom=0.124)
    fs.save(fig, OUT)
    print(f"wrote {os.path.relpath(OUT)}")


if __name__ == "__main__":
    main()
