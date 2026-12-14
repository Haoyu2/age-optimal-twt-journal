#!/usr/bin/env python3
"""Per-seed spread of the stochastic (fading) results as a strip plot: one
small panel per regime, every seed a dot, the mean a horizontal tick with its
95% confidence half-width, for the single-link fading regimes
(results_regimes.csv, 10 seeds, 300 s, incl. the local search) and the
multi-link fading regimes (results_multilink.csv, 5 seeds, 100 s).

Each panel has its own zoomed y-axis: the seeds of one method lie within
about 1 ms of each other, which bars drawn from zero hide. Methods are named
on the x-axis and also differ by marker, so the figure reads in grayscale.

Usage: python3 contrib/aoi-twt/journal/scripts/make_uncertainty_fig.py
Writes ../figures/uncertainty.pdf.
"""

import csv
import math
import os
from collections import defaultdict

import matplotlib.lines
import matplotlib.ticker

import figstyle as fs
from figstyle import plt

HERE = os.path.dirname(os.path.abspath(__file__))
JOURNAL = os.path.join(HERE, os.pardir)
PAPER_RESULTS = os.path.join(JOURNAL, os.pardir, "paper", "results.csv")
mean_ci = fs.mean_ci


def load_single():
    data = defaultdict(lambda: defaultdict(list))  # regime -> method -> [aoi]
    for r in csv.DictReader(open(os.path.join(HERE, "results_regimes.csv"), newline="")):
        if r["aoi_ms"] not in ("", "None"):
            data[r["regime"]][r["scheduler"]].append(float(r["aoi_ms"]))
    return data


def load_multi():
    data = defaultdict(lambda: defaultdict(list))
    paths = [os.path.join(HERE, "results_multilink.csv")]
    for path in paths:
        if not os.path.exists(path):
            continue
        rows = list(csv.DictReader(open(path, newline="")))
        for reg in {r["regime"] for r in rows}:
            data[reg] = defaultdict(list)  # later files supersede a regime
        for r in rows:
            if r["aoi_ms"] not in ("", "None"):
                data[r["regime"]][r["method"]].append(float(r["aoi_ms"]))
    return data


def panel(ax, data, regime, title, methods):
    """One regime: a column of seed dots per method, mean tick and 95% CI.

    Seeds keep their file order, so a seed sits at the same horizontal
    offset under every method of a panel.
    """
    lo, hi = float("inf"), float("-inf")
    for mi, (key, color, marker, _) in enumerate(methods):
        xs = data.get(regime, {}).get(key, [])
        if not xs:
            continue
        m, h = mean_ci(xs)
        n = len(xs)
        jitter = [0.0] if n == 1 else [(k / (n - 1) - 0.5) * 0.44 for k in range(n)]
        ax.scatter([mi + j for j in jitter], xs, s=13, marker=marker, facecolor=color,
                   edgecolor="white", linewidth=0.35, zorder=3)
        ax.hlines(m, mi - 0.36, mi + 0.36, color=fs.INK, linewidth=0.9, zorder=4)
        ax.vlines(mi, m - h, m + h, color=fs.INK, linewidth=0.9, zorder=4)
        lo, hi = min(lo, min(xs), m - h), max(hi, max(xs), m + h)
    pad = 0.12 * (hi - lo)
    ax.set_ylim(lo - pad, hi + pad)
    ax.set_xlim(-0.6, len(methods) - 0.4)
    ax.set_xticks(range(len(methods)))
    ax.set_xticklabels([label for _, _, _, label in methods], linespacing=0.95)
    ax.tick_params(axis="x", length=0, pad=2)
    ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4))
    ax.set_title(title, pad=3, linespacing=0.95)
    fs.grid(ax)


def main():
    single = load_single()
    multi = load_multi()
    s_methods = [("EqualInterval", fs.GRAY, "o", "EI"),
                 ("EnergyGreedy", fs.ORANGE, "^", "EG"),
                 ("HarmonicGreedy", fs.BLUE, "s", "HG")]
    if any("LocalSearch" in single[r] for r in single):
        s_methods.append(("LocalSearch", fs.AQUA, "D", "LS"))
    m_methods = [("RR-EqualInterval", fs.GRAY, "o", "RR\nEI"),
                 ("LL-EnergyGreedy", fs.ORANGE, "^", "LL\nEG"),
                 ("LL-HarmonicGreedy", fs.SERIES[6], "v", "LL\nHG"),
                 ("RC-HarmonicGreedy", fs.BLUE, "s", "ours")]
    panels = [(single, "fading", "het. budget\nfade+mild", s_methods),
              (single, "fadingskew", "het. budget\nfade+skew", s_methods),
              (single, "ubindfade", "unif. budget\nfade+skew", s_methods),
              (multi, "hetfade", "3 bands\nfading", m_methods),
              (multi, "hetp", "3 bands, fading\nper-link $p$", m_methods),
              (multi, "identfade", "identical links\nfading", m_methods)]
    fig, axes = plt.subplots(1, 6, figsize=(fs.FULL, 1.5))
    for ax, (data, regime, title, methods) in zip(axes, panels):
        panel(ax, data, regime, title, methods)
    axes[0].set_ylabel("weighted mean AoI [ms]")
    fig.subplots_adjust(left=0.06, right=0.998, bottom=0.2, top=0.67, wspace=0.42)
    # group headers over the two halves, with a rule under each
    for first, last, text in ((0, 2, "single link (10 seeds, 300 s)"), (3, 5, "multi-link (5 seeds, 100 s)")):
        x0 = axes[first].get_position().x0
        x1 = axes[last].get_position().x1
        fig.text((x0 + x1) / 2, 0.955, text, ha="center", va="center", fontsize=fs.SIZE, fontweight="bold")
        fig.add_artist(matplotlib.lines.Line2D([x0, x1], [0.895, 0.895], color=fs.MUTED, linewidth=0.5))
    out = os.path.join(JOURNAL, "figures", "uncertainty.pdf")
    fs.save(fig, out)
    print(f"wrote {os.path.relpath(out)}")


if __name__ == "__main__":
    main()
