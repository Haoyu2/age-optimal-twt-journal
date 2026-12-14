"""Shared look of the article's figures.

Every make_*_fig.py imports this module, so the figures have one typeface
(STIX, a Times design like the body text), one set of sizes and one color
per scheduler. Figures are drawn at their printed size (COL or FULL wide)
and included at that width, so a font size here is the size on the page.

Colors: the neutral baseline is gray; the three chromatic colors were
checked together for color-vision deficiencies (all pairs), and every
series also has its own marker so the figures read in grayscale.
"""

import matplotlib

matplotlib.use("Agg")

COL = 3.5    # one column of the two-column layout, inches
FULL = 7.16  # both columns

GRAY = "#7a7a7a"
LIGHT_GRAY = "#bdbdbd"
ORANGE = "#f47230"
BLUE = "#257de0"
AQUA = "#00b894"
INK = "#191919"
MUTED = "#666666"
GRID = "#e6e6e6"

# scheduler -> (color, marker, line style, label)
SCHED = {
    "EqualInterval": (GRAY, "o", (0, (4, 2)), "Equal-interval"),
    "EnergyGreedy": (ORANGE, "^", (0, (1, 1.5)), "Energy-greedy"),
    "HarmonicGreedy": (BLUE, "s", "-", "Harmonic-Greedy"),
    "LocalSearch": (AQUA, "D", "-", "Local search"),
}
# seven ordered categorical colors for the regime curves (adjacent pairs checked)
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"]
SERIES_MARKERS = ["s", "^", "o", "D", "v", "P", "X"]

T95 = {1: 12.71, 2: 4.30, 3: 3.18, 4: 2.78, 5: 2.57, 6: 2.45, 7: 2.36, 8: 2.31, 9: 2.26, 10: 2.23}

SIZE = 8.0       # axis labels, titles, legend
TICK = 7.5       # tick labels, annotations

matplotlib.rcParams.update({
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "STIXGeneral",
    "mathtext.fontset": "stix",
    "font.size": SIZE,
    "axes.labelsize": SIZE,
    "axes.titlesize": SIZE,
    "legend.fontsize": TICK,
    "xtick.labelsize": TICK,
    "ytick.labelsize": TICK,
    "axes.linewidth": 0.6,
    "axes.edgecolor": INK,
    "axes.labelcolor": INK,
    "text.color": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "xtick.major.pad": 2,
    "ytick.major.pad": 2,
    "axes.labelpad": 2.5,
    "lines.linewidth": 1.2,
    "lines.markersize": 4,
    "errorbar.capsize": 1.8,
    "legend.frameon": False,
    "legend.handlelength": 2.2,
    "legend.labelspacing": 0.3,
    "legend.borderaxespad": 0.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.axisbelow": True,
    "savefig.pad_inches": 0.01,
})

import math  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402,F401


def mean_ci(xs):
    """Mean and 95% Student-t half-width over the per-seed means."""
    m = sum(xs) / len(xs)
    if len(xs) < 2:
        return m, 0.0
    sd = math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) - 1))
    return m, T95.get(len(xs) - 1, 1.96) * sd / math.sqrt(len(xs))


def grid(ax, axis="y"):
    ax.grid(axis=axis, color=GRID, linewidth=0.5)


def save(fig, out):
    fig.savefig(out)
    plt.close(fig)
