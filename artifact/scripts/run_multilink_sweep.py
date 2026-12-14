#!/usr/bin/env python3
"""Multi-link experiment sweep for the journal extension.

Run from the ns-3 root after building the twt-aoi-multilink example
(optimized profile on the VM):
    python3 contrib/aoi-twt/journal/scripts/run_multilink_sweep.py [workers] [simTime] [seeds] [regimes]
regimes: comma-separated subset of the regime names (default: all); with a
subset the output is results_multilink_<regimes>.csv, otherwise
results_multilink.csv next to this script -- one row per
(regime, method, seed) with the weighted mean AoI, mean peak AoI, mean
awake radio fraction, the a posteriori certificate ratio and the dual
bound (weighted, ms). With TWT_WAKE_UNIT_US=256 in the environment every
scheduler rounds its SPs up to that unit (the nominal minimum wake duration
of the TWT element) and "_unit256" is appended to the output name.

Methods (assignment rule x per-link scheduler):
    RoundRobin/EqualInterval   link-blind naive baseline
    LeastLoaded/EnergyGreedy   link-aware energy-first baseline (TASPER-style)
    LeastLoaded/HarmonicGreedy ablation: AoI-aware per link, cost-blind assignment
    ReducedCost/HarmonicGreedy ours (Multi-Link Harmonic-Greedy)
Regimes: heterogeneous bands (2.4/5/6 GHz at EhtMcs0/3/7) vs identical
links, with and without per-SP block fading, at a uniform binding budget
(assignment and AoI weighting both matter) and at loose budgets (floors
pin the periods: everything should tie).
"""

import concurrent.futures
import csv
import glob
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def find_bin(name):
    hits = sorted(glob.glob(f"build/contrib/aoi-twt/examples/ns3.48-{name}-*"))
    if not hits:
        sys.exit(f"binary for '{name}' not found; build with --enable-examples")
    return "./" + hits[0]


BIN = find_bin("twt-aoi-multilink")
ENV = dict(os.environ, LD_LIBRARY_PATH=os.path.abspath("build/lib"))

METHODS = {
    "RR-EqualInterval": ["--assignment=RoundRobin", "--linkScheduler=ns3::EqualIntervalTwtScheduler"],
    "LL-EnergyGreedy": ["--assignment=LeastLoaded", "--linkScheduler=ns3::EnergyGreedyTwtScheduler"],
    "LL-HarmonicGreedy": ["--assignment=LeastLoaded", "--linkScheduler=ns3::HarmonicGreedyTwtScheduler"],
    "RC-HarmonicGreedy": ["--assignment=ReducedCost", "--linkScheduler=ns3::HarmonicGreedyTwtScheduler"],
}

# 700-byte updates and a 0.5 ms wake overhead (as the conference mixed-MCS
# experiment) so that the bands differ: SP durations 1.35 / 0.86 / 0.77 ms.
COMMON = ["--nLinks=3", "--nStations=36", "--weightSkew=8", "--payload=700", "--wakeOverheadUs=500"]
REGIMES = {
    "het": COMMON + ["--uniformBudget=0.1"],
    "hetfade": COMMON + ["--uniformBudget=0.1", "--fading=1"],
    "ident": COMMON + ["--uniformBudget=0.1", "--identicalLinks=1"],
    "identfade": COMMON + ["--uniformBudget=0.1", "--identicalLinks=1", "--fading=1"],
    "loose": COMMON + ["--budgetScale=1"],
    # per-link success diversity: the 2.4 GHz link is the most reliable and
    # the 6 GHz link the least (loss x 0.5 / x 1 / x 1.5 on links 0 / 1 / 2)
    "hetp": COMMON + ["--uniformBudget=0.1", "--fading=1", "--linkLossSpread=0.5"],
}

UNIT = os.environ.get("TWT_WAKE_UNIT_US", "")

SUMMARY = re.compile(r"SUMMARY aoi_ms=([\d.]+) peak_ms=([\d.]+) duty=([\d.]+) ratio=([\d.]+) dual_ms=([\d.]+)")


def run_one(regime, method, seed, sim_time):
    cmd = [BIN, f"--simTime={sim_time}", f"--RngRun={seed}"] + REGIMES[regime] + METHODS[method]
    if UNIT:
        cmd.append(f"--wakeDurationUnitUs={UNIT}")
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, env=ENV, timeout=7200)
    except subprocess.TimeoutExpired:
        return [regime, method, seed] + [None] * 5
    m = SUMMARY.search(out.stdout)
    if not m:
        # e.g. "Not all stations were scheduled" for a link-blind assignment
        return [regime, method, seed] + [None] * 5
    return [regime, method, seed] + [float(x) for x in m.groups()]


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 28
    sim_time = sys.argv[2] if len(sys.argv) > 2 else "300"
    seeds = int(sys.argv[3]) if len(sys.argv) > 3 else 10
    regimes = sys.argv[4].split(",") if len(sys.argv) > 4 else list(REGIMES)
    for reg in regimes:
        if reg not in REGIMES:
            sys.exit(f"unknown regime {reg}; known: {', '.join(REGIMES)}")
    jobs = [(reg, met, seed) for reg in regimes for met in METHODS for seed in range(1, seeds + 1)]
    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        futures = [ex.submit(run_one, reg, met, seed, sim_time) for reg, met, seed in jobs]
        for i, f in enumerate(concurrent.futures.as_completed(futures), 1):
            rows.append(f.result())
            print(f"[{i}/{len(jobs)}] {rows[-1]}", flush=True)
    rows.sort(key=lambda r: (r[0], r[1], r[2]))
    tag = "" if len(sys.argv) <= 4 else "_" + "-".join(regimes)
    if UNIT:
        tag += "_unit" + UNIT
    out = os.path.join(HERE, f"results_multilink{tag}.csv")
    with open(out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["regime", "method", "seed", "aoi_ms", "peak_ms", "duty", "ratio", "dual_ms"])
        w.writerows(rows)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
