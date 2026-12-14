#!/usr/bin/env python3
"""Robustness sweep: twt-aoi-multista under misestimated success
probabilities, clock drift, and legacy contention, with and without the
remedies (re-planning, resync, SP protection).

Run from the ns-3 root after building twt-aoi-multista:
    python3 contrib/aoi-twt/journal/scripts/run_robustness.py [workers] [simTime] [seeds] [cases]
(a case subset writes results_robustness_<cases>.csv)
Writes results_robustness.csv next to this script: one row per
(case, seed) with the weighted mean AoI, the model prediction with the
true and with the measured per-SP success, awake fraction, legacy
throughput (Mb/s) and re-plan count.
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


BIN = find_bin("twt-aoi-multista")
ENV = dict(os.environ, LD_LIBRARY_PATH=os.path.abspath("build/lib"))
COMMON = ["--nStations=10", "--weightSkew=8", "--uniformBudget=0.12"]
FADE = ["--fading=1"]
REPLAN = ["--replanEvery=10", "--estimate=1"]
CHANGE = ["--pChangeAt=40", "--pChangeFactor=1.5", "--statsFrom=40"]
CHANGE_SEL = ["--pChangeAt=40", "--pChangeFactor=5", "--pChangeSet=0,4,8", "--statsFrom=40"]
CASES = {
    # misestimated success probabilities (needs fading, else p = 1)
    "p-oracle": FADE,
    "p-bias-30": FADE + ["--pBias=-0.3"],
    "p-bias+30": FADE + ["--pBias=0.3"],
    "p-bias-30-replan": FADE + ["--pBias=-0.3"] + REPLAN,
    # a channel change the planner was not told about, AoI accounted from the
    # change onwards: at 40 s the loss rates grow by x1.5 on every station
    # (uniform), or by x5 on the three best-channel stations 0, 4, 8
    # (selective); the oracle plans with the post-change rates from the start
    "p-change-stale": FADE + CHANGE,
    "p-change-replan": FADE + CHANGE + REPLAN,
    "p-change-oracle": FADE + CHANGE + ["--pChangeKnown=1"],
    "p-change-sel-stale": FADE + CHANGE_SEL,
    "p-change-sel-replan": FADE + CHANGE_SEL + REPLAN,
    "p-change-sel-oracle": FADE + CHANGE_SEL + ["--pChangeKnown=1"],
    # clock drift
    "drift-0": [],
    "drift-20": ["--clockDriftPpm=20"],
    "drift-100": ["--clockDriftPpm=100"],
    "drift-100-resync1": ["--clockDriftPpm=100", "--resyncEvery=1"],
    "drift-100-resync0.1": ["--clockDriftPpm=100", "--resyncEvery=0.1"],
    # legacy contention
    "legacy-2": ["--legacy=2"],
    "legacy-5": ["--legacy=5"],
    "legacy-2-rtwt": ["--legacy=2", "--rtwt=1"],
    "legacy-5-rtwt": ["--legacy=5", "--rtwt=1"],
}
WEIGHTED = re.compile(r"Weighted mean AoI: ([\d.]+) ms \(predicted ([\d.]+) ms; with measured per-SP success ([\d.]+) ms\)")
SUMMARY = re.compile(r"SUMMARY aoi_ms=([\d.]+) peak_ms=([\d.]+) duty=([\d.]+)(?: delta_ms=([\d.]+))?(?: energy_mJ=[\d.]+)?(?: replans=(\d+))?(?: legacy_mbps=([\d.]+))?")


def run_one(case, seed, sim_time):
    cmd = [BIN, f"--simTime={sim_time}", f"--RngRun={seed}"] + COMMON + CASES[case]
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, env=ENV, timeout=7200).stdout
    except subprocess.TimeoutExpired:
        return [case, seed] + [None] * 8
    w, m = WEIGHTED.search(out), SUMMARY.search(out)
    if not w or not m:
        return [case, seed] + [None] * 8
    return [case, seed, float(w.group(1)), float(w.group(2)), float(w.group(3)), float(m.group(2)),
            float(m.group(3)), int(m.group(5)) if m.group(5) else 0,
            float(m.group(6)) if m.group(6) else 0.0,
            float(m.group(4)) if m.group(4) else 0.0]


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 28
    sim_time = sys.argv[2] if len(sys.argv) > 2 else "120"
    seeds = int(sys.argv[3]) if len(sys.argv) > 3 else 5
    cases = sys.argv[4].split(",") if len(sys.argv) > 4 else list(CASES)
    for c in cases:
        if c not in CASES:
            sys.exit(f"unknown case {c}; known: {', '.join(CASES)}")
    jobs = [(c, s) for c in cases for s in range(1, seeds + 1)]
    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        futures = [ex.submit(run_one, c, s, sim_time) for c, s in jobs]
        for i, f in enumerate(concurrent.futures.as_completed(futures), 1):
            rows.append(f.result())
            print(f"[{i}/{len(jobs)}] {rows[-1]}", flush=True)
    order = {c: i for i, c in enumerate(CASES)}
    rows.sort(key=lambda r: (order[r[0]], r[1]))
    tag = "" if len(sys.argv) <= 4 else "_" + "-".join(cases)
    out = os.path.join(HERE, f"results_robustness{tag}.csv")
    with open(out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["case", "seed", "aoi_ms", "pred_ms", "pred_meas_ms", "peak_ms", "duty", "replans", "legacy_mbps", "delta_ms"])
        w.writerows(rows)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
