#!/usr/bin/env python3
"""Energy sweep for the journal extension: the conference Pareto
frontier (weight skew 8, budget scale sweep) re-measured in joules with
WifiRadioEnergyModel, for two sleep-current profiles.

Run from the ns-3 root after building twt-aoi-multista:
    python3 contrib/aoi-twt/journal/scripts/run_energy_sweep.py [workers] [simTime] [seeds]
Writes results_energy.csv next to this script: one row per
(budgetScale, sleepCurrentA, scheduler, seed) with AoI, peak AoI, awake
fraction and mean radio energy per station (mJ).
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
SCHEDULERS = ["EqualInterval", "EnergyGreedy", "HarmonicGreedy"]
BUDGETS = ["0.5", "0.75", "1", "1.5", "2", "3", "4", "6"]
SLEEP = ["0.033", "0.001"]   # ns-3 default radio vs a modern low-power radio
SUMMARY = re.compile(r"SUMMARY aoi_ms=([\d.]+) peak_ms=([\d.]+) duty=([\d.]+)(?: delta_ms=[\d.]+)? energy_mJ=([\d.]+)")


def run_one(budget, sleep, sched, seed, sim_time):
    cmd = [BIN, f"--simTime={sim_time}", f"--RngRun={seed}", f"--scheduler=ns3::{sched}TwtScheduler",
           "--weightSkew=8", f"--budgetScale={budget}", "--energy=1", f"--sleepCurrentA={sleep}"]
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, env=ENV, timeout=7200)
    except subprocess.TimeoutExpired:
        return [budget, sleep, sched, seed] + [None] * 4
    m = SUMMARY.search(out.stdout)
    if not m:
        return [budget, sleep, sched, seed] + [None] * 4
    return [budget, sleep, sched, seed] + [float(x) for x in m.groups()]


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 28
    sim_time = sys.argv[2] if len(sys.argv) > 2 else "300"
    seeds = int(sys.argv[3]) if len(sys.argv) > 3 else 5
    jobs = [(b, sl, s, seed) for b in BUDGETS for sl in SLEEP for s in SCHEDULERS for seed in range(1, seeds + 1)]
    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        futures = [ex.submit(run_one, *j, sim_time) for j in jobs]
        for i, f in enumerate(concurrent.futures.as_completed(futures), 1):
            rows.append(f.result())
            print(f"[{i}/{len(jobs)}] {rows[-1]}", flush=True)
    rows.sort(key=lambda r: (float(r[0]), float(r[1]), r[2], r[3]))
    out = os.path.join(HERE, "results_energy.csv")
    with open(out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["budgetScale", "sleepCurrentA", "scheduler", "seed", "aoi_ms", "peak_ms", "duty", "energy_mJ"])
        w.writerows(rows)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
