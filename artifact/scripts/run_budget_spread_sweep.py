#!/usr/bin/env python3
"""Budget-spread experiment (packet level): how the gain of Harmonic-Greedy
depends on how far apart the stations' energy floors are.

Study "spread": 30 stations, weights alternating 1 and 8, floors spread
geometrically over B in {1, 1.75, 2, 4, 8, 16} (max/min) at three loads
L in {0.9, 1.2, 1.8} (the schedule density if every station sat on its
floor), 5 alignments of floors with stations (popSeed), for Equal-Interval,
Energy-Greedy and Harmonic-Greedy. No fading, so each run is deterministic
and the "seeds" are the alignments.

Study "weights": uniform floors (B = 1) at L = 1.8, weights spread over
W in {2, 4, 8, 16, 64} either on two levels (1 and W) or geometrically
(1 ... W), same three schedulers.

Run from the ns-3 root after building twt-aoi-multista:
    python3 contrib/aoi-twt/journal/scripts/run_budget_spread_sweep.py [workers] [simTime] [seeds] [shard/of | arms]
With a shard "i/k" only every k-th job (offset i) runs and the output goes
to results_budget_spread.part<i>.csv; with a comma-separated list of arms
only those run, into results_budget_spread.part-arms.csv. Concatenate the
parts afterwards. The spread study also runs Harmonic-Greedy without line 4.
Writes results_budget_spread.csv next to this script.
"""

import concurrent.futures
import csv
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from run_regimes_sweep import BIN, ENV, SUMMARY, CERT  # noqa: E402

N = 30
# arm -> scheduler type and extra options; the last arm is Harmonic-Greedy
# without line 4 (no slack reinvestment), which Energy-greedy does not have
# either, so the pair isolates the weighted relaxation
ARMS = {
    "EqualInterval": ("EqualInterval", []),
    "EnergyGreedy": ("EnergyGreedy", []),
    "HarmonicGreedy": ("HarmonicGreedy", []),
    "HarmonicGreedy-noline4": ("HarmonicGreedy", ["--reinvestSlack=0"]),
}
SCHEDULERS = ["EqualInterval", "EnergyGreedy", "HarmonicGreedy"]
SPREADS = [1, 1.75, 2, 4, 8, 16]
LOADS = [0.9, 1.2, 1.8]
WEIGHTS = [2, 4, 8, 16, 64]
HEADER = ["study", "shape", "B", "W", "L", "scheduler", "seed", "aoi_ms", "peak_ms", "duty",
          "variant", "fallback"]


def jobs(seeds):
    out = []
    for L in LOADS:
        for B in SPREADS:
            for seed in range(1, seeds + 1):
                for sched in list(ARMS):
                    out.append(("spread", "two", B, 8, L, sched, seed))
    for shape in ("two", "geo"):
        for W in WEIGHTS:
            for sched in SCHEDULERS:
                out.append(("weights", shape, 1, W, 1.8, sched, 1))
    return out


def run_one(job, sim_time):
    study, shape, B, W, L, sched, seed = job
    cmd = [BIN, f"--simTime={sim_time}", "--RngRun=1", f"--nStations={N}",
           f"--scheduler=ns3::{ARMS[sched][0]}TwtScheduler", *ARMS[sched][1], f"--weightSkew={W}",
           f"--weightGeo={1 if shape == 'geo' else 0}", f"--budgetSpread={B}", f"--load={L}",
           f"--popSeed={seed}"]
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, env=ENV, timeout=14400).stdout
    except subprocess.TimeoutExpired:
        return list(job) + [None] * 5
    m = SUMMARY.search(out)
    if not m:
        return list(job) + [None] * 5
    c = CERT.search(out)
    return list(job) + [float(m.group(1)), float(m.group(2)), float(m.group(3)),
                        c.group(1) if c else "", int(c.group(2)) if c else 0]


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 16
    sim_time = sys.argv[2] if len(sys.argv) > 2 else "300"
    seeds = int(sys.argv[3]) if len(sys.argv) > 3 else 5
    todo = jobs(seeds)
    name = "results_budget_spread.csv"
    if len(sys.argv) > 4 and "/" in sys.argv[4]:
        i, k = (int(x) for x in sys.argv[4].split("/"))
        todo = todo[i::k]
        name = f"results_budget_spread.part{i}.csv"
    elif len(sys.argv) > 4:  # a comma-separated list of arms to (re)run
        arms = sys.argv[4].split(",")
        todo = [job for job in todo if job[5] in arms]
        name = "results_budget_spread.part-arms.csv"
    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        futures = [ex.submit(run_one, job, sim_time) for job in todo]
        for n, fut in enumerate(concurrent.futures.as_completed(futures), 1):
            row = fut.result()
            rows.append(row)
            print(f"[{n}/{len(todo)}] {row}", flush=True)
    rows.sort(key=lambda r: (r[0], r[1], r[4], r[2], r[3], r[6], r[5]))
    out = os.path.join(HERE, name)
    with open(out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(HEADER)
        w.writerows(rows)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
