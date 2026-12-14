#!/usr/bin/env python3
"""Scaling with the number of stations (main-text figure fig:scaling and
the "scaling and decomposition" paragraph): N in {10, 20, 30, 40, 50}
stations, weight skew 8, heterogeneous budgets (budget scale 2), 200 s,
3 seeds, for Equal-Interval, Energy-Greedy and Harmonic-Greedy with the
scheduler of this article. Replaces the conference file ../paper/scaling.csv,
which came from the scheduler without line 4.

Besides the weighted mean AoI each row keeps what the text says about these
runs: the predicted weighted mean AoI, the largest per-station relative
error of the prediction, the largest excess of a measured awake fraction
over its budget, and the variant / fallback of the certified chain.

Run from the ns-3 root after building twt-aoi-multista:
    python3 contrib/aoi-twt/journal/scripts/run_scaling_sweep.py [workers] [simTime] [seeds]
Writes results_scaling.csv next to this script.
"""

import concurrent.futures
import csv
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from run_regimes_sweep import BIN, ENV, SUMMARY, CERT  # noqa: E402

SCHEDULERS = ["EqualInterval", "EnergyGreedy", "HarmonicGreedy"]
NS = [10, 20, 30, 40, 50]
PRED = re.compile(r"Weighted mean AoI: [\d.]+ ms \(predicted ([\d.]+) ms")
# sta, w, rx, AoI, pred, pSucc, pred@p, duty, budget
ROW = re.compile(r"^\s*(\d+)\s+[\d.]+\s+\d+\s+([\d.]+)\s+([\d.]+)\s+[\d.]+\s+[\d.]+\s+([\d.]+)\s+([\d.]+)\s*$", re.M)
FIELDS = ["n", "scheduler", "seed", "aoi_ms", "peak_ms", "duty", "pred_ms", "max_sta_err_pct",
          "max_duty_excess", "variant", "fallback"]


def run_one(n, sched, seed, sim_time):
    cmd = [BIN, f"--simTime={sim_time}", f"--RngRun={seed}", f"--nStations={n}",
           "--weightSkew=8", "--budgetScale=2", f"--scheduler=ns3::{sched}TwtScheduler"]
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, env=ENV, timeout=7200).stdout
    except subprocess.TimeoutExpired:
        return [n, sched, seed] + [None] * 8
    m = SUMMARY.search(out)
    rows = ROW.findall(out)
    if not m or len(rows) != n:
        return [n, sched, seed] + [None] * 8
    p = PRED.search(out)
    c = CERT.search(out)
    err = max(abs(float(a) - float(q)) / float(q) for _, a, q, _, _ in rows)
    excess = max(float(d) - float(b) for _, _, _, d, b in rows)
    return [n, sched, seed, float(m.group(1)), float(m.group(2)), float(m.group(3)),
            float(p.group(1)) if p else None, round(100 * err, 3), round(excess, 5),
            c.group(1) if c else "", int(c.group(2)) if c else 0]


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 16
    sim_time = sys.argv[2] if len(sys.argv) > 2 else "200"
    seeds = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    jobs = [(n, s, seed) for n in NS for s in SCHEDULERS for seed in range(1, seeds + 1)]
    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(run_one, n, s, seed, sim_time) for n, s, seed in jobs]
        for k, fut in enumerate(concurrent.futures.as_completed(futs), 1):
            rows.append(fut.result())
            print(f"[{k}/{len(jobs)}] {rows[-1]}", flush=True)
    rows.sort(key=lambda r: (r[0], SCHEDULERS.index(r[1]), r[2]))
    out = os.path.join(HERE, "results_scaling.csv")
    with open(out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(FIELDS)
        w.writerows(rows)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
