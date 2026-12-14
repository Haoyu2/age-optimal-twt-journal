#!/usr/bin/env python3
"""Sweep the random-arrival validation example over (policy, p, lambda T)
and tabulate measured vs predicted mean AoI and awake fraction.

Usage (from the ns-3 root, after building twt-aoi-random-arrivals):
    python3 contrib/aoi-twt/journal/scripts/run_random_arrivals.py [simTime] [jobs] [seeds] [lamT list]
Writes random_arrivals.csv (or random_arrivals_long.csv when a lamT list is
given, meant for the long sparse-arrival runs) next to this script, one
row per (policy, p, lamT, seed), with the measured and predicted mean AoI,
the fresh-delivery peak AoI (measured, predicted) and the awake fraction.
"""

import csv
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
T = 0.1  # wake interval (s)


def run(policy, p, lamT, sim_time, seed):
    lam = lamT / T
    args = (f"twt-aoi-random-arrivals --lambda={lam} --whenNew={1 if policy == 'whennew' else 0} "
            f"--errorRate={1 - p:.3f} --simTime={sim_time} --csv=1 --RngRun={seed}")
    out = subprocess.run(["./ns3", "run", args, "--no-build"], capture_output=True, text=True)
    for line in out.stdout.splitlines():
        if line.startswith(("always,", "whennew,")):
            return line
    raise RuntimeError(out.stdout[-500:] + out.stderr[-500:])


def main():
    sim_time = float(sys.argv[1]) if len(sys.argv) > 1 else 600
    jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    seeds = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    lam_ts = [float(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 else [0.1, 0.5, 1.0, 2.0, 5.0]
    out_name = "random_arrivals_long.csv" if len(sys.argv) > 4 else "random_arrivals.csv"
    grid = [(pol, p, lamT, seed) for pol in ("always", "whennew") for p in (1.0, 0.6)
            for lamT in lam_ts for seed in range(1, seeds + 1)]
    with ThreadPoolExecutor(max_workers=jobs) as ex:
        lines = list(ex.map(lambda g: run(g[0], g[1], g[2], sim_time, g[3]), grid))
    fields = ["policy", "lambda", "T", "p", "measured", "predicted", "delta", "awake", "awake_pred",
              "arrivals", "enqueued", "fresh", "peak", "peak_pred"]
    rows = []
    for (pol, p, lamT, seed), l in zip(grid, lines):
        r = dict(zip(fields, l.split(",")))
        r["seed"] = seed
        rows.append(r)
    with open(os.path.join(HERE, out_name), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields + ["seed"], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{'policy':8s} {'p':>4s} {'lamT':>5s} {'seed':>4s} | {'AoI meas':>9s} {'pred':>8s} {'err%':>5s} | "
          f"{'peak':>8s} {'pred':>8s} | {'awake':>6s} {'pred':>6s}")
    worst = 0.0
    for r in rows:
        m, pr = float(r['measured']), float(r['predicted'])
        err = 100 * abs(m - pr) / pr
        worst = max(worst, err)
        print(f"{r['policy']:8s} {float(r['p']):4.1f} {float(r['lambda']) * T:5.1f} {r['seed']:4d} | "
              f"{1e3 * m:9.2f} {1e3 * pr:8.2f} {err:5.2f} | {1e3 * float(r['peak']):8.2f} "
              f"{1e3 * float(r['peak_pred']):8.2f} | {float(r['awake']):6.3f} {float(r['awake_pred']):6.3f}")
    print(f"worst AoI error: {worst:.2f}%")


if __name__ == "__main__":
    main()
