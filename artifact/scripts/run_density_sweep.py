#!/usr/bin/env python3
"""Density-target sensitivity sweep: Harmonic-Greedy at rho* in
{0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95, 1.0} on the seven single-link
regimes, 3 seeds, 300 s. Reports the measured age, the awake fraction and
which candidate produced the schedule (the default pipeline, or the
certified fallback of Algorithm 1 line 6 when earliest-fit failed).

Run from the ns-3 root after building twt-aoi-multista:
    python3 contrib/aoi-twt/journal/scripts/run_density_sweep.py [workers] [simTime] [seeds]
Writes results_density.csv next to this script.
"""

import concurrent.futures
import csv
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from run_regimes_sweep import BIN, ENV, REGIMES, SUMMARY, CERT  # noqa: E402

TARGETS = ["0.5", "0.6", "0.7", "0.8", "0.85", "0.9", "0.95", "1.0"]


def run_one(regime, target, seed, sim_time):
    cmd = [BIN, f"--simTime={sim_time}", f"--RngRun={seed}",
           "--scheduler=ns3::HarmonicGreedyTwtScheduler", f"--densityTarget={target}"] + REGIMES[regime]
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, env=ENV, timeout=7200).stdout
    except subprocess.TimeoutExpired:
        return [regime, target, seed] + [None] * 6
    m = SUMMARY.search(out)
    if not m:
        return [regime, target, seed] + [None] * 6
    c = CERT.search(out)
    return [regime, float(target), seed, float(m.group(1)), float(m.group(2)), float(m.group(3)),
            float(m.group(4)) if m.group(4) else None,
            c.group(1) if c else "", int(c.group(2)) if c else 0]


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 28
    sim_time = sys.argv[2] if len(sys.argv) > 2 else "300"
    seeds = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    jobs = [(reg, t, seed) for reg in REGIMES for t in TARGETS for seed in range(1, seeds + 1)]
    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        futures = {ex.submit(run_one, reg, t, seed, sim_time): (reg, t, seed) for reg, t, seed in jobs}
        for i, fut in enumerate(concurrent.futures.as_completed(futures), 1):
            row = fut.result()
            rows.append(row)
            print(f"[{i}/{len(jobs)}] {row}", flush=True)
    rows.sort(key=lambda r: (r[0], r[1], r[2]))
    out = os.path.join(HERE, "results_density.csv")
    with open(out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["regime", "target", "seed", "aoi_ms", "peak_ms", "duty", "delta_ms", "variant", "fallback"])
        w.writerows(rows)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
