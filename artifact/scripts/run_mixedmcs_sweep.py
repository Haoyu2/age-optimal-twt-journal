#!/usr/bin/env python3
"""Mixed-modulation decomposition at scale (the "scaling and decomposition"
paragraph): N in {20, 50} stations alternating HeMcs0 / HeMcs7 with 700-byte
updates, weight skew 8, budget scale 2, 200 s, 3 seeds, for Equal-Interval
with compact offsets (the fair naive baseline: no slot padding), Equal-Interval
with uniform slots (the conference layout), Energy-Greedy and Harmonic-Greedy.

Run from the ns-3 root after building twt-aoi-multista:
    python3 contrib/aoi-twt/journal/scripts/run_mixedmcs_sweep.py [workers] [simTime] [seeds]
Writes results_mixedmcs.csv next to this script. With TWT_WAKE_UNIT_US=256
in the environment every scheduler rounds its SPs up to that unit (the
nominal minimum wake duration of the TWT element) and the output is
results_mixedmcs_unit256.csv.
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

ARMS = {
    "EqualInterval-compact": ["--scheduler=ns3::EqualIntervalTwtScheduler", "--compactOffsets=1"],
    "EqualInterval-slots": ["--scheduler=ns3::EqualIntervalTwtScheduler"],
    "EnergyGreedy": ["--scheduler=ns3::EnergyGreedyTwtScheduler"],
    "HarmonicGreedy": ["--scheduler=ns3::HarmonicGreedyTwtScheduler"],
}
NS = [20, 50]
UNIT = os.environ.get("TWT_WAKE_UNIT_US", "")


def run_one(n, arm, seed, sim_time):
    cmd = [BIN, f"--simTime={sim_time}", f"--RngRun={seed}", f"--nStations={n}",
           "--weightSkew=8", "--budgetScale=2", "--mixedMcs=1", "--payload=700"] + ARMS[arm]
    if UNIT:
        cmd.append(f"--wakeDurationUnitUs={UNIT}")
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, env=ENV, timeout=7200).stdout
    except subprocess.TimeoutExpired:
        return [n, arm, seed] + [None] * 5
    m = SUMMARY.search(out)
    if not m:
        return [n, arm, seed] + [None] * 5
    c = CERT.search(out)
    return [n, arm, seed, float(m.group(1)), float(m.group(2)), float(m.group(3)),
            c.group(1) if c else "", int(c.group(2)) if c else 0]


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 16
    sim_time = sys.argv[2] if len(sys.argv) > 2 else "200"
    seeds = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    jobs = [(n, arm, seed) for n in NS for arm in ARMS for seed in range(1, seeds + 1)]
    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        futures = {ex.submit(run_one, n, arm, seed, sim_time): (n, arm, seed) for n, arm, seed in jobs}
        for i, fut in enumerate(concurrent.futures.as_completed(futures), 1):
            row = fut.result()
            rows.append(row)
            print(f"[{i}/{len(jobs)}] {row}", flush=True)
    rows.sort(key=lambda r: (r[0], r[1], r[2]))
    out = os.path.join(HERE, f"results_mixedmcs{'_unit' + UNIT if UNIT else ''}.csv")
    with open(out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["n", "arm", "seed", "aoi_ms", "peak_ms", "duty", "variant", "fallback"])
        w.writerows(rows)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
