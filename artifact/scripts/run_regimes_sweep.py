#!/usr/bin/env python3
"""Single-link regime sweep for the journal (Table tab:regimes and the
local-search column): the seven regimes of paper/scripts/run_sweep.py,
every scheduler on ONE code revision (Equal-Interval, Energy-Greedy,
Harmonic-Greedy, Local-Search), 10 seeds, 300 s.

Run from the ns-3 root after building twt-aoi-multista:
    python3 contrib/aoi-twt/journal/scripts/run_regimes_sweep.py [workers] [simTime] [seeds] [regimes] [schedulers]
Writes results_regimes.csv next to this script: one row per
(regime, scheduler, seed) with the measured weighted mean AoI, peak,
awake fraction, measured reset age, the certificate variant that produced
the schedule (practical = the default pipeline; anything else = the
certified fallback fired) and, for the local search, the model costs of
the Harmonic-Greedy start and of the returned schedule.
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
REGIMES = {
    "loose": [],
    "tight": ["--budgetScale=2"],
    "skew": ["--weightSkew=8", "--budgetScale=2"],
    "fading": ["--fading=1", "--budgetScale=2"],
    "fadingskew": ["--fading=1", "--weightSkew=8", "--budgetScale=2"],
    "ubind": ["--weightSkew=8", "--uniformBudget=0.12"],
    "ubindfade": ["--fading=1", "--weightSkew=8", "--uniformBudget=0.12"],
    # the same skew regimes with the heavy weight on the other parity of
    # station ids, so the tightest budgets fall on the heavy stations
    "skewflip": ["--weightSkew=8", "--budgetScale=2", "--weightPhase=1"],
    "fadingskewflip": ["--fading=1", "--weightSkew=8", "--budgetScale=2", "--weightPhase=1"],
    # the conference pipeline without step 3c, for the ablation (run with
    # the scheduler list "HarmonicGreedy")
    "loose-norepair": ["--reinvestSlack=0"],
    "tight-norepair": ["--budgetScale=2", "--reinvestSlack=0"],
    "skew-norepair": ["--weightSkew=8", "--budgetScale=2", "--reinvestSlack=0"],
    "fading-norepair": ["--fading=1", "--budgetScale=2", "--reinvestSlack=0"],
    "fadingskew-norepair": ["--fading=1", "--weightSkew=8", "--budgetScale=2", "--reinvestSlack=0"],
    "ubind-norepair": ["--weightSkew=8", "--uniformBudget=0.12", "--reinvestSlack=0"],
    "ubindfade-norepair": ["--fading=1", "--weightSkew=8", "--uniformBudget=0.12", "--reinvestSlack=0"],
}
MAIN_REGIMES = ["loose", "tight", "skew", "fading", "fadingskew", "ubind", "ubindfade"]
SCHEDULERS = ["EqualInterval", "EnergyGreedy", "HarmonicGreedy", "LocalSearch"]
SUMMARY = re.compile(r"SUMMARY aoi_ms=([\d.]+) peak_ms=([\d.]+) duty=([\d.]+)(?: delta_ms=([\d.]+))?")
CERT = re.compile(r"CERT variant=(\S+) fallback=(\d)")
LS = re.compile(r"LOCALSEARCH hg_cost=([\d.eE+-]+) final_cost=([\d.eE+-]+) winner=(\w+)")


def run_one(regime, sched, seed, sim_time):
    cmd = [BIN, f"--simTime={sim_time}", f"--RngRun={seed}",
           f"--scheduler=ns3::{sched}TwtScheduler"] + REGIMES[regime]
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, env=ENV, timeout=7200).stdout
    except subprocess.TimeoutExpired:
        return [regime, sched, seed] + [None] * 9
    m = SUMMARY.search(out)
    if not m:
        return [regime, sched, seed] + [None] * 9
    c = CERT.search(out)
    l = LS.search(out)
    return [regime, sched, seed, float(m.group(1)), float(m.group(2)), float(m.group(3)),
            float(m.group(4)) if m.group(4) else None,
            c.group(1) if c else "", int(c.group(2)) if c else 0,
            float(l.group(1)) if l else None, float(l.group(2)) if l else None,
            l.group(3) if l else ""]


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 28
    sim_time = sys.argv[2] if len(sys.argv) > 2 else "300"
    seeds = int(sys.argv[3]) if len(sys.argv) > 3 else 10
    regimes = sys.argv[4].split(",") if len(sys.argv) > 4 else MAIN_REGIMES
    scheds = sys.argv[5].split(",") if len(sys.argv) > 5 else SCHEDULERS
    jobs = [(reg, sch, seed) for reg in regimes for sch in scheds for seed in range(1, seeds + 1)]
    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        futures = {ex.submit(run_one, reg, sch, seed, sim_time): (reg, sch, seed) for reg, sch, seed in jobs}
        for i, fut in enumerate(concurrent.futures.as_completed(futures), 1):
            row = fut.result()
            rows.append(row)
            print(f"[{i}/{len(jobs)}] {row}", flush=True)
    rows.sort(key=lambda r: (r[0], r[1], r[2]))
    suffix = "" if len(sys.argv) <= 4 else "_" + "-".join(regimes)
    out = os.path.join(HERE, f"results_regimes{suffix}.csv")
    with open(out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["regime", "scheduler", "seed", "aoi_ms", "peak_ms", "duty", "delta_ms",
                    "variant", "fallback", "hg_cost", "ls_cost", "winner"])
        w.writerows(rows)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
