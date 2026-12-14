#!/usr/bin/env python3
"""Check the earliest-fit threshold of Lemma "gaps" against the scheduler.

Input: candidate dumps of scratch/twt-pack-probe.cc, one file per density
target, e.g.
    ./ns3 run "twt-pack-probe --candidates=1 --attempts=1 --target=0.95 --reinvest=0"
(columns regime,n,seed,station,T_ns,d_ns,ef_placed; --attempts=1 fixes the
SP durations, --reinvest=0 stops after line 3 of Algorithm 1).

For every schedule the threshold d_max <= T_min (1 - U), U = sum d_i/T_i,
is evaluated exactly on the stored integer grid, and compared with what
earliest-fit did (ef_placed < n is a packing failure). The lemma says a
schedule that meets the threshold is always placed; the script exits with
an error if one is not.

Usage: threshold_check.py [--out summary.csv] dump.csv [dump.csv ...]
(--out writes one row per schedule: dump,regime,n,seed,gamma,U,
threshold_met,ef_failed)
"""

import csv
import sys
from collections import defaultdict
from fractions import Fraction


SUMMARY = []


def check(path):
    inst = defaultdict(list)
    for r in csv.DictReader(open(path, newline="")):
        inst[(r["regime"], int(r["n"]), int(r["seed"]))].append(
            (int(r["T_ns"]), int(r["d_ns"]), int(r["ef_placed"])))
    holds = fails = bad = 0
    fail_n = defaultdict(int)
    margins = []
    for (reg, n, seed), rows in inst.items():
        assert len(rows) == n
        u = sum(Fraction(d, t) for t, d, _ in rows)
        gamma = Fraction(max(d for _, d, _ in rows), min(t for t, _, _ in rows))
        ok = gamma + u <= 1
        failed = rows[0][2] < n
        holds += ok
        fails += failed
        SUMMARY.append((path.rsplit("/", 1)[-1], reg, n, seed, f"{float(gamma):.6f}",
                        f"{float(u):.6f}", int(ok), int(failed)))
        if failed:
            fail_n[n] += 1
            margins.append((float(gamma), float(1 - u)))
        if ok and failed:
            bad += 1
            print(f"  VIOLATION {path}: {reg} n={n} seed={seed}")
    return len(inst), holds, fails, bad, dict(fail_n), margins


def main():
    total = [0, 0, 0, 0]
    all_n = defaultdict(int)
    all_m = []
    args = sys.argv[1:]
    out = None
    if args and args[0] == "--out":
        out, args = args[1], args[2:]
    for path in args:
        runs, holds, fails, bad, fail_n, margins = check(path)
        print(f"{path}: {runs} schedules, threshold holds in {holds}, "
              f"earliest-fit failures {fails} {fail_n}, failures with the threshold met {bad}")
        for i, v in enumerate((runs, holds, fails, bad)):
            total[i] += v
        for k, v in fail_n.items():
            all_n[k] += v
        all_m += margins
    print(f"TOTAL: {total[0]} schedules, threshold holds in {total[1]}, "
          f"earliest-fit failures {total[2]} {dict(all_n)}, failures with the threshold met {total[3]}")
    if all_m:
        print(f"failed schedules: gamma {min(g for g, _ in all_m):.2f}-{max(g for g, _ in all_m):.2f} "
              f"against 1 - U {min(s for _, s in all_m):.2f}-{max(s for _, s in all_m):.2f}")
    if out:
        with open(out, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["dump", "regime", "n", "seed", "gamma", "U", "threshold_met", "ef_failed"])
            w.writerows(SUMMARY)
        print("wrote", out)
    return 1 if total[3] else 0


if __name__ == "__main__":
    sys.exit(main())
