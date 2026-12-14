#!/usr/bin/env python3
"""Cross-check the earliest-fit packing certificate against the real C++
scheduler (HarmonicGreedyTwtScheduler, practical variant).

Input: the stderr dump of `scratch/twt-pack-probe.cc --dump=1` run with
NS_LOG="TwtScheduler=level_warn", i.e. lines
    RUN,regime,n,seed,target
    PLACED,k
    E,id,T,d,phi            (one per placed station, 17 significant digits)
    Could not place station ID (period=Ps, duration=Ds)   (NS_LOG warning)

For every run we rebuild the full (T_i, d_i) instance (placed stations from
the E lines, failed ones from the warning; the warning prints 6 significant
digits so the failed period is snapped to the harmonic grid of the smallest
placed period), convert to exact integer units, and
  (a) re-run the gap-based earliest-fit packer and require the same
      success/failure outcome and the same offsets up to ns-3's 1 ns Time truncation of the emitted
      periods and offsets (tolerance (2 + 2^jmax) ns; observed max 4 ns);
  (b) evaluate the certificate d_max <= T_min (1 - U) exactly and require
      that no run with a valid certificate failed in C++.

Usage: crosscheck_cpp.py dump.txt
"""

import os
import re
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_firstfit import pack_gaps  # noqa: E402

WARN = re.compile(r"Could not place station (\d+) \(period=([0-9.e+-]+)s, duration=([0-9.e+-]+)s\)")
UNIT_BITS = 40  # T_min = 2^40 units (fine enough that summed rounding stays << 1e-9 s)


def parse(path):
    runs = []
    cur = None
    for line in open(path):
        line = line.strip()
        if line.startswith("RUN,"):
            _, reg, n, seed, tgt = line.split(",")
            cur = dict(reg=reg, n=int(n), seed=int(seed), tgt=float(tgt),
                       placed=[], failed=[])
            runs.append(cur)
        elif line.startswith("PLACED,"):
            cur['nplaced'] = int(line.split(",")[1])
        elif line.startswith("E,"):
            _, i, T, d, phi = line.split(",")
            cur['placed'].append((int(i), float(T), float(d), float(phi)))
        else:
            m = WARN.search(line)
            if m and cur is not None:
                cur['failed'].append((int(m.group(1)), float(m.group(2)), float(m.group(3))))
    return runs


def check_run(run):
    placed, failed = run['placed'], run['failed']
    assert len(placed) == run['nplaced']
    assert len(placed) + len(failed) == run['n'], (run['reg'], run['n'], run['seed'], run['tgt'])
    Tmin = min(T for (_, T, _, _) in placed)
    unit = Tmin / (1 << UNIT_BITS)

    def snap_period(T):
        j = round(__import__('math').log2(T / Tmin))
        assert j >= 0 and abs(T / (Tmin * 2 ** j) - 1) < 1e-4, (T, Tmin)
        return (1 << UNIT_BITS) << j

    ids, Ts, ds, cpp_phi = [], [], [], {}
    for (i, T, d, phi) in placed:
        ids.append(i)
        Ts.append(snap_period(T))
        ds.append(int(round(d / unit)))
        cpp_phi[i] = phi
    for (i, T, d) in failed:
        ids.append(i)
        Ts.append(snap_period(T))
        ds.append(int(round(d / unit)))
    # preserve the C++ processing order for ties: C++ sorts by period with
    # std::sort (unstable) -- ties are broken arbitrarily there, so we
    # compare outcomes and offsets only when the gap packer is run with the
    # ids in the order the C++ emitted them (placed first, in emission
    # order, which IS the processing order for the successful ones).
    order_key = {i: k for k, i in enumerate(ids)}
    # pack_gaps sorts by (T, index); feed stations in emission order.
    phi, inv_ok = pack_gaps(Ts, ds)
    py_ok = all(p is not None for p in phi)
    cpp_ok = not failed
    offsets_match = True
    if py_ok and cpp_ok:
        for k, i in enumerate(ids):
            # ns-3 Time has 1 ns resolution: the emitted periods and offsets
            # are truncated to whole nanoseconds, and a truncated base period
            # propagates to offsets through up to 2^jmax period copies.
            tol = 1e-9 * (2 + max(Ts) / (1 << UNIT_BITS))
            if abs(phi[k] * unit - cpp_phi[i]) > tol:
                offsets_match = False
    # certificate, exact
    U = sum(Fraction(ds[k], Ts[k]) for k in range(len(ids)))
    cert = Fraction(max(ds)) <= Fraction(1 << UNIT_BITS) * (1 - U)
    gamma = max(ds) / (1 << UNIT_BITS)
    return dict(py_ok=py_ok, cpp_ok=cpp_ok, offsets_match=offsets_match,
                inv_ok=inv_ok, cert=cert, U=float(U), gamma=gamma)


def main():
    runs = parse(sys.argv[1])
    tot = len(runs)
    n_fail = n_cert = n_cert_fail = n_outcome_mismatch = n_offset_mismatch = n_inv = 0
    gammas_fail = []
    by_tgt = {}
    for r in runs:
        c = check_run(r)
        key = r['tgt']
        by_tgt.setdefault(key, [0, 0, 0])  # runs, failures, cert holds
        by_tgt[key][0] += 1
        if not c['cpp_ok']:
            n_fail += 1
            by_tgt[key][1] += 1
            gammas_fail.append((c['gamma'], c['U'], r['n'], r['reg']))
        if c['cert']:
            n_cert += 1
            by_tgt[key][2] += 1
            if not c['cpp_ok']:
                n_cert_fail += 1
                print("CERT HOLDS BUT C++ FAILED", r['reg'], r['n'], r['seed'], r['tgt'], c)
        if c['py_ok'] != c['cpp_ok']:
            n_outcome_mismatch += 1
            print("OUTCOME MISMATCH", r['reg'], r['n'], r['seed'], r['tgt'], c)
        if not c['offsets_match']:
            n_offset_mismatch += 1
        if not c['inv_ok']:
            n_inv += 1
    print(f"runs: {tot}; C++ failures: {n_fail}; certificate holds: {n_cert}; "
          f"cert-holds-and-failed: {n_cert_fail}")
    print(f"python/C++ outcome mismatches: {n_outcome_mismatch}; offset mismatches: {n_offset_mismatch}; "
          f"gap-count violations: {n_inv}")
    for k in sorted(by_tgt):
        v = by_tgt[k]
        print(f"  target {k:.2f}: runs {v[0]}, failures {v[1]}, cert holds {v[2]}")
    if gammas_fail:
        print("failed runs: gamma = d_max/T_min, U:")
        for g, U, n, reg in sorted(gammas_fail):
            print(f"  gamma={g:.3f} U={U:.3f} n={n} {reg}   1-U={1-U:.3f}")


if __name__ == "__main__":
    main()
