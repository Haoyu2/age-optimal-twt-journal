#!/usr/bin/env python3
"""Exact packability check for harmonic TWT schedules.

Question: given integer periods T_i (all powers of two times one base, so
each divides the next) and integer SP durations d_i, do offsets exist that
make all SPs disjoint? Earliest-fit (line 5 of Algorithm 1) failing does
not answer this; the problem is NP-complete in general (Section 2), so the
check below is exact but exponential in the worst case.

Ladder, cheapest first:
  1. necessary conditions (a failure proves the schedule unpackable):
     d_i <= T_i; density sum d_i/T_i <= 1; d_i + d_j <= min(T_i, T_j) for
     every pair (with harmonic periods gcd = min).
  2. sufficient conditions (a success proves it packable): Theorem 1's
     d_max <= T_min (1 - U), and earliest-fit itself.
  3. exact search over gap lengths.

Exact search. Process stations in nondecreasing period order. Station i
only has to avoid stations whose periods divide T_i, so at level W = T_i
the free set is a set of arcs of the circle [0, W). Placing an SP inside
an arc of length L splits it into arcs x and L - d - x; moving to level
2W copies every arc. Later stations see only the multiset of arc lengths,
so that multiset (with the level) is the search state. The split x need
not range over all positions: the arc on the shorter-requirement side has
to be only as long as what will eventually go into it, which is a sum of
durations of a set of later stations; by mirror symmetry that side can be
taken on the left. Hence x ranges over {0} and the subset sums of the
later stations' durations that are at most (L - d) / 2. Arcs shorter than
the shortest remaining SP are dropped, arcs longer than the total
remaining duration are capped, and failed states are memoized.
(By the bin-structure normal form of Eisenbrand et al., ICALP 2010,
Lemma 3, x = 0 alone suffices: a packable harmonic instance has a packing
with every SP at the left end of its arc. Restricting the search to x = 0
changed no verdict on the 27,000 self-test instances or on the failed
candidates of the article, 2026-12-07; the subset sums are kept as an
independent check.)

Packable verdicts come with offsets, re-checked by the exact pairwise
criterion (phi_j - phi_i) mod g >= d_i and (phi_i - phi_j) mod g >= d_j,
g = gcd(T_i, T_j). The search is cross-checked against brute force over
all integer offsets in --selftest.

--stretch reports, for every candidate that earliest-fit cannot place,
the smallest uniform stretch of the periods at which it can (bisection
between 1 and U + gamma, the value Theorem 1 guarantees; earliest-fit in
the default order, then longest SP first among equal periods, as in the
scheduler's repair) and whether the longest-first order alone suffices.

Usage:
  pack_check.py --selftest [n_instances]
  pack_check.py CANDIDATES.csv [OUT.csv]
  pack_check.py --stretch CANDIDATES.csv
CANDIDATES.csv has the columns regime,n,seed,station,T_ns,d_ns,ef_placed
(scratch/twt-pack-probe.cc --candidates=1).
"""

import csv
import itertools
import math
import random
import sys
from fractions import Fraction


def pair_ok(Ti, pi, di, Tj, pj, dj):
    g = math.gcd(Ti, Tj)
    return (pj - pi) % g >= di and (pi - pj) % g >= dj


def schedule_ok(T, phi, d):
    n = len(T)
    if any(d[i] > T[i] for i in range(n)):
        return False
    return all(pair_ok(T[i], phi[i], d[i], T[j], phi[j], d[j])
               for i in range(n) for j in range(i + 1, n))


def is_harmonic(T):
    s = sorted(T)
    return all(s[k + 1] % s[k] == 0 for k in range(len(s) - 1))


def necessary(T, d):
    """None if all necessary conditions hold, else the reason."""
    n = len(T)
    for i in range(n):
        if d[i] > T[i]:
            return f"d>{T[i]} for station {i}"
    if sum(Fraction(d[i], T[i]) for i in range(n)) > 1:
        return "density > 1"
    for i in range(n):
        for j in range(i + 1, n):
            g = math.gcd(T[i], T[j])
            if d[i] + d[j] > g:
                return f"pair ({i},{j}): d_i + d_j = {d[i] + d[j]} > gcd = {g}"
    return None


def theorem1(T, d):
    U = sum(Fraction(d[i], T[i]) for i in range(len(T)))
    return max(d) <= min(T) * (1 - U)


def earliest_fit(T, d, longest_first=False):
    """The C++ packer's rule on the integer grid; offsets or None."""
    n = len(T)
    order = sorted(range(n), key=lambda i: (T[i], -d[i]) if longest_first else T[i])
    H = max(T)
    occupied = []
    phi = [None] * n
    for i in order:
        for p in sorted({0} | {e % T[i] for _, e in occupied}):
            if p + d[i] > T[i]:
                continue
            spans = [(p + k * T[i], p + k * T[i] + d[i]) for k in range(H // T[i])]
            if all(not (s < oe and os_ < e) for s, e in spans for os_, oe in occupied):
                occupied.extend(spans)
                phi[i] = p
                break
        if phi[i] is None:
            return None
    return phi


class Search:
    def __init__(self, T, d, node_limit=5_000_000):
        assert is_harmonic(T), "periods are not harmonic"
        self.n = len(T)
        self.order = sorted(range(self.n), key=lambda i: (T[i], -d[i]))
        self.T = [T[i] for i in self.order]
        self.d = [d[i] for i in self.order]
        # suffix data over the processing order
        self.rem_sum = [sum(self.d[k:]) for k in range(self.n + 1)]
        self.rem_min = [min(self.d[k:]) if k < self.n else 0 for k in range(self.n + 1)]
        self.sums_after = []
        for k in range(self.n):
            sums = {0}
            for dur in self.d[k + 1:]:
                sums |= {s + dur for s in sums}
            self.sums_after.append(sorted(sums))
        self.failed = set()
        self.nodes = 0
        self.node_limit = node_limit
        self.phi = [None] * self.n

    def key(self, k, level, arcs):
        cap = self.rem_sum[k]
        lo = self.rem_min[k]
        return (k, level, tuple(sorted(min(L, cap) for _, L in arcs if L >= lo)))

    def run(self):
        """True (offsets in self.result), False (proved unpackable), None (limit)."""
        if self.n == 0:
            self.result = []
            return True
        T0, d0 = self.T[0], self.d[0]
        self.phi[0] = 0
        arcs = [(d0, T0 - d0)] if T0 > d0 else []
        try:
            ok = self.dfs(1, T0, arcs)
        except _Limit:
            return None
        if ok:
            res = [None] * self.n
            for pos, i in enumerate(self.order):
                res[i] = self.phi[pos]
            self.result = res
        return ok

    def dfs(self, k, level, arcs):
        if k == self.n:
            return True
        self.nodes += 1
        if self.nodes > self.node_limit:
            raise _Limit()
        Tk, dk = self.T[k], self.d[k]
        if Tk > level:
            reps = Tk // level
            arcs = [(s + m * level, L) for m in range(reps) for s, L in arcs]
            level = Tk
        key = self.key(k, level, arcs)
        if key in self.failed:
            return False
        tried = set()
        for idx, (s, L) in enumerate(arcs):
            if L < dk or L in tried:
                continue
            tried.add(L)  # arcs of equal length are interchangeable
            slack = L - dk
            for x in self.sums_after[k]:
                if 2 * x > slack:
                    break
                new = arcs[:idx] + arcs[idx + 1:]
                if x > 0:
                    new.append((s, x))
                if slack - x > 0:
                    new.append((s + x + dk, slack - x))
                self.phi[k] = (s + x) % Tk
                if self.dfs(k + 1, level, new):
                    return True
        self.failed.add(key)
        return False


class _Limit(Exception):
    pass


def check(T, d, node_limit=5_000_000):
    """Return (verdict, how, offsets): verdict in packable / unpackable / unknown."""
    reason = necessary(T, d)
    if reason:
        return "unpackable", "necessary: " + reason, None
    phi = earliest_fit(T, d)
    if phi is not None:
        assert schedule_ok(T, phi, d)
        return "packable", "earliest-fit" + (" (Theorem 1 holds)" if theorem1(T, d) else ""), phi
    srch = Search(T, d, node_limit)
    ok = srch.run()
    if ok is None:
        return "unknown", f"node limit {node_limit}", None
    if ok:
        assert schedule_ok(T, srch.result, d), "search returned an invalid schedule"
        return "packable", f"exact search ({srch.nodes} nodes)", srch.result
    return "unpackable", f"exact search exhausted ({srch.nodes} nodes)", None


def brute(T, d):
    """Exhaustive search over all integer offsets (station 0 at 0), pruned
    only by the exact pairwise criterion; independent of the gap search."""
    n = len(T)
    if any(d[i] > T[i] for i in range(n)):
        return False
    phi = [0] * n

    def rec(i):
        if i == n:
            return True
        for p in range(T[i]):
            if all(pair_ok(T[j], phi[j], d[j], T[i], p, d[i]) for j in range(i)):
                phi[i] = p
                if rec(i + 1):
                    return True
        return False

    return rec(1)


def selftest(count=3000, seed=1):
    rng = random.Random(seed)
    # Proposition 2 (density 1, unpackable) and its scaled copies
    for t0 in (4, 8, 40):
        v, how, _ = check([t0, t0, 2 * t0], [t0 // 2, t0 // 4, t0 // 2])
        assert v == "unpackable", (t0, v, how)
    stats = {"agree": 0, "ef_fail_packable": 0, "unpackable_hidden": 0}
    for it in range(count):
        if it % 2 == 0:  # small, loose instances
            n = rng.randint(2, 5)
            base = rng.choice([2, 3, 4])
            T = [base * 2 ** rng.randint(0, 3) for _ in range(n)]
            d = [min(rng.randint(1, min(T)), Ti) for Ti in T]
        else:  # dense instances near density 1, many short SPs
            n = rng.randint(4, 8)
            base = rng.choice([4, 5, 6, 8])
            T = [base * 2 ** rng.randint(0, 2) for _ in range(n)]
            d = [rng.randint(1, max(1, min(T) // 2)) for _ in range(n)]
            if sum(Fraction(a, b) for a, b in zip(d, T)) > 1:
                continue
        v, how, _ = check(T, d)
        b = brute(T, d)
        assert (v == "packable") == b, (T, d, v, how, b)
        stats["agree"] += 1
        if b and how.startswith("exact"):
            stats["ef_fail_packable"] += 1
        if not b and how.startswith("exact"):
            stats["unpackable_hidden"] += 1
    print(f"selftest: {stats['agree']} random harmonic instances agree with brute force; "
          f"{stats['ef_fail_packable']} were earliest-fit failures the search packed, "
          f"{stats['unpackable_hidden']} passed every necessary test yet are unpackable; "
          f"Proposition 2 instances unpackable.")


def stretched(T, s):
    """Periods times s on the stored grid: one base rounded up to a whole
    microsecond (values are in ns), the others its power-of-two multiples."""
    t0 = min(T)
    base = -(-math.ceil(s * t0) // 1000) * 1000
    return [base * (t // t0) for t in T]


def min_stretch(T, d):
    packs = lambda P: earliest_fit(P, d) is not None or earliest_fit(P, d, True) is not None
    if packs(T):
        return 1.0
    U = float(sum(Fraction(a, b) for a, b in zip(d, T)))
    hi = max(1.0, U + max(d) / min(T)) * 1.002
    while not packs(stretched(T, hi)):
        hi *= 1.01
    lo = 1.0
    for _ in range(12):
        mid = (lo + hi) / 2
        if packs(stretched(T, mid)):
            hi = mid
        else:
            lo = mid
    return hi


def load(path):
    inst = {}
    for r in csv.DictReader(open(path)):
        key = (r["regime"], int(r["n"]), int(r["seed"]))
        inst.setdefault(key, {"T": [], "d": [], "ef": int(r["ef_placed"])})
        inst[key]["T"].append(int(r["T_ns"]))
        inst[key]["d"].append(int(r["d_ns"]))
    return inst


def stretch_report(path):
    factors, guaranteed, longest = [], [], 0
    for key, v in load(path).items():
        if v["ef"] == key[1]:
            continue
        T, d = v["T"], v["d"]
        U = float(sum(Fraction(a, b) for a, b in zip(d, T)))
        g = max(d) / min(T)
        lf = earliest_fit(T, d, True) is not None
        s = min_stretch(T, d)
        longest += lf
        factors.append(s)
        guaranteed.append(max(1.0, U + g))
        print(f"{key[0]:4s} n={key[1]:2d} seed={key[2]:2d}  U+gamma={U + g:.3f}  "
              f"stretch={s:.3f}{'  (packs longest-first)' if lf else ''}")
    factors.sort()
    guaranteed.sort()
    mid = len(factors) // 2
    print(f"{len(factors)} failures: longest-first packs {longest}; stretch median "
          f"{factors[mid]:.3f}, max {factors[-1]:.3f}; U+gamma median {guaranteed[mid]:.3f}, "
          f"max {guaranteed[-1]:.3f}")


def main():
    if len(sys.argv) >= 2 and sys.argv[1] == "--selftest":
        selftest(int(sys.argv[2]) if len(sys.argv) > 2 else 3000)
        return
    if len(sys.argv) >= 3 and sys.argv[1] == "--stretch":
        stretch_report(sys.argv[2])
        return
    rows = list(csv.DictReader(open(sys.argv[1])))
    inst = {}
    for r in rows:
        key = (r["regime"], int(r["n"]), int(r["seed"]))
        inst.setdefault(key, {"T": [], "d": [], "ef": int(r["ef_placed"])})
        inst[key]["T"].append(int(r["T_ns"]))
        inst[key]["d"].append(int(r["d_ns"]))
    out = []
    for key, v in inst.items():
        T, d = v["T"], v["d"]
        verdict, how, phi = check(T, d)
        U = float(sum(Fraction(a, b) for a, b in zip(d, T)))
        gamma = max(d) / min(T)
        out.append(dict(regime=key[0], n=key[1], seed=key[2], ef_placed=v["ef"],
                        density=f"{U:.4f}", gamma=f"{gamma:.4f}",
                        levels=len(set(T)), verdict=verdict, how=how))
        if v["ef"] < key[1]:
            print(f"{key[0]:4s} n={key[1]:2d} seed={key[2]:2d}  U={U:.3f} gamma={gamma:.3f}  "
                  f"earliest-fit placed {v['ef']}/{key[1]}  ->  {verdict} ({how})")
    # consistency: the Python earliest-fit must agree with the C++ packer
    for o in out:
        if (o["how"].startswith("earliest-fit")) != (o["ef_placed"] == o["n"]):
            print("MISMATCH with the C++ earliest-fit:", o)
    if len(sys.argv) > 2:
        with open(sys.argv[2], "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(out[0].keys()))
            w.writeheader()
            w.writerows(out)
    tally = {}
    for o in out:
        if o["ef_placed"] < o["n"]:
            tally[o["verdict"]] = tally.get(o["verdict"], 0) + 1
    print("earliest-fit failures:", sum(tally.values()), tally)


if __name__ == "__main__":
    main()
