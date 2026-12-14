#!/usr/bin/env python3
"""Machine check for the earliest-fit packing lemma (journal extension).

Instance: harmonic periods T_i = t0 * 2^(j_i) and arbitrary integer SP
durations d_i (unit: t0 = 2^K). Packer: process stations in nondecreasing
period order; place each at the left end of the leftmost free interval of
length >= d_i inside [0, T_i) (no wrap-around), where "free" refers to the
T_i-periodic pattern of everything placed so far. This is exactly the
practical placement of HarmonicGreedyTwtScheduler (candidates = {0} and
occupied-interval ends mod T, first feasible candidate).

Checks:
 (1) gap-count invariant: whenever the current window is W = t0 * 2^j, the
     free set inside [0, W) has at most 2^j maximal intervals.
 (2) packing lemma: if d_i <= t0 * (1 - U_<i) for every station at its
     turn (U_<i = density of the stations placed before it), then every
     station is placed. (Implied by the weaker d_max <= t0 (1 - U).)
 (3) tightness family: level-0 stations filling (1 - eps) t0 leave a
     single gap of eps t0 per base window; a level-1 station with
     d = eps t0 is placed, with d = eps t0 + 1 unit it is not, even though
     the total density is far below 1 (R2 of the conference notes).
 (4) cross-implementation: a brute-force earliest-offset packer over the
     hyperperiod (mirroring the C++ loop literally) yields identical
     offsets and the identical success/failure outcome.
Also reports how often the packer succeeds when the condition is violated
(the condition is sufficient, not necessary).
"""

import random
import sys

K = 16
T0 = 1 << K  # base period in units


def pack_gaps(T, d):
    """Gap-based earliest-fit. Returns (offsets or None per station,
    max_gap_count_violation_flag)."""
    n = len(T)
    order = sorted(range(n), key=lambda i: (T[i], i))
    W = T[order[0]]
    free = [(0, W)]
    phi = [None] * n
    invariant_ok = True
    t0 = T[order[0]]
    for i in order:
        while T[i] > W:
            free = free + [(s + W, e + W) for (s, e) in free]
            # merge the pair that meets at the old boundary W, if any
            merged = []
            for s, e in free:
                if merged and merged[-1][1] == s:
                    merged[-1] = (merged[-1][0], e)
                else:
                    merged.append((s, e))
            free = merged
            W *= 2
        if len(free) > W // t0:
            invariant_ok = False
        for k, (s, e) in enumerate(free):
            if e - s >= d[i]:
                phi[i] = s
                if s + d[i] == e:
                    del free[k]
                else:
                    free[k] = (s + d[i], e)
                break
    return phi, invariant_ok


def pack_bruteforce(T, d):
    """Literal mirror of the C++ loop: candidates {0} + occupied ends mod
    T, ascending, first candidate whose copies over the hyperperiod are all
    free and which satisfies phi + d <= T."""
    n = len(T)
    order = sorted(range(n), key=lambda i: (T[i], i))
    H = max(T)
    occ = []  # (start, end) over [0, H)
    phi = [None] * n
    for i in order:
        reps = H // T[i]
        cands = sorted({0} | {e % T[i] for (_, e) in occ})
        for c in cands:
            if c + d[i] > T[i]:
                continue
            ok = True
            for r in range(reps):
                a, b = c + r * T[i], c + r * T[i] + d[i]
                for s, e in occ:
                    if a < e and s < b:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                for r in range(reps):
                    occ.append((c + r * T[i], c + r * T[i] + d[i]))
                occ.sort()
                phi[i] = c
                break
    return phi


def condition_holds(T, d):
    """d_i <= t0 (1 - U_<i) at every turn, t0 = min period."""
    n = len(T)
    order = sorted(range(n), key=lambda i: (T[i], i))
    t0 = T[order[0]]
    # exact rational arithmetic: scale by H
    H = max(T)
    occ_scaled = 0  # sum d_k H / T_k
    for i in order:
        # d_i <= t0 (1 - occ/H)  <=>  d_i H <= t0 (H - occ_scaled)
        if d[i] * H > t0 * (H - occ_scaled):
            return False
        occ_scaled += d[i] * (H // T[i])
    return True


def random_instance(rng):
    n = rng.randint(2, 40)
    J = rng.randint(1, 5)
    scheme = rng.random()
    T = [T0 << rng.randint(0, J) for _ in range(n)]
    if scheme < 0.5:
        # durations bounded by (1 - U) t0 for a target U, then periods as drawn
        U = rng.uniform(0.3, 0.99)
        dmax = max(1, int((1 - U) * T0))
        d = [rng.randint(1, dmax) for _ in range(n)]
    else:
        # density shares proportional to random weights, total U
        U = rng.uniform(0.3, 1.0)
        r = [rng.random() for _ in range(n)]
        S = sum(r)
        d = [max(1, int(T[i] * U * r[i] / S)) for i in range(n)]
    return T, d


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    N = int(sys.argv[2]) if len(sys.argv) > 2 else 200000
    rng = random.Random(seed)
    stats = dict(total=0, cond=0, cond_fail=0, inv_viol=0, nocond=0,
                 nocond_fail=0, bf_mismatch=0, bf_checked=0)
    for it in range(N):
        T, d = random_instance(rng)
        stats['total'] += 1
        phi, inv_ok = pack_gaps(T, d)
        if not inv_ok:
            stats['inv_viol'] += 1
        ok = all(p is not None for p in phi)
        if condition_holds(T, d):
            stats['cond'] += 1
            if not ok:
                stats['cond_fail'] += 1
                print("COUNTEREXAMPLE", T, d, phi)
        else:
            stats['nocond'] += 1
            if not ok:
                stats['nocond_fail'] += 1
        if it % 10 == 0:
            stats['bf_checked'] += 1
            if pack_bruteforce(T, d) != phi:
                stats['bf_mismatch'] += 1
                print("BF MISMATCH", T, d, phi, pack_bruteforce(T, d))

    # (3) tightness family
    tight_ok = True
    for eps_num in range(1, 64):
        eps = eps_num / 64
        gap = int(eps * T0)
        fill = T0 - gap
        # three level-0 stations summing to fill
        a = fill // 3
        d0 = [a, a, fill - 2 * a]
        for extra, expect in ((0, True), (1, False)):
            T = [T0, T0, T0, 2 * T0]
            d = d0 + [gap + extra]
            phi, _ = pack_gaps(T, d)
            got = phi[3] is not None
            if got != expect:
                tight_ok = False
                print("TIGHTNESS MISMATCH", eps, extra, T, d, phi)
    # CE1 from the paper: A1 (t0, t0/2), A2 (t0, t0/4), B (2t0, t0/2)
    phi, _ = pack_gaps([T0, T0, 2 * T0], [T0 // 2, T0 // 4, T0 // 2])
    ce1_fails = phi[2] is None

    print(f"instances: {stats['total']}")
    print(f"gap-count invariant violations: {stats['inv_viol']}")
    print(f"condition holds: {stats['cond']}  -> packing failures: {stats['cond_fail']}")
    print(f"condition violated: {stats['nocond']}  -> packing failures: {stats['nocond_fail']}")
    print(f"brute-force cross-check: {stats['bf_checked']} instances, mismatches: {stats['bf_mismatch']}")
    print(f"tightness family (63 eps values x 2): {'ok' if tight_ok else 'MISMATCH'}")
    print(f"CE1 fails under earliest-fit: {ce1_fails}")


if __name__ == "__main__":
    main()
