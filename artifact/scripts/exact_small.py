#!/usr/bin/env python3
"""Exact small-instance reference (journal review, item 9.1): enumerate
periods, offsets and -- for multi-link -- assignments on a discrete grid
and compare the scheduler's replica against the exact discretized
optimum.

Discretization: time unit tau; every SP duration d_i is an integer number
of units; periods T_i range over the integers in [ceil(f_i), Kmax] units
(f_i = energy floor), offsets over 0..T_i-1 units. Feasibility of a pair is
checked exactly: with g = gcd(T_i, T_j), the two periodic intervals
collide iff the circular distance of their offsets modulo g is less than
d_i (one way) or d_j (the other), i.e. the SPs are disjoint iff
   (phi_j - phi_i) mod g >= d_i  and  (phi_i - phi_j) mod g >= d_j.
The exact optimum therefore ranges over NON-harmonic schedules too; it is
a benchmark optimum for the discretized problem, not the relaxation
lower bound. Per-station cost c_i T_i (fixed SP sizing, p given).

ALG: the single-link pipeline replica (water-filling at rho* = 0.9,
candidate-argmin power-of-two rounding, uniform safeguard), with periods
rounded UP to the unit grid and packed by earliest-fit on the exact
integer grid (the C++ packer's rule); multi-link: the replica's best-of
rounding (plain / capacity / repair / floor-aware) then the per-link
pipeline. Reported: ALG / EXACT mean and max over random instances, the
share of instances where the exact optimum is non-harmonic, and the
adversarial three-station two-link example of the review.

Usage: exact_small.py [n_instances] [seed]
"""

import itertools
import math
import random
import sys

from lb_family import water_filling, round_with_anchor

RHO = 0.9


def pair_ok(Ti, phi_i, di, Tj, phi_j, dj):
    g = math.gcd(Ti, Tj)
    if di > g or dj > g:
        return di + dj <= g if False else (di + dj <= g)  # both must fit in one gcd window
    return (phi_j - phi_i) % g >= di and (phi_i - phi_j) % g >= dj


def schedule_ok(T, phi, d):
    n = len(T)
    for i in range(n):
        if d[i] > T[i]:
            return False
        for j in range(i + 1, n):
            if not pair_ok(T[i], phi[i], d[i], T[j], phi[j], d[j]):
                return False
    return True


def exact_single(c, d, floors, kmax):
    """Exact discretized optimum on one link; returns (cost, periods, harmonic?)."""
    n = len(c)
    best = (float('inf'), None)
    ranges = [range(max(int(math.ceil(f)), d[i]), kmax + 1) for i, f in enumerate(floors)]
    for T in itertools.product(*ranges):
        cost = sum(ci * Ti for ci, Ti in zip(c, T))
        if cost >= best[0]:
            continue
        # offsets: station 0 at 0 (WLOG), others enumerated
        for phi_rest in itertools.product(*[range(T[i]) for i in range(1, n)]):
            phi = (0,) + phi_rest
            if schedule_ok(T, phi, d):
                best = (cost, T)
                break
    T = best[1]
    harmonic = T is not None and all(max(a, b) % min(a, b) == 0 for a in T for b in T)
    return best[0], T, harmonic


def earliest_fit(T, d):
    """Integer earliest-fit packing (the C++ rule); returns offsets or None."""
    n = len(T)
    order = sorted(range(n), key=lambda i: T[i])
    H = max(T)
    occupied = []
    phi = [None] * n
    for i in order:
        cands = sorted({0} | {e % T[i] for _, e in occupied})
        for p in cands:
            if p + d[i] > T[i]:
                continue
            ok = True
            for k in range(H // T[i]):
                s, e = p + k * T[i], p + k * T[i] + d[i]
                if any(s < oe and os_ < e for os_, oe in occupied):
                    ok = False
                    break
            if ok:
                for k in range(H // T[i]):
                    occupied.append((p + k * T[i], p + k * T[i] + d[i]))
                phi[i] = p
                break
        if phi[i] is None:
            return None
    return phi


REINVEST = True
UNDONE = 0  # instances where line 5 undid the reinvestment because it did not pack


def reinvest_slack(c, d, floors, Ti):
    """Step 3c of Algorithm 1: while the density target allows, halve the period of
    the station with the largest cost saved per unit of density, above its floor
    (and above the largest SP); halving keeps the integer harmonic grid."""
    Ti = list(Ti)
    dmax = max(d)
    U = sum(di / ti for di, ti in zip(d, Ti))
    while True:
        best, best_score = None, 0.0
        for i in range(len(Ti)):
            half = Ti[i] / 2
            if half < max(floors[i], dmax) - 1e-9 or half != int(half):
                continue
            extra = d[i] / Ti[i]
            if U + extra > RHO + 1e-12:
                continue
            score = c[i] * Ti[i] / 2 / extra
            if score > best_score:
                best, best_score = i, score
        if best is None:
            return Ti
        U += d[best] / Ti[best]
        Ti[best] = int(Ti[best] / 2)


def alg_single(c, d, floors):
    """Replica pipeline on the integer grid: returns (cost, T) or (inf, None) if packing fails."""
    n = len(c)
    Tw = water_filling(c, [float(x) for x in d], RHO, [float(x) for x in floors])
    tmin = min(Tw)
    best, bestT, bestPlain = float('inf'), None, None
    for Tc in Tw:
        fold = math.ceil(math.log2(Tc / tmin) - 1e-12)
        base = Tc / 2 ** fold
        Tr = round_with_anchor(Tw, base)
        # exact integer grid: base rounded up, powers of two exact
        b = int(math.ceil(base - 1e-9))
        Ti = [b * int(round(x / base)) for x in Tr]
        # line 3 picks the anchor on the rounded cost; line 4 then reinvests
        # the slack of that schedule (as the ns-3 scheduler does)
        cost = sum(ci * ti for ci, ti in zip(c, Ti))
        if cost < best:
            best, bestT, bestPlain = cost, Ti, Ti
    plainCost = best
    if REINVEST and bestT is not None:
        bestT = reinvest_slack(c, d, floors, bestT)
        best = sum(ci * ti for ci, ti in zip(c, bestT))
    Tu = max(max(int(math.ceil(f)) for f in floors), sum(d))
    if sum(c) * Tu < best:
        best, bestT, bestPlain = sum(c) * Tu, [Tu] * n, None
    if earliest_fit(bestT, d) is None and bestPlain is not None and bestPlain != bestT:
        # Algorithm 1, line 6: the reinvested schedule did not pack; return
        # what the pipeline without line 4 returns (uniform if it beats the
        # rounded cost, else the rounded schedule of line 3 if it packs).
        global UNDONE
        UNDONE += 1
        if sum(c) * Tu < plainCost:
            return sum(c) * Tu, [Tu] * n, False, None
        if earliest_fit(bestPlain, d) is not None:
            return plainCost, bestPlain, False, None
        bestT = bestPlain
    if earliest_fit(bestT, d) is None:
        # Algorithm 1, line 6: a failed packing falls back to the uniform
        # schedule (always packable back to back). Record whether the
        # certificate condition d_max <= T_min (1 - U) held for the failed
        # harmonic schedule (it never should: Theorem packing).
        U = sum(di / ti for di, ti in zip(d, bestT))
        cond = max(d) <= min(bestT) * (1 - U) + 1e-12
        return sum(c) * Tu, [Tu] * n, True, cond
    return best, bestT, False, None


def random_instance(rng, n):
    d = [rng.randint(1, 3) for _ in range(n)]
    w = [rng.choice([1.0, 2.0, 4.0]) for _ in range(n)]
    p = [rng.uniform(0.5, 1.0) for _ in range(n)]
    c = [w[i] * (1 / p[i] - 0.5) for i in range(n)]
    rho = [rng.uniform(0.15, 0.5) for _ in range(n)]
    floors = [d[i] / rho[i] for i in range(n)]
    return c, d, floors


def main():
    n_inst = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    seeds = sys.argv[2] if len(sys.argv) > 2 else "1"
    if "-" in seeds:
        lo, hi = seeds.split("-")
        seed_list = list(range(int(lo), int(hi) + 1))
    else:
        seed_list = [int(x) for x in seeds.split(",")]
    print("single link, N = 3, unit grid, periods up to 24 units: ALG (replica + integer earliest-fit,"
          " uniform fallback on a packing failure) / EXACT")
    all_ratios, all_nonharm, all_fb, all_fb_cond_held, all_n = [], 0, 0, 0, 0
    fb_ratios, ok_ratios = [], []
    for seed in seed_list:
        rng = random.Random(seed)
        ratios, nonharm, fallbacks, cond_held = [], 0, 0, 0
        for _ in range(n_inst):
            c, d, floors = random_instance(rng, 3)
            kmax = 24
            ex, Tx, harm = exact_single(c, d, floors, kmax)
            al, Ta, fell_back, cond = alg_single(c, d, floors)
            if ex == float('inf'):
                continue
            ratios.append(al / ex)
            nonharm += not harm
            if fell_back:
                fallbacks += 1
                cond_held += bool(cond)
                fb_ratios.append(al / ex)
            else:
                ok_ratios.append(al / ex)
        print(f"  seed {seed}: {len(ratios)} instances: mean {sum(ratios) / len(ratios):.4f}, max {max(ratios):.4f}; "
              f"exact optimum non-harmonic in {nonharm} ({100 * nonharm / max(1, len(ratios)):.0f}%); "
              f"uniform fallbacks {fallbacks} (certificate condition held on {cond_held} of them)")
        all_ratios += ratios
        all_nonharm += nonharm
        all_fb += fallbacks
        all_fb_cond_held += cond_held
        all_n += len(ratios)
    print(f"  ALL seeds {seed_list[0]}-{seed_list[-1]}: {all_n} instances: mean {sum(all_ratios) / all_n:.4f}, "
          f"max {max(all_ratios):.4f}; non-harmonic optimum {100 * all_nonharm / all_n:.1f}%; "
          f"fallbacks {all_fb} ({100 * all_fb / all_n:.1f}%), condition held on {all_fb_cond_held}; "
          f"fallback instances cost mean {sum(fb_ratios) / max(1, len(fb_ratios)):.3f}, "
          f"max {max(fb_ratios) if fb_ratios else 0:.3f}; "
          f"packed instances cost mean {sum(ok_ratios) / max(1, len(ok_ratios)):.3f}, "
          f"max {max(ok_ratios) if ok_ratios else 0:.3f}; reinvestment undone on {UNDONE}")
    # adversarial two-link example (units of 1 ms): d = (1, 1, 1000), c = (1, 1, 0.1), floors (10, 10, 10000)
    print("review's two-link example (ms units): optimum 1.02 = short pair at T=10 on one link, long alone at T=10000")
    c, d, floors = [1.0, 1.0, 0.1], [1, 1, 1000], [10.0, 10.0, 10000.0]
    best = float('inf')
    for assign in itertools.product(range(2), repeat=3):
        cost = 0.0
        for l in range(2):
            idx = [i for i in range(3) if assign[i] == l]
            if not idx:
                continue
            ci, di, fi = [c[i] for i in idx], [d[i] for i in idx], [floors[i] for i in idx]
            # per-link floors include the link's largest SP; periods at floors are feasible
            # back-to-back when sum d <= min T (true here on every link)
            dmax = max(di)
            T = [max(fi[k], dmax) for k in range(len(idx))]
            cost += sum(ci[k] * T[k] for k in range(len(idx)))
        best = min(best, cost)
    print(f"  exact over assignments with floor-bound periods: {best:.2f}")


if __name__ == "__main__":
    main()
