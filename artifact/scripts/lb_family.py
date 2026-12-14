#!/usr/bin/env python3
"""Lower-bound families for HarmonicGreedy (journal extension), independent of ns-3.

Replicates the period-assignment stages of the scheduler (water-filling
relaxation at a density target, candidate-argmin anchor, power-of-two
rounding, best-of-uniform safeguard) and evaluates the two families:

D1 (density-target loss, against OPT). Four harmonic levels, tmin = 16 d,
   counts (8, 8, 8, 16), weights 4^-j. The relaxation optimum at density 1
   is tmin 2^j and is realized exactly by an explicit schedule (checked
   here by constructing it), so OPT = LB and ALG(rho*) = OPT / rho*.

D2 (rounding loss, against the relaxation). N stations with log-period
   x_i = quantiles of p(x) = 2^x ln2 / (2^K - 1) on [0, K], weights
   4^-x_i. The weighted rounding factor is 1/ln 2 for EVERY anchor in the
   limit, so ALG / LB -> 1 / (rho* ln 2); the finite-N candidate minimum
   converges from below.

Usage: lb_family.py            (prints tables)
"""

import math

D = 1.0  # SP duration; everything scales


def water_filling(a, d, target, floors):
    n = len(a)

    def periods(lam):
        return [max(floors[i], math.sqrt(lam * d[i] / a[i])) for i in range(n)]

    def density(T):
        return sum(d[i] / T[i] for i in range(n))

    if density(periods(0.0)) <= target:
        return periods(0.0)
    hi = 1.0
    while density(periods(hi)) > target:
        hi *= 2
    lo = 0.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if density(periods(mid)) > target:
            lo = mid
        else:
            hi = mid
    return periods(hi)


def round_with_anchor(T, t0):
    return [t0 * 2 ** max(0, math.ceil(math.log2(Ti / t0) - 1e-12)) for Ti in T]


def reinvest_slack(a, d, floors, T, target):
    """Step 3c of Algorithm 1 on rounded harmonic periods T: while the density
    target allows, halve the period of the station with the largest cost saved per
    unit of density (a_i T_i^2 / d_i), above its floor; returns the new periods."""
    T = list(T)
    U = sum(d[i] / T[i] for i in range(len(T)))
    while True:
        best, best_score = None, 0.0
        for i in range(len(T)):
            if T[i] / 2 < floors[i] * (1 - 1e-12):
                continue
            extra = d[i] / T[i]
            if U + extra > target * (1 + 1e-12):
                continue
            score = a[i] * T[i] / 2 / extra
            if score > best_score:
                best, best_score = i, score
        if best is None:
            return T
        U += d[best] / T[best]
        T[best] /= 2


def harmonic_greedy_cost(a, d, target, floors):
    """cost of the rounded schedule with candidate-argmin anchor, the uniform
    safeguard cost, and the cost after step 3c (reinvest the rounding slack);
    returns (alg_cost, harmonic_cost, uniform_cost, repaired_alg_cost). The
    theorems of Section lower are statements about harmonic_cost; the shipped
    scheduler returns repaired_alg_cost."""
    T = water_filling(a, d, target, floors)
    tmin = min(T)
    best, bestT = float('inf'), None
    for Tc in T:
        fold = math.ceil(math.log2(Tc / tmin) - 1e-12)
        t0 = Tc / 2 ** fold
        Tr = round_with_anchor(T, t0)
        c = sum(a[i] * Tr[i] for i in range(len(a)))
        if c < best:
            best, bestT = c, Tr
    Tu = max(max(floors), sum(d))
    unif = sum(a) * Tu
    if unif < best:
        repaired = unif
    else:
        Trep = reinvest_slack(a, d, floors, bestT, target)
        repaired = min(unif, sum(a[i] * Trep[i] for i in range(len(a))))
    return min(best, unif), best, unif, repaired


def relax_lb(a, d, floors):
    T = water_filling(a, d, 1.0, floors)
    return sum(a[i] * T[i] for i in range(len(a)))


def family_d1():
    counts = [8, 8, 8, 16]
    a, d = [], []
    for j, c in enumerate(counts):
        for _ in range(c):
            a.append(4.0 ** (-j) / 2)  # w (1/p - 1/2) with p = 1
            d.append(D)
    return a, d


def d1_explicit_schedule_ok():
    """Construct the exact-fit schedule for D1 at density 1 and verify
    pairwise disjointness over the hyperperiod 128 d."""
    tmin = 16 * D
    sched = []  # (T, d, phi)
    # level 0: [0, 8d) of every 16d window
    for c in range(8):
        sched.append((tmin, D, c * D))
    # level 1: fill [8d, 16d) of the first copy of each 32d window
    for c in range(8):
        sched.append((2 * tmin, D, 8 * D + c * D))
    # level 2: fill [24d, 32d) of each 64d window
    for c in range(8):
        sched.append((4 * tmin, D, 24 * D + c * D))
    # level 3: fill [56d, 64d) and [120d, 128d) of each 128d window
    for c in range(8):
        sched.append((8 * tmin, D, 56 * D + c * D))
    for c in range(8):
        sched.append((8 * tmin, D, 120 * D + c * D))
    H = 8 * tmin
    occ = []
    for (T, dd, phi) in sched:
        k = 0
        while phi + k * T < H:
            occ.append((phi + k * T, phi + k * T + dd))
            k += 1
    occ.sort()
    for (s1, e1), (s2, e2) in zip(occ, occ[1:]):
        if s2 < e1 - 1e-12:
            return False
    density = sum(dd / T for (T, dd, _) in sched)
    return abs(density - 1.0) < 1e-12 and len(occ) == int(H / D)


def family_d2(n, K):
    span = 2 ** K - 1
    a, d = [], []
    for i in range(n):
        x = math.log2(1 + (i + 0.5) / n * span)
        a.append(4.0 ** (-x) / 2)
        d.append(D)
    return a, d


def family_d3(m):
    """Floor-bound: m + 1 stations with energy floors Tmin_k = tmin (1 + k/m),
    all multiples of g = tmin / m; weights 4^-x_k with x_k = log2(1 + k/m);
    d = g / (2 (m + 1)) so that all offsets fit inside one grid cell."""
    tmin = 1.0
    g = tmin / m
    n = m + 1
    d = g / (2 * n)
    a, dd, floors = [], [], []
    for k in range(n):
        x = math.log2(1 + k / m)
        a.append(4.0 ** (-x) / 2)
        dd.append(d)
        floors.append(tmin * (1 + k / m))
    return a, dd, floors


def d3_floor_schedule_feasible(m):
    """Exact pairwise check that the schedule 'station k at its floor
    period (m + k) g with offset k d' has disjoint SPs: two strictly periodic
    interval trains [phi_i + n T_i, +d) and [phi_j + n' T_j, +d) intersect
    iff (phi_i - phi_j) mod gcd(T_i, T_j) lies within (-d, d)."""
    n = m + 1
    g = 2 * n          # units; d = 1 unit
    T = [(m + k) * g for k in range(n)]
    phi = [k for k in range(n)]
    d = 1
    for i in range(n):
        for j in range(i + 1, n):
            G = math.gcd(T[i], T[j])
            r = (phi[i] - phi[j]) % G
            if min(r, G - r) < d:
                return False
    return True


def main():
    print("D1: explicit exact-fit schedule at density 1 is feasible:",
          d1_explicit_schedule_ok())
    a, d = family_d1()
    floors = [D] * len(a)
    lb = relax_lb(a, d, floors)
    print("D1  target  ALG/LB  (expected 1/target)  harmonic/LB  uniform/LB")
    for t in (1.0, 0.95, 0.9, 0.8, 0.75, 0.6):
        alg, harm, unif, rep = harmonic_greedy_cost(a, d, t, floors)
        print(f"    {t:.2f}   {alg / lb:.4f}  {1 / t:.4f}              {harm / lb:.4f}      {unif / lb:.4f}   step3c {rep / lb:.4f}")

    for K in (4, 5, 6):
        print(f"\nD2 (K = {K} octaves): candidate-argmin ratio vs 1/(target ln2); "
              "ALG = min(harmonic, uniform)")
        print("    n      target  harmonic/LB  bound   uniform/LB  ALG/LB   step3c/LB")
        for n in (64, 256, 1024, 4096):
            a, d = family_d2(n, K)
            floors = [D] * n
            lb = relax_lb(a, d, floors)
            for t in (1.0, 0.9, 0.75, 0.5):
                alg, harm, unif, rep = harmonic_greedy_cost(a, d, t, floors)
                print(f"    {n:6d}  {t:.2f}    {harm / lb:.4f}      {1 / (t * math.log(2)):.4f}  "
                      f"{unif / lb:.3f}       {alg / lb:.4f}   {rep / lb:.4f}")

    print("\nD3 (floor-bound, one octave, flat contributions): ALG/OPT with OPT = LB")
    print("    m     feasible   harmonic/OPT  uniform/OPT  ALG/OPT   step3c/OPT  (1/ln2 = 1.4427)")
    for m in (8, 32, 128, 512, 2048):
        a, d, floors = family_d3(m)
        lb = relax_lb(a, d, floors)          # = sum a_i Tmin_i (floors bind)
        feas = d3_floor_schedule_feasible(m) if m <= 512 else None
        for t in (0.9,):
            alg, harm, unif, rep = harmonic_greedy_cost(a, d, t, floors)
            print(f"    {m:5d}   {str(feas):8s}  {harm / lb:.4f}        {unif / lb:.4f}       {alg / lb:.4f}    {rep / lb:.4f}")


if __name__ == "__main__":
    main()
