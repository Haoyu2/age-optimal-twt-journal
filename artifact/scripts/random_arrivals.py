#!/usr/bin/env python3
"""Random (Poisson) arrivals under a TWT schedule: closed forms, Monte Carlo
check, and the structural properties the approximation chain needs.

Station: SPs at times kT; source generates samples as a Poisson process of
rate lam; the station keeps only its freshest sample; an SP succeeds with
probability p (per-SP block fading); a delivered sample resets the AoI to
delta + (age of that sample at the SP start).

Policy A (always transmit): the station wakes at every SP and transmits
its freshest sample. Mean AoI = delta + T (1/p - 1/2) + 1/lam: the
generate-at-will sawtooth plus the stationary backward-recurrence age,
which is independent of the success process. Energy duty = d/T.

Policy B (transmit when new): the station wakes at an SP only if it holds
a sample not yet delivered; after a success it sleeps until the next
arrival. With q = 1 - exp(-lam T), K = ceil(W/T) ~ Geom(q) (W = first
arrival after a success), G ~ Geom(p) retries, X = T (K + G - 1):
   mean AoI = delta + E[X^2] / (2 E[X]) + E[Z'],
   E[Z'] = 1/lam - T ((1-q)/q) p / (1 - (1-p)(1-q)),
   duty    = (d/T) (1/p) / (1/q + 1/p - 1).

NOTE (found after the first ns-3 sweep): the policy-B mean AoI equals the
policy-A one IDENTICALLY -- both policies deliver the same samples at the
same times, a stale resend never changes the freshest delivered sample --
so aoi_whennew() is an elaborate rewrite of aoi_always() (checked to 5e-16
on a grid). Only the energy duty differs.

Checks: Monte Carlo vs closed forms on a (p, lam T) grid; monotonicity,
convexity and subhomogeneity g(cT) <= c g(T) of the policy-B cost; and
the no-floor regime lam d / p <= rho of policy B.
"""

import math
import random
import sys


def aoi_always(T, p, lam, delta=0.0):
    return delta + T * (1.0 / p - 0.5) + 1.0 / lam


def duty_always(T, d):
    return d / T


def aoi_whennew(T, p, lam, delta=0.0):
    q = 1.0 - math.exp(-lam * T)
    m = 1.0 / q + 1.0 / p - 1.0                      # E[X]/T
    var = (1.0 - q) / q ** 2 + (1.0 - p) / p ** 2    # Var[X]/T^2
    ex2 = var + m * m                                # E[X^2]/T^2
    ez = 1.0 / lam - T * ((1.0 - q) / q) * p / (1.0 - (1.0 - p) * (1.0 - q))
    return delta + T * ex2 / (2.0 * m) + ez


def peak_fresh(T, p, lam, delta=0.0):
    """Conventional peak AoI: the age just before each INFORMATIVE delivery
    (a stale duplicate under always-transmit is not a peak). Over the
    success-to-success cycle X = T(K+G-1): delta + E[X] + E[Z']."""
    q = 1.0 - math.exp(-lam * T)
    ex = T * (1.0 / q + 1.0 / p - 1.0)
    ez = 1.0 / lam - T * ((1.0 - q) / q) * p / (1.0 - (1.0 - p) * (1.0 - q))
    return delta + ex + ez


def duty_whennew(T, d, p, lam):
    q = 1.0 - math.exp(-lam * T)
    return (d / T) * (1.0 / p) / (1.0 / q + 1.0 / p - 1.0)


def simulate(T, p, lam, policy, n_sp=400000, seed=1):
    """Event-driven Monte Carlo over n_sp service periods. Returns
    (time-average AoI, awake fraction of SPs)."""
    rng = random.Random(seed)
    t_arr = rng.expovariate(lam)      # next arrival time
    fresh = -1.0 / lam                # generation time of freshest held sample (warm start)
    delivered = fresh                 # generation time of freshest delivered sample
    area = 0.0
    awake = 0
    last_t = 0.0
    peak_sum, peaks = 0.0, 0
    for k in range(1, n_sp + 1):
        t = k * T
        # advance arrivals up to t
        while t_arr <= t:
            fresh = t_arr
            t_arr += rng.expovariate(lam)
        # AoI area from last_t to t with current delivered sample
        area += (t - delivered) ** 2 / 2 - (last_t - delivered) ** 2 / 2
        last_t = t
        has_new = fresh > delivered
        if policy == 'A' or has_new:
            awake += 1
            if rng.random() < p and has_new:
                # informative delivery: the age just before it is a peak
                peak_sum += t - delivered
                peaks += 1
                delivered = fresh
    return area / last_t, awake / n_sp, (peak_sum / peaks if peaks else float('nan'))


def check_properties():
    """Monotonicity, convexity, subhomogeneity of g_B(T) on a grid."""
    worst_sub = 0.0
    worst_sub_at = None
    nonmono = 0
    nonconvex = 0
    for p in (1.0, 0.8, 0.6, 0.4, 0.2):
        for lam in (0.05, 0.2, 1.0, 5.0, 20.0):
            Ts = [0.05 * 1.05 ** k for k in range(240)]   # T from 0.05 to ~6000
            g = [aoi_whennew(T, p, lam) for T in Ts]
            for a, b in zip(g, g[1:]):
                if b < a - 1e-12:
                    nonmono += 1
            for a, b, c in zip(g, g[1:], g[2:]):
                # geometric grid: check convexity in T via secant slopes
                pass
            # convexity on a finer linear grid around each T
            for T in Ts[::8]:
                h = 0.01 * T
                second = aoi_whennew(T + h, p, lam) - 2 * aoi_whennew(T, p, lam) + aoi_whennew(T - h, p, lam)
                if second < -1e-9 * aoi_whennew(T, p, lam):
                    nonconvex += 1
            for T in Ts[::4]:
                for c in (1.1, 1.25, 1.5, 1.75, 2.0):
                    ratio = aoi_whennew(c * T, p, lam) / (c * aoi_whennew(T, p, lam))
                    if ratio > worst_sub:
                        worst_sub = ratio
                        worst_sub_at = (p, lam, T, c)
    return nonmono, nonconvex, worst_sub, worst_sub_at


def main():
    quick = len(sys.argv) > 1 and sys.argv[1] == 'quick'
    n_sp = 100000 if quick else 400000
    print("Monte Carlo vs closed forms (delta = 0); rel. error in %")
    print("  p    lamT   | A: sim     formula  err  | B: sim     formula  err   duty_sim duty_formula")
    worst = 0.0
    worst_peak = 0.0
    for p in (1.0, 0.6, 0.4):
        for lamT in (0.1, 0.5, 1.0, 2.0, 5.0, 20.0):
            T = 1.0
            lam = lamT / T
            sa, _, pka = simulate(T, p, lam, 'A', n_sp)
            sb, awake, pkb = simulate(T, p, lam, 'B', n_sp)
            pk = peak_fresh(T, p, lam)
            worst_peak = max(worst_peak, 100 * abs(pka - pk) / pk, 100 * abs(pkb - pk) / pk)
            fa = aoi_always(T, p, lam)
            fb = aoi_whennew(T, p, lam)
            ea = 100 * abs(sa - fa) / fa
            eb = 100 * abs(sb - fb) / fb
            dsim = awake * 1.0          # d = T would give duty = awake fraction * d/T
            dform = duty_whennew(T, 1.0, p, lam) * T
            worst = max(worst, ea, eb)
            print(f"  {p:.1f}  {lamT:5.1f}  | {sa:8.4f} {fa:8.4f} {ea:5.2f} | {sb:8.4f} {fb:8.4f} {eb:5.2f}   {dsim:.4f}   {dform:.4f}")
    print(f"worst relative error: {worst:.2f}%")
    print(f"peak AoI at informative deliveries: worst error vs peak_fresh(): {worst_peak:.2f}% "
          f"(e.g. T=1, lam=0.1, p=0.6: {peak_fresh(1.0, 0.6, 0.1):.4f}; the success-epoch "
          f"average delta + T/p + 1/lam = {1 / 0.6 + 10:.4f} is NOT the peak AoI)")
    nonmono, nonconvex, worst_sub, at = check_properties()
    print(f"\npolicy-B cost g(T): non-monotone steps {nonmono}, non-convex points {nonconvex}, "
          f"max g(cT)/(c g(T)) = {worst_sub:.4f} at (p, lam, T, c) = {at}")
    print("limits: lamT -> inf gives T(1/p - 1/2) + 1/lam; lamT -> 0 gives 1/lam + T/2 (p = 1)")
    for p in (1.0, 0.5):
        print(f"  p={p}: g(T=1e-3, lam=1) = {aoi_whennew(1e-3, p, 1.0):.4f}, "
              f"g(T=1e3, lam=1)/T = {aoi_whennew(1e3, p, 1.0)/1e3:.4f} vs {1/p-0.5:.4f}")


if __name__ == "__main__":
    main()
