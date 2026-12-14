#!/usr/bin/env python3
"""Multi-link TWT (journal extension): machine check of the assign-then-pack chain.

Stations i = 0..N-1, links l = 0..m-1. On link l station i has SP duration
d_il = s_i / r_l + c_w (band rate factor r_l), age coefficient
c_il = w_i (1/p_il - 1/2) and energy floor f_il = d_il / rho_i. A station
is assigned to exactly one link; per link the single-link pipeline runs
(water-filling at target rho*, candidate-argmin power-of-two rounding,
best-of-uniform safeguard; packing is not replicated here -- Sec. 2 of the
notes certifies it per link).

Checks (random instances):
 (1) IDENTICAL links (r_l = 1, p_il = p_i): aggregate water-filling at
     target m is a lower bound on OPT; list scheduling of the density
     shares gives per-link load <= rho* + gamma; theorem:
       ALG <= (1 + gamma/rho*) / (rho* ln 2) * LB_agg.
     Must hold on every instance.
 (2) HETEROGENEOUS links: dual lower bound D(mu) (valid for any mu >= 0),
     exhaustive optimum over integral assignments of the density-1
     relaxation (OPT_A, a lower bound on OPT_m that is >= D), and the
     greedy-by-reduced-cost assignment followed by the per-link pipeline.
     Reports ALG / OPT_A against the bound; the a-priori theorem is for
     the Shmoys-Tardos rounding, which is not replicated, so a violation
     here is NOT a counterexample to the theorem, only to the greedy.

Usage: multilink.py [n_instances] [seed]
"""

import itertools
import math
import random
import sys

from lb_family import water_filling, round_with_anchor

LN2 = math.log(2.0)


def link_cost(a, T):
    return sum(ai * Ti for ai, Ti in zip(a, T))


def hg_link_cost(a, d, floors, target):
    """Single-link pipeline cost: water-filling at target, candidate-argmin
    anchor rounding, best-of-uniform safeguard. Returns (cost, ideal T)."""
    if not a:
        return 0.0, []
    T = water_filling(a, d, target, floors)
    tmin = min(T)
    best = float('inf')
    for Tc in T:
        fold = math.ceil(math.log2(Tc / tmin) - 1e-12)
        best = min(best, link_cost(a, round_with_anchor(T, Tc / 2 ** fold)))
    Tu = max(max(floors), sum(d))
    return min(best, sum(a) * Tu), T


class Instance:
    def __init__(self, rng, n, m, identical):
        self.n, self.m = n, m
        self.w = [rng.choice([1.0, 2.0, 4.0, 8.0]) for _ in range(n)]
        # budgets large enough that the link capacities bind (sum of shares ~ 2-4 x m rho*)
        self.rho = [rng.uniform(0.3, 0.9) for _ in range(n)]
        s = [rng.uniform(0.5, 2.0) for _ in range(n)]
        cw = 0.5
        r = [1.0] * m if identical else [1.0, 2.5, 4.0][:m]
        p = [[rng.uniform(0.5, 1.0) for _ in range(m)] for _ in range(n)]
        if identical:
            p = [[row[0]] * m for row in p]
        self.d = [[s[i] / r[l] + cw for l in range(m)] for i in range(n)]
        self.c = [[self.w[i] * (1 / p[i][l] - 0.5) for l in range(m)] for i in range(n)]
        self.f = [[self.d[i][l] / self.rho[i] for l in range(m)] for i in range(n)]

    def link_arrays(self, assign, l):
        idx = [i for i in range(self.n) if assign[i] == l]
        return ([self.c[i][l] for i in idx], [self.d[i][l] for i in idx],
                [self.f[i][l] for i in idx])

    # ---- lower bounds -------------------------------------------------
    def g(self, i, l, mu):
        """min_{T >= f} c T + mu d / T  and the minimizer."""
        T = max(self.f[i][l], math.sqrt(mu * self.d[i][l] / self.c[i][l]) if mu > 0 else 0.0)
        return self.c[i][l] * T + mu * self.d[i][l] / T, T

    def dual(self, mu, target):
        val = -target * sum(mu)
        load = [0.0] * self.m
        for i in range(self.n):
            best = min(range(self.m), key=lambda l: self.g(i, l, mu[l])[0])
            gv, T = self.g(i, best, mu[best])
            val += gv
            load[best] += self.d[i][best] / T
        return val, load

    def dual_lb(self, target, iters=4000):
        """Subgradient ascent on the concave dual; returns (best value, mu)."""
        # start from the aggregate single-link multiplier
        a = [min(self.c[i]) for i in range(self.n)]
        d = [min(self.d[i]) for i in range(self.n)]
        f = [min(self.f[i]) for i in range(self.n)]
        T0 = water_filling(a, d, target * self.m, f)
        free = [a[i] * T0[i] ** 2 / d[i] for i in range(self.n) if T0[i] > f[i] * (1 + 1e-9)]
        lam0 = max(free) if free else 0.0
        scale = max(lam0, max(a[i] * f[i] ** 2 / d[i] for i in range(self.n)))
        mu = [lam0] * self.m
        best, best_mu = self.dual(mu, target)[0], list(mu)
        for k in range(1, iters + 1):
            val, load = self.dual(mu, target)
            if val > best:
                best, best_mu = val, list(mu)
            # dD/dmu_l = load_l - target (concave dual, subgradient ascent)
            step = 0.5 * scale / math.sqrt(k)
            mu = [max(0.0, mu[l] + step * (load[l] - target) / max(target, 1e-9)) for l in range(self.m)]
        return best, best_mu

    def opt_assign(self, target=1.0):
        """Exhaustive integral relaxation: min over assignments of the sum of
        per-link water-filling costs at the given density target."""
        best = float('inf')
        for assign in itertools.product(range(self.m), repeat=self.n):
            cost = 0.0
            for l in range(self.m):
                a, d, f = self.link_arrays(assign, l)
                if a:
                    cost += link_cost(a, water_filling(a, d, target, f))
                if cost >= best:
                    break
            best = min(best, cost)
        return best

    # ---- algorithm ------------------------------------------------------
    def assign_identical(self, target):
        """Aggregate water-filling at target m rho*, then list scheduling of
        the shares (largest first, least-loaded link)."""
        a = [self.c[i][0] for i in range(self.n)]
        d = [self.d[i][0] for i in range(self.n)]
        f = [self.f[i][0] for i in range(self.n)]
        T = water_filling(a, d, target * self.m, f)
        share = [d[i] / T[i] for i in range(self.n)]
        order = sorted(range(self.n), key=lambda i: -share[i])
        load = [0.0] * self.m
        assign = [0] * self.n
        for i in order:
            l = min(range(self.m), key=lambda l: load[l])
            assign[i] = l
            load[l] += share[i]
        return assign, max(share), max(load), link_cost(a, T)

    def assign_greedy(self, target, mu, rule="rc-repair", tol=1e-6):
        """Heterogeneous rounding rules (all a posteriori certified):
        rc        : argmin_l g_il(mu_l), ties (relative tol) to the least-loaded link
        rc-cap    : as rc but only among links where the station still fits
                    under the target; least overload if it fits nowhere
        rc-repair : rc, then move stations off overloaded links to links
                    with room, cheapest reduced-cost increase first, until
                    no link is overloaded or no move fits"""
        shares = [[self.d[i][l] / self.g(i, l, mu[l])[1] for l in range(self.m)] for i in range(self.n)]
        gs = [[self.g(i, l, mu[l])[0] for l in range(self.m)] for i in range(self.n)]
        order = sorted(range(self.n), key=lambda i: -max(shares[i]))
        load = [0.0] * self.m
        assign = [0] * self.n
        for i in order:
            gmin = min(gs[i])
            ties = [l for l in range(self.m) if gs[i][l] <= gmin * (1 + tol)]
            if rule == "rc-cap":
                fits = [l for l in range(self.m) if load[l] + shares[i][l] <= target + 1e-12]
                l = min(fits, key=lambda l: (gs[i][l], load[l])) if fits else \
                    min(range(self.m), key=lambda l: load[l] + shares[i][l] - target)
            else:
                l = min(ties, key=lambda l: load[l])
            assign[i] = l
            load[l] += shares[i][l]
        if rule == "rc-repair":
            for _ in range(4 * self.n):
                over = [l for l in range(self.m) if load[l] > target + 1e-12]
                if not over:
                    break
                best = None
                for i in range(self.n):
                    l = assign[i]
                    if l not in over:
                        continue
                    for l2 in range(self.m):
                        if l2 == l or load[l2] + shares[i][l2] > target + 1e-12:
                            continue
                        dg = gs[i][l2] - gs[i][l]
                        if best is None or dg < best[0]:
                            best = (dg, i, l2)
                if best is None:
                    break
                _, i, l2 = best
                load[assign[i]] -= shares[i][assign[i]]
                assign[i] = l2
                load[l2] += shares[i][l2]
        gamma = max(shares[i][assign[i]] for i in range(self.n))
        return assign, gamma, max(load)

    def alg_cost(self, assign, target):
        return sum(hg_link_cost(*self.link_arrays(assign, l), target)[0] for l in range(self.m))


RULE = "rc-repair"


def case36(rule):
    """The sweep's 'het' population: 36 stations, uniform budget 0.1, weights
    1/8 alternating, 3 bands (airtime 0.85 / 0.36 / 0.27 ms + 0.5 ms wake
    overhead, p = 1). Prints the cost of each rule against the dual bound."""
    class Big(Instance):
        def __init__(self):
            self.n, self.m = 36, 3
            self.w = [8.0 if i % 2 else 1.0 for i in range(36)]
            self.rho = [0.1] * 36
            air = [0.851e-3, 0.363e-3, 0.272e-3]
            self.d = [[a + 0.5e-3 for a in air] for _ in range(36)]
            self.c = [[self.w[i] * 0.5 for _ in range(3)] for i in range(36)]
            self.f = [[self.d[i][l] / self.rho[i] for l in range(3)] for i in range(36)]
    inst = Big()
    d1, _ = inst.dual_lb(1.0)
    _, mu = inst.dual_lb(0.9)
    assign, gamma, maxload = inst.assign_greedy(0.9, mu, rule)
    alg = inst.alg_cost(assign, 0.9)
    loads = [0.0] * 3
    for i in range(36):
        loads[assign[i]] += inst.d[i][assign[i]] / inst.g(i, assign[i], mu[assign[i]])[1]
    print(f"    case36 {rule:10s}: ALG/D1 = {alg / d1:.3f}, gamma {gamma:.3f}, loads {[round(x, 2) for x in loads]}, "
          f"per link {[assign.count(l) for l in range(3)]}")


def main():
    global RULE
    if len(sys.argv) > 1 and sys.argv[1] == "case36":
        for rule in ("rc", "rc-cap", "rc-repair"):
            case36(rule)
        return
    n_inst = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    RULE = sys.argv[3] if len(sys.argv) > 3 else "best"
    target = 0.9
    print("(1) identical links: ALG vs bound (1 + gamma/rho*)/(rho* ln2) * LB_agg")
    worst = 0.0
    viol = 0
    for k in range(n_inst):
        n, m = rng.randint(4, 24), rng.choice([2, 3])
        inst = Instance(rng, n, m, identical=True)
        assign, gamma, maxload, lb = inst.assign_identical(target)
        assert maxload <= target + gamma + 1e-9, "Graham bound violated"
        alg = inst.alg_cost(assign, target)
        bound = (1 + gamma / target) / (target * LN2)
        ratio = alg / lb
        worst = max(worst, ratio / bound)
        viol += ratio > bound + 1e-9
    print(f"    {n_inst} instances, violations {viol}, worst ALG/(bound*LB) = {worst:.4f}")

    print("(2) heterogeneous links (r = 1, 2.5, 4): exhaustive OPT_A, dual LB, greedy ALG")
    print("    N  m   ALG/OPT_A  ALG/D1   OPT_A/D1  gamma  bound   overload")
    worst_opt = 0.0
    worst_gap = 0.0
    over_bound = 0
    rows = 0
    for k in range(n_inst):
        m = rng.choice([2, 3])
        n = rng.randint(4, 9 if m == 2 else 7)
        inst = Instance(rng, n, m, identical=False)
        d1, mu1 = inst.dual_lb(1.0)
        _, mu = inst.dual_lb(target)
        opt_a = inst.opt_assign(1.0)
        if RULE == "best":
            # best of the three greedy roundings by actual per-link pipeline cost
            cands = [inst.assign_greedy(target, mu, r) for r in ("rc", "rc-cap", "rc-repair")]
            costs = [inst.alg_cost(a, target) for a, _, _ in cands]
            k = min(range(3), key=lambda j: costs[j])
            assign, gamma, maxload = cands[k]
            alg = costs[k]
        else:
            assign, gamma, maxload = inst.assign_greedy(target, mu, RULE)
            alg = inst.alg_cost(assign, target)
        bound = (1 + gamma / target) / (target * LN2)
        r_opt, r_d1 = alg / opt_a, alg / d1
        worst_opt = max(worst_opt, r_opt)
        worst_gap = max(worst_gap, opt_a / d1)
        over_bound += r_opt > bound + 1e-9
        rows += 1
        if k < 12:
            print(f"    {n:2d} {m:2d}   {r_opt:7.4f}  {r_d1:7.4f}  {opt_a / d1:7.4f}  {gamma:5.3f}  {bound:5.3f}  {max(0.0, maxload - target):.3f}")
    print(f"    {rows} instances: worst ALG/OPT_A = {worst_opt:.4f}, worst OPT_A/D1 (integrality+duality gap) = {worst_gap:.4f}, "
          f"ALG/OPT_A above the ST bound on {over_bound} instances (greedy, not ST)")


if __name__ == "__main__":
    main()
