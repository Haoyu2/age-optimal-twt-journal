#!/usr/bin/env python3
"""Robustness to misestimated success probabilities (journal extension): the
price of planning with p_hat instead of the true p.

For a random population the single-link pipeline (water-filling at
rho* = 0.9, candidate-argmin power-of-two rounding, best-of-uniform) is
run with age coefficients computed from p_hat; the resulting periods are
costed with the TRUE coefficients and compared with the pipeline run on
the truth. Reported: the planning loss ratio cost(plan(p_hat), p) /
cost(plan(p), p) for a uniform bias and for per-station noise, and the
fraction of instances on which the rounded schedule did not change at
all (the schedule is a step function of the inputs).

Usage: robustness.py [n_instances] [seed] [regime]
regime: 'het' (default: heterogeneous budgets 0.04-0.12, mostly floor-bound)
or 'ubind' (uniform budget 0.12, capacity-bound: the relaxation decides).
"""

import math
import random
import sys

from lb_family import water_filling, round_with_anchor, reinvest_slack


def plan(a, d, floors, target=0.9):
    """Rounded periods of the single-link pipeline for coefficients a."""
    T = water_filling(a, d, target, floors)
    tmin = min(T)
    best, bestT = float('inf'), None
    for Tc in T:
        fold = math.ceil(math.log2(Tc / tmin) - 1e-12)
        Tr = round_with_anchor(T, Tc / 2 ** fold)
        c = sum(ai * Ti for ai, Ti in zip(a, Tr))
        if c < best:
            best, bestT = c, Tr
    Tu = max(max(floors), sum(d))
    if sum(a) * Tu < best:
        return [Tu] * len(a)
    # step 3c: reinvest the rounding slack into halved periods
    return reinvest_slack(a, d, floors, bestT, target)


def main():
    n_inst = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    regime = sys.argv[3] if len(sys.argv) > 3 else "het"
    print(f"regime {regime}")
    biases = [-0.5, -0.3, -0.1, 0.1, 0.3, 0.5]
    noises = [0.1, 0.3]
    print("planning loss ratio cost(plan(p_hat), p) / cost(plan(p), p); mean / max over instances;"
          " 'same' = schedules identical")
    for kind, levels in (("bias", biases), ("noise", noises)):
        for lvl in levels:
            ratios, same = [], 0
            for _ in range(n_inst):
                n = rng.randint(8, 32)
                w = [rng.choice([1.0, 2.0, 4.0, 8.0]) for _ in range(n)]
                p = [rng.uniform(0.4, 1.0) for _ in range(n)]
                d = [rng.uniform(1.0, 3.0) for _ in range(n)]
                rho = [0.12] * n if regime == "ubind" else [rng.uniform(0.04, 0.12) for _ in range(n)]
                floors = [d[i] / rho[i] for i in range(n)]
                a_true = [w[i] * (1 / p[i] - 0.5) for i in range(n)]
                if kind == "bias":
                    ph = [min(1.0, max(0.01, p[i] * (1 + lvl))) for i in range(n)]
                else:
                    ph = [min(1.0, max(0.01, p[i] * (1 + rng.uniform(-lvl, lvl)))) for i in range(n)]
                a_hat = [w[i] * (1 / ph[i] - 0.5) for i in range(n)]
                T_true = plan(a_true, d, floors)
                T_hat = plan(a_hat, d, floors)
                c_true = sum(a * T for a, T in zip(a_true, T_true))
                c_hat = sum(a * T for a, T in zip(a_true, T_hat))
                ratios.append(c_hat / c_true)
                same += all(abs(x - y) < 1e-9 * x for x, y in zip(T_true, T_hat))
            print(f"  {kind:5s} {lvl:+5.2f}: mean {sum(ratios) / len(ratios):.4f}  max {max(ratios):.4f}"
                  f"  same {100 * same / n_inst:5.1f}%")


if __name__ == "__main__":
    main()
