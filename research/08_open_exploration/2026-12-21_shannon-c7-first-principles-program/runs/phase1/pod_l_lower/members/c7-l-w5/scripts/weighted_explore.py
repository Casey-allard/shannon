#!/usr/bin/env python3
"""Direction (3): non-integer / fractional weights and weighted theta.

Explores weighted conflict graphs on C7, C7^2, and signed-permutation orbit
graphs with real weights drawn from Delsarte LP primal/dual data and random
Dirichlet samples.  Output: outputs/weighted_explore.json
"""
import itertools
import json
import math
import os
import random
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from theta_common import (THETA7, theta_weighted, alpha_weighted, conflict_matrix,
                          is_independent, block_system_from_versions)

TH = THETA7
EDGES_C7 = [(i, (i + 1) % 7) for i in range(7)]


def typ(v):
    c = [min(int(x) % 7, 7 - int(x) % 7) for x in v]
    return (c.count(0), c.count(1), c.count(2), c.count(3))


def main():
    outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "outputs")
    os.makedirs(outdir, exist_ok=True)
    report = {"theta": TH}
    rng = np.random.default_rng(20261221)

    # ---- 1. random weights on C7: full support vs support with a zero ----
    def sample_stats(full_support=True, trials=40):
        ratios = []
        th_vals = []
        al_vals = []
        for _ in range(trials):
            w = rng.dirichlet(np.ones(7))
            if not full_support:
                k = int(rng.integers(0, 7))
                w[k] = 0.0
                if w.sum() == 0:
                    continue
            thw, st = theta_weighted(EDGES_C7, w)
            alw, ch, msg = alpha_weighted(7, EDGES_C7, w, time_limit=5)
            if thw is None or alw is None:
                continue
            ratios.append(thw / alw)
            th_vals.append(thw)
            al_vals.append(alw)
        return {
            "trials": len(ratios),
            "ratio_min": float(min(ratios)), "ratio_max": float(max(ratios)),
            "ratio_mean": float(np.mean(ratios)),
            "n_ratio_eq_1": int(sum(1 for r in ratios if abs(r - 1) < 1e-6)),
            "theta_w_min_max": [float(min(th_vals)), float(max(th_vals))],
            "alpha_w_min_max": [float(min(al_vals)), float(max(al_vals))],
        }
    report["random_weights_C7"] = {
        "full_support": sample_stats(True, 40),
        "one_zero_coordinate": sample_stats(False, 40),
    }
    print("random full support:", report["random_weights_C7"]["full_support"], flush=True)
    print("random zero coord:", report["random_weights_C7"]["one_zero_coordinate"],
          flush=True)

    # ---- 2. Delsarte LP orbit fractional weights at m=2 ----
    primal = {
        (0, 0, 0, 2): 0.5094986420741333,
        (0, 0, 1, 1): 2.9810027158517336,
        (0, 0, 2, 0): 0.6353344147881906,
        (0, 1, 1, 0): 2.799164755798782,
        (1, 0, 0, 1): 1.4275834715688367,
        (1, 0, 1, 0): 1.654331698936458,
    }
    verts2 = list(itertools.product(range(7), repeat=2))
    edges2 = conflict_matrix(verts2, 2)
    w_a = np.array([primal.get(typ(v), 0.0) for v in verts2])
    # orbit size of v under signed perms at m=2
    def osize(v):
        c = [min(int(x) % 7, 7 - int(x) % 7) for x in v]
        n0, n1, n2, n3 = c.count(0), c.count(1), c.count(2), c.count(3)
        from math import factorial
        return (factorial(2) // (factorial(n0) * factorial(n1) * factorial(n2) * factorial(n3))
                * 2 ** (n1 + n2 + n3))
    w_ao = np.array([primal.get(typ(v), 0.0) / osize(v) for v in verts2])
    w_ao2 = w_a * np.array([osize(v) for v in verts2])
    report["delsarte_fractional_weights_m2"] = {}
    for name, w in [("a_type_per_vertex", w_a), ("a_type_over_orbit", w_ao),
                    ("a_type_times_orbit", w_ao2)]:
        thw, st = theta_weighted(edges2, w)
        report["delsarte_fractional_weights_m2"][name] = {
            "sum_w": float(w.sum()), "theta_w": thw,
            "sqrt_theta_w": thw ** 0.5 if thw else None,
            "theta_squared": TH ** 2,
        }
        print(f"m=2 fractional {name}: sum={w.sum():.6f} theta_w={thw:.6f} "
              f"root={thw**0.5:.6f}", flush=True)

    # ---- 3. orbit conflict graph at m=2 with LP-derived real weights ----
    # Orbits of signed permutations on Z7^2.
    types = sorted(set(typ(v) for v in verts2))
    orbits = {t: [v for v in verts2 if typ(v) == t] for t in types}
    tidx = {t: i for i, t in enumerate(types)}
    # adjacency between orbits if some pair of words is related (distinct)
    adj = set()
    for i, ti in enumerate(types):
        for j, tj in enumerate(types):
            conflict = False
            for x in orbits[ti]:
                for y in orbits[tj]:
                    if x != y and all(((x[k] - y[k]) % 7) in (0, 1, 6) for k in range(2)):
                        conflict = True
                        break
                if conflict:
                    break
            if conflict:
                adj.add((min(i, j), max(i, j)))
    Eorb = sorted(adj)
    report["orbit_graph_m2"] = {
        "types": [list(t) for t in types],
        "edges": Eorb,
        "independent_orbits": [list(t) for t in types if is_independent(orbits[t], 2)],
    }
    # weight variants on all 10 orbit vertices
    lpweights = {
        "uniform_orbit_size": [float(len(orbits[t])) for t in types],
        "primal_a_t": [float(primal.get(t, 0.0)) for t in types],
        "primal_a_t_times_orbit": [float(primal.get(t, 0.0) * len(orbits[t])) for t in types],
        "dual_multiplier_product": None,
    }
    a1 = TH + (7 - TH) * math.cos(2 * math.pi / 7)
    b1 = TH + (7 - TH) * math.cos(4 * math.pi / 7)
    mult = {0: 7.0, 1: a1, 2: b1, 3: 0.0}
    lpweights["dual_multiplier_product"] = [
        float(np.prod([mult[c] for c in t])) for t in types]
    report["orbit_graph_m2"]["weight_tests"] = {}
    for name, w in lpweights.items():
        thw, st = theta_weighted(Eorb, w)
        alw, ch, msg = alpha_weighted(len(types), Eorb, w, time_limit=5)
        report["orbit_graph_m2"]["weight_tests"][name] = {
            "theta_w": thw, "alpha_w": alw,
            "root_theta_w": thw ** 0.5 if thw else None,
            "theta_squared": TH ** 2,
        }
        print(f"orbit m=2 {name}: theta_w={thw:.6f} alpha={alw:.6f} "
              f"root={thw**0.5:.6f}", flush=True)

    # ---- 4. additivity / scale check of weighted theta ----
    # theta_{c w} = c theta_w ; theta_{w+w'} <= theta_w + theta_{w'} (concavity)
    w1 = np.array([0.2, 0.5, 1.1, 0.3, 0.7, 0.1, 0.9])
    w2 = np.array([0.4, 0.2, 0.3, 0.6, 0.2, 0.8, 0.5])
    t1, _ = theta_weighted(EDGES_C7, w1)
    t2, _ = theta_weighted(EDGES_C7, w2)
    tsum, _ = theta_weighted(EDGES_C7, w1 + w2)
    tscale, _ = theta_weighted(EDGES_C7, 3.5 * w1)
    report["weighted_theta_functional"] = {
        "theta_w1": t1, "theta_w2": t2, "theta_w1_plus_w2": tsum,
        "subadditivity_gap": tsum - (t1 + t2),
        "scale_error": tscale - 3.5 * t1,
    }
    print("functional:", report["weighted_theta_functional"], flush=True)

    with open(os.path.join(outdir, "weighted_explore.json"), "w") as f:
        json.dump(report, f, indent=2)
    print("wrote weighted_explore.json")


if __name__ == "__main__":
    main()
