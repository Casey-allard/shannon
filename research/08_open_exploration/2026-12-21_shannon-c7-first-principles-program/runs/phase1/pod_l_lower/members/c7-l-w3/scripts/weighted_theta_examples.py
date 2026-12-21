#!/usr/bin/env python3
"""
weighted_theta_examples.py -- calibration and noninteger-weight checks for the
vertex-weighted Lovasz theta theta_lambda(G) defined by orthonormal reps.

Outputs: outputs/weighted_theta_examples.json
"""
import itertools
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)

TH = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))


def cycle_adj(n):
    a = [[False] * n for _ in range(n)]
    for i in range(n):
        a[i][(i + 1) % n] = a[(i + 1) % n][i] = True
    return a


def alpha_w(adj, w):
    s = len(w)
    best = 0.0
    for mask in range(1 << s):
        S = [i for i in range(s) if mask >> i & 1]
        if all(not adj[i][j] for i, j in itertools.combinations(S, 2)):
            best = max(best, sum(w[i] for i in S))
    return best


def main():
    from wtheta_lib import wtheta
    out = {"theta_C7": TH, "results": {}}
    tests = []
    # 1 C5 unit
    tests.append(("C5_unit", cycle_adj(5), [1] * 5, math.sqrt(5)))
    # 2 C7 unit (universal singleton block system at m=1)
    tests.append(("C7_unit", cycle_adj(7), [1] * 7, TH))
    # 3 edgeless K2 weights (1,2)
    tests.append(("edgeless2_1_2", [[False, False], [False, False]], [1, 2], 3.0))
    # 4 complete K2 weights (1,2)
    tests.append(("K2_1_2", [[False, True], [True, False]], [1, 2], 2.0))
    # 5 disjoint union K2(w 2,3) + K3(w 1,4,2): theta_w = max(2,3)+max(1,4,2)=7
    adj5 = [[False] * 5 for _ in range(5)]
    for i in range(2):
        for j in range(2):
            if i != j:
                adj5[i][j] = True
    for i in range(2, 5):
        for j in range(2, 5):
            if i != j:
                adj5[i][j] = True
    tests.append(("clique_union_K2_K3", adj5, [2, 3, 1, 4, 2], 7.0))
    # 6 C4 unit (perfect, theta=alpha=2)
    tests.append(("C4_unit", cycle_adj(4), [1, 1, 1, 1], 2.0))
    # 7 C5 nonuniform weights (1,1.2,1,1.2,1): theta_w > alpha_w (strict)
    w7 = [1, 1.2, 1, 1.2, 1]
    tests.append(("C5_weights_1_1p2_1_1p2_1", cycle_adj(5), w7, None))
    # 8 homogeneity: C5 weights 2.5*1 -> 2.5 sqrt5
    tests.append(("C5_scaled_2p5", cycle_adj(5), [2.5] * 5, 2.5 * math.sqrt(5)))
    # 9 C7 weights (1,1,1,1,1,1,0.5) (fractional/perturbed)
    tests.append(("C7_weights_one_half", cycle_adj(7), [1, 1, 1, 1, 1, 1, 0.5], None))
    # 10 C7 weights 1 except one 1.2
    tests.append(("C7_weights_one_1p2", cycle_adj(7), [1.2, 1, 1, 1, 1, 1, 1], None))
    for name, adj, w, expected in tests:
        r = wtheta(adj, w, iters=26, tol=2e-5)
        aw = alpha_w(adj, w) if len(w) <= 7 else None
        rec = {"theta_w_upper": r["theta_w_upper"], "theta_w_lower": r["theta_w_lower"],
               "alpha_w": aw, "weights": w,
               "n_vertices": len(w)}
        if expected is not None:
            rec["expected"] = expected
            rec["abs_err"] = abs(r["theta_w_upper"] - expected)
        out["results"][name] = rec
        print(name, rec, flush=True)
    # pairwise comparisons
    out["comparisons"] = {
        "C7_decrease_one_weight_strictly_below_theta":
            out["results"]["C7_weights_one_half"]["theta_w_upper"] < TH - 1e-4,
        "C7_increase_one_weight_above_theta":
            out["results"]["C7_weights_one_1p2"]["theta_w_upper"] > TH + 1e-4,
        "C5_nonuniform_theta_w_gt_alpha_w":
            out["results"]["C5_weights_1_1p2_1_1p2_1"]["theta_w_upper"] > out["results"]["C5_weights_1_1p2_1_1p2_1"]["alpha_w"] + 1e-3,
        "C5_scaling_homogeneity_err":
            abs(out["results"]["C5_scaled_2p5"]["theta_w_upper"] - 2.5 * math.sqrt(5)),
    }
    with open(os.path.join(OUT, "weighted_theta_examples.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out["comparisons"], indent=2))


if __name__ == "__main__":
    main()
