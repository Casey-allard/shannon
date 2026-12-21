#!/usr/bin/env python3
"""Rigorous LP upper bounds for alpha(C7^5).

1. Delsarte LP on the 4-class product association scheme of Z_7^5:
   variables x_pi >= 0 for the 56 coordinate-permutation orbit classes pi of
   distance patterns a=(a_0..a_4) in {0,1,2,3}^5, with x_{class(0..0)}=1 and
   for every character type k in {0,1,2,3}^5:
       sum_pi x_pi * C[k,pi] >= 0,
   C[k,pi] = (1/v_pi) * sum_{a in class pi} prod_j 2cos(2*pi*a_j*k_j/7).
   Maximize sum_pi mult_pi * x_pi = M.  Every independent set yields a feasible
   inner distribution with M=|S|, so the LP optimum is an upper bound.
2. Clique-cover LP: maximal cliques = products of 5 edges of C7 (32 vertices,
   7^5 cliques).  By translation invariance optimum = 7^5/32 = 525.21875.
3. Edge-LP: 7^5/2 = 8403.5.
"""
from __future__ import annotations
import json, sys, time, math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent


def delsarte_lp():
    from scipy.optimize import linprog
    pats = []
    for c0 in range(6):
        for c1 in range(6 - c0):
            for c2 in range(6 - c0 - c1):
                c3 = 5 - c0 - c1 - c2
                pats.append((c0, c1, c2, c3))
    pidx = {p: i for i, p in enumerate(pats)}
    mult = [math.factorial(5) // (math.factorial(a) * math.factorial(b) *
                                  math.factorial(c) * math.factorial(d))
            for (a, b, c, d) in pats]
    val = [1 ** a * 2 ** b * 2 ** c * 2 ** d for (a, b, c, d) in pats]
    s = np.zeros((4, 4))
    for k in range(4):
        for a in range(4):
            s[a, k] = 1.0 if a == 0 else 2 * np.cos(2 * np.pi * a * k / 7)
    # all distance patterns a in {0,1,2,3}^5: 1024
    Aall = np.array(np.meshgrid(*([np.arange(4)] * 5), indexing="ij")).reshape(5, -1).T
    cls_of_a = np.array([pidx[tuple(int(np.sum(Aall[i] == c)) for c in range(4))]
                         for i in range(len(Aall))])
    # character type patterns k in {0,1,2,3}^5: 1024
    Kall = np.array(np.meshgrid(*([np.arange(4)] * 5), indexing="ij")).reshape(5, -1).T
    C = np.zeros((len(Kall), len(pats)))
    for ki, k in enumerate(Kall):
        lam = np.ones(len(Aall))
        for j in range(5):
            lam *= s[Aall[:, j], k[j]]
        for pi in range(len(pats)):
            C[ki, pi] = lam[cls_of_a == pi].sum() / val[pi]
    i0 = pidx[(5, 0, 0, 0)]
    c = -np.array(mult, dtype=float)
    A_ub = -C
    b_ub = np.zeros(len(Kall))
    A_eq = np.zeros((1, len(pats)))
    A_eq[0, i0] = 1.0
    b_eq = np.array([1.0])
    bounds = [(0, None)] * len(pats)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq,
                  bounds=bounds, method="highs")
    print("Delsarte LP status:", res.status, res.message)
    print("Delsarte LP upper bound alpha <= %.10f" % (-res.fun))
    x = res.x
    print("x_0 =", x[i0], " n_vars", len(pats), " n_constraints", len(Kall))
    print("min dual slack:", float((C @ x).min()), " min x:", float(x.min()))
    # also print active structure
    return {"status": int(res.status), "upper_bound": float(-res.fun),
            "message": str(res.message), "n_vars": len(pats),
            "n_dual_constraints": len(Kall),
            "x_i0": float(x[i0]), "min_slack": float((C @ x).min())}


def main():
    t0 = time.time()
    out = {}
    out["delsarte_lp"] = delsarte_lp()
    out["clique_lp_upper_bound"] = 7 ** 5 / 32.0
    out["clique_lp_note"] = (
        "max sum y_v s.t. clique sums<=1 over all 7^5 maximal cliques (products "
        "of 5 edges, 32 vertices); translation-invariant uniform y=1/32 is optimal, value 16807/32")
    out["edge_lp_upper_bound"] = 7 ** 5 / 2.0
    out["vartheta_prior_upper_bound_float"] = 3.3176672073940954 ** 5
    out["time"] = time.time() - t0
    with open(HERE / "lp_bounds.json", "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
