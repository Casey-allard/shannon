#!/usr/bin/env python3
"""Track M3 — certified fractional clique-cover number chi_f-bar(G) = alpha_f(G) (clique LP) of an induced
subgraph of C_7^5, via HiGHS on ALL maximal cliques, with a rational dual certificate:
   any y >= 0 on cliques with sum_{C ni v} y_C >= 1 for all v gives  chi_f-bar(G) <= sum_C y_C,
   any x >= 0 with sum_{v in C} x_v <= 1 for all maximal C gives    alpha_f(G) >= sum_v x_v.
Both are re-checked in exact rational arithmetic after rounding to denominators <= 10^6.
Use: alpha(G (x) H) <= alpha(H) * chi_f-bar(G)."""
import json
import sys
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix


def graph(P):
    D = np.abs(P[:, None, :] - P[None, :, :])
    D = np.minimum(D, 7 - D)
    A = np.all(D <= 1, axis=2)
    np.fill_diagonal(A, False)
    return {i: set(np.nonzero(A[i])[0].tolist()) for i in range(len(P))}


def find_cliques(adj, verts):
    """Bron-Kerbosch with pivoting: all maximal cliques of adj restricted to verts."""
    out = []

    def bk(R, Pset, Xset):
        if not Pset and not Xset:
            out.append(R)
            return
        u = max(Pset | Xset, key=lambda w: len(adj[w] & Pset))
        for v in list(Pset - adj[u]):
            bk(R + [v], Pset & adj[v], Xset & adj[v])
            Pset = Pset - {v}
            Xset = Xset | {v}

    bk([], set(verts), set())
    return out


def main(path, out):
    P = np.loadtxt(path, dtype=np.int64)
    G = graph(P)
    core = [v for v in G if len(G[v]) > 0]
    iso = len(G) - len(core)
    idx = {v: i for i, v in enumerate(core)}
    cl = [sorted(idx[v] for v in c) for c in find_cliques(G, core)]
    n, m = len(core), len(cl)
    A = lil_matrix((m, n))
    for r, c in enumerate(cl):
        for v in c:
            A[r, v] = 1.0
    A = A.tocsr()
    # primal: max 1.x  s.t. A x <= 1, x >= 0
    pr = linprog(-np.ones(n), A_ub=A, b_ub=np.ones(m), bounds=(0, None), method="highs")
    # dual:   min 1.y  s.t. A^T y >= 1, y >= 0
    du = linprog(np.ones(m), A_ub=-A.T.tocsr(), b_ub=-np.ones(n), bounds=(0, None), method="highs")
    # exact rational verification
    xr = [Fraction(float(v)).limit_denominator(10 ** 6) for v in pr.x]
    xr = [max(Fraction(0), v) for v in xr]
    viol = max(sum(xr[v] for v in c) for c in cl)
    if viol > 1:
        xr = [v / viol for v in xr]
    lb = sum(xr)
    yr = [max(Fraction(0), Fraction(float(v)).limit_denominator(10 ** 6)) for v in du.x]
    cov = [Fraction(0)] * n
    for r, c in enumerate(cl):
        if yr[r]:
            for v in c:
                cov[v] += yr[r]
    mincov = min(cov)
    ub = sum(yr) / mincov
    res = {"file": path, "n": len(P), "iso": iso, "core_n": n, "maximal_cliques": m,
           "clique_size_hist": {int(k): int(v) for k, v in zip(*np.unique([len(c) for c in cl], return_counts=True))},
           "alpha_f_core_LB_exact": float(lb), "chi_f_bar_core_UB_exact": float(ub),
           "highs_primal": float(-pr.fun), "highs_dual": float(du.fun),
           "alpha_f_total": iso + float(ub)}
    with open(out, "w") as f:
        json.dump(res, f, indent=1)
    print(json.dumps(res))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
