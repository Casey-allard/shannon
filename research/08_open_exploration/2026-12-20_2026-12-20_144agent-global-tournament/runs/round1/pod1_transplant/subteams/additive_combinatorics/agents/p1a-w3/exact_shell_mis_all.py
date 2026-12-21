#!/usr/bin/env python3
"""Exact maximum B_d-difference-avoiding subset inside every integer-sum-of-squares
sphere shell for d=2,3,4,5, via 0-1 MILP (HiGHS through scipy.optimize.milp).
Deterministic exact integer proof witness per shell; prints JSON lines.
Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error exact_shell_mis_all.py
"""
from __future__ import annotations
import itertools, json, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
from explore import sumsq_labels
from explore_repairs import sphere_points


def mis_milp(pts, d):
    n = len(pts)
    if n == 0:
        return 0
    pts_t = [tuple(int(v) for v in p) for p in pts]
    idx = {p: i for i, p in enumerate(pts_t)}
    offs = [b for b in itertools.product((-1, 0, 1), repeat=d) if any(b)]
    edges = []
    for i, p in enumerate(pts_t):
        for b in offs:
            q = tuple((p[j] + b[j]) % 7 for j in range(d))
            j = idx.get(q)
            if j is not None and j > i:
                edges.append((i, j))
    if not edges:
        return n
    A = lil_matrix((len(edges), n))
    for row, (i, j) in enumerate(edges):
        A[row, i] = 1
        A[row, j] = 1
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A.tocsr(), -np.inf, 1.0),
               options={"time_limit": 60.0, "presolve": True, "mip_rel_gap": 0.0})
    assert res.status == 0 and res.x is not None, (res.status, str(res.message))
    x = np.rint(res.x).astype(int)
    sol = [i for i in range(n) if x[i] == 1]
    eset = set(edges)
    for a, b in itertools.combinations(sol, 2):
        assert (a, b) not in eset
    return len(sol)


def main():
    t0 = time.time()
    for d in (2, 3, 4, 5):
        labels = sumsq_labels(d)
        sizes = np.bincount(labels.ravel(), minlength=36 * d + 1)
        results = []
        for r in range(36 * d + 1):
            if sizes[r] == 0:
                continue
            val = mis_milp(sphere_points(d, int(r)), d)
            results.append((val, int(r), int(sizes[r])))
        results_sorted = sorted(results, reverse=True)
        print(json.dumps({
            "d": d,
            "max_shell_size": int(sizes.max()),
            "best_exact_MIS_over_all_shells": results_sorted[0],
            "top10": results_sorted[:10],
            "num_shells_solved": len(results),
            "elapsed_seconds": round(time.time() - t0, 3),
        }), flush=True)


if __name__ == "__main__":
    main()
