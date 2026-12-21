#!/usr/bin/env python3
"""Exact maximum independent subset inside integer sphere shells via scipy milp (HiGHS)."""
from __future__ import annotations
import itertools, json, sys, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
from explore import sumsq_labels
from explore_repairs import sphere_points


def mis_milp(pts, d, time_limit=30.0):
    n = len(pts)
    if n == 0:
        return 0, []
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
        return n, list(range(n))
    A = lil_matrix((len(edges), n))
    for row, (i, j) in enumerate(edges):
        A[row, i] = 1
        A[row, j] = 1
    A = A.tocsr()
    c = -np.ones(n)
    res = milp(c=c, integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, 1.0),
               options={"time_limit": time_limit, "presolve": True, "mip_rel_gap": 0.0})
    if res.x is None:
        return None, None
    x = np.rint(res.x).astype(int)
    sol = [i for i in range(n) if x[i] == 1]
    # independent check
    eset = set(edges)
    for a, b in itertools.combinations(sol, 2):
        assert (a, b) not in eset
    return len(sol), sol


def main():
    t0 = time.time()
    for d in [3, 4]:
        labels = sumsq_labels(d)
        maxr = 36 * d
        sizes = np.bincount(labels.ravel(), minlength=maxr + 1)
        best = (0, None, None)
        results = []
        for r in range(maxr + 1):
            if sizes[r] == 0:
                continue
            pts = sphere_points(d, r)
            val, _ = mis_milp(pts, d)
            results.append((val, int(r), int(sizes[r])))
            if val is not None and val > best[0]:
                best = (val, int(r), int(sizes[r]))
        results.sort(reverse=True)
        print(json.dumps({"d": d, "max_shell": int(sizes.max()), "best": best,
                          "top10": results[:10], "elapsed": time.time() - t0}), flush=True)
    # a few largest d=5 shells
    d = 5
    labels = sumsq_labels(d)
    maxr = 36 * d
    sizes = np.bincount(labels.ravel(), minlength=maxr + 1)
    for r in np.argsort(sizes)[::-1][:8]:
        pts = sphere_points(d, int(r))
        t1 = time.time()
        val, _ = mis_milp(pts, d, time_limit=20.0)
        print(json.dumps({"d": d, "r": int(r), "shell_size": int(sizes[r]),
                          "exact_MIS": val, "sec": round(time.time() - t1, 2)}), flush=True)
    print("total", time.time() - t0)


if __name__ == "__main__":
    main()
