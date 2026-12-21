#!/usr/bin/env python3
"""Inspect promising sampled H: many greedy orders + exact MILP alpha."""
import json, sys, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
from quotient_lib import *

def exact_alpha_milp(F, verbose=False):
    Fset = set(int(x) for x in F)
    rows = []; cols = []; vals = []
    r = 0
    # edges u<v where DIGITS[v]-DIGITS[u] in F
    # use vectorized: for each v, forbidden previous u with DIFF_TABLE[v,u] in F
    # build sparse constraints
    for v in range(343):
        idx = DIFF_TABLE[v]
        mask = np.isin(idx, F) & (np.arange(343) < v)
        us = np.nonzero(mask)[0]
        for u in us:
            rows += [r, r]; cols += [int(u), v]; vals += [1.0, 1.0]; r += 1
    A = coo_matrix((vals, (rows, cols)), shape=(r, 343)).tocsr()
    c = -np.ones(343)
    res = milp(c=c, integrality=np.ones(343), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, np.ones(r)),
               options={"time_limit": 120.0, "mip_rel_gap": 0.0})
    return {"status": int(res.status), "message": res.message, "fun": None if res.fun is None else int(round(-res.fun)),
            "n_edges": r, "mip_gap": None if res.mip_gap is None else float(res.mip_gap),
            "x": None if res.x is None else [int(i) for i in np.nonzero(res.x > 0.5)[0]]}

if __name__ == "__main__":
    data = json.loads(open("sample_pairs_results.json").read())
    rng = np.random.default_rng(999)
    for entry in data:
        bi = entry["bestinfo"]
        if bi is None: continue
        p, q = entry["pair"]
        r1, r2, K = build_rows(p, q, bi["vals"])
        F = compute_F_full(r1, r2, K, p, q)
        print("==", (p, q), "vals", bi["vals"], "|F|", len(F))
        best = 0; bestsel = None; t0 = time.time()
        for o in range(3000):
            sel = greedy(rng.permutation(343), F)
            if len(sel) > best:
                best = len(sel); bestsel = sel
                print("  order", o, "best", best, "t", round(time.time()-t0, 1), flush=True)
        print("  final greedy best", best, "indep", is_independent(bestsel, F))
        t0 = time.time()
        em = exact_alpha_milp(F)
        print("  MILP", {k: v for k, v in em.items() if k != "x"}, "t", round(time.time()-t0, 1), flush=True)
        if em["x"] is not None:
            print("  MILP sel check", is_independent(em["x"], F))
