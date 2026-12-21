#!/usr/bin/env python3
"""Exact MILP (HiGHS via scipy.optimize.milp) for max independent set in a
k=1 coset-quotient graph (N=2401 vertices, edges = pairs in conflict set D)."""
from __future__ import annotations

import json
import sys
import time

import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import milp, LinearConstraint, Bounds

N = 2401


def build_edges(F):
    """Return (eu, ev) arrays for edges {u, u+f} (undirected, u<v)."""
    from mis_tools import COORDS, W
    eu = []
    ev = []
    seen = set()
    for f in F:
        # canonical: only add if f > -f lexicographically to halve, or use set
        g = np.array(f, dtype=np.int64)
        nb = (COORDS + g[None, :]) % 7
        nidx = (nb @ W).tolist()
        for u in range(N):
            v = int(nidx[u])
            if u < v:
                eu.append(u)
                ev.append(v)
            elif v < u:
                pass
    # dedupe (each edge may be generated once because F symmetric)
    pairs = sorted(set(zip(eu, ev)))
    eu = np.array([p[0] for p in pairs], dtype=np.int64)
    ev = np.array([p[1] for p in pairs], dtype=np.int64)
    return eu, ev


def solve_mis(F, time_limit=60.0, fix_zero=False, target=None, verbose=True):
    """If target given: feasibility of alpha >= target (still maximize)."""
    eu, ev = build_edges(F)
    E = len(eu)
    t0 = time.time()
    rows = np.concatenate([np.arange(E), np.arange(E)])
    cols = np.concatenate([eu, ev])
    data = np.ones(2 * E, dtype=np.float64)
    A = coo_matrix((data, (rows, cols)), shape=(E, N)).tocsr()
    c = -np.ones(N)
    integrality = np.ones(N)
    lb = np.zeros(N)
    ub = np.ones(N)
    if fix_zero:
        lb[0] = 1.0
        for f in F:
            # index of f
            idx = int(f[0]) + 7 * int(f[1]) + 49 * int(f[2]) + 343 * int(f[3])
            ub[idx] = 0.0
    opts = {"time_limit": float(time_limit), "mip_rel_gap": 0.0}
    cons = [LinearConstraint(A, -np.inf * np.ones(E), np.ones(E))]
    if target is not None:
        cons.append(LinearConstraint(np.ones((1, N)), float(target), np.inf))
    res = milp(c=c, integrality=integrality, bounds=Bounds(lb, ub),
               constraints=cons, options=opts)
    out = {"status": int(res.status), "message": str(res.message),
           "time_s": round(time.time() - t0, 2), "n_edges": E}
    if res.x is not None:
        x = np.rint(res.x).astype(int)
        sel = np.nonzero(x)[0]
        out["size"] = int(len(sel))
        out["selected"] = [int(v) for v in sel]
        out["mip_bound"] = float(getattr(res, "mip_dual_bound", float("nan")))
        out["mip_gap"] = float(getattr(res, "mip_gap", float("nan")))
    if verbose:
        print(json.dumps({k: v for k, v in out.items() if k != "selected"}), flush=True)
    return out


if __name__ == "__main__":
    with open("line_stats.json") as f:
        LS = json.load(f)
    valid = [r for r in LS["lines"] if r["valid"]]
    # pick by argv: line index in valid (sorted by deg asc)
    valid.sort(key=lambda r: (r["deg"], -r["lam_min"]))
    idx = int(sys.argv[1]) if len(sys.argv) > 1 else -1
    tl = float(sys.argv[2]) if len(sys.argv) > 2 else 60.0
    r = valid[idx]
    print("line", r["v"], "deg", r["deg"], "lam_min", r["lam_min"], flush=True)
    out = solve_mis(r["F"], time_limit=tl)
    with open(f"milp_line_{idx}.json", "w") as f:
        json.dump({"line": r, "milp": out}, f, indent=1)
