#!/usr/bin/env python3
"""Exact alpha(C7^2) and alpha(C7^3) by integer MILP (HiGHS via scipy.milp),
plus explicit maximum independent codes saved as point lists.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error small_alpha.py
"""
import itertools
import json

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

W = ("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
     "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/"
     "runs/round1/pod3_lower_bound/agents/qd-p3-w04")


def conf(u, v):
    for a, b in zip(u, v):
        d = (a - b) % 7
        if d > 3:
            d = 7 - d
        if d > 1:
            return False
    return True


def solve_alpha(d, time_limit=None):
    pts = list(itertools.product(range(7), repeat=d))
    idx = {p: i for i, p in enumerate(pts)}
    n = len(pts)
    rows, cols = [], []
    r = 0
    # adjacency (distinct confusable pairs)
    edges = []
    Boff = list(itertools.product((-1, 0, 1), repeat=d))
    seen = set()
    for p in pts:
        i = idx[p]
        for off in Boff:
            if not any(off):
                continue
            q = tuple((p[k] + off[k]) % 7 for k in range(d))
            j = idx[q]
            if i < j and (i, j) not in seen:
                seen.add((i, j))
                edges.append((i, j))
    for i, j in edges:
        rows += [r, r]
        cols += [i, j]
        r += 1
    A = coo_matrix((np.ones(2 * len(edges)), (rows, cols)), shape=(len(edges), n)).tocsr()
    c = -np.ones(n)
    opts = {"mip_rel_gap": 0.0, "presolve": True}
    integrality = np.ones(n)
    bounds = Bounds(0, 1)
    constraints = LinearConstraint(A, -np.inf, np.ones(len(edges)))
    res = milp(c=c, integrality=integrality, bounds=bounds,
               constraints=constraints, options=opts)
    assert res.success, res.message
    alpha = int(round(-res.fun))
    x = np.round(res.x).astype(int)
    code = [pts[i] for i in range(n) if x[i] == 1]
    assert len(code) == alpha
    # exact independence check
    for i in range(len(code)):
        for j in range(i + 1, len(code)):
            assert not conf(code[i], code[j]), (code[i], code[j])
    return alpha, code, {"n_vertices": n, "n_edges": len(edges), "status": int(res.status),
                         "mip_gap": float(res.mip_gap)}


def main():
    import sys
    ds = tuple(int(x) for x in sys.argv[1:]) or (2,)
    out = {}
    for d in ds:
        alpha, code, info = solve_alpha(d)
        print("d=", d, "alpha=", alpha, "info", info, flush=True)
        out[str(d)] = {"alpha": alpha, "info": info, "code": [list(p) for p in code]}
    with open(W + "/small_alpha.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote small_alpha.json")


if __name__ == "__main__":
    main()
