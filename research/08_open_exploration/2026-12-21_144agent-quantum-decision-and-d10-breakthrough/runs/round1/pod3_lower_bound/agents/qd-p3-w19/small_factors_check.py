#!/usr/bin/env python3
"""Exact small-factor facts used as ceilings:
  * alpha(C7^3) = 33 (MILP with all 2x2x2 clique constraints, origin fixed)
  * d2 M=10 code and its private-pair census (context for the d7 M=3686 seed)
Outputs: small_factors_check.json
"""
import itertools
import json
import time

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix

import z7lib as z


def solve_mis(d, time_limit=120.0, fix_origin=True, verbose=False):
    verts = list(itertools.product(range(7), repeat=d))
    idx = {v: i for i, v in enumerate(verts)}
    n = len(verts)
    rows = []
    cols = []
    vals = []
    ri = 0
    # edge constraints x_u + x_v <= 1
    offs = [e for e in itertools.product((-1, 0, 1), repeat=d) if any(e)]
    for i, v in enumerate(verts):
        for e in offs:
            u = tuple((v[j] + e[j]) % 7 for j in range(d))
            j = idx[u]
            if j > i:
                rows += [ri, ri]
                cols += [i, j]
                vals += [1.0, 1.0]
                ri += 1
    edge_rows = ri
    # maximal 2^d axis-aligned cliques {a_i, a_i+1} per coordinate
    base = list(itertools.product(range(7), repeat=d))
    for a in base:
        members = [tuple((a[j] + bit[j]) % 7 for j in range(d)) for bit in itertools.product((0, 1), repeat=d)]
        ids = [idx[m] for m in members]
        for k in ids:
            rows.append(ri)
            cols.append(k)
            vals.append(1.0)
        ri += 1
    clique_rows = ri - edge_rows
    A = csr_matrix((vals, (rows, cols)), shape=(ri, n))
    lb = np.full(ri, -np.inf)
    ub = np.ones(ri)
    integrality = np.ones(n)
    xlb = np.zeros(n)
    xub = np.ones(n)
    if fix_origin:
        o = idx[tuple([0] * d)]
        # x_o = 1, and all its closed-neighbourhood members other than o = 0
        lb[clique_rows + edge_rows:] = -np.inf  # no-op guard for clarity
        xlb[o] = 1.0
        offs_full = list(itertools.product((-1, 0, 1), repeat=d))
        for e in offs_full:
            u = tuple((e[j]) % 7 for j in range(d))
            if u != tuple([0] * d):
                xub[idx[u]] = 0.0
    t0 = time.time()
    res = milp(c=-np.ones(n), integrality=integrality, bounds=Bounds(xlb, xub),
               constraints=LinearConstraint(A, lb, ub),
               options={"time_limit": time_limit, "mip_rel_gap": 0.0})
    elapsed = time.time() - t0
    sol = [v for v, x in zip(verts, res.x) if x > 0.5]
    out = {
        "d": d,
        "status": int(res.status),
        "message": res.message,
        "elapsed_sec": round(elapsed, 3),
        "objective_neg_sum": float(res.fun) if res.fun is not None else None,
        "best_size": len(sol) if sol else None,
        "mip_dual_bound": float(getattr(res, "mip_dual_bound", float("nan"))) if getattr(res, "mip_dual_bound", None) is not None else None,
        "mip_gap": float(getattr(res, "mip_gap", float("nan"))) if getattr(res, "mip_gap", None) is not None else None,
        "n_vars": n,
        "edge_rows": edge_rows,
        "clique_rows": clique_rows,
        "fix_origin": fix_origin,
    }
    if sol:
        out["independent"] = z.is_independent(sol, d)
        out["solution"] = [list(p) for p in sol]
    return out


def main():
    out = {}
    out["d3_milp"] = solve_mis(3, time_limit=240.0, fix_origin=True)
    print("d3 MILP status", out["d3_milp"]["status"], "best", out["d3_milp"]["best_size"],
          "gap", out["d3_milp"]["mip_gap"], "elapsed", out["d3_milp"]["elapsed_sec"])
    # d2 M=10 code census: use known code from a 60s d2 solve (without fixing origin)
    d2 = solve_mis(2, time_limit=30.0, fix_origin=False)
    out["d2_milp"] = d2
    I2 = [tuple(p) for p in d2["solution"]]
    assert len(I2) == 10 and z.is_independent(I2, 2)
    pairs2, hist2, _ = z.private_pairs(I2, 2)
    out["d2_M10"] = {
        "points": [list(p) for p in I2],
        "private_pair_count": len(pairs2),
        "private_pairs": [[list(r), list(q)] for r, q in pairs2],
        "centre_multiplicity": {},
    }
    cm = {}
    for r, q in pairs2:
        cm[str(tuple(r))] = cm.get(str(tuple(r)), 0) + 1
    out["d2_M10"]["centre_multiplicity"] = cm
    print("d2 M10 private pairs", len(pairs2), "centres", len(cm), cm)
    (z.AGENT_DIR / "small_factors_check.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
