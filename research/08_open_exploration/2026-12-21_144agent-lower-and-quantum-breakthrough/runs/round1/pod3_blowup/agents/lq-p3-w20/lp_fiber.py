#!/usr/bin/env python3
"""LP / MILP with exact 1D, 2D and 3D fiber inequalities on Z7^4.

Valid inequalities for every independent set I of C7^{⊠4}:
  every 1D axis fiber (C7)         has |I intersect fiber| <= 3 = alpha(C7);
  every 2D axis fiber (C7^2)       has <= 10 = alpha(C7^2);
  every 3D axis fiber (C7^3)       has <= 33 = alpha(C7^3);
plus all maximal 2^4-clique inequalities sum_{v in Q} x_v <= 1.
The 1D/2D/3D exact alphas are established prior public benchmarks (the 2D
value follows from the elementary 1D parity argument; 3D is a certified
public exact value).  Their LP relaxation is a valid upper bound; the MILP
with these rows is an exact model of alpha(C7^4).
"""
from __future__ import annotations

import argparse
import itertools
import json
import time
from collections import defaultdict

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import coo_matrix, vstack

import z7lib as z


def add_group(rows, cols, vals, rhs, vertices, cap):
    r = len(rhs)
    for v in vertices:
        rows.append(r); cols.append(v); vals.append(1.0)
    rhs.append(float(cap))


def build_rows():
    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []
    rhs: list[float] = []
    # 1D fibers: fix three coordinates, vary one.
    for axis in range(z.D):
        for fixed in itertools.product(range(z.N), repeat=z.D - 1):
            verts = []
            for t in range(z.N):
                p = list(fixed[:axis]) + [t] + list(fixed[axis:])
                verts.append(z.encode(tuple(p)))
            add_group(rows, cols, vals, rhs, verts, 3)
    n1 = len(rhs)
    # 2D fibers: choose two free axes, fix the other two.
    for a, b in itertools.combinations(range(z.D), 2):
        others = [j for j in range(z.D) if j not in (a, b)]
        for fx in itertools.product(range(z.N), repeat=2):
            verts = []
            for va, vb in itertools.product(range(z.N), repeat=2):
                p = [0] * z.D
                p[a] = va; p[b] = vb
                p[others[0]] = fx[0]; p[others[1]] = fx[1]
                verts.append(z.encode(tuple(p)))
            add_group(rows, cols, vals, rhs, verts, 10)
    n2 = len(rhs)
    # 3D fibers: fix one coordinate.
    for axis in range(z.D):
        for t in range(z.N):
            verts = []
            for p in itertools.product(range(z.N), repeat=z.D):
                if p[axis] == t:
                    verts.append(z.encode(p))
            add_group(rows, cols, vals, rhs, verts, 33)
    n3 = len(rhs)
    # Maximal 2^4 cliques (redundant with fibers but useful for propagation).
    for s in itertools.product(range(z.N), repeat=z.D):
        verts = []
        for bits in itertools.product((0, 1), repeat=z.D):
            p = tuple((s[j] + bits[j]) % z.N for j in range(z.D))
            verts.append(z.encode(p))
        add_group(rows, cols, vals, rhs, verts, 1)
    n4 = len(rhs)
    A = coo_matrix((np.asarray(vals), (np.asarray(rows), np.asarray(cols))), shape=(len(rhs), z.NV)).tocsr()
    return A, np.asarray(rhs), {"1D": n1, "1D+2D": n2, "1D+2D+3D": n3, "all+cliques": n4}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["lp", "milp"], default="lp")
    ap.add_argument("--without-cliques", action="store_true")
    ap.add_argument("--time-limit", type=float, default=60.0)
    args = ap.parse_args()
    t0 = time.time()
    A, rhs, counts = build_rows()
    if args.without_cliques:
        A = A[:counts["1D+2D+3D"]]
        rhs = rhs[:counts["1D+2D+3D"]]
    if args.mode == "lp":
        res = linprog(c=-np.ones(z.NV), A_ub=A, b_ub=rhs, bounds=(0, 1), method="highs")
        out = {
            "mode": "LP", "counts": counts, "rows_used": int(A.shape[0]),
            "status": int(res.status), "message": res.message, "elapsed_s": time.time() - t0,
            "min_neg_sum_lp": None if res.fun is None else float(res.fun),
            "lp_upper_bound": None if res.fun is None else float(-res.fun),
            "ceil_lp": None if res.fun is None else int(np.ceil(-res.fun - 1e-9)),
        }
        z.write_json(z.HERE / "lp_fiber_result.json", out)
        print(json.dumps(out, indent=2))
    else:
        res = milp(c=-np.ones(z.NV), integrality=np.ones(z.NV), bounds=Bounds(0, 1),
                   constraints=LinearConstraint(A, -np.inf, rhs),
                   options={"time_limit": args.time_limit, "mip_rel_gap": 0.0, "presolve": True, "disp": True})
        chosen = [] if res.x is None else [i for i, v in enumerate(res.x) if v > 0.5]
        out = {
            "mode": "MILP", "counts": counts, "rows_used": int(A.shape[0]),
            "status": int(res.status), "message": res.message, "elapsed_s": time.time() - t0,
            "fun": None if res.fun is None else float(res.fun),
            "M": len(chosen),
            "mip_gap": None if getattr(res, "mip_gap", None) is None else float(res.mip_gap),
            "mip_dual_bound": None if getattr(res, "mip_dual_bound", None) is None else float(res.mip_dual_bound),
            "mip_node_count": None if getattr(res, "mip_node_count", None) is None else int(res.mip_node_count),
            "verification": z.verify_ids_double(chosen, z.build_closed_masks()),
            "max_integrality_residual_abs": None if res.x is None else float(np.max(np.abs(res.x - np.rint(res.x)))),
            "chosen_ids": chosen,
        }
        z.write_json(z.HERE / f"milp_fiber_{int(args.time_limit)}s.json", out)
        print(json.dumps({k: v for k, v in out.items() if k != "chosen_ids"}, indent=2))


if __name__ == "__main__":
    main()
