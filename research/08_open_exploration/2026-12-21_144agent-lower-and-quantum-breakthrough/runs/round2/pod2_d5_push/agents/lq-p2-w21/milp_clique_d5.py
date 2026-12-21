#!/usr/bin/env python3
"""Full-graph maximal-clique MILP attack on alpha(C7^strong 5), target M=368.

Variables x_v in {0,1} for v in Z_7^5 (16,807 variables).
Maximal cliques of C7^strong 5 are products of one edge of C7 in each coordinate:
7^5 = 16,807 cliques, each of size 2^5 = 32.  Constraints sum_{v in Q} x_v <= 1
for every maximal clique Q are exactly equivalent (on integral x) to all
pairwise conflict constraints, but use only 537,824 nonzeros instead of ~2.03M
edges.

Symmetry: translation maps any nonempty independent set to one containing 0,
so x_0=1 is imposed WLOG and the 242 neighbours of 0 are fixed to 0.
Objective: maximize sum_v x_v.  An explicit sum_v x_v >= 368 row is also added
so any feasible incumbent is directly a target candidate.
"""
from __future__ import annotations

import argparse
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

P = 7
D = 5
NV = P ** D  # 16807
HERE = Path(__file__).resolve().parent


def idx_of(coords):
    z = 0
    mul = 1
    for c in coords:
        z += int(c) * mul
        mul *= P
    return z


def decode_idx(z):
    out = []
    for _ in range(D):
        out.append(z % P)
        z //= P
    return tuple(out)


def build_cliques():
    ncl = P ** D  # 16807 choices of one start coordinate per C7 edge
    rows = []
    cols = []
    data = []
    # Precompute per-coordinate edge vertices for clique start a: {a, a+1 mod7}.
    for q in range(ncl):
        starts = decode_idx(q)
        verts = []
        for choices in itertools.product((0, 1), repeat=D):
            vcoords = tuple((starts[j] + choices[j]) % P for j in range(D))
            verts.append(idx_of(vcoords))
        # sanity: clique size 32 unique
        assert len(set(verts)) == 32
        rows.extend([q] * 32)
        cols.extend(verts)
        data.extend([1.0] * 32)
    rows = np.array(rows, dtype=np.int32)
    cols = np.array(cols, dtype=np.int32)
    data = np.array(data, dtype=np.float64)
    return rows, cols, data, ncl


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lp-only", action="store_true")
    ap.add_argument("--time-limit", type=float, default=120.0)
    ap.add_argument("--mip-rel-gap", type=float, default=0.0)
    ap.add_argument("--disp", action="store_true")
    ap.add_argument("--no-presolve", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    rows, cols, data, ncl = build_cliques()
    nrows = ncl + 1  # clique rows + cardinality row
    ncols = NV
    # cardinality row index ncl: sum_v x_v >= 368
    card = ncl
    rows_all = np.concatenate([rows, np.full(NV, card, dtype=np.int32)])
    cols_all = np.concatenate([cols, np.arange(NV, dtype=np.int32)])
    data_all = np.concatenate([data, np.ones(NV, dtype=np.float64)])
    from scipy.sparse import coo_matrix, csc_matrix
    A = coo_matrix((data_all, (rows_all, cols_all)), shape=(nrows, ncols)).tocsc()
    # zero-based origin and neighbours
    origin = 0
    neighbors = []
    for b in itertools.product((-1, 0, 1), repeat=D):
        if all(x == 0 for x in b):
            continue
        c = tuple(x % P for x in b)
        neighbors.append(idx_of(c))
    neighbors = sorted(set(neighbors))
    assert len(neighbors) == 242
    lb = np.zeros(ncols, dtype=np.float64)
    ub = np.ones(ncols, dtype=np.float64)
    lb[origin] = 1.0
    ub[origin] = 1.0
    for v in neighbors:
        lb[v] = 0.0
        ub[v] = 0.0
    # constraint lower/upper
    lb_rows = np.full(nrows, -np.inf, dtype=np.float64)
    ub_rows = np.ones(nrows, dtype=np.float64)
    lb_rows[card] = 368.0
    ub_rows[card] = np.inf
    from scipy.optimize import LinearConstraint, Bounds, milp
    cons = LinearConstraint(A, lb_rows, ub_rows)
    bounds = Bounds(lb, ub)
    model_stats = {
        "nvars": ncols, "ncliques": ncl, "clique_size": 32,
        "nnz_cliques": int(rows.size), "nnz_total": int(A.nnz),
        "nrows": nrows, "symmetry_fixed_x0": 1,
        "neighbors_fixed_zero": len(neighbors),
        "cardinality_lower_bound": 368,
        "model_build_sec": round(time.time() - t0, 3),
    }
    print("MODEL", json.dumps(model_stats), flush=True)
    out = {"model": model_stats}

    # LP relaxation (same row constraints and bounds, continuous x).
    if args.lp_only:
        tlp = time.time()
        c0 = np.zeros(ncols, dtype=np.float64)
        res_lp = milp(c=c0, integrality=np.zeros(ncols, dtype=np.uint8),
                      bounds=bounds, constraints=cons,
                      options={"time_limit": 120.0, "presolve": (not args.no_presolve), "disp": False})
        lp_info = {"status": int(res_lp.status), "message": str(res_lp.message),
                   "fun": None if res_lp.fun is None else float(res_lp.fun),
                   "elapsed_sec": round(time.time() - tlp, 3)}
        # With c=0, HiGHS returns a feasible LP point, not the LP maximum.
        # Also solve LP maximizing sum x: c=-ones.
        tlp2 = time.time()
        res_lpobj = milp(c=-np.ones(ncols, dtype=np.float64),
                         integrality=np.zeros(ncols, dtype=np.uint8),
                         bounds=bounds, constraints=cons,
                         options={"time_limit": 120.0, "presolve": (not args.no_presolve), "disp": False})
        lp_info["max_lp"] = {"status": int(res_lpobj.status),
                             "message": str(res_lpobj.message),
                             "max_sum": None if res_lpobj.fun is None else float(-res_lpobj.fun),
                             "elapsed_sec": round(time.time() - tlp2, 3)}
        out["lp"] = lp_info
        print("LP", json.dumps(lp_info), flush=True)
    if args.lp_only:
        (HERE / "milp_clique_lp_only.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
        return

    # MILP.  Objective maximize sum x_v => minimize -sum x_v.
    t1 = time.time()
    c = -np.ones(ncols, dtype=np.float64)
    integrality = np.ones(ncols, dtype=np.uint8)
    options = {"time_limit": float(args.time_limit), "mip_rel_gap": float(args.mip_rel_gap),
               "presolve": (not args.no_presolve), "disp": bool(args.disp)}
    res = milp(c=c, integrality=integrality, bounds=bounds, constraints=cons, options=options)
    elapsed = time.time() - t1
    info = {
        "status": int(res.status),
        "message": str(res.message),
        "success": bool(res.success),
        "fun": None if res.fun is None else float(res.fun),
        "objective_sum_if_incumbent": None if res.fun is None else float(-res.fun),
        "mip_gap": None if getattr(res, "mip_gap", None) is None else float(res.mip_gap),
        "mip_dual_bound": None if getattr(res, "mip_dual_bound", None) is None else float(res.mip_dual_bound),
        "mip_node_count": None if getattr(res, "mip_node_count", None) is None else int(res.mip_node_count),
        "elapsed_sec": round(elapsed, 3),
    }
    out["milp"] = info
    print("MILP", json.dumps(info), flush=True)
    witness_path = None
    if res.x is not None:
        xs = np.asarray(res.x, dtype=np.float64)
        sel = [int(i) for i in np.nonzero(xs > 0.5)[0]]
        pts = [list(decode_idx(i)) for i in sel]
        info["incumbent_count_gt_0.5"] = len(sel)
        info["max_fractionality_incumbent"] = float(np.max(np.minimum(xs, 1.0 - xs)))
        print("INCUMBENT", len(sel), "points", flush=True)
        # exact verification via shared tools
        sys.path.insert(0, str(HERE.parent.parent / "tools"))
        from pod2_exact import verify_discrete, check_bound, sha256_file
        v = verify_discrete(pts, D)
        info["exact_verification"] = v
        info["check_bound"] = check_bound(len(pts), D)
        out["incumbent_size"] = len(sel)
        if v.get("ok") and len(pts) >= 368:
            witness = {
                "witness_id": "lq-p2-w21-d5-M%d-milp-clique-v1" % len(pts),
                "kind": "discrete_z7", "d": D, "claimed_M": len(pts),
                "points": pts,
                "source": {"pod": "pod2_d5_push", "agent": "lq-p2-w21",
                           "method": "full-graph maximal-clique MILP (HiGHS/scipy.optimize.milp), WLOG x_0=1"},
                "notes": "Exact MILP incumbent; maximal-clique formulation with 16807 cliques of size 32."
            }
            witness_path = HERE / ("witness_d5_M%d.json" % len(pts))
            witness_path.write_text(json.dumps(witness, separators=(",", ":")) + "\n")
            info["witness_path"] = str(witness_path)
            info["witness_sha256"] = sha256_file(witness_path)
        # Save raw incumbent coordinates even if below target (provenance only).
        (HERE / "milp_incumbent_points.txt").write_text("\n".join(" ".join(map(str, p)) for p in pts) + "\n")
    out["witness_path"] = None if witness_path is None else str(witness_path)
    (HERE / "milp_clique_result.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print("RESULT_SAVED", json.dumps({k: out[k] for k in ("witness_path",) if k in out}), flush=True)


if __name__ == "__main__":
    main()
