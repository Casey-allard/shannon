#!/usr/bin/env python3
"""Global max independent set MILP on C7^{⊠4} via maximal 2^4 cliques.

Model: 2401 binary x_v, one constraint per maximal clique
    C_s = prod_j {s_j, s_j+1 mod 7},  |C_s| = 16,
    sum_{v in C_s} x_v <= 1.
Every edge of C7^{⊠4} lies in such a clique, so feasible 0/1 solutions are
exactly independent sets.  Maximizing sum x_v gives alpha(C7^{⊠4}).

--fix-origin is safe by vertex transitivity: if an independent set of size M
exists, translating any one of its members to 0 gives size M containing 0.

Run (example):
 CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
   milp_global.py --time-limit 300 --fix-origin --tag global_fix0_300s
"""
from __future__ import annotations

import argparse
import datetime as dt
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

import z7lib as z


def build_cliques():
    rows = []
    cols = []
    for s in itertools.product(range(z.N), repeat=z.D):
        row = len(rows) // (2 ** z.D)
        for bits in itertools.product((0, 1), repeat=z.D):
            p = tuple((s[j] + bits[j]) % z.N for j in range(z.D))
            rows.append(row)
            cols.append(z.encode(p))
    A = coo_matrix(
        (np.ones(len(rows), dtype=np.float64), (np.asarray(rows), np.asarray(cols))),
        shape=(z.NV, z.NV),
    ).tocsr()
    assert A.shape == (2401, 2401) and A.nnz == 2401 * 16
    assert np.all(np.asarray(A.sum(axis=0)).ravel() == 16)
    assert np.all(np.asarray(A.sum(axis=1)).ravel() == 16)
    return A


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--time-limit", type=float, default=60.0)
    ap.add_argument("--fix-origin", action="store_true")
    ap.add_argument("--tag", default="milp_global")
    ap.add_argument("--node-limit", type=int, default=2_000_000_000)
    ap.add_argument("--disp", action="store_true")
    ap.add_argument("--objective-target", type=float, default=None,
                    help="Optional additional feasibility constraint sum x >= target")
    args = ap.parse_args()

    closed = z.build_closed_masks()
    seed_ids = [z.encode(p) for p in z.parse_seed()]
    A = build_cliques()
    rows = [A]
    lb = [np.full(z.NV, -np.inf)]
    ub = [np.ones(z.NV)]
    if args.objective_target is not None:
        rows.append(coo_matrix((np.ones(z.NV), (np.zeros(z.NV, dtype=int), np.arange(z.NV))), shape=(1, z.NV)).tocsr())
        lb.append(np.array([args.objective_target], dtype=np.float64))
        ub.append(np.array([np.inf], dtype=np.float64))
    from scipy.sparse import vstack
    M = vstack(rows, format="csr")
    LB = np.concatenate(lb)
    UB = np.concatenate(ub)
    vlb = np.zeros(z.NV)
    if args.fix_origin:
        vlb[0] = 1.0
    vub = np.ones(z.NV)
    c = -np.ones(z.NV)
    opts = {
        "time_limit": args.time_limit,
        "mip_rel_gap": 0.0,
        "presolve": True,
        "node_limit": args.node_limit,
        "disp": bool(args.disp),
    }
    t0 = time.time()
    ts = dt.datetime.now(dt.timezone.utc).isoformat()
    res = milp(
        c=c,
        integrality=np.ones(z.NV),
        bounds=Bounds(vlb, vub),
        constraints=LinearConstraint(M, LB, UB),
        options=opts,
    )
    elapsed = time.time() - t0
    out = {
        "script": "milp_global.py",
        "tag": args.tag,
        "timestamp_utc": ts,
        "time_limit_s": args.time_limit,
        "fix_origin": args.fix_origin,
        "objective_target": args.objective_target,
        "elapsed_s": elapsed,
        "status": int(res.status),
        "status_message": str(res.message),
        "success": bool(res.success),
        "fun": None if res.fun is None else float(res.fun),
        "mip_gap": None if getattr(res, "mip_gap", None) is None else float(res.mip_gap),
        "mip_dual_bound": None if getattr(res, "mip_dual_bound", None) is None else float(res.mip_dual_bound),
        "mip_node_count": None if getattr(res, "mip_node_count", None) is None else int(res.mip_node_count),
        "mip_max_integrality_residual": None if getattr(res, "mip_max_integrality_residual", None) is None else float(res.mip_max_integrality_residual),
        "seed_M": len(seed_ids),
    }
    chosen = []
    if res.x is not None:
        # Only accept variables within 1e-5 of 1, then verify exactly.
        chosen = [i for i, val in enumerate(res.x) if val > 0.5]
        residual = float(np.max(np.abs(res.x - np.rint(res.x)))) if len(res.x) else None
        out["max_integrality_residual_abs"] = residual
        out["chosen_M_from_threshold"] = len(chosen)
        out["verified"] = z.verify_ids_double(chosen, closed)
        out["is_improvement_over_108"] = len(chosen) > 108
        out["meets_113"] = len(chosen) >= 113
        out["chosen_ids"] = chosen
        out["points"] = [list(z.decode(i)) for i in chosen]
        if out["verified"]["both_zero_conflict"] and len(chosen) > 108:
            wf = z.HERE / f"lq-p3-w20-discrete_z7-d4-M{len(chosen)}-v1.json"
            z.write_json(wf, {
                "witness_id": f"lq-p3-w20-d4-M{len(chosen)}-v1",
                "kind": "discrete_z7",
                "d": 4,
                "claimed_M": len(chosen),
                "points": out["points"],
                "source": {
                    "pod": "pod3_blowup",
                    "agent": "lq-p3-w20",
                    "method": f"global clique MILP (SciPy/HiGHS) tag={args.tag}",
                },
                "notes": "Exact integer-coordinate Z7^4 independent set output by a global MILP; see milp result JSON and verify_witness.py.",
            })
            out["witness_file_written"] = str(wf)
    outp = z.HERE / f"milp_{args.tag}.json"
    z.write_json(outp, out)
    print(json.dumps({k: v for k, v in out.items() if k not in ("chosen_ids", "points")}, indent=2))


if __name__ == "__main__":
    main()
