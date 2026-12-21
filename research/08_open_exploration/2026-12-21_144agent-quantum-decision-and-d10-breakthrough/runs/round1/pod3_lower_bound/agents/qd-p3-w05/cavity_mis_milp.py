#!/usr/bin/env python3
"""Exact MILP formulation for the 6550-vertex cavity MIS using all 16807
maximal 32-cliques of C7^5 (stronger and much sparser than 307121 edge rows).

  max sum_v x_v
  s.t. sum_{v in K} x_v <= 1   for every maximal clique K of C7^5 (7^5 of them)
       x_v in {0,1}.

Every edge of C7^5 is contained in a maximal clique, so the clique inequalities
are a valid extended formulation of the pairwise conflict constraints.

Usage:
  python3 -B -W error cavity_mis_milp.py --lp-only
  python3 -B -W error cavity_mis_milp.py --seconds 300 --out cavity_mis_milp.json
"""
import argparse
import json
import time
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.optimize import milp, linprog, LinearConstraint, Bounds
from scipy.sparse import csc_matrix, coo_matrix

AGENT_DIR = Path(__file__).resolve().parent
POW = np.array([7 ** k for k in range(5)], dtype=np.int64)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seconds", type=float, default=120.0)
    ap.add_argument("--lp-only", action="store_true")
    ap.add_argument("--out", default="cavity_mis_milp.json")
    ap.add_argument("--gap", type=float, default=0.0)
    args = ap.parse_args()
    t0 = time.time()
    data = np.load(AGENT_DIR / "cavity262.npz")
    add0 = data["add0"]
    digits = data["digits"].astype(np.int64)
    n = len(add0)
    print("n", n, "seconds", round(time.time() - t0, 2))

    # enumerate cliques a in Z7^5: clique = prod_k {a_k, a_k+1 mod 7}
    all_a = np.stack(np.meshgrid(*[np.arange(7)] * 5, indexing="ij"), axis=-1).reshape(-1, 5)
    assert len(all_a) == 16807
    # for each vertex p, it belongs to cliques a with a_k in {p_k, p_k-1}
    rows = []
    cols = []
    for ci in range(16807):
        pass
    # vectorized: build for each vertex its 32 clique ids
    # clique id = sum a_k * 7^k
    vert_cliques = np.empty((n, 32), dtype=np.int64)
    choices_pm = np.array([(0, -1)] * 5)
    import itertools
    for bit, deltas in enumerate(itertools.product((0, -1), repeat=5)):
        a = (digits + np.array(deltas)) % 7
        vert_cliques[:, bit] = (a * POW).sum(axis=1)
    # rows: clique id, col: vertex index
    flat_c = vert_cliques.reshape(-1)
    flat_v = np.tile(np.arange(n, dtype=np.int64), 32)
    A = coo_matrix((np.ones(len(flat_c), dtype=np.float64), (flat_c, flat_v)),
                   shape=(16807, n)).tocsc()
    rowsum = np.asarray(A.sum(axis=1)).ravel()
    print("cliques with >=2 cavity vertices:", int((rowsum >= 2).sum()),
          "with 1:", int((rowsum == 1).sum()),
          "nonzeros:", A.nnz, "seconds", round(time.time() - t0, 2))
    # keep only cliques with >=2 vertices (singleton rows are x_v<=1, redundant with bounds)
    keep_rows = np.flatnonzero(rowsum >= 2)
    A2 = A[keep_rows, :].tocsc()
    print("reduced clique rows:", len(keep_rows), "nnz:", A2.nnz)

    c_obj = -np.ones(n)
    bounds = Bounds(np.zeros(n), np.ones(n))
    cons = LinearConstraint(A2, -np.inf * np.ones(len(keep_rows)), np.ones(len(keep_rows)))

    # LP relaxation
    lp = linprog(c_obj, A_ub=A2, b_ub=np.ones(len(keep_rows)), bounds=(0, 1), method="highs")
    print("LP status", lp.status, lp.message, "LP bound (alpha <=)", round(-lp.fun, 4),
          "seconds", round(time.time() - t0, 2))
    lp_out = {"lp_bound": float(-lp.fun), "lp_status": int(lp.status), "clique_rows": int(len(keep_rows))}
    if args.lp_only:
        (AGENT_DIR / args.out).write_text(json.dumps(lp_out, indent=1))
        return

    integrality = np.ones(n)
    opts = {"time_limit": float(args.seconds), "mip_rel_gap": float(args.gap), "disp": False,
            "presolve": True}
    res = milp(c=c_obj, integrality=integrality, bounds=bounds, constraints=cons, options=opts)
    print("MILP status", res.status, res.message, "fun", res.fun,
          "objective", None if res.fun is None else -res.fun,
          "seconds", round(time.time() - t0, 2))
    out = dict(lp_out)
    out.update({
        "milp_status": int(res.status), "milp_message": str(res.message),
        "milp_objective": None if res.fun is None else float(-res.fun),
        "milp_mip_gap": getattr(res, "mip_gap", None),
        "milp_mip_dual_bound": getattr(res, "mip_dual_bound", None),
        "milp_mip_node_count": getattr(res, "mip_node_count", None),
        "milp_seconds": time.time() - t0,
    })
    if res.x is not None:
        sel = np.flatnonzero(res.x > 0.5)
        out["selected_local_indices"] = sel.tolist()
        out["selected_5d"] = digits[sel].tolist()
        out["selected_add0"] = add0[sel].tolist()
        # verify independence on edges
        edges = data["edges"]
        selset = set(sel.tolist())
        bad = int(sum(1 for a, b in edges.tolist() if a in selset and b in selset))
        out["internal_conflicts"] = bad
        print("selected", len(sel), "internal conflicts", bad)
    (AGENT_DIR / args.out).write_text(json.dumps(out, separators=(",", ":")))
    print("wrote", args.out, "total seconds", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
