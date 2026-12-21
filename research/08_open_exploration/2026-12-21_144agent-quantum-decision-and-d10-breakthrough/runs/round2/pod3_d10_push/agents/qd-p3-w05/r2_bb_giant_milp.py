#!/usr/bin/env python3
"""Round 2: LP relaxation + HiGHS MILP on the 75,333-cell BxB giant component
of the giant c<=2 cavity.

Model: max sum_u x_u - sum_s y_s
       x_u <= y_s (s in Blk(u)), x_u + x_v <= 1 (conflict edges), x,y binary.

Outputs status, LP upper bound, MILP incumbent, dual bound/gap, and the
selected cells / removed blockers (for explicit witness construction if >0).
"""
import argparse
import json
import time
from collections import Counter
from pathlib import Path
import numpy as np
from scipy.optimize import milp, linprog, LinearConstraint, Bounds
from scipy.sparse import coo_matrix, vstack, hstack

R2 = Path(__file__).resolve().parent
CAMP = R2.parents[4]
R1 = CAMP / "runs" / "round1" / "pod3_lower_bound" / "agents" / "qd-p3-w05"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--time-limit", type=float, default=300.0)
    ap.add_argument("--lp-only", action="store_true")
    ap.add_argument("--out", default="r2_bb_giant_milp_out.json")
    args = ap.parse_args()
    t0 = time.time()
    comp = np.load(R2 / "r2_bb_giant.npz")["cells"]
    g = np.load(R1 / "cavity_graph_c2.npz")
    p = np.load(R1 / "cavity_pool_c2.npz")
    ei = g["edge_i"]; ej = g["edge_j"]
    blockers = p["blockers"]; bcount = p["bcount"]
    nc = len(comp)
    mask = np.zeros(len(blockers), dtype=bool)
    mask[comp] = True
    # internal conflict edges
    em = mask[ei] & mask[ej]
    le_i = ei[em]; le_j = ej[em]
    print("nc", nc, "c1", int((bcount[comp] == 1).sum()), "c2", int((bcount[comp] == 2).sum()),
          "internal edges", int(em.sum()), "seconds", round(time.time() - t0, 1))
    loc = -np.ones(len(blockers), dtype=np.int64)
    loc[comp] = np.arange(nc)
    bls = []
    for gid in comp.tolist():
        bs = tuple(int(x) for x in blockers[gid] if x >= 0)
        bls.append(bs)
    bset = sorted({s for bl in bls for s in bl})
    bmap = {s: i for i, s in enumerate(bset)}
    nb = len(bset)
    nvar = nc + nb
    print("nb", nb, "nvar", nvar, "seconds", round(time.time() - t0, 1))

    # build A rows: blocker incidence (x_i - y_s <= 0), conflict (x_a + x_b <= 1)
    row_idx = []; col_idx = []; val = []
    r = 0
    for i, bl in enumerate(bls):
        for s in bl:
            row_idx += [r, r]; col_idx += [i, nc + bmap[s]]; val += [1.0, -1.0]
            r += 1
    n_inc = r
    ai = loc[le_i]; aj = loc[le_j]
    for a, b in zip(ai.tolist(), aj.tolist()):
        row_idx += [r, r]; col_idx += [a, b]; val += [1.0, 1.0]
        r += 1
    A = coo_matrix((val, (row_idx, col_idx)), shape=(r, nvar)).tocsc()
    ub = np.r_[np.zeros(n_inc), np.ones(r - n_inc)]
    cobj = np.empty(nvar); cobj[:nc] = -1.0; cobj[nc:] = 1.0
    print("built A", A.shape, "nnz", A.nnz, "seconds", round(time.time() - t0, 1))

    out = {"nc": nc, "nb": nb, "nrows": int(r), "nedges": int(em.sum()),
           "n_incidence": int(n_inc)}
    # LP relaxation
    tlp = time.time()
    lp = linprog(cobj, A_ub=A, b_ub=ub, bounds=(0, 1), method="highs")
    print("LP status", lp.status, lp.message, "LP max profit =", round(-lp.fun, 6) if lp.fun is not None else None,
          "seconds", round(time.time() - tlp, 1))
    out["lp_status"] = int(lp.status)
    out["lp_bound"] = None if lp.fun is None else float(-lp.fun)
    out["lp_seconds"] = time.time() - tlp
    if lp.x is not None:
        xv = lp.x[:nc]
        print("LP x stats: frac count", int(((xv > 1e-6) & (xv < 1 - 1e-6)).sum()),
              "sum x", float(xv.sum()))
        b1a = np.array([bmap[bl[0]] for bl in bls], dtype=np.int32)
        b2a = np.array([bmap[bl[1]] if len(bl) == 2 else -1 for bl in bls], dtype=np.int32)
        np.savez(R2 / "r2_bb_giant_lp.npz", x=lp.x[:nc].astype(np.float32),
                 y=lp.x[nc:].astype(np.float32), comp=comp,
                 bset=np.array(bset, dtype=np.int64), b1=b1a, b2=b2a)
        print("saved r2_bb_giant_lp.npz")
    if args.lp_only:
        (R2 / args.out).write_text(json.dumps(out, indent=1))
        return

    # MILP
    tmilp = time.time()
    res = milp(c=cobj, integrality=np.ones(nvar),
               bounds=Bounds(np.zeros(nvar), np.ones(nvar)),
               constraints=LinearConstraint(A, np.full(r, -np.inf), ub),
               options={"presolve": True, "disp": False, "time_limit": float(args.time_limit)})
    print("MILP status", res.status, str(res.message)[:120],
          "obj", None if res.fun is None else -res.fun,
          "gap", getattr(res, "mip_gap", None),
          "dualb", getattr(res, "mip_dual_bound", None),
          "seconds", round(time.time() - tmilp, 1))
    out.update({"milp_status": int(res.status), "milp_message": str(res.message),
                "milp_obj": None if res.fun is None else float(-res.fun),
                "milp_gap": getattr(res, "mip_gap", None),
                "milp_dual_bound": getattr(res, "mip_dual_bound", None),
                "milp_seconds": time.time() - tmilp})
    if res.x is not None:
        sel = np.flatnonzero(res.x[:nc] > 0.5)
        cells = [int(comp[i]) for i in sel.tolist()]
        Rset = sorted({int(s) for gid in cells for s in blockers[gid] if s >= 0})
        out["selected_cells_global"] = cells
        out["removed_blocker_ids"] = Rset
        out["n_selected_cells"] = len(cells)
        out["n_removed_blockers"] = len(Rset)
        out["net_gain"] = len(cells) - len(Rset)
        print("incumbent selected cells", len(cells), "blockers", len(Rset),
              "net gain", len(cells) - len(Rset))
    (R2 / args.out).write_text(json.dumps(out, indent=1, default=str))
    print("wrote", args.out, "total seconds", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
