#!/usr/bin/env python3
"""Round 2: exact profit-MILP on block-induced subpools of the giant c<=2
cavity (block origin of each blocker recorded from the 7 Gao blocks).

For a chosen set S of Gao block labels, the subpool is all pool cells whose
blockers lie entirely in blocks S.  Its profit-MILP optimum is a valid
lower bound on the giant optimum (restriction), and a positive value yields an
explicit improved d10 witness.
"""
import argparse
import json
import time
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

R2 = Path(__file__).resolve().parent
CAMP = R2.parents[4]
R1 = CAMP / "runs" / "round1" / "pod3_lower_bound" / "agents" / "qd-p3-w05"
GADGET = CAMP.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough" / "runs" / "round1" / "pod3_blowup" / "agents" / "lq-p3-w07" / "gadget.json"
NAMES = ["BxB", "R_X0", "PH_XH", "PV_XV", "X0_R", "XH_PV", "XV_PH"]


def block_labels():
    seed = json.loads((CAMP / "seeds" / "d10_M134705.json").read_text())
    pts = [tuple(p) for p in seed["points"]]
    idx = {p: i for i, p in enumerate(pts)}
    g = json.loads(GADGET.read_text())
    I = [tuple(x) for x in g["I"]]
    R = [tuple(x) for x in g["R"]]
    PH = [tuple(x) for x in g["P_H"]]
    PV = [tuple(x) for x in g["P_V"]]
    X0 = [tuple(x) for x in g["X0"]]
    XH = [tuple(x) for x in g["XH"]]
    XV = [tuple(x) for x in g["XV"]]
    B = [x for x in I if x not in set(R)]
    blocks = [(B, B), (R, X0), (PH, XH), (PV, XV), (X0, R), (XH, PV), (XV, PH)]
    labels = -np.ones(len(pts), dtype=np.int8)
    for bi, (A, Cc) in enumerate(blocks):
        for a in A:
            for c in Cc:
                labels[idx[a + c]] = bi
    assert (labels >= 0).all()
    return labels


def solve_subpool(pool_idx, blockers, edges, time_limit=None, verbose=True):
    """pool_idx: selected global pool indices. blockers: global blockers array (N,2).
    edges: global (edge_i, edge_j). Solve profit MILP. Returns dict."""
    t0 = time.time()
    loc = {int(g): k for k, g in enumerate(pool_idx)}
    nc = len(pool_idx)
    bls = []
    for gid in pool_idx:
        bs = tuple(int(x) for x in blockers[gid] if x >= 0)
        bls.append(bs)
    bset = sorted({s for bl in bls for s in bl})
    bmap = {s: i for i, s in enumerate(bset)}
    nb = len(bset)
    nvar = nc + nb
    # local edges
    le = []
    for a, b in zip(edges[0].tolist(), edges[1].tolist()):
        if a in loc and b in loc:
            le.append((loc[a], loc[b]))
    rows = []; cols = []; vals = []; lb = []; ub = []
    r = 0
    for i, bl in enumerate(bls):
        for s in bl:
            rows += [r, r]; cols += [i, nc + bmap[s]]; vals += [1.0, -1.0]
            lb.append(-np.inf); ub.append(0.0); r += 1
    for a, b in le:
        rows += [r, r]; cols += [a, b]; vals += [1.0, 1.0]
        lb.append(-np.inf); ub.append(1.0); r += 1
    A = coo_matrix((vals, (rows, cols)), shape=(r, nvar)).tocsc()
    cobj = np.empty(nvar); cobj[:nc] = -1.0; cobj[nc:] = 1.0
    opts = {"presolve": True, "disp": False}
    if time_limit is not None:
        opts["time_limit"] = float(time_limit)
    t_model = time.time()
    res = milp(c=cobj, integrality=np.ones(nvar),
               bounds=Bounds(np.zeros(nvar), np.ones(nvar)),
               constraints=LinearConstraint(A, np.array(lb), np.array(ub)),
               options=opts)
    if verbose:
        print(f"  MILP nc={nc} nb={nb} nrows={r} nedges={len(le)} status={res.status} "
              f"obj={None if res.fun is None else -res.fun} "
              f"gap={getattr(res,'mip_gap',None)} dualb={getattr(res,'mip_dual_bound',None)} "
              f"t={time.time()-t_model:.1f}s msg={str(res.message)[:80]}", flush=True)
    sel = []
    if res.x is not None:
        x = res.x[:nc]
        sel = [int(pool_idx[i]) for i in np.flatnonzero(x > 0.5)]
    return {"nc": nc, "nb": nb, "nrows": r, "nedges": len(le),
            "status": int(res.status), "message": str(res.message),
            "obj": None if res.fun is None else float(-res.fun),
            "mip_gap": getattr(res, "mip_gap", None),
            "mip_dual_bound": getattr(res, "mip_dual_bound", None),
            "selected": sel, "seconds": time.time() - t_model,
            "selected_json": None}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--blocks", default="aux", help="comma-separated block names or 'aux' or a single name")
    ap.add_argument("--time-limit", type=float, default=None)
    ap.add_argument("--out", default="r2_block_subpools.json")
    args = ap.parse_args()
    t0 = time.time()
    labels = block_labels()
    g = np.load(R1 / "cavity_graph_c2.npz")
    p = np.load(R1 / "cavity_pool_c2.npz")
    ci = g["comp_id"]; ei = g["edge_i"]; ej = g["edge_j"]
    blockers = p["blockers"]
    giant_id = int(np.argmax(g["comp_sizes"]))
    giant = np.flatnonzero(ci == giant_id)
    lb = labels[blockers]  # (N,2); -1 where bcount=1 padded, labels[-1] is last label though!
    # careful: padded blockers have value -1; build per-cell block sets
    cell_blocks = []
    for i in range(len(blockers)):
        bs = [int(labels[int(s)]) for s in blockers[i] if s >= 0]
        cell_blocks.append(frozenset(bs))
    cell_blocks = np.array(cell_blocks, dtype=object)

    if args.blocks == "aux":
        S = frozenset(range(1, 7))
    elif args.blocks == "all":
        S = frozenset(range(7))
    else:
        S = frozenset(NAMES.index(x) for x in args.blocks.split(","))
    sel = [int(i) for i in giant if cell_blocks[i] <= S]
    print("blocks S =", [NAMES[i] for i in sorted(S)], "giant cells in subpool:", len(sel),
          "elapsed", round(time.time() - t0, 1))
    counts = Counter(tuple(sorted(cell_blocks[i])) for i in sel)
    print("subpool pattern counts:", {tuple(NAMES[x] for x in k): v for k, v in counts.items()})
    res = solve_subpool(np.array(sel, dtype=np.int64), blockers, (ei, ej),
                        time_limit=args.time_limit)
    # decode selected cells/blockers to coords for explicit witness if positive
    out = {"blocks": [NAMES[i] for i in sorted(S)], "subpool_size": len(sel),
           "patterns": {",".join(NAMES[x] for x in k): v for k, v in counts.items()},
           **{k: v for k, v in res.items() if k not in ("selected",)}}
    out["n_selected_cells"] = len(res["selected"])
    if res["selected"]:
        # compute removed blockers and net gain
        cells = res["selected"]
        R = sorted({int(s) for gid in cells for s in blockers[gid] if s >= 0})
        out["n_removed_blockers"] = len(R)
        out["net_gain"] = len(cells) - len(R)
        out["selected_cells_global"] = cells
        out["removed_blocker_ids"] = R
    (R2 / args.out).write_text(json.dumps(out, indent=1, default=str))
    print("wrote", args.out, "total elapsed", round(time.time() - t0, 1))
    print("obj", res["obj"], "selected", len(res["selected"]), "net_gain",
          out.get("net_gain"))


if __name__ == "__main__":
    main()
