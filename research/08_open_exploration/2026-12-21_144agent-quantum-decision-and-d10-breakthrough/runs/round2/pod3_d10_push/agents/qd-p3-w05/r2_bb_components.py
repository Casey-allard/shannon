#!/usr/bin/env python3
"""Round 2: exact profit-MILP per connected component of the BxB-interior
subpool of the giant c<=2 cavity.

Components are defined by conflict edges within the subpool plus shared-blocker
edges (same as round1 coupled graph).  Round1 global giant = one component;
restricting to blockers from the BxB Gao block splits it into 335 components.
All components except one 75,333-cell giant have <=1593 cells and are solved
exactly here.  Any positive component optimum yields an explicit improved
witness: remove its blockers from the seed, add its selected cells.
"""
import argparse
import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

R2 = Path(__file__).resolve().parent
CAMP = R2.parents[4]
R1 = CAMP / "runs" / "round1" / "pod3_lower_bound" / "agents" / "qd-p3-w05"

sys.path.insert(0, str(R2))
import r2_block_subpools as BSP  # noqa: E402


def solve_comp(cells, blockers, edges, time_limit):
    t0 = time.time()
    loc = {int(g): k for k, g in enumerate(cells)}
    nc = len(cells)
    bls = [tuple(int(x) for x in blockers[g] if x >= 0) for g in cells]
    bset = sorted({s for bl in bls for s in bl})
    bmap = {s: i for i, s in enumerate(bset)}
    nb = len(bset)
    nvar = nc + nb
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
    opts = {"presolve": True, "disp": False, "time_limit": float(time_limit)}
    res = milp(c=cobj, integrality=np.ones(nvar),
               bounds=Bounds(np.zeros(nvar), np.ones(nvar)),
               constraints=LinearConstraint(A, np.array(lb), np.array(ub)),
               options=opts)
    sel = []
    if res.x is not None:
        sel = [int(cells[i]) for i in np.flatnonzero(res.x[:nc] > 0.5)]
    return {"status": int(res.status), "message": str(res.message),
            "obj": None if res.fun is None else float(-res.fun),
            "mip_gap": getattr(res, "mip_gap", None),
            "mip_dual_bound": getattr(res, "mip_dual_bound", None),
            "nc": nc, "nb": nb, "nedges": len(le), "nrows": r,
            "selected": sel, "seconds": time.time() - t0}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--time-limit", type=float, default=30.0)
    ap.add_argument("--skip-giant-above", type=int, default=2000)
    ap.add_argument("--out", default="r2_bb_components_out.json")
    args = ap.parse_args()
    t0 = time.time()
    labels = BSP.block_labels()
    g = np.load(R1 / "cavity_graph_c2.npz")
    p = np.load(R1 / "cavity_pool_c2.npz")
    ci = g["comp_id"]; sizes = g["comp_sizes"]; ei = g["edge_i"]; ej = g["edge_j"]
    blockers = p["blockers"]; bcount = p["bcount"]
    giant_id = int(np.argmax(sizes))
    giant = np.flatnonzero(ci == giant_id)
    sel = []
    for i in giant.tolist():
        bs = [int(s) for s in blockers[i] if s >= 0]
        if all(int(labels[s]) == 0 for s in bs):
            sel.append(i)
    sel = np.array(sel, dtype=np.int64)
    print("BxB subpool cells", len(sel), "seconds", round(time.time() - t0, 1))
    loc = np.full(len(ci), -1, dtype=np.int64)
    loc[sel] = np.arange(len(sel))
    parent = list(range(len(sel)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    # conflict edges within subpool
    m = 0
    for a, b in zip(ei.tolist(), ej.tolist()):
        la = loc[a]; lb = loc[b]
        if la >= 0 and lb >= 0:
            union(int(la), int(lb)); m += 1
    # shared blockers
    by_s = defaultdict(list)
    for k, i in enumerate(sel.tolist()):
        for s in blockers[i]:
            if s >= 0:
                by_s[int(s)].append(k)
    for s, lst in by_s.items():
        for j in lst[1:]:
            union(lst[0], j)
    comps = defaultdict(list)
    for k in range(len(sel)):
        comps[find(k)].append(int(sel[k]))
    csizes = sorted((len(v) for v in comps.values()), reverse=True)
    print("BxB components:", len(comps), "largest:", csizes[:15],
          "small total cells:", sum(s for s in csizes if s <= args.skip_giant_above),
          "seconds", round(time.time() - t0, 1))

    results = []
    gain_hist = Counter()
    n_solved = 0
    n_skip = 0
    n_timeout = 0
    pos = []
    order = sorted(comps.values(), key=len)
    for cells in order:
        if len(cells) > args.skip_giant_above:
            n_skip += 1
            results.append({"size": len(cells), "skipped": True})
            continue
        res = solve_comp(cells, blockers, (ei, ej), args.time_limit)
        n_solved += 1
        if res["status"] != 0:
            n_timeout += 1
        obj = res["obj"]
        if obj is not None:
            gain_hist[int(round(obj))] += 1
        rec = {k: v for k, v in res.items() if k != "selected"}
        rec["size"] = len(cells)
        results.append(rec)
        if obj is not None and obj > 0.5:
            Rset = sorted({int(s) for gid in res["selected"] for s in blockers[gid] if s >= 0})
            rec2 = {"obj": obj, "size": len(cells), "n_selected_cells": len(res["selected"]),
                    "n_removed_blockers": len(Rset), "net_gain": len(res["selected"]) - len(Rset),
                    "selected_cells_global": res["selected"],
                    "removed_blocker_ids": Rset}
            pos.append(rec2)
            print("*** POSITIVE COMPONENT obj", obj, "size", len(cells),
                  "selected", len(res["selected"]), "blockers", len(Rset), flush=True)
        if n_solved % 50 == 0:
            print("solved", n_solved, "elapsed", round(time.time() - t0, 1), flush=True)
    print("solved", n_solved, "skipped", n_skip, "non-optimal", n_timeout)
    print("component optimum histogram:", dict(sorted(gain_hist.items())))
    print("sum of solved component optima:", sum(int(k) * v for k, v in gain_hist.items()))
    print("positive components:", len(pos))
    out = {"n_components": len(comps), "largest_sizes": csizes[:20],
           "solved": n_solved, "skipped": n_skip, "non_optimal": n_timeout,
           "opt_histogram": {str(k): v for k, v in sorted(gain_hist.items())},
           "positive": pos,
           "results": results}
    (R2 / args.out).write_text(json.dumps(out, indent=1, default=str))
    print("wrote", args.out, "seconds", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
