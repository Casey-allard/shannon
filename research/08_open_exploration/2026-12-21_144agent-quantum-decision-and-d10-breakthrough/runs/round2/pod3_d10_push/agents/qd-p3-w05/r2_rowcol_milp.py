#!/usr/bin/env python3
"""Round 2: exact profit MILP restricted to each single row-fiber / column-fiber
of the 183x183 BxB giant component (plus the c=1 private cells attached to its
blockers).  366 small MILPs; any positive optimum yields a valid improved
witness (remove blockers, add selected cells).
"""
import json
import time
from collections import defaultdict, Counter
from pathlib import Path
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

R2 = Path(__file__).resolve().parent
CAMP = R2.parents[4]
R1 = CAMP / "runs" / "round1" / "pod3_lower_bound" / "agents" / "qd-p3-w05"


def solve_group(cells_idx, adj, b1, b2, time_limit=20.0):
    """cells_idx: global local-comp indices; adj: dict local->set(conflict locals
    within comp). Solve profit MILP on induced subpool (cells_idx)."""
    cells_idx = list(cells_idx)
    loc = {g: k for k, g in enumerate(cells_idx)}
    nc = len(cells_idx)
    bls = [(b1[g], b2[g]) if b2[g] >= 0 else (b1[g],) for g in cells_idx]
    bset = sorted({s for bl in bls for s in bl})
    bmap = {s: i for i, s in enumerate(bset)}
    nb = len(bset)
    nvar = nc + nb
    rows = []; cols = []; vals = []; lb = []; ub = []
    r = 0
    for i, bl in enumerate(bls):
        for s in bl:
            rows += [r, r]; cols += [i, nc + bmap[s]]; vals += [1.0, -1.0]
            lb.append(-np.inf); ub.append(0.0); r += 1
    ne = 0
    for i, g in enumerate(cells_idx):
        for h in adj[g]:
            j = loc.get(h)
            if j is not None and j > i:
                rows += [r, r]; cols += [i, j]; vals += [1.0, 1.0]
                lb.append(-np.inf); ub.append(1.0); r += 1; ne += 1
    A = coo_matrix((vals, (rows, cols)), shape=(r, nvar)).tocsc()
    cobj = np.empty(nvar); cobj[:nc] = -1.0; cobj[nc:] = 1.0
    res = milp(c=cobj, integrality=np.ones(nvar),
               bounds=Bounds(np.zeros(nvar), np.ones(nvar)),
               constraints=LinearConstraint(A, np.array(lb), np.array(ub)),
               options={"presolve": True, "disp": False, "time_limit": float(time_limit)})
    sel = []
    if res.x is not None:
        sel = [int(cells_idx[i]) for i in np.flatnonzero(res.x[:nc] > 0.5)]
    return {"status": int(res.status), "obj": None if res.fun is None else float(-res.fun),
            "nc": nc, "nb": nb, "ne": ne, "selected": sel,
            "gap": getattr(res, "mip_gap", None),
            "dualb": getattr(res, "mip_dual_bound", None),
            "message": str(res.message)[:80]}


def main():
    t0 = time.time()
    comp = np.load(R2 / "r2_bb_giant.npz")["cells"]
    g = np.load(R1 / "cavity_graph_c2.npz")
    p = np.load(R1 / "cavity_pool_c2.npz")
    ei = g["edge_i"]; ej = g["edge_j"]
    blockers = p["blockers"]
    seed = json.loads((CAMP / "seeds" / "d10_M134705.json").read_text())
    pts = [tuple(x) for x in seed["points"]]
    nc = len(comp)
    loc = -np.ones(len(blockers), dtype=np.int64)
    loc[comp] = np.arange(nc)
    adj = defaultdict(set)
    for a, b in zip(ei.tolist(), ej.tolist()):
        la = loc[a]; lb = loc[b]
        if la >= 0 and lb >= 0:
            adj[la].add(lb); adj[lb].add(la)
    # local blocker ids compressed for the component
    bl = []
    for gid in comp.tolist():
        bs = tuple(int(x) for x in blockers[gid] if x >= 0)
        bl.append(bs)
    bset = sorted({s for bs in bl for s in bs})
    bmap = {s: i for i, s in enumerate(bset)}
    b1 = np.array([bmap[bs[0]] for bs in bl], dtype=np.int32)
    b2 = np.array([bmap[bs[1]] if len(bs) == 2 else -1 for bs in bl], dtype=np.int32)
    # coordinate of each local blocker (first/second 5D)
    b_first = [pts[s][:5] for s in bset]
    b_second = [pts[s][5:] for s in bset]

    rowcells = defaultdict(list)
    colcells = defaultdict(list)
    c1cells = defaultdict(list)  # blocker local id -> list of cell local ids
    for k in range(nc):
        if b2[k] < 0:
            c1cells[int(b1[k])].append(k)
        else:
            i, j = int(b1[k]), int(b2[k])
            if b_first[i] == b_first[j]:
                rowcells[b_first[i]].append(k)
            elif b_second[i] == b_second[j]:
                colcells[b_second[i]].append(k)
            else:
                print("WARN other cell", k)
    print("rows", len(rowcells), "cols", len(colcells), "c1 blockers", len(c1cells),
          "seconds", round(time.time() - t0, 1))

    results = []
    pos = []
    hist = Counter()

    def run(kind, key, cells):
        # attached c1 cells: those whose blocker is an endpoint blocker of some cell
        verts = set()
        for c in cells:
            verts.add(int(b1[c]))
            if b2[c] >= 0:
                verts.add(int(b2[c]))
        extra = []
        for s in verts:
            extra.extend(c1cells.get(s, []))
        allcells = sorted(set(cells) | set(extra))
        res = solve_group(allcells, adj, b1, b2, time_limit=15.0)
        rec = {"kind": kind, "key": [int(x) for x in key], "n_group_cells": len(cells),
               "n_total_cells": len(allcells), **{k: v for k, v in res.items() if k != "selected"},
               "n_selected": len(res["selected"])}
        if res["obj"] is not None:
            hist[round(res["obj"], 3)] += 1
            Rset = sorted({int(s) for c in res["selected"] for s in (b1[c], b2[c]) if s >= 0})
            rec["net_gain"] = len(res["selected"]) - len(Rset)
            if res["obj"] > 0.5:
                rec["selected_cells_global"] = [int(comp[c]) for c in res["selected"]]
                rec["removed_blocker_global"] = [int(bset[s]) for s in Rset]
                pos.append(rec)
                print(f"*** POSITIVE {kind} obj={res['obj']} selected={len(res['selected'])} "
                      f"R={len(Rset)} t={time.time()-t0:.1f}", flush=True)
        results.append(rec)

    for key, cells in rowcells.items():
        run("row", key, cells)
    for key, cells in colcells.items():
        run("col", key, cells)
    print("done; histogram of optima:", dict(sorted(hist.items())))
    print("positive groups:", len(pos))
    out = {"n_row_groups": len(rowcells), "n_col_groups": len(colcells),
           "opt_histogram": {str(k): v for k, v in sorted(hist.items())},
           "positive": pos, "results": results}
    (R2 / "r2_rowcol_milp_out.json").write_text(json.dumps(out, indent=1, default=str))
    print("wrote r2_rowcol_milp_out.json; seconds", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
