#!/usr/bin/env python3
"""Round 2: targeted window profit-MILPs inside the 75,333-cell BxB giant
component.

A window is a subset W of blocker vertices; the window subpool is all component
cells whose blockers are all in W.  Its exact profit-MILP optimum is a feasible
lower bound for the giant component.  We test several families:
  - random row subsets / column subsets (blockers in selected grid rows/cols)
  - random rectangles of rows x cols
  - coordinate-value windows (row or col coordinate k == value)
  - closed blocker-graph neighborhoods of high-degree blockers
  - random blocker subsets of moderate size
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seconds", type=float, default=240.0)
    ap.add_argument("--per-milp", type=float, default=12.0)
    ap.add_argument("--rng", type=int, default=7)
    ap.add_argument("--out", default="r2_window_milp_out.json")
    args = ap.parse_args()
    rng = np.random.default_rng(args.rng)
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
    adj = [set() for _ in range(nc)]
    for a, b in zip(ei.tolist(), ej.tolist()):
        la = loc[a]; lb = loc[b]
        if la >= 0 and lb >= 0:
            adj[la].add(lb); adj[lb].add(la)
    bl = []
    for gid in comp.tolist():
        bs = tuple(int(x) for x in blockers[gid] if x >= 0)
        bl.append(bs)
    bset = sorted({s for bs in bl for s in bs})
    bmap = {s: i for i, s in enumerate(bset)}
    b1 = np.array([bmap[bs[0]] for bs in bl], dtype=np.int32)
    b2 = np.array([bmap[bs[1]] if len(bs) == 2 else -1 for bs in bl], dtype=np.int32)
    nb = len(bset)
    bfirst = [pts[s][:5] for s in bset]
    bsecond = [pts[s][5:] for s in bset]
    # blocker graph adjacency (cells c2 connect their two blockers)
    badj = defaultdict(set)
    for k in range(nc):
        if b2[k] >= 0:
            i, j = int(b1[k]), int(b2[k])
            badj[i].add(j); badj[j].add(i)
    rows = sorted({bfirst[i] for i in range(nb)})
    cols = sorted({bsecond[i] for i in range(nb)})
    row_id = {r: t for t, r in enumerate(rows)}
    col_id = {c: t for t, c in enumerate(cols)}
    # each blocker's row and col index
    br = np.array([row_id[bfirst[i]] for i in range(nb)], dtype=np.int32)
    bcol = np.array([col_id[bsecond[i]] for i in range(nb)], dtype=np.int32)
    print("comp", nc, "blockers", nb, "rows", len(rows), "cols", len(cols),
          "seconds", round(time.time() - t0, 1))

    def solve_window(Wset, tag):
        # cells with all blockers in Wset
        sel = [k for k in range(nc) if all(int(b) in Wset for b in bl[k])]
        if len(sel) > 6000 or len(sel) == 0:
            return None
        li = {k: t for t, k in enumerate(sel)}
        ncc = len(sel)
        bs_used = sorted({int(b) for k in sel for b in bl[k]})
        bm = {s: t for t, s in enumerate(bs_used)}
        nbb = len(bs_used)
        nvar = ncc + nbb
        r = 0
        rowsA = []; colsA = []; valsA = []; lb = []; ub = []
        for t, k in enumerate(sel):
            for b in bl[k]:
                bb = bm[int(b)]
                rowsA += [r, r]; colsA += [t, ncc + bb]; valsA += [1.0, -1.0]
                lb.append(-np.inf); ub.append(0.0); r += 1
        for t, k in enumerate(sel):
            for h in adj[k]:
                th = li.get(h)
                if th is not None and th > t:
                    rowsA += [r, r]; colsA += [t, th]; valsA += [1.0, 1.0]
                    lb.append(-np.inf); ub.append(1.0); r += 1
        A = coo_matrix((valsA, (rowsA, colsA)), shape=(r, nvar)).tocsc()
        cobj = np.empty(nvar); cobj[:ncc] = -1.0; cobj[ncc:] = 1.0
        res = milp(c=cobj, integrality=np.ones(nvar), bounds=Bounds(np.zeros(nvar), np.ones(nvar)),
                   constraints=LinearConstraint(A, np.array(lb), np.array(ub)),
                   options={"presolve": True, "disp": False, "time_limit": float(args.per_milp)})
        obj = None if res.fun is None else float(-res.fun)
        rec = {"tag": tag, "n_cells": ncc, "n_blockers": nbb, "status": int(res.status),
               "obj": obj, "gap": getattr(res, "mip_gap", None),
               "dualb": getattr(res, "mip_dual_bound", None)}
        if obj is not None and obj > 0.5:
            sel_local = np.flatnonzero(res.x[:ncc] > 0.5).tolist()
            chosen = [sel[t] for t in sel_local]
            used_bl = sorted({int(b) for k in chosen for b in bl[k]})
            rec["positive"] = True
            rec["selected_cells_global"] = [int(comp[k]) for k in chosen]
            rec["removed_blocker_global"] = [int(bset[b]) for b in used_bl]
            rec["net_gain"] = len(chosen) - len(used_bl)
            print("*** POSITIVE WINDOW", tag, "obj", obj, "selected", len(chosen),
                  "blockers", len(used_bl), flush=True)
        return rec

    results = []
    positives = []
    tests = []
    # family 1: random row subsets and column subsets
    for k in (4, 6, 8, 12, 16, 24):
        for t in range(6):
            A = set(rng.choice(len(rows), size=k, replace=False).tolist())
            W = {i for i in range(nb) if int(br[i]) in A}
            tests.append((W, f"row-subset k={k} t={t}"))
            A2 = set(rng.choice(len(cols), size=k, replace=False).tolist())
            W2 = {i for i in range(nb) if int(bcol[i]) in A2}
            tests.append((W2, f"col-subset k={k} t={t}"))
    # family 2: random rectangles
    for k1, k2 in ((4, 4), (6, 6), (8, 8), (10, 10), (4, 12), (12, 4)):
        for t in range(5):
            A = set(rng.choice(len(rows), size=k1, replace=False).tolist())
            Bc = set(rng.choice(len(cols), size=k2, replace=False).tolist())
            W = {i for i in range(nb) if int(br[i]) in A and int(bcol[i]) in Bc}
            tests.append((W, f"rect {k1}x{k2} t={t}"))
    # family 3: coordinate value windows
    for k in range(5):
        for val in range(7):
            A = {t for t, r in enumerate(rows) if r[k] == val}
            W = {i for i in range(nb) if int(br[i]) in A}
            tests.append((W, f"rowcoord{k}={val}"))
            Bc = {t for t, c in enumerate(cols) if c[k] == val}
            W2 = {i for i in range(nb) if int(bcol[i]) in Bc}
            tests.append((W2, f"colcoord{k}={val}"))
    # family 4: closed blocker-graph neighborhoods around top-degree blockers
    bdeg = {i: len(badj[i]) for i in range(nb)}
    top = sorted(range(nb), key=lambda i: -bdeg[i])[:40]
    for s in top:
        for depth in (1, 2):
            W = {s}
            frontier = {s}
            for _ in range(depth):
                new = set()
                for x in frontier:
                    new |= badj[x]
                frontier = new - W
                W |= frontier
            tests.append((W, f"blocker-nbhd s={s} deg={bdeg[s]} depth={depth}"))
    # family 5: random blocker subsets of size 30
    for t in range(20):
        W = set(rng.choice(nb, size=30, replace=False).tolist())
        tests.append((W, f"random30 t={t}"))

    print("total window tests:", len(tests))
    for i, (W, tag) in enumerate(tests):
        if time.time() - t0 > args.seconds:
            print("time budget reached after", i, "tests")
            break
        rec = solve_window(W, tag)
        if rec is None:
            continue
        results.append(rec)
        if rec.get("positive"):
            positives.append(rec)
        if i % 25 == 0:
            print("test", i, "/", len(tests), tag, "n", rec["n_cells"], "obj", rec["obj"],
                  "elapsed", round(time.time() - t0, 1), flush=True)
    hist = Counter(round(r["obj"], 3) for r in results if r["obj"] is not None)
    print("windows solved", len(results), "optimum histogram:", dict(sorted(hist.items())))
    print("positive windows:", len(positives))
    out = {"n_tests": len(tests), "n_solved": len(results),
           "opt_histogram": {str(k): v for k, v in sorted(hist.items())},
           "positive": positives, "results": results}
    (R2 / args.out).write_text(json.dumps(out, indent=1, default=str))
    print("wrote", args.out, "seconds", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
