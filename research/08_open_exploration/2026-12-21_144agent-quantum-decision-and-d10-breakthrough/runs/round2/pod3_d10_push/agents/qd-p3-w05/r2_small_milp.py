#!/usr/bin/env python3
"""Round 2 (qd-p3-w05): exact profit MILP on all 1,331 small components of the
round-1 coupled c<=2 cavity graph, plus giant-component statistics.

Profit MILP for a component:
  max  sum_u x_u - sum_s y_s
  s.t. x_u <= y_s for every blocker s of cell u
       x_u + x_v <= 1 for every conflict edge
       x,y binary.
Components are independent (built in round1 via conflict edges + shared-blocker
edges), so the sum of per-component optima is the exact optimum over the whole
c<=2 pool outside the giant component.
"""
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


def solve_component(cells, blockers, edges):
    """cells: global pool indices; blockers: list of tuples of blocker ids per cell;
    edges: list (a,b) local indices. Returns optimum and selected."""
    nc = len(cells)
    bset = sorted({s for bl in blockers for s in bl})
    bmap = {s: i for i, s in enumerate(bset)}
    nb = len(bset)
    nvar = nc + nb
    rows = []
    cols = []
    vals = []
    lb = []
    ub = []
    r = 0
    # blocker constraints
    for i, bl in enumerate(blockers):
        for s in bl:
            rows.append(r); cols.append(i); vals.append(1.0)
            rows.append(r); cols.append(nc + bmap[s]); vals.append(-1.0)
            lb.append(-np.inf); ub.append(0.0)
            r += 1
    # conflict constraints
    for a, b in edges:
        rows.append(r); cols.append(a); vals.append(1.0)
        rows.append(r); cols.append(b); vals.append(1.0)
        lb.append(-np.inf); ub.append(1.0)
        r += 1
    A = coo_matrix((vals, (rows, cols)), shape=(r, nvar)).tocsc()
    cobj = np.empty(nvar)
    cobj[:nc] = -1.0
    cobj[nc:] = 1.0
    res = milp(c=cobj, integrality=np.ones(nvar),
               bounds=Bounds(np.zeros(nvar), np.ones(nvar)),
               constraints=LinearConstraint(A, np.array(lb), np.array(ub)),
               options={"presolve": True})
    if res.status != 0 or res.x is None:
        return None, res
    x = res.x[:nc]
    sel = [int(cells[i]) for i in np.flatnonzero(x > 0.5)]
    gain = int(round(-res.fun))
    return {"opt": gain, "selected": sel, "ncell": nc, "nblockers": nb}, res


def main():
    t0 = time.time()
    g = np.load(R1 / "cavity_graph_c2.npz")
    p = np.load(R1 / "cavity_pool_c2.npz")
    ci = g["comp_id"]
    sizes = g["comp_sizes"]
    ei = g["edge_i"]; ej = g["edge_j"]
    blockers_arr = p["blockers"]
    bcount = p["bcount"]
    ncomp = len(sizes)
    giant_id = int(np.argmax(sizes))

    # build component -> cells, edges
    comp_cells = defaultdict(list)
    for i in range(len(ci)):
        comp_cells[int(ci[i])].append(i)
    comp_edges = defaultdict(list)
    for a, b in zip(ei.tolist(), ej.tolist()):
        c = int(ci[a])
        assert c == int(ci[b])
        comp_edges[c].append((a, b))

    # ---- small components exact MILP ----
    small_results = []
    total_opt = 0
    gain_hist = Counter()
    n_solved = 0
    n_fail = 0
    for cidx in range(ncomp):
        if cidx == giant_id:
            continue
        cells = comp_cells[cidx]
        assert len(cells) == int(sizes[cidx])
        local = {gid: k for k, gid in enumerate(cells)}
        bls = [tuple(int(x) for x in blockers_arr[gid] if x >= 0) for gid in cells]
        edges = [(local[a], local[b]) for a, b in comp_edges[cidx]]
        out, res = solve_component(cells, bls, edges)
        if out is None:
            n_fail += 1
            small_results.append({"comp": cidx, "size": len(cells), "status": int(res.status),
                                  "message": str(res.message)})
        else:
            n_solved += 1
            total_opt += out["opt"]
            gain_hist[out["opt"]] += 1
            rec = {"comp": cidx, "size": len(cells), "nblockers": out["nblockers"],
                   "opt": out["opt"], "selected_global": out["selected"]}
            small_results.append(rec)
        if (cidx & 0xFF) == 0:
            print("comps processed", cidx, "/", ncomp, "elapsed", round(time.time() - t0, 1), flush=True)
    print("small components:", n_solved, "solved,", n_fail, "failed")
    print("small-component optimum histogram:", dict(sorted(gain_hist.items())))
    print("sum of small-component optima:", total_opt)
    pos = [r for r in small_results if r.get("opt", 0) > 0]
    print("small components with positive optimum:", len(pos))

    # ---- giant statistics ----
    gc = comp_cells[giant_id]
    print("giant size", len(gc), "id", giant_id)
    gb = [tuple(int(x) for x in blockers_arr[gid] if x >= 0) for gid in gc]
    gc1 = [i for i, bl in zip(gc, gb) if len(bl) == 1]
    gc2 = [i for i, bl in zip(gc, gb) if len(bl) == 2]
    print("giant c1 cells", len(gc1), "c2 cells", len(gc2))
    # blocker degree within giant pool
    deg = Counter()
    for bl in gb:
        for s in bl:
            deg[s] += 1
    print("giant distinct blockers", len(deg))
    print("blocker degree histogram (top):", sorted(Counter(deg.values()).items())[:20])
    print("blocker deg max", max(deg.values()), "mean", sum(deg.values()) / len(deg))
    # c2 blocker-pair multiplicities
    pair_count = Counter()
    for bl in gb:
        if len(bl) == 2:
            pair_count[bl] += 1
    print("distinct c2 blocker pairs in giant:", len(pair_count), "max cells per pair:",
          max(pair_count.values()), "pair mult hist:", dict(sorted(Counter(pair_count.values()).items())))
    # blocker graph: vertices=blockers, edges=pairs (c2 cells). cycle rank = E - V + comps
    E = len(gc2)
    V = len({s for bl in gb if len(bl) == 2 for s in bl})
    print("c2 blocker-pair graph: E(c2 cells)=", E, "V(blockers)=", V, "E-V=", E - V)

    out = {
        "small_n_solved": n_solved, "small_n_failed": n_fail,
        "small_opt_histogram": {str(k): v for k, v in sorted(gain_hist.items())},
        "small_total_opt": total_opt,
        "small_positive": pos[:50],
        "giant_id": giant_id, "giant_size": len(gc),
        "giant_c1": len(gc1), "giant_c2": len(gc2),
        "giant_distinct_blockers": len(deg),
        "giant_blocker_degree_max": max(deg.values()),
        "giant_blocker_degree_mean": sum(deg.values()) / len(deg),
        "giant_c2_pair_mult_hist": {str(k): v for k, v in sorted(Counter(pair_count.values()).items())},
        "giant_c2_E": E, "giant_c2_V": V, "giant_c2_E_minus_V": E - V,
    }
    (R2 / "r2_small_milp_out.json").write_text(json.dumps(out, indent=1, default=str))
    print("wrote r2_small_milp_out.json; elapsed", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
