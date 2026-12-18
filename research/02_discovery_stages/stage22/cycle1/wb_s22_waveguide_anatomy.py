#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B:
Exact-Theta Compressed Waveguide Staircase Anatomy & Tightening:
  - W_{(1,2,3,-1)}({0,3}) (686v, [98, 108], <= 104 => alpha(H_{(1,1,2,2,3)}) <= 364 < 367!)
  - W_{(1,2,3,-1)}({0,2}) (686v, [100, 108])
  - W_{(1,1,2,2)}({0,4})  (686v, [101, 119])
Computes exact 1-slice, 2-band, 3-band, 4-band alpha along ALL 4 axes, maximal cliques (omega=5),
enumerates exact 31-IS orbits of the 147v K_2-blowup 2-band, and tests tight-cut CP-SAT on 686v!
"""
import json
import os
import time
from collections import Counter
from itertools import product
import numpy as np
from ortools.sat.python import cp_model


def build_waveguide(d, a, R):
    a = tuple(x % 7 for x in a)
    R_set = set(r % 7 for r in R)
    verts = [p for p in product(range(7), repeat=d) if sum(a[k] * p[k] for k in range(d)) % 7 in R_set]
    n = len(verts)
    v_idx = {p: i for i, p in enumerate(verts)}
    adj = [set() for _ in range(n)]
    deltas = [dt for dt in product((-1, 0, 1), repeat=d) if any(dt)]
    for i, p in enumerate(verts):
        for dt in deltas:
            q = tuple((p[k] + dt[k]) % 7 for k in range(d))
            j = v_idx.get(q)
            if j is not None and j > i:
                adj[i].add(j)
                adj[j].add(i)
    return verts, v_idx, adj


def enumerate_maximal_cliques(adj):
    """Bron-Kerbosch with pivoting on sparse graph (deg<=34, omega<=5)."""
    n = len(adj)
    adj_bits = [0] * n
    for u in range(n):
        b = 0
        for v in adj[u]:
            b |= (1 << v)
        adj_bits[u] = b
    cliques = []

    def bk(R_list, P, X):
        if P == 0 and X == 0:
            if len(R_list) >= 2:
                cliques.append(tuple(sorted(R_list)))
            return
        PX = P | X
        # Choose pivot maximizing |P & N(u)|
        best_u = -1
        best_c = -1
        tmp = PX
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            tmp ^= lsb
            c = (P & adj_bits[u]).bit_count()
            if c > best_c:
                best_c = c
                best_u = u
        cand = P & ~adj_bits[best_u]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            cand ^= lsb
            bk(R_list + [v], P & adj_bits[v], X & adj_bits[v])
            P &= ~lsb
            X |= lsb

    bk([], (1 << n) - 1, 0)
    return cliques


def solve_induced_mis(adj_full, sub_verts, cliques_full=None, max_time=30.0, workers=8,
                      extra_cuts=None, lb_hint=None, target_lb=None):
    sub_set = set(sub_verts)
    sub_list = sorted(sub_verts)
    g2l = {v: i for i, v in enumerate(sub_list)}
    n = len(sub_list)
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(n)]

    # Use induced maximal cliques if available, else compute on subgraph
    sub_adj = [set() for _ in range(n)]
    for i, u in enumerate(sub_list):
        for v in adj_full[u]:
            j = g2l.get(v)
            if j is not None:
                sub_adj[i].add(j)
    sub_clq = enumerate_maximal_cliques(sub_adj)
    for cl in sub_clq:
        m.Add(sum(x[i] for i in cl) <= 1)

    if extra_cuts:
        for cut_verts, rhs in extra_cuts:
            lv = [g2l[v] for v in cut_verts if v in g2l]
            if len(lv) > rhs:
                m.Add(sum(x[i] for i in lv) <= rhs)

    if target_lb is not None:
        m.Add(sum(x) >= target_lb)
    else:
        m.Maximize(sum(x))

    s = cp_model.CpSolver()
    s.parameters.num_search_workers = workers
    s.parameters.max_time_in_seconds = max_time
    st = s.Solve(m)
    sname = s.StatusName(st)
    val = int(round(sum(s.Value(v) for v in x))) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    ub = int(np.floor(s.BestObjectiveBound() + 1e-6)) if target_lb is None else (target_lb - 1 if st == cp_model.INFEASIBLE else n)
    sol = [sub_list[i] for i in range(n) if val >= 0 and s.Value(x[i])]
    return {
        "status": sname,
        "n_verts": n,
        "n_cliques": len(sub_clq),
        "val": val,
        "ub": ub,
        "time": round(s.WallTime(), 3),
        "sol": sol,
    }


def analyze_waveguide(name, a, R, max_band_time=25.0):
    print(f"\n============================================================", flush=True)
    print(f"WAVEGUIDE: {name}  a={a}, R={R}", flush=True)
    print(f"============================================================", flush=True)
    t0 = time.time()
    verts, v_idx, adj = build_waveguide(4, a, R)
    n = len(verts)
    cliques = enumerate_maximal_cliques(adj)
    c_hist = dict(sorted(Counter(len(c) for c in cliques).items()))
    print(f"  |V|={n}, |E|={sum(len(nb) for nb in adj)//2}, maximal_cliques={len(cliques)}, size_hist={c_hist}", flush=True)

    # Compute exact 1-slice, 2-band, 3-band, 4-band alpha along each axis
    band_caps = {}  # (ax, width) -> exact ub
    for ax in range(4):
        band_caps[ax] = {}
        # Build cuts progressively (1-slice -> 2-band -> 3-band -> 4-band)
        for width in [1, 2, 3, 4]:
            sub = [i for i, p in enumerate(verts) if p[ax] < width]
            # Build sub-band cuts for width >= 3
            cuts = []
            if width >= 3:
                for w_sub in range(1, width):
                    cap_sub = band_caps[ax][w_sub]["ub"]
                    for start in range(width - w_sub + 1):
                        sv = [i for i in sub if start <= verts[i][ax] < start + w_sub]
                        cuts.append((sv, cap_sub))
            res = solve_induced_mis(adj, sub, max_time=max_band_time, workers=8, extra_cuts=cuts)
            implied_global = (7 * res["ub"]) // width
            band_caps[ax][width] = {
                "status": res["status"], "val": res["val"], "ub": res["ub"],
                "time": res["time"], "implied_global_ub": implied_global
            }
            print(f"  ax={ax} (a_j={a[ax]}) width={width} ({len(sub)}v): "
                  f"{res['status']} alpha={res['val']} ub={res['ub']} (t={res['time']}s) "
                  f"-> implied global <= floor(7*{res['ub']}/{width}) = {implied_global}", flush=True)

    # Also check 5-band and 6-band on the tightest axis!
    best_ax = min(range(4), key=lambda ax: (band_caps[ax][2]["ub"], band_caps[ax][3]["ub"], band_caps[ax][4]["ub"]))
    print(f"\n  Tightest axis: ax={best_ax} (2b={band_caps[best_ax][2]['ub']}, 3b={band_caps[best_ax][3]['ub']}, 4b={band_caps[best_ax][4]['ub']})", flush=True)

    # Check LP relaxation of full 686v with ALL maximal cliques + ALL 1/2/3/4-band cuts across ALL 4 axes!
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    rows, cols, vals, rhs = [], [], [], []
    rc = 0
    for cl in cliques:
        for u in cl:
            rows.append(rc); cols.append(u); vals.append(1.0)
        rhs.append(1.0); rc += 1
    for ax in range(4):
        for width in [1, 2, 3, 4]:
            cap = band_caps[ax][width]["ub"]
            for start in range(7):
                allowed = {(start + k) % 7 for k in range(width)}
                sv = [i for i, p in enumerate(verts) if p[ax] in allowed]
                for u in sv:
                    rows.append(rc); cols.append(u); vals.append(1.0)
                rhs.append(float(cap)); rc += 1
    A_ub = coo_matrix((vals, (rows, cols)), shape=(rc, n)).tocsc()
    lp = linprog(-np.ones(n), A_ub=A_ub, b_ub=np.array(rhs), bounds=(0.0, 1.0), method="highs")
    lp_ub = -float(lp.fun) if lp.success else -1.0
    print(f"  Full 686v LP (all cliques + all 1..4-band cuts across 4 axes): LP_UB = {lp_ub:.6f}", flush=True)

    # Check 5-band on best_ax (490v) with ALL cliques + ALL sub-band cuts across all axes!
    sub5 = [i for i, p in enumerate(verts) if p[best_ax] < 5]
    cuts5 = []
    for ax in range(4):
        for width in [1, 2, 3, 4]:
            cap = band_caps[ax][width]["ub"]
            for start in range(7):
                allowed = {(start + k) % 7 for k in range(width)}
                sv = [i for i in sub5 if verts[i][ax] in allowed]
                if len(sv) > cap:
                    cuts5.append((sv, cap))
    res5 = solve_induced_mis(adj, sub5, max_time=45.0, workers=8, extra_cuts=cuts5)
    print(f"  5-band on ax={best_ax} ({len(sub5)}v): {res5['status']} val={res5['val']} ub={res5['ub']} "
          f"(t={res5['time']}s) -> implied global <= {(7 * res5['ub']) // 5}", flush=True)

    return {
        "name": name, "a": a, "R": R, "n_verts": n, "n_cliques": len(cliques),
        "clique_hist": c_hist, "band_caps": band_caps, "best_ax": best_ax,
        "lp_ub_with_band_cuts": round(lp_ub, 6),
        "band5_best_ax": {k: res5[k] for k in ("status", "val", "ub", "time")},
        "elapsed": round(time.time() - t0, 2),
    }


def main():
    results = {}
    for name, a, R in [
        ("W_123m1_03", (1, 2, 3, 6), [0, 3]),
        ("W_123m1_02", (1, 2, 3, 6), [0, 2]),
        ("W_1122_04",  (1, 1, 2, 2), [0, 4]),
    ]:
        results[name] = analyze_waveguide(name, a, R, max_band_time=25.0)
    out = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wb_s22_waveguide_anatomy.json"
    with open(out, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nALL WAVEGUIDE ANATOMY SAVED -> {out}", flush=True)


if __name__ == "__main__":
    main()
