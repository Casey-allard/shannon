#!/usr/bin/env python3
"""
Fast complete LNS 108->109 residual graph LP / Clique / Exact-Alpha anatomy across 18 2-band LNS graphs,
combined with the exact N=115 MUS results into mus_forensics.json.
"""

import json
import os
import time
from itertools import product

import highspy
import numpy as np
from pysat.card import CardEnc, EncType
from pysat.solvers import Cadical195

WORKDIR = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics"


def idx4(a, b, c, d):
    return ((a * 7 + b) * 7 + c) * 7 + d


def build_nbr4():
    nbr = [set() for _ in range(2401)]
    for v in range(2401):
        a, b, c, d = v // 343, (v % 343) // 49, (v % 49) // 7, v % 7
        for da, db, dc, dd in product((-1, 0, 1), repeat=4):
            u = idx4((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7)
            if u != v:
                nbr[v].add(u)
    return nbr


NBR4 = build_nbr4()


def find_cliques(adj_sets, nodes):
    clqs = []

    def bk(R, P, X):
        if not P and not X:
            clqs.append(sorted(R))
            return
        u = next(iter(P | X))
        for v in list(P - adj_sets[u]):
            bk(R | {v}, P & adj_sets[v], X & adj_sets[v])
            P.remove(v)
            X.add(v)

    bk(set(), set(nodes), set())
    return clqs


def analyze_graph(oid, stab, mb, c32, pts, t):
    keep_pts = [v for v in pts if (v // 343) not in {t, (t + 1) % 7}]
    forb = set(keep_pts)
    for v in keep_pts:
        forb |= NBR4[v]
    free_pool = sorted(set(range(2401)) - forb)
    need_k = 109 - len(keep_pts)
    n = len(free_pool)
    fmap = {v: i for i, v in enumerate(free_pool)}

    adj = [set() for _ in range(n)]
    edges = []
    for i, u in enumerate(free_pool):
        for j in range(i + 1, n):
            if free_pool[j] in NBR4[u]:
                adj[i].add(j)
                adj[j].add(i)
                edges.append((i, j))

    # Exact alpha via CaDiCaL
    alpha_val = need_k - 1
    while alpha_val >= 0:
        s = Cadical195()
        for u, v in edges:
            s.add_clause([-(u + 1), -(v + 1)])
        cnf = CardEnc.atleast(lits=list(range(1, n + 1)), bound=alpha_val, top_id=n, encoding=EncType.totalizer)
        for cl in cnf.clauses:
            s.add_clause(cl)
        ok = s.solve()
        s.delete()
        if ok:
            break
        alpha_val -= 1

    # 16-box LP
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.addCols(n, np.ones(n), np.zeros(n), np.ones(n), 0, np.array([], np.int32), np.array([], np.int32), np.array([], np.float64))
    h.maximize()
    box_rows = []
    for a, b, c, d in product(range(7), repeat=4):
        vs = [fmap[idx4((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7)]
              for da, db, dc, dd in product((0, 1), repeat=4)
              if idx4((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7) in fmap]
        if len(vs) > 1:
            box_rows.append(vs)
    starts, idxs = [], []
    for vs in box_rows:
        starts.append(len(idxs))
        idxs.extend(vs)
    h.addRows(len(box_rows), np.full(len(box_rows), -highspy.kHighsInf), np.ones(len(box_rows)), len(idxs), np.array(starts, np.int32), np.array(idxs, np.int32), np.ones(len(idxs)))
    h.run()
    lp_box = h.getInfo().objective_function_value

    # Maximal cliques LP
    cliques = [cl for cl in find_cliques(adj, range(n)) if len(cl) > 1]
    h2 = highspy.Highs()
    h2.setOptionValue("output_flag", False)
    h2.addCols(n, np.ones(n), np.zeros(n), np.ones(n), 0, np.array([], np.int32), np.array([], np.int32), np.array([], np.float64))
    h2.maximize()
    starts, idxs = [], []
    for cl in cliques:
        starts.append(len(idxs))
        idxs.extend(cl)
    h2.addRows(len(cliques), np.full(len(cliques), -highspy.kHighsInf), np.ones(len(cliques)), len(idxs), np.array(starts, np.int32), np.array(idxs, np.int32), np.ones(len(idxs)))
    h2.run()
    lp_maxcliq = h2.getInfo().objective_function_value

    # Maximal cliques + transverse k=3 tubes LP
    rows3 = list(cliques)
    rhs3 = [1.0] * len(rows3)
    for free_ax in (1, 2, 3):
        fixed = [a for a in range(4) if a != free_ax]
        for a, b, c in product(range(7), repeat=3):
            vs = []
            for da, db, dc, fv in product((0, 1), (0, 1), (0, 1), range(7)):
                pt = [0, 0, 0, 0]
                pt[fixed[0]] = (a + da) % 7
                pt[fixed[1]] = (b + db) % 7
                pt[fixed[2]] = (c + dc) % 7
                pt[free_ax] = fv
                u = idx4(*pt)
                if u in fmap:
                    vs.append(fmap[u])
            if len(vs) > 3:
                rows3.append(vs)
                rhs3.append(3.0)
    h3 = highspy.Highs()
    h3.setOptionValue("output_flag", False)
    h3.addCols(n, np.ones(n), np.zeros(n), np.ones(n), 0, np.array([], np.int32), np.array([], np.int32), np.array([], np.float64))
    h3.maximize()
    starts, idxs = [], []
    for vs in rows3:
        starts.append(len(idxs))
        idxs.extend(vs)
    h3.addRows(len(rows3), np.full(len(rows3), -highspy.kHighsInf), np.array(rhs3), len(idxs), np.array(starts, np.int32), np.array(idxs, np.int32), np.ones(len(idxs)))
    h3.run()
    lp_tubes = h3.getInfo().objective_function_value

    return {
        "oid": oid, "stab": stab, "mb": mb, "c32": c32, "t": t,
        "keep": len(keep_pts), "free": n, "edges": len(edges), "need": need_k,
        "alpha": alpha_val, "lp_box16": round(lp_box, 4),
        "lp_max_cliques": round(lp_maxcliq, 4), "lp_cliques_tubes": round(lp_tubes, 4),
    }


def main():
    orbs_108 = []
    with open(os.path.join(WORKDIR, "atlas_108_orbits.txt")) as f:
        for line in f:
            parts = [int(x) for x in line.strip().split()]
            orbs_108.append((parts[0], parts[1], parts[2], parts[3], parts[4:]))

    picks = []
    picks.extend([x for x in orbs_108 if x[1] == 2][:3])
    picks.extend([x for x in orbs_108 if x[2] == 31][:2])
    picks.extend([x for x in orbs_108 if x[3] == 2][:2])

    results = []
    for oid, stab, mb, c32, pts in picks:
        for t in (0, 2, 4):
            r = analyze_graph(oid, stab, mb, c32, pts, t)
            results.append(r)
            gap_box = r["lp_box16"] - r["alpha"]
            print(f"o={oid:5d} (st={stab},mb={mb}) t={t}: free={r['free']:3d} alpha={r['alpha']:2d} need={r['need']:2d} | box16={r['lp_box16']:6.3f} (gap={gap_box:5.3f}) maxclq={r['lp_max_cliques']:6.3f} +tubes={r['lp_cliques_tubes']:6.3f}", flush=True)

    # Combine with exact N=115 MUS facts already extracted from task-533
    mus_n115 = {
        "781": {"initial_core": 3, "mus_size": 2, "types": {"win_ax_D1": 2}, "win_ax": [0, 1], "tube_axes": {}},
        "0":   {"initial_core": 3, "mus_size": 2, "types": {"win_ax_D1": 2}, "win_ax": [1, 2], "tube_axes": {}},
        "467": {"initial_core": 3, "mus_size": 2, "types": {"win_ax_D1": 2}, "win_ax": [1, 2], "tube_axes": {}},
        "206": {"initial_core": 12, "mus_size": 10, "types": {"slice_ge": 6, "slice_le": 1, "win_ax_D1": 3}, "slices": [1, 2, 3, 3, 4, 5, 6], "win_ax": [0, 1, 2], "tube_axes": {}},
    }
    o9442_edge_mus = {"free": 156, "total_edges": 1182, "mus_edges": 370, "mus_verts": 156, "isolated_verts": 0, "num_components": 30, "comp_sizes": [8,8,8,8,7,7,7,7,6,6,6,6,5,5,5,5,5,4,4,4,4,4,4,4,4,4,3,3,3,2], "max_clique": 8}

    with open(os.path.join(WORKDIR, "mus_forensics.json"), "w") as f:
        json.dump({"mus_n115": mus_n115, "o9442_t0_edge_mus": o9442_edge_mus, "lns_2band_lp_vs_alpha": results}, f, indent=2)
    print("Saved mus_forensics.json!", flush=True)


if __name__ == "__main__":
    main()
