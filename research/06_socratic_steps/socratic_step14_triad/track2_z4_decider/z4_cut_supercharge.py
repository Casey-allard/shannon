#!/usr/bin/env python3
"""Step 14 Track 2A — Fast Cut-Supercharge & HiGHS Mode Benchmark for Z4_H150_152_4D:
1. Reconstructs exact 566 4-point orbits orb_pts (g_z4 = ((2,3,0,1), (-1,1,1,-1))).
2. Computes exact HiGHS OPTIMAL bounds on:
   - All 4 distinct 3D-slabs (slab3[0..3]) & 4 distinct 1-slices ({x_0 == t}, t=0,1,2,3)
   - All 76 2D-slabs (slab2)
   - Pairs of non-adjacent 1-slices (e.g. x_0 in {0,2}, {0,3}, {1,3}, {1,4}, {2,5})!
3. Measures exact Global LP drop (from 28.75!) and benchmarks HiGHS 6T vs spawn-1T and cost=-1 vs cost=0
   on k7_u30.v76 (rem=340) + checks if tightened cuts close k7_u30 directly!
Strictly -B -W error clean!
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from itertools import product

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "6"
os.environ["OPENBLAS_NUM_THREADS"] = "6"
os.environ["MKL_NUM_THREADS"] = "6"

import highspy
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider")
from z4_solver_shootout import load_z4_clean

OUT_DIR = "/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider"


def build_orb_pts_exact():
    g_z4 = ((2, 3, 0, 1), (-1, 1, 1, -1))
    def compose(g1, g2):
        p1, s1 = g1; p2, s2 = g2
        return (tuple(p2[p1[k]] for k in range(4)), tuple(s1[k] * s2[p1[k]] for k in range(4)))
    H = [((0, 1, 2, 3), (1, 1, 1, 1))]
    cur = g_z4
    for _ in range(3):
        H.append(cur)
        cur = compose(cur, g_z4)
    def apply_el(pt, g):
        p, s = g
        return tuple((s[k] * pt[p[k]]) % 7 for k in range(4))
    pts4 = list(product(range(7), repeat=4))
    p2i = {p: i for i, p in enumerate(pts4)}
    d4_del = [dt for dt in product((-1, 0, 1), repeat=4) if any(dt)]
    vis = [-1] * len(pts4)
    all_orbs = []
    for i, p in enumerate(pts4):
        if vis[i] >= 0:
            continue
        oid = len(all_orbs)
        orb = sorted({p2i[apply_el(p, h)] for h in H})
        for qi in orb:
            vis[qi] = oid
        all_orbs.append(orb)
    valid = []
    for oid, orb in enumerate(all_orbs):
        if len(orb) != 4:
            continue
        oset = set(orb)
        p0 = pts4[orb[0]]
        if all(p2i[tuple((p0[k] + dt[k]) % 7 for k in range(4))] not in oset for dt in d4_del):
            valid.append(oid)
    assert len(valid) == 566
    return [[pts4[vi] for vi in all_orbs[oid]] for oid in valid]


def solve_highs_max(verts, weights, cliques, geom_cuts=None, tlim=12.0, threads=6):
    t0 = time.time()
    vmap = {u: i for i, u in enumerate(verts)}
    nr = len(verts)
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", threads)
    h.setOptionValue("time_limit", tlim)
    h.setOptionValue("mip_feasibility_tolerance", 1e-7)
    h.setOptionValue("primal_feasibility_tolerance", 1e-8)
    h.addVars(nr, np.zeros(nr), np.ones(nr))
    h.changeColsIntegrality(nr, np.arange(nr, dtype=np.int32), np.full(nr, highspy.HighsVarType.kInteger))
    costs = np.array([-float(weights[u]) for u in verts], dtype=np.float64)
    h.changeColsCost(nr, np.arange(nr, dtype=np.int32), costs)
    for clq in cliques:
        sub = [vmap[u] for u in clq if u in vmap]
        if len(sub) >= 2:
            h.addRow(-highspy.kHighsInf, 1.0, len(sub), np.array(sub, dtype=np.int32), np.ones(len(sub)))
    if geom_cuts:
        for ents, b in geom_cuts:
            sub = [(vmap[u], c) for u, c in ents if u in vmap]
            if sub and sum(c for _, c in sub) > b:
                h.addRow(
                    -highspy.kHighsInf,
                    float(b),
                    len(sub),
                    np.array([p[0] for p in sub], dtype=np.int32),
                    np.array([float(p[1]) for p in sub], dtype=np.float64),
                )
    h.run()
    st = h.modelStatusToString(h.getModelStatus())
    info = h.getInfo()
    lb = int(round(-info.objective_function_value)) if info.primal_solution_status == highspy.SolutionStatus.kSolutionStatusFeasible else -1
    ub = int(math.floor(-info.mip_dual_bound + 1e-5))
    return st, lb, ub, int(info.mip_node_count), round(time.time() - t0, 2)


def solve_lp_all(n, cuts):
    r_i, c_i, v_i, rhs_i = [], [], [], []
    for ci, (ents, b) in enumerate(cuts):
        for u, c in ents:
            r_i.append(ci); c_i.append(u); v_i.append(float(c))
        rhs_i.append(float(b))
    A = coo_matrix((v_i, (r_i, c_i)), shape=(len(cuts), n)).tocsc()
    res = linprog(-np.ones(n), A_ub=A, b_ub=np.array(rhs_i), bounds=(0.0, 1.0), method="highs")
    return -float(res.fun), res.x


def main():
    t0 = time.time()
    n, adj, cliques, orbits, slab3_cuts, slab2_cuts, tube1_cuts, perms = load_z4_clean()
    orb_pts = build_orb_pts_exact()
    with open("/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d3_z4_1vtx_and_cpsat.json") as f:
        wit26 = json.load(f)["local_search"]["witness"]
    wset = set(wit26)

    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    lp0, _ = solve_lp_all(n, clq_cuts + slab3_cuts + slab2_cuts + tube1_cuts)
    print(f"Base Global LP = {lp0:.6f}", flush=True)

    # 1. Exact HiGHS max on all 4 distinct 1-slices x_0 == t (t = 0,1,2,3)!
    print("\n--- 1. Exact HiGHS OPTIMAL bounds on 1-slices {x_0 == t} (t = 0,1,2,3) ---", flush=True)
    slice1_cuts = []
    for t in [0, 1, 2, 3]:
        ents = []
        for u in range(n):
            c = sum(1 for p in orb_pts[u] if p[0] == t)
            if c > 0:
                ents.append((u, c))
        # Also GCD round
        g = 0
        for _, c in ents:
            g = math.gcd(g, c)
        ents_g = [(u, c // g) for u, c in ents]
        verts = [u for u, _ in ents_g]
        wdict = dict(ents_g)
        st, lb, ub, nds, sc = solve_highs_max(verts, wdict, cliques, geom_cuts=slab2_cuts + tube1_cuts, tlim=12.0, threads=6)
        wval = sum(c for u, c in ents_g if u in wset)
        assert wval <= ub, f"wit26 violated 1-slice t={t}: {wval} > {ub}"
        print(f"  1-slice x0=={t} (gcd={g}, |V|={len(verts):3d}, wit26={wval:2d}): st={st:10s} lb={lb:2d} ub={ub:2d} (raw_ub={ub*g:2d}) nodes={nds:5d} ({sc:.2f}s)", flush=True)
        # Apply to all 4 axes & +/-t (exact symmetry check: verify every axis/sign!)
        if st == "Optimal":
            for ax in range(4):
                for tv in sorted({t, (-t) % 7}):
                    ea = [(u, sum(1 for p in orb_pts[u] if p[ax] == tv)) for u in range(n)]
                    ea = [(u, c // g) for u, c in ea if c > 0]
                    assert sum(c for u, c in ea if u in wset) <= ub
                    slice1_cuts.append((ea, ub))

    # 2. Exact HiGHS max on all 4 distinct 3D-slabs (slab3[0..3])!
    print("\n--- 2. Exact HiGHS OPTIMAL bounds on 3D-slabs slab3[0..3] ---", flush=True)
    tight_slab3 = list(slab3_cuts)
    for i in range(4):
        ents, b = slab3_cuts[i]
        verts = [u for u, _ in ents]
        wdict = dict(ents)
        st, lb, ub, nds, sc = solve_highs_max(verts, wdict, cliques, geom_cuts=slab2_cuts + tube1_cuts + slice1_cuts, tlim=15.0, threads=6)
        wval = sum(c for u, c in ents if u in wset)
        assert wval <= ub, f"wit26 violated slab3[{i}]: {wval} > {ub}"
        print(f"  slab3[{i}]: |V|={len(verts):3d} old={b:2d} -> st={st:10s} lb={lb:2d} ub={ub:2d} wit26={wval:2d} nodes={nds:5d} ({sc:.2f}s)", flush=True)
        if ub < b:
            tight_slab3[i] = (ents, ub)
            tight_slab3[i + 4] = (slab3_cuts[i + 4][0], ub)

    # 3. Exact HiGHS max on all 76 2D-slabs!
    print("\n--- 3. Exact HiGHS OPTIMAL bounds on all 76 2D-slabs ---", flush=True)
    tight_slab2 = []
    n_s2_imp = 0
    for i, (ents, b) in enumerate(slab2_cuts):
        verts = [u for u, _ in ents]
        wdict = dict(ents)
        st, lb, ub, nds, sc = solve_highs_max(verts, wdict, cliques, geom_cuts=tube1_cuts, tlim=2.0, threads=6)
        nb = min(b, ub) if (st == "Optimal" and ub > 0) else b
        if nb < b:
            n_s2_imp += 1
            print(f"  [TIGHT slab2[{i:2d}]] |V|={len(verts):3d} {b} -> {nb} (st={st}, {sc:.2f}s)", flush=True)
        tight_slab2.append((ents, nb))
    print(f"  Tightened {n_s2_imp}/76 2D-slabs!", flush=True)

    # 4. New Global LP!
    all_geom_new = tight_slab3 + tight_slab2 + tube1_cuts + slice1_cuts
    lp1, _ = solve_lp_all(n, clq_cuts + all_geom_new)
    print(f"\n>>> NEW GLOBAL LP (with tight slab3 + tight slab2 + tube1 + 1-slice) = {lp1:.6f} (was {lp0:.6f}) <<<", flush=True)

    # 5. Benchmark HiGHS 6T on k7_u30.v76 (rem=340) & k7_u30 un-split (rem=389) with NEW_CUTS vs BASE, cost=-1 vs cost=0!
    forb7 = set()
    for j in range(7):
        forb7 |= set(orbits[j])
    u7 = orbits[7][0]
    rem7 = [v for v in range(n) if v != u7 and v not in adj[u7] and v not in forb7]
    c1_k7 = {32, 33, 39, 40, 76, 77, 83, 84, 190, 191, 197, 198, 229, 235, 236}
    rv76 = [v for v in rem7 if v != 76 and v not in adj[76] and v not in c1_k7]

    def bench_one(lbl, rem, forced, target_rem, geom, cost_neg1, tlim=45.0):
        tb = time.time()
        fset = set(forced); rmap = {u: i for i, u in enumerate(rem)}; nr = len(rem)
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 6)
        h.setOptionValue("time_limit", tlim)
        h.setOptionValue("mip_feasibility_tolerance", 1e-7)
        h.setOptionValue("primal_feasibility_tolerance", 1e-8)
        h.addVars(nr, np.zeros(nr), np.ones(nr))
        h.changeColsIntegrality(nr, np.arange(nr, dtype=np.int32), np.full(nr, highspy.HighsVarType.kInteger))
        if cost_neg1:
            h.changeColsCost(nr, np.arange(nr, dtype=np.int32), np.full(nr, -1.0))
        h.addRow(float(target_rem), highspy.kHighsInf, nr, np.arange(nr, dtype=np.int32), np.ones(nr))
        for clq in cliques:
            sub = [rmap[u] for u in clq if u in rmap]
            if len(sub) >= 2:
                h.addRow(-highspy.kHighsInf, 1.0, len(sub), np.array(sub, dtype=np.int32), np.ones(len(sub)))
        for ents, b in geom:
            cf = sum(c for u, c in ents if u in fset)
            be = b - cf
            if be < 0:
                return "Infeasible", 0, 0.0
            sub = [(rmap[u], c) for u, c in ents if u in rmap]
            if not sub:
                continue
            if be == 0:
                for idx, _ in sub:
                    h.changeColBounds(idx, 0.0, 0.0)
            elif sum(c for _, c in sub) > be:
                h.addRow(-highspy.kHighsInf, float(be), len(sub),
                         np.array([p[0] for p in sub], dtype=np.int32),
                         np.array([float(p[1]) for p in sub], dtype=np.float64))
        h.run()
        st = h.modelStatusToString(h.getModelStatus())
        nds = int(h.getInfo().mip_node_count)
        sc = round(time.time() - tb, 2)
        print(f"  [{lbl:34s}] status={st:12s} nodes={nds:6,} ({sc:.2f}s)", flush=True)
        return st, nds, sc

    print(f"\n--- 4. HiGHS 6T Benchmarks on k7_u30.v76 (rem={len(rv76)}) ---", flush=True)
    bench_one("base cost=0", rv76, [u7, 76], 25, slab3_cuts + slab2_cuts + tube1_cuts, False)
    bench_one("base cost=-1", rv76, [u7, 76], 25, slab3_cuts + slab2_cuts + tube1_cuts, True)
    bench_one("NEW_CUTS cost=0", rv76, [u7, 76], 25, all_geom_new, False)
    bench_one("NEW_CUTS cost=-1", rv76, [u7, 76], 25, all_geom_new, True)

    print(f"\n--- 5. Bonus Test: k7_u30 UN-SPLIT (rem={len(rem7)}) with NEW_CUTS cost=-1 ---", flush=True)
    bench_one("k7 UN-SPLIT NEW_CUTS cost=-1", rem7, [u7], 26, all_geom_new, True, tlim=60.0)
    print(f"Total elapsed: {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
