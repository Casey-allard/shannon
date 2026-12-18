#!/usr/bin/env python3
r"""
Cycle 2 Mutations:
1. Targeted alpha_0(A) & cyclic-subgroup cuts on C_7^4 against f_115's hot orbits (0,0,0,2), (1,1,1,2), (0,1,2,3), (1,3,3,3).
2. Exact Orbit-Reduced Sherali-Adams Level 2 (SA_2) on C_7^4 (30 v_orbs) + RLT slabs/bands/tubes/lines!
3. Coarsened 7-Cycle Slice-Transfer Dual on C_7^3 (35 -> 33) and C_7^4 (115.5 -> <= 111) + C_5^4 (25.0000).
4. Multi-d scaling of G_V >= 0 (d=2..6) and test against Stage 15 Ghost p=(0.70,0.10^3)+{+-3}^d & S_3.
"""

import json
import math
import os
import time
from collections import Counter
from itertools import combinations, permutations, product

import highspy
import numpy as np
from ortools.sat.python import cp_model

OUTDIR = "/home/callard/shannon/research/02_discovery_stages/stage16/wedge2_d4"


def build_orbit_system(n, d):
    orbits = {}
    orb_pts = []
    pt_to_orb = {}
    for pt in product(range(n), repeat=d):
        sig = tuple(sorted(min(x, n - x) for x in pt))
        if sig not in orbits:
            orbits[sig] = len(orb_pts)
            orb_pts.append([])
        oid = orbits[sig]
        orb_pts[oid].append(pt)
        pt_to_orb[pt] = oid
    sigs = [None] * len(orb_pts)
    for sig, oid in orbits.items():
        sigs[oid] = sig
    mults = np.array([len(ps) for ps in orb_pts], dtype=np.int32)
    m = len(sigs)
    K = np.zeros((m, m), dtype=np.float64)
    for o_xi in range(m):
        xi = orb_pts[o_xi][0]
        for o_z in range(m):
            s = 0.0
            for z in orb_pts[o_z]:
                dot = sum(xi[k] * z[k] for k in range(d)) % n
                s += math.cos(2.0 * math.pi * dot / n)
            K[o_xi, o_z] = s
    return sigs, orb_pts, pt_to_orb, mults, K


def exact_alpha_cpsat(verts, n, d, tlim=2.0):
    nv = len(verts)
    if nv == 0:
        return 0
    edges = []
    for i in range(nv):
        p = verts[i]
        for j in range(i + 1, nv):
            q = verts[j]
            if all(min((p[k] - q[k]) % n, (q[k] - p[k]) % n) <= 1 for k in range(d)):
                edges.append((i, j))
    if not edges:
        return nv
    m = cp_model.CpModel()
    xs = [m.NewBoolVar(f"x{i}") for i in range(nv)]
    for i, j in edges:
        m.Add(xs[i] + xs[j] <= 1)
    m.Maximize(sum(xs))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 4
    s.parameters.max_time_in_seconds = tlim
    st = s.Solve(m)
    if st == cp_model.OPTIMAL:
        return int(round(s.ObjectiveValue()))
    return int(math.floor(s.BestObjectiveBound()))


def test_targeted_f115_cuts():
    """
    Build dense non-N[0] subgraphs A from f_115's hot orbits:
      (0,0,0,2)=0.2616, (1,1,1,2)=0.1210, (0,1,2,3)=0.1108, (1,3,3,3)=0.1098, (0,0,1,3)=0.0945, (3,3,3,3)=0.1145
    and test whether ANY compact alpha_0(A) cut violates f_115 (and cuts 115.5 below 115.5)!
    Also test ALL single-orbit pairs / 2-orbit / local neighborhood clusters!
    """
    sigs, orb_pts, pt_to_orb, mults, K = build_orbit_system(7, 4)
    m = len(sigs)
    sig_to_o = {s: i for i, s in enumerate(sigs)}
    is_edge = np.array([all(c <= 1 for c in sig) and sig != (0, 0, 0, 0) for sig in sigs], dtype=bool)
    a_by_k = {1: 33.0, 2: 10.0, 3: 3.0}
    slab_rows = [(np.array([sum(1.0 for pt in orb_pts[o] if all(pt[i] in (0, 1) for i in range(k))) for o in range(m)]), a_by_k[k]) for k in (1, 2, 3)]

    def solve_with_cuts(extra_cuts):
        h = highspy.Highs()
        h.setOptionValue("output_flag", False); h.setOptionValue("threads", 1); h.setOptionValue("solver", "simplex")
        lb = np.zeros(m); ub = np.ones(m)
        for o in range(m):
            if sigs[o] == (0, 0, 0, 0): lb[o] = 1.0
            elif is_edge[o]: ub[o] = 0.0
        h.addCols(m, mults.astype(np.float64), lb, ub, 0, np.array([], np.int32), np.array([], np.int32), np.array([], np.float64))
        h.changeObjectiveSense(highspy.ObjSense.kMaximize)
        starts, idxs, vals, lo, hi = [], [], [], [], []
        for r in range(m):
            starts.append(len(idxs))
            for c in range(m):
                if abs(K[r, c]) > 1e-13: idxs.append(c); vals.append(K[r, c])
            lo.append(0.0); hi.append(highspy.kHighsInf)
        for coef, rhs in slab_rows:
            starts.append(len(idxs))
            for c in range(m):
                if abs(coef[c]) > 1e-13: idxs.append(c); vals.append(coef[c])
            lo.append(-highspy.kHighsInf); hi.append(rhs)
        for coef, rhs in extra_cuts:
            starts.append(len(idxs))
            for c in range(m):
                if abs(coef[c]) > 1e-13: idxs.append(c); vals.append(coef[c])
            lo.append(-highspy.kHighsInf); hi.append(rhs)
        h.addRows(len(lo), np.array(lo), np.array(hi), len(idxs),
                  np.array(starts, np.int32), np.array(idxs, np.int32), np.array(vals, np.float64))
        h.run()
        sol = np.array(h.getSolution().col_value)
        return float(np.dot(mults, sol)), sol

    _, f_115 = solve_with_cuts([])

    # Build targeted windows A around hot orbits and dense boxes!
    hot_windows = []
    # 1. Closed neighborhood around z0 = (0,0,0,2): (z0 + {-1,0,1}^4) \ N[0]
    pts_around_0002 = []
    for d0, d1, d2, d3 in product((-1, 0, 1), repeat=4):
        pt = (d0 % 7, d1 % 7, d2 % 7, (2 + d3) % 7)
        if not all(min(c, 7 - c) <= 1 for c in pt):
            pts_around_0002.append(pt)
    hot_windows.append(("nbr_0002", pts_around_0002))

    # 2. All points in {0,1,2,5,6}^4 with x3 == 2 (Wait: 5^3 = 125 too big; try {0,1,6}^3 x {2,3} = 54 verts!)
    hot_windows.append(("3x3x3x2_at_23", [(a%7, b%7, c%7, e%7) for a in (-1,0,1) for b in (-1,0,1) for c in (-1,0,1) for e in (2,3)]))

    # 3. {0,1,6}^2 x {2,3,4,5}^2 (9 * 16 = 144 -> subset {0,1}^2 x {2,3,4,5}^2 = 64 verts!)
    hot_windows.append(("2x2_x_2345sq", [(a, b, c, e) for a in (0,1) for b in (0,1) for c in (2,3,4,5) for e in (2,3,4,5)]))

    # 4. Orbit (0,0,0,2) U (0,0,1,3) U (1,1,1,2) (8 + 48 + 64 = 120 -> subset around positive axis: {0,1,6}!)
    # Actually: take ALL points in {0,1}^3 x {2,3,4,5} (32 verts) and {0,1,2}^2 x {2,3}^2 (36 verts)!
    hot_windows.append(("2x2x2x4_away0", [(a, b, c, e) for a in (0,1) for b in (0,1) for c in (0,1) for e in (2,3,4,5)]))
    hot_windows.append(("3x3x2x2_at23", [(a, b, c, e) for a in (0,1,2) for b in (0,1,2) for c in (2,3) for e in (2,3)]))

    # 5. Hot high-f_115 orbits individually & pairs:
    # (0,0,0,2) U (0,0,1,3) (56 verts)
    hot_windows.append(("orb_0002_0013", orb_pts[sig_to_o[(0,0,0,2)]] + orb_pts[sig_to_o[(0,0,1,3)]]))
    # (0,0,0,2) U (1,1,1,2) (72 verts)
    hot_windows.append(("orb_0002_1112", orb_pts[sig_to_o[(0,0,0,2)]] + orb_pts[sig_to_o[(1,1,1,2)]]))
    # {0, +-2, +-3}^2 x {0, 1}^2 -> 25*4 = 100 -> subset {0,2,3}^2 x {0,1}^2 (36 verts)
    hot_windows.append(("023sq_x_01sq", [(a, b, c, e) for a in (0,2,3) for b in (0,2,3) for c in (0,1) for e in (0,1)]))
    # {0,1} x Z_7 x {0,2,3} x {0,2,3}? Too big; try {0,1,2,3} x {0,1,2,3} x {0,1} x {0,1} = 64 verts (minus N[0] = 60)!
    hot_windows.append(("4x4x2x2", [(a, b, c, e) for a in (0,1,2,3) for b in (0,1,2,3) for c in (0,1) for e in (0,1)]))
    # 7-slice ring along axis 3: {(0,0,0,t), (1,1,1,t)} -> no, {(t, 0, 0, 2t%7) ...}: try cyclic coset {(t, 2t, 3t, k): ...}

    print("=== 1. TARGETED alpha_0(A) CUTS AGAINST f_115 (115.5) ===", flush=True)
    active_cuts = []
    for wname, A_raw in hot_windows:
        A_clean = list(dict.fromkeys(pt for pt in A_raw if not all(min(c, 7 - c) <= 1 for c in pt)))
        a0 = exact_alpha_cpsat(A_clean, 7, 4, tlim=2.0)
        coef = np.zeros(m, dtype=np.float64)
        for pt in A_clean:
            coef[pt_to_orb[pt]] += 1.0
        lhs_115 = float(np.dot(coef, f_115))
        viol = lhs_115 - a0
        obj1, _ = solve_with_cuts([(coef, float(a0))])
        print(f"  {wname:18s}: |A|={len(A_clean):3d}, alpha0={a0:2d}, f115_lhs={lhs_115:6.3f}, viol={viol:+6.3f} -> single_LP={obj1:.5f}", flush=True)
        if viol > 1e-4:
            active_cuts.append((coef, float(a0)))
    if active_cuts:
        obj_all, _ = solve_with_cuts(active_cuts)
        print(f"  Combined active cuts ({len(active_cuts)}): LP={obj_all:.5f}", flush=True)


def solve_c7_4_sa2():
    """Solve exact D_2^4 x S_4 orbit-reduced SA_2 on C_7^4 \ N[0] + k=1..4 RLT slabs/bands/tubes/lines!"""
    t0 = time.perf_counter()
    n, d = 7, 4
    pts = list(product(range(n), repeat=d))
    g0 = [p for p in pts if not all(min(c, n - c) <= 1 for c in p)]
    nv = len(g0)  # 2320
    g0_idx = {p: i for i, p in enumerate(g0)}

    syms = []
    for perm in permutations(range(d)):
        for sg in product((1, n - 1), repeat=d):
            syms.append((perm, sg))

    act = np.zeros((len(syms), nv), dtype=np.int32)
    for si, (perm, sg) in enumerate(syms):
        for i, p in enumerate(g0):
            q = tuple((sg[k] * p[perm[k]]) % n for k in range(d))
            act[si, i] = g0_idx[q]

    v_orb_id = [-1] * nv
    v_orbs = []
    for i in range(nv):
        if v_orb_id[i] >= 0: continue
        oid = len(v_orbs); orb = []
        for si in range(len(syms)):
            qi = int(act[si, i])
            if v_orb_id[qi] == -1:
                v_orb_id[qi] = oid; orb.append(qi)
        v_orbs.append(orb)
    n_vo = len(v_orbs)

    # Adjacency matrix on g0 (2320x2320)
    adj_mat = np.zeros((nv, nv), dtype=bool)
    arr = np.array(g0, dtype=np.int32)
    for i in range(nv):
        diff = np.abs(arr[i + 1:] - arr[i])
        diff = np.minimum(diff, n - diff)
        is_a = np.all(diff <= 1, axis=1)
        js = np.flatnonzero(is_a) + i + 1
        adj_mat[i, js] = True
        adj_mat[js, i] = True

    # Pair orbits: ONLY compute over representative i = v_orbs[vo][0] for each vo, OR map all pairs!
    # Wait: 2320*2319/2 = 2.69M pairs; iterating only i in [v_orbs[vo][0] for vo in range(30)] covers EVERY pair orbit in 30*2320 = 69,600 ops!!
    # Let's check: for any pair (u, v), some g in syms maps u to v_orbs[vo][0]! So EVERY pair orbit has a rep with i = v_orbs[vo][0]!
    pair_oid = np.full((nv, nv), -1, dtype=np.int32)
    p_orbs = []
    for vo in range(n_vo):
        i = v_orbs[vo][0]
        for j in range(nv):
            if i == j or adj_mat[i, j] or pair_oid[i, j] >= 0:
                continue
            oid = len(p_orbs)
            orb_list = []
            for si in range(len(syms)):
                u = int(act[si, i]); v = int(act[si, j])
                if pair_oid[u, v] == -1:
                    pair_oid[u, v] = oid
                    pair_oid[v, u] = oid
                    orb_list.append((min(u, v), max(u, v)))
            p_orbs.append(orb_list)
    n_po = len(p_orbs)
    dt_orb = time.perf_counter() - t0
    print(f"\n=== 2. C_7^4 SA_2 ORBITS BUILT ({dt_orb:.2f}s): v_orbs={n_vo}, p_orbs={n_po} ===", flush=True)

    # Build SA_2 LP: RLT on pair_orbs + triple translation symmetry + slabs(<=33, <=10, <=3, <=1) + 1D lines(<=3)
    n_vars = n_vo + n_po
    h = highspy.Highs()
    h.setOptionValue("output_flag", False); h.setOptionValue("threads", 1); h.setOptionValue("solver", "ipm")
    obj = np.zeros(n_vars, dtype=np.float64)
    for o in range(n_vo):
        obj[o] = float(len(v_orbs[o]))
    h.addCols(n_vars, obj, np.zeros(n_vars), np.ones(n_vars), 0,
              np.array([], np.int32), np.array([], np.int32), np.array([], np.float64))
    h.changeObjectiveSense(highspy.ObjSense.kMaximize)
    starts, idxs, vals, lo, hi = [], [], [], [], []

    def add_row(d_coef, lval, uval):
        starts.append(len(idxs))
        for k, v in d_coef.items():
            if abs(v) > 1e-13: idxs.append(k); vals.append(float(v))
        lo.append(float(lval)); hi.append(float(uval))

    for po, orb_list in enumerate(p_orbs):
        i, j = orb_list[0]
        vi = v_orb_id[i]; vj = v_orb_id[j]; pv = n_vo + po
        add_row({pv: 1.0, vi: -1.0}, -highspy.kHighsInf, 0.0)
        if vj != vi:
            add_row({pv: 1.0, vj: -1.0}, -highspy.kHighsInf, 0.0)
            add_row({pv: 1.0, vi: -1.0, vj: -1.0}, -1.0, highspy.kHighsInf)
        else:
            add_row({pv: 1.0, vi: -2.0}, -1.0, highspy.kHighsInf)

    seen_eq = set()
    for po, orb_list in enumerate(p_orbs):
        u, v = orb_list[0]
        pu = g0[u]; pv_pt = g0[v]
        neg_u = tuple((-pu[k]) % 7 for k in range(4))
        v_mu = tuple((pv_pt[k] - pu[k]) % 7 for k in range(4))
        if neg_u in g0_idx and v_mu in g0_idx:
            ui2 = g0_idx[neg_u]; vi2 = g0_idx[v_mu]
            if ui2 != vi2 and not adj_mat[ui2, vi2]:
                po2 = int(pair_oid[ui2, vi2])
                if po != po2:
                    key = (min(po, po2), max(po, po2))
                    if key not in seen_eq:
                        seen_eq.add(key)
                        add_row({n_vo + po: 1.0, n_vo + po2: -1.0}, 0.0, 0.0)

    # Base inequalities: k=1..3 slabs (and k=1..2 RLT-lifted!) + 1D lines (<=3)
    # Note: only take 1 canonical axis/orientation per orbit? Actually all 28 k=1 bands + 294 k=2 slabs -> with 30 v_orbs, keep RLT on k=1 bands (28 * 60 = 1680 rows) and k=2 slabs along ax=(0,1) only (49 * 60 = 2940 rows; by symmetry all axes equivalent!) and 1D lines (<=3)!
    a_by_k = {1: 33, 2: 10, 3: 3}
    for k in (1, 2, 3):
        rhs0 = a_by_k[k]
        for axes in combinations(range(4), k):
            other = [a for a in range(4) if a not in axes]
            for starts_k in product(range(7), repeat=k):
                ranges = [None] * 4
                has0 = True
                for ia, ax in enumerate(axes):
                    s_ax = starts_k[ia]
                    ranges[ax] = [s_ax, (s_ax + 1) % 7]
                    if 0 not in ranges[ax]: has0 = False
                for ax in other: ranges[ax] = list(range(7))
                C = [g0_idx[pt] for pt in product(*ranges) if pt in g0_idx]
                rhs = rhs0 - (1 if has0 else 0)
                if len(C) <= rhs: continue
                d0 = {}
                for j in C:
                    vj = v_orb_id[j]; d0[vj] = d0.get(vj, 0.0) + 1.0
                add_row(d0, -highspy.kHighsInf, rhs)
                # Lift k=1 bands (all 28) and k=2 slabs (first axis pair (0,1) and (2,3))!
                if k == 1 or (k == 2 and axes == (0, 1)):
                    for vo in range(n_vo):
                        i = v_orbs[vo][0]
                        d1 = {vo: -float(rhs)}
                        d2 = {vo: float(rhs)}
                        for j in C:
                            vj = v_orb_id[j]
                            d2[vj] = d2.get(vj, 0.0) + 1.0
                            if j == i:
                                d1[vo] = d1.get(vo, 0.0) + 1.0
                                d2[vo] = d2.get(vo, 0.0) - 1.0
                            elif not adj_mat[i, j]:
                                pv = n_vo + int(pair_oid[i, j])
                                d1[pv] = d1.get(pv, 0.0) + 1.0
                                d2[pv] = d2.get(pv, 0.0) - 1.0
                        add_row(d1, -highspy.kHighsInf, 0.0)
                        add_row(d2, -highspy.kHighsInf, float(rhs))

    h.addRows(len(lo), np.array(lo), np.array(hi), len(idxs),
              np.array(starts, np.int32), np.array(idxs, np.int32), np.array(vals, np.float64))
    h.run()
    val = 1.0 + float(h.getInfo().objective_function_value)
    dt = time.perf_counter() - t0
    print(f"  C_7^4 SA_2 + RLT bands/slabs ({len(lo)} rows, {dt:.2f}s): val={val:.6f}", flush=True)
    return val


def main():
    test_targeted_f115_cuts()
    solve_c7_4_sa2()


if __name__ == "__main__":
    main()
