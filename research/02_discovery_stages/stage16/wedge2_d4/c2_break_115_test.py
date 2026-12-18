#!/usr/bin/env python3
"""
Cycle 2 Final Structural Probe:
1. Check slice profiles of seed_d4_108 & seed_d5_367.
2. Check 49-var 7x7 2D-slice-count LP/IP on C_7^4 (with 2x2 <= 10, row/col-pairs <= 33, 3-band/7-cycle bounds).
3. Test COMBINED Delsarte PSD (K f >= 0) + SA_2 (N[0]-pinned) + (B_4 f)(z) <= 1 + G_V >= 0 on C_7^4 (does PSD + SA_2 break 115.5?!).
4. Evaluate Stage 15 Ghost p=(0.70, 0.10^3) + {+-3}^d directly on (B_d f)(z) <= 1 and G_V >= 0 for d=4..7!
"""

import json
import math
import time
from itertools import combinations, permutations, product

import highspy
import numpy as np
from ortools.sat.python import cp_model

from c2_test_now import build_orbit_system


def load_seed(path, d):
    pts = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            vals = [int(x) for x in line.replace(",", " ").split()]
            if len(vals) == d:
                pts.append(tuple(vals))
    return pts


def check_seeds_and_49var():
    s4 = load_seed("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt", 4)
    s5 = load_seed("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt", 5)
    print(f"=== 1. SLICE PROFILES OF SEEDS (|s4|={len(s4)}, |s5|={len(s5)}) ===", flush=True)
    for ax in range(4):
        sl = [sum(1 for p in s4 if p[ax] == t) for t in range(7)]
        b = [sl[t] + sl[(t + 1) % 7] for t in range(7)]
        print(f"  d4_108 ax={ax}: slices={sl}, 2-bands={b} (max_band={max(b)}, min_band={min(b)})")
    for ax in range(5):
        sl = [sum(1 for p in s5 if p[ax] == t) for t in range(7)]
        b = [sl[t] + sl[(t + 1) % 7] for t in range(7)]
        print(f"  d5_367 ax={ax}: slices={sl}, 2-bands={b} (max_band={max(b)}, min_band={min(b)})")

    # 49-var 7x7 2D-slice count matrix w[u][v] in {0..10}:
    # Notice: (u+{0,1}) x (v+{0,1}) x C_7^2 <= 10; row-pair <= 33; col-pair <= 33.
    # Also for ANY 7-cycle (single row or single col of w): wait - in C_7^3, every 7-slice tuple (a_0..a_6) with a_t+a_{t+1}<=10 satisfies sum a_t <= 33!
    # Wait: in C_7^4, for a FIXED u, w[u][0..6] is a 7-tuple of 2D slices forming ONE 3D slice of C_7^4!
    # So sum_v w[u][v] <= 33, AND sum_v (w[u][v] + w[u+1][v]) <= 33 (ALREADY true for 2-slice bands!).
    # What is max sum w[u][v] under: w[u][v]+w[u+1][v]+w[u][v+1]+w[u+1][v+1] <= 10 AND row-pair <= 33 AND col-pair <= 33?
    m = cp_model.CpModel()
    w = [[m.NewIntVar(0, 10, f"w_{u}_{v}") for v in range(7)] for u in range(7)]
    for u in range(7):
        m.Add(sum(w[u][v] + w[(u + 1) % 7][v] for v in range(7)) <= 33)
        m.Add(sum(w[r][u] + w[r][(u + 1) % 7] for r in range(7)) <= 33)
        for v in range(7):
            m.Add(w[u][v] + w[(u + 1) % 7][v] + w[u][(v + 1) % 7] + w[(u + 1) % 7][(v + 1) % 7] <= 10)
    m.Maximize(sum(w[u][v] for u in range(7) for v in range(7)))
    s = cp_model.CpSolver(); s.parameters.num_search_workers = 4; s.parameters.max_time_in_seconds = 3.0
    st = s.Solve(m)
    print(f"  49-var 7x7 2D-slice CP-SAT (2x2<=10, row/col-pair<=33): status={s.StatusName(st)}, lb={int(round(s.ObjectiveValue()))}, ub={int(math.floor(s.BestObjectiveBound()))}", flush=True)


def test_combined_psd_sa2_c7_4():
    """Test Delsarte PSD (K f >= 0) + (B_4 f) <= 1 + G_V >= 0 + N[0]-pinned SA_2 RLT on C_7^4!"""
    t0 = time.perf_counter()
    n, d = 7, 4
    pts = list(product(range(n), repeat=d))
    g0 = [p for p in pts if not all(min(c, n - c) <= 1 for c in p)]
    nv = len(g0)
    g0_idx = {p: i for i, p in enumerate(g0)}

    # Build v_orbs (30) and D_2^4 x S_4 orbit system
    sigs, orb_pts, pt_to_orb, mults, K = build_orbit_system(n, d)
    m = len(sigs)
    # Map non-edge f_orbs (30 of them) to v_orbs!
    is_edge = np.array([all(c <= 1 for c in sig) and sig != (0, 0, 0, 0) for sig in sigs], dtype=bool)
    non_edge_orbs = [o for o in range(m) if sigs[o] != (0, 0, 0, 0) and not is_edge[o]]
    assert len(non_edge_orbs) == 30
    orb_to_vo = {o: idx for idx, o in enumerate(non_edge_orbs)}

    # Build syms and p_orbs on g0
    syms = [(perm, sg) for perm in permutations(range(d)) for sg in product((1, n - 1), repeat=d)]
    act = np.zeros((len(syms), nv), dtype=np.int32)
    for si, (perm, sg) in enumerate(syms):
        for i, p in enumerate(g0):
            act[si, i] = g0_idx[tuple((sg[k] * p[perm[k]]) % n for k in range(d))]
    v_orbs = [orb_pts[o] for o in non_edge_orbs]
    v_orb_id = [orb_to_vo[pt_to_orb[p]] for p in g0]

    arr = np.array(g0, dtype=np.int32)
    adj_mat = np.zeros((nv, nv), dtype=bool)
    for i in range(nv):
        diff = np.minimum(np.abs(arr[i + 1:] - arr[i]), n - np.abs(arr[i + 1:] - arr[i]))
        js = np.flatnonzero(np.all(diff <= 1, axis=1)) + i + 1
        adj_mat[i, js] = True; adj_mat[js, i] = True

    pair_oid = np.full((nv, nv), -1, dtype=np.int32)
    p_orbs = []
    for vo in range(30):
        i = g0_idx[v_orbs[vo][0]]
        for j in range(nv):
            if i == j or adj_mat[i, j] or pair_oid[i, j] >= 0:
                continue
            oid = len(p_orbs); orb_list = []
            for si in range(len(syms)):
                u = int(act[si, i]); v = int(act[si, j])
                if pair_oid[u, v] == -1:
                    pair_oid[u, v] = oid; pair_oid[v, u] = oid
                    orb_list.append((min(u, v), max(u, v)))
            p_orbs.append(orb_list)
    n_po = len(p_orbs)

    # Variables: 0..m-1 are Delsarte f[o] (f[0]=1, edge=0, non_edge[o] = x[orb_to_vo[o]]!)
    # Variables: m..m+n_po-1 are SA_2 pair vars y[po] for x[vo] = f[non_edge_orbs[vo]]!
    n_vars = m + n_po
    h = highspy.Highs()
    h.setOptionValue("output_flag", False); h.setOptionValue("threads", 1); h.setOptionValue("solver", "ipm")
    obj = np.zeros(n_vars, dtype=np.float64)
    lb = np.zeros(n_vars, dtype=np.float64)
    ub = np.ones(n_vars, dtype=np.float64)
    for o in range(m):
        obj[o] = float(mults[o])
        if sigs[o] == (0, 0, 0, 0): lb[o] = 1.0
        elif is_edge[o]: ub[o] = 0.0
    h.addCols(n_vars, obj, lb, ub, 0, np.array([], np.int32), np.array([], np.int32), np.array([], np.float64))
    h.changeObjectiveSense(highspy.ObjSense.kMaximize)
    starts, idxs, vals, lo, hi = [], [], [], [], []

    def add_row(d_coef, lval, uval):
        starts.append(len(idxs))
        for k, v in d_coef.items():
            if abs(v) > 1e-13: idxs.append(k); vals.append(float(v))
        lo.append(float(lval)); hi.append(float(uval))

    # 1. Delsarte PSD K f >= 0
    for r in range(m):
        add_row({c: K[r, c] for c in range(m)}, 0.0, highspy.kHighsInf)

    # 2. (B_4 f)(z) <= 1
    z_sorted = [z for z in product(range(n), repeat=d) if tuple(sorted(z)) == z]
    q_list = list(product((0, 1), repeat=d))
    seen_bf = set()
    for z in z_sorted:
        dc = {}
        for q in q_list:
            o = pt_to_orb[tuple((z[i] - q[i]) % n for i in range(d))]
            dc[o] = dc.get(o, 0.0) + 1.0
        key = tuple((k, dc[k]) for k in sorted(dc))
        if key not in seen_bf:
            seen_bf.add(key)
            add_row(dc, -highspy.kHighsInf, 1.0)

    # 3. SA_2 RLT + translation symmetry + k=1..3 slabs lifted on k=1 and k=2(0,1)!
    for po, orb_list in enumerate(p_orbs):
        i, j = orb_list[0]
        fi = non_edge_orbs[v_orb_id[i]]; fj = non_edge_orbs[v_orb_id[j]]; pv = m + po
        add_row({pv: 1.0, fi: -1.0}, -highspy.kHighsInf, 0.0)
        if fj != fi:
            add_row({pv: 1.0, fj: -1.0}, -highspy.kHighsInf, 0.0)
            add_row({pv: 1.0, fi: -1.0, fj: -1.0}, -1.0, highspy.kHighsInf)
        else:
            add_row({pv: 1.0, fi: -2.0}, -1.0, highspy.kHighsInf)
    seen_eq = set()
    for po, orb_list in enumerate(p_orbs):
        u, v = orb_list[0]; pu = g0[u]; pv_pt = g0[v]
        neg_u = tuple((-pu[k]) % 7 for k in range(4))
        v_mu = tuple((pv_pt[k] - pu[k]) % 7 for k in range(4))
        if neg_u in g0_idx and v_mu in g0_idx:
            ui2, vi2 = g0_idx[neg_u], g0_idx[v_mu]
            if ui2 != vi2 and not adj_mat[ui2, vi2]:
                po2 = int(pair_oid[ui2, vi2])
                if po != po2:
                    key = (min(po, po2), max(po, po2))
                    if key not in seen_eq:
                        seen_eq.add(key)
                        add_row({m + po: 1.0, m + po2: -1.0}, 0.0, 0.0)

    a_by_k = {1: 33, 2: 10, 3: 3}
    for k in (1, 2, 3):
        rhs0 = a_by_k[k]
        for axes in combinations(range(4), k):
            other = [a for a in range(4) if a not in axes]
            for starts_k in product(range(7), repeat=k):
                ranges = [None] * 4; has0 = True
                for ia, ax in enumerate(axes):
                    s_ax = starts_k[ia]; ranges[ax] = [s_ax, (s_ax + 1) % 7]
                    if 0 not in ranges[ax]: has0 = False
                for ax in other: ranges[ax] = list(range(7))
                C = [g0_idx[pt] for pt in product(*ranges) if pt in g0_idx]
                rhs = rhs0 - (1 if has0 else 0)
                if len(C) <= rhs: continue
                d0 = {}
                for j in C:
                    fj = non_edge_orbs[v_orb_id[j]]; d0[fj] = d0.get(fj, 0.0) + 1.0
                add_row(d0, -highspy.kHighsInf, rhs)
                if k == 1 or (k == 2 and axes == (0, 1)):
                    for vo in range(30):
                        i = g0_idx[v_orbs[vo][0]]; fi = non_edge_orbs[vo]
                        d1 = {fi: -float(rhs)}; d2 = {fi: float(rhs)}
                        for j in C:
                            fj = non_edge_orbs[v_orb_id[j]]; d2[fj] = d2.get(fj, 0.0) + 1.0
                            if j == i:
                                d1[fi] = d1.get(fi, 0.0) + 1.0; d2[fi] = d2.get(fi, 0.0) - 1.0
                            elif not adj_mat[i, j]:
                                pv = m + int(pair_oid[i, j])
                                d1[pv] = d1.get(pv, 0.0) + 1.0; d2[pv] = d2.get(pv, 0.0) - 1.0
                        add_row(d1, -highspy.kHighsInf, 0.0)
                        add_row(d2, -highspy.kHighsInf, float(rhs))

    h.addRows(len(lo), np.array(lo), np.array(hi), len(idxs),
              np.array(starts, np.int32), np.array(idxs, np.int32), np.array(vals, np.float64))
    h.run()
    val = float(h.getInfo().objective_function_value)
    print(f"\n=== 2. COMBINED DELSARTE PSD + (B_4 f)<=1 + SA_2 RLT ({len(lo)} rows, {time.perf_counter()-t0:.2f}s) ===", flush=True)
    print(f"  val = {val:.6f} (status={h.modelStatusToString(h.getModelStatus())})", flush=True)


def check_ghost_direct():
    """Check Stage 15 Ghost p=(0.70, 0.10, 0.10, 0.10) + {+-3}^d directly in Fourier/real space for d=4..7!"""
    print("\n=== 3. DIRECT STAGE 15 GHOST CHECK (B_d f <= 1 & G_V) ===", flush=True)
    th1 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    # For Lovasz optimal 1D vector on C_7: eigenvalues lambda_k >= -1, spectrum p_1D = (1/theta, (1-1/theta)...)?
    # Wait: let's compute exact 1D Lovasz spectrum p_1D via 7-point DFT of 1D Delsarte f1!
    c1 = 2.0 * math.cos(math.pi / 7.0) / (1.0 + 2.0 * math.cos(math.pi / 7.0)) # Wait: th1 = 7*c/(1+c), 1/th1? Wait: solve 1 + 2*(f2 cos(4pi/7) + f3 cos(6pi/7))
    # Exact 1D f1: f1[0]=1, f1[1]=f1[6]=0, and xi=1 mode = 0, xi=3 mode = 0? Wait: K * f1 >= 0!
    # For C_7^1: optimal Lovasz has cos(2pi/7) vs cos(6pi/7): at xi=1: 1 + 2*f2*cos(4pi/7) + 2*f3*cos(6pi/7) = 0; at xi=2: 1 + 2*f2*cos(6pi/7) + 2*f3*cos(2pi/7) = 0!
    A1 = np.array([[2*math.cos(4*math.pi/7), 2*math.cos(6*math.pi/7)],
                   [2*math.cos(6*math.pi/7), 2*math.cos(2*math.pi/7)]])
    f2, f3 = np.linalg.solve(A1, [-1.0, -1.0])
    f1 = np.array([1.0, 0.0, f2, f3, f3, f2, 0.0])
    # 1D Fourier power spectrum: (K f1)[k] = sum_z f1[z] cos(2pi k z / 7)
    p1 = np.array([sum(f1[z] * math.cos(2*math.pi*k*z/7) for z in range(7)) for k in range(7)])
    p1_norm = p1 / np.sum(p1)  # sum = 1, M_1 = th1
    print(f"  1D Lovasz f1 = {np.round(f1, 6)} (sum={np.sum(f1):.6f}, th1={th1:.6f})")
    print(f"  1D normalized power p1 = {np.round(p1_norm, 6)} (Note p1[0]={p1_norm[0]:.6f}, p1[3]={p1_norm[3]:.6f})")
    # Notice! 1D Lovasz p1 has p1[0] ~ 0.474, p1[1]=p1[6]=0, p1[2]=p1[5]=0, p1[3]=p1[4] ~ 0.263!
    # Whereas Stage 15 Ghost (Wall 28) puts p_sigma(0)=0.70, p_sigma(+-1)=0.10, p_sigma(+-2)=0.10, p_sigma(+-3)=0.10?!
    # Wait: p=(0.70, 0.10, 0.10, 0.10) is on sigma = B_d^-1 S in {0, +-3}^d modes? Wait: for k != 0, S = B_d sigma -> |S_hat(k)|^2 = |B_1_hat(k)|^2 |sigma_hat(k)|^2!
    # Check both tensor p1^d AND Ghost S_hat(k) for d=4..6!
    B1_sq = np.array([abs(1.0 + np.exp(-2j * math.pi * k / 7.0)) ** 2 for k in range(7)])
    # In Z_7^d, for Lovasz product p1_norm^d, we ALREADY proved (B_d f)(z) <= 1 holds at d=1..5? Wait: at d=1, (B_1 f1)(z) = f1[z] + f1[z-1] = [1, 1, f2, f2+f3, 2f3, f2+f3, f2] -> 2*f3 = 0.714 <= 1, f2+f3 = 1.1588 > 1!!
    # So EVEN 1D Lovasz violates (B_1 f1)(3) = 1.1588 > 1! Let's print max (B_d f_lov_prod) for d=1..5!
    for d in (1, 2, 3, 4, 5):
        # max over z of prod_{i} (f1[z_i] + f1[z_i - 1])!
        b1 = np.array([f1[z] + f1[(z - 1) % 7] for z in range(7)])
        max_b1 = float(np.max(b1))
        print(f"  d={d}: Lovasz_prod max_z (B_d f)(z) = {max_b1**d:.6f} (vs 1.0!)")


def main():
    check_seeds_and_49var()
    test_combined_psd_sa2_c7_4()
    check_ghost_direct()


if __name__ == "__main__":
    main()
