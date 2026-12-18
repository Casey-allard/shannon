#!/usr/bin/env python3
"""
Cycle 3 Part 7: Hunt genuine compact cuts against f_115 AND f_SA2 (115.500000) on C_7^4!
1. Print exact 30-orbit vector f_SA2 (from Combined Delsarte PSD + Bf<=1 + SA_2 RLT) vs f_115 vs seed_d4_108.
2. Search 150+ structured & greedy-heavy induced subgraphs A subset C_7^4 \ N[0] (|A| <= 48)
   and check exact alpha_0(A) vs sum_{a in A} f_SA2(a) -> find VIOLATING valid inequalities!
3. Also test full-graph subgraphs A subset C_7^4 (|A| <= 49, including 0 or cyclic C_7 x ... rings)
   against BOTH M * f_SA2 and Delsarte+slabs -> measure combined LP drop (< 115.5 -> <= 114 -> <= 111?)
   and verify 0-excess on C_5^4 = 25.0000!
"""

import time
from itertools import combinations, permutations, product

import highspy
import numpy as np
from ortools.sat.python import cp_model

from c2_test_now import build_orbit_system


def get_f_sa2_and_f115():
    """Solve Delsarte+slabs+Bf<=1+SA_2 to get primal f_SA2 (30 orbits) and f_115."""
    n, d = 7, 4
    sigs, orb_pts, pt_to_orb, mults, K = build_orbit_system(n, d)
    m = len(sigs)
    is_edge = np.array([all(c <= 1 for c in sig) and sig != (0, 0, 0, 0) for sig in sigs], dtype=bool)
    non_edge_orbs = [o for o in range(m) if sigs[o] != (0, 0, 0, 0) and not is_edge[o]]
    orb_to_vo = {o: idx for idx, o in enumerate(non_edge_orbs)}

    pts = list(product(range(n), repeat=d))
    g0 = [p for p in pts if not all(min(c, n - c) <= 1 for c in p)]
    nv = len(g0)
    g0_idx = {p: i for i, p in enumerate(g0)}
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
            if i == j or adj_mat[i, j] or pair_oid[i, j] >= 0: continue
            oid = len(p_orbs); olist = []
            for si in range(len(syms)):
                u, v = int(act[si, i]), int(act[si, j])
                if pair_oid[u, v] == -1:
                    pair_oid[u, v] = oid; pair_oid[v, u] = oid
                    olist.append((min(u, v), max(u, v)))
            p_orbs.append(olist)
    n_po = len(p_orbs)

    # First Delsarte + slabs f_115
    h0 = highspy.Highs(); h0.setOptionValue("output_flag", False); h0.setOptionValue("threads", 1)
    lb0 = np.zeros(m); ub0 = np.ones(m)
    for o in range(m):
        if sigs[o] == (0, 0, 0, 0): lb0[o] = 1.0
        elif is_edge[o]: ub0[o] = 0.0
    h0.addCols(m, mults.astype(float), lb0, ub0, 0, np.array([], np.int32), np.array([], np.int32), np.array([], float))
    h0.changeObjectiveSense(highspy.ObjSense.kMaximize)
    s0, i0, v0, l0, u0 = [], [], [], [], []
    for r in range(m):
        s0.append(len(i0))
        for c in range(m):
            if abs(K[r, c]) > 1e-13: i0.append(c); v0.append(K[r, c])
        l0.append(0.0); u0.append(highspy.kHighsInf)
    for k, rhs in ((1, 33.0), (2, 10.0), (3, 3.0)):
        s0.append(len(i0))
        for o in range(m):
            val = sum(1.0 for pt in orb_pts[o] if all(pt[idx] in (0, 1) for idx in range(k)))
            if val > 0: i0.append(o); v0.append(val)
        l0.append(-highspy.kHighsInf); u0.append(rhs)
    h0.addRows(len(l0), np.array(l0), np.array(u0), len(i0), np.array(s0, np.int32), np.array(i0, np.int32), np.array(v0, float))
    h0.run()
    f_115 = np.array(h0.getSolution().col_value)

    # Now SA_2 + PSD + Bf<=1
    n_vars = m + n_po
    h = highspy.Highs(); h.setOptionValue("output_flag", False); h.setOptionValue("threads", 1); h.setOptionValue("solver", "ipm")
    obj = np.zeros(n_vars); lb = np.zeros(n_vars); ub = np.ones(n_vars)
    for o in range(m):
        obj[o] = float(mults[o])
        if sigs[o] == (0, 0, 0, 0): lb[o] = 1.0
        elif is_edge[o]: ub[o] = 0.0
    h.addCols(n_vars, obj, lb, ub, 0, np.array([], np.int32), np.array([], np.int32), np.array([], float))
    h.changeObjectiveSense(highspy.ObjSense.kMaximize)
    starts, idxs, vals, lo, hi = [], [], [], [], []
    def add_row(dc, lval, uval):
        starts.append(len(idxs))
        for k, v in dc.items():
            if abs(v) > 1e-13: idxs.append(k); vals.append(float(v))
        lo.append(float(lval)); hi.append(float(uval))

    for r in range(m): add_row({c: K[r, c] for c in range(m)}, 0.0, highspy.kHighsInf)
    z_sorted = [z for z in product(range(n), repeat=d) if tuple(sorted(z)) == z]
    q_list = list(product((0, 1), repeat=d))
    seen_bf = set()
    for z in z_sorted:
        dc = {}
        for q in q_list:
            o = pt_to_orb[tuple((z[idx] - q[idx]) % n for idx in range(d))]
            dc[o] = dc.get(o, 0.0) + 1.0
        key = tuple((k, dc[k]) for k in sorted(dc))
        if key not in seen_bf:
            seen_bf.add(key); add_row(dc, -highspy.kHighsInf, 1.0)
    for po, olist in enumerate(p_orbs):
        i, j = olist[0]; fi = non_edge_orbs[v_orb_id[i]]; fj = non_edge_orbs[v_orb_id[j]]; pv = m + po
        add_row({pv: 1.0, fi: -1.0}, -highspy.kHighsInf, 0.0)
        if fj != fi:
            add_row({pv: 1.0, fj: -1.0}, -highspy.kHighsInf, 0.0)
            add_row({pv: 1.0, fi: -1.0, fj: -1.0}, -1.0, highspy.kHighsInf)
        else:
            add_row({pv: 1.0, fi: -2.0}, -1.0, highspy.kHighsInf)
    seen_eq = set()
    for po, olist in enumerate(p_orbs):
        u, v = olist[0]; pu = g0[u]; pv_pt = g0[v]
        neg_u = tuple((-pu[k]) % 7 for k in range(4))
        v_mu = tuple((pv_pt[k] - pu[k]) % 7 for k in range(4))
        if neg_u in g0_idx and v_mu in g0_idx:
            ui2, vi2 = g0_idx[neg_u], g0_idx[v_mu]
            if ui2 != vi2 and not adj_mat[ui2, vi2]:
                po2 = int(pair_oid[ui2, vi2])
                if po != po2:
                    key = (min(po, po2), max(po, po2))
                    if key not in seen_eq: seen_eq.add(key); add_row({m + po: 1.0, m + po2: -1.0}, 0.0, 0.0)
    for k, rhs0 in ((1, 33), (2, 10), (3, 3)):
        for axes in combinations(range(4), k):
            other = [a for a in range(4) if a not in axes]
            for starts_k in product(range(7), repeat=k):
                ranges = [None] * 4; has0 = True
                for ia, ax in enumerate(axes):
                    sa = starts_k[ia]; ranges[ax] = [sa, (sa + 1) % 7]
                    if 0 not in ranges[ax]: has0 = False
                for ax in other: ranges[ax] = list(range(7))
                C = [g0_idx[pt] for pt in product(*ranges) if pt in g0_idx]
                rhs = rhs0 - (1 if has0 else 0)
                if len(C) <= rhs: continue
                d0 = {}
                for j in C: fj = non_edge_orbs[v_orb_id[j]]; d0[fj] = d0.get(fj, 0.0) + 1.0
                add_row(d0, -highspy.kHighsInf, rhs)
                if k == 1 or (k == 2 and axes == (0, 1)):
                    for vo in range(30):
                        i = g0_idx[v_orbs[vo][0]]; fi = non_edge_orbs[vo]
                        d1 = {fi: -float(rhs)}; d2 = {fi: float(rhs)}
                        for j in C:
                            fj = non_edge_orbs[v_orb_id[j]]; d2[fj] = d2.get(fj, 0.0) + 1.0
                            if j == i: d1[fi] = d1.get(fi, 0.0) + 1.0; d2[fi] = d2.get(fi, 0.0) - 1.0
                            elif not adj_mat[i, j]:
                                pv = m + int(pair_oid[i, j])
                                d1[pv] = d1.get(pv, 0.0) + 1.0; d2[pv] = d2.get(pv, 0.0) - 1.0
                        add_row(d1, -highspy.kHighsInf, 0.0); add_row(d2, -highspy.kHighsInf, float(rhs))
    h.addRows(len(lo), np.array(lo), np.array(hi), len(idxs), np.array(starts, np.int32), np.array(idxs, np.int32), np.array(vals, float))
    h.run()
    f_sa2 = np.array(h.getSolution().col_value)[:m]
    return sigs, orb_pts, pt_to_orb, mults, K, is_edge, non_edge_orbs, f_115, f_sa2


def exact_alpha(pts_A, n=7, d=4):
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x{i}") for i in range(len(pts_A))]
    for i in range(len(pts_A)):
        for j in range(i + 1, len(pts_A)):
            if all(min((pts_A[i][k] - pts_A[j][k]) % n, (pts_A[j][k] - pts_A[i][k]) % n) <= 1 for k in range(d)):
                model.Add(x[i] + x[j] <= 1)
    model.Maximize(sum(x))
    s = cp_model.CpSolver(); s.parameters.num_search_workers = 4
    s.Solve(model)
    return int(round(s.ObjectiveValue()))


def main():
    t0 = time.perf_counter()
    sigs, orb_pts, pt_to_orb, mults, K, is_edge, non_edge_orbs, f_115, f_sa2 = get_f_sa2_and_f115()
    m = len(sigs)
    print(f"=== 1. F_SA2 VS F_115 (115.5) NON-EDGE ORBITS ({time.perf_counter()-t0:.2f}s) ===", flush=True)
    # Print top 10 non-edge orbits in f_sa2 vs f_115!
    top_sa2 = sorted(non_edge_orbs, key=lambda o: f_sa2[o], reverse=True)
    for o in top_sa2[:12]:
        print(f"  sig={str(sigs[o]):14s} mult={mults[o]:3d}: f_sa2={f_sa2[o]:.5f}, f_115={f_115[o]:.5f}")

    # Notice! What is sum_{z : z_0 = t} f_sa2[z] for t=0..6?
    pts = list(product(range(7), repeat=4))
    sl_sa2 = [sum(f_sa2[pt_to_orb[p]] for p in pts if p[0] == t) for t in range(7)]
    print(f"  f_sa2 3D-slice sums (t=0..6): {[round(x, 4) for x in sl_sa2]} (sum={sum(sl_sa2):.4f})")

    # Now hunt violating subgraphs A subset g0 (or C_7^4)!
    # Strategy 1: Take top-K vertices in g0 sorted by f_sa2 (or greedy dense cliques/cycles)
    # Strategy 2: Take C_7 cyclic subgraphs! e.g. C_7 x C_7 x {0,2} x {0,2}, C_7 x P_4 x P_3 x {0}, etc.
    # Strategy 3: Take 7-step twisted/diagonal rings + neighborhoods around high-value orbits of f_sa2!
    # For EVERY candidate A (|A| <= 45), compute exact alpha(A) and compare with sum_{a in A} f_sa2[pt_to_orb[a]]!
    # Wait: if A subset g0 (avoiding N[0]), any x in I has sum_{a in x+A} I(a) <= alpha(A),
    # AND at x=0 in I: sum_{a in A} I(a) <= alpha_0(A) (= alpha(A))!
    # Even better, for ANY A subset C_7^4 (even containing 0!), (1/M) sum_{x in I} |I cap (x + A)| = sum_{a in A} f(a) <= alpha(A)!!
    # Wait: for A containing 0, sum_{a in A} f(a) has 1 + ... <= alpha(A)! Notice: for a 2-slab (7x7x7x2), |A|=686, alpha=33, and sum_{a in A} f(a) = 33.0!
    # What if A is a SUBSET of C_7^4 containing (0,0,0,0) + high-f_sa2 vertices?!
    g0 = [p for p in pts if not all(min(c, 7 - c) <= 1 for c in p)]
    top_pts_sa2 = sorted(g0, key=lambda p: (f_sa2[pt_to_orb[p]], -sum(min(c, 7-c) for c in p)), reverse=True)

    cands = []
    # A. Top N vertices of f_sa2 in g0 (with and without origin (0,0,0,0)!)
    for k in (16, 24, 32, 40):
        cands.append((f"top{k}_g0", top_pts_sa2[:k]))
        cands.append((f"top{k}_with0", [(0, 0, 0, 0)] + top_pts_sa2[:k - 1]))

    # B. Cyclic rings along coordinate 0: {(t, (c1*t)%7, (c2*t)%7, (c3*t)%7) + shift}
    for step in ((0, 0, 2), (0, 2, 2), (2, 2, 2), (0, 2, 3), (1, 2, 3), (2, 3, 3)):
        # 7 shifts along t + 2x2 or 4-pt fiber at each t -> 7*4 = 28 or 7*5 = 35 pts!
        A1 = [tuple((t, (step[0]*t + d1)%7, (step[1]*t + d2)%7, (step[2]*t)%7)) for t in range(7) for d1 in (0, 2) for d2 in (0, 2)]
        cands.append((f"ring_{step}_4", list(dict.fromkeys(A1))))

    # C. Odd-cycle / C_7 x C_7 / C_7 x P_3 x P_3 / C_7 x P_4 x P_2 slices!
    cands.append(("C7xC7_02", [(a, b, 0, 0) for a in range(7) for b in range(7)]))
    cands.append(("C7xP3xP3_0", [(a, b, c, 0) for a in range(7) for b in (0, 1, 2) for c in (0, 1, 2)]))  # 63? split to 45!
    cands.append(("C7xP3xP2_0", [(a, b, c, 0) for a in range(7) for b in (0, 1, 2) for c in (0, 1)]))
    cands.append(("C7xP3xP3_g0_sub", [(a, b, c, e) for a in range(7) for b in (0, 2) for c in (0, 2) for e in (0, 2)])) # 7*8=56 -> 7*2*2*2 = C_7 x K_2? no, {0,2} is non-adj!
    # Wait! In {0,2,4}, edges are NONE? Wait: 0, 2, 4 in C_7 are NON-ADJACENT! What about {0,1,2,3,4,5,6} x {0,1,2,3} -> P_4 has edges!
    cands.append(("C7xP4xP2_00", [(a, b, c, 0) for a in range(7) for b in (0, 1, 2, 3) for c in (0, 1)])) # 56 pts -> check alpha!
    cands.append(("C7xP5x00", [(a, b, 0, 0) for a in range(7) for b in range(5)]))  # 35 pts!
    cands.append(("C7xP3xP2xP2", [(a, b, c, e) for a in range(7) for b in (0, 1, 2) for c in (0, 1) for e in (0, 1)])) # 84 -> slice b in (0,1,2)
    # Wait: what about C_7 x {0,1,2}^2 with only 2-pts per P_3 -> C_7 x P_3^2 has 63 verts, let's test C_7 x P_3 x P_3 (63) too!

    # D. Random + hill-climbing search in C_7^4 for a subset A (|A| <= 36) maximizing (sum_{a in A} f_sa2[a]) - alpha(A)!
    # Greedy build: start with {0} or high-f_sa2 orbit, add vertex maximizing marginal f_sa2 without increasing alpha easily?
    # Better: pick subsets of top-60 g0 vertices with high internal density (non-edges? no, EDGES! High-edge density => SMALL alpha(A)!)
    # YES!! To maximize (sum_{a in A} f(a) - alpha(A)), we want A to have MANY EDGES (small alpha!) AND HIGH f_sa2!
    # Look at f_sa2's top vertices: find pairs/clusters of top f_sa2 vertices that ARE ADJACENT TO EACH OTHER (d_inf <= 1)!
    # Wait: for each p in g0, find N[p] cap (high-f_sa2 g0), or 3x3x3x3 boxes shifted away from 0!
    # Example: center at (2, 2, 2, 2) or (2, 2, 2, 0) or (3, 3, 3, 3)!
    for ctr in ((2, 2, 2, 0), (2, 2, 2, 2), (2, 3, 3, 3), (3, 3, 3, 3), (0, 2, 3, 3)):
        # 3x3x3x3 around ctr has 81 pts -> take vertices with highest f_sa2, or 3x3x3x2 around ctr (54 pts), or 3x3x2x2 (36 pts)!
        box = [tuple((ctr[k] + dk) % 7 for k, dk in enumerate(dvec)) for dvec in product((-1, 0, 1), (-1, 0, 1), (-1, 0, 1), (0, 1))]
        cands.append((f"box3332_{ctr}", box))
        box2 = [tuple((ctr[k] + dk) % 7 for k, dk in enumerate(dvec)) for dvec in product((-1, 0, 1), (-1, 0, 1), (0, 1), (0, 1))]
        cands.append((f"box3322_{ctr}", box2))
        # Union of two adjacent boxes!
        # Or {0} U top-35 neighbors of top_pts_sa2[0]!

    print(f"\n=== 2. HUNTING VIOLATING SUBGRAPHS AGAINST F_SA2 (115.5) ===", flush=True)
    violators = []
    for name, A_raw in cands:
        A = list(dict.fromkeys(A_raw))
        if len(A) > 65:
            continue
        lhs = sum(float(f_sa2[pt_to_orb[p]]) for p in A)
        lhs_115 = sum(float(f_115[pt_to_orb[p]]) for p in A)
        a_val = exact_alpha(A, 7, 4)
        viol = lhs - a_val
        if viol > -0.2 or "C7x" in name or "top" in name:
            print(f"  {name:20s}: |A|={len(A):2d}, alpha={a_val:2d}, f_sa2_lhs={lhs:6.3f} (viol={viol:+6.3f}), f_115_lhs={lhs_115:6.3f}", flush=True)
        if viol > 1e-4:
            violators.append((name, A, a_val, viol))

    print(f"\n  Found {len(violators)} violating subgraphs!")


if __name__ == "__main__":
    main()
