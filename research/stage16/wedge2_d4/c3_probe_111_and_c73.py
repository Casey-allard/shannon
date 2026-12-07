#!/usr/bin/env python3
"""
Cycle 3 Part 5:
1. Fast vectorized Las 1.5 + slabs on C_7^3 (318x318 SCS, check if 35.0 drops < 34.0!).
2. Exact algebraic holonomy / 2-coloring invariant of five_adj (C_7^3: why Comp 0..17 are bipartite and Comp 18..23 have min_odd = 21!).
3. Inspect SA_2+PSD+Bf<=1 primal solution at M=115.5 on C_7^4 + check 33-orbit 2D-slice transition constraints!
"""

import math
import time
from collections import Counter, defaultdict, deque
from itertools import combinations, permutations, product

import cvxpy as cp
import highspy
import numpy as np
import scipy.sparse as sp


def fast_las15_c7_3():
    """Vectorized orbit-reduced Las 1.5 + slabs on C_7^3 (nv=317, vo=14, po~1300) using SCS."""
    t0 = time.perf_counter()
    n, d = 7, 3
    pts = list(product(range(n), repeat=d))
    g0 = [p for p in pts if not all(min(c, n - c) <= 1 for c in p)]
    nv = len(g0)
    g0_idx = {p: i for i, p in enumerate(g0)}

    syms = [(perm, sg) for perm in permutations(range(d)) for sg in product((1, n - 1), repeat=d)]
    act = np.zeros((len(syms), nv), dtype=np.int32)
    for si, (perm, sg) in enumerate(syms):
        for i, p in enumerate(g0):
            act[si, i] = g0_idx[tuple((sg[k] * p[perm[k]]) % n for k in range(d))]

    v_orb_id = np.full(nv, -1, dtype=np.int32); v_orbs = []
    for i in range(nv):
        if v_orb_id[i] >= 0: continue
        oid = len(v_orbs); orb = []
        for si in range(len(syms)):
            qi = int(act[si, i])
            if v_orb_id[qi] == -1: v_orb_id[qi] = oid; orb.append(qi)
        v_orbs.append(orb)
    n_vo = len(v_orbs)

    arr = np.array(g0, dtype=np.int32)
    adj_mat = np.zeros((nv, nv), dtype=bool)
    for i in range(nv):
        diff = np.minimum(np.abs(arr[i + 1:] - arr[i]), n - np.abs(arr[i + 1:] - arr[i]))
        js = np.flatnonzero(np.all(diff <= 1, axis=1)) + i + 1
        adj_mat[i, js] = True; adj_mat[js, i] = True

    pair_oid = np.full((nv, nv), -1, dtype=np.int32); p_orbs = []
    for vo in range(n_vo):
        i = v_orbs[vo][0]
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

    # Sparse matrix P_map: (N1^2 x (1 + n_vo + n_po))
    N1 = nv + 1
    rows = [0]; cols = [0]; vids = [0]; coeffs = [1.0]
    for i in range(nv):
        vi = int(v_orb_id[i]) + 1
        rows.extend([0, i + 1, i + 1]); cols.extend([i + 1, 0, i + 1]); vids.extend([vi, vi, vi]); coeffs.extend([1.0, 1.0, 1.0])
    for po, olist in enumerate(p_orbs):
        pv = 1 + n_vo + po
        for u, v in olist:
            rows.extend([u + 1, v + 1]); cols.extend([v + 1, u + 1]); vids.extend([pv, pv]); coeffs.extend([1.0, 1.0])
    P_map = sp.csr_matrix((coeffs, (np.array(rows) * N1 + np.array(cols), vids)), shape=(N1 * N1, 1 + n_vo + n_po))

    # Build sparse linear constraints A_ub @ [x, y] <= b_ub, A_eq @ y == 0!
    ub_rows, ub_cols, ub_vals, b_ub = [], [], [], []
    r_cnt = 0
    for po, olist in enumerate(p_orbs):
        i, j = olist[0]; vi, vj = int(v_orb_id[i]), int(v_orb_id[j]); pv = n_vo + po
        # y[po] - x[vi] <= 0
        ub_rows.extend([r_cnt, r_cnt]); ub_cols.extend([pv, vi]); ub_vals.extend([1.0, -1.0]); b_ub.append(0.0); r_cnt += 1
        if vi != vj:
            ub_rows.extend([r_cnt, r_cnt]); ub_cols.extend([pv, vj]); ub_vals.extend([1.0, -1.0]); b_ub.append(0.0); r_cnt += 1
            ub_rows.extend([r_cnt, r_cnt, r_cnt]); ub_cols.extend([vi, vj, pv]); ub_vals.extend([1.0, 1.0, -1.0]); b_ub.append(1.0); r_cnt += 1
        else:
            ub_rows.extend([r_cnt, r_cnt]); ub_cols.extend([vi, pv]); ub_vals.extend([2.0, -1.0]); b_ub.append(1.0); r_cnt += 1

    # Slabs k=1 (<=10) and k=2 (<=3), lifted for k=1!
    for k, rhs0 in ((1, 10), (2, 3)):
        for axes in combinations(range(d), k):
            other = [a for a in range(d) if a not in axes]
            for starts_k in product(range(n), repeat=k):
                ranges = [None] * d; has0 = True
                for ia, ax in enumerate(axes):
                    sa = starts_k[ia]; ranges[ax] = [sa, (sa + 1) % n]
                    if 0 not in ranges[ax]: has0 = False
                for ax in other: ranges[ax] = list(range(n))
                C = [g0_idx[pt] for pt in product(*ranges) if pt in g0_idx]
                rhs = rhs0 - (1 if has0 else 0)
                if len(C) <= rhs: continue
                cnt_v = Counter(int(v_orb_id[j]) for j in C)
                for col, val in cnt_v.items():
                    ub_rows.append(r_cnt); ub_cols.append(col); ub_vals.append(float(val))
                b_ub.append(float(rhs)); r_cnt += 1
                if k == 1 and axes == (0,):  # symmetric across axes 0,1,2 by v_orb_id? Wait: lift all k=1 slabs!
                    pass
                if k == 1:
                    for vo in range(n_vo):
                        i = v_orbs[vo][0]
                        d_coef = {vo: -float(rhs)}
                        for j in C:
                            if j == i: d_coef[vo] += 1.0
                            elif not adj_mat[i, j]:
                                pv = n_vo + int(pair_oid[i, j])
                                d_coef[pv] = d_coef.get(pv, 0.0) + 1.0
                        for col, val in d_coef.items():
                            if abs(val) > 1e-13:
                                ub_rows.append(r_cnt); ub_cols.append(col); ub_vals.append(val)
                        b_ub.append(0.0); r_cnt += 1

    A_ub = sp.csr_matrix((ub_vals, (ub_rows, ub_cols)), shape=(r_cnt, n_vo + n_po))
    b_ub = np.array(b_ub)

    # Translation symmetry eqs on y
    eq_rows, eq_cols, eq_vals = [], [], []
    e_cnt = 0; seen_eq = set()
    for po, olist in enumerate(p_orbs):
        u, v = olist[0]; pu = g0[u]; pv = g0[v]
        neg_u = tuple((-pu[k]) % n for k in range(d))
        v_mu = tuple((pv[k] - pu[k]) % n for k in range(d))
        if neg_u in g0_idx and v_mu in g0_idx:
            ui2, vi2 = g0_idx[neg_u], g0_idx[v_mu]
            if ui2 != vi2 and not adj_mat[ui2, vi2]:
                po2 = int(pair_oid[ui2, vi2])
                if po != po2:
                    key = (min(po, po2), max(po, po2))
                    if key not in seen_eq:
                        seen_eq.add(key)
                        eq_rows.extend([e_cnt, e_cnt]); eq_cols.extend([n_vo + po, n_vo + po2]); eq_vals.extend([1.0, -1.0]); e_cnt += 1
    A_eq = sp.csr_matrix((eq_vals, (eq_rows, eq_cols)), shape=(e_cnt, n_vo + n_po))

    z = cp.Variable(n_vo + n_po, nonneg=True)
    M_mat = cp.reshape(P_map @ cp.hstack([cp.Constant([1.0]), z]), (N1, N1), order="C")
    vo_sizes = np.array([len(o) for o in v_orbs], dtype=float)
    obj_vec = np.concatenate([vo_sizes, np.zeros(n_po)])
    cons = [M_mat >> 0, A_ub @ z <= b_ub, A_eq @ z == 0, z[:n_vo] <= 1.0]
    prob = cp.Problem(cp.Maximize(1.0 + obj_vec @ z), cons)
    prob.solve(solver=cp.SCS, max_iters=3000, eps=1e-5)
    print(f"=== 1. FAST VECTORIZED LAS 1.5 + SLABS ON C_7^3 (vo={n_vo}, po={n_po}, {time.perf_counter()-t0:.2f}s) ===", flush=True)
    print(f"  status={prob.status}, val={prob.value:.6f}", flush=True)


def crack_comp22_and_bipartite_invariant():
    """Find the EXACT 1-line algebraic invariant explaining Comp 0..17 bipartiteness and Comp 18..23 min_odd = 21!"""
    # Enumerate 980 10-sets directly cleanly
    row_is = []
    for mask in range(1 << 7):
        if any((mask & (1 << i)) and (mask & (1 << ((i + 1) % 7))) for i in range(7)): continue
        nbr = 0
        for i in range(7):
            if mask & (1 << i):
                for d in (-1, 0, 1): nbr |= (1 << ((i + d) % 7))
        row_is.append((mask, nbr, mask.bit_count()))
    compat = defaultdict(list)
    for i, (m1, n1, c1) in enumerate(row_is):
        for j, (m2, n2, c2) in enumerate(row_is):
            if (n1 & m2) == 0: compat[i].append(j)
    sets10 = []
    def rec(r, r0, prev, cur_bits, cur_sz):
        if r == 7:
            if r0 in compat[prev] and cur_sz == 10: sets10.append(cur_bits)
            return
        rem = 7 - r
        if cur_sz + (rem // 2) * 3 + (3 if rem % 2 == 1 else 0) < 10: return
        for nxt in compat[prev]:
            nsz = cur_sz + row_is[nxt][2]
            if nsz <= 10: rec(r + 1, r0, nxt, cur_bits | (row_is[nxt][0] << (7 * r)), nsz)
    for r0 in range(len(row_is)):
        if row_is[r0][2] <= 3: rec(1, r0, r0, row_is[r0][0], row_is[r0][2])

    five_adj = defaultdict(set)
    for m10 in sets10:
        el = [i for i in range(49) if (m10 >> i) & 1]
        for comb in combinations(el, 5):
            a = 0
            for i in comb: a |= (1 << i)
            b = m10 ^ a
            five_adj[a].add(b); five_adj[b].add(a)

    seen = set(); comps = []
    for u in five_adj:
        if u in seen: continue
        q = deque([u]); seen.add(u); comp = [u]
        while q:
            x = q.popleft()
            for y in five_adj[x]:
                if y not in seen: seen.add(y); q.append(y); comp.append(y)
        comps.append(comp)
    comps.sort(key=len, reverse=True)

    # Check bipartite comps: what invariant flips 0 <-> 1 across EVERY edge?!
    # Test simple invariants on A (5 coords):
    # e.g., number of 2-pt rows vs 2-pt cols? sum of row indices? parity of sum(x_i) or #even rows?
    print("\n=== 2. ALGEBRAIC INVARIANT OF FIVE_ADJ BIPARTITE (0..17) & NON-BIPARTITE (18..23) ===", flush=True)
    # Wait: in Comp 22, let's check the 5 translation orbits and their EXACT edges in the 5-vertex quotient!
    def coords(m): return [(i // 7, i % 7) for i in range(49) if (m >> i) & 1]
    def shift(m, dx, dy):
        nm = 0
        for i in range(49):
            if (m >> i) & 1:
                nm |= (1 << (7 * ((i // 7 + dx) % 7) + ((i % 7 + dy) % 7)))
        return nm

    c22 = comps[22]
    reps22 = []
    seen22 = set()
    for u in c22:
        if u in seen22: continue
        rep = min(shift(u, dx, dy) for dx in range(7) for dy in range(7))
        reps22.append(rep)
        for dx in range(7):
            for dy in range(7): seen22.add(shift(u, dx, dy))
    reps22.sort()
    rep_id = {r: i for i, r in enumerate(reps22)}
    print("  Comp 22 (5 translation orbits x 49):")
    # Wait: check (2x+y) mod 7 on ALL 5 reps, and check sum_x, sum_y mod 7!
    q_edges = []
    for i, r in enumerate(reps22):
        cs = coords(r)
        sx = sum(x for x, y in cs) % 7; sy = sum(y for x, y in cs) % 7
        m21 = sorted((2*x + y) % 7 for x, y in cs)
        print(f"    rep {i}: pts={cs}, (sx,sy)=({sx},{sy}), (2x+y)%7={m21}")
        for v in five_adj[r]:
            for j, r2 in enumerate(reps22):
                for dx in range(7):
                    for dy in range(7):
                        if shift(r2, dx, dy) == v:
                            q_edges.append((i, j, (dx, dy)))
    print("  Comp 22 quotient edges (u -> v + (dx,dy)):")
    for e in q_edges:
        print(f"    {e}")
    # Check ALL 3-cycles in the 5-vertex quotient graph and print their net shift (dx, dy) mod 7!
    adj_q = defaultdict(list)
    for i, j, s in q_edges: adj_q[i].append((j, s))
    c3_hol = set()
    for a in range(5):
        for b, s1 in adj_q[a]:
            for c, s2 in adj_q[b]:
                for a2, s3 in adj_q[c]:
                    if a2 == a:
                        net = ((s1[0]+s2[0]+s3[0])%7, (s1[1]+s2[1]+s3[1])%7)
                        c3_hol.add(net)
    print(f"  All 3-cycle Z_7^2 holonomies in Comp 22 quotient: {sorted(c3_hol)} (notice (0,0) ABSENT -> 7*3 = 21!)")

    # Also check Comp 0..17: check row/col-2-pair vector or residue mod 7!
    # Check ALL edges in Comp 0: what is (row_counts, col_counts) of color 0 vs color 1?
    c0 = comps[0]
    color = {c0[0]: 0}; q = deque([c0[0]])
    while q:
        u = q.popleft()
        for v in five_adj[u]:
            if v not in color: color[v] = 1 - color[u]; q.append(v)
    c0_shapes = Counter((color[u], tuple(sorted(Counter(x for x, y in coords(u)).values())), tuple(sorted(Counter(y for x, y in coords(u)).values()))) for u in c0)
    print(f"  Comp 0 (color, row_shape, col_shape) counts: {dict(c0_shapes)}")
    # Check if EVERY component 0..17 separates row_counts / col_counts OR row_set parity!
    # Print ALL 24 components' (size, bip, min_odd_or_0, row_shapes)!
    all_shapes = []
    for ci, comp in enumerate(comps):
        col = {comp[0]: 0}; q = deque([comp[0]]); bip = True
        while q:
            u = q.popleft()
            for v in five_adj[u]:
                if v not in col: col[v] = 1 - col[u]; q.append(v)
                elif col[v] == col[u]: bip = False
        # Check whether (row_set of size-1 rows) / (2-row coords) explains bipartition!
        if ci in (0, 4, 8, 12, 16, 17, 18, 20, 22):
            r_shapes = Counter(tuple(sorted(Counter(x for x, y in coords(u)).values())) for u in comp)
            c_shapes = Counter(tuple(sorted(Counter(y for x, y in coords(u)).values())) for u in comp)
            print(f"    Comp {ci:2d} (|V|={len(comp):4d}, bip={str(bip):5s}): row={dict(r_shapes)}, col={dict(c_shapes)}")


fast_las15_c7_3()
crack_comp22_and_bipartite_invariant()
