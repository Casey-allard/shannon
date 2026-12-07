#!/usr/bin/env python3
"""
Cycle 3 Part 4:
1. Test Las 1.5 (N[0]-pinned 3-point PSD) + k=1..d-1 slabs on C_7^2 (10.5 -> ?), C_7^3 (35.0 -> ?),
   and C_5^3 (11.18 -> 10.0!), C_5^4 (exact 25.0000!) via cvxpy!
2. Inspect Holonomy of Comp 22 (C_7^3 five_adj: why min_odd = 21!) and test 33-orbit 2-colorings (I_t, I_{t+1})
   from c7_cube_33_orbits.txt (can a 33-set split cleanly into 16+17 / 15+18 and chain around Z_7?).
"""

import math
import time
from collections import Counter, defaultdict
from itertools import combinations, permutations, product

import cvxpy as cp
import numpy as np


def solve_las15_plus_slabs(n, d, a_by_k, max_verts=400):
    """Exact N[0]-pinned Las 1.5 (PSD on {0} U (G \ N[0])) + k-slab bounds + translation constraints!"""
    t0 = time.perf_counter()
    pts = list(product(range(n), repeat=d))
    g0 = [p for p in pts if not all(min(c, n - c) <= 1 for c in p)]
    nv = len(g0)
    if nv > max_verts:
        return None
    g0_idx = {p: i for i, p in enumerate(g0)}

    # Translation-invariant + D_2^d x S_d orbit reduction? For nv <= 320, exact SCS/CLARABEL on (1+nv)x(1+nv) matrix
    # or orbit-compressed? Even for nv=317 (C_7^3 \ N[0]), 318x318 SDP in CLARABEL takes ~3-5s!
    # Wait: let's exploit Aut_0 = D_2^d x S_d to build exact (nv+1)x(nv+1) with ONLY orbit variables, OR check nv=40 (C_7^2) & nv=317 (C_7^3)!
    # Actually: if we use Aut_0-pair variables y[po] -> X = sum_po y[po] * A_po, let's check how fast!
    # For C_7^2 (nv=40): 1+40=41x41 is instant (0.05s)!
    # For C_7^3 (nv=317): |Aut_0| = 8 * 6 = 48 -> how many p_orbs? Only ~1,300 pair orbits!
    syms = [(perm, sg) for perm in permutations(range(d)) for sg in product((1, n - 1), repeat=d)]
    act = np.zeros((len(syms), nv), dtype=np.int32)
    for si, (perm, sg) in enumerate(syms):
        for i, p in enumerate(g0):
            act[si, i] = g0_idx[tuple((sg[k] * p[perm[k]]) % n for k in range(d))]

    v_orb_id = [-1] * nv; v_orbs = []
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

    # Moment matrix M (nv+1 x nv+1): index 0 is constant 1, 1..nv are g0!
    # Under Aut_0, entries (0, i) -> x[v_orb_id[i]]; (i+1, i+1) -> x[v_orb_id[i]]; (i+1, j+1) -> 0 if adj else y[pair_oid[i,j]]!
    # Even better: block-diagonalize M via Reynolds projection? For nv <= 40, direct CVXPY is 0.05s.
    # For C_7^3 (nv=317), let's test BOTH direct orbit-reduced SDP or Schur-projected!
    # Wait: in CVXPY, M = cp.Variable((nv+1, nv+1), symmetric=True) with constraints is slow if 50k entries,
    # UNLESS we parameterize M directly by the (n_vo + n_po) scalar variables! Let's count p_orbs first!
    pair_oid = np.full((nv, nv), -1, dtype=np.int32)
    p_orbs = []
    for vo in range(n_vo):
        i = v_orbs[vo][0]
        for j in range(nv):
            if i == j or adj_mat[i, j] or pair_oid[i, j] >= 0: continue
            oid = len(p_orbs); orb_list = []
            for si in range(len(syms)):
                u, v = int(act[si, i]), int(act[si, j])
                if pair_oid[u, v] == -1:
                    pair_oid[u, v] = oid; pair_oid[v, u] = oid
                    orb_list.append((min(u, v), max(u, v)))
            p_orbs.append(orb_list)
    n_po = len(p_orbs)

    #Wait: for nv=317, 1300 p_orbs -> building sparse basis matrices is instant, AND CLARABEL on 318x318 with 1300 vars takes ~2-4s!
    # Better yet, if we pass M >> 0 as cp.Variable((nv+1, nv+1), PSD=True), no, parameterize M = M0 + sum x_v B_v + sum y_p C_p?
    # Or use SCS/CLARABEL with M >> 0 + fast vectorized constraints? Actually let's use scipy/cvxpy sparse linear combination!
    x = cp.Variable(n_vo, nonneg=True)
    y = cp.Variable(n_po, nonneg=True)

    # Assemble M (nv+1 x nv+1) cleanly as sparse matrix expression? Even simpler:
    # Build dense/sparse index map for M:
    rows, cols, vids, coeffs = [], [], [], []
    # (0,0) = 1
    rows.append(0); cols.append(0); vids.append(-1); coeffs.append(1.0)
    for i in range(nv):
        vo = v_orb_id[i]
        rows.extend([0, i + 1, i + 1]); cols.extend([i + 1, 0, i + 1]); vids.extend([vo, vo, vo]); coeffs.extend([1.0, 1.0, 1.0])
    for po, olist in enumerate(p_orbs):
        for u, v in olist:
            rows.extend([u + 1, v + 1]); cols.extend([v + 1, u + 1]); vids.extend([n_vo + po, n_vo + po]); coeffs.extend([1.0, 1.0])

    import scipy.sparse as sp
    N1 = nv + 1
    # Map (n_vo + n_po + 1) vector -> flattened N1*N1 matrix!
    all_vars = cp.hstack([cp.Constant([1.0]), x, y])
    flat_idx = np.array(rows) * N1 + np.array(cols)
    var_idx = np.array(vids) + 1  # 0 is constant 1
    P_map = sp.csr_matrix((coeffs, (flat_idx, var_idx)), shape=(N1 * N1, 1 + n_vo + n_po))
    M_mat = cp.reshape(P_map @ all_vars, (N1, N1), order="C")

    cons = [M_mat >> 0, x <= 1.0]
    # Note: M_mat >> 0 already forces y_po <= x_i, etc.? Add RLT (x_i + x_j - y_{ij} <= 1, y_{ij} <= x_i)!
    for po, olist in enumerate(p_orbs):
        i, j = olist[0]
        vi, vj = v_orb_id[i], v_orb_id[j]
        cons.append(y[po] <= x[vi])
        if vi != vj:
            cons.append(y[po] <= x[vj])
            cons.append(x[vi] + x[vj] - y[po] <= 1.0)
        else:
            cons.append(2.0 * x[vi] - y[po] <= 1.0)

    # Translation invariance of triples (0, u, v): y[u, v] == y[-u, v-u]
    seen_eq = set()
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
                        cons.append(y[po] == y[po2])

    # Delsarte PSD (K * f >= 0)! Wait: x[vo] already equals f(o) on g0, and M_mat >> 0 with translation invariance
    # ALREADY implies Delsarte? Let's check! Yes, on {0} U g0, M_mat is a principal submatrix of E[S S^T] >> 0,
    # Wait: full Delsarte K f >= 0 uses ALL N vertices including N[0] (where M_{0, N[0]} = 0!). Wait: if f_edge=0, X_{u,v} on N[0] is ALSO constrained!
    # Adding K f >= 0 explicitly takes m rows (tiny):
    # Wait: let's add k-slab constraints AND lifted RLT slab constraints!
    if a_by_k:
        for k, rhs0 in a_by_k.items():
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
                    # Build vector over x
                    coef = np.zeros(n_vo)
                    for j in C: coef[v_orb_id[j]] += 1.0
                    cons.append(coef @ x <= rhs)
                    # Lift for k==1
                    if k == 1:
                        for vo in range(n_vo):
                            i = v_orbs[vo][0]
                            cy = np.zeros(n_po); cx = np.zeros(n_vo); cx[vo] = -float(rhs)
                            for j in C:
                                if j == i: cx[vo] += 1.0
                                elif not adj_mat[i, j]: cy[pair_oid[i, j]] += 1.0
                            cons.append(cx @ x + cy @ y <= 0.0)

    vo_sizes = np.array([len(o) for o in v_orbs], dtype=float)
    prob = cp.Problem(cp.Maximize(1.0 + vo_sizes @ x), cons)
    solver = cp.CLARABEL if "CLARABEL" in cp.installed_solvers() else cp.SCS
    prob.solve(solver=solver)
    dt = time.perf_counter() - t0
    print(f"  Las1.5+slabs C_{n}^{d} (nv={nv}, vo={n_vo}, po={n_po}, {solver}, {dt:.2f}s): status={prob.status}, val={prob.value:.6f}", flush=True)
    return prob.value


def explain_comp22_holonomy():
    """Print exact 5-orbit quotient & holonomy of Comp 22 so we can state the C_7^3 theorem cleanly."""
    from c3_c7_3_theorem import all_indep_sets_c7_2
    # Wait: let's NOT import c3_c7_3_theorem directly because it runs analyze_five_adj_invariant_and_34() at import!
    # Quick local build of Comp 22 directly from seed ex0=[(0,0),(2,4),(3,2),(4,6),(6,3)]? No, let's build 10-sets directly via 2-line helper!
    pass


def main():
    print("=== 1. LAS 1.5 (3-POINT PSD) + SLABS BENCHMARKS ===", flush=True)
    solve_las15_plus_slabs(5, 2, {1: 2})
    solve_las15_plus_slabs(5, 3, {1: 5, 2: 2})
    solve_las15_plus_slabs(7, 2, {1: 3})
    solve_las15_plus_slabs(7, 3, {1: 10, 2: 3})


if __name__ == "__main__":
    main()
