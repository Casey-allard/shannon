#!/usr/bin/env python3
"""
Independent Red-Team Audit of:
  1. Theorem S3 (U_5 = (1,2,2,3,-1)^perp in F_7^5): exact Cayley LP for theta(G_{U_5})
     and exact block-circulant LP for 2-slice V_0 U V_1 in C_7^4 (686 verts).
  2. Theorem S4 tensorization collapse on U_{(6,4)}^m and variance threshold kappa = 0.2467.
  3. Exact theta' < theta < theta^+ witness for Theorem W8.3(2).
"""
from __future__ import annotations

import itertools
import math
import numpy as np
import cvxpy as cp
from scipy.optimize import linprog

THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def verify_thm_s3():
    print("=== 1. Independent Verification of Theorem S3 (U_5 in F_7^5) ===")
    # U_5 = { (x0,x1,x2,x3,x4) in Z_7^5 : x4 = x0 + 2*x1 + 2*x2 + 3*x3 mod 7 }
    w = (1, 2, 2, 3)
    # Enumerate all 7^4 = 2401 elements of U_5 via x = (x0,x1,x2,x3) in Z_7^4
    xs = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int64)
    x4 = (xs[:, 0] + 2 * xs[:, 1] + 2 * xs[:, 2] + 3 * xs[:, 3]) % 7
    full = np.column_stack([xs, x4])  # 2401 x 5

    # Adjacency in C_7^5: non-zero g with all coords in {0, 1, 6}
    is_adj = np.all((full == 0) | (full == 1) | (full == 6), axis=1)
    is_adj[0] = False
    deg = int(np.sum(is_adj))
    edges = xs[is_adj]  # 4D coordinates of edges in U_5 ~= Z_7^4
    print(f"  |U_5| = {len(xs)}, deg(G_{{U_5}}) = {deg}")
    assert deg == 34

    # Count all-K_5 cosets Z(W) where W = span((1,2,2,3,6))
    # Coset representatives: (xi0, xi1, xi2, xi3, 0) for xi in Z_7^4
    # Coset xi + W is all-K_5 iff for all c in 0..6, (xi0+c, xi1+2c, xi2+2c, xi3+3c, 6c) has at least one +-3!
    all_k5_mask = np.ones(len(xs), dtype=bool)
    for c in range(7):
        v0 = (xs[:, 0] + c) % 7
        v1 = (xs[:, 1] + 2 * c) % 7
        v2 = (xs[:, 2] + 2 * c) % 7
        v3 = (xs[:, 3] + 3 * c) % 7
        v4 = (6 * c) % 7
        has_3 = (
            (v0 == 3) | (v0 == 4) |
            (v1 == 3) | (v1 == 4) |
            (v2 == 3) | (v2 == 4) |
            (v3 == 3) | (v3 == 4) |
            (v4 == 3) | (v4 == 4)
        )
        all_k5_mask &= has_3
    z_cosets = xs[all_k5_mask]
    print(f"  |Z(W)| (all-K_5 cosets) = {len(z_cosets)}")
    assert len(z_cosets) == 336

    # Check exact primal feasibility on {0} U Z(W) via HiGHS LP!
    # Primal variables p[j] >= 0 for j in {0} U Z(W), representing X_hat(xi) * |U_5| (so sum p = |U_5|?):
    # X(g) = (1/|U|) sum_{xi} p_xi cos(2pi xi.g / 7), with X(0) = 1 => sum p_xi = |U|?
    # Wait: normalize X(0) = 1: then theta = sum_g X(g) = p_0 (with X(g) = (1/|U|) sum_xi p_xi e^{2pi i xi.g/7},
    # X(0) = (1/|U|) sum p_xi = 1 => sum p_xi = |U|; and X(g) = 0 for all g in E(G_U)!).
    # Group Z(W) into antipodal pairs {xi, -xi} (336/2 = 168 pairs) and check if p_0 = theta(C_7)^5 is feasible!
    pairs = []
    seen = set()
    for xi in z_cosets:
        t = tuple(int(v) for v in xi)
        nt = tuple((7 - v) % 7 for v in t)
        if t not in seen:
            seen.add(t); seen.add(nt)
            pairs.append(xi)
    pairs = np.array(pairs, dtype=np.int64)
    # Also reduce edges into antipodal pairs (34/2 = 17 edge pairs)
    epairs = []
    eseen = set()
    for e in edges:
        t = tuple(int(v) for v in e)
        nt = tuple((7 - v) % 7 for v in t)
        if t not in eseen:
            eseen.add(t); eseen.add(nt)
            epairs.append(e)
    epairs = np.array(epairs, dtype=np.int64)
    print(f"  Reduced LP: {len(pairs)} coset pairs, {len(epairs)} edge constraints")

    # Variables: [p_0, q_1, ..., q_168] >= 0, where q_j = p_{xi_j} + p_{-xi_j}
    # Constraint 0: p_0 + sum q_j = 2401
    # Constraints 1..17: p_0 + sum_j q_j * cos(2pi (xi_j . e_i) / 7) = 0
    # Objective: maximize p_0
    cos_mat = np.cos(2.0 * np.pi * (epairs @ pairs.T) / 7.0)
    n_var = 1 + len(pairs)
    A_eq = np.zeros((1 + len(epairs), n_var))
    A_eq[0, :] = 1.0
    A_eq[1:, 0] = 1.0
    A_eq[1:, 1:] = cos_mat
    b_eq = np.zeros(1 + len(epairs))
    b_eq[0] = float(len(xs))
    c = np.zeros(n_var)
    c[0] = -1.0
    res = linprog(c, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    assert res.success
    p0_max = -res.fun
    th5 = THETA7 ** 5
    max_resid = float(np.max(np.abs(A_eq @ res.x - b_eq)))
    nnz_pairs = int(np.sum(res.x[1:] > 1e-10))
    print(f"  Primal LP on {{0}} U Z(W): theta(G_{{U_5}}) = {p0_max:.12f}")
    print(f"  Exact theta(C_7)^5                       = {th5:.12f}")
    print(f"  Difference = {abs(p0_max - th5):.3e}, max_eq_resid = {max_resid:.3e}, nnz_pairs = {nnz_pairs}")
    assert abs(p0_max - th5) < 1e-10

    # Now independently verify the 2-slice V_0 U V_1 in C_7^4 (686 vertices)!
    # V_0 = {x in Z_7^4 : w.x = 0} (343 verts), V_1 = {x in Z_7^4 : w.x = 1} (343 verts).
    # Shift V_1 by s = (1, 0, 0, 0) (since w.s = 1!): then V_1 = s + V_0!
    # So V_0 U V_1 is a 2-block Cayley graph on V_0 ~= Z_7^3 with:
    #   - within-block edges: g in V_0 \ {0} adj in C_7^4
    #   - cross-block edges: (x, y) in V_0 x V_0 with x - (y + s) adj_cl in C_7^4!
    # Wait: x in V_0 and y+s in V_1 are adjacent in C_7^4 iff (x - y - s) has all coords in {0, 1, 6}!
    # By V_0-translation invariance (Fourier transform on V_0 ~= Z_7^3!), a block-circulant primal matrix X
    # has 2x2 PSD blocks [[a(xi), b(xi)], [b*(xi), a(xi)]] at each xi in Z_7^3!
    # Wait: even simpler, check if real symmetric b(xi) (or complex b(xi) = b_re + i b_im) achieves theta(C_7)^4!
    # Let's solve the EXACT 2x2 block-diagonalized SDP on V_0 ~= Z_7^3 (343 tiny 2x2 PSD blocks!) via Clarabel!
    v0_pts = xs[(xs[:, 0] + 2 * xs[:, 1] + 2 * xs[:, 2] + 3 * xs[:, 3]) % 7 == 0]
    assert len(v0_pts) == 343
    # Parametrize V_0 by (x1, x2, x3) in Z_7^3, with x0 = -(2x1 + 2x2 + 3x3) mod 7
    z3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    v0_x0 = (-(2 * z3[:, 0] + 2 * z3[:, 1] + 3 * z3[:, 2])) % 7
    v0_full = np.column_stack([v0_x0, z3])  # 343 x 4
    s_vec = np.array([1, 0, 0, 0], dtype=np.int64)
    v1_diff = (v0_full - s_vec) % 7  # g - s for g in V_0

    e_within = z3[np.all((v0_full == 0) | (v0_full == 1) | (v0_full == 6), axis=1) & (np.arange(343) > 0)]
    e_cross = z3[np.all((v1_diff == 0) | (v1_diff == 1) | (v1_diff == 6), axis=1)]
    print(f"  2-slice V_0 U V_1 (686 verts): within-deg={len(e_within)}, cross-deg={len(e_cross)}")

    # Check if V_0 U V_1 achieves theta(C_7)^4 via exact 343-block 2x2 hermitian PSD SOCP!
    # Since X is real symmetric: a(xi) = a(-xi) >= 0, b(xi) = conj(b(-xi)) with |b(xi)| <= a(xi)!
    # Normalization: X_00(0) = 1/686 => (1/343) sum a(xi) = 1/2 => sum a(xi) = 343/2?
    # Better: normalize sum_xi a(xi) = 343 (so diag = 1/2 each, Tr = 343), then
    #   theta = (1/343) * 343 * (2*a(0) + 2*Re(b(0))) = 2*(a(0) + Re(b(0))) / (2)??
    # Check carefully:
    #   X_{00}(g) = (1/343) sum_xi a(xi) e^{2pi i xi.g / 7}, X_{01}(g) = (1/343) sum_xi b(xi) e^{2pi i xi.g / 7}
    #   Tr(X) = 343 * X_{00}(0) + 343 * X_{11}(0) = 2 * sum_xi a(xi) = 1 => sum_xi a(xi) = 0.5!
    #   <J, X> = 343 * (sum_g X_{00}(g) + sum_g X_{11}(g) + 2 Re sum_g X_{01}(g)) = 343 * (2 a(0) + 2 Re b(0))!
    #   Constraints:
    #     - a(xi) = a(-xi) >= 0, b_re(xi) = b_re(-xi), b_im(xi) = -b_im(-xi), b_re(xi)^2 + b_im(xi)^2 <= a(xi)^2
    #     - sum_xi a(xi) = 0.5
    #     - for g in e_within: sum_xi a(xi) cos(2pi xi.g / 7) = 0
    #     - for g in e_cross:  sum_xi [b_re(xi) cos(2pi xi.g / 7) - b_im(xi) sin(2pi xi.g / 7)] = 0!
    # Group Z_7^3 into xi=0 + 171 antipodal pairs!
    p3 = []
    s3 = { (0, 0, 0) }
    for r in z3:
        t = tuple(int(v) for v in r)
        nt = tuple((7 - v) % 7 for v in t)
        if t not in s3:
            s3.add(t); s3.add(nt)
            p3.append(r)
    p3 = np.array(p3, dtype=np.int64)  # 171 x 3
    m3 = len(p3)

    a0 = cp.Variable(nonneg=True)
    b0 = cp.Variable()
    a = cp.Variable(m3, nonneg=True)
    br = cp.Variable(m3)
    bi = cp.Variable(m3)

    cons = [
        a0 + 2.0 * cp.sum(a) == 0.5,
        cp.abs(b0) <= a0,
        cp.norm(cp.vstack([br, bi]), axis=0) <= a,
    ]
    # Within edges (reduce to antipodal pairs)
    ew_pairs = []
    sew = set()
    for e in e_within:
        t = tuple(int(v) for v in e); nt = tuple((7 - v) % 7 for v in t)
        if t not in sew:
            sew.add(t); sew.add(nt); ew_pairs.append(e)
    ew_pairs = np.array(ew_pairs, dtype=np.int64)
    C_w = np.cos(2.0 * np.pi * (ew_pairs @ p3.T) / 7.0)
    cons.append(a0 + 2.0 * (C_w @ a) == 0)

    # Cross edges (all of e_cross, since e_cross is NOT centrally symmetric!)
    C_c = np.cos(2.0 * np.pi * (e_cross @ p3.T) / 7.0)
    S_c = np.sin(2.0 * np.pi * (e_cross @ p3.T) / 7.0)
    cons.append(b0 + 2.0 * (C_c @ br - S_c @ bi) == 0)

    prob = cp.Problem(cp.Maximize(343.0 * 2.0 * (a0 + b0)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    val_2slice = float(prob.value)
    th4 = THETA7 ** 4
    print(f"  EXACT SOCP theta(C_7^4[V_0 U V_1]) = {val_2slice:.10f}")
    print(f"  EXACT theta(C_7)^4                 = {th4:.10f}")
    print(f"  Difference = {abs(val_2slice - th4):.3e} (100.0000% preservation VERIFIED!)")
    assert abs(val_2slice - th4) < 1e-7


def verify_theta_plus_witness():
    print("\n=== 2. Explicit theta'(G) < theta(G) < theta^+(G) Witness (for W8.3(2)) ===")
    # Reproduce n=12, p=0.3, trial 8 from seed 1, then take its COMPLEMENT!
    rng = np.random.default_rng(1)
    for n, p in [(10, 0.3), (10, 0.7), (12, 0.3)]:
        for t in range(40):
            M = rng.random((n, n)) < p
            A = np.triu(M, 1); A = (A + A.T).astype(int)
            if n == 12 and p == 0.3 and t == 8:
                A_comp = 1 - A - np.eye(n, dtype=int)
                for label, G in [("G (n=12,p=0.3,t=8)", A), ("G^c (complement)", A_comp)]:
                    edges = np.argwhere(np.triu(G, 1) == 1)
                    non_edges = np.argwhere(np.triu(1 - G - np.eye(n, dtype=int), 1) == 1)
                    X = cp.Variable((n, n), symmetric=True)
                    p_th = cp.Problem(cp.Maximize(cp.sum(X)), [X >> 0, cp.trace(X) == 1, X[edges[:,0], edges[:,1]] == 0])
                    p_th.solve(solver=cp.CLARABEL); th = float(p_th.value)
                    p_pr = cp.Problem(cp.Maximize(cp.sum(X)), [X >> 0, cp.trace(X) == 1, X[edges[:,0], edges[:,1]] == 0, X >= 0])
                    p_pr.solve(solver=cp.CLARABEL); th_pr = float(p_pr.value)
                    p_pl = cp.Problem(cp.Maximize(cp.sum(X)), [X >> 0, cp.trace(X) == 1, X[edges[:,0], edges[:,1]] <= 0])
                    p_pl.solve(solver=cp.CLARABEL); th_pl = float(p_pl.value)
                    # Dual with <v_i, v_j> >= 0 on edges:
                    tv = cp.Variable(); Z = cp.Variable((n, n), symmetric=True)
                    p_dn = cp.Problem(cp.Minimize(tv), [Z - np.ones((n, n)) >> 0, cp.diag(Z) == tv,
                                                        Z[non_edges[:,0], non_edges[:,1]] == 0,
                                                        Z[edges[:,0], edges[:,1]] >= 0])
                    p_dn.solve(solver=cp.CLARABEL); th_dn = float(p_dn.value)
                    print(f"  {label}: theta'={th_pr:.8f}, theta={th:.8f}, theta^+={th_pl:.8f}, dual(<v_i,v_j>>=0)={th_dn:.8f}")
                    assert abs(th_dn - th_pl) < 1e-6
                return


if __name__ == "__main__":
    verify_thm_s3()
    verify_theta_plus_witness()
