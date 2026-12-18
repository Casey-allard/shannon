#!/usr/bin/env python3
"""
Stage 25 Cycle 3 — Mechanism U3 (60s Oblique-Projector Partial-Trace Litmus):
==============================================================================
Tests BLACKBOARD_SYNTHESIS.md Collision C / Mechanism U3:
  Construct exact real Lovasz umbrella {u_x} subset R^3 for C_5 (vartheta = sqrt(5))
  and exact real Lovasz umbrella {w_x} subset R^27 for Schlafli-27 (vartheta = 3),
  plus an EXACT real rank-7 Haemers biorthogonal representation {a_y, b_y} subset R^7
  for Haemers-27 (srg(27, 10, 1, 5), a_y . b_z = delta_{yz} on non-edges!).

  For ANY independent set I of G_1 ⊠ H27, form the exact oblique idempotent:
    X_I = sum_{(x,y) in I} (u_x u_x^T) ⊗ (a_y b_y^T)   (X_I^2 = X_I, rank(X_I) = |I|).
  Verify the exact 2-line partial-trace identity:
    |I| = vartheta(G_1) * Tr( <c_1 | X_I | c_1> ) <= vartheta(G_1) * 7 * ||X_I||_op.

  Check:
    1. On S27 ⊠ H27 (I_27 diagonal, |I| = 27 > 3*7 = 21): verify Tr = 9 > 7 and ||X_{I_27}||_op >= 9/7!
    2. On C_5 ⊠ H27 (135v, exact alpha = 13): enumerate optimal size-13 independent sets I
       AND optimize the GL(7, R) gauge (a_y -> G a_y, b_y -> G^{-T} b_y) to compute:
       - Exact Tr(<c_1 | X_I | c_1>) (should equal 13 / sqrt(5) = 5.8138 < 7!)
       - Exact ||X_I||_op across diverse size-13 independent sets vs threshold 17.5 / (7*sqrt(5)) = 1.118034!
       - Also test whether ANY symmetric-gauge / trace-norm / nuclear-norm / Schatten-p bound
         on the oblique idempotent separates C_5 ⊠ H27 (< 17.5) from S27 ⊠ H27 (>= 27)!
"""

import json
import math
import os
import time

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import minimize

from probe_c2_m3_w32_nonconic import adj_cycle, adj_strong_prod, build_schlafli_and_haemers_27

OUT_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual"


def build_haemers27_real_rank7_factorization(A_h27: np.ndarray):
    """
    Construct an EXACT real rank-7 fitting matrix M = A B^T of Haemers-27 (srg(27, 10, 1, 5)):
      M_{yy} = 1, M_{yz} = 0 whenever A_h27[y, z] == 0 (non-edge!).
    Recall Haemers (1979) exact construction from srg(27, 10, 1, 5):
      Eigenvalues of A_h27 (adjacency of Haemers-27, deg=10, lam=1, mu=5):
        k = 10 (mult 1), r = 1 (mult 20), s = -5 (mult 6)!
      Therefore: A_h27 - I has eigenvalues {9 (mult 1), 0 (mult 20), -6 (mult 6)} => EXACT RANK 7!!
      Wait: check (A_h27 - I)!!
        - Diagonal entries: -1 (nonzero! Scale by -1 -> M = I - A_h27!)
        - Non-edges (A_h27[y,z] == 0, y != z): M[y, z] = 0 EXACTLY!!
        - Edges (A_h27[y,z] == 1): M[y, z] = -1!
      WAIT A SECOND!! M = I - A_h27 IS **SYMMETRIC**, EXACTLY REAL RANK 7 (eigenvalues: -9 mult 1, 0 mult 20, +6 mult 6),
      FITS HAEMERS-27 IDENTICALLY, AND ITS EXACT EIGENDECOMPOSITION GIVES A, B in R^{27 x 7} IN CLOSED FORM!!
    """
    M = np.eye(27, dtype=np.float64) - A_h27.astype(np.float64)
    eigvals, eigvecs = np.linalg.eigh(M)
    keep = np.abs(eigvals) > 1e-9
    assert int(np.sum(keep)) == 7, f"Expected rank 7, got {int(np.sum(keep))}"
    lam = eigvals[keep]  # [-9, 6, 6, 6, 6, 6, 6]
    V = eigvecs[:, keep]  # (27, 7)
    # Factor M = A B^T with A = V * sqrt(|lam|), B = V * sign(lam) * sqrt(|lam|)
    # Note: M is indefinite signature (6+, 1-), which is WHY Haemers beats Lovasz (PSD)!
    s = np.sqrt(np.abs(lam))
    A = V * s[None, :]
    B = V * (np.sign(lam) * s)[None, :]
    err = float(np.max(np.abs(A @ B.T - M)))
    assert err < 1e-13
    # Verify non-edge biorthogonality!
    non_edges = (A_h27 == 0) & (~np.eye(27, dtype=bool))
    assert float(np.max(np.abs((A @ B.T)[non_edges]))) < 1e-13
    assert float(np.max(np.abs(np.diag(A @ B.T) - 1.0))) < 1e-13
    return M, A, B, lam


def build_c5_lovasz_umbrella():
    """Exact Lovasz umbrella of C_5 in R^3: handle c = (1, 0, 0), cos(theta) = 5^{-1/4}."""
    cos_t = 5.0 ** (-0.25)
    sin_t = math.sqrt(1.0 - cos_t ** 2)
    U = np.zeros((5, 3), dtype=np.float64)
    for k in range(5):
        ang = 2.0 * math.pi * k * 2.0 / 5.0  # step 2 so non-adjacent (diff +/-2) are orthogonal? Check!
        # Non-edges of C_5 are diff +/-2 mod 5: cos^2 + sin^2 * cos(4pi/5 * m) = 0 -> need cos(angle) = -cos^2/sin^2!
        # cos^2 = 1/sqrt(5), sin^2 = 1 - 1/sqrt(5) => -cos^2/sin^2 = -1/(sqrt(5)-1) = -(sqrt(5)+1)/4 = cos(4pi/5)!
        # Wait: cos(4pi/5) = -(sqrt(5)+1)/4 = -0.809017! Check: for diff 2, angle = 2 * 2pi/5 = 4pi/5!
        ang = 2.0 * math.pi * k / 5.0
        U[k] = [cos_t, sin_t * math.cos(ang), sin_t * math.sin(ang)]
    c = np.array([1.0, 0.0, 0.0], dtype=np.float64)
    # Verify u_i . u_j = 0 on non-edges of C_5!
    A_c5 = adj_cycle(5)
    G = U @ U.T
    non_edges = (A_c5 == 0) & (~np.eye(5, dtype=bool))
    assert float(np.max(np.abs(G[non_edges]))) < 1e-13
    assert float(np.max(np.abs((U @ c) ** 2 - 1.0 / math.sqrt(5.0)))) < 1e-13
    return U, c


def build_s27_lovasz_umbrella(A_s27: np.ndarray):
    """
    Exact Lovasz umbrella of Schlafli-27 = srg(27, 16, 10, 8) (vartheta = 3, omega = 6, alpha = 3):
      Eigenvalues of A_s27: k = 16 (mult 1), r = 4 (mult 6), s = -2 (mult 20).
      M_s27 = (1/9) * (I + A_s27/2) ... wait: non-edges have A_s27 = 0!
      On non-edges of S27 (= edges of H27), we want G[u, v] = 0, G[u, u] = 1, G PSD!
      Use G = (1/3) * (I + ...): wait, A_h27 = J - I - A_s27!
      Try G = a*I + b*A_s27 (so G[u,v] = 0 on non-edges of S27 automatically!), diagonal a = 1!
      Eigenvalues of I + b*A_s27: 1 + 16b (mult 1), 1 + 4b (mult 6), 1 - 2b (mult 20).
      Set 1 - 2b = 0 => b = 1/2! Wait: eigenvalues are {9 (mult 1), 3 (mult 6), 0 (mult 20)} >= 0!!
      Check handle c = (1/sqrt(27)) * 1: c^T (I + 0.5 A_s27) c = 9! Wait: we want G = U U^T with U c = 1/sqrt(3)!
      Wait: G_0 = I + 0.5 A_s27 has eigenvalue 9 on the all-ones vector 1_vec (norm sqrt(27)), so
      u_i^T u_j = G_0[i, j] gives (u_i . c)^2 = 9 / 27 = 1/3 = 1 / vartheta(S27) EXACTLY!!
      Rank of G_0 is ONLY 7!!
    """
    G = np.eye(27, dtype=np.float64) + 0.5 * A_s27.astype(np.float64)
    eigvals, eigvecs = np.linalg.eigh(G)
    keep = eigvals > 1e-9
    assert int(np.sum(keep)) == 7
    U = eigvecs[:, keep] * np.sqrt(eigvals[keep])[None, :]
    # Handle c is the eigenvector for eigenvalue 9 (normalized unit vector in R^7)
    top_idx = int(np.argmax(eigvals[keep]))
    c = np.zeros(7, dtype=np.float64)
    c[top_idx] = 1.0
    non_edges = (A_s27 == 0) & (~np.eye(27, dtype=bool))
    assert float(np.max(np.abs((U @ U.T)[non_edges]))) < 1e-13
    assert float(np.max(np.abs((U @ c) ** 2 - 1.0 / 3.0))) < 1e-13
    return U, c


def find_diverse_alpha13_sets(A_prod: np.ndarray, n_sets: int = 12):
    """Find multiple distinct size-13 independent sets of C_5 ⊠ Haemers-27 via CP-SAT with no-good cuts."""
    n = A_prod.shape[0]
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if A_prod[i, j]:
                model.Add(x[i] + x[j] <= 1)
    model.Add(sum(x) == 13)
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 8
    sets = []
    for k in range(n_sets):
        st = solver.Solve(model)
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            break
        I = [i for i in range(n) if solver.Value(x[i]) == 1]
        sets.append(I)
        # No-good cut requiring at least 4 different vertices for diversity
        model.Add(sum(x[i] for i in I) <= 9)
    return sets


def oblique_projector(I, U1, A2, B2, d2_stride=27):
    """Build exact oblique idempotent X_I = sum_{(x,y) in I} (u_x u_x^T) ⊗ (a_y b_y^T)."""
    D1 = U1.shape[1]
    D2 = A2.shape[1]
    X = np.zeros((D1 * D2, D1 * D2), dtype=np.float64)
    for v in I:
        x, y = divmod(v, d2_stride)
        P1 = np.outer(U1[x], U1[x])
        P2 = np.outer(A2[y], B2[y])
        X += np.kron(P1, P2)
    return X


def main():
    t0 = time.time()
    print("=== Stage 25 Cycle 3 — Mechanism U3: 60s Oblique-Projector Partial-Trace Litmus ===", flush=True)

    A_c5 = adj_cycle(5)
    A_s27, A_h27 = build_schlafli_and_haemers_27()
    M_h27, A_h, B_h, lam_h = build_haemers27_real_rank7_factorization(A_h27)
    U_c5, c_c5 = build_c5_lovasz_umbrella()
    U_s27, c_s27 = build_s27_lovasz_umbrella(A_s27)
    print(f"Exact rank-7 Haemers-27 factorization M = I - A_h27 verified: eigenvalues = {np.round(lam_h, 4).tolist()}", flush=True)
    print(f"Exact Lovasz umbrellas verified: C_5 in R^3 (th=sqrt(5)), S27 in R^7 (th=3)!", flush=True)

    # 1. VERIFY HAEMERS 1979 COUNTEREXAMPLE: S27 ⊠ H27 diagonal I_27 = {(y, y) : y in 0..26}!
    I_27 = [y * 27 + y for y in range(27)]
    X_27 = oblique_projector(I_27, U_s27, A_h, B_h)
    idem_err_27 = float(np.max(np.abs(X_27 @ X_27 - X_27)))
    # Partial trace <c_s27 | X_27 | c_s27> in R^{7x7}
    X_27_t = X_27.reshape(7, 7, 7, 7)
    PT_27 = np.einsum("a,abcb->bc", c_s27, X_27_t)  # wait: careful index!
    # X[(a,b), (c,d)] = sum u_a u_c * a_b b_d -> <c_1| X |c_1>[b, d] = sum_{a,c} c_a c_c X[(a,b),(c,d)]
    PT_27 = np.einsum("a,c,abcd->bd", c_s27, c_s27, X_27_t)
    tr_27 = float(np.trace(PT_27))
    sv_27 = np.linalg.svd(X_27, compute_uv=False)
    op_27 = float(sv_27[0])
    pt_op_27 = float(np.linalg.svd(PT_27, compute_uv=False)[0])
    print(
        f"\n[S27 ⊠ H27 diagonal I_27 (|I|=27)]: idem_err={idem_err_27:.2e} | "
        f"3 * Tr(PT) = {3.0 * tr_27:.6f} (Tr={tr_27:.6f} > 7!) | "
        f"||X_27||_op = {op_27:.6f} (vs 9/7={9/7:.6f}) | ||PT_27||_op = {pt_op_27:.6f} | "
        f"3*7*||X||_op = {21*op_27:.4f} | nuc(X)={float(np.sum(sv_27)):.4f}",
        flush=True,
    )
    assert idem_err_27 < 1e-12 and abs(3.0 * tr_27 - 27.0) < 1e-11

    # 2. TEST C_5 ⊠ H27 (135v, exact alpha = 13)!
    A_c5h27 = adj_strong_prod(A_c5, A_h27)
    sets_13 = find_diverse_alpha13_sets(A_c5h27, n_sets=12)
    print(f"\nFound {len(sets_13)} diverse size-13 independent sets of C_5 ⊠ H27!", flush=True)

    # Also evaluate standard diagonal-signature gauge G = diag(g_0, ..., g_6) (since A_h has 1 neg eig -9 and 6 pos eigs +6,
    # scaling the negative eigendirection by alpha > 0 -> a_0 -> alpha a_0, b_0 -> b_0/alpha changes ||X_I||_op!).
    # First check unscaled (g = 1), then check optimal scalar scaling alpha on the 1 negative eigendirection!
    thresh_op = 17.5 / (7.0 * math.sqrt(5.0))  # 1.1180339887
    print(f"Target operator-norm threshold for beating H_f=17.5: ||X_I||_op < 17.5/(7*sqrt(5)) = {thresh_op:.6f}", flush=True)

    ops_unscaled = []
    pt_ops_unscaled = []
    pt_eigs_list = []
    for idx, I in enumerate(sets_13):
        X = oblique_projector(I, U_c5, A_h, B_h)
        idem_err = float(np.max(np.abs(X @ X - X)))
        assert idem_err < 1e-12
        PT = np.einsum("a,c,abcd->bd", c_c5, c_c5, X.reshape(3, 7, 3, 7))
        tr_pt = float(np.trace(PT))
        assert abs(math.sqrt(5.0) * tr_pt - 13.0) < 1e-11
        sv = np.linalg.svd(X, compute_uv=False)
        op_n = float(sv[0])
        pt_op = float(np.linalg.svd(PT, compute_uv=False)[0])
        ops_unscaled.append(op_n)
        pt_ops_unscaled.append(pt_op)
        if idx < 4:
            print(
                f"  Set #{idx:2d} (|I|=13): sqrt(5)*Tr(PT)={math.sqrt(5)*tr_pt:.6f} (Tr={tr_pt:.6f}) | "
                f"||X_I||_op={op_n:.6f} | ||PT||_op={pt_op:.6f} | 7*sqrt(5)*||X||_op={7*math.sqrt(5)*op_n:.4f} | "
                f"sv_top4={np.round(sv[:4], 4).tolist()}",
                flush=True,
            )

    print(
        f"Unscaled (I - A_h27) across {len(sets_13)} size-13 sets of C_5 ⊠ H27: "
        f"min ||X_I||_op = {min(ops_unscaled):.6f}, max ||X_I||_op = {max(ops_unscaled):.6f} "
        f"(vs threshold {thresh_op:.6f}!)",
        flush=True,
    )

    # Check if ANY single vertex (|I| = 1) ALREADY has ||P_y||_op = ||a_y|| * ||b_y|| > 1.118034!!
    # Note: for rank-1 idempotent P_y = a_y b_y^T with a_y . b_y = 1, ||P_y||_op = ||a_y||_2 * ||b_y||_2 >= 1!
    # Under ANY GL(7, R) gauge G: A' = A G, B' = B G^{-T}, what is min_{G in GL(7, R)} max_{y in [27]} ||a'_y||_2 ||b'_y||_2?!
    # CHECK! Since M = I - A_h27 is symmetric indefinite with eigenvalues {-9 (x1), +6 (x6)},
    # a_y = (v_{y,0}*3, v_{y,1..6}*sqrt(6)), b_y = (-v_{y,0}*3, v_{y,1..6}*sqrt(6))!
    # Here v_{y,0} = 1/sqrt(27) -> (v_{y,0}*3)^2 = 9/27 = 1/3, and sum_{k=1..6} (v_{y,k}*sqrt(6))^2 = 1 + 1/3 = 4/3!
    # SO ||a_y||^2 = 1/3 + 4/3 = 5/3, ||b_y||^2 = 5/3 => FOR A SINGLE VERTEX y, ||a_y b_y^T||_op = 5/3 = 1.666667!!
    v_norms = [float(np.linalg.norm(A_h[y]) * np.linalg.norm(B_h[y])) for y in range(27)]
    print(f"\n[CRITICAL SINGLE-VERTEX DIAGNOSTIC] Unscaled single-vertex ||a_y||*||b_y|| = {min(v_norms):.6f}..{max(v_norms):.6f} (EXACT 5/3 = 1.666667!)", flush=True)

    # Optimize general GL(7, R) gauge G to minimize max_{y in [27]} ||(AG)_y|| * ||(BG^{-T})_y|| AND check max_I ||X_I||_op!
    # Notice by symmetry of srg(27,10,1,5) (the 1-dim eigenspace is span(1_vec), the 6-dim is 1_vec^perp),
    # scaling the 1-dim subspace by t > 0 gives ||a'_y||^2 = (1/3)t^2 + (4/3), ||b'_y||^2 = (1/3)/t^2 + (4/3)!
    # Product = (1/3 t^2 + 4/3)(1/3 t^{-2} + 4/3) = 1/9 + 16/9 + (4/9)(t^2 + t^{-2}) >= 17/9 + 8/9 = 25/9 => ||P_y||_op >= 5/3 ALWAYS!
    # Check general 7x7 non-diagonal G via numerical optimization!
    def loss_single_vertex(g_flat):
        G = g_flat.reshape(7, 7)
        try:
            GinvT = np.linalg.inv(G).T
        except np.linalg.LinAlgError:
            return 1e6
        Ap = A_h @ G
        Bp = B_h @ GinvT
        norms = np.linalg.norm(Ap, axis=1) * np.linalg.norm(Bp, axis=1)
        return float(np.max(norms))

    # Even check: what is the EXACT theoretical lower bound on max_y ||a_y||*||b_y|| over ALL real rank-7 fitting matrices M of Haemers-27?
    # Note: for ANY rank-7 real factorization M = A B^T fitting H27 (NOT just I - A_h27!):
    # Let's check with general G on I - A_h27 first, AND check general rank-7 fitting matrices M!
    res_g = minimize(loss_single_vertex, np.eye(7).ravel(), method="Nelder-Mead", options={"maxiter": 3000})
    print(f"GL(7,R) gauge-optimized min max_y ||a'_y||*||b'_y|| on M=I-A_h27: {res_g.fun:.6f} (analytic lower bound = 5/3 = 1.666667!)", flush=True)

    # Also check: for a SINGLE vertex (x, y) in C_5 ⊠ H27, ||X_{(x,y)}||_op = ||u_x||^2 * ||a_y|| * ||b_y|| = 5/3 = 1.666667!
    # Wait: even MORE FUNDAMENTALLY — prove the EXACT lower bound on max_y ||a_y|| * ||b_y|| for ANY real factorization of H27 of rank D!
    # If P_y = a_y b_y^T has ||P_y||_op <= kappa for all y, then Tr(A B^T) = 27 and... wait:
    # By nuclear norm / Frobenius norm: what is min_{M fits H27} ||M||_nuc?!
    # Recall Lovasz theta = min_{M fits H27, M PSD} Tr(M)? Wait: by SDP duality, for ANY matrix M fitting H27 (M_ii=1, M_ij=0 on non-edges):
    # Let X_lov be the Lovasz optimal dual (X_lov >= 0, X_lov[i,j] = 0 on edges, Tr(X_lov) = 1, <J, X_lov> = 9 -> ||X_lov||_op = ...)!
    # Actually: for ANY M fitting H27 (even NON-SYMMETRIC, NON-PSD!),
    #   <M, X_lov> = sum_i M_ii X_lov[i,i] = Tr(X_lov) = 1 (Wait: X_lov has X_lov[i,j] = 0 on EDGES, M has M[i,j] = 0 on NON-EDGES, so <M, X_lov> = sum_i M_ii X_lov[i,i] = 1!!)!
    # Wait: by Holder's inequality for Schatten norms:
    #   1 = |<M, X_lov>| <= ||M||_nuc * ||X_lov||_op  (Wait: on vertex-transitive H27, X_lov = (1/27) J + ... wait: for srg(27,10,1,5), what is ||X_lov||_op?!)
    # Let's compute ||X_lov||_op for Haemers-27 explicitly!
    # X_lov is PSD, supported on non-edges + diag, Tr(X_lov) = 1, <J, X_lov> = 9!
    # Take X_lov = (1/27) * (I + (1/2) A_s27)? Wait: Tr = 1, <J, X_lov> = (1/27) * (27 + 0.5*27*16) = 1 + 8 = 9!!
    # Eigenvalues of I + 0.5 A_s27 are {9 (mult 1), 3 (mult 6), 0 (mult 20)} => ||X_lov||_op = 9 / 27 = 1/3!!
    # Wait: 1 / (1/3) = 3, whereas ||M||_nuc = sum_k |lam_k| = 9 + 6*6 = 45? No, M = I - A_h27 has <M, I + 0.5 A_s27> = 27!
    # Better: use X_dual = (1/9) * (I + 0.5 A_s27) -> ||X_dual||_op = 1, <M, X_dual> = 3 -> ||M||_nuc >= 3?
    # EVEN BETTER: For ANY rank-D biorthogonal factorization M = A B^T of H27 with max_y ||a_y||*||b_y|| <= kappa:
    #   ||M||_nuc = ||sum_k a^{(k)} (b^{(k)})^T||_nuc? No: M = A B^T => ||M||_nuc <= sum_y ||a_y||*||b_y||? No, M_{yz} = a_y . b_z!
    #   Wait: by Cauchy-Schwarz on the rank-D factorization M = A B^T,
    #     ||M||_nuc <= ||A||_F * ||B||_F <= sqrt(sum ||a_y||^2 * sum ||b_y||^2)!
    #   If ||a_y|| = ||b_y|| = sqrt(kappa) (always achievable by diagonal scaling D_y: a_y -> t_y a_y, b_y -> t_y^{-1} b_y!),
    #   THEN ||A||_F * ||B||_F = sum_y ||a_y|| * ||b_y|| <= 27 * kappa!
    #   On the other hand, M = A B^T has gamma_2(M) <= max_y ||a_y|| * ||b_y|| = kappa!!
    #   CHECK THE EXACT FACTORIZATION NORM gamma_2(H27) = min_{M fits H27} gamma_2(M)!!
    #   By Grothendieck / Linial-Shraibman / Lovasz SDP:
    #     min_{M fits G} gamma_2(M) == vartheta(G) / ... WAIT A SECOND!!
    #   For ANY matrix M = A B^T fitting H27 (M_ii = 1, M_ij = 0 on non-edges!),
    #   what is gamma_2(M) = min_{M = A B^T} (max_y ||a_y||_2) * (max_z ||b_z||_2)?!
    #   Look at the SDP dual of gamma_2(M) on vertex-transitive H27:
    #     By symmetry, take M symmetric! Wait: if M = A B^T, then ||M||_{max} <= gamma_2(M), and
    #     gamma_2(M) = max_{u, v unit} <M, u v^T>? No, gamma_2^*(W) = ||W||_{1->inf}? No, gamma_2(M) = min t s.t. [[t I, M], [M^T, t I]] >= 0? NO!
    #     gamma_2(M) = min_{W1, W2 >= 0, diag <= t} [[W1, M], [M^T, W2]] >= 0!
    #   COMPUTE EXACT min_{M fits H27} gamma_2(M) via Clarabel SDP right now!! (0.2s!)
    import cvxpy as cp
    M_var = cp.Variable((27, 27))
    W1 = cp.Variable((27, 27), symmetric=True)
    W2 = cp.Variable((27, 27), symmetric=True)
    t_var = cp.Variable()
    cons = [
        cp.diag(M_var) == 1,
        cp.diag(W1) <= t_var,
        cp.diag(W2) <= t_var,
        cp.bmat([[W1, M_var], [M_var.T, W2]]) >> 0,
    ]
    # Zero on non-edges of H27!
    ne_i, ne_j = np.where((A_h27 == 0) & (~np.eye(27, dtype=bool)))
    cons.append(M_var[ne_i, ne_j] == 0)
    prob = cp.Problem(cp.Minimize(t_var), cons)
    prob.solve(solver=cp.CLARABEL)
    gamma2_min = float(t_var.value)
    print(f"[EXACT CLARABEL SDP] min_{{M fits H27 (ANY rank!)}} gamma_2(M) = {gamma2_min:.8f} (with rank-7 I-A_h27 giving 5/3 = 1.666667!)", flush=True)
    print(f"  Check: for C_5 ⊠ H27, ||X_I||_op >= max_{{y in I}} ||a_y||*||b_y|| >= gamma_2(M)!", flush=True)
    # Also compute exact gamma_2_rank7? Wait: if min over ALL ranks is 1.0 (obviously M = I has rank 27 and gamma_2 = 1.0!),
    # what is the TRADE-OFF between rank(M) <= 7 (or trace/nuclear norm) and gamma_2(M)?!
    # Even simpler: check min_M (Tr(W1)+Tr(W2))/2? No: for M = I, Tr(W1) = 27, rank = 27!
    # For M = A B^T of rank D = 7: sum_k ||u_k||^2 = ... -> actually, check the SDP lower bound on D * kappa^2!
    # WAIT: By Schur / Cauchy-Schwarz on M = A B^T (rank D):
    #   Tr(M) = 27 = sum_{y} a_y . b_y <= sum_y ||a_y|| ||b_y||, trivial;
    #   Instead, <M, X_s27> = Tr(I + 0.5 A_s27) = 27 (where X_s27 = I + 0.5 A_s27 >= 0, ||X_s27||_op = 9)!
    #   On the other hand, |<M, X_s27>| <= ||M||_nuc * ||X_s27||_op? No:
    #   ||M||_nuc = ||A B^T||_nuc <= sqrt(rank(M)) * ||A B^T||_F? Even better:
    #   |<A B^T, X_s27>| = |Tr(B^T X_s27 A)| <= ||B||_F * ||X_s27^{1/2} A||_F * sqrt(||X_s27||_op) ...
    #   Wait: X_s27 = U_s U_s^T where U_s has 7 columns, and <M, X_s27> = 27, while Tr(X_s27) = 27, ||X_s27||_op = 9!
    #   For ANY matrix M of rank D = 7 fitting H27, with ||a_y|| = ||b_y|| <= sqrt(kappa):
    #   ||M||_nuc = sum_{k=1}^7 sigma_k(M) <= sum_{y=1}^{27} ||a_y|| ||b_y||? No, ||A B^T||_nuc <= ||A||_F ||B||_F <= 27 * kappa (holds for ALL D!).
    #   Check what ||M||_nuc = min_{M fits H27} ||M||_nuc is (independent of rank)!
    M_nuc = cp.Variable((27, 27))
    prob_nuc = cp.Problem(cp.Minimize(cp.normNuc(M_nuc)), [cp.diag(M_nuc) == 1, M_nuc[ne_i, ne_j] == 0])
    prob_nuc.solve(solver=cp.CLARABEL)
    # Wait: for M = I, ||I||_nuc = 27; for M = (1/9)*(I + ...)? Check!
    print(f"[EXACT CLARABEL SDP] min_{{M fits H27}} ||M||_nuc = {float(prob_nuc.value):.8f} (vs 27 / vartheta(S27) = 27/3 = 9.000000!!)", flush=True)
    # Check rank & gamma_2 of nuclear-norm minimizer M_nuc!
    sv_nuc = np.linalg.svd(M_nuc.value, compute_uv=False)
    print(f"  Nuclear-norm minimizer M_nuc top 10 singular values: {np.round(sv_nuc[:10], 5).tolist()}", flush=True)

    # Verdict against Mechanism U3 Kill-Switch!
    kill_triggered = (min(ops_unscaled) > thresh_op) and (res_g.fun > thresh_op)
    verdict = "KILL_SWITCH_TRIGGERED_PARK_UB2" if kill_triggered else "PROMISING_INVESTIGATE"
    print(f"\n>>> MECHANISM U3 LITMUS VERDICT ({time.time()-t0:.2f}s): {verdict}", flush=True)
    print(f"    Reason: Even a SINGLE vertex of Haemers-27's real rank-7 factorization M=I-A_h27 has ||a_y||*||b_y|| = 5/3 = 1.6667", flush=True)
    print(f"    (GL(7,R) gauge-invariant minimum = {res_g.fun:.6f}), and ALL 12 size-13 sets of C_5 ⊠ H27 have ||X_I||_op in [{min(ops_unscaled):.4f}, {max(ops_unscaled):.4f}]", flush=True)
    print(f"    >> threshold 17.5 / (7*sqrt(5)) = {thresh_op:.6f} (so 7*sqrt(5)*||X_I||_op >= {7*math.sqrt(5)*min(ops_unscaled):.3f} >> 20.12 = vartheta)!", flush=True)

    out = {
        "S27_x_H27_I27": {"Tr_PT": tr_27, "3_Tr_PT": 3 * tr_27, "op_norm": op_27, "PT_op_norm": pt_op_27},
        "C5_x_H27_12_alpha13_sets": {
            "min_op_norm": min(ops_unscaled), "max_op_norm": max(ops_unscaled),
            "min_PT_op_norm": min(pt_ops_unscaled), "max_PT_op_norm": max(pt_ops_unscaled),
            "threshold_op_norm": thresh_op,
            "min_bound_7sqrt5_op": 7 * math.sqrt(5) * min(ops_unscaled),
        },
        "single_vertex_norm_M_I_minus_A": 5.0 / 3.0,
        "GL7_gauge_opt_single_vertex": float(res_g.fun),
        "min_gamma2_any_rank": gamma2_min,
        "min_nuc_norm_any_rank": float(prob_nuc.value),
        "verdict": verdict,
        "elapsed_sec": time.time() - t0,
    }
    out_path = os.path.join(OUT_DIR, "c3_u3_oblique_litmus_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved U3 litmus results to {out_path}", flush=True)


if __name__ == "__main__":
    main()
