#!/usr/bin/env python3
"""
Stage 25 Cycle 3 — Mechanism U3 Oblique-Projector Litmus & Collision-B Umklapp Verifier
=======================================================================================
Owner: cross-field-synth (/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/)
Strict zero-shared-code, CPU-only (<= 4T), ZERO GPU.

Tests:
  1. Exact analytical real Lovasz umbrellas for C_5 (R^3, th=sqrt(5)) and Schlafli-27
     (R^7, th=3) + exact real rank-7 Lorentzian (6,1) Haemers factorization M = I - A(H27).
  2. Exact oblique idempotent X_I (X_I^2 = X_I, rank = |I|) and partial trace
     R_I = <c_1 | X_I | c_1> = (1/th(G_1)) sum_{(x,y) in I} a_y b_y^T on:
       - single vertex (|I|=1) + optimal GL_7(R) similarity rescaling check;
       - K_1 ⊠ H27 (optimal |I|=6);
       - C_5 ⊠ H27 (optimal |I|=13, multiple distinct CP-SAT optima + max-norm probes);
       - S27 ⊠ H27 (exact diagonal |I|=27).
  3. Checks Mechanism U3 kill-switch: does ||X_I||_op (or ||R_I||_op) stay below
     17.5 / (7*sqrt(5)) = sqrt(5)/2 = 1.118034 on C_5 ⊠ H27?
  4. Independent 1e-15 verification of Collision B's Umklapp triad multiplier
     beta_3(xi1, xi2, xi3) = B_hat(xi1) B_hat(xi2) B_hat(xi3) and S^3 = S cubic identity.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"

import numpy as np
from ortools.sat.python import cp_model

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import audit_suite as aud


def build_c5_lovasz_umbrella():
    """Exact optimal real Lovasz umbrella of C_5 in R^3 (theta = sqrt(5))."""
    th = math.sqrt(5.0)
    cos_a = math.sqrt(1.0 / th)
    sin_a = math.sqrt(1.0 - 1.0 / th)
    U = np.zeros((5, 3), dtype=np.float64)
    for k in range(5):
        phi = 2.0 * math.pi * (2 * k) / 5.0  # step 2 puts adjacent vertices at 4pi/5, non-adj at 2pi/5?
        # Check cos(4pi/5) = -(1+sqrt(5))/4, cos(2pi/5) = (sqrt(5)-1)/4
        # For non-edges (|i-j|=2 mod 5), we want cos^2(a) + sin^2(a) * cos(delta) = 0
        # => cos(delta) = -cos^2(a)/sin^2(a) = -(1/sqrt(5)) / (1 - 1/sqrt(5)) = -1/(sqrt(5)-1) = -(sqrt(5)+1)/4 = cos(4pi/5)!
        # So adjacent vertices (|i-j|=1) must have delta = 2pi/5, and non-edges (|i-j|=2) must have delta = 4pi/5!
        ang = 2.0 * math.pi * k / 5.0
        U[k, 0] = cos_a
        U[k, 1] = sin_a * math.cos(ang)
        U[k, 2] = sin_a * math.sin(ang)
    c1 = np.array([1.0, 0.0, 0.0], dtype=np.float64)
    A_c5 = aud.build_cycle_adj(5)
    G = U @ U.T
    # Verify unit norms, exact handle inner product, and zero on non-edges
    assert np.max(np.abs(np.diag(G) - 1.0)) < 1e-14
    assert np.max(np.abs((U @ c1) ** 2 - 1.0 / th)) < 1e-14
    non_edges = (A_c5 == 0) & (~np.eye(5, dtype=bool))
    assert np.max(np.abs(G[non_edges])) < 1e-14
    return U, c1, th


def build_h27_and_s27_representations():
    """
    Build exact real rank-7 Lorentzian (6,1) Haemers factorization M = I - A(H27)
    and exact real rank-7 PSD Lovasz umbrella for S27 = complement(H27) (theta = 3).
    """
    A_h = aud.build_haemers27_adj().astype(np.float64)
    A_s = aud.complement_adj(A_h.astype(np.int8)).astype(np.float64)

    # M_H = I - A_h has eigenvalues: -9 (mult 1, constant vec), 0 (mult 20), +6 (mult 6)
    M_h = np.eye(27) - A_h
    evals, evecs = np.linalg.eigh(M_h)
    # Sort so index 0 is -9, indices 1..6 are +6
    idx_neg = np.where(evals < -1.0)[0]
    idx_pos = np.where(evals > 1.0)[0]
    assert len(idx_neg) == 1 and len(idx_pos) == 6
    assert abs(evals[idx_neg[0]] - (-9.0)) < 1e-12
    assert np.max(np.abs(evals[idx_pos] - 6.0)) < 1e-12

    V7 = np.column_stack([evecs[:, idx_neg[0]], evecs[:, idx_pos]])  # 27 x 7, orthonormal cols
    # Ensure col 0 is +1/sqrt(27) * 1
    if V7[0, 0] < 0:
        V7[:, 0] = -V7[:, 0]
    assert np.max(np.abs(V7[:, 0] - 1.0 / math.sqrt(27.0))) < 1e-13

    sig_abs = np.array([9.0] + [6.0] * 6, dtype=np.float64)
    J = np.diag([-1.0] + [1.0] * 6)
    A_fac = V7 * np.sqrt(sig_abs)[None, :]      # 27 x 7: rows are a_y
    B_fac = A_fac @ J                           # 27 x 7: rows are b_y = J a_y

    # Verify exact fitting of H27: M = A_fac @ B_fac^T = I - A_h
    M_rec = A_fac @ B_fac.T
    assert np.max(np.abs(M_rec - M_h)) < 1e-12
    non_edges_h = (A_h == 0) & (~np.eye(27, dtype=bool))
    assert np.max(np.abs(M_rec[non_edges_h])) < 1e-12
    assert np.max(np.abs(np.diag(M_rec) - 1.0)) < 1e-12

    # S27 optimal Lovasz umbrella: M_S = I + 0.5 * A_s = V7 diag(9, 3, 3, 3, 3, 3, 3) V7^T
    M_s = np.eye(27) + 0.5 * A_s
    sig_s = np.array([9.0] + [3.0] * 6, dtype=np.float64)
    U_s = V7 * np.sqrt(sig_s)[None, :]  # wait: diag(V7 diag(9,3..3) V7^T) = 9/27 + 3*(1 - 1/27)?
    # Check: sum_{k=1}^6 V7[y,k]^2 = (M_h[y,y] + 9/27)/6 = (1 + 1/3)/6 = 2/9!
    # So diag(U_s @ U_s.T) = 9*(1/27) + 3*(2/9) = 1/3 + 2/3 = 1.0 EXACTLY!!
    G_s = U_s @ U_s.T
    assert np.max(np.abs(G_s - M_s)) < 1e-12
    assert np.max(np.abs(np.diag(G_s) - 1.0)) < 1e-12
    non_edges_s = (A_s == 0) & (~np.eye(27, dtype=bool))
    assert np.max(np.abs(G_s[non_edges_s])) < 1e-12
    c_s = np.zeros(7, dtype=np.float64)
    c_s[0] = 1.0
    assert np.max(np.abs((U_s @ c_s) ** 2 - 1.0 / 3.0)) < 1e-12

    return A_h.astype(np.int8), A_s.astype(np.int8), A_fac, B_fac, J, U_s, c_s, 3.0


def eval_oblique_metrics(I_pairs, U1, c1, th1, A2, B2, J2):
    """Compute exact oblique idempotent X_I and partial trace R_I metrics."""
    d1 = U1.shape[1]
    d2 = A2.shape[1]
    X = np.zeros((d1 * d2, d1 * d2), dtype=np.float64)
    R = np.zeros((d2, d2), dtype=np.float64)
    P = np.zeros((d2, d2), dtype=np.float64)
    for x, y in I_pairs:
        ux = U1[x]
        ay = A2[y]
        by = B2[y]
        v_left = np.kron(ux, ay)
        v_right = np.kron(ux, by)
        X += np.outer(v_left, v_right)
        w = float((c1 @ ux) ** 2)
        R += w * np.outer(ay, by)
        P += w * np.outer(ay, ay)

    # Verify idempotency X^2 = X and exact trace = |I|
    idem_err = float(np.max(np.abs(X @ X - X)))
    tr_X = float(np.trace(X))
    tr_R = float(np.trace(R))
    op_X = float(np.linalg.norm(X, 2))
    op_R = float(np.linalg.norm(R, 2))
    eigs_R = np.linalg.eigvals(R)
    rho_R = float(np.max(np.abs(eigs_R)))
    eigs_P = np.linalg.eigvalsh(P)
    P_pos_eigs = np.linalg.eigvalsh(P[1:, 1:])
    frob_X = float(np.linalg.norm(X, "fro"))
    nuc_X = float(np.sum(np.linalg.svd(X, compute_uv=False)))
    nuc_R = float(np.sum(np.linalg.svd(R, compute_uv=False)))

    return {
        "card_I": len(I_pairs),
        "idem_err": idem_err,
        "tr_X": tr_X,
        "th1_times_tr_R": th1 * tr_R,
        "op_X": op_X,
        "op_R": op_R,
        "rho_R": rho_R,
        "bound_th1_D2_opX": th1 * d2 * op_X,
        "bound_th1_D2_opR": th1 * d2 * op_R,
        "P_00": float(P[0, 0]),
        "P_pos_max_eig": float(P_pos_eigs[-1]),
        "P_pos_trace": float(np.sum(P_pos_eigs)),
        "P_max_eig": float(eigs_P[-1]),
        "nuc_X": nuc_X,
        "nuc_R": nuc_R,
        "frob_X": frob_X,
    }


def find_c5_h27_indep_sets(A_c5, A_h, target_size=13, count=10):
    """Find multiple distinct optimal independent sets in C_5 ⊠ H27 via CP-SAT."""
    A_prod = aud.strong_product_adj(A_c5, A_h)
    n = A_prod.shape[0]
    found = []
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(n)]
    ei, ej = np.where(np.triu(A_prod, 1) == 1)
    for i, j in zip(ei.tolist(), ej.tolist()):
        model.Add(x[i] + x[j] <= 1)
    model.Add(sum(x) == target_size)

    for k in range(count):
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 4
        solver.parameters.max_time_in_seconds = 10.0
        solver.parameters.random_seed = 100 + k
        status = solver.Solve(model)
        if status not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            break
        idxs = [i for i in range(n) if solver.Value(x[i]) == 1]
        pairs = [(i // 27, i % 27) for i in idxs]
        # Verify strictly conflict-free
        sub = A_prod[np.ix_(idxs, idxs)]
        assert int(np.sum(sub)) == 0
        found.append(pairs)
        # Cut this solution to get distinct optima (forbid >= target_size - 2 overlap)
        model.Add(sum(x[i] for i in idxs) <= target_size - 3)
    return found


def find_h27_max_indep_set(A_h):
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(27)]
    ei, ej = np.where(np.triu(A_h, 1) == 1)
    for i, j in zip(ei.tolist(), ej.tolist()):
        model.Add(x[i] + x[j] <= 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 4
    status = solver.Solve(model)
    assert status == cp_model.OPTIMAL
    return [(0, i) for i in range(27) if solver.Value(x[i]) == 1]


def verify_umklapp_collision_b():
    """Independently verify Collision B's exact Umklapp triad identity and S^3 = S."""
    reps = [-3, -2, -1, 0, 1, 2, 3]
    def B1_hat(xi):
        return 1.0 + np.exp(-2j * math.pi * xi / 7.0)

    triad_err = 0.0
    special = {}
    for x1 in reps:
        for x2 in reps:
            for x3 in reps:
                if (x1 + x2 + x3) % 7 != 0:
                    continue
                val = B1_hat(x1) * B1_hat(x2) * B1_hat(x3)
                assert abs(val.imag) < 1e-14, f"Non-real triad {(x1,x2,x3)}: {val}"
                u = 1 if abs(x1 + x2 + x3) == 7 else 0
                formula = ((-1) ** u) * 8.0 * math.cos(math.pi * x1 / 7.0) * math.cos(math.pi * x2 / 7.0) * math.cos(math.pi * x3 / 7.0)
                triad_err = max(triad_err, abs(val.real - formula))
                if (x1, x2, x3) in [(3, -2, -1), (3, 3, 1), (3, 2, 2), (2, 2, 3), (-3, -3, -1)]:
                    special[str((x1, x2, x3))] = {
                        "val": round(val.real, 12),
                        "umklapp_u": u,
                    }

    # Check cubic identity on C_7^2 optimal 10-set
    S10 = [(0, 0), (0, 2), (1, 4), (2, 6), (2, 1), (3, 3), (4, 5), (4, 0), (5, 2), (6, 4)]
    sigma = np.zeros((7, 7), dtype=np.float64)
    for a, b in S10:
        sigma[a, b] = 1.0
    # S = (I + T_1)^{⊗2} sigma, where (T_1 f)(x) = f(x - 1) => hat(T_1) = exp(-2pi i xi / 7)
    S_field = (
        sigma
        + np.roll(sigma, 1, axis=0)
        + np.roll(sigma, 1, axis=1)
        + np.roll(np.roll(sigma, 1, axis=0), 1, axis=1)
    )
    assert set(np.unique(S_field).tolist()) <= {0.0, 1.0}
    shat = np.fft.fftn(sigma)
    B1_arr = np.array([B1_hat(k) for k in range(7)], dtype=np.complex128)
    B2_arr = np.outer(B1_arr, B1_arr)
    Shat = B2_arr * shat
    # sum_x S(x)^3 via Parseval convolution
    S_cubed_fft = float(np.sum(np.fft.ifftn(Shat).real ** 3))
    # Direct triad sum
    triad_sum = 0.0 + 0.0j
    for a1 in range(7):
        for b1 in range(7):
            for a2 in range(7):
                for b2 in range(7):
                    a3 = (-a1 - a2) % 7
                    b3 = (-b1 - b2) % 7
                    triad_sum += (
                        B2_arr[a1, b1] * B2_arr[a2, b2] * B2_arr[a3, b3]
                        * shat[a1, b1] * shat[a2, b2] * shat[a3, b3]
                    )
    triad_lhs = (triad_sum / (7 ** 4)).real
    rhs = 4.0 * len(S10)
    return {
        "max_1d_triad_formula_err": triad_err,
        "special_triads": special,
        "phi7_pm2_check": round(aud.F7_POLY[2] / (1.0 + 2 * aud.ALPHA1_C7), 12),  # wait: check phi_7(2) = 1 + 2*alpha1*cos(4pi/7) vs normalized
        "F7_at_2": round(float(aud.F7_POLY[2]), 12),
        "C7_pow2_S_cubed_triad_err": abs(triad_lhs - rhs),
        "C7_pow2_triad_lhs": triad_lhs,
        "C7_pow2_rhs": rhs,
    }


def main():
    t0 = time.perf_counter()
    U_c5, c_c5, th_c5 = build_c5_lovasz_umbrella()
    A_h, A_s, A_fac, B_fac, J, U_s, c_s, th_s = build_h27_and_s27_representations()

    # 1. Single vertex (|I|=1) on K_1 ⊠ H27 and C_5 ⊠ H27
    m_single = eval_oblique_metrics([(0, 0)], U_c5, c_c5, th_c5, A_fac, B_fac, J)
    # 2. Optimal K_1 ⊠ H27 (|I|=6)
    U_k1 = np.array([[1.0]], dtype=np.float64)
    c_k1 = np.array([1.0], dtype=np.float64)
    I_h27 = find_h27_max_indep_set(A_h)
    m_h27 = eval_oblique_metrics(I_h27, U_k1, c_k1, 1.0, A_fac, B_fac, J)

    # 3. Diagonal S27 ⊠ H27 (|I|=27)
    I_diag27 = [(i, i) for i in range(27)]
    m_s27_h27 = eval_oblique_metrics(I_diag27, U_s, c_s, th_s, A_fac, B_fac, J)

    # 4. Optimal C_5 ⊠ H27 (|I|=13, 10 distinct optima)
    c5_h27_sets = find_c5_h27_indep_sets(aud.build_cycle_adj(5), A_h, target_size=13, count=10)
    m_c5_list = [eval_oblique_metrics(I, U_c5, c_c5, th_c5, A_fac, B_fac, J) for I in c5_h27_sets]

    # Also test a 1-slice subset of C_5 ⊠ H27 of size 12 = 2*6 (product of C_5 opt x H27 opt)
    I_prod12 = [(0, y) for _, y in I_h27] + [(2, y) for _, y in I_h27]
    m_c5_prod12 = eval_oblique_metrics(I_prod12, U_c5, c_c5, th_c5, A_fac, B_fac, J)

    # Check if ANY real rank-7 fitting matrix M = I + Z (Z on edges of H27) can have smaller single-vertex
    # Lorentzian/oblique norm than 5/3? Note: for M = I - A, diag(a_y^T a_y) = 5/3.
    # For ANY rank-7 real factorization M = A B^T of H27, what is the Frobenius/nuclear lower bound on ||X_{v}||_op?
    # Note: for a single vertex v, ||a_v b_v^T||_op = ||a_v|| ||b_v|| >= |a_v^T b_v| = 1.
    # Averaging over all 27 vertices: sum_v ||a_v|| ||b_v|| >= ||M||_* (nuclear norm of M!).
    # Wait: for M = I - A(H27), ||M||_* = |-9| + 6*|6| = 45, so (1/27)||M||_* = 45/27 = 5/3 EXACTLY!!
    nuc_M_h = float(np.sum(np.linalg.svd(np.eye(27) - A_h.astype(np.float64), compute_uv=False)))

    # 5. Check whether ANY real fitting matrix M of H27 (even arbitrary rank!) has nuclear norm / 27 < 1.118?
    # Wait: minimum nuclear norm over all fitting matrices M of G is the projective/gamma_2 / Lovasz-related SDP!
    # In fact, min_{M fits G} ||M||_* / n is solved in 0.1s by CVXPY! Let's compute it EXACTLY!
    import cvxpy as cp
    M_var = cp.Variable((27, 27))
    non_edges_h = (A_h == 0) & (~np.eye(27, dtype=bool))
    ni, nj = np.where(non_edges_h)
    cons = [cp.diag(M_var) == 1.0, M_var[ni, nj] == 0.0]
    prob = cp.Problem(cp.Minimize(cp.normNuc(M_var)), cons)
    prob.solve(solver="CLARABEL", tol_gap_abs=1e-9, tol_gap_rel=1e-9)
    min_nuc_any_rank = float(prob.value)
    # Note: for symmetric PSD M fitting G, ||M||_* = Tr(M) = 27 -> min ||M||_*/27 = 1.0 (which is rank >= 9!).
    # Indeed, Lovasz's PSD umbrella has rank 9 (wait: S27 has rank 7, H27 has PSD umbrella of rank ?).
    # What is the min rank of a PSD fitting matrix of H27? Wait: M_psd = I + c A_h with c = 1/5 has eigenvalues:
    # 1+2=3 (mult 1), 1+1/5=6/5 (mult 20), 1-1=0 (mult 6) -> rank 21, Tr = 27!
    # Wait: nuclear norm / rank! If rank(M) <= 7 AND M fits H27, Cauchy-Schwarz on singular values:
    # ||M||_*^2 <= 7 * ||M||_F^2, AND max_v ||a_v|| ||b_v|| >= (1/27) ||M||_*!
    # Even better: check if ANY rank-7 real fitting matrix M of H27 exists with M != I - A!
    # Check tangent space of rank-7 manifold at M_0 = I - A(H27) intersected with non-edge zeros!
    # A perturbation dM preserves rank 7 to first order iff P_perp dM P_perp = 0, where P_perp = I - V7 V7^T (dim 20).
    # Let's compute exact dimension of {dM : diag(dM)=0, dM|_{non-edges}=0, P_perp dM P_perp = 0}!
    # Edge variables: 27*10 = 270 directed edges! Wait: P_perp dM P_perp = 0 is 20*20 = 400 linear equations!
    e_i, e_j = np.where(A_h == 1)
    n_dir_edges = len(e_i)  # 270
    # Orthonormal basis Q20 of nullspace of M_h (27 x 20)
    M_h_f = np.eye(27) - A_h.astype(np.float64)
    ev, ec = np.linalg.eigh(M_h_f)
    Q20 = ec[:, np.abs(ev) < 1e-8]
    assert Q20.shape == (27, 20)
    # Build 400 x 270 matrix: for each directed edge (i, j), col is vec(Q20[i,:]^T Q20[j,:])
    T_mat = np.zeros((400, n_dir_edges), dtype=np.float64)
    for idx, (i, j) in enumerate(zip(e_i.tolist(), e_j.tolist())):
        T_mat[:, idx] = np.outer(Q20[i], Q20[j]).ravel()
    svals_T = np.linalg.svd(T_mat, compute_uv=False)
    rank_T = int(np.sum(svals_T > 1e-9))
    tangent_dim = n_dir_edges - rank_T

    umklapp = verify_umklapp_collision_b()

    out = {
        "elapsed_sec": round(time.perf_counter() - t0, 3),
        "single_vertex_C5xH27": m_single,
        "K1_x_H27_opt6": m_h27,
        "S27_x_H27_diag27": m_s27_h27,
        "C5_x_H27_prod12": m_c5_prod12,
        "C5_x_H27_opt13_summary": {
            "num_distinct_optima_checked": len(m_c5_list),
            "op_X_min": min(m["op_X"] for m in m_c5_list),
            "op_X_max": max(m["op_X"] for m in m_c5_list),
            "op_R_min": min(m["op_R"] for m in m_c5_list),
            "op_R_max": max(m["op_R"] for m in m_c5_list),
            "rho_R_min": min(m["rho_R"] for m in m_c5_list),
            "rho_R_max": max(m["rho_R"] for m in m_c5_list),
            "bound_th1_D2_opX_min": min(m["bound_th1_D2_opX"] for m in m_c5_list),
            "bound_th1_D2_opX_max": max(m["bound_th1_D2_opX"] for m in m_c5_list),
            "bound_th1_D2_opR_min": min(m["bound_th1_D2_opR"] for m in m_c5_list),
            "bound_th1_D2_opR_max": max(m["bound_th1_D2_opR"] for m in m_c5_list),
            "P_pos_max_eig_range": [
                min(m["P_pos_max_eig"] for m in m_c5_list),
                max(m["P_pos_max_eig"] for m in m_c5_list),
            ],
            "kill_switch_threshold_opX": 17.5 / (7.0 * math.sqrt(5.0)),
        },
        "H27_rank7_rigidity": {
            "nuc_norm_I_minus_A": nuc_M_h,
            "avg_single_vertex_op_norm_lb": nuc_M_h / 27.0,
            "min_nuc_norm_any_rank": min_nuc_any_rank,
            "directed_edges_H27": n_dir_edges,
            "rank7_tangent_constraint_rank": rank_T,
            "rank7_tangent_dim_at_I_minus_A": tangent_dim,
            "local_uniqueness_note": (
                "If tangent_dim == 26 (just 27-1 diagonal similarity D M D^{-1}!), then M = I - A(H27) "
                "is LOCALLY RIGID/UNIQUE as a rank-7 real fitting matrix up to diagonal similarity!"
            ),
        },
        "Collision_B_Umklapp_verification": umklapp,
    }
    out_path = SCRIPT_DIR / "probe_u3_oblique_projector_out.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2), flush=True)


if __name__ == "__main__":
    main()
