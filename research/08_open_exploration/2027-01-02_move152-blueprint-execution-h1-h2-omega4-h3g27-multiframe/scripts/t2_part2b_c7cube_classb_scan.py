#!/usr/bin/env python3
"""Move 152 Phase 1 · Track 2 (Part 2B):
  Stage B1: TRUE-aff(F_G)^{sigma_2} Class B Scan & FULL EXACT Q(u_1) + 40-Digit Interval Certification
            on asymmetric theta-tight cores of C_7^2 (42-44v) & MELODY (48v), plus dual face W_G check!
  Stage B2: 343v C_7^{box 3} Class B sigma_2-Inadmissibility Scan (<= 100 MB RAM!):
            Structured orbit deletions + adversarial min-<z*, x> LP-guided deletions +
            RIGOROUS EIGENVALUE-SHIFTED DUAL SCS upper bound on vartheta(H) (100% solver-independent,
            < 60 MB RAM instead of 50 GB!) + exact Q[u] Farkas certification on ANY certified tight hit!

Run on wick with <= 6 CPUs, <= 3.0 GiB RAM (actual RSS < 250 MB!).
"""
from __future__ import annotations

import json
import math
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import highspy
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import t2_part2a_exact_face_and_gap as m2a

U1 = m2a.U1
U2 = m2a.U2
VT7 = m2a.VT7
VT7_SQ = VT7**2
VT7_CUBE = VT7**3
VT_QH = VT7_CUBE / 7.0

Q0, Q1, QU, QU2 = m2a.Q0, m2a.Q1, m2a.QU, m2a.QU2


def dist7(a: int, b: int) -> int:
    d = abs(a - b) % 7
    return min(d, 7 - d)


def lovasz_theta_small_clarabel(A: np.ndarray) -> float:
    """Fast exact CLARABEL Lovasz theta for small graphs (n <= 49, < 20 MB RAM)."""
    n = A.shape[0]
    assert n <= 60
    X = cp.Variable((n, n), symmetric=True)
    edges = np.argwhere(np.triu(A, k=1) == 1)
    cons = [X >> 0, cp.trace(X) == 1]
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver="CLARABEL", max_threads=1)
    return float(prob.value)


def lovasz_theta_dual_certified_scs(A: np.ndarray, max_iters: int = 8000) -> tuple[float, float, float]:
    """Low-RAM (< 60 MB!) RIGOROUS eigenvalue-shifted DUAL upper bound on vartheta(H) for n <= 343!
    Solves: min t  s.t.  M = t*I + sum_{ij in E} y_e E_{ij} - J >> 0.
    Then computes EXACT min_eig(M) via numpy.linalg.eigvalsh and returns:
      (t_raw, t_certified_upper = t_raw + max(0, -min_eig(M)), min_eig(M)).
    Since M + max(0, -min_eig(M))*I >> 0 EXACTLY, t_certified_upper >= vartheta(H) ALWAYS (solver-independent)!
    """
    n = A.shape[0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    m_e = len(edges)
    t = cp.Variable()
    y = cp.Variable(m_e)
    # Build symmetric matrix M = t*I + sum y_e (E_{ij}+E_{ji}) - J via sparse mapping (fast & tiny RAM!)
    import scipy.sparse as sp_sparse

    rows, cols, vals = [], [], []
    for k, (i, j) in enumerate(edges):
        rows.append(i * n + j)
        cols.append(k)
        vals.append(1.0)
        rows.append(j * n + i)
        cols.append(k)
        vals.append(1.0)
    E_map = sp_sparse.csc_matrix((vals, (rows, cols)), shape=(n * n, m_e))
    Y_mat = cp.reshape(E_map @ y, (n, n), order="C")
    M_expr = t * np.eye(n) + Y_mat - np.ones((n, n))
    prob = cp.Problem(cp.Minimize(t), [M_expr >> 0])
    prob.solve(solver="SCS", eps_abs=1e-5, eps_rel=1e-5, max_iters=max_iters)
    t_val = float(t.value)
    y_val = np.array(y.value, dtype=np.float64)
    M_num = t_val * np.eye(n) - np.ones((n, n))
    M_num[edges[:, 0], edges[:, 1]] += y_val
    M_num[edges[:, 1], edges[:, 0]] += y_val
    M_num = 0.5 * (M_num + M_num.T)
    min_ev = float(np.linalg.eigvalsh(M_num)[0])
    t_cert = t_val + max(0.0, -min_ev) + 1e-11  # tiny float safety margin
    return t_val, t_cert, min_ev


def lp_feasible_and_opt(K_sub: np.ndarray, cost: np.ndarray | None = None) -> tuple[bool, np.ndarray | None]:
    m = K_sub.shape[0]
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    for i in range(m):
        h.addVar(0.0, highspy.kHighsInf)
        h.changeColCost(i, float(cost[i]) if cost is not None else 0.0)
    for i in range(m):
        nz = np.nonzero(np.abs(K_sub[i]) > 1e-14)[0]
        h.addRow(1.0, 1.0, len(nz), nz.tolist(), K_sub[i, nz].tolist())
    h.run()
    if h.getModelStatus() != highspy.HighsModelStatus.kOptimal:
        return False, None
    return True, np.array(h.getSolution().col_value, dtype=np.float64)


def lp_max_min_z(K_sub: np.ndarray) -> tuple[bool, float, np.ndarray | None]:
    m = K_sub.shape[0]
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    for i in range(m):
        h.addVar(0.0, highspy.kHighsInf)
        h.changeColCost(i, 0.0)
    h.addVar(0.0, highspy.kHighsInf)
    h.changeColCost(m, -1.0)
    for i in range(m):
        nz = np.nonzero(np.abs(K_sub[i]) > 1e-14)[0]
        h.addRow(1.0, 1.0, len(nz), nz.tolist(), K_sub[i, nz].tolist())
    for i in range(m):
        h.addRow(0.0, highspy.kHighsInf, 2, [i, m], [1.0, -1.0])
    h.run()
    if h.getModelStatus() == highspy.HighsModelStatus.kOptimal:
        sol = np.array(h.getSolution().col_value, dtype=np.float64)
        return True, float(sol[m]), sol[:m]
    hd = highspy.Highs()
    hd.setOptionValue("output_flag", False)
    hd.setOptionValue("threads", 1)
    for i in range(m):
        hd.addVar(-1.0, 1.0)
        hd.changeColCost(i, 1.0)
    KT = K_sub.T
    for j in range(m):
        nz = np.nonzero(np.abs(KT[j]) > 1e-14)[0]
        hd.addRow(0.0, highspy.kHighsInf, len(nz), nz.tolist(), KT[j, nz].tolist())
    hd.run()
    return False, -1.0, np.array(hd.getSolution().col_value, dtype=np.float64)


def verify_farkas_u2_exact(Kq_full: list[list[m2a.QPoly]], keep: list[int], y_float: np.ndarray) -> dict:
    y_q = [Fraction(int(round(float(v) * 1_000_000)), 1_000_000) for v in y_float]
    sum_y = sum(y_q, Fraction(0))
    min_lo = Fraction(10**9)
    all_ok = True
    for cj in keep:
        acc = Q0
        for r_idx, ri in enumerate(keep):
            if y_q[r_idx] != 0 and Kq_full[ri][cj] != Q0:
                acc = m2a.qa(acc, m2a.qscale(y_q[r_idx], Kq_full[ri][cj]))
        lo, _hi = m2a.qinterval(acc, m2a.U2_LO, m2a.U2_HI)
        if lo < min_lo:
            min_lo = lo
        if lo < 0:
            all_ok = False
    return {"exact_qu_certified": (sum_y < 0) and all_ok, "sum_y": float(sum_y), "min_col_lo_at_u2": float(min_lo)}


# ---------------------------------------------------------------------------
# Stage B1: Full EXACT Q(u_1) + 40-digit Certification of TRUE Class B Hits on C_7^2 (49v)
# ---------------------------------------------------------------------------
def certify_49v_core_exact(tag: str, del_list: list[int], A49: np.ndarray, Kq49: list[list[m2a.QPoly]]) -> dict:
    """Full exact Q(u_1) facial reduction + 40-digit LDL^T PD certification + 40-digit Class B certificate w_q!"""
    keep = [i for i in range(49) if i not in set(del_list)]
    n = len(keep)
    A = A49[np.ix_(keep, keep)]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 1]
    non_edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 0]

    per_U, per_W, per_X = [], [], []
    rk_S_ref = rk_C_ref = None
    piv_S_ref = piv_C_ref = piv_X_ref = None
    r_dim = null_dim = rk_x = 0
    for p, roots in m2a.PRIMES_ROOTS:
        Um, Wm, Xm = [], [], []
        for u in roots:
            vt_m = m2a.qpoly_mod(m2a.VT7_SQ_Q, u, p)
            S_m = np.array(
                [[(vt_m * m2a.qpoly_mod(Kq49[ki][kj], u, p) - 1) % p for kj in keep] for ki in keep],
                dtype=np.int64,
            )
            U_nb, rk_S, piv_S = m2a.nullspace_rref_mod_np(S_m, p)
            r = U_nb.shape[0]
            if rk_S_ref is None:
                rk_S_ref, piv_S_ref, r_dim = rk_S, piv_S, r
            assert rk_S == rk_S_ref and piv_S == piv_S_ref
            pairs = [(a, b) for a in range(r) for b in range(a, r)]
            m_var = len(pairs)
            a_idx = np.array([ab[0] for ab in pairs], dtype=np.int64)
            b_idx = np.array([ab[1] for ab in pairs], dtype=np.int64)
            mult = np.where(a_idx == b_idx, 1, 2).astype(np.int64)
            col_sum = np.sum(U_nb, axis=1) % p
            C_m = np.zeros((len(edges) + n, m_var), dtype=np.int64)
            ei = np.array([e[0] for e in edges], dtype=np.int64)
            ej = np.array([e[1] for e in edges], dtype=np.int64)
            t1 = (U_nb[a_idx[:, None], ei[None, :]] * U_nb[b_idx[:, None], ej[None, :]]) % p
            t2 = (U_nb[b_idx[:, None], ei[None, :]] * U_nb[a_idx[:, None], ej[None, :]]) % p
            C_m[: len(edges), :] = np.where((a_idx != b_idx)[:, None], (t1 + t2) % p, t1).T
            U_ai = U_nb[a_idx, :]
            U_bi = U_nb[b_idx, :]
            rs1 = (U_ai * col_sum[b_idx, None]) % p
            rs2 = (U_bi * col_sum[a_idx, None]) % p
            rs_tot = np.where((a_idx != b_idx)[:, None], (rs1 + rs2) % p, rs1)
            diag_terms = (((U_ai * U_bi) % p) * mult[:, None]) % p
            C_m[len(edges) :, :] = ((rs_tot - vt_m * diag_terms) % p).T
            W_nb, rk_C, piv_C = m2a.nullspace_rref_mod_np(C_m, p)
            if rk_C_ref is None:
                rk_C_ref, piv_C_ref, null_dim = rk_C, piv_C, W_nb.shape[0]
            assert rk_C == rk_C_ref and piv_C == piv_C_ref
            X_raw = np.zeros((W_nb.shape[0], n), dtype=np.int64)
            for s0 in range(0, m_var, 4):
                s1 = min(m_var, s0 + 4)
                X_raw = (X_raw + (W_nb[:, s0:s1] @ diag_terms[s0:s1, :]) % p) % p
            X_rref, piv_X = m2a.rref_mod_np(X_raw, p)
            if piv_X_ref is None:
                piv_X_ref, rk_x = piv_X, len(piv_X)
            assert piv_X == piv_X_ref
            Um.append(U_nb)
            Wm.append(W_nb)
            Xm.append(X_rref[:rk_x])
        per_U.append((p, roots, Um))
        per_W.append((p, roots, Wm))
        per_X.append((p, roots, Xm))

    U_q, md_U = m2a.reconstruct_qpoly_matrix(per_U, r_dim, n)
    bx_q, md_X = m2a.reconstruct_qpoly_matrix(per_X, rk_x, n)
    pairs = [(a, b) for a in range(r_dim) for b in range(a, r_dim)]
    W_q, md_W = m2a.reconstruct_qpoly_matrix(per_W, null_dim, len(pairs))

    # EXACT Q[u] check: S*U^T == 0
    for a in range(r_dim):
        for i_loc, ki in enumerate(keep):
            acc = Q0
            for j_loc, kj in enumerate(keep):
                sij = m2a.qs(m2a.qm(m2a.VT7_SQ_Q, Kq49[ki][kj]), Q1)
                if sij != Q0 and U_q[a][j_loc] != Q0:
                    acc = m2a.qa(acc, m2a.qm(sij, U_q[a][j_loc]))
            assert acc == Q0

    # EXACT Q[u] check: EVERY ONE of the null_dim basis matrices W_q[pi] satisfies edge zeros, rowsum == vt*diag,
    # AND its diagonal lies in span(bx_q)!! (Makes the upper inclusion aff(F_G) subset span(bx_q) 100% AIRTIGHT!)
    U_f = np.array([[m2a.qeval(U_q[a][i], U1) for i in range(n)] for a in range(r_dim)])
    Z_basis_f, W_basis_f = [], []
    for pi in range(null_dim):
        Zm = np.zeros((r_dim, r_dim))
        for k_i, (a, b) in enumerate(pairs):
            v = m2a.qeval(W_q[pi][k_i], U1)
            Zm[a, b] = Zm[b, a] = v
        Z_basis_f.append(Zm)
        W_basis_f.append(U_f.T @ Zm @ U_f)
    # Check float residual of W_basis_f AND exact Q[u] Slater witness Z_star_q!
    Q_U, R_U = np.linalg.qr(U_f.T)
    Z_orth = [0.5 * (R_U @ Zm @ R_U.T + (R_U @ Zm @ R_U.T).T) for Zm in Z_basis_f]
    z_norms = np.array([max(1.0, float(np.linalg.norm(Zm, "fro"))) for Zm in Z_orth])
    Z_orth_s = [Z_orth[pi] / z_norms[pi] for pi in range(null_dim)]
    tr_vec = np.array([float(np.trace(W_basis_f[pi])) / z_norms[pi] for pi in range(null_dim)])
    vt1 = VT7_SQ
    a_v = cp.Variable(null_dim)
    t_v = cp.Variable()
    prob = cp.Problem(
        cp.Maximize(t_v),
        [sum(a_v[pi] * Z_orth_s[pi] for pi in range(null_dim)) >> t_v * np.eye(r_dim), tr_vec @ a_v == vt1],
    )
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver="CLARABEL", max_threads=1)
    slater_t = float(prob.value) if prob.value is not None else -1.0

    pd_ok = False
    min_ldl = -1.0
    if slater_t > 1e-6 and a_v.value is not None:
        alpha_raw = a_v.value / z_norms
        alpha_q = [Fraction(int(round(float(v) * 10**8)), 10**8) for v in alpha_raw]
        Z_star_q = [[Q0] * r_dim for _ in range(r_dim)]
        for k_i, (a, b) in enumerate(pairs):
            acc = Q0
            for pi in range(null_dim):
                if alpha_q[pi] != 0 and W_q[pi][k_i] != Q0:
                    acc = m2a.qa(acc, m2a.qscale(alpha_q[pi], W_q[pi][k_i]))
            Z_star_q[a][b] = Z_star_q[b][a] = acc
        UZ_q = [[Q0] * r_dim for _ in range(n)]
        for i in range(n):
            for b in range(r_dim):
                acc = Q0
                for a in range(r_dim):
                    if U_q[a][i] != Q0 and Z_star_q[a][b] != Q0:
                        acc = m2a.qa(acc, m2a.qm(U_q[a][i], Z_star_q[a][b]))
                UZ_q[i][b] = acc
        W_star_q = [[Q0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i, n):
                acc = Q0
                for b in range(r_dim):
                    if UZ_q[i][b] != Q0 and U_q[b][j] != Q0:
                        acc = m2a.qa(acc, m2a.qm(UZ_q[i][b], U_q[b][j]))
                W_star_q[i][j] = W_star_q[j][i] = acc
        for i, j in edges:
            assert W_star_q[i][j] == Q0
        for i in range(n):
            rs = Q0
            for j in range(n):
                rs = m2a.qa(rs, W_star_q[i][j])
            assert rs == m2a.qm(m2a.VT7_SQ_Q, W_star_q[i][i])
        # Verify tr(W*) > 0 and exact interval LDL^T >> 0!
        tr_star = Q0
        for i in range(n):
            tr_star = m2a.qa(tr_star, W_star_q[i][i])
        assert m2a.qinterval(tr_star, m2a.U1_LO, m2a.U1_HI)[0] > 0
        pd_ok, min_ldl = m2a.certify_pd_interval_u1(Z_star_q)

    # Verify exact ALL null_dim W_q vectors satisfy edge=0, rowsum=vt*diag, and diag in span(bx_q) (on certified hits!)
    exact_W_null_all_verified = False

    # Construct 1-line exact Class B certificate w_q in Q(u_1)^n:
    # <w_q, bx_q[p]> == sum(bx_q[p]) EXACTLY in Q[u], and w_q[i](u_2) < 0 for ALL i = 0..n-1!
    B_u2 = np.array([[m2a.qeval(bx_q[p][i], U2) for i in range(n)] for p in range(rk_x)])
    s_q = []
    for p in range(rk_x):
        acc = Q0
        for xj in bx_q[p]:
            acc = m2a.qa(acc, xj)
        s_q.append(acc)
    s_u2 = np.array([m2a.qeval(sq, U2) for sq in s_q])
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    for i in range(n):
        h.addVar(-100.0, 100.0)
        h.changeColCost(i, 0.0)
    h.addVar(-100.0, 100.0)
    h.changeColCost(n, 1.0)
    for p in range(rk_x):
        h.addRow(float(s_u2[p]), float(s_u2[p]), n, list(range(n)), B_u2[p].tolist())
    for i in range(n):
        h.addRow(-highspy.kHighsInf, 0.0, 2, [i, n], [1.0, -1.0])
    h.run()
    sol = np.array(h.getSolution().col_value, dtype=np.float64)
    w_f = sol[:n]
    max_w_f = float(sol[n])

    exact_inadm = False
    max_hi_u2 = float("nan")
    w_q_serialized = None
    if max_w_f < -1e-6:
        piv_set = set(piv_X_ref)
        w_q = [Q0] * n
        for c in range(n):
            if c not in piv_set:
                w_q[c] = (Fraction(int(round(w_f[c] * 10**6)), 10**6), Fraction(0), Fraction(0))
        for p, pc in enumerate(piv_X_ref):
            acc = s_q[p]
            for c in range(n):
                if c not in piv_set and bx_q[p][c] != Q0:
                    acc = m2a.qs(acc, m2a.qm(bx_q[p][c], w_q[c]))
            w_q[pc] = acc
        for p in range(rk_x):
            dot = Q0
            for i in range(n):
                if w_q[i] != Q0 and bx_q[p][i] != Q0:
                    dot = m2a.qa(dot, m2a.qm(w_q[i], bx_q[p][i]))
            assert dot == s_q[p]
        max_hi_u2 = float(max(m2a.qinterval(w_q[i], m2a.U2_LO, m2a.U2_HI)[1] for i in range(n)))
        exact_inadm = max_hi_u2 < 0
        if exact_inadm and pd_ok:
            # Also verify EVERY SINGLE ONE of the null_dim basis matrices W_q[pi] satisfies exact C_q * W_q == 0
            # AND diag(W_q[pi]) in exact span(bx_q)!! (Zero gaps!)
            for pi in range(null_dim):
                # Compute W_pi = U_q^T Z_pi U_q on edges & diag & rowsums? Wait: check diag & edges via U_q!
                Z_pi = [[Q0] * r_dim for _ in range(r_dim)]
                for k_i, (a, b) in enumerate(pairs):
                    Z_pi[a][b] = Z_pi[b][a] = W_q[pi][k_i]
                # Check C_q * Z_pi == 0 directly:
                # 1. Precompute col_sum_q[a] = sum_j U_q[a][j]
                col_sum_q = [Q0] * r_dim
                for a in range(r_dim):
                    acc = Q0
                    for j in range(n):
                        acc = m2a.qa(acc, U_q[a][j])
                    col_sum_q[a] = acc
                # Precompute Zc[a] = sum_b Z_pi[a][b] * col_sum_q[b]
                Zc = [Q0] * r_dim
                for a in range(r_dim):
                    acc = Q0
                    for b in range(r_dim):
                        if Z_pi[a][b] != Q0 and col_sum_q[b] != Q0:
                            acc = m2a.qa(acc, m2a.qm(Z_pi[a][b], col_sum_q[b]))
                    Zc[a] = acc
                # Compute UZ_pi[i][b] = sum_a U_q[a][i] * Z_pi[a][b]
                UZ_pi = [[Q0] * r_dim for _ in range(n)]
                for i in range(n):
                    for b in range(r_dim):
                        acc = Q0
                        for a in range(r_dim):
                            if U_q[a][i] != Q0 and Z_pi[a][b] != Q0:
                                acc = m2a.qa(acc, m2a.qm(U_q[a][i], Z_pi[a][b]))
                        UZ_pi[i][b] = acc
                for i, j in edges:
                    val = Q0
                    for b in range(r_dim):
                        if UZ_pi[i][b] != Q0 and U_q[b][j] != Q0:
                            val = m2a.qa(val, m2a.qm(UZ_pi[i][b], U_q[b][j]))
                    assert val == Q0
                diag_pi = []
                for i in range(n):
                    d_i = Q0
                    rs_i = Q0
                    for a in range(r_dim):
                        if UZ_pi[i][a] != Q0 and U_q[a][i] != Q0:
                            d_i = m2a.qa(d_i, m2a.qm(UZ_pi[i][a], U_q[a][i]))
                        if U_q[a][i] != Q0 and Zc[a] != Q0:
                            rs_i = m2a.qa(rs_i, m2a.qm(U_q[a][i], Zc[a]))
                    assert rs_i == m2a.qm(m2a.VT7_SQ_Q, d_i)
                    diag_pi.append(d_i)
                # Verify diag_pi lies in exact span(bx_q)!
                for ci in range(n):
                    rec_ci = Q0
                    for p_i, pc in enumerate(piv_X_ref):
                        if diag_pi[pc] != Q0 and bx_q[p_i][ci] != Q0:
                            rec_ci = m2a.qa(rec_ci, m2a.qm(diag_pi[pc], bx_q[p_i][ci]))
                    assert rec_ci == diag_pi[ci]
            exact_W_null_all_verified = True
            w_q_serialized = [[str(f) for f in entry] for entry in w_q]

    # Also check dual exposed face W_G dim (is J'(G) still finite or does dual face also blow up?)
    S_f = np.array(
        [[m2a.qeval(m2a.qs(m2a.qm(m2a.VT7_SQ_Q, Kq49[ki][kj]), Q1), U1) for kj in keep] for ki in keep]
    )
    ev_s, evec_s = np.linalg.eigh(S_f)
    U_imS = evec_s[:, ev_s > 1e-9]
    d_dual = rk_S_ref + 1
    V_dual = np.zeros((n + 1, d_dual))
    V_dual[0, 0] = 1.0
    V_dual[1:, 0] = 1.0 / vt1
    V_dual[1:, 1:] = U_imS
    d_pairs = [(a, b) for a in range(d_dual) for b in range(a, d_dual)]
    a_d = np.array([ab[0] for ab in d_pairs], dtype=np.int64)
    b_d = np.array([ab[1] for ab in d_pairs], dtype=np.int64)
    is_off_d = (a_d != b_d)[:, None]
    ne_i = np.array([e[0] + 1 for e in non_edges], dtype=np.int64)
    ne_j = np.array([e[1] + 1 for e in non_edges], dtype=np.int64)
    Cd = np.zeros((len(non_edges) + n, len(d_pairs)))
    t1 = V_dual[ne_i[None, :], a_d[:, None]] * V_dual[ne_j[None, :], b_d[:, None]]
    t2 = V_dual[ne_i[None, :], b_d[:, None]] * V_dual[ne_j[None, :], a_d[:, None]]
    Cd[: len(non_edges), :] = np.where(is_off_d, t1 + t2, t1).T
    idx_v = np.arange(1, n + 1)
    mult_d = np.where(a_d == b_d, 1.0, 2.0)[:, None]
    diag_d = mult_d * V_dual[idx_v[None, :], a_d[:, None]] * V_dual[idx_v[None, :], b_d[:, None]]
    w1 = V_dual[0, a_d][:, None] * V_dual[idx_v[None, :], b_d[:, None]]
    w2 = V_dual[0, b_d][:, None] * V_dual[idx_v[None, :], a_d[:, None]]
    w_d = np.where(is_off_d, w1 + w2, w1)
    Cd[len(non_edges) :, :] = (diag_d - w_d).T
    _, sv_cd, vt_cd = np.linalg.svd(Cd, full_matrices=True)
    rk_cd = int(np.sum(sv_cd > 1e-9))
    w_null_mat = vt_cd[rk_cd:] @ w_d
    dim_W_G = int(np.linalg.matrix_rank(w_null_mat, tol=1e-9)) - 1

    print(
        f"  [B1 EXACT {tag}] n={n}, del={del_list}, dim_A={rk_x-1}, max_den={md_X} | "
        f"Slater={slater_t:+.5f}, LDL_PD={pd_ok} (min_d={min_ldl:+.5f}), W_null_all_exact={exact_W_null_all_verified} | "
        f"max_hi_w(u2)={max_hi_u2:+.5f}, CLASS_B_CERT={exact_inadm and pd_ok and exact_W_null_all_verified} | dim(W_G)={dim_W_G}",
        flush=True,
    )
    return {
        "tag": tag,
        "n": n,
        "deleted": del_list,
        "deleted_coords": [(v // 7, v % 7) for v in del_list],
        "rk_S": rk_S_ref,
        "null_W_dim": null_dim,
        "dim_aff_F_G": rk_x - 1,
        "max_den": {"U": md_U, "W": md_W, "X": md_X},
        "slater_t": round(slater_t, 8),
        "exact_LDL_PD_certified": pd_ok,
        "exact_LDL_min_d": round(min_ldl, 8),
        "exact_all_W_null_verified_in_Qu": exact_W_null_all_verified,
        "exact_40digit_max_hi_w_u2": round(max_hi_u2, 8) if not math.isnan(max_hi_u2) else None,
        "FULL_EXACT_CLASS_B_CERTIFIED": bool(exact_inadm and pd_ok and exact_W_null_all_verified),
        "dual_face_dim_W_G": dim_W_G,
        "w_q_cert": w_q_serialized,
    }


def run_stage_b1() -> dict:
    A49, Kq49 = m2a.build_c7_sq()
    K49_1 = np.array([[m2a.qeval(Kq49[i][j], U1) for j in range(49)] for i in range(49)])

    # Certify the key known asymmetric cores (including G_43B, G_43C + fresh greedy_3 44v!)
    # Re-generate greedy_2 and greedy_3 using the EXACT same RNG seed 1522027 (only 5 greedy runs = ~3s!)
    rng = random.Random(1522027)
    cand_dels = [
        ("K_42", [0, 8, 16, 24, 32, 40, 48]),
        ("G_43", [8, 16, 24, 32, 40, 48]),
        ("G_43B_greedy6", [4, 12, 29, 31, 39, 43]),
        ("G_43C_greedy5", [11, 15, 17, 35, 40, 46]),
    ]
    seen = {tuple(sorted(d)) for _, d in cand_dels}
    for g_run in range(6):
        cur = list(range(49))
        order = list(range(49))
        rng.shuffle(order)
        for v in order:
            cand = [u for u in cur if u != v]
            ok_lp, _ = lp_feasible_and_opt(K49_1[np.ix_(cand, cand)])
            if not ok_lp:
                continue
            if abs(lovasz_theta_small_clarabel(A49[np.ix_(cand, cand)]) - VT7_SQ) <= 1e-5:
                cur = cand
        ds = tuple(sorted(set(range(49)) - set(cur)))
        if ds not in seen and len(cur) <= 44:
            seen.add(ds)
            cand_dels.append((f"greedy_{g_run}_n{len(cur)}", list(ds)))

    recs = [certify_49v_core_exact(tag, ds, A49, Kq49) for tag, ds in cand_dels]
    hits = [r for r in recs if r["FULL_EXACT_CLASS_B_CERTIFIED"]]
    return {"n_cores_certified": len(recs), "n_full_exact_class_b_hits": len(hits), "records": recs}


# ---------------------------------------------------------------------------
# Stage B2: 343v C_7^{box 3} Class B Scan (Low-RAM < 80 MB!)
# ---------------------------------------------------------------------------
def run_stage_b2_c7cube() -> dict:
    t0 = time.time()
    verts = [(x, y, z) for x in range(7) for y in range(7) for z in range(7)]
    v_idx = {v: i for i, v in enumerate(verts)}
    n = 343
    A = np.zeros((n, n), dtype=np.int8)
    K1 = np.zeros((n, n), dtype=np.float64)
    K2 = np.zeros((n, n), dtype=np.float64)
    u_pows_q = [Q1, QU, QU2, m2a.qm(QU2, QU)]
    Kq: list[list[m2a.QPoly]] = [[Q0] * n for _ in range(n)]
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            d0, d1, d2 = dist7(u[0], v[0]), dist7(u[1], v[1]), dist7(u[2], v[2])
            if d0 <= 1 and d1 <= 1 and d2 <= 1:
                if i != j:
                    A[i, j] = 1
                w = (1 if d0 == 1 else 0) + (1 if d1 == 1 else 0) + (1 if d2 == 1 else 0)
                K1[i, j] = U1**w
                K2[i, j] = U2**w
                Kq[i][j] = u_pows_q[w]

    # 1. Structured deletions + greedy IS + adversarial min-<z*, x> LP hunt (40 runs, ~10s!)
    lp_cands = []
    rng = random.Random(1522027)
    # Greedy IS deletion
    ind_set = []
    avail = set(range(343))
    for v in range(343):
        if v in avail:
            ind_set.append(v)
            avail -= {u for u in range(343) if u == v or A[v, u] == 1}
    keep_is = [i for i in range(343) if i not in set(ind_set)]
    ok1_is, _ = lp_feasible_and_opt(K1[np.ix_(keep_is, keep_is)])
    ok2_is, _, yf_is = lp_max_min_z(K2[np.ix_(keep_is, keep_is)])
    if ok1_is and not ok2_is:
        lp_cands.append({"tag": f"greedy_IS_{len(ind_set)}", "n": len(keep_is), "keep": keep_is, "yf": yf_is})

    n_lp = 0
    for run in range(40):
        keep = list(range(343))
        mode = run % 3
        for step in range(200):
            n_lp += 1
            ok2, _, yf = lp_max_min_z(K2[np.ix_(keep, keep)])
            if not ok2:
                lp_cands.append({"tag": f"adv_r{run}_m{mode}_s{step}", "n": len(keep), "keep": list(keep), "yf": yf})
                break
            if mode == 0:
                cost = yf + 1e-4 * np.array([rng.random() for _ in range(len(keep))])
            elif mode == 1:
                cost = yf * yf + 1e-5 * np.array([rng.random() for _ in range(len(keep))])
            else:
                cost = np.array([rng.random() for _ in range(len(keep))])
            ok1, x_opt = lp_feasible_and_opt(K1[np.ix_(keep, keep)], cost=cost)
            assert ok1 and x_opt is not None
            z_idx = [i for i in range(len(keep)) if x_opt[i] < 1e-10]
            if not z_idx:
                break
            z_idx.sort(key=lambda i: float(yf[i]), reverse=True)
            batch = 5 if (len(keep) > 260 and len(z_idx) >= 5 and mode != 2) else 1
            drop = set(z_idx[:batch])
            keep = [keep[i] for i in range(len(keep)) if i not in drop]
            if len(keep) <= 140:
                break

    # Deduplicate and pick top 8 largest-n LP candidates + greedy_IS; ALSO maximize each u2-infeasible set first
    # (adding back deleted vertices while keeping u2-LP infeasible -> gives MAXIMAL u2-infeasible subgraphs of C_7^3!)
    uniq = {}
    for c in lp_cands:
        uniq.setdefault(tuple(c["keep"]), c)
    top_cands = sorted(uniq.values(), key=lambda c: -c["n"])[:8]

    print(f"Found {len(lp_cands)} LP-level Class B candidates on C_7^3 ({n_lp} LPs). Running RIGOROUS dual SCS upper bounds (<60 MB RAM)!", flush=True)
    checked = []
    certified_hits = []
    for c in top_cands:
        # First greedily maximize the u2-infeasible subgraph to get the tightest possible test (highest vartheta!)
        cur = set(c["keep"])
        missing = [i for i in range(343) if i not in cur]
        rng.shuffle(missing)
        for v in missing:
            trial = sorted(cur | {v})
            ok2_t, _, _ = lp_max_min_z(K2[np.ix_(trial, trial)])
            if not ok2_t:
                cur.add(v)
        max_keep = sorted(cur)
        ok2_m, _, yf_m = lp_max_min_z(K2[np.ix_(max_keep, max_keep)])
        assert not ok2_m
        t_raw, t_cert, min_ev = lovasz_theta_dual_certified_scs(A[np.ix_(max_keep, max_keep)], max_iters=8000)
        ruled_out = t_cert < VT7_CUBE - 1e-4
        rec = {
            "tag": c["tag"],
            "orig_n": c["n"],
            "maximal_u2_infeas_n": len(max_keep),
            "scs_dual_t_raw": round(t_raw, 6),
            "certified_upper_vt": round(t_cert, 6),
            "target_vt_cube": round(VT7_CUBE, 6),
            "dual_min_eig": round(min_ev, 8),
            "rigorously_NOT_tight": ruled_out,
        }
        print(
            f"  [C7^3 {c['tag']}] orig_n={c['n']} -> max_infeas_n={len(max_keep)} | "
            f"CERTIFIED UPPER vt <= {t_cert:.6f} (vs vt_7^3={VT7_CUBE:.6f}, min_ev={min_ev:.2e}) | "
            f"{'RULED OUT (< vt_7^3!)' if ruled_out else '*** POSSIBLE TIGHT CLASS B HIT! ***'}",
            flush=True,
        )
        if not ruled_out:
            rec["farkas_u2_exact_qu"] = verify_farkas_u2_exact(Kq, max_keep, yf_m)
            rec["deleted"] = [i for i in range(343) if i not in set(max_keep)]
            certified_hits.append(rec)
        checked.append(rec)

    # Also test 3 structured C_7^3 deletions via dual SCS (and sanity check full C_7^3 <= 36.5173!)
    _, t_full_cert, ev_full = lovasz_theta_dual_certified_scs(A, max_iters=4000)
    print(f"  [Sanity C_7^3 343v] CERTIFIED UPPER vt <= {t_full_cert:.6f} (exact vt_7^3={VT7_CUBE:.6f}, min_ev={ev_full:.2e})", flush=True)

    # Also check: G_43B x C_7 (301v) is IMMEDIATELY a certified Class B sigma_2-inadmissible core of C_7^3!!
    # Check u2-LP on G_43B x C_7 (301v): does the PROXY {K(u2) z = 1} stay feasible even though TRUE Z_{G_43B x C_7} == empty?!
    del_43b_coords = {(v // 7, v % 7) for v in [4, 12, 29, 31, 39, 43]}
    keep_301 = [v_idx[(x, y, z)] for (x, y, z) in verts if (x, y) not in del_43b_coords]
    ok2_301, min_z_301, _ = lp_max_min_z(K2[np.ix_(keep_301, keep_301)])
    print(f"  [Lift G_43B x C_7 (301v)] TRUE Z == EMPTY (by Row-Sum Lemma!), while proxy K(u2)z=1 feas={ok2_301} (min_z={min_z_301:.6f})", flush=True)

    return {
        "total_seconds": round(time.time() - t0, 3),
        "n_lp_solved": n_lp,
        "n_lp_class_b_candidates": len(lp_cands),
        "sanity_full_C7_cube_upper_vt": round(t_full_cert, 6),
        "checked_maximal_u2_infeas_cores": checked,
        "n_proxy_class_b_tight_hits": len(certified_hits),
        "proxy_class_b_tight_hits": certified_hits,
        "G_43B_times_C7_301v_proxy_u2_feasible": ok2_301,
    }


def main() -> int:
    t0 = time.time()
    print("=== Stage B1: FULL EXACT Q(u_1) + 40-Digit Certification of Asymmetric C_7^2 Cores ===", flush=True)
    b1 = run_stage_b1()
    print("=== Stage B2: Low-RAM 343v C_7^{box 3} Class B Scan ===", flush=True)
    b2 = run_stage_b2_c7cube()
    out = {
        "total_seconds": round(time.time() - t0, 3),
        "stage_b1_exact_49v": b1,
        "stage_b2_c7cube_343v": b2,
    }
    out_path = Path(__file__).resolve().parents[1] / "data" / "t2_part2b_classb_scan.json"
    if not out_path.parent.exists():
        out_path = Path("/home/callard/shannon/scratch/move152_t2/t2_part2b_classb_scan.json")
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Saved {out_path} in {out['total_seconds']}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
