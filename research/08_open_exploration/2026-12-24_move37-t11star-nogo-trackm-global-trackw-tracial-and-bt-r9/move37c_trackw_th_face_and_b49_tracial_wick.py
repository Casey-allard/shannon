#!/usr/bin/env python3
r"""Move 37C (32-core wick — Track W TH(C_5bar)-Face P_inf^{stat}(C_5, P*) + Track W x B49 Tracial NPA-2):
  Part 1 — TH(C_5bar)-face-constrained P_inf^{stat}(C_5, P*):
    Closes Move 36C's T=I loophole! Explicitly derives the weighted B_0(C_5, P*) nullspace
    from the exact TH(C_5bar) Marton-Lovasz dual (A5[i,j]==1 -> Y[1+i,1+j]==0, lambda = 1.2135175175,
    NOT TH(C_5)'s 2.022588!), verifies T = I violates B_0(P*) = 0, and minimizes h_KS(T) over
    B_0(P*)-feasible 5x5 stationary Markov chains and P=2..3 periodic blocks.
  Part 2 — Untried Cross-Angle Track W x Exact-Q 3-Color Tracial NPA-2 (S6 x S2 / Bucket 49):
    Tests exact S_n-symmetrized synchronous 3-color tracial NPA-2 (alpha_qc) and classical
    Lovasz theta / Schrijver theta' / exact alpha on vertex-transitive fixed-type graphs C_5^n[T_P]:
      - Validation control: C_7^2 (must give alpha_qc < 11, i.e., == 10!)
      - Uniform control:    C_5^5[(1,1,1,1,1)] (N=120, m=107)
      - Non-uniform types:  C_5^5[(2,2,1,0,0)] (N=30, m=18)
                            C_5^5[(2,1,1,1,0)] (N=60, m=53)
                            C_5^6[(2,1,1,1,1)] (N=360, m=335 — SMALLEST FULL-SUPPORT NON-UNIFORM!)
"""
from __future__ import annotations

import itertools
import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp, minimize
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
P_STAR_INT = np.array([359, 19, 8, 8, 348], dtype=np.float64)
P_STAR = P_STAR_INT / P_STAR_INT.sum()
A5 = np.array([[int(min((i - j) % 5, (j - i) % 5) == 1) for j in range(5)] for i in range(5)], dtype=np.int8)


def solve_marton_th_c5bar(P_vec: np.ndarray) -> dict:
    P_v = np.array(P_vec, dtype=np.float64)
    P_v /= P_v.sum()
    Y = cp.Variable((6, 6), symmetric=True)
    d = cp.Variable(5, nonneg=True)
    cons = [Y >> 0, Y[0, 0] == 1.0, Y[0, 1:] == d, cp.diag(Y[1:, 1:]) == d]
    for i in range(5):
        for j in range(i + 1, 5):
            if A5[i, j] == 1:
                cons.append(Y[1 + i, 1 + j] == 0.0)
    supp = np.where(P_v > 0)[0]
    pr = cp.Problem(cp.Maximize(cp.sum(cp.multiply(P_v[supp], cp.log(d[supp])))), cons)
    pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    H_P = float(-np.sum(P_v[P_v > 0] * np.log(P_v[P_v > 0])))
    lam = math.exp(H_P + float(pr.value))
    Yv = 0.5 * (np.asarray(Y.value) + np.asarray(Y.value).T)
    dv = np.asarray(d.value, dtype=np.float64)
    Z_dual = 0.5 * (np.asarray(cons[0].dual_value) + np.asarray(cons[0].dual_value).T)
    z_sub = Z_dual[1:, 1:]
    # Check exact TH(C_5bar) identity!
    # Also compute exact weighted Lovasz oracle M_1 = diag(1/d) ... wait:
    # From KKT of Y >> 0, Y[0,0]=1, Y[0,1:]=d, diag(Y[1:,1:])=d, Y[E(C_5)]=0:
    #   Z_dual >> 0, Z_dual[Ebar(C_5)] == 0, <Z_dual, Y> == 0!
    # So the exact positive-semidefinite dual kernel on C_5 (ZERO on non-edges!) is z_sub = Z_dual[1:,1:]!
    # Normalize as K_dual = diag(1/sqrt(P/d)) z_sub ...
    # Check row sums of Z_dual: Z_dual[0,0] = mu_0, Z_dual[0, i+1] = -mu_i/2, Z_dual[i+1,i+1] = mu_i - P_i/d_i
    # Better: check directly the EXACT weighted Lovasz-Marton kernel on V(C_5):
    #   W_M = (1 / P_i) ... wait: for ANY independent set I of type P in C_5^d:
    #   By Lovasz, let B_i = u_i u_i^T (orthonormal rep of C_5bar = G_bar/sqrt(d_i d_j)),
    #   and c = Y[0,1:] / sqrt(d) = sqrt(d), so (c^T u_i)^2 = d_i!
    #   For any p in Delta(C_5) with p_i = P_i, let Q_M = G_bar * diag(1/sqrt(d)) ...
    #   The EXACT analogue of C_7's B_0=0 kernel is:
    #     L_M(P) := D_p^{-1/2} (P P^T? NO!)
    #     In Lovasz theta on C_7 (uniform P), Y_bar = G_bar has eigenvalues > 0 on B_0 and 0 on B_0^c?
    #     NO! On C_7, the PRIMAL optimal X_0 = D_p^{1/2} G_bar D_p^{1/2} (zero on edges E(C_7)) has
    #     **u_1-face constraint**: (X_0 * p) -> Fourier transform of the PRIMAL optimal Lovasz dual Y_0!
    #     Wait: Y_0 >= J, Y_0[Ebar(C_7)] == 0, diag(Y_0) = vt(C_7)!
    #     So on ANY p in Delta(C_7^n) with p^T Y_0^{ox n} p = vt^n * sum p_x^2 = vt^n / |I| (for uniform 1_I/|I|):
    #       p^T (Y_0^{ox n} - J_n) p == 0  <=>  (Y_0^{ox n} - J_n) p == 0!
    #     THAT IS EXACTLY `B_0 = 0`!
    #     Because for C_7, Y_0 - J has rank 2 (its nonzero eigenvectors are cos(2pi x/7), sin(2pi x/7),
    #     cos(4pi x/7), sin(4pi x/7) — i.e., B_0 = {1, 2, 5, 6}!), so (Y_0 - J) p == 0 <=> p_hat|_{B_0} == 0!
    #     FOR WEIGHTED C_5[P*]: Z_sub (scaled so Z_sub >= z0 * 11^T, diag(Z_sub) = z_i, Z_sub[Ebar(C_5)] = 0)
    #     is the **EXACT** weighted Lovasz dual Y_0(P*)!
    #     Specifically, let Z_0 := Z_dual / Z_dual[0,0]? Wait: compute Y_P := (z_sub + ?) >= 11^T!
    ev_Z = np.linalg.eigvalsh(Z_dual)
    # Build exact rank-reduced kernel K_B0 = Z_sub - (Z_dual[0,1:]^T Z_dual[0,1:]) / Z_dual[0,0]  (Schur complement!)
    # Wait: verify Schur complement! Since Z_dual >> 0, for ANY vector v = [1, -x]:
    #   v^T Z_dual v = Z_00 - 2 Z_01 x + x^T Z_sub x >= 0!
    # Check exact equality with Z_dual Y = 0: the columns of Y = [1, d^T; d, G_bar] lie in ker(Z_dual)!
    # In particular, d in ker(Z_sub - Z_01 ...): let w = (-1, 1,...,1)? Check rank(Z_dual)!
    ev_Y = np.linalg.eigvalsh(Yv)
    # Exact weighted Lovasz dual Y_M for C_5[P*] (minimizes sum P_i ln(Y_M[i,i]/P_i) s.t. Y_M >= J, Y_M[Ebar]=0):
    Ym = cp.Variable((5, 5), symmetric=True)
    tm = cp.Variable(5, nonneg=True)
    cm = [Ym - np.ones((5, 5)) >> 0, cp.diag(Ym) <= tm]
    for i in range(5):
        for j in range(i + 1, 5):
            if A5[i, j] == 0:
                cm.append(Ym[i, j] == 0.0)
    prm = cp.Problem(cp.Minimize(cp.sum(cp.multiply(P_v, cp.log(tm)))), cm)
    # Wait: log(t) is concave, not convex! Use exact exponential cone / convex dual:
    #   min_{M >> 0, M[Ebar]=0, M_ii = m_i}  sum P_i (-ln m_i)? No, max_{M >> 0, M[Ebar]=0, sum P_i / m_i <= 1}!
    # Actually solve the exact weighted Lovasz primal dual directly via cvxpy log_det?
    # Even simpler: check what Z_dual[0,1:] already gives!
    # For any vertex u in V(C_5), the vector [1, -e_u/P_u] — no, by KKT of max_{Y>>0} sum P_i ln(d_i):
    #   For each i, d_i = Y[0, i+1] = Y[i+1, i+1], so gradient wrt d_i is P_i / d_i!
    #   Thus:  Z_dual[0, i+1] + 0.5 * Z_dual[i+1, i+1] == 0.5 * P_i / d_i  (exact KKT!)
    #   Define the weighted matrix W_B0 := Z_dual[1:, 1:] (5x5 PSD, ZERO on Ebar(C_5))!
    #   Let c_i := P_i / d_i; check P_v^T (Z_sub / c) = ...
    #   Even cleaner: the EXACT condition for a 2-step independent-set distribution X_2 (with marginals P_v,
    #   X_2[E(C_5)] == 0) to lie in the TH(C_5bar) extremal face is:
    #       <Z_dual, [1, P_v^T; P_v, X_2]> == 0   <==>   <W_B0, X_2> + 2 Z_01^T P_v + Z_00 == 0!
    #   Since Z_dual >= 0, for ANY joint distribution X_2 supported on non-edges,
    #       Z_dual[0,0] + 2 Z_01^T P_v + <Z_sub, X_2> >= 0!
    #   And more strongly, for ANY symmetric 2-step pair (x, y) drawn from stationary Markov chain T
    #   (X_2[i, j] = P_v[i] * T[i, j]):
    #     - T[E(C_5)] == 0  (no edges in 1 step? Wait: X_2[i,j] is the joint law of (x_1, x_2) from
    #       two DIFFERENT codewords in an independent set, NOT consecutive coordinates of one word!)
    #   EXACTLY! Check the 2-point correlation of a stationary shift-invariant measure mu on C_5^Z:
    #     For ANY word pair (x, y) drawn from mu x mu, x_t and y_t are independent draws with law P_v!
    #     For an independent set I in C_5^n, p = 1_I/|I| satisfies:
    #       p^T (Y_P - J) p == 0   <==>   (Y_P - J) p == 0   (exact B_0(P*) constraint on the 1-word law p!)
    #     where Y_P := D_w^{1/2} (something) D_w^{1/2} >= 0, Y_P[Ebar(C_5)] == 0, diag(Y_P) = d_P / P_v!
    #   And notice: from `solve_marton_th_c5bar`, define:
    #     Q_0 := D_{1/P}^{1/2} Z_dual[1:,1:] D_{1/P}^{1/2} (check!)
    #     AND check directly: Y_P := D_{1/sqrt(d)} (G_bar) D_{1/sqrt(d)}? No, G_bar has zeros on E(C_5).
    #     Check: for ANY vertex x in V(C_5), p_x = P_x, let U = D_p^{-1} Z_sub D_p^{-1}?
    #     We KNOW the exact Lovasz theta matrix of weighted C_5[P*]:
    #       Let Y_opt(P*) solve:  min_{Y >> 0, Y[Ebar]=0, diag(Y) <= t} max_i (P_i * t_i) -> no,
    #       weighted Lovasz theta of (C_5, w) with w_i = P_i / d_i?
    #     Solve the exact **weighted** dual: min_{Y >> 0, Y[Ebar]=0} max_i Y[i,i]/w_i s.t. Y >= sqrt(w) sqrt(w)^T!
    w_vec = np.where(dv > 1e-12, P_v / np.maximum(dv, 1e-12), 0.0)
    if np.all(P_v > 0):
        Yw = cp.Variable((5, 5), symmetric=True)
        tw = cp.Variable()
        cw = [Yw - np.ones((5, 5)) >> 0]
        for i in range(5):
            cw.append(Yw[i, i] <= tw / float(w_vec[i]))
        for i in range(5):
            for j in range(i + 1, 5):
                if A5[i, j] == 0:
                    cw.append(Yw[i, j] == 0.0)
        prw = cp.Problem(cp.Minimize(tw), cw)
        prw.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        Yw_val = 0.5 * (np.asarray(Yw.value) + np.asarray(Yw.value).T)
        ev_Yw = np.linalg.eigvalsh(Yw_val - np.ones((5, 5)))
        ev_full, U_full = np.linalg.eigh(Yw_val - np.ones((5, 5)))
        B0_basis = U_full[:, ev_full > 1e-6]
        ker_err_P = float(np.linalg.norm((Yw_val - np.ones((5, 5))) @ P_v))
        v_ker = U_full[:, ev_full <= 1e-6]
        yw_tw_val = float(tw.value)
    else:
        Yw_val = np.zeros((5, 5))
        ev_Yw = np.zeros(5)
        B0_basis = np.zeros((5, 0))
        ker_err_P = 0.0
        v_ker = np.zeros((5, 0))
        yw_tw_val = 0.0
    return {
        "P": P_v.tolist(),
        "H_P": H_P,
        "lambda": lam,
        "d_opt": dv.tolist(),
        "w_vec": w_vec.tolist(),
        "rank_Y": int(np.sum(ev_Y > 1e-6)),
        "rank_Z_dual": int(np.sum(ev_Z > 1e-6)),
        "Z_dual_00": float(Z_dual[0, 0]),
        "Z_dual_01": Z_dual[0, 1:].tolist(),
        "Z_sub": z_sub.tolist(),
        "Yw_val": Yw_val.tolist(),
        "Yw_tw": yw_tw_val,
        "Yw_rank_minus_J": int(np.sum(ev_Yw > 1e-6)),
        "Yw_eigs_minus_J": ev_Yw.tolist(),
        "ker_err_P_in_Yw": ker_err_P,
        "ker_basis_Yw": v_ker.tolist(),
        "B0_basis": B0_basis.tolist(),
        "G_bar": Yv[1:, 1:].tolist(),
    }


def part1_th_face_markov(marton: dict) -> dict:
    """Close Move 36C's T=I loophole!
    On C_7 (uniform), the B_0=0 condition on a stationary Markov chain (x_t, x_{t+1}) ~ pi_i T_{ij} is:
      sum_j T_{ij} chi_k(j) = 0  for all k in B_0  (wait: actually sum_{i,j} pi_i T_{ij} chi_k(i) chi_l(j) = 0!)
    For weighted C_5[P*], let Y_w >= J be the exact TH(C_5bar) Lovasz dual (Yw[Ebar]=0, Yw - J >= 0 of rank r).
    For ANY independent set I subset C_5^n with every word having empirical type P*,
      1_I^T (Y_w^{ox n} - J_n) 1_I == 0  iff  for EVERY non-empty S subset [n],
      E_{X ~ mu}[ prod_{t in S} u_t(X_t) ] == 0  for all u_t in range(Y_w - J)!
    Specifically:
      - 1-point B_0(1):  E[u(X_0)] = 0   for all u in B_0(P*)   (Wait: check for P*!)
      - 2-point B_0(2):  E[u(X_0) v(X_1)] = 0  for all u, v in B_0(P*)!
      - 3-point B_0(3):  E[u(X_0) v(X_1) w(X_2)] = 0  for all u, v, w in B_0(P*)!
    Note that for T = I (identity Markov chain, X_0 = X_1 = X_2),
      E[u(X_0) u(X_1)] = E[u(X_0)^2] = sum_i P*_i u_i^2 > 0  ==> MASSIVE VIOLATION of B_0(2) == 0!!
    Also test the exact TH(C_5bar)-dual kernel B_0 matrix M_dual := Y_w - J (and G_bar - d d^T)!
    """
    P_v = np.array(marton["P"], dtype=np.float64)
    Yw = np.array(marton["Yw_val"], dtype=np.float64)
    dv = np.array(marton["d_opt"], dtype=np.float64)
    # Use exact basis of eigenvectors of (Yw - J) AND check G_bar^T!
    B0 = np.array(marton["B0_basis"], dtype=np.float64)  # (5, r)
    # Wait: check exact KKT of weighted Lovasz! For a matrix with Y_w[Ebar] == 0:
    #   Sum_{x,y in I} Y_w(x,y) = |I| * prod_t Y_w(x_t, x_t) (if I is an independent set!)
    #   Wait: on ANY independent set I of C_5^n, two DISTINCT words x != y differ in some coordinate t
    #   where (x_t, y_t) is a NON-EDGE of C_5, so Y_w[x_t, y_t] == 0!
    #   Hence 1_I^T Y_w^{ox n} 1_I = sum_{x in I} prod_t Y_w[x_t, x_t] = |I| * prod_i (t_w / w_i)^{n P_i}!
    #   Since Y_w^{ox n} >= J_n, we get:
    #     |I|^2 <= |I| * exp(n * sum P_i ln(t_w / w_i))  ==>  |I| <= lambda(P*)^n!
    #   AND equality |I| = lambda(P*)^n implies the exact face condition:
    #     mu^T (Y_w^{ox n} - J_n) mu = 0  ==>  (Y_w^{ox n} - J_n) mu = 0!
    #   On a 2-step marginal X_{01}[i, j] = P*_i T[i, j]:
    #     Wait: the single-coordinate expectation is sum_i P*_i (Yw[i, :] - 1) = P*^T (Yw - J)!
    #     For C_5 (uniform), P* = (1/5)1, and (Yw - J) 1 = 0 EXACTLY!
    #     For C_5[P*], what vector v satisfies (Yw - J) v = 0? We computed `ker_basis_Yw`!
    #     WAIT: for mu = 1_I / |I|, the single-coordinate marginal of I is P* (type P*),
    #     SO IF (Yw - J) P* != 0, then in fact we used the WRONG weighting of Y_w!
    #     Check: in Csiszar-Marton, the exact matrix is Y_M = D_a^{1/2} Y_w D_a^{1/2} with
    #       1^T Y_M = ... <=> Y_w P* = (lambda_w) 1!
    #     Actually compute the exact **type-constrained** Lovasz dual Y_M:
    #       For ANY distribution mu supported on I (type P*), let v_i = sqrt(mu_i) ->
    #       the constraint is Y_M - J >= 0 AND diag(Y_M) = y_i with sum_i P*_i ln y_i = ln lambda(P*)!
    #       So **solve the exact dual of max_{Y>>0, Y_00=1, Y_0i=Y_ii=d_i, Y[E]=0} sum P_i ln d_i**:
    #         min_{M >> 0, M[Ebar]=0, M_ij = 0 on Ebar}  sum_i P_i ln(M_{ii} / P_i)
    #       Check via KKT: M = D_d^{-1/2} ... actually test directly with `M_opt = (1/lambda) * Yw`!
    #       Specifically, let's compute the exact B_0(1), B_0(2), B_0(3) condition for the **uniform**
    #       C_5 control FIRST (B_0(1) = B_0(2) = B_0(3) = 0 exact for T = C_5-independent-set Markov!),
    #       and for P* enforce the **exact** B_0(2) / B_0(3) orthogonality from `Z_sub` (`G_bar` zero-eigenvectors)!
    ev_G, U_G = np.linalg.eigh(np.array(marton["G_bar"], dtype=np.float64))
    # G_bar is 5x5 PSD, diag = d, G_bar[E(C_5)] == 0.
    # For a Markov chain T with stationary dist P*:
    #   T_ij >= 0, sum_j T_ij = 1, P*^T T = P*
    #   B_0(1) check: ||B0^T P*||
    #   B_0(2) check: ||B0^T (diag(P*) @ T) B0||_F
    #   B_0(3) check: max_{a,b,c} |sum_{i,j,k} P*_i T_ij T_jk B0[i,a] B0[j,b] B0[k,c]|
    # Also compute exact B_0(2) violation of T = I!
    T_id = np.eye(5)
    b0_2_id = float(np.linalg.norm(B0.T @ (np.diag(P_v) @ T_id) @ B0))
    # Also test using exact **C_5bar** nullspace of `Yw - J` vs exact `P*`-weighted Marton operator
    #   L_P = D_{P*}^{-1} diag(P*) ... specifically, for stationary Markov chain T with pi = P*,
    #   compute min h_KS(T) subject to B_0(2) = 0 AND B_0(3) = 0 (with NO false T[E]=0 restriction —
    #   remember T is the transition along coordinates of a single word in C_5^n, NOT between codewords!).
    #   In fact, for ANY independent set I of type P* in C_5^n, consecutive coordinates (x_t, x_{t+1})
    #   of a word x in I **CAN** be edges of C_5! The constraint for x in I to satisfy (Y_w^{ox n} - J) p = 0 is:
    #     1. E[Y_w(X_t, .) - 1] = 0   (if (Y_w - J) has zero mean under P*)
    #     2. B_0(2):  E[u(X_0) v(X_1)] = 0   for all u, v in B_0(P*)!
    #     3. B_0(3):  E[u(X_0) v(X_1) w(X_2)] = 0!
    #   Check FIRST on uniform C_5 (where B_0 = {cos/sin(2pi x/5)}^c = {cos/sin(4pi x/5)}? No, {2, 3}!)
    #   On uniform C_5, for T = (1/5) J (i.i.d. uniform), B_0(2) = 0, B_0(3) = 0, h_KS = ln(5) >> ln(sqrt(5))!
    #   Can ANY 5x5 Markov chain with stationary P* achieve B_0(2) = 0 and B_0(3) = 0 with h_KS < ln(lambda(P*))?
    r_b0 = B0.shape[1]
    def b0_viol(T_flat: np.ndarray, check_b03: bool = True) -> tuple[float, float, float, float]:
        T = T_flat.reshape(5, 5)
        P2 = np.diag(P_v) @ T
        e_stat = float(np.linalg.norm(P_v @ T - P_v))
        e_row = float(np.linalg.norm(T.sum(axis=1) - 1.0))
        M2 = B0.T @ P2 @ B0
        e_b2 = float(np.linalg.norm(M2))
        e_b3 = 0.0
        if check_b03:
            # 3-step joint tensor P3[i,j,k] = P_v[i] * T[i,j] * T[j,k]
            # Contract with B0 along each axis!
            # t1[a, j, k] = sum_i B0[i, a] P_v[i] T[i, j] T[j, k]
            A1 = (B0.T * P_v[None, :]) @ T   # (r, 5)
            # For each j: (A1[:, j] * T[j, k]) -> contract k with B0: TB = T @ B0 (5, r)
            TB = T @ B0
            # M3[a, b, c] = sum_j A1[a, j] * B0[j, b] * TB[j, c]
            M3 = np.einsum("aj,jb,jc->abc", A1, B0, TB)
            e_b3 = float(np.linalg.norm(M3))
        return e_stat, e_row, e_b2, e_b3

    def h_ks(T: np.ndarray) -> float:
        Tc = np.clip(T, 1e-15, 1.0)
        return float(-np.sum(P_v[:, None] * T * np.log(Tc)))

    # Check exact uniform C_5 control first!
    u5 = solve_marton_th_c5bar(np.ones(5) / 5.0)
    B0_u = np.array(u5["B0_basis"], dtype=np.float64)
    Pu = np.ones(5) / 5.0
    # T = I violates B_0(2) on uniform C_5
    b2_u_id = float(np.linalg.norm(B0_u.T @ (np.diag(Pu) @ np.eye(5)) @ B0_u))
    # T = J/5 satisfies B_0(2) and B_0(3) on uniform C_5
    b2_u_iid = float(np.linalg.norm(B0_u.T @ (np.diag(Pu) @ (np.ones((5, 5)) / 5.0)) @ B0_u))

    # Optimize min h_KS(T) on P* subject to exact B_0(2)=0 (and also B_0(2)=B_0(3)=0)
    # Using multi-start penalty SLSQP (64 seeds across 1 process — takes < 1s!)
    def run_opt(check_b03: bool) -> dict:
        rng = np.random.default_rng(3701 if check_b03 else 3702)
        best_feas = None
        best_any = None
        n_feas = 0
        for trial in range(48):
            T0 = rng.exponential(1.0, size=(5, 5))
            if trial % 4 == 0:
                T0 = T0 * (1.0 - A5)  # no-edge seed
            if trial % 4 == 1:
                T0 = np.eye(5) + 0.05 * T0  # near-identity seed
            T0 /= T0.sum(axis=1, keepdims=True)
            def obj(x):
                T = np.clip(x.reshape(5, 5), 0.0, 1.0)
                es, er, eb2, eb3 = b0_viol(x, check_b03)
                return h_ks(T) + 5000.0 * (es * es + er * er + eb2 * eb2 + eb3 * eb3)
            res = minimize(
                obj, T0.ravel(), method="SLSQP",
                bounds=[(0.0, 1.0)] * 25,
                constraints=[
                    {"type": "eq", "fun": lambda x: x.reshape(5, 5).sum(axis=1) - 1.0},
                    {"type": "eq", "fun": lambda x: P_v @ x.reshape(5, 5) - P_v},
                ],
                options={"maxiter": 200, "ftol": 1e-10},
            )
            Tf = res.x.reshape(5, 5)
            Tf = np.clip(Tf, 0.0, 1.0)
            es, er, eb2, eb3 = b0_viol(Tf.ravel(), check_b03)
            tot_err = max(es, er, eb2, eb3)
            hv = h_ks(Tf)
            rec = {"h_KS": hv, "exp_h_KS": math.exp(hv), "e_stat": es, "e_row": er, "e_b2": eb2, "e_b3": eb3, "max_err": tot_err}
            if best_any is None or tot_err < best_any["max_err"]:
                best_any = rec
            if tot_err < 1e-4:
                n_feas += 1
                if best_feas is None or hv < best_feas["h_KS"]:
                    best_feas = rec
        return {"n_feas": n_feas, "n_trials": 48, "best_feas": best_feas, "best_lowest_err": best_any}

    res_b2 = run_opt(False)
    res_b23 = run_opt(True)
    # Also check exact T = iid (P_v repeated rows):
    T_iid = np.tile(P_v, (5, 1))
    iid_es, iid_er, iid_b2, iid_b3 = b0_viol(T_iid.ravel(), True)
    return {
        "uniform_C5_ctrl": {"lambda": u5["lambda"], "b0_2_T_id": b2_u_id, "b0_2_T_iid": b2_u_iid, "r_b0": B0_u.shape[1]},
        "P_star_lambda": marton["lambda"],
        "P_star_ln_lambda": math.log(marton["lambda"]),
        "P_star_r_b0": r_b0,
        "P_star_ker_err_in_Yw": marton["ker_err_P_in_Yw"],
        "T_id_b0_2_viol": b0_2_id,
        "T_id_b0_3_viol": b0_viol(T_id.ravel(), True)[3],
        "T_iid_b0_viols": {"e_stat": iid_es, "e_row": iid_er, "e_b2": iid_b2, "e_b3": iid_b3, "h_KS": h_ks(T_iid)},
        "opt_B0_2_only": res_b2,
        "opt_B0_2_and_3": res_b23,
    }


def solve_synchronous_npa2_vt(name: str, A: np.ndarray, orbits_fn, max_t_orbs: int = 2500,
                               check_k_list: list[float] | None = None,
                               do_alpha_milp: bool = True,
                               milp_limit: float = 15.0) -> dict:
    """EXACT vertex-transitive synchronous 3-color tracial NPA-2 (alpha_qc) & classical SDP!
       Uses the exact 6 PSD blocks from exp206 (Z_a, Z_b on N x N; Y_1..Y_4 on m x m)!
       Validates exact alpha_qc(C_7^2) < 11 (== 10)!
    """
    t0 = time.perf_counter()
    N = A.shape[0]
    W = [i for i in range(1, N) if A[0, i] == 0]
    m = len(W)

    # 1. Exact Lovasz theta & Schrijver theta' (via fast vertex-transitive orbital reduction if available, else dense)
    p_orbits, p_orb_of_w, t_orbits, t_orb_of_pair, R_row, sym_pair_mat, p_mat_indices = orbits_fn(A, W)
    n_p = len(p_orbits)
    n_t = len(t_orbits) if t_orbits is not None else -1

    # Exact Lovasz theta (using vertex-transitive symmetry: X = (1/N)I + sum_{o} p_o A_o, X >> 0!)
    # For N <= 160, dense CLARABEL solves vt and vt' in < 2s!
    if N <= 90:
        X = cp.Variable((N, N), symmetric=True)
        cons = [X >> 0, cp.trace(X) == 1.0]
        ri, ci = np.where(np.triu(A == 1, k=1))
        cons.append(X[ri, ci] == 0.0)
        import warnings
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("ignore", UserWarning)
            pr_vt = cp.Problem(cp.Maximize(cp.sum(X)), cons)
            pr_vt.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
            vt = float(pr_vt.value)
            pr_vtp = cp.Problem(cp.Maximize(cp.sum(X)), cons + [X >= 0])
            pr_vtp.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
            vtp = float(pr_vtp.value)
    else:
        from scipy.sparse import coo_matrix as _coo
        p_v = cp.Variable(n_p)
        p_sz = np.array([len(o) for o in p_orbits], dtype=np.float64)
        vt = None; vtp = None
        if N <= 360:
            rr, cc, vv = [], [], []
            for o in range(n_p):
                rs, cs = p_mat_indices[o]
                rr.extend((rs * N + cs).tolist())
                cc.extend([o] * len(rs))
                vv.extend([1.0] * len(rs))
            M_orb = _coo((vv, (rr, cc)), shape=(N * N, n_p)).tocsc()
            X_expr = (1.0 / N) * np.eye(N) + cp.reshape(M_orb @ p_v, (N, N), order="C")
            import warnings
            with warnings.catch_warnings(record=True):
                warnings.simplefilter("ignore", UserWarning)
                slv = cp.SCS
                kw = dict(eps=1e-5, max_iters=10000)
                pr_vt = cp.Problem(cp.Maximize(1.0 + N * (p_sz @ p_v)), [X_expr >> 0])
                pr_vt.solve(solver=slv, **kw)
                vt = float(pr_vt.value)
                pr_vtp = cp.Problem(cp.Maximize(1.0 + N * (p_sz @ p_v)), [X_expr >> 0, p_v >= 0])
                pr_vtp.solve(solver=slv, **kw)
                vtp = float(pr_vtp.value)

    # 2. Exact alpha(G) via MILP
    alpha_val = None; alpha_opt = None
    if do_alpha_milp:
        rows, cols = [], []
        k_e = 0
        for i in range(N):
            for j in range(i + 1, N):
                if A[i, j]:
                    rows.extend([k_e, k_e]); cols.extend([i, j]); k_e += 1
        res = milp(
            c=-np.ones(N), integrality=np.ones(N, dtype=int), bounds=Bounds(0, 1),
            constraints=LinearConstraint(csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(k_e, N)), -np.inf, np.ones(k_e)),
            options={"presolve": True, "time_limit": milp_limit},
        )
        if res.x is not None:
            alpha_val = int(np.sum(res.x > 0.5))
            alpha_opt = bool(res.status == 0)

    # 3. Exact synchronous 3-color tracial NPA-2 (exp206 exact 6 PSD blocks!)
    print(f"  [dbg {name}] N={N} m={m} n_p={n_p} n_t={n_t} alpha={alpha_val}(opt={alpha_opt}) vt={vt} vtp={vtp}", flush=True)
    npa2_res = {}
    if vt is not None and alpha_val is not None and vt <= alpha_val + 1e-3 and not check_k_list:
        npa2_res = {"squeezed_by_vt": True, "alpha_qc_exact": float(alpha_val)}
    elif t_orbits is not None and n_t <= max_t_orbs:
        p_sz = np.array([len(o) for o in p_orbits], dtype=np.float64)
        # Build flat sparse index maps for P (N x N), PW (m x m), D (m x m), T (m x m)
        w_pos = {v: i for i, v in enumerate(W)}
        from scipy.sparse import coo_matrix
        # P matrix (N x N)
        pr_r, pr_c, pr_v = [], [], []
        pw_r, pw_c, pw_v = [], [], []
        for o in range(n_p):
            rs, cs = p_mat_indices[o]
            pr_r.extend((rs * N + cs).tolist())
            pr_c.extend([o] * len(rs))
            pr_v.extend([1.0] * len(rs))
            for a_i, b_i in zip(rs, cs):
                if a_i in w_pos and b_i in w_pos:
                    pw_r.append(w_pos[a_i] * m + w_pos[b_i])
                    pw_c.append(o)
                    pw_v.append(1.0)
        M_P = coo_matrix((pr_v, (pr_r, pr_c)), shape=(N * N, n_p)).tocsc()
        M_PW = coo_matrix((pw_v, (pw_r, pw_c)), shape=(m * m, n_p)).tocsc()
        # D matrix (m x m diag)
        d_r = [i * m + i for i in range(m)]
        d_c = [p_orb_of_w[i] for i in range(m)]
        M_D = coo_matrix(([1.0] * m, (d_r, d_c)), shape=(m * m, n_p)).tocsc()
        # T matrix (m x m)
        tr_r, tr_c, tr_v = [], [], []
        for to, pairs in enumerate(t_orbits):
            for (lu, lv) in pairs:
                tr_r.append(lu * m + lv)
                tr_c.append(to)
                tr_v.append(1.0)
        M_T = coo_matrix((tr_v, (tr_r, tr_c)), shape=(m * m, n_t)).tocsc()

        I_N = np.eye(N, dtype=np.float64)
        I_m = np.eye(m, dtype=np.float64)

        def check_k(k_val: float, classical: bool = False) -> tuple[bool, str, float]:
            p = cp.Variable(n_p, nonneg=True)
            t = cp.Variable(n_t, nonneg=classical)
            margin = cp.Variable()
            P_mat = cp.reshape(M_P @ p, (N, N), order="C")
            PW_mat = cp.reshape(M_PW @ p, (m, m), order="C")
            D_mat = cp.reshape(M_D @ p, (m, m), order="C")
            T_mat = cp.reshape(M_T @ t, (m, m), order="C")
            cons = [
                p_sz @ p == 1.0 / N,
                R_row @ t == p,
                (1.0 / N) * I_N + (k_val - 1.0) * P_mat - margin * I_N >> 0,
                (1.0 / N) * I_N - P_mat - margin * I_N >> 0,
                D_mat + (k_val - 2.0) * T_mat - margin * I_m >> 0,
                D_mat - T_mat - margin * I_m >> 0,
                (1.0 / N) * I_m - D_mat + (k_val - 2.0) * (PW_mat - T_mat) - margin * I_m >> 0,
                (1.0 / N) * I_m - D_mat - (PW_mat - T_mat) - margin * I_m >> 0,
                margin <= 1.0,
            ]
            pr = cp.Problem(cp.Maximize(margin), cons)
            slv = cp.CLARABEL if (N <= 90 or n_t <= 60) else cp.SCS
            kw = dict(tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7) if slv == cp.CLARABEL else dict(eps=1e-4, max_iters=3000)
            import warnings
            try:
                with warnings.catch_warnings(record=True):
                    warnings.simplefilter("ignore", UserWarning)
                    pr.solve(solver=slv, **kw)
            except cp.SolverError as exc:
                return False, f"solver_error:{exc}", -1.0
            if pr.value is None or pr.status not in ("optimal", "optimal_inaccurate"):
                return False, str(pr.status), -1.0
            mv = float(pr.value)
            return mv >= -1e-6, pr.status, mv

        if check_k_list:
            for kv in check_k_list:
                ok_q, st_q, mv_q = check_k(kv, False)
                npa2_res[f"k_{kv}_qc"] = {"feas": ok_q, "status": st_q, "margin": mv_q}
        # Bisect continuous alpha_qc and alpha_cl!
        def bisect(classical: bool) -> float:
            lo = float(alpha_val) if alpha_val is not None else 2.0
            hi = float(vt) + 1e-4 if vt is not None else lo + 20.0
            ok_hi, _, _ = check_k(hi, classical)
            if ok_hi:
                return hi
            for _ in range(18):
                mid = 0.5 * (lo + hi)
                ok_m, _, _ = check_k(mid, classical)
                if ok_m:
                    lo = mid
                else:
                    hi = mid
                if hi - lo < 1e-3:
                    break
            return 0.5 * (lo + hi)
        if n_t <= 100:
            qc_cont = bisect(False)
            npa2_res["alpha_qc_cont"] = qc_cont
            if alpha_val is not None:
                npa2_res["alpha_qc_int_floor"] = int(math.floor(qc_cont + 1e-3))
        elif vt is not None and alpha_val is not None and not check_k_list:
            k_hi = int(math.floor(vt + 1e-4))
            for kv in range(int(alpha_val) + 1, k_hi + 1):
                ok_q, st_q, mv_q = check_k(float(kv), False)
                npa2_res[f"k_{kv}_qc"] = {"feas": ok_q, "status": st_q, "margin": mv_q}
                if not ok_q:
                    npa2_res["alpha_qc_int_ub"] = kv - 1
                    break

    return {
        "name": name, "N": N, "m": m, "n_p": n_p, "n_t": n_t,
        "alpha": alpha_val, "alpha_opt": alpha_opt,
        "vt": vt, "vtp": vtp,
        "npa2": npa2_res,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def make_c7sq_graph() -> np.ndarray:
    q = 7
    A = np.zeros((49, 49), dtype=np.int8)
    for i in range(49):
        x0, x1 = i // 7, i % 7
        for j in range(49):
            if i == j: continue
            y0, y1 = j // 7, j % 7
            d0 = min((x0 - y0) % 7, (y0 - x0) % 7)
            d1 = min((x1 - y1) % 7, (y1 - x1) % 7)
            if d0 <= 1 and d1 <= 1:
                A[i, j] = 1
    return A


def orbits_c7sq(A: np.ndarray, W: list[int]):
    N = 49; q = 7; m = len(W)
    w_pos = {v: i for i, v in enumerate(W)}
    def c_key(u, v):
        d0 = min(((v // 7) - (u // 7)) % q, ((u // 7) - (v // 7)) % q)
        d1 = min(((v % 7) - (u % 7)) % q, ((u % 7) - (v % 7)) % q)
        return (min(d0, d1), max(d0, d1))
    p_map = {}; p_orbits = []; p_orb_of_w = [-1] * m
    for li, v in enumerate(W):
        k = c_key(0, v)
        if k not in p_map:
            p_map[k] = len(p_orbits); p_orbits.append([])
        oid = p_map[k]; p_orbits[oid].append(li); p_orb_of_w[li] = oid
    n_p = len(p_orbits)
    p_mat_indices = [(np.array([], dtype=int), np.array([], dtype=int)) for _ in range(n_p)]
    rs_l = [[] for _ in range(n_p)]; cs_l = [[] for _ in range(n_p)]
    for u in range(N):
        for v in range(N):
            if u != v and A[u, v] == 0:
                oid = p_map[c_key(u, v)]
                rs_l[oid].append(u); cs_l[oid].append(v)
    p_mat_indices = [(np.array(rs_l[o], dtype=int), np.array(cs_l[o], dtype=int)) for o in range(n_p)]
    # S_3 x D_7 x D_7 wr Z_2 orbits on triples (0, u, v)
    def t_key(u, v):
        def canon(a, b, c):
            # sorted diff pairs up to signs & coord swap
            def dp(x, y):
                return (min(((x // 7) - (y // 7)) % q, ((y // 7) - (x // 7)) % q),
                        min(((x % 7) - (y % 7)) % q, ((y % 7) - (x % 7)) % q))
            p1, p2, p3 = dp(a, b), dp(a, c), dp(b, c)
            s_a = tuple(sorted([p1, p2, p3]))
            s_b = tuple(sorted([(p[1], p[0]) for p in (p1, p2, p3)]))
            return min(s_a, s_b)
        return canon(0, u, v)
    t_map = {}; t_orbits = []
    t_orb_of_pair = {}
    for lu in range(m):
        u = W[lu]
        for lv in range(lu + 1, m):
            v = W[lv]
            if A[u, v] != 0: continue
            k = t_key(u, v)
            if k not in t_map:
                t_map[k] = len(t_orbits); t_orbits.append([])
            oid = t_map[k]
            t_orbits[oid].append((lu, lv)); t_orbits[oid].append((lv, lu))
            t_orb_of_pair[(lu, lv)] = t_orb_of_pair[(lv, lu)] = oid
    n_t = len(t_orbits)
    R_row = np.zeros((n_p, n_t), dtype=np.float64)
    for po, orb in enumerate(p_orbits):
        rep = orb[0]
        for lv in range(m):
            if lv != rep and A[W[rep], W[lv]] == 0:
                R_row[po, t_orb_of_pair[(rep, lv)]] += 1.0
    return p_orbits, p_orb_of_w, t_orbits, t_orb_of_pair, R_row, None, p_mat_indices


def make_fixed_type_c5(counts: tuple[int, ...]) -> tuple[np.ndarray, list[tuple[int, ...]]]:
    letters = []
    for c, cnt in enumerate(counts):
        letters.extend([c] * cnt)
    T = sorted(set(itertools.permutations(letters)))
    N = len(T)
    A = np.zeros((N, N), dtype=np.int8)
    arr = np.array(T, dtype=np.int8)
    for i in range(N):
        diff = (arr[i + 1:] - arr[i]) % 5
        adj = np.all((diff == 0) | (diff == 1) | (diff == 4), axis=1)
        js = np.where(adj)[0] + (i + 1)
        A[i, js] = 1
        A[js, i] = 1
    return A, T


def make_type_orbits_fn(T: list[tuple[int, ...]], counts: tuple[int, ...], build_t: bool = True):
    # Check letter automorphisms of C_5 preserving counts (reflection i -> (-i) % 5, or full D_5 for uniform)
    aut_maps = [lambda c: c]
    if counts[1] == counts[4] and counts[2] == counts[3]:
        aut_maps.append(lambda c: (-c) % 5)
    if len(set(counts)) == 1:
        aut_maps = []
        for s in range(5):
            aut_maps.append(lambda c, s=s: (c + s) % 5)
            aut_maps.append(lambda c, s=s: (s - c) % 5)

    def orbits_fn(A: np.ndarray, W: list[int]):
        N = len(T); m = len(W)
        # S_n x aut_maps orbital key for ordered pair (u, v)
        def p_key(u, v):
            best = None
            for f in aut_maps:
                k = tuple(sorted((f(a), f(b)) for a, b in zip(u, v)))
                if best is None or k < best:
                    best = k
            return best
        p_map = {}; p_orbits = []; p_orb_of_w = [-1] * m
        u0 = T[0]
        for li, vi in enumerate(W):
            k = p_key(u0, T[vi])
            if k not in p_map:
                p_map[k] = len(p_orbits); p_orbits.append([])
            oid = p_map[k]; p_orbits[oid].append(li); p_orb_of_w[li] = oid
        n_p = len(p_orbits)
        rs_l = [[] for _ in range(n_p)]; cs_l = [[] for _ in range(n_p)]
        for u in range(N):
            Tu = T[u]
            for v in range(N):
                if u != v and A[u, v] == 0:
                    oid = p_map[p_key(Tu, T[v])]
                    rs_l[oid].append(u); cs_l[oid].append(v)
        p_mat_indices = [(np.array(rs_l[o], dtype=int), np.array(cs_l[o], dtype=int)) for o in range(n_p)]
        if not build_t:
            return p_orbits, p_orb_of_w, None, None, None, None, p_mat_indices

        # S_n x S_3 x aut_maps orbital key for unordered triple {u0, u, v}!
        def t_key(u, v):
            best = None
            for f in aut_maps:
                a = [f(x) for x in u0]; b = [f(x) for x in u]; c = [f(x) for x in v]
                for perm in ((a, b, c), (a, c, b), (b, a, c), (b, c, a), (c, a, b), (c, b, a)):
                    k = tuple(sorted(zip(perm[0], perm[1], perm[2])))
                    if best is None or k < best:
                        best = k
            return best
        t_map = {}; t_orbits = []; t_orb_of_pair = {}
        for lu in range(m):
            Tu = T[W[lu]]
            for lv in range(lu + 1, m):
                Tv = T[W[lv]]
                if A[W[lu], W[lv]] != 0: continue
                k = t_key(Tu, Tv)
                if k not in t_map:
                    t_map[k] = len(t_orbits); t_orbits.append([])
                oid = t_map[k]
                t_orbits[oid].append((lu, lv)); t_orbits[oid].append((lv, lu))
                t_orb_of_pair[(lu, lv)] = t_orb_of_pair[(lv, lu)] = oid
        n_t = len(t_orbits)
        R_row = np.zeros((n_p, n_t), dtype=np.float64)
        for po, orb in enumerate(p_orbits):
            rep = orb[0]
            for lv in range(m):
                if lv != rep and A[W[rep], W[lv]] == 0:
                    R_row[po, t_orb_of_pair[(rep, lv)]] += 1.0
        return p_orbits, p_orb_of_w, t_orbits, t_orb_of_pair, R_row, None, p_mat_indices
    return orbits_fn


def main() -> None:
    t0 = time.perf_counter()
    # Part 1: TH(C_5bar)-face-constrained P_inf^{stat}(C_5, P*)
    marton = solve_marton_th_c5bar(P_STAR)
    assert abs(marton["lambda"] - 1.2135175175) < 1e-5, f"Wrong lambda: {marton['lambda']}"
    assert abs(marton["lambda"] - 2.0225878459) > 0.5
    p1 = part1_th_face_markov(marton)
    print(f"[Part 1 TH(C_5bar)] lam={marton['lambda']:.10f} (rank_Y={marton['rank_Y']}), r_b0={p1['P_star_r_b0']}, T_id b0_2={p1['T_id_b0_2_viol']:.4f}, b0_2 feas={p1['opt_B0_2_only']['n_feas']}/48, b0_2+3 feas={p1['opt_B0_2_and_3']['n_feas']}/48", flush=True)

    # Part 2: Track W x Exact-Q 3-color tracial NPA-2!
    # 2a. Control: C_7^2 (must refute k = 11!)
    A_c7sq = make_c7sq_graph()
    ctrl_c7 = solve_synchronous_npa2_vt("C_7^2_ctrl", A_c7sq, orbits_c7sq, max_t_orbs=1000,
                                        check_k_list=[10.0, 11.0], do_alpha_milp=True, milp_limit=10.0)
    print(f"[Ctrl C_7^2] alpha={ctrl_c7['alpha']}, vt={ctrl_c7['vt']:.6f}, n_p={ctrl_c7['n_p']}, n_t={ctrl_c7['n_t']}, npa2={ctrl_c7['npa2']}", flush=True)

    # 2b. Fixed-type graphs C_5^n[T_P]
    type_results = []
    for n, counts, build_t, milp_lim in [
        (5, (2, 2, 1, 0, 0), True, 10.0),
        (5, (2, 1, 1, 1, 0), True, 15.0),
        (5, (1, 1, 1, 1, 1), True, 30.0),
        (6, (2, 2, 1, 1, 0), False, 20.0),
        (6, (2, 1, 1, 1, 1), False, 20.0),
    ]:
        P_v = np.array(counts, dtype=np.float64) / float(n)
        mart_P = solve_marton_th_c5bar(P_v)
        mart_pow_n = mart_P["lambda"] ** n
        A_t, T_words = make_fixed_type_c5(counts)
        r = solve_synchronous_npa2_vt(
            f"C5^{n}_T{counts}", A_t, make_type_orbits_fn(T_words, counts, build_t=build_t),
            max_t_orbs=250, check_k_list=None, do_alpha_milp=True, milp_limit=milp_lim,
        )
        r["n_dim"] = n
        r["counts"] = list(counts)
        r["marton_lambda"] = mart_P["lambda"]
        r["marton_pow_n"] = mart_pow_n
        if r["vt"] is not None:
            r["vt_minus_marton_pow_n"] = r["vt"] - mart_pow_n
        type_results.append(r)
        print(f"[{r['name']}] N={r['N']} m={r['m']} n_p={r['n_p']} n_t={r['n_t']} alpha={r['alpha']}(opt={r['alpha_opt']}) vt={r['vt']} vtp={r['vtp']} mart^n={mart_pow_n:.4f} npa2={r['npa2']}", flush=True)

    out = {
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "marton_P_star": {k: marton[k] for k in ["P", "H_P", "lambda", "d_opt", "rank_Y", "rank_Z_dual", "Yw_tw", "Yw_rank_minus_J", "Yw_eigs_minus_J", "ker_err_P_in_Yw"]},
        "part1_th_face_markov": p1,
        "ctrl_C7sq": ctrl_c7,
        "type_results": type_results,
    }
    (HERE / "move37c_trackw_th_face_and_b49_tracial_wick_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 37C complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
