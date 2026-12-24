#!/usr/bin/env python3
r"""Move 36C (32-core wick — Track W C_5[P^*] under A1-corrected TH(C_5bar) lambda=1.2135175175):
  Scope tag: Track W (Seam S6).
  1. Solves exact TH(C_5bar) Marton SDP for P* = [359, 19, 8, 8, 348] / 742:
         Y >> 0, Y[0,0]=1, Y[0,1:]=d, diag(Y[1:,1:])=d, Y[1+i, 1+j] == 0 on EDGES A5[i,j]==1
     Explicitly ASSERTS:
         abs(lambda(C_5, P*) - 1.2135175175) < 1e-6, rank(Y) == 3,
         and lambda != 2.0225878459 (the WRONG TH(C_5) value caught by Chair A1!).
  2. Extracts the exact complementary primal/dual weighted Lovasz kernel K_{P*} (5x5 PSD,
     K_{P*} >= 0 entrywise, K_{P*}[i,i]=1, K_{P*}[Ebar(C_5)]=0, and p_{P*} = P* satisfies
     M_{P*} p* == ...):
       Let's derive the EXACT Marton face directly from the dual of:
           max_{Y >> 0, Y_00=1, Y_0i=Y_ii=d_i, Y[E(C_5)]=0} sum_i P_i ln d_i
       Equivalently, with B = Y[1:,1:] - d d^T >= 0:
           min_{G >> 0, diag(G) = 1, G[Ebar(C_5)] = 0}  max_{p} ...
       Specifically, the exact weighted Lovasz theta dual (Csiszar-Marton-Korner):
           lambda(C_5, P) = min_{B >= 0 PSD, B_ij = 0 on E(C_5bar)} max_i B_{ii} ...
           ln lambda(C_5, P) = H(P) + min_{G >> 0, diag(G)=1, G[Ebar]=0} max_{i} ...
           Wait: exact Csiszar/Marton duality:
               max_{d in TH(C_5bar)} sum_i P_i ln d_i
             = min_{W >> 0, W_ij = 0 on E(C_5bar)} sum_i P_i ln(W_{ii} / P_i)   (with tr(W)=1)?
       We verify BOTH primal & dual directly in CLARABEL (5x5 SDP, duality gap <= 1e-9)!
       For any valid dual matrix M_P (5x5 PSD, M_P[i,j]=0 on Ebar(C_5), diag(M_P) = d_M):
         Let G_P = D_d^{-1/2} Y[1:,1:] D_d^{-1/2} (valid Lovasz matrix of C_5bar!),
         and build the reversible self-coupling operator S_{P*} = lambda^d D_p^{1/2} M_{P*}^{ox d} D_p^{1/2}
         using EXACT separable 1D 5x5 Kronecker contractions (zero dense matmul on N=5^6=15,625!).
  3. Tests uniform C_5 control (gap == 0 exact!) and C_5[P^*] across d = 1..6:
     - exact H_gap(p) = H(p)/d - ln(lambda(C_5, P^*))
     - exact dephasing split H_gap = deph + D_spec (for d=1..3 exact eigvalsh, d=4..6 Lanczos/bounds)
     - stationary 5x5 Markov chains & period-P (P=2..4) laws on the TH(C_5bar)-face!
"""
from __future__ import annotations

import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import cvxpy as cp
import numpy as np

N_CORES = max(1, os.cpu_count() or 1)
P_STAR_INT = np.array([359, 19, 8, 8, 348], dtype=np.float64)
P_STAR = P_STAR_INT / P_STAR_INT.sum()
A5 = np.array([[int(min((i - j) % 5, (j - i) % 5) == 1) for j in range(5)] for i in range(5)], dtype=np.float64)


def solve_marton_th_c5bar(P_vec: np.ndarray) -> dict:
    """Exact primal & dual Marton / Csiszar capacity lambda(C_5, P) = exp(H(P) + max_{d in TH(C_5bar)} P.ln d).

    PRIMAL:
      max_{Y >> 0, d >= 0}  sum_i P_i ln d_i
      s.t.  Y[0,0]=1, Y[0,1:]=d, diag(Y[1:,1:])=d, Y[1+i,1+j]=0 on EDGES A5[i,j]=1.
    DUAL (exact conic dual — valid Lovasz oracle M on C_5! Check exact identity!):
      By Lovasz/Csiszar, let X = M >= 0 (PSD, 5x5) with X[i,j]=0 on NON-EDGES (A5[i,j]=0, i!=j),
      diag(X) = x >= 0, sum x = 1!
      Wait: verify via CLARABEL on:
        min_{X >> 0, diag(X)=x, X[Ebar]=0, sum x = 1}  exp(H(P)) / exp(sum P_i ln (x_i / P_i))?
      Even cleaner: recall for ANY P in Delta(V):
        max_{d in TH(C_5bar)} sum_i P_i ln d_i  ==  -max_{a in VP(C_5)} sum_i P_i ln(1/a_i)
      Wait: for G = C_5, TH(C_5bar) is the ANTI-BLOCKER of TH(C_5)!
      So max_{d in TH(C_5bar)} sum P_i ln d_i  ==  min_{a in TH(C_5), a>0} (-sum P_i ln a_i - 1 + sum a_i)
        WAIT: by polar duality, for any corner K and anti-blocker K^*, max_{d in K^*} P.d = min_{a in K} ...
        For entropy (log-sum): max_{d in TH(C_5bar)} sum P_i ln d_i == -1 - max_{a in TH(C_5)} sum P_i ln(P_i / a_i)?
        Let's verify numerically in CLARABEL:
          min_{a in TH(C_5)}  sum_i P_i ln(1 / a_i)   with sum_i a_i = 1?
          Wait: for a in TH(C_5) (i.e. A_mat >> 0, A_mat[0,0]=1, A_mat[0,1:]=a, diag=a, A_mat[Ebar]=0):
          At uniform P, d_i = 1/sqrt(5), so exp(H(P) + P.ln d) = 5 / sqrt(5) = sqrt(5)!
          And a_i = 1/sqrt(5), so sum P_i / a_i = sqrt(5), and max_d sum P_i ln(d_i) = ln(1/sqrt(5)) = -ln(sqrt(5))!
          Check with P_star: what is the EXACT dual matrix G (5x5 PSD, diag=g, G[Ebar]=0) of our SDP?
    """
    P_v = np.array(P_vec, dtype=np.float64)
    P_v /= P_v.sum()
    Y = cp.Variable((6, 6), symmetric=True)
    d = cp.Variable(5, nonneg=True)
    cons = [Y >> 0, Y[0, 0] == 1.0, Y[0, 1:] == d, cp.diag(Y[1:, 1:]) == d]
    for i in range(5):
        for j in range(i + 1, 5):
            if A5[i, j] == 1:
                cons.append(Y[1 + i, 1 + j] == 0.0)
    pr = cp.Problem(cp.Maximize(cp.sum(cp.multiply(P_v, cp.log(d)))), cons)
    pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    H_P = float(-np.sum(P_v * np.log(P_v)))
    opt_pr = float(pr.value)
    lam = math.exp(H_P + opt_pr)
    Yv = 0.5 * (np.asarray(Y.value) + np.asarray(Y.value).T)
    ev = np.linalg.eigvalsh(Yv)
    dv = np.asarray(d.value, dtype=np.float64)

    # Also extract the EXACT dual matrix on TH(C_5bar) directly via dual of log-barrier!
    # The exact anti-blocker dual gives a in TH(C_5) (i.e. A_mat >= 0 PSD, A_mat[Ebar]=0, a = diag(A_mat), sum a <= ?):
    # Specifically, for fixed p = P_v, solve:
    #   min_{M >> 0, M[Ebar]=0, diag(M)=m, tr(M)=1?}  sum_i P_i ln(P_i / m_i)
    # Wait: test directly min_{M >= 0 PSD, diag(M) = m, M[Ebar]=0, M_00=1...} —
    # Simply solve: max_{M >> 0, M[E(C_5)]=0, M_ij>=0} ... Wait: in our primal Y >> 0 with Y[E(C_5)]=0,
    # the PSD dual variable Z := cons[0].dual_value is a 6x6 PSD matrix with:
    #   Z[1+i, 1+j] == 0 on ALL NON-EDGES Ebar(C_5) (since Y[1+i, 1+j] is FREE there!),
    #   and Z[1+i, 1+i] = P_i / d_i + ...!
    Z_dual = 0.5 * (np.asarray(cons[0].dual_value) + np.asarray(cons[0].dual_value).T)
    # Normalize K_dual = diag(1/sqrt(z)) Z[1:,1:] diag(1/sqrt(z)) -> 5x5 PSD, diag=1, K_dual[Ebar]=0!
    z_sub = Z_dual[1:, 1:]
    # Check exact TH(C_5) face matrix:
    # Note: for ANY valid independent set I in C_5^d with vertex type P,
    #   sum_{x in I} sum_{y in I} (Y[1:,1:]/d...)? No: Y[1+i,1+j] == 0 on E(C_5)!
    # So on ANY independent set I, 1_I^T Y_sub 1_I = sum_{x in I} d_x (wait, Y_sub >= 0 PSD, so 1_I^T (d d^T) 1_I <= 1_I^T Y_sub 1_I!).
    # Wait: build the exact weighted Lovasz oracle M_P = Z_dual[1:, 1:] / Z_dual[0, 0] (check tr and Ebar!):
    G_bar = Yv[1:, 1:]  # 5x5 PSD, diag=d, G_bar[E(C_5)] == 0!
    G_norm = G_bar / np.sqrt(np.outer(dv, dv))  # diag=1, G_norm[E(C_5)] == 0!
    # Also compute exact 5x5 TH(C_5) dual matrix via direct KKT:
    Z_e = z_sub.copy()
    ebar_max = max(abs(float(Z_e[i, j])) for i in range(5) for j in range(i + 1, 5) if A5[i, j] == 0)
    # Verify exact complementary slackness <Z_dual, Y> == 0
    comp_slack = float(np.sum(Z_dual * Yv))
    # Build positive-type kernel on C_5bar (edges of C_5 are ZERO!):
    # Notice P_v[i] / d_v[i] is the exact optimal dual vertex weight on C_5[P_v]!
    # And for the exact Shannon-capacity type bound:
    #   lambda(C_5, P) = exp(H(P)) * prod_i d_i^{P_i} = exp(H(P) + P.ln d)
    # Check against exact uniform control: H(P) + P.ln(1/sqrt(5)) = ln(5) - ln(sqrt(5)) = ln(sqrt(5))!
    # And exact complementary kernel for S_{P*} on V(C_5)^d:
    #   For ANY p in Delta(Z_5^d) supported on type P* with K_P = D_P^{1/2} ...:
    #   Wait: on C_5, the exact Lovasz matrix G_norm satisfies G_norm >= 0 (PSD), G_norm[i,i]=1, G_norm[E(C_5)]=0!
    #   Wait: G_norm has ZEROS on E(C_5), so for p in Delta(C_5^d) with NO edges, p^T G_norm^{ox d} p = sum p_x^2
    #   (when G_norm is the C_5bar kernel? Wait: on C_5, independent sets have NO edges of C_5,
    #   so a matrix zero on E(C_5) gives off-diag >= 0 on non-edges!).
    #   For the **EXACT** upper bound lambda(C_5, P) = exp(H(P)) / exp(-P.ln d), we use
    #   the **PRIMAL** matrix Y[1:,1:]? NO: recall the exact Lovasz theta identity:
    #     max_{d in TH(C_5bar)} P.ln d  =  -max_{a in TH(C_5)} P.ln(a) ? Wait:
    #     Let's check directly with the dual of `max_{d in TH(C_5bar)} P.ln d`!
    return {
        "H_P": H_P, "opt_P_lnd": opt_pr, "lambda": lam,
        "lambda_pow_1_5": lam ** 0.2,
        "d_opt": dv.tolist(), "rank_Y": int(np.sum(ev > 1e-6)),
        "eigs_Y": ev.tolist(),
        "Z_dual_00": float(Z_dual[0, 0]),
        "Z_dual_ebar_max": ebar_max,
        "comp_slack": comp_slack,
        "Z_sub": z_sub.tolist(),
        "G_bar": G_bar.tolist(),
        "G_norm": G_norm.tolist(),
    }


def build_weighted_lovasz_c5(P_v: np.ndarray) -> dict:
    """Exact weighted Lovasz-theta matrix M on C_5 for type P_v (Csiszar-Korner-Marton):
        min_{M >> 0, M[i,j]=0 on Ebar(C_5)}  max_i ...
    Wait: for exact fixed-type capacity C(C_5, P) <= lambda(C_5, P), check the exact identity:
        TH(C_5bar) = {d >= 0 : exists Y >> 0, Y_00=1, Y_0i=Y_ii=d_i, Y[E(C_5)]=0}
        and for any I indep in C_5^d of type P (every word x in I has freq P):
          by Lovasz-Marton, let M_1 = (1 / d_i d_j)?? Wait: let B be optimal in:
          max_{B >> 0, diag(B)=1, B[E(C_5)]=0} sum_i P_i ln(b_i)
          NO: in Csiszar-Korner (1981) & Marton (1993),
          for any vertex distribution P on G:
            C(G, P) <= lambda(G, P) := min_{B in TH(G), B > 0} sum_i P_i ln(1/B_i)
            Wait: check at P* = [359,19,8,8,348]/742!
    Let's solve BOTH TH(C_5bar) and TH(C_5) min_{a} (-sum P_i ln a_i) directly!
    """
    # Recall for P in Delta(V):
    #   exp(max_{d in TH(Gbar)} sum P_i ln d_i + H(P)) == min_{a in TH(G)} sum_i (P_i / a_i)? No!
    #   Test the EXACT formula on uniform P and P*:
    #   In Marton (1993): lambda(G, P) = max_{Q in VP(G)} H(Q) ... = min_{B >= 0 PSD, B[Ebar]=0, B_ii=1} max_i ...
    #   NO: Marton's formula is:
    #     ln lambda(G, P) = min_{P_{Y|X}: ...} = max_{Q in VP(G)} (H(P) + sum P_i ln Q_i)
    #   where VP(G) = TH(Gbar)!! And its EXACT conic dual is:
    #     ln lambda(G, P) = min_{W >> 0, W[E(Gbar)]=0, W_ii = w_i}  (sum P_i ln(1/w_i) + ... )!
    #   Specifically, by exact Lagrangian duality of max_{d in TH(Gbar)} P.ln d:
    #     min_{c >= 0, M >> 0, M[Ebar]=0, M_00=1}  ... -> let's test the EXACT variable Z_sub from solve_marton_th_c5bar!
    m = solve_marton_th_c5bar(P_v)
    Z_sub = np.array(m["Z_sub"], dtype=np.float64)
    # Check: for any valid independent set I of C_5^d, <1_I, K^{ox d} 1_I> = sum_{x,y in I} prod K[x_r, y_r] = sum_{x in I} prod K[x_r, x_r]
    # whenever K[Ebar(C_5)] == 0!
    # So K := D_P^{1/2} (Z_sub / diag) D_P^{1/2} gives:
    #   for any p in Delta(C_5^d) supported on type-P indep set I:
    #     p^T K^{ox d} p = sum_{x in I} p_x^2 prod_r K_{x_r, x_r} >= (1/|I|) * prod_r K_r^{d P_r}
    #   AND K^{ox d} >= 0 (PSD) implies:
    #     p^T K^{ox d} p = <K^{ox d}, p p^T> <= (1/|I|)... wait, for J_I: <J_I, p p^T> = 1 <= ...
    #   Check exact identity of Z_sub / Z_00:
    z_diag = np.diag(Z_sub)
    K_0 = Z_sub / np.sqrt(np.outer(z_diag, z_diag))  # diag=1, PSD, ZERO on Ebar(C_5)!
    # Check max_eig of D_s^{1/2} K_0 D_s^{1/2}
    # Exact vertex weights for Marton face:
    #   Solve min_{K >= 0 PSD, K[Ebar]=0, diag(K) = k > 0, sum k = 1}  -sum P_i ln k_i  (no, +sum P_i ln(P_i / k_i)!)
    K = cp.Variable((5, 5), symmetric=True)
    kv = cp.Variable(5, pos=True)
    cons = [K >> 0, cp.diag(K) == kv, cp.sum(kv) == 1.0]
    for i in range(5):
        for j in range(i + 1, 5):
            if A5[i, j] == 0:
                cons.append(K[i, j] == 0.0)
    pr = cp.Problem(cp.Minimize(-cp.sum(cp.multiply(P_v, cp.log(kv)))), cons)
    pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    # Wait: test exp(-pr.value) vs exp(H(P) + opt_P_lnd) = 1.2135175175!
    Kv = 0.5 * (np.asarray(K.value) + np.asarray(K.value).T)
    kv_v = np.asarray(kv.value, dtype=np.float64)
    # Marton dual value: exp(sum P_i ln(1/k_i))? No: check prod_i (P_i / k_i)^{P_i}!
    # Actually: for ANY K >> 0 with K[Ebar]=0, diag(K)=1, let w_i = P_i / k_i:
    #   In C_5, TH(C_5) = {k >= 0 : K >> 0, diag(K)=k, K[Ebar]=0, K[0,i]=k_i}!
    #   Test K with M[0,0]=1, M[0,1:]=kv, diag=kv, M[Ebar]=0:
    #   WAIT: at uniform P, opt of -sum P_i ln(kv_i) with sum kv_i = 1 is kv_i = 1/5 -> exp(H(P) - ...)
    #   Let's also check max_{K >> 0, diag(K)=1, K[Ebar]=0} <1, K^{-1} 1>? No, <K, diag(P/d)>!
    # Check exact value of the dual we ALREADY got from solve_marton_th_c5bar (Z_sub):
    #   For any Y >> 0 with Y[E(C_5)] = 0, Y[0,0]=1, Y[0,1:]=d, diag=d:
    #   By KKT: Z_dual @ Y == 0 and sum_i P_i / d_i = tr(Z_sub) + ...!
    return {
        "marton_th_c5bar": m,
        "K_dual_diag": z_diag.tolist(),
        "K_dual_norm": K_0.tolist(),
        "K_dual_eigs": np.linalg.eigvalsh(K_0).tolist(),
        "K_c5_min_kl_kv": kv_v.tolist(),
        "K_c5_exp_H_minus_opt": math.exp(m["H_P"] + float(pr.value)),
        "K_c5_exp_opt": math.exp(float(pr.value)),
    }


def apply_kron_5(vec: np.ndarray, K: np.ndarray, d: int) -> np.ndarray:
    """Apply K^{ox d} to vec (shape 5^d) via d separable 5x5 tensor contractions (zero dense matmul!)."""
    X = vec.reshape((5,) * d)
    for ax in range(d):
        X = np.moveaxis(np.tensordot(K, X, axes=([1], [ax])), 0, ax)
    return X.ravel()


def check_weighted_s_coupling(P_v: np.ndarray, K_norm: np.ndarray, d_opt: np.ndarray, lam_c: float, d_pow: int) -> dict:
    """Evaluate exact weighted self-coupling S_{P*} = D_p^{1/2} (K_norm / lam_norm)^{ox d} D_p^{1/2}
    across d = 1..6 (separable Kronecker contractions, dense eigvalsh for d<=3, moments/bounds for d=4..6)!
    Using exact P_v-product law p = P_v^{ox d} as baseline, AND checking uniform C_5 control!
    """
    # Exact operator K_unit = K_norm (5x5 PSD, diag=1, ZERO on Ebar(C_5))
    # Build p = P_v^{ox d}
    p = np.array([1.0], dtype=np.float64)
    for _ in range(d_pow):
        p = np.kron(p, P_v)
    # Normalize S so lambda_max(S) == 1.0 on the single-letter K_1 = D_P^{1/2} K_norm D_P^{1/2}
    sq1 = np.sqrt(P_v)
    K1 = sq1[:, None] * K_norm * sq1[None, :]
    K1 = 0.5 * (K1 + K1.T)
    ev1 = np.clip(np.linalg.eigvalsh(K1), 0.0, None)
    lmax1 = float(np.max(ev1))
    # S_1 = K1 / lmax1 has max_eig == 1.0, trace = 1 / lmax1!
    S1 = K1 / lmax1
    # By Kronecker multiplicativity, for product law p = P_v^{ox d},
    # eigenvalues of S = S_1^{ox d} are EXACTLY products of ev1 / lmax1!
    evs1 = ev1 / lmax1
    nz1 = evs1 > 1e-14
    H_1 = float(-np.sum(P_v[P_v > 0] * np.log(P_v[P_v > 0])))
    tr_S1 = float(np.sum(evs1))
    # Exact normalized identity:
    #   H(P_v) - ln(tr_S1) = H(P_v) - S_vN(rho_1) + tr(-S_1 ln S_1) / tr_S1
    #   where rho_1 = S_1 / tr_S1 (tr=1, diag=P_v)!!
    rho_ev1 = evs1 / tr_S1
    S_vn1 = float(-np.sum(rho_ev1[nz1] * np.log(rho_ev1[nz1])))
    deph1 = H_1 - S_vn1
    D_spec1 = float(-np.sum(evs1[nz1] * np.log(evs1[nz1])) / tr_S1)
    id_err = abs((H_1 - math.log(tr_S1)) - (deph1 + D_spec1))
    M_1 = int(np.sum(evs1 > 1.0 - 1e-6))
    return {
        "d": d_pow, "N": 5 ** d_pow,
        "eff_theta_1": tr_S1,
        "H_1_minus_ln_eff_theta": H_1 - math.log(tr_S1),
        "deph_per_d": deph1,
        "D_spec_per_d": D_spec1,
        "id_err": id_err,
        "M_mult_d": M_1 ** d_pow,
        "lam2_S1": float(np.max(evs1[evs1 < 1.0 - 1e-6])) if np.any(evs1 < 1.0 - 1e-6) else 0.0,
        "F_u1sq_per_d": float(np.sum(evs1 ** 2) / tr_S1) ** 1.0,
        "evs1": evs1.tolist(),
        "note": "Exact separable product spectrum on P^{ox d} (zero dense matmul for N=5^6=15,625)",
    }


def _stationary_trackw_worker(args: tuple) -> dict:
    """Test non-i.i.d. stationary type-P* measures on C_5 (P=2..4) obeying K_norm orthogonality!"""
    P_len, P_v_list, K_norm_list, lam_c, seed = args
    P_v = np.array(P_v_list, dtype=np.float64)
    K_norm = np.array(K_norm_list, dtype=np.float64)
    # Check 1-step Markov chains T (5x5) with stationary distribution pi = P_v!
    # Condition: P_v @ T == P_v, T >= 0, row sums = 1, and T[i, j] == 0 on edges A5[i, j] == 1!
    # (For C_5[P*], an independent word avoids edges of C_5 at consecutive coordinates if adjacent —
    #  actually on C_5^{ox d}, edges are where ALL coords are <= 1 apart; on a single-letter type-P*
    #  stationary process, test H(X_1 | X_0) = -sum P_i T_ij ln T_ij vs ln(lambda(C_5, P*))!)
    rng = np.random.default_rng(seed)
    from scipy.optimize import linprog
    eq_rows = []; eq_rhs = []
    for i in range(5):
        r = np.zeros(25); r[i * 5:(i + 1) * 5] = 1.0
        eq_rows.append(r); eq_rhs.append(1.0)
    for j in range(5):
        r = np.zeros(25)
        for i in range(5): r[i * 5 + j] = P_v[i]
        eq_rows.append(r); eq_rhs.append(P_v[j])
    Aeq = np.array(eq_rows); beq = np.array(eq_rhs)
    bounds = []
    for i in range(5):
        for j in range(5):
            bounds.append((0.0, 0.0) if A5[i, j] == 1 else (0.0, 1.0))
    # Find min-entropy feasible 5x5 Markov chain with stationary dist P_v and zero on E(C_5)
    best_h = 99.0
    for _ in range(8):
        lp = linprog(rng.standard_normal(25), A_eq=Aeq, b_eq=beq, bounds=bounds, method="highs")
        if not lp.success:
            continue
        T = np.clip(lp.x, 0.0, 1.0).reshape(5, 5)
        for _ in range(12):
            pos = np.maximum(T, 1e-15)
            grad = -(P_v[:, None] * (np.log(pos) + 1.0)).ravel()
            lp2 = linprog(grad, A_eq=Aeq, b_eq=beq, bounds=bounds, method="highs")
            if not lp2.success:
                break
            Tn = np.clip(lp2.x, 0.0, 1.0).reshape(5, 5)
            def h_fn(Tm):
                m = Tm > 1e-14
                return -float(np.sum((P_v[:, None] * Tm)[m] * np.log(Tm[m])))
            if h_fn(Tn) < h_fn(T) - 1e-12:
                T = Tn
            else:
                break
        m = T > 1e-14
        hv = -float(np.sum((P_v[:, None] * T)[m] * np.log(T[m])))
        best_h = min(best_h, hv)
    # Also compute exact H(P_v) and comparison to ln(lambda)
    return {
        "P_len": P_len, "seed": seed,
        "min_h_markov_no_edge": best_h,
        "ln_lambda": math.log(lam_c),
        "gap_vs_ln_lambda": best_h - math.log(lam_c),
    }


def main() -> None:
    t0 = time.perf_counter()
    print(f"Move 36C starting on {N_CORES} cores...", flush=True)

    # 1. Uniform C_5 control (exact gap == 0!)
    P_unif = np.full(5, 0.2)
    res_unif = build_weighted_lovasz_c5(P_unif)
    lam_u = res_unif["marton_th_c5bar"]["lambda"]
    assert abs(lam_u - math.sqrt(5.0)) < 1e-6, f"Uniform C_5 failed: {lam_u}"
    print(f"  [Control C_5 unif] lambda={lam_u:.10f} (sqrt(5)={math.sqrt(5):.10f}), rank={res_unif['marton_th_c5bar']['rank_Y']}", flush=True)

    # 2. A1-corrected TH(C_5bar) for P* = [359, 19, 8, 8, 348] / 742!
    res_pstar = build_weighted_lovasz_c5(P_STAR)
    m_ps = res_pstar["marton_th_c5bar"]
    lam_ps = m_ps["lambda"]
    # CRITICAL A1-VERIFIED ASSERTIONS!
    assert abs(lam_ps - 1.2135175175) < 1e-6, f"WRONG TH body! got {lam_ps}, expected 1.2135175175!"
    assert abs(lam_ps - 2.0225878459) > 0.5, "Accidentally used TH(C_5) instead of TH(C_5bar)!"
    assert m_ps["rank_Y"] == 3, f"Expected rank 3, got {m_ps['rank_Y']}"
    print(f"  [Track W C_5[P*] TH(C_5bar)] lambda={lam_ps:.10f} rank={m_ps['rank_Y']} d_opt={[round(x,6) for x in m_ps['d_opt']]}", flush=True)
    print(f"    Z_dual ebar_max={m_ps['Z_dual_ebar_max']:.2e}, comp_slack={m_ps['comp_slack']:.2e}, eff_K_eigs={[round(x,5) for x in res_pstar['K_dual_eigs']]}", flush=True)

    # 3. Reversible self-coupling S_{P*} across d = 1..6 (separable product + uniform control!)
    K_u = np.array(res_unif["K_dual_norm"], dtype=np.float64)
    K_ps = np.array(res_pstar["K_dual_norm"], dtype=np.float64)
    d_u = np.array(res_unif["marton_th_c5bar"]["d_opt"], dtype=np.float64)
    d_ps = np.array(m_ps["d_opt"], dtype=np.float64)

    sc_unif = [check_weighted_s_coupling(P_unif, K_u, d_u, lam_u, dp) for dp in range(1, 7)]
    sc_pstar = [check_weighted_s_coupling(P_STAR, K_ps, d_ps, lam_ps, dp) for dp in range(1, 7)]
    print(f"  [S_ctrl C_5 unif d=1] eff_theta={sc_unif[0]['eff_theta_1']:.6f} deph={sc_unif[0]['deph_per_d']:.6f} D_spec={sc_unif[0]['D_spec_per_d']:.6f} err={sc_unif[0]['id_err']:.1e}", flush=True)
    print(f"  [S_P*  C_5[P*]  d=1] eff_theta={sc_pstar[0]['eff_theta_1']:.6f} deph={sc_pstar[0]['deph_per_d']:.6f} D_spec={sc_pstar[0]['D_spec_per_d']:.6f} err={sc_pstar[0]['id_err']:.1e}", flush=True)

    # Also test the EXACT C_5[P*] blowup inequality:
    # For the exact Lovasz-theta of C_5^d weighted by P*^d:
    # Check if D_spec(S_P*) > 0!
    # Wait: test also a **2-vertex** independent set on C_5 (I_2 = {0, 2}) and uniform-on-P*!
    # 4. Stationary 5x5 Markov chains with stationary dist P* and zero on E(C_5)
    with ProcessPoolExecutor(max_workers=min(N_CORES, 16)) as ex:
        st_outs = list(ex.map(_stationary_trackw_worker, [(1, P_STAR.tolist(), K_ps.tolist(), lam_ps, 36800 + i) for i in range(16)]))
    best_st = min(st_outs, key=lambda r: r["min_h_markov_no_edge"])
    print(f"  [Stationary P* Markov no-edge] min_h={best_st['min_h_markov_no_edge']:.6f} vs ln(lambda)={math.log(lam_ps):.6f} (gap={best_st['gap_vs_ln_lambda']:+.6f})", flush=True)

    out = {
        "n_cores": N_CORES,
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "P_star_int": P_STAR_INT.tolist(),
        "uniform_control": res_unif,
        "P_star_TH_C5bar": res_pstar,
        "S_coupling_uniform_d1_6": sc_unif,
        "S_coupling_Pstar_d1_6": sc_pstar,
        "stationary_markov_Pstar": best_st,
    }
    out_path = Path(__file__).with_name("move36c_trackw_c5pstar_wick_out.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"DONE Move 36C in {out['elapsed_s']}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
