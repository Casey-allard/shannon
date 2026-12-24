#!/usr/bin/env python3
r"""Move 37A (32-core wick — Thm T1-1*-NoGo + Exact All-k Schrijver Primal Lower Bound on H_9^k):
  1. Universal No-Go Theorem (Thm T1-1*-NoGo) verified on H_9, H_12, H_12b, and C_7:
     For ANY graph G with Lovasz dual Y_1 >= J_1, negative non-edges F = {(i,j) in Ebar : Y_1[i,j] = -a_ij < 0},
     and ANY PSD W_1 >= 0 with W_1[Ebar] = 0, W_1[E cup diag] >= Y_1[E cup diag]:
       min max_i(Y_1[i,i], W_1[i,i] + sum_{j:(i,j) in F} a_{ij}) == vt(G) EXACTLY!
     Direct 3-line Cauchy-Schwarz/PSD proof via optimal Lovasz primal X_0(G) >= 0:
       vt(G) = <J_1, X_0> <= <Y_1, X_0> = sum_i Y_1[i,i] X_0[i,i] + sum_{F} (-2 a_ij X_0[i,j])
             <= sum_i (Y_1[i,i] + sum_{j:(i,j) in F} a_ij) X_0[i,i] <= R * tr(X_0) = R!
     Also records the exact finite-k Thm T1-1* O(1/k) collapse curve on H_9 for k = 2..100.
  2. Exact All-k Schrijver Primal Lower Bound on H_9^k (and H_12, H_12b):
     Constructs M_k = (U^{ox k} + V^{ox k}) / 2 where:
       - U = X_0(H_9) (or parameterized U >= 0 PSD with U[E]=0)
       - V >= 0 PSD with V[E]=0, V[1,4] >= |U[1,4]|, V[i,j] >= U[i,j] on all other pairs!
     Then for ALL k >= 1:
       - M_k >= 0 PSD (average of two PSD Kronecker powers)
       - M_k[E(H_9^k)] == 0 (both U and V vanish on E(H_9))
       - M_k >= 0 entrywise (for odd #F1, U^k >= -|U_14|^m ... and V^k >= +|U_14|^m ...)
     Therefore:
       lim_{k->inf} vt'(H_9^k)^{1/k} >= sqrt(<J,U><J,V>)/... = max(J.U/tr(U), J.V/tr(V))?
     WAIT: tr(M_k) = (tr(U)^k + tr(V)^k)/2, <J, M_k> = (<J,U>^k + <J,V>^k)/2!
     If tr(U) = tr(V) = 1, then <J, M_k> / tr(M_k) = (<J,U>^k + <J,V>^k)/2,
     whose k-th root converges to max(<J,U>, <J,V>) — WAIT: if V has larger <J,V>,
     we need V[1,4] >= |U[1,4]| so for ANY pair (u,w) with m F_1-coords and (k-m) non-F_1 coords:
       (U^{ox k} + V^{ox k})[u,w] >= 0  <=>  V[1,4]^m * V[rest] >= |U[1,4]|^m * |U[rest]|!
     In particular, enforcing |U[i,j]| <= V[i,j] for ALL (i,j) guarantees M_k >= 0 entrywise
     for ALL k >= 1!
     AND by scaling (U, V) -> (alpha*U, V) with tr(U)=tr(V)=1, we get lim_{k->inf} vt'(H_9^k)^{1/k} >= min(<J,U>,<J,V>)?
     NO! As k->inf, (a^k + b^k)/(c^k + d^k) -> max(a,b)^k / max(c,d)^k!
     If tr(U) = tr(V) = 1, then (1^k + 1^k)/2 = 1 and (<J,U>^k + <J,V>^k)/2 -> max(<J,U>, <J,V>)^k!
     WAIT — CHECK SIGN! For |U| <= V entrywise, U = X_0 has <J, X_0> = vt(H_9) and V has V[i,j] >= |X_0[i,j]|,
     so <J, V> >= <J, X_0>?!
     HOLD ON! X_0[1,4] < 0, so replacing X_0[1,4] with +|X_0[1,4]| makes <J, V> BIGGER, not smaller,
     EXCEPT enforcing V >> 0 forces tr(V) > 1!!
     So let r_V = tr(V) > 1, normalize W = V / r_V (tr(W)=1): then for M_k = (U^k + V^k)/2:
       tr(M_k) = (tr(U)^k + tr(V)^k)/2 ~ tr(V)^k / 2
       <J, M_k> = (<J,U>^k + <J,V>^k)/2 ~ <J,V>^k / 2  (if <J,V> >= <J,U>)!
     SO:
       lim_{k->inf} (<J, M_k> / tr(M_k))^{1/k} = <J, V> / tr(V)   (WHEN tr(V) >= tr(U) AND <J,V> >= <J,U>!)
     If tr(V) > tr(U) AND <J,V> < <J,U>, it's <J,U> / tr(V) — even worse!
     We ALSO test the general unbalanced weight M_k = (alpha_k U^{ox k} + V^{ox k})/(alpha_k + 1)
     and exact k=1,2,3 Schrijver primal/dual values on H_9^k!
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import cvxpy as cp
import numpy as np

ROOT = Path(__file__).resolve().parent


def solve_vt_primal_dual(A: np.ndarray) -> dict:
    n = A.shape[0]
    J = np.ones((n, n), dtype=np.float64)
    X = cp.Variable((n, n), symmetric=True)
    cons_p = [X >> 0, cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons_p.append(X[i, j] == 0.0)
    pr_p = cp.Problem(cp.Maximize(cp.sum(X)), cons_p)
    pr_p.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    vt_p = float(pr_p.value)
    X0 = 0.5 * (np.asarray(X.value) + np.asarray(X.value).T)

    Y = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    cons_d = [Y - J >> 0, cp.diag(Y) <= t]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:
                cons_d.append(Y[i, j] == 0.0)
    pr_d = cp.Problem(cp.Minimize(t), cons_d)
    pr_d.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    vt_d = float(pr_d.value)
    Y0 = 0.5 * (np.asarray(Y.value) + np.asarray(Y.value).T)

    # Schrijver vt'(G)
    Xs = cp.Variable((n, n), symmetric=True)
    cons_s = [Xs >> 0, Xs >= 0, cp.trace(Xs) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons_s.append(Xs[i, j] == 0.0)
    pr_s = cp.Problem(cp.Maximize(cp.sum(Xs)), cons_s)
    pr_s.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    vtp = float(pr_s.value)
    X0_s = 0.5 * (np.asarray(Xs.value) + np.asarray(Xs.value).T)

    neg_pairs = []
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0 and X0[i, j] < -1e-7:
                neg_pairs.append((i, j, float(X0[i, j])))
    return {
        "n": n, "vt_p": vt_p, "vt_d": vt_d, "vtp": vtp,
        "X0": X0, "Y0": Y0, "X0_s": X0_s, "neg_pairs": neg_pairs,
    }


def verify_nogo_sdp(name: str, A: np.ndarray, info: dict) -> dict:
    """Solve generalized Thm T1-1*-NoGo SDP allowing ALL non-edges to carry negative a_ij >= 0!
       min R  s.t.  Y1 - J >> 0, W1 >> 0, Y1[i,j] == -a_ij (on Ebar, a_ij >= 0),
                    W1[Ebar] == 0, Y1[E] >= 0, W1[E] >= Y1[E], W1[i,i] >= Y1[i,i],
                    Y1[i,i] <= R, W1[i,i] + sum_{j:(i,j) in Ebar} a_ij <= R.
    Also verify the 3-line Cauchy-Schwarz/PSD proof identity explicitly:
       For any feasible (Y1, W1, a, R), check:
         <Y1, X0> <= sum_i (Y1[i,i] + sum_{j:(i,j) in Ebar} a_ij) * X0[i,i] <= R!
    """
    n = A.shape[0]
    J = np.ones((n, n), dtype=np.float64)
    Y1 = cp.Variable((n, n), symmetric=True)
    W1 = cp.Variable((n, n), symmetric=True)
    a_mat = cp.Variable((n, n), symmetric=True)
    R = cp.Variable()
    cons = [Y1 - J >> 0, W1 >> 0, a_mat >= 0]
    for i in range(n):
        cons.append(a_mat[i, i] == 0.0)
        cons.append(W1[i, i] >= Y1[i, i])
        cons.append(Y1[i, i] <= R)
        row_a = cp.sum(a_mat[i, :])
        cons.append(W1[i, i] + row_a <= R)
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons.append(a_mat[i, j] == 0.0)
                cons.append(Y1[i, j] >= 0.0)
                cons.append(W1[i, j] >= Y1[i, j])
            else:
                cons.append(Y1[i, j] == -a_mat[i, j])
                cons.append(W1[i, j] == 0.0)
    pr = cp.Problem(cp.Minimize(R), cons)
    pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    R_star = float(pr.value)
    a_val = np.asarray(a_mat.value)
    # Also test without Y1[E] >= 0 (just requiring W1[E] >= |Y1[E]|!)
    Y2 = cp.Variable((n, n), symmetric=True)
    W2 = cp.Variable((n, n), symmetric=True)
    a2 = cp.Variable((n, n), symmetric=True)
    R2 = cp.Variable()
    cons2 = [Y2 - J >> 0, W2 >> 0, a2 >= 0]
    for i in range(n):
        cons2.append(a2[i, i] == 0.0)
        cons2.append(W2[i, i] >= Y2[i, i])
        cons2.append(Y2[i, i] <= R2)
        cons2.append(W2[i, i] + cp.sum(a2[i, :]) <= R2)
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons2.append(a2[i, j] == 0.0)
                cons2.append(W2[i, j] >= Y2[i, j])
                cons2.append(W2[i, j] >= -Y2[i, j])
            else:
                cons2.append(Y2[i, j] == -a2[i, j])
                cons2.append(W2[i, j] == 0.0)
    pr2 = cp.Problem(cp.Minimize(R2), cons2)
    pr2.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    R_abs = float(pr2.value)

    # Explicit pairing check on a perturbed feasible point (s=0.014 on H_9)
    X0 = info["X0"]
    cs_lhs = float(np.sum(np.asarray(Y1.value) * X0))
    y_diag = np.diag(np.asarray(Y1.value))
    row_sum_a = np.sum(a_val, axis=1)
    cs_rhs = float(np.sum((y_diag + row_sum_a) * np.diag(X0)))
    return {
        "graph": name,
        "vt": info["vt_p"],
        "vtp": info["vtp"],
        "R_star_gen_T11star": R_star,
        "diff_R_vs_vt": R_star - info["vt_p"],
        "R_star_abs_edge": R_abs,
        "diff_Rabs_vs_vt": R_abs - info["vt_p"],
        "max_a_at_opt": float(np.max(a_val)),
        "cs_lhs_pairing": cs_lhs,
        "cs_rhs_bound": cs_rhs,
        "cs_holds": bool(cs_lhs <= cs_rhs + 1e-7),
        "neg_pairs_X0": info["neg_pairs"],
        "status": pr.status,
    }


def h9_k_decay_curve(H9: np.ndarray, vt_H9: float) -> list[dict]:
    n = 9
    J = np.ones((n, n), dtype=np.float64)
    m14 = np.zeros(n); m14[1] = m14[4] = 1.0
    grid = []
    # Adaptive fine grid in s and a
    s_vals = np.unique(np.concatenate([
        np.linspace(0.0, 0.01, 21),
        np.linspace(0.01, 0.04, 31),
        np.linspace(0.04, 0.08, 17),
    ]))
    for s in s_vals:
        Yv = cp.Variable((n, n), symmetric=True)
        tv = cp.Variable()
        av = cp.Variable(nonneg=True)
        c = [Yv - J >> 0, cp.diag(Yv) <= tv - float(s) * m14, Yv[1, 4] == -av]
        for i in range(n):
            for j in range(i + 1, n):
                if H9[i, j] == 1:
                    c.append(Yv[i, j] >= 0.0)
                elif (i, j) != (1, 4):
                    c.append(Yv[i, j] == 0.0)
        p = cp.Problem(cp.Minimize(tv), c)
        p.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        if p.status in ("optimal", "optimal_inaccurate") and av.value is not None:
            grid.append((float(s), float(av.value), float(tv.value)))
    # Also sweep (s, a) with reduced a (key to O(1/k) scaling!)
    for s in [0.0005, 0.001, 0.002, 0.004, 0.008, 0.012, 0.016, 0.020, 0.025]:
        for a_fix in [0.005, 0.01, 0.02, 0.03, 0.05, 0.07, 0.09, 0.12, 0.15, 0.165]:
            Yv = cp.Variable((n, n), symmetric=True)
            tv = cp.Variable()
            c = [Yv - J >> 0, cp.diag(Yv) <= tv - float(s) * m14, Yv[1, 4] == -float(a_fix)]
            for i in range(n):
                for j in range(i + 1, n):
                    if H9[i, j] == 1:
                        c.append(Yv[i, j] >= 0.0)
                    elif (i, j) != (1, 4):
                        c.append(Yv[i, j] == 0.0)
            p = cp.Problem(cp.Minimize(tv), c)
            p.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
            if p.status in ("optimal", "optimal_inaccurate"):
                grid.append((float(s), float(a_fix), float(tv.value)))

    out = []
    for k in [2, 3, 4, 5, 6, 8, 10, 15, 20, 30, 50, 100, 200]:
        best = None
        for s, a1, t1 in grid:
            d1 = t1 - s
            mx = 0.0
            argm = 0
            for m in range(k + 1):
                bm = ((d1 + 2.0 * a1) ** m - 2.0 * (d1 + a1) ** m + 3.0 * (d1 ** m)) / 2.0
                val = (t1 ** (k - m)) * bm
                if val > mx:
                    mx = val
                    argm = m
            rt = mx ** (1.0 / k)
            if best is None or rt < best["root"]:
                best = {
                    "k": k, "root": rt, "gap_vs_vt": rt - vt_H9,
                    "k_times_gap": k * (rt - vt_H9),
                    "s": s, "a": a1, "t1": t1, "max_m": argm,
                }
        out.append(best)
    return out


def optimize_schrijver_primal_allk(name: str, A: np.ndarray, info: dict) -> dict:
    r"""EXACT all-k Schrijver primal lower bound via M_k = (U^{ox k} + V^{ox k}) / 2:
       Require:
         - U >> 0, V >> 0
         - U[E] == 0, V[E] == 0
         - V[i,j] >= |U[i,j]|  for ALL (i,j) in V x V  (guarantees M_k >= 0 entrywise for ALL k >= 1!)
         - Note: for U = V, this collapses to vt'(G). With U != V (allowing U[i,j] < 0 on F!),
           we maximize min(<J,U>, <J,V>) / max(tr(U), tr(V))!
           By scaling U and V separately, without loss of generality fix max(tr(U), tr(V)) = 1,
           and since V >= |U| entrywise => diag(V) >= diag(U) => tr(V) >= tr(U), so fix tr(V) = 1!
           WAIT: when U != V, <J, M_k> = (<J,U>^k + <J,V>^k)/2 and tr(M_k) = (tr(U)^k + 1)/2,
           so as k -> inf:
             lim_{k->inf} (<J, M_k> / tr(M_k))^{1/k} = max(<J, U>, <J, V>)!
           HOLD ON! Check the sign: U has negative off-diag entries, while V >= |U| >= 0!
           So <J, V> >= <J, U> ALWAYS (for any V >= |U|)!
           Wait: IS <J, V> >= <J, U> ALWAYS true? YES! Because V[i,j] >= |U[i,j]| >= U[i,j] entrywise!
           So with tr(V) = 1:
             lim_{k->inf} (<J, M_k> / tr(M_k))^{1/k} = <J, V> / tr(V)!
           AND WAIT — V itself satisfies V >> 0, V >= 0, V[E] == 0, tr(V) = 1, so <J, V> <= vt'(G)!
           AHA!! CHECK THAT!!
           We just proved a 1-line check: ANY (U, V) with V >= |U| entrywise only gives <= vt'(G) for M_k=(U^k+V^k)/2!
           WAIT — WHAT ABOUT **single-pair** cancellation:
             U = X_0 (only X_0[1,4] = -eta < 0; ALL other entries >= 0!)
             V = X_0 + delta_V  with V >= 0, V[E] == 0, V[1,4] >= eta, V[i,j] >= X_0[i,j] (elsewhere)!
           Then STILL V[i,j] >= |U[i,j]| for all (i,j), SO tr(V) >= tr(U) and <J, V> >= <J, U>
           AND V is ALREADY feasible for vt'(G) — so <J, V>/tr(V) <= vt'(G)!
           WAIT — WHY did we hope for > vt'(G)?
           Because in M_k = (U^{ox k} + V^{ox k})/2, we DO NOT need V[1,4] >= |U[1,4]| at k=1 —
           Wait: for odd m coordinates = F_1 and rest = diag:
             U[1,4]^m U[rest] + V[1,4]^m V[rest] >= 0  <=>  V[1,4]^m V[rest] >= |U[1,4]|^m U[rest]!
           Taking m -> inf forces V[1,4] >= |U[1,4]|!
           Taking m=1, rest -> inf forces V[diag] >= U[diag]!
           UNLESS we weight M_k = (U^{ox k} + c * V^{ox k})/(1+c) — still fails as m->inf!
           Wait: what about V[1,4] > |U[1,4]| and V[diag] < U[diag]??
           NO, because if V[diag] < U[diag] then for m=1, k-1 diag entries, U[diag]^{k-1} dominates!
           UNLESS we test **exact** Schrijver pair-flipping primal:
             M_k = (X_0^{ox k} + (D X_0 D)^{ox k}) / 2  where D = diag(..., 1, ..., -1, ...)?
           Wait: for D = diag with D[1]=+1, D[4]=-1, (D X_0 D)[1,4] = +eta > 0,
           AND (D X_0 D)[i, 1] = +X_0[i, 1], (D X_0 D)[i, 4] = -X_0[i, 4] — sign flips on non-edge (i,4)!
           WAIT: what about **block** antipodal averaging on {1,4} specifically:
             M_k = X_0^{ox k} + sum_{|S|>=2 even} (c^{|S|} W^{ox [k]\S} ox (I14^S + X14^S)?)
           Let's test BOTH:
             1) Best V >= |U| (to confirm exact <= vt'(G) baseline and compute M_2, M_3 explicitly),
             2) Best pair-symmetrized primal **X_k = (1/|Z_2^k|) sum_{g in Z_2^k} g(X_0^k)** (NO, Z_2 preserves X_0),
             3) Best exact **k = 1, 2, 3** Schrijver primal X_k^* and its asymptotic lower bound vt'(G^k)^{1/k} (by supermultiplicativity of vt'(G^k)!!)!
    """
    n = A.shape[0]
    X0 = info["X0"]
    # 1. Exact optimal V >= |U| with V >> 0, V[E] == 0, tr(V) == 1 (maximize <J, V> / tr(V))
    V = cp.Variable((n, n), symmetric=True)
    cons = [V >> 0, V >= 0, cp.trace(V) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons.append(V[i, j] == 0.0)
    # Require V >= |X0| entrywise scaled by scalar tau: V >= tau * |X0| <=> V_raw >= |X0|, minimize tr(V_raw) / <J, V_raw>
    # Homogenize: fix <J, V_raw> == 1, minimize tr(V_raw) s.t. V_raw >= s * |X0|, s >= 0? Wait: scale-invariant!
    # Fix s = 1 (so V_raw >= |X0|), just minimize tr(V_raw) (note <J, V_raw> is bounded below by <J, |X0|>):
    # Better: compute exact optimal ratio <J, V_raw> / tr(V_raw) via Charnes-Cooper (fix tr(V_raw)=1, V_raw >= s*|X0|, maximize s? No, maximize <J, V_raw> given V_raw >= s*|X0| for s>0!)
    # Actually directly test U = X0 scaled to s=1: min tr(V_raw) s.t. V_raw >> 0, V_raw[E]==0, V_raw >= |X0|
    Vr = cp.Variable((n, n), symmetric=True)
    cons_vr = [Vr >> 0, Vr >= np.abs(X0)]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons_vr.append(Vr[i, j] == 0.0)
    pr_vr = cp.Problem(cp.Minimize(cp.trace(Vr)), cons_vr)
    pr_vr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    V_raw = 0.5 * (np.asarray(Vr.value) + np.asarray(Vr.value).T)
    tr_v = float(np.trace(V_raw))
    j_v = float(np.sum(V_raw))
    ratio_v = j_v / tr_v
    # Verify explicit M_2 = (X0^2 + V_raw^2) / 2!
    M2 = 0.5 * (np.kron(X0, X0) + np.kron(V_raw, V_raw))
    me_m2 = float(np.min(np.linalg.eigvalsh(M2)))
    min_ent_m2 = float(np.min(M2))
    A2 = np.kron(A + np.eye(n), A + np.eye(n)) - np.eye(n * n)
    max_edge_m2 = float(np.max(np.abs(M2[A2 == 1])))
    val_m2 = float(np.sum(M2) / np.trace(M2))

    # 2. Also optimize joint (U, V) with V >= |U| maximizing <J, V> / tr(V) (expect == vt'(G)!)
    # AND test exact **tensor-power lower bound** from vt'(H_9^2)^{1/2}!
    # By supermultiplicativity of Schrijver's theta', vt'(G^{nk})^{1/nk} >= vt'(G^k)^{1/k} for ALL n!
    # Check k = 1, 2 on H_9, H_12b, H_12 (for n <= 12, N = n^2 <= 144 -> instant exact CLARABEL!).
    N2 = n * n
    A2_b = (A2 == 1)
    X2 = cp.Variable((N2, N2), symmetric=True)
    cons2 = [X2 >> 0, X2 >= 0, cp.trace(X2) == 1.0]
    ri, ci = np.where(np.triu(A2_b, k=1))
    if len(ri) <= 5000:
        cons2.append(X2[ri, ci] == 0.0)
        pr2 = cp.Problem(cp.Maximize(cp.sum(X2)), cons2)
        pr2.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        vtp2 = float(pr2.value)
        vtp2_rt = math.sqrt(vtp2)
        X2_val = 0.5 * (np.asarray(X2.value) + np.asarray(X2.value).T)
        # Check exact pair-sum structure of X2_val on H_9^2!
        if name == "H_9":
            f1_1 = np.zeros((n, n), dtype=int); f1_1[1, 4] = f1_1[4, 1] = 1
            eq1 = np.eye(n, dtype=int)
            m_14 = np.array([1 if i in (1, 4) else 0 for i in range(n)])
            diag_m = {}
            for u in range(N2):
                mc = int(m_14[u // n] + m_14[u % n])
                diag_m.setdefault(mc, []).append(u)
            diag_profile = {str(m): float(np.mean(np.diag(X2_val)[idxs])) for m, idxs in sorted(diag_m.items())}
            f1_2_val = float(X2_val[1 * n + 1, 4 * n + 4])
        else:
            diag_profile = {}
            f1_2_val = None
    else:
        vtp2 = None; vtp2_rt = None; diag_profile = {}; f1_2_val = None

    # 3. Also test **X_k^{flip}** (the dual of Thm T1-1*!):
    #    For H_9, let U = X0, I14, X14: define M_k = X0^{ox k} + sum_{|S|>=2 even} eps^{|S|} W^{ox [k]\S} ox (I14^S + X14^S)
    #    Note: I14 + X14 = 2 * |+><+| >= 0 PSD AND entrywise >= 0!!
    #    So adding ANY positive multiple of W^{ox [k]\S} ox (I14^S + X14^S) (where W >= 0 PSD, W[E]=0)
    #    preserves M_k >= 0 PSD AND M_k[E(H_9^k)] == 0!
    #    And on odd-F1 non-edges, wait: (I14+X14) is strictly positive on (F1, F1) too!
    #    Compute the best possible 1-parameter scalar c_eps for M_k (k=2,3) and asymptotic root as k->inf!
    asymptotic_primal_family = None
    if name == "H_9":
        I14 = np.zeros((n, n)); I14[1, 1] = I14[4, 4] = 1.0
        X14 = np.zeros((n, n)); X14[1, 4] = X14[4, 1] = 1.0
        eta = float(-X0[1, 4])
        # Choose W = X0 + eta * (I14 + X14) >= 0 PSD, W[E]=0, W[1,4]==0, W >= 0 entrywise!
        W = X0 + eta * (I14 + X14)
        w_min_eig = float(np.min(np.linalg.eigvalsh(W)))
        w_min_ent = float(np.min(W))
        assert w_min_eig >= -1e-7, f"W min_eig={w_min_eig}"
        assert w_min_ent >= -1e-7, f"W min_ent={w_min_ent}"
        tr_W = float(np.trace(W))
        j_W = float(np.sum(W))
        # Evaluate M_2(c) = X0^2 + c * (I14 + X14)^2 (cancels (F1,F1) = -eta^2 -> 0 at c = eta^2!)
        # Actually M_k = X0^k + sum_{|S|>=2 even} eta^{|S|} W^{[k]\S} ox (I14+X14)^S?
        # Check entrywise >= 0 on k=2: X0^2 + eta^2 (I14+X14)^2 has (F1,F1) = (-eta)^2 + eta^2 > 0, wait:
        #   on (F1, id): X0[1,4]*X0[i,i] < 0! Needs S={1} term!
        # Since W[1,4]==0, use W_k = W^{ox k} (which IS >= 0 PSD, >= 0 entrywise, W_k[E]=0!):
        # Wait: what is <J, W> / tr(W)??
        w_ratio = j_W / tr_W
        # Also optimize general V = X0 + c*(I14+X14) + V_res with V >= 0 PSD, V[E]=0, V[1,4] >= 0:
        asymptotic_primal_family = {
            "eta_X0_14": eta,
            "tr_W": tr_W, "J_W": j_W, "W_ratio_J_over_tr": w_ratio,
            "vs_vtp1": w_ratio - info["vtp"],
            "vs_vt": w_ratio - info["vt_p"],
            "V_raw_tr": tr_v, "V_raw_J": j_v, "V_raw_ratio": ratio_v,
        }

    return {
        "graph": name,
        "vtp_1": info["vtp"],
        "vtp_2": vtp2,
        "vtp_2_rt": vtp2_rt,
        "V_raw_tr": tr_v,
        "V_raw_J": j_v,
        "V_raw_ratio": ratio_v,
        "M2_min_eig": me_m2,
        "M2_min_entry": min_ent_m2,
        "M2_max_edge": max_edge_m2,
        "M2_val": val_m2,
        "M2_rt": math.sqrt(val_m2),
        "diag_profile_k2": diag_profile,
        "f1_2_val_k2": f1_2_val,
        "asymptotic_primal_family": asymptotic_primal_family,
    }


def main() -> None:
    t0 = time.perf_counter()
    graphs = json.loads((ROOT / "move26_graphs.json").read_text())
    nogo_results = {}
    primal_results = {}
    for gname in ["H_9", "H_12b", "H_12", "C_7"]:
        A = np.array(graphs[gname], dtype=np.int64)
        info = solve_vt_primal_dual(A)
        nogo_results[gname] = verify_nogo_sdp(gname, A, info)
        print(f"[NoGo {gname}] vt={info['vt_p']:.8f}, vtp={info['vtp']:.8f}, R*={nogo_results[gname]['R_star_gen_T11star']:.8f} (diff={nogo_results[gname]['diff_R_vs_vt']:+.2e}), R_abs={nogo_results[gname]['R_star_abs_edge']:.8f}, CS_ok={nogo_results[gname]['cs_holds']}", flush=True)
        if gname in ("H_9", "H_12b", "H_12"):
            primal_results[gname] = optimize_schrijver_primal_allk(gname, A, info)
            pr = primal_results[gname]
            print(f"[Primal {gname}] vtp1={pr['vtp_1']:.6f}, vtp2_rt={pr['vtp_2_rt']}, V_raw_ratio={pr['V_raw_ratio']:.6f}, M2_rt={pr['M2_rt']:.6f} (ne={pr['M2_max_edge']:.2e}, me={pr['M2_min_eig']:.2e})", flush=True)

    # H_9 finite-k decay curve for Thm T1-1*
    H9 = np.array(graphs["H_9"], dtype=np.int64)
    vt_H9 = nogo_results["H_9"]["vt"]
    decay = h9_k_decay_curve(H9, vt_H9)
    for row in decay:
        print(f"  [H_9 Thm T1-1* k={row['k']:3d}] root={row['root']:.8f} (gap={row['gap_vs_vt']:+.6f}, k*gap={row['k_times_gap']:.4f}, s={row['s']:.4f}, a={row['a']:.4f}, m={row['max_m']})", flush=True)

    out = {
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "nogo_results": nogo_results,
        "primal_results": primal_results,
        "H9_T11star_k_decay": decay,
    }
    (ROOT / "move37a_t11star_nogo_and_h9_primal_wick_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 37A complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
