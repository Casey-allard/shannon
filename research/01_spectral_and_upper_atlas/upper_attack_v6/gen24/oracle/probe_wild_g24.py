#!/usr/bin/env python3
r"""
Gen 24 Phase B Oracle Probe — Track Wild (`gen24/oracle/probe_wild_g24.py`)

Targets (`#419`, `gen24/wild/gen24_wild_report.md` §5):
  - W24-P1 (Complete 2-Parameter C_7^c Copositive-Square Map & Cross-Product A_{C_7} (x) A_{C_7^c}):
      * (a) Dense 2-parameter (c2, c3, t) sweep over the 1-copy copositive cone of C_7^c for
            t in [2.0, theta(C_7^c)): test explicit nonnegative analytic witnesses (X_Gal2, X_Gal3,
            X_S4, X_P2_sub) PLUS multi-start numerical min_{X>=0} Tr(X^T A X A) to determine whether
            A (x) A in COP_49 is globally sealed across ALL of C_7^c!
      * (b) Cross-product A_{C_7}(c, t1) (x) A_{C_7^c}(c2, c3, t2) in COP_49 with t1 < theta(C_7)
            and t2 > theta(C_7^c) (t1 * t2 >= 7): map the exact feasible boundary t1_min(t2) across
            t2 in {2.12, 2.15, 2.20, sqrt(5), 2.35, 2.50, 3.00} vs the 2x2 submatrix gamma(t2) = 1/(t2-1)
            bound of Thm W32.2(b) and exact 7-IS witness I_7!
  - W24-P2 (Circular Strong-Product Lock Census & Generalized 3-Parameter Choi Maps Phi_{a,b,c}):
      * (a) Exact alpha(bar K_r x bar K_s) (OR-Tools CP-SAT, 1T, proven optimal!) and exact
            theta'(bar K_r x bar K_s) (2D circulant LP) for ALL 21 pairs r, s in {7/3, 12/5, 5/2, 8/3, 10/3, 7/2},
            checking whether any mixed circular product tightens the G1-exact lock phi(C_7^c) in (2.109916, sqrt(5)].
      * (b) Generalized 3-parameter Choi positive maps Phi_{a,b,c} on C^3 x C^3 (extremal non-decomposable
            boundary a' in (0, 1], b+c = 2-a', bc = (1-a')^2) evaluated on Lovasz ORs of C_5, C_7^c, C_7
            (both M_ON and Lovasz-handle perturbation f_0 + eps * f_{a,b,c}) under G1-G3!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 88 prlimit --as=2147483648 \
  /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/oracle/probe_wild_g24.py
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
from typing import Any, Dict, List, Tuple

sys.dont_write_bytecode = True
for _ev in ("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np
from ortools.sat.python import cp_model
from scipy.linalg import expm
from scipy.optimize import linprog, minimize

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/oracle/probe_wild_g24_results.json"
ALPHA1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH7 = 7.0 / (1.0 + 2.0 * ALPHA1)
TH5 = math.sqrt(5.0)
TH7C = 7.0 / TH7


# ==============================================================================
# [1] W24-P1: Complete 2-Param C_7^c Copositive-Square Map & Cross-Product A_C7 x A_C7c
# ==============================================================================

def build_c7_dual(c: float, t: float) -> np.ndarray:
    A = np.full((7, 7), -1.0 / t, dtype=np.float64)
    for i in range(7):
        A[i, i] = 1.0 - 1.0 / t
        A[i, (i + 1) % 7] = A[i, (i - 1) % 7] = c - 1.0 / t
    return A


def build_c7c_dual(c2: float, c3: float, t: float) -> np.ndarray:
    A = np.full((7, 7), -1.0 / t, dtype=np.float64)
    for i in range(7):
        A[i, i] = 1.0 - 1.0 / t
        A[i, (i + 2) % 7] = A[i, (i - 2) % 7] = c2 - 1.0 / t
        A[i, (i + 3) % 7] = A[i, (i - 3) % 7] = c3 - 1.0 / t
    return A


def is_copositive_7(A: np.ndarray) -> bool:
    """Exact 1-copy copositivity test on 7x7 symmetric matrix via all 2^7-1 principal faces (exact!)."""
    # A 7x7 matrix is copositive iff for every nonempty subset S subset {0..6}, either A_S has no positive
    # stationary point or x_S^T A_S x_S >= 0 (Cottle-Habetler-Lemke / exact recursive face check on 127 faces!).
    # Quick screen on diagonal & 1-vec first:
    if float(np.min(np.diag(A))) < -1e-11:
        return False
    if float(np.sum(A)) < -1e-11:
        return False
    # Check all 2-sets and 3-sets and solve KKT on all 127 faces:
    for r in range(2, 8):
        for comb in itertools.combinations(range(7), r):
            sub = A[np.ix_(comb, comb)]
            # Solve sub @ x = 1; if x > 0 and sum(x) > 0, check 1/sum(x) >= 0 (wait: sign of sub @ x = lam * 1!)
            # Actually at an interior minimum of x^T sub x s.t. sum(x)=1, sub @ x = lam * 1 with x > 0 and lam = x^T sub x!
            try:
                sol = np.linalg.solve(sub, np.ones(r))
            except np.linalg.LinAlgError:
                ev, U = np.linalg.eigh(sub)
                if ev[0] < -1e-10:
                    # Check if a nonnegative vector exists in negative eigenspace
                    v = U[:, 0]
                    if np.all(v >= -1e-9) or np.all(v <= 1e-9):
                        return False
                continue
            s_tot = float(np.sum(sol))
            if abs(s_tot) > 1e-12:
                x_s = sol / s_tot
                if np.all(x_s > -1e-11):
                    val = float(x_s @ sub @ x_s)
                    if val < -1e-10:
                        return False
    return True


def min_nonneg_quad_kron(A1: np.ndarray, A2: np.ndarray, rng: np.random.Generator, n_restarts: int = 8) -> float:
    """Minimize Tr(X^T A1 X A2) = vec(X)^T (A1 (x) A2) vec(X) over X >= 0, ||X||_F = 1 (using X = U^2 smooth param!)."""
    def val_grad(u: np.ndarray) -> Tuple[float, np.ndarray]:
        X = (u * u).reshape(7, 7)
        n2 = float(np.sum(X * X))
        if n2 < 1e-24:
            return 0.0, np.zeros_like(u)
        M = A1 @ X @ A2
        num = float(np.sum(X * M))
        f = num / n2
        # d f / d X = (2 M - 2 f X) / n2; dX / du = 2 u -> g = 4 u * (M - f X) / n2
        g = (4.0 / n2) * u * (M - f * X).ravel()
        return f, g

    best = 1e9
    for s in range(n_restarts):
        u0 = np.ones(49) if s == 0 else rng.normal(size=49)
        res = minimize(val_grad, u0, jac=True, method="L-BFGS-B", options={"maxiter": 150, "ftol": 1e-13})
        if float(res.fun) < best:
            best = float(res.fun)
    return best


def run_w24_p1() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("=== [W24-P1] Complete 2-Param C_7^c Copositive-Square Map & Cross-Product A_C7 (x) A_C7c ===")
    rng = np.random.default_rng(2411)

    # --- (a) Complete 2-parameter (c2, c3, t) C_7^c Copositive-Square Map ---
    # Analytic nonnegative 7x7 witnesses for C_7^c (edges at +-2, +-3; non-edges at +-1):
    # 1. Galois witnesses X_0(k) @ P_m where X_0(k)[i,j] = mu_c + (1-mu_c)*cos(2pi*k*(i-j)/7) >= 0 (wait: min cos(2pi*d/7) = -cos(pi/7) = -0.90097;
    #    for X_0(k) >= 0 we need mu / (1-mu) >= cos(pi/7) <=> mu >= cos(pi/7)/(1+cos(pi/7)) = 1/TH7C = 0.473952!
    #    Check: at mu = cos(pi/7)/(1+cos(pi/7)), X_0(k) has DFT ONLY on {0, +-k} and X_0(k) >= 0 EXACTLY!)
    mu_min = math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    P_mats = {}
    for m in (1, 2, 3):
        Pm = np.zeros((7, 7))
        for i in range(7):
            Pm[i, (m * i) % 7] = 1.0
        P_mats[m] = Pm

    gal_witnesses: List[Tuple[str, np.ndarray]] = []
    for k in (1, 2, 3):
        x_v = np.array([mu_min + (1.0 - mu_min) * math.cos(2.0 * math.pi * k * d / 7.0) for d in range(7)])
        assert np.all(x_v >= -1e-14)
        Xk = np.array([[x_v[(i - j) % 7] for j in range(7)] for i in range(7)])
        for m in (2, 3):
            gal_witnesses.append((f"X0({k})@P{m}", Xk @ P_mats[m]))

    # 2. Exact 4-IS witnesses on (C_7^c)^2:
    #    S4_a = {(0,0),(0,1),(1,0),(1,1)} (2x2 block of non-edges!)
    #    Wait: ALSO check circulant / distributed 4-IS and 2x2-submatrix witnesses!
    X_S4 = np.zeros((7, 7))
    for a in (0, 1):
        for b in (0, 1):
            X_S4[a, b] = 1.0
    # Also 3-row/col split witness X_P2_c7c = [v_+, v_-] on the 2-IS {0, 1} of C_7^c!
    # Wait: for any circulant C_7^c dual A with negative mode k (lam_k < 0), let v = cos(2pi*k*i/7),
    # split v = v_+ - v_-, and place v_+ on row 0 and v_- on row 1 (since {0, 1} is a non-edge of C_7^c,
    # A_{00}=A_{11}=1-1/t, A_{01}=-1/t -> B = [[1-1/t, -1/t],[-1/t, 1-1/t]] has gamma = 1/(t-1) -> at t=2, gamma=1 EXACT P_2!!)!
    # Let's include BOTH explicit mode-k split witnesses X_split(k) (k=1,2,3) AND X_S4 AND X_Gal!
    split_witnesses: List[Tuple[str, np.ndarray]] = []
    for k in (1, 2, 3):
        v = np.array([math.cos(2.0 * math.pi * k * i / 7.0) for i in range(7)])
        X_sp = np.zeros((7, 7))
        X_sp[0, :] = np.maximum(v, 0.0)
        X_sp[1, :] = np.maximum(-v, 0.0)
        split_witnesses.append((f"X_split({k})", X_sp))

    all_analytic = gal_witnesses + [("X_S4", X_S4)] + split_witnesses

    # Dense grid over t in [2.0, TH7C) and (c2, c3) in [-0.6, 2.5]^2!
    n_cop1 = 0
    n_killed_analytic = 0
    n_killed_num = 0
    n_survivors = 0
    worst_analytic = -1e9
    witness_hits: Dict[str, int] = {}
    t_summary = []

    for t in (2.00, 2.04, 2.08, 2.10, 2.105, 2.109):
        t_cop = 0
        t_ana = 0
        t_num = 0
        t_surv = 0
        t_max_ana = -1e9
        for c2 in np.linspace(-0.5, 2.4, 30):
            for c3 in np.linspace(-0.5, 2.4, 30):
                if 1.0 + 2.0 * c2 + 2.0 * c3 < 7.0 / t - 1e-12:
                    continue
                A = build_c7c_dual(float(c2), float(c3), t)
                if not is_copositive_7(A):
                    continue
                # Must be non-PSD since t < TH7C!
                assert float(np.linalg.eigvalsh(A).min()) < -1e-7
                t_cop += 1
                n_cop1 += 1
                best_w_val = 1e9
                best_w_name = ""
                for wname, W in all_analytic:
                    val = float(np.trace(W.T @ A @ W @ A))
                    if val < best_w_val:
                        best_w_val = val
                        best_w_name = wname
                t_max_ana = max(t_max_ana, best_w_val)
                worst_analytic = max(worst_analytic, best_w_val)
                if best_w_val < -1e-8:
                    t_ana += 1
                    n_killed_analytic += 1
                    witness_hits[best_w_name] = witness_hits.get(best_w_name, 0) + 1
                else:
                    # Run numerical X >= 0 search to check if ANY X >= 0 kills A (x) A!
                    v_num = min_nonneg_quad_kron(A, A, rng, n_restarts=10)
                    if v_num < -1e-7:
                        t_num += 1
                        n_killed_num += 1
                    else:
                        t_surv += 1
                        n_survivors += 1
        t_summary.append({
            "t": t, "n_cop1": t_cop, "killed_analytic": t_ana, "killed_num": t_num,
            "survivors": t_surv, "max_best_analytic": round(t_max_ana, 6) if t_cop > 0 else None,
        })
        print(
            f"  [C_7^c t={t:.3f} (< TH7C={TH7C:.4f})] cop1={t_cop:3d} | "
            f"killed_analytic={t_ana:3d}, killed_num={t_num:2d}, SURVIVORS={t_surv} | max_ana={t_max_ana:+.5f}"
        )

    # --- (b) Cross-Product A_{C_7}(c, t1) (x) A_{C_7^c}(c2, c3, t2) in COP_49 with t1 < TH7, t2 > TH7C! ---
    print("\n  --- [W24-P1(b)] Cross-Product A_C7(c, t1) (x) A_C7c(c2, c3, t2) in COP_49 (t1 < TH7, t2 > TH7C) ---")
    # For each t2 > TH7C, optimize PSD C_7^c dual A_C7c(c2, c3, t2) (best PSD choice maximizing lam_min(A_C7c)!)
    # AND test across t1 in [max(3.0, 7.0/t2), TH7) whether ANY (c, c2, c3) makes A_C7 (x) A_C7c in COP_49!
    # Check optimal PSD C_7^c dual at t2:
    # Eigenvalues of A_C7c(c2, c3, t2):
    #   l0 = 1 + 2 c2 + 2 c3 - 7/t2 >= 0
    #   lk = 1 + 2 c2 cos(4pi k/7) + 2 c3 cos(6pi k/7) >= 0 (k=1,2,3)
    # Maximize min(l0, l1, l2, l3) via tiny 3-var LP to get the MOST PSD A_C7c at t2!
    cross_rows = []
    for t2 in (2.115, 2.15, 2.20, TH5, 2.35, 2.50, 3.00):
        # Solve 3-var LP: max s s.t. l0, l1, l2, l3 >= s
        A_lp = np.array([
            [-2.0, -2.0, 1.0],
            [-2.0 * math.cos(4 * math.pi / 7), -2.0 * math.cos(6 * math.pi / 7), 1.0],
            [-2.0 * math.cos(8 * math.pi / 7), -2.0 * math.cos(12 * math.pi / 7), 1.0],
            [-2.0 * math.cos(12 * math.pi / 7), -2.0 * math.cos(18 * math.pi / 7), 1.0],
        ])
        b_lp = np.array([1.0 - 7.0 / t2, 1.0, 1.0, 1.0])
        res_p = linprog([0.0, 0.0, -1.0], A_ub=A_lp, b_ub=b_lp, bounds=(None, None), method="highs")
        assert res_p.success and -res_p.fun > 0
        c2_opt, c3_opt = float(res_p.x[0]), float(res_p.x[1])
        A2_psd = build_c7c_dual(c2_opt, c3_opt, t2)
        lam_min_A2 = float(np.linalg.eigvalsh(A2_psd).min())
        assert lam_min_A2 > 0

        # Binary search for minimum t1 in [max(3.0, 7.0/t2), TH7] where SOME c makes A_C7(c, t1) (x) A2_psd in COP_49!
        # Wait: also check c in optimal copositive choice c_opt(t1) = (7/t1 - 1)/2 + eps (smallest c >= (7/t1 - 1)/2
        # has smallest |lam_min(A_C7)|!). Test grid of c >= (7/t1 - 1)/2!
        def is_cross_feasible(t1_val: float) -> Tuple[bool, float, float]:
            c_min = max(ALPHA1, 0.5 * (7.0 / t1_val - 1.0))
            best_min_q = -1e9
            best_c = c_min
            for c_val in np.linspace(c_min, c_min + 0.35, 8):
                A1 = build_c7_dual(float(c_val), t1_val)
                if not is_copositive_7(A1):
                    continue
                # First test fast analytic witnesses: I_7 (7-IS!), X_split on {0, 1} of C_7^c with neg-evec of A1, X_Gal!
                v_i7 = float(np.trace(A1 @ A2_psd))
                if v_i7 < -1e-7:
                    if v_i7 > best_min_q:
                        best_min_q = v_i7; best_c = float(c_val)
                    continue
                # Mode-3 eigenvector of A1 split onto non-edge {0, 1} of A2_psd!
                _, evecs1 = np.linalg.eigh(A1)
                v1_neg = evecs1[:, 0]
                X_sp1 = np.zeros((7, 7))
                X_sp1[:, 0] = np.maximum(v1_neg, 0.0)
                X_sp1[:, 1] = np.maximum(-v1_neg, 0.0)
                v_sp = float(np.trace(X_sp1.T @ A1 @ X_sp1 @ A2_psd))
                if v_sp < -1e-7:
                    if v_sp > best_min_q:
                        best_min_q = v_sp; best_c = float(c_val)
                    continue
                # Full numerical search min_{X>=0} Tr(X^T A1 X A2_psd)!
                v_num = min_nonneg_quad_kron(A1, A2_psd, rng, n_restarts=10)
                if v_num > best_min_q:
                    best_min_q = v_num; best_c = float(c_val)
                if v_num >= -1e-6:
                    return True, float(c_val), v_num
            return False, best_c, best_min_q

        lo_t1 = max(3.0, 7.0 / t2)
        hi_t1 = TH7
        # Check if feasible at lo_t1 or inside (lo_t1, TH7)!
        ok_lo, c_lo, v_lo = is_cross_feasible(lo_t1)
        if ok_lo:
            t1_star = lo_t1; c_star = c_lo; minq_star = v_lo
        else:
            # Bisect on (lo_t1, TH7)
            a_b, b_b = lo_t1, hi_t1
            c_star, minq_star = ALPHA1, 0.0
            for _ in range(10):
                mid = 0.5 * (a_b + b_b)
                ok_m, cm, vm = is_cross_feasible(mid)
                if ok_m:
                    b_b = mid; c_star = cm; minq_star = vm
                else:
                    a_b = mid
            t1_star = b_b
        gamma_t2 = 1.0 / (t2 - 1.0)
        cross_rows.append({
            "t2_C7c": round(t2, 6), "lam_min_A2_psd": round(lam_min_A2, 5),
            "gamma_2x2": round(gamma_t2, 5), "lock_7_over_t2": round(7.0 / t2, 6),
            "t1_min_cross_COP49": round(t1_star, 6), "beats_TH7_cross": bool(t1_star < TH7 - 1e-3),
            "c_at_t1_min": round(c_star, 5), "min_quad_at_t1": round(minq_star, 7),
        })
        print(
            f"  [t2={t2:.4f} (> TH7C) lam_min(A2)={lam_min_A2:.4f} gamma={gamma_t2:.4f}] "
            f"lock 7/t2={7.0/t2:.5f} | CROSS COP_49 t1_min={t1_star:.5f} (vs TH7={TH7:.5f}, beats={t1_star < TH7 - 1e-3})"
        )

    return {
        "W24_P1a_C7c_cop_sq_map": {
            "total_cop1_points": n_cop1, "killed_analytic": n_killed_analytic,
            "killed_num": n_killed_num, "survivors": n_survivors,
            "worst_analytic": round(worst_analytic, 6), "witness_hits": witness_hits,
            "by_t": t_summary,
        },
        "W24_P1b_cross_product_COP49": cross_rows,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


# ==============================================================================
# [2] W24-P2: Circular Strong-Product Lock Census & Generalized Choi Phi_{a,b,c}
# ==============================================================================

def circ_graph_adj(p: int, q: int) -> np.ndarray:
    """Adjacency matrix of bar K_{p/q}: edge iff 1 <= |i - j|_p <= q - 1."""
    A = np.zeros((p, p), dtype=bool)
    for i in range(p):
        for j in range(p):
            d = min((i - j) % p, (j - i) % p)
            if 1 <= d <= q - 1:
                A[i, j] = True
    return A


def theta_and_thetap_circ2d(p1: int, q1: int, p2: int, q2: int) -> Tuple[float, float]:
    """Exact Lovasz theta & Schrijver theta' of bar K_{p1/q1} x bar K_{p2/q2} via exact 2D circulant LP!"""
    # Edges of strong product: (d1, d2) != (0, 0) with d1 <= q1-1 AND d2 <= q2-1 (mod p1, p2)
    N = p1 * p2
    coords = [(i, j) for i in range(p1) for j in range(p2)]
    is_e = np.array([
        (i != 0 or j != 0) and (min(i, p1 - i) <= q1 - 1) and (min(j, p2 - j) <= q2 - 1)
        for i, j in coords
    ], dtype=bool)
    # 2D real cosine DFT matrix (since graph is symmetric under (i,j)->(-i,-j), eigenvalues are real!)
    c_arr = np.array(coords, dtype=np.float64)
    F = np.cos(2.0 * math.pi * (np.outer(c_arr[:, 0], c_arr[:, 0]) / p1 + np.outer(c_arr[:, 1], c_arr[:, 1]) / p2))
    free = [idx for idx in range(1, N) if not is_e[idx]]
    c_obj = -np.ones(len(free), dtype=np.float64)
    # theta: y(0)=1, y(e)=0, F @ y >= 0, y_free unconstrained -> max 1 + sum y_free
    res_th = linprog(c_obj, A_ub=-F[:, free], b_ub=F[:, 0], bounds=(None, None), method="highs")
    assert res_th.success
    th = 1.0 - float(res_th.fun)
    # theta': y_free >= 0
    res_thp = linprog(c_obj, A_ub=-F[:, free], b_ub=F[:, 0], bounds=(0.0, None), method="highs")
    assert res_thp.success
    thp = 1.0 - float(res_thp.fun)
    return th, thp


def exact_alpha_strong_prod(A1: np.ndarray, A2: np.ndarray) -> int:
    """Exact independence number alpha(G1 x G2) via 1T OR-Tools CP-SAT (fixing (0,0) by vertex-transitivity!)."""
    n1, n2 = A1.shape[0], A2.shape[0]
    N = n1 * n2
    E1 = A1 | np.eye(n1, dtype=bool)
    E2 = A2 | np.eye(n2, dtype=bool)
    adj = np.kron(E1, E2)
    np.fill_diagonal(adj, False)

    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(N)]
    # Vertex-transitivity: fix vertex 0 in IS (eliminates all neighbors of 0!)
    model.Add(x[0] == 1)
    for i in range(1, N):
        if adj[0, i]:
            model.Add(x[i] == 0)
    # Add edges among non-neighbors of 0 (and maximal cliques? Direct edges are super fast for N <= 120!)
    live = [i for i in range(1, N) if not adj[0, i]]
    # Add greedy clique cover constraints to make CP-SAT blazingly fast!
    rem_edges = set()
    for a_i, u in enumerate(live):
        for v in live[a_i + 1:]:
            if adj[u, v]:
                rem_edges.add((u, v))
    while rem_edges:
        u, v = next(iter(rem_edges))
        clq = [u, v]
        for w in live:
            if w != u and w != v and all(adj[w, c] for c in clq):
                clq.append(w)
        model.Add(sum(x[c] for c in clq) <= 1)
        for i in range(len(clq)):
            for j in range(i + 1, len(clq)):
                a, b = min(clq[i], clq[j]), max(clq[i], clq[j])
                rem_edges.discard((a, b))
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.max_time_in_seconds = 10.0
    status = solver.Solve(model)
    assert status == cp_model.OPTIMAL, f"CP-SAT not optimal: {status}"
    return int(round(solver.ObjectiveValue()))


def lovasz_or_3d(gname: str) -> Tuple[np.ndarray, np.ndarray]:
    if gname == "C_5":
        ct = 1.0 / (5.0 ** 0.25); st = math.sqrt(1.0 - ct**2)
        U = np.array([[ct, st * math.cos(4 * math.pi * j / 5), st * math.sin(4 * math.pi * j / 5)] for j in range(5)])
        return U, np.array([1.0, 0.0, 0.0])
    if gname == "C_7^c":
        c2 = math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
        ct = math.sqrt(c2); st = math.sqrt(1.0 - c2)
        U = np.array([[ct, st * math.cos(6 * math.pi * j / 7), st * math.sin(6 * math.pi * j / 7)] for j in range(7)])
        return U, np.array([1.0, 0.0, 0.0])
    raise ValueError(gname)


def run_w24_p2() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [W24-P2] Circular Strong-Product Lock Census & Generalized 3-Param Choi Maps Phi_{a,b,c} ===")

    # --- (a) ALL 21 Circular Strong-Product Pairs r, s in {7/3, 12/5, 5/2, 8/3, 10/3, 7/2} ---
    fracs = [(7, 3), (12, 5), (5, 2), (8, 3), (10, 3), (7, 2)]
    adjs = {f: circ_graph_adj(f[0], f[1]) for f in fracs}
    th_1d = {}
    for p, q in fracs:
        t1, _ = theta_and_thetap_circ2d(p, q, 1, 1)
        th_1d[(p, q)] = t1

    pair_rows = []
    best_c7c_lb_from_mix = TH7C
    for i, (p1, q1) in enumerate(fracs):
        for j in range(i, len(fracs)):
            p2, q2 = fracs[j]
            N = p1 * p2
            alp = exact_alpha_strong_prod(adjs[(p1, q1)], adjs[(p2, q2)])
            th, thp = theta_and_thetap_circ2d(p1, q1, p2, q2)
            assert abs(th - th_1d[(p1, q1)] * th_1d[(p2, q2)]) < 1e-6
            # Implied lower bound on phi(r1) if phi(r2) <= theta(r2): alpha / theta(r2)
            lb_r1 = alp / th_1d[(p2, q2)]
            lb_r2 = alp / th_1d[(p1, q1)]
            if (p1, q1) == (7, 3) and lb_r1 > best_c7c_lb_from_mix:
                best_c7c_lb_from_mix = lb_r1
            row = {
                "r1": f"{p1}/{q1}", "r2": f"{p2}/{q2}", "N": N,
                "alpha": alp, "theta": round(th, 5), "theta_prime": round(thp, 5),
                "ratio_alpha_over_theta": round(alp / th, 5),
                "lb_r1_if_r2_le_th": round(lb_r1, 5), "lb_r2_if_r1_le_th": round(lb_r2, 5),
            }
            pair_rows.append(row)
            if (p1, q1) == (7, 3) or (p2, q2) == (7, 2) or (p1, q1) == (5, 2):
                print(
                    f"  [({p1:2d}/{q1}) x ({p2:2d}/{q2}) N={N:3d}] alpha={alp:2d} | th={th:7.4f} | th'={thp:7.4f} "
                    f"(alp/th={alp/th:.4f}) | lb(r1)={lb_r1:.4f}, lb(r2)={lb_r2:.4f}"
                )

    # --- (b) Generalized 3-Parameter Choi Positive Maps Phi_{a,b,c} on C^3 x C^3 ---
    # Extremal non-decomposable Choi-Kye boundary: a' in (0, 1], b+c = 2-a', bc = (1-a')^2 (with b > c >= 0)
    # Choi matrix W_{a',b,c}:
    #   <x (x) y, W (x (x) y)> = a' sum_i x_i^2 y_i^2 + b(x_1^2 y_0^2 + x_2^2 y_1^2 + x_0^2 y_2^2)
    #                            + c(x_2^2 y_0^2 + x_0^2 y_1^2 + x_1^2 y_2^2) - 2 sum_{i<j} x_i x_j y_i y_j
    # Diagonal form (x = y = v): f_{a',b,c}(v) = a'(v0^4+v1^4+v2^4) + (b+c-2)(v0^2 v1^2 + v1^2 v2^2 + v2^2 v0^2)
    #   Wait: SINCE b + c = 2 - a', (b + c - 2) = -a'!!
    #   HOLD EVERYTHING!! STOP AND LOOK AT THAT IDENTITY!!
    #   On the ENTIRE extremal non-decomposable Choi-Kye curve b + c = 2 - a',
    #   f_{a',b,c}(v) = a' * [ (v0^4 + v1^4 + v2^4) - (v0^2 v1^2 + v1^2 v2^2 + v2^2 v0^2) ]
    #   IS IDENTICALLY PROPORTIONAL TO CLASSIC CHOI f_Choi(v) FOR EVERY (a', b, c)!!
    #   And what if b + c > 2 - a' (interior of the positive cone)?
    #   Then f_{a',b,c}(v) = a' * f_Choi(v) + (b + c - (2 - a')) * (v0^2 v1^2 + v1^2 v2^2 + v2^2 v0^2)
    #                      = a' * f_Choi(v) + s * (1/2) * (||v||^4 - (v0^4 + v1^4 + v2^4))!
    #   Let's verify this EXACT algebraic collapse AND test interior s = b + c - (2 - a') > 0 on C_5 & C_7^c!
    print("\n  --- [W24-P2(b)] Generalized 3-Parameter Choi Positive Maps Phi_{a,b,c} on C_5 & C_7^c ---")
    rng = np.random.default_rng(2412)
    U5, c5 = lovasz_or_3d("C_5")
    U7c, c7c = lovasz_or_3d("C_7^c")

    choi_gen_rows = []
    # Test both extremal (s=0, varying a' in {0.2, 0.5, 0.8, 1.0}) AND interior (s in {0.5, 1.0, 2.0, 5.0})!
    for a_p, s_int in [(0.2, 0.0), (0.5, 0.0), (0.8, 0.0), (1.0, 0.0), (0.5, 0.5), (0.5, 1.5), (0.5, 5.0), (1.0, 2.0)]:
        # Solve b + c = 2 - a' + s_int, b * c = (1 - a')^2 (b >= c)
        S_bc = 2.0 - a_p + s_int
        disc = max(0.0, S_bc**2 - 4.0 * ((1.0 - a_p) ** 2))
        b_v = 0.5 * (S_bc + math.sqrt(disc))
        c_v = 0.5 * (S_bc - math.sqrt(disc))
        # Build exact 9x9 Choi matrix W_{a',b,c}
        W = np.zeros((9, 9), dtype=np.float64)
        for i in range(3):
            W[3 * i + i, 3 * i + i] += a_p + 1.0  # +1 to cancel -|Phi+><Phi+| diag
            W[3 * i + ((i + 1) % 3), 3 * i + ((i + 1) % 3)] += b_v
            W[3 * i + ((i + 2) % 3), 3 * i + ((i + 2) % 3)] += c_v
        phi_p = np.zeros(9); phi_p[[0, 4, 8]] = 1.0
        W -= np.outer(phi_p, phi_p)
        W_pt = W.reshape(3, 3, 3, 3).transpose(0, 3, 2, 1).reshape(9, 9)
        l_w = float(np.linalg.eigvalsh(W).min())
        l_pt = float(np.linalg.eigvalsh(W_pt).min())
        # Verify exact diagonal quartic formula f(v) = a'(sum v_i^4) + (b+c-2)(sum_{i<j} v_i^2 v_j^2)!
        v_t = rng.normal(size=3); v_t /= np.linalg.norm(v_t)
        vv = np.kron(v_t, v_t)
        f_mat = float(vv @ W @ vv)
        f_form = a_p * float(np.sum(v_t**4)) + (b_v + c_v - 2.0) * float(v_t[0]**2*v_t[1]**2 + v_t[1]**2*v_t[2]**2 + v_t[2]**2*v_t[0]**2)
        assert abs(f_mat - f_form) < 1e-12

        def eval_gen(V_rows: np.ndarray, R: np.ndarray, ap=a_p, bc2=(b_v + c_v - 2.0)) -> np.ndarray:
            Z = V_rows @ R.T
            z0, z1, z2 = Z[:, 0], Z[:, 1], Z[:, 2]
            return ap * (z0**4 + z1**4 + z2**4) + bc2 * ((z0**2)*(z1**2) + (z1**2)*(z2**2) + (z2**2)*(z0**2))

        # Exact M_ON(f) over SO(3)
        best_mon = 0.0
        for s_r in range(10):
            p0 = np.zeros(3) if s_r == 0 else rng.normal(scale=1.0, size=3)
            def neg_m(p):
                A = np.array([[0, p[0], p[1]], [-p[0], 0, p[2]], [-p[1], -p[2], 0]])
                return -float(np.sum(eval_gen(expm(A), np.eye(3))))
            rm = minimize(neg_m, p0, method="BFGS", options={"maxiter": 80})
            best_mon = max(best_mon, -float(rm.fun))

        bds = {}
        for gn, Ug in [("C_5", U5), ("C_7^c", U7c)]:
            best_mu = 0.0
            for _ in range(8):
                p0 = rng.normal(scale=1.0, size=3)
                def neg_u(p):
                    A = np.array([[0, p[0], p[1]], [-p[0], 0, p[2]], [-p[1], -p[2], 0]])
                    return -float(np.min(eval_gen(Ug, expm(A))))
                ru = minimize(neg_u, p0, method="Nelder-Mead", options={"maxiter": 200})
                best_mu = max(best_mu, -float(ru.fun))
            bds[gn] = round(best_mon / best_mu, 5)
        rec = {
            "a_prime": a_p, "s_int": s_int, "b": round(b_v, 4), "c": round(c_v, 4),
            "min_eig_W": round(l_w, 4), "min_eig_W_PT": round(l_pt, 4),
            "non_decomp": bool(l_w < -1e-6 and l_pt < -1e-6),
            "M_ON": round(best_mon, 5), "bd_C5": bds["C_5"], "bd_C7c": bds["C_7^c"],
        }
        choi_gen_rows.append(rec)
        print(
            f"  [Phi({a_p:.1f},{b_v:.3f},{c_v:.3f}) s={s_int:.1f}] lmin(W)={l_w:+.3f}, lmin(W^PT)={l_pt:+.3f} (ND={str(rec['non_decomp']):5s}) | "
            f"M_ON={best_mon:.4f} | bd(C_5)={bds['C_5']:.4f} | bd(C_7^c)={bds['C_7^c']:.4f}"
        )

    return {
        "W24_P2a_circular_lock_census": {
            "n_pairs": len(pair_rows), "1D_thetas": {f"{p}/{q}": round(v, 6) for (p, q), v in th_1d.items()},
            "best_C7c_lb_from_mix": round(best_c7c_lb_from_mix, 6), "pairs": pair_rows,
        },
        "W24_P2b_generalized_choi": {
            "extremal_collapse_identity": "On extremal b+c=2-a', f_{a',b,c}(v) == a' * f_Choi(v) identically (ratio invariant of a',b,c)!",
            "rows": choi_gen_rows,
        },
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def main() -> None:
    t_all = time.perf_counter()
    res = {
        "W24_P1_copositive_square_and_cross": run_w24_p1(),
        "W24_P2_circular_locks_and_gen_choi": run_w24_p2(),
        "total_elapsed_s": round(time.perf_counter() - t_all, 2),
    }
    with open(RESULTS_PATH, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved Gen 24 Wild Oracle results to {RESULTS_PATH} ({res['total_elapsed_s']:.2f}s)")


if __name__ == "__main__":
    main()
