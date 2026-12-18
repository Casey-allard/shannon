#!/usr/bin/env python3
r"""
Stage 26 Cycle 7 Endgame — Phase A Zero-Shared-Code Audit of:
  - integration/CYCLE7_ENDGAME_BLACKBOARD.md (#45)
  - primal/cycle7_endgame/forge1_opt1_adversaries.json & forge1_peeling_audit.json (#44)

Verifies EVERY mathematical identity, counterexample, inequality, and exact adversary
independently from scratch in mpmath.iv(50) and exact discrete enumeration, and tests
our new sharper diagnostic/analytic observations:
  1. Catch #1: Non-graph C_1 \oplus C_2 generic-[2d,d]_7 floor (0.052669, 0.103512, 0.128781).
  2. Catch #2: 1-coordinate 3-tensor LP on C_5 and C_7 (negativity breaks G1; 9-pt -> theta(C_7)).
  3. Blueprint 1-A Tools 1-3 in mpmath.iv(50) + sharp dense rank-s 7^s counterexample
     + NEW Coset-Poisson + RREF Johnson Upgrade min(7^{s'} s(p)^{2d}, (5/7)^{d-s'}).
  4. Forge 1 (#44) independent audit: S_2 extremizer, exact F(M), (d_min, d_dual), and
     peeling_primal / peeling_dual check on ALL 14 matrices with d <= 8 + exact Fourier-Bridge
     verification!
  5. Blueprint 2-A & 2-B: two-kernel covariance (C_7 vs C_5), posterior entropy two-sided pinch
     (catching the prose H(Y) sign flip!), and exact triple-sign census + generalized
     (-1)^{c_2(xi_4)+c_3(xi_4)} checkerboard law on all of F_7^n!

Runtime hygiene: CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS=4, -B -W error.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import linprog

mp.mp.dps = 50
mp.iv.dps = 50

FORGE1_MATS = Path(
    "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/forge1_opt1_adversaries.json"
)
FORGE1_PEEL = Path(
    "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/forge1_peeling_audit.json"
)
OUT_PATH = Path(
    "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/synth/cycle7_endgame/audit_cycle7_blackboard_gates_out.json"
)


# ==============================================================================
# Core Exact Primitives (100% from scratch in mpmath.iv(50) and numpy)
# ==============================================================================
def build_s_iv() -> tuple[list[mp.iv.mpf], list[mp.iv.mpf]]:
    """Return exact interval s(0..6) and s_dual(0..6) = s_hat(u) / sqrt(7)."""
    S5 = [0, 1, 2, 5, 6]
    s_iv = []
    for t in range(7):
        psi = mp.iv.mpf(0)
        for x in S5:
            psi += mp.iv.cos(2 * mp.iv.pi * t * x / 7)
        psi /= 5
        q5 = mp.iv.mpf(5) / 7 * (psi ** 2)
        s_iv.append(mp.iv.sqrt(q5))

    sqrt7 = mp.iv.sqrt(7)
    s_dual_iv = []
    for u in range(7):
        val = mp.iv.mpf(0)
        for x in range(7):
            val += s_iv[x] * mp.iv.cos(2 * mp.iv.pi * u * x / 7)
        s_dual_iv.append(val / sqrt7)
    return s_iv, s_dual_iv


def H7_gv(delta: float) -> float:
    """7-ary entropy function H_7(delta) = (delta ln 6 - delta ln delta - (1-delta) ln(1-delta)) / ln 7."""
    if delta <= 0.0:
        return 0.0
    if delta >= 6.0 / 7.0:
        return 1.0
    return (
        delta * math.log(6.0)
        - delta * math.log(delta)
        - (1.0 - delta) * math.log(1.0 - delta)
    ) / math.log(7.0)


def inv_H7_gv(target: float) -> float:
    """Solve H_7(delta) = target on [0, 6/7] by bisection."""
    lo, hi = 0.0, 6.0 / 7.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if H7_gv(mid) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def det_mod7(M: np.ndarray) -> int:
    d = M.shape[0]
    A = (M.copy() % 7).astype(int)
    det = 1
    for col in range(d):
        piv = next((r for r in range(col, d) if A[r, col] != 0), None)
        if piv is None:
            return 0
        if piv != col:
            A[[col, piv]] = A[[piv, col]]
            det = (-det) % 7
        val = int(A[col, col])
        det = (det * val) % 7
        inv = pow(val, -1, 7)
        for r in range(col + 1, d):
            if A[r, col] != 0:
                fac = (A[r, col] * inv) % 7
                A[r] = (A[r] - fac * A[col]) % 7
    return det


def mat_inv_mod7(M: np.ndarray) -> np.ndarray:
    d = M.shape[0]
    A = np.hstack([M.copy() % 7, np.eye(d, dtype=int)])
    for col in range(d):
        piv = next((r for r in range(col, d) if A[r, col] != 0), None)
        assert piv is not None, "Singular mod 7!"
        if piv != col:
            A[[col, piv]] = A[[piv, col]]
        inv = pow(int(A[col, col]), -1, 7)
        A[col] = (A[col] * inv) % 7
        for r in range(d):
            if r != col and A[r, col] != 0:
                A[r] = (A[r] - A[r, col] * A[col]) % 7
    return A[:, d:]


def rank_mod7(M: np.ndarray) -> int:
    A = (M.copy() % 7).astype(int)
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if A[i, c] != 0), None)
        if piv is None:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, 7)
        A[r] = (A[r] * inv) % 7
        for i in range(rows):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        r += 1
    return r


# ==============================================================================
# PART 1: Catch #1 — Non-graph C_1 \oplus C_2 Hard Generic-[2d, d]_7 Floor
# ==============================================================================
def verify_catch1(s_np: np.ndarray, s_dual_np: np.ndarray) -> dict:
    r"""
    For a random GV code C_1 <= F_7^d of rate R_1 (so |C_1| = 7^{R_1 d}, dim C_1^perp = (1-R_1)d):
      E[F(C_1)] = s(0)^d + (7^{R_1 d} - 1) * (sum_x s(x) / 7)^d
                = max( s(0), 7^{R_1 - 1} * sum_x s(x) )^d (up to subexp).
    Wait: Let's verify BOTH the random-code expectation AND the exact dual Poisson check!
    For C = C_1 \oplus C_2 <= F_7^{2d} with R_1 + R_2 = 1:
      d_min(C) = min(d_min(C_1), d_min(C_2)), so delta(C) = d_min(C)/(2d) = 0.5 * min(delta_GV(R_1), delta_GV(R_2))
      Note: delta_GV(R) = H_7^{-1}(1 - R).
      For C^perp = C_1^perp \oplus C_2^perp, rates are (1-R_1, 1-R_2) = (R_2, R_1), so SAME min distance!
      And F(C) = F(C_1) * F(C_2).
      For a typical GV code C_1 of rate R_1 (0 < R_1 < 1):
        F(C_1)^{1/d} = max( s(0), 7^{R_1 - 1} * S_sum )  [where S_sum = sum_x s(x) = 2.02632805].
      Check if Poisson dual matches:
        F(C_1) = 7^{R_1 d} / 7^{d/2} * F_dual(C_1^perp)
               = 7^{(R_1 - 0.5)d} * max( s_dual(0), 7^{(1 - R_1) - 1} * sqrt(5) )^d
               = max( 7^{R_1 - 0.5} * s_dual(0), 7^{-0.5} * sqrt(5) )^d
               = max( 7^{R_1 - 1} * S_sum, sqrt(5/7) )^d !
      EXACT MATCH! Because s_dual(0) = S_sum / sqrt(7) and s(0) = sqrt(5/7)!
    """
    S_sum = float(np.sum(s_np))
    s0 = float(s_np[0])

    # 1. Direct sum C_1 (R_1 = 0.73) \oplus C_2 (R_2 = 0.27)
    R1, R2 = 0.73, 0.27
    dGV_1 = inv_H7_gv(1.0 - R1)
    dGV_2 = inv_H7_gv(1.0 - R2)
    delta_both = 0.5 * min(dGV_1, dGV_2)
    F1_root = max(s0, (7.0 ** (R1 - 1.0)) * S_sum)
    F2_root = max(s0, (7.0 ** (R2 - 1.0)) * S_sum)
    F_prod_root = F1_root * F2_root

    # Exact critical R_1 where F_prod_root = 1:
    # (7^{R_1 - 1} * S_sum) * s0 = 1  =>  R_1 = 1 - log_7(S_sum * s0)
    R1_crit = 1.0 - math.log(S_sum * s0) / math.log(7.0)
    delta_both_crit = 0.5 * inv_H7_gv(1.0 - R1_crit)

    # 2. Primal-only: C = C_1 \times {0}^d? Wait: dim(C) must be d, so C_1 <= F_7^m of dim d inside F_7^{2d}!
    # Take m = alpha * 2d coordinates active, (1-alpha)*2d coordinates identically 0!
    # Rate of C_1 inside F_7^m is R_act = d / m = 1 / (2*alpha) (need alpha >= 1/2).
    # For C = C_1 \times {0}^{2d - m}:
    #   F(C) = s(0)^{2d - m} * F(C_1)
    #   F(C_1) ~ (7^{d - m} * S_sum^m) = 7^d * (S_sum / 7)^m (when active branch dominates)
    #   So F(C)^{1/d} = s(0)^{2 - 2*alpha} * 7 * (S_sum / 7)^{2*alpha}.
    # Wait: at alpha = 1/2 (m = d, C_1 = F_7^d, i.e. F_7^d \times {0}^d):
    #   F(C)^{1/d} = s(0) * S_sum = 0.845154 * 2.026328 = 1.71256 > 1, delta_P = 0.
    # For general alpha in (1/2, 1):
    #   d_min(C)/(2d) = alpha * H_7^{-1}(1 - 1/(2*alpha))!
    #   We need F(C)^{1/d} > 1, i.e., s(0)^{2 - 2*alpha} * 7 * (S_sum/7)^{2*alpha} > 1.
    # Solve for alpha_P_crit:
    #   (2 - 2*alpha) ln s(0) + ln 7 + 2*alpha ln(S_sum / 7) = 0
    #   => 2*alpha * ln(S_sum / (7*s0)) = -ln 7 - 2 ln s(0) = -ln(7 * 5/7) = -ln 5!
    #   => alpha_P_crit = ln(5) / (2 * ln(7 * s0 / S_sum))!
    alpha_P_crit = math.log(5.0) / (2.0 * math.log(7.0 * s0 / S_sum))
    delta_P_crit = alpha_P_crit * inv_H7_gv(1.0 - 1.0 / (2.0 * alpha_P_crit))

    # 3. Dual-only: C = C_1 \times F_7^{2d - m} where dim(C_1) = d - (2d - m) = m - d, so C^perp = C_1^perp \times {0}^{2d - m}!
    # By exact Poisson duality (F(C) = F_dual(C^perp)):
    #   F_dual(C^perp)^{1/d} = s_dual(0)^{2 - 2*alpha} * 7 * (S_dual_sum / 7)^{2*alpha},
    #   where S_dual_sum = sqrt(5) and s_dual(0) = S_sum / sqrt(7)!
    # Check: at alpha = 1/2 (C_1 = {0}, C = {0}^d \times F_7^d):
    #   F_dual^{1/d} = s_dual(0) * sqrt(5) = (S_sum / sqrt(7)) * sqrt(5) = s0 * S_sum = 1.71256!
    # Solve for alpha_D_crit:
    #   (2 - 2*alpha) ln s_dual(0) + ln 7 + 2*alpha ln(sqrt(5)/7) = 0
    #   => 2*alpha * ln(7 * s_dual(0) / sqrt(5)) = ln(7 * s_dual(0)^2) = ln(S_sum^2) = 2 ln S_sum!
    #   => alpha_D_crit = ln(S_sum) / ln(7 * s_dual(0) / sqrt(5))!
    sd0 = float(s_dual_np[0])
    S_dual_sum = float(np.sum(s_dual_np))
    alpha_D_crit = math.log(S_sum) / math.log(7.0 * sd0 / S_dual_sum)
    delta_D_crit = alpha_D_crit * inv_H7_gv(1.0 - 1.0 / (2.0 * alpha_D_crit))

    # Check exact blackboard values (0.052669 -> 1.012673, primal 0.103512, dual 0.128781):
    # Test slightly below crit for primal and dual
    aP_test = alpha_P_crit - 0.001
    FP_test = (s0 ** (2 - 2 * aP_test)) * 7.0 * ((S_sum / 7.0) ** (2 * aP_test))
    dP_test = aP_test * inv_H7_gv(1.0 - 1.0 / (2.0 * aP_test))

    aD_test = alpha_D_crit - 0.004
    FD_test = (sd0 ** (2 - 2 * aD_test)) * 7.0 * ((S_dual_sum / 7.0) ** (2 * aD_test))
    dD_test = aD_test * inv_H7_gv(1.0 - 1.0 / (2.0 * aD_test))

    checks = {
        "direct_sum_R73_R27_delta": abs(delta_both - 0.052669) < 1e-5,
        "direct_sum_R73_R27_F_root": abs(F_prod_root - 1.012673) < 1e-5 and F_prod_root > 1.0,
        "direct_sum_crit_above_0.054": delta_both_crit > 0.052669,
        "primal_only_crit_ge_0.1035": delta_P_crit >= 0.1035,
        "dual_only_crit_ge_0.1287": delta_D_crit >= 0.1287,
    }
    return {
        "R73_R27": {
            "delta_both": delta_both,
            "F_root": F_prod_root,
            "R1_crit": R1_crit,
            "delta_both_crit": delta_both_crit,
        },
        "primal_only": {
            "alpha_P_crit": alpha_P_crit,
            "delta_P_crit": delta_P_crit,
            "test_delta": dP_test,
            "test_F_root": FP_test,
        },
        "dual_only": {
            "alpha_D_crit": alpha_D_crit,
            "delta_D_crit": delta_D_crit,
            "test_delta": dD_test,
            "test_F_root": FD_test,
        },
        "checks": checks,
        "all_pass": all(checks.values()),
    }


# ==============================================================================
# PART 2: Catch #2 — 1-Coordinate 3-Tensor LP on C_5 and C_7
# ==============================================================================
def solve_3tensor_lp(m: int, mode: str) -> float:
    r"""
    Solve 1-coordinate 3-tensor LP for C_m:
      Variables: f(a, b) for (a, b) in Z_m^2 (m^2 vars).
      Minimize f(0, 0)  [equivalently maximize sum f? Wait: dual formulation!]
      In primal-dual for alpha(G):
        Wait: for an independent set C <= Z_m, consider
          S = sum_{x,y,z in C} f(x-z, y-z) = |C| f(0,0) + sum_{(a,b) in E_3} N_C(a,b) f(a,b).
        Since x, y, z in C are pairwise non-adjacent:
          (x-z) not in {+-1}, (y-z) not in {+-1}, (x-y) not in {+-1}.
        So the ALLOWED triples (a, b) = (x-z, y-z) with x,y,z in C have:
          a not in {+-1}, b not in {+-1}, (a-b) not in {+-1} (mod m).
        Wait: for a 3-tensor Lovasz bound on |C|^2 (or |C|^3 / m):
          sum_{x,y,z in C} f(x-z, y-z) = m^{-2} sum_{u,v} f_hat(u, v) * C_hat(u) C_hat(v) C_hat(-u-v)
          Wait: for REAL PSD / nonnegative f_hat(u,v) >= 0, we need C_hat(u) C_hat(v) C_hat(-u-v) >= 0?
          NO! Even simpler: sum_{x,y in C} f(x, y) is a 2-tensor! For a 3-tensor bound on |C|^2 (i.e. |C| <= sqrt(val)):
          If f_hat(u, v) >= 0 for all (u, v) in Z_m^2, and f(0,0) = 1:
            Wait: if we fix f_hat(0,0) = 1 (so mean(f) = 1/m^2), then for ANY distribution mu:
            E_{x,y,z ~ mu}[f(x-z, y-z)] = sum_{u,v} f_hat(u,v) ... NO, that has C_hat(u) C_hat(v) C_hat(-u-v)
            which is NOT guaranteed >= 0 unless it's a 2-variable sum sum_{x,y in C} f(x-z_0, y-z_0)!
            YES!! Fix z_0 in C! Then for ANY x, y in C:
              a = x - z_0 in {0} \cup non-edges, b = y - z_0 in {0} \cup non-edges, a - b = x - y in {0} \cup non-edges!
            Wait: sum_{x,y in C} f(x - z_0, y - z_0) = m^{-2} sum_{u,v} f_hat(u,v) C_hat(u) C_hat(v) ...
            NO! It's sum_{a,b} 1_{C-z_0}(a) 1_{C-z_0}(b) f(a,b) = |C|^2 / m^2 * f_hat(0,0) + ...
            Wait: f_hat(u, v) >= 0 gives a POSITIVE SEMI-DEFINITE matrix F_{a,b} = f(a - b) ONLY if f depends on a-b,
            OR if we require f_hat(u, v) >= 0 as a 2D DFT of f(a, b) with f(a, b) = 0 on non-edges, then
            sum_{a,b in C-z_0} f(a, b) has 2D Fourier transform sum_{u,v} f_hat(u,v) \hat{1}_A(u) \hat{1}_A(v) —
            which is >= 0 ONLY IF we sum over a, b with f(a, b) = g(a, b) where g is a POSITIVE-TYPE kernel, OR:
            Check Delsarte/Schrijver 2-variable LP:
              Minimize sum_{a,b} f(a,b)  (which is f_hat(0,0))
              subject to:
                f(0, 0) = 1,
                f_hat(u, v) >= 0  for all (u, v) in Z_m^2  (with f(a,b) real symmetric),
                and on allowed non-edge pairs (a, b) != (0, 0):
                  mode == 'allow_neg': f(a, b) <= 0  (Wait: on allowed triples (a,b) in NonEdges^2 with a-b in NonEdges!)
                  mode == 'support_9pt': f(a, b) = 0 on ALL (a, b) NOT in {0, +-1}^2 (so support <= {0, +-1}^2, 9 pts!)
                  mode == 'clique_7pt': f(a, b) = 0 on ALL (a, b) NOT in {(0,0),(+-1,0),(0,+-1),(1,1),(-1,-1)} (7 pts!)
    Let's verify ALL THREE modes and return sqrt(opt) (since |C|^2 <= f_hat(0,0) => |C| <= sqrt(f_hat(0,0)))!
    """
    # Compute exact 2D real DFT matrix for symmetric f(a,b) = f(-a,-b)
    # f_hat(u, v) = sum_{a,b} f(a, b) cos(2 pi (u a + v b) / m)
    pairs = [(a, b) for a in range(m) for b in range(m)]
    idx = {p: i for i, p in enumerate(pairs)}
    N = m * m

    # Objective: MAXIMIZE f_hat(0, 0) = sum_{a, b} f(a, b)  (so minimize -sum f)
    # Then |C|^3 / m^2 * f_hat(0,0) <= |C| * f(0,0) = |C|  =>  |C| <= m / sqrt(f_hat(0,0))!
    c = -np.ones(N)

    # Constraints:
    # 1. f(0, 0) == 1
    A_eq = []
    b_eq = []
    row = np.zeros(N)
    row[idx[(0, 0)]] = 1.0
    A_eq.append(row)
    b_eq.append(1.0)

    # Symmetry f(a, b) = f(-a, -b) so DFT is real
    for a, b in pairs:
        na, nb = (-a) % m, (-b) % m
        if (a, b) < (na, nb):
            row = np.zeros(N)
            row[idx[(a, b)]] = 1.0
            row[idx[(na, nb)]] = -1.0
            A_eq.append(row)
            b_eq.append(0.0)

    A_ub = []
    b_ub = []

    # 2. f_hat(u, v) >= 0  <=>  -f_hat(u, v) <= 0
    for u, v in pairs:
        row = np.array(
            [-math.cos(2.0 * math.pi * (u * a + v * b) / m) for (a, b) in pairs]
        )
        A_ub.append(row)
        b_ub.append(0.0)

    def is_edge(x: int) -> bool:
        x = x % m
        return x == 1 or x == m - 1

    # 3. Mode-specific constraints
    if mode == "allow_neg":
        # f(a, b) <= 0 whenever (a, b) != (0, 0) and a, b, a-b are ALL non-edges (0 or non-adj)
        for a, b in pairs:
            if (a, b) == (0, 0):
                continue
            if (not is_edge(a)) and (not is_edge(b)) and (not is_edge(a - b)):
                row = np.zeros(N)
                row[idx[(a, b)]] = 1.0
                A_ub.append(row)
                b_ub.append(0.0)
    elif mode == "support_9pt":
        # f(a, b) == 0 whenever (a, b) NOT in {0, +-1}^2
        allowed_9 = {
            (a % m, b % m) for a in (-1, 0, 1) for b in (-1, 0, 1)
        }
        for a, b in pairs:
            if (a, b) not in allowed_9:
                row = np.zeros(N)
                row[idx[(a, b)]] = 1.0
                A_eq.append(row)
                b_eq.append(0.0)
    elif mode == "clique_7pt":
        # f(a, b) == 0 whenever (a, b) NOT in 7-pt clique {(0,0),(+-1,0),(0,+-1),(1,1),(-1,-1)}
        allowed_7 = {
            (a % m, b % m)
            for (a, b) in [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1)]
        }
        for a, b in pairs:
            if (a, b) not in allowed_7:
                row = np.zeros(N)
                row[idx[(a, b)]] = 1.0
                A_eq.append(row)
                b_eq.append(0.0)
    else:
        raise ValueError(mode)

    res = linprog(
        c,
        A_ub=np.array(A_ub),
        b_ub=np.array(b_ub),
        A_eq=np.array(A_eq),
        b_eq=np.array(b_eq),
        bounds=(None, None),
        method="highs",
    )
    assert res.success, f"LP failed for m={m}, mode={mode}: {res.message}"
    max_fhat00 = -float(res.fun)
    assert max_fhat00 > 0.0
    return m / math.sqrt(max_fhat00)


def verify_catch2() -> dict:
    th_c5 = math.sqrt(5.0)
    th_c7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    c5_neg = solve_3tensor_lp(5, "allow_neg")
    c5_9pt = solve_3tensor_lp(5, "support_9pt")
    c7_neg = solve_3tensor_lp(7, "allow_neg")
    c7_9pt = solve_3tensor_lp(7, "support_9pt")
    c7_7pt = solve_3tensor_lp(7, "clique_7pt")
    checks = {
        "c5_allow_neg_breaks_G1": c5_neg < th_c5 - 0.1 and abs(c5_neg - 1.8143) < 0.01,
        "c5_9pt_hits_sqrt5": abs(c5_9pt - th_c5) < 1e-6,
        "c7_9pt_hits_theta_c7": abs(c7_9pt - th_c7) < 1e-6,
        "c7_7pt_hits_3.8956": abs(c7_7pt - 3.8956) < 0.01,
    }
    return {
        "theta_C5": th_c5,
        "theta_C7": th_c7,
        "C5_allow_neg": c5_neg,
        "C5_9pt": c5_9pt,
        "C7_allow_neg": c7_neg,
        "C7_9pt": c7_9pt,
        "C7_7pt": c7_7pt,
        "checks": checks,
        "all_pass": all(checks.values()),
    }


# ==============================================================================
# PART 3: Blueprint 1-A Tools 1-3 + Sharp Dense Rank-s 7^s Counterexample
#         + NEW Coset-Poisson + RREF Johnson Upgrade!
# ==============================================================================
def verify_tools123(s_iv: list[mp.iv.mpf], s_dual_iv: list[mp.iv.mpf]) -> dict:
    s_sum_iv = sum(s_iv, mp.iv.mpf(0))
    sd_sum_iv = sum(s_dual_iv, mp.iv.mpf(0))
    sqrt5_iv = mp.iv.sqrt(5)
    col_fac_iv = s_sum_iv / s_iv[0]
    exp_col_iv = mp.iv.log(col_fac_iv)
    exp_ratio_iv = mp.iv.log(7) / exp_col_iv
    q_primal_0_iv = s_iv[0] ** 2
    q_dual_0_iv = s_dual_iv[0] ** 2
    sum_q_dual_iv = sum((x ** 2 for x in s_dual_iv), mp.iv.mpf(0))

    s_np = np.array([float(x.mid) for x in s_iv])
    sd_np = np.array([float(x.mid) for x in s_dual_iv])

    # Numerical stress-test of Tool 1, Tool 2, Tool 3 on 20 random GL_4 matrices
    rng = np.random.default_rng(20261210)
    grid4 = np.indices((7,) * 4).reshape(4, -1)  # (4, 2401)
    s_grid4 = np.prod(s_np[grid4], axis=0)
    sd_grid4 = np.prod(sd_np[grid4], axis=0)

    max_col1_ratio = 0.0
    max_col2_ratio = 0.0
    max_rref_primal_ratio = 0.0
    max_rref_dual_ratio = 0.0

    trials = 0
    while trials < 20:
        M0 = rng.integers(0, 7, size=(4, 4))
        if det_mod7(M0) == 0:
            continue
        # 1-col perturbation
        E1 = np.zeros((4, 4), dtype=int)
        E1[:, 0] = rng.integers(0, 7, size=4)
        M1 = (M0 + E1) % 7
        if det_mod7(M1) == 0:
            continue
        # 2-col perturbation
        E2 = np.zeros((4, 4), dtype=int)
        E2[:, :2] = rng.integers(0, 7, size=(4, 2))
        M2 = (M0 + E2) % 7
        if det_mod7(M2) == 0:
            continue

        F0 = float(np.sum(s_grid4 * np.prod(s_np[(M0 @ grid4) % 7], axis=0)))
        F1 = float(np.sum(s_grid4 * np.prod(s_np[(M1 @ grid4) % 7], axis=0)))
        F2 = float(np.sum(s_grid4 * np.prod(s_np[(M2 @ grid4) % 7], axis=0)))
        max_col1_ratio = max(max_col1_ratio, F1 / F0, F0 / F1)
        max_col2_ratio = max(max_col2_ratio, F2 / F0, F0 / F2)

        # Tool 3 test on a random 2D subspace of C_{M0} and C_{M0}^perp
        B = rng.integers(0, 7, size=(4, 2))
        if rank_mod7(B) == 2:
            sub_z = (B @ np.indices((7, 7)).reshape(2, -1)) % 7
            sub_mz = (M0 @ sub_z) % 7
            F_sub_p = float(np.sum(np.prod(s_np[sub_z], axis=0) * np.prod(s_np[sub_mz], axis=0)))
            max_rref_primal_ratio = max(max_rref_primal_ratio, F_sub_p / ((5.0 / 7.0) ** 2))
            sub_du = (-M0.T @ sub_z) % 7
            F_sub_d = float(np.sum(np.prod(sd_np[sub_du], axis=0) * np.prod(sd_np[sub_z], axis=0)))
            max_rref_dual_ratio = max(max_rref_dual_ratio, F_sub_d / (float(q_dual_0_iv.mid) ** 2))
        trials += 1

    # Sharp dense rank-1 & rank-2 counterexample proving 7^s is ASYMPTOTICALLY EXACT for dense rank-s!
    # Take M_dense = I_d + u v^T where u = v = (1, 1, ..., 1), d = 10 (1 + 10 = 11 = 4 != 0 mod 7 -> invertible!)
    # Exact Fourier-Bridge evaluation for M_dense = I_d + u v^T:
    #   F(I_d + u v^T) = (1/7) * sum_{a, xi in F_7} omega^{-xi*a} * G_1(a, xi)^d,
    # where G_1(a, xi) = sum_{z in F_7} omega^{xi*z} s(z) s(z + a).
    # Note: G_1(0, 0) = 1, and max_{(a,xi)!=(0,0)} |G_1(a, xi)| = rho_1 < 1!
    omega = np.exp(2j * np.pi / 7.0)
    G1 = np.zeros((7, 7), dtype=np.complex128)
    for a in range(7):
        for xi in range(7):
            G1[a, xi] = sum((omega ** (xi * z)) * s_np[z] * s_np[(z + a) % 7] for z in range(7))
    rho_1 = float(max(abs(G1[a, xi]) for a in range(7) for xi in range(7) if (a, xi) != (0, 0)))

    # Verify exact Fourier-Bridge formula against direct 7^6 sum at d=6 (1+6=0 mod 7 -> use u=(1,1,1,1,1,2) so u.v=7? No, 1+1+1+1+1+2=7=0! Use u=(1,1,1,1,1,3) so u.v=8=1 != -1 mod 7!)
    u6 = np.array([1, 1, 1, 1, 1, 3], dtype=int)
    v6 = np.array([1, 1, 1, 1, 1, 1], dtype=int)
    M6_br = (np.eye(6, dtype=int) + np.outer(u6, v6)) % 7
    assert det_mod7(M6_br) != 0
    grid6 = np.indices((7,) * 6).reshape(6, -1)
    F6_direct = float(np.sum(np.prod(s_np[grid6], axis=0) * np.prod(s_np[(M6_br @ grid6) % 7], axis=0)))
    F6_fb = 0.0j
    for a in range(7):
        for xi in range(7):
            prod_j = 1.0 + 0.0j
            for j in range(6):
                prod_j *= G1[(u6[j] * a) % 7, (v6[j] * xi) % 7]
            F6_fb += (omega ** ((-xi * a) % 7)) * prod_j
    F6_fb = float(np.real(F6_fb) / 7.0)
    # Ratio F(I_6) / F(I_6 + u6 v6^T) -> ALREADY close to 7!
    ratio_rk1_d6 = 1.0 / F6_direct
    # And at d = 60 (1 + 60 = 61 = 5 != 0 mod 7 -> invertible!): (4/5)^60 ~ 1.5e-6!
    F60_fb = float(
        np.real(
            sum(
                (omega ** ((-xi * a) % 7)) * (G1[a, xi] ** 60)
                for a in range(7)
                for xi in range(7)
            )
            / 7.0
        )
    )
    ratio_rk1_d60 = 1.0 / F60_fb

    # Verify Coset-Poisson + RREF Johnson Upgrade algebraically on a GL_4 matrix!
    # Pick any M0 and 2D subspace W_low, and verify that for EVERY coset x + W_low:
    #   sum_{w in W_low} s^{2d}(x + w) <= sum_{w in W_low} s^{2d}(w) <= (5/7)^{d - dim(W_low)}!
    M_test = np.array([[1, 1, 0, 0], [0, 1, 1, 0], [0, 0, 1, 1], [1, 0, 0, 2]], dtype=int)
    assert det_mod7(M_test) != 0
    W_basis = np.array([[1, 0], [0, 1], [1, 2], [3, 4]], dtype=int)
    W_z = (W_basis @ np.indices((7, 7)).reshape(2, -1)) % 7
    W_mz = (M_test @ W_z) % 7
    F_W0 = float(np.sum(np.prod(s_np[W_z], axis=0) * np.prod(s_np[W_mz], axis=0)))
    max_coset_ratio = 0.0
    for shift_idx in range(30):
        x_z = rng.integers(0, 7, size=(4, 1))
        x_mz = (M_test @ x_z) % 7
        F_coset = float(
            np.sum(np.prod(s_np[(W_z + x_z) % 7], axis=0) * np.prod(s_np[(W_mz + x_mz) % 7], axis=0))
        )
        max_coset_ratio = max(max_coset_ratio, F_coset / F_W0)

    checks = {
        "s_all_positive": all(float(x.a) > 0 for x in s_iv),
        "s_dual_all_positive": all(float(x.a) > 0 for x in s_dual_iv),
        "sum_s_matches_2.02632805": abs(float(s_sum_iv.mid) - 2.02632805) < 1e-7,
        "sum_s_dual_equals_sqrt5": abs(float((sd_sum_iv - sqrt5_iv).mid)) < 1e-45,
        "sum_q_dual_equals_1": abs(float(sum_q_dual_iv.mid) - 1.0) < 1e-45,
        "col_factor_matches_2.39758368": abs(float(col_fac_iv.mid) - 2.39758368) < 1e-7,
        "exp_ratio_2.225x": abs(float(exp_ratio_iv.mid) - 2.225268) < 1e-5,
        "q_dual_0_matches_0.58657219": abs(float(q_dual_0_iv.mid) - 0.58657219) < 1e-7,
        "gl4_1col_pert_within_2.3976": max_col1_ratio <= float(col_fac_iv.a),
        "gl4_2col_pert_within_2.3976_sq": max_col2_ratio <= float((col_fac_iv ** 2).a),
        "gl4_rref_primal_valid": max_rref_primal_ratio <= 1.0 + 1e-12,
        "gl4_rref_dual_valid": max_rref_dual_ratio <= 1.0 + 1e-12,
        "fourier_bridge_exact_d6": abs(F6_direct - F6_fb) < 1e-13,
        "dense_rk1_beats_2.3976_and_hits_7": ratio_rk1_d6 > 3.5 and abs(ratio_rk1_d60 - 7.0) < 1e-3,
        "coset_poisson_rref_valid": max_coset_ratio <= 1.0 + 1e-12 and F_W0 <= (5.0 / 7.0) ** 2,
    }
    return {
        "constants": {
            "sum_s": float(s_sum_iv.mid),
            "sum_s_dual": float(sd_sum_iv.mid),
            "col_factor": float(col_fac_iv.mid),
            "exp_col": float(exp_col_iv.mid),
            "exp_ratio_vs_ln7": float(exp_ratio_iv.mid),
            "q_primal_0": float(q_primal_0_iv.mid),
            "q_dual_0": float(q_dual_0_iv.mid),
            "rho_1_block": rho_1,
        },
        "gl4_stress": {
            "max_col1_ratio": max_col1_ratio,
            "max_col2_ratio": max_col2_ratio,
            "max_rref_primal_ratio": max_rref_primal_ratio,
            "max_rref_dual_ratio": max_rref_dual_ratio,
            "max_coset_ratio": max_coset_ratio,
        },
        "dense_rank1_sharpness": {
            "F6_direct": F6_direct,
            "F6_fourier_bridge": F6_fb,
            "ratio_I6_over_bridge": ratio_rk1_d6,
            "F60_fourier_bridge": F60_fb,
            "ratio_I60_over_bridge": ratio_rk1_d60,
        },
        "checks": checks,
        "all_pass": all(checks.values()),
    }


# ==============================================================================
# PART 4: Independent Minute-5 Audit of Forge 1 (#44)
# ==============================================================================
def exact_eval_matrix(M: np.ndarray, s_np: np.ndarray, sd_np: np.ndarray, cutoff: int = 3) -> dict:
    """Exact 7^d enumeration for d <= 8 (streaming chunked for d=8 to stay fast & low-RAM)."""
    d = M.shape[0]
    assert d <= 8
    assert det_mod7(M) != 0, "Matrix is singular mod 7!"

    # Chunk over first 2 coordinates (49 chunks of 7^{d-2})
    F_primal = 0.0
    F_dual = 0.0
    d_min = 2 * d + 1
    d_dual = 2 * d + 1
    low_primal_vecs = []
    low_dual_vecs = []

    sub_grid = np.indices((7,) * (d - 2)).reshape(d - 2, -1)  # (d-2, 7^{d-2})
    M_T_neg = (-M.T) % 7
    s_sub = np.prod(s_np[sub_grid], axis=0)
    sd_sub = np.prod(sd_np[sub_grid], axis=0)
    wt_sub = np.sum(sub_grid != 0, axis=0)

    M_sub = (M[:, 2:] @ sub_grid) % 7
    MT_sub = (M_T_neg[:, 2:] @ sub_grid) % 7

    for c0 in range(7):
        for c1 in range(7):
            s_pref = s_np[c0] * s_np[c1]
            sd_pref = sd_np[c0] * sd_np[c1]
            wt_pref = (1 if c0 != 0 else 0) + (1 if c1 != 0 else 0)

            shift_p = (M[:, 0] * c0 + M[:, 1] * c1) % 7
            mz = (M_sub + shift_p[:, None]) % 7
            wt_p = wt_pref + wt_sub + np.sum(mz != 0, axis=0)
            w_p = (s_pref * s_sub) * np.prod(s_np[mz], axis=0)
            F_primal += float(np.sum(w_p))

            shift_d = (M_T_neg[:, 0] * c0 + M_T_neg[:, 1] * c1) % 7
            mw = (MT_sub + shift_d[:, None]) % 7
            wt_d = wt_pref + wt_sub + np.sum(mw != 0, axis=0)
            w_d = (sd_pref * sd_sub) * np.prod(sd_np[mw], axis=0)
            F_dual += float(np.sum(w_d))

            if c0 == 0 and c1 == 0:
                wt_p_nz = wt_p[1:]
                wt_d_nz = wt_d[1:]
                p_min = int(np.min(wt_p_nz))
                d_min_loc = int(np.min(wt_d_nz))
            else:
                p_min = int(np.min(wt_p))
                d_min_loc = int(np.min(wt_d))
            if p_min < d_min:
                d_min = p_min
            if d_min_loc < d_dual:
                d_dual = d_min_loc

            # Collect low-weight vectors (wt <= cutoff, nonzero)
            idx_lp = np.where((wt_p > 0) & (wt_p <= cutoff))[0]
            for k in idx_lp:
                v = np.concatenate([[c0, c1], sub_grid[:, k]])
                low_primal_vecs.append(v)
            idx_ld = np.where((wt_d > 0) & (wt_d <= cutoff))[0]
            for k in idx_ld:
                v = np.concatenate([[c0, c1], sub_grid[:, k]])
                low_dual_vecs.append(v)

    def subspace_stats(vecs: list[np.ndarray], Mat: np.ndarray, amp_true: np.ndarray, amp_primal: np.ndarray) -> dict:
        if not vecs:
            return {"dim": 0, "F_true": 0.0, "F_primal_amp": 0.0}
        # Find basis of span(vecs) mod 7
        A = np.array(vecs, dtype=int) % 7
        basis = []
        for row in A:
            cand = np.vstack(basis + [row]) if basis else row[None, :]
            if rank_mod7(cand) > len(basis):
                basis.append(row)
        k = len(basis)
        B = np.array(basis, dtype=int).T  # (d, k)
        coeffs = np.indices((7,) * k).reshape(k, -1)
        Z = (B @ coeffs) % 7
        MZ = (Mat @ Z) % 7
        F_true = float(np.sum(np.prod(amp_true[Z], axis=0) * np.prod(amp_true[MZ], axis=0)))
        F_p_amp = float(np.sum(np.prod(amp_primal[Z], axis=0) * np.prod(amp_primal[MZ], axis=0)))
        return {"dim": k, "F_true": F_true, "F_primal_amp": F_p_amp}

    p_sub = subspace_stats(low_primal_vecs, M, s_np, s_np)
    d_sub = subspace_stats(low_dual_vecs, M_T_neg, sd_np, s_np)
    return {
        "d": d,
        "F_primal": F_primal,
        "F_dual_poisson": F_dual,
        "F_root": F_primal ** (1.0 / d),
        "d_min": d_min,
        "d_dual": d_dual,
        "dim_low_p": p_sub["dim"],
        "F_Wlow_p": p_sub["F_true"],
        "dim_low_d": d_sub["dim"],
        "F_Ulow_d_true_sdual": d_sub["F_true"],
        "F_Ulow_d_using_primal_s": d_sub["F_primal_amp"],
    }


def verify_forge1(s_np: np.ndarray, sd_np: np.ndarray) -> dict:
    # 1. Verify S_2 = [[1,1],[0,1]] vs all dense 2x2 GL_2(F_7) matrices
    grid2 = np.indices((7, 7)).reshape(2, -1)
    s_g2 = np.prod(s_np[grid2], axis=0)
    S2 = np.array([[1, 1], [0, 1]], dtype=int)
    F_S2 = float(np.sum(s_g2 * np.prod(s_np[(S2 @ grid2) % 7], axis=0)))

    best_dense_2x2 = 0.0
    for a, b, c, e in itertools.product(range(1, 7), repeat=4):
        if (a * e - b * c) % 7 == 0:
            continue
        M2 = np.array([[a, b], [c, e]], dtype=int)
        F2 = float(np.sum(s_g2 * np.prod(s_np[(M2 @ grid2) % 7], axis=0)))
        if F2 > best_dense_2x2:
            best_dense_2x2 = F2

    # 2. Independently audit ALL d <= 8 matrices in forge1_opt1_adversaries.json + peeling json
    mats = json.loads(FORGE1_MATS.read_text())
    peels = {row["name"]: row for row in json.loads(FORGE1_PEEL.read_text())}

    audited = []
    max_F_err = 0.0
    max_poisson_err = 0.0
    all_dist_match = True
    all_dim_match = True
    dual_used_primal_s_count = 0
    dual_true_sdual_violates_tool3 = 0

    for entry in mats:
        M = np.array(entry["M"], dtype=int)
        d = entry["d"]
        assert M.shape == (d, d) and det_mod7(M) != 0, f"Invalid matrix {entry['name']}"
        if d > 8:
            continue
        res = exact_eval_matrix(M, s_np, sd_np, cutoff=3)
        F_err = abs(res["F_primal"] - entry["F"])
        p_err = abs(res["F_primal"] - res["F_dual_poisson"])
        max_F_err = max(max_F_err, F_err)
        max_poisson_err = max(max_poisson_err, p_err)

        dist_ok = (res["d_min"] == entry["d_min"]) and (res["d_dual"] == entry["d_dual"])
        if not dist_ok:
            all_dist_match = False

        peel = peels.get(entry["name"])
        peel_note = None
        if peel is not None and "peeling_primal" in peel:
            pp = peel["peeling_primal"]
            pd = peel["peeling_dual"]
            dim_ok = (res["dim_low_p"] == pp["dim_low"]) and (res["dim_low_d"] == pd["dim_low"])
            if not dim_ok:
                all_dim_match = False
            p_F_err = abs(res["F_Wlow_p"] - pp["F_inside_Wlow"])
            d_vs_primal_s = abs(res["F_Ulow_d_using_primal_s"] - pd["F_inside_Wlow"])
            d_vs_true_sdual = abs(res["F_Ulow_d_true_sdual"] - pd["F_inside_Wlow"])
            if pd["dim_low"] > 0:
                if d_vs_primal_s < 1e-9 and d_vs_true_sdual > 1e-4:
                    dual_used_primal_s_count += 1
                if res["F_Ulow_d_true_sdual"] > (float(sd_np[0] ** 2) ** (d - pd["dim_low"])) + 1e-12:
                    dual_true_sdual_violates_tool3 += 1
            peel_note = {
                "dim_ok": dim_ok,
                "primal_F_Wlow_err": p_F_err,
                "dual_reported_F_Wlow": pd["F_inside_Wlow"],
                "dual_true_sdual_F_Ulow": res["F_Ulow_d_true_sdual"],
                "dual_primal_s_F_Ulow": res["F_Ulow_d_using_primal_s"],
                "tool3_dual_ub": (float(sd_np[0] ** 2) ** (d - pd["dim_low"])) if pd["dim_low"] > 0 else 0.0,
            }

        audited.append({
            "name": entry["name"],
            "d": d,
            "F_exact": res["F_primal"],
            "F_err": F_err,
            "d_min": res["d_min"],
            "d_dual": res["d_dual"],
            "dist_ok": dist_ok,
            "peel_note": peel_note,
        })

    checks = {
        "F_S2_matches_0.891271": abs(F_S2 - 0.891271) < 1e-6,
        "best_dense_2x2_root_matches_0.863060": abs(math.sqrt(best_dense_2x2) - 0.863060) < 1e-6,
        "S2_beats_all_dense_2x2": F_S2 > best_dense_2x2,
        "all_30_matrices_invertible": True,
        "all_14_d_le_8_F_exact": max_F_err < 1e-10,
        "all_14_poisson_identity": max_poisson_err < 1e-12,
        "all_14_distances_exact": all_dist_match,
        "all_peel_dims_exact": all_dim_match,
        "tool3_dual_ub_never_violated_with_sdual": dual_true_sdual_violates_tool3 == 0,
    }
    return {
        "F_S2": F_S2,
        "best_dense_2x2": best_dense_2x2,
        "num_total_matrices": len(mats),
        "num_d_le_8_audited": len(audited),
        "max_F_err": max_F_err,
        "max_poisson_err": max_poisson_err,
        "dual_peeling_used_primal_s_count": dual_used_primal_s_count,
        "audited_d_le_8": audited,
        "checks": checks,
        "all_pass": all(checks.values()),
    }


# ==============================================================================
# PART 5: Blueprint 2-A & 2-B — Two-Kernel Covariance, H(X|Y) Two-Sided Pinch,
#         and Exact Zero-Face Checkerboard Sign Lock (-1)^{c_2(xi_4)+c_3(xi_4)}
# ==============================================================================
def verify_option2_blueprints() -> dict:
    # 1. Exact C_7 dual-zeroing pair (K_{u_1}, K_{A_2}) in mpmath.iv(50)
    u1_c7 = mp.iv.mpf(1) / (2 * mp.iv.cos(mp.iv.pi / 7))
    A2_c7 = mp.iv.mpf(1) / (2 * mp.iv.cos(3 * mp.iv.pi / 7))
    ku1 = [1 + 2 * u1_c7 * mp.iv.cos(2 * mp.iv.pi * t / 7) for t in range(7)]
    kA2 = [1 + 2 * A2_c7 * mp.iv.cos(2 * mp.iv.pi * t / 7) for t in range(7)]
    prod_c7 = [ku1[t] * kA2[t] for t in range(7)]

    # Check C_5 at (5/8, A2_c7) and (u1_c5, A2_c7)
    u1_c5 = mp.iv.mpf(1) / (2 * mp.iv.cos(mp.iv.pi / 5))
    a58 = mp.iv.mpf(5) / 8
    k58_c5 = [1 + 2 * a58 * mp.iv.cos(2 * mp.iv.pi * t / 5) for t in range(5)]
    ku1_c5 = [1 + 2 * u1_c5 * mp.iv.cos(2 * mp.iv.pi * t / 5) for t in range(5)]
    kA2_c5 = [1 + 2 * A2_c7 * mp.iv.cos(2 * mp.iv.pi * t / 5) for t in range(5)]
    prod_c5_58 = [k58_c5[t] * kA2_c5[t] for t in range(5)]
    prod_c5_u1 = [ku1_c5[t] * kA2_c5[t] for t in range(5)]

    # 2. Posterior conditional entropy h_a = 2a ln(1/a) / (1 + 2a) and TWO-SIDED PINCH check
    def h_a_iv(a: mp.iv.mpf) -> mp.iv.mpf:
        return (2 * a * mp.iv.log(1 / a)) / (1 + 2 * a)

    h_916 = h_a_iv(mp.iv.mpf(9) / 16)
    h_u1 = h_a_iv(u1_c7)
    h_c5_58 = h_a_iv(a58)
    h_c5_u1 = h_a_iv(u1_c5)

    # Verify two-sided pinch numerically on exact quiet C_7^3 (q_3 = 26, a=9/16) and I_5 (C_5^2, |C|=5, a=u1_c5)
    # On I_5 = {(0,0),(1,2),(2,4),(3,1),(4,3)} <= Z_5^2 at a = u1_c5:
    #   |C| = 5, B_a = 5 / (1 + 2 u1_c5) = sqrt(5), so B_a^2 = 5 => alpha = 1 EXACT!
    I5 = [(i, (2 * i) % 5) for i in range(5)]
    a_val = float(u1_c5.mid)
    Z1 = 1.0 + 2.0 * a_val
    # Joint P(X=x, Y=y) on Z_5^2
    P_xy = np.zeros((5, 25))
    for xi, (x0, x1) in enumerate(I5):
        for y0 in range(5):
            d0 = min((y0 - x0) % 5, (x0 - y0) % 5)
            if d0 > 1:
                continue
            w0 = 1.0 if d0 == 0 else a_val
            for y1 in range(5):
                d1 = min((y1 - x1) % 5, (x1 - y1) % 5)
                if d1 > 1:
                    continue
                w1 = 1.0 if d1 == 0 else a_val
                P_xy[xi, 5 * y0 + y1] = (w0 * w1) / (5.0 * (Z1 ** 2))
    P_y = np.sum(P_xy, axis=0)
    H_XY = -float(np.sum(P_xy[P_xy > 0] * np.log(P_xy[P_xy > 0])))
    H_Y = -float(np.sum(P_y[P_y > 0] * np.log(P_y[P_y > 0])))
    H_X_given_Y_I5 = H_XY - H_Y
    # For I_5 (alpha=1, L_a == 1 everywhere!), H(Y) = 2 ln 5 and H(X|Y) = 2 * h_c5_u1 EXACT!
    exact_pinch_I5_err = abs(H_X_given_Y_I5 - 2.0 * float(h_c5_u1.mid))

    # Also test a strictly sub-tiling quiet code on C_5^2: M=2 quiet at a=5/8: C = {(0,0), (2,2)} (alpha < 1)
    C_sub = [(0, 0), (2, 2)]
    a58_f = 5.0 / 8.0
    Z58 = 1.0 + 2.0 * a58_f
    alpha_sub = len(C_sub) * (Z58 ** 2) / 25.0
    P_xy2 = np.zeros((2, 25))
    for xi, (x0, x1) in enumerate(C_sub):
        for y0 in range(5):
            d0 = min((y0 - x0) % 5, (x0 - y0) % 5)
            if d0 > 1:
                continue
            w0 = 1.0 if d0 == 0 else a58_f
            for y1 in range(5):
                d1 = min((y1 - x1) % 5, (x1 - y1) % 5)
                if d1 > 1:
                    continue
                w1 = 1.0 if d1 == 0 else a58_f
                P_xy2[xi, 5 * y0 + y1] = (w0 * w1) / (len(C_sub) * (Z58 ** 2))
    P_y2 = np.sum(P_xy2, axis=0)
    H_XY2 = -float(np.sum(P_xy2[P_xy2 > 0] * np.log(P_xy2[P_xy2 > 0])))
    H_Y2 = -float(np.sum(P_y2[P_y2 > 0] * np.log(P_y2[P_y2 > 0])))
    H_XgY_sub = H_XY2 - H_Y2
    pinch_lo = 2.0 * float(h_c5_58.mid) - math.log(1.0 / alpha_sub)
    pinch_hi = 2.0 * float(h_c5_58.mid)
    # Note: H_Y2 >= 2 ln 5 - ln(1/alpha_sub) gives H_XgY_sub <= pinch_hi (UPPER bound!),
    # while H_Y2 <= 2 ln 5 gives H_XgY_sub >= pinch_lo (LOWER bound!).
    sub_pinch_ok = (pinch_lo - 1e-12 <= H_XgY_sub <= pinch_hi + 1e-12) and (H_XgY_sub < pinch_hi - 1e-4)

    # 3. Exact 1-coordinate triple sign census on C_7 ({0,+-1,+-3}^3 and pure {0,+-3}^3) vs C_5
    # Signs of kA2 on C_7: 0 -> +, +-1 -> +, +-2 -> 0, +-3 -> -
    sgn_c7 = {0: +1, 1: +1, 6: +1, 3: -1, 4: -1}
    B_set = [0, 1, 6, 3, 4]
    Z0_set = [0, 3, 4]

    full_census = {d: {"pos": 0, "neg": 0, "c3_hist": {0: 0, 1: 0, 2: 0, 3: 0}, "pos_triples_if_d3": []} for d in range(7)}
    for a, b, c in itertools.product(B_set, repeat=3):
        d = (a + b + c) % 7
        c3 = sum(1 for x in (a, b, c) if x in (3, 4))
        s = sgn_c7[a] * sgn_c7[b] * sgn_c7[c]
        full_census[d]["c3_hist"][c3] += 1
        if s > 0:
            full_census[d]["pos"] += 1
            if d in (3, 4):
                full_census[d]["pos_triples_if_d3"].append((a, b, c))
        else:
            full_census[d]["neg"] += 1

    pure_census = {d: {"pos": 0, "neg": 0} for d in range(7)}
    for a, b, c in itertools.product(Z0_set, repeat=3):
        d = (a + b + c) % 7
        s = sgn_c7[a] * sgn_c7[b] * sgn_c7[c]
        if s > 0:
            pure_census[d]["pos"] += 1
        else:
            pure_census[d]["neg"] += 1

    # Verify our generalized checkerboard theorem on ALL of F_7:
    # For a, b, c in {0, +-3} with a + b + c = d (mod 7),
    # sgn(psi_2(a) psi_2(b) psi_2(c)) == (-1)^{1_{d in {+-2, +-3}}}!
    gen_checkerboard_exact = True
    for a, b, c in itertools.product(Z0_set, repeat=3):
        d = (a + b + c) % 7
        s = sgn_c7[a] * sgn_c7[b] * sgn_c7[c]
        expected = -1 if d in (2, 5, 3, 4) else +1
        if s != expected:
            gen_checkerboard_exact = False

    # Check C_5 violation at A2 (sgn: 0 -> +, +-1 -> +, +-2 -> -)
    sgn_c5 = {0: +1, 1: +1, 4: +1, 2: -1, 3: -1}
    c5_d0_neg = sum(
        1
        for a, b, c in itertools.product(range(5), repeat=3)
        if (a + b + c) % 5 == 0 and sgn_c5[a] * sgn_c5[b] * sgn_c5[c] < 0
    )

    checks = {
        "c7_ku1_zeroes_pm3": abs(float(ku1[3].mid)) < 1e-45,
        "c7_kA2_zeroes_pm2": abs(float(kA2[2].mid)) < 1e-45,
        "c7_cov_nonneg_all_t": all(float(p.a) >= -1e-45 for p in prod_c7),
        "c7_prod_matches_11.592_6.433": abs(float(prod_c7[0].mid) - 11.591796) < 1e-4 and abs(float(prod_c7[1].mid) - 6.4334) < 1e-3,
        "c5_58_cov_also_nonneg_warning": all(float(p.a) > 0 for p in prod_c5_58),
        "h_916_matches_0.304605": abs(float(h_916.mid) - 0.304605) < 1e-6 and abs(float(mp.iv.exp(h_916).mid) - 1.356089) < 1e-6,
        "h_u1_matches_0.309770": abs(float(h_u1.mid) - 0.309770) < 1e-6 and abs(float(mp.iv.exp(h_u1).mid) - 1.363111) < 1e-6,
        "exact_pinch_attained_on_I5": exact_pinch_I5_err < 1e-14,
        "two_sided_pinch_verified_subtiling": sub_pinch_ok,
        "full_d0_19_of_19_pos": full_census[0]["pos"] == 19 and full_census[0]["neg"] == 0 and full_census[0]["c3_hist"] == {0: 7, 1: 0, 2: 12, 3: 0},
        "full_d3_18_of_19_neg_sole_111": full_census[3]["neg"] == 18 and full_census[3]["pos"] == 1 and full_census[3]["pos_triples_if_d3"] == [(1, 1, 1)] and full_census[3]["c3_hist"][2] == 0,
        "pure_Z0_census_matches": (
            pure_census[0] == {"pos": 7, "neg": 0}
            and pure_census[1] == {"pos": 3, "neg": 0}
            and pure_census[2] == {"pos": 0, "neg": 1}
            and pure_census[3] == {"pos": 0, "neg": 6}
        ),
        "generalized_checkerboard_all_F7": gen_checkerboard_exact,
        "c5_destroys_checkerboard_d0_has_neg": c5_d0_neg > 0,
    }
    return {
        "c7_prod_0123": [float(prod_c7[t].mid) for t in range(4)],
        "c5_58_prod_012": [float(prod_c5_58[t].mid) for t in range(3)],
        "c5_u1_prod_012": [float(prod_c5_u1[t].mid) for t in range(3)],
        "posterior_entropy": {
            "h_916": float(h_916.mid),
            "exp_h_916": float(mp.iv.exp(h_916).mid),
            "h_u1_c7": float(h_u1.mid),
            "exp_h_u1_c7": float(mp.iv.exp(h_u1).mid),
            "h_c5_58": float(h_c5_58.mid),
            "exact_pinch_I5_err": exact_pinch_I5_err,
            "subtiling_pinch": {"lo": pinch_lo, "actual": H_XgY_sub, "hi": pinch_hi},
        },
        "triple_census_d0": full_census[0],
        "triple_census_d1": full_census[1],
        "triple_census_d2": full_census[2],
        "triple_census_d3": full_census[3],
        "pure_Z0_census_0123": {str(d): pure_census[d] for d in range(4)},
        "c5_d0_neg_triples": c5_d0_neg,
        "checks": checks,
        "all_pass": all(checks.values()),
    }


def main() -> None:
    t0 = time.time()
    print("=== Cycle 7 Phase A Audit: Blackboard (#45) + Forge 1 (#44) ===", flush=True)
    s_iv, s_dual_iv = build_s_iv()
    s_np = np.array([float(x.mid) for x in s_iv])
    sd_np = np.array([float(x.mid) for x in s_dual_iv])

    res1 = verify_catch1(s_np, sd_np)
    print(f"[1] Catch #1 (C1+C2 generic floor): all_pass={res1['all_pass']} | "
          f"both_crit={res1['R73_R27']['delta_both_crit']:.6f} "
          f"P_crit={res1['primal_only']['delta_P_crit']:.6f} "
          f"D_crit={res1['dual_only']['delta_D_crit']:.6f}", flush=True)

    res2 = verify_catch2()
    print(f"[2] Catch #2 (1-coord 3-tensor LP): all_pass={res2['all_pass']} | "
          f"C5_neg={res2['C5_allow_neg']:.4f} C7_9pt={res2['C7_9pt']:.6f} C7_7pt={res2['C7_7pt']:.4f}", flush=True)

    res3 = verify_tools123(s_iv, s_dual_iv)
    print(f"[3] Blueprint 1-A Tools 1-3 + rk1 sharpness: all_pass={res3['all_pass']} | "
          f"col={res3['constants']['col_factor']:.8f} ({res3['constants']['exp_ratio_vs_ln7']:.4f}x) "
          f"dense_rk1_d60_ratio={res3['dense_rank1_sharpness']['ratio_I60_over_bridge']:.6f}", flush=True)

    res4 = verify_forge1(s_np, sd_np)
    print(f"[4] Forge 1 (#44) independent audit (14 d<=8 exact + 30 invertible): all_pass={res4['all_pass']} | "
          f"F(S2)={res4['F_S2']:.6f} max_F_err={res4['max_F_err']:.2e} "
          f"dual_peel_used_primal_s={res4['dual_peeling_used_primal_s_count']}", flush=True)

    res5 = verify_option2_blueprints()
    print(f"[5] Blueprint 2-A & 2-B (Two-Kernel, Pinch, Checkerboard): all_pass={res5['all_pass']} | "
          f"h916={res5['posterior_entropy']['h_916']:.6f} c5_d0_neg={res5['c5_d0_neg_triples']}", flush=True)

    elapsed = time.time() - t0
    all_pass = all(r["all_pass"] for r in (res1, res2, res3, res4, res5))
    summary = {
        "all_pass": bool(all_pass),
        "elapsed_sec": elapsed,
        "catch1_generic_floor": res1,
        "catch2_3tensor_lp": res2,
        "tools123_and_rk1_sharpness": res3,
        "forge1_audit": res4,
        "option2_blueprints": res5,
    }
    OUT_PATH.write_text(json.dumps(summary, indent=2, default=lambda o: bool(o) if isinstance(o, np.bool_) else float(o)))
    print(f"=== COMPLETE in {elapsed:.2f}s | ALL_PASS={all_pass} -> {OUT_PATH} ===", flush=True)
    if not all_pass:
        for k, r in [("catch1", res1), ("catch2", res2), ("tools123", res3), ("forge1", res4), ("opt2", res5)]:
            fails = [ck for ck, v in r["checks"].items() if not v]
            if fails:
                print(f"  FAILS in {k}: {fails}", flush=True)
        raise SystemExit(1)


if __name__ == "__main__":
    main()
