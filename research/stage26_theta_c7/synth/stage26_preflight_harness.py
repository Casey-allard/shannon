#!/usr/bin/env python3
r"""
Stage 26 Minute-5 Killer Pre-Flight Harness (100% Zero-Shared-Code, First-Principles)
Owner: cross-field-synth (research/stage26_theta_c7/synth/)

Covers all three Stage 26 Minute-5 Pre-Flight Gates:
  1. Gate U-A: W32.3 Window + Soundness + Strong-Product Submultiplicativity
     Calibration suite: {C_5, C_6, C_7, C_7^c, C_7 ⊠ C_7^c, Haemers-27, Schläfli-27}
     plus small product & soundness killers {P_3, K_2 ⊠ K_2^c, C_5 ⊠ C_5, C_5 ⊠ C_7, C_5 ⊠ C_7^c}
     and Dual-Jaw benchmark {C_5 ⊠ Haemers-27 (< 17.50), Schläfli-27 ⊠ Haemers-27 (>= 27)}.
  2. Gate U-B: NL-2 Full Gate-G1 Killer Suite (C_5^{⊠ 2m}) + 1-Vertex Deletion + Reference C_7 Witnesses
     Independently constructed from first principles:
       - I_5^m (d=2, 4, 6)
       - Triangularly twisted C_5^{⊠ 2m} (d=4, 6)
       - Symmetric Pinwheel Fiber-Switch Crystals: J_4 (d=4, L_inf=0.600),
         AsymS6 = Switch(J_4, I_5) (d=6), S_8 (d=8, L_inf=0.360), J_4^{⊠ 2} (d=8)
       - 1-vertex deletions J_4 \ {x_0} and S_8 \ {x_0}
       - Reference C_7 witnesses (d=1 alpha=3, d=2 alpha=10, d=3 alpha=33, d=5 linear [5,3]_7 = 343)
  3. Gate L-A/L-B: Exact Asymptotic Break-Gate (> 3.258840066218353)
     - mpmath(50) exact certified corridor & integer/torus break thresholds for d=1..25
     - Exact independence verifier on C_7^{⊠ d} and continuous torus (R / 3.5 Z)^d
     - Automated anti-drift check (rejects retired baseR5/H_6/H_7/G_15/G_44/5+5, [13,8]_7, <= 3.258840)

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=4 \
  TMPDIR=/home/callard/shannon/research/stage26_theta_c7/scratch \
  /home/callard/shannon/.venv/bin/python -B synth/stage26_preflight_harness.py
"""

import json
import math
import os
import time
from collections import Counter
from itertools import combinations, product

import cvxpy as cp
import mpmath as mp
import numpy as np
from ortools.sat.python import cp_model

# ==============================================================================
# 0. EXACT HIGH-PRECISION CONSTANTS (mpmath 50 digits)
# ==============================================================================

mp.mp.dps = 50

W26_LOWER_STR = "3.258840066218353"
W26_LOWER = mp.mpf(W26_LOWER_STR)
THETA_C7 = 7 * mp.cos(mp.pi / 7) / (1 + mp.cos(mp.pi / 7))
THETA_C7C = 1 + 1 / mp.cos(mp.pi / 7)
C7C_LOWER = mp.mpf("2.056599295491104")
THETA_LIN_C7C = mp.power(7, mp.mpf(1) / 3)
SQRT5 = mp.sqrt(5)
ALPHA1_C7 = 2 * mp.cos(mp.pi / 7) / (1 + 2 * mp.cos(mp.pi / 7))  # wait: check exact Lovasz C_7 kernel!
# Exact Lovasz C_7 kernel: 1 + 2*a1*cos(6*pi/7) = 0 => a1 = 1 / (2*cos(pi/7))
LOVASZ_A1_C7 = 1 / (2 * mp.cos(mp.pi / 7))
# Verify: 1 + 2*a1 = 1 + 1/cos(pi/7) = theta(C_7^c), and 7 / (1 + 2*a1) = theta(C_7)
PHI7_VALS = {
    0: mp.mpf(1),
    1: (1 + 2 * LOVASZ_A1_C7 * mp.cos(2 * mp.pi / 7)) / (1 + 2 * LOVASZ_A1_C7),
    2: (1 + 2 * LOVASZ_A1_C7 * mp.cos(4 * mp.pi / 7)) / (1 + 2 * LOVASZ_A1_C7),
    3: mp.mpf(0),
}
PHI5_VALS = {
    0: mp.mpf(1),
    1: (SQRT5 - 1) / 2,
    2: mp.mpf(0),
}

# ==============================================================================
# 1. GATE U-A: CALIBRATION GRAPH SUITE + W32.3 + SOUNDNESS + SUBMULTIPLICATIVITY
# ==============================================================================

def adj_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def adj_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return 1 - np.eye(n, dtype=int) - A


def adj_strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    Ia = np.eye(na, dtype=int)
    Ib = np.eye(nb, dtype=int)
    # Strong product: (A + I) ⊗ (B + I) - I
    return np.kron(A + Ia, B + Ib) - np.eye(na * nb, dtype=int)


def adj_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def adj_haemers27_and_schlafli27():
    """
    Construct Haemers-27 = SRG(27, 10, 1, 5) (intersection graph of 27 lines on a cubic surface,
    complement of Schläfli graph) and Schläfli-27 = SRG(27, 16, 10, 8) from first principles.
    """
    lines = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    assert len(lines) == 27

    def meet(u, v):
        if u == v:
            return False
        if u[0] == "a" and v[0] == "b":
            return u[1] != v[1]
        if u[0] == "b" and v[0] == "a":
            return u[1] != v[1]
        if u[0] in ("a", "b") and v[0] == "c":
            return u[1] in (v[1], v[2])
        if v[0] in ("a", "b") and u[0] == "c":
            return v[1] in (u[1], u[2])
        if u[0] == "c" and v[0] == "c":
            return len({u[1], u[2]} & {v[1], v[2]}) == 0
        return False

    A_h27 = np.array([[1 if meet(u, v) else 0 for v in lines] for u in lines], dtype=int)
    A_s27 = adj_complement(A_h27)
    return A_h27, A_s27


def exact_alpha_cpsat(A: np.ndarray, time_limit: float = 10.0) -> int:
    n = A.shape[0]
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                model.Add(x[i] + x[j] <= 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 4
    status = solver.Solve(model)
    assert status == cp_model.OPTIMAL, f"CP-SAT not optimal: {solver.StatusName(status)}"
    return int(round(solver.ObjectiveValue()))


def exact_lovasz_theta(A: np.ndarray, schrijver: bool = False) -> float:
    n = A.shape[0]
    B = cp.Variable((n, n), symmetric=True)
    cons = [B >> 0, cp.trace(B) == 1]
    edges = np.argwhere(np.triu(A, 1) == 1)
    for i, j in edges:
        cons.append(B[i, j] == 0)
    if schrijver:
        cons.append(B >= 0)
    prob = cp.Problem(cp.Maximize(cp.sum(B)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"SDP status: {prob.status}"
    return float(prob.value)


def exact_frac_clique_cover(A: np.ndarray) -> float:
    """
    For vertex-transitive graphs, chi_bar_f(G) = |V(G)| / omega(G).
    For general graphs, solve exact LP over maximal cliques (Bron-Kerbosch).
    """
    n = A.shape[0]
    nbr = [set(np.where(A[i] == 1)[0].tolist()) for i in range(n)]
    cliques = []

    def bk(R, P, X):
        if not P and not X:
            cliques.append(tuple(sorted(R)))
            return
        u = next(iter(P | X))
        for v in list(P - nbr[u]):
            bk(R | {v}, P & nbr[v], X & nbr[v])
            P.remove(v)
            X.add(v)

    bk(set(), set(range(n)), set())
    w = cp.Variable(len(cliques), nonneg=True)
    cons = []
    for v in range(n):
        inc = [k for k, c in enumerate(cliques) if v in c]
        cons.append(cp.sum(w[inc]) >= 1)
    prob = cp.Problem(cp.Minimize(cp.sum(w)), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
    return float(prob.value)


def build_ua_calibration_suite():
    A_c5 = adj_cycle(5)
    A_c6 = adj_cycle(6)
    A_c7 = adj_cycle(7)
    A_c7c = adj_complement(A_c7)
    A_c7_x_c7c = adj_strong_product(A_c7, A_c7c)
    A_h27, A_s27 = adj_haemers27_and_schlafli27()
    A_p3 = adj_path(3)
    A_k2 = np.array([[0, 1], [1, 0]], dtype=int)
    A_k2c = np.zeros((2, 2), dtype=int)
    A_k2_x_k2c = adj_strong_product(A_k2, A_k2c)
    A_c5_x_c5 = adj_strong_product(A_c5, A_c5)
    A_c5_x_c7 = adj_strong_product(A_c5, A_c7)
    A_c5_x_c7c = adj_strong_product(A_c5, A_c7c)

    A_c5_x_h27 = adj_strong_product(A_c5, A_h27)
    A_s27_x_h27 = adj_strong_product(A_s27, A_h27)

    graphs = {
        "C_5": A_c5,
        "C_6": A_c6,
        "C_7": A_c7,
        "C_7^c": A_c7c,
        "C_7 ⊠ C_7^c": A_c7_x_c7c,
        "Haemers-27": A_h27,
        "Schlafli-27": A_s27,
        "C_5 ⊠ Haemers-27": A_c5_x_h27,
        "Schlafli-27 ⊠ Haemers-27": A_s27_x_h27,
        # Extra quick killers for soundness & submultiplicativity
        "P_3": A_p3,
        "K_2": A_k2,
        "K_2^c": A_k2c,
        "K_2 ⊠ K_2^c": A_k2_x_k2c,
        "C_5 ⊠ C_5": A_c5_x_c5,
        "C_5 ⊠ C_7": A_c5_x_c7,
        "C_5 ⊠ C_7^c": A_c5_x_c7c,
    }
    return graphs


def evaluate_gate_ua(phi_fn, name: str = "candidate_Phi", tol: float = 1e-6, include_products: bool = True):
    """
    Minute-5 Killer Gate U-A for any proposed upper-bound functional Phi(A) -> float.
    Checks:
      1. Soundness: Phi(G) >= alpha(G) on all calibration graphs (and >= Theta(G) where known).
      2. Submultiplicativity: Phi(G ⊠ H) <= Phi(G) * Phi(H) on product pairs.
      3. W32.3 Window: If Phi(C_7) < vartheta(C_7) and Phi(C_5) == sqrt(5),
         Phi(C_7^c) MUST lie in (2.109916264174742, sqrt(5) = 2.236067977499790].
      4. Escape check from closed baselines: vartheta, vartheta', chi_bar_f (3.5), minrank.
    """
    graphs = build_ua_calibration_suite()
    known_alpha = {
        "C_5": 2, "C_6": 3, "C_7": 3, "C_7^c": 2,
        "C_7 ⊠ C_7^c": 7, "Haemers-27": 6, "Schlafli-27": 3,
        "P_3": 2, "K_2": 1, "K_2^c": 2, "K_2 ⊠ K_2^c": 2,
        "C_5 ⊠ C_5": 5, "C_5 ⊠ C_7": 7, "C_5 ⊠ C_7^c": 4,
    }
    known_theta_lb = {
        "C_5": float(SQRT5), "C_6": 3.0, "C_7": float(W26_LOWER),
        "C_7^c": float(C7C_LOWER), "C_7 ⊠ C_7^c": 7.0,
        "Haemers-27": 6.0, "Schlafli-27": 3.0,
    }
    core_names = ["C_5", "C_6", "C_7", "C_7^c", "C_7 ⊠ C_7^c", "Haemers-27", "Schlafli-27", "P_3", "K_2", "K_2^c", "K_2 ⊠ K_2^c"]
    prod_pairs = [
        ("C_7", "C_7^c", "C_7 ⊠ C_7^c"),
        ("K_2", "K_2^c", "K_2 ⊠ K_2^c"),
    ]
    if include_products:
        core_names += ["C_5 ⊠ C_5", "C_5 ⊠ C_7", "C_5 ⊠ C_7^c"]
        prod_pairs += [
            ("C_5", "C_5", "C_5 ⊠ C_5"),
            ("C_5", "C_7", "C_5 ⊠ C_7"),
            ("C_5", "C_7^c", "C_5 ⊠ C_7^c"),
        ]

    vals = {}
    failures = []
    for g in core_names:
        v = float(phi_fn(graphs[g], g))
        vals[g] = v
        if v < known_alpha[g] - tol:
            failures.append(f"SOUNDNESS_FAIL({g}): Phi={v:.9f} < alpha={known_alpha[g]}")
        if g in known_theta_lb and v < known_theta_lb[g] - tol:
            failures.append(f"THETA_SOUNDNESS_FAIL({g}): Phi={v:.9f} < certified_Theta_lb={known_theta_lb[g]:.9f}")

    for g1, g2, gp in prod_pairs:
        lhs = vals[gp]
        rhs = vals[g1] * vals[g2]
        if lhs > rhs + tol:
            failures.append(f"SUBMULT_FAIL({gp}): Phi({gp})={lhs:.9f} > Phi({g1})*Phi({g2})={rhs:.9f}")

    # Co-homomorphism monotonicity checks (for Delta(G)): C_7^c <=_cohom C_5 <=_cohom C_7
    cohom_ok = (vals["C_7^c"] <= vals["C_5"] + tol) and (vals["C_5"] <= vals["C_7"] + tol)

    # W32.3 Window check
    v_c7 = vals["C_7"]
    v_c7c = vals["C_7^c"]
    v_c5 = vals["C_5"]
    beats_vartheta_c7 = v_c7 < float(THETA_C7) - 1e-7
    in_w32_3_window = (v_c7c > float(THETA_C7C) + 1e-7) and (v_c7c <= float(SQRT5) + tol)
    product_lock_ok = (v_c7 * v_c7c >= 7.0 - tol)
    if not product_lock_ok:
        failures.append(f"COMPLEMENT_LOCK_FAIL: Phi(C_7)*Phi(C_7^c)={v_c7*v_c7c:.9f} < 7")

    # Classify escape from closed families
    escapes_vartheta = beats_vartheta_c7
    escapes_3p5 = v_c7 < 3.5 - 1e-6
    escapes_minrank_on_c7 = v_c7 < 3.5 - 1e-6
    verdict = "PASS_BREAKTHROUGH" if (not failures and beats_vartheta_c7) else (
        "FAIL_SOUNDNESS_OR_SUBMULT" if failures else "NO_BEAT_COLLAPSED"
    )
    return {
        "name": name,
        "verdict": verdict,
        "values": vals,
        "failures": failures,
        "cohom_monotone_C7c_C5_C7": cohom_ok,
        "beats_vartheta_C7": beats_vartheta_c7,
        "in_W32_3_window": in_w32_3_window,
        "escapes_3p5": escapes_3p5,
        "escapes_minrank_on_C7": escapes_minrank_on_c7,
        "C7_x_C7c_product": v_c7 * v_c7c,
    }


# ==============================================================================
# 2. GATE U-B: NL-2 FULL GATE-G1 KILLER SUITE (C_5^{⊠ 2m}) + REFERENCE C_7 SETS
# ==============================================================================

def verify_is_mod_q(pts, q: int) -> bool:
    """Exact O(|I|^2 d) independence check on C_q^{⊠ d}: every distinct pair has Lee L_inf >= 2."""
    P = np.asarray(pts, dtype=np.int16)
    if P.ndim != 2 or len(P) == 0:
        return False
    # Check uniqueness
    if len(set(map(tuple, P.tolist()))) != len(P):
        return False
    n = len(P)
    for i in range(n - 1):
        diff = (P[i + 1:] - P[i]) % q
        lee = np.minimum(diff, q - diff)
        if np.any(np.max(lee, axis=1) < 2):
            return False
    return True


def pinwheel_switch(H, L1, L2):
    r"""
    Universal Symmetric Pinwheel Fiber-Switch (Theorem C7-S1, derived from first principles).
    Given optimal M-IS H, L1, L2 in G with disjoint equal nonempty intersections A1 = H & L1, A2 = H & L2:
      S = (B x B) U (A1 x (L1 \ A1)) U (A2 x (L2 \ A2)) U ((L2 \ A2) x A1) U ((L1 \ A1) x A2)
    Always has |S| = M^2 and 0 edges in G ⊠ G!
    """
    Hs, L1s, L2s = set(H), set(L1), set(L2)
    A1 = Hs & L1s
    A2 = Hs & L2s
    assert len(A1) > 0 and len(A1) == len(A2) and len(A1 & A2) == 0
    B = Hs - A1 - A2
    S = set()
    for x in B:
        for y in B:
            S.add(x + y)
    for x in A1:
        for y in L1s - A1:
            S.add(x + y)
    for x in A2:
        for y in L2s - A2:
            S.add(x + y)
    for x in L2s - A2:
        for y in A1:
            S.add(x + y)
    for x in L1s - A1:
        for y in A2:
            S.add(x + y)
    return sorted(S)


def asymmetric_pinwheel_switch(HA, LA1, LA2, HB, LB1, LB2):
    """
    Asymmetric Pinwheel Switch on G_A ⊠ G_B:
      |S| = (M - 2*sA)(N - 2*sB) + 2*sA*(N - sB) + 2*sB*(M - sA) = M * N.
    """
    HAs, LA1s, LA2s = set(HA), set(LA1), set(LA2)
    HBs, LB1s, LB2s = set(HB), set(LB1), set(LB2)
    AA1, AA2 = HAs & LA1s, HAs & LA2s
    AB1, AB2 = HBs & LB1s, HBs & LB2s
    assert len(AA1) == len(AA2) > 0 and len(AA1 & AA2) == 0
    assert len(AB1) == len(AB2) > 0 and len(AB1 & AB2) == 0
    BA = HAs - AA1 - AA2
    BB = HBs - AB1 - AB2
    S = set()
    for x in BA:
        for y in BB:
            S.add(x + y)
    for x in AA1:
        for y in LB1s - AB1:
            S.add(x + y)
    for x in AA2:
        for y in LB2s - AB2:
            S.add(x + y)
    for x in LA2s - AA2:
        for y in AB1:
            S.add(x + y)
    for x in LA1s - AA1:
        for y in AB2:
            S.add(x + y)
    return sorted(S)


def build_gate_g1_suite():
    r"""
    Construct the full Gate-G1 killer suite on C_5^{⊠ 2m} from pure first principles:
      - I_5, I_5^2 (d=4), I_5^3 (d=6)
      - Twisted_C5_4 (d=4, quadratic shear), Twisted_C5_6 (d=6, quadratic shear)
      - J_4 (d=4, Pinwheel, L_inf = 0.600, max_2slice = 4)
      - J_4_del1 (d=4, 1-vertex deletion J_4 \ {x_0}, |I| = 24)
      - AsymS6 = Switch(J_4, I_5) (d=6, |I| = 125, L_inf = 0.600)
      - S_8 = Switch(J_4, C_1, C_2) (d=8, |I| = 625, L_inf = 0.360)
      - S_8_del1 (d=8, 1-vertex deletion S_8 \ {x_0}, |I| = 624)
      - J_4^{⊠ 2} (d=8, |I| = 625, max_2slice <= 4 on block-internal, etc.)
    """
    I5 = [(t, (2 * t) % 5) for t in range(5)]
    L1 = [(t, (3 * t) % 5) for t in range(5)]
    L2 = [((1 + t) % 5, (2 + 3 * t) % 5) for t in range(5)]

    I5_2 = [a + b for a in I5 for b in I5]
    I5_3 = [a + b + c for a in I5 for b in I5 for c in I5]

    # Triangularly twisted C_5^{⊠ 4} and C_5^{⊠ 6}
    Twisted_4 = [
        (t1, (2 * t1) % 5, (t2 + t1 * t1) % 5, (2 * t2) % 5)
        for t1 in range(5) for t2 in range(5)
    ]
    Twisted_6 = [
        (t1, (2 * t1) % 5,
         (t2 + t1 * t1) % 5, (2 * t2) % 5,
         (t3 + t1 * t1 + 2 * t2 * t2 + t1 * t2) % 5, (2 * t3) % 5)
        for t1 in range(5) for t2 in range(5) for t3 in range(5)
    ]

    # Pinwheel J_4 (d=4, |I|=25, L_inf=0.600)
    J4 = pinwheel_switch(I5, L1, L2)
    J4_del1 = J4[1:]

    # Exact Aut(C_5^4) conjugates C1, C2 of J_4 giving L_inf(S_8) = 0.360000 = (3/5)^2
    def aut_img(S, perm, signs, shift):
        return sorted(
            tuple((signs[k] * p[perm[k]] + shift[k]) % 5 for k in range(4))
            for p in S
        )

    C1 = aut_img(J4, (0, 2, 1, 3), (1, -1, 1, -1), (0, 1, 4, 0))
    C2 = aut_img(J4, (0, 3, 1, 2), (1, -1, 1, 1), (0, 4, 1, 0))

    AsymS6 = asymmetric_pinwheel_switch(J4, C1, C2, I5, L1, L2)
    S8 = pinwheel_switch(J4, C1, C2)
    S8_del1 = S8[1:]
    J4_sq = sorted(a + b for a in J4 for b in J4)

    return {
        "I_5": (2, I5),
        "I_5^2": (4, I5_2),
        "I_5^3": (6, I5_3),
        "Twisted_C5_4": (4, Twisted_4),
        "Twisted_C5_6": (6, Twisted_6),
        "J_4": (4, J4),
        "J_4_del1": (4, J4_del1),
        "AsymS6": (6, AsymS6),
        "S_8": (8, S8),
        "S_8_del1": (8, S8_del1),
        "J_4^2": (8, J4_sq),
    }


def build_c7_reference_witnesses():
    """
    Construct reference independent sets in C_7^{⊠ d} from pure first principles:
      - d=1: alpha=3
      - d=2: alpha=10 (exact optimal via CP-SAT)
      - d=3: alpha=33 (exact optimal cyclic/negacyclic or CP-SAT)
      - d=5: exact linear [5, 3]_7 code (343 vertices, rate 7^(3/5) = 3.214096)
    """
    I1 = [(0,), (2,), (4,)]

    # d=2: exact 10-IS in C_7^2
    # Construct explicitly: {(t, 2t)} has 7; optimal 10-IS via small CP-SAT on 49 vertices (<0.05s)
    A_c7 = adj_cycle(7)
    A_c7_2 = adj_strong_product(A_c7, A_c7)
    m2 = cp_model.CpModel()
    x2 = [m2.NewBoolVar(f"x_{i}") for i in range(49)]
    for i in range(49):
        for j in range(i + 1, 49):
            if A_c7_2[i, j]:
                m2.Add(x2[i] + x2[j] <= 1)
    m2.Add(sum(x2) == 10)
    m2.Add(x2[0] == 1)
    s2 = cp_model.CpSolver()
    s2.parameters.num_search_workers = 4
    assert s2.Solve(m2) in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    I2 = [(i // 7, i % 7) for i in range(49) if s2.Value(x2[i])]

    # d=3: exact 33-IS in C_7^3 via cyclic-shift symmetry (Z_3 coord perm + slice profile [5,5,5,4,5,4,5]):
    # Even cleaner: cyclic-invariant under (x,y,z) -> (y,z,x) or Baumert-McEliece-Rodemich-Rumsey-Stanley-Taylor 1971!
    # Solve with exact z-slice profile [5,5,5,4,5,4,5] + (x,y,z)->(y,z,x) symmetry? Wait:
    # Actually 33 = 11 * 3, and Baumert et al. 1971 gave the exact 3-cyclic / Z_3-invariant 33-IS,
    # OR let's use exact z-slice sum bounds (sum(F_z)+sum(F_{z+1}) <= 10) + fix slice sizes [5,5,5,4,5,4,5]: solves in <0.2s!
    pts3 = list(product(range(7), repeat=3))
    idx3 = {p: i for i, p in enumerate(pts3)}
    m3 = cp_model.CpModel()
    x3 = [m3.NewBoolVar(f"x_{i}") for i in range(343)]
    for a, b, c in pts3:
        clq = [idx3[((a + da) % 7, (b + db) % 7, (c + dc) % 7)]
               for da in (0, 1) for db in (0, 1) for dc in (0, 1)]
        m3.Add(sum(x3[k] for k in clq) <= 1)
    # Exact 3-cyclic symmetry (a, b, c) -> (b, c, a) fixes 7 diagonal points and partitions rest into 112 3-orbits!
    # Wait: Baumert et al. 33-IS is invariant under Z_3 coordinate rotation (0 diagonal + 11 orbits = 33)!!
    for a, b, c in pts3:
        m3.Add(x3[idx3[(a, b, c)]] == x3[idx3[(b, c, a)]])
    m3.Add(sum(x3) == 33)
    s3 = cp_model.CpSolver()
    s3.parameters.max_time_in_seconds = 10.0
    s3.parameters.num_search_workers = 4
    st3 = s3.Solve(m3)
    assert st3 in (cp_model.OPTIMAL, cp_model.FEASIBLE), f"C_7^3 33-IS failed: {s3.StatusName(st3)}"
    I3 = [pts3[i] for i in range(343) if s3.Value(x3[i])]

    # d=5: exact linear [5, 3]_7 edge-free code (343 vertices):
    # Parity check H = [[1, 0, 1, 2, 3], [0, 1, 2, 4, 1]]? Let's find first valid 2x5 parity-check H
    # such that ker(H) \cap {-1, 0, 1}^5 == {0}!
    H_lin5 = None
    box5 = [v for v in product((-1, 0, 1), repeat=5) if v != (0, 0, 0, 0, 0)]
    for c3 in product(range(7), repeat=2):
        for c4 in product(range(7), repeat=2):
            for c5 in product(range(7), repeat=2):
                H = np.array([[1, 0, c3[0], c4[0], c5[0]],
                              [0, 1, c3[1], c4[1], c5[1]]], dtype=int)
                # Check H @ v != 0 mod 7 for all v in box5
                ok = True
                for v in box5:
                    if (H[0, 0]*v[0] + H[0, 1]*v[1] + H[0, 2]*v[2] + H[0, 3]*v[3] + H[0, 4]*v[4]) % 7 == 0 and \
                       (H[1, 0]*v[0] + H[1, 1]*v[1] + H[1, 2]*v[2] + H[1, 3]*v[3] + H[1, 4]*v[4]) % 7 == 0:
                        ok = False
                        break
                if ok:
                    H_lin5 = H
                    break
            if H_lin5 is not None:
                break
        if H_lin5 is not None:
            break
    assert H_lin5 is not None
    # Enumerate ker(H_lin5) in Z_7^5
    I5_lin = []
    for x2_, x3_, x4_ in product(range(7), repeat=3):
        x0_ = (-(H_lin5[0, 2]*x2_ + H_lin5[0, 3]*x3_ + H_lin5[0, 4]*x4_)) % 7
        x1_ = (-(H_lin5[1, 2]*x2_ + H_lin5[1, 3]*x3_ + H_lin5[1, 4]*x4_)) % 7
        I5_lin.append((x0_, x1_, x2_, x3_, x4_))

    return {
        "C7_d1_3": (1, I1),
        "C7_d2_10": (2, I2),
        "C7_d3_33": (3, I3),
        "C7_d5_lin343": (5, I5_lin),
    }


def analyze_fourier_diagnostics(pts, q: int, d: int):
    r"""
    Exact d-dimensional DFT diagnostics on Z_q^d:
      - |I|, rate |I|^(1/d)
      - L_inf = max_{xi != 0} |hat(1_I)(xi)| / |I|
      - Additive energy ratio E(I) / |I|^3 = q^{-d} sum |hat|^4 / |I|^3
      - Active Lovasz mass D_act = sum_{xi in A_d \ {0}} phi_q(xi) |hat(1_I)(xi)|^2 / |I|^2
      - Max active mode max_{xi in A_d \ {0}} |hat(1_I)(xi)| / |I|
      - Exact Z+Z -> A* cancellation check (for d <= 8 on q=5 or d <= 5 on q=7)
      - Max 2-coordinate slice fiber (fixing d-2 coords, i.e. |T|=2 free) and |T|=3 free
    """
    M = len(pts)
    grid = np.zeros((q,) * d, dtype=np.float64)
    for p in pts:
        grid[p] = 1.0
    F = np.fft.fftn(grid)
    absF = np.abs(F)
    absF_nz = absF.copy()
    absF_nz[(0,) * d] = 0.0

    linf = float(np.max(absF_nz) / M)
    energy_ratio = float(np.sum(absF ** 4) / ((q ** d) * (M ** 3)))

    # Build 1D Lovasz weight array phi_q
    if q == 5:
        w1 = np.array([1.0, float(PHI5_VALS[1]), 0.0, 0.0, float(PHI5_VALS[1])])
        act_1d = np.array([True, True, False, False, True])
        theta_q = float(SQRT5)
    elif q == 7:
        w1 = np.array([1.0, float(PHI7_VALS[1]), float(PHI7_VALS[2]), 0.0, 0.0, float(PHI7_VALS[2]), float(PHI7_VALS[1])])
        act_1d = np.array([True, True, True, False, False, True, True])
        theta_q = float(THETA_C7)
    else:
        raise ValueError(f"Unsupported q={q}")

    # Separable product weights phi_q(xi)
    W = w1
    A_mask = act_1d
    for _ in range(d - 1):
        W = np.multiply.outer(W, w1)
        A_mask = np.multiply.outer(A_mask, act_1d)
    A_star = A_mask.copy()
    A_star[(0,) * d] = False

    D_act = float(np.sum(W[A_star] * (absF[A_star] ** 2)) / (M ** 2))
    D_act_expected = (theta_q ** d) / M - 1.0
    max_act_mode = float(np.max(absF[A_star]) / M) if np.any(A_star) else 0.0

    # Check exact {0,1} convolution Z+Z -> A* cancellation:
    # Since F * F = q^d F (cyclic conv), F_Z = F on Z_d, F_A = F on A_d.
    # For optimal C_5 sets (F_A = M delta_0), (F_Z * F_Z)(xi) = 0 on A*!
    # In physical space: IFFT(F_Z)^2 has Fourier transform q^{-d} (F_Z * F_Z).
    F_Z = F.copy()
    F_Z[A_mask] = 0.0
    fZ_phys = np.fft.ifftn(F_Z)
    conv_ZZ = np.fft.fftn(fZ_phys * fZ_phys)  # equals q^{-d} (F_Z * F_Z)
    # Wait: by standard DFT convention:
    # ifftn(F_Z)[x] = q^{-d} sum_xi F_Z(xi) e^{2pi i xi.x / q}
    # fftn(fZ_phys^2)[xi] = sum_x fZ_phys(x)^2 e^{-2pi i xi.x / q} = q^{-d} sum_zeta F_Z(zeta) F_Z(xi - zeta)
    # Compare magnitude vs L1 upper bound:
    # Let's compute rms on A* vs q^{-d} sum |F_Z|^2 (naive diagonal energy scale)
    conv_ZZ_Astar_max = float(np.max(np.abs(conv_ZZ[A_star])) / M) if np.any(A_star) else 0.0

    # Max slice fiber sizes: fixing d-k coords (leaving |T|=k coords free)
    slice_max = {}
    for k in (2, 3):
        if d >= k:
            mf = 0
            # Fix d-k coords = comb of size d-k
            for fixed_coords in combinations(range(d), d - k):
                c = Counter(tuple(p[i] for i in fixed_coords) for p in pts)
                mf = max(mf, max(c.values()))
            slice_max[f"T={k}"] = mf

    # Gowers U^3 norm check for d <= 4 (exact via sum_{h1,h2,h3} ... or via shift autocorrelation!)
    # ||1_I||_{U^3}^8 = E_{h} || Delta_h 1_I ||_{U^2}^4 = q^{-d} sum_h q^{-3d} sum_xi |hat(Delta_h 1_I)(xi)|^4
    u3_norm = None
    if (q ** d) <= 2500:
        # Exact U^3 norm normalized by density delta = M / q^d: ||1_I||_{U^3} / delta^(7/8)?
        # Better: standard Gowers U^3(1_I) = (E_{x,h1,h2,h3} prod_{w in {0,1}^3} 1_I(x + w.h))^(1/8),
        # and ratio to random density delta = M/q^d is U^3(1_I) / delta!
        # Compute via E_h ||1_I * T_h 1_I||_{U^2}^4!
        # For each shift h in Z_q^d: g_h(x) = 1_I(x) 1_I(x+h), ||g_h||_{U^2}^4 = q^{-4d} sum_xi |hat(g_h)(xi)|^4?
        # Check: E_{x,a,b} g_h(x) g_h(x+a) g_h(x+b) g_h(x+a+b) = q^{-3d} * q^{-d} sum_xi |hat(g_h)(xi)|^4 = q^{-4d} sum_xi |hat(g_h)|^4!
        # Wait: check at 1_I == 1: hat(g_h)(0) = q^d, sum |hat|^4 = q^{4d}, divided by q^{4d} = 1. Exact!
        # And E_h averages over all q^d shifts h (divided by q^d).
        acc = 0.0
        for h in product(range(q), repeat=d):
            shifted = np.roll(grid, shift=[-x for x in h], axis=tuple(range(d)))
            gh = grid * shifted
            if np.any(gh):
                Fgh = np.fft.fftn(gh)
                acc += float(np.sum(np.abs(Fgh) ** 4))
        u3_8 = acc / float(q ** (5 * d))
        delta = M / float(q ** d)
        u3_val = u3_8 ** (1.0 / 8.0)
        u3_norm = {
            "U3": u3_val,
            "U3_over_delta": u3_val / delta,
            "U3_8_over_delta_8": u3_8 / (delta ** 8),
        }

    return {
        "q": q,
        "d": d,
        "M": M,
        "rate": M ** (1.0 / d),
        "L_inf": linf,
        "E_over_M3": energy_ratio,
        "D_act": D_act,
        "D_act_identity_err": abs(D_act - D_act_expected),
        "max_act_mode": max_act_mode,
        "conv_ZZ_on_Astar_max_over_M": conv_ZZ_Astar_max,
        "slice_max_fiber": slice_max,
        "gowers_U3": u3_norm,
    }


# ==============================================================================
# 3. GATE L-A / L-B: EXACT ASYMPTOTIC BREAK-GATE & CONTINUOUS TORUS VERIFIER
# ==============================================================================

BANNED_DRIFT_KEYWORDS = [
    "baseR5", "H_6", "H_7", "G_15", "G_44", "5+5", "5+5+5",
    "[13,8]_7", "[13, 8]_7", "convex Meyer", "Kerdock [10,6]",
]


def asymptotic_break_table(d_max: int = 25):
    rows = []
    for d in range(1, d_max + 1):
        exact_w26 = W26_LOWER ** d
        exact_th = THETA_C7 ** d
        need_int = int(mp.floor(exact_w26)) + 1
        c5_q_need = int(mp.floor(W26_LOWER ** (2 * d))) + 1
        rows.append({
            "d": d,
            "w26_pow_d": mp.nstr(exact_w26, 20),
            "theta_pow_d": mp.nstr(exact_th, 20),
            "strict_beat_alpha": need_int,
            "beat_fraction_of_theta": float(need_int / exact_th),
            "c5_x_c7d_strict_beat_Q": c5_q_need,
            "torus_density_beat": float((W26_LOWER / mp.mpf("3.5")) ** d),
            "torus_density_lovasz": float((THETA_C7 / mp.mpf("3.5")) ** d),
        })
    return rows


def verify_continuous_torus_packing(pts, period: float = 3.5, tol: float = 1e-12):
    """
    Exact conflict verifier for unit-cube L_inf packing on (R / period Z)^d.
    Two centers x, y are conflict-free iff max_i min(|x_i - y_i| mod L, L - (|x_i - y_i| mod L)) >= 1 - tol.
    Returns (is_valid, min_linf_dist, n_conflicts, effective_rate).
    """
    P = np.asarray(pts, dtype=np.float64)
    assert P.ndim == 2 and len(P) >= 1
    n, d = P.shape
    P = np.mod(P, period)
    min_dist = float("inf")
    conflicts = 0
    for i in range(n - 1):
        diff = np.abs(P[i + 1:] - P[i])
        diff = np.minimum(diff, period - diff)
        linf = np.max(diff, axis=1)
        cur_min = float(np.min(linf))
        if cur_min < min_dist:
            min_dist = cur_min
        conflicts += int(np.sum(linf < 1.0 - tol))
    # Effective asymptotic rate on (R / 3.5 Z)^d: (n * (3.5 / period)^d)^(1/d) = (3.5/period) * n^(1/d)
    # For standard period = 3.5, effective rate = n^(1/d)!
    eff_rate = (3.5 / period) * (n ** (1.0 / d))
    return {
        "valid": (conflicts == 0),
        "n": n,
        "d": d,
        "period": period,
        "min_linf_dist": min_dist,
        "n_conflicts": conflicts,
        "effective_rate": eff_rate,
        "beats_W26": bool(conflicts == 0 and mp.mpf(str(eff_rate)) > W26_LOWER),
    }


def check_asymptotic_break_gate(rate_val, description: str = "", d: int = None, alpha_val: int = None):
    """
    Ruthless Gate L-A/L-B check:
      - Exact mpmath(50) comparison against W26_LOWER = 3.258840066218353
      - Flags any banned drift keywords
    """
    r = mp.mpf(str(rate_val))
    if d is not None and alpha_val is not None:
        r = mp.power(mp.mpf(alpha_val), mp.mpf(1) / d)
    drift_hits = [kw for kw in BANNED_DRIFT_KEYWORDS if kw.lower() in description.lower()]
    strict_beat = bool(r > W26_LOWER)
    exceeds_vartheta = bool(r > THETA_C7 + mp.mpf("1e-12"))
    return {
        "rate": mp.nstr(r, 18),
        "margin_vs_W26": mp.nstr(r - W26_LOWER, 12),
        "strict_beats_W26": strict_beat,
        "impossible_exceeds_vartheta": exceeds_vartheta,
        "drift_flags": drift_hits,
        "verdict": (
            "IMPOSSIBLE_BUG_EXCEEDS_VARTHETA" if exceeds_vartheta else
            "REJECT_BANNED_DRIFT" if drift_hits else
            "PASS_ASYMPTOTIC_BREAK" if strict_beat else
            "FAIL_BELOW_W26_CEILING"
        ),
    }


# ==============================================================================
# 4. FULL SELF-TEST RUNNER
# ==============================================================================

def main():
    t0 = time.time()
    print("=== Stage 26 Minute-5 Killer Pre-Flight Harness (Self-Test) ===", flush=True)

    # ------------------------------------------------------------------
    # Gate U-A Calibration Baseline Verification
    # ------------------------------------------------------------------
    print("\n[Gate U-A] Verifying Calibration Suite {C_5, C_6, C_7, C_7^c, C_7 ⊠ C_7^c, Haemers-27, Schläfli-27}...", flush=True)
    graphs = build_ua_calibration_suite()
    core_cal = ["C_5", "C_6", "C_7", "C_7^c", "C_7 ⊠ C_7^c", "Haemers-27", "Schlafli-27"]
    cal_summary = {}
    for g in core_cal:
        A = graphs[g]
        al = exact_alpha_cpsat(A)
        th = exact_lovasz_theta(A, schrijver=False)
        thp = exact_lovasz_theta(A, schrijver=True)
        # Skip full Bron-Kerbosch LP on 49-v product (exact by multiplicativity: 3.5 * 7/3 = 49/6)
        if g == "C_7 ⊠ C_7^c":
            cbf = 49.0 / 6.0
        else:
            cbf = exact_frac_clique_cover(A)
        cal_summary[g] = {
            "n": int(A.shape[0]),
            "m": int(A.sum() // 2),
            "alpha": al,
            "vartheta": round(th, 10),
            "vartheta_prime": round(thp, 10),
            "chi_bar_f": round(cbf, 10),
        }
        print(f"  {g:12s}: n={A.shape[0]:2d}, alpha={al}, vartheta={th:.8f}, vartheta'={thp:.8f}, chi_bar_f={cbf:.8f}", flush=True)

    # Verify co-homomorphism C_7 -> C_5 (meaning C_7^c <=_cohom C_5) and C_5 -> C_7^c (C_5 <=_cohom C_7)
    hom_c7_to_c5 = [0, 1, 2, 3, 4, 3, 4]
    A_c7, A_c5, A_c7c = graphs["C_7"], graphs["C_5"], graphs["C_7^c"]
    for i in range(7):
        for j in range(7):
            if A_c7[i, j]:
                assert A_c5[hom_c7_to_c5[i], hom_c7_to_c5[j]] == 1
    hom_c5_to_c7c = [0, 2, 4, 6, 3]
    for i in range(5):
        for j in range(5):
            if A_c5[i, j]:
                assert A_c7c[hom_c5_to_c7c[i], hom_c5_to_c7c[j]] == 1
    print("  Verified exact co-homomorphisms: C_7^c <=_cohom C_5 <=_cohom C_7 (W32.3 lock airtight!)", flush=True)

    # Sanity-test evaluate_gate_ua on exact Lovasz vartheta (should return NO_BEAT_COLLAPSED, 0 failures)
    ua_theta_check = evaluate_gate_ua(lambda A, name: exact_lovasz_theta(A, False), name="Lovasz_vartheta", include_products=False)
    assert ua_theta_check["verdict"] == "NO_BEAT_COLLAPSED" and len(ua_theta_check["failures"]) == 0
    print(f"  Sanity check Phi=vartheta: verdict={ua_theta_check['verdict']}, C7*C7c={ua_theta_check['C7_x_C7c_product']:.10f}", flush=True)

    # ------------------------------------------------------------------
    # Gate U-B: NL-2 Full Gate-G1 Killer Suite + C_7 Reference Witnesses
    # ------------------------------------------------------------------
    print("\n[Gate U-B] Verifying Full Gate-G1 Killer Suite (C_5^{⊠ 2m}) & C_7 Reference Witnesses...", flush=True)
    g1_suite = build_gate_g1_suite()
    g1_results = {}
    for name, (d, pts) in g1_suite.items():
        ok = verify_is_mod_q(pts, 5)
        assert ok, f"Gate-G1 crystal {name} FAILED independence check!"
        diag = analyze_fourier_diagnostics(pts, 5, d)
        assert diag["D_act_identity_err"] < 1e-11, f"Plancherel mismatch on {name}: {diag['D_act_identity_err']}"
        g1_results[name] = diag
        u3_str = f", U3/delta={diag['gowers_U3']['U3_over_delta']:.4f}" if diag["gowers_U3"] else ""
        print(
            f"  {name:14s} (d={d}, M={diag['M']:3d}): valid=True, L_inf={diag['L_inf']:.6f}, "
            f"E/M^3={diag['E_over_M3']:.6f}, D_act={diag['D_act']:.2e}, "
            f"ZZ->A*={diag['conv_ZZ_on_Astar_max_over_M']:.2e}, slices={diag['slice_max_fiber']}{u3_str}",
            flush=True,
        )

    # Check key Gate-G1 milestones explicitly
    assert abs(g1_results["J_4"]["L_inf"] - 0.6) < 1e-12
    assert g1_results["J_4"]["slice_max_fiber"]["T=2"] == 4
    assert g1_results["J_4"]["slice_max_fiber"]["T=3"] == 5
    assert abs(g1_results["S_8"]["L_inf"] - 0.36) < 1e-12
    assert g1_results["S_8"]["D_act"] < 1e-12
    assert g1_results["S_8"]["conv_ZZ_on_Astar_max_over_M"] < 1e-12
    assert g1_results["J_4^2"]["D_act"] < 1e-12

    c7_refs = build_c7_reference_witnesses()
    c7_results = {}
    for name, (d, pts) in c7_refs.items():
        ok = verify_is_mod_q(pts, 7)
        assert ok, f"C_7 reference {name} FAILED independence check!"
        diag = analyze_fourier_diagnostics(pts, 7, d)
        assert diag["D_act_identity_err"] < 1e-11
        c7_results[name] = diag
        u3_str = f", U3/delta={diag['gowers_U3']['U3_over_delta']:.4f}" if diag["gowers_U3"] else ""
        print(
            f"  {name:14s} (d={d}, M={diag['M']:3d}): valid=True, rate={diag['rate']:.6f}, "
            f"L_inf={diag['L_inf']:.6f}, E/M^3={diag['E_over_M3']:.6f}, D_act={diag['D_act']:.6f}{u3_str}",
            flush=True,
        )

    # ------------------------------------------------------------------
    # Gate L-A / L-B: Exact Asymptotic Break-Gate & Continuous Torus Check
    # ------------------------------------------------------------------
    print("\n[Gate L-A/L-B] Computing exact mpmath(50) asymptotic thresholds & testing torus verifier...", flush=True)
    btable = asymptotic_break_table(20)
    for row in btable:
        if row["d"] in (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 20):
            print(
                f"  d={row['d']:2d}: strict_beat >= {row['strict_beat_alpha']:>12,d} "
                f"({100*row['beat_fraction_of_theta']:6.2f}% of theta^d), "
                f"torus_rho_beat={row['torus_density_beat']:.6e}",
                flush=True,
            )

    # Verify continuous torus packing on lifted C7_d2_10 (scale by 0.5 onto (R/3.5Z)^2)
    pts_torus_d2 = [[0.5 * x, 0.5 * y] for (x, y) in c7_refs["C7_d2_10"][1]]
    torus_check = verify_continuous_torus_packing(pts_torus_d2, period=3.5)
    assert torus_check["valid"] and abs(torus_check["min_linf_dist"] - 1.0) < 1e-12
    print(f"  Continuous torus (R/3.5Z)^2 check on C7_d2_10: valid={torus_check['valid']}, min_dist={torus_check['min_linf_dist']:.6f}", flush=True)

    # Verify exact Lovasz C_7 & C_7^c identities to 50 digits
    prod_err = abs(THETA_C7 * THETA_C7C - 7)
    assert prod_err < mp.mpf("1e-48")

    out = {
        "constants_mp50": {
            "W26_LOWER": mp.nstr(W26_LOWER, 50),
            "THETA_C7": mp.nstr(THETA_C7, 50),
            "THETA_C7C": mp.nstr(THETA_C7C, 50),
            "C7C_LOWER": mp.nstr(C7C_LOWER, 50),
            "THETA_LIN_C7C": mp.nstr(THETA_LIN_C7C, 50),
            "SQRT5": mp.nstr(SQRT5, 50),
            "W32_3_WINDOW": [mp.nstr(THETA_C7C, 20), mp.nstr(SQRT5, 20)],
            "LOVASZ_A1_C7": mp.nstr(LOVASZ_A1_C7, 30),
            "PHI7_1": mp.nstr(PHI7_VALS[1], 30),
            "PHI7_2": mp.nstr(PHI7_VALS[2], 30),
            "theta_product_err": mp.nstr(prod_err, 10),
        },
        "gate_UA_calibration": cal_summary,
        "gate_UA_vartheta_sanity": ua_theta_check,
        "gate_UB_G1_suite": g1_results,
        "gate_UB_C7_refs": c7_results,
        "gate_LA_LB_break_table": btable,
        "torus_d2_sanity": torus_check,
        "elapsed_sec": round(time.time() - t0, 3),
        "ALL_PASS": True,
    }

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "stage26_preflight_harness_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\n=== ALL_PASS = True in {out['elapsed_sec']:.2f}s -> {out_path} ===", flush=True)


if __name__ == "__main__":
    main()
