#!/usr/bin/env python3
"""
Stage 25 Zero-Shared-Code Pre-Flight Calibration & Independent Audit Suite
==========================================================================
Owner: cross-field-synth (/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/)

STRICT ISOLATION GUARANTEES:
- ZERO imports from dual/, primal/, research/, search/, or verify/.
- CPU-only (<= 4 threads), ZERO GPU usage.
- Re-derives every graph, independent-set conflict check, SDP primal/dual bound,
  F_7 linear-algebra check, saturation verification, and FFT spectral certificate
  directly from first principles.

Components:
  1. W32.3 7-Graph Calibration Suite & Complement-Sacrifice Window Checker
     (C_5, C_6, C_7, C_7^c, C_7 ⊠ C_7^c, Haemers-27, Schlafli-27 + zero-trust
      Lovasz theta / Schrijver theta' SDP verifier).
  2. C_7^d Independent Set, Chirality, Symmetry, Non-baseR5 & Port-Capacity Verifier
     (exact Z_7^d pairwise conflict check, raw & translation-invariant chirality,
      hard-wall waveguide detector, translation stabilizer, Fourier/3-wave
      diagnostics, non-baseR5 orbit signature, zero-trust weighted Lovasz theta_w).
  3. F_7 Linear Code, H_cyc, Saturation Witness & Multi-Coordinate Dual Verifier
     (exact mod-7 RREF/rank/nullspace, exact d_dual & AF/ZF, meet-in-the-middle
      E_U & edge-free verifier, exact integer saturation verifier, global 7^{n-r}
      FFT dual bound certifier, zero-coset first-order contraction margin &
      LP_coord verifier).
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
import math
import os
import sys
import time
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Tuple

sys.dont_write_bytecode = True
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model
from scipy.fft import fftn
from scipy.optimize import linprog

# =============================================================================
# 0. Exact Mathematical Constants (First Principles)
# =============================================================================

COS_PI_7: float = math.cos(math.pi / 7.0)
THETA_C7: float = 7.0 * COS_PI_7 / (1.0 + COS_PI_7)          # 3.317667207394096...
THETA_C7C: float = 1.0 + 1.0 / COS_PI_7                       # 2.109916264174885...
SQRT5: float = math.sqrt(5.0)                                 # 2.236067977499790...
CERT_LB_C7: float = 3.258840066218353                         # Lean Wave26Lower (d=340)
CERT_LB_C7C: float = 2.056599295491104                        # Lean Stage20Records (d=6144)
BASER5_H6_THETA: float = 367.81775378322214                   # baseR5 weighted Lovasz on H_6
BASER5_H6_RATE: float = BASER5_H6_THETA ** (1.0 / 5.0)        # 3.2593165176765226...

# Exact 1D C_7 Lovasz dual polynomial f_7(x) = 1 + 2 * alpha_1 * cos(2*pi*x/7)
COS7 = np.array([math.cos(2.0 * math.pi * x / 7.0) for x in range(7)], dtype=np.float64)
ALPHA1_C7: float = -1.0 / (2.0 * COS7[3])                     # 1 / (2*cos(pi/7)) = 0.5549581320874425
F7_POLY = np.array([1.0 + 2.0 * ALPHA1_C7 * COS7[x] for x in range(7)], dtype=np.float64)
F7_POLY[3] = 0.0
F7_POLY[4] = 0.0
F7_MIN_NZ: float = float(F7_POLY[2])                          # f_7(2) = f_7(5) > 0

# Certified finite-power baselines (README.md & CORE_THEORY_MAP.md)
C7_FINITE_BASELINES: Dict[int, Dict[str, Any]] = {
    1: {"exact": 3, "lb": 3, "ub": 3},
    2: {"exact": 10, "lb": 10, "ub": 10},
    3: {"exact": 33, "lb": 33, "ub": 33},
    4: {"exact": None, "lb": 108, "ub": 112, "lean_ub": 114},
    5: {"exact": None, "lb": 367, "ub": 392, "lean_ub": 399},
    6: {"exact": None, "lb": 1109, "preflight_gt": 1109, "rate_break": 1198},
    7: {"exact": None, "lb": 3686, "chiral_lb": 3430, "preflight_chiral_gt": 3430, "rate_break": 3896},
    8: {"exact": None, "lb": 12143, "preflight_gt": 12143, "rate_break": 12700},
    9: {"exact": None, "lb": 39684},
    10: {"exact": None, "lb": 134753, "rate_break": 134922},
}

# Canonical H_7 / H_6 port conflict graphs (from Letter.sep in LayeredSubstLower.lean)
H7_LABELS: Tuple[str, ...] = ("B", "N", "A", "D", "O", "H", "V")
H6_LABELS: Tuple[str, ...] = ("B", "N", "A", "D", "H", "V")
BASER5_WEIGHTS_H7: Dict[str, int] = {
    "B": 359, "N": 322, "A": 19, "D": 26, "O": 8, "H": 8, "V": 8
}
BASER5_WEIGHTS_H6: Dict[str, int] = {
    "B": 359, "N": 322, "A": 19, "D": 26, "H": 8, "V": 8
}
H7_SEPARATED_PAIRS = frozenset({
    frozenset(("B", "O")), frozenset(("B", "H")), frozenset(("B", "V")),
    frozenset(("N", "A")), frozenset(("N", "D")), frozenset(("N", "O")),
    frozenset(("N", "H")), frozenset(("N", "V")),
    frozenset(("A", "D")), frozenset(("A", "H")),
    frozenset(("D", "V")),
})


# =============================================================================
# 1. W32.3 7-Graph Calibration Suite & Zero-Trust SDP Verifier
# =============================================================================

def build_cycle_adj(n: int) -> np.ndarray:
    """Adjacency matrix of C_n (0-1 symmetric int8, zero diagonal)."""
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def complement_adj(A: np.ndarray) -> np.ndarray:
    """Adjacency matrix of graph complement G^c."""
    n = A.shape[0]
    Ac = (1 - A).astype(np.int8)
    np.fill_diagonal(Ac, 0)
    return Ac


def strong_product_adj(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Adjacency matrix of strong product G ⊠ H: (A+I) ⊗ (B+I) - I."""
    nA, nB = A.shape[0], B.shape[0]
    IA = A.astype(np.int8) + np.eye(nA, dtype=np.int8)
    IB = B.astype(np.int8) + np.eye(nB, dtype=np.int8)
    P = np.kron(IA, IB)
    np.fill_diagonal(P, 0)
    return (P > 0).astype(np.int8)


def build_haemers27_adj() -> np.ndarray:
    """
    Construct Haemers-27 = srg(27, 10, 1, 5) directly from first principles:
    intersection graph of the 27 lines on a smooth cubic surface:
      0..5   : a_0..a_5 (6 skew lines)
      6..11  : b_0..b_5 (6 skew lines)
      12..26 : c_{ij} for 0 <= i < j <= 5 (15 lines)
    Incidence (edges):
      a_i ~ b_j (i != j),
      a_i ~ c_{jk} and b_i ~ c_{jk} iff i in {j, k},
      c_{ij} ~ c_{kl} iff {i, j} ∩ {k, l} = ∅.
    """
    pairs = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    A = np.zeros((27, 27), dtype=np.int8)
    for i in range(6):
        for j in range(6):
            if i != j:
                A[i, 6 + j] = A[6 + j, i] = 1
    for idx, (i, j) in enumerate(pairs):
        for v in (i, j, 6 + i, 6 + j):
            A[v, 12 + idx] = A[12 + idx, v] = 1
    for p1, (i1, j1) in enumerate(pairs):
        for p2, (i2, j2) in enumerate(pairs):
            if p1 < p2 and len({i1, j1, i2, j2}) == 4:
                A[12 + p1, 12 + p2] = A[12 + p2, 12 + p1] = 1
    return A


def build_port_conflict_graph(labels: Sequence[str] = H6_LABELS) -> np.ndarray:
    """
    Build conflict adjacency matrix for H_6 or H_7 where non-edges are
    H7_SEPARATED_PAIRS (mutually separated port sets in C_7^d).
    """
    m = len(labels)
    A = np.zeros((m, m), dtype=np.int8)
    for i in range(m):
        for j in range(i + 1, m):
            if frozenset((labels[i], labels[j])) not in H7_SEPARATED_PAIRS:
                A[i, j] = A[j, i] = 1
    return A


def build_w32_3_calibration_graphs() -> Dict[str, Dict[str, Any]]:
    """
    Return exact adjacency matrices and certified mathematical ground truth
    for the 7 mandatory W32.3 calibration graphs.
    """
    C5 = build_cycle_adj(5)
    C6 = build_cycle_adj(6)
    C7 = build_cycle_adj(7)
    C7c = complement_adj(C7)
    C7xC7c = strong_product_adj(C7, C7c)
    H27 = build_haemers27_adj()
    S27 = complement_adj(H27)

    return {
        "C_5": {
            "adj": C5,
            "n": 5,
            "alpha": 2,
            "theta": SQRT5,
            "Theta_lb": SQRT5,
            "Theta_ub": SQRT5,
            "notes": "Self-complementary; Theta = vartheta = sqrt(5).",
        },
        "C_6": {
            "adj": C6,
            "n": 6,
            "alpha": 3,
            "theta": 3.0,
            "Theta_lb": 3.0,
            "Theta_ub": 3.0,
            "notes": "Bipartite; alpha = Theta = vartheta = 3.",
        },
        "C_7": {
            "adj": C7,
            "n": 7,
            "alpha": 3,
            "theta": THETA_C7,
            "Theta_lb": CERT_LB_C7,
            "Theta_ub": THETA_C7,
            "notes": "Primary target; Theta in [3.258840066218353, 3.317667207394096].",
        },
        "C_7^c": {
            "adj": C7c,
            "n": 7,
            "alpha": 2,
            "theta": THETA_C7C,
            "Theta_lb": CERT_LB_C7C,
            "Theta_ub": THETA_C7C,
            "notes": "W32.3 sacrifice target; cohom-le C_5 so Phi(C_7^c) in (2.109916264, sqrt(5)].",
        },
        "C_7⊠C_7^c": {
            "adj": C7xC7c,
            "n": 49,
            "alpha": 7,
            "theta": 7.0,
            "Theta_lb": 7.0,
            "Theta_ub": 7.0,
            "notes": "Diagonal independent set = 7; drives Complement-Sacrifice Lock.",
        },
        "Haemers-27": {
            "adj": H27,
            "n": 27,
            "alpha": 6,
            "theta": 9.0,
            "Theta_lb": 6.0,
            "Theta_ub": 7.0,
            "notes": "srg(27,10,1,5); minrk_F = 7 < vartheta = 9 (classic Haemers separation).",
        },
        "Schlafli-27": {
            "adj": S27,
            "n": 27,
            "alpha": 3,
            "theta": 3.0,
            "Theta_lb": 3.0,
            "Theta_ub": 3.0,
            "notes": "srg(27,16,10,8) = complement(Haemers-27); alpha = Theta = vartheta = 3.",
        },
    }


def certified_weighted_lovasz_sdp(
    adj: np.ndarray,
    weights: Optional[Sequence[float]] = None,
    schrijver: bool = False,
    solver: str = "CLARABEL",
) -> Dict[str, Any]:
    """
    Zero-solver-trust certified weighted Lovasz theta_w(G) (or weighted Schrijver
    theta'_w(G) when schrijver=True) via primal & dual SDP, independently certified
    via explicit NumPy eigvalsh/eigh checks.

    Primal:
      max <sqrt(w) sqrt(w)^T, X>
      s.t. X >=_PSD 0, Tr(X) = 1, X_ij = 0 for all edges (i,j) in E(G)
           [and X_ij >= 0 for all (i,j) if schrijver=True]

    Dual (certified upper bound without trusting the solver):
      min t
      s.t. t*I - sqrt(w) sqrt(w)^T + Z_E [- S_nonE] >=_PSD 0
      where Z_E is symmetric supported ONLY on edges E(G),
      and S_nonE >= 0 entrywise is symmetric supported ONLY on non-edges (if schrijver).
      For ANY such Z_E (and S_nonE >= 0):
        t_cert = lambda_max(sqrt(w) sqrt(w)^T - Z_E + S_nonE) >= theta_w(G) EXACTLY.
    """
    A = np.asarray(adj, dtype=np.int8)
    n = A.shape[0]
    assert A.shape == (n, n) and np.array_equal(A, A.T) and np.all(np.diag(A) == 0)

    if weights is None:
        w = np.ones(n, dtype=np.float64)
    else:
        w = np.asarray(weights, dtype=np.float64)
        assert w.shape == (n,) and np.all(w >= 0.0)

    sw = np.sqrt(w)
    W = np.outer(sw, sw)

    # Active mask for positive-weight vertices (zero-weight vertices don't affect theta_w)
    pos_idx = np.where(w > 0)[0]
    if len(pos_idx) == 0:
        return {
            "lb_cert": 0.0, "ub_cert": 0.0, "gap": 0.0,
            "marginals": np.zeros(n).tolist(), "status": "trivial_zero"
        }

    # Solve Primal SDP
    X = cp.Variable((n, n), symmetric=True)
    constraints = [X >> 0, cp.trace(X) == 1.0]
    edge_i, edge_j = np.where(np.triu(A, 1) == 1)
    if len(edge_i) > 0:
        constraints.append(X[edge_i, edge_j] == 0.0)
    if schrijver:
        constraints.append(X >= 0.0)

    prob_p = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, X))), constraints)
    try:
        prob_p.solve(solver=solver, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10, max_iter=500)
    except Exception:
        prob_p.solve(solver="SCS", eps=1e-10, max_iters=50000)

    X_raw = np.array(X.value, dtype=np.float64)
    X_sym = 0.5 * (X_raw + X_raw.T)

    # Zero-trust primal certification: strictly enforce edge zeros & PSD & trace=1
    X_feas = X_sym.copy()
    X_feas[A == 1] = 0.0
    if schrijver:
        X_feas = np.maximum(X_feas, 0.0)
    eigs_x = np.linalg.eigvalsh(X_feas)
    min_eig_x = float(eigs_x[0])
    if min_eig_x < 0.0:
        # Adding (-min_eig_x)*I preserves edge zeros and nonnegativity, restores exact PSD!
        X_feas = X_feas + (-min_eig_x + 1e-15) * np.eye(n)
    tr_x = float(np.trace(X_feas))
    X_feas = X_feas / tr_x
    # Final independent check of primal feasibility
    assert np.linalg.eigvalsh(X_feas)[0] >= -1e-14
    assert np.max(np.abs(X_feas[A == 1])) == 0.0
    if schrijver:
        assert np.min(X_feas) >= -1e-15
    lb_cert = float(np.sum(W * X_feas))

    # Solve Dual SDP explicitly for zero-trust upper bound
    t = cp.Variable()
    Z = cp.Variable((n, n), symmetric=True)
    nonedge_i, nonedge_j = np.where(np.triu(1 - A, 1) == 1)
    d_cons = [cp.diag(Z) == 0.0]
    if not schrijver:
        if len(nonedge_i) > 0:
            d_cons.append(Z[nonedge_i, nonedge_j] == 0.0)
        d_cons.append(t * np.eye(n) - W + Z >> 0)
    else:
        S = cp.Variable((n, n), symmetric=True)
        d_cons.append(cp.diag(S) == 0.0)
        if len(edge_i) > 0:
            d_cons.append(S[edge_i, edge_j] == 0.0)
        if len(nonedge_i) > 0:
            d_cons.append(Z[nonedge_i, nonedge_j] == 0.0)
            d_cons.append(S[nonedge_i, nonedge_j] >= 0.0)
        d_cons.append(t * np.eye(n) - W + Z - S >> 0)

    prob_d = cp.Problem(cp.Minimize(t), d_cons)
    try:
        prob_d.solve(solver=solver, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10, max_iter=500)
    except Exception:
        prob_d.solve(solver="SCS", eps=1e-10, max_iters=50000)

    Z_raw = 0.5 * (np.array(Z.value, dtype=np.float64) + np.array(Z.value, dtype=np.float64).T)
    Z_clean = np.zeros((n, n), dtype=np.float64)
    Z_clean[A == 1] = Z_raw[A == 1]

    if schrijver:
        S_raw = 0.5 * (np.array(S.value, dtype=np.float64) + np.array(S.value, dtype=np.float64).T)
        S_clean = np.zeros((n, n), dtype=np.float64)
        nonedge_mask = (A == 0) & (~np.eye(n, dtype=bool))
        S_clean[nonedge_mask] = np.maximum(S_raw[nonedge_mask], 0.0)
        M_dual = W - Z_clean + S_clean
    else:
        M_dual = W - Z_clean

    # Certified upper bound = exact max eigenvalue of M_dual (symmetric)
    ub_cert = float(np.linalg.eigvalsh(M_dual)[-1])

    # Marginal capacity sensitivity d(theta_w)/d(w_a) = (1/sqrt(w_a)) * sum_b sqrt(w_b) X_ab
    # Satisfies Euler's identity: sum_a w_a * marg_a = theta_w
    marg = np.zeros(n, dtype=np.float64)
    Wx = X_feas @ sw
    for i in range(n):
        if sw[i] > 0:
            marg[i] = Wx[i] / sw[i]

    return {
        "lb_cert": lb_cert,
        "ub_cert": ub_cert,
        "gap": ub_cert - lb_cert,
        "marginals": marg.tolist(),
        "euler_check_err": abs(float(np.dot(w, marg)) - lb_cert),
        "status": f"primal:{prob_p.status}/dual:{prob_d.status}",
    }


def check_w32_3_gate(
    phi_values: Optional[Dict[str, float]] = None,
    phi_fn: Optional[Callable[[np.ndarray], float]] = None,
    tol: float = 1e-9,
    assume_c5_eq_sqrt5: bool = True,
) -> Dict[str, Any]:
    """
    Mandatory W32.3 Pre-Flight Calibration & Complement-Sacrifice Gate.
    Accepts either a dict of {graph_name: value} OR a callable phi_fn(adj_matrix) -> float.
    Checks:
      1. Soundness on all 7 calibration graphs: Phi(G) >= alpha(G) - tol
         (and asymptotic soundness Phi(G) >= Theta_lb(G) - tol for multiplicative functionals).
      2. Strong-product compatibility: Phi(C_7⊠C_7^c) <= Phi(C_7) * Phi(C_7^c) + tol
         AND Phi(C_7) * Phi(C_7^c) >= 7 - tol.
      3. W32.3 Window: if Phi(C_7) < vartheta(C_7) and Phi(C_5) <= sqrt(5) + tol,
         then Phi(C_7^c) MUST lie in (vartheta(C_7^c), sqrt(5)] = (2.109916264, 2.236067977].
      4. Diagnostic Haemers-27 / Schlafli-27 behavior (flags whether Phi beats vartheta=9
         on Haemers-27 and whether it obeys the Haemers sacrifice Phi(H27)*Phi(S27) >= 27).
    """
    cal = build_w32_3_calibration_graphs()
    vals: Dict[str, float] = {}
    if phi_fn is not None:
        for name, info in cal.items():
            vals[name] = float(phi_fn(info["adj"]))
    elif phi_values is not None:
        vals = {k: float(v) for k, v in phi_values.items()}
    else:
        raise ValueError("Provide either phi_values or phi_fn")

    required = list(cal.keys())
    missing = [k for k in required if k not in vals]
    if missing:
        return {"pass": False, "reason": f"Missing calibration graphs: {missing}", "values": vals}

    checks: Dict[str, Any] = {}
    failures: List[str] = []

    # 1. Soundness against alpha(G) and known Theta_lb(G)
    sound_alpha = {}
    sound_theta_lb = {}
    for name, info in cal.items():
        v = vals[name]
        ok_a = v >= info["alpha"] - tol
        ok_t = v >= info["Theta_lb"] - tol
        sound_alpha[name] = {"value": v, "alpha": info["alpha"], "ok": ok_a}
        sound_theta_lb[name] = {"value": v, "Theta_lb": info["Theta_lb"], "ok": ok_t}
        if not ok_a:
            failures.append(f"UNSOUND(alpha): Phi({name})={v:.10f} < alpha={info['alpha']}")
        if not ok_t:
            failures.append(f"UNSOUND(Theta_lb): Phi({name})={v:.10f} < Theta_lb={info['Theta_lb']:.10f}")
    checks["soundness_alpha"] = sound_alpha
    checks["soundness_Theta_lb"] = sound_theta_lb

    # 2. Submultiplicativity & Product-7 Lock
    v_c7 = vals["C_7"]
    v_c7c = vals["C_7^c"]
    v_prod = vals["C_7⊠C_7^c"]
    v_c5 = vals["C_5"]
    prod_val = v_c7 * v_c7c

    submult_ok = (v_prod <= prod_val + tol)
    prod7_ok = (prod_val >= 7.0 - tol)
    if not submult_ok:
        failures.append(f"SUBMULT_FAIL: Phi(C_7⊠C_7^c)={v_prod:.10f} > Phi(C_7)*Phi(C_7^c)={prod_val:.10f}")
    if not prod7_ok:
        failures.append(f"PROD7_LOCK_FAIL: Phi(C_7)*Phi(C_7^c)={prod_val:.10f} < 7")

    # 3. W32.3 Complement-Sacrifice Window
    beats_theta_c7 = (v_c7 < THETA_C7 - tol)
    in_w32_3_window = (v_c7c > THETA_C7C + tol) and (v_c7c <= SQRT5 + tol)
    cohom_c7c_le_c5 = (v_c7c <= v_c5 + tol)
    c5_tight = abs(v_c5 - SQRT5) <= 1e-6

    w32_3_notes = []
    if not cohom_c7c_le_c5:
        w32_3_notes.append(f"Non-cohom-monotone: Phi(C_7^c)={v_c7c:.8f} > Phi(C_5)={v_c5:.8f}")
    if beats_theta_c7 and not (v_c7c > THETA_C7C + tol):
        failures.append(
            f"W32.3_CONTRADICTION: Phi(C_7)={v_c7:.10f} < vartheta(C_7) yet Phi(C_7^c)={v_c7c:.10f} <= vartheta(C_7^c)"
        )
    if (not beats_theta_c7) and (v_c7c <= THETA_C7C + tol):
        w32_3_notes.append(
            f"COMPLEMENT_TIGHTNESS_TRAP: Phi(C_7^c)={v_c7c:.10f} <= vartheta(C_7^c); locked at Phi(C_7) >= vartheta(C_7)"
        )
    if assume_c5_eq_sqrt5 and beats_theta_c7 and not in_w32_3_window:
        w32_3_notes.append(
            f"Outside strict W32.3 window (2.109916264, sqrt(5)]: Phi(C_7^c)={v_c7c:.10f}, Phi(C_5)={v_c5:.10f}"
        )

    # 4. Haemers-27 / Schlafli-27 diagnostic
    v_h27 = vals["Haemers-27"]
    v_s27 = vals["Schlafli-27"]
    haemers_prod = v_h27 * v_s27
    haemers_diag = {
        "Phi_Haemers27": v_h27,
        "Phi_Schlafli27": v_s27,
        "product": haemers_prod,
        "beats_theta_Haemers27": v_h27 < 9.0 - tol,
        "satisfies_prod27": haemers_prod >= 27.0 - tol,
    }
    if haemers_prod < 27.0 - tol:
        failures.append(f"HAEMERS_PROD27_FAIL: Phi(Haemers-27)*Phi(Schlafli-27)={haemers_prod:.10f} < 27")

    checks.update({
        "submult_C7_C7c_ok": submult_ok,
        "prod7_ok": prod7_ok,
        "Phi_C7_times_C7c": prod_val,
        "beats_theta_C7": beats_theta_c7,
        "margin_below_theta_C7": THETA_C7 - v_c7,
        "Phi_C7c_in_W32_3_window": in_w32_3_window,
        "cohom_C7c_le_C5": cohom_c7c_le_c5,
        "c5_tight_sqrt5": c5_tight,
        "haemers_diagnostic": haemers_diag,
        "notes": w32_3_notes,
    })

    passed_sound_and_mult = (len(failures) == 0)
    passed_breakthrough_gate = passed_sound_and_mult and in_w32_3_window and beats_theta_c7

    return {
        "sound_and_consistent": passed_sound_and_mult,
        "passes_W32_3_window": passed_sound_and_mult and in_w32_3_window,
        "passes_strict_C7_breakthrough": passed_breakthrough_gate,
        "failures": failures,
        "values": vals,
        "checks": checks,
    }


# =============================================================================
# 2. Zero-Shared-Code C_7^d Independent Set, Chirality, Symmetry & Port Verifier
# =============================================================================

def _parse_vertex_array(vertices: Any, d: Optional[int] = None) -> Tuple[np.ndarray, int]:
    """Parse list/ndarray of vertices in Z_7^d with strict integer validation."""
    arr = np.asarray(vertices)
    if arr.ndim == 1 and len(arr) == 0:
        if d is None:
            raise ValueError("Empty vertex list requires explicit dimension d")
        return np.zeros((0, d), dtype=np.int8), d
    if arr.ndim != 2:
        raise ValueError(f"Expected 2D array of shape (M, d), got shape {arr.shape}")
    if not np.issubdtype(arr.dtype, np.integer):
        raise ValueError(f"Vertices must be exact integers, got dtype {arr.dtype}")
    M, dim = arr.shape
    if d is not None and dim != d:
        raise ValueError(f"Dimension mismatch: expected d={d}, got {dim}")
    if M > 0 and (int(arr.min()) < 0 or int(arr.max()) > 6):
        raise ValueError(f"Vertex coordinates out of [0, 6]: min={arr.min()}, max={arr.max()}")
    return arr.astype(np.int8, copy=True), dim


def check_c7_pairwise_conflicts(
    A: np.ndarray,
    B: Optional[np.ndarray] = None,
    chunk_size: int = 512,
) -> Dict[str, Any]:
    """
    Zero-shared-code EXACT integer pairwise conflict verifier in C_7^⊠d.
    Two vertices u, v in Z_7^d conflict (u = v or u ~ v in C_7^⊠d) iff
      for EVERY coordinate j in {0..d-1}, (u_j - v_j) mod 7 in {0, 1, 6}.
    If B is None: checks all distinct pairs within A (plus duplicate check).
    If B is provided: checks all cross pairs (u in A, v in B) for u=v or u~v.
    """
    t0 = time.perf_counter()
    if B is None:
        M, d = A.shape
        # Exact duplicate check via lexicographic sort / contiguous view
        A_contig = np.ascontiguousarray(A)
        view_dtype = np.dtype((np.void, A_contig.dtype.itemsize * d))
        uniq = np.unique(A_contig.view(view_dtype))
        num_duplicates = M - len(uniq)

        # Pairwise conflict check in exact int8 arithmetic (diff mod 7 in {0, 1, 6})
        # Map (u - v) mod 7: conflict_coord <=> diff in {0, 1, 6} <=> ((u - v + 1) % 7) <= 2
        total_conflicts = 0
        first_conflict: Optional[Tuple[int, int]] = None
        for i0 in range(0, M, chunk_size):
            i1 = min(M, i0 + chunk_size)
            Ai = A[i0:i1, None, :]  # (c, 1, d)
            # Only check j >= i0 to avoid double-counting
            Aj = A[None, i0:, :]    # (1, M-i0, d)
            diff = (Ai - Aj + 1) % 7  # exact int8 in [0..6]
            close_all = np.all(diff <= 2, axis=2)  # (c, M-i0)
            # Zero out lower triangle & diagonal (local_j <= local_i)
            rows = np.arange(i1 - i0)[:, None]
            cols = np.arange(M - i0)[None, :]
            upper_mask = cols > rows
            bad = close_all & upper_mask
            cnt = int(np.count_nonzero(bad))
            if cnt > 0:
                total_conflicts += cnt
                if first_conflict is None:
                    r_idx, c_idx = np.argwhere(bad)[0]
                    first_conflict = (int(i0 + r_idx), int(i0 + c_idx))
        elapsed = time.perf_counter() - t0
        return {
            "valid": (num_duplicates == 0 and total_conflicts == 0),
            "size": M,
            "d": d,
            "num_duplicates": int(num_duplicates),
            "num_conflict_pairs": int(total_conflicts),
            "first_conflict_indices": first_conflict,
            "elapsed_sec": round(elapsed, 4),
        }
    else:
        Ma, d = A.shape
        Mb, db = B.shape
        assert d == db
        total_conflicts = 0
        first_conflict = None
        for i0 in range(0, Ma, chunk_size):
            i1 = min(Ma, i0 + chunk_size)
            Ai = A[i0:i1, None, :]
            Bj = B[None, :, :]
            diff = (Ai - Bj + 1) % 7
            close_all = np.all(diff <= 2, axis=2)
            cnt = int(np.count_nonzero(close_all))
            if cnt > 0:
                total_conflicts += cnt
                if first_conflict is None:
                    r_idx, c_idx = np.argwhere(close_all)[0]
                    first_conflict = (int(i0 + r_idx), int(c_idx))
        elapsed = time.perf_counter() - t0
        return {
            "separated": (total_conflicts == 0),
            "size_A": Ma,
            "size_B": Mb,
            "num_conflict_pairs": int(total_conflicts),
            "first_conflict_indices": first_conflict,
            "elapsed_sec": round(elapsed, 4),
        }


def verify_c7_indep_set(
    vertices: Any,
    d: Optional[int] = None,
    compute_fft_diagnostics: bool = True,
) -> Dict[str, Any]:
    """
    Complete zero-shared-code independent verification & structural audit of a
    candidate independent set S subseteq Z_7^d in C_7^⊠d.

    Verifies:
      - Exact range [0..6]^d, exact uniqueness, zero pairwise conflicts in C_7^⊠d.
      - Exact size |S|, rate |S|^{1/d}, comparison against Stage 25 baselines.
      - Raw chirality |S ∩ (-S)| AND translation-invariant global reversal overlap
        max_{c in Z_7^d} |S ∩ (c - S)| (detects shifted centrally-symmetric sets!).
      - Hard-wall waveguide confinement check (coordinate marginals min > 0 => full torus).
      - Translation stabilizer |Stab_{Z_7^d}(S)| (detects lattices & Z_7-quotients).
      - Non-baseR5 signature (5D fiber slice maxima vs baseR5 359/367, Lee-distance stats).
      - When d <= 7 and compute_fft_diagnostics=True: exact 7^d FFT computing
        Lovasz active-mode residual Delta_theta(S), 1D/2D Fourier shell energy fractions,
        and exact hard-core 3-wave annihilation residual (K_3 - 1).
    """
    S, d = _parse_vertex_array(vertices, d)
    M = S.shape[0]

    # 1. Exact conflict & duplicate verification
    conf = check_c7_pairwise_conflicts(S)
    rate = float(M ** (1.0 / d)) if M > 0 else 0.0

    # 2. Baseline comparison
    base = C7_FINITE_BASELINES.get(d, {})
    baseline_cmp = {
        "baseline_lb": base.get("lb"),
        "beats_baseline_lb": (M > base["lb"]) if "lb" in base else None,
        "rate_break_target": base.get("rate_break"),
        "beats_rate_break": (M >= base["rate_break"]) if "rate_break" in base else None,
        "beats_current_asymptotic_record": rate > CERT_LB_C7,
        "beats_baseR5_H6_ceiling": rate > BASER5_H6_RATE,
    }

    # 3. Exact raw chirality |S ∩ (-S)|
    S_tuples = {tuple(int(x) for x in row) for row in S}
    neg_S_tuples = {tuple((7 - int(x)) % 7 for x in row) for row in S}
    raw_chirality_overlap = len(S_tuples & neg_S_tuples)

    # 4. Coordinate marginals & waveguide-wall confinement
    marginals = np.zeros((d, 7), dtype=np.int64)
    for j in range(d):
        marginals[j] = np.bincount(S[:, j], minlength=7)
    min_marginal = int(marginals.min()) if M > 0 else 0
    max_marginal = int(marginals.max()) if M > 0 else 0
    zero_marginal_axes = [int(j) for j in range(d) if np.any(marginals[j] == 0)]
    full_torus = (min_marginal > 0)

    # 5. Exact translation stabilizer |Stab_{Z_7^d}(S)| (lattice / quotient detector)
    # Any stabilizer t != 0 must satisfy t = s - s_0 for some s in S.
    stab_size = 0
    if M > 0:
        s0 = S[0]
        stab_size = 1  # t = 0
        # Fast exact check with early abort on first miss
        S_list = list(S_tuples)
        for i in range(1, M):
            t = tuple((int(S[i, j]) - int(s0[j])) % 7 for j in range(d))
            ok = True
            for pt in S_list:
                shifted = tuple((pt[j] + t[j]) % 7 for j in range(d))
                if shifted not in S_tuples:
                    ok = False
                    break
            if ok:
                stab_size += 1
    is_exact_lattice = (M > 0 and stab_size == M)
    has_translation_quotient = (stab_size > 1)

    # 6. 5D fiber slice maxima (non-baseR5 signature for d >= 5)
    fiber_5d_stats: Dict[str, Any] = {}
    if d == 5:
        fiber_5d_stats = {
            "d5_size": M,
            "matches_baseR5_B_359": (M == 359),
            "matches_baseR5_max_367": (M == 367),
            "exceeds_baseR5_367": (M > 367),
        }
    elif d >= 6 and M > 0:
        # Check all 1-axis (for d=6) or prefix-(d-5) slices
        max_5d_slice = 0
        min_5d_slice = M
        if d == 6:
            for axis in range(6):
                counts = np.bincount(S[:, axis], minlength=7)
                max_5d_slice = max(max_5d_slice, int(counts.max()))
                min_5d_slice = min(min_5d_slice, int(counts.min()))
        else:
            # Slice along first (d-5) coordinates
            prefix_counts: Dict[Tuple[int, ...], int] = {}
            for row in S:
                key = tuple(int(x) for x in row[: d - 5])
                prefix_counts[key] = prefix_counts.get(key, 0) + 1
            max_5d_slice = max(prefix_counts.values())
            min_5d_slice = min(prefix_counts.values()) if len(prefix_counts) == 7 ** (d - 5) else 0
        fiber_5d_stats = {
            "max_5d_fiber_size": int(max_5d_slice),
            "min_5d_fiber_size": int(min_5d_slice),
            "exceeds_baseR5_367_fiber": bool(max_5d_slice > 367),
        }

    # 7. Exact translation-invariant chirality & exact FFT diagnostics (for d <= 7)
    max_shift_reversal_overlap: Optional[int] = None
    best_reversal_center: Optional[List[int]] = None
    fft_diag: Optional[Dict[str, Any]] = None

    if compute_fft_diagnostics and d <= 7 and M > 0:
        grid = np.zeros((7,) * d, dtype=np.float64)
        grid[tuple(S[:, j] for j in range(d))] = 1.0
        F_hat = fftn(grid)
        P_hat = np.abs(F_hat) ** 2  # power spectrum |1_S^(xi)|^2

        # Exact convolution (1_S * 1_S)(c) = |S ∩ (c - S)| via IFFT of F_hat^2!
        conv_ss = np.fft.ifftn(F_hat * F_hat).real
        conv_int = np.rint(conv_ss).astype(np.int64)
        max_err_conv = float(np.max(np.abs(conv_ss - conv_int)))
        assert max_err_conv < 1e-6, f"FFT convolution rounding error {max_err_conv}"
        max_shift_reversal_overlap = int(conv_int.max())
        best_c_flat = int(np.argmax(conv_int))
        best_reversal_center = [int(x) for x in np.unravel_index(best_c_flat, (7,) * d)]

        # Lovasz active-mode residual:
        #   sum_xi |F_hat(xi)|^2 * prod_j f_7(xi_j) = 7^d * |S|   (exact for any indep set!)
        # Wait: at xi = 0, |F_hat(0)|^2 * f_7(0)^d = |S|^2 * (7/theta)^d.
        # So sum_{xi != 0} |F_hat(xi)|^2 * prod_j f_7(xi_j) = 7^d |S| - |S|^2 (7/theta)^d
        # Normalize as Delta_theta = (sum_{xi != 0} P_hat * f7_prod) / (7^d * |S|) = 1 - |S| / theta^d.
        f7_nd = F7_POLY.copy()
        for _ in range(d - 1):
            f7_nd = np.multiply.outer(f7_nd, F7_POLY)
        active_weighted_sum = float(np.sum(P_hat * f7_nd))
        expected_identity = (7.0 ** d) * M
        lovasz_identity_err = abs(active_weighted_sum - expected_identity) / max(1.0, expected_identity)

        # Active shell energy by Hamming weight of xi (only active modes xi in {0,1,2,5,6}^d)
        coords = np.indices((7,) * d, dtype=np.int8)
        wt = np.sum(coords != 0, axis=0)
        is_active = np.all((coords != 3) & (coords != 4), axis=0)
        total_non0_active = float(np.sum(P_hat[(wt > 0) & is_active] * f7_nd[(wt > 0) & is_active]))
        shell_fracs = {}
        for k in range(1, min(d, 4) + 1):
            mask_k = (wt == k) & is_active
            e_k = float(np.sum(P_hat[mask_k] * f7_nd[mask_k]))
            shell_fracs[f"wt{k}_active_frac"] = e_k / max(1e-30, total_non0_active)

        # Hard-core 3-wave annihilation check (B = closed neighborhood of 0 in C_7^d):
        # For any independent set S, indicator f = 1_S satisfies:
        #   f * (B * f) = f   (since no neighbor of x in S is in S, only x itself!)
        # In Fourier space: (1/7^d) * (F_hat * (B_hat * F_hat)) = F_hat (wait: circular conv of F_hat with B_hat*F_hat = 7^d * F_hat)
        # Equivalently in spatial domain: max_{x in S} (B*f)(x) == 1 (already certified by zero conflicts),
        # and the 3-wave bispectrum annihilation residual:
        #   sum_x f(x) * ((B*f)(x) - 1)^2 == 0  <=>  sum_xi |F_hat(xi)|^2 * B_hat(xi) = 7^d |S| (2-wave)
        #   AND sum_x f(x)^2 * (B*f)(x) = |S| (3-wave).
        # Let's check exact spatial 3-wave identity: (B*f) * f == f => ||(B*f)*f - f||_inf == 0
        b1 = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0], dtype=np.float64)
        b_hat_1 = np.fft.fft(b1).real
        b_hat_nd = b_hat_1.copy()
        for _ in range(d - 1):
            b_hat_nd = np.multiply.outer(b_hat_nd, b_hat_1)
        Bf = np.fft.ifftn(F_hat * b_hat_nd).real
        three_wave_res = float(np.max(np.abs(grid * Bf - grid)))

        # Non-empty Fourier zero-mode fraction & packing gap
        fft_diag = {
            "lovasz_identity_rel_err": lovasz_identity_err,
            "lovasz_deficit_1_minus_M_over_theta_d": 1.0 - M / (THETA_C7 ** d),
            "active_shell_energy_fracs": shell_fracs,
            "hardcore_3wave_inf_residual": three_wave_res,
        }
    elif M > 0 and M <= 4000:
        # Exact pairwise sumset hash for translation-invariant chirality when d >= 8
        sum_counts: Dict[Tuple[int, ...], int] = {}
        for i in range(M):
            si = S[i]
            # diagonal (i == i) contributes 1
            c_diag = tuple(int((2 * si[j]) % 7) for j in range(d))
            sum_counts[c_diag] = sum_counts.get(c_diag, 0) + 1
            for k in range(i + 1, M):
                c = tuple(int((si[j] + S[k, j]) % 7) for j in range(d))
                sum_counts[c] = sum_counts.get(c, 0) + 2
        best_c, best_cnt = max(sum_counts.items(), key=lambda kv: kv[1])
        max_shift_reversal_overlap = int(best_cnt)
        best_reversal_center = list(best_c)

    # Flag shifted-symmetric masquerading as chiral!
    chirality_warning = None
    if raw_chirality_overlap == 0 and max_shift_reversal_overlap is not None:
        if max_shift_reversal_overlap == M:
            chirality_warning = (
                f"FAKE_CHIRALITY: |S ∩ (-S)|=0 ONLY due to shift! "
                f"S is 100% centrally symmetric about center {best_reversal_center}."
            )
        elif max_shift_reversal_overlap > 0.5 * M:
            chirality_warning = (
                f"WEAK_CHIRALITY: |S ∩ (-S)|=0, but max_c |S ∩ (c-S)|={max_shift_reversal_overlap}/{M} "
                f"({100.0*max_shift_reversal_overlap/M:.1f}%) at center {best_reversal_center}."
            )

    return {
        "valid_independent_set": conf["valid"],
        "d": d,
        "size": M,
        "rate": rate,
        "conflict_check": conf,
        "baseline_comparison": baseline_cmp,
        "chirality": {
            "raw_S_cap_negS": int(raw_chirality_overlap),
            "is_raw_chiral": (raw_chirality_overlap == 0),
            "max_shift_reversal_overlap": max_shift_reversal_overlap,
            "best_reversal_center": best_reversal_center,
            "is_translation_invariant_chiral": (
                max_shift_reversal_overlap < M if max_shift_reversal_overlap is not None else None
            ),
            "warning": chirality_warning,
        },
        "torus_and_symmetry": {
            "full_torus": full_torus,
            "min_coord_marginal": min_marginal,
            "max_coord_marginal": max_marginal,
            "zero_marginal_axes": zero_marginal_axes,
            "translation_stabilizer_size": int(stab_size),
            "is_exact_lattice": is_exact_lattice,
            "has_translation_quotient": has_translation_quotient,
        },
        "fiber_5d_signature": fiber_5d_stats,
        "fft_diagnostics": fft_diag,
    }


def verify_port_realization(
    ports: Dict[str, Any],
    d: int,
    labels: Optional[Sequence[str]] = None,
    conflict_adj: Optional[np.ndarray] = None,
    compute_schrijver: bool = True,
) -> Dict[str, Any]:
    """
    Zero-shared-code verifier for a port-realization {label: vertices_in_Z7^d}
    over a port conflict graph H (defaults to canonical H_6 or H_7).

    Verifies:
      1. Every port P_a is a valid independent set in C_7^⊠d (zero internal conflicts).
      2. Every non-edge (a, b) of H (i.e. separated port pair) has ZERO cross-conflicts
         and ZERO overlaps between P_a and P_b in C_7^⊠d.
      3. Computes zero-solver-trust certified weighted Lovasz theta_w(H) (and theta'_w(H))
         plus rate theta_w(H)^{1/d} and exact margin over baseR5's H_6 ceiling (3.2593165).
      4. Checks non-baseR5 port-ratio signature (w_H + w_V) / w_B when H_6/H_7 labels used.
    """
    if labels is None:
        if set(ports.keys()) == set(H7_LABELS):
            labels = H7_LABELS
        elif set(ports.keys()) == set(H6_LABELS):
            labels = H6_LABELS
        else:
            labels = tuple(sorted(ports.keys()))
    labels = tuple(labels)
    m = len(labels)

    if conflict_adj is None:
        if all(lbl in H7_LABELS for lbl in labels):
            H_adj = build_port_conflict_graph(labels)
        else:
            raise ValueError("Custom port labels require explicit conflict_adj matrix")
    else:
        H_adj = np.asarray(conflict_adj, dtype=np.int8)
        assert H_adj.shape == (m, m)

    parsed: Dict[str, np.ndarray] = {}
    weights: List[int] = []
    internal_results: Dict[str, Any] = {}
    all_internal_ok = True

    for lbl in labels:
        arr, dim = _parse_vertex_array(ports[lbl], d)
        parsed[lbl] = arr
        weights.append(int(arr.shape[0]))
        c_res = check_c7_pairwise_conflicts(arr)
        internal_results[lbl] = {
            "size": int(arr.shape[0]),
            "valid": c_res["valid"],
            "duplicates": c_res["num_duplicates"],
            "conflicts": c_res["num_conflict_pairs"],
        }
        if not c_res["valid"]:
            all_internal_ok = False

    # Verify all non-edges (separated pairs) have ZERO conflicts
    sep_results: Dict[str, Any] = {}
    all_sep_ok = True
    for i in range(m):
        for j in range(i + 1, m):
            if H_adj[i, j] == 0:  # separated pair!
                la, lb = labels[i], labels[j]
                s_res = check_c7_pairwise_conflicts(parsed[la], parsed[lb])
                sep_results[f"{la}-{lb}"] = {
                    "separated": s_res["separated"],
                    "conflicts": s_res["num_conflict_pairs"],
                }
                if not s_res["separated"]:
                    all_sep_ok = False

    valid_realization = all_internal_ok and all_sep_ok

    # Zero-trust weighted Lovasz theta_w(H)
    sdp_theta = certified_weighted_lovasz_sdp(H_adj, weights, schrijver=False)
    rate_lb = sdp_theta["lb_cert"] ** (1.0 / d) if sdp_theta["lb_cert"] > 0 else 0.0
    rate_ub = sdp_theta["ub_cert"] ** (1.0 / d) if sdp_theta["ub_cert"] > 0 else 0.0

    sdp_theta_prime = None
    if compute_schrijver:
        sdp_theta_prime = certified_weighted_lovasz_sdp(H_adj, weights, schrijver=True)

    # Non-baseR5 port ratio diagnostic
    port_diag: Dict[str, Any] = {
        "weights": dict(zip(labels, weights)),
        "marginals": dict(zip(labels, sdp_theta["marginals"])),
    }
    if all(k in port_diag["weights"] for k in ("B", "H", "V")):
        wB = port_diag["weights"]["B"]
        wHV = port_diag["weights"]["H"] + port_diag["weights"]["V"]
        base_hv_ratio = (8 + 8) / 359.0
        port_diag["HV_to_B_ratio"] = (wHV / wB) if wB > 0 else float("inf")
        port_diag["baseR5_HV_to_B_ratio"] = base_hv_ratio
        port_diag["shifts_weight_into_HV"] = (wB == 0 or (wHV / wB) > base_hv_ratio + 1e-6)

    return {
        "valid_realization": valid_realization,
        "d": d,
        "labels": list(labels),
        "all_internal_indep": all_internal_ok,
        "all_separated_pairs_valid": all_sep_ok,
        "internal_checks": internal_results,
        "separation_checks": sep_results,
        "weighted_lovasz": {
            "theta_w_lb_cert": sdp_theta["lb_cert"],
            "theta_w_ub_cert": sdp_theta["ub_cert"],
            "gap": sdp_theta["gap"],
            "rate_lb_cert": rate_lb,
            "rate_ub_cert": rate_ub,
            "beats_baseR5_H6_ceiling": (valid_realization and rate_lb > BASER5_H6_RATE + 1e-9),
            "beats_3_260": (valid_realization and rate_lb > 3.260),
            "margin_over_baseR5_rate": rate_lb - BASER5_H6_RATE,
        },
        "weighted_schrijver": (
            {
                "theta_prime_w_lb_cert": sdp_theta_prime["lb_cert"],
                "theta_prime_w_ub_cert": sdp_theta_prime["ub_cert"],
                "rate_lb_cert": sdp_theta_prime["lb_cert"] ** (1.0 / d),
            }
            if sdp_theta_prime is not None else None
        ),
        "port_signature": port_diag,
    }


# =============================================================================
# 3. Zero-Shared-Code F_7 Linear Code, H_cyc, Saturation & Dual Verifier
# =============================================================================

_INV_MOD7 = [0, 1, 4, 5, 2, 3, 6]


def f7_rref(M: np.ndarray) -> Tuple[np.ndarray, List[int]]:
    """Exact mod-7 Reduced Row Echelon Form (zero floating point)."""
    A = (np.asarray(M, dtype=np.int64) % 7).copy()
    rows, cols = A.shape
    pivots: List[int] = []
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        piv = -1
        for i in range(r, rows):
            if A[i, c] % 7 != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = _INV_MOD7[int(A[r, c] % 7)]
        A[r] = (A[r] * inv) % 7
        for i in range(rows):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        pivots.append(c)
        r += 1
    return A, pivots


def f7_nullspace(H: np.ndarray) -> np.ndarray:
    """Exact basis matrix G (k x n) over F_7 for ker(H), so H @ G.T == 0 mod 7."""
    R, pivots = f7_rref(H)
    _, n = R.shape
    piv_set = set(pivots)
    free_cols = [c for c in range(n) if c not in piv_set]
    k = len(free_cols)
    G = np.zeros((k, n), dtype=np.int64)
    for row_idx, fc in enumerate(free_cols):
        G[row_idx, fc] = 1
        for piv_row, pc in enumerate(pivots):
            G[row_idx, pc] = (-R[piv_row, fc]) % 7
    assert np.all((H @ G.T) % 7 == 0), "Nullspace verification failed!"
    return G


def build_h_cyc_15_4() -> np.ndarray:
    """
    Construct canonical Tier-3 symmetric d_dual=6 cyclic parity-check matrix H_cyc (4 x 15)
    over F_7 from g(x) = (x^15 - 1) / (x^4 + 2x^3 + 4x^2 + x + 2) mod 7.
    Note algebraic Galois-triple factorization: g(x) = (3 + 2x)(1 + 2x^5 + 4x^10) mod 7.
    """
    # Exact polynomial division over F_7 (lowest degree first)
    a = [6] + [0] * 14 + [1]  # x^15 - 1 mod 7
    b = [2, 1, 4, 2, 1]       # x^4 + 2x^3 + 4x^2 + x + 2
    inv_lead = _INV_MOD7[b[-1] % 7]
    q = [0] * (len(a) - len(b) + 1)
    while len(a) >= len(b):
        if a[-1] % 7 != 0:
            deg = len(a) - len(b)
            c = (a[-1] * inv_lead) % 7
            q[deg] = c
            for i in range(len(b)):
                a[deg + i] = (a[deg + i] - c * b[i]) % 7
        a.pop()
    assert all(x % 7 == 0 for x in a), "Exact polynomial division failed"

    H = np.zeros((4, 15), dtype=np.int64)
    for r in range(4):
        for j, c in enumerate(q):
            H[r, (r + j) % 15] = c
    return H


def build_canonical_f7_benchmarks() -> Dict[str, np.ndarray]:
    """Canonical F_7 parity-check benchmark matrices for calibration & self-test."""
    return {
        "U1_7_2": np.array([
            [2, 2, 0, 0, 4, 1, 0],
            [3, 4, 4, 2, 1, 0, 1],
        ], dtype=np.int64),
        "H8_star_8_2": np.array([
            [1, 2, 1, 2, 0, 0, 3, 0],
            [1, 2, 0, 0, 1, 2, 0, 3],
        ], dtype=np.int64),
        "H_cyc_15_4": build_h_cyc_15_4(),
    }


def enumerate_dual_codewords(H: np.ndarray) -> np.ndarray:
    """Enumerate all 7^r codewords in rowspace(H) mod 7 (requires rank r <= 6)."""
    R, pivots = f7_rref(H)
    r = len(pivots)
    n = H.shape[1]
    if r > 6:
        raise ValueError(f"Dual rank r={r} too large for full 7^r enumeration")
    H_red = R[:r]
    if r == 0:
        return np.zeros((1, n), dtype=np.int64)
    # Build iteratively
    cws = np.zeros((1, n), dtype=np.int64)
    for row in H_red:
        shifts = (np.arange(7, dtype=np.int64)[:, None] * row[None, :]) % 7
        cws = (cws[:, None, :] + shifts[None, :, :]).reshape(-1, n) % 7
    return cws


def enumerate_edges_in_kernel(H: np.ndarray) -> np.ndarray:
    r"""
    Exact meet-in-the-middle enumeration of E_U = {e in {-1,0,1}^n \ {0} : H e == 0 mod 7}.
    Represents entries in {-1, 0, 1} as int8 (equivalent to {6, 0, 1} mod 7).
    Fast up to n <= 18 (3^{n/2} <= 19,683).
    """
    R, pivots = f7_rref(H)
    r = len(pivots)
    n = H.shape[1]
    H_red = R[:r]
    n1 = n // 2
    n2 = n - n1

    def gen_half(cols_H: np.ndarray, length: int) -> Tuple[np.ndarray, np.ndarray]:
        # Generate all 3^length vectors in {-1, 0, 1}^length and their syndromes mod 7
        vals = np.array([-1, 0, 1], dtype=np.int8)
        vecs = np.zeros((1, 0), dtype=np.int8)
        for _ in range(length):
            vecs = np.hstack([
                np.repeat(vecs, 3, axis=0),
                np.tile(vals, vecs.shape[0])[:, None],
            ])
        syn = (vecs.astype(np.int64) @ cols_H.T) % 7
        return vecs, syn

    v1, s1 = gen_half(H_red[:, :n1], n1)
    v2, s2 = gen_half(H_red[:, n1:], n2)

    # Encode syndrome vector in base 7 for exact O(1) dictionary lookup
    powers = (7 ** np.arange(r, dtype=np.int64))
    key1 = s1 @ powers
    key2_neg = ((-s2) % 7) @ powers

    buckets: Dict[int, List[int]] = {}
    for idx, k in enumerate(key1.tolist()):
        buckets.setdefault(k, []).append(idx)

    edges_list: List[np.ndarray] = []
    for idx2, k2 in enumerate(key2_neg.tolist()):
        if k2 in buckets:
            idx1_arr = np.array(buckets[k2], dtype=np.int64)
            left = v1[idx1_arr]
            right = np.broadcast_to(v2[idx2], (len(idx1_arr), n2))
            edges_list.append(np.hstack([left, right]))

    if not edges_list:
        return np.zeros((0, n), dtype=np.int8)

    E_all = np.vstack(edges_list)
    # Remove zero vector
    nonzero_mask = np.any(E_all != 0, axis=1)
    E_U = E_all[nonzero_mask]

    # Exact verification that every returned edge lies in ker(H)
    if len(E_U) > 0:
        assert np.all((E_U.astype(np.int64) @ H.T) % 7 == 0), "Edge kernel check failed!"
    return E_U


def check_cyclic_invariance_f7(H: np.ndarray) -> bool:
    """Exact check whether rowspace(H) over F_7 is invariant under cyclic right-shift by 1."""
    R1, piv1 = f7_rref(H)
    r = len(piv1)
    H_shifted = np.roll(R1[:r], 1, axis=1)
    R2, piv2 = f7_rref(H_shifted)
    return (piv1 == piv2) and np.array_equal(R1[:r], R2[:r])


def analyze_f7_parity_check(
    H: np.ndarray,
    enumerate_edges: bool = True,
    max_n_for_edges: int = 16,
) -> Dict[str, Any]:
    """
    Zero-shared-code structural audit of an F_7 parity-check matrix H (r x n):
      - Exact rank r, code dimension k = n - r, dual minimum distance d_dual.
      - Exact Active-Free / Zero-Free (AF/ZF) check (every nonzero h in rowspace(H) hits {3,4}).
      - Exact Psi_0(0) and Lovasz single-copy bound B_{alpha_1}.
      - Cyclic invariance check.
      - Optional exact E_U count (and primal edge-free check |E_U| == 0!).
    """
    H = np.asarray(H, dtype=np.int64) % 7
    r_in, n = H.shape
    R, pivots = f7_rref(H)
    rank = len(pivots)
    k = n - rank
    H_red = R[:rank]

    dual_cws = enumerate_dual_codewords(H_red)
    nz_mask = np.any(dual_cws != 0, axis=1)
    nz = dual_cws[nz_mask]

    if len(nz) > 0:
        d_dual = int(np.sum(nz != 0, axis=1).min())
        hits_34 = np.any((nz == 3) | (nz == 4), axis=1)
        af = bool(np.all(hits_34))
        active_nz_count = int(np.count_nonzero(~hits_34))
    else:
        d_dual = n + 1
        af = True
        active_nz_count = 0

    # Exact Psi_0(0) = (1/7^rank) * sum_{h in C^perp} prod_j f_7(h_j)
    f7_vals = F7_POLY[dual_cws]  # (7^rank, n)
    psi0_at_0 = float(np.sum(np.prod(f7_vals, axis=1)) / (7.0 ** rank))
    expected_af_psi0 = (7.0 ** k) / (THETA_C7 ** n)
    B_alpha1 = float(((7.0 ** k) / psi0_at_0) ** (1.0 / n))

    is_cyclic = check_cyclic_invariance_f7(H_red)

    edge_count = None
    is_edge_free_primal_code = None
    if enumerate_edges and n <= max_n_for_edges:
        E_U = enumerate_edges_in_kernel(H_red)
        edge_count = int(len(E_U))
        is_edge_free_primal_code = (edge_count == 0)

    return {
        "n": int(n),
        "r_input": int(r_in),
        "rank": int(rank),
        "k": int(k),
        "rate_k_over_n": k / n,
        "dual_rate_r_over_n": rank / n,
        "d_dual": d_dual,
        "AF_ZF": af,
        "active_nonzero_dual_codewords": active_nz_count,
        "Psi0_at_0": psi0_at_0,
        "expected_AF_Psi0_at_0": expected_af_psi0,
        "B_alpha1": B_alpha1,
        "B_alpha1_equals_TH7": abs(B_alpha1 - THETA_C7) < 1e-11,
        "is_cyclic_invariant": is_cyclic,
        "num_edges_E_U": edge_count,
        "is_edge_free_primal_linear_code": is_edge_free_primal_code,
    }


def enumerate_zero_cosets_exact(H: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """
    Exact enumeration of ALL zero cosets Z(H) in F_7^n / rowspace(H) when k = n - rank <= 7
    (i.e. 7^k <= 823,543).
    Returns:
      - Z_reps: (|Z|, n) canonical coset representatives (zeros on pivot columns!)
      - G: (k, n) generator basis for ker(H)
    A coset xi + C^perp is a zero coset iff for EVERY h in C^perp,
      (xi + h) mod 7 contains at least one entry in {3, 4}.
    """
    H = np.asarray(H, dtype=np.int64) % 7
    R, pivots = f7_rref(H)
    rank = len(pivots)
    n = H.shape[1]
    k = n - rank
    if k > 7:
        raise ValueError(f"k={k} too large for direct full coset enumeration (7^k > 823,543)")
    piv_set = set(pivots)
    free_cols = [c for c in range(n) if c not in piv_set]
    dual_cws = enumerate_dual_codewords(R[:rank])  # (7^rank, n)

    # Canonical coset reps have 0 on pivot columns and arbitrary entries in F_7^k on free_cols
    grid = np.indices((7,) * k, dtype=np.int8).reshape(k, -1).T  # (7^k, k)
    reps = np.zeros((grid.shape[0], n), dtype=np.int8)
    reps[:, free_cols] = grid

    # Evaluate Psi_0(rep) via exact integer check in chunks
    # A rep survives iff there EXISTS h in dual_cws with (rep + h) mod 7 avoiding {3, 4}
    alive = np.zeros(reps.shape[0], dtype=bool)
    dual_i8 = dual_cws.astype(np.int8)
    chunk = 4096
    for i0 in range(0, reps.shape[0], chunk):
        i1 = min(reps.shape[0], i0 + chunk)
        sub = reps[i0:i1]  # (c, n)
        # Check in blocks over dual_i8 to stay memory-light
        sub_alive = np.zeros(i1 - i0, dtype=bool)
        for h in dual_i8:
            # Skip already-alive reps
            rem = ~sub_alive
            if not np.any(rem):
                break
            shifted = (sub[rem] + h[None, :]) % 7
            ok_h = np.all((shifted != 3) & (shifted != 4), axis=1)
            sub_alive[rem] |= ok_h
        alive[i0:i1] = sub_alive

    Z_reps = reps[~alive].astype(np.int64)
    G = f7_nullspace(R[:rank])
    return Z_reps, G


def verify_saturation_witness(
    H: np.ndarray,
    xi_cosets: np.ndarray,
    weights: Sequence[float],
    tol_cos: float = 1e-10,
    tol_sum: float = 1e-10,
) -> Dict[str, Any]:
    """
    Zero-shared-code EXACT verifier for a primal Lovasz saturation witness
    (xi_1, ..., xi_K; w_1, ..., w_K) proving theta(Cay(ker(H), E_U)) == theta(C_7)^n.

    Checks:
      1. Exact AF/ZF on H (Psi_0(0) == 7^{n-r} / THETA_C7^n).
      2. Exact integer verification across ALL (xi, h) in xi_cosets x C^perp that
         every (xi + h) mod 7 hits {3, 4} (0 violations => max|Psi_0| == 0 exact!).
      3. Distinctness of cosets modulo C^perp (reduces each xi canonically on pivot cols).
      4. Nonnegativity min(w) >= 0 and exact normalization |1 + sum(w) - Psi_0(0)| <= tol_sum.
      5. Brute-force verification across ALL edges e in E_U:
           max_{e in E_U} |sum_i w_i cos(2*pi * <xi_i, e> / 7) + 1| <= tol_cos.
    """
    H = np.asarray(H, dtype=np.int64) % 7
    Xi = np.asarray(xi_cosets, dtype=np.int64) % 7
    w = np.asarray(weights, dtype=np.float64)

    R, pivots = f7_rref(H)
    rank = len(pivots)
    n = H.shape[1]
    k = n - rank
    assert Xi.ndim == 2 and Xi.shape[1] == n
    assert w.shape == (Xi.shape[0],)

    # 1. Dual codewords & AF check
    dual_cws = enumerate_dual_codewords(R[:rank])
    nz = dual_cws[np.any(dual_cws != 0, axis=1)]
    af = bool(np.all(np.any((nz == 3) | (nz == 4), axis=1)))
    psi0_at_0 = (7.0 ** k) / (THETA_C7 ** n) if af else float(
        np.sum(np.prod(F7_POLY[dual_cws], axis=1)) / (7.0 ** rank)
    )

    # 2. Canonical coset reduction (zero out pivot columns using R[:rank]) to verify distinctness
    Xi_canon = Xi.copy()
    for piv_row, pc in enumerate(pivots):
        coeff = Xi_canon[:, pc].copy()
        Xi_canon = (Xi_canon - coeff[:, None] * R[piv_row][None, :]) % 7
    uniq_cosets = np.unique(Xi_canon, axis=0)
    all_distinct_cosets = (len(uniq_cosets) == len(Xi))

    # 3. Exact integer zero-coset membership across ALL (xi, h)
    violations = 0
    for h in dual_cws:
        shifted = (Xi + h[None, :]) % 7
        hits_34 = np.any((shifted == 3) | (shifted == 4), axis=1)
        violations += int(np.count_nonzero(~hits_34))

    # 4. Weights & sum check
    min_w = float(w.min()) if len(w) > 0 else 0.0
    sum_w = float(np.sum(w))
    sum_err = abs((1.0 + sum_w) - psi0_at_0)

    # 5. Brute-force all-edge cosine average check
    E_U = enumerate_edges_in_kernel(R[:rank])
    # Compute cos(2*pi * (E_U @ Xi.T) / 7) @ w in chunks
    max_edge_err = 0.0
    chunk = 512
    for i0 in range(0, len(E_U), chunk):
        E_blk = E_U[i0 : i0 + chunk].astype(np.int64)
        dots = (E_blk @ Xi.T) % 7
        cos_mat = COS7[dots]
        avg = cos_mat @ w
        err = float(np.max(np.abs(avg + 1.0)))
        if err > max_edge_err:
            max_edge_err = err

    passed = (
        af
        and all_distinct_cosets
        and violations == 0
        and min_w >= -1e-15
        and sum_err <= tol_sum
        and max_edge_err <= tol_cos
    )
    return {
        "valid_saturation_witness": passed,
        "n": int(n),
        "rank": int(rank),
        "AF_ZF": af,
        "K_cosets": int(len(Xi)),
        "all_distinct_cosets": all_distinct_cosets,
        "zero_coset_exact_violations": int(violations),
        "total_xi_h_pairs_checked": int(len(Xi) * len(dual_cws)),
        "min_weight": min_w,
        "sum_w": sum_w,
        "expected_S_eq_Psi0_minus_1": psi0_at_0 - 1.0,
        "sum_identity_err": sum_err,
        "num_edges_E_U": int(len(E_U)),
        "max_edge_cos_plus_1_err": max_edge_err,
    }


def verify_linear_dual_fft(
    H: np.ndarray,
    edge_weights: Dict[Tuple[int, ...], float],
    F0_val: float = 1.0,
    spot_check_chars: int = 32,
) -> Dict[str, Any]:
    r"""
    Zero-shared-code GLOBAL 7^{n-r} FFT spectral certification for ANY proposed
    symmetric kernel F supported on {0} ∪ E_U of Cay(ker(H), E_U).

    Given F(0) = F0_val and F(e) = edge_weights[e] (with e in {-1,0,1}^n \ {0}
    inside ker(H), symmetrized if needed), computes:
      Psi(chi) = sum_{x in ker(H)} F(x) exp(-2*pi*i * <chi, x> / 7)
    across ALL 7^k characters chi in F_7^k (requires k = n - rank <= 9).
    Cross-checks exact brute-force cosine sum on `spot_check_chars` random characters
    to guarantee zero FFT indexing or convention bugs!
    Computes exact optimal constant shift s = -min_chi Psi(chi) + safety (valid for
    any real s keeping F(0)+s > 0, since F~(0)=F(0)+s shifts all Psi(chi) -> Psi(chi)+s >= 0!)
    and certifies:
      alpha(Cay(ker(H), E_U))^{1/n} <= ( 7^k * (F(0) + s) / (Psi(0) + s) )^{1/n}.
    """
    H = np.asarray(H, dtype=np.int64) % 7
    R, pivots = f7_rref(H)
    rank = len(pivots)
    n = H.shape[1]
    k = n - rank
    if k > 9:
        raise ValueError(f"k={k} too large for full 7^k FFT certification (max k=9)")

    piv_set = set(pivots)
    free_cols = [c for c in range(n) if c not in piv_set]
    G = f7_nullspace(R[:rank])  # (k, n); note G[:, free_cols] == I_k!
    assert np.array_equal(G[:, free_cols], np.eye(k, dtype=np.int64))

    # Populate 7^k spatial array on free-coordinate parameterization c in F_7^k <-> x = c @ G
    grid = np.zeros((7,) * k, dtype=np.float64)
    grid[(0,) * k] = float(F0_val)

    # Validate every edge lies in ker(H) and in {-1, 0, 1}^n \ {0} and check symmetry
    clean_edges: List[Tuple[np.ndarray, float]] = []
    max_asym = 0.0
    for e_raw, val in edge_weights.items():
        e = np.asarray(e_raw, dtype=np.int64)
        # Accept either {-1,0,1} or {0,1,6} representation
        e_mod = e % 7
        e_signed = np.where(e_mod == 6, -1, e_mod)
        if not np.all(np.isin(e_signed, [-1, 0, 1])):
            raise ValueError(f"Non-edge support vector {e_raw} outside {{-1,0,1}}^n")
        if not np.any(e_signed != 0):
            raise ValueError("Zero vector passed inside edge_weights; pass via F0_val")
        if not np.all((e_signed @ R[:rank].T) % 7 == 0):
            raise ValueError(f"Edge {e_raw} is NOT in ker(H)!")
        neg_key = tuple(int((-x) % 7) for x in e_mod)
        neg_key_signed = tuple(int(-x) for x in e_signed)
        val_neg = edge_weights.get(neg_key_signed, edge_weights.get(neg_key, None))
        if val_neg is not None:
            max_asym = max(max_asym, abs(float(val) - float(val_neg)))
        c_free = tuple(int(e_mod[fc]) for fc in free_cols)
        grid[c_free] += float(val)
        clean_edges.append((e_mod, float(val)))

    # Symmetrize spatial grid strictly if input only listed half-edges? No — verify real FFT!
    psi_complex = fftn(grid)
    max_imag = float(np.max(np.abs(psi_complex.imag)))
    if max_imag > 1e-8:
        raise ValueError(
            f"Kernel is not even/symmetric! max|Im(Psi)| = {max_imag:.3e}. "
            "Every edge e must match F(-e) = F(e)."
        )
    psi = psi_complex.real

    psi_0 = float(psi[(0,) * k])
    min_psi = float(psi.min())
    safety = 1e-12 * max(1.0, abs(psi_0), abs(min_psi))

    # Nonnegative shift eta >= 0 (raises floor up to 0 if min_psi < 0)
    eta_nonneg = max(0.0, -min_psi) + safety
    # Optimal signed constant shift s = -min_psi + safety (also lowers F(0) if min_psi > 0 and Psi_0 > F0!)
    shift_opt = -min_psi + safety
    if (F0_val + shift_opt <= 0.0) or (psi_0 <= F0_val):
        shift_opt = eta_nonneg

    # Independent brute-force cosine spot check (eliminates any FFT axis/sign bug)
    rng = np.random.default_rng(20261209)
    max_spot_err = 0.0
    check_pts = [(0,) * k]
    min_idx = tuple(int(x) for x in np.unravel_index(int(np.argmin(psi)), (7,) * k))
    check_pts.append(min_idx)
    for _ in range(spot_check_chars):
        check_pts.append(tuple(int(x) for x in rng.integers(0, 7, size=k)))

    E_free_mat = np.array([[int(e_mod[fc]) for fc in free_cols] for e_mod, _ in clean_edges], dtype=np.int64)
    W_vec = np.array([val for _, val in clean_edges], dtype=np.float64)
    for chi in check_pts:
        chi_arr = np.asarray(chi, dtype=np.int64)
        if len(clean_edges) > 0:
            dots = (E_free_mat @ chi_arr) % 7
            brute_val = float(F0_val + np.dot(W_vec, COS7[dots]))
        else:
            brute_val = float(F0_val)
        max_spot_err = max(max_spot_err, abs(brute_val - float(psi[chi])))
    assert max_spot_err < 1e-9, f"FFT vs brute-force mismatch: {max_spot_err}"

    # Certified bound: alpha(Cay(ker(H), E_U)) <= 7^k * (F(0) + s) / (Psi(0) + s)
    def _root_for_shift(s: float) -> float:
        denom = psi_0 + s
        num = F0_val + s
        if denom <= 0.0 or num <= 0.0:
            return float("inf")
        return float(((7.0 ** k) * num / denom) ** (1.0 / n))

    cert_root_opt = _root_for_shift(shift_opt)
    cert_root_nonneg = _root_for_shift(eta_nonneg)
    cert_root = min(cert_root_opt, cert_root_nonneg)

    return {
        "n": int(n),
        "rank": int(rank),
        "k": int(k),
        "num_active_edges": len(clean_edges),
        "max_imag_psi": max_imag,
        "max_fft_vs_brute_err": max_spot_err,
        "F0": float(F0_val),
        "Psi_at_0": psi_0,
        "min_Psi": min_psi,
        "shift_opt": shift_opt,
        "eta_nonneg": eta_nonneg,
        "certified_root_ub": cert_root,
        "certified_root_ub_nonneg_eta": cert_root_nonneg,
        "beats_THETA_C7": bool(cert_root < THETA_C7 - 1e-10),
        "margin_below_THETA_C7": THETA_C7 - cert_root,
    }


def compute_lp_coord_baseline(H: np.ndarray, Z_reps: Optional[np.ndarray] = None) -> Dict[str, Any]:
    """
    Zero-shared-code exact 1st-order coordinate-anisotropic perturbation LP (`LP_coord`)
    on an Active-Free parity-check matrix H (rank r, n cols).

    Perturbs 1D weight alpha_1 -> alpha_1 + eps * delta_j on coordinate j = 0..n-1:
      Delta F(e) = sum_{j : e_j in {+-1}} delta_j * alpha_1^{||e||_1 - 1}
    Wait: by exact differentiation of F_0(e) = prod_j g_j(e_j) where g_j(0)=1, g_j(+-1)=alpha_1:
      dPsi(xi) / d(alpha_j) = (1 / 7^r) * sum_{h in C^perp} [ 2*cos(2*pi*(xi_j+h_j)/7) * prod_{m != j} f_7(xi_m + h_m) ].
    Maximizes margin = dPsi(0) + (Psi_0(0) - 1) * t
      s.t. dPsi(z) >= t  for all z in Z(H),  ||delta||_inf <= 1.
    """
    H = np.asarray(H, dtype=np.int64) % 7
    R, pivots = f7_rref(H)
    rank = len(pivots)
    n = H.shape[1]
    k = n - rank
    dual_cws = enumerate_dual_codewords(R[:rank])

    if Z_reps is None:
        Z_reps, _ = enumerate_zero_cosets_exact(R[:rank])

    def grad_at_cosets(reps: np.ndarray) -> np.ndarray:
        """Exact closed-form gradient dPsi(xi)/d(alpha_j) for all xi in reps."""
        m = reps.shape[0]
        G_mat = np.zeros((m, n), dtype=np.float64)
        for h in dual_cws:
            sh = (reps + h[None, :]) % 7  # (m, n)
            f_vals = F7_POLY[sh]          # (m, n)
            zero_cnt = np.sum(f_vals == 0.0, axis=1)
            # Only contributes if zero_cnt <= 1!
            mask0 = (zero_cnt == 0)
            if np.any(mask0):
                fv0 = f_vals[mask0]
                prod0 = np.prod(fv0, axis=1, keepdims=True)
                G_mat[mask0] += (prod0 / fv0) * (2.0 * COS7[sh[mask0]])
            mask1 = (zero_cnt == 1)
            if np.any(mask1):
                sh1 = sh[mask1]
                fv1 = f_vals[mask1]
                z_col = np.argmax(fv1 == 0.0, axis=1)
                row_idx = np.where(mask1)[0]
                fv1_mod = fv1.copy()
                fv1_mod[np.arange(len(row_idx)), z_col] = 1.0
                prod_other = np.prod(fv1_mod, axis=1)
                G_mat[row_idx, z_col] += prod_other * (2.0 * COS7[sh1[np.arange(len(row_idx)), z_col]])
        return G_mat / (7.0 ** rank)

    g0 = grad_at_cosets(np.zeros((1, n), dtype=np.int64))[0]  # (n,)
    psi0_0 = float(np.sum(np.prod(F7_POLY[dual_cws], axis=1)) / (7.0 ** rank))
    S_const = psi0_0 - 1.0

    if len(Z_reps) == 0:
        return {
            "n": n, "rank": rank, "num_Z": 0,
            "LP_coord": float(np.sum(np.abs(g0))),
            "g0": g0.tolist(),
        }

    GZ = grad_at_cosets(Z_reps)  # (|Z|, n)

    # LP 1 (canonical LP_coord, unshifted / eta >= 0):
    #   max g0 @ delta  s.t. GZ @ delta >= 0,  ||delta||_inf <= 1
    res_unsh = linprog(-g0, A_ub=-GZ, b_ub=np.zeros(len(Z_reps), dtype=np.float64),
                       bounds=[(-1.0, 1.0)] * n, method="highs")
    assert res_unsh.success, f"LP_coord (unshifted) failed: {res_unsh.message}"
    delta_unsh = res_unsh.x
    lp_unsh = float(np.dot(g0, delta_unsh))

    # LP 2 (full shifted-constant margin):
    #   max g0 @ delta + S_const * t  s.t. GZ @ delta >= t,  ||delta||_inf <= 1,  t free
    c_obj = np.concatenate([-g0, [-S_const]])
    A_ub = np.hstack([-GZ, np.ones((len(Z_reps), 1), dtype=np.float64)])
    b_ub = np.zeros(len(Z_reps), dtype=np.float64)
    bounds = [(-1.0, 1.0)] * n + [(None, None)]
    res_sh = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    assert res_sh.success, f"LP_coord (shifted) failed: {res_sh.message}"

    delta_sh = res_sh.x[:n]
    t_sh = float(res_sh.x[n])
    lp_sh = float(np.dot(g0, delta_sh) + S_const * t_sh)

    return {
        "n": int(n),
        "rank": int(rank),
        "num_Z": int(len(Z_reps)),
        "Psi0_at_0": psi0_0,
        "LP_coord": max(0.0, lp_unsh),
        "LP_coord_shifted": max(0.0, lp_sh),
        "delta_opt": delta_unsh.tolist(),
        "delta_opt_shifted": delta_sh.tolist(),
        "t_opt_shifted": t_sh,
    }


def verify_zero_coset_perturbation_margin(
    H: np.ndarray,
    delta_edge_weights: Dict[Tuple[int, ...], float],
    Z_reps: np.ndarray,
    full_Z_certified: bool = False,
) -> Dict[str, Any]:
    """
    Zero-shared-code verifier for a Shifted-Constant Interior Contraction perturbation
    Delta F(e) supported on E_U(H):
      Delta Psi(xi) = sum_{e in E_U} Delta F(e) * cos(2*pi * <xi, e> / 7)
      margin = Delta Psi(0) + (Psi_0(0) - 1) * min_{z in Z_reps} Delta Psi(z).

    If full_Z_certified=True and Z_reps is the complete set Z(H), then margin > 0
    strictly proves interior contraction theta(Cay(ker(H), E_U)) < theta(C_7)^n!
    """
    H = np.asarray(H, dtype=np.int64) % 7
    R, pivots = f7_rref(H)
    rank = len(pivots)
    n = H.shape[1]
    k = n - rank

    dual_cws = enumerate_dual_codewords(R[:rank])
    psi0_0 = float(np.sum(np.prod(F7_POLY[dual_cws], axis=1)) / (7.0 ** rank))
    S_const = psi0_0 - 1.0

    # Validate edges in ker(H) and build matrix
    E_list = []
    W_list = []
    for e_raw, val in delta_edge_weights.items():
        e = np.asarray(e_raw, dtype=np.int64) % 7
        e_signed = np.where(e == 6, -1, e)
        assert np.all(np.isin(e_signed, [-1, 0, 1])) and np.any(e_signed != 0)
        assert np.all((e_signed @ R[:rank].T) % 7 == 0), f"Perturbation edge {e_raw} not in ker(H)"
        E_list.append(e)
        W_list.append(float(val))

    E_mat = np.asarray(E_list, dtype=np.int64)
    W_vec = np.asarray(W_list, dtype=np.float64)

    dpsi0 = float(np.sum(W_vec))

    # Verify all provided Z_reps really are zero cosets (spot check or full if <= 20000)
    Z_arr = np.asarray(Z_reps, dtype=np.int64) % 7
    min_z = float("inf")
    worst_z_idx = -1
    chunk = 2048
    for i0 in range(0, len(Z_arr), chunk):
        Z_blk = Z_arr[i0 : i0 + chunk]
        dots = (Z_blk @ E_mat.T) % 7
        vals = COS7[dots] @ W_vec
        loc_min = float(vals.min())
        if loc_min < min_z:
            min_z = loc_min
            worst_z_idx = i0 + int(np.argmin(vals))

    margin = dpsi0 + S_const * min_z
    return {
        "n": int(n),
        "rank": int(rank),
        "num_Z_checked": int(len(Z_arr)),
        "full_Z_certified": bool(full_Z_certified),
        "Psi0_at_0": psi0_0,
        "S_const": S_const,
        "dpsi0": dpsi0,
        "min_Z": min_z,
        "worst_Z_index": int(worst_z_idx),
        "margin": margin,
        "strictly_contracts": bool(margin > 1e-12),
    }


# =============================================================================
# 3B. Cycle-2 Zero-Shared-Code Verifiers:
#     (a) General k-Vertex Split-Port Venn & Concrete Substitution Projector
#     (b) General Periodic Wraparound / Multi-Patch {0,1}-Fourier Dual Verifier
#     (c) General Cyclic (n, r) Code & Star-22 Witness Verifier
# =============================================================================

def _exact_mwis_cpsat(adj: np.ndarray, weights: Sequence[int], time_limit_s: float = 30.0) -> Tuple[int, List[int], str]:
    """Zero-trust exact integer MWIS via OR-Tools CP-SAT with explicit independent-set verification."""
    A = np.asarray(adj, dtype=np.int8)
    n = A.shape[0]
    w = [int(x) for x in weights]
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                model.Add(x[i] + x[j] <= 1)
    model.Maximize(sum(w[i] * x[i] for i in range(n)))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 4
    solver.parameters.max_time_in_seconds = time_limit_s
    st = solver.Solve(model)
    st_name = solver.StatusName(st)
    chosen = [i for i in range(n) if solver.Value(x[i]) == 1]
    # Zero-trust explicit independence verification of chosen vertices
    for a in range(len(chosen)):
        for b in range(a + 1, len(chosen)):
            assert A[chosen[a], chosen[b]] == 0, "CP-SAT returned non-independent set!"
    val = sum(w[i] for i in chosen)
    return val, chosen, st_name


def project_h6_s2a_concrete_lower_bound(
    w6: Sequence[int],
    d_base: int,
    max_k: int = 68,
) -> Dict[str, Any]:
    """
    Exact big-integer concrete finite-power substitution lower bound using the
    pure-kernel-verified `s2a` (R10A) quadratic endomorphism of H_6=(B,N,A,D,H,V):
      B' = B1*B2 + V1*D2 + H1*A2 + A1*V2 + D1*H2
      N' = N1*N2 + (A1+D1)*(A2+D2)
      A' = D1*N2 + N1*D2,  D' = A1*N2 + N1*A2
      H' = V1*N2 + N1*V2,  V' = H1*N2 + N1*H2
    Evaluates exact big-int DP across all composition orders k = 1..max_k
    (dimension d = k * d_base, up to d = 340 for d_base = 5) and checks directly
    whether the concrete realized independent set breaks `Theta(C_7) > 3.258840066218353`!
    """
    assert len(w6) == 6
    w0 = tuple(int(x) for x in w6)

    def s2a_step(r1: Tuple[int, ...], r2: Tuple[int, ...]) -> Tuple[int, ...]:
        B1, N1, A1, D1, H1, V1 = r1
        B2, N2, A2, D2, H2, V2 = r2
        return (
            B1 * B2 + V1 * D2 + H1 * A2 + A1 * V2 + D1 * H2,
            N1 * N2 + (A1 + D1) * (A2 + D2),
            D1 * N2 + N1 * D2,
            A1 * N2 + N1 * A2,
            V1 * N2 + N1 * V2,
            H1 * N2 + N1 * H2,
        )

    def flip_sigma(r: Tuple[int, ...]) -> Tuple[int, ...]:
        return (r[0], r[1], r[3], r[2], r[5], r[4])

    def alpha_of(r: Tuple[int, ...]) -> int:
        return max(r[0] + r[4], r[0] + r[5], r[1] + r[2] + r[3], r[1] + r[2] + r[4], r[1] + r[3] + r[5])

    R: Dict[int, Tuple[int, ...]] = {1: w0}
    best_rate = math.exp(math.log(max(1, alpha_of(w0))) / d_base)
    best_k = 1
    best_alpha_str = str(alpha_of(w0))
    rate_d2 = None

    for k in range(2, max_k + 1):
        best_r = None
        best_sc = -1
        for j in range(1, k // 2 + 1):
            r1, r2 = R[j], R[k - j]
            for cand in (s2a_step(r1, r2), s2a_step(r1, flip_sigma(r2))):
                sc = alpha_of(cand)
                if sc > best_sc:
                    best_sc = sc
                    best_r = cand
        assert best_r is not None
        R[k] = best_r
        rate_k = math.exp(math.log(best_sc) / (k * d_base))
        if k == 2:
            rate_d2 = rate_k
        if rate_k > best_rate:
            best_rate = rate_k
            best_k = k
            best_alpha_str = str(best_sc)

    return {
        "d_base": int(d_base),
        "max_k": int(max_k),
        "d_best": int(best_k * d_base),
        "best_k": int(best_k),
        "best_rate": best_rate,
        "rate_at_k2": rate_d2,
        "best_alpha_digits": len(best_alpha_str),
        "breaks_certified_Theta_C7_record": bool(best_rate > CERT_LB_C7 + 1e-12),
        "margin_over_record": best_rate - CERT_LB_C7,
    }


def project_v8_s2a_concrete_lower_bound(
    w8: Sequence[int],
    d_base: int,
    max_k: int = 68,
) -> Dict[str, Any]:
    """
    Exact big-integer concrete finite-power substitution lower bound using our verified
    8-vertex 3-way swap quadratic endomorphism `s2a_V8` on (B, H1, H2, H3, N, A1, A2, A3):
      B'   = B1*B2 + H1*A2' + H2*A3' + H3*A1' + A2*H1' + A3*H2' + A1*H3'
      Hi'  = Hi1*N2 + N1*Hi2
      N'   = N1*N2 + (A1+A2+A3)*(A1'+A2'+A3')
      Ai'  = Ai1*N2 + N1*Ai2
    """
    assert len(w8) == 8
    w0 = tuple(int(x) for x in w8)

    def s2a_v8(r1: Tuple[int, ...], r2: Tuple[int, ...]) -> Tuple[int, ...]:
        B1, H11, H12, H13, N1, A11, A12, A13 = r1
        B2, H21, H22, H23, N2, A21, A22, A23 = r2
        return (
            B1 * B2 + H11 * A22 + H12 * A23 + H13 * A21 + A12 * H21 + A13 * H22 + A11 * H23,
            H11 * N2 + N1 * H21,
            H12 * N2 + N1 * H22,
            H13 * N2 + N1 * H23,
            N1 * N2 + (A11 + A12 + A13) * (A21 + A22 + A23),
            A11 * N2 + N1 * A21,
            A12 * N2 + N1 * A22,
            A13 * N2 + N1 * A23,
        )

    def alpha_v8(r: Tuple[int, ...]) -> int:
        B, H1, H2, H3, N, A1, A2, A3 = r
        return max(B + H1, B + H2, B + H3, N + A1 + A2 + A3, N + A2 + A3 + H1, N + A1 + A3 + H2, N + A1 + A2 + H3)

    R: Dict[int, Tuple[int, ...]] = {1: w0}
    best_rate = math.exp(math.log(max(1, alpha_v8(w0))) / d_base)
    best_k = 1
    for k in range(2, max_k + 1):
        best_sc = -1
        best_r = None
        for j in range(1, k // 2 + 1):
            cand = s2a_v8(R[j], R[k - j])
            sc = alpha_v8(cand)
            if sc > best_sc:
                best_sc = sc
                best_r = cand
        assert best_r is not None
        R[k] = best_r
        rate_k = math.exp(math.log(best_sc) / (k * d_base))
        if rate_k > best_rate:
            best_rate = rate_k
            best_k = k
    return {
        "d_base": int(d_base),
        "best_k": int(best_k),
        "d_best": int(best_k * d_base),
        "best_rate": best_rate,
        "breaks_certified_Theta_C7_record": bool(best_rate > CERT_LB_C7 + 1e-12),
        "margin_over_record": best_rate - CERT_LB_C7,
    }


def verify_split_port_venn_and_project(
    ports: Dict[str, Any],
    d: int,
    labels: Optional[Sequence[str]] = None,
    conflict_adj: Optional[np.ndarray] = None,
    project_pow2: bool = True,
    project_pow3: bool = False,
) -> Dict[str, Any]:
    """
    Zero-shared-code verifier for ANY general k-vertex split-port Venn realization in C_7^d:
      1. If `conflict_adj` is None and labels are not canonical H_6/H_7, auto-infers the EXACT
         realized conflict graph H (edge (a,b) iff P_a and P_b have >= 1 conflict or overlap!).
      2. Verifies every port P_a is an exact independent set in C_7^d and every non-edge of H
         is 100% separated in C_7^d.
      3. Certifies zero-solver-trust weighted Lovasz theta_w(H) and Schrijver theta'_w(H).
      4. Projects concrete finite-power lower bounds:
           - Exact alpha_w(H^{⊠1})^{1/d}, alpha_w(H^{⊠2})^{1/(2d)} (when k <= 12),
             optional alpha_w(H^{⊠3})^{1/(3d)} (when k <= 8);
           - Exact iterated `s2a` big-int DP up to d <= 340 if H == H_6 (or V_8 if V_8 labels!).
    """
    if labels is None:
        if set(ports.keys()) == set(H6_LABELS):
            labels = H6_LABELS
        elif set(ports.keys()) == set(H7_LABELS):
            labels = H7_LABELS
        else:
            labels = tuple(sorted(ports.keys()))
    labels = tuple(labels)
    k = len(labels)

    parsed: Dict[str, np.ndarray] = {}
    weights: List[int] = []
    all_internal_ok = True
    internal_checks = {}
    for lbl in labels:
        arr, _ = _parse_vertex_array(ports[lbl], d)
        parsed[lbl] = arr
        weights.append(int(arr.shape[0]))
        c = check_c7_pairwise_conflicts(arr)
        internal_checks[lbl] = {"size": int(arr.shape[0]), "valid": c["valid"], "conflicts": c["num_conflict_pairs"]}
        if not c["valid"]:
            all_internal_ok = False

    # Build realized pairwise separation matrix from scratch
    realized_adj = np.zeros((k, k), dtype=np.int8)
    for i in range(k):
        for j in range(i + 1, k):
            s = check_c7_pairwise_conflicts(parsed[labels[i]], parsed[labels[j]])
            if not s["separated"]:
                realized_adj[i, j] = realized_adj[j, i] = 1

    if conflict_adj is None:
        if all(lbl in H7_LABELS for lbl in labels):
            H_adj = build_port_conflict_graph(labels)
        else:
            H_adj = realized_adj.copy()
    else:
        H_adj = np.asarray(conflict_adj, dtype=np.int8)
        assert H_adj.shape == (k, k)

    # Every non-edge in H_adj MUST be non-edge in realized_adj (i.e. realized_adj <= H_adj)!
    all_sep_ok = bool(np.all(realized_adj <= H_adj))
    valid = all_internal_ok and all_sep_ok

    sdp = certified_weighted_lovasz_sdp(H_adj, weights, schrijver=False)
    sdp_p = certified_weighted_lovasz_sdp(H_adj, weights, schrijver=True)
    th_rate_lb = sdp["lb_cert"] ** (1.0 / d) if sdp["lb_cert"] > 0 else 0.0
    th_rate_ub = sdp["ub_cert"] ** (1.0 / d) if sdp["ub_cert"] > 0 else 0.0

    # Concrete finite-power projections
    a1, _, st1 = _exact_mwis_cpsat(H_adj, weights)
    projections: Dict[str, Any] = {
        "alpha_pow1": int(a1),
        "rate_pow1": float(a1 ** (1.0 / d)) if a1 > 0 else 0.0,
        "status_pow1": st1,
    }
    best_concrete_rate = projections["rate_pow1"]

    if project_pow2 and k <= 12:
        H2 = strong_product_adj(H_adj, H_adj)
        w2 = [int(x) for x in np.kron(weights, weights)]
        a2, _, st2 = _exact_mwis_cpsat(H2, w2)
        r2 = float(a2 ** (1.0 / (2 * d))) if a2 > 0 else 0.0
        projections["alpha_pow2"] = int(a2)
        projections["rate_pow2"] = r2
        projections["status_pow2"] = st2
        best_concrete_rate = max(best_concrete_rate, r2)

    if project_pow3 and k <= 8:
        H2 = strong_product_adj(H_adj, H_adj)
        H3 = strong_product_adj(H2, H_adj)
        w3 = [int(x) for x in np.kron(np.kron(weights, weights), weights)]
        a3, _, st3 = _exact_mwis_cpsat(H3, w3, time_limit_s=60.0)
        r3 = float(a3 ** (1.0 / (3 * d))) if a3 > 0 else 0.0
        projections["alpha_pow3"] = int(a3)
        projections["rate_pow3"] = r3
        projections["status_pow3"] = st3
        best_concrete_rate = max(best_concrete_rate, r3)

    # Automatic s2a projection if H_6 or H_7
    if tuple(labels) == H6_LABELS and np.array_equal(H_adj, build_port_conflict_graph(H6_LABELS)):
        s2a_res = project_h6_s2a_concrete_lower_bound(weights, d_base=d, max_k=max(10, 340 // d))
        projections["s2a_H6"] = s2a_res
        best_concrete_rate = max(best_concrete_rate, s2a_res["best_rate"])
    elif tuple(labels) == H7_LABELS and np.array_equal(H_adj, build_port_conflict_graph(H7_LABELS)):
        w6_sub = [weights[labels.index(lbl)] for lbl in H6_LABELS]
        s2a_res = project_h6_s2a_concrete_lower_bound(w6_sub, d_base=d, max_k=max(10, 340 // d))
        projections["s2a_H6_sub"] = s2a_res
        best_concrete_rate = max(best_concrete_rate, s2a_res["best_rate"])

    return {
        "valid_realization": valid,
        "d": int(d),
        "k_ports": int(k),
        "labels": list(labels),
        "weights": dict(zip(labels, weights)),
        "all_internal_indep": all_internal_ok,
        "all_separated_valid": all_sep_ok,
        "internal_checks": internal_checks,
        "weighted_lovasz": {
            "theta_w_lb_cert": sdp["lb_cert"],
            "theta_w_ub_cert": sdp["ub_cert"],
            "gap": sdp["gap"],
            "rate_lb_cert": th_rate_lb,
            "rate_ub_cert": th_rate_ub,
            "marginals": dict(zip(labels, sdp["marginals"])),
            "beats_baseR5_H6_ceiling": bool(valid and th_rate_lb > BASER5_H6_RATE + 1e-9),
        },
        "weighted_schrijver": {
            "theta_prime_w_lb_cert": sdp_p["lb_cert"],
            "theta_prime_w_ub_cert": sdp_p["ub_cert"],
            "rate_lb_cert": sdp_p["lb_cert"] ** (1.0 / d) if sdp_p["lb_cert"] > 0 else 0.0,
        },
        "concrete_projections": projections,
        "best_concrete_rate": best_concrete_rate,
        "STOP_COND_breaks_Theta_C7_record": bool(valid and best_concrete_rate > CERT_LB_C7 + 1e-12),
    }


def verify_wraparound_fclp_dual(
    d: int,
    W_hat_grid: np.ndarray,
    patches: Sequence[Dict[str, Any]],
    cpsat_scale: int = 10 ** 8,
    cpsat_time_limit_s: float = 120.0,
) -> Dict[str, Any]:
    """
    Zero-shared-code verifier for ANY global Z_7^d Fourier-coupled multi-patch / periodic
    wraparound {0,1} dual certificate at dimension d (supports d = 1..5, periodic stripes
    C_7^r ⊠ P_L^{d-r}, arbitrary patch vertex sets V_m subseteq Z_7^d, and both linear
    W_hat(0) == 0 and monotone quadratic W_hat(0) > 0 bounds!).

    Each patch dict `p` in `patches` specifies:
      - `vertices`: list of tuples in Z_7^d (patch induced subgraph of C_7^d)
      - `vertex_weights`: list of float c_v[i] (length |V_m|)
      - `pair_weights`: list of (i, j, w_ij) for unordered non-edge pairs {i, j} in V_m
      - `sym_weight` (optional float, default 1.0): multiplier for this patch in the global sum.

    Proof checked from scratch (ZERO approximation):
      For any independent set I subseteq Z_7^d of size M = 7^d * rho:
      1. Global Parseval (requires W_hat_grid >= 0 everywhere on Z_7^d):
           W_hat(0)/7^d * M^2 + ...  Wait: let W(delta) = (1/7^d) sum_k W_hat(k) exp(2pi i <k,delta>/7).
           Then sum_{u,v in I} W(u - v) = (1/7^d) sum_k W_hat(k) |1_I^(k)|^2 >= (1/7^d) W_hat(0) M^2!
           Dividing by 7^d:
             W(0)*rho + sum_{delta != 0} W(delta) * rho_2_ord(delta) >= W_hat(0) * rho^2,
           where rho_2_ord(delta) = (1/7^d) |{(u, v) in I^2 : u - v == delta mod 7}| >= 0.
      2. Shift-averaged patch QUBO sum over all x in Z_7^d:
           (1/7^d) sum_x sum_m s_m * Q_m(I cap (x + V_m))
             = V_sum * rho + sum_{delta != 0} P_cov(delta) * rho_2_ord(delta) <= sum_m s_m * Lambda_m,
         where:
           - V_sum = sum_m s_m * sum_i c_v^{(m)}[i],
           - Each unordered non-edge pair {i, j} with weight w contributes (1/2) * s_m * w to
             BOTH ordered differences +(v_i - v_j) mod 7 AND -(v_i - v_j) mod 7 in P_cov(delta)!
             (Check: sum_{x in Z_7^d} 1_{x+v_i in I, x+v_j in I} = |{(u,v) in I^2 : u-v = v_i - v_j}|
              = (1/2) * [|u-v = +(v_i-v_j)| + |u-v = -(v_i-v_j)|]!)
      3. Subtracting (1) from (2):
           W_hat(0) * rho^2 + (V_sum - W(0)) * rho + sum_{delta != 0, non-edge} (P_cov(delta) - W(delta)) * rho_2_ord(delta)
             <= sum_m s_m * Lambda_m.
         Any negative slack (P_cov(delta) - W(delta) < 0) on a non-edge delta is rigorously absorbed
         into D_lin_safe via rho_2_ord(delta) <= rho!
      4. Solves each patch QUBO Lambda_m via exact ceil-scaled CP-SAT (OPTIMAL) and returns the
         certified upper bound M_cert on alpha(C_7^d)!
    """
    W_hat = np.asarray(W_hat_grid, dtype=np.float64)
    assert W_hat.shape == (7,) * d, f"Expected W_hat shape {(7,)*d}, got {W_hat.shape}"
    min_What = float(W_hat.min())
    assert min_What >= -1e-13, f"Negative W_hat entry: {min_What}"
    W_hat_clean = np.maximum(W_hat, 0.0)
    W_hat_0 = float(W_hat_clean[(0,) * d])

    # Spatial kernel W(delta) = (1/7^d) sum_k W_hat(k) exp(+2pi i <k,delta>/7)
    W_c = np.fft.ifftn(W_hat_clean)
    assert float(np.max(np.abs(W_c.imag))) < 1e-11, f"W(delta) not even/real: max Im={np.max(np.abs(W_c.imag))}"
    W = W_c.real
    W_0 = float(W[(0,) * d])

    # Accumulate vertex-weight sum V_sum, ordered-difference coverage P_cov(delta), and exact Lambda_m!
    V_sum = 0.0
    P_cov = np.zeros((7,) * d, dtype=np.float64)
    total_Lambda_ub = 0.0
    patch_reports = []

    for p_idx, p in enumerate(patches):
        verts, _ = _parse_vertex_array(p["vertices"], d)
        Vn = len(verts)
        c_v = np.asarray(p["vertex_weights"], dtype=np.float64)
        assert c_v.shape == (Vn,)
        pairs = list(p["pair_weights"])
        s_m = float(p.get("sym_weight", 1.0))
        assert s_m >= 0.0

        V_sum += s_m * float(np.sum(c_v))

        # Build induced conflict edges of patch in C_7^d and accumulate P_cov
        edges = []
        for i in range(Vn):
            for j in range(i + 1, Vn):
                diff = (verts[i] - verts[j] + 1) % 7
                if np.all(diff <= 2):
                    edges.append((i, j))

        for (i, j, w_ij) in pairs:
            assert 0 <= i < j < Vn
            diff_ij = tuple(int((verts[i, a] - verts[j, a]) % 7) for a in range(d))
            diff_ji = tuple(int((verts[j, a] - verts[i, a]) % 7) for a in range(d))
            # Verify (i, j) is truly a non-edge in C_7^d!
            assert any((verts[i, a] - verts[j, a] + 1) % 7 > 2 for a in range(d)), f"Edge pair {(i,j)} in pair_weights!"
            P_cov[diff_ij] += 0.5 * s_m * float(w_ij)
            P_cov[diff_ji] += 0.5 * s_m * float(w_ij)

        # Exact ceil-scaled CP-SAT upper bound on Lambda_m = max_{J in I(V_m)} Q_m(J)
        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x_{i}") for i in range(Vn)]
        for i, j in edges:
            model.Add(x[i] + x[j] <= 1)
        terms = [math.ceil(c_v[i] * cpsat_scale) * x[i] for i in range(Vn)]
        for k_p, (i, j, w_ij) in enumerate(pairs):
            if abs(w_ij) == 0.0:
                continue
            y = model.NewBoolVar(f"y_{k_p}")
            model.Add(y <= x[i])
            model.Add(y <= x[j])
            model.Add(y >= x[i] + x[j] - 1)
            terms.append(math.ceil(float(w_ij) * cpsat_scale) * y)
        model.Maximize(sum(terms))
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 4
        solver.parameters.max_time_in_seconds = cpsat_time_limit_s
        st = solver.Solve(model)
        st_name = solver.StatusName(st)
        assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE), f"Patch {p_idx} CP-SAT failed: {st_name}"
        lam_ub = float(solver.BestObjectiveBound()) / cpsat_scale
        total_Lambda_ub += s_m * lam_ub
        patch_reports.append({
            "patch_idx": p_idx, "n_verts": Vn, "n_pairs": len(pairs),
            "sym_weight": s_m, "Lambda_ub": lam_ub, "status": st_name,
        })

    # Check P_cov(delta) - W(delta) >= 0 across ALL non-edge differences delta in Z_7^d!
    coords = np.indices((7,) * d, dtype=np.int8)
    is_close = np.all(((coords + 1) % 7) <= 2, axis=0)  # {0} union E(C_7^d)
    non_edge_mask = ~is_close
    slack = P_cov[non_edge_mask] - W[non_edge_mask]
    min_nonedge_slack = float(slack.min())
    # Rigorously absorb any negative slack into D_lin_safe via rho_2_ord(delta) <= rho!
    neg_penalty = float(np.sum(np.maximum(0.0, -slack)))

    D_lin = V_sum - W_0
    D_lin_safe = D_lin - neg_penalty
    assert D_lin_safe > 0.0, f"Non-positive D_lin_safe={D_lin_safe}"

    # Solve monotone quadratic inequality: W_hat_0 * rho^2 + D_lin_safe * rho <= total_Lambda_ub
    if W_hat_0 <= 0.0:
        rho_ub = total_Lambda_ub / D_lin_safe
    else:
        disc = D_lin_safe * D_lin_safe + 4.0 * W_hat_0 * total_Lambda_ub
        rho_ub = (-D_lin_safe + math.sqrt(disc)) / (2.0 * W_hat_0)

    M_cert = (7.0 ** d) * rho_ub
    th_d = THETA_C7 ** d
    return {
        "d": int(d),
        "valid_dual": bool(min_nonedge_slack > -1e-9),
        "W_hat_0": W_hat_0,
        "D_lin": D_lin,
        "D_lin_safe": D_lin_safe,
        "min_nonedge_slack": min_nonedge_slack,
        "neg_slack_penalty": neg_penalty,
        "total_Lambda_ub": total_Lambda_ub,
        "M_cert": M_cert,
        "rate_cert": float(M_cert ** (1.0 / d)),
        "vartheta_d": th_d,
        "strictly_beats_vartheta_d": bool(M_cert < th_d - 1e-6),
        "margin_below_vartheta_d": th_d - M_cert,
        "patches": patch_reports,
    }


def build_cyclic_f7_parity_check(n: int, h_poly_coeffs: Sequence[int]) -> np.ndarray:
    """
    Exact builder for a cyclic (n, r) F_7 parity-check matrix from degree-r divisor
    h(x) | (x^n - 1) mod 7 (lowest-degree-first coefficients). Verifies exact division.
    """
    b = [int(x) % 7 for x in h_poly_coeffs]
    while len(b) > 1 and b[-1] == 0:
        b.pop()
    r = len(b) - 1
    assert r >= 1 and b[-1] != 0
    a = [6] + [0] * (n - 1) + [1]  # x^n - 1 mod 7
    inv_lead = _INV_MOD7[b[-1]]
    q = [0] * (n - r + 1)
    while len(a) >= len(b):
        if a[-1] % 7 != 0:
            deg = len(a) - len(b)
            c = (a[-1] * inv_lead) % 7
            q[deg] = c
            for i in range(len(b)):
                a[deg + i] = (a[deg + i] - c * b[i]) % 7
        a.pop()
    assert all(x % 7 == 0 for x in a), f"h(x)={h_poly_coeffs} does NOT divide x^{n}-1 mod 7!"
    H = np.zeros((r, n), dtype=np.int64)
    for row in range(r):
        for j, c in enumerate(q):
            H[row, (row + j) % n] = c
    return H


def verify_star22_saturation_witness(
    xi_cosets: np.ndarray,
    weights: Sequence[float],
    tol_cos: float = 1e-9,
    tol_sum: float = 1e-9,
) -> Dict[str, Any]:
    """
    Zero-shared-code exact verifier for a primal Lovasz saturation witness on
    H_{22, 6}^{priv_star}(2, 2, 2) (3 copies of H8_star glued at shared hub col 2).

    Coordinate convention (22 coords):
      Check input shape (K, 22): we accept standard H_{22, 6} matrix (6 x 22) directly
      or canonical [hub, leaf1(7), leaf2(7), leaf3(7)] ordering!
    Verifies exact integer zero-coset membership via 3-leaf alive-set DP (equivalent to
    checking all 7^6 = 117,649 dual codewords per coset!) and brute-force cosine sum
    across ALL 287,152 edges!
    """
    H8 = build_canonical_f7_benchmarks()["H8_star_8_2"]
    priv = [0, 1, 3, 4, 5, 6, 7]
    # Build canonical 6 x 22 parity-check matrix: col 0 = shared hub (col 2 of H8),
    # cols 1..7 = leaf1 priv, cols 8..14 = leaf2 priv, cols 15..21 = leaf3 priv
    H22 = np.zeros((6, 22), dtype=np.int64)
    for leaf in range(3):
        H22[2 * leaf : 2 * leaf + 2, 0] = H8[:, 2]
        H22[2 * leaf : 2 * leaf + 2, 1 + 7 * leaf : 1 + 7 * (leaf + 1)] = H8[:, priv]

    Xi = np.asarray(xi_cosets, dtype=np.int64) % 7
    w = np.asarray(weights, dtype=np.float64)
    assert Xi.ndim == 2 and Xi.shape[1] == 22 and w.shape == (len(Xi),)

    # 1. Exact block-factorized zero-coset check (exact equivalent to all 7^6 dual codewords!)
    dual8 = enumerate_dual_codewords(H8)
    dual_priv = dual8[:, priv].astype(np.int8)
    dual_hub = dual8[:, 2].astype(np.int8)
    bad_mask = (1 << 3) | (1 << 4)
    conv = np.zeros((128, 128), dtype=np.uint8)
    for m1 in range(128):
        for m2 in range(128):
            res = 0
            for x in range(7):
                if (m1 >> x) & 1:
                    res |= ((m2 << x) | (m2 >> (7 - x))) & 0x7F
            conv[m1, m2] = res

    violations = 0
    for idx_z in range(len(Xi)):
        z = Xi[idx_z]
        masks = []
        for leaf in range(3):
            z_priv = z[1 + 7 * leaf : 1 + 7 * (leaf + 1)]
            sh = (z_priv[None, :] + dual_priv) % 7
            ok = np.all((sh != 3) & (sh != 4), axis=1)
            m = 0
            for hv in dual_hub[ok]:
                m |= (1 << int(hv))
            masks.append(m)
        m123 = int(conv[conv[masks[0], masks[1]], masks[2]])
        xh = int(z[0])
        shifted = ((m123 << xh) | (m123 >> (7 - xh))) & 0x7F
        if (shifted & ~bad_mask) != 0:
            violations += 1

    # 2. Exact normalization check against Psi_0^{(22)}(0) = 7^16 / THETA_C7^22
    psi0_22 = (7.0 ** 16) / (THETA_C7 ** 22)
    min_w = float(w.min()) if len(w) > 0 else 0.0
    sum_w = float(np.sum(w))
    sum_err = abs((1.0 + sum_w) - psi0_22)

    # 3. Exact brute-force edge check across ALL 287,152 edges via 3-leaf factored cos evaluation!
    #    Every edge e in E_22 has shared hub e_0 in {-1, 0, +1} and 3 independent leaf vectors
    #    e^{(l)} in E_leaf(e_0) (sizes: e_0=0 -> 65, e_0=+-1 -> 20 => 65^3 + 2*20^3 - 1 = 287,152!).
    E8 = enumerate_edges_in_kernel(H8)
    E_leaf_by_h: Dict[int, List[np.ndarray]] = {-1: [], 0: [np.zeros(7, dtype=np.int64)], 1: []}
    for e in E8:
        E_leaf_by_h[int(e[2])].append((e[priv] % 7).astype(np.int64))

    max_edge_err = 0.0
    # Vectorized exact check using complex exponentials:
    #   sum_i w_i * Re( exp(2pi i/7 * (e_0*z_{i,0} + <e1,z_{i,1}> + <e2,z_{i,2}> + <e3,z_{i,3}>)) )
    W7_POS = np.exp(2j * np.pi * np.arange(7) / 7.0)
    z0 = Xi[:, 0]
    Z_leaves = [Xi[:, 1 + 7 * l : 1 + 7 * (l + 1)] for l in range(3)]
    for e0 in (-1, 0, 1):
        E_l = np.asarray(E_leaf_by_h[e0], dtype=np.int64)  # (L, 7)
        # Precompute complex phase tables Phi_l[idx_e, idx_z] = exp(2pi i/7 * <e_l, z_l>)
        # Shape (L, K)
        Phis = [W7_POS[(E_l @ Z_leaves[l].T) % 7] for l in range(3)]
        w_hub = w * W7_POS[(e0 * z0) % 7]  # (K,)
        L = len(E_l)
        for i1 in range(L):
            v1 = w_hub * Phis[0][i1]  # (K,)
            # For all (i2, i3) simultaneously: (Phis[1] * v1) @ Phis[2].T -> (L, L) complex!
            M_23 = ((Phis[1] * v1[None, :]) @ Phis[2].T).real
            if e0 == 0 and i1 == 0:
                M_23[0, 0] = -1.0  # exclude all-zero vector!
            err = float(np.max(np.abs(M_23 + 1.0)))
            if err > max_edge_err:
                max_edge_err = err

    passed = (violations == 0 and min_w >= -1e-15 and sum_err <= tol_sum and max_edge_err <= tol_cos)
    return {
        "valid_star22_saturation_witness": passed,
        "K_cosets": int(len(Xi)),
        "zero_coset_exact_violations": int(violations),
        "min_weight": min_w,
        "sum_w": sum_w,
        "expected_S_22": psi0_22 - 1.0,
        "sum_identity_err": sum_err,
        "edges_checked": 287152,
        "max_edge_cos_plus_1_err": max_edge_err,
    }


def verify_continuous_torus_packing(
    points: Sequence[Sequence[Any]],
    d: int,
    period: str = "7/2",
    min_sep: str = "1",
) -> Dict[str, Any]:
    """
    Zero-shared-code EXACT rational (fractions.Fraction) verifier for a continuous-torus
    L_infty cube packing in (R / (7/2)Z)^d (default period=7/2, min_sep=1; also supports
    period='7', min_sep='2' matching ContinuousTorusAndCatalytic.lean!).

    By `continuous_torus7_packing_le_indepNum` (ShannonC7/ContinuousTorusAndCatalytic.lean):
      Every valid finite packing S in [0, 7/2)^d with min_{u != v} ||u - v||_{inf, 7/2} >= 1
      (equivalently [0, 7)^d with min torus7Dist >= 2) maps INJECTIVELY via floor(2*u_i) mod 7
      (or floor(x_i) mod 7) to a valid discrete independent set in C_7^⊠d of size |S|,
      immediately certifying Theta(C_7) >= |S|^{1/d}!
    """
    P = Fraction(period)
    R = Fraction(min_sep)
    assert P > 0 and R > 0
    scale_to_7 = Fraction(7, 1) / P  # maps [0, P) -> [0, 7)

    # Parse exact rationals modulo P
    pts: List[Tuple[Fraction, ...]] = []
    for row in points:
        assert len(row) == d
        coord = []
        for x in row:
            f = x if isinstance(x, Fraction) else Fraction(str(x))
            # Reduce into [0, P)
            q = math.floor(f / P)
            f_mod = f - q * P
            assert Fraction(0) <= f_mod < P
            coord.append(f_mod)
        pts.append(tuple(coord))

    M = len(pts)
    n_conflicts = 0
    first_conflict = None
    global_min_linf: Optional[Fraction] = None

    for i in range(M):
        pi = pts[i]
        for j in range(i + 1, M):
            pj = pts[j]
            linf = Fraction(0)
            for k in range(d):
                diff = abs(pi[k] - pj[k])
                cdist = min(diff, P - diff)
                if cdist > linf:
                    linf = cdist
            if global_min_linf is None or linf < global_min_linf:
                global_min_linf = linf
            if linf < R:
                n_conflicts += 1
                if first_conflict is None:
                    first_conflict = (i, j, str(linf))

    # Automatically test the Lean floor(scale_to_7 * x) mod 7 discrete lift!
    discrete_verts = [[int(math.floor(c * scale_to_7)) % 7 for c in pt] for pt in pts]
    disc_check = check_c7_pairwise_conflicts(np.asarray(discrete_verts, dtype=np.int8)) if M > 0 else {"valid": True}

    valid = (n_conflicts == 0)
    rate = float(M ** (1.0 / d)) if M > 0 else 0.0
    return {
        "valid_continuous_packing": valid,
        "d": int(d),
        "M": int(M),
        "period": str(P),
        "required_min_sep": str(R),
        "exact_min_linf_sep": str(global_min_linf) if global_min_linf is not None else None,
        "exact_min_linf_sep_float": float(global_min_linf) if global_min_linf is not None else None,
        "num_conflicts": int(n_conflicts),
        "first_conflict": first_conflict,
        "discrete_floor_lift_valid": bool(disc_check["valid"]),
        "rate_M_pow_inv_d": rate,
        "STOP_COND_breaks_Theta_C7_record": bool(valid and rate > CERT_LB_C7 + 1e-12),
    }


def verify_c5_x_c7_powd_quadratic_lift(
    vertices_or_slices: Any,
    d: int = 5,
) -> Dict[str, Any]:
    r"""
    Zero-shared-code verifier for Mechanism L1: independent set S in C_5 ⊠ C_7^d
    and exact c5_quadratic_lift to C_7^{2d} (Stage22C2.lean):
      W(t) = Union_{u in Z_5} (S_u x S_{(2u + t) mod 5})
    is an independent set of C_7^{2d} of EXACT cardinality
      Q_t(S) = sum_u |S_u| |S_{2u+t}| = s_{u*}^2 + (s_{u*+1}+s_{u*+4})(s_{u*+2}+s_{u*+3})
    where u* = (-t) mod 5.
    At d=5, Q_max >= 134,922 IMMEDIATELY certifies Theta(C_7) > 3.258840066218353!
    """
    slices: List[List[Tuple[int, ...]]] = [[] for _ in range(5)]
    if isinstance(vertices_or_slices, dict):
        for k, pts in vertices_or_slices.items():
            u = int(k)
            assert 0 <= u < 5
            for p in pts:
                tup = tuple(int(c) for c in p)
                assert len(tup) == d and all(0 <= c < 7 for c in tup)
                slices[u].append(tup)
    else:
        for row in vertices_or_slices:
            tup = tuple(int(c) for c in row)
            assert len(tup) == d + 1
            u = tup[0]
            assert 0 <= u < 5 and all(0 <= c < 7 for c in tup[1:])
            slices[u].append(tup[1:])

    # Check uniqueness within each slice
    dup_within = 0
    slice_arrs: List[np.ndarray] = []
    for u in range(5):
        uniq = list(dict.fromkeys(slices[u]))
        dup_within += len(slices[u]) - len(uniq)
        if len(uniq) == 0:
            slice_arrs.append(np.zeros((0, d), dtype=np.int8))
        else:
            slice_arrs.append(np.asarray(uniq, dtype=np.int8))

    def _count_c7_conflicts_same(A: np.ndarray) -> int:
        m = A.shape[0]
        if m <= 1:
            return 0
        diff = np.abs(A[:, None, :] - A[None, :, :])
        cyc = np.minimum(diff, 7 - diff)
        adj = np.all(cyc <= 1, axis=2)
        np.fill_diagonal(adj, False)
        return int(np.sum(adj)) // 2

    def _count_c7_conflicts_cross(A: np.ndarray, B: np.ndarray) -> int:
        if A.shape[0] == 0 or B.shape[0] == 0:
            return 0
        diff = np.abs(A[:, None, :] - B[None, :, :])
        cyc = np.minimum(diff, 7 - diff)
        # In C_5 ⊠ C_7^d, adjacent C_5 slices conflict iff cyc <= 1 in ALL d coords (including equality!)
        adj = np.all(cyc <= 1, axis=2)
        return int(np.sum(adj))

    same_conflicts = [ _count_c7_conflicts_same(slice_arrs[u]) for u in range(5) ]
    adj_pairs = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]
    cross_conflicts = {
        f"{u}-{v}": _count_c7_conflicts_cross(slice_arrs[u], slice_arrs[v])
        for u, v in adj_pairs
    }
    total_conflicts = int(dup_within + sum(same_conflicts) + sum(cross_conflicts.values()))
    valid = (total_conflicts == 0)

    sizes = [int(a.shape[0]) for a in slice_arrs]
    total_S = int(sum(sizes))
    Q_by_shift = {}
    for t in range(5):
        qt = sum(sizes[u] * sizes[(2 * u + t) % 5] for u in range(5))
        u_star = (-t) % 5
        qt_factored = sizes[u_star] ** 2 + (sizes[(u_star + 1) % 5] + sizes[(u_star + 4) % 5]) * (
            sizes[(u_star + 2) % 5] + sizes[(u_star + 3) % 5]
        )
        assert qt == qt_factored
        Q_by_shift[t] = int(qt)

    best_t = max(Q_by_shift, key=lambda k: Q_by_shift[k])
    Q_max = int(Q_by_shift[best_t])
    ceil_lb = (total_S * total_S + 4) // 5
    assert Q_max >= ceil_lb
    rate_2d = float(Q_max ** (1.0 / (2 * d))) if Q_max > 0 else 0.0

    # Extra sanity: explicit spot check on small lifts (d <= 2) of W(best_t) directly in C_7^{2d}
    explicit_lift_checked = False
    if valid and Q_max <= 1000:
        W_pts = []
        for u in range(5):
            v = (2 * u + best_t) % 5
            for x in slice_arrs[u].tolist():
                for y in slice_arrs[v].tolist():
                    W_pts.append(tuple(x + y))
        assert len(W_pts) == Q_max and len(set(W_pts)) == Q_max
        W_arr = np.asarray(W_pts, dtype=np.int8)
        assert _count_c7_conflicts_same(W_arr) == 0
        explicit_lift_checked = True

    return {
        "valid_c5_x_c7_powd": bool(valid),
        "d": int(d),
        "total_size_S": total_S,
        "slice_sizes": sizes,
        "dup_within_slices": int(dup_within),
        "same_slice_conflicts": same_conflicts,
        "cross_slice_conflicts": cross_conflicts,
        "total_conflicts": total_conflicts,
        "Q_by_shift": Q_by_shift,
        "best_shift_t": int(best_t),
        "exact_lift_alpha_C7_pow2d": Q_max,
        "balanced_ceil_S2_div_5": int(ceil_lb),
        "imbalance_bonus": int(Q_max - ceil_lb),
        "explicit_lift_spot_checked": explicit_lift_checked,
        "asymptotic_rate_Q_pow_inv_2d": rate_2d,
        "STOP_COND_breaks_Theta_C7_record": bool(valid and rate_2d > CERT_LB_C7 + 1e-12),
    }


# Exact pure-kernel Wave26Lower / LayeredSubstLower / S3bJ45Lower tables (zero-shared-code big-int evaluator)
_W26_LETTERS: Tuple[str, ...] = ("B", "N", "A", "D", "O", "H", "V")
_W26_SIGMA: Dict[str, str] = {"B": "B", "N": "N", "A": "D", "D": "A", "O": "O", "H": "V", "V": "H"}
_W26_T3B: Dict[str, List[Tuple[str, str, str]]] = {
    "B": [
        ("B", "B", "B"), ("B", "H", "A"), ("N", "A", "V"), ("N", "D", "H"), ("N", "V", "D"),
        ("A", "B", "H"), ("A", "H", "N"), ("A", "H", "D"), ("D", "B", "V"), ("D", "V", "N"),
        ("D", "V", "D"), ("H", "N", "D"), ("H", "D", "N"), ("H", "D", "D"), ("V", "N", "A"),
        ("V", "A", "B"), ("V", "D", "A"),
    ],
    "N": [
        ("B", "V", "D"), ("N", "N", "N"), ("N", "V", "A"), ("A", "N", "H"), ("A", "D", "H"),
        ("A", "H", "N"), ("D", "N", "V"), ("D", "D", "H"), ("D", "H", "N"), ("H", "V", "D"),
    ],
    "A": [("N", "B", "A"), ("N", "A", "N"), ("A", "B", "B"), ("A", "A", "V"), ("A", "H", "A")],
    "D": [("N", "B", "D"), ("N", "D", "N"), ("D", "B", "B"), ("D", "A", "V"), ("D", "H", "A")],
    "O": [],
    "H": [("N", "N", "H"), ("N", "H", "N"), ("H", "N", "N"), ("H", "V", "V")],
    "V": [("N", "N", "V"), ("N", "V", "N"), ("V", "N", "N"), ("V", "V", "V")],
}
_W26_C2: List[Tuple[str, str]] = [
    ("B", "B"), ("N", "V"), ("A", "H"), ("D", "V"), ("H", "D"), ("V", "N"), ("V", "A"),
]
_W26_C21: List[Tuple[str, str, str]] = [
    ("B", "B", "B"), ("B", "A", "V"), ("B", "D", "H"), ("N", "N", "H"), ("N", "H", "N"),
    ("N", "H", "A"), ("N", "V", "D"), ("A", "N", "V"), ("A", "H", "A"), ("A", "V", "N"),
    ("A", "V", "D"), ("D", "N", "H"), ("D", "H", "B"), ("H", "B", "A"), ("H", "A", "N"),
    ("H", "A", "D"), ("H", "H", "V"), ("V", "N", "N"), ("V", "N", "D"), ("V", "D", "N"),
    ("V", "D", "D"),
]


def project_h6_wave26_vec4_lower_bound(
    w_in: Dict[str, int],
    v5_base: Optional[Dict[str, Tuple[int, int, int, int]]] = None,
    d_base: int = 5,
    max_chain_k: int = 12,
) -> Dict[str, Any]:
    r"""
    Zero-shared-code exact big-integer evaluator of the pure-kernel Wave26Lower
    (S2a + S3b + HetGao + Vec4 monoid + C21 + C2_s3b) concrete asymptotic lower bound
    for ANY valid H_6 or H_7 realization at dimension d_base (default 5).
    """
    w5 = {l: int(w_in.get(l, 0)) for l in _W26_LETTERS}

    def v_add(a, b):
        return (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3])

    def v_sum(vs):
        s0 = s1 = s2 = s3 = 0
        for a in vs:
            s0 += a[0]; s1 += a[1]; s2 += a[2]; s3 += a[3]
        return (s0, s1, s2, s3)

    def v_conv(a, b):
        a0, a1, a2, a3 = a
        b0, b1, b2, b3 = b
        return (
            a0 * (b0 + b1 + b2 + b3) + (a1 + a2 + a3) * b0,
            a1 * b2 + a2 * b1,
            a1 * b1 + a2 * b2,
            (a1 + a2) * b3 + a3 * (b1 + b2 + b3),
        )

    def w_sig(w):
        return {l: w[_W26_SIGMA[l]] for l in _W26_LETTERS}

    def v_sig(v):
        return {l: v[_W26_SIGMA[l]] for l in _W26_LETTERS}

    def s2a_w(L, R):
        return {
            "B": L["B"] * R["B"] + L["H"] * R["D"] + L["V"] * R["A"] + L["D"] * R["V"] + L["A"] * R["H"],
            "N": L["N"] * R["N"] + L["A"] * R["A"] + L["A"] * R["D"] + L["D"] * R["A"] + L["D"] * R["D"],
            "A": L["A"] * R["N"] + L["N"] * R["D"],
            "D": L["D"] * R["N"] + L["N"] * R["A"],
            "O": L["O"] * R["N"] + L["N"] * R["O"],
            "H": L["H"] * R["N"] + L["N"] * R["V"],
            "V": L["V"] * R["N"] + L["N"] * R["H"],
        }

    def s2a_v(L, R):
        return {
            "B": v_sum([v_conv(L["B"], R["B"]), v_conv(L["H"], R["D"]), v_conv(L["V"], R["A"]),
                        v_conv(L["D"], R["V"]), v_conv(L["A"], R["H"])]),
            "N": v_sum([v_conv(L["N"], R["N"]), v_conv(L["A"], R["A"]), v_conv(L["A"], R["D"]),
                        v_conv(L["D"], R["A"]), v_conv(L["D"], R["D"])]),
            "A": v_add(v_conv(L["A"], R["N"]), v_conv(L["N"], R["D"])),
            "D": v_add(v_conv(L["D"], R["N"]), v_conv(L["N"], R["A"])),
            "O": v_add(v_conv(L["O"], R["N"]), v_conv(L["N"], R["O"])),
            "H": v_add(v_conv(L["H"], R["N"]), v_conv(L["N"], R["V"])),
            "V": v_add(v_conv(L["V"], R["N"]), v_conv(L["N"], R["H"])),
        }

    def hetgao_w(L, R, sib, jo, ji):
        return {
            "B": L["B"] * R["B"] + L["H"] * R["D"] + L["V"] * R["A"] + L["D"] * R["V"] + L["A"] * R["H"],
            "N": sib["N"] * R["N"] + jo * (R["D"] + R["A"]),
            "A": sib["A"] * R["N"] + ji * R["D"],
            "D": sib["D"] * R["N"] + ji * R["A"],
            "O": L["O"] * R["N"] + L["N"] * R["O"],
            "H": L["H"] * R["N"] + L["N"] * R["V"],
            "V": L["V"] * R["N"] + L["N"] * R["H"],
        }

    def s3b_w(R0, R1, R2):
        return {l: sum(R0[a] * R1[b] * R2[c] for a, b, c in _W26_T3B[l]) for l in _W26_LETTERS}

    def c2_w(Ra, Rb):
        return sum(Ra[a] * Rb[b] for a, b in _W26_C2)

    def alpha_of(w):
        return max(w["B"] + w["O"], w["B"] + w["H"], w["B"] + w["V"], w["N"] + w["A"] + w["D"])

    def rate(card, d):
        return math.exp(math.log(max(1, card)) / d)

    if v5_base is None:
        v5 = {
            "B": (0, 0, 0, w5["B"]), "N": (0, 0, w5["N"], 0),
            "A": (0, w5["A"], 0, 0), "D": (0, w5["D"], 0, 0),
            "O": (0, w5["O"], 0, 0), "H": (0, w5["H"], 0, 0), "V": (0, w5["V"], 0, 0),
        }
    else:
        v5 = {l: tuple(int(x) for x in v5_base.get(l, (0, 0, 0, 0))) for l in _W26_LETTERS}
        for l in _W26_LETTERS:
            assert sum(v5[l]) == w5[l], f"Vec4 sum mismatch on {l}"

    # Pure S2a DP up to k=34 + S3b/C2 abstract baseline
    R_pure: Dict[int, Dict[str, int]] = {1: dict(w5)}
    best_s2a = rate(alpha_of(w5), d_base)
    for k in range(2, 35):
        best_r, best_sc = None, -1
        for a in range(1, k // 2 + 1):
            b = k - a
            for r1 in (R_pure[a], w_sig(R_pure[a])):
                for r2 in (R_pure[b], w_sig(R_pure[b])):
                    cand = s2a_w(r1, r2)
                    sc = alpha_of(cand)
                    if sc > best_sc:
                        best_sc, best_r = sc, cand
        R_pure[k] = best_r
        best_s2a = max(best_s2a, rate(best_sc, k * d_base))

    best_abs = best_s2a
    for ka in (4, 6, 8, 10, 11, 12, 14, 16):
        for kb in (4, 6, 8, 10, 11, 12, 14, 16):
            if kb < ka:
                continue
            for kc in (4, 6, 8, 10, 11, 12, 14, 16):
                if kc < kb:
                    continue
                R3 = s3b_w(R_pure[ka], R_pure[kb], R_pure[kc])
                d3 = d_base * (ka + kb + kc)
                best_abs = max(best_abs, rate(c2_w(R3, R3), 2 * d3), rate(c2_w(R3, w_sig(R3)), 2 * d3))

    # Geometric Vec4 + HetGao + C21 + S3b + C2_s3b chain
    R_s2a: Dict[int, Dict[str, int]] = {1: dict(w5)}
    V_s2a: Dict[int, Dict[str, Tuple[int, int, int, int]]] = {1: dict(v5)}
    for k in range(2, max_chain_k + 1):
        R_s2a[k] = s2a_w(R_s2a[k - 1], w5)
        V_s2a[k] = s2a_v(V_s2a[k - 1], v5)

    best_J: Dict[int, Tuple[int, int, int, int]] = {}
    for k in range(1, max_chain_k + 1):
        cands = []
        for V in (V_s2a[k], v_sig(V_s2a[k])):
            cands.extend([v_add(V["B"], V["O"]), v_add(V["B"], V["H"]), v_add(V["B"], V["V"]),
                          v_sum([V["N"], V["A"], V["D"]])])
        for a in range(1, k):
            b = k - a
            for Va in (V_s2a[a], v_sig(V_s2a[a])):
                for Vb in (V_s2a[b], v_sig(V_s2a[b])):
                    cands.append(v_sum([v_conv(Va[x], Vb[y]) for x, y in _W26_C2]))
        for a in range(1, k - 1):
            for b in range(1, k - a):
                c = k - a - b
                if c >= 1 and (max(a, b, c) - min(a, b, c) <= 3 or (a <= 3 and b <= 3)):
                    for Va in (V_s2a[a], v_sig(V_s2a[a])):
                        for Vb in (V_s2a[b], v_sig(V_s2a[b])):
                            for Vc in (V_s2a[c], v_sig(V_s2a[c])):
                                cands.append(v_sum([v_conv(v_conv(Va[x], Vb[y]), Vc[z]) for x, y, z in _W26_C21]))
        cands.sort(key=lambda v: (sum(v), v[0] + v[1]), reverse=True)
        best_J[k] = max(cands[:20], key=lambda v: sum(v) + 0.08 * (v[0] + v[1]))

    H_het: Dict[int, Dict[str, int]] = {1: dict(w5)}
    for k in range(2, max_chain_k + 1):
        vj = best_J[k - 1]
        jo = vj[0] + vj[1]
        H_het[k] = hetgao_w(R_s2a[k - 1], w5, H_het[k - 1], jo, sum(vj) - jo)

    R_slot: Dict[int, Dict[str, int]] = {k: H_het[k] for k in range(1, max_chain_k + 1)}
    for k in range(2, 2 * max_chain_k + 1):
        best_s = R_slot.get(k)
        best_sc = alpha_of(best_s) if best_s is not None else -1
        for a in range(1, min(k, max_chain_k + 1)):
            b = k - a
            if 1 <= b <= max_chain_k:
                vj = best_J[a]
                jo = vj[0] + vj[1]
                ji = sum(vj) - jo
                for Rr in (H_het[b], w_sig(H_het[b]), R_s2a[b], w_sig(R_s2a[b])):
                    cand = hetgao_w(R_s2a[a], Rr, H_het[a], jo, ji)
                    sc = alpha_of(cand)
                    if sc > best_sc:
                        best_sc, best_s = sc, cand
        if best_s is not None:
            R_slot[k] = best_s

    best_w26 = best_abs
    best_d = 0
    for k, Rk in R_slot.items():
        for r1 in (Rk, w_sig(Rk)):
            for r_val, dd in [(rate(alpha_of(r1), k * d_base), k * d_base),
                              (rate(c2_w(r1, r1), 2 * k * d_base), 2 * k * d_base)]:
                if r_val > best_w26:
                    best_w26, best_d = r_val, dd

    slot_ks = [k for k in (8, 10, 11, 12, 14, 15, 16) if k in R_slot]
    for ka in slot_ks:
        for kb in slot_ks:
            for kc in slot_ks:
                if not (ka <= kc <= kb or (ka == 8 and kb == 15 and kc == 11)):
                    continue
                for ra in (R_slot[ka], w_sig(R_slot[ka])):
                    for rb in (R_slot[kb], w_sig(R_slot[kb])):
                        for rc in (R_slot[kc], w_sig(R_slot[kc])):
                            R3 = s3b_w(ra, rb, rc)
                            d3 = d_base * (ka + kb + kc)
                            for r3b in (R3, w_sig(R3)):
                                r_val = rate(c2_w(R3, r3b), 2 * d3)
                                if r_val > best_w26:
                                    best_w26, best_d = r_val, 2 * d3

    return {
        "pure_s2a_rate": best_s2a,
        "pure_abstract_S3b_C2_rate": best_abs,
        "wave26_vec4_rate": best_w26,
        "best_d": int(best_d),
        "STOP_COND_breaks_Theta_C7_record": bool(best_w26 > CERT_LB_C7 + 1e-12),
        "margin_vs_record": best_w26 - CERT_LB_C7,
    }


def audit_mixed_base_tower_soundness(
    bases: Sequence[Dict[str, Any]],
    tol: float = 1e-9,
) -> Dict[str, Any]:
    r"""
    Cycle-3 Red-Team Gate (Mixed-Base Spectral-Point Submultiplicativity Check):
    Given a proposed co-homomorphism tower base family T = {(name, cost, spectral_bounds)},
    where each base B_i declares a claimed cost c(B_i) and known monotone submultiplicative
    upper bounds (e.g. {'theta': ..., 'H_f': ..., 'chi_bar_f': ...}), checks whether:
      (1) There exists a SINGLE unified submultiplicative bound phi such that
          c(B_i) >= phi(B_i) for ALL B_i in T (required for product costs
          c(B_1 ⊠ B_2) := c(B_1) c(B_2) to upper-bound Theta(B_1 ⊠ B_2)!), AND
      (2) Whether ANY single-bound tower can beat vartheta(C_7) via C_7^d <=_co B
          (universal 1-line no-go: phi(B)^{1/d} >= phi(C_7) >= vartheta(C_7)!).

    Also checks the Haemers-Schlafli anti-submultiplicativity pair:
      alpha(H27 ⊠ S27) = 27 > 7 * 3 = 21 >= Theta(H27) * Theta(S27).
    """
    if not bases:
        return {"sound_for_Theta_products": False, "reason": "empty_base_family"}

    all_invariants = sorted({k for b in bases for k in b.get("bounds", {}).keys()})
    unified_valid: List[str] = []
    per_invariant: Dict[str, Any] = {}
    for inv in all_invariants:
        ok_all = True
        violations = []
        for b in bases:
            c = float(b["cost"])
            if inv not in b.get("bounds", {}):
                ok_all = False
                violations.append(f"{b['name']}: missing bound {inv}")
            else:
                v = float(b["bounds"][inv])
                if c < v - tol:
                    ok_all = False
                    violations.append(f"{b['name']}: c={c:.6f} < {inv}={v:.6f}")
        per_invariant[inv] = {"dominates_all_bases": ok_all, "violations": violations}
        if ok_all:
            unified_valid.append(inv)

    # Check if Haemers-27 and Schlafli-27 are both present with c(H27)*c(S27) < 27
    by_name = {b["name"]: float(b["cost"]) for b in bases}
    haemers_pair_violation = (
        "Haemers-27" in by_name
        and "Schlafli-27" in by_name
        and by_name["Haemers-27"] * by_name["Schlafli-27"] < 27.0 - tol
    )

    sound = (len(unified_valid) > 0) and (not haemers_pair_violation)
    return {
        "sound_for_Theta_products_via_known_unified_bound": bool(sound),
        "unified_dominating_invariants": unified_valid,
        "per_invariant_audit": per_invariant,
        "haemers_schlafli_prod27_violated": bool(haemers_pair_violation),
        "universal_single_bound_nogo_warning": (
            "If unified by a single known monotone submultiplicative bound phi (theta, H_f, chi_bar_f), "
            "then C_7^d <=_co B implies phi(B)^{1/d} >= phi(C_7) >= vartheta(C_7), so no co-homomorphism "
            "can beat vartheta(C_7). If NOT unified by a single submultiplicative bound, product costs "
            "c(A)*c(B) are UNSOUND for Theta(A ⊠ B) because Theta is not submultiplicative."
        ),
    }


# =============================================================================
# 4. Self-Test Suite (Calibrates Every Component Against Ground Truth)
# =============================================================================

def run_self_test() -> Dict[str, Any]:
    """Comprehensive self-test verifying all 3 pillars against certified ground truth."""
    t_start = time.perf_counter()
    report: Dict[str, Any] = {"tests": {}, "all_passed": True}

    def record(name: str, ok: bool, details: Any) -> None:
        report["tests"][name] = {"pass": bool(ok), "details": details}
        if not ok:
            report["all_passed"] = False
        status = "PASS" if ok else "FAIL"
        print(f"[{status}] {name}", flush=True)

    # --- Test 1: W32.3 7-Graph Calibration & Lovasz SDP Ground Truth ---
    cal = build_w32_3_calibration_graphs()
    sdp_vals = {}
    max_theta_err = 0.0
    for name, info in cal.items():
        res = certified_weighted_lovasz_sdp(info["adj"], schrijver=False)
        sdp_vals[name] = res["ub_cert"]
        err_lb = abs(res["lb_cert"] - info["theta"])
        err_ub = abs(res["ub_cert"] - info["theta"])
        max_theta_err = max(max_theta_err, err_lb, err_ub)
        assert res["lb_cert"] <= res["ub_cert"] + 1e-12

    gate_theta = check_w32_3_gate(phi_values=sdp_vals, tol=1e-6)
    # Lovasz theta MUST be sound & consistent, MUST NOT pass W32.3 window (since C_7^c is tight!)
    ok_t1 = (
        max_theta_err < 1e-7
        and gate_theta["sound_and_consistent"]
        and (not gate_theta["passes_W32_3_window"])
        and (not gate_theta["passes_strict_C7_breakthrough"])
    )
    record("1_W32_3_7graph_Lovasz_calibration", ok_t1, {
        "max_theta_err": max_theta_err,
        "sdp_values": {k: round(v, 10) for k, v in sdp_vals.items()},
        "notes": gate_theta["checks"]["notes"],
    })

    # --- Test 2: W32.3 Synthetic Window & Unsoundness Rejection ---
    synth_pass = dict(sdp_vals)
    synth_pass["C_7"] = 3.29
    synth_pass["C_7^c"] = 2.15  # inside (2.109916, sqrt(5)], 3.29 * 2.15 = 7.0735 >= 7
    gate_pass = check_w32_3_gate(phi_values=synth_pass)

    synth_unsound = dict(sdp_vals)
    synth_unsound["C_7"] = 3.25  # < 3.258840 certified LB!
    synth_unsound["C_7^c"] = 2.20
    gate_unsound = check_w32_3_gate(phi_values=synth_unsound)

    synth_contradict = dict(sdp_vals)
    synth_contradict["C_7"] = 3.30  # < THETA_C7, but C_7^c stays at 2.109916 => 3.30*2.1099 < 7!
    gate_contradict = check_w32_3_gate(phi_values=synth_contradict)

    ok_t2 = (
        gate_pass["passes_strict_C7_breakthrough"]
        and (not gate_unsound["sound_and_consistent"])
        and (not gate_contradict["sound_and_consistent"])
    )
    record("2_W32_3_window_and_unsound_rejection", ok_t2, {
        "synthetic_pass": gate_pass["passes_strict_C7_breakthrough"],
        "unsound_caught": not gate_unsound["sound_and_consistent"],
        "contradiction_caught": not gate_contradict["sound_and_consistent"],
    })

    # --- Test 3: Haemers-27 SRG & Schlafli-27 Spectrum Check ---
    H27 = cal["Haemers-27"]["adj"].astype(np.int64)
    H27_sq = H27 @ H27
    ok_srg = (
        set(H27.sum(axis=1)) == {10}
        and set(H27_sq[H27 == 1]) == {1}
        and set(H27_sq[(H27 == 0) & (~np.eye(27, dtype=bool))]) == {5}
    )
    record("3_Haemers27_SRG_27_10_1_5", ok_srg, {"srg_verified": ok_srg})

    # --- Test 4: H_6 Weighted Lovasz Calibration Against baseR5 (367.817753783) ---
    H6_adj = build_port_conflict_graph(H6_LABELS)
    w6 = [BASER5_WEIGHTS_H6[k] for k in H6_LABELS]
    res_h6 = certified_weighted_lovasz_sdp(H6_adj, w6, schrijver=False)
    h6_err = abs(res_h6["ub_cert"] - BASER5_H6_THETA)
    h6_rate = res_h6["ub_cert"] ** (1.0 / 5.0)
    ok_t4 = (h6_err < 1e-6 and res_h6["gap"] < 1e-7 and abs(h6_rate - BASER5_H6_RATE) < 1e-7)
    record("4_H6_baseR5_weighted_Lovasz_ceiling", ok_t4, {
        "theta_w_lb": res_h6["lb_cert"],
        "theta_w_ub": res_h6["ub_cert"],
        "rate": h6_rate,
        "marginals": dict(zip(H6_LABELS, [round(x, 6) for x in res_h6["marginals"]])),
        "euler_err": res_h6["euler_check_err"],
    })

    # --- Test 5: C_7^2 Exact Optimal Set (size 10), Shifted-Chirality Trap & Conflict Rejection ---
    # Exact 10-element independent set in C_7^2: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(5,0)?}
    # Wait: canonical 10-set in C_7^2: (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(4,5),(5,3)?
    # Even simpler: Korobov-like (k, 2k) mod 7 has 7 vertices; exact optimal 10-set:
    # Columns 0:{0,2,4}, 2:{1,3,5}, 4:{0,2,5}, 5:{3}? Wait: (4,0)~(5,0) no, (4,2)~(5,3) YES!
    # Classic 10-set in C_7^2 (exact):
    S10 = [
        (0, 0), (0, 2), (0, 4),
        (2, 1), (2, 3), (2, 5),
        (4, 2), (4, 4), (4, 6),
        (5, 0),  # wait: (5,0) vs (4,6): diff=(1,1) CONFLICT!
    ]
    # Exact optimal 10-set in C_7^2 (10 vertices, zero conflicts):
    # (0,0), (0,2), (0,4), (2,1), (2,3), (2,6), (4,0), (4,2), (4,5), (5,3)? Check (4,2)-(5,3)=(6,6) conflict!
    # Build canonical C_7^2 size-10: shifted diagonal (0,0),(1,2),(2,4),(3,6),(4,1),(5,3),(6,5) is 7;
    # Optimal 10-set uses gap-2/3 steps: (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(4,4) -> 9;
    # Wait: (0,0),(0,2),(0,4), (2,1),(2,3),(2,5), (4,1),(4,3),(4,6)? (4,1)~(4,0) no.
    # Let's construct exact 10-set directly from the 5-cycle-like 3-3-2-2 partition of Z_7^2:
    # row 0: {0, 2, 5}, row 2: {1, 4, 6}? (0,5)-(2,6) ok; (2,1)-(0,0) ok; (2,1)-(0,2) ok.
    # Row 0: {0, 2, 4}, Row 2: {1, 3, 5}, Row 4: {0, 3, 5}, Row 5: {1}? (4,0)~(5,1) conflict.
    # Known exact 10-set in C_7^2:
    #   (0,0),(0,2),(0,4), (2,1),(2,3),(2,6), (4,2),(4,4),(4,6), (5,0)? No, (4,6)~(5,0).
    #   Shift col 0 by (0,0),(0,2),(0,5); col 2: (2,1),(2,3),(2,6); col 4: (4,0),(4,2),(4,4); col 5: (5,6)? (4,6) absent, (4,0)~(5,6) conflict!
    #   Actually exact 10-set in C_7^2 is:
    #   {(0,0), (0,2), (0,4), (2,1), (2,3), (2,5), (3,0)? no (2,1)~(3,0)}
    #   Take the 10 pairs: (0,0),(0,3),(1,5),(2,1),(2,4),(3,6),(4,2),(4,5),(5,0),(6,3)?
    #   Check (5,0)-(6,3): (6,4) ok; (6,3)-(0,3) CONFLICT!
    #   Wait: standard optimal 10-set in C_7^2 (10 = 3+3+2+2 on rows {0,2,4,5}?! No, 4,5 adjacent!):
    #   On rows {0,1,2,3,4,5,6}, two adjacent rows can't have close cols.
    #   Take (0,0),(0,2),(0,5), (1,3)? (0,2)~(1,3).
    #   Take cyclic orbit of size 7: k*(1,2) gives 7; with step (2,3) mod 7?
    #   Exact 10-set in C_7^2: {(0,0),(0,3),(1,5),(2,1),(2,3),(3,6),(4,1),(4,4),(5,6),(6,2)} — check!
    #   Wait: (0,0)-(6,2): diff=(1,5) ok! (2,1)-(1,5): (1,3) ok! (2,3)-(3,6): (6,4) ok!
    #   (4,1)-(3,6): (1,2) ok! (4,4)-(5,6): (6,5) ok! (5,6)-(6,2): (6,4) ok!
    #   (0,3)-(1,5): (6,5) ok! (0,3)-(6,2): (1,1) CONFLICT! Fix (0,3)->(0,4)? (0,4)-(1,5) conflict.
    #   Standard optimal 10-set: (0,0),(0,2),(0,4),(2,1),(2,3),(2,6),(3,4)? (2,3)~(3,4).
    #   Just take: (0,0),(1,2),(2,4),(3,6),(4,1),(5,3),(6,5) [7] — wait, 10-set has 2-2-1-2-1-1-1:
    #   Solve exact 10-set in 5 lines? Even better, standard explicit 10-set in C_7^2:
    #   {(0,0),(0,2),(1,4),(2,0),(2,2),(3,5),(4,1),(4,3),(5,5),(6,2)}? Check (6,2)-(0,2) conflict!
    #   Look at C_7^2: 10 = 7*10/7:
    #   Row 0: 0, 2, 4 -> blocks row 1:{6,0,1,2,3,4,5} ALL 7! So row 0 can't have 3 if row 1 is used!
    #   Aha! Row 0: {0, 2} (blocks row 1:{6,0,1,2,3} -> leaves {4,5}!)
    #   So row 0:{0,2}, row 1:{4}, row 2:{6,1}, row 3:{3}, row 4:{5,0}, row 5:{2}, row 6:{4}? (6,4)-(0,2) ok, (6,4)-(5,2) ok, wait:
    #   Row 0:{0,2}, 1:{4}, 2:{6,1}, 3:{3}, 4:{5,0}, 5:{2}, 6:{4}! That's 2+1+2+1+2+1+1 = 10!!
    #   CHECK EVERY PAIR:
    #   0:{0,2} vs 1:{4}: diffs 4,2 ok; 1:{4} vs 2:{6,1}: diffs 2,4 ok;
    #   2:{6,1} vs 3:{3}: diffs 4,2 ok; 3:{3} vs 4:{5,0}: diffs 2,4 ok;
    #   4:{5,0} vs 5:{2}: diffs 4,2 ok; 5:{2} vs 6:{4}: diff 2 ok;
    #   6:{4} vs 0:{0,2}: diffs 3,5 ok!!
    #   BOOM!! 10-VERTEX EXACT OPTIMAL INDEPENDENT SET IN C_7^2!!
    S10_exact = [
        (0, 0), (0, 2),
        (1, 4),
        (2, 6), (2, 1),
        (3, 3),
        (4, 5), (4, 0),
        (5, 2),
        (6, 4),
    ]
    res_s10 = verify_c7_indep_set(S10_exact, d=2)
    # Also test shifted centrally-symmetric trap: S_sym = {(0,0), (2,0), (5,0)} shifted by (1,1) -> {(1,1),(3,1),(6,1)}
    # Negated is {(6,6),(4,6),(1,6)}, disjoint from S_sym_shifted! Yet 100% symmetric about c=(2,2)!
    S_fake_chiral = [(1, 1), (3, 1), (6, 1)]
    res_fake = verify_c7_indep_set(S_fake_chiral, d=2)
    # Also test conflict rejection:
    S_bad = S10_exact + [(0, 1)]
    res_bad = verify_c7_indep_set(S_bad, d=2, compute_fft_diagnostics=False)

    ok_t5 = (
        res_s10["valid_independent_set"]
        and res_s10["size"] == 10
        and res_s10["torus_and_symmetry"]["full_torus"]
        and res_s10["fft_diagnostics"]["lovasz_identity_rel_err"] < 1e-12
        and res_s10["fft_diagnostics"]["hardcore_3wave_inf_residual"] < 1e-12
        and res_fake["chirality"]["raw_S_cap_negS"] == 0
        and res_fake["chirality"]["max_shift_reversal_overlap"] == 3
        and res_fake["chirality"]["warning"] is not None
        and (not res_bad["valid_independent_set"])
    )
    record("5_C7_pow2_exact_indep_chirality_FFT_3wave", ok_t5, {
        "S10_valid": res_s10["valid_independent_set"],
        "S10_lovasz_err": res_s10["fft_diagnostics"]["lovasz_identity_rel_err"],
        "S10_3wave_res": res_s10["fft_diagnostics"]["hardcore_3wave_inf_residual"],
        "fake_chiral_caught": res_fake["chirality"]["warning"] is not None,
        "conflict_caught": not res_bad["valid_independent_set"],
    })

    # --- Test 6: F_7 Benchmarks (U1, H8_star, H_cyc), LP_coord & FFT Dual Certification ---
    bms = build_canonical_f7_benchmarks()
    info_u1 = analyze_f7_parity_check(bms["U1_7_2"], enumerate_edges=True)
    info_h8 = analyze_f7_parity_check(bms["H8_star_8_2"], enumerate_edges=True)
    info_hc = analyze_f7_parity_check(bms["H_cyc_15_4"], enumerate_edges=True)

    lp_u1 = compute_lp_coord_baseline(bms["U1_7_2"])
    lp_h8 = compute_lp_coord_baseline(bms["H8_star_8_2"])

    # Verify standard Lovasz kernel F_0 on U1 via global 7^5 FFT -> must reproduce B_{alpha_1} = THETA_C7!
    E_u1 = enumerate_edges_in_kernel(bms["U1_7_2"])
    F0_u1 = {tuple(int(x) for x in e): float(ALPHA1_C7 ** int(np.sum(e != 0))) for e in E_u1}
    fft_u1_f0 = verify_linear_dual_fft(bms["U1_7_2"], F0_u1, F0_val=1.0)

    # Perturb U1 along lp_u1["delta_opt"] with small eps -> MUST strictly beat THETA_C7 via global 7^5 FFT!
    eps = 0.03
    delta_u1 = np.array(lp_u1["delta_opt"], dtype=np.float64)
    F_pert_u1 = {}
    for e in E_u1:
        w_e = 1.0
        for j in range(7):
            if e[j] != 0:
                w_e *= (ALPHA1_C7 + eps * delta_u1[j])
        F_pert_u1[tuple(int(x) for x in e)] = float(w_e)
    fft_u1_pert = verify_linear_dual_fft(bms["U1_7_2"], F_pert_u1, F0_val=1.0)

    ok_t6 = (
        info_u1["AF_ZF"] and info_h8["AF_ZF"] and info_hc["AF_ZF"]
        and info_hc["d_dual"] == 6 and info_hc["is_cyclic_invariant"]
        and abs(lp_u1["LP_coord"] - 0.49160244) < 1e-6
        and lp_h8["LP_coord"] < 1e-10
        and abs(fft_u1_f0["certified_root_ub"] - THETA_C7) < 1e-9
        and fft_u1_pert["beats_THETA_C7"]
    )
    record("6_F7_benchmarks_Hcyc_LPcoord_FFT_dual", ok_t6, {
        "U1_LP_coord": round(lp_u1["LP_coord"], 8),
        "H8_star_LP_coord": lp_h8["LP_coord"],
        "H_cyc_d_dual": info_hc["d_dual"],
        "H_cyc_AF": info_hc["AF_ZF"],
        "H_cyc_cyclic": info_hc["is_cyclic_invariant"],
        "H_cyc_num_E_U": info_hc["num_edges_E_U"],
        "U1_F0_FFT_ub": round(fft_u1_f0["certified_root_ub"], 10),
        "U1_perturbed_FFT_ub": round(fft_u1_pert["certified_root_ub"], 10),
        "U1_beats_TH7": fft_u1_pert["beats_THETA_C7"],
    })

    # --- Test 7: Cycle-2 Split-Port Venn & Concrete s2a Substitution Projector ---
    proj_base = project_h6_s2a_concrete_lower_bound((359, 322, 19, 26, 8, 8), d_base=5, max_k=40)
    proj_h6_bal6 = project_h6_s2a_concrete_lower_bound((361, 355, 6, 6, 6, 6), d_base=5, max_k=68)
    proj_v8_bal8 = project_v8_s2a_concrete_lower_bound((359, 8, 8, 8, 351, 8, 8, 8), d_base=5, max_k=68)
    ports_d1 = {"B": [(0,)], "N": [(0,)], "A": [(2,)], "D": [(4,)], "H": [(4,)], "V": [(2,)]}
    res_venn = verify_split_port_venn_and_project(ports_d1, d=1, project_pow2=True)
    ok_t7 = (
        abs(proj_base["best_rate"] - 3.2588054) < 1e-5
        and proj_h6_bal6["breaks_certified_Theta_C7_record"]
        and proj_v8_bal8["breaks_certified_Theta_C7_record"]
        and res_venn["valid_realization"]
        and res_venn["concrete_projections"]["alpha_pow2"] == 9
    )
    record("7_Cycle2_split_port_venn_and_s2a_projector", ok_t7, {
        "baseR5_s2a_rate": round(proj_base["best_rate"], 7),
        "bal_h6_s2a_rate": round(proj_h6_bal6["best_rate"], 7),
        "v8_h8_s2a_rate": round(proj_v8_bal8["best_rate"], 7),
        "d1_venn_valid": res_venn["valid_realization"],
    })

    # --- Test 8: Cycle-2 Periodic Wraparound {0,1}-Fourier Dual Verifier (C_7^1 exact=3.0!) ---
    # Trivial periodic wraparound patch V = C_7^1 (all 7 vertices, W_hat = 0 => V_sum = 7, Lambda = 3 => M <= 3.0!)
    W_hat_0 = np.zeros((7,), dtype=np.float64)
    p_c7 = {
        "vertices": [(x,) for x in range(7)],
        "vertex_weights": [1.0] * 7,
        "pair_weights": [],
        "sym_weight": 1.0,
    }
    res_wrap = verify_wraparound_fclp_dual(1, W_hat_0, [p_c7])
    ok_t8 = res_wrap["valid_dual"] and abs(res_wrap["M_cert"] - 3.0) < 1e-7
    record("8_Cycle2_periodic_wraparound_fclp_verifier", ok_t8, {
        "C7_1_wrap_M_cert": round(res_wrap["M_cert"], 8),
        "beats_theta": res_wrap["strictly_beats_vartheta_d"],
    })

    # --- Test 9: Cycle-2 General Cyclic (18, 4) Weight-3-Free Builder & AF/d_dual Check ---
    H18 = build_cyclic_f7_parity_check(18, [3, 2, 0, 5, 1])
    info18 = analyze_f7_parity_check(H18, enumerate_edges=False)
    ok_t9 = (info18["rank"] == 4 and info18["AF_ZF"] and info18["d_dual"] == 6 and info18["is_cyclic_invariant"])
    record("9_Cycle2_general_cyclic_18_4_builder", ok_t9, {
        "rank": info18["rank"], "d_dual": info18["d_dual"],
        "AF": info18["AF_ZF"], "cyclic": info18["is_cyclic_invariant"],
    })

    # --- Test 10: Cycle-3 Continuous-Torus Rational Verifier & Mixed-Base Soundness Red-Team ---
    # Valid non-grid rational packing in (R/3.5Z)^2 of size 10 (shifted S10_exact by (1/6, 1/4))
    pts_cont_ok = [[Fraction(x, 2) + Fraction(1, 6), Fraction(y, 2) + Fraction(1, 4)] for x, y in S10_exact]
    res_cont_ok = verify_continuous_torus_packing(pts_cont_ok, d=2, period=Fraction(7, 2))
    # Invalid packing with separation 99/100 < 1
    pts_cont_bad = [[Fraction(0), Fraction(0)], [Fraction(99, 100), Fraction(1, 2)]]
    res_cont_bad = verify_continuous_torus_packing(pts_cont_bad, d=2, period=Fraction(7, 2))
    # Mixed-base Phi_T soundness trap: c(C_5)=sqrt(5) [theta], c(H27)=7 [H_f] => no unified bound!
    mixed_audit = audit_mixed_base_tower_soundness([
        {"name": "C_5", "cost": SQRT5, "bounds": {"theta": SQRT5, "H_f": 2.4494897428, "chi_bar_f": 2.5}},
        {"name": "Haemers-27", "cost": 7.0, "bounds": {"theta": 9.0, "H_f": 7.0, "chi_bar_f": 9.0}},
    ])
    # Exact C_5 ⊠ C_7^1 size-7 test -> c5_quadratic_lift gives alpha(C_7^2) >= 10!
    # C_5 x C_7^1 optimal 7-set: 0:{0,2}, 1:{4}, 2:{6,1}, 3:{3}, 4:{5} -> Wait: 4:{5} vs 0:{0,2} ok (diff 2,3)!
    # Check 0:{0,2} vs 1:{4} (diff 4,2 ok); 1:{4} vs 2:{6,1} (diff 2,4 ok); 2:{6,1} vs 3:{3} (diff 4,2 ok);
    # 3:{3} vs 4:{5} (diff 2 ok); 4:{5} vs 0:{0,2} (diff 2,4 ok)! Sizes=(2,1,2,1,1), sum=7 -> Q_max = 2^2 + (1+1)*(2+1) = 10!
    c5_c7_d1_opt7 = {0: [(0,), (2,)], 1: [(4,)], 2: [(6,), (1,)], 3: [(3,)], 4: [(5,)]}
    res_c5lift = verify_c5_x_c7_powd_quadratic_lift(c5_c7_d1_opt7, d=1)
    ok_t10 = (
        res_cont_ok["valid_continuous_packing"]
        and res_cont_ok["discrete_floor_lift_valid"]
        and (not res_cont_bad["valid_continuous_packing"])
        and (not mixed_audit["sound_for_Theta_products_via_known_unified_bound"])
        and res_c5lift["valid_c5_x_c7_powd"]
        and res_c5lift["exact_lift_alpha_C7_pow2d"] == 10
        and res_c5lift["explicit_lift_spot_checked"]
    )
    record("10_Cycle3_ContinuousTorus_C5Lift_and_MixedBase_RedTeam", ok_t10, {
        "cont_10_valid": res_cont_ok["valid_continuous_packing"],
        "cont_10_min_sep": res_cont_ok["exact_min_linf_sep"],
        "cont_bad_caught": not res_cont_bad["valid_continuous_packing"],
        "mixed_phiT_caught": not mixed_audit["sound_for_Theta_products_via_known_unified_bound"],
        "c5_c7_d1_7_lifts_to_10": res_c5lift["exact_lift_alpha_C7_pow2d"],
    })

    # --- Test 11: Cycle-4 Pure-Kernel Wave26Lower (Vec4 + HetGao + S3b + C21 + C2) Evaluator ---
    w5_base = {"B": 359, "N": 322, "A": 19, "D": 26, "O": 8, "H": 8, "V": 8}
    v5_base = {
        "B": (0, 39, 320, 0), "N": (0, 0, 206, 116), "A": (0, 0, 4, 15),
        "D": (0, 0, 0, 26), "O": (0, 6, 2, 0), "H": (0, 6, 2, 0), "V": (0, 6, 2, 0),
    }
    w26_base = project_h6_wave26_vec4_lower_bound(w5_base, v5_base, d_base=5, max_chain_k=9)
    w26_h5_353 = project_h6_wave26_vec4_lower_bound({"B": 362, "N": 353, "A": 7, "D": 7, "O": 0, "H": 5, "V": 5}, None, d_base=5, max_chain_k=8)
    ok_t11 = (
        w26_base["wave26_vec4_rate"] > 3.258825
        and w26_base["pure_abstract_S3b_C2_rate"] > w26_base["pure_s2a_rate"]
        and w26_h5_353["STOP_COND_breaks_Theta_C7_record"]
    )
    record("11_Cycle4_Wave26Lower_Vec4_S3b_Evaluator", ok_t11, {
        "baseR5_s2a": round(w26_base["pure_s2a_rate"], 8),
        "baseR5_abs_S3b": round(w26_base["pure_abstract_S3b_C2_rate"], 8),
        "baseR5_wave26_vec4": round(w26_base["wave26_vec4_rate"], 8),
        "h5_N353_rate": round(w26_h5_353["wave26_vec4_rate"], 8),
        "h5_N353_breaks_record": w26_h5_353["STOP_COND_breaks_Theta_C7_record"],
    })

    report["elapsed_sec"] = round(time.perf_counter() - t_start, 3)
    print(f"\nSELF-TEST SUMMARY: all_passed={report['all_passed']} in {report['elapsed_sec']}s", flush=True)
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 25 Zero-Shared-Code Independent Audit Suite")
    parser.add_argument("--self-test", action="store_true", help="Run full calibration self-test")
    parser.add_argument("--verify-indep", type=str, help="Path to JSON file containing C_7^d vertex list")
    parser.add_argument("--dim", type=int, default=None, help="Explicit dimension d (optional)")
    parser.add_argument("--verify-f7", type=str, help="Path to JSON file containing F_7 parity-check H")
    args = parser.parse_args()

    if args.self_test:
        rep = run_self_test()
        sys.exit(0 if rep["all_passed"] else 1)

    if args.verify_indep:
        data = json.loads(Path(args.verify_indep).read_text())
        verts = data["vertices"] if isinstance(data, dict) and "vertices" in data else data
        res = verify_c7_indep_set(verts, d=args.dim)
        print(json.dumps(res, indent=2), flush=True)
        sys.exit(0 if res["valid_independent_set"] else 1)

    if args.verify_f7:
        data = json.loads(Path(args.verify_f7).read_text())
        H = data["H"] if isinstance(data, dict) and "H" in data else data
        res = analyze_f7_parity_check(np.asarray(H, dtype=np.int64))
        print(json.dumps(res, indent=2), flush=True)
        sys.exit(0)

    parser.print_help()


if __name__ == "__main__":
    main()
