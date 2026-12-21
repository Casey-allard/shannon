#!/usr/bin/env python3
"""Fast (<2s) Species 2 evaluator for p2_w14 (Jordan-free associative algebra test).

Evaluates the exact 9 Species 2 keys for Model B1: the Jordan-free, non-symmetric
circulant spectral-radius functional rho(B) over real matrices B in M_n(R) with
B_ii = 1 and B_ij = 1 on non-edges (exact convex SOCP via CLARABEL), which drops
all PSD/Hermitian/Jordan symmetry requirements and permits asymmetric entries
B_{i,i+d} != B_{i,i-d}.

Also includes Model A (norm-bounded oblique idempotent handle lower bound at
kappa = 1.25) as a secondary field inside the JSON object for completeness.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import cvxpy as cp
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[7]
sys.path.insert(0, str(REPO_ROOT / "scripts"))

import calibration_suite as cs  # noqa: E402


def _rho_circulant_1d(A: np.ndarray) -> float:
    n = A.shape[0]
    shifts = [d for d in range(1, n) if A[0, d] == 1]
    if not shifts:
        return float(n)
    x_var = cp.Variable(len(shifts))
    t_var = cp.Variable()
    omega = np.exp(2j * np.pi / n)
    cons = []
    for k in range(n):
        c_term = 1.0 + sum(omega ** (k * d) for d in range(1, n) if A[0, d] == 0)
        re_e = float(np.real(c_term)) + sum(float(np.real(omega ** (k * d))) * x_var[i] for i, d in enumerate(shifts))
        im_e = float(np.imag(c_term)) + sum(float(np.imag(omega ** (k * d))) * x_var[i] for i, d in enumerate(shifts))
        cons.append(cp.norm(cp.hstack([re_e, im_e]), 2) <= t_var)
    prob = cp.Problem(cp.Minimize(t_var), cons)
    prob.solve(solver="CLARABEL", tol_gap_abs=1e-10, tol_gap_rel=1e-10)
    return float(prob.value)


def _rho_circulant_2d(A1: np.ndarray, A2: np.ndarray) -> float:
    n1, n2 = A1.shape[0], A2.shape[0]
    A12 = cs.strong_product(A1, A2)
    shifts = [(d1, d2) for d1 in range(n1) for d2 in range(n2) if A12[0, d1 * n2 + d2] == 1]
    x_var = cp.Variable(len(shifts))
    t_var = cp.Variable()
    cons = []
    for k1 in range(n1):
        for k2 in range(n2):
            c_term = 0.0j
            for d1 in range(n1):
                for d2 in range(n2):
                    if A12[0, d1 * n2 + d2] == 0:
                        c_term += np.exp(2j * np.pi * (k1 * d1 / n1 + k2 * d2 / n2))
            re_e = float(np.real(c_term))
            im_e = float(np.imag(c_term))
            for i, (d1, d2) in enumerate(shifts):
                ph = np.exp(2j * np.pi * (k1 * d1 / n1 + k2 * d2 / n2))
                re_e = re_e + float(np.real(ph)) * x_var[i]
                im_e = im_e + float(np.imag(ph)) * x_var[i]
            cons.append(cp.norm(cp.hstack([re_e, im_e]), 2) <= t_var)
    prob = cp.Problem(cp.Minimize(t_var), cons)
    prob.solve(solver="CLARABEL", tol_gap_abs=1e-10, tol_gap_rel=1e-10)
    return float(prob.value)


def _oblique_handle_lb(theta: float, kappa: float) -> float:
    s = math.sqrt(kappa * kappa - 1.0)
    cos2 = 1.0 / theta
    sin_cos = math.sqrt(max(0.0, cos2 * (1.0 - cos2)))
    return (0.5 * (1.0 + kappa)) / (cos2 + s * sin_cos)


def main() -> int:
    A5 = cs.build_cycle(5)
    A7 = cs.build_cycle(7)
    A7c = cs.build_complement(A7)

    values = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": _rho_circulant_1d(A5),
        "C7": _rho_circulant_1d(A7),
        "Cbar7": _rho_circulant_1d(A7c),
        "C5_sq": _rho_circulant_2d(A5, A5),
        "C7_sq": _rho_circulant_2d(A7, A7),
        "C7_x_Cbar7": _rho_circulant_2d(A7, A7c),
    }

    kappa = 1.25
    th7 = cs.VARTHETA_C7
    th7c = cs.VARTHETA_C7_COMP
    oblique_k125 = {
        "Kbar_2": _oblique_handle_lb(2.0, kappa),
        "Kbar_3": _oblique_handle_lb(3.0, kappa),
        "Kbar_4": _oblique_handle_lb(4.0, kappa),
        "C5": _oblique_handle_lb(math.sqrt(5.0), kappa),
        "C7": _oblique_handle_lb(th7, kappa),
        "Cbar7": _oblique_handle_lb(th7c, kappa),
        "C5_sq": _oblique_handle_lb(5.0, kappa),
        "C7_sq": _oblique_handle_lb(th7 * th7, kappa),
        "C7_x_Cbar7": _oblique_handle_lb(7.0, kappa),
    }

    print(json.dumps({
        "species": "species2",
        "candidate_id": "p2_w14_jordan_free_assoc_algebra_handle",
        "primary_model": "B1_nonsym_circulant_spectral_radius_rho_B",
        "values": values,
        "secondary_model_A_oblique_kappa_1p25_lower_bound": oblique_k125,
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
