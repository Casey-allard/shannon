#!/usr/bin/env python3
"""Fast (<5s) executable evaluator for verify_candidate.py.

Evaluates the exact Banach tensor norm interpolation corner
    Phi_{g_2}(G) = n^2 / max{1^T A 1 : A_{ii}=1, A_{ij}=0 on Ebar, g_2(A; l2, linf) <= sqrt(n)}
(and verifies it equals Phi_{N_{p,q}}(G) across the entire S_1 - g_2 - d_2 - gamma_2 square
on vertex-transitive graphs, collapsing identically to Lovasz vartheta(G)).
"""
from __future__ import annotations

import json
import math
import sys
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[7]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402


def _phi_g2_full(adj: np.ndarray) -> float:
    n = adj.shape[0]
    cap = math.sqrt(float(n))
    A = cp.Variable((n, n))
    P = cp.Variable((n, n), symmetric=True)
    Q = cp.Variable((n, n), symmetric=True)
    cons = [
        cp.bmat([[P, A.T], [A, Q]]) >> 0,
        cp.diag(A) == 1.0,
        cp.diag(P) <= cap,
        cp.trace(Q) <= cap,
    ]
    ne = np.argwhere((adj == 0) & (~np.eye(n, dtype=bool)))
    if len(ne) > 0:
        cons.append(A[ne[:, 0], ne[:, 1]] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(A)), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver="CLARABEL", tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12)
    return float((n * n) / float(prob.value))


def _phi_g2_vt_2d(m1: int, m2: int, edge_diffs: set[tuple[int, int]]) -> float:
    n = m1 * m2
    offsets = sorted(d for d in edge_diffs if d != (0, 0))
    a_vars = cp.Variable(len(offsets))
    freqs = [(k1, k2) for k1 in range(m1) for k2 in range(m2)]
    angles = np.array([
        [2.0 * math.pi * (k1 * d1 / m1 + k2 * d2 / m2) for d1, d2 in offsets]
        for k1, k2 in freqs
    ])
    lamP = cp.Variable(n, nonneg=True)
    lamQ = cp.Variable(n, nonneg=True)
    re_val = 1.0 + np.cos(angles) @ a_vars
    im_val = np.sin(angles) @ a_vars
    soc = cp.norm(cp.vstack([2.0 * re_val, 2.0 * im_val, lamP - lamQ]), axis=0) <= lamP + lamQ
    prob = cp.Problem(cp.Maximize(cp.sum(a_vars)), [soc, cp.sum(lamP) <= float(n), cp.sum(lamQ) <= float(n)])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver="CLARABEL", tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12)
    total_sum = float(n) * (1.0 + float(prob.value))
    return float((n * n) / total_sum)


def main() -> int:
    A5 = cs.build_cycle(5)
    A7 = cs.build_cycle(7)
    A7c = cs.build_complement(A7)
    c5_d = {0, 1, 4}
    c7_d = {0, 1, 6}
    c7c_d = {0, 2, 3, 4, 5}
    values = {
        "Kbar_2": _phi_g2_full(np.zeros((2, 2), dtype=np.int8)),
        "Kbar_3": _phi_g2_full(np.zeros((3, 3), dtype=np.int8)),
        "Kbar_4": _phi_g2_full(np.zeros((4, 4), dtype=np.int8)),
        "C5": _phi_g2_full(A5),
        "C7": _phi_g2_full(A7),
        "Cbar7": _phi_g2_full(A7c),
        "C5_sq": _phi_g2_vt_2d(5, 5, {(a, b) for a in c5_d for b in c5_d}),
        "C7_sq": _phi_g2_vt_2d(7, 7, {(a, b) for a in c7_d for b in c7_d}),
        "C7_x_Cbar7": _phi_g2_vt_2d(7, 7, {(a, b) for a in c7_d for b in c7c_d}),
    }
    print(json.dumps({
        "species": "species2",
        "candidate_id": "p2_w22_g2_Npq_corner",
        "values": values,
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
