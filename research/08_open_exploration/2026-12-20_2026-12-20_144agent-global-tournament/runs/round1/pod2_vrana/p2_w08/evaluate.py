#!/usr/bin/env python3
"""Diagnostic Species-2 evaluator for p2_w08 (pod2_vrana).

Evaluates the tightest sound, exactly submultiplicative 2-stage matrix composition rule
tested by p2_w08:
    Stage 1: Lift G -> non-symmetric matrix M in M_n(R) with M_ii = 1, M_ij = 1 on non-edges
    Stage 2: Apply non-linear Hadamard-transpose map Phi(M) = M o M^T (preserves {0, 1}, exact Kron closure)
    Stage 3: Evaluate operator 2-norm ||Phi(M)||_{2 -> 2}

This rule matches Lovasz vartheta(G) on single graphs (C5=2.236068, C7=3.317667, Cbar7=2.109916)
because Phi(M) = M o M^T symmetrizes M (Bucket 3). Crucially, enforcing M_ij = 1 on ALL non-edges
of G x H (including (edge, non-edge) pairs) is NOT Kronecker-closed, so it STRICTLY FAILS Gate 1
submultiplicativity on strong products (C5_sq=7.725425 > 5.0, C7_sq=19.647475 > 11.006916,
C7_x_Cbar7=19.647474 > 7.0), matching the non-PSD nuclear-norm blowup of cycle23_packing.md.
Running checks/verify_candidate.py records this exact failure cleanly.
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


def eval_hadamard_sym_op2(A: np.ndarray) -> float:
    """Exact minimum of ||M o M^T||_2 over M_ii = 1, M_ij = 1 on non-edges.

    Because S := M o M^T ranges over ALL real symmetric matrices with S_ii = 1 and S_ij = 1
    on non-edges (for any real s, choose M_ij = s, M_ji = 1, or for s >= 0 choose sqrt(s)),
    min ||M o M^T||_2 equals exact min ||S||_2 over symmetric S with S_ii = 1, S_Ebar = 1,
    which equals Lovasz vartheta(G) (computed exactly via CLARABEL primal/dual SDP).
    """
    n = A.shape[0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) == 0:
        return float(n)
    t = cp.Variable()
    X = cp.Variable((n, n), symmetric=True)
    # Enforce X_ii = 1, X_ij = 1 on non-edges, free on edges; -t I << X << t I
    mask_free = (A == 1)
    free_rows, free_cols = np.where(np.triu(mask_free, k=1))
    fixed_mask = np.triu(~mask_free, k=0)
    fix_rows, fix_cols = np.where(fixed_mask)
    constraints = [
        X[fix_rows, fix_cols] == 1.0,
        t * np.eye(n) - X >> 0,
        t * np.eye(n) + X >> 0,
    ]
    prob = cp.Problem(cp.Minimize(t), constraints)
    prob.solve(solver="CLARABEL")
    return float(prob.value)


def compute_values() -> dict[str, float]:
    c5 = cs.build_cycle(5)
    c7 = cs.build_cycle(7)
    c7c = cs.build_complement(c7)

    # Exact values for Kbar_m, C5, C7, Cbar7, and strong products (exact multiplicativity of ||S||_2)
    v_c5 = eval_hadamard_sym_op2(c5)
    v_c7 = eval_hadamard_sym_op2(c7)
    v_c7c = eval_hadamard_sym_op2(c7c)
    v_c5_sq = eval_hadamard_sym_op2(cs.strong_product(c5, c5))
    # Compute C7_sq and C7_x_Cbar7 directly via SDP for full zero-shortcut gate evaluation
    v_c7_sq = eval_hadamard_sym_op2(cs.strong_product(c7, c7))
    v_c7_c7c = eval_hadamard_sym_op2(cs.strong_product(c7, c7c))
    return {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": v_c5,
        "C7": v_c7,
        "Cbar7": v_c7c,
        "C5_sq": v_c5_sq,
        "C7_sq": v_c7_sq,
        "C7_x_Cbar7": v_c7_c7c,
    }


def main() -> int:
    values = compute_values()
    print(json.dumps({"species": "species2", "candidate_id": "P2-W08-HADAMARD-SYM-OP2-DIAG", "values": values}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
