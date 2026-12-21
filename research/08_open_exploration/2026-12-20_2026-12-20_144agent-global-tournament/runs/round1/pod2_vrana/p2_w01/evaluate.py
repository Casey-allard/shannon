#!/usr/bin/env python3
"""Fast (<1s) Species 2 evaluator for p2_w01 non-Hermitian CB Schur dual corner.

Computes exact min { gamma_2^*(J + X) / n : X in C^{n x n}, supp(X) subset E(G) }
= min { ||J + X||_op : X in C^{n x n}, supp(X) subset E(G) } on all 9 Species 2
tournament keys via exact abelian Cayley DFT reduction (cross-checked against
full unreduced non-Hermitian complex SDPs in script.py).
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import cvxpy as cp
import numpy as np

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.calibration_suite import (  # noqa: E402
    build_complement,
    build_cycle,
    strong_product,
)


def eval_cb_dual_div_n_cayley(dims: tuple[int, ...], adj: np.ndarray) -> float:
    n = int(adj.shape[0])
    assert math.prod(dims) == n
    first_row = adj[0]
    edge_diffs = [int(i) for i in range(n) if first_row[i] == 1]

    base_fft = np.fft.fftn(np.ones(n, dtype=float).reshape(dims)).reshape(n).real
    cols_re, cols_im = [], []
    for d in edge_diffs:
        e_vec = np.zeros(n, dtype=float)
        e_vec[d] = 1.0
        ft = np.fft.fftn(e_vec.reshape(dims)).reshape(n)
        cols_re.append(ft.real)
        cols_im.append(ft.imag)

    if not edge_diffs:
        return float(np.max(np.abs(base_fft)))

    B_re = np.column_stack(cols_re)
    B_im = np.column_stack(cols_im)
    x_re = cp.Variable(len(edge_diffs))
    x_im = cp.Variable(len(edge_diffs))
    t = cp.Variable(nonneg=True)
    hat_re = base_fft + B_re @ x_re - B_im @ x_im
    hat_im = B_re @ x_im + B_im @ x_re
    cons = [cp.norm(cp.hstack([hat_re[k], hat_im[k]]), 2) <= t for k in range(n)]
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL)
    return float(prob.value)


def main() -> int:
    A_c5 = build_cycle(5)
    A_c7 = build_cycle(7)
    A_c7c = build_complement(A_c7)
    specs = [
        ("Kbar_2", (2,), np.zeros((2, 2), dtype=np.int8)),
        ("Kbar_3", (3,), np.zeros((3, 3), dtype=np.int8)),
        ("Kbar_4", (4,), np.zeros((4, 4), dtype=np.int8)),
        ("C5", (5,), A_c5),
        ("C7", (7,), A_c7),
        ("Cbar7", (7,), A_c7c),
        ("C5_sq", (5, 5), strong_product(A_c5, A_c5)),
        ("C7_sq", (7, 7), strong_product(A_c7, A_c7)),
        ("C7_x_Cbar7", (7, 7), strong_product(A_c7, A_c7c)),
    ]
    values = {name: eval_cb_dual_div_n_cayley(dims, adj) for name, dims, adj in specs}
    payload = {
        "candidate_id": "p2_w01_cb_schur_dual_corner",
        "species": "species2",
        "values": values,
    }
    print(json.dumps(payload, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
