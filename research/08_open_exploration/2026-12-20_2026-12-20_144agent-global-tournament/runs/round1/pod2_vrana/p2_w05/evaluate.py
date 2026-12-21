#!/usr/bin/env python3
"""Species-2 gate evaluator for p2_w05 (signed asymmetric 1D MPS mode-2 corner)."""
from __future__ import annotations

import json
import numpy as np


def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=float)
    for i in range(n):
        A[i, (i + 1) % n] = 1.0
        A[i, (i - 1) % n] = 1.0
    return A


def complement(A: np.ndarray) -> np.ndarray:
    return 1.0 - A - np.eye(A.shape[0])


def min_signed_backtrack_rank(A: np.ndarray, tol: float = 1e-9) -> tuple[int, float]:
    """Minimum mode-2 flattening rank of T_G^(3)(i,j,k) = delta_{i=k} (I + c*A_G)_{ij}."""
    n = A.shape[0]
    eigs = np.linalg.eigvalsh(A)
    best_rk = n
    best_c = 0.0
    for ev in eigs:
        if abs(ev) < 1e-10:
            continue
        c = -1.0 / float(ev)
        rk = int(np.sum(np.abs(1.0 + c * eigs) > tol))
        if rk < best_rk:
            best_rk = rk
            best_c = c
    return best_rk, best_c


def main() -> None:
    C5 = cycle(5)
    C7 = cycle(7)
    Cbar7 = complement(C7)

    rk_c5, c_c5 = min_signed_backtrack_rank(C5)
    rk_c7, c_c7 = min_signed_backtrack_rank(C7)
    rk_c7c, c_c7c = min_signed_backtrack_rank(Cbar7)

    # Valid Kronecker-closed products (I + c_G A_G) kron (I + c_H A_H)
    rk_c5_sq = int(np.linalg.matrix_rank(np.kron(np.eye(5) + c_c5 * C5, np.eye(5) + c_c5 * C5), tol=1e-9))
    rk_c7_sq = int(np.linalg.matrix_rank(np.kron(np.eye(7) + c_c7 * C7, np.eye(7) + c_c7 * C7), tol=1e-9))
    rk_c7_c7c = int(np.linalg.matrix_rank(np.kron(np.eye(7) + c_c7 * C7, np.eye(7) + c_c7c * Cbar7), tol=1e-9))

    out = {
        "species": "species2",
        "candidate_id": "p2_w05_signed_mps_obc3_mode2",
        "values": {
            "Kbar_2": 2.0,
            "Kbar_3": 3.0,
            "Kbar_4": 4.0,
            "C5": float(rk_c5),
            "C7": float(rk_c7),
            "Cbar7": float(rk_c7c),
            "C5_sq": float(rk_c5_sq),
            "C7_sq": float(rk_c7_sq),
            "C7_x_Cbar7": float(rk_c7_c7c),
        },
        "notes": {
            "c_opt": {"C5": c_c5, "C7": c_c7, "Cbar7": c_c7c},
            "F_sym_1_3_C7": float((7 * rk_c7 * 7) ** (1.0 / 3.0)),
            "verdict": "FAILS gate3.C7_below_vartheta (5.0 >= 3.3176672073940954); killed by Haemers submatrix floor.",
        },
    }
    print(json.dumps(out))


if __name__ == "__main__":
    main()
