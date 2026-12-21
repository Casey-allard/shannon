#!/usr/bin/env python3
"""Honest Species-2 evaluator for the Bucket-14-breaking signed chiral clique 3-tensor.

Evaluates the exact mode-1 flattening rank of T_G(0, 0, d) where T_{iii}=1 and
T_{j,i,i}=d=-1/(2*cos(2*pi/7)) on edges (0 elsewhere). This breaks Bucket 14's
full-rank wall (C7 mode-1 rank drops 7 -> 5), and is passed to verify_candidate.py
to confirm honestly why it is REJECTED (fails Gate 3 and Kronecker closure).

Run:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error evaluate.py
"""
from __future__ import annotations

import json
import math

import numpy as np

D_PARAM = -1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))


def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    return (np.kron(A + np.eye(na, dtype=np.int8), B + np.eye(nb, dtype=np.int8)) - np.eye(na * nb, dtype=np.int8)).astype(np.int8)


def mode1_rank(A: np.ndarray, d: float) -> int:
    """Exact mode-1 flattening rank of T_G(0, 0, d).

    Because a=b=0, the only nonzero entries of T_G are T_{i,i,i}=1 and T_{j,i,i}=d
    for ij in E(G), so all nonzero columns of T_{(1)} lie in {(i, i): i in V(G)},
    i.e., M = I_n + d * A_G.
    """
    n = A.shape[0]
    M = np.eye(n, dtype=np.float64) + d * A.astype(np.float64)
    sv = np.linalg.svd(M, compute_uv=False)
    tol = max(sv[0] * 1e-10, 1e-12)
    return int(np.sum(sv > tol))


def main() -> None:
    C5 = cycle(5)
    C7 = cycle(7)
    Cbar7 = complement(C7)
    graphs = {
        "Kbar_2": np.zeros((2, 2), dtype=np.int8),
        "Kbar_3": np.zeros((3, 3), dtype=np.int8),
        "Kbar_4": np.zeros((4, 4), dtype=np.int8),
        "C5": C5,
        "C7": C7,
        "Cbar7": Cbar7,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, Cbar7),
    }
    values = {k: float(mode1_rank(A, D_PARAM)) for k, A in graphs.items()}
    print(
        json.dumps(
            {
                "species": "species2",
                "candidate_id": "p2_w15_chiral_clique_3tensor_mode1_rank_refuted",
                "values": values,
                "note": (
                    f"Mode-1 flattening rank of signed chiral 3-tensor T_G(a=0,b=0,d={D_PARAM:.12f}). "
                    "Drops C7 from 7 (Bucket 14) to 5, but fails Gate 3 (5 >= 3.317667) and "
                    "Kronecker submultiplicativity (non-idempotent edge weight d)."
                ),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
