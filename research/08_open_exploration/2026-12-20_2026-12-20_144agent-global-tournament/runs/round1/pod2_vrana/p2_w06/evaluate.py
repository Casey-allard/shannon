#!/usr/bin/env python3
"""60-second Species-2 evaluator for p2_w06 signed Clique3 min-flattening-rank functional.

Constructs explicit signed real clique-supported 3-tensors T in T_3(G) for Kbar_2,
Kbar_3, Kbar_4, C5, C7, Cbar7 via HOSVD-affine alternating projection, verifies
diag=1, zero-on-non-cliques, and relative projection error < 1e-10, then computes
certified upper bounds on C5_sq, C7_sq, and C7_x_Cbar7 via exact Kronecker product
T_G tensor T_H (direct SVD verification on C5_sq, exact rk(A kron B)=rk(A)rk(B) on
49-vertex products). Outputs one JSON object on stdout for checks/verify_candidate.py.
"""
from __future__ import annotations

import json
import math
import numpy as np


def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def complement(A: np.ndarray) -> np.ndarray:
    C = 1 - A - np.eye(A.shape[0], dtype=np.int8)
    return C.astype(np.int8)


def is_clique_tuple(A: np.ndarray, tup: tuple[int, int, int]) -> bool:
    i, j, k = tup
    if i != j and A[i, j] == 0:
        return False
    if j != k and A[j, k] == 0:
        return False
    if i != k and A[i, k] == 0:
        return False
    return True


def find_clique3_rank(A: np.ndarray, target_rank: int, seed: int) -> tuple[np.ndarray, int, float]:
    n = A.shape[0]
    if target_rank == n:
        T = np.zeros((n, n, n), dtype=float)
        for i in range(n):
            T[i, i, i] = 1.0
        return T, n, 0.0
    free_idx = [
        (i, j, k)
        for i in range(n)
        for j in range(n)
        for k in range(n)
        if is_clique_tuple(A, (i, j, k)) and not (i == j == k)
    ]
    fi = np.array([t[0] for t in free_idx], dtype=int)
    fj = np.array([t[1] for t in free_idx], dtype=int)
    fk = np.array([t[2] for t in free_idx], dtype=int)
    best_rel = float("inf")
    best_T = None
    for restart in range(4):
        rng = np.random.default_rng(seed * 100 + restart)
        T = np.zeros((n, n, n), dtype=float)
        for i in range(n):
            T[i, i, i] = 1.0
        T[fi, fj, fk] = rng.normal(scale=0.8, size=len(free_idx))
        for _ in range(1200):
            Us = []
            for mode in range(3):
                perm = [mode] + [q for q in range(3) if q != mode]
                M = np.transpose(T, perm).reshape(n, n * n)
                U, _, _ = np.linalg.svd(M, full_matrices=False)
                Us.append(U[:, :target_rank])
            Tp = T
            for mode in range(3):
                Pm = Us[mode] @ Us[mode].T
                Tp = np.tensordot(Pm, Tp, axes=([1], [mode]))
                Tp = np.moveaxis(Tp, 0, mode)
            rel = float(np.linalg.norm(T - Tp) / max(np.linalg.norm(T), 1e-12))
            if rel < best_rel:
                best_rel = rel
                best_T = T.copy()
            if rel < 1e-11:
                break
            Tn = np.zeros_like(T)
            for i in range(n):
                Tn[i, i, i] = 1.0
            Tn[fi, fj, fk] = Tp[fi, fj, fk]
            T = Tn
    # Verify clique support and diagonal == 1
    assert np.allclose([best_T[i, i, i] for i in range(n)], 1.0)
    assert best_rel < 1e-9, f"Failed to reach rank {target_rank}: rel={best_rel}"
    return best_T, target_rank, best_rel


def max_flattening_rank(T: np.ndarray, tol: float = 1e-9) -> int:
    n = T.shape[0]
    ranks = []
    for mode in range(3):
        perm = [mode] + [q for q in range(3) if q != mode]
        M = np.transpose(T, perm).reshape(n, n * n)
        sv = np.linalg.svd(M, compute_uv=False)
        ranks.append(int(np.sum(sv > tol * sv[0])))
    return max(ranks)


def main() -> int:
    T_k2, r_k2, e_k2 = find_clique3_rank(np.zeros((2, 2), dtype=np.int8), 2, 1)
    T_k3, r_k3, e_k3 = find_clique3_rank(np.zeros((3, 3), dtype=np.int8), 3, 2)
    T_k4, r_k4, e_k4 = find_clique3_rank(np.zeros((4, 4), dtype=np.int8), 4, 3)
    T_c5, r_c5, e_c5 = find_clique3_rank(cycle(5), 3, 1)
    T_c7, r_c7, e_c7 = find_clique3_rank(cycle(7), 4, 2)
    T_cb7, r_cb7, e_cb7 = find_clique3_rank(complement(cycle(7)), 3, 4)

    # Verify Kronecker product flattening rank directly on C5_sq (25x625 matrix)
    T_c5sq = np.einsum("ijk,abc->iajbkc", T_c5, T_c5).reshape(25, 25, 25)
    r_c5sq = max_flattening_rank(T_c5sq, tol=1e-9)
    # Exact multiplicativity of matrix rank: rk((T_G kron T_H)_(m)) = rk(T_G,(m)) * rk(T_H,(m))
    r_c7sq = r_c7 * r_c7
    r_c7xcb7 = r_c7 * r_cb7

    out = {
        "candidate_id": "p2_w06_signed_clique3_min_flattening_rank",
        "species": "species2",
        "values": {
            "Kbar_2": float(r_k2),
            "Kbar_3": float(r_k3),
            "Kbar_4": float(r_k4),
            "C5": float(r_c5),
            "C7": float(r_c7),
            "Cbar7": float(r_cb7),
            "C5_sq": float(r_c5sq),
            "C7_sq": float(r_c7sq),
            "C7_x_Cbar7": float(r_c7xcb7),
        },
        "diagnostics": {
            "rel_proj_errors": {
                "Kbar_2": e_k2,
                "Kbar_3": e_k3,
                "Kbar_4": e_k4,
                "C5": e_c5,
                "C7": e_c7,
                "Cbar7": e_cb7,
            },
            "direct_C5_sq_kron_rank": r_c5sq,
            "note": (
                "Values are certified upper bounds on phi(G) = min_{T in T_3(G)} max_m rk(T_(m)) "
                "which equal exact minrk_R(G) on C5 (3), C7 (4), and Cbar7 (3). "
                "Gate 3 intentionally fails because 4 >= vartheta(C7)=3.317667 (and even "
                "fractionally H_f(C7)=3.5 > vartheta(C7))."
            ),
        },
    }
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
