#!/usr/bin/env python3
"""Species-2 evaluator: nuclear-norm spectral point phi_1(G) = ||I + A_G||_{S_1}.

N(G) := I + A_G satisfies N(G boxtimes H) = N(G) kron N(H) exactly.
For every p >= 1, phi_p(G) := ||N(G)||_{S_p}^p is
  * normalized: phi_p(Kbar_m) = ||I_m||_{S_p}^p = m,
  * strong-product multiplicative: ||N(G) kron N(H)||_{S_p} = ||N(G)||_{S_p} ||N(H)||_{S_p},
  * a valid upper bound: for an independent set I, P_I^T N(G) P_I = I_|I|, and
    Fan's compression monotonicity gives ||I_k||_{S_p} <= ||N(G)||_{S_p}, i.e. k <= phi_p(G).
Here we evaluate the p = 1 member (nuclear/trace norm: sum of |eigenvalues| for
symmetric real N). This is an honest gate candidate retained as a KILL: it is a
genuine point of Vrana's asymptotic spectrum Delta(G, <=), but it lies far above
vartheta(C7), so Gate 3 fails.

All arithmetic is float64 numpy on explicitly constructed matrices (no shared code
with the gate). Prints one JSON object on stdout.
"""
from __future__ import annotations

import json

import numpy as np


def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=float)
    for i in range(n):
        j = (i + 1) % n
        A[i, j] = A[j, i] = 1.0
    return A


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return np.ones((n, n), dtype=float) - np.eye(n, dtype=float) - A


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=float)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1.0
    return A


def petersen() -> np.ndarray:
    """Petersen graph = Kneser graph KG(5,2): vertices are 2-subsets of {0..4},
    two adjacent iff disjoint. 10 vertices, 3-regular, alpha = 4."""
    verts = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    n = len(verts)
    A = np.zeros((n, n), dtype=float)
    for a in range(n):
        for b in range(a + 1, n):
            if set(verts[a]).isdisjoint(verts[b]):
                A[a, b] = A[b, a] = 1.0
    return A


def nuclear_norm(N: np.ndarray) -> float:
    """||N||_{S_1} = sum of singular values (== sum |eigenvalues| when N symmetric)."""
    if np.allclose(N, N.T, atol=0.0, rtol=0.0):
        ev = np.linalg.eigvalsh(N)
        return float(np.sum(np.abs(ev)))
    sv = np.linalg.svd(N, compute_uv=False)
    return float(np.sum(sv))


def strong_product_N(NG: np.ndarray, NH: np.ndarray) -> np.ndarray:
    """N(G boxtimes H) = N(G) kron N(H) = (I+A_G) kron (I+A_H)."""
    return np.kron(NG, NH)


def compute_values() -> dict[str, float]:
    I2 = np.eye(2, dtype=float)
    I3 = np.eye(3, dtype=float)
    I4 = np.eye(4, dtype=float)
    A5 = cycle(5)
    A7 = cycle(7)
    Ab7 = complement(A7)
    A3 = path(3)
    A4 = cycle(4)
    A6 = path(6)
    A9 = cycle(9)
    Ap = petersen()

    N5 = np.eye(5, dtype=float) + A5
    N7 = np.eye(7, dtype=float) + A7
    Nb7 = np.eye(7, dtype=float) + Ab7
    Np3 = np.eye(3, dtype=float) + A3
    Nc4 = np.eye(4, dtype=float) + A4
    Np6 = np.eye(6, dtype=float) + A6
    Nc9 = np.eye(9, dtype=float) + A9
    Npet = np.eye(10, dtype=float) + Ap

    N = {
        "Kbar_2": I2,
        "Kbar_3": I3,
        "Kbar_4": I4,
        "P3": Np3,
        "C4": Nc4,
        "P6": Np6,
        "C5": N5,
        "C7": N7,
        "Cbar7": Nb7,
        "C9": Nc9,
        "Pet": Npet,
        "C5_sq": strong_product_N(N5, N5),
        "C7_sq": strong_product_N(N7, N7),
        "C7_x_Cbar7": strong_product_N(N7, Nb7),
    }
    p = 1
    values = {key: nuclear_norm(M) ** p for key, M in N.items()}
    return values


def main() -> int:
    values = compute_values()
    print(json.dumps({"species": "species2", "candidate_id": "POD1C-SCHATTEN-P1", "values": values}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
