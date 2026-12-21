#!/usr/bin/env python3
"""Self-contained evaluator for P2-W22-MS-QUAD-060.

phi(G) = 1 / q_{3/5}(G),  q_t(G) = min_{x in Delta} x^T (I + t A_G) x.

The minimum is computed by deterministic multi-start projected gradient descent
(batched over starts).  All nine Species-2 gate graphs are built locally.
"""
from __future__ import annotations

import json
import numpy as np

TILT = 3.0 / 5.0


def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A


def complement(A: np.ndarray) -> np.ndarray:
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def empty_graph(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=bool)


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def petersen() -> np.ndarray:
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


def gate_graphs() -> dict[str, np.ndarray]:
    C5 = cycle(5)
    C7 = cycle(7)
    C7b = complement(C7)
    return {
        "Kbar_2": empty_graph(2),
        "Kbar_3": empty_graph(3),
        "Kbar_4": empty_graph(4),
        "P3": path(3),
        "C4": cycle(4),
        "P6": path(6),
        "C9": cycle(9),
        "Pet": petersen(),
        "C5": C5,
        "C7": C7,
        "Cbar7": C7b,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, C7b),
    }


def _project_simplex_batch(Y: np.ndarray) -> np.ndarray:
    """Euclidean projection of each column of Y onto the probability simplex."""
    U = np.sort(Y, axis=0)[::-1]
    css = np.cumsum(U, axis=0)
    r = np.arange(1, Y.shape[0] + 1)[:, None]
    cond = U > (css - 1.0) / r
    rho = np.maximum(cond.sum(axis=0) - 1, 0)
    theta = (css[rho, np.arange(Y.shape[1])] - 1.0) / (rho + 1.0)
    return np.maximum(Y - theta[None, :], 0.0)


def q_min(M: np.ndarray, n_starts: int = 48, iters: int = 6000, seed: int = 20261220) -> float:
    n = M.shape[0]
    rng = np.random.default_rng(seed)
    cols = [np.ones(n) / n]
    # a few sparse deterministic starts (single vertices / pairs)
    for i in range(min(n, 7)):
        v = np.zeros(n)
        v[i] = 1.0
        cols.append(v)
    # seeded Dirichlet starts
    while len(cols) < n_starts:
        cols.append(rng.dirichlet(np.ones(n)))
    X = np.stack(cols[:n_starts], axis=1)
    L = float(np.linalg.eigvalsh(M)[-1]) + 1e-12
    prev = None
    for it in range(iters):
        Xn = _project_simplex_batch(X - (M @ X) / L)
        if it % 50 == 0:
            if prev is not None and np.max(np.abs(Xn - X)) < 1e-14:
                X = Xn
                break
            prev = X.copy()
        X = Xn
    vals = np.einsum("ij,ij->j", X, M @ X)
    return float(np.min(vals))


def compute_values() -> dict[str, float]:
    values: dict[str, float] = {}
    for key, A in gate_graphs().items():
        A = A.astype(float)
        n = A.shape[0]
        M = np.eye(n) + TILT * A
        q = q_min(M)
        values[key] = 1.0 / q
    return values


def main() -> int:
    values = compute_values()
    print(
        json.dumps(
            {
                "species": "species2",
                "candidate_id": "P2-W22-MS-QUAD-060",
                "values": values,
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
