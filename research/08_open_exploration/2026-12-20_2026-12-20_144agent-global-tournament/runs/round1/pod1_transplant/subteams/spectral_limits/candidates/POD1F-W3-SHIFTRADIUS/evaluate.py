#!/usr/bin/env python3
"""Species-2 evaluator for the shifted spectral-radius point phi(G)=rho(I+A_G).

This point is exactly strong-product multiplicative:
    I + A_{G ⊠ H} = (I + A_G) ⊗ (I + A_H)
so rho(I+A_{G⊠H}) = rho(I+A_G) rho(I+A_H).
It passed the historical v1/v2 gate (preserved in
gate_result_v1_pass_loophole.json), but it is NOT a valid Theta upper bound:
phi(P6) = 1+2cos(pi/7) = 2.8019377358 < 3 = alpha(P6) = theta(P6) is the
smallest validity witness, and phi(C7^{⊠2}) = 9 < 10 = alpha(C7^{⊠2}).
The v5 gate rejects it via the known lower-bound anchors P6, C9, C7, C7^2.
"""
from __future__ import annotations

import itertools
import json

import numpy as np


def kbar(m: int) -> np.ndarray:
    A = np.ones((m, m))
    np.fill_diagonal(A, 0.0)
    return A


def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n))
    for i in range(n):
        A[i, (i + 1) % n] = 1.0
        A[i, (i - 1) % n] = 1.0
    return A


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n))
    for i in range(n - 1):
        A[i, i + 1] = 1.0
        A[i + 1, i] = 1.0
    return A


def petersen() -> np.ndarray:
    """Petersen graph: outer 5-cycle, inner pentagram, five spokes."""
    A = np.zeros((10, 10))
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = 1.0
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = 1.0
        A[i, 5 + i] = A[5 + i, i] = 1.0
    return A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    C = np.zeros((na * nb, na * nb))
    for i, j in itertools.product(range(na), range(nb)):
        for k, l in itertools.product(range(na), range(nb)):
            if i == k and j == l:
                continue
            if (i == k or A[i, k] > 0) and (j == l or B[j, l] > 0):
                C[i * nb + j, k * nb + l] = 1.0
    return C


def phi(A: np.ndarray) -> float:
    """phi(G) = rho(I + A_G); for nonnegative symmetric I+A this is its largest eigenvalue."""
    M = np.eye(A.shape[0]) + A
    vals = np.linalg.eigvalsh(M)
    v = float(np.max(np.abs(vals)))
    if abs(v - round(v)) < 1e-9:
        v = float(round(v))
    return v


def compute_values() -> dict[str, float]:
    C4 = cycle(4)
    C5 = cycle(5)
    C7 = cycle(7)
    C9 = cycle(9)
    Cbar7 = np.ones((7, 7)) - np.eye(7) - C7
    vals = {
        "Kbar_2": phi(kbar(2)),
        "Kbar_3": phi(kbar(3)),
        "Kbar_4": phi(kbar(4)),
        "P3": phi(path(3)),
        "C4": phi(C4),
        "P6": phi(path(6)),
        "C9": phi(C9),
        "Pet": phi(petersen()),
        "C5": phi(C5),
        "C7": phi(C7),
        "Cbar7": phi(Cbar7),
        "C5_sq": phi(strong_product(C5, C5)),
        "C7_sq": phi(strong_product(C7, C7)),
        "C7_x_Cbar7": phi(strong_product(C7, Cbar7)),
    }
    return vals


def main() -> int:
    values = compute_values()
    print(
        json.dumps(
            {
                "species": "species2",
                "candidate_id": "POD1F-W3-SHIFTRADIUS",
                "values": values,
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
