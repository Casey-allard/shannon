#!/usr/bin/env python3
"""P2-W09-GATE-MIRAGE-ALPHAOMEGA evaluator (self-contained, deterministic).

F(G,P) = F_theta(G,P) + t*log2(omega(G)/alpha(G))*1_{theta(G)>alpha(G)}, t=0.02.
Emits all 14 gate-v5 Species-2 keys.  Passes the scalar gate but violates
Vrana P2/P3/P4 (see ../../output.json, gate_mirage section).  It is a scalar
mirage, not a spectral point.
"""
from __future__ import annotations

import json
import math

import numpy as np

T = 0.02


def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A


def path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def strong(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


def petersen():
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[(i + 2) % 5 + 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


def alpha_exact(A):
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    best = 0

    def rec(cand, size):
        nonlocal best
        if size + cand.bit_count() <= best:
            return
        if not cand:
            best = max(best, size)
            return
        c = cand
        while c:
            b = c & -c
            v = b.bit_length() - 1
            rec(cand & ~nbr[v] & ~b, size + 1)
            cand &= ~b
            c &= ~b
            if size + cand.bit_count() <= best:
                return

    rec((1 << n) - 1, 0)
    return best


def omega_exact(A):
    return alpha_exact(complement(A))


def compute_values():
    C5 = cycle(5)
    C7 = cycle(7)
    Cb7 = complement(C7)
    G = {
        "Kbar_2": np.zeros((2, 2), dtype=bool),
        "Kbar_3": np.zeros((3, 3), dtype=bool),
        "Kbar_4": np.zeros((4, 4), dtype=bool),
        "P3": path(3),
        "C4": cycle(4),
        "P6": path(6),
        "C9": cycle(9),
        "Pet": petersen(),
        "C5": C5,
        "C7": C7,
        "Cbar7": Cb7,
        "C5_sq": strong(C5, C5),
        "C7_sq": strong(C7, C7),
        "C7_x_Cbar7": strong(C7, Cb7),
    }
    theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    theta9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
    theta = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C9": theta9,
        "Pet": 4.0,
        "C5": math.sqrt(5.0),
        "C7": theta7,
        "Cbar7": 7.0 / theta7,
        "C5_sq": 5.0,
        "C7_sq": theta7 * theta7,
        "C7_x_Cbar7": 7.0,
    }
    values = {}
    for k, A in G.items():
        a = alpha_exact(A)
        w = omega_exact(A)
        c = math.log2(w / a) if theta[k] > a + 1e-12 else 0.0
        values[k] = theta[k] * (2.0 ** (T * c))
    return values


def main():
    print(
        json.dumps(
            {
                "species": "species2",
                "candidate_id": "P2-W09-GATE-MIRAGE-ALPHAOMEGA",
                "values": compute_values(),
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
