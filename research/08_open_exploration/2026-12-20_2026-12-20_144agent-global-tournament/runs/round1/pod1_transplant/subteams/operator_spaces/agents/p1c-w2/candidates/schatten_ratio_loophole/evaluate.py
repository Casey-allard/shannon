#!/usr/bin/env python3
"""Evaluator for candidate P1C-W2-SCHATTEN-RATIO-LOOPHOLE (gate-loophole kill).

Psi_{p,q}(G) = (||I+A_G||_{S_p} / ||I+A_G||_{S_q})^{pq/(q-p)}, (p,q)=(1.0708,200).

WARNING: this functional passed all nine literal keys of the original v1 Species-2 gate
but is NOT a valid upper bound on alpha: alpha(K2 disjoint K1)=2 while Psi=1.4791519.
Under shared verifier v5 (GATE_VERSION 2026-12-20-v5) it is rejected by the added
P3, C4, P6 lower bounds: Psi(P3)=1.544187, Psi(C4)=1.931966, Psi(P6)=2.809891;
Psi(C9)=4.084754>=4 and Psi(Pet)=4.320506>=4 pass.
Retained as a gate-loophole kill, not a survivor.
"""
from __future__ import annotations

import json
import math

import numpy as np
from scipy.special import logsumexp

P, Q = 1.0708, 200.0
KEYS = [
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "P3",
    "C4",
    "P6",
    "C9",
    "Pet",
    "C5",
    "C7",
    "Cbar7",
    "C5_sq",
    "C7_sq",
    "C7_x_Cbar7",
]


def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n))
    for i in range(n):
        A[i, (i + 1) % n] = 1.0
        A[i, (i - 1) % n] = 1.0
    return A


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n))
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1.0
    return A


def petersen() -> np.ndarray:
    """Petersen graph = Kneser KG(5,2): 2-subsets of {0..4}, adjacent iff disjoint."""
    verts = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    n = len(verts)
    A = np.zeros((n, n))
    for a, i in enumerate(verts):
        for b, j in enumerate(verts):
            if a < b and set(i).isdisjoint(set(j)):
                A[a, b] = A[b, a] = 1.0
    return A


def strong(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    return np.kron(np.eye(n) + A, np.eye(m) + B) - np.eye(n * m)


def graphs() -> dict[str, np.ndarray]:
    G = {
        "Kbar_2": np.zeros((2, 2)),
        "Kbar_3": np.zeros((3, 3)),
        "Kbar_4": np.zeros((4, 4)),
        "P3": path(3),
        "C4": cycle(4),
        "P6": path(6),
        "C9": cycle(9),
        "Pet": petersen(),
        "C5": cycle(5),
        "C7": cycle(7),
        "Cbar7": 1.0 - np.eye(7) - cycle(7),
    }
    G["C5_sq"] = strong(G["C5"], G["C5"])
    G["C7_sq"] = strong(G["C7"], G["C7"])
    G["C7_x_Cbar7"] = strong(G["C7"], G["Cbar7"])
    return G


def schatten_norm(s: np.ndarray, r: float) -> float:
    s = s[s > 1e-14]
    if s.size == 0:
        return 0.0
    if math.isinf(r):
        return float(np.max(s))
    return float(math.exp(float(logsumexp(r * np.log(s))) / r))


def psi(A: np.ndarray) -> float:
    n = A.shape[0]
    s = np.linalg.svd(np.eye(n) + A, compute_uv=False)
    lp = math.log(schatten_norm(s, P))
    lq = math.log(schatten_norm(s, Q))
    return float(math.exp((P * Q / (Q - P)) * (lp - lq)))


def main() -> int:
    G = graphs()
    values = {k: psi(G[k]) for k in KEYS}
    print(
        json.dumps(
            {
                "species": "species2",
                "candidate_id": "P1C-W2-SCHATTEN-RATIO-LOOPHOLE",
                "values": values,
                "warning": "gate-loophole kill: not a valid alpha upper bound; alpha(K2 disjoint K1)=2 > Psi=1.4791519; rejected by v4 on P3/C4/P6",
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
