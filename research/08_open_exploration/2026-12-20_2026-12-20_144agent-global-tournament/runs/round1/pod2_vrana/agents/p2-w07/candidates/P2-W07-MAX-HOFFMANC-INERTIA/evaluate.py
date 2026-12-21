#!/usr/bin/env python3
"""Asymmetric spectral modification phi(G)=max(Hoffman(Gbar), inertia(A(G))).

Self-contained deterministic Species-2 evaluator.  Prints one JSON object with
the nine gate-graph values P2-W07-MAX-HOFFMANC-INERTIA.
"""
from __future__ import annotations
import json
import math
import numpy as np

TOL = 1e-7

def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A

def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C

def empty_graph(m):
    return np.zeros((m, m), dtype=bool)

def path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A

def petersen():
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A

def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M

def gate_graphs():
    C5 = cycle(5); C7 = cycle(7); C7b = complement(C7)
    return {
        "Kbar_2": empty_graph(2), "Kbar_3": empty_graph(3), "Kbar_4": empty_graph(4),
        "P3": path(3), "C4": cycle(4), "P6": path(6),
        "C9": cycle(9), "Pet": petersen(),
        "C5": C5, "C7": C7, "Cbar7": C7b,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, C7b),
    }

def spectrum(A):
    return np.linalg.eigvalsh(np.asarray(A, dtype=float))

def counts(e):
    npos = int(np.sum(e > TOL)); nneg = int(np.sum(e < -TOL)); n0 = len(e) - npos - nneg
    return npos, nneg, n0

def inertia(e):
    npos, nneg, n0 = counts(e)
    return float(n0 + min(npos, nneg))

def hoffman(e, n):
    d = float(e[-1]); lmin = float(e[0])
    if abs(d - lmin) < 1e-12:
        return float(n)  # edgeless convention alpha = n
    return n * (-lmin) / (d - lmin)

def phi(A, e, ec, n):
    return max(hoffman(ec, n), inertia(e))

def main():
    vals = {}
    for key, A in gate_graphs().items():
        e = spectrum(A); ec = spectrum(complement(A))
        vals[key] = float(phi(A, e, ec, A.shape[0]))
    print(json.dumps({"species": "species2", "candidate_id": "P2-W07-MAX-HOFFMANC-INERTIA", "values": vals}))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
