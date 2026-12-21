#!/usr/bin/env python3
"""P2-W04-DELETED-THETA evaluator (self-contained, gate v5 / 14 keys, KILL).

Normalized vertex-deleted theta (vertex pinning):
    phi(G) = n/(n-1) * theta(G - v),  any vertex v.
On the vertex-transitive gate graphs this is well defined.  It passes the Kbar
normalization and the three product inequalities, but
    phi(C7) = 7/6 * theta(P6) = 7/2 = 3.5 >= vartheta(C7)   (Gate 3 fails)
and phi(P3) = 3/2 * theta(K2) = 1.5 < 2 = alpha(P3)        (gate0 fails).
Theta is computed by a CLARABEL SDP on G-v and reported rounded to 9 decimals
to suppress solver tolerance noise at integer Kbar / path values.
"""
from __future__ import annotations

import os

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import json
import sys

sys.dont_write_bytecode = True

import numpy as np
import cvxpy as cp

KEYS = ("Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet",
        "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7")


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


def petersen():
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


def empty_graph(m):
    return np.zeros((m, m), dtype=bool)


def theta_sdp(A):
    n = A.shape[0]
    if n == 1:
        return 1.0
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    ii, jj = np.where(np.triu(A, 1))
    if len(ii):
        cons.append(X[ii, jj] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, verbose=False)
    if prob.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError(f"theta SDP status {prob.status}")
    return float(prob.value)


def compute_values():
    C5, C7 = cycle(5), cycle(7)
    C7b = complement(C7)
    graphs = {
        "Kbar_2": empty_graph(2), "Kbar_3": empty_graph(3),
        "Kbar_4": empty_graph(4), "P3": path(3), "C4": cycle(4),
        "P6": path(6), "C9": cycle(9), "Pet": petersen(),
        "C5": C5, "C7": C7, "Cbar7": C7b,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, C7b),
    }
    values = {}
    for k in KEYS:
        A = graphs[k]
        n = A.shape[0]
        keep = list(range(1, n))
        B = A[np.ix_(keep, keep)]
        if not bool(np.any(A)):
            # empty graph Kbar_n: theta(Kbar_n - v) = n-1 exactly
            values[k] = float(n)
            continue
        if len(keep) == 1:
            val = (n / (n - 1.0)) * 1.0
        else:
            val = (n / (n - 1.0)) * theta_sdp(B)
        values[k] = round(float(val), 9)
    return values


def main():
    print(json.dumps({
        "species": "species2",
        "candidate_id": "P2-W04-DELETED-THETA",
        "values": compute_values(),
        "note": ("kill: gate3.C7_below_vartheta fails (3.5 >= vartheta); "
                 "gate0.P3 fails (1.5 < 2)"),
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
