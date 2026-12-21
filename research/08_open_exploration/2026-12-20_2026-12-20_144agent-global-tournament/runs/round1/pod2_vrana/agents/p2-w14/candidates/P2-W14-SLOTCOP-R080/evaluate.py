#!/usr/bin/env python3
"""Self-contained deterministic evaluator for P2-W14-SLOTCOP-R080.

Functional (Vrana dual corner with a non-SOS slot-weighted degree-4 cosquare cone):
    C_r(G) = { b >= 0 : exists symmetric M on {0} u V(G) with
              M_00 <= 1, 2 M_0i + M_ii = -b_i, M_ij = 0 on non-edges of G,
              and Q_M(x) = sum_{a,b} w_ab M_ab x_a^2 x_b^2 >= 0 for all x >= 0 }
with slot weights fixed to w_d / w_0^2 = r = 0.8 (w_00 = w_0 = 1, w_d = 0.8;
the edge/non-edge weights do not affect the optimum because edge entries of M
are unconstrained and non-edge entries are zero).

For every graph the uniform radius is c(G) = r / alpha(G), hence
    phi(G) = 1 / c(G) = alpha(G) / r.
This evaluator computes alpha(G) exactly by MILP (HiGHS) for all 14 gate graphs.
"""
from __future__ import annotations

import json
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

R = 0.8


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


def empty_graph(n):
    return np.zeros((n, n), dtype=bool)


def strong_product(A, B):
    m, n = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(m, dtype=bool), B | np.eye(n, dtype=bool))
    np.fill_diagonal(M, False)
    return M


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


def gate_graphs():
    C5, C7 = cycle(5), cycle(7)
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


def alpha_exact(A):
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    if not edges:
        return n
    M = lil_matrix((len(edges), n))
    for r, (i, j) in enumerate(edges):
        M[r, i] = 1.0
        M[r, j] = 1.0
    res = milp(
        c=-np.ones(n),
        constraints=LinearConstraint(M.tocsr(), -np.inf, np.ones(len(edges))),
        integrality=np.ones(n),
        bounds=Bounds(0.0, 1.0),
        options={"time_limit": 30.0, "mip_rel_gap": 0.0},
    )
    if res.fun is None:
        raise RuntimeError("alpha MILP failed")
    return int(round(-res.fun))


def compute_values():
    out = {}
    for key, A in gate_graphs().items():
        out[key] = float(alpha_exact(A)) / R
    return out


def main():
    values = compute_values()
    print(json.dumps({"species": "species2", "candidate_id": "P2-W14-SLOTCOP-R080", "values": values}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
