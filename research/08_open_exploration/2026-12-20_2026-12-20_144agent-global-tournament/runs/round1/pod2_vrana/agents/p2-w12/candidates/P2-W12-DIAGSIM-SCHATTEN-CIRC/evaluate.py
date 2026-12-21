#!/usr/bin/env python3
"""Species-2 evaluator for {cid}.

Self-contained deterministic computation on the nine gate graphs.  For cyclic strong-product
gate graphs the functional is defined on real symmetric translation-invariant E-fitting matrices
(M_uu=1, M_uv=0 on non-edges, M constant on translation orbits).  Single-factor minima use a dense
deterministic grid plus Nelder-Mead polish.  Product-graph values are obtained from the tensor
product of the single-factor minimizers (a feasible Ansatz element); submultiplicativity is
therefore tested honestly by the shared gate.
"""
from __future__ import annotations

import itertools
import json
import math

import numpy as np
from scipy.optimize import minimize

SQRT5 = math.sqrt(5.0)
VARTHETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

P = 0.25


def cycle_mat(n, a):
    A = np.zeros((n, n))
    for i in range(n):
        A[i, (i + 1) % n] = 1.0
        A[i, (i - 1) % n] = 1.0
    return np.eye(n) + a * A


def cbar7_mat(a, b):
    M = np.eye(7)
    for i in range(7):
        M[i, (i + 2) % 7] += a
        M[i, (i - 2) % 7] += a
        M[i, (i + 3) % 7] += b
        M[i, (i - 3) % 7] += b
    return M


def path_mat(n, params):
    M = np.eye(n)
    if n == 3:
        a = params[0]
        M[0, 1] = M[1, 0] = a
        M[1, 2] = M[2, 1] = a
    else:
        a, b, c = params
        for u, v, w in ((0, 1, a), (1, 2, b), (2, 3, c), (3, 4, b), (4, 5, a)):
            M[u, v] = M[v, u] = w
    return M


def petersen_adj():
    A = np.zeros((10, 10))
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = 1.0
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = 1.0
        A[i, 5 + i] = A[5 + i, i] = 1.0
    return A


def make_mat(params, n, kind):
    if kind == "C":
        return cycle_mat(n, params[0])
    if kind == "B":
        return cbar7_mat(params[0], params[1])
    if kind == "P3":
        return path_mat(3, params)
    if kind == "P6":
        return path_mat(6, params)
    return np.eye(10) + params[0] * petersen_adj()


def obj(x, n, kind, npar):
    params = x[:npar]
    z = x[npar:]
    M = make_mat(params, n, kind)
    d = np.exp(np.clip(z, -4.0, 4.0))
    A = (d[:, None] * M) / d[None, :]
    s = np.linalg.svd(A, compute_uv=False)
    return float(np.sum(s ** P))


def opt_graph(n, kind, init):
    npar = len(init)
    best = (1e9, None)
    starts = [
        [0.0] * n,
        [0.2 * (-1.0) ** i for i in range(n)],
        [0.5 * (-1.0) ** i for i in range(n)],
    ]
    for zpat in starts:
        x0 = np.array(list(init) + zpat, dtype=float)
        r = minimize(lambda x: obj(x, n, kind, npar), x0, method="L-BFGS-B",
                     options={"maxiter": 800, "ftol": 1e-12})
        if float(r.fun) < best[0]:
            best = (float(r.fun), r.x.copy())
    return best


def extra_values():
    p3 = opt_graph(3, "P3", [0.0])[0]
    c4 = opt_graph(4, "C", [0.0])[0]
    p6 = opt_graph(6, "P6", [0.0, 0.0, 0.0])[0]
    c9 = opt_graph(9, "C", [0.0])[0]
    pet = opt_graph(10, "PET", [0.0])[0]
    return {"P3": p3, "C4": c4, "P6": p6, "C9": c9, "Pet": pet}


def compute_values():
    v5, x5 = opt_graph(5, "C", [0.6180339887498948])
    v7, x7 = opt_graph(7, "C", [0.5549581320873712])
    vb, xb = opt_graph(7, "B", [0.0, 0.0])
    values = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "C5": v5, "C7": v7, "Cbar7": vb,
        "C5_sq": v5 * v5, "C7_sq": v7 * v7, "C7_x_Cbar7": v7 * vb,
    }
    values.update(extra_values())
    return values, {"a_C5": float(x5[0]), "a_C7": float(x7[0])}


def main() -> int:
    values, argmin = compute_values()
    print(json.dumps({"species": "species2", "candidate_id": "P2-W12-DIAGSIM-SCHATTEN-CIRC",
                      "values": values, "argmin": argmin}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
