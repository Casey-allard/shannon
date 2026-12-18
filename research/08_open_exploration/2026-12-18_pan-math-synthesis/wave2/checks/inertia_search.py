#!/usr/bin/env python3
"""Numerical search for a C7^2 weighted-adjacency matrix with < 12 nonnegative eigs.

For k = 10,11,12 we minimize the k-th largest eigenvalue lambda_k(W(x)) over the
196-dimensional edge-weight space (W symmetric, zero diagonal, support on E(C7^2)).
If lambda_k can be made negative, the number of nonnegative eigenvalues is at most
k-1.  L-BFGS-B with the analytic gradient 2 v_i v_j of a simple k-th eigenvector.
This is numerical evidence only; it is not a certificate.

Run locally: python3 -B inertia_search.py
Output: results/inertia_search.json
"""
import itertools
import json
import os
import time
from pathlib import Path

# single-threaded BLAS: on this host the 49x49 eigensolve is ~100x slower with threads
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np
import scipy.optimize as opt

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)

N = 49
VERTS = [(i, j) for i in range(7) for j in range(7)]


def cdist(a, b):
    d = (a - b) % 7
    return min(d, 7 - d)


EDGES = [(i, j) for i in range(N) for j in range(i + 1, N)
         if all(cdist(VERTS[i][t], VERTS[j][t]) <= 1 for t in range(2))]
E = len(EDGES)


def Wof(x):
    W = np.zeros((N, N))
    for k, (i, j) in enumerate(EDGES):
        W[i, j] = W[j, i] = x[k]
    return W


def fg_factory(k):
    def fg(x):
        W = Wof(x)
        vals, vecs = np.linalg.eigh(W)
        idx = N - k
        v = vecs[:, idx]
        g = np.array([2 * v[i] * v[j] for (i, j) in EDGES])
        return float(vals[idx]), g
    return fg


def main():
    rng = np.random.default_rng(7)
    out = {"N": N, "edges": E, "method": "L-BFGS-B on lambda_k, analytic grad, 150 starts each",
           "results": {}}
    t0 = time.time()
    for k in (10, 11, 12):
        fg = fg_factory(k)
        best = float("inf")
        best_count = None
        best_ev = None
        for trial in range(150):
            x0 = rng.normal(size=E) * 0.5
            r = opt.minimize(fg, x0=x0, jac=True, method="L-BFGS-B",
                             options={"maxiter": 500, "maxls": 30})
            ev = np.linalg.eigvalsh(Wof(r.x))
            count = int((ev >= 0).sum())
            if r.fun < best:
                best = float(r.fun)
                best_count = count
                best_ev = [float(v) for v in ev[::-1][:15]]
        out["results"][str(k)] = {
            "best_lambda_k": best,
            "count_nonnegative_at_best": best_count,
            "top15_eigenvalues_at_best": best_ev,
            "negative_found": bool(best < 0),
        }
        print("k", k, "best", best, "count", best_count, flush=True)
    out["seconds"] = time.time() - t0
    with open(OUT / "inertia_search.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", OUT / "inertia_search.json")


if __name__ == "__main__":
    main()
