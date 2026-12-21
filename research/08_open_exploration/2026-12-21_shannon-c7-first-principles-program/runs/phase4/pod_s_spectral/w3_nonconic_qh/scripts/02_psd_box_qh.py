#!/usr/bin/env python3
"""PSD box Phi_box(Q)=1+r_+(Q): rank-r negative-obtuse Gram search.

r_+(G)=min{rank X: X PSD, X_ii=1, X_uv<0 for every non-edge uv}.
We optimize U in R^{n x r} with unit rows to minimize max nonedge dot product,
using smooth log-sum-exp + L-BFGS-B with analytic gradient.
A strictly negative max dot gives a feasible witness of rank <= r.
"""
import json
import os
import sys
import time
import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, 'scripts'))
OUT = os.path.join(HERE, 'outputs')
os.makedirs(OUT, exist_ok=True)
from qh_lib import adj_Q


def optimize(A, r, starts=40, seed=0, beta=120.0, maxiter=500):
    n = A.shape[0]
    I, J = np.where(np.triu((A == 0) & (1 - np.eye(n, dtype=int)), 1))

    def fun(Vflat):
        V = Vflat.reshape(n, r)
        s = np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
        U = V / s
        D = np.sum(U[I] * U[J], axis=1)
        m = beta * float(np.max(D))
        ex = np.exp(beta * D - m)
        Z = float(np.sum(ex))
        f = (m + np.log(Z)) / beta - np.log(len(D)) / beta  # scale to max-dot units
        w = ex / Z
        W = np.zeros((n, n))
        np.add.at(W, (I, J), w)
        np.add.at(W, (J, I), w)
        GU = W @ U
        dot = np.sum(GU * U, axis=1, keepdims=True)
        GV = (GU - U * dot) / s
        return f, GV.ravel()

    rng = np.random.default_rng(seed)
    best = 1e9
    bestU = None
    for st in range(starts):
        V = rng.normal(size=(n, r))
        V /= np.linalg.norm(V, axis=1, keepdims=True)
        res = minimize(fun, V.ravel(), jac=True, method='L-BFGS-B',
                       options={'maxiter': maxiter, 'ftol': 1e-15, 'gtol': 1e-12})
        V = res.x.reshape(n, r)
        U = V / np.maximum(np.linalg.norm(V, axis=1, keepdims=True), 1e-12)
        D = np.sum(U[I] * U[J], axis=1)
        md = float(D.max())
        if md < best:
            best = md
            bestU = U.copy()
    # Gram and eigenvalues
    X = bestU @ bestU.T
    ev = np.linalg.eigvalsh(X)
    return best, bestU, X, float(ev[0]), float(ev[-1])


def main():
    A = adj_Q()[1]
    out = {'note': 'max dot over non-edges; negative = feasible negative-obtuse Gram of rank <= r'}
    for r, starts, seed in [(2, 15, 2), (3, 40, 3), (4, 60, 4), (5, 30, 5), (6, 15, 6)]:
        t = time.time()
        md, U, X, mineig, maxeig = optimize(A, r, starts=starts, seed=seed)
        rec = dict(r=r, starts=starts, best_max_nonedge_dot=md,
                   feasible_strict=bool(md < -1e-7),
                   min_eig_gram=mineig, max_eig_gram=maxeig,
                   seconds=round(time.time() - t, 2))
        if md < -1e-6:
            rec['witness_gram'] = X.tolist()
        out[str(r)] = rec
        print('r', r, 'best maxdot', md, 'feasible', md < -1e-7, 'time', rec['seconds'], flush=True)
        with open(os.path.join(OUT, '02_psd_box_qh.json'), 'w') as f:
            json.dump(out, f, indent=2)


if __name__ == '__main__':
    main()
