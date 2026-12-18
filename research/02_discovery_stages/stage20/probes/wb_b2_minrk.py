#!/usr/bin/env python3
"""Numerical Haemers minrank (over R) for comparison with indep_zero slice rank.
M = U V^T, M(u,u)=1, M(x,y)=0 for x != y non-adjacent.  Usage: wb_b2_minrk.py <graph> <r> [restarts]"""
import sys, json
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, '/home/callard/shannon/research/02_discovery_stages/stage20/probes')
from wb_b2_minsr import graph


def run(name, r, restarts=10, seed=0):
    A = graph(name); n = len(A)
    NA = ~A; np.fill_diagonal(NA, False)
    E = np.eye(n, dtype=bool)
    rng = np.random.default_rng(seed)
    best = np.inf
    for t in range(restarts):
        th = rng.standard_normal(2 * n * r)

        def fg(th):
            U = th[:n * r].reshape(n, r); V = th[n * r:].reshape(n, r)
            M = U @ V.T
            R = np.where(NA, M, 0.0) + np.where(E, M - 1, 0.0)
            f = (R ** 2).sum()
            G = 2 * R
            return f, np.concatenate([(G @ V).ravel(), (G.T @ U).ravel()])
        res = minimize(fg, th, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'ftol': 1e-16, 'gtol': 1e-12})
        best = min(best, np.sqrt(res.fun))
        if best < 1e-6:
            break
    return best


if __name__ == '__main__':
    name = sys.argv[1]; r = int(sys.argv[2]); rs = int(sys.argv[3]) if len(sys.argv) > 3 else 10
    print(json.dumps({"graph": name, "r": r, "min_resid": run(name, r, rs)}), flush=True)
