#!/usr/bin/env python3
"""Gradient optimization over the block-diagonal similarity family M = D N7 D^{-1}
for d=2 rank-7 representations: D = diag over 7 arbitrary invertible 2x2 real
blocks.  Preserves M_vv=I2 and non-edge zero blocks exactly (similarity).
Analytic gradient via dM = X M - M X, X = dD D^{-1}; tests whether the clique
witness N7 is a local minimum of G_p in this rank-preserving manifold."""
import sys, os, json, time
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sharp_certifier as sc

N = np.array([[float(x) for x in row] for row in sc.clique_N7()], dtype=float)


def unpack(x):
    D = np.zeros((14, 14))
    for v in range(7):
        D[2 * v:2 * v + 2, 2 * v:2 * v + 2] = x[4 * v:4 * v + 4].reshape(2, 2)
    return D


def objgrad(x, p):
    D = unpack(x)
    if abs(np.linalg.det(D)) < 1e-9:
        return 1e6, np.zeros(28)
    Di = np.linalg.inv(D)
    M = D @ N @ Di
    U, s, Vt = np.linalg.svd(M, full_matrices=False)
    mask = s > 1e-12
    val = float(np.sum(s[mask] ** p)) / 2.0
    w = np.zeros_like(s)
    w[mask] = p * s[mask] ** (p - 1) / 2.0
    G = (U * w) @ Vt
    C = M @ G.T - G.T @ M
    grad = np.zeros((7, 2, 2))
    for v in range(7):
        Cv = C[2 * v:2 * v + 2, 2 * v:2 * v + 2]
        grad[v] = Di[2 * v:2 * v + 2, 2 * v:2 * v + 2] @ Cv
    return val, grad.ravel()


def main():
    t0 = time.time()
    out = {'p_grid': [0.005, 0.02, 0.1, 0.5], 'results': {}}
    for p in out['p_grid']:
        out['results'][str(p)] = []
        for seed in range(3):
            rng = np.random.default_rng(seed + 10)
            D0 = np.zeros((14, 14))
            for v in range(7):
                B = np.eye(2) + (0.5 * rng.normal(size=(2, 2)) if seed > 0 else 0)
                D0[2 * v:2 * v + 2, 2 * v:2 * v + 2] = B
            x0 = np.concatenate([D0[2 * v:2 * v + 2, 2 * v:2 * v + 2].ravel() for v in range(7)])
            r = minimize(lambda x: objgrad(x, p), x0, jac=True, method='L-BFGS-B',
                         options={'maxiter': 200, 'ftol': 1e-15})
            out['results'][str(p)].append({'seed': seed, 'start': float(objgrad(x0, p)[0]),
                                           'best': float(r.fun), 'nit': int(r.nit)})
            print('p', p, 'seed', seed, 'start', objgrad(x0, p)[0], 'best', r.fun, flush=True)
    out['time_s'] = round(time.time() - t0, 2)
    with open(sys.argv[sys.argv.index('--out') + 1], 'w') as f:
        json.dump(out, f, indent=2)


if __name__ == '__main__':
    main()
