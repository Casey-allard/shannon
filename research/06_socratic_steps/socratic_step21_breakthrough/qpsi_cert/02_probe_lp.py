#!/usr/bin/env python3
"""Quick probe: normalized-phi type LP at the pilot's status-4 cells + neighbourhood."""
import numpy as np, math, sys
from scipy.optimize import linprog
from qpsi_lib import build_K, edge_mask

THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

def data(d):
    ex = build_K(d, exact=True)
    ty = ex['types']; N = ex['N']; ka = ex['K_alg']
    al = 2.0 * math.cos(2.0 * math.pi / 7.0)
    K = ka[0].astype(float) + ka[1].astype(float) * al + ka[2].astype(float) * al ** 2
    phi = K / N[:, None]
    i0 = ty.index(tuple([d] + [0] * 3))
    em = edge_mask(ty)
    wt = np.array([sum(t[1:]) for t in ty])
    return ty, phi, i0, em, wt

def solve(d, T, verbose=False):
    ty, phi, i0, em, wt = data(d)
    n = len(ty)
    Drows = np.array([m for m in range(n) if m != i0], dtype=int)
    Orows = np.array([m for m in range(n) if m != i0 and wt[m] <= T], dtype=int)
    A_ub = -phi[Drows]; b_ub = np.zeros(len(Drows))
    A_eq = np.vstack([np.eye(n)[i0][None, :], phi[Orows]]) if len(Orows) else np.eye(n)[i0][None, :]
    b_eq = np.zeros(len(A_eq)); b_eq[0] = 1.0
    bounds = [(0.0, 0.0) if em[i] else (0.0, None) for i in range(n)]
    c = -np.ones(n)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method='highs')
    val = -res.fun if res.fun is not None else None
    ratio = val / THETA ** d if val else None
    return res, val, ratio, ty, phi, i0, em, wt

if __name__ == '__main__':
    cells = [(11, 6), (11, 7), (11, 8), (12, 7), (12, 8), (12, 9), (12, 10), (10, 6), (10, 7), (9, 5), (9, 6)]
    for d, T in cells:
        res, val, ratio, ty, phi, i0, em, wt = solve(d, T)
        print(d, T, 'status', res.status, 'val', val, 'ratio', ratio, 'msg', res.message[:70], flush=True)
        if res.x is not None and res.status == 0:
            print('   x viol', (phi @ res.x).min(), 'edge mass', res.x[em].sum(), flush=True)
