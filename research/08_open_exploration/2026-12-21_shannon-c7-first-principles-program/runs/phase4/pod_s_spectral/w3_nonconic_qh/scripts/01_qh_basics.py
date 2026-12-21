#!/usr/bin/env python3
"""Q=Q_H basic exact/numerical checks: graph, alpha, omega, spectrum, inertia, theta."""
import json
import os
import sys
import time
import warnings
import numpy as np
import cvxpy as cp
from scipy.optimize import milp, LinearConstraint, Bounds
import scipy.sparse as sp

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, 'scripts'))
OUT = os.path.join(HERE, 'outputs')
os.makedirs(OUT, exist_ok=True)
from qh_lib import S_H, adj_Q, gl2_group, vertices, character_spectrum


def exact_alpha(B, time_limit=60):
    n = B.shape[0]
    rows, cols = [], []
    r = 0
    for i in range(n):
        for j in range(i + 1, n):
            if B[i, j]:
                rows += [r, r]; cols += [i, j]; r += 1
    M = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(r, n))
    res = milp(c=-np.ones(n), constraints=LinearConstraint(M, -np.inf * np.ones(r), np.ones(r)),
               integrality=np.ones(n), bounds=Bounds(np.zeros(n), np.ones(n)),
               options={'time_limit': time_limit})
    if res.x is None:
        return None, None
    return int(round(-res.fun)), [i for i in range(n) if res.x[i] > 0.5]


def theta_dense(A, prime_nonneg=False):
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0)
            elif prime_nonneg:
                cons.append(X[i, j] >= 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        prob.solve(solver=cp.CLARABEL)
    return float(prob.value), str(prob.status)


def main():
    S = S_H()
    V, A = adj_Q()
    out = {}
    out['graph'] = dict(n_vertices=49, S_size=len(S), edges=int(A.sum() // 2),
                        regular=[int(x) for x in np.unique(A.sum(axis=1))],
                        symmetric=bool(np.array_equal(A, A.T)))
    G = gl2_group()
    out['aut_linear_group'] = dict(size=len(G), matrices=[list(map(int, g)) for g in G])
    a, code = exact_alpha(A)
    out['alpha'] = dict(value=a, witness=code, time_seconds=None)
    Ab = (1 - A - np.eye(49, dtype=int)).astype(int)
    om, cl = exact_alpha(Ab)
    out['omega'] = dict(value=om, clique=cl)
    out['spectrum'] = [[float(x[0]), int(x[1])] for x in character_spectrum(A)]
    ev = np.linalg.eigvalsh(A.astype(float))
    npos = int(np.sum(ev > 1e-8)); nneg = int(np.sum(ev < -1e-8)); n0 = 49 - npos - nneg
    out['inertia'] = dict(n_plus=npos, n_minus=nneg, n_zero=n0,
                          cvetkovic=n0 + min(npos, nneg),
                          shifted_scalar=dict(note='min_c n_+(I+cA_Q) equals n0+min(n+,n-) = 21'))
    th, st = theta_dense(A)
    thp, stp = theta_dense(A, prime_nonneg=True)
    out['theta_sdp'] = dict(value=th, status=st)
    out['theta_prime_sdp'] = dict(value=thp, status=stp)
    out['reference'] = dict(theta_exact=5.216754752740535,
                            theta_sq=5.216754752740535 ** 2,
                            fractional_clique_cover=49.0 / 8.0,
                            alpha_Q2_interval=[21, 23])
    with open(os.path.join(OUT, '01_qh_basics.json'), 'w') as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
