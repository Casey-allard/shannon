#!/usr/bin/env python3
"""Variable-split closure VSC(Q)=cap_v conv(TH(Q) cap {x_v=0} U TH(Q) cap {x_v=1}).

Symmetry-reduced exact perspective SDP: Q is vertex-transitive, so maximize
N*c with x=c*1 in C_{v0}; stabilizer H of v0 (|H|=6) identifies U,W matrices
on H-orbits of unordered index pairs.
"""
import json
import os
import sys
import time
import warnings
import numpy as np
import cvxpy as cp
from scipy.sparse import lil_matrix

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, 'scripts'))
OUT = os.path.join(HERE, 'outputs')
os.makedirs(OUT, exist_ok=True)
from qh_lib import adj_Q, gl2_group, vertices, apply_mat

P = 7


def stabilizer_perms():
    V = vertices()
    idx = {v: i for i, v in enumerate(V)}
    H = []
    for M in gl2_group():
        perm = []
        for v in V:
            w = apply_mat(M, v)
            perm.append(idx[w])
        # v0=(0,0) at index0 must be fixed
        assert perm[0] == 0
        H.append(perm)
    return H


def orbit_data():
    H = stabilizer_perms()
    N = 49
    nn = N + 1
    par = list(range(nn * nn))

    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a

    def union(a, b):
        a = find(a); b = find(b)
        if a != b:
            par[b] = a

    for h in H:
        for i in range(nn):
            hi = 0 if i == 0 else h[i - 1] + 1
            for j in range(i, nn):
                hj = 0 if j == 0 else h[j - 1] + 1
                union(i * nn + j, min(hi, hj) * nn + max(hi, hj))
    ids = {}
    entries = []
    for i in range(nn):
        for j in range(i, nn):
            r = find(i * nn + j)
            if r not in ids:
                ids[r] = len(ids)
            entries.append((i, j, ids[r]))
    m = len(ids)
    T = lil_matrix((nn * nn, m))
    for i, j, k in entries:
        T[i * nn + j, k] = 1
        T[j * nn + i, k] = 1
    return H, N, T.tocsr(), m


def solve(solver='CLARABEL'):
    H, N, T, m = orbit_data()
    nn = N + 1
    A = adj_Q()[1]
    print('VSC(Q): |H|=', len(H), 'orbit vars=', m, flush=True)
    u = cp.Variable(m)
    w = cp.Variable(m)
    lam = cp.Variable()
    c = cp.Variable()
    U = cp.reshape(T @ u, (nn, nn), order='C')
    W = cp.reshape(T @ w, (nn, nn), order='C')
    cons = [cp.psd_wrap(U) >> 0, cp.psd_wrap(W) >> 0,
            lam >= 0, lam <= 1,
            U[0, 0] == lam, W[0, 0] == 1 - lam,
            cp.diag(U[1:, 1:]) == U[0, 1:],
            cp.diag(W[1:, 1:]) == W[0, 1:],
            U[0, 1] == 0, W[0, 1] == 1 - lam,
            U[0, 1:] + W[0, 1:] == c * np.ones(N)]
    # edges of Q: vertices i,j -> matrix indices i+1,j+1
    for i in range(N):
        for j in range(i + 1, N):
            if A[i, j]:
                cons += [U[i + 1, j + 1] == 0, W[i + 1, j + 1] == 0]
    prob = cp.Problem(cp.Maximize(N * c), cons)
    kw = {}
    if solver == 'SCS':
        kw = dict(eps=1e-7, max_iters=100000)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        prob.solve(solver=getattr(cp, solver), **kw)
    return dict(solver=solver, value=None if prob.value is None else float(prob.value),
                c=None if c.value is None else float(c.value),
                lam=None if lam.value is None else float(lam.value),
                status=str(prob.status), n_orbits=len(H), orbit_vars=m,
                n_vars=int(prob.size_metrics.num_scalar_variables) if prob.size_metrics else None)


def main():
    out = {'theta_reference': 5.216754752740535,
           'alpha': 4,
           'results': {}}
    for solver in ['CLARABEL', 'SCS']:
        t = time.time()
        r = solve(solver)
        r['seconds'] = round(time.time() - t, 2)
        out['results'][solver] = r
        print(solver, r, flush=True)
        with open(os.path.join(OUT, '03_vsc_qh.json'), 'w') as f:
            json.dump(out, f, indent=2)


if __name__ == '__main__':
    main()
