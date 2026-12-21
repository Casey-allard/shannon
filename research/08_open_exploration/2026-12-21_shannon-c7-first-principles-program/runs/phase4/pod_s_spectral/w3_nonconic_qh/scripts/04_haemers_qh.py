#!/usr/bin/env python3
"""Haemers minrank H^F(Q): general (non-symmetric) rank-r fitting search over R.

Admissible matrix: M_ij=0 on distinct nonedges, M_ii=1 (nonzero diagonal).
We minimize ||mask*(P Q^T - target)||_F^2 over P,Q in R^{49 x r}.
Loss ~0 gives an explicit rank <= r admissible matrix (certified numerically).
Also computes constant-diagonal ranks and simple restricted ansatze for context.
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


def rank_mod(M, p):
    A = (np.asarray(M) % p).astype(np.int64).copy()
    n, m = A.shape
    rank = 0
    for col in range(m):
        piv = None
        for r in range(rank, n):
            if A[r, col] % p:
                piv = r; break
        if piv is None:
            continue
        if piv != rank:
            A[[rank, piv]] = A[[piv, rank]]
        inv = pow(int(A[rank, col]), -1, p)
        A[rank] = (A[rank] * inv) % p
        for r in range(n):
            if r != rank and A[r, col] % p:
                A[r] = (A[r] - A[r, col] * A[rank]) % p
        rank += 1
        if rank == n:
            break
    return rank


def fit_rank(mask, target, r, starts=8, seed=0, maxiter=1200):
    n = mask.shape[0]
    rng = np.random.default_rng(seed)

    def fun(x):
        P = x[: n * r].reshape(n, r)
        Q = x[n * r:].reshape(n, r)
        M = P @ Q.T
        R = mask * (M - target)
        loss = float(np.sum(R * R))
        gP = 2.0 * (R @ Q) * 1.0
        gQ = 2.0 * (R.T @ P) * 1.0
        # mask was applied to R already, chain rule gives R Q and R^T P with mask folded in R
        return loss, np.concatenate([gP.ravel(), gQ.ravel()])

    best = 1e9
    bestPQ = None
    for st in range(starts):
        P = rng.normal(scale=0.5, size=(n, r))
        Q = rng.normal(scale=0.5, size=(n, r))
        x0 = np.concatenate([P.ravel(), Q.ravel()])
        res = minimize(fun, x0, jac=True, method='L-BFGS-B',
                       options={'maxiter': maxiter, 'ftol': 1e-18, 'gtol': 1e-12, 'maxls': 50})
        if res.fun < best:
            best = float(res.fun)
            bestPQ = (res.x[: n * r].reshape(n, r), res.x[n * r:].reshape(n, r))
    P, Q = bestPQ
    M = P @ Q.T
    return best, M, P, Q


def main():
    A = adj_Q()[1]
    n = 49
    # mask: diagonal + both directions of nonedges; target diag=1, nonedge=0
    nonedge = ((A == 0) & (1 - np.eye(n, dtype=int))).astype(bool)
    mask = nonedge.astype(float)
    np.fill_diagonal(mask, 1.0)
    target = np.zeros((n, n)); np.fill_diagonal(target, 1.0)
    out = {'note': 'loss=||mask*(M-target)||_F^2; zero loss => admissible rank<=r matrix',
           'alpha_Q': 4, 'theta_Q': 5.216754752740535,
           'constant_diagonal_ranks': {}}
    for p in [2, 3, 5, 7]:
        out['constant_diagonal_ranks'][str(p)] = dict(
            rank_A=rank_mod(A, p),
            rank_A_plus_I=rank_mod(A + np.eye(n, dtype=int), p))
    for r, starts, seed in [(4, 12, 10), (5, 20, 11), (6, 12, 12), (7, 8, 13), (8, 6, 14), (10, 4, 15)]:
        t = time.time()
        loss, M, P, Q = fit_rank(mask, target, r, starts=starts, seed=seed, maxiter=800)
        rec = dict(r=r, starts=starts, best_loss=loss,
                   approx_minrank_witness=bool(loss < 1e-10),
                   rank_float=float(np.linalg.matrix_rank(M, tol=1e-7)),
                   max_nonedge=float(np.max(np.abs(M[nonedge]))),
                   min_abs_diag=float(np.min(np.abs(np.diag(M)))),
                   seconds=round(time.time() - t, 2))
        if loss < 1e-8:
            rec['witness_M'] = M.tolist()
        out[str(r)] = rec
        print('r', r, 'loss', loss, 'max_nonedge', rec['max_nonedge'],
              'min_diag', rec['min_abs_diag'], 'time', rec['seconds'], flush=True)
        with open(os.path.join(OUT, '04_haemers_qh.json'), 'w') as f:
            json.dump(out, f, indent=2)


if __name__ == '__main__':
    main()
