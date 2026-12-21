#!/usr/bin/env python3
"""Check: is min_Simplex x^T(A⊗B)x >= min p^T A p * min q^T B q for entrywise nonnegative A,B?"""
from __future__ import annotations
import itertools, numpy as np

T = 4.0 / 7.0


def proj(Y):
    U = np.sort(Y, axis=0)[::-1]; css = np.cumsum(U, axis=0)
    r = np.arange(1, Y.shape[0] + 1)[:, None]
    cond = U > (css - 1.0) / r
    rho = np.maximum(cond.sum(axis=0) - 1, 0)
    theta = (css[rho, np.arange(Y.shape[1])] - 1.0) / (rho + 1.0)
    return np.maximum(Y - theta[None, :], 0.0)


def q_pg(M, starts=80, iters=1500, seed=1):
    n = M.shape[0]; rng = np.random.default_rng(seed)
    cols = [np.ones(n) / n]
    for i in range(n):
        v = np.zeros(n); v[i] = 1.0; cols.append(v)
    while len(cols) < starts:
        cols.append(rng.dirichlet(np.ones(n)))
    X = np.stack(cols[:starts], axis=1)
    L = float(np.linalg.eigvalsh(M)[-1]) + 1e-9
    for _ in range(iters):
        X = proj(X - (M @ X) / L)
    return float(np.min(np.einsum("ij,ij->j", X, M @ X)))


rng = np.random.default_rng(0)
worst = (1e9, None)
for trial in range(300):
    n = int(rng.integers(2, 4)); m = int(rng.integers(2, 4))
    A = rng.uniform(0, 1, (n, n)); A = (A + A.T) / 2; np.fill_diagonal(A, 1.0)
    B = rng.uniform(0, 1, (m, m)); B = (B + B.T) / 2; np.fill_diagonal(B, 1.0)
    qa = q_pg(A, starts=30, iters=600); qb = q_pg(B, starts=30, iters=600)
    qab = q_pg(np.kron(A, B), starts=60, iters=1000)
    r = qab / (qa * qb)
    if r < worst[0]:
        worst = (r, (n, m, qa, qb, qab))
print("random entrywise-positive A,B: min q(A⊗B)/(q(A)q(B)) =", worst, flush=True)

# graph M_t matrices
def M(A): return np.eye(A.shape[0]) + T * A.astype(float)
def cycle(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n): A[i, (i+1)%n] = A[i, (i-1)%n] = 1
    return A
graphs = {"C5": cycle(5), "C7": cycle(7), "Cbar7": (np.ones((7,7))-np.eye(7)-cycle(7)).astype(int)}
for nm, A in graphs.items():
    print(nm, "q", q_pg(M(A), starts=80, iters=1500))
for a in graphs:
    for b in graphs:
        qa = q_pg(M(graphs[a]), starts=80, iters=1500)
        qb = q_pg(M(graphs[b]), starts=80, iters=1500)
        qab = q_pg(np.kron(M(graphs[a]), M(graphs[b])), starts=80, iters=1500)
        print(a, b, "q(A⊗B)=", qab, "qAqB=", qa*qb, "ratio", qab/(qa*qb), flush=True)
