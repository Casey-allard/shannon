#!/usr/bin/env python3
"""Test pinching inequality for Schatten p-th powers, 0<p<=1:

    E(M) = block-diagonal pinching of M (n blocks of size d).
    R_p(M) = ||E(M)||_p^p / ||M||_p^p  <= ? n^{1-p} ?

We also test the subclass M_ii = I_d (the block-identity lemma).
Random matrices, J-like extremes, and simple alternating structures.
"""
import numpy as np

rng = np.random.default_rng(20261222)


def pinch(M, n, d):
    E = np.zeros_like(M)
    for i in range(n):
        E[i * d:(i + 1) * d, i * d:(i + 1) * d] = M[i * d:(i + 1) * d, i * d:(i + 1) * d]
    return E


def sp(M, p, tau=1e-12):
    s = np.linalg.svd(M, compute_uv=False)
    s = s[s > tau]
    return float(np.sum(s ** p))


for n, d in [(2, 1), (2, 2), (3, 1), (3, 2), (2, 3), (4, 1)]:
    N = n * d
    for p in [0.1, 0.5, 0.9]:
        bound = n ** (1 - p)
        best_gen = 0.0
        best_id = 0.0
        for t in range(4000):
            kind = t % 6
            A = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
            if kind == 0:
                pass
            elif kind == 1:
                A = np.abs(A.real)
            elif kind == 2:
                A = np.round(A.real)
            elif kind == 3:
                # rank-1-ish J_n tensor I_d plus noise
                J = np.ones((n, n))
                A = np.kron(J, np.eye(d)) + 0.05 * (rng.normal(size=(N, N)))
            elif kind == 4:
                A = A * 10 ** rng.uniform(-2, 1)
            else:
                A = rng.choice([-1, 0, 1], size=(N, N)).astype(float)
            e = sp(A, p)
            if e > 0:
                r = sp(pinch(A, n, d), p) / e
                best_gen = max(best_gen, r)
            # block-identity subclass
            B = A.copy()
            for i in range(n):
                B[i * d:(i + 1) * d, i * d:(i + 1) * d] = np.eye(d)
            e2 = sp(B, p)
            if e2 > 0:
                r2 = sp(pinch(B, n, d), p) / e2  # pinch(B)=I_{nd} -> nd/e2
                best_id = max(best_id, r2)
        print(f"n={n} d={d} p={p}: bound n^(1-p)={bound:.4f}, max ratio general={best_gen:.4f}, "
              f"max ratio diag-I={best_id:.4f}, violations gen={best_gen > bound + 1e-6}, id={best_id > bound + 1e-6}")
