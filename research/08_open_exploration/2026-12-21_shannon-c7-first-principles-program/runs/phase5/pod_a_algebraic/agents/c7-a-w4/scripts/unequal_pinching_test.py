#!/usr/bin/env python3
"""Test pinching inequality for arbitrary orthogonal projections with unequal
ranks m_1,...,m_k (sum N):

  ||E(M)||_p^p <= k^{1-p} ||M||_p^p            (proved by uniform phase average)

and test the sharper candidate

  ||E(M)||_p^p <= (sum_i m_i^p / N^p) ||M||_p^p ?

Numerical random/structured search over M.  Used to decide whether the DP can
be strengthened with rank-dependent pinching constants.
"""
import numpy as np
from scipy.optimize import minimize

rng = np.random.default_rng(20261223)


def pinch(M, ranks):
    E = np.zeros_like(M)
    s = 0
    for m in ranks:
        E[s:s + m, s:s + m] = M[s:s + m, s:s + m]
        s += m
    return E


def sp(M, p, tau=1e-13):
    s = np.linalg.svd(M, compute_uv=False)
    s = s[s > tau]
    return float(np.sum(s ** p))


def max_ratio(ranks, p, n_samples=20000):
    N = sum(ranks)
    k = len(ranks)
    cand = sum(m ** p for m in ranks) / (N ** p)
    gen = k ** (1 - p)
    best = 0.0
    Mbest = None
    for t in range(n_samples):
        kind = t % 8
        if kind == 0:
            M = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
        elif kind == 1:
            M = np.abs(rng.normal(size=(N, N)))
        elif kind == 2:
            M = np.ones((N, N)) + 0.01 * rng.normal(size=(N, N))
        elif kind == 3:
            M = rng.choice([-1.0, 0.0, 1.0], size=(N, N))
        elif kind == 4:
            M = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
            M = M * 10 ** rng.uniform(-2, 2)
        elif kind == 5:
            M = np.kron(np.ones((N // 1, 1)), np.ones((1, N)))  # all ones
            M = M + 0.001 * rng.normal(size=(N, N))
        elif kind == 6:
            Q, _ = np.linalg.qr(rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N)))
            d = rng.normal(size=N)
            M = Q @ np.diag(d) @ Q.conj().T
        else:
            M = rng.normal(size=(N, N))
        den = sp(M, p)
        if den <= 0:
            continue
        r = sp(pinch(M, ranks), p) / den
        if r > best:
            best = r
            Mbest = M.copy()
    return best, gen, cand


for ranks in [[1, 2], [1, 3], [2, 1], [1, 1, 2], [1, 1, 1, 2], [1, 2, 3], [2, 2, 1]]:
    for p in [0.1, 0.3, 0.5, 0.8]:
        best, gen, cand = max_ratio(ranks, p, n_samples=4000 if len(ranks) >= 3 else 8000)
        print(f"ranks={ranks} p={p}: max sample ratio={best:.6f}; "
              f"k^(1-p)={gen:.6f}; candidate sum(m^p)/N^p={cand:.6f}; "
              f"viol_gen={best > gen + 1e-6}; viol_cand={best > cand + 1e-6}")
