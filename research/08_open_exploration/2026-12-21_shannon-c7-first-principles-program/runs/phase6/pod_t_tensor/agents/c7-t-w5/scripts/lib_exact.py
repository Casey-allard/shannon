#!/usr/bin/env python3
"""Exact-arithmetic helpers for the Pod T obstruction audit (c7-t-w5).

No floating point is used for any rank decision or any equality check.
Python 3.15, numpy 2.5.4; run with -B -W error and PYTHONDONTWRITEBYTECODE=1.
"""
import sys
sys.dont_write_bytecode = True

import itertools
import numpy as np
from fractions import Fraction


# ---------------------------------------------------------------------------
# Graphs
# ---------------------------------------------------------------------------
def cycle_adj(n):
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def strong_adj(A):
    """Adjacency (without loops) of G boxtimes G for 0/1 matrix A of G.
    Strong product: distinct vertices adjacent iff in every coordinate equal
    or adjacent, and at least one coordinate adjacent."""
    n = A.shape[0]
    B = A + np.eye(n, dtype=np.int64)
    C = np.kron(B, B) - np.eye(n * n, dtype=np.int64)
    return (C > 0).astype(np.int64)


def independent_sets_cycle(n):
    out = []
    for k in range(0, n + 1):
        for S in itertools.combinations(range(n), k):
            ok = True
            for a, b in itertools.combinations(S, 2):
                d = (a - b) % n
                if d in (1, n - 1):
                    ok = False
                    break
            if ok:
                out.append(S)
    return out


# ---------------------------------------------------------------------------
# Exact linear algebra
# ---------------------------------------------------------------------------
def rank_mod_p(M, p):
    """Exact rank over F_p of an integer matrix (list-of-lists or ndarray)."""
    A = [[int(x) % p for x in row] for row in np.asarray(M).tolist()]
    rows = len(A)
    cols = len(A[0]) if rows else 0
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c] % p, p - 2, p)
        rowr = A[r]
        for j in range(c, cols):
            rowr[j] = (rowr[j] * inv) % p
        for i in range(rows):
            if i != r and A[i][c] % p:
                f = A[i][c]
                rowi = A[i]
                for j in range(c, cols):
                    rowi[j] = (rowi[j] - f * rowr[j]) % p
        r += 1
        if r == rows:
            break
    return r


def rank_Q(M):
    """Exact rank over Q via fraction Gaussian elimination (small matrices)."""
    A = [[Fraction(int(x)) for x in row] for row in np.asarray(M).tolist()]
    rows = len(A)
    cols = len(A[0]) if rows else 0
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            A[r], A[piv] = A[piv], A[r]
        inv = Fraction(1, 1) / A[r][c]
        A[r] = [x * inv for x in A[r]]
        for i in range(rows):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [a - f * b for a, b in zip(A[i], A[r])]
        r += 1
        if r == rows:
            break
    return r


def rank_multi_prime(M, primes=(2, 3, 5, 7, 11, 13, 1000003, 1000033)):
    return {str(p): rank_mod_p(M, p) for p in primes}


# ---------------------------------------------------------------------------
# Tensors and flattenings
# ---------------------------------------------------------------------------
def is_clique(t, A):
    """Reflexive clique: every pair equal or an edge of adjacency matrix A."""
    d = len(t)
    for i in range(d):
        for j in range(i + 1, d):
            if t[i] != t[j] and not A[t[i], t[j]]:
                return False
    return True


def support(A, d):
    n = A.shape[0]
    return [t for t in itertools.product(range(n), repeat=d) if is_clique(t, A)]


def clique_tensor(A, d, dtype=np.int64):
    n = A.shape[0]
    T = np.zeros((n,) * d, dtype=dtype)
    for t in support(A, d):
        T[t] = 1
    return T


def cover_tensor(n, d, cliques, dtype=np.int64):
    """Sum over a disjoint clique cover of (sum_{v in C} e_v)^{otimes d}."""
    T = np.zeros((n,) * d, dtype=dtype)
    for C in cliques:
        v = np.zeros(n, dtype=dtype)
        for x in C:
            v[x] = 1
        # outer power
        U = v
        for _ in range(d - 1):
            U = np.multiply.outer(U, v)
        T = T + U
    return T


def diagonal_tensor(n, d, weights=None, dtype=np.int64):
    T = np.zeros((n,) * d, dtype=dtype)
    for i in range(n):
        T[(i,) * d] = 1 if weights is None else weights[i]
    return T


def random_fitting(A, d, p, rng):
    n = A.shape[0]
    T = np.zeros((n,) * d, dtype=np.int64)
    for t in support(A, d):
        T[t] = int(rng.integers(0, p))
    for x in range(n):
        idx = (x,) * d
        if T[idx] == 0:
            T[idx] = 1
    return T


def check_fitting(T, A):
    """Check: nonzero diagonal and zero outside clique support."""
    d = T.ndim
    n = A.shape[0]
    ok = True
    for x in range(n):
        if T[(x,) * d] == 0:
            ok = False
    mask = np.ones(T.shape, dtype=bool)
    for t in support(A, d):
        mask[t] = False
    if np.any(T[mask] != 0):
        ok = False
    return ok


def flatten_matrix(T, S):
    """S-flattening of T (S a subset of the d factor indices, nonempty proper)."""
    d = T.ndim
    S = sorted(S)
    Sc = [i for i in range(d) if i not in S]
    order = S + Sc
    X = np.transpose(T, order)
    dimS = 1
    for i in S:
        dimS *= T.shape[i]
    return X.reshape(dimS, -1)


def cut_ranks_mod_p(T, p, ordered=False):
    d = T.ndim
    out = {}
    for r in range(1, d):
        for S in itertools.combinations(range(d), r):
            # skip complements if unordered; rank of transpose is equal
            if not ordered and (d - r == r and S > tuple(i for i in range(d) if i not in S)):
                continue
            if not ordered and r > d - r:
                continue
            M = flatten_matrix(T, S)
            out["|".join(map(str, S))] = rank_mod_p(M, p)
    return out


# ---------------------------------------------------------------------------
# Restriction map Lambda_S on V^{otimes n}
# ---------------------------------------------------------------------------
def lambda_matrix(S, n, N):
    """Matrix (len(S) x N^n) of Lambda_S: e_{s_1}...e_{s_n} -> e_s for s in S, else 0."""
    m = len(S)
    L = np.zeros((m, N ** n), dtype=np.int64)
    idx = {s: i for i, s in enumerate(S)}
    for col, tup in enumerate(itertools.product(range(N), repeat=n)):
        if tup in idx:
            L[idx[tup], col] = 1
    return L


def tensor_power(T, n):
    """T^{otimes n} regrouped as an order-d tensor on V^{otimes n}.
    T has shape (N,)*d.  Returns array shape (N^n,)*d."""
    if n == 1:
        return T.copy()
    prev = tensor_power(T, n - 1)
    N = T.shape[0]
    d = T.ndim
    # prev axes: (N^{n-1},)*d ; T axes (N,)*d
    # want new axes grouped per mode: (prev_mode, T_mode)
    out = np.tensordot(prev, T, axes=0)
    # out axes: prev_0..prev_{d-1}, T_0..T_{d-1}
    perm = []
    for i in range(d):
        perm += [i, d + i]
    out = np.transpose(out, perm)
    return out.reshape((N ** n,) * d)


def restriction_from_independent_set(T, n, S, p):
    """Compute Lambda_S^{otimes d}(T^{otimes n}) mod p.
    T shape (N,)*d.  S list of n-tuples independent in C7^{boxtimes n}."""
    N = T.shape[0]
    d = T.ndim
    Tp = tensor_power(T, n) % p
    L = lambda_matrix(S, n, N) % p
    m = len(S)
    A = Tp
    # contract one Lambda at each of the d tensor factors.
    # before iteration i, axes 0..i-1 are the already produced m-axes and
    # axes i..d-1 are the remaining N^n-axes.
    for i in range(d):
        A = np.tensordot(L, A, axes=([1], [i]))
        # result axes: [m_new, m_0, ..., m_{i-1}, remaining...]
        A = np.moveaxis(A, 0, i)
        A = A % p
    return A.reshape((m,) * d)
