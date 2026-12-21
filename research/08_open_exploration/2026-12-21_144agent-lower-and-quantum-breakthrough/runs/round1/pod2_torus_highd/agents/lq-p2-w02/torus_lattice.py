#!/usr/bin/env python3
"""Exact integer utilities for continuous-torus lattice packings.

Formulation (assignment):
  B integer dxd with det(B) = M > 0; C = adj(B); R = C Z^d mod M = ker(B mod M) <= (Z/M)^d, |R|=M.
  Points x(z) = (7/2) * (C z mod M) / M; zero-conflict iff
      for all nonzero r in R: max_i min(r_i, M-r_i) >= 2M/7.
All arithmetic here is exact integer (Python int / int64; values small).
"""
from __future__ import annotations
import numpy as np

def hnf_upper(B):
    """Row Hermite normal form (upper triangular, diag>0, 0<=h[i][j]<h[j][j] for i<j)."""
    A = [[int(x) for x in row] for row in B]
    d = len(A)
    for c in range(d):
        # find pivot row >= c with nonzero col c and reduce to gcd
        # Bring a nonzero into row c
        rows = [i for i in range(c, d) if A[i][c] != 0]
        if not rows:
            raise ValueError("singular matrix")
        # Euclidean elimination among rows c..d-1
        p = c
        if A[p][c] == 0:
            q = rows[0]
            A[p], A[q] = A[q], A[p]
        for i in range(c + 1, d):
            while A[i][c] != 0:
                q = A[i][c] // A[p][c]
                for j in range(c, d):
                    A[i][j] -= q * A[p][j]
                if A[i][c] != 0:
                    A[p], A[i] = A[i], A[p]
        if A[p][c] < 0:
            for j in range(c, d):
                A[p][j] = -A[p][j]
        g = A[p][c]
        # reduce rows above c modulo pivot g
        for i in range(c):
            q = A[i][c] // g
            if q:
                for j in range(c, d):
                    A[i][j] -= q * A[p][j]
            # now A[i][c] should be in [0, g)
            assert 0 <= A[i][c] < g
        if p != c:
            A[c], A[p] = A[p], A[c]
    H = np.array(A, dtype=np.int64)
    return H

def diag_product(H):
    p = 1
    for i in range(H.shape[0]):
        p *= int(H[i, i])
    return p

def kernel_elements(H):
    """Enumerate R = ker(H mod M) for upper-triangular integer H (diag>0, det=M).
    Returns int64 array shape (M, d)."""
    H = np.asarray(H, dtype=np.int64)
    d = H.shape[0]
    diag = [int(H[i, i]) for i in range(d)]
    M = 1
    for x in diag:
        M *= x
    # solutions array for rows i..d-1; process from d-1 down to 0
    sols = np.zeros((1, d), dtype=np.int64)  # no rows assigned yet
    for i in range(d - 1, -1, -1):
        di = diag[i]
        K = sols.shape[0]
        # rhs = sum_{j>i} H[i,j] * sols[:, j]
        if i + 1 < d:
            row = H[i, i + 1:].astype(np.int64)
            rhs = sols[:, i + 1:] @ row if K > 1 else (sols[:, i + 1:] * row).sum(axis=1)
        else:
            rhs = np.zeros(K, dtype=np.int64)
        # rhs must be divisible by di
        # base = (-rhs/di) mod (M/di)
        step = M // di
        base = (-(rhs // di)) % step
        t = np.arange(di, dtype=np.int64)
        new = np.zeros((K * di, d), dtype=np.int64)
        # repeat each existing sol di times (or tile)
        new[:K, :] = sols  # placeholder block layout below
        # layout: for each existing solution k, t runs 0..di-1 -> index k*di+t
        new = np.repeat(sols, di, axis=0)
        new[:, i] = (np.repeat(base, di) + step * np.tile(t, K)) % M
        # ensure columns >i copied properly (repeat did); columns <i are zero
        sols = new
    # zero row is first? sort not needed; remove zero
    return sols

def rmin_of_R(R, M):
    """min over nonzero rows r of max_i min(r_i, M - r_i)."""
    R = np.asarray(R, dtype=np.int64)
    dist = np.minimum(R, M - R)
    mx = dist.max(axis=1)
    nz = np.any(R != 0, axis=1)
    if not nz.any():
        return 0
    return int(mx[nz].min())

def valid_R(R, M):
    """Exact zero-conflict condition: 7 * min_max >= 2 M."""
    return 7 * rmin_of_R(R, M) >= 2 * M

def rmin_matrix(B):
    H = hnf_upper(B)
    M = diag_product(H)
    R = kernel_elements(H)
    return rmin_of_R(R, M), M, H, R

def random_hnf(d, M, rng):
    """Random canonical upper-triangular row HNF of index M."""
    # random ordered factorization M = d_1 * ... * d_d (d_i>=1)
    rem = M
    diag = []
    for i in range(d - 1):
        # choose a random divisor of rem for d_i
        divs = []
        r = 1
        # collect divisors of rem
        for k in range(1, rem + 1):
            if rem % k == 0:
                divs.append(k)
        # bias toward balanced factors: pick random divisor
        x = int(divs[rng.integers(0, len(divs))])
        diag.append(x)
        rem //= x
    diag.append(rem)
    H = np.zeros((d, d), dtype=np.int64)
    for i in range(d):
        H[i, i] = diag[i]
    for i in range(d):
        for j in range(i + 1, d):
            H[i, j] = int(rng.integers(0, diag[j]))
    return H

def kernel_from_matrix(B):
    """R = ker(B mod M) for arbitrary integer matrix B with det>0; returns (R, M, H)."""
    H = hnf_upper(B)
    M = diag_product(H)
    assert M > 0
    R = kernel_elements(H)
    return R, M, H

def adj_upper(H):
    """Adjugate of upper-triangular H (diag>0, det=M). Integer matrix A with H A = M I."""
    H = [[int(x) for x in row] for row in H]
    d = len(H)
    M = 1
    for i in range(d):
        M *= H[i][i]
    A = [[0] * d for _ in range(d)]
    for i in range(d - 1, -1, -1):
        A[i][i] = M // H[i][i]
        for j in range(i + 1, d):
            s = 0
            for k in range(i + 1, j + 1):
                s += H[i][k] * A[k][j]
            assert s % H[i][i] == 0
            A[i][j] = -(s // H[i][i])
    return np.array(A, dtype=np.int64), M

_DIGIT_CACHE = {}
def digit_matrix(diag):
    """M x d matrix T whose rows are all digit tuples t_i in [0, diag[i]) (mixed radix)."""
    key = tuple(int(x) for x in diag)
    if key in _DIGIT_CACHE:
        return _DIGIT_CACHE[key]
    d = len(key)
    M = 1
    for x in key:
        M *= x
    T = np.zeros((M, d), dtype=np.int64)
    idx = np.arange(M, dtype=np.int64)
    stride = 1
    for i in range(d):
        T[:, i] = (idx // stride) % key[i]
        stride *= key[i]
    _DIGIT_CACHE[key] = T
    return T

def kernel_fast(H):
    """Fast R = {A t mod M : t in mixed-radix box} for upper-triangular H."""
    H = np.asarray(H, dtype=np.int64)
    diag = [int(H[i, i]) for i in range(H.shape[0])]
    A, M = adj_upper(H)
    T = digit_matrix(diag)
    return (T @ A.T) % M, M
