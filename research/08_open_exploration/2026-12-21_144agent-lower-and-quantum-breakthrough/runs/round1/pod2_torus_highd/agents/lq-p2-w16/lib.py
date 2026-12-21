#!/usr/bin/env python3
"""Exact algebraic utilities for subgroup-quotient codes Z_7^d / H.

All certification is exact integer / F_7 linear algebra.
Discovery may use numpy uint8/int64 arrays.
"""
from __future__ import annotations

import itertools
import numpy as np

P = 7
POW7 = [7 ** i for i in range(17)]


def mod7(a):
    return a % 7


def rref(rows, d):
    """Row-reduce a list of rows over F_7. Return (basis, pivots)."""
    M = [list(int(x) % 7 for x in r) for r in rows]
    pivots = []
    r = 0
    for c in range(d):
        if r >= len(M):
            break
        piv = None
        for i in range(r, len(M)):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], -1, 7)
        M[r] = [(x * inv) % 7 for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                fac = M[i][c]
                M[i] = [(M[i][j] - fac * M[r][j]) % 7 for j in range(d)]
        pivots.append(c)
        r += 1
    return M[:r], pivots


def rank_mod7(rows, d):
    b, p = rref(rows, d)
    return len(b)


def parity_check(H_basis, d, pivots=None):
    """Given RREF basis of H (k x d), return P (m x d) with ker P = H, rank m=d-k.

    P is systematic: P[i][free_col_i] = 1, P[i][pivot_j] = -H[j][free_col_i].
    """
    if pivots is None:
        _, pivots = rref(H_basis, d)
    k = len(H_basis)
    assert k == len(pivots)
    free = [c for c in range(d) if c not in pivots]
    m = len(free)
    Pmat = np.zeros((m, d), dtype=np.int64)
    for i, fc in enumerate(free):
        Pmat[i, fc] = 1
        for r, pc in enumerate(pivots):
            Pmat[i, pc] = (-H_basis[r][fc]) % 7
    return Pmat


def all_cube(d, dtype=np.int8):
    """All 3^d vectors of {-1,0,1}^d, represented as mod-7 digits 0,1,6."""
    out = np.zeros((3 ** d, d), dtype=dtype)
    # iterate in base 3, little endian
    idx = np.arange(3 ** d, dtype=np.int64)
    for j in range(d):
        t = (idx // (3 ** j)) % 3
        out[:, j] = np.where(t == 0, 0, np.where(t == 1, 1, 6))
    return out


def encode(vecs, m):
    """Vecs (n,m) base-7 digits -> int64 indices."""
    v = np.asarray(vecs, dtype=np.int64) % 7
    pw = np.array(POW7[:m], dtype=np.int64)
    return v @ pw


def decode(idx, m):
    idx = np.asarray(idx, dtype=np.int64)
    out = np.zeros(idx.shape + (m,), dtype=np.int8)
    for j in range(m):
        out[..., j] = (idx // POW7[j]) % 7
    return out


def valid_subspace(H_basis, d):
    """Exact check H intersect {-1,0,1}^d = {0}."""
    k = len(H_basis)
    if k == 0:
        return True
    B = np.array(H_basis, dtype=np.int64) % 7
    n = 7 ** k
    idx = np.arange(n, dtype=np.int64)
    coeff = np.zeros((n, k), dtype=np.int64)
    for j in range(k):
        coeff[:, j] = (idx // (7 ** j)) % 7
    # C = coeff @ B mod 7
    # process in chunks for memory
    out = True
    for s in range(1, n, 20000):
        e = min(n, s + 20000)
        C = (coeff[s:e] @ B) % 7
        # allowed values are 0,1,6
        bad = ((C <= 1) | (C == 6)).all(axis=1)
        if bad.any():
            return False
    return True


def cube_image(Pmat, d, cube=None):
    """F = {P b mod 7 : b in {-1,0,1}^d} as sorted unique int64 indices in G=Z_7^m."""
    m = Pmat.shape[0]
    if cube is None:
        cube = all_cube(d)
    # (3^d,d) @ (d,m) -> (3^d,m) mod 7
    V = (cube.astype(np.int64) @ Pmat.T) % 7
    ids = encode(V, m)
    return np.unique(ids)


def coset_of_vectors(Pmat, vecs):
    m = Pmat.shape[0]
    return encode((np.asarray(vecs, dtype=np.int64) % 7) @ Pmat.T % 7, m)


def unpack_points(I_ids, m):
    """Return digit vectors (|I|,m) int8 for coset indices."""
    return decode(np.asarray(I_ids, dtype=np.int64), m)
