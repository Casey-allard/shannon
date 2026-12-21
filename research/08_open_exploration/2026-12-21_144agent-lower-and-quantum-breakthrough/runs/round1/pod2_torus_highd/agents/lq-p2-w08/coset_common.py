#!/usr/bin/env python3
"""Periodic coset (group-invariant) code search helpers for Z_7^d.

A code S subset F_7^d is valid iff for all distinct x,y in S there is a
coordinate i with cyclic distance >= 2 mod 7, i.e. x-y not in B = {0,+-1}^d.

For a valid linear subspace H <= F_7^d (H cap B = {0}) the quotient graph on
F_7^d / H is a Cayley graph with connection set D = phi(B), where
phi : F_7^d -> F_7^{d-r} has kernel H.  An independent set of size k in the
quotient lifts to a code of size k * 7^r invariant under H.

All arithmetic here is exact (integers mod 7); no floats in certification.
"""
from __future__ import annotations

import itertools
import random

import numpy as np

B7 = (-1, 0, 1)


def all_box(d):
    """All vectors in {0,1,6}^d = {-1,0,1}^d mod 7, shape (3^d, d)."""
    return np.array(list(itertools.product(B7, repeat=d)), dtype=np.int8) % 7


def rref_mod7(A):
    """Row-reduce integer matrix A (r x d) over F_7. Returns (R, pivots)."""
    A = np.array(A, dtype=np.int64) % 7
    rows, cols = A.shape
    piv = []
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        nz = np.nonzero(A[r:, c])[0]
        if nz.size == 0:
            continue
        i = r + int(nz[0])
        if i != r:
            A[[r, i]] = A[[i, r]]
        inv = pow(int(A[r, c]), -1, 7)
        A[r] = (A[r] * inv) % 7
        for k in range(rows):
            if k != r and A[k, c] != 0:
                A[k] = (A[k] - int(A[k, c]) * A[r]) % 7
        piv.append(c)
        r += 1
    return A[:r], piv


def quotient_map(H):
    """For H (r x d) full rank over F_7 return (R, pivots, free).

    R is RREF of H.  phi(v) = (v - sum_i v[piv_i] R[i]) restricted to free cols.
    """
    R, piv = rref_mod7(H)
    d = R.shape[1]
    free = [c for c in range(d) if c not in piv]
    return R, piv, free


def phi_vec(R, piv, free, V):
    """Apply quotient map to V (n x d) mod 7 -> (n x d-r)."""
    V = np.array(V, dtype=np.int64) % 7
    W = V.copy()
    for i, p in enumerate(piv):
        coeff = W[:, p].copy()
        if np.any(coeff):
            W = (W - coeff[:, None] * R[i][None, :]) % 7
    return W[:, free] % 7


def valid_subspace(H, d, B=None):
    """Check H has dim r and H cap B = {0} where B = {-1,0,1}^d.

    H cap B = {0} iff every nonzero h in H has some coordinate outside
    {0,1,6} mod 7.  (Required: the zero coset H must itself be a packing.)
    The quotient connection set D = phi(B) may have fewer than 3^d elements.
    """
    R, piv = rref_mod7(H)
    r = R.shape[0]
    if r != len(H):
        return False, None
    # enumerate H (7^r elements; r <= 4)
    combos = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int64)
    Hvecs = (combos @ R.astype(np.int64)) % 7
    # nonzero h in B? (B = {-1,0,1}^d -> values 0,1,6)
    inB = np.all((Hvecs == 0) | (Hvecs == 1) | (Hvecs == 6), axis=1)
    if int(inB.sum()) != 1:  # only the zero vector may lie in B
        return False, None
    _, pivs, free = quotient_map(R)
    D = phi_vec(R, pivs, free, B) if B is not None else None
    return True, (R, pivs, free, D)


def encode_rows(V, m=None):
    V = np.asarray(V, dtype=np.int64)
    if m is None:
        m = V.shape[1]
    mult = (7 ** np.arange(m, dtype=np.int64))
    return (V * mult[None, :]).sum(axis=1)


def decode_rows(E, m):
    E = np.asarray(E, dtype=np.int64)
    out = np.zeros((len(E), m), dtype=np.int64)
    for j in range(m):
        out[:, j] = (E // (7 ** j)) % 7
    return out


def random_subspace(d, r, rng, tries=10000):
    """Sample a random r-dim subspace of F_7^d, return RREF or None."""
    B = all_box(d)
    for _ in range(tries):
        H = [[int(rng.integers(0, 7)) for _ in range(d)] for _ in range(r)]
        ok, data = valid_subspace(np.array(H), d, B)
        if ok:
            return data
    return None


def cayley_offsets(D, m):
    """Encoded nonzero connection offsets in F_7^m from D (phi(B))."""
    enc = encode_rows(D, m)
    enc = np.unique(enc)
    return enc


def conflict_matrix_from_offsets(offsets_enc, n):
    """Sparse neighbor offsets (encoded) including 0; returns list/array."""
    return offsets_enc


def independent_greedy_restart(offsets_enc, m, n, rng, target=None,
                               max_restarts=200, seed_pool=None):
    """Randomized greedy independent set in Cayley graph on F_7^m.

    offsets_enc: encoded deltas (includes 0).  Two vertices x,y conflict iff
    enc(x-y) in offsets_enc.  We work with vertex encodings directly using
    additive group F_7^m via precomputed addition table (or decode).

    Returns list of selected vertex encodings.
    """
    offsets = np.asarray(offsets_enc, dtype=np.int64)
    offsets = offsets[offsets != 0]
    # Precompute D as boolean array size n for quick shifted lookup? Use encoding
    # addition in F_7^m: build add table not feasible for n large; instead decode.
    V = decode_rows(np.arange(n, dtype=np.int64), m)
    # For a candidate vertex v, conflicts with selected S iff (v - s) mod 7 in D.
    # Precompute D_set encoded for quick check via vectorised array difference.
    best = []
    for attempt in range(max_restarts):
        if seed_pool is not None:
            order = list(seed_pool[rng.randrange(len(seed_pool))])
            rest = [v for v in range(n) if v not in set(order)]
            rng.shuffle(rest)
            order = order + rest
        else:
            order = list(range(n))
            rng.shuffle(order)
        S = []
        Sarr = None
        if seed_pool is not None:
            # start with seed_pool
            pass
        for v in order:
            if not S:
                S.append(v)
                Sarr = V[v][None, :]
                continue
            # conflict check: (V[v] - Sarr) mod 7 in D?
            dv = (V[v][None, :] - Sarr) % 7
            de = encode_rows(dv, m)
            if not np.any(np.isin(de, offsets)):
                S.append(v)
                Sarr = V[np.array(S)].astype(np.int64)
            if target is not None and len(S) >= target:
                return S
        if len(S) > len(best):
            best = S
    return best
