#!/usr/bin/env python3
"""GF(7) linear-algebra helpers for linear subspace codes avoiding B={-1,0,1}^d.

Exact integer arithmetic only (numpy int64).  No floats in any certification path.
"""
from __future__ import annotations

import itertools
import numpy as np

P = 7
B_ALLOWED = np.array([0, 1, 6], dtype=np.int64)  # 6 == -1 mod 7


# ----------------------------------------------------------------------------
# basic F7 linear algebra
# ----------------------------------------------------------------------------
def rref(M):
    """Row-reduce M over F7.  Returns (R, pivot_cols)."""
    R = np.array(M, dtype=np.int64) % P
    R = R.copy()
    m, d = R.shape
    pivots = []
    r = 0
    for c in range(d):
        nz = np.nonzero(R[r:, c])[0]
        if nz.size == 0:
            continue
        pr = r + int(nz[0])
        if pr != r:
            R[[r, pr]] = R[[pr, r]]
        inv = pow(int(R[r, c]), -1, P)
        R[r] = (R[r] * inv) % P
        for i in range(m):
            if i != r and R[i, c] != 0:
                R[i] = (R[i] - R[i, c] * R[r]) % P
        pivots.append(c)
        r += 1
        if r == m:
            break
    return R, pivots


def canonical_basis(basis):
    """Return RREF row basis (sorted pivots) or None if rows dependent."""
    R, piv = rref(basis)
    # check nonzero rows == len(basis)
    if int(np.count_nonzero(R.any(axis=1))) < len(basis):
        return None, None
    ok_rows = [i for i in range(R.shape[0]) if R[i].any()]
    return R[ok_rows], piv[: len(ok_rows)]


def nullspace(A):
    """Basis (rows) of {x in F7^d : A x = 0} for A of shape (m,d)."""
    R, pivots = rref(A)
    m, d = R.shape
    piv = [c for c in pivots]
    free = [c for c in range(d) if c not in piv]
    basis = []
    for f in free:
        v = np.zeros(d, dtype=np.int64)
        v[f] = 1
        for i, pc in enumerate(piv):
            v[pc] = (-R[i, f]) % P
        basis.append(v)
    return np.array(basis, dtype=np.int64).reshape(len(free), d)


def rank_mod7(M):
    R, piv = rref(M)
    return len(piv)


# ----------------------------------------------------------------------------
# meet-in-the-middle: count pairs (x',x'') in {-1,0,1}^d with A x = 0
# ----------------------------------------------------------------------------
def _ternary_coeffs(length):
    arr = np.array(list(itertools.product((-1, 0, 1), repeat=length)), dtype=np.int64)
    return arr


def _keys_from_coeffs(coeffs, cols):
    """coeffs shape (N,L), cols shape (m,L) -> base-7 encoded sums (N,) and sums mod7."""
    sums = (coeffs @ cols.T) % P  # (N,m)
    m = cols.shape[0]
    powers = (P ** np.arange(m, dtype=np.int64))
    keys = (sums * powers[None, :]).sum(axis=1)
    return keys, sums


def mitm_zero_count(A):
    """Exact number of (x',x'') pairs with x in {-1,0,1}^d and A x = 0.

    Returns integer >= 1; equals 1 iff the only ternary zero-relation is x=0.
    A has shape (m,d).
    """
    A = np.asarray(A, dtype=np.int64) % P
    m, d = A.shape
    h = d // 2
    left = A[:, :h]
    right = A[:, h:]
    cl = _ternary_coeffs(h)
    cr = _ternary_coeffs(d - h)
    lk, _ = _keys_from_coeffs(cl, left)
    rk, _ = _keys_from_coeffs(cr, right)
    # need negative of right sums in F7^m: negate right columns instead
    nrk, _ = _keys_from_coeffs(cr, (-right) % P)
    ul, cntl = np.unique(lk, return_counts=True)
    ur, cntr = np.unique(nrk, return_counts=True)
    total = 0
    # match keys via sorted arrays
    pos = np.searchsorted(ul, ur)
    pos[pos >= len(ul)] = 0
    match = ul[pos] == ur
    total = int((cntl[pos[match]] * cntr[match]).sum())
    return total


def avoids_B(A):
    """True iff the code H=ker A (A is m x d parity check) has H cap B = {0}."""
    return mitm_zero_count(A) == 1


def enumerate_codewords(basis, chunk=1 << 19):
    """Yield chunks of all codewords c*basis mod 7 (c in F7^k), including zero."""
    basis = np.asarray(basis, dtype=np.int64) % P
    k, d = basis.shape
    N = P ** k
    for start in range(0, N, chunk):
        end = min(N, start + chunk)
        idx = np.arange(start, end, dtype=np.int64)
        digits = np.empty((end - start, k), dtype=np.int64)
        t = idx.copy()
        for j in range(k):
            digits[:, j] = t % P
            t //= P
        vecs = (digits @ basis) % P
        yield start, vecs


def in_B_mask(vecs):
    """Boolean mask: all coordinates in {0,1,6}."""
    m = np.zeros(vecs.shape[0], dtype=bool)
    for j in range(vecs.shape[1]):
        col = vecs[:, j]
        m = m | ((col == 0) | (col == 1) | (col == 6)) if j == 0 else m & ((col == 0) | (col == 1) | (col == 6))
    return m


def exact_check_basis(basis):
    """EXACT complete enumeration certificate that H=rowspan(basis) avoids B\\{0}.

    Enumerates every one of the 7^k codewords of H.
    Returns dict with ok, k, d, n_codewords, bad_nonzero (list), ternary_slack_min
    (= min over nonzero codewords of number of coordinates outside {0,1,6}).
    """
    basis = np.asarray(basis, dtype=np.int64) % P
    k, d = basis.shape
    bad = []
    min_outside = None
    n_nonzero = 0
    allowed = ((0, 1, 6),)
    for start, vecs in enumerate_codewords(basis):
        if start == 0:
            vecs = vecs[1:]  # drop zero codeword
        if vecs.shape[0] == 0:
            continue
        n_nonzero += vecs.shape[0]
        outside = np.zeros(vecs.shape[0], dtype=np.int64)
        for j in range(d):
            col = vecs[:, j]
            inside = (col == 0) | (col == 1) | (col == 6)
            outside += (~inside).astype(np.int64)
        mv = int(outside.min())
        min_outside = mv if min_outside is None else min(min_outside, mv)
        hits = np.nonzero(outside == 0)[0]
        if hits.size:
            bad.extend(vecs[hits].tolist())
    return {
        "ok": len(bad) == 0,
        "k": int(k),
        "d": int(d),
        "n_nonzero_codewords": int(n_nonzero),
        "bad_in_B_nonzero": bad[:5],
        "n_bad": len(bad),
        "min_coords_outside_B_minus1_0_1": min_outside,
    }
