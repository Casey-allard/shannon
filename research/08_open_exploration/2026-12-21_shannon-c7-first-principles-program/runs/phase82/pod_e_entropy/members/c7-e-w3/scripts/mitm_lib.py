#!/usr/bin/env python3
"""Independent vectorized MITM for D = K^perp cap {0,+-1}^n (Phase 72 w3).

Uses vectorized base-3 trit tables (neighbor_lib.trits_signed), not
own_lib._trit_table/itertools, so it is a second implementation.
"""
import numpy as np
from neighbor_lib import trits_signed


def mitm_D_fast(K, split=None):
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    a = n // 2 if split is None else split[0]
    b = n - a
    L = trits_signed(a)
    R = trits_signed(b)
    Lm = np.where(L == -1, 6, L).astype(np.int64)
    Rm = np.where(R == -1, 6, R).astype(np.int64)
    SL = (Lm @ K[:, :a].T) % 7
    SR = (Rm @ K[:, a:].T) % 7
    pw = np.array([7 ** (r - 1 - q) for q in range(r)], dtype=np.int64)
    lkey = ((-SL) % 7) @ pw
    rkey = SR @ pw
    order = np.argsort(rkey, kind="stable")
    rs = rkey[order]
    lo = np.searchsorted(rs, lkey, side="left")
    hi = np.searchsorted(rs, lkey, side="right")
    counts = hi - lo
    total = int(counts.sum())
    if total == 0:
        return np.zeros((0, n), dtype=np.int8), np.zeros((0,), dtype=np.int16)
    li = np.repeat(np.arange(len(lkey), dtype=np.int64), counts)
    starts = lo[li]
    cum = np.arange(total, dtype=np.int64) - np.repeat(np.cumsum(counts) - counts, counts)
    ri = order[starts + cum]
    D = np.hstack([L[li], R[ri]]).astype(np.int8)
    chk = (D.astype(np.int64) @ K.T) % 7
    assert not np.any(chk), "fast MITM row not in kernel"
    wt = np.count_nonzero(D, axis=1).astype(np.int16)
    # sort lexicographically by base-3 code (values -1,0,1 -> 0,1,2)
    code = np.zeros(total, dtype=np.int64)
    for j in range(n):
        code = code * 3 + (D[:, j].astype(np.int64) + 1)
    o = np.argsort(code, kind="stable")
    return D[o], wt[o]


def cartesian_D(D1, D2):
    """All concatenations (d1,d2); rows int8, shape (m1*m2, n1+n2)."""
    m1, n1 = D1.shape
    m2, n2 = D2.shape
    A = np.repeat(D1.astype(np.int8), m2, axis=0)
    B = np.tile(D2.astype(np.int8), (m1, 1))
    D = np.hstack([A, B])
    wt = np.count_nonzero(D, axis=1).astype(np.int16)
    return D, wt


def set_equal_rows(A, B):
    if A.shape != B.shape:
        return False
    sa = set(map(tuple, A.astype(np.int8).tolist()))
    sb = set(map(tuple, B.astype(np.int8).tolist()))
    return sa == sb and len(sa) == A.shape[0]
