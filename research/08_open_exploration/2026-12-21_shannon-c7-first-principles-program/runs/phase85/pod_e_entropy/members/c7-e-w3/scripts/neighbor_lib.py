#!/usr/bin/env python3
"""Own helper: exact fast D for single-entry RREF edits via syndrome cosets.

For K' = K with K[i,j] replaced by v = K[i,j]+delta (delta != 0 mod 7),
and d in {0,+-1}^n (with d_j the signed integer):
    K' d = K d + delta * d_j * e_i.
Hence K' d = 0 iff
    d_j = 0  and K d = 0                      (baseline D with column j zero)
    d_j = +1 and K d = -delta e_i             (coset P_{-delta e_i})
    d_j = -1 and K d = +delta e_i             (coset P_{+delta e_i}).
The cosets are enumerated once by MITM over {0,+-1}^n and then assembled for
each neighbour; exact set equality with own_lib.mitm_D is checked in-script
on samples.  No code from other members is imported.
"""
import numpy as np


def trits_signed(m):
    """All vectors in {0,+-1}^m as int8 (row-major base-3 order), signed."""
    total = 3 ** m
    out = np.empty((total, m), dtype=np.int8)
    z = np.arange(total, dtype=np.int64)
    for j in range(m - 1, -1, -1):
        r = z % 3
        z //= 3
        out[:, j] = np.where(r == 0, -1, np.where(r == 1, 0, 1)).astype(np.int8)
    return out


def trits_mod7(m):
    """All vectors in {0,+-1}^m as int8 represented in F7 (0,1,6)."""
    return np.where(trits_signed(m) == -1, 6, trits_signed(m)).astype(np.int8)


def mitm_cosets(K, split=None, targets=None):
    """Enumerate all cube vectors d with K d = c e_i for targets (i,c).

    Returns dict (i,c) -> sorted int8 D rows (lexicographic).
    targets default = all (i,c), i in 0..r-1, c in 1..6.
    """
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    if targets is None:
        targets = [(i, c) for i in range(r) for c in range(1, 7)]
    if split is None:
        a = n // 2
        b = n - a
    else:
        a, b = split
    L = trits_signed(a)
    R = trits_signed(b)
    Lm = np.where(L == -1, 6, L).astype(np.int64)
    Rm = np.where(R == -1, 6, R).astype(np.int64)
    SL = (Lm @ K[:, :a].T) % 7
    SR = (Rm @ K[:, a:].T) % 7
    pw = np.array([7 ** (r - 1 - q) for q in range(r)], dtype=np.int64)
    rk = SR @ pw
    order = np.argsort(rk, kind="stable")
    rs = rk[order]
    out = {}
    for (i, c) in targets:
        t = np.zeros(r, dtype=np.int64)
        t[i] = c % 7
        delta = (t[None, :] - SL) % 7
        qk = delta @ pw
        lo = np.searchsorted(rs, qk, side="left")
        hi = np.searchsorted(rs, qk, side="right")
        cnt = hi - lo
        tot = int(cnt.sum())
        if tot == 0:
            out[(i, c)] = np.zeros((0, n), dtype=np.int8)
            continue
        li = np.repeat(np.arange(len(qk), dtype=np.int64), cnt)
        starts = lo[li]
        cum = np.arange(tot, dtype=np.int64) - np.repeat(np.cumsum(cnt) - cnt, cnt)
        ri = order[starts + cum]
        Dc = np.hstack([L[li], R[ri]]).astype(np.int8)
        # verify syndrome
        chk = (Dc.astype(np.int64) @ K.T) % 7
        exp = np.zeros((len(Dc), r), dtype=np.int64)
        exp[:, i] = c % 7
        assert np.array_equal(chk, exp), f"coset syndrome mismatch {(i, c)}"
        out[(i, c)] = Dc
    return out


def neighbor_D_from_cosets(K, D, i, j, v, cosets):
    """Exact D of K' = K with K[i,j] := v, assembled from cosets.

    D need not be weight-sorted.  Returns (D_new int8 rows, weights int16).
    """
    K = np.asarray(K, dtype=np.int64)
    v = int(v) % 7
    delta = (v - int(K[i, j])) % 7
    assert delta != 0
    c1 = (-delta) % 7
    c2 = delta % 7
    parts = []
    # (a) baseline D with d_j == 0
    m0 = D[:, j] == 0
    parts.append(D[m0].astype(np.int8))
    # (b) P_{c1} with d_j == +1
    P1 = cosets[(i, c1)]
    parts.append(P1[P1[:, j] == 1].astype(np.int8))
    # (c) P_{c2} with d_j == -1
    P2 = cosets[(i, c2)]
    parts.append(P2[P2[:, j] == -1].astype(np.int8))
    Dn = np.vstack(parts).astype(np.int8)
    wt = np.count_nonzero(Dn, axis=1).astype(np.int16)
    return Dn, wt
