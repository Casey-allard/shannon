#!/usr/bin/env python3
"""Bitset / numpy toolkit for independent-set search in Z_7^5 (C_7^{boxtimes 5})."""
from __future__ import annotations

import numpy as np

P = 7
D = 5
N = P ** D          # 16807 vertices
W = (P ** np.arange(D, dtype=np.int64))
WU = (P ** np.arange(D, dtype=np.int64))  # same as W

# digits of every vertex index
_DIG = np.zeros((N, D), dtype=np.int16)
_t = np.arange(N, dtype=np.int64)
for _j in range(D):
    _DIG[:, _j] = _t % P
    _t //= P

# all offsets of the conflict box B = {-1,0,1}^5 (243), as digit vectors and encoded
_B_DIG = np.array(np.meshgrid(*([[-1, 0, 1]] * D), indexing="ij")).reshape(D, -1).T.astype(np.int16)  # (243,5)
B_ENC = ((_B_DIG % P).astype(np.int64) @ W).astype(np.int64)  # encoded offsets
NB = B_ENC.size

# CNI[v] = closed-neighborhood vertex indices of v (243 int16), shape (N,243)
# v + b mod 7 per coordinate (built in chunks to bound peak memory)
CNI = np.empty((N, NB), dtype=np.uint16)
_ch = 1024
for _s in range(0, N, _ch):
    _e = min(N, _s + _ch)
    _tmp = ((_DIG[_s:_e, None, :].astype(np.int16) + _B_DIG[None, :, :]) % P)
    CNI[_s:_e] = (_tmp.astype(np.int64) @ W).astype(np.uint16)

ALL = (1 << N) - 1


def bitset_from_indices(idx):
    x = 0
    for i in idx:
        x |= 1 << int(i)
    return x


def indices_from_bitset(x):
    out = []
    while x:
        lsb = x & -x
        out.append(lsb.bit_length() - 1)
        x ^= lsb
    return out


def bits_to_np(x):
    """Extract set-bit indices of a Python int to int64 numpy array (fast enough)."""
    out = []
    while x:
        lsb = x & -x
        out.append(lsb.bit_length() - 1)
        x ^= lsb
    return np.array(out, dtype=np.int64)


def build_cnb():
    """`CNB[v]` = Python int bitset of closed neighborhood of v (243 bits set)."""
    # build byte arrays row-wise
    rows = np.zeros((N, (N + 7) // 8), dtype=np.uint8)
    rowidx = np.repeat(np.arange(N, dtype=np.int64), NB)
    pos = CNI.astype(np.int64).ravel()
    np.bitwise_or.at(rows, (rowidx, pos >> 3), (1 << (pos & 7)).astype(np.uint8))
    return [int.from_bytes(rows[v].tobytes(), "little") for v in range(N)]


CNB = None


def get_cnb():
    global CNB
    if CNB is None:
        CNB = build_cnb()
    return CNB


def free_mask(S, cnb=None):
    """Vertices with no conflict with any point of S (S independent)."""
    cnb = cnb or get_cnb()
    A = ALL
    x = S
    while x:
        lsb = x & -x
        A &= ~cnb[lsb.bit_length() - 1]
        x ^= lsb
    return A


def select_bit(x, r, rng):
    """Select the r-th set bit of x (r in [0, bit_count))."""
    while r > 0:
        x &= x - 1
        r -= 1
    return (x & -x).bit_length() - 1


def greedy_fill(A, S, rng, mode="random", cnb=None):
    """Fill available set A greedily (random order or min-residual-conflicts)."""
    cnb = cnb or get_cnb()
    added = 0
    if mode == "random":
        while A:
            c = A.bit_count()
            r = int(rng.integers(c))
            v = select_bit(A, r, rng)
            S |= 1 << v
            A &= ~cnb[v]
            added += 1
    elif mode == "minconf":
        # choose vertex whose closed neighborhood covers fewest still-available vertices
        while A:
            idx = indices_from_bitset(A) if A.bit_count() <= 512 else None
            if idx is None:
                # take a random sample of 512 available vertices for speed
                idx = []
                x = A
                tot = A.bit_count()
                for _ in range(512):
                    r = int(rng.integers(tot))
                    idx.append(select_bit(x, r, rng))
            best = None
            bestscore = None
            for v in idx:
                sc = (cnb[v] & A).bit_count()
                if bestscore is None or sc < bestscore:
                    bestscore = sc
                    best = v
            S |= 1 << best
            A &= ~cnb[best]
            added += 1
    else:
        raise ValueError(mode)
    return S, added


def load_seed(path=None):
    import os
    if path is None:
        base = os.path.dirname(os.path.abspath(__file__))
        path = os.path.normpath(os.path.join(base, "../../../../../seeds/d5_M367.txt"))
    Pts = np.loadtxt(path, dtype=np.int64)
    if Pts.ndim == 1:
        Pts = Pts.reshape(1, -1)
    return Pts


def pts_to_bitset(Pts):
    idx = (Pts.astype(np.int64) @ W).astype(np.int64)
    return bitset_from_indices(idx)


def bitset_to_pts(S):
    idx = bits_to_np(S)
    out = np.empty((idx.size, D), dtype=np.int64)
    t = idx.copy()
    for j in range(D):
        out[:, j] = t % P
        t //= P
    return out


def conflict_counts(S):
    """cnt[v] = number of points of S in closed neighborhood of v (includes v itself)."""
    cnt = np.zeros(N, dtype=np.int16)
    idx = bits_to_np(S)
    if idx.size == 0:
        return cnt
    nbrs = CNI[idx].astype(np.int64)
    np.add.at(cnt, nbrs.ravel(), 1)
    return cnt


def check_independent(Pts, d=5):
    """Exact pairwise zero-conflict check (vectorized cyclic Chebyshev)."""
    A = np.asarray(Pts, dtype=np.int64)
    n = len(A)
    if len(np.unique(A, axis=0)) != n:
        return False, "duplicate"
    for i in range(n - 1):
        diff = np.abs(A[i + 1:] - A[i])
        cyc = np.minimum(diff, 7 - diff)
        bad = np.nonzero((cyc <= 1).all(axis=1))[0]
        if bad.size:
            return False, f"conflict {i},{i+1+int(bad[0])}"
    return True, "ok"
