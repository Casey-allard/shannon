"""n15_fast.py -- fast exact evaluator for rank-5 hitting subspaces K <= F_7^15.

Used by worker role 'factor15': any factor better than the current record is
lifted to n18 via K18 = block_diag(K15, L), L=(1,2,3), which is hitting and has
R_phi(n18) = R_phi(K15) + R_phi(L) (+/- float roundoff).  Uses n18_lib's
vectorized exact phi7 and stats_from_D (n=15); D built by 7+8 MITM."""
import itertools
import math
import numpy as np

import n18_lib as L18

P = 7
N15 = 15
R15 = 5
U1 = L18.U1

_D7 = np.array(list(itertools.product((0, 1, 6), repeat=7)), dtype=np.int8)
_W7 = (_D7 != 0).sum(axis=1).astype(np.int8)
_D7f = _D7.astype(np.float32)
_D8 = np.array(list(itertools.product((0, 1, 6), repeat=8)), dtype=np.int8)
_W8 = (_D8 != 0).sum(axis=1).astype(np.int8)
_D8f = _D8.astype(np.float32)
_POW5 = (7 ** np.arange(4, -1, -1)).astype(np.int32)

_CO15 = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int8)
_CO15 = _CO15[np.any(_CO15 != 0, axis=1)]
_CO15f = _CO15.astype(np.float32)

_CACHE = {}


def rref15(K):
    return L18.rref_mod7(K)


def hitting_bad15(K):
    """Brute count nonzero a in F_7^5 with no coordinate of aK in {3,4}."""
    Kf = np.asarray(K, dtype=np.float32) % 7
    idx = None
    for a, b in ((0, 5), (5, 10), (10, 15)):
        if idx is None:
            V = (_CO15f @ Kf[:, a:b]).astype(np.int32) % 7
        else:
            V = (_CO15f[idx] @ Kf[:, a:b]).astype(np.int32) % 7
        keep = ~np.any((V == 3) | (V == 4), axis=1)
        idx = np.flatnonzero(keep) if idx is None else idx[keep]
        if len(idx) == 0:
            return 0
    return int(len(idx))


def buildD15(K):
    """Exact signed kernel D(K) by 7+8 MITM; returns (D int8 (m,15) values 0,1,6, wt int8)."""
    R = np.asarray(K, dtype=np.float32) % 7
    K1 = R[:, :7]
    K2 = R[:, 7:]
    synL = (_D7f @ K1.T).astype(np.int32) % 7
    keyL = (synL * _POW5).sum(axis=1)
    synR = (_D8f @ K2.T).astype(np.int32) % 7
    negR = (7 - synR) % 7
    keyR = (negR * _POW5).sum(axis=1)
    orderL = np.argsort(keyL, kind='stable')
    orderR = np.argsort(keyR, kind='stable')
    ksL = keyL[orderL]
    ksR = keyR[orderR]
    common = np.intersect1d(ksL, ksR, assume_unique=False)
    if len(common) == 0:
        return np.zeros((0, N15), dtype=np.int8), np.zeros(0, dtype=np.int8)
    li0 = np.searchsorted(ksL, common, 'left')
    li1 = np.searchsorted(ksL, common, 'right')
    ri0 = np.searchsorted(ksR, common, 'left')
    ri1 = np.searchsorted(ksR, common, 'right')
    na = (li1 - li0).astype(np.int64)
    nb = (ri1 - ri0).astype(np.int64)
    counts = na * nb
    total = int(counts.sum())
    grp = np.repeat(np.arange(len(common)), counts)
    starts = np.cumsum(counts) - counts
    pos = np.arange(total, dtype=np.int64) - np.repeat(starts, counts)
    nb_g = nb[grp]
    a_off = pos // nb_g
    b_off = pos % nb_g
    Aidx = orderL[li0[grp] + a_off]
    Bidx = orderR[ri0[grp] + b_off]
    D = np.hstack([_D7[Aidx], _D8[Bidx]])
    wt = (_W7[Aidx].astype(np.int16) + _W8[Bidx].astype(np.int16)).astype(np.int8)
    return D, wt


def lift18(K15, L=None):
    """block_diag(K15, L) in F_7^18 (L default [1,2,3])."""
    if L is None:
        L = np.array([[1, 2, 3]], dtype=np.int64)
    K15 = np.asarray(K15, dtype=np.int64) % 7
    r, n = K15.shape
    rl = L.shape[0]
    K = np.zeros((r + rl, n + 3), dtype=np.int64)
    K[:r, :n] = K15
    K[r:, n:] = L
    return K


def evaluate15(K, use_cache=True, check_hitting=True):
    """Exact factor evaluation (rank5 5x15); cache by RREF bytes."""
    rr = L18.rref_mod7(K)
    if rr is None:
        return None
    R, piv = rr
    key = R.astype(np.uint8).tobytes()
    if use_cache and key in _CACHE:
        return _CACHE[key]
    bad = hitting_bad15(R) if check_hitting else None
    if check_hitting and bad != 0:
        return None
    D, wt = buildD15(R)
    st = L18.stats_from_D(D, wt, n=15)
    rec = {'K': R, 'pivots': list(piv), 'rank': R15, 'hit_bad': bad}
    rec.update(st)
    if use_cache:
        _CACHE[key] = rec
    return rec
