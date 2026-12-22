#!/usr/bin/env python3
"""p94-w2: Phase94 baseline constants and helpers for n30 = n21 D7721 (+) n9 KORDER D47.

Reuses phase93 w2 frames (lib91.py): rank/RREF, D_rref, D_mitm, trie_stats,
trie_decimal, hitting_scan, decimal constants.  All searches write only under
runs/phase94/pod_e_entropy/members/c7-e-w2/.
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import lib91 as L

P = 7
U1 = L.U1
LN1U = L.LN1U

# CURRENT n21 record: rank7, n=21, D=7721, piv [0,1,2,3,4,7,11]
K21 = np.array([
    [1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 5, 0, 1, 0, 4, 3, 2],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, 0, 2, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 5, 0, 0, 4, 0, 1, 0, 0, 0, 0, 5],
    [0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 0, 0, 4, 0, 0, 5, 6, 1, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 3, 0, 0, 0],
], dtype=np.int64)

# n9 record KORDER: rank3, n=9, piv [0,2,4], D=47
K9 = np.array(L.K9, dtype=np.int64).copy()

# n30 = blockdiag(K21, K9): rank10, n=30, piv [0,1,2,3,4,7,11,21,23,25]
K30 = np.zeros((10, 30), dtype=np.int64)
K30[:7, :21] = K21
K30[7:, 21:] = K9

BASE_RPHI_N21_FLOAT = 0.9468978101681192
BASE_RPHI_N9_FLOAT = 0.4189652872167111
BASE_RPHI_N30_FLOAT = 1.3658630973848302

# Rphi n30 exact Decimal180 from brief (may carry last-digit artifacts)
BASE_RPHI_N30_DEC180 = ("1.36586309738483018688905385564319939695035564136539912194346726069727565656613875748842219103820604179044064601084690648348182145214864702427986612145687896172727852499302774112931")


def blockdiag(A, B):
    A = np.asarray(A, dtype=np.int64) % 7
    B = np.asarray(B, dtype=np.int64) % 7
    ra, na = A.shape
    rb, nb = B.shape
    out = np.zeros((ra + rb, na + nb), dtype=np.int64)
    out[:ra, :na] = A
    out[ra:, na:] = B
    return out


def n30_from_n21_n9(K21x, K9x):
    return blockdiag(K21x, K9x)


def hist_str(wt):
    return {str(int(k)): int(v) for k, v in
            zip(*np.unique(np.asarray(wt), return_counts=True))}


# ---- generic exact D by MITM for any (r, n) with n <= 30 --------------------
_TERN = {}


def tern(k):
    """Cached ternary table {-1,0,1}^k (int8)."""
    if k not in _TERN:
        _TERN[k] = L.ternary_table(k, dtype=np.int8)
    return _TERN[k]


def _encode_rows(S):
    """S (m,r) int array -> base-7 int64 keys."""
    S = np.mod(np.asarray(S, dtype=np.int64), 7)
    key = S[:, 0].copy()
    p = 7
    for i in range(1, S.shape[1]):
        key += S[:, i] * p
        p *= 7
    return key


_NEG_TAB = {}


def neg_table(r):
    if r not in _NEG_TAB:
        _NEG_TAB[r] = _build_neg(r)
    return _NEG_TAB[r]


def _build_neg(r):
    tot = 7 ** r
    out = np.zeros(tot, dtype=np.int64)
    k = np.arange(tot, dtype=np.int64)
    p = 1
    for _ in range(r):
        d = k % 7
        k //= 7
        out += ((7 - d) % 7) * p
        p *= 7
    return out


def half_keys(Kh, T=None):
    """syndrome base-7 keys for ternary rows T (m,k) against Kh (r,k)."""
    Kh = np.asarray(Kh, dtype=np.int64) % 7
    if T is None:
        T = tern(Kh.shape[1])
    S = np.rint(T.astype(np.float32) @ Kh.T.astype(np.float32)).astype(np.int16) % 7
    key = S[:, 0].astype(np.int64)
    p = 7
    for i in range(1, Kh.shape[0]):
        key += S[:, i].astype(np.int64) * p
        p *= 7
    return key


class DEngine:
    """Exact D (ternary kernel) for arbitrary r x n code via MITM with cached
    half-key arrays.  Cache key is the half matrix bytes, so single-column
    moves rebuild only the affected half."""

    def __init__(self, n, r, cache=512):
        self.n, self.r = n, r
        self.a = n // 2
        self.b = n - self.a
        self.Ta = tern(self.a)
        self.Tb = tern(self.b)
        self.cache_L = {}
        self.cache_R = {}
        self.cache = cache
        self.NEG = _build_neg(r)
        self.stats = {"evals": 0, "Lbuild": 0, "Rbuild": 0, "Lhit": 0, "Rhit": 0}

    def _getL(self, Khat):
        kb = np.ascontiguousarray(Khat % 7, dtype=np.int64).tobytes()
        e = self.cache_L.get(kb)
        if e is not None:
            self.stats["Lhit"] += 1
            return e
        keys = half_keys(Khat, self.Ta)
        order = np.argsort(keys, kind="stable")
        sk = keys[order]
        cnt = np.bincount(sk, minlength=7 ** self.r).astype(np.int32)
        starts = np.zeros(7 ** self.r, dtype=np.int32)
        starts[1:] = np.cumsum(cnt, dtype=np.int64)[:-1].astype(np.int32)
        if len(self.cache_L) >= self.cache:
            for k0 in list(self.cache_L.keys())[:max(1, self.cache // 8)]:
                del self.cache_L[k0]
        e = (order, cnt, starts)
        self.cache_L[kb] = e
        self.stats["Lbuild"] += 1
        return e

    def _getR(self, Khat):
        kb = np.ascontiguousarray(Khat % 7, dtype=np.int64).tobytes()
        e = self.cache_R.get(kb)
        if e is not None:
            self.stats["Rhit"] += 1
            return e
        keys = half_keys(Khat, self.Tb)
        nk = self.NEG[keys]
        if len(self.cache_R) >= self.cache:
            for k0 in list(self.cache_R.keys())[:max(1, self.cache // 8)]:
                del self.cache_R[k0]
        self.cache_R[kb] = nk
        self.stats["Rbuild"] += 1
        return nk

    def D_from_K(self, K):
        K = np.asarray(K, dtype=np.int64) % 7
        a = self.a
        KL, KR = K[:, :a], K[:, a:]
        orderL, cntL, startsL = self._getL(KL)
        nk = self._getR(KR)
        cR = cntL[nk]                       # number of matching left rows per right row
        sel = np.nonzero(cR > 0)[0]
        if len(sel) == 0:
            self.stats["evals"] += 1
            return np.zeros((0, self.n), dtype=np.int8), np.zeros(0, dtype=np.int16)
        counts = cR[sel].astype(np.int64)
        total = int(counts.sum())
        rep = np.repeat(sel, counts)
        cum = np.cumsum(counts) - counts
        within = np.arange(total, dtype=np.int64) - np.repeat(cum, counts)
        lpos = startsL[nk[rep]].astype(np.int64) + within
        LI = orderL[lpos]
        RI = rep
        D = np.empty((total, self.n), dtype=np.int8)
        D[:, :a] = self.Ta[LI]
        D[:, a:] = self.Tb[RI]
        wt = np.count_nonzero(D, axis=1).astype(np.int16)
        self.stats["evals"] += 1
        return D, wt


# ---- cached baseline factor data -----------------------------------------
_CACHE = {}


def baseline_data():
    if "b" not in _CACHE:
        out = {}
        for name, K in (("21", K21), ("9", K9), ("30", K30)):
            D, wt, meta = L.D_rref(K) if (K.shape[1] - K.shape[0] <= 14) else (None, None, None)
            out[name] = (K, D, wt, meta)
        _CACHE["b"] = out
    return _CACHE["b"]
