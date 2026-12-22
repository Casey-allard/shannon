#!/usr/bin/env python3
"""Exact n15 rank-5 hitting / R_phi evaluator (Phase 65, c7-e-w1).

Reuses the exact definitions of Phase 51/63 (phi_collision.phi, trie21.trie_eval):
  u = 1/(2 cos(pi/7)), theta = 7/(1+2u)
  D = { d in {-1,0,1}^n : d K^T = 0 mod 7 }   (signed offsets, weight u^{|d|})
  hitting: every nonzero c in F7^5 has some coordinate of cK in {3,4}
  R_phi = sum_{i=1}^n E[ phi(C_i) ] - Ea*ln(1/u),  C_i = collision prob of d_i | d_{<i}
  R2    = sum_i E[-ln C_i] - target
  R_J   = sum_i -ln E[C_i] - target
  R_full= -ln( sum_d q_d^2 ) - target

D is built by exact meet-in-the-middle over 3^7 + 3^8 signed offsets, joined on
syndromes in F7^5.  All arithmetic in D construction is integer modulo 7.
Stats reproduce trie21.trie_eval to float round-off (validated in verify_baseline.py).
"""
import itertools
import math
import sys
import os
from pathlib import Path

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from phi_collision import phi as phi_scalar

P = 7
u = 1.0 / (2.0 * math.cos(math.pi / 7.0))
theta = 7.0 / (1.0 + 2.0 * u)
ln1u = math.log(1.0 / u)

# All nonzero coefficient vectors c in F7^5 (16806 x 5)
COEFF5 = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int32)[1:]
assert len(COEFF5) == 7 ** 5 - 1 == 16806

# ---------------------------------------------------------------------------
# vectorized phi(C)
# ---------------------------------------------------------------------------
def phi_np(C):
    """Vectorized exact two-valued-extremizer phi(C), matching phi_collision.phi.

    phi(C) = min over m=1..7 supports, k atoms at b, m-k at a, of entropy.
    """
    C = np.asarray(C, dtype=np.float64)
    best = np.full(C.shape, np.inf)
    # C >= 1 -> 0 ; C <= 1/7 -> ln 7
    best = np.where(C >= 1.0 - 1e-15, 0.0, best)
    best = np.where(C <= 1.0 / 7.0 + 1e-15, math.log(7.0), best)
    mid = (C > 1.0 / 7.0 + 1e-15) & (C < 1.0 - 1e-15)
    if np.any(mid):
        Cm = C[mid]
        bm = np.full(Cm.shape, np.inf)
        for m in range(1, 8):
            if m == 1:
                bm = np.minimum(bm, np.where(np.abs(Cm - 1.0) < 1e-12, 0.0, np.inf))
                continue
            for k in range(1, m):
                l = m - k
                val = m * Cm - 1.0
                okv = val >= -1e-14
                valc = np.where(okv, np.maximum(val, 0.0), 0.0)
                d = np.sqrt(valc / (k * l))
                a = (1.0 - k * d) / m
                b = a + d
                ok = okv & (a >= -1e-12) & (b > 0.0)
                aa = np.maximum(a, 0.0)
                ent = np.zeros(Cm.shape)
                if np.any(ok):
                    bb = b[ok]
                    aaa = aa[ok]
                    e = -k * bb * np.log(bb)
                    with np.errstate(divide='ignore', invalid='ignore'):
                        e = e - l * np.where(aaa > 0.0, aaa * np.log(aaa), 0.0)
                    ent[ok] = e
                bm = np.minimum(bm, np.where(ok, ent, np.inf))
            # all-equal support m: C=1/m handled by V=0 formula above (a=b=1/m)
        best[mid] = bm
    # safety fallback for any nan/inf inside the interior (should not happen)
    bad = ~np.isfinite(best)
    if np.any(bad):
        best[bad] = -np.log(np.maximum(C[bad], 1e-300))
    return best


# ---------------------------------------------------------------------------
# linear algebra over F7
# ---------------------------------------------------------------------------
def rref_mod7(rows, n=None, nrows_out=None):
    """Return canonical RREF rows (list of lists) of span(rows) over F7."""
    if n is None:
        n = len(rows[0])
    A = [[int(x) % 7 for x in r] for r in rows]
    # drop zero rows
    A = [r for r in A if any(r)]
    rank = 0
    for c in range(n):
        piv = None
        for i in range(rank, len(A)):
            if A[i][c]:
                piv = i
                break
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = pow(A[rank][c], 5, 7)
        A[rank] = [(x * inv) % 7 for x in A[rank]]
        for i in range(len(A)):
            if i != rank and A[i][c]:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[rank][j]) % 7 for j in range(n)]
        rank += 1
        if rank == len(A):
            break
    return A[:rank]


def rref_key(K, n=15, r=5):
    """Canonical key of row space; None if rank != r."""
    R = rref_mod7(K, n)
    if len(R) != r:
        return None
    return tuple(tuple(int(x) for x in row) for row in R)


def rank_mod7(K):
    return len(rref_mod7(K, len(K[0])))


def bad_count(K):
    """Number of nonzero codewords cK (c in F7^5) with no coordinate in {3,4}."""
    A = np.asarray(K, dtype=np.int32)
    V = (COEFF5 @ A) % 7
    hit = np.any((V == 3) | (V == 4), axis=1)
    return int(np.sum(~hit))


def is_hitting(K):
    return bad_count(K) == 0


# ---------------------------------------------------------------------------
# meet-in-the-middle D construction
# ---------------------------------------------------------------------------
class _MITMData:
    __slots__ = ('split', 'left_raw', 'right_raw', 'left_mod', 'right_mod',
                 'left_abs', 'right_abs')

    def __init__(self, n, split):
        a, b = split
        assert a + b == n
        left = np.array(list(itertools.product((-1, 0, 1), repeat=a)), dtype=np.int8)
        right = np.array(list(itertools.product((-1, 0, 1), repeat=b)), dtype=np.int8)
        self.split = split
        self.left_raw = left
        self.right_raw = right
        self.left_mod = np.where(left == -1, 6, left).astype(np.int16)
        self.right_mod = np.where(right == -1, 6, right).astype(np.int16)
        self.left_abs = np.abs(left).sum(axis=1).astype(np.int16)
        self.right_abs = np.abs(right).sum(axis=1).astype(np.int16)


_MITM_CACHE = {}


def _mitm_data(n, split):
    key = (n, split)
    d = _MITM_CACHE.get(key)
    if d is None:
        d = _MITMData(n, split)
        _MITM_CACHE[key] = d
    return d


def _encode_base7(S, powers):
    """S: (m,5) int array of digits 0..6 -> (m,) int32 code."""
    return (S.astype(np.int32) @ powers).astype(np.int32)


def build_D_fast(K, n=15, split=(7, 8), return_weights=False):
    """Exact D = {d in {-1,0,1}^n : d K^T = 0 mod 7}.

    K: 5 x n integer rows (must be rank 5 over F7, not necessarily RREF).
    Returns D int8 (m x n) and weights int16 (m,).
    """
    a, b = split
    md = _mitm_data(n, split)
    Km = np.asarray(K, dtype=np.int16) % 7
    KL = Km[:, :a]
    KR = Km[:, a:]
    # syndromes: 0..6 digits in F7^5
    SL = (md.left_mod @ KL.T) % 7
    SR = (md.right_mod @ KR.T) % 7
    pows = np.array([7 ** 4, 7 ** 3, 7 ** 2, 7, 1], dtype=np.int32)
    lcode = _encode_base7((-SL) % 7, pows)
    rcode = _encode_base7(SR, pows)
    order = np.argsort(rcode, kind='stable')
    sorted_rc = rcode[order]
    lo = np.searchsorted(sorted_rc, lcode, side='left')
    hi = np.searchsorted(sorted_rc, lcode, side='right')
    counts = hi - lo
    total = int(counts.sum())
    if total == 0:
        D = np.zeros((0, n), dtype=np.int8)
        wt = np.zeros((0,), dtype=np.int16)
        return (D, wt, np.zeros((0,), dtype=np.float64)) if return_weights else (D, wt)
    li = np.repeat(np.arange(len(lcode), dtype=np.int32), counts)
    # gather right indices for each match
    starts = lo[li]
    cum = np.arange(total, dtype=np.int32) - np.repeat(np.cumsum(counts) - counts, counts)
    ridx = order[starts + cum]
    Dl = md.left_raw[li]
    Dr = md.right_raw[ridx]
    D = np.hstack([Dl, Dr]).astype(np.int8)
    wt = (md.left_abs[li] + md.right_abs[ridx]).astype(np.int16)
    if return_weights:
        w = (u ** wt.astype(np.float64)).astype(np.float64)
        return D, wt, w
    return D, wt


# ---------------------------------------------------------------------------
# exact stats from D (vectorized group DP, same numbers as trie21.trie_eval)
# ---------------------------------------------------------------------------
def stats_from_D(D, wt, n=15, order=None, weights=None, want_levels=False):
    """Exact Rphi/R2/RJ/Rfull/HminusL from D and Hamming weights.

    order: array of column indices in evaluation order (default identity).
    """
    m = len(D)
    if weights is None:
        w = u ** np.asarray(wt, dtype=np.float64)
    else:
        w = np.asarray(weights, dtype=np.float64)
    Z = float(w.sum())
    if m == 0 or Z <= 0:
        raise ValueError('empty D')
    roww = w / Z
    target = float(roww @ np.asarray(wt, dtype=np.float64)) * ln1u
    C_full = float(roww @ roww)
    if order is None:
        Da = D
    else:
        Da = D[:, order]
    # category 0,1,2 for -1,0,1
    gidx = np.zeros(m, dtype=np.int32)
    mass = np.array([1.0], dtype=np.float64)
    EC = np.zeros(n)
    EL = np.zeros(n)
    EP = np.zeros(n)
    EH = np.zeros(n)
    nodes = np.zeros(n, dtype=np.int64)
    for lev in range(n):
        digit = Da[:, lev]
        cat = digit.astype(np.int32) + 1     # -1->0, 0->1, 1->2
        key = gidx * 3 + cat
        uk, inv = np.unique(key, return_inverse=True)
        mc = np.bincount(inv, weights=roww, minlength=len(uk)).astype(np.float64)
        parent = (uk // 3).astype(np.int32)
        mp = mass[parent]
        ratio = mc / mp
        Cp = np.bincount(parent, weights=ratio * ratio, minlength=len(mass)).astype(np.float64)
        C = np.clip(Cp, 1.0 / 7.0, 1.0)
        phs = phi_np(C)
        EP[lev] = float(np.sum(mass * phs))
        EL[lev] = float(np.sum(mass * (-np.log(C))))
        EC[lev] = float(np.sum(mass * C))
        EH[lev] = float(np.sum(mc * (-np.log(ratio))))
        nodes[lev] = len(uk)
        gidx = inv.astype(np.int32)
        mass = mc
    R2 = float(EL.sum() - target)
    Rphi = float(EP.sum() - target)
    RJ = float(np.sum(-np.log(EC)) - target)
    Rfull = float(-math.log(C_full) - target)
    HL = float(EH.sum() - target)
    res = dict(D_size=int(m), Z=Z, Ea=float(roww @ np.asarray(wt, dtype=np.float64)),
               target=target, C_full=C_full, R2=R2, R_phi=Rphi, R_J=RJ, R_full=Rfull,
               HminusL=HL)
    if want_levels:
        res.update(EC=EC.tolist(), EL=EL.tolist(), EP=EP.tolist(), EH=EH.tolist(),
                   nodes=nodes.tolist())
    return res


# ---------------------------------------------------------------------------
# high level evaluator with caching
# ---------------------------------------------------------------------------
class Evaluator:
    def __init__(self, n=15, split=(7, 8), phi_cache=True):
        self.n = n
        self.split = split
        self.cache = {}

    def eval_key(self, key, order=None, want_levels=False):
        """key: tuple of RREF rows (5 x 15). Returns metrics for given order."""
        K = np.asarray(key, dtype=np.int16)
        D, wt, w = build_D_fast(K, self.n, self.split, return_weights=True)
        return stats_from_D(D, wt, self.n, order=order, weights=w, want_levels=want_levels)

    def eval_K(self, K, order=None, want_levels=False):
        key = rref_key(K, self.n, 5)
        if key is None:
            return None
        return self.eval_key(key, order=order, want_levels=want_levels)

    def D_of(self, key):
        """(D, wt, w) for a canonical key."""
        K = np.asarray(key, dtype=np.int16)
        return build_D_fast(K, self.n, self.split, return_weights=True)


if __name__ == '__main__':
    K0 = [[1,0,0,0,2,2,0,0,0,3,0,0,0,0,0],
          [0,1,0,0,0,0,2,5,4,0,0,4,0,0,0],
          [0,0,1,0,0,0,4,0,5,0,0,0,0,0,0],
          [0,0,0,1,0,4,6,5,6,0,2,0,0,0,0],
          [0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]
    import time
    t0 = time.time()
    key = rref_key(K0, 15, 5)
    print('key==K0', key == tuple(tuple(r) for r in K0), 'bad', bad_count(K0))
    ev = Evaluator()
    for trial in range(3):
        t = time.time()
        r = ev.eval_key(key, want_levels=True)
        print('eval', trial, round(time.time() - t, 4), {k: r[k] for k in ['D_size', 'R2', 'R_phi', 'R_J', 'R_full', 'HminusL']})
    print('total', round(time.time() - t0, 3))
