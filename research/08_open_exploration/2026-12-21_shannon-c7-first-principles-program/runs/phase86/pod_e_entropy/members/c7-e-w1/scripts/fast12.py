#!/usr/bin/env python3
"""Fast exact n12 rank-4 hit/R_phi evaluator (Phase 86 w1), adapted from
the verified Phase-67/85 fast15 evaluator (exact same definitions).

  * phi_fast: closed-form two-valued-extremizer phi(C) envelope.
  * HittingMasks: 2400-bit masks for each column functional v in F7^4
    (2400 nonzero words c in F7^4; bit c-1 set iff c.v in {3,4} mod 7).
    4x12 mod-7 matrix (any basis) hits iff OR of its 12 column masks == ALL.
  * build_D_rref: exact signed kernel D for RREF key (4 x 12):
    free coordinates = 8, MITM split 4+4 (3^4 + 3^4 = 81 + 81).
  * stats_fast: sorted base-3 trie DP, one small numpy pass per level.
All arithmetic in D/hitting exact mod 7; float stats only in trie DP.
"""
from __future__ import annotations
import itertools
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

P = 7
N = 12
R = 4
u = 1.0 / (2.0 * math.cos(math.pi / 7.0))
theta = 7.0 / (1.0 + 2.0 * u)
LN1U = math.log(1.0 / u)
LN7 = math.log(7.0)
U = u

# All nonzero coefficient vectors c in F7^4 (2400 x 4)
COEFF4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int32)[1:]
assert len(COEFF4) == 7 ** 4 - 1 == 2400

POW3 = np.array([3 ** (11 - i) for i in range(12)], dtype=np.int64)
POW4 = np.array([7 ** 3, 7 ** 2, 7, 1], dtype=np.int32)


def phi_fast(C):
    """Vectorized exact two-valued-extremizer phi(C), closed-form envelope."""
    C = np.asarray(C, dtype=np.float64)
    out = np.empty(C.shape, dtype=np.float64)
    lo = C <= 1.0 / 7.0 + 1e-15
    hi = C >= 1.0 - 1e-15
    out[hi] = 0.0
    out[lo] = LN7
    mid = ~(lo | hi)
    if np.any(mid):
        Cm = C[mid]
        m = np.full(Cm.shape, 7, dtype=np.int64)
        for mm in range(6, 1, -1):
            m = np.where(Cm >= 1.0 / mm - 1e-15, mm, m)
        mf = m.astype(np.float64)
        V = np.maximum(mf * Cm - 1.0, 0.0)
        d = np.sqrt(V / (mf - 1.0))
        a = (1.0 - (mf - 1.0) * d) / mf
        a = np.clip(a, 0.0, 1.0)
        b = np.clip(a + d, 0.0, 1.0)
        ent = np.where(b > 0.0, -(mf - 1.0) * b * np.log(np.maximum(b, 1e-300)), 0.0)
        ent = ent + np.where(a > 0.0, -a * np.log(np.maximum(a, 1e-300)), 0.0)
        out[mid] = ent
    return out


def _ternary(k):
    arr = np.array(list(itertools.product((-1, 0, 1), repeat=k)), dtype=np.int8)
    mod = np.where(arr == -1, 6, arr).astype(np.int16)
    return arr, mod


TERN = {k: _ternary(k) for k in range(0, 9)}
_T4, _T4m = TERN[4]
_LUT = np.array([0, 1, 0, 0, 0, 0, -1], dtype=np.int8)

# digitwise-subtraction target table for r=4:
# TARGET4[k, c] = base7 code of (T4m[k] - digits(c)) mod 7, c in 0..7^4-1
_ALL4 = np.arange(7 ** 4, dtype=np.int32)
_DIG4 = np.empty((7 ** 4, 4), dtype=np.int16)
_tmp = _ALL4.copy()
for _i in range(3, -1, -1):
    _DIG4[:, _i] = _tmp % 7
    _tmp //= 7
TARGET4 = np.empty((len(_T4m), 7 ** 4), dtype=np.int16)
for _k in range(len(_T4m)):
    _sub = (_T4m[_k].astype(np.int16)[None, :] - _DIG4) % 7
    TARGET4[_k] = (_sub.astype(np.int32) @ POW4).astype(np.int16)
_FLAT_LEFT = np.tile(np.arange(len(_T4), dtype=np.int32), len(_T4m))
_FLAT_T = np.repeat(np.arange(len(_T4m), dtype=np.int32), len(_T4))


def build_D_rref(key, n=12):
    """Exact D for RREF key (4 x 12): MITM over the 8 free columns.

    d_{p_i} = -(sL + sR)_i mod 7 must lie in {0,1,6}; equivalently
    sR = t - sL mod 7 for an allowed correction t in {0,1,6}^4.
    """
    K = np.asarray(key, dtype=np.int16)
    r = K.shape[0]
    if r != 4 or n != 12:
        raise ValueError("build_D_rref specialized for n=12, rank=4")
    pivots = [int(np.argmax(row != 0)) for row in K]
    pivset = set(pivots)
    free = [c for c in range(n) if c not in pivset]
    nf = len(free)
    h = nf // 2
    fL, fR = free[:h], free[h:]
    TL, TLm = TERN[4]
    TR, TRm = TERN[4]
    sL = (TLm.astype(np.int32) @ K[:, fL].T.astype(np.int32)) % 7   # (81,4)
    sR = (TRm.astype(np.int32) @ K[:, fR].T.astype(np.int32)) % 7   # (81,4)
    codesL = (sL.astype(np.int32) @ POW4)
    codesR = (sR.astype(np.int32) @ POW4)
    targets = TARGET4[:, codesL].reshape(-1).astype(np.int32)
    order = np.argsort(codesR, kind='stable')
    sortedR = codesR[order]
    lo = np.searchsorted(sortedR, targets, side='left')
    lo_c = np.minimum(lo, len(sortedR) - 1)
    valid = sortedR[lo_c] == targets
    nz = np.flatnonzero(valid)
    if len(nz) == 0:
        return np.zeros((0, n), dtype=np.int8), np.zeros((0,), dtype=np.int16)
    hi = np.searchsorted(sortedR, targets[nz], side='right')
    counts = hi - lo[nz]
    total = int(counts.sum())
    li = np.repeat(_FLAT_LEFT[nz], counts)
    ti = np.repeat(_FLAT_T[nz], counts)
    starts = np.repeat(lo[nz], counts)
    cum = np.arange(total, dtype=np.int32) - np.repeat(np.cumsum(counts) - counts, counts)
    ridx = order[starts + cum]
    D = np.zeros((total, n), dtype=np.int8)
    D[:, fL] = TL[li]
    D[:, fR] = TR[ridx]
    D[:, pivots] = -_T4[ti]
    wt = (D != 0).sum(axis=1).astype(np.int16)
    return D, wt


class FastEval:
    def __init__(self, n=12):
        self.n = n

    def D_of(self, key, order=None):
        D, wt = build_D_rref(key, self.n)
        if order is not None:
            D = D[:, order]
        return D, wt

    def stats(self, D, wt, order=None, want_levels=False):
        n = self.n
        m = len(D)
        if order is not None:
            Da = D[:, order]
        else:
            Da = D
        w = U ** wt.astype(np.float64)
        Z = float(w.sum())
        W = w / Z
        cat = Da.astype(np.int32) + 1
        full = cat @ POW3.astype(np.int32)
        perm = np.argsort(full, kind='stable')
        codes = full[perm].astype(np.int64)
        rw = W[perm]
        Ea = float(W @ wt.astype(np.float64))
        target = Ea * LN1U
        C_full = float(W @ W)
        EP = np.zeros(n); EL = np.zeros(n); EC = np.zeros(n); EH = np.zeros(n)
        nodes = np.zeros(n, dtype=np.int64)
        div = np.array([3 ** (n - 1 - i) for i in range(n)], dtype=np.int64)
        for lev in range(n):
            c = codes // div[lev]
            if m > 1:
                chg = np.flatnonzero(c[1:] != c[:-1]) + 1
                starts = np.concatenate(([0], chg)).astype(np.int64)
            else:
                starts = np.array([0], dtype=np.int64)
            child_codes = c[starts]
            mc = np.add.reduceat(rw, starts)
            pc = child_codes // 3
            if len(pc) > 1:
                pchg = np.flatnonzero(pc[1:] != pc[:-1]) + 1
                pstarts = np.concatenate(([0], pchg)).astype(np.int64)
            else:
                pstarts = np.array([0], dtype=np.int64)
            pidx = np.zeros(len(pc), dtype=np.int64)
            if len(pstarts) > 1:
                pidx[pstarts[1:]] = 1
            pidx = np.cumsum(pidx)
            mp = np.add.reduceat(mc, pstarts)
            ratio = mc / mp[pidx]
            Cp = np.add.reduceat(ratio * ratio, pstarts)
            Cc = np.clip(Cp, 1.0 / 7.0, 1.0)
            EP[lev] = float(np.sum(mp * phi_fast(Cc)))
            EL[lev] = float(np.sum(mp * (-np.log(Cc))))
            EC[lev] = float(np.sum(mp * Cc))
            with np.errstate(divide='ignore', invalid='ignore'):
                EH[lev] = float(np.sum(mc * (-np.log(np.maximum(ratio, 1e-300)))))
            nodes[lev] = len(child_codes)
        res = dict(D_size=int(m), Z=Z, Ea=Ea, target=target, C_full=C_full,
                   R2=float(EL.sum() - target), R_phi=float(EP.sum() - target),
                   R_J=float(np.sum(-np.log(np.maximum(EC, 1e-300))) - target),
                   R_full=float(-math.log(C_full) - target),
                   HminusL=float(EH.sum() - target))
        if want_levels:
            res.update(EC=EC.tolist(), EL=EL.tolist(), EP=EP.tolist(), EH=EH.tolist(),
                       nodes=nodes.tolist())
        return res

    def eval_key(self, key, order=None, want_levels=False):
        D, wt = build_D_rref(key, self.n)
        return self.stats(D, wt, order=order, want_levels=want_levels)


class HittingMasks:
    """Precomputed 2400-bit masks for each column functional v in F7^4.

    Bit (c-1) is set iff c.v in {3,4} mod 7 for c = COEFF4[c-1].
    Hitting check for rank-4 matrix K: OR masks of its columns == ALL bits.
    """
    def __init__(self):
        nbits = len(COEFF4)
        self.nbits = nbits
        self.ALL = (1 << nbits) - 1
        self.masks = [0] * (7 ** 4)
        C = COEFF4.astype(np.int32)
        chunk = 256
        for base in range(0, 7 ** 4, chunk):
            vs = np.arange(base, min(base + chunk, 7 ** 4), dtype=np.int32)
            V = np.empty((len(vs), 4), dtype=np.int32)
            tmp = vs.copy()
            for i in range(4):
                V[:, i] = tmp % 7
                tmp //= 7
            vals = (C @ V.T) % 7
            hit = (vals == 3) | (vals == 4)
            packed = np.packbits(hit, axis=0, bitorder='little')
            for j in range(len(vs)):
                self.masks[int(vs[j])] = int.from_bytes(packed[:, j].tobytes(), 'little')

    def bad_count(self, K):
        K = np.asarray(K, dtype=np.int64) % 7
        union = 0
        for j in range(K.shape[1]):
            v = 0
            p = 1
            for i in range(4):
                v += int(K[i, j]) * p
                p *= 7
            union |= self.masks[v]
        return self.nbits - union.bit_count()

    def is_hitting(self, K):
        return self.bad_count(K) == 0


if __name__ == '__main__':
    import time
    K12 = [
        [1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
        [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
        [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
        [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0],
    ]
    key = tuple(tuple(r) for r in K12)
    t = time.time()
    D, wt = build_D_rref(key, 12)
    print("build_D_rref ms", (time.time() - t) * 1000, "D", len(D))
    print("weight hist", {int(i): int(c) for i, c in enumerate(np.bincount(wt.astype(int))) if c})
    fe = FastEval()
    t = time.time()
    for _ in range(1000):
        r = fe.eval_key(key)
    print("eval_key ms", (time.time() - t))
    print("fast", {k: r[k] for k in ('R_phi', 'R2', 'R_J', 'R_full', 'HminusL', 'D_size', 'Ea', 'target', 'C_full', 'Z')})
    t = time.time()
    hm = HittingMasks()
    print("HittingMasks build s", time.time() - t)
    print("hm bad", hm.bad_count(key))
    t = time.time()
    for _ in range(10000):
        hm.bad_count(key)
    print("hm check 10k s", time.time() - t)
