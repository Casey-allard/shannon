#!/usr/bin/env python3
"""Fast exact n15 rank-5 hit/R_phi evaluator (Phase 67 w1).

Reuses exact definitions of phase65 n15eval.py, with three speedups:
  * phi_fast: closed-form lower envelope (proved numerically: optimum is
    (m,k)=(m,m-1) for C in [1/m, 1/(m-1)]; validated against phi_np).
  * build_D_rref: exact signed kernel D by MITM over the 10 free coordinates
    of the RREF (5+5 split: 3^5 + 3^5) using the identity pivot block.
  * stats_fast: sorted base-3 trie DP, ~1 numpy pass per level.
  * HittingMasks: precomputed 16806-bit masks for each of 7^5 column functionals,
    so hitting(bad==0) is 15 big-int ORs (~microseconds).
All exact arithmetic mod 7; float stats agree with n15eval to ~1e-13.
"""
import itertools
import math
import sys
import os
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n15eval as E

U = E.u
LN1U = E.ln1u
LN7 = math.log(7.0)
POW3 = np.array([3 ** (14 - i) for i in range(15)], dtype=np.int64)
COEFF5 = E.COEFF5.astype(np.int16)


def phi_fast(C):
    """Vectorized exact two-valued-extremizer phi(C), closed form envelope."""
    C = np.asarray(C, dtype=np.float64)
    out = np.empty(C.shape, dtype=np.float64)
    lo = C <= 1.0 / 7.0 + 1e-15
    hi = C >= 1.0 - 1e-15
    out[hi] = 0.0
    out[lo] = LN7
    mid = ~(lo | hi)
    if np.any(mid):
        Cm = C[mid]
        # m = ceil(1/C), clamped to [2,7]; robust interval selection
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


# ternary enumeration for free halves
def _ternary(k):
    arr = np.array(list(itertools.product((-1, 0, 1), repeat=k)), dtype=np.int8)
    mod = np.where(arr == -1, 6, arr).astype(np.int16)
    return arr, mod


_TERN = {k: _ternary(k) for k in range(0, 11)}
_POW7_5 = np.array([7 ** 4, 7 ** 3, 7 ** 2, 7, 1], dtype=np.int32)
_LUT = np.array([0, 1, 0, 0, 0, 0, -1], dtype=np.int8)  # mod value -> signed


# Precomputed digitwise-subtraction target table for r=5:
#   TARGET5[k, c] = base7 code of digitwise (TV[k] - digits(c)) mod 7
# TV[k] ranges over {0,6,1}^5 (all allowed signed-pivot correction vectors).
_POW5 = np.array([7 ** 4, 7 ** 3, 7 ** 2, 7, 1], dtype=np.int32)
_T5, _T5m = _TERN[5]
_ALL5 = np.arange(7 ** 5, dtype=np.int32)
_DIG5 = np.empty((7 ** 5, 5), dtype=np.int16)
_tmp = _ALL5.copy()
for _i in range(4, -1, -1):
    _DIG5[:, _i] = _tmp % 7
    _tmp //= 7
TARGET5 = np.empty((len(_T5m), 7 ** 5), dtype=np.int16)
for _k in range(len(_T5m)):
    _sub = (_T5m[_k].astype(np.int16)[None, :] - _DIG5) % 7
    TARGET5[_k] = (_sub.astype(np.int32) @ _POW5).astype(np.int16)
_FLAT_LEFT = np.tile(np.arange(len(_T5), dtype=np.int32), len(_T5m))
_FLAT_T = np.repeat(np.arange(len(_T5m), dtype=np.int32), len(_T5))


def build_D_rref(key, n=15):
    """Exact D for RREF key (5 x 15): MITM over the 10 free columns.

    d_{p_i} = -(sL + sR)_i mod 7 must lie in {0,1,6}; equivalently
    sR = t - sL mod 7 for an allowed correction t in {0,1,6}^5.
    """
    K = np.asarray(key, dtype=np.int16)
    r = K.shape[0]
    pivots = [int(np.argmax(row != 0)) for row in K]
    pivset = set(pivots)
    free = [c for c in range(n) if c not in pivset]
    nf = len(free)
    h = nf // 2
    fL, fR = free[:h], free[h:]
    if r != 5 or n != 15:
        raise ValueError("build_D_rref specialized for n=15, rank=5")
    TL, TLm = _TERN[5]
    TR, TRm = _TERN[5]
    sL = (TLm.astype(np.int32) @ K[:, fL].T.astype(np.int32)) % 7   # (243,5)
    sR = (TRm.astype(np.int32) @ K[:, fR].T.astype(np.int32)) % 7   # (243,5)
    codesL = (sL.astype(np.int32) @ _POW5)
    codesR = (sR.astype(np.int32) @ _POW5)
    targets = TARGET5[:, codesL].reshape(-1).astype(np.int32)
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
    D[:, pivots] = -_T5[ti]
    wt = (D != 0).sum(axis=1).astype(np.int16)
    return D, wt


class FastEval:
    def __init__(self, n=15):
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
        # base-3 full code, first coordinate most significant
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
    """Precomputed 16806-bit masks for each column functional v in F7^5.

    Bit (c-1) is set iff c.v in {3,4} mod 7 for c = COEFF5[c-1].
    Hitting check for rank-5 matrix K: OR masks of its columns == ALL bits.
    """
    def __init__(self):
        nbits = len(COEFF5)
        self.nbits = nbits
        self.ALL = (1 << nbits) - 1
        self.masks = [0] * (7 ** 5)
        C = COEFF5.astype(np.int32)
        chunk = 256
        for base in range(0, 7 ** 5, chunk):
            vs = np.arange(base, min(base + chunk, 7 ** 5), dtype=np.int32)
            # decode base-7 digits (little endian c0..c4)
            V = np.empty((len(vs), 5), dtype=np.int32)
            tmp = vs.copy()
            for i in range(5):
                V[:, i] = tmp % 7
                tmp //= 7
            vals = (C @ V.T) % 7          # (16806, nv)
            hit = (vals == 3) | (vals == 4)
            packed = np.packbits(hit, axis=0, bitorder='little')  # (263, nv)
            for j in range(len(vs)):
                self.masks[int(vs[j])] = int.from_bytes(packed[:, j].tobytes(), 'little')

    def bad_count(self, K):
        """K: 5 x 15 ints (any basis, mod 7). Returns # nonzero c with no hit."""
        K = np.asarray(K, dtype=np.int64) % 7
        union = 0
        for j in range(K.shape[1]):
            v = 0
            p = 1
            for i in range(5):
                v += int(K[i, j]) * p
                p *= 7
            union |= self.masks[v]
        return self.nbits - union.bit_count()

    def is_hitting(self, K):
        return self.bad_count(K) == 0


if __name__ == '__main__':
    import time
    K15 = [
     [1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],
     [0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],
     [0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],
     [0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],
     [0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]]
    key = E.rref_key(K15, 15, 5)
    fe = FastEval()
    t = time.time()
    D, wt = build_D_rref(key, 15)
    print("build_D_rref ms", (time.time() - t) * 1000, "D", len(D))
    D2, wt2, w2 = E.build_D_fast(np.asarray(key, dtype=np.int16), 15, (7, 8), return_weights=True)
    s1 = set(map(tuple, D.tolist())); s2 = set(map(tuple, D2.tolist()))
    print("D equal", s1 == s2, len(s1), len(s2))
    t = time.time()
    for _ in range(50):
        r = fe.eval_key(key)
    print("eval_key ms", (time.time() - t) / 50 * 1000)
    r0 = E.Evaluator().eval_key(key)
    print("fast", {k: r[k] for k in ('R_phi','R2','R_J','R_full','HminusL','D_size','Ea','target','C_full')})
    print("ref ", {k: r0[k] for k in ('R_phi','R2','R_J','R_full','HminusL','D_size','Ea','target','C_full')})
    print("diffs", {k: r[k] - r0[k] for k in ('R_phi','R2','R_J','R_full','HminusL','Ea','target','C_full')})
    # phi validation
    Cs = np.linspace(1/7, 1, 5001)
    print("phi max diff", float(np.max(np.abs(phi_fast(Cs) - E.phi_np(Cs)))))
    # hitting mask
    t = time.time()
    hm = HittingMasks()
    print("HittingMasks build s", time.time() - t)
    print("hm bad", hm.bad_count(key), "ref bad", E.bad_count(K15))
    t = time.time()
    for _ in range(1000):
        hm.bad_count(key)
    print("hm check ms", (time.time() - t))
    # random validation
    rng = np.random.default_rng(0)
    maxd = 0.0
    ntest = 0
    for _ in range(40):
        M = rng.integers(0, 7, size=(5, 15)).tolist()
        kk = E.rref_key(M, 15, 5)
        if kk is None:
            continue
        bb = hm.bad_count(kk)
        rb = E.bad_count(kk)
        assert bb == rb, (bb, rb)
        if bb == 0:
            rr = fe.eval_key(kk)
            rref = E.Evaluator().eval_key(kk)
            maxd = max(maxd, abs(rr['R_phi'] - rref['R_phi']))
            ntest += 1
    print("hitting random checks ok; hitting evals compared", ntest, "max Rphi diff", maxd)
