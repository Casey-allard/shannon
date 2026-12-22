#!/usr/bin/env python3
"""Fast exact n9 rank-3 evaluator for Phase 87 w1 (p87-w1).

Adapted from the verified Phase-86 fast12.py (same kernel/trie definitions,
dimension n=9, rank r=3, q=7).

  * phi_fast: closed-form two-valued-extremizer phi(C) envelope.
  * HittingMasks: 342-bit masks for each column functional v in F7^3
    (342 nonzero words c in F7^3; bit c-1 set iff c.v in {3,4} mod 7).
    3x9 mod-7 matrix (any basis) hits iff OR of its 9 column masks == ALL.
  * build_D_rref: exact signed kernel D for RREF key (3 x 9):
    free coordinates = 6, direct 3^6 = 729 sign enumeration.
  * stats: sorted base-3 trie DP, one small numpy pass per level.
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
N = 9
R = 3
u = 1.0 / (2.0 * math.cos(math.pi / 7.0))
theta = 7.0 / (1.0 + 2.0 * u)
LN1U = math.log(1.0 / u)
LN7 = math.log(7.0)
U = u

# All nonzero coefficient vectors c in F7^3 (342 x 3)
COEFF3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int32)[1:]
assert len(COEFF3) == 7 ** 3 - 1 == 342

POW3 = np.array([3 ** (8 - i) for i in range(9)], dtype=np.int32)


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


TERN = {k: _ternary(k) for k in range(0, 8)}
T6, T6m = TERN[6]


def build_D_rref(key, n=9):
    """Exact D for RREF key (3 x 9): direct 3^6 sign enumeration on free cols."""
    K = np.asarray(key, dtype=np.int16)
    r = K.shape[0]
    if r != 3 or n != 9:
        raise ValueError("build_D_rref specialized for n=9, rank=3")
    pivots = [int(np.argmax(row != 0)) for row in K]
    pivset = set(pivots)
    free = [c for c in range(n) if c not in pivset]
    nf = len(free)
    if nf != 6:
        raise ValueError("expected 6 free columns")
    Kf = K[:, free].T.astype(np.int16)             # (6, 3)
    s = (T6m.astype(np.int16) @ Kf) % 7            # (729, 3)
    ok = np.ones(len(T6), dtype=bool)
    for i in range(3):
        si = s[:, i]
        ok &= (si == 0) | (si == 1) | (si == 6)
    m = int(ok.sum())
    D = np.zeros((m, n), dtype=np.int8)
    D[:, free] = T6[ok]
    dp = np.where(s[ok] == 1, -1, np.where(s[ok] == 6, 1, 0)).astype(np.int8)
    D[:, pivots] = dp
    wt = (D != 0).sum(axis=1).astype(np.int16)
    return D, wt


class FastEval:
    def __init__(self, n=9):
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
        full = cat @ POW3
        perm = np.argsort(full, kind='stable')
        codes = full[perm].astype(np.int64)
        rw = W[perm]
        rwt = wt[perm].astype(np.float64)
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
            res.update(EC=EC.tolist(), EL=EL.tolist(), EP=EP.tolist(),
                       EH=EH.tolist(), nodes=nodes.tolist())
        return res

    def eval_key(self, key, order=None, want_levels=False):
        D, wt = build_D_rref(key, self.n)
        return self.stats(D, wt, order=order, want_levels=want_levels)


class HittingMasks:
    """Precomputed 342-bit masks for each column functional v in F7^3."""
    def __init__(self):
        nbits = len(COEFF3)
        self.nbits = nbits
        self.ALL = (1 << nbits) - 1
        self.masks = [0] * (7 ** 3)
        C = COEFF3.astype(np.int32)
        for v in range(7 ** 3):
            vv = np.array([v % 7, (v // 7) % 7, (v // 49) % 7], dtype=np.int32)
            vals = (C @ vv) % 7
            hit = (vals == 3) | (vals == 4)
            packed = np.packbits(hit.astype(np.uint8), bitorder='little')
            self.masks[v] = int.from_bytes(packed.tobytes(), 'little')

    def bad_count(self, K):
        K = np.asarray(K, dtype=np.int64) % 7
        union = 0
        for j in range(K.shape[1]):
            v = 0
            p = 1
            for i in range(3):
                v += int(K[i, j]) * p
                p *= 7
            union |= self.masks[v]
        return self.nbits - union.bit_count()

    def is_hitting(self, K):
        return self.bad_count(K) == 0


if __name__ == '__main__':
    import time
    K9 = [[1, 0, 4, 3, 5, 1, 0, 6, 0],
          [0, 1, 2, 0, 0, 4, 0, 5, 3],
          [0, 0, 0, 0, 0, 0, 1, 2, 3]]
    hm = HittingMasks()
    print("bad", hm.bad_count(K9))
    fe = FastEval()
    t = time.time()
    r = fe.eval_key(K9, want_levels=True)
    print("time", time.time() - t)
    for k in ("D_size", "R_phi", "R2", "R_J", "R_full", "HminusL",
              "Ea", "target", "Z", "C_full"):
        print(k, r[k])
    print("nodes", r["nodes"])
