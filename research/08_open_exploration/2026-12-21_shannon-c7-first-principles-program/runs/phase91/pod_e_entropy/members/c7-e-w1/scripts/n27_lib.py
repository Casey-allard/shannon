#!/usr/bin/env python3
"""Phase 91 w1: exact n27 rank-9 utilities (generalized from Phase-90 w1
n9_lib90/fast9/order_util90 and the verified n18 D2069 / n9 KORDER factors).

Objects
-------
K is a rank-9 9x27 matrix over F7 (rows = basis of row space V).
D(K) = V^perp cap {-1,0,1}^27 is the signed kernel, drawn as int8 rows.
R_phi(D) is computed by the exact base-3 trie DP over the rows of D with
weights u^{wt(d)}, u = 1/(2 cos(pi/7)).  It depends only on the row space
(hence only on D and the coordinate order).

Hitting (rank9): every nonzero c in F7^9 has some coordinate j with
(c^T K)_j in {3,4} mod 7.  For the block/triangular families used in the
search this is equivalent to the two diagonal blocks hitting their own
coefficient spaces; we verify the diagonal blocks by brute force and also
explicitly enumerate all 7^9 coefficient vectors at the factor level.
"""
from __future__ import annotations

import itertools
import math
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
P = 7
N = 27
R = 9
N1, R1 = 18, 6
N2, R2R = 9, 3

INV7 = [0, 1, 4, 5, 2, 3, 6]

K18 = [
    [1, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 3, 5, 2, 1, 0, 0],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 3, 2, 0, 0, 6, 0, 0],
    [0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 2, 0, 3, 0, 0, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 5, 0, 0, 3, 0, 0, 0, 0, 0, 0, 5],
    [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 5, 3],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 0, 0, 0, 5, 0, 0],
]
K9 = [
    [1, 4, 0, 5, 0, 6, 1, 6, 4],
    [0, 0, 1, 0, 0, 1, 0, 3, 5],
    [0, 0, 0, 0, 1, 4, 2, 4, 6],
]
PIV18 = [0, 1, 2, 3, 5, 9]
PIV9 = [0, 2, 4]
PIV27 = [0, 1, 2, 3, 5, 9, 18, 20, 22]


def blockdiag(A, B):
    A = np.asarray(A, dtype=np.int64) % 7
    B = np.asarray(B, dtype=np.int64) % 7
    r1, n1 = A.shape
    r2, n2 = B.shape
    out = np.zeros((r1 + r2, n1 + n2), dtype=np.int64)
    out[:r1, :n1] = A
    out[r1:, n1:] = B
    return out


K27_BASE = blockdiag(K18, K9)
K18_NP = np.asarray(K18, dtype=np.int64)
K9_NP = np.asarray(K9, dtype=np.int64)

U = 1.0 / (2.0 * math.cos(math.pi / 7.0))
THETA = 7.0 / (1.0 + 2.0 * U)
LN1U = math.log(1.0 / U)
LN7 = math.log(7.0)

# ---------------------------------------------------------------- baseline Decimals
BASE_RPHI = (
    "1.239113990876739144262741841359932888204363689366666142068295646474993591692664289029043718730903476340323221"
)
BASE_RPHI_180 = (
    "1.239113990876739144262741841359932888204363689366666142068295646474993591692664289029043718730903476340323221"
    "46689181108880061221287344795640826222399906062200307579236643454621345"
)
BASE_R2_180 = (
    "0.663764922297322901380576199142177579844694974763353388748992380887687030482399675276349308683963025766761806"
    "07230223890919692263134457803544645521194075071046535959142270629126524"
)
BASE_RJ_180 = (
    "0.4587596797846703368505"
)
BASE_RFULL_180 = "-0.49065779007062331961"

BASE18_RPHI_160 = (
    "0.820148703660028165857767889573380878146407734779547047446448609530180340647422895299525395195111306783507257124625184319209116862140378467152453435101011515359"
)
BASE18_R2_160 = (
    "0.521008356504971890817095990912725393473224867392198213195894017414429004643210204065012513918095858609251243266492571467462758959194086274214294021906125643105"
)
BASE9_RPHI = (
    "0.418965287216710978404973951786552010057955954587119094621847036944813251045241393729518323535792169556815964342266626769591495350733069489255808788898049106552344504466129749071720"
)
BASE9_R2 = (
    "0.14275656579235101056348020822945218637147010737115517555309836347325802583918947121133679476586716715751056280580966744173416367215049176123216119003462506726354024919993079850625"
)


# ---------------------------------------------------------------- RREF over F7
def rref_key(K, n=N, r=R, want_piv=True):
    """Canonical RREF rows of K over F7 and pivot columns, or (None, None)."""
    A = [[int(x) % 7 for x in row] for row in K]
    if len(A) != r:
        raise ValueError("expected exactly r rows")
    rank = 0
    piv = []
    for c in range(n):
        pr = -1
        for i in range(rank, r):
            if A[i][c]:
                pr = i
                break
        if pr < 0:
            continue
        if pr != rank:
            A[rank], A[pr] = A[pr], A[rank]
        row = A[rank]
        inv = INV7[row[c]]
        if inv != 1:
            row = [(x * inv) % 7 for x in row]
            A[rank] = row
        for i in range(r):
            if i == rank:
                continue
            f = A[i][c]
            if f:
                ai = A[i]
                A[i] = [(ai[j] - f * row[j]) % 7 for j in range(n)]
        piv.append(c)
        rank += 1
        if rank == r:
            break
    if rank < r:
        return None, None
    out = tuple(tuple(x) for x in A)
    return out, tuple(piv)


def key_to_np(key):
    return np.asarray(key, dtype=np.int64) % 7


# ---------------------------------------------------------------- float stats
POW3_N = np.array([3 ** (N - 1 - i) for i in range(N)], dtype=np.int64)
DIG_DIV = np.array([3 ** (N - 1 - i) for i in range(N)], dtype=np.int64)


def phi_fast(C):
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


def stats_D(D, wt=None, n=N, order=None, want_levels=False):
    """Float exact trie-DP metrics for signed-kernel rows D (m x n int8)."""
    D = np.asarray(D, dtype=np.int8)
    if wt is None:
        wt = (D != 0).sum(axis=1).astype(np.int16)
    wt = np.asarray(wt, dtype=np.int16)
    m = len(D)
    if order is not None:
        Da = D[:, order]
    else:
        Da = D
    w = U ** wt.astype(np.float64)
    Z = float(w.sum())
    W = w / Z
    cat = Da.astype(np.int32) + 1
    pow3 = np.array([3 ** (n - 1 - i) for i in range(n)], dtype=np.int64)
    full = cat.astype(np.int64) @ pow3
    perm = np.argsort(full, kind='stable')
    codes = full[perm]
    rw = W[perm]
    Ea = float(W @ wt.astype(np.float64))
    target = Ea * LN1U
    C_full = float(W @ W)
    EP = np.zeros(n)
    EL = np.zeros(n)
    EC = np.zeros(n)
    EH = np.zeros(n)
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


# ---------------------------------------------------------------- exact D builders
_TERN_CACHE = {}


def ternary(k):
    if k not in _TERN_CACHE:
        arr = np.array(list(itertools.product((-1, 0, 1), repeat=k)), dtype=np.int8)
        mod = np.where(arr == -1, 6, arr).astype(np.int16)
        _TERN_CACHE[k] = (arr, mod)
    return _TERN_CACHE[k]


def build_D_rref(key, n, r):
    """Exact signed kernel for an RREF r x n key via free-coordinate enumeration."""
    K = np.asarray(key, dtype=np.int16) % 7
    piv = []
    for i in range(r):
        nz = np.flatnonzero(K[i] != 0)
        if len(nz) == 0 or int(nz[0]) == 0 and i > 0:
            pass
        piv.append(int(nz[0]))
    piv = sorted(piv)
    free = [c for c in range(n) if c not in set(piv)]
    nf = len(free)
    if nf > 13:
        raise ValueError("free dim too large for direct enumeration")
    T, Tm = ternary(nf)
    Kf = K[:, free].T.astype(np.int16)  # (nf, r)
    s = (Tm.astype(np.int16) @ Kf) % 7
    ok = np.ones(len(T), dtype=bool)
    for i in range(r):
        si = s[:, i]
        ok &= (si == 0) | (si == 1) | (si == 6)
    m = int(ok.sum())
    D = np.zeros((m, n), dtype=np.int8)
    D[:, free] = T[ok]
    dp = np.where(s[ok] == 1, -1, np.where(s[ok] == 6, 1, 0)).astype(np.int8)
    # rows of RREF: row i has its pivot at piv[i]; pivot columns are unit vectors
    # in the row order, so s[i] corresponds to coordinate piv[i]
    for idx, c in enumerate(piv):
        D[:, c] = dp[:, idx]
    wt = (D != 0).sum(axis=1).astype(np.int16)
    return D, wt


def build_D27_baseline():
    D18, wt18 = build_D_rref(K18_NP, 18, 6)
    D9, wt9 = build_D_rref(K9_NP, 9, 3)
    m18, m9 = len(D18), len(D9)
    D = np.empty((m18 * m9, 27), dtype=np.int8)
    D[:, :18] = np.repeat(D18, m9, axis=0)
    D[:, 18:] = np.tile(D9, (m18, 1))
    wt = (np.repeat(wt18.astype(np.int32), m9) +
          np.tile(wt9.astype(np.int32), m18)).astype(np.int16)
    return D, wt, D18, wt18, D9, wt9


def hist_dict(wt):
    u, c = np.unique(np.asarray(wt), return_counts=True)
    return {int(a): int(b) for a, b in zip(u, c)}


def D_digest(D, wt=None):
    import hashlib
    h = hashlib.sha256()
    h.update(np.ascontiguousarray(D, dtype=np.int8).tobytes())
    if wt is not None:
        h.update(np.ascontiguousarray(wt, dtype=np.int16).tobytes())
    return h.hexdigest()


# ---------------------------------------------------------------- hitting helpers
class HittingRank3:
    def __init__(self):
        self.C = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int16)[1:]
        self.nbits = len(self.C)  # 342

    def hit_vector(self, K):
        """Bool array over all 343 coefficient vectors c (index 0 = zero)."""
        K = np.asarray(K, dtype=np.int16) % 7
        allc = np.vstack([np.zeros((1, 3), dtype=np.int16),
                          self.C])
        codewords = (allc @ K) % 7
        hit = np.any((codewords == 3) | (codewords == 4), axis=1)
        return hit


class HittingRank6:
    def __init__(self):
        self.C = np.array(list(itertools.product(range(7), repeat=6)), dtype=np.int16)
        self.nonzero = self.C[1:]
        self.nbits = len(self.nonzero)  # 117648
        self._mask_cache = {}
        self._code_cache = {}

    def code(self, v):
        v = tuple(int(x) % 7 for x in v)
        if v in self._code_cache:
            return self._code_cache[v]
        vals = (self.C @ np.asarray(v, dtype=np.int16)) % 7
        hit = (vals == 3) | (vals == 4)
        packed = np.packbits(hit.astype(np.uint8), bitorder='little')
        bits = int.from_bytes(packed.tobytes(), 'little')
        self._code_cache[v] = bits
        return bits

    def hit_vector(self, K):
        """Bool array over all 117649 coefficient vectors c (index 0 = zero)."""
        K = np.asarray(K, dtype=np.int16) % 7
        codewords = (self.C @ K) % 7
        hit = np.any((codewords == 3) | (codewords == 4), axis=1)
        return hit

    def bad_count(self, K):
        K = np.asarray(K, dtype=np.int16) % 7
        vals = (self.nonzero @ K) % 7
        hit = np.any((vals == 3) | (vals == 4), axis=1)
        return int((~hit).sum())


# ---------------------------------------------------------------- shear families
class LowerShear:
    """K = [[A, 0], [Dblock, C]] with A=K18, C=KORDER, Dblock 3x18.

    Parameter P (3x12) lives on the 12 free columns of A; Dblock is zero on
    A's 6 pivot columns (a canonical representative of Dblock mod row(A)).
    Hitting holds for every P because the two diagonal blocks hit.
    """

    def __init__(self):
        self.A = K18_NP.copy()
        self.C = K9_NP.copy()
        self.free = [c for c in range(18) if c not in set(PIV18)]
        self.D18, self.wt18 = build_D_rref(self.A, 18, 6)
        self.D9, self.wt9 = build_D_rref(self.C, 9, 3)
        T9, T9m = ternary(9)
        self.T9 = T9
        s = (T9m.astype(np.int16) @ self.C.T.astype(np.int16)) % 7
        scode = (s[:, 0] + 7 * s[:, 1] + 49 * s[:, 2]).astype(np.int32)
        self.t9_w = (T9 != 0).sum(axis=1).astype(np.int16)
        self.groups = []
        for t in range(343):
            self.groups.append(np.flatnonzero(scode == t).astype(np.int32))
        self.row_mod = np.where(self.D18 == -1, 6, self.D18).astype(np.int16)

    def K_of(self, P):
        P = np.asarray(P, dtype=np.int64) % 7
        if P.shape != (3, 12):
            raise ValueError("P must be 3x12")
        Db = np.zeros((3, 18), dtype=np.int64)
        Db[:, self.free] = P
        K = np.zeros((9, 27), dtype=np.int64)
        K[:6, :18] = self.A
        K[6:, :18] = Db
        K[6:, 18:] = self.C
        return K

    def D_of(self, P):
        P = np.asarray(P, dtype=np.int64) % 7
        Db = np.zeros((3, 18), dtype=np.int64)
        Db[:, self.free] = P
        # target syndrome for each d1 in D18: -(Db d1) mod 7
        t = (-(self.row_mod.astype(np.int64) @ Db.T)) % 7  # (m18,3)
        tcode = (t[:, 0] + 7 * t[:, 1] + 49 * t[:, 2]).astype(np.int32)
        order_t = np.argsort(tcode, kind='stable')
        t_sorted = tcode[order_t]
        # boundaries of unique targets
        chg = np.flatnonzero(t_sorted[1:] != t_sorted[:-1]) + 1
        starts = np.concatenate(([0], chg))
        ends = np.concatenate((chg, [len(t_sorted)]))
        parts = []
        wparts = []
        for st, en in zip(starts, ends):
            tc = int(t_sorted[st])
            idx1 = order_t[st:en]
            g = self.groups[tc]
            if len(g) == 0:
                continue
            rows2 = self.T9[g]              # (k,9)
            wt2 = self.t9_w[g]              # (k,)
            k = len(g)
            c = len(idx1)
            left = np.repeat(self.D18[idx1], k, axis=0)
            right = np.tile(rows2, (c, 1))
            rows = np.empty((c * k, 27), dtype=np.int8)
            rows[:, :18] = left
            rows[:, 18:] = right
            wt = (np.repeat(self.wt18[idx1], k).astype(np.int32) +
                  np.tile(wt2.astype(np.int32), c)).astype(np.int16)
            parts.append(rows)
            wparts.append(wt)
        if not parts:
            return np.zeros((0, 27), dtype=np.int8), np.zeros(0, dtype=np.int16)
        return np.vstack(parts), np.concatenate(wparts)

    def eval_P(self, P, want_levels=False):
        D, wt = self.D_of(P)
        return stats_D(D, wt, n=27, want_levels=want_levels), D, wt


class UpperShear:
    """K = [[A, Bblock], [0, C]] with A=K18, C=KORDER, Bblock 6x9.

    Parameter P (6x6) lives on the 6 free columns of C; Bblock zero on C's
    3 pivot columns (canonical modulo row(C)).
    """

    def __init__(self):
        self.A = K18_NP.copy()
        self.C = K9_NP.copy()
        self.free = [c for c in range(9) if c not in set(PIV9)]
        self.D18, self.wt18 = build_D_rref(self.A, 18, 6)
        self.D9, self.wt9 = build_D_rref(self.C, 9, 3)
        T9, T9m = ternary(9)
        self.T9 = T9
        self.t9_w = (T9 != 0).sum(axis=1).astype(np.int16)
        # MITM tables for A d1 = t
        sL = (T9m.astype(np.int16) @ self.A[:, :9].T.astype(np.int16)) % 7
        sR = (T9m.astype(np.int16) @ self.A[:, 9:].T.astype(np.int16)) % 7
        pow7 = np.array([1, 7, 49, 343, 2401, 16807], dtype=np.int64)
        self.sL = sL.astype(np.int16)
        self.sR = sR.astype(np.int16)
        codeR = (sR.astype(np.int64) @ pow7).astype(np.int64)
        self.orderR = np.argsort(codeR, kind='stable')
        self.codeR_sorted = codeR[self.orderR]
        self.T9m = T9m

    def K_of(self, P):
        P = np.asarray(P, dtype=np.int64) % 7
        if P.shape != (6, 6):
            raise ValueError("P must be 6x6")
        Bb = np.zeros((6, 9), dtype=np.int64)
        Bb[:, self.free] = P
        K = np.zeros((9, 27), dtype=np.int64)
        K[:6, :18] = self.A
        K[:6, 18:] = Bb
        K[6:, 18:] = self.C
        return K

    def _pairs_for_target(self, t):
        """All d1 in {-1,0,1}^18 with A d1 = t mod 7 (rows)."""
        need = (t.astype(np.int16)[None, :] - self.sL) % 7   # (19683,6)
        pow7 = np.array([1, 7, 49, 343, 2401, 16807], dtype=np.int64)
        needcode = (need.astype(np.int64) @ pow7) % 117649
        lo = np.searchsorted(self.codeR_sorted, needcode, side='left')
        hi = np.searchsorted(self.codeR_sorted, needcode, side='right')
        cnt = hi - lo
        total = int(cnt.sum())
        if total == 0:
            return None, None
        reps = np.repeat(np.arange(len(self.T9)), cnt)
        # offsets within each repeat block
        cs = np.cumsum(cnt)
        start = cs - cnt
        offs = np.arange(total) - np.repeat(start, cnt)
        rpos = self.orderR[np.repeat(lo, cnt) + offs]
        rows = np.empty((total, 18), dtype=np.int8)
        rows[:, :9] = self.T9[reps]
        rows[:, 9:] = self.T9[rpos]
        wt = (self.t9_w[reps] + self.t9_w[rpos]).astype(np.int16)
        return rows, wt

    def D_of(self, P):
        P = np.asarray(P, dtype=np.int64) % 7
        Bb = np.zeros((6, 9), dtype=np.int64)
        Bb[:, self.free] = P
        D9mod = np.where(self.D9 == -1, 6, self.D9).astype(np.int16)
        t = (-(D9mod.astype(np.int64) @ Bb.T)) % 7  # (47,6)
        tcode = (t.astype(np.int64) @ np.array([1, 7, 49, 343, 2401, 16807],
                                                dtype=np.int64))
        uniq = {}
        for i, tc in enumerate(tcode.tolist()):
            uniq.setdefault(tc, []).append(i)
        parts = []
        wparts = []
        for tc, d2idx in uniq.items():
            tt = np.array([(tc // (7 ** j)) % 7 for j in range(6)], dtype=np.int16)
            rows1, wt1 = self._pairs_for_target(tt)
            if rows1 is None:
                continue
            k = len(rows1)
            c = len(d2idx)
            left = np.tile(rows1, (c, 1))
            right = np.repeat(self.D9[d2idx], k, axis=0)
            rows = np.empty((c * k, 27), dtype=np.int8)
            rows[:, :18] = left
            rows[:, 18:] = right
            wt = (np.tile(wt1.astype(np.int32), c) +
                  np.repeat(self.wt9[d2idx].astype(np.int32), k)).astype(np.int16)
            parts.append(rows)
            wparts.append(wt)
        if not parts:
            return np.zeros((0, 27), dtype=np.int8), np.zeros(0, dtype=np.int16)
        return np.vstack(parts), np.concatenate(wparts)

    def eval_P(self, P, want_levels=False):
        D, wt = self.D_of(P)
        return stats_D(D, wt, n=27, want_levels=want_levels), D, wt


# ---------------------------------------------------------------- Decimal stats
def dec_pi(prec=90):
    getcontext().prec = prec + 10

    def atan_inv(n):
        x = Decimal(1) / Decimal(n)
        x2 = x * x
        term = x
        s = x
        k = 1
        eps = Decimal(10) ** (-(prec + 8))
        while True:
            term = -term * x2
            add = term / Decimal(2 * k + 1)
            if abs(add) < eps:
                break
            s += add
            k += 1
        return s

    return Decimal(16) * atan_inv(5) - Decimal(4) * atan_inv(239)


def dec_cos(x, prec=90):
    term = Decimal(1)
    s = term
    k = 1
    eps = Decimal(10) ** (-(prec + 8))
    while True:
        term = -term * x * x / Decimal((2 * k - 1) * (2 * k))
        if abs(term) < eps:
            break
        s += term
        k += 1
    return s


def dec_consts(prec=90):
    getcontext().prec = prec + 10
    pi = dec_pi(prec)
    cos7 = dec_cos(pi / Decimal(7), prec)
    u1 = Decimal(1) / (Decimal(2) * cos7)
    ln1u = (Decimal(1) / u1).ln()
    return u1, ln1u, pi


def phi_dec(C):
    ln7 = Decimal(7).ln()
    if C <= Decimal(1) / Decimal(7):
        return ln7
    if C >= Decimal(1):
        return Decimal(0)
    m = 7
    for mm in range(2, 8):
        if C >= Decimal(1) / Decimal(mm):
            m = mm
            break
    V = Decimal(m) * C - Decimal(1)
    if V < 0:
        V = Decimal(0)
    d = (V / Decimal(m - 1)).sqrt()
    a = (Decimal(1) - Decimal(m - 1) * d) / Decimal(m)
    if a < 0:
        a = Decimal(0)
    b = a + d
    if b > 1:
        b = Decimal(1)
    ent = Decimal(0)
    if b > 0:
        ent -= Decimal(m - 1) * b * b.ln()
    if a > 0:
        ent -= a * a.ln()
    return ent


def decimal_stats_D(D, wt=None, n=N, prec=80, verbose=False):
    """High-precision Decimal trie metrics from explicit D rows (any D)."""
    getcontext().prec = prec + 12
    t0 = time.time()
    D = np.asarray(D, dtype=np.int8)
    if wt is None:
        wt = (D != 0).sum(axis=1).astype(np.int16)
    wt = np.asarray(wt, dtype=np.int16)
    m = len(D)
    u1, ln1u, pi = dec_consts(prec)
    W = [u1 ** int(w) for w in wt.tolist()]
    Z = sum(W, Decimal(0))
    pr = [w / Z for w in W]
    Ea = sum((p * Decimal(int(w)) for p, w in zip(pr, wt.tolist())), Decimal(0))
    target = Ea * ln1u
    Cfull = sum((p * p for p in pr), Decimal(0))
    cat = D.astype(np.int32) + 1
    pow3 = np.array([3 ** (n - 1 - i) for i in range(n)], dtype=np.int64)
    full = cat.astype(np.int64) @ pow3
    perm = np.argsort(full, kind='stable')
    codes = full[perm]
    p = [pr[i] for i in perm.tolist()]
    EP = Decimal(0)
    EL = Decimal(0)
    EC_levels = []
    divs = [3 ** (n - 1 - i) for i in range(n)]
    for lev in range(n):
        c = codes // divs[lev]
        chg = np.flatnonzero(c[1:] != c[:-1]) + 1
        starts = np.concatenate(([0], chg))
        ends = np.concatenate((chg, [m]))
        # child masses
        cm = []
        for st, en in zip(starts.tolist(), ends.tolist()):
            s = Decimal(0)
            for k in range(st, en):
                s += p[k]
            cm.append(s)
        child_keys = c[starts]
        parents = child_keys // 3
        pchg = np.flatnonzero(parents[1:] != parents[:-1]) + 1
        pstarts = np.concatenate(([0], pchg))
        pends = np.concatenate((pchg, [len(parents)]))
        EC_lev = Decimal(0)
        for st, en in zip(pstarts.tolist(), pends.tolist()):
            mp = Decimal(0)
            for k in range(st, en):
                mp += cm[k]
            Cp = Decimal(0)
            for k in range(st, en):
                r = cm[k] / mp
                Cp += r * r
            if Cp < Decimal(1) / Decimal(7):
                Cp = Decimal(1) / Decimal(7)
            if Cp > Decimal(1):
                Cp = Decimal(1)
            EP += mp * phi_dec(Cp)
            EL += mp * (-Cp.ln())
            EC_lev += mp * Cp
        EC_levels.append(EC_lev)
        if verbose:
            print("  dec level", lev, "groups", len(starts),
                  "sec", round(time.time() - t0, 1), flush=True)
    R2 = EL - target
    Rphi = EP - target
    RJ = sum((-x.ln() for x in EC_levels), Decimal(0)) - target
    Rfull = -Cfull.ln() - target
    return {"R_phi": Rphi, "R2": R2, "R_J": RJ, "R_full": Rfull,
            "Ea": Ea, "target": target, "Z": Z, "C_full": Cfull,
            "D_size": int(m), "prec": prec,
            "seconds": round(time.time() - t0, 2)}


def decimal_stats_components(D18, wt18, D9, wt9, prec=80):
    """Exact additive Decimal metrics for the block-diagonal n18 (+) n9 code."""
    getcontext().prec = prec + 12
    u1, ln1u, pi = dec_consts(prec)
    out = {}
    for name, D, wt in (("n18", D18, wt18), ("n9", D9, wt9)):
        W = [u1 ** int(w) for w in wt.tolist()]
        Z = sum(W, Decimal(0))
        pr = [w / Z for w in W]
        Ea = sum((p * Decimal(int(w)) for p, w in zip(pr, wt.tolist())), Decimal(0))
        out[name] = dict(pr=pr, Z=Z, Ea=Ea, Cfull=sum((p * p for p in pr), Decimal(0)))
    # full n27 by additive trie formula: compute level contributions from each block
    # n18 (18 coords) and n9 (9 coords)
    returns = {}
    for name, D, wt in (("n18", D18, wt18), ("n9", D9, wt9)):
        pr = out[name]["pr"]
        n = D.shape[1]
        cat = D.astype(np.int32) + 1
        pow3 = np.array([3 ** (n - 1 - i) for i in range(n)], dtype=np.int64)
        full = cat.astype(np.int64) @ pow3
        perm = np.argsort(full, kind='stable')
        codes = full[perm]
        p = [pr[i] for i in perm.tolist()]
        m = len(D)
        EP = Decimal(0)
        EL = Decimal(0)
        EC_levels = []
        divs = [3 ** (n - 1 - i) for i in range(n)]
        for lev in range(n):
            c = codes // divs[lev]
            chg = np.flatnonzero(c[1:] != c[:-1]) + 1
            starts = np.concatenate(([0], chg))
            ends = np.concatenate((chg, [m]))
            cm = []
            for st, en in zip(starts.tolist(), ends.tolist()):
                s = Decimal(0)
                for k in range(st, en):
                    s += p[k]
                cm.append(s)
            child_keys = c[starts]
            parents = child_keys // 3
            pchg = np.flatnonzero(parents[1:] != parents[:-1]) + 1
            pstarts = np.concatenate(([0], pchg))
            pends = np.concatenate((pchg, [len(parents)]))
            EC_lev = Decimal(0)
            for st, en in zip(pstarts.tolist(), pends.tolist()):
                mp = Decimal(0)
                for k in range(st, en):
                    mp += cm[k]
                Cp = Decimal(0)
                for k in range(st, en):
                    r = cm[k] / mp
                    Cp += r * r
                if Cp < Decimal(1) / Decimal(7):
                    Cp = Decimal(1) / Decimal(7)
                if Cp > Decimal(1):
                    Cp = Decimal(1)
                EP += mp * phi_dec(Cp)
                EL += mp * (-Cp.ln())
                EC_lev += mp * Cp
            EC_levels.append(EC_lev)
        returns[name] = dict(Ea=out[name]["Ea"], EP=EP, EL=EL, EC=EC_levels,
                             Z=out[name]["Z"], Cfull=out[name]["Cfull"])
    Ea = returns["n18"]["Ea"] + returns["n9"]["Ea"]
    target = Ea * ln1u
    Z = returns["n18"]["Z"] * returns["n9"]["Z"]
    Cfull = returns["n18"]["Cfull"] * returns["n9"]["Cfull"]
    Rphi = returns["n18"]["EP"] + returns["n9"]["EP"] - target
    R2 = returns["n18"]["EL"] + returns["n9"]["EL"] - target
    RJ = sum((-x.ln() for x in returns["n18"]["EC"]), Decimal(0)) + \
        sum((-x.ln() for x in returns["n9"]["EC"]), Decimal(0)) - target
    Rfull = -Cfull.ln() - target
    return {"R_phi": Rphi, "R2": R2, "R_J": RJ, "R_full": Rfull,
            "Ea": Ea, "target": target, "Z": Z, "C_full": Cfull,
            "prec": prec}


def dec_to_str(d):
    return format(d, "f")


# ---------------------------------------------------------------- baseline full hitting
def baseline_hitting_report():
    """Exhaustive factor-level check of all 7^9 coefficient vectors."""
    H3 = HittingRank3()
    H6 = HittingRank6()
    h6 = H6.hit_vector(K18_NP)  # 117649
    h9 = H3.hit_vector(K9_NP)   # 343
    bad6 = int((~h6[1:]).sum())
    bad9 = int((~h9[1:]).sum())
    # explicit outer OR over every pair (c18,c9); zero codeword excluded
    covered = (h6[:, None] | h9[None, :])
    bad_all = int((~covered).sum())
    total_nonzero = 7 ** 9 - 1
    n_covered_nonzero = int(covered.sum())
    return dict(bad_rank6_nonzero=bad6, bad_rank3_nonzero=bad9,
                total_vectors=7 ** 9, total_nonzero=total_nonzero,
                outer_bad_all=bad_all,
                hit_rank6_vectors=int(h6.sum()), hit_rank3_vectors=int(h9.sum()),
                n_covered_nonzero=n_covered_nonzero,
                all_hit=bool(bad6 == 0 and bad9 == 0 and bad_all == 1 and
                             n_covered_nonzero == total_nonzero))


def direct_block_hit_count(A, C):
    """Exact hit count over all 7^(6+3) coefficient pairs for a triangle
    matrix with diagonal blocks A (6x18) and C (3x9)."""
    H3 = HittingRank3()
    H6 = HittingRank6()
    h6 = H6.hit_vector(A)
    h9 = H3.hit_vector(C)
    covered = (h6[:, None] | h9[None, :])
    bad_all = int((~covered).sum())
    bad = bad_all - 1 if not covered[0, 0] else bad_all
    # covered[0,0] is False always (zero codeword not in {3,4}); bad_all>=1
    return dict(bad_nonzero=int((~covered).sum()) - 1,
                bad_nonzero_rows=int((~h6[1:]).sum()),
                bad_nonzero_cols=int((~h9[1:]).sum()),
                all_nonzero_hit=bool(int((~covered).sum()) == 1))
