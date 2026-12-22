#!/usr/bin/env python3
"""Phase 94 w1: exact n30 = n21 D7721 (+) n9 KORDER utilities.

Self-contained; reuses the verified Phase91/93 arithmetic frames:
  K is a rank-r r x n matrix over F7 (rows = basis of the row space V).
  D(K) = V^perp cap {-1,0,1}^n is the signed kernel.
  R_phi(D) = exact base-3 trie DP with weights u^{wt(d)},
  u = 1/(2 cos(pi/7)); depends only on the row space and the coordinate order.
  phi_fast(C) = min entropy of a distribution with collision probability C.

Objects
-------
Baseline n21 K21 (rank 7, D=7721, piv [0,1,2,3,4,7,11])
Baseline n9  K9=KORDER (rank 3, D=47, piv [0,2,4])
n30 = K21 (+) K9 (rank 10, D=7721*47=362887, piv [0,1,2,3,4,7,11,21,23,25]).
"""
from __future__ import annotations

import itertools
import math
import time
from decimal import Decimal, getcontext

import numpy as np

P = 7
N21, R21 = 21, 7
N9, R9 = 9, 3
N30, R30 = 30, 10

INV7 = [0, 1, 4, 5, 2, 3, 6]

K21 = [
    [1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 5, 0, 1, 0, 4, 3, 2],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, 0, 2, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 5, 0, 0, 4, 0, 1, 0, 0, 0, 0, 5],
    [0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 0, 0, 4, 0, 0, 5, 6, 1, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 3, 0, 0, 0],
]
K9 = [
    [1, 4, 0, 5, 0, 6, 1, 6, 4],
    [0, 0, 1, 0, 0, 1, 0, 3, 5],
    [0, 0, 0, 0, 1, 4, 2, 4, 6],
]
PIV21 = [0, 1, 2, 3, 4, 7, 11]
PIV9 = [0, 2, 4]
PIV30 = [0, 1, 2, 3, 4, 7, 11, 21, 23, 25]
FREE21 = [c for c in range(21) if c not in set(PIV21)]
FREE9 = [c for c in range(9) if c not in set(PIV9)]

K21_NP = np.asarray(K21, dtype=np.int64) % 7
K9_NP = np.asarray(K9, dtype=np.int64) % 7


def blockdiag(A, B):
    A = np.asarray(A, dtype=np.int64) % 7
    B = np.asarray(B, dtype=np.int64) % 7
    r1, n1 = A.shape
    r2, n2 = B.shape
    out = np.zeros((r1 + r2, n1 + n2), dtype=np.int64)
    out[:r1, :n1] = A
    out[r1:, n1:] = B
    return out


K30_BASE = blockdiag(K21_NP, K9_NP)

U = 1.0 / (2.0 * math.cos(math.pi / 7.0))
THETA = 7.0 / (1.0 + 2.0 * U)
LN1U = math.log(1.0 / U)
LN7 = math.log(7.0)

# verified exact record tokens (Phase90/91/92/93, Pod V audited)
BASE_RPHI30 = (
    "1.36586309738483018688905385564319939695035564136539912194346726069727565656613875748842219103820604179044064601084690648348182145214864702427986612145687896172727852499302774112931"
)
BASE_RPHI21 = (
    "0.9468978101681192084840799038566473868923996867782800273216202237524624"
)
BASE_RPHI9 = (
    "0.418965287216710978404973951786552010057955954587119094621847036944813251045241393729518323535792169556815964342266626769591495350733069489255808788898049106552344504466129749071720"
)
BASE_RPHI30_SHORT = "1.365863097384830186889"


# ---------------------------------------------------------------- RREF over F7
def rref_mod7(K, n=None, r=None, want_piv=True):
    """Canonical RREF rows of K over F7 and pivot columns; None if rank<r."""
    A = [[int(x) % 7 for x in row] for row in K]
    nr = len(A)
    if r is not None and nr != r:
        raise ValueError("expected exactly r rows")
    if n is None:
        n = len(A[0]) if A else 0
    rank = 0
    piv = []
    for c in range(n):
        pr = -1
        for i in range(rank, nr):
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
        for i in range(nr):
            if i == rank:
                continue
            f = A[i][c]
            if f:
                ai = A[i]
                A[i] = [(ai[j] - f * row[j]) % 7 for j in range(n)]
        piv.append(c)
        rank += 1
        if rank == nr:
            break
    if r is not None and rank < r:
        return None, None
    if r is None and rank < nr:
        return None, None
    return A, tuple(piv)


def rank_mod7(K):
    A, piv = rref_mod7(np.asarray(K, dtype=np.int64) % 7)
    if A is None:
        # rank deficient: recompute without exact-row requirement
        M = [[int(x) % 7 for x in row] for row in K]
        rank = 0
        nc = len(M[0]) if M else 0
        for c in range(nc):
            pr = -1
            for i in range(rank, len(M)):
                if M[i][c]:
                    pr = i
                    break
            if pr < 0:
                continue
            M[rank], M[pr] = M[pr], M[rank]
            inv = INV7[M[rank][c]]
            M[rank] = [(x * inv) % 7 for x in M[rank]]
            for i in range(len(M)):
                if i != rank and M[i][c]:
                    f = M[i][c]
                    M[i] = [(M[i][j] - f * M[rank][j]) % 7 for j in range(nc)]
            rank += 1
        return rank
    return len(piv)


# ---------------------------------------------------------------- float trie stats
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


def stats_D(D, wt=None, n=None, order=None, want_levels=False):
    """Float exact trie-DP metrics for signed-kernel rows D (m x n int8)."""
    D = np.asarray(D, dtype=np.int8)
    if n is None:
        n = D.shape[1]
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


# ---------------------------------------------------------------- ternary tables
_TERN_CACHE = {}
_TERN_MOD_CACHE = {}


def ternary(k):
    if k not in _TERN_CACHE:
        arr = np.array(list(itertools.product((-1, 0, 1), repeat=k)), dtype=np.int8)
        _TERN_CACHE[k] = arr
    return _TERN_CACHE[k]


def ternary_mod(k):
    if k not in _TERN_MOD_CACHE:
        arr = ternary(k)
        _TERN_MOD_CACHE[k] = np.where(arr == -1, 6, arr).astype(np.int16)
    return _TERN_MOD_CACHE[k]


def encode_mod7(V):
    V = np.asarray(V, dtype=np.int64) % 7
    out = np.zeros(len(V), dtype=np.int64)
    mul = 1
    for j in range(V.shape[1]):
        out += V[:, j] * mul
        mul *= 7
    return out


def decode_mod7(key, r):
    key = int(key)
    out = []
    for _ in range(r):
        out.append(key % 7)
        key //= 7
    return out


def build_neg_table(r):
    tot = 7 ** r
    keys = np.arange(tot, dtype=np.int64)
    out = np.zeros(tot, dtype=np.int64)
    k = keys.copy()
    p = 1
    for _ in range(r):
        d = k % 7
        k //= 7
        out += ((7 - d) % 7) * p
        p *= 7
    return out


NEG21 = build_neg_table(7)
NEG9 = build_neg_table(3)


def build_D_rref(key, n, r):
    """signed kernel of an RREF r x n matrix via free-coordinate enumeration."""
    K = np.asarray(key, dtype=np.int16) % 7
    piv = []
    for i in range(r):
        nz = np.flatnonzero(K[i] != 0)
        if len(nz) == 0:
            raise ValueError("zero row")
        piv.append(int(nz[0]))
    piv = sorted(piv)
    free = [c for c in range(n) if c not in set(piv)]
    nf = len(free)
    if nf > 14:
        raise ValueError("free dim too large for direct enumeration")
    T, Tm = ternary(nf), ternary_mod(nf)
    Kf = K[:, free].T.astype(np.int16)
    s = (Tm.astype(np.int16) @ Kf) % 7
    ok = np.ones(len(T), dtype=bool)
    for i in range(r):
        si = s[:, i]
        ok &= (si == 0) | (si == 1) | (si == 6)
    m = int(ok.sum())
    D = np.zeros((m, n), dtype=np.int8)
    D[:, free] = T[ok]
    dp = np.where(s[ok] == 1, -1, np.where(s[ok] == 6, 1, 0)).astype(np.int8)
    for idx, c in enumerate(piv):
        D[:, c] = dp[:, idx]
    wt = (D != 0).sum(axis=1).astype(np.int16)
    return D, wt


def hist_dict(wt):
    w, c = np.unique(np.asarray(wt), return_counts=True)
    return {int(a): int(b) for a, b in zip(w, c)}


def D_digest(D, wt=None):
    import hashlib
    h = hashlib.sha256()
    h.update(np.ascontiguousarray(D, dtype=np.int8).tobytes())
    if wt is not None:
        h.update(np.ascontiguousarray(wt, dtype=np.int16).tobytes())
    return h.hexdigest()


# ================================================================ baseline kernels
def build_D21_direct(K=None):
    if K is None:
        K = K21_NP
    return build_D_rref(K, 21, 7)


def build_D9_direct(K=None):
    if K is None:
        K = K9_NP
    return build_D_rref(K, 9, 3)


def build_D30_product(D21=None, wt21=None, D9=None, wt9=None):
    if D21 is None:
        D21, wt21 = build_D21_direct()
    if D9 is None:
        D9, wt9 = build_D9_direct()
    m21, m9 = len(D21), len(D9)
    D = np.empty((m21 * m9, 30), dtype=np.int8)
    D[:, :21] = np.repeat(D21, m9, axis=0)
    D[:, 21:] = np.tile(D9, (m21, 1))
    wt = (np.repeat(wt21.astype(np.int32), m9) +
          np.tile(wt9.astype(np.int32), m21)).astype(np.int16)
    return D, wt


# ================================================================ fast n21 evaluator
class N21Engine:
    """MITM exact n21 evaluator for an arbitrary rank-7 7x21 matrix K.

    Split coordinates 10 + 11 (3^10=59049, 3^11=177147).  D = signed kernel
    is assembled from pairs with KL dl + KR dr = 0 mod 7, then stats_D.
    Cached left/right ternary tables and right sorting done once.
    """

    def __init__(self):
        self.TL = np.ascontiguousarray(ternary(10))          # 59049 x 10 int8
        self.TR = np.ascontiguousarray(ternary(11))          # 177147 x 11 int8
        self.TLm = np.ascontiguousarray(ternary_mod(10).astype(np.int32))
        self.TRm = np.ascontiguousarray(ternary_mod(11).astype(np.int32))
        self.WL = (self.TL != 0).sum(axis=1).astype(np.int16)
        self.WR = (self.TR != 0).sum(axis=1).astype(np.int16)

    def build_D(self, K):
        K = np.asarray(K, dtype=np.int64) % 7
        if K.shape != (7, 21):
            raise ValueError("K must be 7x21")
        KL = K[:, :10].astype(np.int32)
        KR = K[:, 10:].astype(np.int32)
        SL = (self.TLm @ KL.T) % 7                      # 59049 x 7
        SR = (self.TRm @ KR.T) % 7                      # 177147 x 7
        kL = encode_mod7(SL)
        kR = encode_mod7(SR)
        ordR = np.argsort(kR, kind='stable')
        skR = kR[ordR]
        need = NEG21[kL]
        lo = np.searchsorted(skR, need, 'left')
        hi = np.searchsorted(skR, need, 'right')
        cnt = (hi - lo).astype(np.int64)
        total = int(cnt.sum())
        if total == 0:
            return np.zeros((0, 21), dtype=np.int8), np.zeros(0, dtype=np.int16)
        repL = np.repeat(np.arange(len(kL), dtype=np.int64), cnt)
        cum = np.cumsum(cnt) - cnt
        within = np.arange(total, dtype=np.int64) - np.repeat(cum, cnt)
        idxR = np.repeat(lo, cnt) + within
        rowsR = ordR[idxR]
        D = np.empty((total, 21), dtype=np.int8)
        D[:, :10] = self.TL[repL]
        D[:, 10:] = self.TR[rowsR]
        wt = (self.WL[repL].astype(np.int32) + self.WR[rowsR].astype(np.int32)).astype(np.int16)
        return D, wt

    def eval(self, K, order=None, want_levels=False):
        D, wt = self.build_D(K)
        r = stats_D(D, wt, n=21, order=order, want_levels=want_levels)
        return r, D, wt


# ================================================================ n30 factor evaluators
class Factor30:
    """Exact factor-aware n30 evaluators for the block-diagonal / mixing families.

    Cache: D21, D9, n9 coset table (343 syndromes), n9 coset R_phi values.
    """

    def __init__(self):
        self.D21, self.wt21 = build_D21_direct()
        self.D9, self.wt9 = build_D9_direct()
        self.UWT21 = U ** self.wt21.astype(np.float64)
        self.UWT9 = U ** self.wt9.astype(np.float64)
        self.B21 = float(self.UWT21.sum())
        self.B9 = float(self.UWT9.sum())
        self.R21 = stats_D(self.D21, self.wt21, n=21)
        self.R9 = stats_D(self.D9, self.wt9, n=9)
        self._build_cosets9()

    def _build_cosets9(self):
        T9 = ternary(9)
        # syndrome of each ternary row under K9
        S = (ternary_mod(9).astype(np.int32) @ K9_NP.T.astype(np.int32)) % 7
        code = encode_mod7(S).astype(np.int32)
        self.T9 = T9
        self.T9_wt = (T9 != 0).sum(axis=1).astype(np.int16)
        self.T9_code = code
        self.cosets9 = []
        self.coset9_stats = []
        for s in range(343):
            idx = np.flatnonzero(code == s)
            rows = T9[idx]
            wt = self.T9_wt[idx]
            self.cosets9.append((rows, wt))
            self.coset9_stats.append(stats_D(rows, wt, n=9))
        self.Rphi9_coset = np.array([d['R_phi'] for d in self.coset9_stats])
        self.Ea9_coset = np.array([d['Ea'] for d in self.coset9_stats])
        self.Z9_coset = np.array([d['Z'] for d in self.coset9_stats])
        # for the F1 formula: only R_phi/F1 target is needed
        self.min_coset9 = float(self.Rphi9_coset.min())
        self.argmin_coset9 = [int(x) for x in np.flatnonzero(
            self.Rphi9_coset <= self.Rphi9_coset.min() + 1e-13)]
        self.second_coset9 = float(np.partition(self.Rphi9_coset, 1)[1])

    # ---- F1: K = [[K21, 0],[W, K9]], W 3x21 (canonical on free cols)
    def eval_F1_formula(self, W):
        """R_phi(F1(W)) = R_phi21 + sum_s P_W(s) R_phi9(s) (natural order)."""
        W = np.asarray(W, dtype=np.int64) % 7
        S = (self.D21.astype(np.int64) @ W.T) % 7
        s = (S[:, 0] + 7 * S[:, 1] + 49 * S[:, 2]).astype(np.int32)
        P = np.bincount(s, weights=self.UWT21, minlength=343) / self.UWT21.sum()
        R = float(self.R21['R_phi'] + P @ self.Rphi9_coset)
        return R, P, s

    # ---- B-first F2 formula: R_phi = R_phi9 + sum_{y in D9} p9(y) R_phi21(-U y)
    def eval_F2_Bfirst(self, Umat, R21_coset_table=None):
        Umat = np.asarray(Umat, dtype=np.int64) % 7
        tgt = (-(self.D9.astype(np.int64) @ Umat.T)) % 7     # 47 x 7
        p = self.UWT9 / self.UWT9.sum()
        if R21_coset_table is None:
            return tgt, p
        tc = encode_mod7(tgt)
        return float(self.R9['R_phi'] + p @ R21_coset_table[tc]), tgt, tc

    # ---- direct F1 D build (for validation / general mixing)
    def build_D_F1(self, W):
        W = np.asarray(W, dtype=np.int64) % 7
        S = (self.D21.astype(np.int64) @ W.T) % 7
        s = (S[:, 0] + 7 * S[:, 1] + 49 * S[:, 2]).astype(np.int32)
        cnt = np.array([len(self.cosets9[k][0]) for k in range(343)], dtype=np.int64)[s]
        total = int(cnt.sum())
        rowsA = np.repeat(np.arange(len(self.D21), dtype=np.int64), cnt)
        cum = np.cumsum(cnt) - cnt
        within = np.arange(total, dtype=np.int64) - np.repeat(cum, cnt)
        # build coset offset arrays
        sizes = np.array([len(self.cosets9[k][0]) for k in range(343)], dtype=np.int64)
        starts = np.concatenate(([0], np.cumsum(sizes)[:-1])).astype(np.int64)
        flat_rows = []
        flat_wt = []
        for k in range(343):
            r, w = self.cosets9[k]
            flat_rows.append(r)
            flat_wt.append(w)
        allrows = np.concatenate(flat_rows)
        allwt = np.concatenate(flat_wt)
        idx9 = np.repeat(starts[s], cnt) + within
        D = np.empty((total, 30), dtype=np.int8)
        D[:, :21] = self.D21[rowsA]
        D[:, 21:] = allrows[idx9]
        wt = (self.wt21[rowsA].astype(np.int32) + allwt[idx9].astype(np.int32)).astype(np.int16)
        return D, wt

    # ---- direct F2 D build via coset enumeration (natural order), using N21Engine
    def build_D_F2(self, Umat, eng21=None, coset_builder=None):
        """D_F2 = {(x,y): y in D9, x in A21(-U y)}; returns D, wt."""
        Umat = np.asarray(Umat, dtype=np.int64) % 7
        if coset_builder is None:
            if eng21 is None:
                eng21 = N21CosetEngine()
            coset_builder = eng21.coset
        tgt = (-(self.D9.astype(np.int64) @ Umat.T)) % 7     # 47 x 7
        tc = encode_mod7(tgt)
        uniq = {}
        for i, k in enumerate(tc.tolist()):
            uniq.setdefault(int(k), []).append(i)
        partsA = []
        partsB = []
        wts = []
        for k, ys in uniq.items():
            A, wA = coset_builder(decode_mod7(k, 7))
            if len(A) == 0:
                continue
            m = len(A)
            for yi in ys:
                partsA.append(A)
                partsB.append(np.tile(self.D9[yi], (m, 1)))
                wts.append(wA.astype(np.int32) + int(self.wt9[yi]))
        DA = np.concatenate(partsA)
        DB = np.concatenate(partsB)
        D = np.empty((len(DA), 30), dtype=np.int8)
        D[:, :21] = DA
        D[:, 21:] = DB
        wt = np.concatenate(wts).astype(np.int16)
        return D, wt


class N21CosetEngine:
    """MITM coset builder A21(t) = {x in {-1,0,1}^21 : K21 x = t}."""

    def __init__(self, K=None):
        self.K = K21_NP.copy() if K is None else np.asarray(K, dtype=np.int64) % 7
        self.TL = np.ascontiguousarray(ternary(10))
        self.TR = np.ascontiguousarray(ternary(11))
        self.TLm = np.ascontiguousarray(ternary_mod(10).astype(np.int32))
        self.TRm = np.ascontiguousarray(ternary_mod(11).astype(np.int32))
        self.WL = (self.TL != 0).sum(axis=1).astype(np.int16)
        self.WR = (self.TR != 0).sum(axis=1).astype(np.int16)
        KL = self.K[:, :10].astype(np.int32)
        KR = self.K[:, 10:].astype(np.int32)
        SL = (self.TLm @ KL.T) % 7
        SR = (self.TRm @ KR.T) % 7
        self.kL = encode_mod7(SL)
        self.kR = encode_mod7(SR)
        self.ordR = np.argsort(self.kR, kind='stable')
        self.skR = self.kR[self.ordR]

    def coset(self, tvec_or_code):
        if isinstance(tvec_or_code, (int, np.integer)):
            code = int(tvec_or_code)
        else:
            tvec = np.asarray(tvec_or_code, dtype=np.int64) % 7
            code = int(encode_mod7(tvec[None, :])[0])
        # need[s] = tvec - SL[s] mod7, componentwise; compute directly from SL?
        # derive needed key via key subtraction without digit borrow: use neg table
        # need_key = add(key(vec(t)), neg(kL))
        need_key = self._add_code(np.full(self.kL.shape, int(code), dtype=np.int64), NEG21[self.kL])
        lo = np.searchsorted(self.skR, need_key, 'left')
        hi = np.searchsorted(self.skR, need_key, 'right')
        cnt = (hi - lo).astype(np.int64)
        total = int(cnt.sum())
        if total == 0:
            return np.zeros((0, 21), dtype=np.int8), np.zeros(0, dtype=np.int16)
        repL = np.repeat(np.arange(len(self.kL), dtype=np.int64), cnt)
        cum = np.cumsum(cnt) - cnt
        within = np.arange(total, dtype=np.int64) - np.repeat(cum, cnt)
        idxR = np.repeat(lo, cnt) + within
        rowsR = self.ordR[idxR]
        D = np.empty((total, 21), dtype=np.int8)
        D[:, :10] = self.TL[repL]
        D[:, 10:] = self.TR[rowsR]
        wt = (self.WL[repL].astype(np.int32) + self.WR[rowsR].astype(np.int32)).astype(np.int16)
        return D, wt

    @staticmethod
    def _tkey(code):
        # neg table of decode(code) == code itself? We need Tcode = code vector.
        # For addition of t and neg(kL): t code + NEG21[kL] is not digitwise.
        # We precompute tkey = code; and add via helper.
        return code

    @staticmethod
    def _add_code(a, b):
        # componentwise base-7 add of codes a,b (int64 arrays), r=7
        out = np.zeros_like(a)
        mul = 1
        for _ in range(7):
            da = a % 7
            db = b % 7
            out += ((da + db) % 7) * mul
            a //= 7
            b //= 7
            mul *= 7
        return out


# ================================================================ Decimal stats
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


def decimal_stats_D(D, wt=None, n=None, prec=80, verbose=False):
    """High-precision Decimal trie metrics from explicit D rows."""
    getcontext().prec = prec + 12
    t0 = time.time()
    D = np.asarray(D, dtype=np.int8)
    if n is None:
        n = D.shape[1]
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
            "EC_levels": EC_levels, "EL_levels": None,
            "D_size": int(m), "prec": prec,
            "seconds": round(time.time() - t0, 2)}


def decimal_stats_additive(Da, wta, Db, wtb, prec=90):
    """Exact additive Decimal metrics for a block product (coords A then B)."""
    getcontext().prec = prec + 12
    u1, ln1u, pi = dec_consts(prec)
    outs = {}
    for name, D, wt in (("A", Da, wta), ("B", Db, wtb)):
        W = [u1 ** int(w) for w in wt.tolist()]
        Z = sum(W, Decimal(0))
        pr = [w / Z for w in W]
        Ea = sum((p * Decimal(int(w)) for p, w in zip(pr, wt.tolist())), Decimal(0))
        Cfull = sum((p * p for p in pr), Decimal(0))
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
        outs[name] = dict(Ea=Ea, EP=EP, EL=EL, EC=EC_levels, Z=Z, Cfull=Cfull)
    Ea = outs["A"]["Ea"] + outs["B"]["Ea"]
    target = Ea * ln1u
    Z = outs["A"]["Z"] * outs["B"]["Z"]
    Cfull = outs["A"]["Cfull"] * outs["B"]["Cfull"]
    Rphi = outs["A"]["EP"] + outs["B"]["EP"] - target
    R2 = outs["A"]["EL"] + outs["B"]["EL"] - target
    RJ = sum((-x.ln() for x in outs["A"]["EC"]), Decimal(0)) + \
        sum((-x.ln() for x in outs["B"]["EC"]), Decimal(0)) - target
    Rfull = -Cfull.ln() - target
    return {"R_phi": Rphi, "R2": R2, "R_J": RJ, "R_full": Rfull,
            "Ea": Ea, "target": target, "Z": Z, "C_full": Cfull, "prec": prec}


def dec_to_str(d):
    return format(d, "f")


# ================================================================ hitting helpers
def hit_mask_coeffs(K):
    """For r x n K, return boolean hit array over all 7^r coefficient vectors."""
    r, n = K.shape
    tot = 7 ** r
    Hit = np.zeros(tot, dtype=bool)
    Coef = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int16)
    for j in range(n):
        v = (Coef.astype(np.int32) @ K[:, j].astype(np.int32)) % 7
        Hit |= (v == 3) | (v == 4)
    return Hit, Coef


def hitting_report(K):
    r, n = K.shape
    Hit, Coef = hit_mask_coeffs(K)
    return dict(r=r, n=n, total_nonzero=7 ** r - 1,
                bad_nonzero=int((~Hit[1:]).sum()),
                all_hit=bool(Hit[1:].all()))


def baseline_hitting_report():
    h21 = hitting_report(K21_NP)
    h9 = hitting_report(K9_NP)
    # factor outer OR: pair (c21, c9); zero pair excluded
    return dict(n21=h21, n9=h9)


if __name__ == "__main__":
    t0 = time.time()
    K = K30_BASE
    rr, piv = rref_mod7(K, n=30, r=10)
    print("K30 rref rank", len(piv) if piv else None, "piv", piv, "self", np.array_equal(np.asarray(rr) % 7, K))
    E = N21Engine()
    D21, wt21 = build_D21_direct()
    print("D21", len(D21), "stats", {k: round(v, 12) for k, v in stats_D(D21, wt21, n=21).items() if k in ("R_phi", "R2", "R_J", "R_full", "Ea")})
    D9, wt9 = build_D9_direct()
    print("D9", len(D9), "stats", {k: round(v, 12) for k, v in stats_D(D9, wt9, n=9).items() if k in ("R_phi", "R2", "R_J", "R_full", "Ea")})
    t1 = time.time()
    r21, D21m, wt21m = E.eval(K21_NP)
    print("n21 MITM eval", {k: round(v, 12) for k, v in r21.items() if k in ("R_phi", "R2", "R_J", "R_full", "Ea")}, "D", len(D21m), "sec", round(time.time() - t1, 3))
    print("D21 MITM equals direct set:", len(D21m) == len(D21))
    F = Factor30()
    print("coset9 min", F.min_coset9, "argmin", F.argmin_coset9, "second", F.second_coset9)
    print("elapsed", round(time.time() - t0, 2))
