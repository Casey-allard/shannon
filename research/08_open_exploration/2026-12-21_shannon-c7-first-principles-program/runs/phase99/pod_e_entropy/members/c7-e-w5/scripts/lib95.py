#!/usr/bin/env python3
"""Phase 95 c7-e-w1 library: n18 D2069 full coset spectrum + F2 mixing n27.

Extends the verified Phase94 w1 n30_lib (copied as lib94_copy.py) with the
current n18 D2069 record kernel K18, its MITM coset engine and the exact
FFT full coset spectrum over F7^6 (117,649 targets).
"""
from __future__ import annotations

import math
import time
from pathlib import Path

import numpy as np

import lib94_copy as L

P = 7
N18, R18 = 18, 6
N9, R9 = 9, 3
N27, R27 = 27, 9
SIZE18 = 7 ** 6
SHAPE18 = (7,) * 6
AXIS18 = [5 - i for i in range(6)]

# ---------------------------------------------------------------- current pins
K18 = [
    [1, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 3, 5, 2, 1, 0, 0],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 3, 2, 0, 0, 6, 0, 0],
    [0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 2, 0, 3, 0, 0, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 5, 0, 0, 3, 0, 0, 0, 0, 0, 0, 5],
    [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 5, 3],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 0, 0, 0, 5, 0, 0],
]
K18_NP = np.asarray(K18, dtype=np.int64) % 7
K9 = L.K9
K9_NP = L.K9_NP
PIV18 = [0, 1, 2, 3, 5, 9]
PIV9 = [0, 2, 4]
PIV27 = PIV18 + [18 + c for c in PIV9]
FREE18 = [c for c in range(18) if c not in set(PIV18)]
K27_BASE = L.blockdiag(K18_NP, K9_NP)
PIV27_BASE = L.rref_mod7(K27_BASE, n=27, r=9)[1]

BASE_RPHI18 = (
    "0.82014870366002816585776788957338087814640773477954704744644860953018034064742289529952539519511130678350725712462518431920911686214037846715245343510101151545073128790030479714176"
)
BASE_RPHI27 = (
    "1.23911399087673914426274184135993288820436368936666614206829564647499359169266428902904371873090347634032322146681108880061221287344795640826222399906062200307579236643454621346368408035713056644135701239402934061994506060708904505574060475687977207500390366935067614116044005876422544785050104350"
)
BASE_RPHI9 = L.BASE_RPHI9

U = L.U
LN1U = L.LN1U


# ---------------------------------------------------------------- n18 D and cosets
def build_D18_direct(K=None):
    if K is None:
        K = K18_NP
    return L.build_D_rref(K, 18, 6)


def build_D9_direct(K=None):
    if K is None:
        K = K9_NP
    return L.build_D_rref(K, 9, 3)


def build_D27_product(D18=None, wt18=None, D9=None, wt9=None):
    """Block product coordinates x=18 first, y=9 last (CURRENT n27 order)."""
    if D18 is None:
        D18, wt18 = build_D18_direct()
    if D9 is None:
        D9, wt9 = build_D9_direct()
    m18, m9 = len(D18), len(D9)
    D = np.empty((m18 * m9, 27), dtype=np.int8)
    D[:, :18] = np.repeat(D18, m9, axis=0)
    D[:, 18:] = np.tile(D9, (m18, 1))
    wt = (np.repeat(wt18.astype(np.int32), m9) +
          np.tile(wt9.astype(np.int32), m18)).astype(np.int16)
    return D, wt


class N18CosetEngine:
    """MITM coset builder A18(t) = {x in {-1,0,1}^18 : K18 x = t}.

    Split coordinates 9 + 9 (3^9 = 19683 each).  Same arithmetic as the
    verified Phase94 N21CosetEngine, with r=6 syndrome digits.
    """

    def __init__(self, K=None, r=6):
        self.K = K18_NP.copy() if K is None else np.asarray(K, dtype=np.int64) % 7
        self.r = r
        self.SIZE = 7 ** r
        self.NEG = L.build_neg_table(r)
        self.nL = 9
        n = self.K.shape[1]
        self.nR = n - self.nL
        self.TL = np.ascontiguousarray(L.ternary(self.nL))
        self.TR = np.ascontiguousarray(L.ternary(self.nR))
        self.TLm = np.ascontiguousarray(L.ternary_mod(self.nL).astype(np.int32))
        self.TRm = np.ascontiguousarray(L.ternary_mod(self.nR).astype(np.int32))
        self.WL = (self.TL != 0).sum(axis=1).astype(np.int16)
        self.WR = (self.TR != 0).sum(axis=1).astype(np.int16)
        KL = self.K[:, :self.nL].astype(np.int32)
        KR = self.K[:, self.nL:].astype(np.int32)
        SL = (self.TLm @ KL.T) % 7
        SR = (self.TRm @ KR.T) % 7
        self.SL = SL
        self.kL = L.encode_mod7(SL)
        self.kR = L.encode_mod7(SR)
        self.ordR = np.argsort(self.kR, kind='stable')
        self.skR = self.kR[self.ordR]

    def _add_code(self, a, b):
        out = np.zeros_like(a)
        mul = 1
        for _ in range(self.r):
            da = a % 7
            db = b % 7
            out += ((da + db) % 7) * mul
            a = a // 7
            b = b // 7
            mul *= 7
        return out

    def _sub_key(self, code):
        """keys of (t - SL[s]) componentwise, for all prefix rows."""
        tcode = np.full(self.kL.shape, int(code), dtype=np.int64)
        return self._add_code(tcode, self.NEG[self.kL])

    def coset_from_needs(self, need_key):
        lo = np.searchsorted(self.skR, need_key, 'left')
        hi = np.searchsorted(self.skR, need_key, 'right')
        cnt = (hi - lo).astype(np.int64)
        total = int(cnt.sum())
        if total == 0:
            return np.zeros((0, 18), dtype=np.int8), np.zeros(0, dtype=np.int16)
        repL = np.repeat(np.arange(len(self.kL), dtype=np.int64), cnt)
        cum = np.cumsum(cnt) - cnt
        within = np.arange(total, dtype=np.int64) - np.repeat(cum, cnt)
        idxR = np.repeat(lo, cnt) + within
        rowsR = self.ordR[idxR]
        D = np.empty((total, 18), dtype=np.int8)
        D[:, :self.nL] = self.TL[repL]
        D[:, self.nL:] = self.TR[rowsR]
        wt = (self.WL[repL].astype(np.int32) + self.WR[rowsR].astype(np.int32)).astype(np.int16)
        return D, wt

    def coset(self, tvec_or_code):
        if isinstance(tvec_or_code, (int, np.integer)):
            code = int(tvec_or_code)
        else:
            tvec = np.asarray(tvec_or_code, dtype=np.int64) % 7
            code = int(L.encode_mod7(tvec[None, :])[0])
        return self.coset_from_needs(self._sub_key(code))


# ---------------------------------------------------------------- FFT spectrum
def shift_arr(arr, k):
    """out(s) = arr(s + k) componentwise mod 7, indexed by little-endian code."""
    out = arr
    for i, ki in enumerate(k):
        ki = int(ki) % 7
        if ki:
            out = np.roll(out, -ki, axis=AXIS18[i])
    return out


def sy_mass_tables18(K):
    n = K.shape[1]
    u = U
    delta = np.zeros(SHAPE18)
    delta[(0,) * 6] = 1.0
    Pre = [delta]
    PreW = [np.zeros(SHAPE18)]
    for j in range(n):
        a = Pre[-1]
        aw = PreW[-1]
        k = K[:, j]
        ap = shift_arr(a, k)
        am = shift_arr(a, -k)
        nw = aw + u * (shift_arr(aw, k) + ap + shift_arr(aw, -k) + am)
        na = a + u * (ap + am)
        Pre.append(na)
        PreW.append(nw)
    Suf = [None] * (n + 1)
    Suf[n] = delta
    for lev in range(n - 1, -1, -1):
        a = Suf[lev + 1]
        k = K[:, lev]
        Suf[lev] = a + u * (shift_arr(a, k) + shift_arr(a, -k))
    return Pre, PreW, Suf


def spectrum_n18(K=None, verbose=True, precomp=None):
    """Full exact-arithmetic (float64) coset spectrum over all 7^6 targets."""
    if K is None:
        K = K18_NP
    K = np.asarray(K, dtype=np.int64) % 7
    n = K.shape[1]
    u = U
    u2 = u * u
    t0 = time.time()
    if precomp is None:
        Pre, PreW, Suf = sy_mass_tables18(K)
    else:
        Pre, PreW, Suf = precomp
    if verbose:
        print("DP tables sec", round(time.time() - t0, 2), flush=True)
    z = float(Suf[0][(0,) * 6])
    Tn = PreW[n]
    F_EP = np.zeros(SHAPE18, dtype=np.complex128)
    F_EL = np.zeros(SHAPE18, dtype=np.complex128)
    F_EC = [None] * n
    for lev in range(n):
        kvec = K[:, lev]
        s1 = Suf[lev + 1]
        sm = shift_arr(s1, kvec)
        sp = shift_arr(s1, -kvec)
        Dm = s1 + u * (sm + sp)
        Nm = s1 * s1 + u2 * (sm * sm + sp * sp)
        C = np.ones(SHAPE18)
        pos = Dm > 0
        C[pos] = Nm[pos] / (Dm[pos] * Dm[pos])
        C = np.clip(C, 1.0 / 7.0, 1.0)
        parent = Suf[lev]
        phi = L.phi_fast(C)
        f = parent * phi
        g = parent * (-np.log(C))
        h = parent * C
        Fp = np.fft.fftn(Pre[lev])
        F_EP += Fp * np.fft.fftn(f)
        F_EL += Fp * np.fft.fftn(g)
        F_EC[lev] = np.fft.ifftn(Fp * np.fft.fftn(h)).real
    EP = np.fft.ifftn(F_EP).real.ravel() / z
    EL = np.fft.ifftn(F_EL).real.ravel() / z
    Ea = (Tn / z).ravel()
    target = Ea * LN1U
    Rphi = EP - target
    R2 = EL - target
    RJ = np.zeros(SIZE18)
    for lev in range(n):
        ec = (F_EC[lev] / z).ravel()
        RJ += -np.log(np.maximum(ec, 1e-300))
    RJ = RJ - target
    a = np.zeros(SHAPE18)
    a[(0,) * 6] = 1.0
    for j in range(n):
        k = K[:, j]
        a = a + u2 * (shift_arr(a, k) + shift_arr(a, -k))
    Cfull = (a / (z * z)).ravel()
    Rfull = -np.log(np.maximum(Cfull, 1e-300)) - target
    if verbose:
        print("spectrum done sec", round(time.time() - t0, 2), flush=True)
    return dict(Rphi=Rphi, R2=R2, RJ=RJ, Rfull=Rfull, Ea=Ea, target=target,
                EP=EP, EL=EL, Cfull=Cfull, z=float(z),
                Pre=Pre, PreW=PreW, Suf=Suf)


def validate_spectrum(res, targets=(0, 1, 12345, 117648), K=None, verbose=True):
    """Check FFT spectrum against direct trie stats on given cosets."""
    if K is None:
        K = K18_NP
    eng = N18CosetEngine(K)
    out = []
    for tc in targets:
        tvec = np.array(L.decode_mod7(tc, 6), dtype=np.int64)
        rows, wt = eng.coset(tvec)
        r = L.stats_D(rows, wt, n=18)
        rec = dict(t=int(tc), size=int(len(rows)),
                   direct_Rphi=float(r['R_phi']), spec_Rphi=float(res['Rphi'][tc]),
                   diff_Rphi=float(res['Rphi'][tc] - r['R_phi']),
                   direct_R2=float(r['R2']), spec_R2=float(res['R2'][tc]))
        out.append(rec)
        if verbose:
            print(rec, flush=True)
    return out


# ---------------------------------------------------------------- F2 mixing helpers
class Factor27:
    """n27 F2 mixing evaluator: K_new=[[U,K18],[K9,0]], y=9 first, x=18 last.

    D = {(y,x): y in D9, x in A18(-U y)}.
    y-first trie => R_phi = R_phi9 + sum_{y in D9} p9(y) R_phi18(-U y).
    """

    def __init__(self, R18_table=None):
        self.D18, self.wt18 = build_D18_direct()
        self.D9, self.wt9 = build_D9_direct()
        self.UWT18 = U ** self.wt18.astype(np.float64)
        self.UWT9 = U ** self.wt9.astype(np.float64)
        self.B18 = float(self.UWT18.sum())
        self.B9 = float(self.UWT9.sum())
        self.R18 = L.stats_D(self.D18, self.wt18, n=18)
        self.R9 = L.stats_D(self.D9, self.wt9, n=9)
        self.Rphi18_table = R18_table
        self.neg18 = L.build_neg_table(6)

    def targets(self, Umat):
        """Targets t_y = -U y mod 7 (47 x 6) and their codes."""
        Umat = np.asarray(Umat, dtype=np.int64) % 7
        tgt = (-(self.D9.astype(np.int64) @ Umat.T)) % 7
        tc = L.encode_mod7(tgt)
        return tgt, tc

    def eval_formula(self, Umat, R18_table=None):
        if R18_table is not None:
            self.Rphi18_table = R18_table
        tgt, tc = self.targets(Umat)
        p = self.UWT9 / self.B9
        return float(self.R9['R_phi'] + p @ self.Rphi18_table[tc]), tc, tgt

    def build_D_F2(self, Umat, eng18=None, coset_builder=None):
        """Direct D build in y-first order (9 y coords then 18 x coords)."""
        Umat = np.asarray(Umat, dtype=np.int64) % 7
        if coset_builder is None:
            if eng18 is None:
                eng18 = N18CosetEngine()
            coset_builder = eng18.coset
        tgt = (-(self.D9.astype(np.int64) @ Umat.T)) % 7
        tc = L.encode_mod7(tgt)
        uniq = {}
        for i, k in enumerate(tc.tolist()):
            uniq.setdefault(int(k), []).append(i)
        partsA, partsB, wts = [], [], []
        for k, ys in uniq.items():
            A, wA = coset_builder(int(k))
            if len(A) == 0:
                continue
            m = len(A)
            for yi in ys:
                partsA.append(A)
                partsB.append(np.tile(self.D9[yi], (m, 1)))
                wts.append(wA.astype(np.int32) + int(self.wt9[yi]))
        DA = np.concatenate(partsA)
        DB = np.concatenate(partsB)
        D = np.empty((len(DA), 27), dtype=np.int8)
        D[:, :9] = DB          # y first
        D[:, 9:] = DA          # x last
        wt = np.concatenate(wts).astype(np.int16)
        return D, wt


def d9_report():
    D9, wt9 = build_D9_direct()
    rep = dict(size=int(len(D9)), hist={int(k): int(v) for k, v in zip(*np.unique(wt9, return_counts=True))})
    # per-coordinate zero/nonzero counts and weighted masses
    w = U ** wt9.astype(np.float64)
    Z = float(w.sum())
    coord = []
    for j in range(9):
        yj = D9[:, j]
        m0 = float(w[yj == 0].sum())
        mp = float(w[yj == 1].sum())
        mm = float(w[yj == -1].sum())
        coord.append(dict(j=j, n0=int((yj == 0).sum()), np=int((yj == 1).sum()),
                          nm=int((yj == -1).sum()), p0=m0 / Z, pp=mp / Z, pm=mm / Z))
    rep['coord'] = coord
    return rep


# ================================================================ generic FFT spectrum
# Record kernels for smaller factors (read-only external records pinned in
# Phase89/90/94 baseline data).
K12 = [
    [1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
    [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0],
]
K12_NP = np.asarray(K12, dtype=np.int64) % 7
K15 = [
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3],
]
K15_NP = np.asarray(K15, dtype=np.int64) % 7


def spectrum_generic(K, r=None, verbose=False, check_hit=False):
    """Full coset spectrum for rank-r hitting K (r x n) via FFT over F7^r.

    Validated against coset_spectrum21.py for n21 and direct stats_D.
    Returns dict of arrays indexed by little-endian syndrome code.
    """
    K = np.asarray(K, dtype=np.int64) % 7
    if r is None:
        r = K.shape[0]
    n = K.shape[1]
    size = 7 ** r
    shape = (7,) * r
    axis = [r - 1 - i for i in range(r)]

    def sh(arr, k):
        out = arr
        for i, ki in enumerate(k):
            ki = int(ki) % 7
            if ki:
                out = np.roll(out, -ki, axis=axis[i])
        return out

    u = U
    u2 = u * u
    t0 = time.time()
    delta = np.zeros(shape)
    delta[(0,) * r] = 1.0
    Pre = [delta]
    PreW = [np.zeros(shape)]
    for j in range(n):
        a = Pre[-1]
        aw = PreW[-1]
        k = K[:, j]
        ap = sh(a, k)
        am = sh(a, -k)
        nw = aw + u * (sh(aw, k) + ap + sh(aw, -k) + am)
        na = a + u * (ap + am)
        Pre.append(na)
        PreW.append(nw)
    Suf = [None] * (n + 1)
    Suf[n] = delta
    for lev in range(n - 1, -1, -1):
        a = Suf[lev + 1]
        k = K[:, lev]
        Suf[lev] = a + u * (sh(a, k) + sh(a, -k))
    z = float(Suf[0][(0,) * r])
    Tn = PreW[n]
    F_EP = np.zeros(shape, dtype=np.complex128)
    F_EL = np.zeros(shape, dtype=np.complex128)
    F_EC = [None] * n
    for lev in range(n):
        kvec = K[:, lev]
        s1 = Suf[lev + 1]
        sm = sh(s1, kvec)
        sp = sh(s1, -kvec)
        Dm = s1 + u * (sm + sp)
        Nm = s1 * s1 + u2 * (sm * sm + sp * sp)
        C = np.ones(shape)
        pos = Dm > 0
        C[pos] = Nm[pos] / (Dm[pos] * Dm[pos])
        C = np.clip(C, 1.0 / 7.0, 1.0)
        parent = Suf[lev]
        phi = L.phi_fast(C)
        f = parent * phi
        g = parent * (-np.log(C))
        h = parent * C
        Fp = np.fft.fftn(Pre[lev])
        F_EP += Fp * np.fft.fftn(f)
        F_EL += Fp * np.fft.fftn(g)
        F_EC[lev] = np.fft.ifftn(Fp * np.fft.fftn(h)).real
    EP = np.fft.ifftn(F_EP).real.ravel() / z
    EL = np.fft.ifftn(F_EL).real.ravel() / z
    Ea = (Tn / z).ravel()
    target = Ea * LN1U
    Rphi = EP - target
    R2 = EL - target
    EC_levels = [(F_EC[lev] / z).ravel() for lev in range(n)]
    RJ = -np.sum(np.log(np.maximum(np.stack(EC_levels, axis=0), 1e-300)), axis=0) - target
    a = np.zeros(shape)
    a[(0,) * r] = 1.0
    for j in range(n):
        k = K[:, j]
        a = a + u2 * (sh(a, k) + sh(a, -k))
    Cfull = (a / (z * z)).ravel()
    Rfull = -np.log(np.maximum(Cfull, 1e-300)) - target
    if verbose:
        print("generic spectrum r", r, "n", n, "sec", round(time.time() - t0, 2), flush=True)
    return dict(Rphi=Rphi, R2=R2, RJ=RJ, Rfull=Rfull, Ea=Ea, target=target,
                EP=EP, EL=EL, Cfull=Cfull, z=float(z), EC_levels=EC_levels,
                r=r, n=n, size=size)


def coset_table_small(K, r):
    """Direct ternary enumeration coset stats for small n (n<=15)."""
    K = np.asarray(K, dtype=np.int64) % 7
    n = K.shape[1]
    T = L.ternary(n)
    Tm = L.ternary_mod(n).astype(np.int32)
    S = (Tm @ K.T.astype(np.int32)) % 7
    code = L.encode_mod7(S)
    wt = (T != 0).sum(axis=1).astype(np.int16)
    out = []
    for c in range(7 ** r):
        idx = np.flatnonzero(code == c)
        rows = T[idx]
        w = wt[idx]
        st = L.stats_D(rows, w, n=n)
        out.append(st)
    return out


# coordinate statistics of D_B for mixing into n21
def coord_stats(D, wt):
    w = U ** wt.astype(np.float64)
    Z = float(w.sum())
    out = []
    n = D.shape[1]
    for j in range(n):
        yj = D[:, j]
        out.append(dict(j=j,
                        p0=float(w[yj == 0].sum() / Z),
                        pp=float(w[yj == 1].sum() / Z),
                        pm=float(w[yj == -1].sum() / Z),
                        pnz=float(w[yj != 0].sum() / Z),
                        n0=int((yj == 0).sum()),
                        np=int((yj == 1).sum()),
                        nm=int((yj == -1).sum())))
    return dict(size=int(len(D)), Z=Z, coord=out)


# ================================================================ generic F2 mixing
K3_NP = np.asarray([[1, 2, 3]], dtype=np.int64)
K6_RAW = np.asarray([[0, 0, 0, 1, 2, 3], [3, 1, 2, 0, 0, 1]], dtype=np.int64)
K6_NP = np.asarray(L.rref_mod7(K6_RAW, n=6, r=2)[0], dtype=np.int64) % 7

FACTOR_KERNELS = {
    3: K3_NP,
    6: K6_NP,
    9: K9_NP,
    12: K12_NP,
    15: K15_NP,
    18: K18_NP,
    21: L.K21_NP,
}


def build_factor_D(name):
    """Return (D, wt, R_phi, r, n) for a named factor record."""
    if name == 'n24':
        K24 = L.blockdiag(L.K21_NP, K3_NP)
        D21, wt21 = L.build_D_rref(L.K21_NP, 21, 7)
        D3, wt3 = L.build_D_rref(K3_NP, 3, 1)
        D = np.empty((len(D21) * len(D3), 24), dtype=np.int8)
        D[:, :21] = np.repeat(D21, len(D3), axis=0)
        D[:, 21:] = np.tile(D3, (len(D21), 1))
        wt = (np.repeat(wt21.astype(np.int32), len(D3)) +
              np.tile(wt3.astype(np.int32), len(D21))).astype(np.int16)
        return dict(K=K24, D=D, wt=wt, r=8, n=24)
    if name == 'n27':
        D18, wt18 = build_D18_direct()
        D9, wt9 = build_D9_direct()
        D = np.empty((len(D18) * len(D9), 27), dtype=np.int8)
        D[:, :18] = np.repeat(D18, len(D9), axis=0)
        D[:, 18:] = np.tile(D9, (len(D18), 1))
        wt = (np.repeat(wt18.astype(np.int32), len(D9)) +
              np.tile(wt9.astype(np.int32), len(D18))).astype(np.int16)
        return dict(K=K27_BASE, D=D, wt=wt, r=9, n=27)
    if name == 'n30new':
        return build_D30new()
    n = int(name[1:]) if name.startswith('n') else int(name)
    K = FACTOR_KERNELS[n]
    return make_D_from_K(K)


def make_D_from_K(K):
    K = np.asarray(K, dtype=np.int64) % 7
    r = K.shape[0]
    n = K.shape[1]
    D, wt = L.build_D_rref(K, n, r)
    return dict(K=K, D=D, wt=wt, r=r, n=n)


def mix_rows(U, K_A, K_B):
    """K_new = [[U, K_A],[K_B, 0]]; y=B block first, x=A block last."""
    U = np.asarray(U, dtype=np.int64) % 7
    K_A = np.asarray(K_A, dtype=np.int64) % 7
    K_B = np.asarray(K_B, dtype=np.int64) % 7
    rA, nA = K_A.shape
    rB, nB = K_B.shape
    assert U.shape == (rA, nB)
    K = np.zeros((rA + rB, nB + nA), dtype=np.int64)
    K[:rA, :nB] = U
    K[:rA, nB:] = K_A
    K[rA:, :nB] = K_B
    return K


def mix_targets(U, D_B):
    U = np.asarray(U, dtype=np.int64) % 7
    tgt = (-(D_B.astype(np.int64) @ U.T)) % 7
    return tgt, L.encode_mod7(tgt)


def eval_mix_formula(U, D_B, wt_B, R_A_table, R_B_phi, rA):
    """R_phi = R_B + sum_y p_B(y) R_A(-U y); returns R, codes, target_vec."""
    tgt, tc = mix_targets(U, D_B)
    p = L.U ** wt_B.astype(np.float64)
    p = p / p.sum()
    tgt = np.asarray(tgt, dtype=np.int64)
    tc = np.asarray(tc, dtype=np.int64)
    return float(R_B_phi + p @ R_A_table[tc]), tc, tgt, p


def build_D30new():
    """Explicit D of the Phase94 improved n30 code [[U,K21],[K9,0]]."""
    Umat = np.zeros((7, 9), dtype=np.int64)
    Umat[:, 5] = (-np.array([0, 0, 3, 0, 0, 6, 0], dtype=np.int64)) % 7
    K = mix_rows(Umat, L.K21_NP, K9_NP)
    # build D via cosets of K21 for the three targets 0, +t*, -t*
    D9, wt9 = build_D9_direct()
    tgt = (-(D9.astype(np.int64) @ Umat.T)) % 7
    tc = L.encode_mod7(tgt)
    E = L.N21CosetEngine()
    uniq = {}
    for i, k in enumerate(tc.tolist()):
        uniq.setdefault(int(k), []).append(i)
    partsA, partsB, wts = [], [], []
    for k, ys in uniq.items():
        A_coset, wA = E.coset(int(k))
        for yi in ys:
            partsA.append(A_coset)
            partsB.append(np.tile(D9[yi], (len(A_coset), 1)))
            wts.append(wA.astype(np.int32) + int(wt9[yi]))
    DA = np.concatenate(partsA)
    DB = np.concatenate(partsB)
    D = np.empty((len(DA), 30), dtype=np.int8)
    D[:, :9] = DB
    D[:, 9:] = DA
    wt = np.concatenate(wts).astype(np.int16)
    return dict(K=K, D=D, wt=wt, r=10, n=30)
