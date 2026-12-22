#!/usr/bin/env python3
"""Phase 96 c7-e-w3: own independent library for F2 mixing, factor D tables,
coset engines, full coset spectra and exact Decimal metrics.

No peer code is imported.  The basic GF(7)/MITM/trie/Decimal routines are
this member's own Phase95 `own_lib.py`/`mitm30_lib.py` (copied into this
member directory); everything new (factor matrices, coset engines, full
spectrum, F2 builders) is written here.
"""
from __future__ import annotations
import math, time, os
from pathlib import Path
import numpy as np

import own_lib as O
import mitm30_lib as MC

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CACHE = OUT / "_dcache"
CACHE.mkdir(parents=True, exist_ok=True)
P = 7
U1 = O.U1
LN1U = O.LN1U

# ---------------- pinned factor matrices (from the Phase95 brief/records) ----
K3 = np.array([[1, 2, 3]], dtype=np.int64)
K6 = np.array([
    [1, 0, 3, 4, 6, 2],
    [0, 1, 0, 3, 2, 0]], dtype=np.int64)
K9 = np.array([
    [1, 4, 0, 5, 0, 6, 1, 6, 4],
    [0, 0, 1, 0, 0, 1, 0, 3, 5],
    [0, 0, 0, 0, 1, 4, 2, 4, 6]], dtype=np.int64)
K12 = np.array([
    [1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
    [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0]], dtype=np.int64)
K15 = np.array([
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3]], dtype=np.int64)
K18 = np.array([
    [1, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 3, 5, 2, 1, 0, 0],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 3, 2, 0, 0, 6, 0, 0],
    [0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 2, 0, 3, 0, 0, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 5, 0, 0, 3, 0, 0, 0, 0, 0, 0, 5],
    [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 5, 3],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 0, 0, 0, 5, 0, 0]], dtype=np.int64)
K21 = np.array([
    [1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 5, 0, 1, 0, 4, 3, 2],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, 0, 2, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 5, 0, 0, 4, 0, 1, 0, 0, 0, 0, 5],
    [0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 0, 0, 4, 0, 0, 5, 6, 1, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 3, 0, 0, 0]], dtype=np.int64)

TSTAR12 = np.array([0, 0, 0, 5], dtype=np.int64)
TSTAR21 = np.array([0, 0, 3, 0, 0, 6, 0], dtype=np.int64)
TSTAR = {12: TSTAR12, 21: TSTAR21}
RN = {3: 1, 6: 2, 9: 3, 12: 4, 15: 5, 18: 6, 21: 7}

def blockdiag(*Ks):
    rows = []
    off = 0
    ntot = sum(K.shape[1] for K in Ks)
    for K in Ks:
        r, n = K.shape
        M = np.zeros((r, ntot), dtype=np.int64)
        M[:, off:off + n] = K % P
        rows.append(M)
        off += n
    return np.vstack(rows)

K24 = blockdiag(K21, K3)
K27 = blockdiag(K18, K9)
U30 = np.zeros((7, 9), dtype=np.int64)
U30[:, 5] = (-TSTAR21) % P
K30 = np.vstack([np.hstack([U30, K21]),
                 np.hstack([K9, np.zeros((3, 21), dtype=np.int64)])])
K = {3: K3, 6: K6, 9: K9, 12: K12, 15: K15, 18: K18, 21: K21,
     24: K24, 27: K27, 30: K30}
# names used in the eight Phase95 records
NAME = {3: "n3", 6: "n6", 9: "n9", 12: "n12", 15: "n15", 18: "n18",
        21: "n21", 24: "n24", 27: "n27", 30: "n30new"}


def rank_piv(K):
    return O.rank_gf7(K), O.rref_gf7(K)[1]


def key7(V):
    """Base-7 code, first coordinate least significant."""
    V = np.mod(np.asarray(V, dtype=np.int64), P)
    if V.ndim == 1:
        V = V[None, :]
    out = np.zeros(V.shape[0], dtype=np.int64)
    mul = 1
    for i in range(V.shape[1]):
        out += V[:, i] * mul
        mul *= P
    return out


def ternary_mod(m):
    """All rows of {0,+-1}^m (as mod-7 ints 0/1/6), base-3 order."""
    T = MC.trits_signed_range(0, 3 ** m, m)
    Tm = np.where(T == -1, 6, T).astype(np.int64)
    return T, Tm


class CosetEngine:
    """T_K(t) = {x in {0,+-1}^n : K x = t} by exact MITM on all trits."""
    def __init__(self, Kmat, split=None):
        Kmat = np.asarray(Kmat, dtype=np.int64) % P
        self.K = Kmat
        self.r, self.m = Kmat.shape
        if split is None:
            split = (self.m // 2, self.m - self.m // 2)
        self.a, self.b = split
        self.TL = MC.trits_signed_range(0, 3 ** self.a, self.a)
        self.TR = MC.trits_signed_range(0, 3 ** self.b, self.b)
        self.WL = (self.TL != 0).sum(axis=1).astype(np.int16)
        self.WR = (self.TR != 0).sum(axis=1).astype(np.int16)
        Lm = np.where(self.TL == -1, 6, self.TL).astype(np.int64)
        Rm = np.where(self.TR == -1, 6, self.TR).astype(np.int64)
        self.kL = key7((Lm @ Kmat[:, :self.a].T) % P)
        self.kR = key7((Rm @ Kmat[:, self.a:].T) % P)
        self.ordR = np.argsort(self.kR, kind="stable")
        self.skR = self.kR[self.ordR]
        self.cache = {}

    def coset(self, target):
        t = np.asarray(target, dtype=np.int64).reshape(self.r) % P
        tk = int(key7(t[None, :])[0])
        if tk in self.cache:
            return self.cache[tk]
        S_L = self.kL
        # componentwise (t - sL) mod 7 via digit arithmetic
        need = np.empty((len(S_L), self.r), dtype=np.int64)
        tt = t.copy()
        for i in range(self.r):
            need[:, i] = (tt[i] - (S_L % P)) % P
            S_L = S_L // P
        nk = key7(need)
        lo = np.searchsorted(self.skR, nk, side="left")
        hi = np.searchsorted(self.skR, nk, side="right")
        cnt = (hi - lo).astype(np.int64)
        sel = np.nonzero(cnt > 0)[0]
        total = int(cnt.sum())
        if total == 0:
            out = np.zeros((0, self.m), dtype=np.int8)
            wt = np.zeros(0, dtype=np.int16)
        else:
            rep = np.repeat(sel, cnt[sel])
            starts = np.repeat(lo[sel], cnt[sel])
            cum = np.cumsum(cnt[sel]) - cnt[sel]
            within = np.arange(total, dtype=np.int64) - np.repeat(cum, cnt[sel])
            ridx = self.ordR[starts + within]
            out = np.empty((total, self.m), dtype=np.int8)
            out[:, :self.a] = self.TL[rep]
            out[:, self.a:] = self.TR[ridx]
            wt = (self.WL[rep].astype(np.int32) + self.WR[ridx].astype(np.int32)).astype(np.int16)
        if len(self.cache) < 256:
            self.cache[tk] = (out, wt)
        return out, wt


def cartesian(D1, wt1, D2, wt2):
    n1, n2 = D1.shape[1], D2.shape[1]
    m1, m2 = len(D1), len(D2)
    D = np.empty((m1 * m2, n1 + n2), dtype=np.int8)
    D[:, :n1] = np.repeat(D1, m2, axis=0)
    D[:, n1:] = np.tile(D2, (m1, 1))
    wt = (np.repeat(wt1.astype(np.int32), m2) +
          np.tile(wt2.astype(np.int32), m1)).astype(np.int16)
    return D, wt


def build_D(name, cache=True, verbose=False):
    """Build D_B (rows in {0,+-1}^n with K_B d=0) and weights w=u^wt."""
    name = str(name)
    fn = CACHE / f"D_{name}.npz"
    if cache and fn.exists():
        z = np.load(fn)
        return z["D"], z["wt"], {"from_cache": True, "size": int(len(z["D"]))}
    t0 = time.time()
    if name == "n3":
        D, wt, _ = MC.mitm_D_chunked(K3, split=(1, 2), chunk=1 << 18)
    elif name == "n6":
        D, wt, _ = MC.mitm_D_chunked(K6, split=(3, 3), chunk=1 << 18)
    elif name == "n9":
        D, wt, _ = MC.mitm_D_chunked(K9, split=(4, 5), chunk=1 << 18)
    elif name == "n12":
        D, wt, _ = MC.mitm_D_chunked(K12, split=(6, 6), chunk=1 << 18)
    elif name == "n15":
        D, wt, _ = MC.mitm_D_chunked(K15, split=(7, 8), chunk=1 << 18)
    elif name == "n18":
        D, wt, _ = MC.mitm_D_chunked(K18, split=(9, 9), chunk=1 << 18)
    elif name == "n21":
        D, wt, _ = MC.mitm_D_chunked(K21, split=(10, 11), chunk=1 << 18)
    elif name == "n24":
        D21, w21, _ = build_D("n21", cache=cache)
        D3, w3, _ = build_D("n3", cache=cache)
        D, wt = cartesian(D21, w21, D3, w3)
    elif name == "n27":
        D18, w18, _ = build_D("n18", cache=cache)
        D9, w9, _ = build_D("n9", cache=cache)
        D, wt = cartesian(D18, w18, D9, w9)
    elif name == "n30new":
        D9, w9, _ = build_D("n9", cache=cache)
        eng = CosetEngine(K21)
        parts, wts = [], []
        cache_c = {}
        for i in range(len(D9)):
            t = (-(U30 @ D9[i].astype(np.int64))) % P
            tk = tuple(int(x) for x in t.tolist())
            if tk not in cache_c:
                cache_c[tk] = eng.coset(t)
            X, wX = cache_c[tk]
            blk = np.empty((len(X), 30), dtype=np.int8)
            blk[:, :9] = D9[i]
            blk[:, 9:] = X
            parts.append(blk)
            wts.append(wX.astype(np.int32) + int(w9[i]))
        D = np.concatenate(parts).astype(np.int8)
        wt = np.concatenate(wts).astype(np.int16)
    else:
        raise KeyError(name)
    info = {"size": int(len(D)), "sec": round(time.time() - t0, 2)}
    if verbose:
        print("build_D", name, info, flush=True)
    if cache:
        np.savez(fn, D=D, wt=wt)
    return D, wt, info


def weight_hist(wt):
    vals, cnt = np.unique(wt, return_counts=True)
    return {int(a): int(b) for a, b in zip(vals, cnt)}


def lex_digest(D):
    import hashlib
    D = np.asarray(D, dtype=np.int8)
    vv = D.view(np.dtype((np.void, D.dtype.itemsize * D.shape[1]))).ravel()
    v = D[np.argsort(vv, kind="stable")]
    h = hashlib.sha256()
    h.update(np.ascontiguousarray(v).tobytes())
    h.update(str(v.shape).encode())
    return h.hexdigest()


# ---------------- vectorised phi and full coset spectrum -------------------
def phi_vec(C):
    C = np.asarray(C, dtype=np.float64)
    out = np.empty(C.shape, dtype=np.float64)
    lo = C <= 1.0 / 7.0 + 1e-15
    hi = C >= 1.0 - 1e-15
    out[hi] = 0.0
    out[lo] = math.log(7.0)
    mid = ~(lo | hi)
    if np.any(mid):
        Cm = C[mid]
        m = np.full(Cm.shape, 7, dtype=np.int64)
        for mm in range(6, 1, -1):
            m = np.where(Cm >= 1.0 / mm - 1e-15, mm, m)
        mf = m.astype(np.float64)
        V = np.maximum(mf * Cm - 1.0, 0.0)
        dd = np.sqrt(V / (mf - 1.0))
        a = np.clip((1.0 - (mf - 1.0) * dd) / mf, 0.0, 1.0)
        b = np.clip(a + dd, 0.0, 1.0)
        ent = np.where(b > 0.0, -(mf - 1.0) * b * np.log(np.maximum(b, 1e-300)), 0.0)
        ent = ent + np.where(a > 0.0, -a * np.log(np.maximum(a, 1e-300)), 0.0)
        out[mid] = ent
    return out


def _shift(arr, k, axes):
    out = arr
    for i, ki in enumerate(k):
        ki = int(ki) % P
        if ki:
            out = np.roll(out, -ki, axis=axes[i])
    return out


def coset_spectrum(Kmat, verbose=True):
    """Fresh independent full coset spectrum (float64 FFT DP).

    Returns Rphi, R2, Ea, target, sizes, Rfull arrays indexed by base-7 code
    with first coordinate LEAST significant (key7 convention).
    """
    Kmat = np.asarray(Kmat, dtype=np.int64) % P
    r, n = Kmat.shape
    shape = (P,) * r
    axes = [r - 1 - i for i in range(r)]  # digit i LSB -> numpy axis r-1-i
    t0 = time.time()
    delta = np.zeros(shape)
    delta[(0,) * r] = 1.0
    Suf = [None] * (n + 1)
    Suf[n] = delta
    for lev in range(n - 1, -1, -1):
        a = Suf[lev + 1]
        k = Kmat[:, lev]
        Suf[lev] = a + U1 * (_shift(a, k, axes) + _shift(a, -k, axes))
    ztab = Suf[0]
    z0 = float(ztab[(0,) * r])
    zrel = float((ztab.max() - ztab.min()) / max(z0, 1e-300))
    F_EP = np.zeros(shape, dtype=np.complex128)
    F_EL = np.zeros(shape, dtype=np.complex128)
    F_EC = []
    Pre = delta.copy()
    PreW = np.zeros(shape)
    for lev in range(n):
        k = Kmat[:, lev]
        s1 = Suf[lev + 1]
        sm = _shift(s1, k, axes)
        sp = _shift(s1, -k, axes)
        Dm = s1 + U1 * (sm + sp)
        Nm = s1 * s1 + (U1 * U1) * (sm * sm + sp * sp)
        C = np.ones(shape)
        pos = Dm > 0
        C[pos] = Nm[pos] / (Dm[pos] * Dm[pos])
        C = np.clip(C, 1.0 / 7.0, 1.0)
        parent = Suf[lev]
        f = parent * phi_vec(C)
        g = parent * (-np.log(C))
        h = parent * C
        Fp = np.fft.fftn(Pre)
        F_EP += Fp * np.fft.fftn(f)
        F_EL += Fp * np.fft.fftn(g)
        F_EC.append(np.fft.ifftn(Fp * np.fft.fftn(h)).real)
        sh = _shift(Pre, k, axes)
        shm = _shift(Pre, -k, axes)
        PreW = PreW + U1 * (_shift(PreW, k, axes) + _shift(PreW, -k, axes) + sh + shm)
        Pre = Pre + U1 * (sh + shm)
        if verbose and (lev % 5 == 4 or lev == n - 1):
            print(f"  spectrum n={n} lev {lev+1}/{n} {time.time()-t0:.2f}s", flush=True)
    EPn = np.fft.ifftn(F_EP).real.ravel()
    ELn = np.fft.ifftn(F_EL).real.ravel()
    Zt = Pre.ravel().real
    Tn = PreW.ravel().real
    Ea = Tn / Zt
    target = Ea * LN1U
    Rphi = EPn / Zt - target
    R2 = ELn / Zt - target
    RJ = np.zeros(P ** r)
    for lev in range(n):
        ec = (F_EC[lev] / ztab).ravel()
        RJ += -np.log(np.maximum(ec, 1e-300))
    RJ = RJ - target
    sz = np.zeros(shape, dtype=np.int64)
    sz[(0,) * r] = 1
    for j in range(n):
        k = Kmat[:, j]
        sz = sz + _shift(sz, k, axes) + _shift(sz, -k, axes)
    sizes = sz.ravel()
    return dict(Rphi=Rphi, R2=R2, RJ=RJ, Ea=Ea, target=target, sizes=sizes,
                Z=Zt, z0=z0, zrel=zrel, shape=shape, r=r, n=n,
                sec=round(time.time() - t0, 2))


def dec_u_prec(prec):
    return O.dec_u(prec)


def mix_probabilities(D, wt, prec=300):
    """Exact Decimal probabilities p_B(y)=u^{wt(y)}/Z_B and moments."""
    from decimal import Decimal, getcontext
    getcontext().prec = prec
    u = O.dec_u(prec)
    ln1u = -u.ln()
    wt = np.asarray(wt, dtype=np.int64)
    n = len(wt)
    upow = [Decimal(1)]
    for _ in range(int(wt.max()) + 1):
        upow.append(upow[-1] * u)
    w = [upow[int(t)] for t in wt.tolist()]
    Z = sum(w, Decimal(0))
    p = [x / Z for x in w]
    Ea = sum((Decimal(int(t)) * pi for pi, t in zip(p, wt.tolist())), Decimal(0))
    target = Ea * ln1u
    Cfull = sum((pi * pi for pi in p), Decimal(0))
    return dict(u=u, ln1u=ln1u, upow=upow, w=w, Z=Z, p=p, Ea=Ea,
                target=target, Cfull=Cfull, n=n)


def mixture_Rphi_decimal(R_B, p_y, R_of_y, prec=300):
    """R_phi = R_B + sum_y p_y * R_A(t_y), exact Decimal; R_of_y Decimals."""
    getcontext().prec = prec
    s = sum((pi * ri for pi, ri in zip(p_y, R_of_y)), Decimal(0))
    return R_B + s
