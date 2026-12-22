#!/usr/bin/env python3
"""p95-w2 independent toolkit: codes, full coset spectra via FFT, MITM cosets.

Phase95 pod E member c7-e-w2.  All writes stay under this member directory.
Reuses only the basic exact F7 / D / trie helpers of Phase94 w2 (lib91.py);
the coset-spectrum FFT engine and the MITM coset engine here are written
fresh for Phase95 and independently validated against direct trie_stats.
"""
from __future__ import annotations
import math, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
# Phase94 w2 scripts (read-only reuse of basic exact helpers)
ROOT_RUNS = HERE.parents[4]          # .../runs
P94W2 = ROOT_RUNS / "phase94" / "pod_e_entropy" / "members" / "c7-e-w2" / "scripts"
if str(P94W2) not in sys.path:
    sys.path.insert(0, str(P94W2))
import lib91 as BASE

P = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U1)
LN7 = math.log(7.0)
INV7 = [0, 1, 4, 5, 2, 3, 6]

# ---------------- current records (Phase95 brief) -------------------------
K9 = np.array([
    [1, 4, 0, 5, 0, 6, 1, 6, 4],
    [0, 0, 1, 0, 0, 1, 0, 3, 5],
    [0, 0, 0, 0, 1, 4, 2, 4, 6],
], dtype=np.int64)

K18 = np.array([
    [1, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 3, 5, 2, 1, 0, 0],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 3, 2, 0, 0, 6, 0, 0],
    [0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 2, 0, 3, 0, 0, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 5, 0, 0, 3, 0, 0, 0, 0, 0, 0, 5],
    [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 5, 3],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 0, 0, 0, 5, 0, 0],
], dtype=np.int64)

K21 = np.array([
    [1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 5, 0, 1, 0, 4, 3, 2],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, 0, 2, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 5, 0, 0, 4, 0, 1, 0, 0, 0, 0, 5],
    [0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 0, 0, 4, 0, 0, 5, 6, 1, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 3, 0, 0, 0],
], dtype=np.int64)

# other factor records (Phase79/90 data)
K6 = np.array([
    [1, 0, 3, 4, 6, 2],
    [0, 1, 0, 3, 2, 0],
], dtype=np.int64)
K12 = np.array([
    [1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
    [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0],
], dtype=np.int64)
K15 = np.array([
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3],
], dtype=np.int64)

R9_BASE_FLOAT = 0.41896528721670934
R18_BASE_FLOAT = 0.8201487036600282
R21_BASE_FLOAT = 0.9468978101681192
R27_BASE = 1.2391139908767391
R30_NEW = 1.3656332195674501


def ternary_table(k, dtype=np.int8):
    idx = np.arange(3 ** k, dtype=np.int64)
    T = np.empty((3 ** k, k), dtype=dtype)
    for i in range(k):
        T[:, i] = ((idx // (3 ** i)) % 3 - 1).astype(dtype)
    return T


def encode_mod7(V):
    V = np.mod(np.asarray(V, dtype=np.int64), 7)
    key = np.zeros(V.shape[:-1], dtype=np.int64)
    p = 1
    for i in range(V.shape[-1]):
        key += V[..., i] * p
        p *= 7
    return key


def decode_mod7(key, r):
    key = np.asarray(key, dtype=np.int64)
    V = np.empty(key.shape + (r,), dtype=np.int64)
    k = key.copy()
    for i in range(r):
        V[..., i] = k % 7
        k //= 7
    return V


def rank_mod7(K):
    A, piv = BASE.rref_mod7(np.asarray(K, dtype=np.int64) % 7)
    return len(piv), piv


def hist_dict(wt):
    out = {}
    for k, v in zip(*np.unique(np.asarray(wt), return_counts=True)):
        out[str(int(k))] = int(v)
    return out


# ---------------- full coset spectrum via FFT -----------------------------
def _shift(arr, k, axes):
    """out(s) = arr(s + k), componentwise mod 7; arr indexed by base-7 code."""
    out = arr
    for i, ki in enumerate(k):
        ki = int(ki) % 7
        if ki:
            out = np.roll(out, -ki, axis=axes[i])
    return out


def phi_vec(C):
    """min entropy of a distribution with collision probability C (float)."""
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
        a = np.clip((1.0 - (mf - 1.0) * d) / mf, 0.0, 1.0)
        b = np.clip(a + d, 0.0, 1.0)
        ent = np.where(b > 0.0, -(mf - 1.0) * b * np.log(np.maximum(b, 1e-300)), 0.0)
        ent = ent + np.where(a > 0.0, -a * np.log(np.maximum(a, 1e-300)), 0.0)
        out[mid] = ent
    return out


def coset_spectrum(K, verbose=False):
    """Full R_phi(t), R2(t), R_J(t), R_full(t), Ea(t), size(t) for t in F7^r.

    K is r x n over F7.  Weights u^{wt(d)} on d in {-1,0,1}^n with K d = t.
    Hitting => Z(t) constant; we still divide elementwise by Z(t) so the
    formula is valid for any surjective K.
    """
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    shape = (7,) * r
    axes = [r - 1 - i for i in range(r)]   # digit i little-endian -> numpy axis
    t0 = time.time()
    delta = np.zeros(shape)
    delta[(0,) * r] = 1.0

    # suffix mass tables Suf[lev](q) for columns lev..n-1
    Suf = [None] * (n + 1)
    Suf[n] = delta
    for lev in range(n - 1, -1, -1):
        a = Suf[lev + 1]
        k = K[:, lev]
        Suf[lev] = a + U1 * (_shift(a, k, axes) + _shift(a, -k, axes))
    ztable = Suf[0]
    z0 = float(ztable[(0,) * r])
    spread = float((ztable.max() - ztable.min()) / max(z0, 1e-300))
    if verbose:
        print(f"  suffix tables {time.time()-t0:.2f}s z0={z0:.12g} rel_spread={spread:.3e}", flush=True)

    F_EP = np.zeros(shape, dtype=np.complex128)
    F_EL = np.zeros(shape, dtype=np.complex128)
    F_EC = []
    Pre = delta.copy()
    PreW = np.zeros(shape)
    for lev in range(n):
        k = K[:, lev]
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
        phi = phi_vec(C)
        f = parent * phi
        g = parent * (-np.log(C))
        h = parent * C
        Fp = np.fft.fftn(Pre)
        F_EP += Fp * np.fft.fftn(f)
        F_EL += Fp * np.fft.fftn(g)
        F_EC.append(np.fft.ifftn(Fp * np.fft.fftn(h)).real)
        # forward DP for prefix mass and weighted prefix mass
        sh = _shift(Pre, k, axes)
        shm = _shift(Pre, -k, axes)
        PreW = PreW + U1 * (_shift(PreW, k, axes) + _shift(PreW, -k, axes) + sh + shm)
        Pre = Pre + U1 * (sh + shm)
        if verbose and (lev % 5 == 4 or lev == n - 1):
            print(f"  level {lev+1}/{n} {time.time()-t0:.2f}s", flush=True)
    EPn = np.fft.ifftn(F_EP).real.ravel()
    ELn = np.fft.ifftn(F_EL).real.ravel()
    Zt = Pre.ravel()
    Tn = PreW.ravel()
    Ea = Tn / Zt
    target = Ea * LN1U
    Rphi = EPn / Zt - target
    R2 = ELn / Zt - target
    RJ = np.zeros(7 ** r)
    for lev in range(n):
        ec = (F_EC[lev] / ztable).ravel()
        RJ += -np.log(np.maximum(ec, 1e-300))
    RJ = RJ - target
    # full collision C_full(t) = sum_d u^{2 wt d}/Z(t)^2
    a = delta.copy()
    u2 = U1 * U1
    for j in range(n):
        k = K[:, j]
        a = a + u2 * (_shift(a, k, axes) + _shift(a, -k, axes))
    Cfull = (a.ravel() / Zt) / Zt
    Rfull = -np.log(np.maximum(Cfull, 1e-300)) - target
    # coset sizes (integer DP): sz_new(s)=sz(s)+sz(s-k)+sz(s+k)
    sz = np.zeros(shape, dtype=np.int64)
    sz[(0,) * r] = 1
    for j in range(n):
        k = K[:, j]
        sz = sz + _shift(sz, k, axes) + _shift(sz, -k, axes)
    sizes = sz.ravel()
    if verbose:
        print(f"  spectrum done {time.time()-t0:.2f}s", flush=True)
    return dict(Rphi=Rphi, R2=R2, RJ=RJ, Rfull=Rfull, Ea=Ea, target=target,
                Cfull=Cfull, Z=Zt, sizes=sizes, z0=z0, zrel=spread,
                shape=shape, r=r, n=n, sec=time.time() - t0)


# ---------------- MITM coset enumeration ----------------------------------
class CosetEngine:
    """Enumerate A(t) = {d in {-1,0,1}^n : K d = t} by meet in the middle."""

    def __init__(self, K):
        self.K = np.asarray(K, dtype=np.int64) % 7
        self.r, self.n = self.K.shape
        self.a = self.n // 2
        self.b = self.n - self.a
        self.Ta = ternary_table(self.a, dtype=np.int8)
        self.Tb = ternary_table(self.b, dtype=np.int8)
        KL = self.K[:, :self.a]
        KR = self.K[:, self.a:]
        kL = self._keys(KL, self.Ta)
        self.order = np.argsort(kL, kind="stable")
        sk = kL[self.order]
        self.cnt = np.bincount(sk, minlength=7 ** self.r).astype(np.int64)
        self.starts = np.zeros(7 ** self.r, dtype=np.int64)
        self.starts[1:] = np.cumsum(self.cnt)[:-1]
        self.kR = self._keys(KR, self.Tb)
        self.kRdigits = decode_mod7(self.kR, self.r)
        self.p7 = (7 ** np.arange(self.r)).astype(np.int64)
        self._cache = {}

    def _keys(self, Kh, T):
        # exact int arithmetic in chunks
        out = np.empty(T.shape[0], dtype=np.int64)
        for s in range(0, T.shape[0], 1 << 18):
            Tc = T[s:s + (1 << 18)].astype(np.int64)
            S = (Tc @ Kh.T) % 7
            out[s:s + len(Tc)] = encode_mod7(S)
        return out

    def coset(self, t):
        t = np.asarray(t, dtype=np.int64) % 7
        tk = int(encode_mod7(t))
        if tk in self._cache:
            return self._cache[tk]
        need = (t[None, :] - self.kRdigits) % 7
        nk = encode_mod7(need)
        c = self.cnt[nk]
        sel = np.nonzero(c > 0)[0]
        if len(sel) == 0:
            rows = np.zeros((0, self.n), dtype=np.int8)
            wt = np.zeros(0, dtype=np.int16)
        else:
            counts = c[sel].astype(np.int64)
            total = int(counts.sum())
            rep = np.repeat(sel, counts)
            cum = np.cumsum(counts) - counts
            within = np.arange(total, dtype=np.int64) - np.repeat(cum, counts)
            lpos = self.starts[nk[rep]] + within
            LI = self.order[lpos]
            rows = np.empty((total, self.n), dtype=np.int8)
            rows[:, :self.a] = self.Ta[LI]
            rows[:, self.a:] = self.Tb[rep]
            wt = np.count_nonzero(rows, axis=1).astype(np.int16)
        if len(self._cache) < 512:
            self._cache[tk] = (rows, wt)
        return rows, wt


def direct_coset_stats(K, t, engine=None):
    """Direct trie stats of coset A_K(t)."""
    if engine is None:
        engine = CosetEngine(K)
    rows, wt = engine.coset(t)
    st = BASE.trie_stats(rows, wt)
    st["size"] = int(len(rows))
    return st


# ---------------- D tables / factor data ----------------------------------
_DCACHE = {}


def build_D(K, key=None):
    K = np.asarray(K, dtype=np.int64) % 7
    key = key or (K.shape, K.tobytes())
    if key not in _DCACHE:
        D, wt, meta = BASE.D_rref(K)
        _DCACHE[key] = (D, wt, meta)
    return _DCACHE[key]


def baseline_D(name):
    K = {"9": K9, "18": K18, "21": K21, "12": K12, "15": K15, "6": K6}[name]
    return build_D(K)


if __name__ == "__main__":
    print("lib95 ready", "runs", ROOT_RUNS)
    for nm, K in (("9", K9), ("18", K18), ("21", K21), ("12", K12), ("15", K15), ("6", K6)):
        rk, piv = rank_mod7(K)
        D, wt, meta = build_D(K)
        print(nm, K.shape, "rank", rk, "piv", piv, "D", len(D), "wt_hist", hist_dict(wt))
