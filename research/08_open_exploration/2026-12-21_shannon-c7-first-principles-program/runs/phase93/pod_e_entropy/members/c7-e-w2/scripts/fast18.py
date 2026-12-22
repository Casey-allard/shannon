#!/usr/bin/env python3
"""p93-w2: fast exact n18 (rank6, n=18) evaluator.

Reuses phase91 w2 frames (lib91 constants / definitions).  Speedups:
  * meet-in-the-middle ternary halves 3^9 / 3^9 with cached half-key vectors
    (single-column moves in SA reuse the unchanged half);
  * precomputed neg-key lookup table (size 7^6);
  * contiguous-group float64 trie statistics (same math as lib91.trie_stats,
    vectorised over groups);
  * exact hitting check via bitset masks over all 117648 nonzero c in F7^6
    (implemented on demand; feasibility construction done by caller).
All arithmetic is exact (integer syndromes / weights); float trie is the
same float64 formula as lib91.trie_stats.
"""
from __future__ import annotations
import math
import numpy as np
import lib91 as L

P = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))


def _build_neg_table(r=6):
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


NEG6 = _build_neg_table(6)
NEG3 = _build_neg_table(3)


def phi_float(C):
    """Same formula as lib91.phi_float, vectorised (C clipped to [1/3,1])."""
    C = np.asarray(C, dtype=np.float64)
    out = np.full(C.shape, np.inf)
    for m in (2, 3):
        for k in range(1, m):
            V = C - 1.0 / m
            ok = V >= 0.0
            Vp = np.maximum(V, 0.0)
            db = np.sqrt(Vp * (m - k) / (k * m))
            da = np.sqrt(Vp * k / ((m - k) * m))
            b = 1.0 / m + db
            a = 1.0 / m - da
            ok &= a >= -1e-14
            aa = np.maximum(a, 0.0)
            ent = -k * b * np.log(np.maximum(b, 1e-300))
            ent = ent - (m - k) * np.where(aa > 0, aa * np.log(np.where(aa > 0, aa, 1.0)), 0.0)
            out = np.where(ok, np.minimum(out, ent), out)
    out = np.where(C >= 1.0 - 1e-15, 0.0, out)
    out = np.where(C <= 1.0 / 3.0 + 1e-14, math.log(3.0), out)
    return out


def trie_stats_fast(D, wt=None, order=None):
    """Vectorised trie statistics equivalent to lib91.trie_stats (float64)."""
    D = np.asarray(D, dtype=np.int8)
    m, n = D.shape
    if wt is None:
        wt = np.count_nonzero(D, axis=1).astype(np.int64)
    wt = np.asarray(wt, dtype=np.int64)
    w = L.U_POW[wt]
    Z = float(w.sum())
    p = w / Z
    Ea = float(np.dot(p, wt.astype(np.float64)))
    target = Ea * L.LN1U
    Cfull = float(np.dot(p, p))
    if order is None:
        order = range(n)
    Dp = D[:, list(order)]
    cat = Dp.astype(np.int64) + 1
    pow3 = np.array([3 ** (n - 1 - i) for i in range(n)], dtype=np.int64)
    codes = cat @ pow3
    perm = np.argsort(codes, kind="stable")
    codes = codes[perm]
    pp = p[perm]
    EP = 0.0
    EL = 0.0
    EC = 0.0
    for lev in range(n):
        div = 3 ** (n - 1 - lev)
        c = codes // div
        # children groups (same code prefix)
        chg = np.flatnonzero(c[1:] != c[:-1]) + 1
        cst = np.concatenate(([0], chg))
        cm = np.add.reduceat(pp, cst)                      # child masses
        cid = c[cst]
        cpar = cid // 3
        pchg = np.flatnonzero(cpar[1:] != cpar[:-1]) + 1
        pst = np.concatenate(([0], pchg))
        mp = np.add.reduceat(cm, pst)                      # parent masses
        s2 = np.add.reduceat(cm * cm, pst)
        C = s2 / (mp * mp)
        C = np.clip(C, 1.0 / 3.0, 1.0)
        EP += float(np.dot(mp, phi_float(C)))
        EL += float(np.dot(mp, -np.log(C)))
        EC += float(np.dot(mp, C))
    return {
        "D_size": int(m), "n": int(n), "Z": Z, "Ea": Ea, "target": target,
        "C_full": Cfull,
        "R_phi": float(EP - target),
        "R2": float(EL - target),
        "R_J": float(-math.log(min(EC, 1.0)) - target) if False else None,
        "R_full": float(-math.log(Cfull) - target),
        "HminusL": float(math.log(Z)),
        "EP_sum": float(EP), "EL_sum": float(EL),
    }


class Fast18:
    """Exact MITM evaluator for rank-6 6x18 matrices over F7."""

    def __init__(self, cache_half=384):
        self.T9 = L.ternary_table(9, dtype=np.int8)
        self.T9f = self.T9.astype(np.float32)
        self.cache_half = cache_half
        self._lk = {}   # bytes(left K 6x9) -> (order, sk, lk_keys)
        self._rk = {}   # bytes(right K 6x9) -> negated right keys (int64)
        self.stats = {"evals": 0, "lk_hit": 0, "rk_hit": 0, "lk_build": 0, "rk_build": 0}

    def _half_keys(self, Kh):
        Kh = np.asarray(Kh, dtype=np.int64) % 7
        S = np.rint(self.T9f @ Kh.T.astype(np.float32)).astype(np.int16) % 7
        key = S[:, 0].astype(np.int64)
        p = 7
        for i in range(1, 6):
            key += S[:, i].astype(np.int64) * p
            p *= 7
        return key

    def left(self, Kh):
        kb = np.ascontiguousarray(Kh % 7, dtype=np.int64).tobytes()
        e = self._lk.get(kb)
        if e is not None:
            self.stats["lk_hit"] += 1
            return e
        keys = self._half_keys(Kh)
        order = np.argsort(keys, kind="stable")
        sk = keys[order]
        if len(self._lk) >= self.cache_half:
            # drop an arbitrary (oldest-ish) entry
            for k0 in list(self._lk.keys())[: max(1, self.cache_half // 8)]:
                del self._lk[k0]
        e = (order, sk, keys)
        self._lk[kb] = e
        self.stats["lk_build"] += 1
        return e

    def right(self, Kh):
        kb = np.ascontiguousarray(Kh % 7, dtype=np.int64).tobytes()
        nk = self._rk.get(kb)
        if nk is not None:
            self.stats["rk_hit"] += 1
            return nk
        keys = self._half_keys(Kh)
        nk = NEG6[keys]
        if len(self._rk) >= self.cache_half:
            for k0 in list(self._rk.keys())[: max(1, self.cache_half // 8)]:
                del self._rk[k0]
        self._rk[kb] = nk
        self.stats["rk_build"] += 1
        return nk

    def D_from_K(self, K, halves=None):
        """Exact D (rows,m=18 int8) and wt (int16) for 6x18 K."""
        K = np.asarray(K, dtype=np.int64) % 7
        # halves cache only valid when K is split at 9
        if halves is None:
            K9l, K9r = K[:, :9], K[:, 9:]
            order, sk, lk = self.left(K9l)
            nk = self.right(K9r)
        else:
            order, sk, lk, nk = halves
        lo = np.searchsorted(sk, nk, "left")
        hi = np.searchsorted(sk, nk, "right")
        cnt = hi - lo
        sel = np.nonzero(cnt > 0)[0]
        if len(sel) == 0:
            D = np.zeros((0, 18), dtype=np.int8)
            return D, np.zeros(0, dtype=np.int16)
        counts = cnt[sel].astype(np.int64)
        total = int(counts.sum())
        rep_r = np.repeat(sel, counts)
        starts = np.repeat(lo[sel].astype(np.int64), counts)
        cum = np.cumsum(counts) - counts
        within = np.arange(total, dtype=np.int64) - np.repeat(cum, counts)
        left_idx = order[starts + within]
        D = np.empty((total, 18), dtype=np.int8)
        D[:, :9] = self.T9[left_idx]
        D[:, 9:] = self.T9[rep_r]
        wt = np.count_nonzero(D, axis=1).astype(np.int16)
        return D, wt

    def eval_K(self, K, order=None):
        t0 = self.stats["evals"]
        self.stats["evals"] += 1
        D, wt = self.D_from_K(K)
        st = trie_stats_fast(D, wt, order=order)
        st["_D"] = D
        st["_wt"] = wt
        return st


if __name__ == "__main__":
    import time
    F = Fast18()
    t0 = time.time()
    st = F.eval_K(L.K18)
    print("first eval", round(time.time() - t0, 4), "Rphi", repr(st["R_phi"]))
    r0 = L.trie_stats(*L.D_mitm(L.K18))
    print("lib91 ref Rphi", repr(r0["R_phi"]), "diff", st["R_phi"] - r0["R_phi"])
    for k in ("Z", "Ea", "target", "C_full", "R_phi", "R2", "R_full", "HminusL"):
        print(k, st[k], r0[k], st[k] - r0[k])
    # benchmark repeated evals with random single-column perturbations (gauge-valid)
    rng = np.random.default_rng(930001)
    K0 = L.K18.copy()
    t0 = time.time()
    N = 300
    for _ in range(N):
        K = K0.copy()
        j = int(rng.integers(18))
        K[:, j] = rng.integers(0, 7, size=6)
        if L.rank_mod7(K) < 6:
            continue
        F.eval_K(K)
    dt = time.time() - t0
    print("evals", N, "sec", round(dt, 2), "per eval ms", round(dt / N * 1000, 2), F.stats)
    t0 = time.time()
    for _ in range(2000):
        trie_stats_fast(st["_D"], st["_wt"])
    print("trie ms", (time.time() - t0) / 2000 * 1000)
    t0 = time.time()
    for _ in range(2000):
        L.trie_stats(st["_D"], st["_wt"])
    print("lib trie ms", (time.time() - t0) / 2000 * 1000)


# ---------------------------------------------------------------------------
# C-accelerated trie statistics (optional; compiled from fast18_c.c)
# ---------------------------------------------------------------------------
import ctypes, os
from pathlib import Path

_C_LIB = None


def load_clib(path=None):
    global _C_LIB
    if _C_LIB is not None:
        return _C_LIB
    if path is None:
        cands = [Path(__file__).resolve().parent.parent / "outputs" / "_libfast18.dylib",
                 Path(__file__).resolve().parent / "_libfast18.dylib"]
        path = next((str(c) for c in cands if c.exists()), str(cands[0]))
    lib = ctypes.CDLL(path)
    lib.trie_stats_c.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_int,
                                 ctypes.c_int, ctypes.c_void_p, ctypes.c_void_p,
                                 ctypes.c_double, ctypes.c_void_p]
    lib.trie_stats_c.restype = ctypes.c_int
    _C_LIB = lib
    return lib


_C_UPOW = np.array([L.U1 ** k for k in range(64)], dtype=np.float64)
_OUT_NAMES = ["R_phi", "R2", "R_J", "R_full", "Z", "Ea", "target", "C_full",
              "EPsum", "ELsum", "HminusL", "ECsum"]


class Fast18C:
    """Fast18 MITM D + C trie stats.  ~<1 ms per exact n18 evaluation."""

    def __init__(self, cache_half=384, libpath=None):
        self.F = Fast18(cache_half=cache_half)
        self.lib = load_clib(libpath)
        self._order = np.arange(18, dtype=np.int32)
        self._out = np.zeros(14, dtype=np.float64)

    def eval_D(self, D, wt, order=None):
        D = np.ascontiguousarray(D, dtype=np.int8)
        wt = np.ascontiguousarray(wt, dtype=np.int16)
        out = self._out
        if order is None:
            od = self._order
        else:
            od = np.asarray(order, dtype=np.int32)
        rc = self.lib.trie_stats_c(D.ctypes.data, wt.ctypes.data, int(len(D)), 18,
                                   od.ctypes.data, _C_UPOW.ctypes.data, L.LN1U,
                                   out.ctypes.data)
        if rc != 0:
            raise RuntimeError("trie_stats_c failed rc=%d" % rc)
        r = {nm: float(out[i]) for i, nm in enumerate(_OUT_NAMES)}
        r["D_size"] = int(len(D))
        return r

    def eval_K(self, K, order=None):
        D, wt = self.F.D_from_K(K)
        r = self.eval_D(D, wt, order=order)
        r["_D"] = D
        r["_wt"] = wt
        return r


def eval_D_c(D, wt, n, order=None, lib=None):
    """Generic C-accelerated exact trie stats for D (m x n int8)."""
    if lib is None:
        lib = load_clib()
    D = np.ascontiguousarray(D, dtype=np.int8)
    wt = np.ascontiguousarray(wt, dtype=np.int16)
    if order is None:
        od = np.arange(n, dtype=np.int32)
    else:
        od = np.asarray(order, dtype=np.int32)
    out = np.zeros(14, dtype=np.float64)
    rc = lib.trie_stats_c(D.ctypes.data, wt.ctypes.data, int(len(D)), int(n),
                          od.ctypes.data, _C_UPOW.ctypes.data, L.LN1U,
                          out.ctypes.data)
    if rc != 0:
        raise RuntimeError("trie_stats_c failed rc=%d" % rc)
    r = {nm: float(out[i]) for i, nm in enumerate(_OUT_NAMES)}
    r["D_size"] = int(len(D))
    return r
