"""N24 fast exact evaluator: cached half-table MITM D + C++ order evaluator +
feasible column sampling."""
from __future__ import annotations
import ctypes, math, time
from pathlib import Path
import numpy as np
import n24_lib as L
import n24_search_lib as S

HERE = Path(__file__).resolve().parent
D12 = L._D12; D12f = L._D12f; W12 = L._W12
P8 = L._POW8.astype(np.int64)

BASELINE_K24 = np.array([
 [1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2,0,0,0],
 [0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0,0,0,0],
 [0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5,0,0,0],
 [0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0,0,0,0],
 [0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0,0,0,0],
 [0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]], dtype=np.int64)
BASE_RPHI_FLOAT = 1.0993884731217403


def _keys(Khalf):
    Kf = np.asarray(Khalf, dtype=np.float32) % 7
    syn = np.rint(D12f @ Kf.T).astype(np.int32) % 7
    return (syn.astype(np.int64) * P8).sum(axis=1)


class HalfCache:
    """Holds sorted syndrome keys/orders for both 12-column halves of base K."""
    def __init__(self, K):
        K = np.asarray(K, dtype=np.int64) % 7
        self.K = K
        kl = _keys(K[:, :12])
        self.oL = np.argsort(kl, kind='stable'); self.ksL = kl[self.oL]
        self.ksR, self.oR = self._right(K)

    @staticmethod
    def _right(K):
        Kf = np.asarray(K[:, 12:], dtype=np.float32) % 7
        syn = np.rint(D12f @ Kf.T).astype(np.int32) % 7
        key = (((7 - syn) % 7).astype(np.int64) * P8).sum(axis=1)
        o = np.argsort(key, kind='stable')
        return key[o], o

    def side(self, K, j):
        """Return (ksL, oL, ksR, oR) recomputing only the half containing j."""
        if j >= 12:
            ksR, oR = self._right(K)
            return self.ksL, self.oL, ksR, oR
        kl = _keys(K[:, :12]); oL = np.argsort(kl, kind='stable')
        return kl[oL], oL, self.ksR, self.oR


def match_D(ksL, oL, ksR, oR):
    lo = np.searchsorted(ksL, ksR, 'left')
    hi = np.searchsorted(ksL, ksR, 'right')
    cnt = hi - lo
    sel = np.flatnonzero(cnt > 0)
    if len(sel) == 0:
        return np.zeros((0, 24), dtype=np.int8), np.zeros(0, dtype=np.int8)
    cs = cnt[sel]; starts = lo[sel]; total = int(cs.sum())
    grp = np.repeat(np.arange(len(sel)), cs)
    pos = np.arange(total, dtype=np.int64) - np.repeat(np.cumsum(cs) - cs, cs)
    Aidx = oL[starts[grp] + pos]
    Bidx = oR[sel[grp]]
    D = np.hstack([D12[Aidx], D12[Bidx]])
    wt = (W12[Aidx].astype(np.int16) + W12[Bidx].astype(np.int16)).astype(np.int8)
    return D, wt


def buildD_cached(K, j, cache):
    """D of K (K differs from cache.K possibly in column j only)."""
    ksL, oL, ksR, oR = cache.side(K, j)
    return match_D(ksL, oL, ksR, oR)


lib = ctypes.CDLL(str(HERE / "liborder_eval_n24.dylib"))
P8T = ctypes.POINTER(ctypes.c_uint8); PDT = ctypes.POINTER(ctypes.c_double); PIT = ctypes.POINTER(ctypes.c_int32)
lib.order_eval.restype = ctypes.c_double
lib.order_eval.argtypes = [P8T, PDT, ctypes.c_int, ctypes.c_int, PIT, ctypes.c_double, ctypes.c_int, PDT]


class FastOrder:
    def __init__(self, D, wt):
        D = np.asarray(D)
        self.Dsig = np.ascontiguousarray(np.where(D == 6, 0, np.where(D == 0, 1, 2)).astype(np.uint8))
        w = L.U_POW[np.asarray(wt, dtype=np.int64)]
        Z = float(w.sum())
        p = np.ascontiguousarray((w / Z).astype(np.float64))
        self.m, self.n = D.shape
        self.target = float(p @ np.asarray(wt, dtype=np.float64)) * L.LN1U
        self._Dsig_ptr = self.Dsig.ctypes.data_as(P8T)
        self._p_ptr = p.ctypes.data_as(PDT)
        self._p = p
        self.neval = 0

    def rphi(self, perm):
        oa = np.ascontiguousarray(perm, dtype=np.int32)
        self.neval += 1
        return float(lib.order_eval(self._Dsig_ptr, self._p_ptr, self.m, self.n,
                                    oa.ctypes.data_as(PIT), self.target, 0, None))

    def rphi_r2(self, perm):
        oa = np.ascontiguousarray(perm, dtype=np.int32)
        out = ctypes.c_double(0.0)
        self.neval += 1
        v = float(lib.order_eval(self._Dsig_ptr, self._p_ptr, self.m, self.n,
                                 oa.ctypes.data_as(PIT), self.target, 1, ctypes.byref(out)))
        return v, float(out.value)


# ------------------------- feasibility / sampling ---------------------------
def make_E(K):
    return S.near_bad_sets(K)


def make_struct(Ej):
    return S.feasible_structure(Ej)


def sample_v(st, rng):
    """Uniform random feasible replacement vector v in F7^8 (may be 0)."""
    r = st["r"]
    if r == 0:
        return rng.integers(0, 7, size=8, dtype=np.int64)
    Y = st["Y"]; free = st["free"]; pb = st["pb"]
    y = Y[int(rng.integers(0, len(Y)))]
    v = np.zeros(8, dtype=np.int64)
    nfree = len(free)
    if nfree:
        z = int(rng.integers(0, 7 ** nfree))
        for k, f in enumerate(free):
            v[f] = z % 7; z //= 7
    rv = (st["invCb"] @ y) % 7
    if nfree:
        v[list(pb)] = (rv - (st["R"][:, free] @ v[free])) % 7
    else:
        v[list(pb)] = rv
    return v


def sample_nonzero(st, rng, max_try=20):
    for _ in range(max_try):
        v = sample_v(st, rng)
        if np.any(v):
            return v
    return None


def column_replace_bad(Ej, v):
    A = Ej["A"].astype(np.int16); cj = Ej["cj"].astype(np.int16)
    t = (A @ np.asarray(v, dtype=np.int16)) % 7
    allowed = np.where(cj == 3, (t == 0) | (t == 1), (t == 0) | (t == 6))
    return int(np.sum(~allowed))


def canonical(K):
    rr = L.rref_mod7(np.asarray(K, dtype=np.int64) % 7)
    if rr is None:
        return None
    return rr[0], tuple(int(x) for x in rr[1])


def gauge_restart(K, rng, signs=True, rows=True):
    """Random gauge copy: column permutation + sign flips + GL(8,7) row mixing."""
    A = np.array(K, dtype=np.int64) % 7
    perm = rng.permutation(A.shape[1])
    K2 = A[:, perm]
    if signs:
        s = rng.choice(np.array([1, 6], dtype=np.int64), size=K2.shape[1])
        K2 = (K2 * s[None, :]) % 7
    if rows:
        G = np.eye(8, dtype=np.int64)
        for _ in range(20):
            op = int(rng.integers(0, 3))
            if op == 0:
                i, j = rng.choice(8, size=2, replace=False)
                d = int(rng.integers(1, 7))
                G[i] = (G[i] + d * G[j]) % 7
            elif op == 1:
                i = int(rng.integers(0, 8)); d = int(rng.integers(2, 7))
                G[i] = (G[i] * d) % 7
            else:
                i, j = rng.choice(8, size=2, replace=False)
                G[[i, j]] = G[[j, i]]
        K2 = (G @ K2) % 7
    return canonical(K2)[0]
