#!/usr/bin/env python3
"""n27_lib.py -- Phase81 Pod E w1 library for the n=27 D27 = D7721 x D11 code.

K27 = blockdiag(K21, K6):  K21 is the canonical n21 D7721 RREF (rank7, pivots
[0,1,2,3,4,7,11]); K6 is n6best (rank2, pivots [0,1]).  D27 is materialized
exactly as the Cartesian product of the signed kernels D21 and D6:
|D21| = 7721, |D6| = 11, |D27| = 84931 (includes the zero vector).

Fast coordinate-order evaluation uses the compiled C++ prefix-trie evaluator
(scripts/order_eval.cpp -> liborder_eval.dylib).  It takes the signed digits
Dsig in {0,1,2} (= {-1,0,+1}+1), normalized weights p_i = u1^{wt_i}/Z, and a
coordinate order.  For n=27 the weight law is u1^{wt} (U1**wt), NOT the
n21 lookup table of length 22.
"""
from __future__ import annotations

import ctypes
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import tensor_lib as TL  # noqa: E402

U1 = TL.u1
LN1U = TL.ln1u
N = 27
RANK = 9

K21 = np.array([
    [1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 5, 0, 1, 0, 4, 3, 2],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, 0, 2, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 5, 0, 0, 4, 0, 1, 0, 0, 0, 0, 5],
    [0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 0, 0, 4, 0, 0, 5, 6, 1, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 3, 0, 0, 0],
], dtype=np.int64)

K6 = np.array([
    [1, 0, 3, 4, 6, 2],
    [0, 1, 0, 3, 2, 0],
], dtype=np.int64)

K27 = np.zeros((9, 27), dtype=np.int64)
K27[:7, :21] = K21
K27[7:, 21:] = K6

BRIEF_RPHI = 1.2437452145094772
BRIEF_PIVOTS = [0, 1, 2, 3, 4, 7, 11, 21, 22]
BRIEF_D = 84931


def rref_mod7(rows):
    M = np.array(rows, dtype=np.int64) % 7
    nr, nc = M.shape
    r = 0
    piv = []
    for c in range(nc):
        pr = None
        for i in range(r, nr):
            if M[i, c] != 0:
                pr = i
                break
        if pr is None:
            continue
        if pr != r:
            M[[r, pr]] = M[[pr, r]]
        inv = pow(int(M[r, c]), 5, 7)
        M[r] = (M[r] * inv) % 7
        for i in range(nr):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - int(M[i, c]) * M[r]) % 7
        piv.append(c)
        r += 1
        if r == nr:
            break
    if r != nr:
        return None
    return M, tuple(int(x) for x in piv)


def signed_table(k):
    """All k-tuples in {0,1,6}^k as int8 (row-major base-3 order)."""
    n = 3 ** k
    idx = np.arange(n, dtype=np.int64)
    D = np.empty((n, k), dtype=np.int8)
    for j in range(k - 1, -1, -1):
        d = idx % 3
        idx //= 3
        D[:, j] = np.where(d == 0, 0, np.where(d == 1, 1, 6))
    return D


def hit_bad_small(K):
    """Exact count of nonzero a in F7^rows with aK having no coord in {3,4}."""
    K = np.asarray(K, dtype=np.int64) % 7
    r = K.shape[0]
    C = signed_table(r) if False else None
    # coefficients in F7^r
    idx = np.arange(1, 7 ** r, dtype=np.int64)
    A = np.empty((len(idx), r), dtype=np.int16)
    t = idx.copy()
    for j in range(r - 1, -1, -1):
        A[:, j] = t % 7
        t //= 7
    V = (A @ K.astype(np.int16)) % 7
    bad = ~np.any((V == 3) | (V == 4), axis=1)
    return int(bad.sum()), int(len(idx))


def build_D21():
    """Exact signed kernel D21 of K21 by 10+11 MITM (n21_lib convention)."""
    import n21_lib as L
    D, wt = L.buildD(K21)
    return D, wt


def build_D6():
    """Exact signed kernel D6 of K6 by direct enumeration of 3^6 vectors."""
    D = signed_table(6)
    syn = (D.astype(np.int64) @ K6.T) % 7
    ok = np.all(syn == 0, axis=1)
    Dk = D[ok].copy()
    wt = (Dk != 0).sum(axis=1).astype(np.int8)
    return Dk, wt


def materialize_D27():
    """Exact D27 = D21 x D6 as (D int8 (84931,27), wt int8 (84931,))."""
    D21, w21 = build_D21()
    D6, w6 = build_D6()
    m21, m6 = len(D21), len(D6)
    D27 = np.empty((m21 * m6, 27), dtype=np.int8)
    w27 = np.empty(m21 * m6, dtype=np.int8)
    # index = i21*m6 + i6
    D27[:, :21] = np.repeat(D21, m6, axis=0)
    D27[:, 21:] = np.tile(D6, (m21, 1))
    w27[:] = (np.repeat(w21.astype(np.int16), m6) + np.tile(w6.astype(np.int16), m21)).astype(np.int8)
    return D27, w27


def build_D27_mitm(chunk=400000):
    """Independent full 9x27 MITM: split 13+14, enumerate 3^13/3^14 signed
    vectors, match syndromes in F7^9.  Returns (D int8, wt int8) or None if
    total match count is too large for memory (should be 84931)."""
    K = K27 % 7
    nL, nR = 13, 14
    mL, mR = 3 ** nL, 3 ** nR
    pw = (7 ** np.arange(RANK - 1, -1, -1)).astype(np.int64)

    def syn_chunked(st, en, off, k, sign):
        out = np.empty(en - st, dtype=np.int64)
        for a in range(st, en, chunk):
            b = min(a + chunk, en)
            D = signed_table_chunk(a, b, k)
            S = np.rint(D.astype(np.float32) @ K[:, off:off + k].T.astype(np.float32)).astype(np.int64) % 7
            if sign:
                S = (-S) % 7
            out[a - st:b - st] = S @ pw
        return out

    def signed_table_chunk(a, b, k):
        idx = np.arange(a, b, dtype=np.int64)
        D = np.empty((b - a, k), dtype=np.int8)
        for j in range(k - 1, -1, -1):
            d = idx % 3
            idx //= 3
            D[:, j] = np.where(d == 0, 0, np.where(d == 1, 1, 6))
        return D

    keyL = syn_chunked(0, mL, 0, nL, False)
    keyRneg = syn_chunked(0, mR, nL, nR, True)
    oL = np.argsort(keyL, kind="stable")
    oR = np.argsort(keyRneg, kind="stable")
    ksL = keyL[oL]
    ksR = keyRneg[oR]
    lo = np.searchsorted(ksL, ksR, "left")
    hi = np.searchsorted(ksL, ksR, "right")
    cnt = hi - lo
    sel = np.flatnonzero(cnt > 0)
    total = int(cnt[sel].sum())
    D = np.empty((total, 27), dtype=np.int8)
    wt = np.empty(total, dtype=np.int8)
    pos = 0
    for s in sel:
        r = int(oR[s])
        dr = signed_table_chunk(r, r + 1, nR)[0]
        a = int(lo[s])
        c = int(cnt[s])
        left = oL[a:a + c]
        for li in left:
            dl = signed_table_chunk(int(li), int(li) + 1, nL)[0]
            D[pos, :nL] = dl
            D[pos, nL:] = dr
            wt[pos] = int((dl != 0).sum() + (dr != 0).sum())
            pos += 1
    return D, wt


class FastOrderEvalN:
    """Exact R_phi / R2 for coordinate permutations of fixed D on n=27."""

    def __init__(self, D, wt, lib_path=None):
        D = np.asarray(D)
        wt = np.asarray(wt)
        self.m, self.n = D.shape
        self.Dsig = np.ascontiguousarray(
            np.where(D == 6, 0, np.where(D == 0, 1, 2)).astype(np.uint8))
        w = U1 ** wt.astype(np.float64)
        Z = float(w.sum())
        self.p = np.ascontiguousarray((w / Z).astype(np.float64))
        self.target = float(self.p @ wt.astype(np.float64)) * LN1U
        self.Z = Z
        self.Ea = float(self.p @ wt.astype(np.float64))
        self.Cfull = float(np.sum(self.p * self.p))
        if lib_path is None:
            lib_path = HERE / "liborder_eval.dylib"
        self.lib = ctypes.CDLL(str(lib_path))
        self.lib.order_eval.restype = ctypes.c_double
        self.lib.order_eval.argtypes = [
            ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double),
            ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int32),
            ctypes.c_double, ctypes.c_int, ctypes.POINTER(ctypes.c_double)]
        self._Dptr = self.Dsig.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._pptr = self.p.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        self.neval = 0

    def eval(self, perm, want_r2=False):
        oa = np.ascontiguousarray(perm, dtype=np.int32)
        self.neval += 1
        if want_r2:
            r2 = ctypes.c_double(0.0)
            r = float(self.lib.order_eval(
                self._Dptr, self._pptr, self.m, self.n,
                oa.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
                self.target, 1, ctypes.byref(r2)))
            return r, float(r2.value)
        return float(self.lib.order_eval(
            self._Dptr, self._pptr, self.m, self.n,
            oa.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            self.target, 0, None))

    def rphi(self, perm):
        return self.eval(perm, False)

    def r2(self, perm):
        return self.eval(perm, True)[1]


def stats_py(D, wt, order=None, phi=None):
    """Pure-Python/numpy exact prefix-trie stats for D under coordinate order.
    Returns dict with R_phi, R2, R_J, R_full, E_a, target, C_full, Z, EC."""
    D = np.asarray(D)
    wt = np.asarray(wt)
    if order is None:
        order = np.arange(D.shape[1])
    order = np.asarray(order)
    Dp = D[:, order]
    w = U1 ** wt.astype(np.float64)
    Z = float(w.sum())
    r = w / Z
    Ea = float(np.sum(r * wt.astype(np.float64)))
    target = Ea * LN1U
    Cfull = float(np.sum(r * r))
    # integer keys (python-int safe is not needed for 7^27 in numpy); build
    # incrementally with grouping indices instead of huge keys
    gid = np.zeros(len(Dp), dtype=np.int64)
    ng = 1
    EC = np.empty(Dp.shape[1])
    Eneg = np.empty(Dp.shape[1])
    Ephi = np.empty(Dp.shape[1])
    for i in range(Dp.shape[1]):
        # parent id gid in [0, ng), child key = gid*7 + digit
        ck = gid * 7 + Dp[:, i].astype(np.int64)
        # compress keys: since gid order is arbitrary, use np.unique
        uk, inv = np.unique(ck, return_inverse=True)
        gm_parent = np.bincount(gid, weights=r, minlength=ng)
        # child groups sorted by parent then digit => parent of child j is uk[j]//7
        # map parent key to compact index
        upar, pinv = np.unique(uk // 7, return_inverse=True)
        cw = np.bincount(inv, weights=r, minlength=len(uk))
        sumsq = np.bincount(pinv, weights=cw * cw, minlength=len(upar))
        pm = gm_parent[upar]
        C = sumsq / (pm * pm)
        EC[i] = float(np.sum(pm * C))
        Eneg[i] = float(np.sum(pm * (-np.log(C))))
        if phi is None:
            phi = default_phi
        Ephi[i] = float(np.sum(pm * phi(C)))
        # new gid: compact child ids
        gid = inv
        ng = len(uk)
    return {
        "D": int(len(D)), "Z": Z, "E_a": Ea, "target": target, "C_full": Cfull,
        "R_phi": float(np.sum(Ephi) - target),
        "R2": float(np.sum(Eneg) - target),
        "R_J": float(-np.sum(np.log(EC)) - target),
        "R_full": float(-math.log(Cfull) - target),
        "EC": EC.tolist(), "Ephi": Ephi.tolist(), "Eneg": Eneg.tolist(),
    }


def default_phi(C):
    """Exact vectorized two-valued extremizer on [1/3,1] (support m<=3)."""
    C = np.asarray(C, dtype=np.float64)
    best = np.full(C.shape, np.inf)
    for m in (2, 3):
        for k in range(1, m):
            V = C - 1.0 / m
            ok = V >= -1e-13
            db = np.sqrt(np.maximum(V, 0.0) * (m - k) / (k * m))
            da = np.sqrt(np.maximum(V, 0.0) * k / ((m - k) * m))
            b = 1.0 / m + db
            a = 1.0 / m - da
            ok &= a >= -1e-12
            aa = np.maximum(a, 0.0)
            ent = -k * b * np.log(b) - (m - k) * np.where(
                aa > 0, aa * np.log(np.where(aa > 0, aa, 1.0)), 0.0)
            best = np.where(ok, np.minimum(best, ent), best)
    out = np.where(C >= 1.0 - 1e-15, 0.0, best)
    out = np.where(C <= 1.0 / 3.0 + 1e-14, math.log(3.0), out)
    return out


def compact_stats(st):
    keys = ["D", "Z", "E_a", "target", "C_full", "R_phi", "R2", "R_J", "R_full"]
    return {k: st[k] for k in keys}


if __name__ == "__main__":
    print("K27 shape", K27.shape)
    rr = rref_mod7(K27)
    R, piv = rr
    print("RREF equals K27:", bool(np.array_equal(R, K27)), "pivots", piv)
    print("U1", U1, "LN1U", LN1U)
    bad21, tot21 = hit_bad_small(K21)
    bad6, tot6 = hit_bad_small(K6)
    print("K21 hitting: bad", bad21, "of", tot21, "; K6 hitting: bad", bad6, "of", tot6)
    D27, wt27 = materialize_D27()
    print("D27", D27.shape, "unique rows", len(np.unique(D27, axis=0)),
          "sum K27 d^T ==0:", bool(np.all((D27.astype(np.int64) @ K27.T) % 7 == 0)))
    print("weight histogram", np.bincount(wt27.astype(int)).tolist())
    fo = FastOrderEvalN(D27, wt27)
    st = stats_py(D27, wt27, list(range(27)))
    print("identity C++ Rphi", repr(fo.rphi(list(range(27)))),
          "R2", repr(fo.r2(list(range(27)))))
    print("identity py  Rphi", repr(st["R_phi"]), "R2", repr(st["R2"]),
          "RJ", repr(st["R_J"]), "Rfull", repr(st["R_full"]))
