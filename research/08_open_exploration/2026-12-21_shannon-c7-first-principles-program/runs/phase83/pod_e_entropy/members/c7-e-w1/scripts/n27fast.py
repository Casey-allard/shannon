#!/usr/bin/env python3
"""n27fast.py -- ctypes wrapper for libn27fast.dylib (fast exact n27 evaluators)."""
from __future__ import annotations
import ctypes
import math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
LIB = ctypes.CDLL(str(HERE / "libn27fast.dylib"))

c_i8p = ctypes.POINTER(ctypes.c_int8)
c_i32p = ctypes.POINTER(ctypes.c_int32)
c_i64p = ctypes.POINTER(ctypes.c_int64)
c_dp = ctypes.POINTER(ctypes.c_double)

LIB.hit_bad.restype = ctypes.c_longlong
LIB.hit_bad.argtypes = [c_i8p, ctypes.c_int, ctypes.c_int, c_i32p]

LIB.hit_tables.restype = ctypes.c_longlong
LIB.hit_tables.argtypes = [c_i8p, ctypes.c_int, ctypes.c_int, c_i32p,
                           c_i8p, c_i8p, c_i64p, ctypes.c_int64]

LIB.buildD_stats.restype = ctypes.c_int
LIB.buildD_stats.argtypes = [c_i8p, ctypes.c_int, ctypes.c_int, c_i8p,
                             ctypes.c_int64, c_i64p, c_dp, c_dp]

LIB.order_eval_signed.restype = ctypes.c_double
LIB.order_eval_signed.argtypes = [c_i8p, c_dp, ctypes.c_int, ctypes.c_int,
                                  c_i32p, ctypes.c_double, ctypes.c_int,
                                  c_dp, c_dp, c_dp]

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U1)

_DBUF = None


def _buf_for(maxm, n):
    global _DBUF
    need = int(maxm) * n
    if _DBUF is None or _DBUF.size < need:
        _DBUF = np.empty(need, dtype=np.int8)
    return _DBUF


def hit_bad(R, piv):
    R = np.ascontiguousarray(R, dtype=np.int8)
    piv = np.ascontiguousarray(piv, dtype=np.int32)
    return int(LIB.hit_bad(R.ctypes.data_as(c_i8p), R.shape[0], R.shape[1],
                           piv.ctypes.data_as(c_i32p)))


def hit_tables(R, piv, maxrows=20000):
    R = np.ascontiguousarray(R, dtype=np.int8)
    r, n = R.shape
    piv = np.ascontiguousarray(piv, dtype=np.int32)
    counts = np.zeros(n + 1, dtype=np.int64)
    cap = int(maxrows) * n
    Aout = np.empty(max(cap, 1) * r, dtype=np.int8)
    cjout = np.empty(max(cap, 1), dtype=np.int8)
    bad = int(LIB.hit_tables(R.ctypes.data_as(c_i8p), r, n,
                             piv.ctypes.data_as(c_i32p),
                             Aout.ctypes.data_as(c_i8p), cjout.ctypes.data_as(c_i8p),
                             counts.ctypes.data_as(c_i64p), int(maxrows)))
    if bad == -1 or bad < 0:
        # exact two-pass fallback (some column exceeded per-column cap)
        counts[:] = 0
        big = (1 << 60)
        bad = int(LIB.hit_tables(R.ctypes.data_as(c_i8p), r, n,
                                 piv.ctypes.data_as(c_i32p), None, None,
                                 counts.ctypes.data_as(c_i64p), big))
        if bad < 0:
            raise RuntimeError("hit_tables count pass failed %d" % bad)
        total = int(counts[n])
        Aout = np.empty(max(total, 1) * r, dtype=np.int8)
        cjout = np.empty(max(total, 1), dtype=np.int8)
        bad2 = int(LIB.hit_tables(R.ctypes.data_as(c_i8p), r, n,
                                  piv.ctypes.data_as(c_i32p),
                                  Aout.ctypes.data_as(c_i8p), cjout.ctypes.data_as(c_i8p),
                                  counts.ctypes.data_as(c_i64p), big))
        if bad2 != bad:
            raise RuntimeError("hit_tables inconsistent %d vs %d" % (bad, bad2))
    else:
        total = int(counts[n])
    E = []
    Aflat = Aout[:max(total, 0) * r].reshape(total, r) if total else np.zeros((0, r), dtype=np.int8)
    cjflat = cjout[:total]
    for j in range(n):
        a, b = int(counts[j]), int(counts[j + 1])
        E.append({"A": Aflat[a:b].copy(), "cj": cjflat[a:b].copy()})
    return bad, E


def buildD_stats(K, want_D=False, maxm=3000000):
    K = np.ascontiguousarray(K, dtype=np.int8)
    r, n = K.shape
    m_out = ctypes.c_int64(0)
    stats = np.zeros(10, dtype=np.float64)
    secs = np.zeros(2, dtype=np.float64)
    if want_D:
        buf = _buf_for(maxm, n)
        ptr = buf.ctypes.data_as(c_i8p)
    else:
        ptr = None
    rc = int(LIB.buildD_stats(K.ctypes.data_as(c_i8p), r, n, ptr,
                              int(maxm), ctypes.byref(m_out),
                              stats.ctypes.data_as(c_dp), secs.ctypes.data_as(c_dp)))
    if rc == -1:
        raise RuntimeError("D too large: m=%d > maxm=%d" % (m_out.value, maxm))
    if rc != 0:
        raise RuntimeError("buildD_stats failed rc=%d" % rc)
    m = int(m_out.value)
    out = {"D_size": m, "R_phi": float(stats[0]), "R2": float(stats[1]),
           "R_J": float(stats[2]), "R_full": float(stats[3]),
           "E_a": float(stats[4]), "target": float(stats[5]),
           "C_full": float(stats[6]), "Z": float(stats[7])}
    if want_D:
        D = buf[:m * n].reshape(m, n).copy()
        wt = np.sum(D != 0, axis=1).astype(np.int16)
        out["D"] = D
        out["wt"] = wt
    return out


def make_weight_args(D, wt=None):
    if wt is None:
        wt = np.sum(D != 0, axis=1).astype(np.int64)
    wt = np.asarray(wt, dtype=np.int64)
    w = (U1 ** wt.astype(np.float64))
    Z = float(w.sum())
    p = np.ascontiguousarray(w / Z, dtype=np.float64)
    Ea = float(np.sum(p * wt))
    target = Ea * LN1U
    Cfull = float(np.sum(p * p))
    return p, float(target), Ea, Cfull


def order_eval(D, p, order, target, want_r2=True):
    D = np.ascontiguousarray(D, dtype=np.int8)
    p = np.ascontiguousarray(p, dtype=np.float64)
    order = np.ascontiguousarray(order, dtype=np.int32)
    m, n = D.shape
    r2 = ctypes.c_double(0.0)
    rj = ctypes.c_double(0.0)
    rphi = float(LIB.order_eval_signed(
        D.ctypes.data_as(c_i8p), p.ctypes.data_as(c_dp), m, n,
        order.ctypes.data_as(c_i32p), float(target), 1 if want_r2 else 0,
        ctypes.byref(r2), ctypes.byref(rj), None))
    return rphi, float(r2.value), float(rj.value)
