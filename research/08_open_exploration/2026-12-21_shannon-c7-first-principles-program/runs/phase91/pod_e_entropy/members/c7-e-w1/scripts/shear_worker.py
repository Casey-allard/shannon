#!/usr/bin/env python3
"""Phase 91 w1: multiprocessing worker for shear-family evaluation.

Global per-process objects LS (LowerShear) and US (UpperShear) are built in
init_worker().  eval_payload((kind, Ptuple)) -> flat result dict.
"""
from __future__ import annotations
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import n27_lib as L

_LS = None
_US = None


def init_worker():
    global _LS, _US
    if _LS is None:
        _LS = L.LowerShear()
    if _US is None:
        _US = L.UpperShear()
    return _LS, _US


def eval_payload(payload):
    kind, flat = payload
    if kind == "lower":
        P = np.asarray(flat, dtype=np.int64).reshape(3, 12)
        D, wt = _LS.D_of(P)
        K = _LS.K_of(P)
    elif kind == "upper":
        P = np.asarray(flat, dtype=np.int64).reshape(6, 6)
        D, wt = _US.D_of(P)
        K = _US.K_of(P)
    elif kind == "lower_modified":
        # (flatP, A_flat, C_flat): A 6x18, C 3x9
        Pflat, Aflat, Cflat = flat
        P = np.asarray(Pflat, dtype=np.int64).reshape(3, 12)
        A = np.asarray(Aflat, dtype=np.int64).reshape(6, 18)
        C = np.asarray(Cflat, dtype=np.int64).reshape(3, 9)
        Db = np.zeros((3, 18), dtype=np.int64)
        Db[:, _LS.free] = P
        K = np.zeros((9, 27), dtype=np.int64)
        K[:6, :18] = A
        K[6:, :18] = Db
        K[6:, 18:] = C
        D, wt = _modified_D(A, C, Db)
    else:
        raise ValueError(kind)
    s = L.stats_D(D, wt, n=27)
    return {"kind": kind, "flat": list(flat) if kind != "lower_modified" else list(flat[0]),
            "D": int(len(D)), "R_phi": s["R_phi"], "R2": s["R2"],
            "R_J": s["R_J"], "R_full": s["R_full"], "Z": s["Z"],
            "Ea": s["Ea"], "target": s["target"], "C_full": s["C_full"]}


def _modified_D(A, C, Db):
    # generic lower triangular D builder for arbitrary hitting A(6x18), C(3x9)
    A = np.asarray(A, dtype=np.int64) % 7
    C = np.asarray(C, dtype=np.int64) % 7
    D18, wt18 = L.build_D_rref(A, 18, 6)
    # ternary vectors for C d2: enumerate directly
    T9, T9m = L.ternary(9)
    s = (T9m.astype(np.int16) @ C.T.astype(np.int16)) % 7
    scode = (s[:, 0] + 7 * s[:, 1] + 49 * s[:, 2]).astype(np.int32)
    t9_w = (T9 != 0).sum(axis=1).astype(np.int16)
    row_mod = np.where(D18 == -1, 6, D18).astype(np.int16)
    t = (-(row_mod.astype(np.int64) @ Db.T)) % 7
    tcode = (t[:, 0] + 7 * t[:, 1] + 49 * t[:, 2]).astype(np.int32)
    order_t = np.argsort(tcode, kind="stable")
    ts = tcode[order_t]
    chg = np.flatnonzero(ts[1:] != ts[:-1]) + 1
    starts = np.concatenate(([0], chg))
    ends = np.concatenate((chg, [len(ts)]))
    parts = []
    wparts = []
    for st, en in zip(starts, ends):
        tc = int(ts[st])
        idx1 = order_t[st:en]
        g = np.flatnonzero(scode == tc)
        if len(g) == 0:
            continue
        rows2 = T9[g]
        wt2 = t9_w[g]
        k = len(g)
        c = len(idx1)
        left = np.repeat(D18[idx1], k, axis=0)
        right = np.tile(rows2, (c, 1))
        rows = np.empty((c * k, 27), dtype=np.int8)
        rows[:, :18] = left
        rows[:, 18:] = right
        wt = (np.repeat(wt18[idx1], k).astype(np.int32) +
              np.tile(wt2.astype(np.int32), c)).astype(np.int16)
        parts.append(rows)
        wparts.append(wt)
    if not parts:
        return np.zeros((0, 27), dtype=np.int8), np.zeros(0, dtype=np.int16)
    return np.vstack(parts), np.concatenate(wparts)
