#!/usr/bin/env python3
r"""p74_lib.py -- Phase74 Pod E w1 search library.

Builds on the copied Phase73 evaluator stack:
  * n21_lib / tensor_lib: exact RREF, staged+brute hitting, 10+11 MITM D,
    exact prefix-trie stats_from_D with phi_fast (exact on [1/3,1]).
  * search_util: corrected feasible_structure / sample_feasible_column /
    enumerate_feasible_columns, archive helpers.
  * p73_lib: OrderEvaluator, CodeState / Overlay incremental exact codeword
    state (V[a,j] = (aK)_j for all 823542 nonzero a in F7^7, total hit counts).

Phase74 additions:
  * ORDERED_BASELINE: the Phase74 starting record (ordered n21 D7317 record
    .9677050396321487, pivots [0,1,2,3,5,8,12]) and base stats.
  * buildD_fast: 10+11 MITM D without the slow numpy hash-intersect path
    (identical set + weights to n21_lib.buildD; verified in selftest).
  * FastOrderEval: C++ (ctypes, liborder_eval.dylib) exact R_phi / R2 for
    coordinate permutations of a fixed D; ~1.4-2 ms/eval (vs 24 ms pure
    Python).  Falls back to pure Python if the dylib is unavailable.
  * OverlayFast: Overlay subclass whose trial_au(au, wvals) accepts a
    precomputed a.u table, avoiding the 823542x7 GEMM for sparse rank-1 moves
    (single-entry edits, row sparse adds, column shears via au = a*V[:,k]).
  * eval_K: exact RREF -> staged hitting -> buildD_fast -> stats record.
"""
from __future__ import annotations

import ctypes
import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
STATES = OUT / "states"
LOGS = OUT / "logs"
QUEUE = OUT / "queue"
for _d in (OUT, STATES, LOGS, QUEUE):
    _d.mkdir(parents=True, exist_ok=True)
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import n21_lib as L  # noqa: E402
import tensor_lib as TL  # noqa: E402
import search_util as U  # noqa: E402
import p73_lib as P  # noqa: E402

RANK = 7
N = 21
TOL = 1e-12

# ---- Phase74 starting record: ORDERED n21 D7317 record (PHASE74_BRIEF line 8)
ORDERED_BASELINE = np.array([
    [1, 0, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 1, 2, 0, 0, 5, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 6, 0, 0, 0, 0, 2, 3, 0],
    [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 5, 5, 0, 0, 0, 0, 0],
    [0, 0, 0, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 3],
    [0, 0, 0, 0, 0, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 2, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 2, 6, 0, 0, 0, 0, 4, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 0, 0, 0, 3, 0],
], dtype=np.int64)

BASE_RPHI = 0.9677050396321487
BASE_R2 = 0.6110491316828526
BASE_RJ = 0.44878989372064737
BASE_RFULL = -0.41908259929045055
BASE_D = 7317

# pure coordinate permutation [0,2,3,1,5,4,6..20] of the Phase73 D7317 baseline
ORIGINAL_D7317 = np.array([
    [1, 0, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 1, 2, 0, 0, 5, 3, 0, 0],
    [0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 3],
    [0, 0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 6, 0, 0, 0, 0, 2, 3, 0],
    [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 5, 5, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 2, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 2, 1, 0, 0, 0, 0, 4, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 0, 0, 0, 3, 0],
], dtype=np.int64)
PEER_ORDER = [0, 2, 3, 1, 5, 4, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20]


def log(role, *args):
    print(f"[{time.strftime('%H:%M:%S')}][{role}]", *args, flush=True)


# ------------------------------- fast MITM D -------------------------------
def buildD_fast(K):
    """10+11 signed MITM D; same set/weights as n21_lib.buildD, ~2-3x faster."""
    Kf = np.asarray(K, dtype=np.float32) % 7
    synL = np.rint(L._D10F @ Kf[:, :10].T).astype(np.int32) % 7
    keyL = (synL * L._POW7_7).sum(axis=1).astype(np.int64)
    synR = np.rint(L._D11F @ Kf[:, 10:].T).astype(np.int32) % 7
    keyR = ((7 - synR) % 7 * L._POW7_7).sum(axis=1).astype(np.int64)
    oL = np.argsort(keyL, kind="stable")
    oR = np.argsort(keyR, kind="stable")
    ksL = keyL[oL]
    ksR = keyR[oR]
    lo = np.searchsorted(ksL, ksR, "left")
    hi = np.searchsorted(ksL, ksR, "right")
    cnt = hi - lo
    sel = np.flatnonzero(cnt > 0)
    if len(sel) == 0:
        return np.zeros((0, N), dtype=np.int8), np.zeros(0, dtype=np.int8)
    cs = cnt[sel]
    starts = lo[sel]
    total = int(cs.sum())
    grp = np.repeat(np.arange(len(sel)), cs)
    pos = np.arange(total, dtype=np.int64) - np.repeat(np.cumsum(cs) - cs, cs)
    Aidx = oL[starts[grp] + pos]
    Bidx = oR[sel[grp]]
    D = np.hstack([L._D10[Aidx], L._D11[Bidx]])
    wt = (L._W10[Aidx].astype(np.int16) + L._W11[Bidx].astype(np.int16)).astype(np.int8)
    return D, wt


def install_fast_buildD():
    """Monkeypatch L.buildD for this process (identical set/weights)."""
    L.buildD = buildD_fast


# ----------------------------- exact code eval ------------------------------
_EVAL_CACHE = {}


def eval_from_R(R, piv, hit_bad=0, use_cache=True):
    """Exact stats for canonical RREF R (D via buildD_fast, stats_from_D)."""
    key = np.asarray(R, dtype=np.uint8).tobytes()
    if use_cache and key in _EVAL_CACHE:
        return _EVAL_CACHE[key]
    D, wt = buildD_fast(R)
    st = L.stats_from_D(D, wt)
    rec = {"K": [[int(x) for x in row] for row in np.asarray(R).tolist()],
           "rank": RANK, "pivots": [int(x) for x in piv],
           "hit_bad": int(hit_bad)}
    rec.update(st)
    rec = L.compact(rec)
    if use_cache:
        if len(_EVAL_CACHE) < 20000:
            _EVAL_CACHE[key] = rec
    return rec


def eval_K(K, check_hitting=True, use_cache=True):
    """Exact eval: RREF -> staged hitting -> buildD_fast -> stats."""
    rr = L.rref_mod7(K)
    if rr is None:
        return None
    R, piv = rr
    key = R.astype(np.uint8).tobytes()
    if use_cache and key in _EVAL_CACHE:
        return _EVAL_CACHE[key]
    if check_hitting:
        bad = L.hitting_bad(R)
        if bad != 0:
            return None
    return eval_from_R(R, piv, 0, use_cache=use_cache)


def key_of_rec(rec):
    return tuple(tuple(int(x) for x in row) for row in rec["K"])


# ----------------------- fast C++ order evaluator ---------------------------
class FastOrderEval:
    """Exact R_phi/R2 for coordinate permutations of a fixed signed kernel D.

    Uses scripts/liborder_eval.dylib (compiled from scripts/order_eval.cpp).
    """

    def __init__(self, D, wt, lib_path=None):
        D = np.asarray(D)
        wt = np.asarray(wt)
        self.m, self.n = D.shape
        # signed digits {-1,0,+1} -> {0,1,2}: n21 encoding 6 -> 0, 0 -> 1, 1 -> 2
        self.Dsig = np.where(D == 6, 0, np.where(D == 0, 1, 2)).astype(np.uint8)
        w = L.U_POW[wt.astype(np.int64)]
        Z = float(w.sum())
        self.p = np.ascontiguousarray((w / Z).astype(np.float64))
        self.target = float(self.p @ wt.astype(np.float64)) * L.LN1U
        self.python = P.OrderEvaluator(D, wt)
        if lib_path is None:
            lib_path = HERE / "liborder_eval.dylib"
        self.lib = None
        try:
            lib = ctypes.CDLL(str(lib_path))
            lib.order_eval.restype = ctypes.c_double
            lib.order_eval.argtypes = [
                ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double),
                ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_int32),
                ctypes.c_double, ctypes.c_int, ctypes.POINTER(ctypes.c_double)]
            self.lib = lib
        except Exception:
            self.lib = None
        self._Dsig_ptr = self.Dsig.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_ptr = self.p.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
        self.neval = 0

    def rphi(self, perm):
        if self.lib is None:
            return float(self.python.rphi(perm))
        oa = np.ascontiguousarray(perm, dtype=np.int32)
        self.neval += 1
        return float(self.lib.order_eval(
            self._Dsig_ptr, self._p_ptr, self.m, self.n,
            oa.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            self.target, 0, None))

    def r2(self, perm):
        if self.lib is None:
            return float(self.python.r2(perm))
        oa = np.ascontiguousarray(perm, dtype=np.int32)
        r2 = ctypes.c_double(0.0)
        self.neval += 1
        self.lib.order_eval(
            self._Dsig_ptr, self._p_ptr, self.m, self.n,
            oa.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
            self.target, 1, ctypes.byref(r2))
        return float(r2.value)


def order_record(Kbase, perm):
    """Ordered generator Kbase[:, perm] -> canonical RREF exact record."""
    Kord = np.asarray(Kbase, dtype=np.int64)[:, perm]
    rec = eval_K(Kord, check_hitting=False)
    if rec is None:
        return None
    rec = dict(rec)
    rec["order_perm"] = [int(x) for x in perm]
    return rec


# --------------------- incremental CodeState / Overlay ----------------------
class OverlayFast(P.Overlay):
    """Overlay with precomputed au and explicit u for Kmod bookkeeping."""

    def trial_au(self, au, u, wvals, require_bad0=True):
        """Try K <- K + u w^T with au = (CO @ u) mod 7 precomputed."""
        u = np.asarray(u, dtype=np.int64) % 7
        w = np.asarray(wvals, dtype=np.int64) % 7
        cols = np.flatnonzero(w)
        if len(cols) == 0 or not np.any(au) or not np.any(u):
            return None
        au16 = np.asarray(au, dtype=np.int16)
        total = self.total.copy()
        newvals = {}
        newhits = {}
        for c in cols:
            c = int(c)
            wc = int(w[c])
            oldv = self.get_v(c)
            nv = (oldv.astype(np.int16) + au16 * wc) % 7
            nv = nv.astype(np.int8)
            nh = (nv == 3) | (nv == 4)
            oldh = self.get_hit(c)
            total = total + nh.astype(np.int16) - oldh.astype(np.int16)
            newvals[c] = nv
            newhits[c] = nh
        bad = int((total == 0).sum())
        if require_bad0 and bad != 0:
            return None
        Kmod = self.Kmod.copy()
        for c in cols:
            c = int(c)
            Kmod[:, c] = (Kmod[:, c] + u * int(w[c])) % 7
        if bad == 0 and L.rref_mod7(Kmod) is None:
            return None
        return {"newbad": bad, "total": total, "newvals": newvals,
                "newhits": newhits, "Kmod": Kmod, "u": u, "w": w}

    def trial_single(self, i, j, d, require_bad0=True):
        """K[i,j] += d (mod 7) via au = d * CO[:, i] (no GEMM)."""
        u = np.zeros(7, dtype=np.int64)
        u[int(i)] = int(d) % 7
        au = (L._CO[:, int(i)].astype(np.int16) * int(d)) % 7
        w = np.zeros(21, dtype=np.int64)
        w[int(j)] = 1
        return self.trial_au(au, u, w, require_bad0=require_bad0)

    def trial_shear(self, j, k, a, require_bad0=True):
        """K[:, j] += a * K[:, k] via au = a * V[:, k] (no GEMM)."""
        au = (self.get_v(int(k)).astype(np.int16) * int(a)) % 7
        u = (int(a) * self.Kmod[:, int(k)]) % 7
        w = np.zeros(21, dtype=np.int64)
        w[int(j)] = 1
        return self.trial_au(au, u, w, require_bad0=require_bad0)

    def trial_col(self, j, v, require_bad0=True):
        """K[:, j] += v via au = CO @ v (one GEMM)."""
        v = np.asarray(v, dtype=np.int64) % 7
        if not np.any(v):
            return None
        au = np.rint(L._COF @ v.astype(np.float32)).astype(np.int16) % 7
        w = np.zeros(21, dtype=np.int64)
        w[int(j)] = 1
        return self.trial_au(au, v, w, require_bad0=require_bad0)


def codestate_from_overlay(ov):
    return ov.to_state()


def repair_overlay_fast(ov, rng, maxsteps=4, tries=5, mode="col"):
    """Greedy random repair of a non-hitting overlay."""
    for _ in range(maxsteps):
        bad0 = ov.bad_count()
        if bad0 == 0:
            return True
        best_tr = None
        for _t in range(tries):
            if mode == "single" or rng.random() < 0.5:
                i = int(rng.integers(0, 7)); j = int(rng.integers(0, 21))
                d = int(rng.integers(1, 7))
                tr = ov.trial_single(i, j, d, require_bad0=False)
            else:
                j = int(rng.integers(0, 21)); k = int(rng.integers(0, 21))
                if j == k:
                    continue
                a = int(rng.integers(1, 7))
                tr = ov.trial_shear(j, k, a, require_bad0=False)
            if tr is None:
                continue
            if tr["newbad"] < bad0 and (best_tr is None or tr["newbad"] < best_tr["newbad"]):
                best_tr = tr
                if tr["newbad"] == 0:
                    break
        if best_tr is None:
            return False
        ov.commit(best_tr)
    return ov.bad_count() == 0


# --------------------------- shared search helpers ---------------------------
class Archive:
    """Exact-record archive dedup by K, sorted by R_phi, with diversity cap."""

    def __init__(self, cap=3, maxlen=120):
        self.items = []
        self.keys = set()
        self.cap = cap
        self.maxlen = maxlen

    def add(self, rec):
        if rec is None:
            return False
        k = key_of_rec(rec)
        if k in self.keys:
            return False
        self.keys.add(k)
        self.items.append(L.compact(rec))
        self.items.sort(key=lambda r: r["R_phi"])
        counts = {}
        out = []
        for r in self.items:
            ck = (int(r["D"]), round(float(r["R_phi"]), 8))
            counts[ck] = counts.get(ck, 0) + 1
            if counts[ck] <= self.cap:
                out.append(r)
            if len(out) >= self.maxlen:
                break
        self.items = out
        return True

    def add_raw(self, rec):
        """Add without dedup (used for peer import, dedup handled by keys)."""
        if rec is None or "K" not in rec:
            return False
        k = key_of_rec(rec)
        if k in self.keys:
            return False
        self.keys.add(k)
        self.items.append(L.compact(rec))
        self.items.sort(key=lambda r: r["R_phi"])
        if len(self.items) > self.maxlen:
            self.items = self.items[:self.maxlen]
        return True

    def best(self):
        return self.items[0] if self.items else None


def save_state(role, state, archive, best, counts, start, deadline, extra=None):
    state = dict(state)
    state["counts"] = counts
    state["best"] = best
    state["archive"] = archive.items[:60]
    state["archive_len"] = len(archive.items)
    state["elapsed_sec"] = round(time.time() - start, 2)
    state["complete"] = bool(time.time() >= deadline)
    if extra:
        state.update(extra)
    tmp = str(STATES / f"state_{role}.json") + ".tmp"
    with open(tmp, "w") as f:
        json.dump(state, f)
    os.replace(tmp, STATES / f"state_{role}.json")


def read_peer_records(my_role, max_per_file=20):
    """Read archive/best records from other workers' state files."""
    out = []
    for p in sorted(STATES.glob("state_*.json")):
        if p.name == f"state_{my_role}.json":
            continue
        try:
            with open(p) as f:
                st = json.load(f)
        except Exception:
            continue
        cands = []
        if st.get("best"):
            cands.append(st["best"])
        cands.extend((st.get("archive") or [])[:max_per_file])
        for r in cands:
            if isinstance(r, dict) and "K" in r:
                out.append(r)
    return out


class QueueWriter:
    def __init__(self, role):
        self.fp = open(QUEUE / f"{role}.jsonl", "a")

    def write(self, rec, src):
        if rec is None:
            return
        q = L.compact(rec)
        q["src"] = src
        q["ts"] = time.time()
        self.fp.write(json.dumps(q) + "\n")
        self.fp.flush()

    def close(self):
        try:
            self.fp.close()
        except Exception:
            pass
