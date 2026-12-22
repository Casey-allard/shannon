#!/usr/bin/env python3
r"""p73_lib.py -- Phase73 Pod E w2 independent search library for n21 rank-7
hitting subspaces.

Novel element (independent of Phase72 w1's near_bad_sets recomputation):
a `CodeState` that maintains the full 823542 x 21 table V of all nonzero
codeword coordinate values over F7 plus per-codeword hit counts `total`.
  * V = (CO @ K) mod 7 with CO = all nonzero a in F7^7, exact int arithmetic.
  * `hit = V in {3,4}`; `total = hit.sum(axis=1)`; hitting iff no total==0.
  * A column replacement col_j <- col_j + v changes only column j:
        V[:,j] <- (V[:,j] + CO @ v) mod 7
    so the exact new hit counts and bad count are obtained in O(823542) without
    any GEMM over the full matrix or any hitting_bad() call.
  * A general rank-1 update K <- K + u w^T changes only columns in supp(w):
        V[:,c] <- (V[:,c] + (CO @ u) * w_c) mod 7
    which covers single-entry edits, row sparse adds, column shears, arbitrary
    column replacements and rank-1 "lifts" with sparse support.
  * `Overlay` applies a sequence of such updates lazily (copy of only the
    823542-vector `total` plus modified columns), so multi-step column walks
    and wide rank-1/lift moves can be screened at ~5-20 ms each; the full
    D/stats evaluation (buildD 10+11 MITM + prefix trie) is paid only when a
    candidate is hitting.
Exactness is cross-checked in tests: fresh CodeState(K') gives identical
V/hit/total/bad as the overlay; refilled record stats equal n21_lib.evaluate.

Reuses (copied provenance from Phase72 w1): n21_lib, tensor_lib, search_util.
"""
from __future__ import annotations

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
for d in (OUT, STATES, LOGS, QUEUE):
    d.mkdir(parents=True, exist_ok=True)
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import n21_lib as L  # noqa: E402
import search_util as U  # noqa: E402

N = 21
RANK = 7
TOL = 1e-11
POW7 = (7 ** np.arange(N - 1, -1, -1)).astype(np.int64)

# n21 D7317 baseline (canonical RREF identity rows, pivots [0,1,2,3,4,8,12])
BASE_K = np.array([
    [1, 0, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 1, 2, 0, 0, 5, 3, 0, 0],
    [0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 3],
    [0, 0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 6, 0, 0, 0, 0, 2, 3, 0],
    [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 5, 5, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 2, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 2, 1, 0, 0, 0, 0, 4, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 0, 0, 0, 3, 0],
], dtype=np.int64)
BASE_RPHI = 0.9694505041325705
BASE_R2 = 0.6109684990837678
BASE_D = 7317

# Peer best discovered in Phase73 by Pod S w1 (full-kernel MITM verified):
# K21_original columns reordered by `order_best` (3 swaps: 4<->5, 1<->2, 2<->3)
PEER_ORDER = [0, 2, 3, 1, 5, 4, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20]
PEER_K = BASE_K[:, PEER_ORDER].copy()
PEER_RPHI = 0.967705039632162


def log(role, *args):
    print(f"[{time.strftime('%H:%M:%S')}][{role}]", *args, flush=True)


def key_of_rows(K):
    """Canonical key: RREF bytes (None if rank<7)."""
    rr = L.rref_mod7(np.asarray(K, dtype=np.int64))
    if rr is None:
        return None, None, None
    R, piv = rr
    return R.astype(np.uint8).tobytes(), R, piv


def record_from_R(R, piv, hit_bad=0, Dwt=None):
    """Full exact stats record from canonical/any full-rank generator R."""
    if Dwt is None:
        D, wt = L.buildD(R)
    else:
        D, wt = Dwt
    st = L.stats_from_D(D, wt)
    rec = {"K": [[int(x) for x in row] for row in R.tolist()],
           "rank": RANK, "pivots": [int(x) for x in piv],
           "hit_bad": int(hit_bad)}
    rec.update(st)
    return rec


def record_from_K_full(K, check_hitting=True):
    """Strict full evaluation: RREF -> staged hitting -> MITM D -> stats."""
    rr = L.rref_mod7(np.asarray(K, dtype=np.int64))
    if rr is None:
        return None
    R, piv = rr
    if check_hitting:
        bad = L.hitting_bad(R)
        if bad != 0:
            return None
    else:
        bad = 0
    return record_from_R(R, piv, hit_bad=bad)


def compact(rec):
    return L.compact(rec)


def archive_key(rec):
    return tuple(tuple(int(x) for x in row) for row in rec["K"])


def add_archive(archive, rec, cap=3, maxlen=90):
    if rec is None:
        return archive
    kk = archive_key(rec)
    archive = [r for r in archive if archive_key(r) != kk]
    archive.append(compact(rec))
    archive.sort(key=lambda r: r["R_phi"])
    counts = {}
    out = []
    for r in archive:
        k = (int(r["D"]), round(float(r["R_phi"]), 8))
        counts[k] = counts.get(k, 0) + 1
        if counts[k] <= cap:
            out.append(r)
        if len(out) >= maxlen:
            break
    return out


def save_json(path, obj):
    tmp = str(path) + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f)
    os.replace(tmp, path)


def read_json(path):
    try:
        with open(path) as f:
            return json.load(f)
    except Exception:
        return None


# --------------------------------- order evaluator ---------------------------
class OrderEvaluator:
    """Exact R_phi for coordinate permutations of a fixed signed kernel D."""

    def __init__(self, D, wt):
        self.Dint = np.asarray(D, dtype=np.int64)
        self.wt = np.asarray(wt)
        w = L.U_POW[self.wt.astype(np.int64)]
        self.Z = float(w.sum())
        self.r = w / self.Z
        self.Ea = float(np.sum(self.r * self.wt))
        self.target = self.Ea * L.LN1U
        self.m = int(len(self.r))

    def rphi(self, perm):
        perm = np.asarray(perm, dtype=np.int64)
        keys = self.Dint[:, perm] @ POW7
        order = np.argsort(keys, kind="stable")
        ks = keys[order]
        wk = self.r[order]
        Ephi = 0.0
        n = N
        for i in range(n):
            div_child = int(7 ** (n - 1 - i))
            cc = ks // div_child
            ch_start = np.flatnonzero(np.r_[True, cc[1:] != cc[:-1]])
            cw = np.add.reduceat(wk, ch_start)
            if i == 0:
                gm = np.array([1.0])
                parent_idx = np.zeros(len(cw), dtype=np.int64)
            else:
                div_parent = int(7 ** (n - i))
                pc = ks // div_parent
                pstart = np.flatnonzero(np.r_[True, pc[1:] != pc[:-1]])
                gm = np.add.reduceat(wk, pstart)
                parent_idx = np.searchsorted(pstart, ch_start, side="right") - 1
            sumsq = np.bincount(parent_idx, weights=cw * cw, minlength=len(gm))
            C = sumsq / (gm * gm)
            Ephi += float(np.sum(gm * L.phi_fast(C)))
        return Ephi - self.target

    def r2(self, perm):
        perm = np.asarray(perm, dtype=np.int64)
        keys = self.Dint[:, perm] @ POW7
        order = np.argsort(keys, kind="stable")
        ks = keys[order]
        wk = self.r[order]
        Eneg = 0.0
        n = N
        for i in range(n):
            div_child = int(7 ** (n - 1 - i))
            cc = ks // div_child
            ch_start = np.flatnonzero(np.r_[True, cc[1:] != cc[:-1]])
            cw = np.add.reduceat(wk, ch_start)
            if i == 0:
                gm = np.array([1.0])
                parent_idx = np.zeros(len(cw), dtype=np.int64)
            else:
                div_parent = int(7 ** (n - i))
                pc = ks // div_parent
                pstart = np.flatnonzero(np.r_[True, pc[1:] != pc[:-1]])
                gm = np.add.reduceat(wk, pstart)
                parent_idx = np.searchsorted(pstart, ch_start, side="right") - 1
            sumsq = np.bincount(parent_idx, weights=cw * cw, minlength=len(gm))
            C = sumsq / (gm * gm)
            Eneg += float(np.sum(gm * (-np.log(C))))
        return Eneg - self.target


def make_order_evaluator(rec):
    D, wt = L.buildD(np.array(rec["K"], dtype=np.int64))
    return OrderEvaluator(D, wt)


# --------------------------- incremental CodeState ---------------------------
class CodeState:
    """Full codeword value table for a rank-7 hitting generator K (7x21)."""

    def __init__(self, K):
        self.K = np.array(K, dtype=np.int64) % 7
        assert L.rref_mod7(self.K) is not None, "rank<7"
        Vf = L._COF @ self.K.astype(np.float32)
        self.V = (np.rint(Vf).astype(np.int16) % 7).astype(np.int8)
        self.hit = (self.V == 3) | (self.V == 4)
        self.total = self.hit.sum(axis=1).astype(np.int16)
        self.bad = int((self.total == 0).sum())

    @classmethod
    def from_arrays(cls, K, V, hit, total):
        obj = cls.__new__(cls)
        obj.K = K
        obj.V = V
        obj.hit = hit
        obj.total = total
        obj.bad = int((total == 0).sum())
        return obj

    def overlay(self):
        return Overlay(self)

    def full_check(self):
        """Slow independent cross-check against n21_lib staged hitting."""
        rr = L.rref_mod7(self.K)
        if rr is None:
            return {"rank": 0}
        bad = L.hitting_bad(rr[0])
        return {"rank": 7, "bad": bad, "state_bad": self.bad,
                "match": bad == self.bad}


class Overlay:
    """Lazy copy of a CodeState supporting rank-1 updates / column moves."""

    def __init__(self, st):
        self.st = st
        self.total = st.total.copy()
        self.Vmod = {}
        self.hitmod = {}
        self.Kmod = st.K.copy()

    def get_v(self, j):
        return self.Vmod.get(j, self.st.V[:, j])

    def get_hit(self, j):
        return self.hitmod.get(j, self.st.hit[:, j])

    def bad_count(self):
        return int((self.total == 0).sum())

    def trial_rank1(self, u, w, require_bad0=True):
        """Try K <- K + u w^T (u in F7^7, w in F7^21). Returns dict or None.

        If require_bad0, returns None unless the result is hitting.
        Otherwise returns {"newbad": int, ...} even for non-hitting trials
        (does NOT commit).
        """
        u = np.asarray(u, dtype=np.int64) % 7
        w = np.asarray(w, dtype=np.int64) % 7
        cols = np.flatnonzero(w)
        if len(cols) == 0 or not np.any(u):
            return None
        au = np.rint(L._COF @ u.astype(np.float32)).astype(np.int16) % 7
        total = self.total.copy()
        newvals = {}
        newhits = {}
        for c in cols:
            wc = int(w[c])
            oldv = self.get_v(int(c))
            nv = (oldv.astype(np.int16) + au * wc) % 7
            nv = nv.astype(np.int8)
            nh = (nv == 3) | (nv == 4)
            oldh = self.get_hit(int(c))
            total = total + nh.astype(np.int16) - oldh.astype(np.int16)
            newvals[int(c)] = nv
            newhits[int(c)] = nh
        bad = int((total == 0).sum())
        if require_bad0 and bad != 0:
            return None
        Kmod = self.Kmod.copy()
        for c in cols:
            Kmod[:, int(c)] = (Kmod[:, int(c)] + u * int(w[int(c)])) % 7
        if bad == 0 and L.rref_mod7(Kmod) is None:
            return None
        return {"newbad": bad, "total": total, "newvals": newvals,
                "newhits": newhits, "Kmod": Kmod, "u": u, "w": w}

    def commit(self, tr):
        self.total = tr["total"]
        self.Kmod = tr["Kmod"]
        for c, nv in tr["newvals"].items():
            self.Vmod[c] = nv
        for c, nh in tr["newhits"].items():
            self.hitmod[c] = nh

    def apply_rank1(self, u, w):
        tr = self.trial_rank1(u, w, require_bad0=True)
        if tr is None:
            return False
        self.commit(tr)
        return True

    def trial_col(self, j, v):
        """Column j replacement col_j <- col_j + v (v in F7^7)."""
        v = np.asarray(v, dtype=np.int64) % 7
        if not np.any(v):
            return None
        w = np.zeros(N, dtype=np.int64)
        w[int(j)] = 1
        return self.trial_rank1(v, w, require_bad0=True)

    def apply_col(self, j, v):
        tr = self.trial_col(j, v)
        if tr is None:
            return False
        self.commit(tr)
        return True

    def estruct(self, j):
        """Exact feasible-column structure for column j at the overlay state."""
        hitj = self.get_hit(j)
        sel = np.flatnonzero((self.total == 1) & hitj)
        A = L._CO[sel].copy()
        cj = self.get_v(j)[sel].copy()
        return U.feasible_structure({"A": A, "cj": cj, "idx": sel.astype(np.int32)})

    def sample_feasible(self, j, rng, est=None):
        if est is None:
            est = self.estruct(j)
        return U.sample_feasible_column(est, rng)

    def to_state(self):
        if int((self.total == 0).sum()) != 0:
            return None
        if L.rref_mod7(self.Kmod) is None:
            return None
        V = self.st.V.copy()
        H = self.st.hit.copy()
        for c in self.Vmod:
            V[:, c] = self.Vmod[c]
        for c in self.hitmod:
            H[:, c] = self.hitmod[c]
        return CodeState.from_arrays(self.Kmod.copy(), V, H, self.total.copy())


# ------------------------ peer / state polling helpers --------------------
def records_from_state_file(path, max_archive=40):
    out = []
    d = read_json(path)
    if not isinstance(d, dict):
        return out
    for r in ([d.get("best")] if d.get("best") else []) + list(d.get("archive") or [])[:max_archive]:
        if isinstance(r, dict) and "K" in r and isinstance(r["K"], list):
            out.append(r)
    return out


def find_7x21_matrices(obj, out=None, depth=0, maxdepth=7):
    """Recursively collect any 7x21 int matrix with entries 0..6."""
    if out is None:
        out = []
    if depth > maxdepth:
        return out
    if isinstance(obj, dict):
        for v in obj.values():
            find_7x21_matrices(v, out, depth + 1, maxdepth)
    elif isinstance(obj, list):
        if len(obj) == 7 and all(isinstance(r, list) and len(r) == 21 and
                                 all(isinstance(x, (int, float)) and float(x).is_integer()
                                     for x in r) for r in obj):
            M = np.array(obj, dtype=np.int64)
            if M.min() >= 0 and M.max() <= 6:
                out.append([[int(x) for x in r] for r in obj])
            return out
        for v in obj:
            if isinstance(v, (dict, list)):
                find_7x21_matrices(v, out, depth + 1, maxdepth)
    return out


PEER_SCAN_DIRS = [
    MEMBER.parent / "c7-e-w1" / "outputs" / "states",
    MEMBER.parent / "c7-e-w1" / "outputs",
    MEMBER.parent.parent.parent / "pod_s_spectral" / "w1_n21_deep" / "outputs",
    MEMBER.parent.parent.parent / "pod_s_spectral" / "w2_orders_edits" / "outputs",
]


def poll_peer_records(seen_keys, my_states_dir=STATES, include_other_my=True,
                      max_files_per_poll=80):
    """Return list of (source, K_list) for unseen 7x21 matrices in peer/own
    state files. seen_keys is a set updated in place with RREF bytes when known.
    """
    cands = []
    paths = []
    for d in PEER_SCAN_DIRS:
        if d.exists():
            paths.extend(sorted(d.glob("*.json"))[-max_files_per_poll:])
    if my_states_dir.exists():
        paths.extend(sorted(my_states_dir.glob("state_*.json")))
    for p in paths:
        try:
            if p.stat().st_size > 4_000_000:
                continue
        except OSError:
            continue
        if p.suffix != ".json":
            continue
        d = read_json(p)
        if d is None:
            continue
        if isinstance(d, dict) and "best" in d and "archive" in d and "role" in d:
            # worker state: use best+archive compact records directly
            recs = ([d["best"]] if d.get("best") else []) + list(d.get("archive") or [])[:20]
            for r in recs:
                if isinstance(r, dict) and "K" in r:
                    cands.append((p.name + ":" + str(d.get("role")), r["K"]))
            continue
        mats = find_7x21_matrices(d)
        for M in mats:
            cands.append((p.name, M))
    new = []
    for src, K in cands:
        key, R, piv = key_of_rows(K)
        if key is None or key in seen_keys:
            continue
        seen_keys.add(key)
        new.append((src, K))
    return new


# ------------------------------ state writer --------------------------------
def write_state(role, state, arch, best, counts, start, deadline, extra=None):
    state["counts"] = counts
    state["best"] = best
    state["archive"] = arch[:60]
    state["archive_len"] = len(arch)
    state["elapsed_sec"] = round(time.time() - start, 2)
    state["complete"] = time.time() >= deadline
    state["improved_over_baseline"] = bool(best and best["R_phi"] < BASE_RPHI - TOL)
    state["improved_over_peer"] = bool(best and best["R_phi"] < PEER_RPHI - TOL)
    if extra:
        state.update(extra)
    save_json(STATES / f"state_{role}.json", state)
