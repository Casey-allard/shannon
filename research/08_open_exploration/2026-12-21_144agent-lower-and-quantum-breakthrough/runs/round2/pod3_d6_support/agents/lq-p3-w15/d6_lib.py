#!/usr/bin/env python3
"""Fast exact-integer primitives for Z_7^6 independent-set search.

Encoding: point (c0,...,c5) -> index sum_j c_j*7^j in [0,117649).
The conflict graph is the strong product C_7^{boxtimes 6}; a word x conflicts
with y iff cyclic distance <=1 in all 6 coordinates (x=y included).
The closed 3^6 box B[x] = x + {-1,0,1}^6 has 729 vertices.
"""
import itertools
import json

import numpy as np

D = 6
N = 7 ** D
W = (7 ** np.arange(D)).astype(np.int64)
OFFS = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int64)
DIG = np.empty((N, D), dtype=np.int8)
_ar = np.arange(N)
for _j in range(D):
    DIG[:, _j] = (_ar // (7 ** _j)) % 7
# decode table as list of tuples for fast iteration
COORD_LIST = [tuple(int(x) for x in DIG[i]) for i in range(N)]


_BOX_TABLE = None


def load_box_table(path="/tmp/d6_box_table_v1.npy"):
    """Load (or keep) the full (117649,729) int32 box table if available.
    The table is only a speed cache; every lookup is exact integer indexing."""
    global _BOX_TABLE
    import os
    if _BOX_TABLE is None and os.path.exists(path):
        _BOX_TABLE = np.load(path)
    return _BOX_TABLE


def box_of_idx(v):
    """Closed neighborhood index array (729 entries) of vertex index v."""
    if _BOX_TABLE is not None:
        return _BOX_TABLE[int(v)]
    return (((DIG[int(v)].astype(np.int64) + OFFS) % 7) @ W)


def encode_points(points):
    arr = np.asarray(points, dtype=np.int64)
    return (arr @ W).astype(np.int64)


def decode_indices(indices):
    return [list(map(int, DIG[int(v)])) for v in indices]


def load_witness(path):
    with open(path, "r", encoding="utf-8") as f:
        w = json.load(f)
    pts = w["points"]
    return w, encode_points(pts)


def sha256_points(points):
    import hashlib
    arr = np.asarray(points, dtype=np.int64)
    h = hashlib.sha256()
    h.update(f"d={arr.shape[1]};M={arr.shape[0]};".encode())
    h.update(arr.tobytes())
    return h.hexdigest()


def verify_box_method(indices):
    """Exact method (a): occupancy bitset/box check N[x] cap S == {x}."""
    idx = [int(v) for v in indices]
    if len(set(idx)) != len(idx):
        return {"ok": False, "error": "duplicates"}
    occ = np.zeros(N, dtype=np.uint8)
    occ[np.array(idx, dtype=np.int64)] = 1
    bad = []
    for v in idx:
        b = box_of_idx(v)
        if int(occ[b].sum()) != 1 or int(occ[v]) != 1:
            bad.append(v)
    return {"ok": len(bad) == 0, "num_bad": len(bad), "bad_sample": bad[:10],
            "checked_points": len(idx), "box_size": 729, "N": N}


def verify_direct_method(indices):
    """Exact method (b): direct pure-Python pairwise cyclic L_inf check."""
    pts = [COORD_LIST[int(v)] for v in indices]
    if len(set(pts)) != len(pts):
        return {"ok": False, "error": "duplicates"}
    min_ok = True
    bad_pair = None
    for i in range(len(pts)):
        pi = pts[i]
        for j in range(i + 1, len(pts)):
            pj = pts[j]
            ok = False
            for q in range(D):
                diff = abs(pi[q] - pj[q])
                if min(diff, 7 - diff) >= 2:
                    ok = True
                    break
            if not ok:
                min_ok = False
                bad_pair = [i, j, list(pi), list(pj)]
                break
        if not min_ok:
            break
    return {"ok": min_ok, "bad_pair": bad_pair,
            "pairs_checked": len(pts) * (len(pts) - 1) // 2}


def verify_two(indices):
    a = verify_box_method(indices)
    b = verify_direct_method(indices)
    return {"ok": bool(a["ok"] and b["ok"]), "box": a, "direct": b}


def build_count(indices):
    if _BOX_TABLE is not None:
        ids = [int(v) for v in indices]
        if not ids:
            return np.zeros(N, dtype=np.int16)
        allidx = _BOX_TABLE[np.array(ids, dtype=np.int64)].reshape(-1)
        return np.bincount(allidx, minlength=N).astype(np.int16)
    cnt = np.zeros(N, dtype=np.int16)
    for v in indices:
        cnt[box_of_idx(v)] += 1
    return cnt


def greedy_fill_from_count(cnt, rng, trials=1, extra_priority=None):
    """Given cnt (number of current-set boxes covering each vertex), greedily
    fill free vertices (cnt==0) in random order.  Does not modify input cnt.
    Returns (best_added_indices, best_final_cnt)."""
    best = None
    best_cnt = None
    for t in range(trials):
        c = cnt.copy()
        C = np.flatnonzero(c == 0)
        if len(C) == 0:
            added = []
        else:
            order = C[rng.permutation(len(C))]
            if extra_priority is not None and t == 0:
                # put priority vertices first (they are in C)
                pri = np.array([v for v in extra_priority if c[v] == 0], dtype=np.int64)
                if len(pri):
                    mask = np.ones(len(order), dtype=bool)
                    pos = {int(v): i for i, v in enumerate(order)}
                    # simpler: build boolean priority marker over C
                    pset = set(map(int, pri))
                    order = np.array([v for v in order if int(v) in pset] +
                                     [v for v in order if int(v) not in pset], dtype=np.int64)
            added = []
            for v in order:
                vi = int(v)
                if c[vi] == 0:
                    added.append(vi)
                    c[box_of_idx(vi)] += 1
        if best is None or len(added) > len(best):
            best, best_cnt = added, c
    return best, best_cnt


class State:
    def __init__(self, indices):
        self.S = set(int(v) for v in indices)
        self.cnt = build_count(self.S)

    def remove(self, R):
        for v in R:
            if v in self.S:
                self.cnt[box_of_idx(v)] -= 1
                self.S.discard(v)

    def add(self, A):
        for v in A:
            if v not in self.S:
                self.cnt[box_of_idx(v)] += 1
                self.S.add(v)

    def save_points(self):
        return decode_indices(sorted(self.S))
