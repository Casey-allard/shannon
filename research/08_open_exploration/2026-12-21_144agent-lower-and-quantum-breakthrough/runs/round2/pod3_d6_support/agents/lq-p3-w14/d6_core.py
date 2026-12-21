"""Core exact-arithmetic state and incremental conflict-energy structure for
Z_7^6 independent-set search (d=6, N=7^6=117649, conflict degree 3^6-1=728).

Closed neighbourhoods have size 3^6=729.  `count[v]` is |S cap N_closed[v]|.
For v in S, count[v]-1 is its conflict degree; for v not in S, count[v] is
the number of blocked coordinates (0 => addable for free).
No floating arithmetic is used for witness verification.
"""
from __future__ import annotations

import itertools
import json
import os
import random
import numpy as np

D6 = 6
N = 7 ** D6
W = (7 ** np.arange(D6)).astype(np.int64)
OFFS = np.array(list(itertools.product((-1, 0, 1), repeat=D6)), dtype=np.int8)
DIG = np.empty((N, D6), dtype=np.int8)
for _j in range(D6):
    DIG[:, _j] = ((np.arange(N) // (7 ** _j)) % 7).astype(np.int8)

_NEIGH = None


def build_neigh():
    """Full neighbor table NEIGH[v, 0..728] as int32 (~343 MB).  Built once
    per process; exact base-7 cyclic arithmetic."""
    global _NEIGH
    if _NEIGH is not None:
        return _NEIGH
    cache = "/tmp/lq_p3_w14_neigh_d6.npy"
    if os.path.exists(cache):
        _NEIGH = np.load(cache)
        return _NEIGH
    table = np.empty((N, 729), dtype=np.int32)
    chunk = 2048
    for s in range(0, N, chunk):
        e = min(N, s + chunk)
        dig = DIG[s:e].astype(np.int16)  # (c,6)
        res = np.zeros((e - s, 729), dtype=np.int32)
        for j in range(D6):
            vals = (dig[:, j][:, None] + OFFS[:, j].astype(np.int16)[None, :]) % 7
            res += vals.astype(np.int32) * np.int32(W[j])
        table[s:e] = res
    try:
        np.save(cache, table)
    except Exception:
        pass
    _NEIGH = table
    return table


def point_index(pts):
    pts = np.asarray(pts, dtype=np.int64)
    return (pts @ W).astype(np.int64)


def idx_to_points(idxs):
    idxs = np.asarray(list(idxs), dtype=np.int64)
    return DIG[idxs].astype(np.int64)


def load_witness_points(path):
    with open(path) as f:
        obj = json.load(f)
    return np.array(obj["points"], dtype=np.int64), obj


class State:
    """Incremental conflict-energy state with O(729) add/remove updates."""

    def __init__(self, idxs, neigh=None):
        self.neigh = build_neigh() if neigh is None else neigh
        self.count = np.zeros(N, dtype=np.int16)
        self.inS = np.zeros(N, dtype=bool)
        self.S_list = []
        self.pos = {}
        for v in idxs:
            self.add(int(v))

    def add(self, v):
        if self.inS[v]:
            return False
        self.count[self.neigh[v]] += 1
        self.inS[v] = True
        self.pos[v] = len(self.S_list)
        self.S_list.append(v)
        return True

    def remove(self, v):
        if not self.inS[v]:
            return False
        self.count[self.neigh[v]] -= 1
        self.inS[v] = False
        p = self.pos.pop(v)
        last = self.S_list.pop()
        if p < len(self.S_list):
            self.S_list[p] = last
            self.pos[last] = p
        return True

    def conflicts_of(self, v):
        return int(self.count[v]) - 1 if self.inS[v] else int(self.count[v])

    def energy(self):
        if not self.S_list:
            return 0
        arr = np.fromiter(self.S_list, dtype=np.int64, count=len(self.S_list))
        return int((self.count[arr].astype(np.int64) - 1).sum() // 2)

    def size(self):
        return len(self.S_list)

    def copy_idxs(self):
        return list(self.S_list)

    def conflicting_vertices(self):
        return [v for v in self.S_list if self.count[v] > 1]

    def is_independent(self):
        return all(int(self.count[v]) == 1 for v in self.S_list)


def direct_check(points):
    """Direct cyclic L_inf independent-set check in Z7^6."""
    pts = [tuple(int(x) for x in p) for p in points]
    if len(set(pts)) != len(pts):
        return False, "duplicate"
    for p in pts:
        if len(p) != D6 or any(not (0 <= x < 7) for x in p):
            return False, "bad_point"
    n = len(pts)
    for i in range(n):
        a = pts[i]
        for j in range(i + 1, n):
            b = pts[j]
            # independent iff some coordinate has cyclic distance >= 2
            ok = False
            for c in range(D6):
                d = abs(a[c] - b[c]) % 7
                if min(d, 7 - d) >= 2:
                    ok = True
                    break
            if not ok:
                return False, (i, j)
    return True, n


def bitmask_check(points):
    """Big-integer closed-neighbourhood centre method: S is independent iff no
    centre point lies in the closed neighbourhood of an earlier point."""
    idxs = [int(x) for x in point_index(points)]
    if len(set(idxs)) != len(idxs):
        return False, "duplicate"
    occ = 0
    # base-7 flat index = idx; closed neighbourhood offset deltas {-1,0,1}^6
    offs = OFFS.astype(np.int64)
    for v in idxs:
        bit = 1 << v
        if occ & bit:
            return False, v
        dig = DIG[v].astype(np.int64)
        q = ((dig[None, :] + offs) % 7) @ W
        for u in q.tolist():
            occ |= 1 << int(u)
    return True, len(idxs)
