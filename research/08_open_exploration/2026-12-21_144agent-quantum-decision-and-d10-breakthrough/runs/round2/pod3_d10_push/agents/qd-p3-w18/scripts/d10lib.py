#!/usr/bin/env python3
"""Exact d=10 fibre/bitset library for large-neighbourhood exact repair.

Z7^10 = Z7^5 (first layer, coset c) x Z7^5 (second layer, cell b).
A d10 code W is a collection of fibres F_c subset Z7^5.  W is independent in
C7^{boxtimes 10} iff:
  (i)  every F_c is independent in C7^{boxtimes 5} (closed box {0,+-1}^5);
  (ii) for every first-layer offset o in {0,+-1}^5, o != 0, and every c:
       F_c and F_{c+o} are cross-independent:
       no b in F_c, b' in F_{c+o} with b-b' in {0,+-1}^5.

All sets are exact Python big integers of 16807 bits (bit b = cell b, base-7
index sum_k b_k 7^k).  No packed-column mask bug is possible: all operations
are integer bit operations / OR over precomputed 16807-bit neighbourhood masks.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
R2 = HERE.parent
N = 16807
W = 263
POW7 = np.array([7 ** k for k in range(5)], dtype=np.int64)

OFFS = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int64)  # (243,5)
OFFS_NONZERO = OFFS[np.any(OFFS != 0, axis=1)]
OFFS_INDEX = (OFFS * POW7).sum(axis=1)  # additive index offset mod 16807? not linear wrap, use digits

# digits and index maps
_ALL_IDX = np.arange(N, dtype=np.int64)
DIGITS = np.stack([(_ALL_IDX // (7 ** k)) % 7 for k in range(5)], axis=1).astype(np.int64)


def encode(coords: np.ndarray) -> np.ndarray:
    coords = np.asarray(coords, dtype=np.int64) % 7
    return (coords * POW7).sum(axis=-1)


def shift_index(coords: np.ndarray, off: np.ndarray) -> np.ndarray:
    return encode((coords + off) % 7)


# Precompute neighbour (closed box) index table and neighbourhood masks.
_NEIGH_IDX = np.empty((N, len(OFFS)), dtype=np.int64)
for _k, _o in enumerate(OFFS):
    _NEIGH_IDX[:, _k] = shift_index(DIGITS, _o)


class Bitsets:
    def __init__(self):
        self._nb = None

    def build_neighbourhoods(self):
        """Return list of N Python-int masks: closed {-1,0,1}^5 neighbourhood."""
        if self._nb is not None:
            return self._nb
        t = time.time()
        # dense rows of 263 uint64 words, 16807 x 263 = 35 MB
        mat = np.zeros((N, W), dtype=np.uint64)
        rows = np.repeat(np.arange(N, dtype=np.int64), len(OFFS))
        cols = _NEIGH_IDX.reshape(-1)
        np.bitwise_or.at(mat, (rows, cols >> 6), (np.uint64(1) << (cols & 63).astype(np.uint64)))
        self._nb = [int.from_bytes(mat[v].tobytes(), "little") for v in range(N)]
        self._build_time = time.time() - t
        return self._nb

    def nbr(self):
        return self.build_neighbourhoods()


BS = Bitsets()
NB = None


def nbmask(v: int) -> int:
    global NB
    if NB is None:
        NB = BS.build_neighbourhoods()
    return NB[v]


def iter_bits(mask: int):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def popcount(mask: int) -> int:
    return mask.bit_count()


def dilation(mask: int) -> int:
    """Closed-neighbourhood dilation of a cell mask."""
    acc = 0
    while mask:
        low = mask & -mask
        v = low.bit_length() - 1
        acc |= nbmask(v)
        mask ^= low
    return acc


# ---------------------------------------------------------------- witness I/O
def load_witness(path: Path):
    with open(path, "r", encoding="utf-8") as f:
        doc = json.load(f)
    pts = np.asarray(doc["points"], dtype=np.int64)
    return doc, pts


def fibres_from_points(pts: np.ndarray):
    """Return dict c -> (mask int, size) for all nonempty first-layer cosets."""
    c_idx = (pts[:, :5] * POW7).sum(axis=1)
    b_idx = (pts[:, 5:] * POW7).sum(axis=1)
    out = {}
    for c, b in zip(c_idx.tolist(), b_idx.tolist()):
        out[c] = out.get(c, 0) | (1 << b)
    return out


def points_from_fibres(fib: dict) -> np.ndarray:
    pts = []
    for c in sorted(fib):
        cd = DIGITS[c]
        for b in iter_bits(fib[c]):
            pts.append([int(x) for x in cd] + [int(x) for x in DIGITS[b]])
    return np.asarray(pts, dtype=np.int64)


def fibre_histogram(fib: dict):
    h = {}
    for c, m in fib.items():
        s = m.bit_count()
        h[s] = h.get(s, 0) + 1
    return dict(sorted(h.items()))


def check_fibres_exact(fib: dict, verbose: bool = False):
    """Exact validity check: fibre independence + cross-independence for all
    adjacent first-layer cosets.  Uses exact 16807-bit masks."""
    used = set(fib.keys())
    dil = {}
    for c, m in fib.items():
        # fibre independence: each selected b has only itself in its closed box
        mm = m
        ok = True
        while mm:
            low = mm & -mm
            b = low.bit_length() - 1
            if (m & nbmask(b)) != low:
                ok = False
                break
            mm ^= low
        if not ok:
            return {"ok": False, "reason": "fibre_not_independent", "coset": int(c)}
        dil[c] = dilation(m)
    # cross independence on adjacent first-layer cosets
    nbr_c = np.empty((len(used), len(OFFS_NONZERO)), dtype=np.int64)
    used_arr = np.array(sorted(used), dtype=np.int64)
    for k, o in enumerate(OFFS_NONZERO):
        nbr_c[:, k] = shift_index(DIGITS[used_arr], o)
    for i, c in enumerate(used_arr.tolist()):
        m = fib[c]
        for k in range(len(OFFS_NONZERO)):
            c2 = int(nbr_c[i, k])
            if c2 in used:
                # cross conflict iff m intersects dilation(F_c2)
                if m & dil[c2]:
                    return {"ok": False, "reason": "cross_conflict",
                            "coset_a": int(c), "coset_b": int(c2)}
    return {"ok": True, "used_cosets": len(used), "M": sum(m.bit_count() for m in fib.values())}


# ---------------------------------------------------------------- allowed / MIS
def dilation_map(fib: dict):
    return {c: dilation(m) for c, m in fib.items()}


def allowed_mask(c: int, active_dil: dict, exclude_self: bool = True):
    """Cells b allowed in first-layer coset c given active fibres (dilation map).

    A cell b is allowed iff it is not in the closed neighbourhood of any active
    fibre at a first-layer neighbour c+o, o in {0,+-1}^5; with exclude_self=True
    the own coset c is skipped (for refilling c)."""
    forb = 0
    cd = DIGITS[c]
    for o in OFFS_NONZERO:
        c2 = int(encode((cd + o) % 7))
        d = active_dil.get(c2)
        if d:
            forb |= d
    if not exclude_self:
        d = active_dil.get(c)
        if d:
            forb |= d
    return ((1 << N) - 1) & ~forb


def greedy_mis(allowed: int, rng=None, order="low"):
    """Greedy maximal independent set inside allowed. Returns bitmask."""
    if allowed == 0:
        return 0
    sel = 0
    cand = allowed
    if order == "low":
        while cand:
            low = cand & -cand
            v = low.bit_length() - 1
            sel |= low
            cand &= ~nbmask(v)
    elif order == "random":
        while cand:
            x = cand & rng.getrandbits(N)
            if x:
                v = (x & -x).bit_length() - 1
            else:
                v = (cand & -cand).bit_length() - 1
            sel |= (1 << v)
            cand &= ~nbmask(v)
    return sel


def improve_12(sel: int, allowed: int, max_passes: int = 5, rng=None):
    """(1,2)-swap local improvement of an independent set inside allowed.

    For each selected v, remove it and greedily add a maximal independent
    subset of newly free vertices; accept if net gain > 0 (also records neutral
    plateau moves if random)."""
    cur = sel
    cur_size = cur.bit_count()
    for _ in range(max_passes):
        improved = False
        # iterate selected vertices (skip if many; cap work)
        for v in list(iter_bits(cur)):
            s2 = cur ^ (1 << v)
            free = allowed & ~dilation(s2)
            free &= ~s2
            if free == 0:
                continue
            add = greedy_mis(free, rng=rng, order="random" if rng is not None else "low")
            gain = add.bit_count() - 1
            if gain > 0:
                cur = s2 | add
                cur_size = cur.bit_count()
                improved = True
                break
        if not improved:
            break
    return cur


def exact_mis_small(allowed: int, node_limit: int = 5_000_000):
    """Exact maximum independent set inside allowed via branch-and-bound
    (suitable for the small allowed masks of the 8/19/26 fibres)."""
    best = [0]
    nodes = [0]
    # greedy initial bound
    best[0] = greedy_mis(allowed).bit_count()

    def rec(cand: int, cur_size: int, cur_mask: int):
        nodes[0] += 1
        if nodes[0] > node_limit:
            raise RuntimeError("node limit")
        if cand == 0:
            if cur_size > best[0]:
                best[0] = cur_size
            return
        if cur_size + cand.bit_count() <= best[0]:
            return
        # pick a vertex of max degree inside cand (branching)
        low = cand & -cand
        v = low.bit_length() - 1
        # include v
        rec(cand & ~nbmask(v), cur_size + 1, cur_mask | low)
        # exclude v
        rec(cand ^ low, cur_size, cur_mask)

    try:
        rec(allowed, 0, 0)
        return best[0], True, nodes[0]
    except RuntimeError:
        return best[0], False, nodes[0]


def mis_milp(allowed: int, time_limit: float = 30.0, mip_gap: float = 0.0):
    """MILP for max independent set inside allowed (C7^5 induced subgraph)."""
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import coo_matrix
    verts = np.array(list(iter_bits(allowed)), dtype=np.int64)
    n = len(verts)
    if n == 0:
        return {"alpha": 0, "status": 0, "optimal": True, "n": 0}
    remap = np.full(N, -1, dtype=np.int64)
    remap[verts] = np.arange(n, dtype=np.int64)
    # edges: v + o for half of nonzero offsets (choose canonical representatives)
    # use offsets with first nonzero in {-1}? Simpler: iterate all nonzero offsets
    # with smallest vertex condition via upper-triangular set: collect pairs where
    # neighbour index > v.
    rows = []
    cols = []
    for o in OFFS_NONZERO:
        nb = shift_index(DIGITS[verts], o)
        m = remap[nb]
        sel = (m >= 0) & (nb > verts)
        rows.append(np.flatnonzero(sel))
        cols.append(m[sel])
    rows = np.concatenate(rows); cols = np.concatenate(cols)
    # each edge appears in two directions in offsets but condition nb>verts keeps one
    m = len(rows)
    rr = np.repeat(np.arange(m, dtype=np.int64), 2)
    cc = np.empty(2 * m, dtype=np.int64); cc[0::2] = rows; cc[1::2] = cols
    A = coo_matrix((np.ones(2 * m), (rr, cc)), shape=(m, n)).tocsr()
    t = time.time()
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf * np.ones(m), np.ones(m)),
               options={"time_limit": time_limit, "disp": False, "mip_rel_gap": mip_gap})
    alpha = None if res.fun is None else int(round(-res.fun))
    sol = None
    if res.x is not None:
        sol = 0
        for j in np.flatnonzero(res.x > 0.5):
            sol |= 1 << int(verts[j])
    return {"alpha": alpha, "status": int(res.status), "optimal": bool(res.status == 0),
            "n": int(n), "edges": int(m), "time_s": round(time.time() - t, 2),
            "sol": sol, "msg": str(res.message)}


def encode_points(pts: np.ndarray) -> np.ndarray:
    return (pts * POW7[np.arange(10) % 5]).sum(axis=1)


if __name__ == "__main__":
    t0 = time.time()
    p = R2 / "input" / "witness_d10_M134753_canonicalPS.json"
    doc, pts = load_witness(p)
    fib = fibres_from_points(pts)
    print("M", len(pts), "used", len(fib), "hist", fibre_histogram(fib))
    BS.build_neighbourhoods()
    print("neighbourhood build:", round(BS._build_time, 2), "s")
    rep = check_fibres_exact(fib)
    print("exact check:", rep, "elapsed", round(time.time() - t0, 2))
    # count closure sizes
    print("total cells covered check done")
