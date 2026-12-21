"""Exact bitset / integer library for d=6 Z_7^6 local structure (Round 2, lq-p3-w11)."""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np

AGENT_DIR = Path(__file__).resolve().parent
POD3_R2 = AGENT_DIR.parents[1]
CAMPAIGN_DIR = AGENT_DIR.parents[4]
BASE_WITNESS = POD3_R2 / "common" / "base" / "witness_d6_M1120.json"
BASE_WITNESS_1119 = POD3_R2 / "common" / "base" / "witness_d6_M1119.json"
D = 6
N = 7 ** D
BASE_NUM = 32588407547461085
BASE_DEN = 10 ** 16


def load_points(path: Path) -> list[tuple[int, ...]]:
    with open(path) as f:
        data = json.load(f)
    pts = [tuple(int(v) for v in p) for p in data["points"]]
    assert len(pts) == int(data["claimed_M"])
    assert len(pts) == len(set(pts))
    assert all(len(p) == D and all(0 <= v < 7 for v in p) for p in pts)
    return pts


def points_to_index(points, d=D) -> np.ndarray:
    arr = np.asarray(points, dtype=np.int64)
    idx = np.zeros(arr.shape[0], dtype=np.int64)
    for j in range(d):
        idx = idx * 7 + arr[:, j]
    return idx


def index_to_points(idx, d=D) -> np.ndarray:
    idx = np.asarray(idx, dtype=np.int64).copy()
    out = np.zeros((idx.shape[0], d), dtype=np.int64)
    for j in range(d - 1, -1, -1):
        out[:, j] = idx % 7
        idx //= 7
    return out


_OFF = None


def offsets() -> np.ndarray:
    global _OFF
    if _OFF is None:
        _OFF = np.asarray(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int64)
    return _OFF


def neighbor_counts_separable(points, d=D) -> np.ndarray:
    arr = np.zeros((7,) * d, dtype=np.int32)
    arr[tuple(np.asarray(points, dtype=np.int64).T)] = 1
    n = arr
    for ax in range(d):
        n = n + np.roll(n, 1, axis=ax) + np.roll(n, -1, axis=ax)
    return n.reshape(-1)


def neighbor_counts_direct(points, d=D, first_center=False):
    Nn = 7 ** d
    counts = np.zeros(Nn, dtype=np.int32)
    first = np.full(Nn, -1, dtype=np.int32)
    pts = np.asarray(points, dtype=np.int64)
    K = 3 ** d
    digits3 = np.array([6, 0, 1], dtype=np.int64)
    chunk = max(1, 2_000_000 // K)
    for s in range(0, len(pts), chunk):
        e = min(len(pts), s + chunk)
        m = e - s
        # indices: (m, K) base-7 of (x + off) mod 7
        dig = pts[s:e]
        idx = np.zeros((m, K), dtype=np.int64)  # need 3d broadcasting
        # build via broadcasting over digits: start (m,1), append axes
        cur = np.zeros((m, 1), dtype=np.int64)
        for j in range(d):
            cur = cur[:, :, None] * 7 + ((dig[:, j][:, None, None] + digits3[None, None, :]) % 7)
            cur = cur.reshape(m, -1)
        flat = cur.reshape(-1)
        centers = np.repeat(np.arange(s, e, dtype=np.int32), K)
        if first_center:
            zm = counts[flat] == 0
            first[flat[zm]] = centers[zm]
        bc = np.bincount(flat, minlength=Nn).astype(np.int32)
        counts += bc
    return (counts, first) if first_center else counts


def box_selfcheck(points, d=D):
    cnt = neighbor_counts_separable(points, d)
    idx = points_to_index(points, d)
    vals = cnt[idx]
    return {"all_self_counts_1": bool(np.all(vals == 1)), "min": int(vals.min()), "max": int(vals.max())}


def direct_pairwise_check(points, d=D, chunk=128):
    A = np.asarray(points, dtype=np.int16)
    M = A.shape[0]
    bad = 0
    mind = 7
    for s in range(0, M, chunk):
        e = min(M, s + chunk)
        diff = np.abs(A[s:e, None, :] - A[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        cheb = diff.max(axis=2)
        cheb[np.arange(e - s), np.arange(s, e)] = 7
        bad += int(np.count_nonzero(cheb <= 1))
        mind = min(mind, int(cheb.min()))
    return {"conflicting_pairs": bad, "min_pairwise_chebyshev": mind, "independent": bad == 0}


def beats_baseline(M, d=D):
    return M * (BASE_DEN ** d) > BASE_NUM ** d


def confusable_matrix(P: np.ndarray) -> np.ndarray:
    """Boolean n x n matrix; True on edges between distinct confusable points (not diagonal)."""
    P = np.asarray(P, dtype=np.int16)
    n = P.shape[0]
    A = np.zeros((n, n), dtype=bool)
    for s in range(0, n, 256):
        e = min(n, s + 256)
        diff = np.abs(P[s:e, None, :] - P[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        adj = diff.max(axis=2) <= 1
        adj[np.arange(e - s), np.arange(s, e)] = False
        A[s:e] = adj
    return A


def mis_exact(adj_bits: list[int] | np.ndarray, n: int | None = None):
    """Exact maximum independent set via bitset branch-and-bound.

    adj_bits: list of Python int bitmasks (neighbour bits) OR bool adjacency matrix.
    Returns (list_of_vertices, alpha).  Uses a simple coloring/greedy upper bound.
    """
    import numpy as _np
    if isinstance(adj_bits, np.ndarray):
        n = int(adj_bits.shape[0])
        masks = []
        for i in range(n):
            m = 0
            row = adj_bits[i]
            for j in np.flatnonzero(row):
                m |= 1 << int(j)
            masks.append(m)
    else:
        masks = list(adj_bits)
        if n is None:
            n = len(masks)
    best = []
    # order vertices by degree ascending for search (keep original ids)
    order = sorted(range(n), key=lambda i: masks[i].bit_count())
    # rebuild bitmasks in new positions? simpler keep original ids and represent
    # remaining as bitmask over original ids.
    full = (1 << n) - 1

    def color_bound(cand_mask: int) -> int:
        # greedy coloring of induced subgraph; upper bound on independent set size
        # independent set picks at most one per colour class
        remaining = cand_mask
        colours = 0
        while remaining:
            colours += 1
            avail = remaining
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                remaining &= ~b
                avail &= ~b
                avail &= ~masks[v]
        return colours

    def expand(cand: int, chosen: list[int]):
        nonlocal best
        if cand == 0:
            if len(chosen) > len(best):
                best = list(chosen)
            return
        if len(chosen) + cand.bit_count() <= len(best):
            return
        if len(chosen) + color_bound(cand) <= len(best):
            return
        # pick vertex with max degree in cand? branch on first bit of greedy colour
        # choose vertex of max degree within cand for branching
        tmp = cand
        pick = -1
        pickdeg = -1
        while tmp:
            b = tmp & -tmp
            v = b.bit_length() - 1
            tmp &= ~b
            deg = (masks[v] & cand).bit_count()
            if deg > pickdeg:
                pickdeg = deg
                pick = v
        b = 1 << pick
        # include pick
        chosen.append(pick)
        expand(cand & ~b & ~masks[pick], chosen)
        chosen.pop()
        # exclude pick
        expand(cand & ~b, chosen)

    expand(full, [])
    return sorted(best), len(best)
