#!/usr/bin/env python3
"""Shared exact helpers for the d=6 Z7^6 exchange MILPs (lq-p3-w13, Round 2).

Coordinates are integers 0..6; the linear index is base-7 with coordinate 0
least significant.  All operations are exact integer arithmetic.
"""
import itertools
import json
import os
import numpy as np

D = 6
N = 7 ** D  # 117649
POW7 = np.array([7 ** i for i in range(D)], dtype=np.int64)
DELTAS = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int16)  # 3^6 = 729
NDEL = len(DELTAS)
HERE = os.path.dirname(os.path.abspath(__file__))
ROUND2 = os.path.dirname(os.path.dirname(HERE))
BASE_JSON = os.path.join(ROUND2, "common/base/witness_d6_M1120.json")
ROOT = HERE
for _ in range(8):
    ROOT = os.path.dirname(ROOT)
VERIFIER = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/checks/verify_lower_and_quantum.py")


def load_points(path=BASE_JSON):
    with open(path) as f:
        w = json.load(f)
    pts = [tuple(int(x) for x in p) for p in w["points"]]
    return w, pts


def encode(points):
    a = np.asarray(points, dtype=np.int64).reshape(-1, D)
    return a @ POW7


def decode(idx):
    idx = np.asarray(idx, dtype=np.int64)
    out = np.empty((len(idx), D), dtype=np.int16)
    r = idx.copy()
    for i in range(D):
        out[:, i] = r % 7
        r //= 7
    return out


def closed_neighbours(idx):
    """(m, 729) array of linear indices in the closed 3^6 neighbourhood."""
    dig = decode(idx)  # (m,6) int16
    nb = (dig[:, None, :] + DELTAS[None, :, :]) % 7
    return nb @ POW7


def blocker_counts(S_idx):
    """Return bcnt (length N) = number of s in S whose closed neighbourhood contains v,
    and nbr_idx (len(S), 729)."""
    nbr = closed_neighbours(S_idx)
    bcnt = np.bincount(nbr.ravel(), minlength=N).astype(np.int32)
    return bcnt, nbr


def pool_for_k(S_idx, bcnt, k):
    """outside vertices (not in S) with blocker count <= k."""
    inS = np.zeros(N, dtype=bool)
    inS[S_idx] = True
    mask = (~inS) & (bcnt <= k)
    return np.flatnonzero(mask)


def build_pool_data(S_idx, pool_idx, nbr_idx):
    """Return:
       pool_id: int32 length N, -1 outside pool else index in pool_idx
       blockers: list[list[int]] of S-local indices blocking each pool vertex
       edges: (E,2) int32 pool-local conflict pairs i<j
    """
    npool = len(pool_idx)
    pool_id = np.full(N, -1, dtype=np.int32)
    pool_id[pool_idx] = np.arange(npool, dtype=np.int32)

    blockers = [[] for _ in range(npool)]
    # S-pool incidences: total <= k*npool
    for s in range(len(S_idx)):
        nb = nbr_idx[s]
        ids = pool_id[nb]
        hit = ids[ids >= 0]
        for pid in hit:
            blockers[int(pid)].append(s)

    # pool-pool conflict edges
    edges = []
    dig = decode(pool_idx)
    chunk = 2000
    for start in range(0, npool, chunk):
        end = min(npool, start + chunk)
        nb = (dig[start:end, None, :] + DELTAS[None, :, :]) % 7
        nb = nb @ POW7
        ids = pool_id[nb]  # (chunk,729)
        for local_i in range(end - start):
            ii = start + local_i
            js = ids[local_i]
            js = js[(js > ii) & (js >= 0)]
            for j in js:
                edges.append((ii, int(j)))
    edges = np.array(edges, dtype=np.int32).reshape(-1, 2)
    return pool_id, blockers, edges


def verify_two_methods(points):
    """Two exact independent-set verifications on d=6 Z7^6:
       (i) packed 7^6 bitset closed-neighbourhood count (must equal 1 at every center)
       (ii) direct cyclic-coordinate Chebyshev pairwise loop (int16).
    """
    pts = np.asarray(points, dtype=np.int64).reshape(-1, D)
    M = len(pts)
    idx = encode(pts)
    # (i) closed-neighbourhood count via 7^6 bitset / byte array
    sel = np.zeros(N, dtype=np.uint8)
    sel[idx] = 1
    if int(sel.sum()) != M:
        return {"ok": False, "M": M, "reason": "duplicate points", "method_i": {"ok": False}, "method_ii": {"ok": False}}
    if not (pts >= 0).all() or not (pts < 7).all():
        return {"ok": False, "M": M, "reason": "coordinate out of range", "method_i": {"ok": False}, "method_ii": {"ok": False}}
    nbr = closed_neighbours(idx)  # (M,729)
    counts = sel[nbr].sum(axis=1)
    bad_i = int((counts != 1).sum())
    maxc = int(counts.max())
    # (ii) direct cyclic Chebyshev
    p = pts.astype(np.int16)
    bad_ii = 0
    chunk = 64
    for st in range(0, M, chunk):
        A = p[st:st + chunk]
        diff = np.abs(A[:, None, :] - p[None, :, :])
        cd = np.minimum(diff, 7 - diff)
        close = (cd <= 1).all(axis=2)
        bad_ii += int(close.sum())
    bad_ii -= M
    return {
        "ok": bad_i == 0 and bad_ii == 0,
        "M": M,
        "distinct_count": int(M if int(sel.sum()) == M else -1),
        "method_i": {"name": "packed_7^6_bitset_closed_neighbourhood_count", "ok": bad_i == 0,
                     "violations": bad_i, "max_neighbour_count": maxc},
        "method_ii": {"name": "direct_cyclic_coordinate_chebyshev_pairwise", "ok": bad_ii == 0,
                      "conflicts": bad_ii, "pairs": M * (M - 1) // 2},
    }


def beats_baseline(M, d=6):
    return M * (10 ** (16 * d)) > 32588407547461085 ** d


if __name__ == "__main__":
    w, pts = load_points()
    print("base witness", w["witness_id"], len(pts))
    r = verify_two_methods(pts)
    print(json.dumps(r))
    assert r["ok"]
