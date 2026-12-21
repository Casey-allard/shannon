#!/usr/bin/env python3
"""Exact Z7^d strong-product utilities for worker qd-p3-w22.

Graph: vertices Z7^d = {0..6}^d; two distinct points a,b are confusable
(adjacent in C7^{boxtimes d}) iff in every coordinate the cyclic distance
min(|a_i-b_i|, 7-|a_i-b_i|) is <= 1.  An independent set = zero-conflict code.

All arithmetic here is exact integer arithmetic (Python ints / numpy int64 on
bounded coordinates <= 6); no floating point enters any independence claim.
"""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

BASELINE_NUM = 32588407547461085  # 3.2588407547461085 * 10^16
BASELINE_DEN = 10 ** 16

_OFFS = {}


def offsets(d):
    if d not in _OFFS:
        _OFFS[d] = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int64)
    return _OFFS[d]


def load_points(path, d=None):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            row = tuple(int(x) for x in s.split())
            if d is not None:
                assert len(row) == d, (path, len(row), d)
            pts.append(row)
    return pts


def sha256_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def sha256_text(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def confusable(a, b):
    d = len(a)
    for i in range(d):
        dx = abs(a[i] - b[i]) % 7
        if dx > 1 and dx < 6:
            return False
    return True


def cross_confusable(A, B):
    for a in A:
        for b in B:
            if confusable(a, b):
                return True
    return False


def independent_direct(points):
    """Literal pairwise cyclic Chebyshev check (pure Python, early exit)."""
    pts = list(points)
    m = len(pts)
    for i in range(m - 1):
        a = pts[i]
        ai = a
        for j in range(i + 1, m):
            b = pts[j]
            ok = False
            for k in range(len(ai)):
                dx = abs(ai[k] - b[k])
                if 1 < dx < 6:
                    ok = True
                    break
            if not ok:
                return False, (i, j)
    return True, None


def box_sum(arr, d):
    out = arr.copy()
    for ax in range(d):
        out = out + np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax)
    return out


def occupancy_grid(points, d):
    shape = (7,) * d
    occ = np.zeros(shape, dtype=np.int32)
    for p in points:
        occ[tuple(p)] = 1
    return occ


def blocker_counts(points, d):
    """c(v) = |N[v] cap points| for every v in Z7^d (exact int32 box sum)."""
    occ = occupancy_grid(points, d)
    return box_sum(occ, d), occ


def private_pairs(points, d):
    """Return all (r, q): q outside points, N(q) cap points = {r}."""
    cnt, occ = blocker_counts(points, d)
    P = set(points)
    qs = np.argwhere((cnt == 1) & (occ == 0))
    pairs = []
    for q in map(tuple, qs.tolist()):
        # unique centre r: the unique point inside q+{-1,0,1}^d
        found = []
        for e in itertools.product((-1, 0, 1), repeat=d):
            r = tuple((q[i] + e[i]) % 7 for i in range(d))
            if r in P:
                found.append(r)
                if len(found) > 1:
                    break
        assert len(found) == 1, (q, found)
        pairs.append((found[0], q))
    return pairs, cnt, occ


def translate(points, t, d):
    return [tuple((p[i] + t[i]) % 7 for i in range(d)) for p in points]


def add_points(a, b):
    return tuple(x + y for x, y in zip(a, b))


def sub_points(a, b):
    return tuple(x - y for x, y in zip(a, b))


def beats_baseline(M, d):
    return M * (10 ** (16 * d)) > BASELINE_NUM ** d


def baseline_relation(M, d):
    lhs = M * (10 ** (16 * d))
    rhs = BASELINE_NUM ** d
    return {
        "d": d,
        "M": M,
        "beats_baseline": bool(lhs > rhs),
        "exact_lhs_M_times_10pow16d": str(lhs),
        "exact_rhs_baseline_num_pow_d": str(rhs),
        "exact_difference": str(lhs - rhs),
        "minimal_M_to_beat": rhs // (10 ** (16 * d)) + 1,
    }


def write_witness(path, witness_id, d, points, source, notes=None, representation=None):
    pts = sorted(set(tuple(int(x) for x in p) for p in points))
    assert len(pts) == len(points), "duplicate points in witness"
    obj = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": d,
        "claimed_M": len(pts),
        "points": [list(p) for p in pts],
        "source": source,
    }
    if notes is not None:
        obj["notes"] = notes
    if representation is not None:
        obj["representation"] = representation
    text = json.dumps(obj, separators=(",", ":")) + "\n"
    Path(path).write_text(text)
    return sha256_text(text)


def load_witness_points(path):
    obj = json.loads(Path(path).read_text())
    return obj["d"], [tuple(int(x) for x in p) for p in obj["points"]], obj
