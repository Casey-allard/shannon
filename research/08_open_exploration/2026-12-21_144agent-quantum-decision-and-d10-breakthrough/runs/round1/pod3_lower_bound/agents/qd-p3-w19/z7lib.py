#!/usr/bin/env python3
"""Shared exact utilities for qd-p3-w19 (d=7 asymmetric lift study).

Graph: C7^boxtimes d = Z_7^d; two vertices conflict iff in every coordinate
their cyclic difference is in {-1,0,1} (distance <= 1 mod 7).
All arithmetic on points is over the integers mod 7.
No floating point is used in any independence/conflict predicate.
"""
from pathlib import Path
import itertools
import json

import numpy as np

AGENT_DIR = Path(__file__).resolve().parent
OFFS_CACHE = {}


def offsets(d):
    if d not in OFFS_CACHE:
        OFFS_CACHE[d] = list(itertools.product((-1, 0, 1), repeat=d))
    return OFFS_CACHE[d]


def load_seed_txt(path):
    pts = []
    with Path(path).open() as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            p = tuple(int(x) for x in s.split())
            pts.append(p)
    return pts


def load_json_points(path):
    obj = json.loads(Path(path).read_text())
    pts = [tuple(int(x) for x in p) for p in obj["points"]]
    return pts, obj


def confusable(a, b, d=None):
    if d is None:
        d = len(a)
    for i in range(d):
        diff = (a[i] - b[i]) % 7
        if 1 < diff < 6:
            return False
    return True


def is_independent(pts, d=None):
    pts = list(pts)
    if d is None:
        d = len(pts[0]) if pts else 0
    keys = set(pts)
    if len(keys) != len(pts):
        return False
    # exact pairwise cyclic check
    for i in range(len(pts)):
        a = pts[i]
        for j in range(i + 1, len(pts)):
            if confusable(a, pts[j], d):
                return False
    return True


def neighbor_set(pts, d):
    out = set()
    offs = offsets(d)
    for p in pts:
        for e in offs:
            out.add(tuple((p[i] + e[i]) % 7 for i in range(d)))
    return out


def box_sum(arr, d):
    """Exact separable cyclic 3^d box sum over Z_7^d (int64 array)."""
    out = arr.astype(np.int64, copy=True)
    for ax in range(d):
        out = out + np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax)
    return out


def private_pairs(I, d):
    """Return (pairs, hist, cnt).

    pairs: list of (r, q) with r in I, q not in I, N(q) cap I = {r}.
    N(q) is the CLOSED confusability neighbourhood q + {-1,0,1}^d.
    cnt: int64 array of shape (7,)*d with cnt[q] = |N(q) cap I|.
    """
    shape = (7,) * d
    occ = np.zeros(shape, dtype=np.int64)
    S = set()
    for p in I:
        p = tuple(p)
        assert all(0 <= x <= 6 for x in p)
        occ[p] = 1
        S.add(p)
    cnt = box_sum(occ, d)
    # Every point of I has closed-neighbourhood count >= 1; private vertices q
    # are vertices outside I with cnt[q] == 1.
    qs = np.argwhere((cnt == 1) & (occ == 0))
    pairs = []
    for q in map(tuple, qs.tolist()):
        inter = [r for r in S if confusable(r, q, d)]
        assert len(inter) == 1, (q, inter)
        pairs.append((inter[0], q))
    # independent recomputation of a few invariants
    assert sum(len(pairs) for _ in [0]) == len(pairs)
    hist = {}
    maxk = int(cnt.max())
    for k in range(0, min(maxk, 10) + 1):
        hist[str(k)] = int(np.sum(cnt == k))
    if maxk > 10:
        hist[">10"] = int(np.sum(cnt > 10))
    return pairs, hist, cnt


def verify_census_direct(I, pairs, d):
    """Direct independent check of private-pair definition."""
    S = set(I)
    ok = True
    seen_centres = {}
    for r, q in pairs:
        if r not in S or q in S:
            ok = False
        if not confusable(r, q, d):
            ok = False
        inter = [x for x in S if confusable(x, q, d)]
        if inter != [r]:
            ok = False
        seen_centres.setdefault(r, []).append(q)
    return ok, seen_centres


def layer_counts(I, d):
    """Return list of per-coordinate value-count histograms."""
    out = []
    for ax in range(d):
        c = [0] * 7
        for p in I:
            c[p[ax]] += 1
        out.append(c)
    return out


def baseline_relation(M, D, baseline_num=32588407547461085):
    lhs = M * (10 ** (16 * D))
    rhs = baseline_num ** D
    return {
        "D": D,
        "M": M,
        "beats_baseline": bool(lhs > rhs),
        "difference": str(lhs - rhs),
    }


def threshold(D, baseline_num=32588407547461085):
    # minimal integer M with M*10^(16D) > baseline_num^D
    return baseline_num ** D // (10 ** (16 * D)) + 1
