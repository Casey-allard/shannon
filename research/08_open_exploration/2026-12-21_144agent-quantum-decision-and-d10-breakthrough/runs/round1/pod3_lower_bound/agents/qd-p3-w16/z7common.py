#!/usr/bin/env python3
"""Shared exact helpers for qd-p3-w16 (d=12 lifted products / twisted gluing).

No floating point is used for any independence or baseline-threshold verdict.
"""
from pathlib import Path
from decimal import Decimal, getcontext
import hashlib
import json

AGENT_DIR = Path(__file__).resolve().parent
INPUTS = AGENT_DIR / "inputs"
CAMPAIGN = Path(__file__).resolve().parents[5]
SEEDS = CAMPAIGN / "seeds"
BASELINE_NUM = 32588407547461085
BASELINE_DEN = 10 ** 16
BASELINE_STR = "3.2588407547461085"
getcontext().prec = 80


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_txt_points(path):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in s.split()))
    return pts


def load_witness_points(path):
    obj = json.loads(Path(path).read_text())
    return [tuple(p) for p in obj["points"]]


def confusable(a, b):
    """Cyclic Chebyshev <= 1 (including equal coordinates); True = conflict."""
    return all(min((a[i] - b[i]) % 7, (b[i] - a[i]) % 7) <= 1 for i in range(len(a)))


def direct_independent(points, d=None):
    """Pure-Python exact pairwise cyclic check (quadratic; for small sets)."""
    ps = [tuple(p) for p in points]
    if d is None:
        d = len(ps[0]) if ps else 0
    for i in range(len(ps)):
        for j in range(i + 1, len(ps)):
            if confusable(ps[i], ps[j]):
                return False, (i, j)
    return True, None


def conflict_bitset_coordinate_masks(points, d):
    """Exact big-int coordinate-value bitset conflict check (verifier method A
    for d>10). Returns (has_conflict, pair_or_None)."""
    M = len(points)
    if M <= 1:
        return False, None
    nbytes = (M + 7) // 8
    bufs = [[bytearray(nbytes) for _ in range(7)] for _ in range(d)]
    for j, point in enumerate(points):
        bi = j >> 3
        bit = 1 << (j & 7)
        for i in range(d):
            bufs[i][point[i]][bi] |= bit
    masks = [[int.from_bytes(row[v], "little") for v in range(7)] for row in bufs]
    for j, point in enumerate(points):
        cand = None
        for i in range(d):
            v = point[i]
            near = masks[i][(v - 1) % 7] | masks[i][v] | masks[i][(v + 1) % 7]
            cand = near if cand is None else (cand & near)
            if (cand & (cand - 1)) == 0:
                break
        if cand & (cand - 1):
            others = cand ^ (1 << j)
            low = others & -others
            k = low.bit_length() - 1
            return True, (j, k)
    return False, None


def conflict_bucketed(points, d):
    """Exact independent direct cyclic check accelerated by base-7 bucketing of
    the first k coordinates (same principle as the shared verifier method B)."""
    import itertools
    import math
    import numpy as np
    M = len(points)
    if M <= 1:
        return False, None
    max_k = min(d, 6)
    best_k, best_score = 1, float("inf")
    logm = math.log2(max(M, 2)) + 1.0
    for k in range(1, max_k + 1):
        score = (3 ** k) * logm + M * ((3.0 / 7.0) ** k) * (d - k + 1)
        if score < best_score:
            best_score, best_k = score, k
    k = best_k
    arr = np.asarray(points, dtype=np.int64)
    pow7_k = 7 ** np.arange(k, dtype=np.int64)
    keys = (arr[:, :k] * pow7_k[None, :]).sum(axis=1)
    order = np.argsort(keys, kind="stable").astype(np.int64)
    sorted_keys = keys[order]
    offsets = np.asarray(list(itertools.product((-1, 0, 1), repeat=k)), dtype=np.int64)
    R = offsets.shape[0]
    batch_size = 256
    for start in range(0, M, batch_size):
        stop = min(start + batch_size, M)
        q_idx = np.arange(start, stop, dtype=np.int64)
        Q = arr[start:stop, :k]
        nkeys = (((Q[:, None, :] + offsets[None, :, :]) % 7) * pow7_k[None, None, :]).sum(axis=2).reshape(-1)
        left = np.searchsorted(sorted_keys, nkeys, side="left")
        right = np.searchsorted(sorted_keys, nkeys, side="right")
        counts = (right - left).reshape(-1)
        sel = np.flatnonzero(counts > 0)
        if sel.size == 0:
            continue
        cnt = counts[sel]
        rows_local = sel // R
        pair_row = np.repeat(q_idx[rows_local], cnt)
        starts = left[sel]
        cum = np.cumsum(cnt)
        prior = cum - cnt
        within = np.arange(int(cnt.sum()), dtype=np.int64) - np.repeat(prior, cnt)
        cand_pos = np.repeat(starts, cnt) + within
        cand_idx = order[cand_pos]
        if k < d:
            qrem = arr[pair_row, k:]
            crem = arr[cand_idx, k:]
            ad = np.abs(qrem - crem)
            conflict = ((ad <= 1) | (ad == 6)).all(axis=1)
        else:
            conflict = np.ones(pair_row.size, dtype=bool)
        conflict &= pair_row != cand_idx
        if bool(conflict.any()):
            pos = int(np.flatnonzero(conflict)[0])
            i = int(pair_row[pos]); j = int(cand_idx[pos])
            return True, ((i, j) if i < j else (j, i))
    return False, None


def exact_independent(points, d):
    """Exact independence check: combine coordinate-value bitset and bucketed
    direct methods, require agreement (both exact, integer-only)."""
    ps = [tuple(int(x) for x in p) for p in points]
    if len(ps) <= 3000:
        ok, pair = direct_independent(ps, d)
        if not ok:
            return False, pair, "direct_pairwise"
        return True, None, "direct_pairwise"
    c1, p1 = conflict_bitset_coordinate_masks(ps, d)
    c2, p2 = conflict_bucketed(ps, d)
    assert c1 == c2, ("exact methods disagree", c1, c2, p1, p2)
    if c1:
        return False, p1, "bitset+direct_bucketed"
    return True, None, "bitset+direct_bucketed"


def threshold(d):
    """Least integer M strictly greater than BASELINE**d (exact integer)."""
    return BASELINE_NUM ** d // (10 ** (16 * d)) + 1


def baseline_compare(M, d):
    lhs = M * 10 ** (16 * d)
    rhs = BASELINE_NUM ** d
    beats = lhs > rhs
    root = Decimal(M) ** (Decimal(1) / Decimal(d))
    return {
        "d": d, "M": M,
        "beats_certified_baseline": bool(beats),
        "minimal_M_to_beat": threshold(d),
        "shortfall_to_threshold": threshold(d) - M,
        "exact_lhs_minus_rhs": str(lhs - rhs),
        "root_decimal_40": str(root)[:42],
        "root_decimal_17": str(root)[:19],
    }


def product_points(factors):
    """Cartesian product concatenation in lexicographic factor order."""
    import itertools
    out = []
    for combo in itertools.product(*factors):
        out.append(tuple(x for p in combo for x in p))
    return out
