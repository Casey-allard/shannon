"""Shared exact utilities for Round-2 d6 push (lq-p1-w04).

Only integer / big-int arithmetic is used in the verifiers.
Index convention: coords = itertools.product(range(7), repeat=d); encode is
big-endian base 7 (p0 most significant).
"""
import hashlib
import itertools
import json

import numpy as np

D = 6
N = 7 ** D
POWERS = np.array([7 ** (D - 1 - i) for i in range(D)], dtype=np.int64)
OFF1 = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int16)  # (729,6)
OFFCL = np.array(list(itertools.product((0, 1), repeat=D)), dtype=np.int16)      # (64,6)


def encode(pt):
    idx = 0
    for c in pt:
        idx = idx * 7 + int(c)
    return idx


def decode(idx):
    p = [0] * D
    for i in range(D - 1, -1, -1):
        idx, r = divmod(idx, 7)
        p[i] = r
    return tuple(p)


_COORDS = np.array(list(itertools.product(range(7), repeat=D)), dtype=np.int16)


def coords_array():
    return _COORDS


def encode_array(arr):
    """arr: (...,6) ints -> (...) int64 indices."""
    return (np.asarray(arr, dtype=np.int64) @ POWERS)


def neigh_indices(p):
    """Closed conflict neighbourhood indices of point p in Z_7^6 (729 entries)."""
    q = (np.asarray(p, dtype=np.int16) + OFF1) % 7
    return (q.astype(np.int64) @ POWERS)


def load_points_json(path):
    with open(path, "r", encoding="utf-8") as f:
        obj = json.load(f)
    pts = [tuple(int(c) for c in p) for p in obj["points"]]
    return obj, pts


# --------------------------- two-method exact verifier ---------------------------

_TRIPLE = None


def _triple_masks(d=D):
    global _TRIPLE
    if _TRIPLE is not None:
        return _TRIPLE
    n = 7 ** d
    idx = np.arange(n, dtype=np.int64)
    triple = []
    for i in range(d):
        digit = ((idx // (7 ** (d - 1 - i))) % 7).astype(np.int8)
        per = []
        for a in range(7):
            sel = (digit == (a - 1) % 7) | (digit == a) | (digit == (a + 1) % 7)
            packed = np.packbits(sel, bitorder="little").tobytes()
            per.append(int.from_bytes(packed, "little"))
        triple.append(per)
    _TRIPLE = triple
    return triple


def verify_bitmask(points, d=D):
    M = len(points)
    B = 0
    for p in points:
        B |= 1 << encode(p)
    triple = _triple_masks(d)
    total = 0
    first = None
    for p in points:
        mask = triple[0][p[0]]
        for i in range(1, d):
            mask &= triple[i][p[i]]
        own = 1 << encode(p)
        inter = B & mask
        extra = inter.bit_count() - 1
        if extra > 0 and first is None:
            other = inter & ~own
            if other:
                j = (other & -other).bit_length() - 1
                first = [list(p), list(decode(j))]
        total += extra
    return {
        "method": "big_integer_bitmask_closed_neighbourhood",
        "M": M,
        "pass": bool(total == 0 and B.bit_count() == M),
        "distinct_bitcount": int(B.bit_count()),
        "undirected_conflicts": int(total // 2),
        "first_conflict": first,
    }


def verify_pairs(points, d=D):
    M = len(points)
    distinct = len(set(points)) == M
    conflicts = []
    checked = 0
    for i in range(M):
        a = points[i]
        for j in range(i + 1, M):
            b = points[j]
            checked += 1
            separated = False
            for k in range(d):
                diff = (a[k] - b[k]) % 7
                cyc = diff if diff <= 3 else 7 - diff
                if cyc >= 2:
                    separated = True
                    break
            if not separated:
                if len(conflicts) < 10:
                    conflicts.append([list(a), list(b)])
    return {
        "method": "direct_cyclic_coordinate_pairwise",
        "M": M,
        "distinct": distinct,
        "pairs_checked": int(checked),
        "pass": bool(distinct and not conflicts),
        "first_conflicts": conflicts,
    }


def verify_points(points, d=D, claimed_M=None):
    pts = [tuple(int(c) for c in p) for p in points]
    for p in pts:
        if len(p) != d or any(not (0 <= c <= 6) for c in p):
            raise ValueError("malformed point")
    v1 = verify_bitmask(pts, d)
    v2 = verify_pairs(pts, d)
    canon = hashlib.sha256(json.dumps([list(p) for p in pts], separators=(",", ":")).encode()).hexdigest()
    return {
        "d": d,
        "M": len(pts),
        "claimed_M": claimed_M,
        "claimed_M_agrees": claimed_M is None or claimed_M == len(pts),
        "method_bitmask": v1,
        "method_pairs": v2,
        "points_sha256_canonical": canon,
        "pass": bool(v1["pass"] and v2["pass"] and (claimed_M is None or claimed_M == len(pts))),
    }


def write_witness(points, witness_id, source, notes, path):
    pts = sorted([list(map(int, p)) for p in points])
    w = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": D,
        "claimed_M": len(pts),
        "points": pts,
        "source": source,
        "notes": notes,
    }
    text = json.dumps(w, indent=2)
    with open(path, "w", encoding="utf-8") as f:
        f.write(text + "\n")
    raw = open(path, "rb").read()
    h = hashlib.sha256(raw).hexdigest()
    with open(path + ".sha256", "w", encoding="utf-8") as f:
        f.write(f"{h}  {path.split('/')[-1]}\n")
    return h
