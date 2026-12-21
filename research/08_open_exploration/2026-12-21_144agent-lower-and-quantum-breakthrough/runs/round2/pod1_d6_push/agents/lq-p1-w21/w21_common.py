"""Shared exact utilities for lq-p1-w21 (explicit algebraic / coset / product
constructions for C7^d independent sets, d=5..8).

All arithmetic is exact integer / big-integer bitmask arithmetic.  No floats
are used in any certification path.
"""
from __future__ import annotations

import glob
import hashlib
import itertools
import json
import os
from fractions import Fraction

# campaign root is 5 levels up from the agent directory:
# campaign/runs/round1/pod1_lower_records/agents/lq-p1-w21/w21_common.py
_CAMPAIGN_ROOT = os.path.normpath(
    os.path.join(os.path.dirname(os.path.abspath(__file__)),
                 "..", "..", "..", "..", "..")
)
SEED_DIR = os.path.join(_CAMPAIGN_ROOT, "seeds")
CERT_BASELINE = Fraction("3.2588407547461085")
THRESHOLDS = {5: 368, 6: 1198, 7: 3904, 8: 12721}


# --------------------------------------------------------------------------
# seed parsing
# --------------------------------------------------------------------------
def parse_points(path: str, d: int):
    pts = []
    with open(path, "r", encoding="utf-8") as f:
        for raw in f:
            s = raw.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) != d:
                raise ValueError(f"bad line in {path}: {raw!r}")
            p = tuple(int(x) % 7 for x in parts)
            pts.append(p)
    return pts


def seed_path(d: int):
    hits = sorted(glob.glob(os.path.join(SEED_DIR, f"d{d}_M*.txt")))
    if len(hits) != 1:
        raise RuntimeError(f"expected one seed for d={d}, got {hits}")
    return hits[0]


def load_seed(d: int):
    p = seed_path(d)
    return parse_points(p, d), p


# --------------------------------------------------------------------------
# exact conflict tests
# --------------------------------------------------------------------------
def cyclic_dist(a: int, b: int) -> int:
    diff = abs(a - b) % 7
    return min(diff, 7 - diff)


def conflict_pair(p, q) -> bool:
    """True iff p,q are confusable in C7^d (all cyclic coordinate dists <=1)."""
    return all(cyclic_dist(a, b) <= 1 for a, b in zip(p, q))


B_SHIFTS = {}


def b_shifts(d: int):
    if d not in B_SHIFTS:
        B_SHIFTS[d] = list(itertools.product((-1, 0, 1), repeat=d))
    return B_SHIFTS[d]


def verify_method_a(points, d: int):
    """Exact big-integer bitmask method.

    Split coordinates into two halves.  For every point p, the set of selected
    points agreeing with p up to +-1 in the first half is one Python-int
    bitmask (OR over the 3^ceil(d/2) first-half offsets); similarly for the
    second half.  Their AND is exactly the set of selected points confusable
    with p (including p itself).  Zero-conflict iff its popcount is 1 for
    every p.  Duplicate points are also detected by popcount > 1.
    """
    pts = [tuple(p) for p in points]
    m = len(pts)
    if len(set(pts)) != m:
        return {"ok": False, "reason": "duplicate_points"}
    for p in pts:
        if len(p) != d or any(not (0 <= x < 7) for x in p):
            return {"ok": False, "reason": "out_of_range"}
    d1 = (d + 1) // 2
    d2 = d - d1
    # dicts: half-tuple -> int bitmask of point indices
    tab1 = {}
    tab2 = {}
    for idx, p in enumerate(pts):
        bit = 1 << idx
        k1 = p[:d1]
        k2 = p[d1:]
        tab1[k1] = tab1.get(k1, 0) | bit
        tab2[k2] = tab2.get(k2, 0) | bit
    off1 = list(itertools.product((-1, 0, 1), repeat=d1))
    off2 = list(itertools.product((-1, 0, 1), repeat=d2))
    bad = 0
    for idx, p in enumerate(pts):
        k1 = p[:d1]
        k2 = p[d1:]
        mask1 = 0
        for o in off1:
            key = tuple((k1[i] + o[i]) % 7 for i in range(d1))
            mask1 |= tab1.get(key, 0)
        mask2 = 0
        for o in off2:
            key = tuple((k2[i] + o[i]) % 7 for i in range(d2))
            mask2 |= tab2.get(key, 0)
        inter = mask1 & mask2
        if inter.bit_count() != 1:
            bad += 1
    return {"ok": bad == 0, "bad_points": bad, "method": "split_half_bigint_bitmask"}


def verify_method_b(points, d: int, max_pairs_report: int = 5):
    """Independent direct cyclic-coordinate conflict test (all pairs).

    Uses exact integer numpy arithmetic (int16 enough for coordinates in
    [0,6]); no floating point.  For small M a pure-Python path is used to keep
    the two implementations textually independent.
    """
    pts = [tuple(int(x) % 7 for x in p) for p in points]
    m = len(pts)
    if len(set(pts)) != m:
        return {"ok": False, "reason": "duplicate_points"}
    if m <= 600:
        conflicts = []
        for i in range(m):
            pi = pts[i]
            for j in range(i + 1, m):
                if conflict_pair(pi, pts[j]):
                    conflicts.append((i, j))
                    if len(conflicts) > max_pairs_report:
                        return {"ok": False, "conflicts": len(conflicts)}
        return {"ok": not conflicts, "conflicts": len(conflicts)}
    import numpy as np
    arr = np.array(pts, dtype=np.int16)
    conflicts = 0
    # chunked pairwise exact cyclic distance
    for s in range(0, m, 256):
        e = min(m, s + 256)
        block = arr[s:e]
        # diff shape (b, m, d)
        diff = np.abs(block[:, None, :] - arr[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        ok = np.all(diff <= 1, axis=2)  # confusable pairs
        # count only upper triangle j > i (indices i = s + local)
        for li in range(e - s):
            gi = s + li
            # only j > gi
            start = gi + 1
            if start < m:
                conflicts += int(ok[li, start:].sum())
    return {"ok": conflicts == 0, "conflicts": conflicts}


def verify(points, d: int):
    a = verify_method_a(points, d)
    b = verify_method_b(points, d)
    return {
        "d": d,
        "M": len(points),
        "method_a": a,
        "method_b": b,
        "ok": bool(a.get("ok") and b.get("ok")),
    }


def beats_baseline(M: int, d: int) -> bool:
    return Fraction(M) > CERT_BASELINE ** d


def rate_str(M: int, d: int, digits: int = 12):
    from decimal import Decimal, getcontext
    getcontext().prec = 60
    r = Decimal(M) ** (Decimal(1) / Decimal(d))
    return f"{r:.{digits}f}"


# --------------------------------------------------------------------------
# encoding helpers
# --------------------------------------------------------------------------
def pack_point(p) -> int:
    """base-7 integer index of a point."""
    v = 0
    for x in p:
        v = v * 7 + x
    return v


def unpack_point(v: int, d: int):
    out = [0] * d
    for i in range(d - 1, -1, -1):
        out[i] = v % 7
        v //= 7
    return tuple(out)


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_json(path: str, obj):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, sort_keys=False)
        f.write("\n")
