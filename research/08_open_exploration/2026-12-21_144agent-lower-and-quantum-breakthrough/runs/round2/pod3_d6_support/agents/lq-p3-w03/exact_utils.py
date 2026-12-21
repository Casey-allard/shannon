"""Exact Z7^d utilities for lq-p3-w03 Round-2 d=6 support."""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROUND2 = HERE.parents[1]
BASE_WITNESS = ROUND2 / "common" / "base" / "witness_d6_M1120.json"

CANONICAL_BASELINE = ("3.2588407547461085", 32588407547461085, 10 ** 16)


def load_witness(path=BASE_WITNESS):
    with open(path, "r", encoding="utf-8") as fh:
        w = json.load(fh)
    pts = [tuple(int(c) for c in p) for p in w["points"]]
    return w, pts


def sha256_points(points, d):
    """Canonical point-list hash (same encoding as Pod1 w09 common.py)."""
    arr = np.asarray(points, dtype=np.int64)
    h = hashlib.sha256()
    h.update(f"d={d};M={arr.shape[0]};".encode())
    h.update(arr.tobytes())
    return h.hexdigest()


def sha256_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def cyclic_dist(a, b):
    r = (a - b) % 7
    return min(r, 7 - r)


def verify_direct(points, d):
    """Method (ii): independent direct cyclic-coordinate Chebyshev loop."""
    pts = [tuple(int(c) for c in p) for p in points]
    n = len(pts)
    if len(set(pts)) != n:
        raise ValueError("duplicate points")
    for p in pts:
        if len(p) != d or any(not (0 <= c <= 6) for c in p):
            raise ValueError(f"bad point {p}")
    for i in range(n):
        pi = pts[i]
        for j in range(i + 1, n):
            pj = pts[j]
            separated = False
            for k in range(d):
                diff = abs(pi[k] - pj[k])
                if min(diff, 7 - diff) >= 2:
                    separated = True
                    break
            if not separated:
                raise ValueError(f"conflict between {pi} and {pj}")
    return {"method": "direct_cyclic_chebyshev", "d": d, "M": n, "conflicts": 0, "ok": True}


def _coord_slice_mask(pts, d, j, cc):
    m = 0
    for p in pts:
        if p[j] == cc:
            v = 0
            for c in reversed(p):
                v = v * 7 + c
            m |= 1 << v
    return m


def verify_bitmask(points, d):
    """Method (i): exact big-integer bitmask intersection test N[p] ∩ S = {p}."""
    pts = [tuple(int(c) for c in p) for p in points]
    n = len(pts)
    if len(set(pts)) != n:
        raise ValueError("duplicate points")
    mask = 0
    for p in pts:
        if len(p) != d or any(not (0 <= c <= 6) for c in p):
            raise ValueError("bad point")
        v = 0
        for c in reversed(p):
            v = v * 7 + c
        mask |= 1 << v
    U = []
    for j in range(d):
        row = [0] * 7
        for cc in range(7):
            u = 0
            for delta in (-1, 0, 1):
                u |= _coord_slice_mask(pts, d, j, (cc + delta) % 7)
            row[cc] = u
        U.append(row)
    for p in pts:
        nb = None
        for j in range(d):
            u = U[j][p[j]]
            nb = u if nb is None else (nb & u)
        v = 0
        for c in reversed(p):
            v = v * 7 + c
        inter = nb & mask
        if inter != (1 << v):
            raise ValueError(
                f"conflict involving {p}: neighborhood intersection popcount {inter.bit_count()} (expected 1)")
    return {"method": "big_integer_bitmask", "d": d, "M": n, "conflicts": 0, "ok": True,
            "bits": 7 ** d}


def verify_two_methods(points, d):
    a = verify_direct(points, d)
    b = verify_bitmask(points, d)
    return {"M": int(a["M"]), "d": int(d), "method_direct": a, "method_bitmask": b,
            "both_ok": bool(a["ok"] and b["ok"]), "sha256_points": sha256_points(points, d)}


def beats_certified_baseline(M, d):
    """Exact integer comparison M/1 > (32588407547461085/10^16) at power d."""
    return M * (10 ** 16) ** d > 32588407547461085 ** d


def point_to_index(p, d):
    v = 0
    for c in reversed(p):
        v = v * 7 + int(c)
    return v


def make_witness_dict(points, d, witness_id, method, notes, source_extra=None):
    points = [[int(c) for c in p] for p in points]
    v = verify_two_methods(points, d)
    assert v["both_ok"], v
    src = {"pod": "pod3_d6_support", "agent": "lq-p3-w03", "method": method}
    if source_extra:
        src.update(source_extra)
    return {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": int(d),
        "claimed_M": len(points),
        "points": points,
        "source": src,
        "notes": notes,
        "sha256": v["sha256_points"],
        "verification": {"direct": v["method_direct"], "bitmask": v["method_bitmask"]},
        "beats_certified_baseline": bool(beats_certified_baseline(len(points), d)),
        "certified_baseline_threshold_d6": 1198,
    }
