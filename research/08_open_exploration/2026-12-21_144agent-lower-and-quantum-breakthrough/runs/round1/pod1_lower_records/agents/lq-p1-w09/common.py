"""Common exact utilities for lq-p1-w09 (d=6 multi-slice / band search).

All discrete witnesses are explicit integer points in Z_7^d.
Conflict: two distinct points p,q conflict iff for every coordinate j,
cyclic distance min(|p_j-q_j|, 7-|p_j-q_j|) <= 1.
"""
import hashlib
import json
import os
from itertools import product

import numpy as np

POD = "pod1_lower_records"
AGENT = "lq-p1-w09"
ROOT = os.path.dirname(os.path.abspath(__file__))
SEED_DIR = os.path.normpath(os.path.join(ROOT, "..", "..", "..", "..", "..", "seeds"))


def seed_path(d):
    return os.path.join(SEED_DIR, f"d{d}_M*.txt")


def load_seed(d):
    import glob
    files = sorted(glob.glob(seed_path(d)))
    assert len(files) == 1, files
    pts = []
    with open(files[0]) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            row = [int(x) for x in s.split()]
            assert len(row) == d, row
            pts.append(row)
    return np.array(pts, dtype=np.int64)


def sha256_points(points):
    """Canonical hash of a list of integer vectors."""
    arr = np.asarray(points, dtype=np.int64)
    h = hashlib.sha256()
    h.update(f"d={arr.shape[1]};M={arr.shape[0]};".encode())
    h.update(arr.tobytes())
    return h.hexdigest()


def verify_direct(points, d):
    """Method (ii): direct cyclic-coordinate / Chebyshev conflict test.

    Pure exact integer arithmetic, independent of bitmask encoding.
    Checks distinctness, coordinate range, and every pair.
    """
    pts = [tuple(int(c) for c in p) for p in points]
    seen = set()
    for p in pts:
        if len(p) != d:
            raise ValueError("wrong coordinate count")
        for c in p:
            if not (0 <= c <= 6):
                raise ValueError(f"coordinate out of range: {c}")
        if p in seen:
            raise ValueError("duplicate point")
        seen.add(p)
    n = len(pts)
    for i in range(n):
        pi = pts[i]
        for j in range(i + 1, n):
            pj = pts[j]
            ok = False
            for k in range(d):
                diff = abs(pi[k] - pj[k])
                if min(diff, 7 - diff) >= 2:
                    ok = True
                    break
            if not ok:
                raise ValueError(f"conflict between {pi} and {pj}")
    return {"method": "direct_cyclic_chebyshev", "d": d, "M": n, "conflicts": 0, "ok": True}


def verify_bitmask(points, d):
    """Method (i): exact big-integer bitmask conflict test.

    Vertices are bit positions v = sum_j x_j * 7^j.  For each point p we form
    the bitmask of all vertices whose every coordinate lies in
    {p_j-1, p_j, p_j+1} (mod 7), intersect it with the witness mask, and
    require the intersection to be exactly {p} itself.
    """
    pts = [tuple(int(c) for c in p) for p in points]
    n = len(pts)
    if len(set(pts)) != n:
        raise ValueError("duplicate point")
    mask = 0
    for p in pts:
        if len(p) != d or any(c < 0 or c > 6 for c in p):
            raise ValueError("bad point")
        v = 0
        for c in reversed(p):
            v = v * 7 + c
        mask |= 1 << v

    # Build union masks U[j][c] = OR over delta in {-1,0,1} of points whose
    # coordinate j equals c+delta.
    U = []
    for j in range(d):
        row = [0] * 7
        for c in range(7):
            u = 0
            for delta in (-1, 0, 1):
                cc = (c + delta) % 7
                # select all set vertices with coordinate j == cc
                u |= _coord_slice_mask(pts, d, j, cc)
            row[c] = u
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
            raise ValueError(f"conflict involving {p}: intersection popcount {inter.bit_count()} (expected 1)")
    return {"method": "big_integer_bitmask", "d": d, "M": n, "conflicts": 0, "ok": True, "bits": d and 7 ** d}


def _coord_slice_mask(pts, d, j, cc):
    m = 0
    for p in pts:
        if p[j] == cc:
            v = 0
            for c in reversed(p):
                v = v * 7 + c
            m |= 1 << v
    return m


def verify_two_methods(points, d):
    a = verify_direct(points, d)
    b = verify_bitmask(points, d)
    return {"M": int(a["M"]), "d": int(d), "method_direct": a, "method_bitmask": b,
            "both_ok": bool(a["ok"] and b["ok"]), "sha256": sha256_points(points)}


def write_witness(points, d, witness_id, method, notes, fname=None, extra_source=None):
    points = [[int(c) for c in p] for p in points]
    v = verify_two_methods(points, d)
    assert v["both_ok"], v
    src = {"pod": POD, "agent": AGENT, "method": method}
    if extra_source:
        src.update(extra_source)
    obj = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": int(d),
        "claimed_M": len(points),
        "points": points,
        "source": src,
        "notes": notes,
        "sha256": v["sha256"],
        "verification": {"direct": v["method_direct"], "bitmask": v["method_bitmask"]},
    }
    if fname is None:
        fname = f"witness_d{d}_M{len(points)}.json"
    path = os.path.join(ROOT, fname)
    with open(path, "w") as f:
        json.dump(obj, f, indent=1)
    return obj, path, v


def point_index(points, d):
    """Map integer point tuples to base-7 index."""
    arr = np.asarray(points, dtype=np.int64)
    w = 7 ** np.arange(d, dtype=np.int64)
    return arr @ w


if __name__ == "__main__":
    for d in (4, 5, 6, 7, 8):
        pts = load_seed(d)
        v = verify_two_methods(pts, d)
        print(d, len(pts), v["both_ok"], v["sha256"][:16])
