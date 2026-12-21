#!/usr/bin/env python3
"""Independent two-method exact verifier for discrete Z_7^d independent sets.

Usage: verify_witness.py witness.json [out.json]

Method 1 (big-integer bitmask):
  Represent each point by one bit in a Python int of 7^d bits
  (flat index = base-7 digits, first coordinate most significant).
  Build the closed conflict neighborhood mask of every point from the
  offset set {-1,0,1}^d; verify popcount(mask & neighborhood(p)) == 1 for every p in I.

Method 2 (direct cyclic-coordinate/Chebyshev check):
  For every pair of distinct points and every coordinate compute the cyclic
  distance min(|a-b|, 7-|a-b|); assert max over coordinates >= 2.

Both methods use integer arithmetic only. No floats in the certification path.
"""
import hashlib
import itertools
import json
import os
import sys

import numpy as np

POW7 = {d: np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int64) for d in range(1, 17)}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_witness(path):
    with open(path) as f:
        w = json.load(f)
    d = int(w["d"])
    pts = w["points"]
    claimed = int(w["claimed_M"])
    return w, d, pts, claimed


def method1_bitmask(d, pts):
    """Return (ok, detail) using big-integer bitmasks only."""
    n = 7 ** d
    pow7 = POW7[d]
    # flat indices
    flat = []
    for p in pts:
        assert len(p) == d
        v = 0
        for c in p:
            assert isinstance(c, int) and not isinstance(c, bool) and 0 <= c <= 6
            v = v * 7 + c
        flat.append(v)
    I_mask = 0
    for v in flat:
        I_mask |= 1 << v
    if I_mask.bit_count() != len(flat):
        return False, {"error": "duplicate points", "distinct": I_mask.bit_count(), "len": len(flat)}
    # offset list {-1,0,1}^d represented mod 7
    offs = []
    for s in itertools.product((6, 0, 1), repeat=d):
        offs.append(s)
    bad = []
    for p in pts:
        # neighborhood bitmask of p built from offsets
        nm = 0
        for s in offs:
            v = 0
            for i in range(d):
                v = v * 7 + ((p[i] + s[i]) % 7)
            nm |= 1 << v
        cnt = (I_mask & nm).bit_count()
        if cnt != 1:
            bad.append((p, cnt))
            if len(bad) > 5:
                break
    return (len(bad) == 0), {"n_points": len(flat), "offsets": len(offs), "bad_count": len(bad), "bad_sample": bad}


def method2_coordinate(d, pts):
    """Return (ok, detail) using direct pairwise cyclic-coordinate checks (numpy int64)."""
    a = np.array(pts, dtype=np.int64)
    m = len(a)
    bad = 0
    bad_sample = []
    # chunk rows to bound memory
    chunk = 256
    for i0 in range(0, m, chunk):
        i1 = min(m, i0 + chunk)
        diff = np.abs(a[i0:i1, None, :] - a[None, :, :])  # (c,m,d)
        diff = np.minimum(diff, 7 - diff)
        dmax = diff.max(axis=2)  # (c,m)
        pairs = dmax < 2
        # exclude diagonal (i == j) for absolute index equal
        rows = np.arange(i0, i1)
        pairs[np.arange(i1 - i0), rows] = False
        # only count upper triangle to avoid double count, but count all ordered conflicts is fine
        cnt = int(pairs.sum())
        if cnt:
            bad += cnt
            if len(bad_sample) < 5:
                ii, jj = np.nonzero(pairs)
                for u, v in zip(ii[:5], jj[:5]):
                    bad_sample.append([int(rows[u]), int(v)])
    return (bad == 0), {"n_points": m, "ordered_conflicting_pairs": bad, "bad_sample": bad_sample}


def verify(path):
    w, d, pts, claimed = load_witness(path)
    res = {
        "witness_path": path,
        "witness_id": w.get("witness_id"),
        "d": d,
        "claimed_M": claimed,
        "len_points": len(pts),
        "sha256": sha256_file(path),
    }
    res["shape_ok"] = bool(len(pts) == claimed and d == 6 and all(len(p) == d for p in pts))
    ok1, det1 = method1_bitmask(d, pts)
    ok2, det2 = method2_coordinate(d, pts)
    res["method1_bitmask_ok"] = bool(ok1)
    res["method1_detail"] = det1
    res["method2_coordinate_ok"] = bool(ok2)
    res["method2_detail"] = det2
    res["verified_zero_conflict"] = bool(ok1 and ok2 and res["shape_ok"])
    res["certified_M"] = len(pts) if res["verified_zero_conflict"] else None
    return res


def main():
    if len(sys.argv) < 2:
        print("usage: verify_witness.py witness.json [out.json]")
        sys.exit(2)
    path = sys.argv[1]
    res = verify(path)
    print(json.dumps({k: v for k, v in res.items() if k not in ("method1_detail", "method2_detail")}, indent=2))
    print("method1:", res["method1_detail"])
    print("method2:", res["method2_detail"])
    if len(sys.argv) >= 3:
        with open(sys.argv[2], "w") as f:
            json.dump(res, f, indent=2, sort_keys=True)
    if not res["verified_zero_conflict"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
