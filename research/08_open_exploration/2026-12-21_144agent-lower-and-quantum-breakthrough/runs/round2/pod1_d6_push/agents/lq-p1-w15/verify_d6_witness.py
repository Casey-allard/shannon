#!/usr/bin/env python3
"""Standalone exact two-method verifier for discrete d=6 Z_7^6 witnesses."""
import argparse
import hashlib
import json
import os
import sys
from decimal import Decimal, getcontext
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
START = os.path.normpath(os.path.join(HERE, "..", "..", "START_d6_M1120.json"))
BASELINE = Fraction("3.2588407547461085")


def method_bitmask(points, d):
    n = 7 ** d
    bits = bytearray((n + 7) // 8)
    offsets = np.array(list(np.ndindex(*([3] * d))), dtype=np.int16) - 1
    powers = (7 ** np.arange(d - 1, -1, -1)).astype(np.int64)
    for p in points:
        pa = np.array(p, dtype=np.int16)
        idx = (((pa[None, :] + offsets) % 7) * powers[None, :]).sum(axis=1)
        for v in idx.tolist():
            bi, bj = divmod(v, 8)
            if bits[bi] & (1 << bj):
                return False, "conflict in {-1,0,1}^%d neighborhood at %r" % (d, tuple(p))
        pidx = int((pa.astype(np.int64) * powers).sum())
        bits[pidx // 8] |= 1 << (pidx % 8)
    if sum(b.bit_count() for b in bits) != len(points):
        return False, "duplicate point in bitmask"
    return True, "all %d points pairwise non-conflicting (packed bitmask)" % len(points)


def method_direct(points, d):
    arr = np.array(points, dtype=np.int16)
    N = len(points)
    for start in range(0, N, 256):
        blk = arr[start:start + 256]
        diff = np.abs(blk[:, None, :] - arr[None, :, :]).astype(np.int16)
        diff = np.minimum(diff, 7 - diff)
        bad = np.all(diff <= 1, axis=2)
        for i in range(blk.shape[0]):
            bad[i, start + i] = False
        if bad.any():
            w = np.argwhere(bad)[0]
            return False, "conflict between %r and %r" % (
                tuple(int(x) for x in blk[w[0]]), tuple(int(x) for x in arr[w[1]]))
    return True, "all %d pairs separated in some coordinate (direct cyclic check)" % (N * (N - 1) // 2)


def check_obj(obj, path, sha):
    d = obj.get("d")
    points = obj.get("points")
    claimed = obj.get("claimed_M")
    res = {"file": path, "sha256": sha, "witness_id": obj.get("witness_id"),
           "kind": obj.get("kind"), "d": d, "claimed_M": claimed,
           "len_points": len(points) if isinstance(points, list) else None}
    errors = []
    if not isinstance(d, int) or not (1 <= d <= 16):
        errors.append("d invalid")
    if not isinstance(points, list):
        errors.append("points not list")
        res["errors"] = errors
        res["ok"] = False
        return res
    if claimed != len(points):
        errors.append("claimed_M != len(points)")
    for i, p in enumerate(points):
        if (not isinstance(p, list) or len(p) != d or
                any((not isinstance(x, int)) or isinstance(x, bool) or x < 0 or x > 6 for x in p)):
            errors.append("bad point at index %d: %r" % (i, p))
            break
    if errors:
        res["errors"] = errors
        res["ok"] = False
        return res
    pts = [tuple(p) for p in points]
    if len(set(pts)) != len(pts):
        errors.append("duplicate points")
    ok1, m1 = method_bitmask(pts, d)
    ok2, m2 = method_direct(pts, d)
    res["method_bitmask"] = {"ok": ok1, "message": m1}
    res["method_direct"] = {"ok": ok2, "message": m2}
    res["distinct"] = len(set(pts)) == len(pts)
    res["ok"] = bool(ok1 and ok2 and not errors)
    res["errors"] = errors
    M = len(pts)
    thresh = BASELINE ** d
    res["baseline_rational"] = str(BASELINE)
    res["min_M_to_beat_baseline"] = int(thresh) + 1
    res["beats_certified_baseline"] = bool(M > thresh)
    getcontext().prec = 50
    res["rate_M_pow_1_over_d"] = str((Decimal(M) ** (Decimal(1) / Decimal(d))).quantize(Decimal("1e-15")))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("witness", nargs="?")
    ap.add_argument("--start", action="store_true")
    ap.add_argument("--out")
    args = ap.parse_args()
    if args.start:
        path = START
        with open(path, "rb") as fh:
            raw = fh.read()
        obj = json.loads(raw.decode("utf-8"))
        res = check_obj(obj, path, hashlib.sha256(raw).hexdigest())
    else:
        if not args.witness:
            ap.error("need witness path or --start")
        path = args.witness
        with open(path, "rb") as fh:
            raw = fh.read()
        obj = json.loads(raw.decode("utf-8"))
        res = check_obj(obj, os.path.abspath(path), hashlib.sha256(raw).hexdigest())
    print(json.dumps(res, indent=2))
    if args.out:
        with open(args.out, "w", encoding="utf-8") as fh:
            json.dump(res, fh, indent=2)
    sys.exit(0 if res.get("ok") else 1)


if __name__ == "__main__":
    main()
