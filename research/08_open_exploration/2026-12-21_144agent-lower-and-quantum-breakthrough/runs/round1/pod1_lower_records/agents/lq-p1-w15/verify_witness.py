#!/usr/bin/env python3
"""Standalone exact two-method verifier for discrete Z_7^d witnesses.

Usage:
  python3 -B -W error verify_witness.py WITNESS.json [--out result.json]
  python3 -B -W error verify_witness.py --seed-d7 [--out result.json]

Method 1 (bitmask): packed bytearray bitmask over Z_7^d.  For each point p,
  query all 3^d positions in p + {-1,0,1}^d against the occupied-point
  bitmask; then mark p.  Any hit is a conflicting pair (difference in
  {-1,0,1}^d).
Method 2 (direct): pairwise cyclic-coordinate/Chebyshev test on all
  M(M-1)/2 pairs, in chunks with numpy int arithmetic, independent of the
  bitmask code path.
Also checks: coordinate range [0,6], distinctness, claimed_M, SHA-256, and
exact comparison of M with the certified baseline B^d where
B = 3.2588407547461085 (as a rational).
"""
import argparse
import hashlib
import json
import os
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SEED_D7 = os.path.normpath(os.path.join(
    HERE, "..", "..", "..", "..", "..", "seeds", "d7_M3686.txt"))
BASELINE = Fraction("3.2588407547461085")


def method_bitmask(points, d):
    """Exact packed-bitmask occupied-set check. Returns (ok, message)."""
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
                return False, "conflict (difference in {-1,0,1}^%d) at %r" % (d, tuple(p))
        pidx = int((pa.astype(np.int64) * powers).sum())
        bits[pidx // 8] |= 1 << (pidx % 8)
    if sum(b.bit_count() for b in bits) != len(points):
        return False, "duplicate point detected in bitmask"
    return True, "all %d points pairwise non-conflicting (bitmask)" % len(points)


def method_direct(points, d):
    """Independent pairwise cyclic L_inf check. Returns (ok, message)."""
    arr = np.array(points, dtype=np.int16)
    N = len(points)
    # all pairs checked in chunks; self-pairs excluded
    for start in range(0, N, 256):
        blk = arr[start:start + 256]
        diff = np.abs(blk[:, None, :] - arr[None, :, :]).astype(np.int16)
        diff = np.minimum(diff, 7 - diff)
        bad = np.all(diff <= 1, axis=2)
        for i in range(blk.shape[0]):
            bad[i, start + i] = False
        if bad.any():
            where = np.argwhere(bad)[0]
            p = tuple(int(x) for x in blk[where[0]])
            q = tuple(int(x) for x in arr[where[1]])
            return False, "conflict between %r and %r (all cyclic coordinate distances <=1)" % (p, q)
    return True, "all %d pairs separated in some coordinate (direct cyclic check)" % (N * (N - 1) // 2)


def check_witness_obj(obj, path_for_hash, sha256):
    d = obj.get("d")
    points = obj.get("points")
    claimed = obj.get("claimed_M")
    res = {
        "file": path_for_hash,
        "sha256": sha256,
        "witness_id": obj.get("witness_id"),
        "kind": obj.get("kind"),
        "d": d,
        "claimed_M": claimed,
        "len_points": len(points) if isinstance(points, list) else None,
    }
    errors = []
    if not isinstance(d, int) or not (1 <= d <= 16):
        errors.append("d invalid")
    if not isinstance(points, list):
        errors.append("points not a list")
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
    # Exact baseline comparison for d=7; general formula for any d.
    M = len(pts)
    thresh = BASELINE ** d
    min_M = int(thresh) + 1  # since thresh is not an integer for d>=1
    # verify exact inequality for thresholds
    res["baseline_rational"] = str(BASELINE)
    res["baseline_pow_d"] = str(thresh) if d <= 9 else "omitted"
    res["min_M_to_beat_baseline"] = min_M
    res["beats_certified_baseline"] = bool(M > thresh)
    res["M_gt_minM"] = bool(M >= min_M)
    # high precision rate
    from decimal import Decimal, getcontext
    getcontext().prec = 50
    res["rate_M_pow_1_over_d"] = str((Decimal(M) ** (Decimal(1) / Decimal(d))).quantize(Decimal("1e-15")))
    return res


def load_seed_d7():
    pts = []
    with open(SEED_D7, "r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append([int(t) for t in s.split()])
    return {
        "witness_id": "seed-d7-M3686-baseline",
        "kind": "discrete_z7",
        "d": 7,
        "claimed_M": len(pts),
        "points": pts,
        "source": {"pod": "pod1_lower_records", "agent": "lq-p1-w15",
                   "method": "campaign seed (read-only input), exact re-verification"},
    }, SEED_D7


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("witness", nargs="?")
    ap.add_argument("--seed-d7", action="store_true")
    ap.add_argument("--out")
    args = ap.parse_args()
    if args.seed_d7:
        obj, path = load_seed_d7()
        with open(path, "rb") as fh:
            sha = hashlib.sha256(fh.read()).hexdigest()
        res = check_witness_obj(obj, path, sha)
        res["input_kind"] = "campaign_seed_txt"
    else:
        if not args.witness:
            ap.error("need WITNESS.json or --seed-d7")
        path = args.witness
        with open(path, "rb") as fh:
            raw = fh.read()
        sha = hashlib.sha256(raw).hexdigest()
        obj = json.loads(raw.decode("utf-8"))
        res = check_witness_obj(obj, os.path.abspath(path), sha)
    print(json.dumps(res, indent=2))
    if args.out:
        with open(args.out, "w", encoding="utf-8") as fh:
            json.dump(res, fh, indent=2)
    sys.exit(0 if res.get("ok") else 1)


if __name__ == "__main__":
    main()
