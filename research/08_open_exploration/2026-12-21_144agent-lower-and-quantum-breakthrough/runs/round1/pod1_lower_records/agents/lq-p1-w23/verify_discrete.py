#!/usr/bin/env python3
"""Standalone two-method exact discrete Z_7^d zero-conflict verifier.

Method 1 (big-integer bitmask): encode I as a Python big integer with one bit per
vertex in base-7 order; apply cyclic coordinate shifts by +-1 to build every
shifted copy I+z (z in {-1,0,1}^d); I is independent iff B & shift_z(B) == 0 for
all z != 0.

Method 2 (direct cyclic-coordinate/Chebyshev check): pairwise loop computing
min(|dx|, 7-|dx|) in every coordinate and asserting some coordinate has
distance >= 2.

Also reports SHA-256 of the witness/seed file and the exact Fraction comparison
M > (3.2588407547461085)^d.
"""
import hashlib
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

BASELINE = Fraction("3.2588407547461085")


def load_points(path):
    path = Path(path)
    if path.suffix == ".json":
        d = json.loads(path.read_text())
        return d["points"], d.get("d"), d.get("claimed_M"), d
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if s and not s.startswith("#"):
                pts.append([int(t) for t in s.split()])
    return pts, None, None, None


def validate_shape(points, d_claim=None, m_claim=None):
    assert len(points) > 0
    d = len(points[0])
    if d_claim is not None:
        assert d == int(d_claim), (d, d_claim)
    if m_claim is not None:
        assert len(points) == int(m_claim), (len(points), m_claim)
    for p in points:
        assert len(p) == d
        assert all(isinstance(x, int) and 0 <= x <= 6 for x in p), p
    assert len({tuple(p) for p in points}) == len(points), "duplicate points"
    return d


def method1_bitmask(points, d):
    N = 7 ** d
    all_mask = (1 << N) - 1
    B = 0
    for p in points:
        f = 0
        for c in p:
            f = f * 7 + c
        B |= 1 << f
    assert B.bit_count() == len(points)

    def coord_shift(X, j, delta):
        stride = 7 ** (d - 1 - j)
        block = 7 * stride
        # positions with digit c == 6 or c == 0; geometric-series formula
        reps = N // block
        pattern = (1 << stride) - 1
        geom = ((1 << (block * reps)) - 1) // ((1 << block) - 1)
        mask_c0 = pattern * geom
        mask_c6 = mask_c0 << (6 * stride)
        rest = all_mask ^ mask_c6
        rest0 = all_mask ^ mask_c0
        if delta == 1:
            return ((X & rest) << stride) | ((X & mask_c6) >> (6 * stride))
        elif delta == -1:
            return ((X & mask_c0) << (6 * stride)) | ((X & rest0) >> stride)
        else:
            return X

    # recursively build shifted copies for z in {-1,0,1}^d
    copies = {(): B}
    for j in range(d):
        nxt = {}
        for key, X in copies.items():
            for delta in (-1, 0, 1):
                nxt[key + (delta,)] = coord_shift(X, j, delta)
        copies = nxt
    bad = []
    for z, X in copies.items():
        if all(v == 0 for v in z):
            continue
        if B & X:
            bad.append(z)
    return {"method": "big_integer_bitmask", "shifted_copies_checked": len(copies) - 1,
            "nonzero_intersections": len(bad), "pass": len(bad) == 0,
            "first_bad_shifts": bad[:5]}


def method2_direct(points, d):
    n = len(points)
    conflicts = 0
    first = None
    for i in range(n):
        pi = points[i]
        for j in range(i + 1, n):
            pj = points[j]
            ok = False
            for k in range(d):
                diff = (pi[k] - pj[k]) % 7
                dist = diff if diff <= 3 else 7 - diff
                if dist >= 2:
                    ok = True
                    break
            if not ok:
                conflicts += 1
                if first is None:
                    first = [i, j]
    return {"method": "direct_cyclic_chebyshev_pairwise", "pairs_checked": n * (n - 1) // 2,
            "conflicts": conflicts, "pass": conflicts == 0, "first_conflict": first}


def verify(path):
    points, d_claim, m_claim, doc = load_points(path)
    d = validate_shape(points, d_claim, m_claim)
    r1 = method1_bitmask(points, d)
    r2 = method2_direct(points, d)
    M = len(points)
    bound = float(BASELINE ** d)
    beats = Fraction(M) > BASELINE ** d
    sha = hashlib.sha256(Path(path).read_bytes()).hexdigest()
    return {
        "path": str(path),
        "sha256": sha,
        "d": d, "M": M,
        "rate_M_to_1_over_d": float(M) ** (1.0 / d),
        "baseline_to_d": bound,
        "exact_fraction_beats_certified_baseline": bool(beats),
        "minimal_M_to_beat_baseline": (BASELINE ** d).numerator // (BASELINE ** d).denominator + 1,
        "method1_bigint_bitmask": r1,
        "method2_direct_cyclic": r2,
        "verified_zero_conflict": bool(r1["pass"] and r2["pass"]),
    }


def main():
    paths = sys.argv[1:]
    results = [verify(p) for p in paths]
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
