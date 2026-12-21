#!/usr/bin/env python3
"""Independent exact checkers for discrete Z_7^5 independent-set witnesses.

Two genuinely independent exact zero-conflict methods:
  A) bigint_bitmask: Python big-integer bitmask over the 7^5=16807 vertices,
     one bitmask per cube offset b in {-1,0,1}^5\\{0}; counts ordered conflict
     pairs by  sum_b popcount(M & shift_b(M)).
  B) direct_pair: exact integer numpy pairwise cyclic-Chebyshev test
     (max_i min(|dx_i|,7-|dx_i|) <= 1 for all coordinates -> conflict).
Plus a third pure-Python set-membership offset count for cross-checking.

Also strict WITNESS_FORMAT compliance for kind=discrete_z7, d=5.
"""
from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent.parent.parent  # campaign dir? resolved below
# campaign dir: .../2026-12-21_144agent-lower-and-quantum-breakthrough
for cand in [HERE] + list(HERE.parents):
    if (cand / "seeds" / "d5_M367.txt").exists():
        CAMPAIGN = cand
        break
else:
    CAMPAIGN = HERE
sys.path.insert(0, str(CAMPAIGN / "runs" / "round2" / "pod2_d5_push" / "tools"))
import pod2_exact as pe  # noqa: E402

P = 7
D = 5
N = P ** D  # 16807
POWERS = np.array([P ** (D - 1 - k) for k in range(D)], dtype=np.int64)
OFFSETS = np.array([b for b in itertools.product((-1, 0, 1), repeat=D)
                    if any(b)], dtype=np.int64)  # 242 offsets
# coordinates of every vertex index (base-7 encoding, coordinate 0 most significant)
COORDS = np.zeros((N, D), dtype=np.int16)
_idx = np.arange(N, dtype=np.int64)
for _k in range(D):
    COORDS[:, _k] = (_idx // (P ** (D - 1 - _k))) % P
POWERS_I = [P ** (D - 1 - k) for k in range(D)]


def enc(coords) -> int:
    return int(sum(int(coords[k]) * POWERS_I[k] for k in range(D)))


def parse_points_txt(path):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append(tuple(int(t) for t in s.split()))
    return pts


def check_format(obj, expect_d=5):
    """Strict structural compliance with WITNESS_FORMAT 1 for discrete_z7."""
    reasons = []
    if not isinstance(obj, dict):
        return {"ok": False, "reasons": ["not a JSON object"]}
    for key in ("witness_id", "kind", "d", "claimed_M", "points"):
        if key not in obj:
            reasons.append(f"missing field {key}")
    if obj.get("kind") != "discrete_z7":
        reasons.append(f"kind != discrete_z7: {obj.get('kind')!r}")
    d = obj.get("d")
    if not isinstance(d, int) or isinstance(d, bool) or d != expect_d:
        reasons.append(f"d != {expect_d}: {d!r}")
    pts = obj.get("points")
    if not isinstance(pts, list):
        reasons.append("points not a list")
        pts = []
    claimed = obj.get("claimed_M")
    if not isinstance(claimed, int) or isinstance(claimed, bool):
        reasons.append(f"claimed_M not int: {claimed!r}")
    elif claimed != len(pts):
        reasons.append(f"claimed_M {claimed} != len(points) {len(pts)}")
    bad_coord = 0
    bad_len = 0
    tuples = []
    for row in pts:
        if not isinstance(row, list) or len(row) != expect_d:
            bad_len += 1
            continue
        ok = True
        for x in row:
            if isinstance(x, bool) or not isinstance(x, (int, np.integer)):
                ok = False
                break
            if not (0 <= int(x) <= 6):
                ok = False
                break
        if not ok:
            bad_coord += 1
            continue
        tuples.append(tuple(int(x) for x in row))
    if bad_len:
        reasons.append(f"{bad_len} point rows with wrong length/type != list[{expect_d}]")
    if bad_coord:
        reasons.append(f"{bad_coord} point rows with non-integer or out-of-[0,6] coordinates")
    if len(set(tuples)) != len(tuples):
        reasons.append("duplicate point(s)")
    return {"ok": len(reasons) == 0, "reasons": reasons,
            "n_points": len(pts), "n_valid_int_rows": len(tuples),
            "claimed_M": claimed}


def _idxs_from_points(points):
    A = np.array(points, dtype=np.int64)
    idxs = A @ POWERS
    return A, idxs


def conflicts_bigint_bitmask(points):
    """Method A: big-integer bitmask over 16807 vertices; returns ordered conflict pair count."""
    A, idxs = _idxs_from_points(points)
    m = len(idxs)
    # mask of S
    bits = np.zeros(N, dtype=np.uint8)
    bits[idxs] = 1
    M = int.from_bytes(np.packbits(bits, bitorder="little").tobytes(), "little")
    coords = A  # (m,5)
    total = 0
    for b in OFFSETS:
        newc = (coords + b) % P
        nidx = newc @ POWERS
        sbits = np.zeros(N, dtype=np.uint8)
        sbits[nidx] = 1
        S = int.from_bytes(np.packbits(sbits, bitorder="little").tobytes(), "little")
        total += (M & S).bit_count()
    return int(total)


def conflicts_direct_pair(points):
    """Method B: direct exact integer cyclic-Chebyshev pairwise test. Returns unordered pair count."""
    A = np.array(points, dtype=np.int64)
    m = len(A)
    cnt = 0
    for i in range(m - 1):
        diff = np.abs(A[i + 1:] - A[i])
        cyc = np.minimum(diff, P - diff)
        conf = (cyc <= 1).all(axis=1)
        cnt += int(conf.sum())
    return int(cnt)


def conflicts_set_offset(points):
    """Method C: pure-Python membership count of ordered pairs x, x+b in S."""
    S = set(points)
    cnt = 0
    P_ = P
    for x in points:
        for b in itertools.product((-1, 0, 1), repeat=D):
            if not any(b):
                continue
            y = ((x[0] + b[0]) % P_, (x[1] + b[1]) % P_, (x[2] + b[2]) % P_,
                 (x[3] + b[3]) % P_, (x[4] + b[4]) % P_)
            if y in S:
                cnt += 1
    return cnt


def verify_candidate_points(points, d=5):
    """Full exact verification of a point list (assumed already format-valid ints in range)."""
    if len(set(points)) != len(points):
        return {"ok": False, "reason": "duplicate point"}
    ordered_bit = conflicts_bigint_bitmask(points)
    unordered_pair = conflicts_direct_pair(points)
    ordered_set = conflicts_set_offset(points)
    ok = (ordered_bit == 0 and unordered_pair == 0 and ordered_set == 0)
    return {
        "ok": bool(ok),
        "M": len(points),
        "d": d,
        "method_bigint_bitmask_ordered_conflicts": ordered_bit,
        "method_direct_pair_unordered_conflicts": unordered_pair,
        "method_set_offset_ordered_conflicts": ordered_set,
        "methods_agree": bool(ordered_bit == 2 * unordered_pair == ordered_set),
    }


def verify_file(path, expect_d=5):
    path = Path(path)
    obj = json.loads(path.read_text())
    fmt = check_format(obj, expect_d=expect_d)
    out = {
        "file": str(path),
        "sha256": pe.sha256_file(path),
        "witness_id": obj.get("witness_id") if isinstance(obj, dict) else None,
        "kind": obj.get("kind") if isinstance(obj, dict) else None,
        "d": obj.get("d") if isinstance(obj, dict) else None,
        "claimed_M": obj.get("claimed_M") if isinstance(obj, dict) else None,
        "format": fmt,
    }
    if not fmt["ok"]:
        out["ok"] = False
        out["reason"] = "format failure"
        return out
    pts = [tuple(int(x) for x in row) for row in obj["points"]]
    v = verify_candidate_points(pts, d=expect_d)
    out["verification"] = v
    out["ok"] = bool(v["ok"])
    out["bound"] = pe.check_bound(len(pts), expect_d)
    out["beats_certified_baseline"] = bool(v["ok"] and out["bound"]["beats_certified_baseline"])
    out["meets_threshold"] = bool(v["ok"] and out["bound"]["meets_threshold"])
    return out


if __name__ == "__main__":
    for a in sys.argv[1:]:
        r = verify_file(a)
        print(json.dumps({"file": r["file"], "sha256": r["sha256"], "ok": r["ok"],
                          "format_ok": r["format"]["ok"], "claimed_M": r["claimed_M"],
                          "verification": r.get("verification"),
                          "bound": r.get("bound")}, sort_keys=True))
