#!/usr/bin/env python3
"""Lead's independent exact verifier for Pod 1 discrete Z7^d witnesses.

Two independent exact methods for 0-conflict:
  (i) big-integer bitmask: build the occupancy bitmask over Z7^d (index =
      base-7 digits), cyclically shift it by every nonzero offset in
      {-1,0,1}^d, and test overlap with the original occupancy.
  (ii) direct cyclic-coordinate conflict/Chebyshev scan: use numpy over the
      explicit coordinate vectors; a pair is confusable iff every coordinate
      has cyclic distance <= 1. For d<=6 a plain pure-Python pairwise loop is
      also run (method iii). For d>=7 method (ii) enumerates the exact
      neighbor set p+{-1,0,1}^d (all cyclic-distance<=1 vectors) via a
      boolean occupancy lookup, which is exactly the negation of the
      Chebyshev>=2 separation condition.
Also checks witness format requirements and SHA-256.
"""
import hashlib
import json
import sys
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[5]  # campaign root
SEEDS = ROOT / "seeds"
AGENTS = Path(__file__).resolve().parents[1]
BASELINE_NUM = 32588407547461085
BASELINE_DEN = 10 ** 16


def parse_seed(path):
    pts = []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        pts.append(tuple(int(x) for x in s.split()))
    return pts


_OFFSETS = {}


def offsets(d):
    if d not in _OFFSETS:
        _OFFSETS[d] = [o for o in product((-1, 0, 1), repeat=d) if any(o)]
    return _OFFSETS[d]


def _encode(points, d):
    pts = np.asarray(points, dtype=np.int64)
    N = 7 ** d
    powers = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    return pts, (pts * powers).sum(axis=1), N, powers


def _indices_to_bigint(idxs, N):
    bits = np.zeros(N, dtype=np.uint8)
    bits[idxs] = 1
    packed = np.packbits(bits, bitorder="little").tobytes()
    return int.from_bytes(packed, "little")


def method_i_bitmask(points, d):
    """Big-integer cyclic shift overlap test. Returns True if a conflict exists."""
    pts, idxs, N, powers = _encode(points, d)
    occ = _indices_to_bigint(idxs, N)
    for off in offsets(d):
        shifted = (pts + np.asarray(off, dtype=np.int64)) % 7
        sidx = (shifted * powers).sum(axis=1)
        sh = _indices_to_bigint(sidx, N)
        if sh & occ:
            return True
    return False


def method_ii_numpy(points, d):
    """Direct cyclic-coordinate test via numpy. True if conflict exists."""
    pts, idxs, N, powers = _encode(points, d)
    occ = np.zeros(N, dtype=bool)
    occ[idxs] = True
    # direct pairwise pure numpy chunked pairwise test for small M*d^2
    # neighbor enumeration (exact: all nonzero cyclic differences in {-1,0,1}^d)
    base = pts
    for off in offsets(d):
        shifted = (base + np.asarray(off, dtype=np.int64)) % 7
        sidx = (shifted * powers).sum(axis=1)
        if occ[sidx].any():
            return True
    return False


def method_iii_pairwise(points, d):
    """Plain pure-Python direct pairwise cyclic-Linf test."""
    n = len(points)
    for a in range(n):
        pa = points[a]
        for b in range(a + 1, n):
            pb = points[b]
            sep = False
            for i in range(d):
                diff = abs(pa[i] - pb[i])
                if min(diff, 7 - diff) >= 2:
                    sep = True
                    break
            if not sep:
                return True
    return False


def check_points(points, d, full_pairwise=None):
    ok_format = True
    reasons = []
    if not isinstance(points, list):
        return {"pass": False, "error": "points not list"}
    seen = set()
    clean = []
    for p in points:
        if not isinstance(p, (list, tuple)) or len(p) != d:
            ok_format = False
            reasons.append(f"bad point {p}")
            break
        if not all(isinstance(x, int) and not isinstance(x, bool) and 0 <= x <= 6 for x in p):
            ok_format = False
            reasons.append(f"coordinate out of [0,6]: {p}")
            break
        q = tuple(p)
        if q in seen:
            ok_format = False
            reasons.append(f"duplicate point {q}")
            break
        seen.add(q)
        clean.append(q)
    if not ok_format:
        return {"pass": False, "format_ok": False, "format_reasons": reasons, "M": len(points)}

    c_i = method_i_bitmask(clean, d)
    c_ii = method_ii_numpy(clean, d)
    if full_pairwise is None:
        full_pairwise = (d <= 6) or (len(clean) <= 1000)
    c_iii = method_iii_pairwise(clean, d) if full_pairwise else None
    conflicts = c_i or c_ii or bool(c_iii)
    return {
        "pass": not conflicts,
        "format_ok": True,
        "format_reasons": [],
        "M": len(clean),
        "method_i_bitmask_conflict": bool(c_i),
        "method_ii_cyclic_coordinate_conflict": bool(c_ii),
        "method_iii_pairwise_conflict": c_iii,
    }


def check_witness(path):
    raw = path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    w = json.loads(raw)
    out = {"file": str(path), "sha256": sha, "witness_id": w.get("witness_id"),
           "kind": w.get("kind"), "d": w.get("d"), "claimed_M": w.get("claimed_M")}
    if w.get("kind") != "discrete_z7":
        out["pass"] = False
        out["error"] = "not discrete_z7"
        return out
    d = w.get("d")
    pts = w.get("points")
    if not isinstance(d, int) or isinstance(d, bool) or not (1 <= d <= 16):
        out["pass"] = False
        out["error"] = "bad d"
        return out
    res = check_points(pts, d)
    out.update(res)
    out["claimed_M_matches"] = (w.get("claimed_M") == len(pts))
    out["pass"] = bool(out["pass"] and out["claimed_M_matches"])
    num, den = BASELINE_NUM, BASELINE_DEN
    out["beats_certified_baseline"] = len(pts) * (den ** d) > num ** d
    out["M_root_d"] = len(pts) ** (1.0 / d) if len(pts) > 0 else 0.0
    return out


def main():
    report = {"seeds": [], "witnesses": []}
    for name in sorted(SEEDS.glob("d*_M*.txt")):
        pts = parse_seed(name)
        d = len(pts[0])
        sha = hashlib.sha256(name.read_bytes()).hexdigest()
        res = check_points(pts, d)
        res.update({"file": name.name, "sha256": sha, "expected_M": int(name.stem.split("_M")[1])})
        res["pass"] = bool(res["pass"] and res["M"] == res["expected_M"])
        report["seeds"].append(res)
        print(f"SEED {name.name}: M={res['M']} d={d} pass={res['pass']} "
              f"methods={res.get('method_i_bitmask_conflict')},{res.get('method_ii_cyclic_coordinate_conflict')},"
              f"{res.get('method_iii_pairwise_conflict')} sha256={sha}")
    for path in sorted(AGENTS.glob("*/witness_*.json")):
        r = check_witness(path)
        report["witnesses"].append(r)
        print(f"WITNESS {path.relative_to(AGENTS)}: pass={r['pass']} d={r.get('d')} M={r.get('M')} "
              f"sha256={r['sha256']} beats_baseline={r.get('beats_certified_baseline')}")
    out = Path(__file__).resolve().parent / "lead_verify_report.json"
    out.write_text(json.dumps(report, indent=2) + "\n")
    print("wrote", out)
    bad = [r for r in report["seeds"] if not r["pass"]] + [r for r in report["witnesses"] if not r["pass"]]
    print("ALL_PASS" if not bad else f"FAILURES: {len(bad)}")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
