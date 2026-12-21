#!/usr/bin/env python3
"""Independent two-method exact verifier for discrete Z_7^d witnesses.

Usage:
  verify_witness.py SEED_OR_WITNESS [more...]
  verify_witness.py --selftest

Accepts WITNESS_FORMAT discrete_z7 JSON files or plain text coordinate files
(one point per line, whitespace-separated integers, blank/# lines ignored).
Method A: exact big-integer bitmask membership over all (3^d - 1) forbidden shifts.
Method B: pairwise direct cyclic-coordinate / Chebyshev conflict test.
"""
import json
import sys
from itertools import product
from pathlib import Path


def encode(p):
    idx = 0
    for v in p:
        idx = idx * 7 + v
    return idx


def load_points(path):
    text = Path(path).read_text()
    if path.lower().endswith(".json"):
        obj = json.loads(text)
        d = int(obj["d"])
        pts = [tuple(int(v) for v in p) for p in obj["points"]]
        claimed = obj.get("claimed_M", len(pts))
        return d, pts, int(claimed)
    pts = []
    for raw in text.splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        pts.append(tuple(int(v) for v in line.split()))
    if not pts:
        raise ValueError(f"no points in {path}")
    d = len(pts[0])
    return d, pts, len(pts)


def verify(d, pts, claimed):
    res = {"d": d, "claimed_M": claimed, "parsed_M": len(pts), "ok": True, "errors": []}
    if len(pts) != claimed:
        res["errors"].append(f"length mismatch: parsed {len(pts)} != claimed {claimed}")
    for p in pts:
        if len(p) != d:
            res["errors"].append(f"bad point dimension: {p}")
        if not all(0 <= v <= 6 for v in p):
            res["errors"].append(f"out-of-range coordinate: {p}")
    res["distinct_count"] = len(set(pts))
    if len(set(pts)) != len(pts):
        res["errors"].append("duplicate points present")
    # Method A: big-integer bitmask
    occ = 0
    for p in pts:
        occ |= 1 << encode(p)
    shifts = [s for s in product((-1, 0, 1), repeat=d) if any(s)]
    conflicts_A = []
    for p in pts:
        for s in shifts:
            q = tuple((p[i] + s[i]) % 7 for i in range(d))
            if (occ >> encode(q)) & 1:
                conflicts_A.append((p, q))
                if len(conflicts_A) >= 10:
                    break
        if len(conflicts_A) >= 10:
            break
    res["method_A_bitmask_conflicts"] = len(conflicts_A)
    res["method_A_examples"] = [[list(a), list(b)] for a, b in conflicts_A[:5]]
    # Method B: direct pairwise cyclic Chebyshev
    conflicts_B = []
    n = len(pts)
    for i in range(n):
        a = pts[i]
        for j in range(i + 1, n):
            b = pts[j]
            if all(min((a[k] - b[k]) % 7, (b[k] - a[k]) % 7) <= 1 for k in range(d)):
                conflicts_B.append((a, b))
                if len(conflicts_B) >= 10:
                    break
        if len(conflicts_B) >= 10:
            break
    res["method_B_direct_conflicts"] = len(conflicts_B)
    res["method_B_examples"] = [[list(a), list(b)] for a, b in conflicts_B[:5]]
    res["zero_conflict"] = (len(conflicts_A) == 0 and len(conflicts_B) == 0 and len(set(pts)) == len(pts))
    if not res["zero_conflict"]:
        res["errors"].append("nonzero conflicts or duplicates")
    if claimed > 0:
        rate = float(claimed) ** (1.0 / d)
        res["rate_M_pow_1_over_d"] = rate
        res["beats_certified_baseline"] = (rate > 3.2588407547461085 and d >= 5) or (claimed ** (1.0 / d) > 3.2588407547461085)
        # exact integer comparison: M > baseline^d (rational arithmetic)
        from fractions import Fraction
        base = Fraction("3.2588407547461085")
        res["exact_M_gt_baseline_pow_d"] = Fraction(claimed) > base ** d
    res["ok"] = len(res["errors"]) == 0 and res["zero_conflict"]
    return res


def selftest():
    # passing fixture: a small independent set in d=2: (0,0),(0,2),(0,4)? check
    good = [(0, 0), (0, 2), (0, 4)]
    assert verify(2, good, 3)["ok"]
    bad_dup = [(0, 0), (0, 0)]
    assert not verify(2, bad_dup, 2)["ok"]
    bad_conf = [(0, 0), (1, 1)]
    assert not verify(2, bad_conf, 2)["ok"]
    bad_dim = [(0, 0), (1, 2, 3)]
    assert not verify(2, bad_dim, 2)["ok"]
    bad_range = [(0, 0), (7, 2)]
    assert not verify(2, bad_range, 2)["ok"]
    return {"selftest": "PASS"}


def main(argv):
    if len(argv) > 1 and argv[1] == "--selftest":
        print(json.dumps(selftest()))
        return 0
    if len(argv) < 2:
        print(__doc__)
        return 2
    allok = True
    for path in argv[1:]:
        d, pts, claimed = load_points(path)
        res = verify(d, pts, claimed)
        res["path"] = str(path)
        print(json.dumps(res, indent=1))
        allok = allok and res["ok"]
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
