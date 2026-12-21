"""Exact verifier for a discrete Z7^d witness or a coordinate .txt file.

Usage:
  python3 -B -W error verify_witness.py --txt <coordinate_file> [--d 7] [--full] [--json-out PATH]
  python3 -B -W error verify_witness.py --json <witness.json> [--full] [--json-out PATH]

Methods:
  (i)  exact big-integer split-bitset check (common.verify_bitmask)
  (ii) independent vectorised exact cyclic-coordinate distance check
       (common.verify_numpy_cyclic)
  (iii, only with --full) direct all-pairs pure-Python cyclic conflict test
       (common.verify_direct_all_pairs)

Also reports file SHA-256, canonical coordinate SHA-256, distinctness, and the
exact rational comparison of M^(1/d) against the certified baseline
3.2588407547461085 (using fractions.Fraction only for certification).
"""
import argparse
import json
import os
import sys
from fractions import Fraction

import common as C

BASELINE = Fraction("3.2588407547461085")


def load_txt(path, d):
    pts = C.load_points(path, d=d)
    return {"points": pts, "d": d, "claimed_M": len(pts), "witness_id": os.path.basename(path)}


def load_json(path):
    with open(path, "r") as f:
        obj = json.load(f)
    pts = [tuple(int(x) for x in p) for p in obj["points"]]
    return {
        "points": pts,
        "d": int(obj["d"]),
        "claimed_M": int(obj.get("claimed_M", len(pts))),
        "witness_id": obj.get("witness_id", ""),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--txt")
    ap.add_argument("--json")
    ap.add_argument("--d", type=int, default=7)
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--json-out")
    args = ap.parse_args()
    if bool(args.txt) == bool(args.json):
        ap.error("give exactly one of --txt / --json")
    src = args.txt or args.json
    if args.txt:
        w = load_txt(args.txt, args.d)
    else:
        w = load_json(args.json)
    pts, d, claimed = w["points"], w["d"], w["claimed_M"]
    res = {
        "source_path": os.path.abspath(src),
        "witness_id": w["witness_id"],
        "d": d,
        "claimed_M": claimed,
        "actual_M": len(pts),
        "claimed_M_matches": claimed == len(pts),
        "file_sha256": C.sha256_file(src),
        "canonical_points_sha256": C.sha256_points(pts),
        "distinct": len(set(pts)) == len(pts),
    }
    ok1, m1 = C.verify_bitmask(pts, d)
    ok2, m2 = C.verify_numpy_cyclic(pts, d)
    res["method_i_bitmask"] = {"ok": ok1, "msg": m1}
    res["method_ii_numpy_cyclic"] = {"ok": ok2, "msg": m2}
    all_ok = bool(ok1 and ok2 and res["distinct"])
    if args.full:
        ok3, m3 = C.verify_direct_all_pairs(pts, d)
        res["method_iii_direct_all_pairs"] = {"ok": ok3, "msg": m3}
        all_ok = all_ok and bool(ok3)
    res["zero_conflict_verified"] = all_ok

    # Exact rational comparison against the certified baseline.
    M = len(pts)
    power = BASELINE ** d  # exact Fraction
    res["baseline_fraction"] = str(BASELINE)
    res["baseline_pow_d_floor"] = power.numerator // power.denominator
    res["min_integer_M_to_beat_baseline"] = power.numerator // power.denominator + 1
    res["M_strictly_beats_certified_baseline"] = Fraction(M) > power
    res["M_times_baseline_exact_gt"] = bool(Fraction(M) > power)
    if args.json_out:
        with open(args.json_out, "w") as f:
            json.dump(res, f, indent=1)
    print(json.dumps(res, indent=1))
    sys.exit(0 if (all_ok and res["claimed_M_matches"]) else 1)


if __name__ == "__main__":
    main()
