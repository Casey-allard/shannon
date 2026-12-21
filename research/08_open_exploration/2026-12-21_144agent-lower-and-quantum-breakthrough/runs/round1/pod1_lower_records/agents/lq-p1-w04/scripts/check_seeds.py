#!/usr/bin/env python3
"""Read-only check of campaign seeds: parse, two-method exact verification, hashes."""
import argparse
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import c7common as C  # noqa: E402


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-d", type=int, default=5,
                    help="only fully two-method verify seeds with d <= max-d")
    args = ap.parse_args()
    all_seeds = [("d4_M108.txt", 4, 108), ("d5_M367.txt", 5, 367),
                 ("d6_M1118.txt", 6, 1118), ("d7_M3686.txt", 7, 3686),
                 ("d8_M12143.txt", 8, 12143)]
    seeds = [s for s in all_seeds if s[1] <= args.max_d]
    out = {"seeds": {}}
    for fn, d, expect in seeds:
        path = os.path.join(args.seeds_dir, fn)
        pts = C.parse_seed(path, d)
        v, npts = C.verify_discrete([list(p) for p in pts], d, claimed_M=len(pts))
        out["seeds"][fn] = {
            "d": d,
            "expected_M": expect,
            "parsed_M": len(pts),
            "M_matches_expected": len(pts) == expect,
            "file_sha256": sha256_file(path),
            "verification": v,
            "pass": bool(v["pass"] and len(pts) == expect),
        }
    out["all_pass"] = all(s["pass"] for s in out["seeds"].values())
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)
        f.write("\n")
    print(json.dumps({fn: {"d": s["d"], "M": s["parsed_M"],
                           "pass": s["pass"],
                           "sha256": s["file_sha256"][:16]}
                      for fn, s in out["seeds"].items()}, indent=2, sort_keys=True))
    print("ALL_PASS", out["all_pass"])
    return 0 if out["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
