#!/usr/bin/env python3
"""Materialize uniform campaign-format discrete_z7 witness JSONs for all known
small/medium factor packings used in the d=12 pure-product enumeration.

Inputs (all copied read-only into inputs/ for self-containment):
  d1  M=3    explicit C7 independent set {0,2,4}
  d2  M=10   exact optimum from d2_exact.py (alpha(C7^2)=10)
  d3  M=33   prior campaign pod5_lean witness (read-only source, copied)
  d4  M=108  prior campaign seed (read-only source, copied)
  d5  M=367  campaign seed
  d6  M=1120 campaign seed
  d7  M=3686 prior campaign seed (read-only source, copied)
  d8  M=12143 campaign seed
  d10 M=134705 campaign seed (prior w07 Gao product witness)
Factor-level independence is verified exactly later by the pinned shared
verifier and by verify_factors.py.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error prepare_factors.py
"""
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from z7common import AGENT_DIR, INPUTS, load_txt_points, load_witness_points, sha256_file

OUT = AGENT_DIR / "factors"
OUT.mkdir(exist_ok=True)


def write_witness(name, d, pts, method, notes):
    wit = {
        "witness_id": "qd-p3-w16-factor-" + name,
        "kind": "discrete_z7",
        "d": d,
        "claimed_M": len(pts),
        "points": [list(p) for p in pts],
        "source": {"pod": "pod3_lower_bound", "agent": "qd-p3-w16", "method": method},
        "notes": notes,
    }
    path = OUT / ("factor_%s.json" % name)
    path.write_text(json.dumps(wit, separators=(",", ":")) + "\n")
    return path


def main():
    manifest = {}
    # d1
    pts = [(0,), (2,), (4,)]
    p = write_witness("d1_M3", 1, pts, "explicit maximum independent set in C7 (alpha(C7)=3)",
                      "C7 cyclic independent set {0,2,4}.")
    manifest["d1"] = {"M": 3, "d": 1, "path": str(p.relative_to(AGENT_DIR)), "sha256": sha256_file(p)}
    # d2
    for cand in [AGENT_DIR / "witness_d2_M10.json"]:
        obj = json.loads(cand.read_text())
        pts2 = [tuple(x) for x in obj["points"]]
        p = write_witness("d2_M10", 2, pts2,
                          "exact exhaustive DP over C7 layers; cross-checked HiGHS MILP optimum 10",
                          "alpha(C7^2)=10 exact; 11 impossible.")
        manifest["d2"] = {"M": len(pts2), "d": 2, "path": str(p.relative_to(AGENT_DIR)), "sha256": sha256_file(p)}
    # d3 from prior witness JSON
    pts3 = load_witness_points(INPUTS / "prior_witness_d3_M33.json")
    p = write_witness("d3_M33", 3, pts3,
                      "prior campaign pod5_lean M33 witness (HiGHS MILP optimum); copied read-only",
                      "Source copied to inputs/prior_witness_d3_M33.json.")
    manifest["d3"] = {"M": len(pts3), "d": 3, "path": str(p.relative_to(AGENT_DIR)), "sha256": sha256_file(p)}
    # d4
    pts4 = load_txt_points(INPUTS / "prior_d4_M108.txt")
    p = write_witness("d4_M108", 4, pts4, "prior campaign d4 seed (read-only copy)", "Seed M=108.")
    manifest["d4"] = {"M": len(pts4), "d": 4, "path": str(p.relative_to(AGENT_DIR)), "sha256": sha256_file(p)}
    # d5
    pts5 = load_txt_points(INPUTS / "d5_M367.txt")
    p = write_witness("d5_M367", 5, pts5, "campaign d5 seed", "Seed M=367 (7 private pairs).")
    manifest["d5"] = {"M": len(pts5), "d": 5, "path": str(p.relative_to(AGENT_DIR)), "sha256": sha256_file(p)}
    # d6
    pts6 = load_witness_points(INPUTS / "d6_M1120.json")
    p = write_witness("d6_M1120", 6, pts6, "campaign d6 record seed (prior campaign Pod1 LNS record)",
                      "Seed M=1120.")
    manifest["d6"] = {"M": len(pts6), "d": 6, "path": str(p.relative_to(AGENT_DIR)), "sha256": sha256_file(p)}
    # d7
    pts7 = load_txt_points(INPUTS / "prior_d7_M3686.txt")
    p = write_witness("d7_M3686", 7, pts7, "prior campaign d7 seed (read-only copy)", "Seed M=3686.")
    manifest["d7"] = {"M": len(pts7), "d": 7, "path": str(p.relative_to(AGENT_DIR)), "sha256": sha256_file(p)}
    # d8
    pts8 = load_txt_points(INPUTS / "d8_M12143.txt")
    p = write_witness("d8_M12143", 8, pts8, "campaign d8 seed (Stage21C1 lift)", "Seed M=12143.")
    manifest["d8"] = {"M": len(pts8), "d": 8, "path": str(p.relative_to(AGENT_DIR)), "sha256": sha256_file(p)}
    # d10
    pts10 = load_witness_points(INPUTS / "d10_M134705.json")
    p = write_witness("d10_M134705", 10, pts10, "campaign d10 seed (prior w07 Gao binary product of d5 gadget)",
                      "Seed M=134705 = 367^2 + 16.")
    manifest["d10"] = {"M": len(pts10), "d": 10, "path": str(p.relative_to(AGENT_DIR)), "sha256": sha256_file(p)}
    # d9 = d4 x d5 product (best prior explicit d9)
    pts9 = [a + b for a in pts4 for b in pts5]
    p = write_witness("d9_M39636", 9, pts9, "Cartesian strong product of d4 M108 and d5 M367",
                      "Best prior explicit d9 = 108*367 = 39636.")
    manifest["d9"] = {"M": len(pts9), "d": 9, "path": str(p.relative_to(AGENT_DIR)), "sha256": sha256_file(p)}
    # d11 = d6 x d5 product (best pure product d11)
    pts11 = [a + b for a in pts6 for b in pts5]
    p = write_witness("d11_M411040", 11, pts11, "Cartesian strong product of d6 M1120 and d5 M367",
                      "Best pure-product d11 = 1120*367 = 411040; compact generator only (materialized).")
    manifest["d11"] = {"M": len(pts11), "d": 11, "path": str(p.relative_to(AGENT_DIR)), "sha256": sha256_file(p)}
    (AGENT_DIR / "factors_manifest.json").write_text(json.dumps(manifest, indent=1) + "\n")
    for d, entry in manifest.items():
        print(d, entry["M"], entry["sha256"][:16], entry["path"])


if __name__ == "__main__":
    main()
