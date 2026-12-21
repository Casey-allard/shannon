"""Standalone two-method exact verifier for discrete Z7^d witness JSONs.

Usage: python -B -W error verify_witness.py [witness.json ...]
Defaults to all witness_*.json in this agent directory.
"""
from __future__ import annotations

import json
import sys

from twist_common import HERE, check_independent_two_methods, exact_beats_baseline, sha256_points


def verify(path):
    w = json.loads(path.read_text())
    d = w["d"]
    pts = [tuple(int(x) for x in p) for p in w["points"]]
    ok, det = check_independent_two_methods(pts, d)
    M = len(pts)
    out = {
        "file": path.name,
        "witness_id": w.get("witness_id"),
        "kind": w.get("kind"),
        "d": d,
        "claimed_M": w.get("claimed_M"),
        "actual_M": M,
        "claimed_equals_len": w.get("claimed_M") == M,
        "distinct": len(set(pts)) == M,
        "sha256_points": sha256_points(pts, d),
        "two_method_exact_independent": ok,
        "two_methods_detail": det,
        "beats_certified_baseline_exact": exact_beats_baseline(M, d) if w.get("kind") == "discrete_z7" else None,
    }
    assert ok, out
    assert w.get("claimed_M") == M, out
    return out


def main():
    if len(sys.argv) > 1:
        paths = [__import__("pathlib").Path(p) for p in sys.argv[1:]]
    else:
        paths = sorted(HERE.glob("witness_*.json"))
    report = {"agent": "lq-p3-w03", "verifier": "verify_witness.py (two exact methods)",
              "witnesses": [verify(p) for p in paths]}
    (HERE / "verification_report.json").write_text(json.dumps(report, indent=2) + "\n")
    for w in report["witnesses"]:
        print(w["file"], "d=", w["d"], "M=", w["actual_M"],
              "independent_both_methods=", w["two_method_exact_independent"],
              "beats_baseline=", w["beats_certified_baseline_exact"])


if __name__ == "__main__":
    main()
