"""Standalone exact verifier for d=6 Round-2 evidence of agent lq-p1-w12.

Verifies the read-only START_d6_M1120.json and every witness_d6_M*.json in
this directory by two independent exact methods (big-integer bitmask dilation
and direct cyclic-coordinate Chebyshev pairs), records SHA-256, and compares
with the start size (1120) and certified-baseline threshold (1198).
"""
import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

import d6lib

HERE = Path(__file__).resolve().parent
START = HERE.parents[1] / "START_d6_M1120.json"
START_M = 1120
CERT_M = 1198
BASELINE = "3.2588407547461085"


def check_file(path, label):
    doc = json.loads(path.read_text())
    pts = doc["points"]
    arr = np.array(pts, dtype=np.int64)
    ok, vd = d6lib.verify_two_methods(arr)
    M = len(pts)
    rec = {
        "label": label, "witness_id": doc.get("witness_id"), "M": M,
        "claimed_M": doc.get("claimed_M"), "claimed_M_matches_len": doc.get("claimed_M") == M,
        "two_method_exact_ok": bool(ok), "verify_detail": vd,
        "sha256": d6lib.sha256_file(path),
        "beats_start_M1120": M > START_M,
        "meets_certified_baseline_M1198": M >= CERT_M,
        "exact_inequality_M_gt_baseline_pow_d": bool(Fraction(M) > Fraction(BASELINE) ** 6),
    }
    if M > START_M and M < CERT_M:
        rec["note"] = "intermediate integer record only; NOT beating certified baseline"
    return rec


def main():
    report = {"start": None, "witnesses": []}
    start_rec = check_file(START, "read-only START_d6_M1120.json")
    report["start"] = start_rec
    print("START d6 M=%d sha256=%s two_method_ok=%s" % (
        start_rec["M"], start_rec["sha256"], start_rec["two_method_exact_ok"]))
    print(json.dumps(start_rec["verify_detail"], sort_keys=True))
    for wf in sorted(HERE.glob("witness_d6_M*.json")):
        rec = check_file(wf, wf.name)
        report["witnesses"].append(rec)
        print("WITNESS %s M=%d sha256=%s two_method_ok=%s beats_start=%s" % (
            wf.name, rec["M"], rec["sha256"], rec["two_method_exact_ok"], rec["beats_start_M1120"]))
    improved = [w for w in report["witnesses"] if w["two_method_exact_ok"] and w["beats_start_M1120"]]
    report["conclusion"] = (
        "No verified witness strictly larger than START M=1120 exists in this directory; best verified M = 1120 (start baseline), NOT a new record."
        if not improved else "Verified improvement over M=1120 exists: %s" % [w["label"] for w in improved])
    (HERE / "verify_d6_output.json").write_text(json.dumps(report, indent=1) + "\n")
    print("conclusion:", report["conclusion"])
    ok = start_rec["two_method_exact_ok"] and all(w["two_method_exact_ok"] for w in report["witnesses"])
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
