"""Standalone exact verifier for the d=7 records/evidence of agent lq-p1-w12.

Verifies the read-only d=7 M=3686 seed and every witness_*.json found in this
directory by two independent exact methods (big-integer bitmask dilation and
direct cyclic-coordinate Chebyshev pair test), records SHA-256 hashes, and
compares M with the seed (3686) and the certified-baseline threshold (3904).

Usage:
  CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_d7.py
"""
import json
import sys
from pathlib import Path

import numpy as np

import d7lib

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
SEED = ROOT / "seeds" / "d7_M3686.txt"
SEED_M = 3686
CERT_M_D7 = 3904  # minimal integer M with M > 3.2588407547461085**7


def check_points(pts, label, sha=None):
    arr = np.array(pts, dtype=np.int64)
    ok, detail = d7lib.verify_two_methods(arr)
    rec = {
        "label": label,
        "M": int(len(pts)),
        "two_method_exact_ok": bool(ok),
        "sha256": sha,
        "verify_detail": detail,
        "beats_seed_M3686": int(len(pts)) > SEED_M,
        "beats_certified_baseline_threshold_M3904": int(len(pts)) >= CERT_M_D7,
        "status": (
            "IMPROVEMENT-OVER-SEED" if int(len(pts)) > SEED_M else "baseline-equal-not-new"
        ),
    }
    if int(len(pts)) > SEED_M and int(len(pts)) < CERT_M_D7:
        rec["note"] = "intermediate integer record only; NOT beating certified baseline"
    return rec


def main():
    report = {"seed": None, "witnesses": []}
    seed_pts = d7lib.load_points_txt(SEED)
    seed_sha = d7lib.sha256_file(SEED)
    rec = check_points(seed_pts, "read-only seed seeds/d7_M3686.txt", seed_sha)
    rec["bytes"] = SEED.stat().st_size
    report["seed"] = rec
    print("SEED d7 M=%d sha256=%s two_method_ok=%s" % (rec["M"], seed_sha, rec["two_method_exact_ok"]))
    print(json.dumps(rec["verify_detail"], sort_keys=True))

    # verify any candidate witness json in this directory
    for wf in sorted(HERE.glob("witness_*.json")):
        doc = json.loads(wf.read_text())
        pts = doc["points"]
        sha = d7lib.sha256_file(wf)
        wr = check_points(pts, wf.name, sha)
        wr["witness_id"] = doc.get("witness_id")
        wr["claimed_M"] = doc.get("claimed_M")
        wr["claimed_M_matches_len"] = doc.get("claimed_M") == len(pts)
        wr["kind"] = doc.get("kind")
        wr["d"] = doc.get("d")
        report["witnesses"].append(wr)
        print("WITNESS %s M=%d sha256=%s two_method_ok=%s beats_seed=%s" % (
            wf.name, wr["M"], sha, wr["two_method_exact_ok"], wr["beats_seed_M3686"]))

    report["conclusion"] = (
        "No verified witness strictly larger than seed M=3686 exists in this directory; "
        "best verified M = 3686 (seed baseline), NOT a new record."
        if not any(w["two_method_exact_ok"] and w["beats_seed_M3686"] for w in report["witnesses"])
        else "A witness strictly larger than M=3686 was verified."
    )
    (HERE / "verify_d7_output.json").write_text(json.dumps(report, indent=1) + "\n")
    print("conclusion:", report["conclusion"])
    ok = rec["two_method_exact_ok"] and all(w["two_method_exact_ok"] for w in report["witnesses"])
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
