#!/usr/bin/env python3
"""Round-2 start analysis: exact Phi_I for the M=1120 d6 start witness.

Also runs the index-convention self-test (mapping_selftest) BEFORE any analysis,
and re-verifies the START file two ways + SHA-256.
Writes output_start_analysis.json / .txt in this directory.
"""
import hashlib
import json
import os
import time

import numpy as np

import r2_common as C

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "output_start_analysis.json")
REPORT_FORMAT = os.path.normpath(os.path.join(HERE, "..", "..", "START_d6_M1120.json"))


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    t0 = time.time()
    st_checks = C.mapping_selftest()
    print("mapping_selftest all_passed =", st_checks["all_passed"])
    assert st_checks["all_passed"], st_checks

    json_path = C.START_JSON
    pts, w = C.load_points_json(json_path)
    sha = sha256_file(json_path)
    print("START json:", json_path)
    print("sha256:", sha)
    claimed = int(w["claimed_M"])
    assert len(pts) == claimed == 1120, (len(pts), claimed)

    # exact two-method check via our verifier module
    import verify_witness
    v = verify_witness.verify(json_path)
    print("verify_witness:", v["verified_zero_conflict"], v["method1_bitmask_ok"], v["method2_coordinate_ok"])
    assert v["verified_zero_conflict"]

    st = C.build(pts)
    phi = st["phi"]
    M = st["M"]
    N = C.N
    vals, counts = np.unique(phi, return_counts=True)
    hist = {int(a): int(b) for a, b in zip(vals, counts)}
    total = int(phi.sum())
    mean = total / N
    sum_sq = int(np.sum(phi.astype(np.int64) ** 2))
    var = sum_sq / N - mean * mean
    zeros = np.flatnonzero(phi == 0)
    ones = np.flatnonzero(phi == 1)
    tight_nonseed = np.array([int(x) for x in ones if int(x) not in st["seed_set"]], dtype=np.int64)
    print("M=%d min=%d max=%d mean=%.9f var=%.9f sum_sq=%d" % (M, int(vals[0]), int(vals[-1]), mean, var, sum_sq))
    print("hist:", hist)
    print("insertable Phi=0:", len(zeros), " Phi=1:", len(ones), " tight nonseed:", len(tight_nonseed))
    seq = [(i, int(phi[i])) for i in [0, 1, 2, 7, 100, 117648]]
    out = {
        "mapping_selftest": st_checks,
        "start_json": "START_d6_M1120.json",
        "start_sha256": sha,
        "claimed_M": claimed,
        "len_points": len(pts),
        "verified_zero_conflict_two_methods": bool(v["verified_zero_conflict"]),
        "independent_via_phi_on_seed": bool(np.all(phi[st["seed_flat"]] == 1)),
        "min": int(vals[0]), "max": int(vals[-1]),
        "mean": mean, "variance_approx": var, "sum_sq": sum_sq,
        "histogram": hist,
        "insertable_Phi0_count": int(len(zeros)),
        "phi1_count": int(len(ones)),
        "tight_nonseed_count": int(len(tight_nonseed)),
        "elapsed_s": time.time() - t0,
    }
    with open(OUT, "w") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    print("wrote", OUT, "elapsed %.2fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
