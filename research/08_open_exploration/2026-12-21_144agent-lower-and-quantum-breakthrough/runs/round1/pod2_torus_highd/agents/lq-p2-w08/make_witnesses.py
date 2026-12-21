#!/usr/bin/env python3
"""Convert best H-invariant periodic coset codes to exact rational torus
witnesses, hash them, and verify exactly with pod2_exact.

Mapping: discrete Z_7^d code X (integer coords 0..6) -> torus point x = X/2
in [0, 7/2)^d, written as exact Fraction strings.  Separation in Z_7^d
(cyclic L_inf >= 2) is equivalent to torus cyclic L_inf >= 1.
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / "tools"))
from pod2_exact import (sha256_file, verify_torus, verify_discrete,  # noqa: E402
                        verify_witness_file, check_bound)

BEST = [
    ("d5", 5, "candidates/candidate_d5_r2_k7_points.npy",
     "periodic coset basis: H <= F_7^5 dim 2 (order 49), k=7 cosets -> M=343=7*49; "
     "quotient Cayley graph local search; k=7 optimal for tested H by exact HiGHS MILP"),
    ("d6", 6, "candidates/candidate_d6_r2_k21_points.npy",
     "periodic coset basis: H <= F_7^6 dim 2 (order 49), k=21 cosets -> M=1029=21*49; "
     "quotient Cayley graph iterated greedy/ruin-recreate local search"),
    ("d7", 7, "candidates/candidate_d7_r3_k10_points.npy",
     "periodic coset basis: H <= F_7^7 dim 3 (order 343), k=10 cosets -> M=3430=10*343; "
     "quotient Cayley graph iterated greedy/ruin-recreate local search"),
    ("d8", 8, "candidates/candidate_d8_r3_k21_points.npy",
     "periodic coset basis: H <= F_7^8 dim 3 (order 343), k=21 cosets -> M=7203=21*343; "
     "short 3s bounded randomized greedy; not a record"),
]


def frac_str(x_int):
    f = Fraction(int(x_int), 2)
    return str(f.numerator) if f.denominator == 1 else f"{f.numerator}/{f.denominator}"


def main():
    report = {"witnesses": [], "all_ok": True}
    for tag, d, npy, method in BEST:
        pts = np.load(HERE / npy).astype(int)
        assert pts.shape[1] == d
        # exact discrete verification on the integer code
        vd = verify_discrete(pts.tolist(), d)
        rowpts = [[frac_str(x) for x in row] for row in pts.tolist()]
        M = len(rowpts)
        wid = f"pod2-w08-torus-{tag}-M{M}-v1"
        obj = {
            "witness_id": wid,
            "kind": "continuous_torus",
            "d": d,
            "claimed_M": M,
            "points": rowpts,
            "source": {"pod": "pod2_torus_highd", "agent": "lq-p2-w08",
                       "method": method},
            "notes": ("Exact rational centers x=X/2 from an H-invariant periodic "
                      "coset code X in Z_7^d; H-order %s, M %s. "
                      "Not a record; periodic-subgroup family search." % (
                          "49" if tag in ("d5", "d6") else "343", M)),
        }
        wpath = HERE / f"witness_{tag}_M{M}.json"
        wpath.write_text(json.dumps(obj, indent=1))
        vt = verify_torus(rowpts, d)
        sha = sha256_file(wpath)
        wf = verify_witness_file(wpath)
        bound = check_bound(M, d)
        rec = {"tag": tag, "d": d, "M": M, "witness_file": wpath.name,
               "sha256": sha, "discrete_verify": vd, "torus_verify": vt,
               "verify_witness_file_ok": bool(wf["ok"]),
               "check_bound": bound}
        report["witnesses"].append(rec)
        report["all_ok"] = report["all_ok"] and bool(vd["ok"] and vt["ok"] and wf["ok"])
        print(tag, d, M, "discrete_ok=", vd["ok"], "torus_ok=", vt["ok"],
              "minsep=", vt.get("min_sep"), "sha256=", sha,
              "beats_baseline=", bound["beats_certified_baseline"], flush=True)
    (HERE / "verification_report.json").write_text(json.dumps(report, indent=1))
    print("ALL_OK", report["all_ok"])


if __name__ == "__main__":
    main()
