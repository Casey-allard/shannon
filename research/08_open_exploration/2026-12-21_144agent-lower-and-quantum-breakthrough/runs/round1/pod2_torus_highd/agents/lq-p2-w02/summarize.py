#!/usr/bin/env python3
"""Recompute exact integer rmin for every stored candidate and sanity-check the mapped d=6 seed.

All computations here are exact integer arithmetic (or exact Fraction for the torus verifier).
"""
from __future__ import annotations
import json, math, sys
from fractions import Fraction
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from torus_lattice import hnf_upper, kernel_elements, kernel_fast, rmin_of_R, adj_upper, digit_matrix

TOOLS = HERE.parent.parent / "tools"
sys.path.insert(0, str(TOOLS))
from pod2_exact import verify_torus, check_bound, sha256_file, load_points_txt

OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)

def exact_rmin_from_H(H):
    H = np.asarray(H, dtype=np.int64)
    R = kernel_elements(H)
    M = 1
    for i in range(H.shape[0]):
        M *= int(H[i, i])
    assert len(R) == M
    # independent cross-check with fast enumeration
    R2, M2 = kernel_fast(H)
    assert M2 == M
    assert set(map(tuple, R.tolist())) == set(map(tuple, R2.tolist()))
    return int(rmin_of_R(R, M)), M

def exact_rmin_cyclic(a, M):
    a = [int(x) % M for x in a]
    best = None
    for k in range(1, M):
        mx = 0
        for x in a:
            v = (k * x) % M
            v = min(v, M - v)
            if v > mx: mx = v
        if best is None or mx < best: best = mx
    return int(best)

def main():
    res = {"agent": "lq-p2-w02", "pod": "pod2_torus_highd", "exact_checks": {}}

    # --- d=6 cyclic SA probe ---
    cyc = json.loads((HERE / "cyclic_d6_probe.json").read_text())
    cyc_sum = []
    for r in cyc:
        rm = exact_rmin_cyclic(r["a"], r["M"])
        M = r["M"]
        cyc_sum.append({"d": 6, "M": M, "rmin_exact": rm, "threshold_2M_over_7": 2 * M / 7,
                        "valid": bool(7 * rm >= 2 * M), "a": r["a"]})
    res["exact_checks"]["d6_cyclic_sa_probe"] = cyc_sum

    # --- d=6 [I|A] F_11 subspace search for M=1331 ---
    f11 = json.loads((HERE / "search_f11_seed100.json").read_text())
    best_bad = min(r["bad"] for r in f11["results"])
    res["exact_checks"]["d6_f11_scaled_M1331"] = {
        "note": "R = 121*H with H=[I_3|A] <= F_11^6 of order 1331; valid iff every nonzero h has max cyclic norm >= 4.",
        "best_bad_count_over_chains": int(best_bad), "found_valid": f11["found"] is not None,
        "results": [{"seed": r["seed"], "bad": r["bad"], "rmin": r["rmin"], "A": r["A"]} for r in f11["results"]],
    }

    # --- d=4 HNF SA at M=120 ---
    sa = json.loads((HERE / "hnf_sa_d4_M120.json").read_text())
    sa_sum = []
    for r in sa["results"]:
        rm, M = exact_rmin_from_H(r["H"])
        assert M == 120
        sa_sum.append({"seed": r["seed"], "M": M, "rmin_exact": rm, "valid": bool(7 * rm >= 2 * M),
                       "H": r["H"], "diag": r["diag"]})
    res["exact_checks"]["d4_hnf_sa_M120"] = sa_sum

    # --- d=4 random HNF scan range summary ---
    d4 = json.loads((HERE / "scan_d4_random_112_150.json").read_text())
    res["exact_checks"]["d4_random_hnf_112_150"] = {
        "note": "All 1500 samples/M balanced-or-random HNF; best_rmin per M (reported by script; exact integer).",
        "max_best_rmin_over_M": max(x["best_rmin"] for x in d4),
        "any_valid": any(x["valid_found"] for x in d4),
        "table": [{"M": x["M"], "best_rmin": x["best_rmin"], "need_gt": 2 * x["M"] / 7,
                   "valid": x["valid_found"]} for x in d4],
    }

    # --- mapped d=6 seed: x in Z_7^6 -> (7/2)*(x/7) = x/2 in torus; verify exact Fraction min sep ---
    seedpts = load_points_txt(HERE.parents[4] / "seeds" / "d6_M1118.txt", d=6)
    assert len(seedpts) == 1118
    tor_pts = [[str(Fraction(x, 2)) for x in row] for row in seedpts]
    v = verify_torus(tor_pts, 6)
    b = check_bound(1118, 6)
    res["mapped_d6_seed"] = {
        "n": len(seedpts), "verify_torus_ok": v.get("ok"), "verify_torus_min_sep": v.get("min_sep"),
        "verify_torus_reason": v.get("reason"), "L": v.get("L"), "check_bound_1118_6": b,
    }

    (OUT / "results_summary.json").write_text(json.dumps(res, indent=1) + "\n")
    # concise printed table
    print("== d=6 cyclic SA probe ==")
    for r in cyc_sum: print(r["M"], "rmin_exact", r["rmin_exact"], "need >=", round(r["threshold_2M_over_7"], 3), "valid", r["valid"])
    print("== d=6 F_11 scaled search M=1331 == best bad", best_bad, "found", f11["found"] is not None)
    print("== d=4 HNF SA M=120 ==")
    for r in sa_sum: print("seed", r["seed"], "rmin_exact", r["rmin_exact"], "need >=", round(2 * 120 / 7, 3), "valid", r["valid"])
    print("== d=4 random HNF 112..150 ==", "max best_rmin", res["exact_checks"]["d4_random_hnf_112_150"]["max_best_rmin_over_M"], "any valid", res["exact_checks"]["d4_random_hnf_112_150"]["any_valid"])
    print("== mapped d6 seed ==", res["mapped_d6_seed"])
    print("wrote", OUT / "results_summary.json")

if __name__ == "__main__":
    main()
