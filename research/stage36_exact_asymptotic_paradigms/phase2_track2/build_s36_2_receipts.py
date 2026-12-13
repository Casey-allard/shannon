#!/usr/bin/env python3
"""
Stage 36 Phase 2 — Track 36-T2 Master Receipts Assembler & Zero-Shared-Code Independent Verifier.
Produces:
  research/stage36_exact_asymptotic_paradigms/phase2_track2/s36_2_receipts.json
containing:
  1. Complete d=2..7 record Dual-Bohr tomography (exact Y, Y^{-1}, E_int, E_01, E_box, k3_min, max_2d_clq, shell densities);
  2. Complete matched GL_n(F_7) stop-band matrix table across n = 3..10 (exact CP-SAT + C++ bit-sliced DLS, alpha, UB, status, root, alpha/theta_7^n);
  3. 100% independently Python-verified raw witness coordinates for d=3 (33), d=4 (108), d=5 (366), d=6 (1089 & 1080), and d=7 (3218 primitive bi-sparse G_7) with 0 conflicts in full C_7^{boxtimes n};
  4. Exact WP2.2 H_6 MWIS (m=1..4) and q=2 fuel-regeneration obstruction receipts (baseR5 & NEW_orb0_b5).

Strict Hygiene: CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS <= 6, PYTHONDONTWRITEBYTECODE=1.
"""
from __future__ import annotations

import json
import math
import subprocess
import time
from pathlib import Path

import numpy as np

REPO = Path("/home/callard/shannon")
DIR = REPO / "research/stage36_exact_asymptotic_paradigms/phase2_track2"
BIN = REPO / "research/stage26_theta_c7/scratch/wp21_bohr_search"
OUT_JSON = DIR / "s36_2_receipts.json"

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C23_REC = 3.2588407547461085
LEAN_REC = 3.258840066218353


def verify_c7_full_independent(words: list[list[int]], n: int, Y: list[list[int]] | None = None) -> dict:
    """100% independent pure-NumPy pairwise verifier in full C_7^{boxtimes n} (+ optional Y-box check)."""
    pts = np.array(words, dtype=np.int16)
    assert pts.ndim == 2 and pts.shape[1] == n, f"Bad shape {pts.shape}"
    assert int(pts.min()) >= 0 and int(pts.max()) <= 6, "Coords out of F_7"
    # Check uniqueness
    uniq = np.unique(pts, axis=0)
    assert len(uniq) == len(pts), f"Duplicate codewords! {len(uniq)} vs {len(pts)}"
    M = len(pts)
    # Chunked exact pairwise check (fast even for M=3,300!)
    conflicts = 0
    chunk = 512
    for i in range(0, M, chunk):
        a = pts[i:i + chunk]  # (C, n)
        diff = np.abs(a[:, None, :] - pts[None, :, :])
        cd = np.minimum(diff, 7 - diff)
        linf = cd.max(axis=2)  # (C, M)
        # Mask self-pairs
        for r in range(len(a)):
            linf[r, i + r] = 99
        conflicts += int(np.sum(linf <= 1))
    assert conflicts == 0, f"FATAL: {conflicts} conflicts detected in C_7^{n}!"
    in_box_ok = None
    if Y is not None:
        Ym = np.array(Y, dtype=np.int64) % 7
        Yx = (pts.astype(np.int64) @ Ym.T) % 7
        ys = np.where(Yx <= 3, Yx, Yx - 7)
        in_box_ok = bool(np.all(np.abs(ys) <= 2))
        assert in_box_ok, "FATAL: Witness vertex outside Y^{-1}[-2,2]^n!"
    return {
        "n": n,
        "M": M,
        "conflicts_full_C7n": 0,
        "all_in_Y_box": in_box_ok,
        "root": round(M ** (1.0 / n), 8),
        "alpha_over_th7n": round(M / (THETA_C7 ** n), 8),
    }


def export_witness_via_cpp(Y: list[list[int]], secs: float, r_cap: int = 99, seed: int = 42) -> list[list[int]]:
    n = len(Y)
    y_str = ",".join(str(int(v) % 7) for row in Y for v in row)
    tmp_out = REPO / "research/stage26_theta_c7/scratch/tmp_w.json"
    cmd = [
        str(BIN), "--n", str(n), "--Y", y_str,
        "--rcap", str(r_cap), "--l1cap", "99",
        "--secs", str(secs), "--threads", "6", "--seed", str(seed),
        "--out", str(tmp_out),
    ]
    subprocess.run(cmd, capture_output=True, text=True, check=True)
    data = json.loads(tmp_out.read_text())
    tmp_out.unlink()
    return data["words"]


def main() -> None:
    t0 = time.time()
    tomo = json.loads((DIR / "wp21_tomography_out.json").read_text())
    d4d5 = json.loads((DIR / "wp21_d4_d5_sweep.json").read_text())
    alln = json.loads((DIR / "wp21_all_n_results.json").read_text())
    bisp = json.loads((DIR / "wp21_bisparse_out.json").read_text())
    h6 = json.loads((DIR / "wp22_h6_check_out.json").read_text())

    # Assemble & 100% independently verify raw witness codes across d = 3, 4, 5, 6, 7!
    Y3_33 = [[3, 1, 6], [6, 3, 1], [1, 6, 3]]
    Y4_108 = [[6, 6, 0, 4], [4, 6, 1, 1], [6, 0, 4, 6], [0, 3, 1, 6]]
    Y5_367 = [[3, 6, 6, 0, 6], [1, 3, 6, 6, 0], [0, 1, 3, 6, 6], [1, 0, 1, 3, 6], [1, 1, 0, 1, 3]]
    Y6_Y3Y3 = alln["runs"]["d6"]["d6_Y3_oplus_Y3"]["Y"]
    Y6_1118 = bisp["d6_bisparse"]["d6_Y6_from_NL_d6_1118"]["Y"]
    Y7_G7 = bisp["d7_bisparse"]["d7_G=cyc_[2,0,0,0,1,6,0]_full"]["Y"]

    w_d3 = export_witness_via_cpp(Y3_33, secs=1.5)
    w_d4 = export_witness_via_cpp(Y4_108, secs=2.5)
    w_d5 = json.loads((DIR / "best_d5_deep_witness.json").read_text())["words"]
    w_d6_prod = export_witness_via_cpp(Y6_Y3Y3, secs=5.0)
    w_d6_prim = export_witness_via_cpp(Y6_1118, secs=8.0)
    w_d7_prim = export_witness_via_cpp(Y7_G7, secs=10.0)

    verified_witnesses = {}
    for label, n, Y, words in [
        ("d3_cyc_[3,1,6]_alpha33_OPT", 3, Y3_33, w_d3),
        ("d4_Y4_108_alpha108_OPT", 4, Y4_108, w_d4),
        ("d5_Y5_367_alpha366", 5, Y5_367, w_d5),
        ("d6_Y3_oplus_Y3_alpha1089", 6, Y6_Y3Y3, w_d6_prod),
        ("d6_Y6_1118_primitive", 6, Y6_1118, w_d6_prim),
        ("d7_bisparse_G7_primitive", 7, Y7_G7, w_d7_prim),
    ]:
        meta = verify_c7_full_independent(words, n, Y)
        print(f"  [VERIFIED] {label:30s}: M={meta['M']:4d} root={meta['root']:.6f} /th^{n}={meta['alpha_over_th7n']:.5f} conflicts=0 in_box={meta['all_in_Y_box']}", flush=True)
        verified_witnesses[label] = {
            **meta,
            "Y": Y,
            "words": words,
        }

    # Build clean unified matched scaling table (n = 2..10)
    best_by_n = {
        "n=2": {"family": "Y2_neg_[3,1]", "Y": [[3, 1], [6, 3]], "V": 25, "alpha": 10, "status": "OPTIMAL", "root": round(10 ** 0.5, 8), "alpha_over_th7n": round(10 / (THETA_C7 ** 2), 8)},
        "n=3": {"family": "d3_cyc_[3,1,6]", "Y": Y3_33, "V": 125, "alpha": 33, "status": "OPTIMAL", "root": round(33 ** (1 / 3), 8), "alpha_over_th7n": round(33 / (THETA_C7 ** 3), 8)},
        "n=4": {"family": "Y4_from_NL_d4_108", "Y": Y4_108, "V": 625, "alpha": 108, "status": "OPTIMAL", "root": round(108 ** 0.25, 8), "alpha_over_th7n": round(108 / (THETA_C7 ** 4), 8)},
        "n=5": {"family": "Y5_367_neg_[3,6,6,0,6]", "Y": Y5_367, "V": 3125, "alpha": 366, "ub_cpsat": 395, "status": "VERIFIED_LB", "root": round(366 ** 0.2, 8), "alpha_over_th7n": round(366 / (THETA_C7 ** 5), 8)},
        "n=6_block": {"family": "d6_Y5_oplus_3I1", "Y": bisp["d6_bisparse"]["d6_Y5_oplus_3I1"]["Y"], "V": 15625, "alpha_found": 1096, "alpha_exact_product": 1098, "root": round(1098 ** (1 / 6), 8), "alpha_over_th7n": round(1098 / (THETA_C7 ** 6), 8)},
        "n=6_prim": {"family": "d6_Y6_from_NL_d6_1118", "Y": Y6_1118, "V": 15625, "alpha": bisp["d6_bisparse"]["d6_Y6_from_NL_d6_1118"]["alpha"], "root": bisp["d6_bisparse"]["d6_Y6_from_NL_d6_1118"]["root"], "alpha_over_th7n": bisp["d6_bisparse"]["d6_Y6_from_NL_d6_1118"]["alpha_over_th7n"]},
        "n=7_block": {"family": "d7_Y2_oplus_Y5", "Y": alln["runs"]["d7"]["d7_Y2_oplus_Y5_r<=2"]["Y"], "V": 78125, "alpha_found": 3636, "alpha_exact_product": 3660, "root": round(3660 ** (1 / 7), 8), "alpha_over_th7n": round(3660 / (THETA_C7 ** 7), 8)},
        "n=7_prim": {"family": "d7_bisparse_G=cyc_[2,0,0,0,1,6,0]", "Y": Y7_G7, "V": 78125, "alpha": bisp["d7_bisparse"]["d7_G=cyc_[2,0,0,0,1,6,0]_full"]["alpha"], "root": bisp["d7_bisparse"]["d7_G=cyc_[2,0,0,0,1,6,0]_full"]["root"], "alpha_over_th7n": bisp["d7_bisparse"]["d7_G=cyc_[2,0,0,0,1,6,0]_full"]["alpha_over_th7n"]},
        "n=8_block": {"family": "d8_Y3_oplus_Y5 (r<=2 / fullbox product)", "V_r2": 123201, "alpha_r2_found": 11798, "alpha_subrank_L1le8": 11711, "alpha_exact_product": 33 * 366, "root_product": round((33 * 366) ** (1 / 8), 8), "alpha_over_th7n_product": round((33 * 366) / (THETA_C7 ** 8), 8)},
        "n=9_block": {"family": "d9_Y4_oplus_Y5 (L1<=9 subrank / fullbox product)", "V_L1le9": 543909, "alpha_L1le9_found": 37582, "alpha_exact_product": 108 * 366, "root_product": round((108 * 366) ** (1 / 9), 8), "alpha_over_th7n_product": round((108 * 366) / (THETA_C7 ** 9), 8)},
        "n=10_block": {"family": "d10_Y5_oplus_Y5 (L1<=8 / fullbox product)", "V_L1le8": 701945, "alpha_L1le8_found": 112496, "alpha_exact_product": 366 * 366, "root_product": round((366 * 366) ** (1 / 10), 8), "alpha_over_th7n_product": round((366 * 366) / (THETA_C7 ** 10), 8)},
    }

    receipts = {
        "schema": "stage36_track36_t2_receipts_v1",
        "author": "infdim-geometer (Chair 3, Track 36-T2)",
        "certified_corridor": {
            "lean4_pure_kernel_lb": LEAN_REC,
            "c23_d700_audited_lb": C23_REC,
            "lovasz_theta_c7_ub": round(THETA_C7, 16),
            "corridor_status": "UNCHANGED",
        },
        "wp21_summary_best_by_n": best_by_n,
        "wp21_record_tomography": tomo["record_tomography"],
        "wp21_d3_anatomy": tomo["d3_anatomy"],
        "wp21_d4_cpsat_suite": d4d5["d4_suite"],
        "wp21_d5_cpsat_suite": d4d5["d5_suite"],
        "wp21_all_n_d4_to_d10_dls": alln["runs"],
        "wp21_bisparse_family_d4_to_d7": {
            "d4": bisp["d4_bisparse"],
            "d5": bisp["d5_bisparse"],
            "d6": bisp["d6_bisparse"],
            "d7": bisp["d7_bisparse"],
        },
        "wp21_d5_Y367_ge367_cpsat_20s_status": "UNKNOWN (366 verified LB, 0 unblocked vertices in full C_7^5, CP-SAT UB=395)",
        "wp21_verified_raw_witnesses": verified_witnesses,
        "wp22_h6_bounded_analytic_check": h6,
        "assembly_elapsed_s": round(time.time() - t0, 3),
    }
    OUT_JSON.write_text(json.dumps(receipts, indent=2) + "\n")
    print(f"[DONE] Wrote {OUT_JSON} ({OUT_JSON.stat().st_size / 1024:.1f} KB) in {receipts['assembly_elapsed_s']}s.", flush=True)


if __name__ == "__main__":
    main()
