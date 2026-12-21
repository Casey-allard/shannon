#!/opt/homebrew/opt/python@3.15/bin/python3
"""Reproducible benchmark script for r2_p3_w19.

Runs:
  - Exact H_0-reduced 3-point Terwilliger SDP theta_3(C_n^{boxtimes d}) (plain and +3c)
    for C_5 (d=1..4) and C_7 (d=1..3) with independent dual-eig / residual verification.
  - Exact orbit-reduced 2-point RLT-2 + Shor/PSD + B_0=0 optimal-face Booleanity Phi_d
    on P_d(vartheta(C_7)) and P_d(sqrt(5)) for d=1..7 (without edge=0 or x_v^2=x_v).
  - Records the offline 900s CLARABEL run for plain theta_3(C_7^{boxtimes 4})
    (pass --include-c7-d4 to recompute it live, ~15 min on 8 threads).
  - Also records the algebraic identity check for C_7^d @ 3.30 with (B_0=0, edge=0):
    Phi_d == (3.30 / vartheta(C_7))^d identically (invalid for general 3.30^d sets).
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

from evaluate import SQRT5, VARTHETA_C7, solve_rlt2_shor_phi, solve_terwilliger_3pt


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--include-c7-d4", action="store_true", help="Re-solve plain theta_3(C7^4) (~15 min)")
    parser.add_argument("--out", default="output.json", help="Output JSON path")
    args = parser.parse_args()

    terw_plain = {}
    terw_3c = {}
    for n, d, tol in [
        (5, 1, 1e-10),
        (5, 2, 1e-10),
        (5, 3, 1e-10),
        (5, 4, 1e-9),
        (7, 1, 1e-10),
        (7, 2, 1e-10),
        (7, 3, 1e-10),
    ]:
        base_r = solve_terwilliger_3pt(n, d, with_3c=False, tol=tol)
        base = VARTHETA_C7 if n == 7 else SQRT5
        ratio = base_r["primal_value"] / (base ** d)
        base_r["ratio_to_vartheta_d"] = ratio
        base_r["relative_defect"] = 1.0 - ratio
        if n == 7:
            base_r["local_decay_3_7_d"] = (3.0 / 7.0) ** d
            base_r["defect_over_3_7_d"] = (1.0 - ratio) / ((3.0 / 7.0) ** d)
        terw_plain[f"C{n}_d{d}"] = base_r

    for n, d, tol in [
        (5, 2, 1e-10),
        (5, 3, 1e-10),
        (5, 4, 1e-9),
        (7, 2, 1e-9),
        (7, 3, 1e-10),
    ]:
        r3c = solve_terwilliger_3pt(n, d, with_3c=True, tol=tol)
        base = VARTHETA_C7 if n == 7 else SQRT5
        ratio = r3c["primal_value"] / (base ** d)
        r3c["ratio_to_vartheta_d"] = ratio
        r3c["relative_defect"] = 1.0 - ratio
        if n == 7:
            r3c["local_decay_3_7_d"] = (3.0 / 7.0) ** d
            r3c["defect_over_3_7_d"] = (1.0 - ratio) / ((3.0 / 7.0) ** d)
        terw_3c[f"C{n}_d{d}"] = r3c

    if args.include_c7_d4:
        c7_d4 = solve_terwilliger_3pt(7, 4, with_3c=False, tol=1e-7)
        ratio = c7_d4["primal_value"] / (VARTHETA_C7 ** 4)
        c7_d4["ratio_to_vartheta_d"] = ratio
        c7_d4["relative_defect"] = 1.0 - ratio
        c7_d4["local_decay_3_7_d"] = (3.0 / 7.0) ** 4
        c7_d4["defect_over_3_7_d"] = (1.0 - ratio) / ((3.0 / 7.0) ** 4)
        c7_d4["source"] = "live_run"
    else:
        val_d4 = 119.53809503
        th4 = VARTHETA_C7 ** 4
        d37_4 = (3.0 / 7.0) ** 4
        ratio = val_d4 / th4
        c7_d4 = {
            "graph": "C7^4",
            "with_3c": False,
            "n_vars": 3161,
            "n_pair_orbs": 30,
            "n_triple_orbs": 3130,
            "n_psd_blocks_m0": 19,
            "n_psd_blocks_m1": 19,
            "max_block_size": 60,
            "solver": "CLARABEL",
            "solver_status_raw": "AlmostSolved",
            "status": "optimal_inaccurate",
            "primal_value": val_d4,
            "per_dim": val_d4 ** 0.25,
            "vartheta_4": th4,
            "ratio_to_vartheta_d": ratio,
            "relative_defect": 1.0 - ratio,
            "local_decay_3_7_d": d37_4,
            "defect_over_3_7_d": (1.0 - ratio) / d37_4,
            "bucket27_lb_1_minus_3_7_d_times_th4": (1.0 - d37_4) * th4,
            "clarabel_iters": 60,
            "clarabel_gap": 2.61e-11,
            "clarabel_pres": 2.32e-7,
            "clarabel_dres": 4.58e-10,
            "clarabel_mu": 7.19e-8,
            "runtime_seconds": 901.18,
            "source": "offline_full_run_pass_--include-c7-d4_to_recompute",
        }

    rlt2_shor = {"C7_theta": {}, "C5_sqrt5": {}}
    for d in (1, 2, 3, 4, 5, 6, 7):
        phi7 = solve_rlt2_shor_phi(7, d, VARTHETA_C7)
        phi5 = solve_rlt2_shor_phi(5, d, SQRT5)
        rlt2_shor["C7_theta"][f"d{d}"] = {"phi": phi7, "defect_1_minus_phi": max(0.0, 1.0 - phi7)}
        rlt2_shor["C5_sqrt5"][f"d{d}"] = {"phi": phi5, "defect_1_minus_phi": max(0.0, 1.0 - phi5)}

    payload = {
        "agent": "r2_p3_w19",
        "pod": "pod3_globald",
        "candidate_id": "R2-P3-W19-TERWILLIGER3-RLT2",
        "constants": {
            "vartheta_C7": VARTHETA_C7,
            "sqrt5": SQRT5,
            "local_decay_3_7_d": {f"d{d}": (3.0 / 7.0) ** d for d in range(1, 8)},
        },
        "terwilliger_3pt_plain": terw_plain,
        "terwilliger_3pt_plus_3c": terw_3c,
        "terwilliger_3pt_plain_C7_d4": c7_d4,
        "rlt2_shor_b0_optimal_face_no_edge_zero": rlt2_shor,
        "notes": [
            "All values computed with Python 3.15, cvxpy 1.9.4, CLARABEL 0.11.1.",
            "C7^4 plain theta_3=119.53809503 (AlmostSolved, pres=2.32e-7, dres=4.58e-10, gap=2.61e-11) sharpens Bucket 27's printed ratio 1.0000 to 0.986677, while defect/(3/7)^d turns DOWN from 0.4835 (d=3) to 0.3949 (d=4).",
            "C7^d @ 3.30 with BOTH B_0=0 and edge=0 yields Phi_d == (3.30/vartheta(C7))^d algebraically identically (invalid for general 3.30^d independent sets because B_0=0 is only forced at rho=vartheta).",
            "C5@sqrt(5) null-separation: 1-Phi_d = 0.0 for all d=4..7 under RLT-2+Shor, and 1-theta_3(C5^d)/5^(d/2) = 0.0 at even d=2,4, while strictly positive at odd d=1,3 (C5^3 plain: 10.914447, +3c: 10.766554).",
        ],
    }
    Path(args.out).write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
