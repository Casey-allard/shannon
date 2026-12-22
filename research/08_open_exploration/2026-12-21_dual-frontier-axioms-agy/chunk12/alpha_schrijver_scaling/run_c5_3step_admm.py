#!/usr/bin/env python3
"""Fast high-precision ADMM + DRS runner for C_5^4 3-step calibration controls.
Saves FULL raw primal Z_tilde and dual (W_e, Y_ne) orbit arrays + residual checks.
"""
from __future__ import annotations

import json
import os
import sys

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)
from solvers import solve_admm, solve_drs_feas, verify_dual_witness, verify_primal_witness
from sym_lib import ExactOrbitTransform, vartheta_cn

GOAL_A_C5_4 = {
    "c5_2200_0022": ((0, 0, 0, 0), (2, 2, 0, 0), (0, 0, 2, 2)),
    "c5_2222_0222": ((0, 0, 0, 0), (2, 2, 2, 2), (0, 2, 2, 2)),
    "c5_2220_0222": ((0, 0, 0, 0), (2, 2, 2, 0), (0, 2, 2, 2)),
}


def main():
    v5 = vartheta_cn(5)
    ref = v5 ** 4 - 3.0  # exact 22.0
    for tag, anc in GOAL_A_C5_4.items():
        trf = ExactOrbitTransform(5, anc, verbose=True)
        rt = solve_admm(
            trf,
            enforce_ne=False,
            max_iters=6000,
            rho=25.0,
            alpha=1.8,
            check_every=250,
            target_gap=1e-6,
            label=f"{tag}_theta",
            adaptive_rho=True,
            save_full_witness=True,
            target_ref=ref,
        )
        rp = solve_admm(
            trf,
            enforce_ne=True,
            max_iters=8000,
            rho=25.0,
            alpha=1.8,
            check_every=250,
            target_gap=1e-6,
            label=f"{tag}_thetap",
            adaptive_rho=True,
            save_full_witness=True,
            target_ref=ref,
        )
        dt = verify_dual_witness(trf, rt["witness_w_e"], rt["witness_y_ne_nonzero"])
        dp = verify_dual_witness(trf, rp["witness_w_e"], rp["witness_y_ne_nonzero"])
        pt = verify_primal_witness(trf, rt["witness_z_tilde_orbits"], enforce_ne=False)
        pp = verify_primal_witness(trf, rp["witness_z_tilde_orbits"], enforce_ne=True)
        rec = {
            "tag": tag,
            "n": 5,
            "d": 4,
            "k_step": 3,
            "anchors": [list(a) for a in anc],
            "v_d_minus_3": ref,
            "build": trf.build_stats,
            "theta": rt,
            "theta_prime": rp,
            "verified": {
                "theta_LB": pt["recomputed_LB"],
                "theta_UB": dt["recomputed_UB"],
                "thetap_LB": pp["recomputed_LB"],
                "thetap_UB": dp["recomputed_UB"],
                "rigorous_sch_gap_LB": max(0.0, pt["recomputed_LB"] - dp["recomputed_UB"]),
                "est_sch_gap": rt["final"]["p_val"] - rp["final"]["p_val"],
                "thetap_UB_minus_vd4_m3": dp["recomputed_UB"] - ref,
            },
        }
        p = os.path.join(BASE_DIR, f"ga_{tag}.json")
        with open(p, "w", encoding="utf-8") as f:
            json.dump(rec, f, allow_nan=False)
        v = rec["verified"]
        print(
            f"=== C5_4 {tag}: theta=[{v['theta_LB']:.7f}, {v['theta_UB']:.7f}] "
            f"theta'=[{v['thetap_LB']:.7f}, {v['thetap_UB']:.7f}] "
            f"rig_gap>={v['rigorous_sch_gap_LB']:.6f} est_gap={v['est_sch_gap']:.6f} "
            f"thetap_UB-22={v['thetap_UB_minus_vd4_m3']:+.6f} ===",
            flush=True,
        )


if __name__ == "__main__":
    main()
