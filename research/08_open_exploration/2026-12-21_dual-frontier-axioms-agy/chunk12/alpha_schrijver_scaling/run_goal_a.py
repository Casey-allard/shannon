#!/usr/bin/env python3
"""Goal A runner: 3-step Lovasz theta and Schrijver theta' on C_7^4 and C_5^4.

Saves per-anchor strict RFC 8259 JSON files with FULL raw primal Z_tilde orbit
arrays and FULL raw dual (W_e, Y_ne) arrays + individual residual components.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)
from solvers import solve_admm, solve_clarabel, solve_drs_feas, verify_dual_witness, verify_primal_witness
from sym_lib import ExactOrbitTransform, vartheta_cn

GOAL_A_C7_4 = {
    "2222_5555": ((0, 0, 0, 0), (2, 2, 2, 2), (5, 5, 5, 5)),
    "0002_0005": ((0, 0, 0, 0), (0, 0, 0, 2), (0, 0, 0, 5)),
    "0022_0055": ((0, 0, 0, 0), (0, 0, 2, 2), (0, 0, 5, 5)),
    "0222_0555": ((0, 0, 0, 0), (0, 2, 2, 2), (0, 5, 5, 5)),
}

GOAL_A_C5_4 = {
    "c5_2200_0022": ((0, 0, 0, 0), (2, 2, 0, 0), (0, 0, 2, 2)),
    "c5_2222_0222": ((0, 0, 0, 0), (2, 2, 2, 2), (0, 2, 2, 2)),
    "c5_2220_0222": ((0, 0, 0, 0), (2, 2, 2, 0), (0, 2, 2, 2)),
}


def run_c5_controls(out_dir: str) -> dict:
    v5 = vartheta_cn(5)
    ref = v5 ** 4 - 3.0
    out = {}
    for tag, anc in GOAL_A_C5_4.items():
        trf = ExactOrbitTransform(5, anc, verbose=True)
        rt = solve_clarabel(trf, enforce_ne=False, label=f"{tag}_theta")
        rp = solve_clarabel(trf, enforce_ne=True, label=f"{tag}_thetap")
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
                "sch_gap_est": rt["val_raw"] - rp["val_raw"],
                "thetap_minus_vd4_m3": rp["val_raw"] - ref,
            },
        }
        p = os.path.join(out_dir, f"ga_{tag}.json")
        with open(p, "w", encoding="utf-8") as f:
            json.dump(rec, f, allow_nan=False)
        out[tag] = rec["verified"]
        print(
            f"=== C5_4 {tag}: theta=[{pt['recomputed_LB']:.7f}, {dt['recomputed_UB']:.7f}] "
            f"theta'=[{pp['recomputed_LB']:.7f}, {dp['recomputed_UB']:.7f}] "
            f"gap={rt['val_raw']-rp['val_raw']:.6f} ref={ref:.6f} ===",
            flush=True,
        )
    return out


def run_c7_anchor(tag: str, iters_theta: int, iters_sch: int, rho_theta: float, rho_sch: float, out_dir: str) -> dict:
    anc = GOAL_A_C7_4[tag]
    v7 = vartheta_cn(7)
    ref = v7 ** 4 - 3.0
    trf = ExactOrbitTransform(7, anc, verbose=True)
    rt = solve_admm(
        trf,
        enforce_ne=False,
        max_iters=iters_theta,
        rho=rho_theta,
        alpha=1.8,
        check_every=500,
        target_gap=1e-5,
        label=f"C7_4_3step_{tag}_theta",
        adaptive_rho=True,
        save_full_witness=True,
        target_ref=ref,
    )
    rp = solve_admm(
        trf,
        enforce_ne=True,
        max_iters=iters_sch,
        rho=rho_sch,
        alpha=1.8,
        check_every=500,
        target_gap=1e-5,
        label=f"C7_4_3step_{tag}_thetap",
        adaptive_rho=True,
        save_full_witness=True,
        target_ref=ref,
    )
    dt = verify_dual_witness(trf, rt["witness_w_e"], rt["witness_y_ne_nonzero"])
    dp = verify_dual_witness(trf, rp["witness_w_e"], rp["witness_y_ne_nonzero"])
    pt = verify_primal_witness(trf, rt["witness_z_tilde_orbits"], enforce_ne=False)
    pp = verify_primal_witness(trf, rp["witness_z_tilde_orbits"], enforce_ne=True)
    # Run DRS primal refinement if ADMM gap > 1e-3 (optional fast tightening)
    summary = {
        "tag": tag,
        "anchors": [list(a) for a in anc],
        "v_d_minus_3": ref,
        "theta_LB": pt["recomputed_LB"],
        "theta_UB": dt["recomputed_UB"],
        "thetap_LB": pp["recomputed_LB"],
        "thetap_UB": dp["recomputed_UB"],
        "theta_p_val": rt["final"]["p_val"],
        "thetap_p_val": rp["final"]["p_val"],
        "rigorous_sch_gap_LB": max(0.0, pt["recomputed_LB"] - dp["recomputed_UB"]),
        "est_sch_gap": rt["final"]["p_val"] - rp["final"]["p_val"],
        "theta_UB_minus_vd4_m3": dt["recomputed_UB"] - ref,
        "thetap_UB_minus_vd4_m3": dp["recomputed_UB"] - ref,
    }
    rec = {
        "tag": tag,
        "n": 7,
        "d": 4,
        "k_step": 3,
        "anchors": [list(a) for a in anc],
        "v_d_minus_3": ref,
        "build": trf.build_stats,
        "theta": rt,
        "theta_prime": rp,
        "verified": {
            "dual_theta": dt,
            "dual_thetap": dp,
            "primal_theta": pt,
            "primal_thetap": pp,
        },
        "summary": summary,
    }
    p = os.path.join(out_dir, f"ga_c7_{tag}.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(rec, f, allow_nan=False)
    print(
        f"=== SAVED {p} | theta=[{summary['theta_LB']:.6f}, {summary['theta_UB']:.6f}] "
        f"theta'=[{summary['thetap_LB']:.6f}, {summary['thetap_UB']:.6f}] "
        f"rig_gap>={summary['rigorous_sch_gap_LB']:.6f} drop<={summary['thetap_UB_minus_vd4_m3']:+.6f} ===",
        flush=True,
    )
    return summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["c5", "c7", "drs"], required=True)
    ap.add_argument("--tag", type=str, default="")
    ap.add_argument("--iters_theta", type=int, default=6000)
    ap.add_argument("--iters_sch", type=int, default=8000)
    ap.add_argument("--rho_theta", type=float, default=120.0)
    ap.add_argument("--rho_sch", type=float, default=150.0)
    ap.add_argument("--target", type=float, default=0.0)
    ap.add_argument("--enforce_ne", action="store_true")
    ap.add_argument("--max_iters", type=int, default=4000)
    args = ap.parse_args()
    if args.mode == "c5":
        run_c5_controls(BASE_DIR)
    elif args.mode == "c7":
        run_c7_anchor(args.tag, args.iters_theta, args.iters_sch, args.rho_theta, args.rho_sch, BASE_DIR)
    elif args.mode == "drs":
        anc = GOAL_A_C7_4[args.tag]
        trf = ExactOrbitTransform(7, anc, verbose=True)
        res = solve_drs_feas(
            trf,
            target_sum=args.target,
            enforce_ne=args.enforce_ne,
            max_iters=args.max_iters,
            check_every=250,
            tol=1e-8,
            label=f"DRS_{args.tag}_{'thetap' if args.enforce_ne else 'theta'}",
            save_full_witness=True,
        )
        kind = "thetap" if args.enforce_ne else "theta"
        p = os.path.join(BASE_DIR, f"ga_c7_{args.tag}_drs_{kind}.json")
        with open(p, "w", encoding="utf-8") as f:
            json.dump(res, f, allow_nan=False)
        print(f"SAVED {p} LB={res['best_rigorous_LB']:.7f} dist={res['best_dist']:.3e}", flush=True)


if __name__ == "__main__":
    main()
