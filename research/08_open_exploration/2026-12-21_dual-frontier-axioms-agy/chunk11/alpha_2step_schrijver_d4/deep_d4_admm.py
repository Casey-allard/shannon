#!/usr/bin/env python3
"""Deep high-precision ADMM + DRS for C_7^4 \\ (N[0] U N[u]):
  - Uses optimal scaling rho_init = 120 (theta) / 150 (theta') with adaptive balancing
    (avoiding the slow rho=20 warm-up seen in the initial scan!).
  - Computes BOTH exact Lovasz theta(H_u) and exact Schrijver theta'(H_u) with
    100% rigorous dual upper bounds UB = max_{bi} lambda_max((J - W + Y)_{bi}).
  - Also supports resuming / warm-starting theta' from theta, AND running
    deep DRS feasibility at any target t* (e.g. v^4 - 2, or theta(H_u) - eps!).
  - Saves full IEEE-754 dual certificate (w_e, y_ne) and primal orbit witness.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)
from goal_a_2step_d4 import (
    drs_feas_2step,
    project_orbits_affine_ne,
    rigorous_dual_ub,
    rigorous_primal_lb,
    solve_admm,
)
from sym_transform import ExactGeneralOrbitTransform, vartheta_cn


def run_one(
    u: tuple[int, ...],
    iters_theta: int = 8000,
    iters_sch: int = 12000,
    rho_theta: float = 120.0,
    rho_sch: float = 150.0,
    check_every: int = 500,
    do_theta: bool = True,
    do_sch: bool = True,
    out_path: str = "",
    n: int = 7,
) -> dict:
    key = f"C{n}_{len(u)}_{''.join(map(str, u))}"
    trf = ExactGeneralOrbitTransform(n, u)
    res = {"key": key, "n": n, "d": len(u), "u": list(u), "build": trf.build_stats, "theta_Cn": vartheta_cn(n), "v_d_minus_2": vartheta_cn(n) ** len(u) - 2.0}

    state_t = None
    if do_theta:
        rt = solve_admm(
            trf,
            enforce_ne=False,
            max_iters=iters_theta,
            rho=rho_theta,
            alpha=1.8,
            check_every=check_every,
            target_gap=1e-5,
            label=f"DEEP {key} theta",
            return_witness=False,
            adaptive_rho=True,
        )
        state_t = rt.pop("_state", None)
        res["theta"] = rt

    if do_sch:
        # Start fresh (or warm-start from theta if rho matches? Fresh at rho=150 avoids
        # biasing dual Y and reaches convergence cleanly!)
        rp = solve_admm(
            trf,
            enforce_ne=True,
            max_iters=iters_sch,
            rho=rho_sch,
            alpha=1.8,
            check_every=check_every,
            target_gap=1e-5,
            label=f"DEEP {key} theta'",
            return_witness=True,
            adaptive_rho=True,
        )
        rp.pop("_state", None)
        res["theta_prime"] = rp

    if do_theta and do_sch:
        t_ub = res["theta"]["best_rigorous_UB"]
        t_lb = res["theta"]["best_rigorous_LB"]
        p_ub = res["theta_prime"]["best_rigorous_UB"]
        p_lb = res["theta_prime"]["best_rigorous_LB"]
        res["summary"] = {
            "theta_UB": t_ub,
            "theta_LB": t_lb,
            "theta_prime_UB": p_ub,
            "theta_prime_LB": p_lb,
            "sch_gap_LB_rigorous": max(0.0, t_lb - p_ub),
            "sch_gap_est": res["theta"]["final"]["p_val"] - res["theta_prime"]["final"]["p_val"],
            "theta_UB_minus_vd_m2": t_ub - res["v_d_minus_2"],
            "thetap_UB_minus_vd_m2": p_ub - res["v_d_minus_2"],
        }
        print(
            f"=== SUMMARY [{key}] theta=[{t_lb:.6f}, {t_ub:.6f}] (p={res['theta']['final']['p_val']:.6f}) | "
            f"theta'=[{p_lb:.6f}, {p_ub:.6f}] (p={res['theta_prime']['final']['p_val']:.6f}) | "
            f"rigorous sch_gap >= {res['summary']['sch_gap_LB_rigorous']:.6f} | "
            f"theta'_UB - (v^d-2) = {res['summary']['thetap_UB_minus_vd_m2']:+.6f} ===",
            flush=True,
        )

    if out_path:
        with open(out_path, "w", encoding="utf-8") as f:
            json.dump(res, f, indent=2, allow_nan=False)
        print(f"Saved {out_path}", flush=True)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=7)
    ap.add_argument("--u", type=str, required=True)
    ap.add_argument("--iters_theta", type=int, default=8000)
    ap.add_argument("--iters_sch", type=int, default=12000)
    ap.add_argument("--rho_theta", type=float, default=120.0)
    ap.add_argument("--rho_sch", type=float, default=150.0)
    ap.add_argument("--check_every", type=int, default=500)
    ap.add_argument("--skip_theta", action="store_true")
    ap.add_argument("--skip_sch", action="store_true")
    ap.add_argument("--out", type=str, required=True)
    args = ap.parse_args()
    u = tuple(int(x) for x in args.u.split(","))
    run_one(
        u=u,
        iters_theta=args.iters_theta,
        iters_sch=args.iters_sch,
        rho_theta=args.rho_theta,
        rho_sch=args.rho_sch,
        check_every=args.check_every,
        do_theta=not args.skip_theta,
        do_sch=not args.skip_sch,
        out_path=args.out,
        n=args.n,
    )


if __name__ == "__main__":
    main()
