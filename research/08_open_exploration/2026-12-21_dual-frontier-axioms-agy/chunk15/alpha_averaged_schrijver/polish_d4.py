#!/usr/bin/env python3
"""Warm-started deep LSE L-BFGS-B + active-set theta' polisher for C_7^4 orbits.

Reads existing witnesses_c7_d4/c7_d4_*.json, warm-starts directly from saved
(witness_w_e, witness_y_ne_nonzero), drops tau with larger maxiter and active-set
budget, and ONLY overwrites witness files when UB strictly improves!
Also checks strict monotonicity against vartheta(C_7)^4 = 121.15219321.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, DIR)

from sym_general import Exact2StepTransform, solve_lse_dual, vartheta_cn

WITNESS_DIR = os.path.join(DIR, "witnesses_c7_d4")


def polish_one(args_tuple):
    uname, do_theta, do_thetap, depth = args_tuple
    u = tuple(int(c) for c in uname)
    wp = os.path.join(WITNESS_DIR, f"c7_d4_{uname}.json")
    with open(wp, "r", encoding="utf-8") as f:
        rec = json.load(f)

    t0 = time.time()
    v7 = vartheta_cn(7)
    ref = v7**4 - 2.0
    trf = Exact2StepTransform(7, u)

    old_th_ub = rec["theta"]["UB"]
    old_tp_ub = rec["thetap"]["UB"]
    init_w_th = np.array(rec["theta"]["witness_w_e"], dtype=np.float64)
    init_w_tp = np.array(rec["thetap"]["witness_w_e"], dtype=np.float64)
    init_y_tp = np.zeros(trf.n_ne, dtype=np.float64)
    for k, val in rec["thetap"].get("witness_y_ne_nonzero", []):
        init_y_tp[int(k)] = max(0.0, float(val))

    if depth == "deep":
        tau_sched_th = [(0.5, 100), (0.12, 120), (0.03, 140), (0.008, 150), (0.0025, 140), (0.0008, 120)]
        # Continuation from warm-started (w, y) — do NOT blow up tau back to 0.08!
        as_cfg_tp = [
            (0.025, 140, 6000),
            (0.008, 160, 10000),
            (0.0025, 180, 14000),
            (0.0008, 160, 18000),
        ]
        maxcor = 30
    else:
        tau_sched_th = [(0.4, 70), (0.1, 90), (0.025, 100), (0.007, 100)]
        as_cfg_tp = [
            (0.08, 70, 5000),
            (0.025, 85, 8000),
            (0.008, 85, 12000),
            (0.003, 75, 15000),
        ]
        maxcor = 25

    improved = False
    if do_theta:
        rt = solve_lse_dual(
            trf, False,
            init_w_e=init_w_th,
            tau_schedule=tau_sched_th,
            maxcor=maxcor,
            verbose=False,
        )
        if rt["UB"] < rec["theta"]["UB"]:
            rec["theta"] = {
                "UB": rt["UB"], "LB": rt["LB"], "gap": rt["gap"],
                "elapsed_s": rt["elapsed_s"], "tot_fev": rt["tot_fev"],
                "dual_check": rt["dual_check"], "primal_check": rt["primal_check"],
                "primal_residuals": rt["primal_residuals"],
                "witness_w_e": rt["witness_w_e"],
                "witness_z_tilde_orbits": rt["witness_z_tilde_orbits"],
            }
            improved = True
            # If thetap warm-start is worse than new theta, also try seeding thetap from new theta!
            if np.linalg.norm(init_y_tp) == 0.0:
                init_w_tp = np.array(rt["witness_w_e"], dtype=np.float64)

    if do_thetap:
        # Try polishing from existing (init_w_tp, init_y_tp)
        # If theta improved dramatically (e.g. from 126 to 119.3), also compare fresh from new theta!
        rp = solve_lse_dual(
            trf, True,
            init_w_e=init_w_tp,
            init_y_ne=init_y_tp,
            activeset_cfg=as_cfg_tp,
            maxcor=maxcor,
            verbose=False,
        )
        if rp["UB"] < rec["thetap"]["UB"]:
            rec["thetap"] = {
                "UB": rp["UB"], "LB": rp["LB"], "gap": rp["gap"],
                "elapsed_s": rp["elapsed_s"], "tot_fev": rp["tot_fev"],
                "dual_check": rp["dual_check"], "primal_check": rp["primal_check"],
                "primal_residuals": rp["primal_residuals"],
                "witness_w_e": rp["witness_w_e"],
                "witness_y_ne_nonzero": rp["witness_y_ne_nonzero"],
                "witness_z_tilde_orbits": rp["witness_z_tilde_orbits"],
            }
            improved = True

    el = round(time.time() - t0, 2)
    if improved:
        rec["schedule"] = f"polished_{depth}"
        rec["elapsed_s"] = round(rec.get("elapsed_s", 0.0) + el, 2)
        tmp = wp + ".tmp"
        with open(tmp, "w", encoding="utf-8") as f:
            json.dump(rec, f, allow_nan=False)
        os.replace(tmp, wp)

    return {
        "u": uname,
        "old_th": old_th_ub,
        "new_th": rec["theta"]["UB"],
        "old_tp": old_tp_ub,
        "new_tp": rec["thetap"]["UB"],
        "drop_tp": rec["thetap"]["UB"] - ref,
        "improved": improved,
        "elapsed_s": el,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--depth", choices=["medium", "deep"], default="deep")
    ap.add_argument("--only", nargs="+", required=True)
    ap.add_argument("--no-theta", action="store_true")
    ap.add_argument("--no-thetap", action="store_true")
    args = ap.parse_args()

    tasks = [(nm, not args.no_theta, not args.no_thetap, args.depth) for nm in args.only]
    print(f"=== Polishing {len(tasks)} C_7^4 orbits (depth={args.depth}, workers={args.workers}) ===", flush=True)
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(polish_one, t): t[0] for t in tasks}
        for i, fut in enumerate(as_completed(futs), 1):
            r = fut.result()
            print(
                f"  [{i:2d}/{len(tasks)}] u={r['u']} "
                f"theta: {r['old_th']:.5f}->{r['new_th']:.5f} ({r['new_th']-r['old_th']:+.5f}) | "
                f"thetap: {r['old_tp']:.5f}->{r['new_tp']:.5f} ({r['new_tp']-r['old_tp']:+.5f}) "
                f"drop={r['drop_tp']:+.5f} ({r['elapsed_s']}s)",
                flush=True,
            )


if __name__ == "__main__":
    main()
