#!/usr/bin/env python3
"""Feed the top ADMM-identified active dual orbits (y > 1e-3, 483 orbits)
into CLARABEL (with clean single Ruiz-10 equilibration, row_scale=False, AND
a comparison with unit-row scaling) to get an exact 1e-8 certified upper bound
on theta'(C_7^4 \\ N[0]) and check whether it drops strictly below v^4 - 1 = 120.15219321!
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)
from script import BdCondModel, vartheta_cn

ADMM_PATH = os.path.join(BASE_DIR, "admm_d4_results.json")
OUT_PATH = os.path.join(BASE_DIR, "clarabel_483_results.json")


def main():
    with open(ADMM_PATH, "r", encoding="utf-8") as f:
        admm = json.load(f)
    cuts_1e3 = admm["d4"]["active_indices_1e3"]
    vd4 = vartheta_cn(7) ** 4
    vd4_m1 = vd4 - 1.0
    print(f"Loaded {len(cuts_1e3)} ADMM active orbits (y > 1e-3). Target v^4 - 1 = {vd4_m1:.8f}", flush=True)

    m4 = BdCondModel(7, 4)
    print(f"Built C_7^4 \\ N[0] in {m4.build_time_s}s", flush=True)
    m4._ensure_ne_triples()

    out = {"n_cuts": len(cuts_1e3), "vd4_minus_1": vd4_m1, "runs": {}}
    # Test 1: row_scale=False (Clarabel native Ruiz-10 equilibration only)
    for tag, rs, tol in [("cuts483_noscale", False, 1e-8), ("cuts483_rowscale", True, 1e-8)]:
        print(f"\n--- Running CLARABEL [{tag}, n_cuts={len(cuts_1e3)}, row_scale={rs}, tol={tol}] ---", flush=True)
        res = m4.build_and_solve(cuts_1e3, tol=tol, row_scale=rs, eq_max_iter=10, max_iter=200)
        ne_vals = res["ne_vals"]
        y_cuts = res["y_cuts"]
        rec = {
            "status": res["status"],
            "iterations": res["iterations"],
            "primal_val": res["primal_val"],
            "dual_val": res["dual_val"],
            "diff_vs_vd4_m1": res["primal_val"] - vd4_m1,
            "eq_res": res["eq_res"],
            "dual_res": res["dual_res"],
            "min_primal_eig": res["min_primal_eig"],
            "min_dual_eig": res["min_dual_eig"],
            "max_eval_diff": res["max_eval_diff"],
            "min_entry_all_9010": float(np.min(ne_vals)),
            "n_viol_lt_m1e6": int(np.sum(ne_vals < -1e-6)),
            "n_viol_lt_m1e5": int(np.sum(ne_vals < -1e-5)),
            "neg_mass_w": float(np.sum(m4.nonedge_counts * np.maximum(0.0, -ne_vals))),
            "y_max": float(np.max(y_cuts)) if len(y_cuts) else 0.0,
            "n_y_gt_1e2": int(np.sum(y_cuts > 1e-2)),
            "n_y_gt_1e3": int(np.sum(y_cuts > 1e-3)),
            "n_y_gt_1e4": int(np.sum(y_cuts > 1e-4)),
            "sum_y_w": float(np.sum(y_cuts * m4.nonedge_counts[cuts_1e3])),
            "solve_s": res["solve_s"],
            "total_s": res["total_s"],
        }
        out["runs"][tag] = rec
        print(
            f"  [{tag}] p={rec['primal_val']:.8f} d={rec['dual_val']:.8f} diff={rec['diff_vs_vd4_m1']:+.8f} "
            f"[{rec['status']} {rec['iterations']}it] eq={rec['eq_res']:.1e} dr={rec['dual_res']:.1e} "
            f"pe={rec['min_primal_eig']:.1e} de={rec['min_dual_eig']:.1e} "
            f"minNE={rec['min_entry_all_9010']:+.2e} viol1e-6={rec['n_viol_lt_m1e6']} "
            f"negM={rec['neg_mass_w']:.5f} y_max={rec['y_max']:.3e} y>1e-3={rec['n_y_gt_1e3']} "
            f"sumY={rec['sum_y_w']:.2f} ({rec['solve_s']:.1f}s)",
            flush=True,
        )
        with open(OUT_PATH, "w", encoding="utf-8") as f:
            json.dump(out, f, indent=2, allow_nan=False)
        # If first run is Solved cleanly and strictly < vd4_m1 or cleanly converged, stop after checking!
    print(f"Saved {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
