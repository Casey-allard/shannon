#!/usr/bin/env python3
"""t1_wick_c7_cube_k34_zoom.py — Precision zoom of C_7^{x3} SyncNPA_2^{comm} around k = 34.00..34.03 + thinning to k = 34.000.

Designed for remote `wick` execution (<= 4 threads, < 80 MB RAM, TMPDIR=/home/callard/shannon/scratch/move153_t1):
  1. Warm-starts exact Parseval-diagonal ADMM on C_7^{x3} (343v, 22,671 orbits, 424 card eqs, 80 lossless blocks) at k = 34.00.
  2. Sweeps k in {34.010, 34.015, 34.020, 34.025, 34.030} with exact cardinality projection and full 80-block audit (M2, B22, B211, Std).
  3. Hypergeometrically thins the highest strictly feasible k_hi -> exact integer k = 34.000 to verify deep interior margin on all 80 blocks.
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
from t1_wick_c7_cube_admm import admm_solve_c7_cube, prepare_parseval_ops
from t1_wick_c7_cube_sync2 import (
    build_c7_cube_midpoint,
    classical_c7_cube_I30,
    eval_m2_b22_b211,
    eval_std_c7_cube,
    exact_card_project,
    falling_fact,
)


def main():
    t0 = time.time()
    data = build_c7_cube_midpoint()
    ops = prepare_parseval_ops(data)
    y_30, _ = classical_c7_cube_I30(data)
    m_arr = data["m_arr"]

    ratios = np.array([1.0] + [falling_fact(34.0, m) / falling_fact(30.0, m) for m in range(1, 5)])
    y_cur, _ = admm_solve_c7_cube(
        data, ops, kv=34.0, enforce_card=True,
        y_init=np.maximum(y_30 * ratios[m_arr], 0.0),
        rho=5.0, max_iters=800, tol=1e-8, log_every=400,
    )
    y_cur, _ = exact_card_project(y_cur, data, 34.0)

    zoom = {}
    best_hi_y = y_cur.copy()
    best_hi_k = 34.0
    for kv in [34.01, 34.015, 34.02, 34.025, 34.03]:
        k_prev = float(data["N"] * y_cur[0])
        rt = np.array([1.0] + [falling_fact(kv, m) / falling_fact(k_prev, m) for m in range(1, 5)])
        y_s, inf = admm_solve_c7_cube(
            data, ops, kv=kv, enforce_card=True,
            y_init=np.maximum(y_cur * rt[m_arr], 0.0),
            rho=5.0, max_iters=1500, tol=2e-8, log_every=500,
        )
        y_p, cerr = exact_card_project(y_s, data, kv)
        ev3 = eval_m2_b22_b211(data, y_p, kv)
        ev_s = eval_std_c7_cube(data, y_p, kv)
        ev_all = {**ev3, "Std": ev_s}
        min_y = float(np.min(y_p))
        print(
            f">>> ZOOM k={kv:.3f}: it={inf['iters']}, pri={inf['pri_res']:.2e}, min_y={min_y:+.2e}, "
            f"card={cerr:.2e}, M2={ev_all['M2']['min_eig']:+.2e}(pos={ev_all['M2']['min_pos']:+.2e},"
            f"neg={ev_all['M2']['neg_1e11']}), Std_neg={ev_s['neg_1e11']}",
            flush=True,
        )
        zoom[f"k={kv:.3f}"] = {
            "k": kv, "iters": inf["iters"], "pri_res": inf["pri_res"],
            "min_y": min_y, "card_err": cerr, "evals": ev_all,
        }
        if ev_all["M2"]["neg_1e11"] == 0 and min_y >= -1e-11:
            y_cur = y_p.copy()
            best_hi_y = y_p.copy()
            best_hi_k = kv

    thin34 = None
    if best_hi_k > 34.001:
        rt = np.array([1.0] + [falling_fact(34.0, m) / falling_fact(best_hi_k, m) for m in range(1, 5)])
        y_sub = np.maximum(best_hi_y * rt[m_arr], 1e-12)
        y_sub, cerr = exact_card_project(y_sub, data, 34.0)
        ev3 = eval_m2_b22_b211(data, y_sub, 34.0)
        ev_s = eval_std_c7_cube(data, y_sub, 34.0)
        ev_all = {**ev3, "Std": ev_s}
        min_y = float(np.min(y_sub))
        print(
            f">>> THIN {best_hi_k:.3f} -> 34.000: min_y={min_y:+.2e}, card={cerr:.2e}, "
            f"M2={ev_all['M2']['min_eig']:+.2e}(pos={ev_all['M2']['min_pos']:+.2e},"
            f"neg={ev_all['M2']['neg_1e11']}), Std_neg={ev_s['neg_1e11']}, "
            f"B22_neg={ev3['B22']['neg_1e11']}, B211_neg={ev3['B211']['neg_1e11']}",
            flush=True,
        )
        thin34 = {"k_hi": best_hi_k, "k_lo": 34.0, "min_y": min_y, "card_err": cerr, "evals": ev_all}

    out_path = os.environ.get(
        "OUT_JSON",
        os.path.join(os.path.dirname(SCRIPT_DIR), "data", "t1_c7_cube_k34_zoom.json"),
    )
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(
            {"elapsed_s": time.time() - t0, "best_hi_k": best_hi_k, "zoom": zoom, "thin_to_34": thin34},
            f, indent=2,
        )
    print(f"ZOOM DONE -> {out_path} ({time.time() - t0:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
