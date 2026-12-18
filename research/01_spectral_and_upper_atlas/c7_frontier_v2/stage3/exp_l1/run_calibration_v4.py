"""
run_calibration_v4.py — Stage 3 Exp L1 Calibration with Surgical Sub-Melting Gyroscopic Glide + 7-Well Optical Snap.
"""

import json
from pathlib import Path
import numpy as np

from exp_l1_engine import (
    ExpL1Engine,
    Logger,
    PERIOD,
    save_witness,
    search_best_cyclic_seed,
)

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1")
SEEDS_DIR = OUT_DIR / "seeds"


def main():
    logger = Logger(OUT_DIR / "progress.log")
    logger.log("==================================================================")
    logger.log("EXP L1 v4 — SURGICAL SUB-MELTING GYRO + OPTICAL-LATTICE CALIBRATION")
    logger.log("==================================================================")
    engine = ExpL1Engine(n_threads=6, logger=logger)
    audit = engine.run_physics_audit()
    summary = {"audit": audit, "calibrations": {}}

    # 1. d=3, N=33 from UNPINNED RANDOM start (Wall-4 escape + 7-well optical snap!)
    logger.log("--- Calib 1: d=3, N=33 from RANDOM uniform start (vs pure L-BFGS Wall-4 baseline) ---")
    rng = np.random.default_rng(3301)
    x_rand33 = rng.uniform(0.0, PERIOD, size=(33, 3))
    x_d33, r_d33, _ = engine.lbfgs_quench(x_rand33, s_target=1.01, alpha_pow=8.0, p_pow=2.0, max_outer=6, lbfgs_iter=150)
    sn_d33 = engine.quantization_snap(x_d33, n_restarts=32, rng_seed=33)
    logger.log(f"[Wall4 L-BFGS baseline d=3 N=33] r_min={r_d33:.6f}, edges={sn_d33['snap_edges']}->{sn_d33['final_edges']}")

    res33 = engine.run_ls_gyro_compression(
        x_rand33, s_start=0.80, s_final=1.01, n_epochs=24, macros_per_epoch=8,
        micro_steps=80, dt=0.015, gamma_B=1.25, v_hot=0.45, v_cold=0.04,
        alpha_pow=6.0, rng_seed=3301, tag="d3_N33_LS", snap_thresh=0.87, log_every=6,
    )
    # Now surgical sub-melting gyro + optical snap from best_x!
    res33s = engine.run_surgical_gyro_unwinding(
        res33["best_x"], s_final=1.005, n_rounds=30, burst_steps=100, dt=0.014,
        gamma_B=1.35, v_core=0.14, v_bulk=0.015, rng_seed=3302, tag="d3_N33_Surg", log_every=6,
    )
    e33 = min(res33["best_snap"]["final_edges"], res33s["best_snap"]["final_edges"])
    r33 = max(res33["best_rmin"], res33s["best_rmin"])
    logger.log(f"[CALIB d=3 N=33 RAND] best_rmin={r33:.6f} | discrete_edges={e33} | final_hol={res33s['final_holonomy']}")
    summary["calibrations"]["d3_N33_random"] = {
        "baseline_rmin": r_d33, "baseline_edges": sn_d33["final_edges"],
        "best_rmin": r33, "discrete_edges": e33, "final_holonomy": res33s["final_holonomy"],
    }
    if e33 == 0:
        best_v = res33s["best_snap"]["verts"] if res33s["best_snap"]["final_edges"] == 0 else res33["best_snap"]["verts"]
        save_witness(OUT_DIR / "calib_d3_N33.json", best_v, {"source": "d3_N33_random_surg"})

    # 2. d=4, N=108 from cyclic seed (r_min=0.972222 -> Stage A + Surgical Gyro + Optical Snap)
    logger.log("--- Calib 2: d=4, N=108 from cyclic seed (r_min=0.972222) ---")
    x_c108, k108, r_c108 = search_best_cyclic_seed(engine, 108, 4, n_trials=6000, rng_seed=108)
    x_am108, r_am108, _ = engine.run_stage_a_aubry_mather(x_c108, s_target=1.01, alpha_pow=8.0, p_pow=4.0, M=16, max_outer=3, lbfgs_iter=70, rng_seed=108)
    x_sh108, r_sh108, det108 = engine.run_stage_a_euler_shears(x_am108, s_target=1.01, alpha_pow=8.0, p_pow=4.0, n_sweeps=2, max_K=14, max_outer=2, lbfgs_iter=60, rng_seed=108)
    logger.log(f"[d=4 N=108 StageA] cyc={r_c108:.6f} -> AM={r_am108:.6f} -> Euler={r_sh108:.6f} (det_err={det108:.2e})")
    res108 = engine.run_surgical_gyro_unwinding(
        x_sh108, s_final=1.005, n_rounds=30, burst_steps=100, dt=0.012,
        gamma_B=1.4, v_core=0.08, v_bulk=0.005, rng_seed=10801, tag="d4_N108_Surg", log_every=6,
    )
    e108 = res108["best_snap"]["final_edges"]
    logger.log(f"[CALIB d=4 N=108] best_rmin={res108['best_rmin']:.6f} | discrete_edges={e108} | final_hol={res108['final_holonomy']}")
    summary["calibrations"]["d4_N108"] = {
        "best_rmin": res108["best_rmin"], "discrete_edges": e108, "final_holonomy": res108["final_holonomy"],
    }
    if e108 == 0:
        save_witness(OUT_DIR / "calib_d4_N108.json", res108["best_snap"]["verts"], {"source": "d4_N108_surg"})

    # 3. d=5, N=367 from algebra-complexity's S1_cyclic_d5_N367.npz
    logger.log("--- Calib 3: d=5, N=367 from S1_cyclic_d5_N367.npz (r_min=0.944142) ---")
    d367 = np.load(SEEDS_DIR / "S1_cyclic_d5_N367.npz")
    x367 = np.ascontiguousarray(d367["X"], dtype=np.float64)
    x_am367, r_am367, _ = engine.run_stage_a_aubry_mather(x367, s_target=1.01, alpha_pow=8.0, p_pow=4.0, M=24, max_outer=3, lbfgs_iter=70, rng_seed=367)
    x_sh367, r_sh367, det367 = engine.run_stage_a_euler_shears(x_am367, s_target=1.01, alpha_pow=8.0, p_pow=4.0, n_sweeps=2, max_K=16, max_outer=2, lbfgs_iter=60, rng_seed=367)
    logger.log(f"[d=5 N=367 StageA] S1={float(d367['r_min']):.6f} -> AM={r_am367:.6f} -> Euler={r_sh367:.6f} (det_err={det367:.2e})")
    res367 = engine.run_surgical_gyro_unwinding(
        x_sh367, s_final=1.004, n_rounds=30, burst_steps=100, dt=0.012,
        gamma_B=1.4, v_core=0.065, v_bulk=0.004, rng_seed=36701, tag="d5_N367_Surg", log_every=6,
    )
    e367 = res367["best_snap"]["final_edges"]
    logger.log(f"[CALIB d=5 N=367] best_rmin={res367['best_rmin']:.6f} | discrete_edges={e367} | final_hol={res367['final_holonomy']}")
    summary["calibrations"]["d5_N367"] = {
        "best_rmin": res367["best_rmin"], "discrete_edges": e367, "final_holonomy": res367["final_holonomy"],
    }
    if e367 == 0:
        save_witness(OUT_DIR / "calib_d5_N367.json", res367["best_snap"]["verts"], {"source": "d5_N367_surg"})

    # 4. d=6, N=1109 from S1_cyclic_d6_N1109.npz (r_min=0.978359!)
    logger.log("--- Calib 4: d=6, N=1109 from S1_cyclic_d6_N1109.npz (r_min=0.978359) ---")
    d1109 = np.load(SEEDS_DIR / "S1_cyclic_d6_N1109.npz")
    x1109 = np.ascontiguousarray(d1109["X"], dtype=np.float64)
    x_am1109, r_am1109, _ = engine.run_stage_a_aubry_mather(x1109, s_target=1.01, alpha_pow=8.0, p_pow=4.0, M=20, max_outer=2, lbfgs_iter=50, rng_seed=1109)
    x_sh1109, r_sh1109, det1109 = engine.run_stage_a_euler_shears(x_am1109, s_target=1.01, alpha_pow=8.0, p_pow=4.0, n_sweeps=1, max_K=16, max_outer=2, lbfgs_iter=45, rng_seed=1109)
    logger.log(f"[d=6 N=1109 StageA] S1={float(d1109['r_min']):.6f} -> AM={r_am1109:.6f} -> Euler={r_sh1109:.6f} (det_err={det1109:.2e})")
    res1109 = engine.run_surgical_gyro_unwinding(
        x_sh1109, s_final=1.004, n_rounds=16, burst_steps=80, dt=0.012,
        gamma_B=1.4, v_core=0.055, v_bulk=0.003, rng_seed=110901, tag="d6_N1109_Surg", log_every=4,
    )
    e1109 = res1109["best_snap"]["final_edges"]
    logger.log(f"[CALIB d=6 N=1109] best_rmin={res1109['best_rmin']:.6f} | discrete_edges={e1109} | final_hol={res1109['final_holonomy']}")
    summary["calibrations"]["d6_N1109"] = {
        "best_rmin": res1109["best_rmin"], "discrete_edges": e1109, "final_holonomy": res1109["final_holonomy"],
    }
    if e1109 == 0:
        save_witness(OUT_DIR / "calib_d6_N1109.json", res1109["best_snap"]["verts"], {"source": "d6_N1109_surg"})

    with open(OUT_DIR / "calibration_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    logger.log("=== CALIBRATION v4 COMPLETE ===")


if __name__ == "__main__":
    main()
