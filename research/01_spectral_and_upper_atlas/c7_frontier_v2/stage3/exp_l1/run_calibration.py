"""
run_calibration.py — Stage 3 Exp L1 Calibration, Wall-4 A/B Escape Test & Physics Audit (v3).

Verifies:
  1. Exact machine-precision conservation: det(J) == 1, dH/dt == 0 (Boris-Verlet), gyro_dK == 0, analytic grads.
  2. Direct A/B Wall-4 test on d=3 (N=33) from UNPINNED RANDOM UNIFORM start:
     - Dissipative L-BFGS alone (Wall 4 baseline) -> expected to freeze at <= 0.8750 ((1,4) glass!)
     - LS-Gyro (Quarter-Turn Gyroscopic Fluid + Inherent-Structure Probing + Free Snap) -> breaks 0.8750 -> exact 0-edge!
  3. Calibration on d=4 (N=108) and d=5 (N=367 from S1 seed).
"""

import json
from pathlib import Path
import numpy as np

from exp_l1_engine import (
    ExpL1Engine,
    Logger,
    PERIOD,
    cyclic_lattice,
    save_witness,
    search_best_cyclic_seed,
)

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1")


def main():
    logger = Logger(OUT_DIR / "progress.log")
    logger.log("==================================================================")
    logger.log("EXP L1 v3 — CALIBRATION, WALL-4 A/B ESCAPE & CONSERVATION AUDIT")
    logger.log("==================================================================")
    engine = ExpL1Engine(n_threads=6, logger=logger)

    # 1. Exact Physics & Conservation Audit
    audit = engine.run_physics_audit()
    summary = {"audit": audit, "calibrations": {}}

    # 2. A/B Wall-4 Escape Test: d=3, N=33 from UNPINNED RANDOM UNIFORM start!
    logger.log("--- Calibration 1 (Wall-4 A/B Test): d=3, N=33 from UNPINNED RANDOM UNIFORM start ---")
    rng = np.random.default_rng(3301)
    x_rand33 = rng.uniform(0.0, PERIOD, size=(33, 3))

    # Baseline A: Pure dissipative L-BFGS (Wall 4)
    x_diss33, r_diss33, _ = engine.lbfgs_quench(x_rand33, s_target=1.01, alpha_pow=8.0, p_pow=2.0, max_outer=6, lbfgs_iter=150)
    _, p_d33 = engine.build_neighbors(x_diss33, cutoff=1.10)
    hol_d33 = engine.detect_holonomy(x_diss33, p_d33, s_band=min(1.03, r_diss33 + 0.04), s_test=1.0, gamma_B=1.0)
    sn_d33 = engine.quantization_snap(x_diss33, pairs=p_d33, n_restarts=32, rng_seed=33)
    logger.log(
        f"[BASELINE Dissipative L-BFGS d=3 N=33] r_min={r_diss33:.6f} | "
        f"hol=({hol_d33['worst_w']},{hol_d33['worst_m']})->{hol_d33['worst_rhol']:.4f}[{hol_d33['n_cycles']}c] | "
        f"snap={sn_d33['snap_edges']}->{sn_d33['final_edges']}"
    )

    # Treatment B: LS-Gyro Quarter-Turn Conservative Gyroscopic Fluid + Inherent-Structure Probing
    res33 = engine.run_ls_gyro_compression(
        x_rand33, s_start=0.80, s_final=1.01, n_epochs=32, macros_per_epoch=10,
        micro_steps=80, dt=0.015, gamma_B=1.25, v_hot=0.45, v_cold=0.04,
        alpha_pow=6.0, rng_seed=3301, tag="d3_N33_rand", snap_thresh=0.88, log_every=4,
    )
    e33 = res33["best_snap"]["final_edges"]
    logger.log(
        f"[LS-GYRO d=3 N=33 RAND] best_rmin={res33['best_rmin']:.6f} | "
        f"discrete_edges={e33} | final_hol={res33['final_holonomy']}"
    )
    summary["calibrations"]["d3_N33_random"] = {
        "baseline_dissipative_rmin": r_diss33,
        "baseline_dissipative_edges": sn_d33["final_edges"],
        "ls_gyro_rmin": res33["best_rmin"],
        "ls_gyro_edges": e33,
        "escaped_7_8_glass": bool(res33["best_rmin"] > 0.88),
        "verified_zero_edge": bool(e33 == 0),
    }
    if e33 == 0:
        save_witness(OUT_DIR / "calib_d3_N33.json", res33["best_snap"]["verts"], {"source": "random_ls_gyro_escape"})

    # 3. Calibration 2: d=4, N=108 from BOTH perturbed (<0.875) AND cyclic
    logger.log("--- Calibration 2: d=4, N=108 (perturbed <0.875 + cyclic -> LS-Gyro + Free Snap) ---")
    x_cyc108, k108, r_cyc108 = search_best_cyclic_seed(engine, 108, 4, n_trials=6000, rng_seed=108)
    x_pert108 = np.mod(x_cyc108 + rng.normal(0.0, 0.14, size=x_cyc108.shape), PERIOD)
    logger.log(f"[d=4 N=108] cyclic r_min={r_cyc108:.6f}; perturbed r_min={engine.exact_rmin(x_pert108)[0]:.6f}")

    res108 = engine.run_ls_gyro_compression(
        x_pert108, s_start=0.84, s_final=1.01, n_epochs=28, macros_per_epoch=10,
        micro_steps=80, dt=0.015, gamma_B=1.25, v_hot=0.38, v_cold=0.03,
        alpha_pow=6.0, rng_seed=10801, tag="d4_N108_pert", snap_thresh=0.90, log_every=4,
    )
    e108 = res108["best_snap"]["final_edges"]
    if e108 > 0:
        res108b = engine.run_ls_gyro_compression(
            x_cyc108, s_start=0.96, s_final=1.01, n_epochs=24, macros_per_epoch=10,
            micro_steps=80, dt=0.015, gamma_B=1.30, v_hot=0.22, v_cold=0.02,
            alpha_pow=8.0, rng_seed=10802, tag="d4_N108_cyc", snap_thresh=0.94, log_every=4,
        )
        if res108b["best_snap"]["final_edges"] < e108 or res108b["best_rmin"] > res108["best_rmin"]:
            res108 = res108b
            e108 = res108["best_snap"]["final_edges"]
    logger.log(f"[CALIB d=4 N=108] best_rmin={res108['best_rmin']:.6f} | discrete_edges={e108} | final_hol={res108['final_holonomy']}")
    summary["calibrations"]["d4_N108"] = {
        "best_rmin": res108["best_rmin"],
        "discrete_edges": e108,
        "escaped_7_8_glass": bool(res108["best_rmin"] > 0.88),
        "verified_zero_edge": bool(e108 == 0),
    }
    if e108 == 0:
        save_witness(OUT_DIR / "calib_d4_N108.json", res108["best_snap"]["verts"], {"source": "calib_d4_N108_ls_gyro"})

    # 4. Calibration 3: d=5, N=367 from S1 cyclic seed (r_min = 0.944142!)
    logger.log("--- Calibration 3: d=5, N=367 from S1 cyclic seed -> Stage A + LS-Gyro + Free Snap ---")
    with open(OUT_DIR / "seeds" / "s1_cyclic_results.json") as f:
        s1_data = json.load(f)
    k367 = s1_data["d5_N367"][0]["k"]
    x_s1_367 = cyclic_lattice(367, 5, k367)
    x_am367, r_am367, _ = engine.run_stage_a_aubry_mather(x_s1_367, s_target=1.01, alpha_pow=8.0, p_pow=4.0, M=24, max_outer=3, lbfgs_iter=70, rng_seed=367)
    x_sh367, r_sh367, det367 = engine.run_stage_a_euler_shears(x_am367, s_target=1.01, alpha_pow=8.0, p_pow=4.0, n_sweeps=2, max_K=16, max_outer=2, lbfgs_iter=60, rng_seed=367)
    logger.log(f"[d=5 N=367 StageA] S1={0.944142:.6f} -> AM={r_am367:.6f} -> Euler={r_sh367:.6f} (det_err={det367:.2e})")
    res367 = engine.run_ls_gyro_compression(
        x_sh367, s_start=0.945, s_final=1.005, n_epochs=20, macros_per_epoch=8,
        micro_steps=80, dt=0.014, gamma_B=1.25, v_hot=0.22, v_cold=0.02,
        alpha_pow=6.0, rng_seed=36701, tag="d5_N367_S1", snap_thresh=0.94, log_every=4,
    )
    e367 = res367["best_snap"]["final_edges"]
    logger.log(f"[CALIB d=5 N=367] best_rmin={res367['best_rmin']:.6f} | discrete_edges={e367} | final_hol={res367['final_holonomy']}")
    summary["calibrations"]["d5_N367"] = {
        "best_rmin": res367["best_rmin"],
        "discrete_edges": e367,
        "verified_zero_edge": bool(e367 == 0),
    }
    if e367 == 0:
        save_witness(OUT_DIR / "calib_d5_N367.json", res367["best_snap"]["verts"], {"source": "calib_d5_N367_ls_gyro"})

    with open(OUT_DIR / "calibration_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    logger.log("=== CALIBRATION v3 COMPLETE ===")


if __name__ == "__main__":
    main()
