"""
run_strike_d6.py — Direct-Hit Stage 3 Exp L1 Strike on d=6, N=1198 (1198^{1/6} = 3.258951 > 3.258839)
plus calibration check on d=6, N=1109 with fixed Lorentz dipole-splitting & 2048-step holonomy detector.

Attacks the full 3-seed portfolio for d=6, N=1198:
  - S1_cyclic_d6_N1198, S1_cyclic_d6_N1198_alt2
  - S2_quadfib_d6_N1198, S2_lift1109_d6_N1198
  - S3_keller_d6_N1198
  - Calibration: S1_cyclic_d6_N1109
  - Wall-4 control: random start d=6, N=1198 (pure L-BFGS vs LS-Gyro)
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Dict

import numpy as np

from exp_l1_engine import (
    CORE_DIR,
    ExpL1Engine,
    Logger,
    PERIOD,
    save_witness,
)

SEEDS_DIR = CORE_DIR / "seeds"
OUT_JSON = CORE_DIR / "strike_d6_summary.json"


def check_and_save_witness(eng: ExpL1Engine, verts: np.ndarray, meta: Dict, tag: str) -> bool:
    verts = np.ascontiguousarray(verts, dtype=np.int32) % 7
    N, d = verts.shape
    edges = eng.verify_discrete(verts)
    uniq = len(set(map(tuple, verts.tolist())))
    if edges == 0 and uniq == N:
        wpath = CORE_DIR / f"WITNESS_d{d}_N{N}_{tag}.json"
        save_witness(wpath, verts, meta)
        eng.logger.log(
            f"*** BREAKTHROUGH ZERO-EDGE WITNESS VERIFIED *** d={d} N={N} rate={N**(1.0/d):.8f} "
            f"edges=0 uniq={uniq}/{N} saved -> {wpath}"
        )
        return True
    return False


def run_d6_seed(
    eng: ExpL1Engine,
    sname: str,
    do_stage_a: bool = True,
    n_gyro_rounds: int = 24,
    v_core: float = 0.080,
    v_bulk: float = 0.004,
    gamma_B: float = 1.6,
    rng_seed: int = 7000,
) -> Dict:
    t0 = time.time()
    npz = np.load(SEEDS_DIR / f"{sname}.npz")
    X_init = npz["X"]
    preset = npz["resonant_harmonics_m"] if ("resonant_harmonics_m" in npz and len(npz["resonant_harmonics_m"]) > 0) else None
    N, d = X_init.shape

    r0, ov0 = eng.exact_rmin(X_init)
    _, p0 = eng.build_neighbors(X_init, cutoff=1.12)
    sn0 = eng.quantization_snap(X_init, pairs=p0, n_restarts=16, rng_seed=rng_seed, micro_repair=True)
    hol0 = eng.detect_holonomy(X_init, p0, s_band=min(1.03, max(r0 + 0.03, 0.96)), s_test=1.0, gamma_B=1.0)
    eng.logger.log(
        f"\n--- [d=6 Strike: {sname}] N={N} r0={r0:.6f} ov={ov0} snap={sn0['snap_edges']}->{sn0['final_edges']} "
        f"hol0=({hol0['worst_w']},{hol0['worst_m']})->{hol0['worst_rhol']:.4f}[{hol0['n_cycles']}c] ---"
    )

    x_cur = X_init.copy()
    r_am = r0
    r_euler = r0
    det_err = 0.0

    if do_stage_a:
        if preset is not None:
            x_am, _, _ = eng.run_stage_a_aubry_mather(
                x_cur, s_target=1.005, alpha_pow=8.0, p_pow=2.0, M=16,
                max_outer=2, lbfgs_iter=50, rng_seed=rng_seed + 1, preset_modes=preset,
            )
            r_am, ov_am = eng.exact_rmin(x_am)
            x_cur = x_am
            eng.logger.log(f"  [StageA-AM {sname}] r={r_am:.6f} ov={ov_am}")

        x_eu, _, det_err = eng.run_stage_a_euler_shears(
            x_cur, s_target=1.005, alpha_pow=8.0, p_pow=2.0, n_sweeps=1, max_K=14,
            max_outer=2, lbfgs_iter=45, rng_seed=rng_seed + 2,
        )
        r_euler, ov_eu = eng.exact_rmin(x_eu)
        x_cur = x_eu
        eng.logger.log(f"  [StageA-Euler {sname}] r={r_euler:.6f} ov={ov_eu} detJ_err={det_err:.1e}")

    # Minimax pre-quench
    x_q, r_q, _ = eng.lbfgs_quench(x_cur, s_target=1.005, alpha_pow=6.0, p_pow=2.0, max_outer=3, lbfgs_iter=35)
    x_q2, r_q2, _ = eng.lbfgs_quench(x_q, s_target=min(1.005, max(r_q + 0.025, 0.98)), alpha_pow=10.0, p_pow=4.0, max_outer=2, lbfgs_iter=30)
    if r_q2 > r_q:
        x_q, r_q = x_q2, r_q2
    _, pq = eng.build_neighbors(x_q, cutoff=1.10)
    hol_q = eng.detect_holonomy(x_q, pq, s_band=min(1.03, r_q + 0.03), s_test=1.0, gamma_B=1.0)
    sn_q = eng.quantization_snap(x_q, pairs=pq, n_restarts=16, rng_seed=rng_seed + 3, micro_repair=True)
    eng.logger.log(
        f"  [MinimaxQuench {sname}] r={r_q:.6f} snap={sn_q['snap_edges']}->{sn_q['final_edges']} "
        f"hol=({hol_q['worst_w']},{hol_q['worst_m']})->{hol_q['worst_rhol']:.4f}[{hol_q['n_cycles']}c]"
    )

    # Stage B: Lorentz Dipole-Splitting Surgical Gyroscopic Unwinding
    res_b = eng.run_surgical_gyro_unwinding(
        x_q, s_final=1.004, n_rounds=n_gyro_rounds, burst_steps=90, dt=0.012,
        gamma_B=gamma_B, v_core=v_core, v_bulk=v_bulk,
        rng_seed=rng_seed + 10, tag=sname, log_every=max(1, n_gyro_rounds // 4),
        do_optical_end=True,
    )

    x_fin = res_b["best_x"]
    r_exact, ov_fin = eng.exact_rmin(x_fin)
    _, pf = eng.build_neighbors(x_fin, cutoff=1.10)
    hol_fin = eng.detect_holonomy(x_fin, pf, s_band=min(1.03, r_exact + 0.03), s_test=1.0, gamma_B=1.0)
    sn_fin = eng.quantization_snap(x_fin, pairs=pf, n_restarts=32, rng_seed=rng_seed + 99, micro_repair=True)

    best_edges = min(sn0["final_edges"], sn_q["final_edges"], res_b["best_snap"]["final_edges"], sn_fin["final_edges"])
    best_verts = None
    for sc in (sn_fin, res_b["best_snap"], sn_q, sn0):
        if sc["final_edges"] == best_edges and sc["verts"] is not None:
            best_verts = sc["verts"]
            break

    witness_found = False
    if best_edges == 0 and best_verts is not None:
        witness_found = check_and_save_witness(
            eng, best_verts, {"seed": sname, "r_min": r_exact, "holonomy": hol_fin["worst_rhol"]}, sname
        )

    if r_exact >= 0.960 or best_edges <= 150:
        np.savez_compressed(CORE_DIR / f"best_d6_{sname}.npz", X=x_fin, r_min=r_exact, best_edges=best_edges)

    elapsed = time.time() - t0
    rec = {
        "name": sname, "N": N, "d": d,
        "r_init": float(r0), "r_am": float(r_am), "r_euler": float(r_euler),
        "detJ_err": float(det_err), "r_quench": float(r_q), "r_final": float(r_exact),
        "ov_init": int(ov0), "ov_final": int(ov_fin),
        "edges_init": int(sn0["final_edges"]), "edges_best": int(best_edges),
        "hol_init": {"w": hol0["worst_w"], "m": hol0["worst_m"], "rhol": hol0["worst_rhol"], "n_cycles": hol0["n_cycles"]},
        "hol_final": {"w": hol_fin["worst_w"], "m": hol_fin["worst_m"], "rhol": hol_fin["worst_rhol"], "n_cycles": hol_fin["n_cycles"]},
        "witness_found": witness_found, "elapsed_s": round(elapsed, 2),
    }
    eng.logger.log(
        f"==> [DONE {sname}] r: {r0:.6f} -> {r_exact:.6f} | ov: {ov0}->{ov_fin} | "
        f"edges: {sn0['final_edges']}->{best_edges} | "
        f"hol_fin=({hol_fin['worst_w']},{hol_fin['worst_m']})->{hol_fin['worst_rhol']:.4f}[{hol_fin['n_cycles']}c] ({elapsed:.1f}s)"
    )
    return rec


def main():
    logger = Logger()
    eng = ExpL1Engine(n_threads=6, logger=logger)
    logger.log("====================================================================")
    logger.log("EXP L1 FRONTIER STRIKE 2: d=6, N=1198 (target 3.258951 > 3.258839)")
    logger.log("====================================================================")
    results = {"runs": []}

    plan = [
        ("S1_cyclic_d6_N1198", True, 24, 0.085, 0.004, 1.6),
        ("S1_cyclic_d6_N1198_alt2", True, 20, 0.085, 0.004, 1.6),
        ("S2_quadfib_d6_N1198", True, 20, 0.085, 0.004, 1.6),
        ("S3_keller_d6_N1198", True, 20, 0.085, 0.004, 1.6),
        ("S2_lift1109_d6_N1198", False, 24, 0.110, 0.008, 1.8),
        ("S1_cyclic_d6_N1109", True, 20, 0.065, 0.003, 1.5),
    ]
    for idx, (sname, do_sa, nr, vc, vb, gB) in enumerate(plan):
        rec = run_d6_seed(eng, sname, do_stage_a=do_sa, n_gyro_rounds=nr, v_core=vc, v_bulk=vb, gamma_B=gB, rng_seed=7000 + idx * 100)
        results["runs"].append(rec)

    # Wall-4 control in d=6, N=1198
    rng = np.random.default_rng(61198)
    x_rand = rng.uniform(0.0, PERIOD, size=(1198, 6))
    t0 = time.time()
    x_lb, r_lb, _ = eng.lbfgs_quench(x_rand, s_target=1.005, alpha_pow=8.0, p_pow=2.0, max_outer=4, lbfgs_iter=40)
    _, p_lb = eng.build_neighbors(x_lb, cutoff=1.15)
    hol_lb = eng.detect_holonomy(x_lb, p_lb, s_band=min(1.03, r_lb + 0.04), s_test=1.0, gamma_B=1.0)
    sn_lb = eng.quantization_snap(x_lb, pairs=p_lb, n_restarts=12, rng_seed=61198)
    logger.log(
        f"[Wall4 Control d=6 N=1198 Pure L-BFGS] r={r_lb:.6f} snap={sn_lb['final_edges']} "
        f"hol=({hol_lb['worst_w']},{hol_lb['worst_m']})->{hol_lb['worst_rhol']:.4f}[{hol_lb['n_cycles']}c] ({time.time()-t0:.1f}s)"
    )
    t1 = time.time()
    ls_res = eng.run_ls_gyro_compression(
        x_rand, s_start=0.78, s_final=1.005, n_epochs=14, macros_per_epoch=4, micro_steps=50,
        dt=0.015, gamma_B=1.3, v_hot=0.35, v_cold=0.03, alpha_pow=6.0,
        rng_seed=61198, tag="d6_N1198_rand", snap_thresh=0.88, log_every=5,
    )
    logger.log(
        f"[Wall4 Control d=6 N=1198 LS-Gyro] r={ls_res['best_rmin']:.6f} snap={ls_res['best_snap']['final_edges']} "
        f"hol=({ls_res['final_holonomy']['worst_w']},{ls_res['final_holonomy']['worst_m']})->{ls_res['final_holonomy']['worst_rhol']:.4f} ({time.time()-t1:.1f}s)"
    )
    results["wall4_control_d6"] = {
        "lbfgs_rmin": float(r_lb), "lbfgs_edges": int(sn_lb["final_edges"]),
        "lbfgs_hol": {"w": hol_lb["worst_w"], "m": hol_lb["worst_m"], "rhol": hol_lb["worst_rhol"]},
        "ls_gyro_rmin": float(ls_res["best_rmin"]), "ls_gyro_edges": int(ls_res["best_snap"]["final_edges"]),
        "ls_gyro_hol": ls_res["final_holonomy"],
    }

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    logger.log(f"\n=== Strike 2 (d=6, N=1198) COMPLETE -> saved {OUT_JSON} ===")


if __name__ == "__main__":
    main()
