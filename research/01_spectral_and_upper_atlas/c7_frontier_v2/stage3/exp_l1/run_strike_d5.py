"""
run_strike_d5.py — Direct-Hit Stage 3 Exp L1 Strike on d=5, N=368 (368^{1/5} = 3.259641 > 3.258839).

Attacks BOTH:
  (A) Unshaken exact Polak-Schrijver 367 + 1 degree-1 hole seeds (all 8 holes! Starts with 1 single edge ->
      relaxes immediately to r_min ~ 0.964 / hol=(7,25)->0.9800!), using:
      - Progressive minimax quench (p=2 -> p=4 -> p=6)
      - Lorentz dipole-splitting surgical gyroscopic unwinding (Stage B) targeting (7,25)->0.9800 cycles
      - Stage A2 exact det(J)==1 Euler shears + Stage C 7-well optical-lattice homotopy & Free Quantization Snap
  (B) Full 3-seed portfolio for d=5, N=368 from @algebra-complexity:
      - S1_cyclic_d5_N368, S1_abelian_d5_N368_Z2xZ184 (33% fewer collisions!)
      - S2_quadfib_d5_N368, S2_quadfib_d5_N368_Z2xZ184, S2_lift367_d5_N368, S2_lift343_d5_N368
      - S3_keller_d5_N368, S3_keller_d5_N368_Z2xZ184
  (C) Wall-4 random-start control (pure L-BFGS vs LS-Gyro) in d=5, N=368.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Dict, List

import numpy as np

from exp_l1_engine import (
    CORE_DIR,
    ExpL1Engine,
    Logger,
    PERIOD,
    save_witness,
)

SEEDS_DIR = CORE_DIR / "seeds"
OUT_JSON = CORE_DIR / "strike_d5_summary.json"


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


def get_deg1_holes_367(ref367: np.ndarray) -> List[np.ndarray]:
    v367 = np.rint(2.0 * ref367).astype(np.int32) % 7
    all_pts = np.indices((7, 7, 7, 7, 7)).reshape(5, -1).T.astype(np.int32)
    deg = np.zeros(len(all_pts), dtype=np.int32)
    for pt in v367:
        diff = np.abs(all_pts - pt[None, :])
        cd = np.minimum(diff, 7 - diff)
        deg += np.all(cd <= 1, axis=1)
    vset = set(map(tuple, v367.tolist()))
    return [pt for pt, dg in zip(all_pts, deg) if dg == 1 and tuple(pt.tolist()) not in vset]


def run_single_seed_pipeline(
    eng: ExpL1Engine,
    name: str,
    X_init: np.ndarray,
    preset_modes: np.ndarray | None = None,
    do_stage_a: bool = True,
    n_gyro_rounds: int = 45,
    v_core: float = 0.085,
    v_bulk: float = 0.004,
    gamma_B: float = 1.5,
    rng_seed: int = 1000,
) -> Dict:
    t0 = time.time()
    N, d = X_init.shape
    r0, ov0 = eng.exact_rmin(X_init)
    sn0 = eng.quantization_snap(X_init, n_restarts=24, rng_seed=rng_seed, micro_repair=True)
    _, p0 = eng.build_neighbors(X_init, cutoff=1.15)
    hol0 = eng.detect_holonomy(X_init, p0, s_band=min(1.03, max(r0 + 0.035, 0.96)), s_test=1.0, gamma_B=1.0)

    eng.logger.log(
        f"\n--- [d=5 Strike: {name}] N={N} r0={r0:.6f} ov={ov0} snap={sn0['snap_edges']}->{sn0['final_edges']} "
        f"hol0=({hol0['worst_w']},{hol0['worst_m']})->{hol0['worst_rhol']:.4f}[{hol0['n_cycles']}c] ---"
    )

    x_cur = X_init.copy()
    r_am = r0
    r_euler = r0
    det_err = 0.0

    if do_stage_a:
        if preset_modes is not None and len(preset_modes) > 0:
            x_am, r_am, _ = eng.run_stage_a_aubry_mather(
                x_cur, s_target=1.005, alpha_pow=8.0, p_pow=2.0, M=20,
                max_outer=3, lbfgs_iter=70, rng_seed=rng_seed + 1, preset_modes=preset_modes,
            )
            r_am_exact, ov_am = eng.exact_rmin(x_am)
            r_am = r_am_exact
            x_cur = x_am
            eng.logger.log(f"  [StageA-AM {name}] r={r_am:.6f} ov={ov_am}")

        x_eu, r_eu, det_err = eng.run_stage_a_euler_shears(
            x_cur, s_target=1.005, alpha_pow=8.0, p_pow=2.0, n_sweeps=2, max_K=16,
            max_outer=3, lbfgs_iter=60, rng_seed=rng_seed + 2,
        )
        r_euler, ov_eu = eng.exact_rmin(x_eu)
        x_cur = x_eu
        eng.logger.log(f"  [StageA-Euler {name}] r={r_euler:.6f} ov={ov_eu} detJ_err={det_err:.1e}")

    # Minimax pre-quench (p=2 -> p=4 -> p=6) to push cleanly right up against the elastic/holonomy ceiling
    x_q, r_q, _ = eng.lbfgs_quench(x_cur, s_target=1.005, alpha_pow=6.0, p_pow=2.0, max_outer=3, lbfgs_iter=80)
    x_q2, r_q2, _ = eng.lbfgs_quench(x_q, s_target=1.005, alpha_pow=10.0, p_pow=4.0, max_outer=3, lbfgs_iter=80)
    if r_q2 > r_q:
        x_q, r_q = x_q2, r_q2
    x_q3, r_q3, _ = eng.lbfgs_quench(x_q, s_target=1.004, alpha_pow=12.0, p_pow=6.0, max_outer=2, lbfgs_iter=60)
    if r_q3 > r_q:
        x_q, r_q = x_q3, r_q3
    _, pq = eng.build_neighbors(x_q, cutoff=1.12)
    hol_q = eng.detect_holonomy(x_q, pq, s_band=min(1.03, r_q + 0.03), s_test=1.0, gamma_B=1.0)
    sn_q = eng.quantization_snap(x_q, pairs=pq, n_restarts=24, rng_seed=rng_seed + 3, micro_repair=True)
    eng.logger.log(
        f"  [MinimaxQuench {name}] r={r_q:.6f} snap={sn_q['snap_edges']}->{sn_q['final_edges']} "
        f"hol=({hol_q['worst_w']},{hol_q['worst_m']})->{hol_q['worst_rhol']:.4f}[{hol_q['n_cycles']}c]"
    )

    if sn_q["final_edges"] == 0:
        check_and_save_witness(eng, sn_q["verts"], {"seed": name, "stage": "pre_quench", "r_min": r_q}, name)

    # Stage B: Lorentz Dipole-Splitting Surgical Gyroscopic Holonomy Unwinding
    res_b = eng.run_surgical_gyro_unwinding(
        x_q, s_final=1.004, n_rounds=n_gyro_rounds, burst_steps=110, dt=0.012,
        gamma_B=gamma_B, v_core=v_core, v_bulk=v_bulk,
        rng_seed=rng_seed + 10, tag=name, log_every=max(1, n_gyro_rounds // 6),
        do_optical_end=True,
    )

    # Final sharp minimax p=6 polish on best_x to measure exact topological ceiling!
    x_fin, r_fin, _ = eng.lbfgs_quench(res_b["best_x"], s_target=1.004, alpha_pow=12.0, p_pow=6.0, max_outer=3, lbfgs_iter=80)
    if r_fin < res_b["best_rmin"]:
        x_fin = res_b["best_x"]
        r_fin = res_b["best_rmin"]

    r_exact, ov_fin = eng.exact_rmin(x_fin)
    _, pf = eng.build_neighbors(x_fin, cutoff=1.10)
    hol_fin = eng.detect_holonomy(x_fin, pf, s_band=min(1.03, r_exact + 0.03), s_test=1.0, gamma_B=1.0)
    sn_fin = eng.quantization_snap(x_fin, pairs=pf, n_restarts=48, rng_seed=rng_seed + 99, micro_repair=True)

    best_edges = min(sn0["final_edges"], sn_q["final_edges"], res_b["best_snap"]["final_edges"], sn_fin["final_edges"])
    best_verts = None
    for sn_cand in (sn_fin, res_b["best_snap"], sn_q, sn0):
        if sn_cand["final_edges"] == best_edges and sn_cand["verts"] is not None:
            best_verts = sn_cand["verts"]
            break

    witness_found = False
    if best_edges == 0 and best_verts is not None:
        witness_found = check_and_save_witness(
            eng, best_verts, {"seed": name, "r_min": r_exact, "holonomy": hol_fin["worst_rhol"]}, name
        )

    # Save best continuous coordinates if r_exact >= 0.970 so deep follow-up can resume immediately!
    if r_exact >= 0.970 or best_edges <= 5:
        np.savez_compressed(
            CORE_DIR / f"best_d5_{name}.npz",
            X=x_fin, r_min=r_exact, best_edges=best_edges,
            verts=best_verts if best_verts is not None else np.zeros((N, d), dtype=np.int32),
        )

    elapsed = time.time() - t0
    rec = {
        "name": name,
        "N": N,
        "d": d,
        "r_init": float(r0),
        "r_am": float(r_am),
        "r_euler": float(r_euler),
        "detJ_err": float(det_err),
        "r_quench": float(r_q),
        "r_final": float(r_exact),
        "ov_init": int(ov0),
        "ov_final": int(ov_fin),
        "edges_init": int(sn0["final_edges"]),
        "edges_best": int(best_edges),
        "hol_init": {
            "w": hol0["worst_w"], "m": hol0["worst_m"],
            "rhol": hol0["worst_rhol"], "n_cycles": hol0["n_cycles"],
        },
        "hol_final": {
            "w": hol_fin["worst_w"], "m": hol_fin["worst_m"],
            "rhol": hol_fin["worst_rhol"], "n_cycles": hol_fin["n_cycles"],
        },
        "witness_found": witness_found,
        "elapsed_s": round(elapsed, 2),
    }
    eng.logger.log(
        f"==> [DONE {name}] r: {r0:.6f} -> {r_exact:.6f} | ov: {ov0}->{ov_fin} | "
        f"edges: {sn0['final_edges']}->{best_edges} | "
        f"hol_fin=({hol_fin['worst_w']},{hol_fin['worst_m']})->{hol_fin['worst_rhol']:.4f}[{hol_fin['n_cycles']}c] "
        f"({elapsed:.1f}s)"
    )
    return rec


def main():
    logger = Logger()
    eng = ExpL1Engine(n_threads=6, logger=logger)
    logger.log("====================================================================")
    logger.log("EXP L1 FRONTIER STRIKE 1: d=5, N=368 (target 3.259641 > 3.258839)")
    logger.log("====================================================================")
    audit = eng.run_physics_audit()

    results = {"audit": audit, "runs": []}

    # --- PART A: Unshaken ref_exact_d5_N367 + 1 degree-1 hole (ALL 8 holes!) ---
    ref367 = np.load(SEEDS_DIR / "ref_exact_d5_N367.npz")["X"]
    holes = get_deg1_holes_367(ref367)
    logger.log(f"\n[Part A] Found {len(holes)} exact degree-1 holes in ref_exact_d5_N367. Attacking top 4 + 2 multi-temp runs!")

    # First test 4 distinct holes with moderate sub-melting surgical gyro (v_core=0.06..0.11, gamma_B=1.5..2.5)
    hole_configs = [
        (0, 0.065, 0.003, 1.5, 50),
        (1, 0.095, 0.006, 2.0, 50),
        (2, 0.130, 0.010, 2.5, 50),
        (3, 0.080, 0.004, 1.8, 50),
    ]
    for hidx, vc, vb, gB, nr in hole_configs:
        u = holes[hidx]
        x368 = np.vstack([ref367, (u.astype(np.float64) * 0.5)[None, :]])
        rec = run_single_seed_pipeline(
            eng, f"ref367_plus_h{hidx}", x368,
            preset_modes=None, do_stage_a=False,
            n_gyro_rounds=nr, v_core=vc, v_bulk=vb, gamma_B=gB,
            rng_seed=5000 + hidx * 100,
        )
        results["runs"].append(rec)
        if rec["witness_found"]:
            break

    # --- PART B: Full 3-Seed Portfolio (S1 / S2 / S3) for d=5, N=368 ---
    seed_plan = [
        ("S1_abelian_d5_N368_Z2xZ184", True, 45, 0.095, 0.005, 1.6),
        ("S1_cyclic_d5_N368", True, 45, 0.095, 0.005, 1.6),
        ("S2_quadfib_d5_N368", True, 35, 0.090, 0.005, 1.6),
        ("S3_keller_d5_N368", True, 35, 0.090, 0.005, 1.6),
        ("S2_lift367_d5_N368", False, 40, 0.075, 0.004, 1.6),
        ("S2_lift343_d5_N368", True, 35, 0.110, 0.008, 1.8),
    ]
    for idx, (sname, do_sa, nr, vc, vb, gB) in enumerate(seed_plan):
        npz = np.load(SEEDS_DIR / f"{sname}.npz")
        X = npz["X"]
        preset = npz["resonant_harmonics_m"] if ("resonant_harmonics_m" in npz and len(npz["resonant_harmonics_m"]) > 0) else None
        rec = run_single_seed_pipeline(
            eng, sname, X, preset_modes=preset, do_stage_a=do_sa,
            n_gyro_rounds=nr, v_core=vc, v_bulk=vb, gamma_B=gB,
            rng_seed=6000 + idx * 100,
        )
        results["runs"].append(rec)

    # --- PART C: Wall-4 Random-Start Control in d=5, N=368 ---
    rng = np.random.default_rng(5368)
    x_rand = rng.uniform(0.0, PERIOD, size=(368, 5))
    t0 = time.time()
    x_lbfgs, r_lbfgs, _ = eng.lbfgs_quench(x_rand, s_target=1.005, alpha_pow=8.0, p_pow=2.0, max_outer=6, lbfgs_iter=80)
    _, p_lb = eng.build_neighbors(x_lbfgs, cutoff=1.15)
    hol_lb = eng.detect_holonomy(x_lbfgs, p_lb, s_band=min(1.03, r_lbfgs + 0.04), s_test=1.0, gamma_B=1.0)
    sn_lb = eng.quantization_snap(x_lbfgs, pairs=p_lb, n_restarts=16, rng_seed=5368)
    logger.log(
        f"[Wall4 Control d=5 N=368 Pure L-BFGS] r={r_lbfgs:.6f} snap={sn_lb['final_edges']} "
        f"hol=({hol_lb['worst_w']},{hol_lb['worst_m']})->{hol_lb['worst_rhol']:.4f}[{hol_lb['n_cycles']}c] ({time.time()-t0:.1f}s)"
    )

    t1 = time.time()
    ls_res = eng.run_ls_gyro_compression(
        x_rand, s_start=0.80, s_final=1.005, n_epochs=18, macros_per_epoch=6, micro_steps=60,
        dt=0.015, gamma_B=1.3, v_hot=0.35, v_cold=0.03, alpha_pow=6.0,
        rng_seed=5368, tag="d5_N368_rand", snap_thresh=0.88, log_every=6,
    )
    logger.log(
        f"[Wall4 Control d=5 N=368 LS-Gyro] r={ls_res['best_rmin']:.6f} snap={ls_res['best_snap']['final_edges']} "
        f"hol=({ls_res['final_holonomy']['worst_w']},{ls_res['final_holonomy']['worst_m']})->{ls_res['final_holonomy']['worst_rhol']:.4f} ({time.time()-t1:.1f}s)"
    )
    results["wall4_control_d5"] = {
        "lbfgs_rmin": float(r_lbfgs),
        "lbfgs_edges": int(sn_lb["final_edges"]),
        "lbfgs_hol": {"w": hol_lb["worst_w"], "m": hol_lb["worst_m"], "rhol": hol_lb["worst_rhol"]},
        "ls_gyro_rmin": float(ls_res["best_rmin"]),
        "ls_gyro_edges": int(ls_res["best_snap"]["final_edges"]),
        "ls_gyro_hol": ls_res["final_holonomy"],
    }

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    logger.log(f"\n=== Strike 1 (d=5, N=368) COMPLETE -> saved {OUT_JSON} ===")


if __name__ == "__main__":
    main()
