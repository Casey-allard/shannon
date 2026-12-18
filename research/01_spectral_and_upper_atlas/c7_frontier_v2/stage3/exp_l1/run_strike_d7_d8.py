"""
run_strike_d7_d8.py — Direct-Hit Stage 3 Exp L1 Strike on:
  - d=7, N=3904  (3904^{1/7}  = 3.258927 > 3.258839)
  - d=8, N=12723 (12723^{1/8} = 3.258867 > 3.258839 — Keller-breaking regime!)

Uses vectorized C++ Stage A (Resonant Aubry-Mather + exact det(J)==1 Euler coordinate shears — only ~150-300
global DoFs even at N=12723!), Verlet-accelerated Stage B Lorentz Dipole-Splitting Surgical Gyroscopic
Holonomy Unwinding, and Stage C Free Quantization Snap + exact zero-edge verifier.
"""

from __future__ import annotations

import ctypes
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
OUT_JSON = CORE_DIR / "strike_d7_d8_summary.json"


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


def run_large_d_seed(
    eng: ExpL1Engine,
    sname: str,
    do_am: bool = True,
    do_euler: bool = True,
    n_gyro_rounds: int = 12,
    burst_steps: int = 60,
    v_core: float = 0.085,
    v_bulk: float = 0.003,
    gamma_B: float = 1.6,
    rng_seed: int = 8000,
) -> Dict:
    t0 = time.time()
    npz = np.load(SEEDS_DIR / f"{sname}.npz")
    X_init = npz["X"]
    preset = npz["resonant_harmonics_m"] if ("resonant_harmonics_m" in npz and len(npz["resonant_harmonics_m"]) > 0) else None
    N, d = X_init.shape
    cutoff_nb = 1.12 if N >= 8000 else 1.18

    r0, ov0 = eng.exact_rmin(X_init)
    _, p0 = eng.build_neighbors(X_init, cutoff=1.06)
    sn0 = eng.quantization_snap(X_init, pairs=p0, n_restarts=12, rng_seed=rng_seed, micro_repair=False)
    hol0 = eng.detect_holonomy(X_init, p0, s_band=min(1.02, max(r0 + 0.03, 0.96)), s_test=1.0, gamma_B=1.0)
    eng.logger.log(
        f"\n--- [d={d} Strike: {sname}] N={N} r0={r0:.6f} ov={ov0} snap={sn0['snap_edges']} "
        f"hol0=({hol0['worst_w']},{hol0['worst_m']})->{hol0['worst_rhol']:.4f}[{hol0['n_cycles']}c] ---"
    )

    x_cur = X_init.copy()
    r_am = r0
    r_euler = r0
    det_err = 0.0

    # Stage A1: Resonant Aubry-Mather Hull (only 2*d*M global DoFs!)
    if do_am and preset is not None:
        t_a = time.time()
        M_use = 12 if N >= 8000 else 16
        x_am, _, _ = eng.run_stage_a_aubry_mather(
            x_cur, s_target=1.005, alpha_pow=8.0, p_pow=2.0, M=M_use,
            max_outer=2, lbfgs_iter=30 if N >= 8000 else 45, rng_seed=rng_seed + 1, preset_modes=preset,
        )
        r_am, ov_am = eng.exact_rmin(x_am)
        x_cur = x_am
        eng.logger.log(f"  [StageA-AM {sname}] r={r_am:.6f} ov={ov_am} ({time.time()-t_a:.1f}s)")

    # Stage A2: Exact det(J)==1 Composed Euler Coordinate Shears
    if do_euler:
        t_e = time.time()
        x_eu, _, det_err = eng.run_stage_a_euler_shears(
            x_cur, s_target=1.005, alpha_pow=8.0, p_pow=2.0, n_sweeps=1,
            max_K=10 if N >= 8000 else 14, max_outer=2, lbfgs_iter=25 if N >= 8000 else 40,
            rng_seed=rng_seed + 2,
        )
        r_euler, ov_eu = eng.exact_rmin(x_eu)
        x_cur = x_eu
        eng.logger.log(f"  [StageA-Euler {sname}] r={r_euler:.6f} ov={ov_eu} detJ_err={det_err:.1e} ({time.time()-t_e:.1f}s)")

    # Stage B: Lightweight Verlet-accelerated Surgical Gyroscopic Holonomy Unwinding
    rng = np.random.default_rng(rng_seed + 10)
    x = x_cur.copy()
    best_x = x.copy()
    best_rmin, pairs = eng.build_neighbors(x, cutoff=cutoff_nb)
    rmin = best_rmin
    _, p_sn0 = eng.build_neighbors(x, cutoff=1.04)
    best_snap = eng.quantization_snap(x, pairs=p_sn0, n_restarts=12, rng_seed=rng_seed + 20, micro_repair=False)
    if sn0["final_edges"] < best_snap["final_edges"]:
        best_snap = sn0
    stagnant = 0
    hol_hist = []

    for rd in range(n_gyro_rounds):
        if best_snap["final_edges"] == 0 or best_rmin >= 1.000001:
            break
        margin = 0.025 if rmin < 0.96 else 0.014
        s_cur = min(1.004, max(rmin + margin, 0.94))
        a_cur = 6.0 if rd < n_gyro_rounds // 2 else 10.0

        s_band = min(s_cur + 0.015, max(rmin + 0.025, 0.93))
        hol = eng.detect_holonomy(x, pairs, s_band=s_band, s_test=min(1.0, s_cur), gamma_B=gamma_B)
        if hol["n_cycles"] > 0:
            hol_hist.append((rd, hol["worst_w"], hol["worst_m"], hol["worst_rhol"], hol["n_cycles"]))

        boost = 1.0 + 0.30 * min(stagnant, 4)
        p = rng.normal(0.0, v_bulk * boost, size=(N, d))
        _, g_now, _, _ = eng.potential_and_grad(x, pairs, s_target=s_cur, alpha_pow=a_cur, p_pow=2.0)
        active_b = np.nonzero(hol["B_omega"] != 0.0)[0]
        if len(active_b) > 0:
            vc = v_core * boost
            for a in active_b:
                j_ax = int(hol["B_j"][a])
                jp_ax = int(hol["B_jp"][a])
                gj = float(g_now[a, j_ax])
                sgn_j = -1.0 if gj > 1e-12 else (1.0 if gj < -1e-12 else (1.0 if rng.random() < 0.5 else -1.0))
                p[a, j_ax] += sgn_j * vc
                p[a, jp_ax] += rng.normal(0.0, 0.30 * vc)
        else:
            gnorm = np.linalg.norm(g_now, axis=1)
            top_k = np.argsort(-gnorm)[:max(16, N // 20)]
            p[top_k] += rng.normal(0.0, v_core * boost, size=(len(top_k), d))
        p -= p.mean(axis=0, keepdims=True)

        # Conservative Boris-Verlet burst + adiabatic cool
        E_kin = ctypes.c_double(0.0); rmin_p = ctypes.c_double(0.0)
        n_act = ctypes.c_int64(0); max_gdK = ctypes.c_double(0.0)
        eng.lib.boris_gyroscopic_integrate(
            eng._dptr(x), eng._dptr(p), N, d, eng._i32ptr(pairs), len(pairs),
            float(s_cur), float(a_cur), 2.0, 0.012, int(burst_steps),
            eng._i32ptr(hol["B_j"]), eng._i32ptr(hol["B_jp"]), eng._dptr(hol["B_omega"]),
            1.0, ctypes.byref(E_kin), ctypes.byref(rmin_p), ctypes.byref(n_act), ctypes.byref(max_gdK),
        )
        _, pairs = eng.build_neighbors(x, cutoff=cutoff_nb)
        eng.lib.boris_gyroscopic_integrate(
            eng._dptr(x), eng._dptr(p), N, d, eng._i32ptr(pairs), len(pairs),
            float(s_cur), float(a_cur), 2.0, 0.012, int(burst_steps // 2),
            eng._i32ptr(hol["B_j"]), eng._i32ptr(hol["B_jp"]), eng._dptr(hol["B_omega"]),
            0.93, ctypes.byref(E_kin), ctypes.byref(rmin_p), ctypes.byref(n_act), ctypes.byref(max_gdK),
        )

        # Fast L-BFGS quench (single outer pass for speed at large N)
        x_q, r_q, _ = eng.lbfgs_quench(x, s_target=s_cur, alpha_pow=a_cur, p_pow=2.0, max_outer=2, lbfgs_iter=20 if N >= 8000 else 28)
        if r_q > best_rmin + 1e-6:
            best_rmin = r_q
            best_x = x_q.copy()
            x = x_q.copy()
            rmin = r_q
            stagnant = 0
        elif r_q >= best_rmin - 0.012:
            x = x_q.copy()
            rmin = r_q
            stagnant += 1
        else:
            x = best_x.copy()
            rmin = best_rmin
            stagnant += 1

        _, pairs = eng.build_neighbors(x, cutoff=cutoff_nb)
        if rd % max(1, n_gyro_rounds // 3) == 0 or rd == n_gyro_rounds - 1:
            _, psn = eng.build_neighbors(x_q, cutoff=1.04)
            sn = eng.quantization_snap(x_q, pairs=psn, n_restarts=10, rng_seed=rng_seed + rd * 71, micro_repair=False)
            if sn["final_edges"] < best_snap["final_edges"]:
                best_snap = sn
            hol_str = (
                f"hol=({hol['worst_w']},{hol['worst_m']})->{hol['worst_rhol']:.4f}[{hol['n_cycles']}c]"
                if hol["n_cycles"] > 0 else "hol=none"
            )
            eng.logger.log(
                f"  [SurgGyro {sname}] rd={rd+1}/{n_gyro_rounds} s={s_cur:.3f} r_q={r_q:.6f} "
                f"best={best_rmin:.6f} gdK={max_gdK.value:.1e} {hol_str} | snap={sn['snap_edges']}(best={best_snap['final_edges']})"
            )

    r_exact, ov_fin = eng.exact_rmin(best_x)
    _, pf = eng.build_neighbors(best_x, cutoff=1.06)
    hol_fin = eng.detect_holonomy(best_x, pf, s_band=min(1.02, r_exact + 0.03), s_test=1.0, gamma_B=1.0)
    sn_fin = eng.quantization_snap(best_x, pairs=pf, n_restarts=16, rng_seed=rng_seed + 99, micro_repair=False)
    if sn_fin["final_edges"] < best_snap["final_edges"]:
        best_snap = sn_fin

    witness_found = False
    if best_snap["final_edges"] == 0 and best_snap["verts"] is not None:
        witness_found = check_and_save_witness(
            eng, best_snap["verts"], {"seed": sname, "r_min": r_exact, "holonomy": hol_fin["worst_rhol"]}, sname
        )

    elapsed = time.time() - t0
    rec = {
        "name": sname, "N": N, "d": d,
        "r_init": float(r0), "r_am": float(r_am), "r_euler": float(r_euler),
        "detJ_err": float(det_err), "r_final": float(r_exact),
        "ov_init": int(ov0), "ov_final": int(ov_fin),
        "edges_init": int(sn0["final_edges"]), "edges_best": int(best_snap["final_edges"]),
        "hol_init": {"w": hol0["worst_w"], "m": hol0["worst_m"], "rhol": hol0["worst_rhol"], "n_cycles": hol0["n_cycles"]},
        "hol_final": {"w": hol_fin["worst_w"], "m": hol_fin["worst_m"], "rhol": hol_fin["worst_rhol"], "n_cycles": hol_fin["n_cycles"]},
        "witness_found": witness_found, "elapsed_s": round(elapsed, 2),
    }
    eng.logger.log(
        f"==> [DONE {sname}] r: {r0:.6f} -> {r_exact:.6f} | ov: {ov0}->{ov_fin} | "
        f"edges: {sn0['final_edges']}->{best_snap['final_edges']} | "
        f"hol_fin=({hol_fin['worst_w']},{hol_fin['worst_m']})->{hol_fin['worst_rhol']:.4f}[{hol_fin['n_cycles']}c] ({elapsed:.1f}s)"
    )
    return rec


def main():
    logger = Logger()
    eng = ExpL1Engine(n_threads=6, logger=logger)
    logger.log("====================================================================")
    logger.log("EXP L1 FRONTIER STRIKE 3: d=7 (N=3904) & d=8 (N=12723, Keller regime)")
    logger.log("====================================================================")
    results = {"runs": []}

    plan = [
        # d=7, N=3904
        ("S1_cyclic_d7_N3904", True, True, 12, 60, 0.085, 0.003, 1.6),
        ("S2_quadfib_d7_N3904", True, True, 10, 60, 0.085, 0.003, 1.6),
        ("S3_keller_d7_N3904", True, True, 10, 60, 0.085, 0.003, 1.6),
        ("S1_abelian_d7_N3904_Z8xZ488", False, True, 10, 60, 0.095, 0.004, 1.6),
        # d=8, N=12723 (Keller-breaking regime!)
        ("S1_cyclic_d8_N12723", True, True, 8, 45, 0.085, 0.003, 1.6),
        ("S2_quadfib_d8_N12723", True, True, 6, 45, 0.085, 0.003, 1.6),
        ("S3_keller_d8_N12723", True, True, 6, 45, 0.085, 0.003, 1.6),
    ]
    for idx, (sname, do_am, do_eu, nr, bs, vc, vb, gB) in enumerate(plan):
        rec = run_large_d_seed(
            eng, sname, do_am=do_am, do_euler=do_eu, n_gyro_rounds=nr, burst_steps=bs,
            v_core=vc, v_bulk=vb, gamma_B=gB, rng_seed=8000 + idx * 100,
        )
        results["runs"].append(rec)

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    logger.log(f"\n=== Strike 3 (d=7 & d=8) COMPLETE -> saved {OUT_JSON} ===")


if __name__ == "__main__":
    main()
