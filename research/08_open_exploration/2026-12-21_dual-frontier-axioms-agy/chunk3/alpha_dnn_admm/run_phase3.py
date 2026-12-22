#!/usr/bin/env python3
"""Phase 3 for Team Alpha-DNN-ADMM (Chunk 3):
1. Tightly converge P_4(3.30) + Lx_DNN + x0_1my1my + A1 (warm-started from
   P4_330_FULL_DNN_A1) and audit ALL 6 physical-space matrices + ALL 38 PSD blocks.
   (Dropping redundant y_ops cut from 4 FFT pairs -> 1 gives 2.5x speedup while
    still auditing ALL 4 y-field matrices directly in eval_full_state!)
2. Run P_4(3.30) + Lx_DNN (t_ge_0 + edge3 + clq3) + x0_1my1my + A1 optimization
   check vs P_4(3.305), P_4(3.310), and P_4(3.28), P_4(3.25), P_4(vartheta).
3. Save results to phase3_results.json and phase3_z.npz (strict isolation).
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

OUT_DIR = Path(__file__).resolve().parent
if str(OUT_DIR) not in sys.path:
    sys.path.insert(0, str(OUT_DIR))

import script as m  # noqa: E402

P3_JSON = OUT_DIR / "phase3_results.json"
P3_NPZ = OUT_DIR / "phase3_z.npz"


def save_p3(data: dict[str, Any]) -> None:
    with open(P3_JSON, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2)


def spectral_info(d_obj: dict[str, Any], z: np.ndarray) -> dict[str, Any]:
    info = d_obj["info"]
    p_var = d_obj["p_var_idx"]
    p_hat = np.zeros(d_obj["N"], dtype=float)
    p_hat[0] = d_obj["sigma"]
    for i in range(1, d_obj["N"]):
        io = int(info["v_orb2"][i])
        if io in p_var:
            p_hat[i] = z[p_var[io]]
    V = np.asarray(info["V"])
    b1_cnt = np.sum((V == 3) | (V == 4), axis=1)
    nz = float(p_hat[1:].sum())
    b_fracs = [float(p_hat[1:][b1_cnt[1:] == b].sum() / nz) if nz > 0 else 0.0 for b in range(5)]
    max_xhat_M = float(math.sqrt(max(float(p_hat[1:].max()), 0.0) / d_obj["sigma"]))
    lin = d_obj["lin"]
    lov_slack = float(lin["lov_rhs"] - lin["lov_a"] @ z)
    slacks = lin["b_ub_2pt"] - lin["A_ub_2pt"] @ z
    wi = int(np.argmin(slacks))
    return {
        "b_fracs": [round(x, 6) for x in b_fracs],
        "max_xhat_over_M": max_xhat_M,
        "p_hat_min": float(p_hat.min()),
        "lovasz_rhs": float(lin["lov_rhs"]),
        "lovasz_slack": lov_slack,
        "worst_lin_slack": float(slacks[wi]),
        "worst_lin_tag": lin["tags_2pt"][wi],
    }


def build_reduced_y_prob(
    d_rho: dict[str, Any],
    vg: np.ndarray,
    phv: np.ndarray,
    keep_y: tuple[str, ...] = ("x0_1my1my",),
    include_A1: bool = True,
    fix_phi1_ee0: bool = True,
) -> dict[str, Any]:
    prob = m.build_admm_problem(
        7, 4, d_rho["rho"], eff_only=False, data=d_rho, vg=vg, phv=phv,
        include_t_ge_0=True, include_edge3_zero=True, include_clq3=True,
        include_y_dnn=(len(keep_y) > 0), include_A1=include_A1, fix_phi1_ee0=fix_phi1_ee0,
    )
    if keep_y:
        prob["y_ops"] = {k: v for k, v in prob["y_ops"].items() if k in keep_y}
    return prob


def main() -> int:
    t0 = time.perf_counter()
    print("=== PHASE 3: TIGHT CONVERGENCE & RHO SWEEP ON P_4(rho) ===", flush=True)
    d4_330 = m.w18_run.build_fast_terwilliger_data(7, 4, 3.30, eff_only=False, use_clique_localizer=True, verbose=True)
    vg, phv = m.aa.build_fourier_triple_vid_map(d4_330)
    print(f"Built P_4(3.30) ref in {time.perf_counter()-t0:.1f}s", flush=True)

    zc_prev = np.load(OUT_DIR / "p4_330_admm_z.npz")
    z_full330 = zc_prev["P4_330_FULL_DNN_A1"].copy()
    z_lx330 = zc_prev["P4_330_Lx_DNN"].copy()

    out: dict[str, Any] = {}
    z_save: dict[str, np.ndarray] = {}

    # 1. Tight convergence of P_4(3.30) + Lx_DNN + x0_1my1my + A1 (warm-started from FULL_DNN_A1)
    #    Keep ALL 4 y-checks in audit!
    print("\n--- [1] P_4(3.30) + Lx_DNN + x0_1my1my + A1 (warm-start, tol=1e-5, max_iter=2000) ---", flush=True)
    p330 = build_reduced_y_prob(d4_330, vg, phv, keep_y=("x0_1my1my",), include_A1=True, fix_phi1_ee0=True)
    r330 = m.solve_admm_dnn(
        p330, objective="feas", max_iter=2000, tol_primal=1e-5, tol_dual=1e-5,
        z_init=z_full330,
        w_m0=1.0, w_m1=1.0, w_w0=1.0, w_w1=0.08, w_y=0.04, w_lin=1.0, w_eq=4.0, w_a1=2.0,
        log_every=100,
    )
    e330 = m.strip_admm(r330)
    e330["spectral"] = spectral_info(d4_330, r330["z"])
    if r330["status"] == "infeasible_signal":
        e330["farkas"] = m.extract_and_verify_farkas_clarabel(p330, r330, top_k_t=250, top_k_clq=250, top_k_y=120)
    out["P4_330_Lx_x01my1my_A1_tight"] = e330
    z_save["P4_330_Lx_x01my1my_A1_tight"] = r330["z"]
    print(f"  [SPEC] {e330['spectral']}", flush=True)
    save_p3(out)

    # 2. Check P_4(3.305) and P_4(3.310) (upper frontier between 3.30 and vartheta!)
    for lbl, rho, z_warm, mit in (
        ("P4_3305_Lx_x01my1my_A1", 3.305, r330["z"], 1500),
        ("P4_3310_Lx_x01my1my_A1", 3.310, r330["z"], 1200),
        ("P4_3280_Lx_x01my1my_A1", 3.280, r330["z"], 1200),
        ("P4_3250_Lx_x01my1my_A1", 3.250, r330["z"], 1200),
    ):
        print(f"\n--- [{lbl}] rho={rho:.6f} (max_iter={mit}) ---", flush=True)
        d_rho = m.rescale_terwilliger_data(d4_330, rho)
        pr = build_reduced_y_prob(d_rho, vg, phv, keep_y=("x0_1my1my",), include_A1=True, fix_phi1_ee0=True)
        rr = m.solve_admm_dnn(
            pr, objective="feas", max_iter=mit, tol_primal=1e-5, tol_dual=1e-5,
            z_init=z_warm,
            w_m0=1.0, w_m1=1.0, w_w0=1.0, w_w1=0.08, w_y=0.04, w_lin=1.0, w_eq=4.0, w_a1=2.0,
            log_every=100,
        )
        er = m.strip_admm(rr)
        er["rho"] = rho
        er["spectral"] = spectral_info(d_rho, rr["z"])
        if rr["status"] == "infeasible_signal":
            er["farkas"] = m.extract_and_verify_farkas_clarabel(pr, rr, top_k_t=250, top_k_clq=250, top_k_y=120)
        out[lbl] = er
        z_save[lbl] = rr["z"]
        print(f"  [SPEC] {er['spectral']}", flush=True)
        save_p3(out)

    # 3. P_4(vartheta) min_E_edge with Lx_DNN (t_ge_0 + edge3 + clq3) — compare vs chunk1 0.042270!
    theta7 = float(m.ts.vartheta_cycle(7))
    print(f"\n--- [P4_vartheta_Lx_DNN_minE] rho={theta7:.8f} (compare vs chunk1 base 0.042270) ---", flush=True)
    d_th = m.rescale_terwilliger_data(d4_330, theta7)
    p_th = m.build_admm_problem(
        7, 4, theta7, eff_only=False, data=d_th, vg=vg, phv=phv,
        include_t_ge_0=True, include_edge3_zero=True, include_clq3=True,
        include_y_dnn=False, include_A1=False, fix_phi1_ee0=False,
    )
    r_th = m.solve_admm_dnn(
        p_th, objective="min_E_edge", max_iter=1000, tol_primal=1e-5, tol_dual=1e-5,
        w_m0=1.0, w_m1=1.0, w_w0=1.0, w_w1=0.05, w_lin=1.0, w_eq=0.0,
        log_every=100,
    )
    e_th = m.strip_admm(r_th)
    e_th["rho"] = theta7
    e_th["spectral"] = spectral_info(d_th, r_th["z"])
    out["P4_vartheta_Lx_DNN_minE"] = e_th
    z_save["P4_vartheta_Lx_DNN_minE"] = r_th["z"]
    print(f"  [SPEC] {e_th['spectral']}", flush=True)
    save_p3(out)

    # 4. Also P_4(vartheta) feas (Phi=1, E=0) with Lx_DNN (infeasible -> Farkas test at d=4!)
    print(f"\n--- [P4_vartheta_Lx_DNN_feas] rho={theta7:.8f} (known infeasible) ---", flush=True)
    p_th_f = m.build_admm_problem(
        7, 4, theta7, eff_only=False, data=d_th, vg=vg, phv=phv,
        include_t_ge_0=True, include_edge3_zero=True, include_clq3=True,
        include_y_dnn=False, include_A1=False, fix_phi1_ee0=True,
    )
    r_th_f = m.solve_admm_dnn(
        p_th_f, objective="feas", max_iter=800, tol_primal=1e-5, tol_dual=1e-5,
        w_m0=1.0, w_m1=1.0, w_w0=1.0, w_w1=0.05, w_lin=1.0, w_eq=4.0,
        log_every=100,
    )
    e_th_f = m.strip_admm(r_th_f)
    e_th_f["rho"] = theta7
    if r_th_f["status"] == "infeasible_signal":
        e_th_f["farkas"] = m.extract_and_verify_farkas_clarabel(p_th_f, r_th_f, top_k_t=200, top_k_clq=200, top_k_y=0)
    out["P4_vartheta_Lx_DNN_feas"] = e_th_f
    z_save["P4_vartheta_Lx_DNN_feas"] = r_th_f["z"]
    save_p3(out)

    np.savez_compressed(P3_NPZ, **z_save)
    print(f"\n=== PHASE 3 COMPLETE in {time.perf_counter()-t0:.1f}s ===", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
