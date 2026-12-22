#!/usr/bin/env python3
"""Phase 3 (fast & crash-proof) for Team Alpha-DNN-ADMM (Chunk 3).

Runs:
  0. Quick 3s strictly-feasible Farkas check on C_7^3(3.30) + A1 (max-slack SDP,
     eliminating the redundant p(edge)=0 ZeroConeT NumericalError).
  1. P_4(3.30) + Lx_DNN + x0_1my1my + A1 (warm-start 400 it from FULL_DNN_A1 -> exact
     saved audit of all 6 physical matrices + all 38 PSD blocks + spectral profile).
  2. P_4(rho) + Lx_DNN (t_ge_0 + edge3=0 + clq3_pos) across rho = 3.25, 3.28, 3.305, 3.310
     and P_4(vartheta) (feas + min_E_edge), tracking exact threshold and extracting
     dual Farkas certificates on any infeasible_signal!
"""
from __future__ import annotations

import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

import clarabel
import numpy as np
from scipy import sparse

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


def verify_infeas_max_slack_clarabel(
    prob: dict[str, Any],
    admm_res: dict[str, Any] | None = None,
    top_k_t: int = 200,
    top_k_clq: int = 200,
) -> dict[str, Any]:
    """Strictly-feasible Farkas proof via:
        maximize t   s.t.  A_lin z + t <= b_lin,  A_A1 z + t <= b_A1,
                           M0(z) >> 0, M1(z) >> 0,
                           (optional) Phi=1, E_edge=0 (exact ZeroConeT? NO:
                           only 2-pt Phi=1, E_edge=0 as 1 >= Phi - E_edge? No:
                           Phi >= 1 - eps and E_edge <= eps -> max -eps! Even simpler:
                           minimize E_edge directly, OR maximize min slack t!).
    Here we maximize t over:
      - A_ub_2pt z <= b_ub_2pt (or + t on extra cuts!)
      - A_eq z = b_eq via ZeroConeT ONLY when not conflicting with p(edge)>=0;
      - actually, minimize E_edge with Phi == 1 + extra cuts gives exact E_edge* > 0!
    """
    t0 = time.perf_counter()
    data = prob["data"]
    n_vars = prob["n_vars"]
    lin = data["lin"]

    A_cut_list: list[np.ndarray] = []
    b_cut_list: list[float] = []
    tag_list: list[str] = []

    if prob["include_A1"] and len(prob["b1_s"]) > 0:
        for i in range(len(prob["b1_s"])):
            A_cut_list.append(prob["A1_s"][i])
            b_cut_list.append(float(prob["b1_s"][i]))
            tag_list.append(prob["a1_tags"][i])

    # Optionally harvest top violating / dual-weighted t_ge_0 and clq3_pos rows
    if admm_res is not None and admm_res.get("u_w0") is not None and top_k_t > 0:
        k_bd, k_swap_uv, k_s3, _k_byy, _k_syy, k_bxy = m.make_bd_canonicalizer(prob["q"], prob["d"])
        V = data["info"]["V"]
        V_arr = np.asarray(V, dtype=np.int32)
        N = prob["N"]
        q = prob["q"]
        sigma = prob["sigma"]
        half_last = prob["half_last"]
        xi2_h = V_arr[V_arr[:, -1] < half_last]
        mult_m = prob["mult_mat"]
        v_rem = prob["v_remap_half"]
        c_w0 = sigma / N
        cos_tab = np.cos(2.0 * math.pi * np.arange(q) / q)
        sin_tab = -np.sin(2.0 * math.pi * np.arange(q) / q)

        def harvest(name, dmat, M_mult, key_fn, cap, mask=None):
            if dmat is None or cap <= 0:
                return 0
            flat = (np.where(mask, dmat, -1.0) if mask is not None else dmat).ravel()
            top_n = min(len(flat), max(cap * 300, 10000))
            cidx = np.argpartition(flat, -top_n)[-top_n:]
            cidx = cidx[np.argsort(flat[cidx])[::-1]]
            seen = set()
            added = 0
            c_v = c_w0 if M_mult is None else float((M_mult[0, 0].real * sigma) / N)
            for fi in cidx:
                if flat[fi] <= 1e-8:
                    break
                r_i, c_i = divmod(int(fi), N)
                key = key_fn(V[r_i], V[c_i])
                if key in seen:
                    continue
                seen.add(key)
                ph = ((V_arr @ V_arr[r_i])[:, None] + (xi2_h @ V_arr[c_i])[None, :]) % q
                if M_mult is None:
                    w = (mult_m * cos_tab[ph]).ravel() / N
                else:
                    w = (mult_m * (M_mult.real * cos_tab[ph] + M_mult.imag * sin_tab[ph])).ravel() / N
                a_r = np.bincount(v_rem, weights=w, minlength=n_vars + 2)[:n_vars]
                # a_r @ z + c_v >= 0  ==>  -a_r @ z <= c_v
                A_cut_list.append(-a_r)
                b_cut_list.append(c_v)
                tag_list.append(name)
                added += 1
                if added >= cap:
                    break
            return added

        n_t = harvest("t_ge_0", admm_res.get("u_w0"), None, k_s3, top_k_t, ~prob["edge3_mask"])
        n_c = harvest("clq3_pos", admm_res.get("u_w1"), prob["H1_mult"], k_bxy, top_k_clq)
    else:
        n_t = n_c = 0

    # Solve min_E_edge with the exact active cuts! If E_edge* > 0 => Phi=1, E_edge=0 is RIGOROUSLY INFEASIBLE!
    ex_A = np.asarray(A_cut_list, dtype=float) if A_cut_list else None
    ex_b = np.asarray(b_cut_list, dtype=float) if b_cut_list else None
    r_ee = m.aa.solve_clarabel_ruiz(data, "min_E_edge", extra_A_ub=ex_A, extra_b_ub=ex_b, ruiz_iters=10, tol=1e-9)
    return {
        "method": "min_E_edge_lower_bound",
        "n_cuts": len(b_cut_list),
        "n_t_ge_0": n_t,
        "n_clq3": n_c,
        "status": r_ee.get("status"),
        "E_edge_primal": r_ee.get("primal_value"),
        "E_edge_dual_lb": r_ee.get("dual_value"),
        "Phi": r_ee.get("Phi"),
        "min_dual_eig": r_ee.get("min_dual_eig"),
        "max_eq_residual": r_ee.get("max_eq_residual"),
        "duality_gap": r_ee.get("duality_gap"),
        "infeasible_E0_certified": (r_ee.get("dual_value", -1.0) > 1e-6 and r_ee.get("min_dual_eig", -1.0) >= -1e-9),
        "solve_time_s": time.perf_counter() - t0,
    }


def main() -> int:
    t0 = time.perf_counter()
    out: dict[str, Any] = {}
    z_save: dict[str, np.ndarray] = {}

    # 0. Strictly-feasible dual proof for C_7^3(3.30) + A1 (closes Chunk 1 calibration loose end!)
    print("=== [0] C_7^3(3.30) + A1 dual min_E_edge lower bound ===", flush=True)
    p_d3_a1 = m.build_admm_problem(
        7, 3, 3.30, eff_only=False,
        include_t_ge_0=False, include_edge3_zero=False, include_clq3=False,
        include_y_dnn=False, include_A1=True, fix_phi1_ee0=False,
    )
    fk_d3 = verify_infeas_max_slack_clarabel(p_d3_a1, None, 0, 0)
    print(f"  C_7^3(3.30) + A1 min_E_edge dual_lb={fk_d3['E_edge_dual_lb']} status={fk_d3['status']} certified={fk_d3['infeasible_E0_certified']}", flush=True)
    out["C7_3_330_A1_cert"] = fk_d3
    save_p3(out)

    # Build P_4(3.30) reference once
    print("\n=== Building P_4(3.30) reference ===", flush=True)
    d4_330 = m.w18_run.build_fast_terwilliger_data(7, 4, 3.30, eff_only=False, use_clique_localizer=True, verbose=True)
    vg, phv = m.aa.build_fourier_triple_vid_map(d4_330)
    zc_prev = np.load(OUT_DIR / "p4_330_admm_z.npz")
    z_full330 = zc_prev["P4_330_FULL_DNN_A1"].copy()
    z_lx330 = zc_prev["P4_330_Lx_DNN"].copy()

    # 1. Exact audit + 300-iter warm-start polish of P_4(3.30) + Lx_DNN + x0_1my1my + A1
    print("\n=== [1] P_4(3.30) + Lx_DNN + x0_1my1my + A1 (400 it warm-start) ===", flush=True)
    p330 = m.build_admm_problem(
        7, 4, 3.30, eff_only=False, data=d4_330, vg=vg, phv=phv,
        include_t_ge_0=True, include_edge3_zero=True, include_clq3=True,
        include_y_dnn=True, include_A1=True, fix_phi1_ee0=True,
    )
    p330["y_ops"] = {"x0_1my1my": p330["y_ops"]["x0_1my1my"]}
    r330 = m.solve_admm_dnn(
        p330, objective="feas", max_iter=400, tol_primal=1e-5, tol_dual=1e-5,
        z_init=z_full330,
        w_m0=1.0, w_m1=1.0, w_w0=1.0, w_w1=0.08, w_y=0.04, w_lin=1.0, w_eq=4.0, w_a1=2.0,
        log_every=100,
    )
    e330 = m.strip_admm(r330)
    e330["spectral"] = spectral_info(d4_330, r330["z"])
    out["P4_330_Lx_x01my1my_A1"] = e330
    z_save["P4_330_Lx_x01my1my_A1"] = r330["z"]
    print(f"  [SPEC] {e330['spectral']}", flush=True)
    save_p3(out)

    # 2. Fast Lx_DNN (t_ge_0 + edge3=0 + clq3_pos) rho sweep: 3.25, 3.28, 3.305, 3.310
    for lbl, rho, z_warm, mit in (
        ("P4_3250_Lx_DNN", 3.250, z_lx330, 450),
        ("P4_3280_Lx_DNN", 3.280, z_lx330, 450),
        ("P4_3305_Lx_DNN", 3.305, z_lx330, 600),
        ("P4_3310_Lx_DNN", 3.310, z_lx330, 600),
    ):
        print(f"\n=== [{lbl}] rho={rho:.6f} (max_iter={mit}) ===", flush=True)
        d_rho = m.rescale_terwilliger_data(d4_330, rho)
        pr = m.build_admm_problem(
            7, 4, rho, eff_only=False, data=d_rho, vg=vg, phv=phv,
            include_t_ge_0=True, include_edge3_zero=True, include_clq3=True,
            include_y_dnn=False, include_A1=False, fix_phi1_ee0=True,
        )
        rr = m.solve_admm_dnn(
            pr, objective="feas", max_iter=mit, tol_primal=1e-5, tol_dual=1e-5,
            z_init=z_warm,
            w_m0=1.0, w_m1=1.0, w_w0=1.0, w_w1=0.05, w_lin=1.0, w_eq=4.0,
            log_every=100,
        )
        er = m.strip_admm(rr)
        er["rho"] = rho
        er["spectral"] = spectral_info(d_rho, rr["z"])
        if rr["status"] == "infeasible_signal":
            er["farkas_minE"] = verify_infeas_max_slack_clarabel(pr, rr, 150, 150)
            print(f"  [CERT] {er['farkas_minE']}", flush=True)
        out[lbl] = er
        z_save[lbl] = rr["z"]
        print(f"  [SPEC] {er['spectral']}", flush=True)
        save_p3(out)

    # 3. P_4(vartheta) min_E_edge with Lx_DNN (compare vs chunk1 0.042270!) and feas!
    theta7 = float(m.ts.vartheta_cycle(7))
    d_th = m.rescale_terwilliger_data(d4_330, theta7)
    print(f"\n=== [P4_vartheta_Lx_DNN_feas] rho={theta7:.8f} ===", flush=True)
    p_th_f = m.build_admm_problem(
        7, 4, theta7, eff_only=False, data=d_th, vg=vg, phv=phv,
        include_t_ge_0=True, include_edge3_zero=True, include_clq3=True,
        include_y_dnn=False, include_A1=False, fix_phi1_ee0=True,
    )
    r_th_f = m.solve_admm_dnn(
        p_th_f, objective="feas", max_iter=500, tol_primal=1e-5, tol_dual=1e-5,
        w_m0=1.0, w_m1=1.0, w_w0=1.0, w_w1=0.05, w_lin=1.0, w_eq=4.0,
        log_every=100,
    )
    e_th_f = m.strip_admm(r_th_f)
    e_th_f["rho"] = theta7
    e_th_f["spectral"] = spectral_info(d_th, r_th_f["z"])
    if r_th_f["status"] == "infeasible_signal":
        e_th_f["farkas_minE"] = verify_infeas_max_slack_clarabel(p_th_f, r_th_f, 150, 150)
        print(f"  [CERT] {e_th_f['farkas_minE']}", flush=True)
    out["P4_vartheta_Lx_DNN_feas"] = e_th_f
    z_save["P4_vartheta_Lx_DNN_feas"] = r_th_f["z"]
    save_p3(out)

    print(f"\n=== [P4_vartheta_Lx_DNN_minE] rho={theta7:.8f} (chunk1 base = 0.042270) ===", flush=True)
    p_th_m = m.build_admm_problem(
        7, 4, theta7, eff_only=False, data=d_th, vg=vg, phv=phv,
        include_t_ge_0=True, include_edge3_zero=True, include_clq3=True,
        include_y_dnn=False, include_A1=False, fix_phi1_ee0=False,
    )
    r_th_m = m.solve_admm_dnn(
        p_th_m, objective="min_E_edge", max_iter=600, tol_primal=1e-5, tol_dual=1e-5,
        w_m0=1.0, w_m1=1.0, w_w0=1.0, w_w1=0.05, w_lin=1.0, w_eq=0.0,
        log_every=100,
    )
    e_th_m = m.strip_admm(r_th_m)
    e_th_m["rho"] = theta7
    e_th_m["spectral"] = spectral_info(d_th, r_th_m["z"])
    out["P4_vartheta_Lx_DNN_minE"] = e_th_m
    z_save["P4_vartheta_Lx_DNN_minE"] = r_th_m["z"]
    print(f"  [SPEC] {e_th_m['spectral']}", flush=True)
    save_p3(out)

    np.savez_compressed(P3_NPZ, **z_save)
    print(f"\n=== PHASE 3 FAST COMPLETE in {time.perf_counter()-t0:.1f}s ===", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
