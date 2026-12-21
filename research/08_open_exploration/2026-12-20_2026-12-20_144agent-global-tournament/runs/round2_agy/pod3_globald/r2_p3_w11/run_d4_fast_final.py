#!/opt/homebrew/opt/python@3.15/bin/python3
"""Time-bounded, row-normalized, c-rescaled final d=4 SDP sweep (SCS CPU_INDIRECT).

Measures:
  - B5_feas_330_3ptsum (Boolean feas at rho=3.30, T=118.5921)
  - F0_frac_theta_no3sum (Fractional Phi_4(vartheta), 19-block M^(0)>=0, no 3pt_sum)
  - F0_frac_330_no3sum   (Fractional Phi_4(3.30), 19-block M^(0)>=0, no 3pt_sum)
  - F1_comb_theta        (Fractional Phi_4(vartheta), + 3pt_sum + B0=0 + C×C + subcube + e0)
  - F2_comb_330          (Fractional Phi_4(3.30), + 3pt_sum + Qraw + C×C + subcube + e0)
  - F3_no_subcube_theta  (Fractional Phi_4(vartheta), + 3pt_sum + B0=0 + C×C + e0, NO subcube)
  - F4_no_subcube_330    (Fractional Phi_4(3.30), + 3pt_sum + Qraw + C×C + e0, NO subcube)
  - B4_feas_theta_3ptsum (Confirm infeasibility at vartheta, T=121.1522 > B1=119.9395)
Every solve has row-norm=1 on linear cones, x_scale=c_ref, and time_limit_secs=120.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import cvxpy as cp
import numpy as np
import scipy.sparse as sp
import scs

from run_d4_scs_suite import load_m4, unpack_min_eigs
from script import build_boolean_prob, build_fractional_prob
from solver_rlt_terw import THETA_C7

HERE = Path(__file__).resolve().parent
OUT_JSON = HERE / "d4_scs_final.json"


def solve_scs_bounded(prob: cp.Problem, *, eps=1e-6, max_iters=25000, time_limit=120.0, x_scale=1.0, label=""):
    t0 = time.perf_counter()
    data, _, _ = prob.get_problem_data(cp.SCS)
    A = sp.csr_matrix(data["A"], dtype=float)
    b = np.asarray(data["b"], dtype=float).copy()
    c = np.asarray(data["c"], dtype=float).copy()
    A.data[np.abs(A.data) < 1e-12] = 0.0
    A.eliminate_zeros()

    dims = data["dims"]
    nz = int(dims.zero)
    nl = int(dims.nonneg)
    s_dims = [int(x) for x in dims.psd]
    cones = {"z": nz, "l": nl, "s": s_dims}

    b_scaled = b / x_scale if x_scale != 1.0 else b.copy()
    n_lin = nz + nl
    row_scales = np.ones(A.shape[0], dtype=float)
    if n_lin > 0:
        row_max = np.asarray(np.abs(A[:n_lin]).max(axis=1).toarray()).ravel()
        nz_mask = row_max > 0.0
        row_scales[:n_lin][nz_mask] = row_max[nz_mask]
        A = sp.diags(1.0 / row_scales, format="csr") @ A
        b_scaled = b_scaled / row_scales

    c_norm = float(np.max(np.abs(c))) if c.size else 0.0
    c_scale = c_norm if c_norm > 0.0 else 1.0
    c_sc = c / c_scale
    obj_sense = -1.0 if isinstance(prob.objective, cp.Maximize) else 1.0
    obj_mult = obj_sense * c_scale * x_scale

    A_csc = A.tocsc()
    sol = scs.solve(
        {"A": A_csc, "b": b_scaled, "c": c_sc},
        cones,
        linear_solver=scs.LinearSolver.CPU_INDIRECT,
        eps_abs=eps,
        eps_rel=eps,
        max_iters=max_iters,
        time_limit_secs=time_limit,
        verbose=False,
        normalize=True,
        acceleration_lookback=20,
    )
    wall = time.perf_counter() - t0
    info = sol["info"]
    x_new = np.asarray(sol["x"], dtype=float)
    s_new = np.asarray(sol["s"], dtype=float)
    y_new = np.asarray(sol["y"], dtype=float)

    pobj = info["pobj"]
    dobj = info["dobj"]
    p_val = None if (pobj is None or not math.isfinite(pobj)) else float(obj_mult * pobj)
    d_val = None if (dobj is None or not math.isfinite(dobj)) else float(obj_mult * dobj)

    prim_res = A_csc @ x_new + s_new - b_scaled
    dual_res = A_csc.T @ y_new + c_sc
    max_eq = float(np.max(np.abs(prim_res[:nz]))) if nz > 0 else 0.0
    if nz > 0:
        max_eq = max(max_eq, float(np.max(np.abs(s_new[:nz]))))
    min_peig = unpack_min_eigs(s_new, s_dims, nz + nl)
    min_deig = unpack_min_eigs(y_new, s_dims, nz + nl)
    min_peig_orig = None if min_peig is None else float(min_peig * x_scale)

    infeas_cert = None
    if "infeasible" in str(info["status"]).lower():
        infeas_cert = {
            "b_dot_y": float(b_scaled @ y_new),
            "max_abs_ATy": float(np.max(np.abs(A_csc.T @ y_new))),
            "min_nonneg_y": float(np.min(y_new[nz:nz + nl])) if nl > 0 else 0.0,
            "min_dual_psd_eig": min_deig,
        }

    return {
        "label": label,
        "solver": "SCS_CPU_INDIRECT_ROWNORM",
        "status": str(info["status"]),
        "num_iters": int(info["iter"]),
        "wall_time_s": round(wall, 2),
        "primal_value": p_val,
        "dual_value": d_val,
        "scs_res_pri": float(info["res_pri"]),
        "scs_res_dual": float(info["res_dual"]),
        "scs_gap": float(info["gap"]),
        "max_eq_residual_norm": max_eq,
        "max_prim_res_norm": float(np.max(np.abs(prim_res))) if prim_res.size else 0.0,
        "max_dual_res_norm": float(np.max(np.abs(dual_res))) if dual_res.size else 0.0,
        "min_primal_eig_orig": min_peig_orig,
        "min_dual_eig": min_deig,
        "n_conic_vars": int(A_csc.shape[1]),
        "n_conic_rows": int(A_csc.shape[0]),
        "nnz_A": int(A_csc.nnz),
        "x_scale": x_scale,
        "infeas_cert": infeas_cert,
    }


def main():
    m4 = load_m4()
    out = {}
    c_th = float((THETA_C7 ** 4) / 2401.0)
    c_330 = float((3.30 ** 4) / 2401.0)

    runs = [
        ("F0_frac_theta_no3sum", "frac", c_th, 90.0, (THETA_C7, dict(use_terw=True, add_z_nonneg=True, add_mccormick=False, add_b0_eq=True, add_cc=True, add_edge0=True, add_tri=False, add_subcube=True, add_3pt_sum=False))),
        ("F0_frac_330_no3sum", "frac", c_330, 90.0, (3.30, dict(use_terw=True, add_z_nonneg=True, add_mccormick=False, add_lovasz_ineq=True, add_cc=True, add_edge0=True, add_tri=False, add_subcube=True, add_3pt_sum=False))),
        ("F1_comb_theta", "frac", c_th, 150.0, (THETA_C7, dict(use_terw=True, add_z_nonneg=True, add_mccormick=False, add_b0_eq=True, add_cc=True, add_edge0=True, add_tri=False, add_subcube=True, add_3pt_sum=True))),
        ("F2_comb_330", "frac", c_330, 150.0, (3.30, dict(use_terw=True, add_z_nonneg=True, add_mccormick=False, add_lovasz_ineq=True, add_cc=True, add_edge0=True, add_tri=False, add_subcube=True, add_3pt_sum=True))),
        ("F3_no_subcube_theta", "frac", c_th, 150.0, (THETA_C7, dict(use_terw=True, add_z_nonneg=True, add_mccormick=False, add_b0_eq=True, add_cc=True, add_edge0=True, add_tri=False, add_subcube=False, add_3pt_sum=True))),
        ("F4_no_subcube_330", "frac", c_330, 150.0, (3.30, dict(use_terw=True, add_z_nonneg=True, add_mccormick=False, add_lovasz_ineq=True, add_cc=True, add_edge0=True, add_tri=False, add_subcube=False, add_3pt_sum=True))),
        ("B4_feas_theta_3ptsum", "bool", c_th, 150.0, dict(mode="feas", rho_fixed=THETA_C7, use_terw=True, add_z_nonneg=True, add_mccormick=False, add_b0_eq=True, add_cc=True, add_edge0=True, add_tri=False, add_subcube=True, add_3pt_sum=True)),
        ("B5_feas_330_3ptsum", "bool", c_330, 150.0, dict(mode="feas", rho_fixed=3.30, use_terw=True, add_z_nonneg=True, add_mccormick=False, add_lovasz_ineq=True, add_cc=True, add_edge0=True, add_tri=False, add_subcube=True, add_3pt_sum=True)),
    ]

    for label, kind, xs, tlim, arg in runs:
        print(f"=== {label} (tl={tlim}s) ===", flush=True)
        if kind == "bool":
            p, _, _, _ = build_boolean_prob(m4, **arg)
        else:
            rho, kw = arg
            p, _, _, _ = build_fractional_prob(m4, rho, **kw)
        rec = solve_scs_bounded(p, eps=1e-6, max_iters=30000, time_limit=tlim, x_scale=xs, label=label)
        out[label] = rec
        print(
            f"  -> {rec['status']} ({rec['num_iters']} it, {rec['wall_time_s']}s): "
            f"p={rec['primal_value']}, d={rec['dual_value']}, gap={rec['scs_gap']:.2e}, "
            f"rp={rec['scs_res_pri']:.2e}, rd={rec['scs_res_dual']:.2e}, "
            f"peig={rec['min_primal_eig_orig']}, deig={rec['min_dual_eig']}, eq={rec['max_eq_residual_norm']}",
            flush=True,
        )
        if rec["infeas_cert"] is not None:
            print(f"     INFEAS: {rec['infeas_cert']}", flush=True)
        OUT_JSON.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    print("ALL FINAL BOUNDED RUNS DONE!", flush=True)


if __name__ == "__main__":
    main()
