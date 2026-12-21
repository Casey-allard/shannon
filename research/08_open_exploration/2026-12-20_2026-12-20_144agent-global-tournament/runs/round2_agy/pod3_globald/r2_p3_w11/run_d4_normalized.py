#!/opt/homebrew/opt/python@3.15/bin/python3
"""Row-normalized (||row||_inf = 1 on zero/nonneg cones) + c-rescaled
d=4 combined SDP solver using SCS CPU_INDIRECT.

Eliminates the 376:1 C×C/subcube/sum row-scale disparity and ~10^3 variable-scale
disparity without changing the feasible set, objective, or dual/Farkas certificates.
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
OUT_JSON = HERE / "d4_scs_normalized.json"


def solve_scs_normalized(
    prob: cp.Problem,
    *,
    eps: float = 1e-6,
    max_iters: int = 20000,
    x_scale: float = 1.0,
    label: str = "",
) -> dict:
    """Solve conic form with exact row normalization on zero/nonneg cones and objective scaling."""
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

    # Exact variable rescaling: x_orig = x_scale * x_new  (so x_new is O(1)!)
    b_scaled = b / x_scale if x_scale != 1.0 else b.copy()

    # Exact row equilibration on linear cones (zero + nonneg ONLY; keep PSD blocks isometric!)
    n_lin = nz + nl
    row_scales = np.ones(A.shape[0], dtype=float)
    if n_lin > 0:
        A_lin = A[:n_lin]
        row_max = np.asarray(np.abs(A_lin).max(axis=1).toarray()).ravel()
        # Only rescale nonzero rows
        nz_mask = row_max > 0.0
        row_scales[:n_lin][nz_mask] = row_max[nz_mask]
        D_inv = sp.diags(1.0 / row_scales, format="csr")
        A = D_inv @ A
        b_scaled = b_scaled / row_scales

    # Also scale objective vector so max|c| = 1.0 (if nonzero)
    c_norm = float(np.max(np.abs(c))) if c.size else 0.0
    c_scale = c_norm if c_norm > 0.0 else 1.0
    c_sc = c / c_scale
    obj_sense = -1.0 if isinstance(prob.objective, cp.Maximize) else 1.0
    # True objective value = obj_sense * (c_scale * x_scale) * pobj_scaled
    obj_mult = obj_sense * c_scale * x_scale

    A_csc = A.tocsc()
    sol = scs.solve(
        {"A": A_csc, "b": b_scaled, "c": c_sc},
        cones,
        linear_solver=scs.LinearSolver.CPU_INDIRECT,
        eps_abs=eps,
        eps_rel=eps,
        max_iters=max_iters,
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

    # Check BOTH normalized residuals AND unscaled original-problem residuals!
    prim_res_norm = A_csc @ x_new + s_new - b_scaled
    dual_res_norm = A_csc.T @ y_new + c_sc
    max_eq_norm = float(np.max(np.abs(prim_res_norm[:nz]))) if nz > 0 else 0.0
    if nz > 0:
        max_eq_norm = max(max_eq_norm, float(np.max(np.abs(s_new[:nz]))))
    min_peig_scaled = unpack_min_eigs(s_new, s_dims, nz + nl)
    min_deig_scaled = unpack_min_eigs(y_new, s_dims, nz + nl)
    min_peig_orig = None if min_peig_scaled is None else float(min_peig_scaled * x_scale)

    infeas_cert = None
    if "infeasible" in str(info["status"]).lower():
        bTy = float(b_scaled @ y_new)
        ATy = float(np.max(np.abs(A_csc.T @ y_new)))
        infeas_cert = {
            "b_dot_y": bTy,
            "max_abs_ATy": ATy,
            "min_nonneg_y": float(np.min(y_new[nz:nz + nl])) if nl > 0 else 0.0,
            "min_dual_psd_eig": min_deig_scaled,
        }

    return {
        "label": label,
        "solver": "SCS_CPU_INDIRECT_ROWNORM",
        "status": str(info["status"]),
        "num_iters": int(info["iter"]),
        "wall_time_s": round(wall, 2),
        "solve_time_ms": round(float(info["solve_time"]), 1),
        "primal_value": p_val,
        "dual_value": d_val,
        "scs_res_pri": float(info["res_pri"]),
        "scs_res_dual": float(info["res_dual"]),
        "scs_gap": float(info["gap"]),
        "max_eq_residual_norm": max_eq_norm,
        "max_prim_res_norm": float(np.max(np.abs(prim_res_norm))) if prim_res_norm.size else 0.0,
        "max_dual_res_norm": float(np.max(np.abs(dual_res_norm))) if dual_res_norm.size else 0.0,
        "min_primal_eig_orig": min_peig_orig,
        "min_dual_eig": min_deig_scaled,
        "n_conic_vars": int(A_csc.shape[1]),
        "n_conic_rows": int(A_csc.shape[0]),
        "nnz_A": int(A_csc.nnz),
        "x_scale": x_scale,
        "infeas_cert": infeas_cert,
    }


def main():
    m4 = load_m4()
    out = {}
    if OUT_JSON.is_file():
        out = json.loads(OUT_JSON.read_text(encoding="utf-8"))

    c_th = float((THETA_C7 ** 4) / 2401.0)
    c_330 = float((3.30 ** 4) / 2401.0)

    # First: FAST row-normalized B3, B4, B5, F1, F2, F3, F4 (12000 iters ~2.5 min each!)
    runs = [
        ("B3_b25_b26_maxT", "bool", c_th, 1e-6, 15000, dict(mode="max_T", use_terw=True, add_z_nonneg=True, add_mccormick=False, add_cc=True, add_edge0=True, add_tri=False, add_subcube=True)),
        ("B4_feas_theta_3ptsum", "bool", c_th, 1e-6, 15000, dict(mode="feas", rho_fixed=THETA_C7, use_terw=True, add_z_nonneg=True, add_mccormick=False, add_b0_eq=True, add_cc=True, add_edge0=True, add_tri=False, add_subcube=True, add_3pt_sum=True)),
        ("B5_feas_330_3ptsum", "bool", c_330, 1e-6, 15000, dict(mode="feas", rho_fixed=3.30, use_terw=True, add_z_nonneg=True, add_mccormick=False, add_lovasz_ineq=True, add_cc=True, add_edge0=True, add_tri=False, add_subcube=True, add_3pt_sum=True)),
        ("F1_comb_theta", "frac", c_th, 1e-6, 15000, (THETA_C7, dict(use_terw=True, add_z_nonneg=True, add_mccormick=False, add_b0_eq=True, add_cc=True, add_edge0=True, add_tri=False, add_subcube=True, add_3pt_sum=True))),
        ("F2_comb_330", "frac", c_330, 1e-6, 15000, (3.30, dict(use_terw=True, add_z_nonneg=True, add_mccormick=False, add_lovasz_ineq=True, add_cc=True, add_edge0=True, add_tri=False, add_subcube=True, add_3pt_sum=True))),
        ("F3_no_subcube_theta", "frac", c_th, 1e-6, 15000, (THETA_C7, dict(use_terw=True, add_z_nonneg=True, add_mccormick=False, add_b0_eq=True, add_cc=True, add_edge0=True, add_tri=False, add_subcube=False, add_3pt_sum=True))),
        ("F4_no_subcube_330", "frac", c_330, 1e-6, 15000, (3.30, dict(use_terw=True, add_z_nonneg=True, add_mccormick=False, add_lovasz_ineq=True, add_cc=True, add_edge0=True, add_tri=False, add_subcube=False, add_3pt_sum=True))),
    ]

    for label, kind, xs, eps, mit, arg in runs:
        if label in out:
            print(f"Skipping {label}", flush=True)
            continue
        print(f"=== {label} (x_scale={xs:.5f}, max_it={mit}) ===", flush=True)
        if kind == "bool":
            p, _, _, _ = build_boolean_prob(m4, **arg)
        else:
            rho, kw = arg
            p, _, _, _ = build_fractional_prob(m4, rho, **kw)
        rec = solve_scs_normalized(p, eps=eps, max_iters=mit, x_scale=xs, label=label)
        if kind == "bool" and arg.get("mode") == "max_T" and rec["primal_value"] is not None and rec["primal_value"] > 0:
            rec["rho_opt"] = float(rec["primal_value"] ** 0.25)
        out[label] = rec
        print(
            f"  -> {rec['status']} ({rec['num_iters']} it, {rec['wall_time_s']}s): "
            f"p={rec['primal_value']}, d={rec['dual_value']}, gap={rec['scs_gap']:.2e}, "
            f"rp={rec['scs_res_pri']:.2e}, rd={rec['scs_res_dual']:.2e}, "
            f"peig={rec['min_primal_eig_orig']}, deig={rec['min_dual_eig']}, eq={rec['max_eq_residual_norm']}",
            flush=True,
        )
        if rec["infeas_cert"] is not None:
            print(f"     INFEAS CERT: {rec['infeas_cert']}", flush=True)
        OUT_JSON.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    print("ALL NORMALIZED SCS DONE!", flush=True)


if __name__ == "__main__":
    main()
