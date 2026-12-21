#!/opt/homebrew/opt/python@3.15/bin/python3
"""Complete d=4 combined SDP sweep using SCS CPU_INDIRECT with exact conic
residual & PSD min-eigenvalue receipts, cached m4, and incremental JSON saving.
"""
from __future__ import annotations

import json
import math
import pickle
import time
from pathlib import Path

import cvxpy as cp
import numpy as np
import scipy.sparse as sp
import scs

from script import build_boolean_prob, build_fractional_prob
from solver_rlt_terw import THETA_C7, build_orbit_model

HERE = Path(__file__).resolve().parent
CACHE_M4 = HERE / "_m4_cache.pkl"
OUT_JSON = HERE / "d4_scs_suite.json"


def load_m4():
    if CACHE_M4.is_file():
        with CACHE_M4.open("rb") as f:
            return pickle.load(f)
    m4 = build_orbit_model(7, 4, indep_only=True)
    with CACHE_M4.open("wb") as f:
        pickle.dump(m4, f, protocol=pickle.HIGHEST_PROTOCOL)
    return m4


def unpack_min_eigs(vec: np.ndarray, dims_psd: list[int], offset: int) -> float | None:
    """Unpack SCS lower-triangular column-major svec (sqrt(2) on off-diag) and return min eig."""
    if not dims_psd:
        return None
    inv_s2 = 1.0 / math.sqrt(2.0)
    min_ev = math.inf
    off = offset
    for m_raw in dims_psd:
        m = int(m_raw)
        sz = m * (m + 1) // 2
        v = vec[off:off + sz]
        off += sz
        M = np.zeros((m, m), dtype=float)
        idx = 0
        # SCS stores LOWER triangle in column-major order (r >= c)
        for c in range(m):
            for r in range(c, m):
                if r == c:
                    M[r, c] = v[idx]
                else:
                    M[r, c] = M[c, r] = v[idx] * inv_s2
                idx += 1
        ev = float(np.min(np.linalg.eigvalsh(M)))
        if ev < min_ev:
            min_ev = ev
    return None if math.isinf(min_ev) else min_ev


def solve_scs_conic(prob: cp.Problem, *, eps: float = 1e-6, max_iters: int = 20000, label: str = "") -> dict:
    t0 = time.perf_counter()
    data, _, _ = prob.get_problem_data(cp.SCS)
    A = sp.csc_matrix(data["A"])
    b = np.asarray(data["b"], dtype=float)
    c = np.asarray(data["c"], dtype=float)
    A.data[np.abs(A.data) < 1e-12] = 0.0
    A.eliminate_zeros()

    dims = data["dims"]
    nz = int(dims.zero)
    nl = int(dims.nonneg)
    s_dims = [int(x) for x in dims.psd]
    cones = {"z": nz, "l": nl, "s": s_dims}

    c_norm = float(np.max(np.abs(c))) if c.size else 0.0
    scale = c_norm if c_norm > 1.0 else 1.0
    c_sc = c / scale
    obj_sense = -1.0 if isinstance(prob.objective, cp.Maximize) else 1.0

    sol = scs.solve(
        {"A": A, "b": b, "c": c_sc},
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
    x = np.asarray(sol["x"], dtype=float)
    s = np.asarray(sol["s"], dtype=float)
    y = np.asarray(sol["y"], dtype=float)

    pobj = info["pobj"]
    dobj = info["dobj"]
    p_val = None if (pobj is None or not math.isfinite(pobj)) else float(obj_sense * pobj * scale)
    d_val = None if (dobj is None or not math.isfinite(dobj)) else float(obj_sense * dobj * scale)

    # Exact conic residuals (independent of SCS info dict!)
    prim_res = A @ x + s - b
    dual_res = A.T @ y + c_sc
    max_eq_res = float(np.max(np.abs(prim_res[:nz]))) if nz > 0 else 0.0
    if nz > 0:
        max_eq_res = max(max_eq_res, float(np.max(np.abs(s[:nz]))))
    max_prim_res = float(np.max(np.abs(prim_res))) if prim_res.size else 0.0
    max_dual_res = float(np.max(np.abs(dual_res))) if dual_res.size else 0.0
    min_peig = unpack_min_eigs(s, s_dims, nz + nl)
    min_deig = unpack_min_eigs(y, s_dims, nz + nl)
    min_nn_s = float(np.min(s[nz:nz + nl])) if nl > 0 else 0.0
    min_nn_y = float(np.min(y[nz:nz + nl])) if nl > 0 else 0.0

    # For infeasible problems check Farkas ray y: b^T y < 0, A^T y -> 0
    infeas_cert = None
    if "infeasible" in str(info["status"]).lower():
        infeas_cert = {
            "b_dot_y": float(b @ y),
            "max_abs_ATy": float(np.max(np.abs(A.T @ y))),
            "min_nonneg_y": min_nn_y,
            "min_dual_psd_eig": min_deig,
        }

    return {
        "label": label,
        "solver": "SCS_CPU_INDIRECT",
        "status": str(info["status"]),
        "num_iters": int(info["iter"]),
        "wall_time_s": round(wall, 2),
        "solve_time_ms": round(float(info["solve_time"]), 1),
        "primal_value": p_val,
        "dual_value": d_val,
        "scs_res_pri": float(info["res_pri"]),
        "scs_res_dual": float(info["res_dual"]),
        "scs_gap": float(info["gap"]),
        "max_eq_residual": max_eq_res,
        "max_prim_res": max_prim_res,
        "max_dual_res": max_dual_res,
        "min_primal_eig": min_peig,
        "min_dual_eig": min_deig,
        "min_nonneg_s": min_nn_s,
        "min_nonneg_y": min_nn_y,
        "n_conic_vars": int(A.shape[1]),
        "n_conic_rows": int(A.shape[0]),
        "nnz_A": int(A.nnz),
        "c_scale": scale,
        "infeas_cert": infeas_cert,
    }


def main():
    m4 = load_m4()
    out = {}
    if OUT_JSON.is_file():
        out = json.loads(OUT_JSON.read_text(encoding="utf-8"))

    # Focus on the sharpest & most diagnostic variants (10k-15k iters ~2-3 min each, skip already done!)
    runs = [
        ("B1_terw_plain_maxT", "bool", 12000, dict(mode="max_T", use_terw=True, add_z_nonneg=False, add_mccormick=False, add_cc=False, add_edge0=True, add_tri=False, add_subcube=False)),
        ("B2_terw_z0_maxT", "bool", 12000, dict(mode="max_T", use_terw=True, add_z_nonneg=True, add_mccormick=False, add_cc=False, add_edge0=True, add_tri=False, add_subcube=False)),
        ("B3_comb_nomc_maxT", "bool", 20000, dict(mode="max_T", use_terw=True, add_z_nonneg=True, add_mccormick=False, add_cc=True, add_edge0=True, add_tri=True, add_subcube=True)),
        ("B4_feas_theta_3ptsum", "bool", 15000, dict(mode="feas", rho_fixed=THETA_C7, use_terw=True, add_z_nonneg=True, add_mccormick=False, add_b0_eq=True, add_cc=True, add_edge0=True, add_tri=True, add_subcube=True, add_3pt_sum=True)),
        ("B5_feas_330_3ptsum", "bool", 15000, dict(mode="feas", rho_fixed=3.30, use_terw=True, add_z_nonneg=True, add_mccormick=False, add_lovasz_ineq=True, add_cc=True, add_edge0=True, add_tri=True, add_subcube=True, add_3pt_sum=True)),
        ("F1_comb_theta", "frac", 15000, (THETA_C7, dict(use_terw=True, add_z_nonneg=True, add_mccormick=False, add_b0_eq=True, add_cc=True, add_edge0=True, add_tri=True, add_subcube=True, add_3pt_sum=True))),
        ("F2_comb_330", "frac", 15000, (3.30, dict(use_terw=True, add_z_nonneg=True, add_mccormick=False, add_lovasz_ineq=True, add_cc=True, add_edge0=True, add_tri=True, add_subcube=True, add_3pt_sum=True))),
        ("F3_no_subcube_theta", "frac", 15000, (THETA_C7, dict(use_terw=True, add_z_nonneg=True, add_mccormick=False, add_b0_eq=True, add_cc=True, add_edge0=True, add_tri=True, add_subcube=False, add_3pt_sum=True))),
        ("F4_no_subcube_330", "frac", 15000, (3.30, dict(use_terw=True, add_z_nonneg=True, add_mccormick=False, add_lovasz_ineq=True, add_cc=True, add_edge0=True, add_tri=True, add_subcube=False, add_3pt_sum=True))),
    ]

    for label, kind, mit, arg in runs:
        if label in out:
            print(f"Skipping {label} (already in JSON)", flush=True)
            continue
        print(f"=== SCS {label} (max_iters={mit}) ===", flush=True)
        if kind == "bool":
            p, _, _, _ = build_boolean_prob(m4, **arg)
        else:
            rho, kw = arg
            p, _, _, _ = build_fractional_prob(m4, rho, **kw)
        rec = solve_scs_conic(p, eps=1e-6, max_iters=mit, label=label)
        if kind == "bool" and arg.get("mode") == "max_T" and rec["primal_value"] is not None and rec["primal_value"] > 0:
            rec["rho_opt"] = float(rec["primal_value"] ** 0.25)
        out[label] = rec
        print(f"  -> {rec['status']} ({rec['num_iters']} it, {rec['wall_time_s']}s): "
              f"p={rec['primal_value']}, d={rec['dual_value']}, gap={rec['scs_gap']:.2e}, "
              f"rp={rec['scs_res_pri']:.2e}, rd={rec['scs_res_dual']:.2e}, "
              f"peig={rec['min_primal_eig']}, deig={rec['min_dual_eig']}, eq={rec['max_eq_residual']}", flush=True)
        OUT_JSON.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    print("ALL SCS SUITE DONE!", flush=True)


if __name__ == "__main__":
    main()
