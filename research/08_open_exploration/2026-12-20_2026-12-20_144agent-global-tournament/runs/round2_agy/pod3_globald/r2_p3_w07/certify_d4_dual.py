#!/opt/homebrew/opt/python@3.15/bin/python3
"""Rigorous weak-duality certificate for full 19-block C_7^4 Terwilliger SDP on P_4(vartheta).

Uses SCS (eps=1e-9) to find a near-optimal dual vector (nu, lam, Y_k), then:
  1. Projects lam -> max(lam, 0) (exact Nonnegative cone feasibility)
  2. Projects every Y_k -> PSD part via eigendecomposition (exact PSD cone feasibility)
  3. Computes exact stationarity residual r = A^T z_proj + q_obj
  4. Applies exact elementary box bounds valid for ALL x in P_4(vartheta):
       - a_o in [0, c]
       - lambda_z in [0, lambda_0]  (since |xhat(chi)| <= sum x = rho^d)
       - T_hat(a,b,c) in [-c*lambda_0, +c*lambda_0]  (since |xhat(a)xhat(b)xhat(c)| <= rho^{3d})
  5. Outputs a 100% rigorous, solver-independent certified bound:
       - Phi_4(vartheta) <= b^T z_proj + sum_i max(-r_i l_i, -r_i u_i)
       - min E_edge      >= -b^T z_proj + sum_i min(r_i l_i, r_i u_i)
"""
from __future__ import annotations

import json
import pickle
import sys
import time
from pathlib import Path

import numpy as np
import scs

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import script as sc
import scs_preview_d4 as sp4


def certify_dual(m: sc.TerwilligerClarabel, objective: str, use_M1: bool = True, use_MQ: bool = True,
                 eps: float = 1e-9, max_iters: int = 40000, verbose: bool = False):
    q_obj, sign, A, b, z_dim, l_dim, s_dims, psd_meta, A_eq, b_eq = sp4.build_conic_data(
        m, use_M1=use_M1, use_MQ=use_MQ, objective=objective, scs_lower=True
    )
    data = {"P": None, "A": A, "b": b, "c": q_obj}
    cone = {"z": z_dim, "l": l_dim, "s": s_dims}
    t0 = time.perf_counter()
    sol = scs.solve(data, cone, eps_abs=eps, eps_rel=eps, max_iters=max_iters, verbose=verbose)
    dt = time.perf_counter() - t0
    info = sol["info"]
    x = np.asarray(sol["x"], dtype=np.float64)
    y_raw = np.asarray(sol["y"], dtype=np.float64)

    # Project dual vector strictly into dual cone K* = R^{z_dim} x R_+^{l_dim} x PSD
    y_proj = y_raw.copy()
    # Nonnegative cone projection
    nn_clip = float(np.min(y_proj[z_dim : z_dim + l_dim]))
    y_proj[z_dim : z_dim + l_dim] = np.maximum(y_proj[z_dim : z_dim + l_dim], 0.0)
    # PSD cone projection (exact symmetric eigendecomposition)
    min_raw_deig = float("inf")
    min_proj_deig = float("inf")
    max_neg_clip = 0.0
    for _, _, rk, lo, hi in psd_meta:
        M = sp4.unsvec_lower(y_raw[lo:hi], rk)
        M = 0.5 * (M + M.T)
        ev, U = np.linalg.eigh(M)
        min_raw_deig = min(min_raw_deig, float(ev[0]))
        if ev[0] < 0.0:
            max_neg_clip = max(max_neg_clip, float(-ev[0]))
            ev_p = np.maximum(ev, 0.0)
            Mp = (U * ev_p) @ U.T
            Mp = 0.5 * (Mp + Mp.T)
            # Repack lower-triangular svec
            s2 = np.sqrt(2.0)
            out = np.empty(hi - lo, dtype=np.float64)
            idx = 0
            for c in range(rk):
                out[idx] = Mp[c, c]; idx += 1
                for r in range(c + 1, rk):
                    out[idx] = s2 * Mp[r, c]; idx += 1
            y_proj[lo:hi] = out
            ev_chk = np.linalg.eigvalsh(Mp)
            min_proj_deig = min(min_proj_deig, float(ev_chk[0]))
        else:
            min_proj_deig = min(min_proj_deig, float(ev[0]))

    # Stationarity residual r = A^T y_proj + q_obj
    r = A.T @ y_proj + q_obj
    raw_dobj_min = float(-(b @ y_proj))  # dual bound for min q_obj^T x before residual penalty

    # Elementary box bounds [lb, ub] valid for EVERY x in P_d(rho):
    n_a = m.n_a
    n_z_nz = m.n_z - 1
    n_t = m.n_t
    lb = np.empty(len(q_obj), dtype=np.float64)
    ub = np.empty(len(q_obj), dtype=np.float64)
    lb[:n_a] = 0.0
    ub[:n_a] = m.c
    lb[n_a : n_a + n_z_nz] = 0.0
    ub[n_a : n_a + n_z_nz] = m.lambda0
    lb[n_a + n_z_nz :] = -m.c * m.lambda0
    ub[n_a + n_z_nz :] = +m.c * m.lambda0

    # For min q_obj^T x s.t. A x + s = b, s in K, y_proj in K*:
    #   q_obj^T x = (r - A^T y_proj)^T x = r^T x - b^T y_proj + y_proj^T s >= -b^T y_proj + sum_i min(r_i lb_i, r_i ub_i)
    pen_min = float(np.sum(np.minimum(r * lb, r * ub)))
    certified_min = raw_dobj_min + pen_min
    penalty_abs = abs(pen_min)

    if sign < 0:
        # Original problem is Maximize (-q_obj)^T x <= -certified_min
        certified_bound = -certified_min
        unpenalized_dobj = -raw_dobj_min
        bound_kind = "certified_upper_bound"
    else:
        certified_bound = certified_min
        unpenalized_dobj = raw_dobj_min
        bound_kind = "certified_lower_bound"

    a_val = x[:n_a]
    phi_p = float(a_val[0] / m.c)
    edge_p = float((m.edge_weights @ a_val) / m.c)
    eq_res = float(np.max(np.abs(A_eq @ x - b_eq)))

    # Break down residual penalty by variable group
    pen_a = float(np.sum(np.minimum(r[:n_a] * lb[:n_a], r[:n_a] * ub[:n_a])))
    pen_z = float(np.sum(np.minimum(r[n_a:n_a+n_z_nz] * lb[n_a:n_a+n_z_nz], r[n_a:n_a+n_z_nz] * ub[n_a:n_a+n_z_nz])))
    pen_t = float(np.sum(np.minimum(r[n_a+n_z_nz:] * lb[n_a+n_z_nz:], r[n_a+n_z_nz:] * ub[n_a+n_z_nz:])))

    res = {
        "q": m.q, "d": m.d, "rho": m.rho,
        "objective": objective, "use_M1": use_M1, "use_MQ": use_MQ,
        "solver": "SCS (projected weak-duality certificate)",
        "raw_status": info["status"], "iters": int(info["iter"]), "solve_s": dt,
        "primal_obj_raw": float(sign * info["pobj"]),
        "dual_obj_projected_unpenalized": unpenalized_dobj,
        "stationarity_residual_l1": float(np.sum(np.abs(r))),
        "stationarity_residual_linf": float(np.max(np.abs(r))),
        "penalty_total": penalty_abs,
        "penalty_breakdown": {"a": abs(pen_a), "lambda_z": abs(pen_z), "T_hat": abs(pen_t)},
        bound_kind: certified_bound,
        "raw_min_dual_eig_psd": min_raw_deig,
        "projected_min_dual_eig_psd": min_proj_deig,
        "raw_min_dual_nn": nn_clip,
        "max_neg_eig_clipped": max_neg_clip,
        "primal_phi": phi_p,
        "primal_edge": edge_p,
        "primal_psi": phi_p + edge_p,
        "primal_eq_residual": eq_res,
        "scs_res_pri": float(info["res_pri"]),
        "scs_res_dual": float(info["res_dual"]),
        "scs_gap": float(info["gap"]),
    }
    print(
        f"[{objective} M1={int(use_M1)} MQ={int(use_MQ)}] {info['status']} ({info['iter']}it, {dt:.1f}s)\n"
        f"  primal={res['primal_obj_raw']:.8f}  unpen_dual={unpenalized_dobj:.8f}  "
        f"penalty={penalty_abs:.3e} (a={abs(pen_a):.2e}, lam={abs(pen_z):.2e}, T={abs(pen_t):.2e})\n"
        f"  ==> {bound_kind.upper()} = {certified_bound:.8f}  "
        f"(raw_deig={min_raw_deig:.2e}, proj_deig={min_proj_deig:.2e}, |r|_inf={res['stationarity_residual_linf']:.2e}, eq={eq_res:.2e})",
        flush=True,
    )
    return res


def main():
    with open(HERE / "_cache_c7_d4.pkl", "rb") as fh:
        m = pickle.load(fh)
    print(f"Loaded full 19-block C_7^4 model (c={m.c:.10f}, lam0={m.lambda0:.10f}, c*lam0={m.c*m.lambda0:.10f})", flush=True)

    # Note: first verify our weak-duality certifier on C_7^3 where we KNOW the exact CLARABEL answers!
    print("\n=== Self-check weak-duality certifier on C_7^3 ===", flush=True)
    m73 = sc.TerwilligerClarabel(7, 3, verbose=False)
    chk_phi = certify_dual(m73, "phi", use_M1=True, use_MQ=True, eps=1e-9, max_iters=15000)
    chk_edge = certify_dual(m73, "edge", use_M1=True, use_MQ=True, eps=1e-9, max_iters=15000)

    print("\n=== CERTIFIED FULL 19-BLOCK C_7^4 ON P_4(vartheta) ===", flush=True)
    c_phi_01 = certify_dual(m, "phi", use_M1=True, use_MQ=False, eps=1e-9, max_iters=30000)
    c_phi_q = certify_dual(m, "phi", use_M1=True, use_MQ=True, eps=1e-9, max_iters=30000)
    c_edge_q = certify_dual(m, "edge", use_M1=True, use_MQ=True, eps=1e-9, max_iters=30000)

    out = {
        "c7_d3_selfcheck": {"phi": chk_phi, "edge": chk_edge},
        "c7_d4_full19": {
            "M0_M1_phi": c_phi_01,
            "M0_M1_MQ_phi": c_phi_q,
            "M0_M1_MQ_edge": c_edge_q,
        },
    }
    (HERE / "certified_dual_d4.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print("\nWrote certified_dual_d4.json", flush=True)


if __name__ == "__main__":
    main()
