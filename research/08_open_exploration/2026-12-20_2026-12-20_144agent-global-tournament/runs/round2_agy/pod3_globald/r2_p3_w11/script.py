#!/opt/homebrew/opt/python@3.15/bin/python3
"""r2_p3_w11 — d=4 Lasserre-2 / Terwilliger 3-pt + RLT-2 + C x C + Shor/PSD
+ edge-zero + triangle + subcube-alpha combined SDP on C_7^{boxtimes 4}.

Computes exact B_4-symmetry-reduced CLARABEL solutions for:
  1. Calibration suite (C_5^1, C_5^2, C_7^1, C_7^2, C_7^3, C_5^2 tight @ sqrt(5))
  2. Exact empirical verification on staged d=4 M=108 independent set witness
  3. d=4 2-point baselines (Buckets 25 & 26) at vartheta(C_7) and rho=3.30
  4. d=4 Boolean independent-set Terwilliger + RLT-2 + C x C + triangle + subcube-alpha
     (max T = alpha bound, plus feasibility at vartheta and rho=3.30)
  5. d=4 Fractional optimal-face Phi_4(vartheta) and Phi_4(3.30) with fractional 3-pt
     Terwilliger PSD blocks + RLT-2 + C x C + Shor/PSD + edge-zero (+ tri / subcube)
  6. Exact Lagrangian / conic duality_gap, min_dual_eig, max_eq_residual receipts.

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import clarabel
import cvxpy as cp
import numpy as np
import scipy.sparse as sp

from bd_sym import build_bd_irreps, build_symmetry_blocks
from solver_rlt_terw import (
    ALPHA_SUBCUBE_C7,
    SQRT5,
    THETA_C7,
    _pack_svec_to_sym_expr,
    build_2pt_constraints,
    build_orbit_model,
    is_edge_vec,
    orb2_key,
    verify_witness_moments,
)

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
WITNESS_D4_108 = REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"
OUT_JSON = HERE / "output.json"


def solve_clarabel_with_exact_receipt(
    prob: cp.Problem,
    psd_cons: list,
    eq_cons: list,
    ineq_cons: list,
    *,
    tol: float = 1e-8,
    max_iter: int = 200,
    label: str = "",
) -> dict:
    """Solve CVXPY problem via CLARABEL directly using get_problem_data so we
    obtain the EXACT conic objective values, duality_gap, primal/dual residuals,
    AND CVXPY-unpacked min_dual_eig / min_primal_eig / max_eq_residual.
    """
    t0 = time.perf_counter()
    # Solve through CVXPY's CLARABEL interface first to get exact unpacked constraint duals,
    # AND extract conic matrices to verify exact duality_gap = |p - d| / max(1, |p|).
    data, chain, inv_data = prob.get_problem_data(cp.CLARABEL)
    P = data["P"] if "P" in data else None
    q = data["c"]
    A = data["A"]
    b = data["b"]
    dims = data["dims"]

    # Build CLARABEL cones matching cvxpy's clarabel_conif.py mapping
    cones = []
    if dims.zero > 0:
        cones.append(clarabel.ZeroConeT(int(dims.zero)))
    if dims.nonneg > 0:
        cones.append(clarabel.NonnegativeConeT(int(dims.nonneg)))
    for s in dims.soc:
        cones.append(clarabel.SecondOrderConeT(int(s)))
    for s in dims.psd:
        cones.append(clarabel.PSDTriangleConeT(int(s)))
    if dims.exp > 0:
        for _ in range(int(dims.exp)):
            cones.append(clarabel.ExponentialConeT())

    if P is None:
        P_csc = sp.csc_matrix((len(q), len(q)))
    else:
        P_csc = sp.csc_matrix(P)
    A_csc = sp.csc_matrix(A)
    q_arr = np.asarray(q, dtype=float)
    b_arr = np.asarray(b, dtype=float)

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = tol
    settings.tol_gap_rel = tol
    settings.tol_feas = tol
    settings.max_iter = max_iter

    solver = clarabel.DefaultSolver(P_csc, q_arr, A_csc, b_arr, cones, settings)
    sol = solver.solve()
    wall = time.perf_counter() - t0

    status_str = str(sol.status)
    # Map CLARABEL status to CVXPY status strings
    status_map = {
        "Solved": "optimal",
        "AlmostSolved": "optimal_inaccurate",
        "PrimalInfeasible": "infeasible",
        "AlmostPrimalInfeasible": "infeasible_inaccurate",
        "DualInfeasible": "unbounded",
        "MaxIterations": "max_iter",
        "NumericalError": "numerical_error",
        "SolverStatus.Solved": "optimal",
        "SolverStatus.AlmostSolved": "optimal_inaccurate",
        "SolverStatus.PrimalInfeasible": "infeasible",
        "SolverStatus.AlmostPrimalInfeasible": "infeasible_inaccurate",
        "SolverStatus.DualInfeasible": "unbounded",
        "SolverStatus.MaxIterations": "max_iter",
        "SolverStatus.NumericalError": "numerical_error",
    }
    cvx_status = status_map.get(status_str, status_str.lower())

    p_obj_conic = float(sol.obj_val) if sol.obj_val is not None and math.isfinite(sol.obj_val) else None
    d_obj_conic = float(sol.obj_val_dual) if sol.obj_val_dual is not None and math.isfinite(sol.obj_val_dual) else None
    # Note: CVXPY Maximize(f) is negated to Minimize(-f) in conic form
    obj_sense = -1.0 if isinstance(prob.objective, cp.Maximize) else 1.0
    p_val = None if p_obj_conic is None else float(obj_sense * p_obj_conic)
    d_val = None if d_obj_conic is None else float(obj_sense * d_obj_conic)

    duality_gap = None
    if p_obj_conic is not None and d_obj_conic is not None:
        duality_gap = float(abs(p_obj_conic - d_obj_conic) / max(1.0, abs(p_obj_conic), abs(d_obj_conic)))

    # Unpack PSD dual/primal eigenvalues and primal residual directly from conic vectors sol.s and sol.z!
    # Cone order: zero (dims.zero), nonneg (dims.nonneg), soc, psd (dims.psd).
    x_sol = np.asarray(sol.x, dtype=float)
    s_sol = np.asarray(sol.s, dtype=float)
    z_sol = np.asarray(sol.z, dtype=float)

    # Exact conic feasibility residual: ||Ax + s - b||_inf and ||A^T z + c||_inf (since P=0)
    prim_res_vec = A_csc @ x_sol + s_sol - b_arr
    dual_res_vec = A_csc.T @ z_sol + q_arr
    if P_csc.nnz > 0:
        dual_res_vec = dual_res_vec + P_csc @ x_sol
    max_prim_res = float(np.max(np.abs(prim_res_vec))) if prim_res_vec.size > 0 else 0.0
    max_dual_res = float(np.max(np.abs(dual_res_vec))) if dual_res_vec.size > 0 else 0.0

    # Zero-cone equality residual
    nz = int(dims.zero)
    max_eq_res = float(np.max(np.abs(prim_res_vec[:nz]))) if nz > 0 else 0.0
    if nz > 0:
        # Also include s_sol[:nz] which should be 0
        eq_s = float(np.max(np.abs(s_sol[:nz])))
        max_eq_res = max(max_eq_res, eq_s)
    # Check nonneg cone violations
    nn = int(dims.nonneg)
    min_nonneg_s = float(np.min(s_sol[nz:nz + nn])) if nn > 0 else 0.0
    min_nonneg_z = float(np.min(z_sol[nz:nz + nn])) if nn > 0 else 0.0

    # Unpack PSD triangle cone blocks (CLARABEL uses upper-triangular packed with sqrt(2) on off-diag)
    off = nz + nn + sum(int(k) for k in dims.soc)
    min_primal_eig = math.inf
    min_dual_eig = math.inf
    for m_dim in dims.psd:
        m = int(m_dim)
        sz = m * (m + 1) // 2
        sv = s_sol[off:off + sz]
        zv = z_sol[off:off + sz]
        off += sz
        # CLARABEL PSDTriangleConeT stores UPPER triangle in COLUMN-major order (r <= c),
        # with off-diagonal entries multiplied by sqrt(2)!
        Sm = np.zeros((m, m), dtype=float)
        Zm = np.zeros((m, m), dtype=float)
        idx = 0
        inv_sqrt2 = 1.0 / math.sqrt(2.0)
        for c in range(m):
            for r in range(c + 1):
                if r == c:
                    Sm[r, c] = sv[idx]
                    Zm[r, c] = zv[idx]
                else:
                    Sm[r, c] = Sm[c, r] = sv[idx] * inv_sqrt2
                    Zm[r, c] = Zm[c, r] = zv[idx] * inv_sqrt2
                idx += 1
        ep = float(np.min(np.linalg.eigvalsh(Sm)))
        ed = float(np.min(np.linalg.eigvalsh(Zm)))
        if ep < min_primal_eig:
            min_primal_eig = ep
        if ed < min_dual_eig:
            min_dual_eig = ed

    # Also compute exact normalized primal infeasibility residual if infeasible:
    infeas_cert = None
    if cvx_status in ("infeasible", "infeasible_inaccurate"):
        # Farkas ray z satisfies: b^T z < 0, ||A^T z|| -> 0, z in K*
        bTz = float(b_arr @ z_sol)
        norm_ATz = float(np.max(np.abs(A_csc.T @ z_sol)))
        infeas_cert = {
            "b_dot_z": bTz,
            "max_abs_ATz": norm_ATz,
            "min_nonneg_z": min_nonneg_z,
            "min_dual_psd_eig": None if math.isinf(min_dual_eig) else min_dual_eig,
        }

    # Combine nonneg and PSD dual/primal min eigs for receipt
    rec = {
        "label": label,
        "solver": "CLARABEL",
        "status": cvx_status,
        "raw_status": status_str,
        "solve_time_s": round(float(sol.solve_time), 4),
        "wall_time_s": round(wall, 4),
        "num_iters": int(sol.iterations),
        "primal_value": p_val,
        "dual_value": d_val,
        "duality_gap": duality_gap,
        "max_eq_residual": max_eq_res,
        "max_prim_res": max_prim_res,
        "max_dual_res": max_dual_res,
        "min_primal_eig": None if math.isinf(min_primal_eig) else min_primal_eig,
        "min_dual_eig": None if math.isinf(min_dual_eig) else min_dual_eig,
        "min_nonneg_s": min_nonneg_s,
        "min_nonneg_z": min_nonneg_z,
        "n_conic_vars": int(len(q_arr)),
        "n_conic_rows": int(len(b_arr)),
        "psd_block_sizes": [int(x) for x in dims.psd],
        "infeas_cert": infeas_cert,
    }
    return rec


def build_boolean_prob(
    model: dict,
    *,
    mode: str = "max_T",
    rho_fixed: Optional[float] = None,
    use_terw: bool = True,
    add_z_nonneg: bool = True,
    add_mccormick: bool = True,
    add_rlt3_lb: bool = False,
    add_b0_eq: bool = False,
    add_lovasz_ineq: bool = False,
    add_cc: bool = False,
    add_edge0: bool = True,
    add_tri: bool = False,
    add_subcube: bool = False,
    add_3pt_sum: bool = False,
):
    q, d, n = model["q"], model["d"], model["n"]
    n_o2 = model["n_o2"]
    n_s_orbs = model["n_s_orbs"]
    n_t3 = model["n_t3"]
    s_orb_to_o2 = model["S_orb_to_o2"]

    a = cp.Variable(n_o2)
    z = cp.Variable(n_t3) if (use_terw and n_t3 > 0) else None

    if mode == "max_T":
        c_var = cp.Variable()
        c_expr = c_var
        T_expr = n * c_var
        obj = cp.Maximize(T_expr)
    else:
        assert rho_fixed is not None
        T_val = float(rho_fixed ** d)
        c_expr = T_val / float(n)
        T_expr = T_val
        obj = cp.Maximize(0)

    eq_cons = [a[0] == c_expr]
    ineq_cons = []
    psd_cons = []

    c2 = build_2pt_constraints(
        model, a, c_expr, T_expr,
        add_b0_eq=add_b0_eq,
        add_lovasz_ineq=add_lovasz_ineq,
        rho_fixed=rho_fixed,
        add_cc=add_cc,
        add_edge0=add_edge0,
        add_tri=add_tri,
        add_subcube=add_subcube,
    )
    for con in c2:
        if isinstance(con, cp.constraints.zero.Equality):
            eq_cons.append(con)
        elif isinstance(con, cp.constraints.psd.PSD):
            psd_cons.append(con)
        else:
            ineq_cons.append(con)

    if use_terw:
        u = cp.hstack([a[s_orb_to_o2], z]) if n_t3 > 0 else a[s_orb_to_o2]
        if add_z_nonneg and n_t3 > 0:
            ineq_cons.append(z >= 0)
        if add_mccormick and n_t3 > 0:
            oa = np.array([t[0] for t in model["t3_meta"]], dtype=np.int32)
            ob = np.array([t[1] for t in model["t3_meta"]], dtype=np.int32)
            oc = np.array([t[2] for t in model["t3_meta"]], dtype=np.int32)
            ineq_cons.append(z <= a[oa])
            ineq_cons.append(z <= a[ob])
            ineq_cons.append(z <= a[oc])
        if add_rlt3_lb and n_t3 > 0:
            oa = np.array([t[0] for t in model["t3_meta"]], dtype=np.int32)
            ob = np.array([t[1] for t in model["t3_meta"]], dtype=np.int32)
            oc = np.array([t[2] for t in model["t3_meta"]], dtype=np.int32)
            ineq_cons.append(z >= a[oa] + a[ob] - c_expr)
            ineq_cons.append(z >= a[oa] + a[oc] - c_expr)
            ineq_cons.append(z >= a[ob] + a[oc] - c_expr)
        if add_3pt_sum and mode == "feas":
            lhs = 2.0 * a[s_orb_to_o2] + (model["sum_S_mat"] @ z if n_t3 > 0 else 0.0)
            eq_cons.append(lhs == T_expr * a[s_orb_to_o2])

        triv_idx = model["triv_idx"]
        triv_signs = model["triv_signs"]
        for bi, bmap in enumerate(model["block_maps"]):
            m = bmap["m"]
            Bm = _pack_svec_to_sym_expr(bmap["C"] @ u, m)
            if bi == triv_idx:
                bvec = cp.multiply(triv_signs, a[s_orb_to_o2])
                top = cp.hstack([cp.reshape(c_expr, (1, 1), order="C"), cp.reshape(bvec, (1, m), order="C")])
                bot = cp.hstack([cp.reshape(bvec, (m, 1), order="C"), Bm])
                psd_cons.append(cp.vstack([top, bot]) >> 0)
            else:
                psd_cons.append(Bm >> 0)

    prob = cp.Problem(obj, eq_cons + ineq_cons + psd_cons)
    return prob, psd_cons, eq_cons, ineq_cons


def build_fractional_prob(
    model: dict,
    rho: float,
    *,
    use_terw: bool = False,
    add_z_nonneg: bool = True,
    add_mccormick: bool = True,
    add_rlt3_lb: bool = False,
    add_b0_eq: bool = False,
    add_lovasz_ineq: bool = False,
    add_cc: bool = False,
    add_edge0: bool = False,
    add_tri: bool = False,
    add_subcube: bool = False,
    add_3pt_sum: bool = False,
):
    q, d, n = model["q"], model["d"], model["n"]
    n_o2 = model["n_o2"]
    n_s_orbs = model["n_s_orbs"]
    n_t3 = model["n_t3"]
    s_orb_to_o2 = model["S_orb_to_o2"]
    T_val = float(rho ** d)
    c_val = T_val / float(n)

    a = cp.Variable(n_o2)
    eq_cons = []
    ineq_cons = []
    psd_cons = []

    c2 = build_2pt_constraints(
        model, a, c_val, T_val,
        add_b0_eq=add_b0_eq,
        add_lovasz_ineq=add_lovasz_ineq,
        rho_fixed=rho,
        add_cc=add_cc,
        add_edge0=add_edge0,
        add_tri=add_tri,
        add_subcube=add_subcube,
    )
    for con in c2:
        if isinstance(con, cp.constraints.zero.Equality):
            eq_cons.append(con)
        elif isinstance(con, cp.constraints.psd.PSD):
            psd_cons.append(con)
        else:
            ineq_cons.append(con)

    if use_terw:
        gamma0 = cp.Variable()
        gamma = cp.Variable(n_s_orbs)
        z = cp.Variable(n_t3) if n_t3 > 0 else None
        ineq_cons.append(gamma0 >= 0)
        ineq_cons.append(gamma0 <= a[0])
        ineq_cons.append(gamma >= 0)
        ineq_cons.append(gamma <= a[s_orb_to_o2])
        if add_z_nonneg and n_t3 > 0:
            ineq_cons.append(z >= 0)
        if add_mccormick and n_t3 > 0:
            oa = np.array([t[0] for t in model["t3_meta"]], dtype=np.int32)
            ob = np.array([t[1] for t in model["t3_meta"]], dtype=np.int32)
            oc = np.array([t[2] for t in model["t3_meta"]], dtype=np.int32)
            ineq_cons.append(z <= a[oa])
            ineq_cons.append(z <= a[ob])
            ineq_cons.append(z <= a[oc])
        if add_rlt3_lb and n_t3 > 0:
            oa = np.array([t[0] for t in model["t3_meta"]], dtype=np.int32)
            ob = np.array([t[1] for t in model["t3_meta"]], dtype=np.int32)
            oc = np.array([t[2] for t in model["t3_meta"]], dtype=np.int32)
            ineq_cons.append(z >= a[oa] + a[ob] - c_val)
            ineq_cons.append(z >= a[oa] + a[oc] - c_val)
            ineq_cons.append(z >= a[ob] + a[oc] - c_val)
        if add_3pt_sum:
            lhs = 2.0 * gamma + (model["sum_S_mat"] @ z if n_t3 > 0 else 0.0)
            eq_cons.append(lhs == T_val * a[s_orb_to_o2])

        u = cp.hstack([gamma, z]) if n_t3 > 0 else gamma
        triv_idx = model["triv_idx"]
        triv_signs = model["triv_signs"]
        for bi, bmap in enumerate(model["block_maps"]):
            m = bmap["m"]
            Bm = _pack_svec_to_sym_expr(bmap["C"] @ u, m)
            if bi == triv_idx:
                bvec = cp.multiply(triv_signs, gamma)
                top = cp.hstack([cp.reshape(gamma0, (1, 1), order="C"), cp.reshape(bvec, (1, m), order="C")])
                bot = cp.hstack([cp.reshape(bvec, (m, 1), order="C"), Bm])
                psd_cons.append(cp.vstack([top, bot]) >> 0)
            else:
                psd_cons.append(Bm >> 0)

    obj = cp.Maximize((n / T_val) * a[0])
    prob = cp.Problem(obj, eq_cons + ineq_cons + psd_cons)
    return prob, psd_cons, eq_cons, ineq_cons


def save_progress(results: dict):
    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")


def main():
    t_start = time.perf_counter()
    results = {
        "agent": "r2_p3_w11",
        "pod": "pod3_globald",
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "constants": {
            "vartheta_C7": THETA_C7,
            "vartheta_C7_pow4": THETA_C7 ** 4,
            "rho_330_pow4": 3.30 ** 4,
            "bucket27_lb_d4": (1.0 - (3.0 / 7.0) ** 4) * (THETA_C7 ** 4),
            "alpha_C7_d4_record": 108,
        },
        "calibration": {},
        "witness_check_d4_108": None,
        "d4_model_stats": {},
        "d4_2pt_baselines": {},
        "d4_boolean_sdp": {},
        "d4_fractional_phi_sdp": {},
    }

    # 1. Calibration suite (C_5^1, C_5^2, C_7^1, C_7^2, C_7^3)
    print("=== [1] Calibration suite ===")
    for q, d in ((5, 1), (5, 2), (7, 1), (7, 2), (7, 3)):
        m = build_orbit_model(q, d, indep_only=True)
        key = f"C{q}^{d}"
        prob, psds, eqs, ineqs = build_boolean_prob(
            m, mode="max_T", use_terw=True, add_z_nonneg=True, add_mccormick=True,
            add_cc=True, add_edge0=True, add_tri=True, add_subcube=(d >= 2),
        )
        rec = solve_clarabel_with_exact_receipt(prob, psds, eqs, ineqs, tol=1e-9, label=f"{key}_comb_maxT")
        results["calibration"][f"{key}_comb_maxT"] = rec
        print(f"  {key} comb_maxT: T={rec['primal_value']:.6f}, status={rec['status']}, gap={rec['duality_gap']:.2e}, min_d_eig={rec['min_dual_eig']:.2e}, eq={rec['max_eq_residual']:.2e}")
        if (q, d) == (5, 2):
            p52, ps52, eq52, in52 = build_boolean_prob(
                m, mode="feas", rho_fixed=SQRT5, use_terw=True, add_z_nonneg=True,
                add_mccormick=True, add_b0_eq=True, add_cc=True, add_edge0=True,
                add_tri=True, add_subcube=True, add_3pt_sum=True,
            )
            r52 = solve_clarabel_with_exact_receipt(p52, ps52, eq52, in52, tol=1e-9, label="C5^2_tight_sqrt5_feas")
            results["calibration"]["C5^2_tight_sqrt5_feas"] = r52
            print(f"  C5^2 tight sqrt(5) feas: status={r52['status']}, min_d_eig={r52['min_dual_eig']:.2e}, eq={r52['max_eq_residual']:.2e}")
    save_progress(results)

    # 2. Build C_7^4 model once
    print("\n=== [2] Building C_7^4 B_4-symmetry-reduced model ===")
    m4 = build_orbit_model(7, 4, indep_only=True)
    results["d4_model_stats"] = {
        "n_vertices": m4["n"],
        "n_S_nonnbhd": len(m4["S_verts"]),
        "n_o2_orbits": m4["n_o2"],
        "n_s_orbs": m4["n_s_orbs"],
        "n_t3_orbits": m4["n_t3"],
        "n_psd_blocks": len(m4["block_maps"]),
        "block_sizes": [b["m"] for b in m4["block_maps"]],
        "block_dims": [b["dim"] for b in m4["block_maps"]],
        "total_ut": sum(b["n_ut"] for b in m4["block_maps"]),
        "total_nnz": sum(b["C"].nnz for b in m4["block_maps"]),
        "sym_build_seconds": m4["sym_build_seconds"],
    }
    print("  stats:", results["d4_model_stats"], flush=True)
    save_progress(results)

    # 3. Verify staged M=108 independent-set witness across all 19 blocks
    assert WITNESS_D4_108.is_file(), f"Missing witness: {WITNESS_D4_108}"
    print("\n=== [3] Verifying M=108 witness across all 19 B_4 PSD blocks ===")
    wres = verify_witness_moments(m4, WITNESS_D4_108)
    results["witness_check_d4_108"] = wres
    print("  M=108:", wres, flush=True)
    save_progress(results)

    # 4. d=4 2-point baselines (Buckets 25 & 26)
    print("\n=== [4] d=4 2-point baselines (Buckets 25 & 26) ===")
    for tag, rho in (("theta", THETA_C7), ("330", 3.30)):
        is_th = (tag == "theta")
        configs = [
            ("base", dict(add_cc=False, add_edge0=False, add_tri=False, add_subcube=False)),
            ("cc", dict(add_cc=True, add_edge0=False, add_tri=False, add_subcube=False)),
            ("cc_e0", dict(add_cc=True, add_edge0=True, add_tri=False, add_subcube=False)),
            ("b25_b26", dict(add_cc=True, add_edge0=True, add_tri=True, add_subcube=True)),
        ]
        for cname, kw in configs:
            p, ps, eq, iq = build_fractional_prob(
                m4, rho, use_terw=False, add_b0_eq=is_th, add_lovasz_ineq=(not is_th), **kw
            )
            rec = solve_clarabel_with_exact_receipt(p, ps, eq, iq, tol=1e-9, label=f"d4_2pt_{cname}_{tag}")
            results["d4_2pt_baselines"][f"{cname}_{tag}"] = rec
            print(f"  2pt_{cname}_{tag}: phi={rec['primal_value']}, status={rec['status']}, gap={rec['duality_gap']:.2e}", flush=True)
    save_progress(results)

    # 5. d=4 Boolean independent-set Terwilliger + Bucket 25 + Bucket 26 SDPs
    print("\n=== [5] d=4 Boolean Terwilliger + RLT-2 + C x C + tri + subcube SDPs ===")
    bool_runs = [
        ("B1_terw_plain_maxT", dict(mode="max_T", use_terw=True, add_z_nonneg=False, add_mccormick=False, add_cc=False, add_edge0=True, add_tri=False, add_subcube=False)),
        ("B2_terw_plus_maxT", dict(mode="max_T", use_terw=True, add_z_nonneg=True, add_mccormick=True, add_cc=False, add_edge0=True, add_tri=False, add_subcube=False)),
        ("B3_comb_maxT", dict(mode="max_T", use_terw=True, add_z_nonneg=True, add_mccormick=True, add_cc=True, add_edge0=True, add_tri=True, add_subcube=True)),
        ("B4_comb_feas_theta", dict(mode="feas", rho_fixed=THETA_C7, use_terw=True, add_z_nonneg=True, add_mccormick=True, add_b0_eq=True, add_cc=True, add_edge0=True, add_tri=True, add_subcube=True, add_3pt_sum=True)),
        ("B5_comb_feas_330", dict(mode="feas", rho_fixed=3.30, use_terw=True, add_z_nonneg=True, add_mccormick=True, add_lovasz_ineq=True, add_cc=True, add_edge0=True, add_tri=True, add_subcube=True, add_3pt_sum=True)),
    ]
    for label, kw in bool_runs:
        print(f"  Solving {label} ...", flush=True)
        p, ps, eq, iq = build_boolean_prob(m4, **kw)
        rec = solve_clarabel_with_exact_receipt(p, ps, eq, iq, tol=1e-8, max_iter=200, label=label)
        if kw["mode"] == "max_T" and rec["primal_value"] is not None:
            rec["rho_opt"] = float(rec["primal_value"] ** 0.25)
        results["d4_boolean_sdp"][label] = rec
        print(f"    -> status={rec['status']}, val={rec['primal_value']}, gap={rec['duality_gap']}, min_d_eig={rec['min_dual_eig']}, eq={rec['max_eq_residual']}, time={rec['solve_time_s']}s", flush=True)
        save_progress(results)

    # 6. d=4 Fractional optimal-face Phi_4(vartheta) and Phi_4(3.30) with fractional 3-pt PSD blocks
    print("\n=== [6] d=4 Fractional Phi_4(vartheta) & Phi_4(3.30) + 3-pt PSD blocks ===")
    frac_runs = [
        ("F1_comb_theta", THETA_C7, dict(use_terw=True, add_z_nonneg=True, add_mccormick=True, add_b0_eq=True, add_cc=True, add_edge0=True, add_tri=True, add_subcube=True, add_3pt_sum=True)),
        ("F2_comb_330", 3.30, dict(use_terw=True, add_z_nonneg=True, add_mccormick=True, add_lovasz_ineq=True, add_cc=True, add_edge0=True, add_tri=True, add_subcube=True, add_3pt_sum=True)),
        ("F3_no_subcube_theta", THETA_C7, dict(use_terw=True, add_z_nonneg=True, add_mccormick=True, add_b0_eq=True, add_cc=True, add_edge0=True, add_tri=True, add_subcube=False, add_3pt_sum=True)),
        ("F4_no_subcube_330", 3.30, dict(use_terw=True, add_z_nonneg=True, add_mccormick=True, add_lovasz_ineq=True, add_cc=True, add_edge0=True, add_tri=True, add_subcube=False, add_3pt_sum=True)),
    ]
    for label, rho, kw in frac_runs:
        print(f"  Solving {label} ...", flush=True)
        p, ps, eq, iq = build_fractional_prob(m4, rho, **kw)
        rec = solve_clarabel_with_exact_receipt(p, ps, eq, iq, tol=1e-8, max_iter=200, label=label)
        results["d4_fractional_phi_sdp"][label] = rec
        print(f"    -> status={rec['status']}, phi={rec['primal_value']}, gap={rec['duality_gap']}, min_d_eig={rec['min_dual_eig']}, eq={rec['max_eq_residual']}, time={rec['solve_time_s']}s", flush=True)
        save_progress(results)

    results["total_wall_seconds"] = round(time.perf_counter() - t_start, 2)
    save_progress(results)
    print(f"\nALL DONE in {results['total_wall_seconds']}s! Wrote {OUT_JSON}")


if __name__ == "__main__":
    main()
