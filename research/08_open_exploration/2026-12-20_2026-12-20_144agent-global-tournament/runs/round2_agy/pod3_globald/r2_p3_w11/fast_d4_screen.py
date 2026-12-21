#!/opt/homebrew/opt/python@3.15/bin/python3
"""Fast cached d=4 screening with SCS (for immediate landscape) + rescaled CLARABEL benchmark."""
from __future__ import annotations

import json
import math
import pickle
import time
from pathlib import Path

import cvxpy as cp
import numpy as np

from script import build_boolean_prob, build_fractional_prob, solve_clarabel_with_exact_receipt
from solver_rlt_terw import THETA_C7, build_orbit_model

HERE = Path(__file__).resolve().parent
CACHE_M4 = HERE / "_m4_cache.pkl"
OUT_SCS = HERE / "d4_scs_screen.json"


def load_or_build_m4():
    if CACHE_M4.is_file():
        t0 = time.perf_counter()
        with CACHE_M4.open("rb") as f:
            m4 = pickle.load(f)
        print(f"Loaded m4 cache in {time.perf_counter() - t0:.2f}s", flush=True)
        return m4
    print("Building m4 (C_7^4) ...", flush=True)
    m4 = build_orbit_model(7, 4, indep_only=True)
    with CACHE_M4.open("wb") as f:
        pickle.dump(m4, f, protocol=pickle.HIGHEST_PROTOCOL)
    print(f"Built & cached m4 in {m4['sym_build_seconds']}s", flush=True)
    return m4


def solve_scs(prob, psds, eqs, ineqs, eps=1e-6, max_iters=15000, label=""):
    t0 = time.perf_counter()
    prob.solve(solver=cp.SCS, eps=eps, max_iters=max_iters, verbose=False, normalize=True, acceleration_lookback=20)
    wall = time.perf_counter() - t0
    min_peig = math.inf
    min_deig = math.inf
    for con in psds:
        pv = con.args[0].value
        if pv is not None:
            pv = 0.5 * (pv + pv.T)
            min_peig = min(min_peig, float(np.min(np.linalg.eigvalsh(pv))))
        dv = con.dual_value
        if dv is not None:
            dv = 0.5 * (dv + dv.T)
            min_deig = min(min_deig, float(np.min(np.linalg.eigvalsh(dv))))
    max_eq = 0.0
    for con in eqs:
        if con.args[0].value is not None and con.args[1].value is not None:
            arr = np.asarray(con.args[0].value - con.args[1].value, dtype=float)
            if arr.size:
                max_eq = max(max_eq, float(np.max(np.abs(arr))))
    max_iq = 0.0
    for con in ineqs:
        if con.args[0].value is not None and con.args[1].value is not None:
            arr = np.asarray(con.args[0].value - con.args[1].value, dtype=float)
            if arr.size:
                max_iq = max(max_iq, float(np.max(arr)))
    st = prob.solver_stats
    val = float(prob.value) if prob.value is not None and math.isfinite(prob.value) else None
    return {
        "label": label,
        "solver": "SCS",
        "status": str(prob.status),
        "val": val,
        "solve_time_s": round(float(st.solve_time), 3) if st and st.solve_time is not None else None,
        "wall_time_s": round(wall, 3),
        "num_iters": int(st.num_iters) if st and st.num_iters is not None else None,
        "min_primal_eig": None if math.isinf(min_peig) else min_peig,
        "min_dual_eig": None if math.isinf(min_deig) else min_deig,
        "max_eq_residual": max_eq,
        "max_ineq_violation": max_iq,
    }


def main():
    m4 = load_or_build_m4()
    out = {}

    runs = [
        # Boolean max_T (no McCormick first for speed, then with McCormick!)
        ("B1_terw_plain_maxT", "bool", dict(mode="max_T", use_terw=True, add_z_nonneg=False, add_mccormick=False, add_cc=False, add_edge0=True, add_tri=False, add_subcube=False)),
        ("B2_terw_z0_maxT", "bool", dict(mode="max_T", use_terw=True, add_z_nonneg=True, add_mccormick=False, add_cc=False, add_edge0=True, add_tri=False, add_subcube=False)),
        ("B3_comb_nomc_maxT", "bool", dict(mode="max_T", use_terw=True, add_z_nonneg=True, add_mccormick=False, add_cc=True, add_edge0=True, add_tri=True, add_subcube=True)),
        ("B3b_comb_mc_maxT", "bool", dict(mode="max_T", use_terw=True, add_z_nonneg=True, add_mccormick=True, add_cc=True, add_edge0=True, add_tri=True, add_subcube=True)),
        # Boolean feasibility with 3-pt sum equality + B0=0 / Lovasz (Qraw)
        ("B4_feas_theta_3ptsum", "bool", dict(mode="feas", rho_fixed=THETA_C7, use_terw=True, add_z_nonneg=True, add_mccormick=False, add_b0_eq=True, add_cc=True, add_edge0=True, add_tri=True, add_subcube=True, add_3pt_sum=True)),
        ("B5_feas_330_3ptsum", "bool", dict(mode="feas", rho_fixed=3.30, use_terw=True, add_z_nonneg=True, add_mccormick=False, add_lovasz_ineq=True, add_cc=True, add_edge0=True, add_tri=True, add_subcube=True, add_3pt_sum=True)),
        # Fractional Phi_4(vartheta) and Phi_4(3.30) with fractional 3-pt PSD blocks + 3-pt sum
        ("F1_comb_theta", "frac", (THETA_C7, dict(use_terw=True, add_z_nonneg=True, add_mccormick=False, add_b0_eq=True, add_cc=True, add_edge0=True, add_tri=True, add_subcube=True, add_3pt_sum=True))),
        ("F2_comb_330", "frac", (3.30, dict(use_terw=True, add_z_nonneg=True, add_mccormick=False, add_lovasz_ineq=True, add_cc=True, add_edge0=True, add_tri=True, add_subcube=True, add_3pt_sum=True))),
        ("F3_no_subcube_theta", "frac", (THETA_C7, dict(use_terw=True, add_z_nonneg=True, add_mccormick=False, add_b0_eq=True, add_cc=True, add_edge0=True, add_tri=True, add_subcube=False, add_3pt_sum=True))),
        ("F4_no_subcube_330", "frac", (3.30, dict(use_terw=True, add_z_nonneg=True, add_mccormick=False, add_lovasz_ineq=True, add_cc=True, add_edge0=True, add_tri=True, add_subcube=False, add_3pt_sum=True))),
    ]

    for label, kind, arg in runs:
        print(f"=== SCS {label} ===", flush=True)
        if kind == "bool":
            p, ps, eq, iq = build_boolean_prob(m4, **arg)
        else:
            rho, kw = arg
            p, ps, eq, iq = build_fractional_prob(m4, rho, **kw)
        rec = solve_scs(p, ps, eq, iq, eps=1e-6, max_iters=15000, label=label)
        out[label] = rec
        print(f"  status={rec['status']}, val={rec['val']}, iters={rec['num_iters']}, t={rec['wall_time_s']}s, "
              f"peig={rec['min_primal_eig']}, deig={rec['min_dual_eig']}, eq={rec['max_eq_residual']}, iq={rec['max_ineq_violation']}", flush=True)
        OUT_SCS.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    print("ALL SCS DONE!")


if __name__ == "__main__":
    main()
