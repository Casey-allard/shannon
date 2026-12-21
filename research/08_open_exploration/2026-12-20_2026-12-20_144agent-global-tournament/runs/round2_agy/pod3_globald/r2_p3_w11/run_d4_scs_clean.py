#!/opt/homebrew/opt/python@3.15/bin/python3
"""Razor-sharp zero-redundancy d=4 combined SDP sweep (SCS CPU_INDIRECT).

Drops the 7,000+ redundant 2-point Padberg triangle rows that bogged down ADMM
(and which are redundant when 3-point moments + nonnegativity are present),
keeping ALL Bucket 25 (RLT-2 + C x C + Shor/PSD + edge-zero + B0=0/Qraw) and
Bucket 26 (subcube-alpha: 3, 10, 33) + 19-block B_4 Terwilliger 3-pt PSD blocks!
"""
from __future__ import annotations

import json
import time
from pathlib import Path

from run_d4_scs_suite import load_m4, solve_scs_conic
from script import build_boolean_prob, build_fractional_prob
from solver_rlt_terw import THETA_C7

HERE = Path(__file__).resolve().parent
OUT_JSON = HERE / "d4_scs_clean.json"


def main():
    m4 = load_m4()
    out = {}
    if OUT_JSON.is_file():
        out = json.loads(OUT_JSON.read_text(encoding="utf-8"))

    # Note: zero-redundancy (add_tri=False) converges dramatically faster!
    runs = [
        ("B1_terw_plain_tight", "bool", 1e-8, 30000, dict(mode="max_T", use_terw=True, add_z_nonneg=False, add_mccormick=False, add_cc=False, add_edge0=True, add_tri=False, add_subcube=False)),
        ("B2_terw_z0_maxT", "bool", 1e-7, 30000, dict(mode="max_T", use_terw=True, add_z_nonneg=True, add_mccormick=False, add_cc=False, add_edge0=True, add_tri=False, add_subcube=False)),
        ("B3_b25_b26_maxT", "bool", 1e-7, 30000, dict(mode="max_T", use_terw=True, add_z_nonneg=True, add_mccormick=False, add_cc=True, add_edge0=True, add_tri=False, add_subcube=True)),
        ("B4_feas_theta_3ptsum", "bool", 1e-7, 25000, dict(mode="feas", rho_fixed=THETA_C7, use_terw=True, add_z_nonneg=True, add_mccormick=False, add_b0_eq=True, add_cc=True, add_edge0=True, add_tri=False, add_subcube=True, add_3pt_sum=True)),
        ("B5_feas_330_3ptsum", "bool", 1e-7, 25000, dict(mode="feas", rho_fixed=3.30, use_terw=True, add_z_nonneg=True, add_mccormick=False, add_lovasz_ineq=True, add_cc=True, add_edge0=True, add_tri=False, add_subcube=True, add_3pt_sum=True)),
        ("F1_comb_theta", "frac", 1e-7, 25000, (THETA_C7, dict(use_terw=True, add_z_nonneg=True, add_mccormick=False, add_b0_eq=True, add_cc=True, add_edge0=True, add_tri=False, add_subcube=True, add_3pt_sum=True))),
        ("F2_comb_330", "frac", 1e-7, 25000, (3.30, dict(use_terw=True, add_z_nonneg=True, add_mccormick=False, add_lovasz_ineq=True, add_cc=True, add_edge0=True, add_tri=False, add_subcube=True, add_3pt_sum=True))),
        ("F3_no_subcube_theta", "frac", 1e-7, 25000, (THETA_C7, dict(use_terw=True, add_z_nonneg=True, add_mccormick=False, add_b0_eq=True, add_cc=True, add_edge0=True, add_tri=False, add_subcube=False, add_3pt_sum=True))),
        ("F4_no_subcube_330", "frac", 1e-7, 25000, (3.30, dict(use_terw=True, add_z_nonneg=True, add_mccormick=False, add_lovasz_ineq=True, add_cc=True, add_edge0=True, add_tri=False, add_subcube=False, add_3pt_sum=True))),
    ]

    for label, kind, eps, mit, arg in runs:
        if label in out:
            print(f"Skipping {label}", flush=True)
            continue
        print(f"=== {label} (eps={eps:.0e}, max_it={mit}) ===", flush=True)
        if kind == "bool":
            p, _, _, _ = build_boolean_prob(m4, **arg)
        else:
            rho, kw = arg
            p, _, _, _ = build_fractional_prob(m4, rho, **kw)
        rec = solve_scs_conic(p, eps=eps, max_iters=mit, label=label)
        if kind == "bool" and arg.get("mode") == "max_T" and rec["primal_value"] is not None and rec["primal_value"] > 0:
            rec["rho_opt"] = float(rec["primal_value"] ** 0.25)
        out[label] = rec
        print(
            f"  -> {rec['status']} ({rec['num_iters']} it, {rec['wall_time_s']}s): "
            f"p={rec['primal_value']}, d={rec['dual_value']}, gap={rec['scs_gap']:.2e}, "
            f"rp={rec['scs_res_pri']:.2e}, rd={rec['scs_res_dual']:.2e}, "
            f"peig={rec['min_primal_eig']}, deig={rec['min_dual_eig']}, eq={rec['max_eq_residual']}",
            flush=True,
        )
        if rec["infeas_cert"] is not None:
            print(f"     INFEAS CERT: {rec['infeas_cert']}", flush=True)
        OUT_JSON.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    print("ALL CLEAN SCS DONE!", flush=True)


if __name__ == "__main__":
    main()
