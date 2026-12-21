#!/opt/homebrew/opt/python@3.15/bin/python3
"""Reproducible entrypoint for r2_p3_w09:
Exact H_0-reduced 3-point Terwilliger SDP phase-transition sweep on P_d(rho), d=1..4.

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py            # quick audit (<5s)
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py --mode d123
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py --mode d4
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from build_terwilliger_sdp import (
    build_block_projection_matrices,
    build_clique3_sparse,
    build_exact_spatial_data,
    lovasz_theta,
)
from solve_clarabel_direct import (
    build_b0_reduced_bases,
    build_clarabel_block_maps,
    solve_clarabel_p_d,
)
from terwilliger_core import TerwilligerAlgebra


def run_quick() -> dict:
    theta5 = lovasz_theta(5)
    theta7 = lovasz_theta(7)
    checks = []
    for q, d, rhos in [
        (5, 1, [theta5]),
        (5, 2, [theta5]),
        (7, 1, [theta7]),
        (7, 2, [3.25884, 3.26, 3.28, 3.30, theta7]),
    ]:
        ta = TerwilligerAlgebra(q, d)
        sp_data = build_exact_spatial_data(ta)
        Ht, Ha = build_block_projection_matrices(ta)
        clq3 = build_clique3_sparse(ta, sp_data)
        Lt_f, La_f, _, meta_f = build_clarabel_block_maps(ta, Ht, Ha, tol=1e-9)
        Vw, Ww = build_b0_reduced_bases(ta)
        Lt_b, La_b, Zt_b, meta_b = build_clarabel_block_maps(ta, Ht, Ha, V_list=Vw, W_list=Ww, tol=1e-9)
        th = lovasz_theta(q)
        for rho in rhos:
            is_th = abs(rho - th) < 1e-11
            r = solve_clarabel_p_d(
                ta, sp_data, rho,
                Lt_b if is_th else Lt_f,
                La_b if is_th else La_f,
                meta_b if is_th else meta_f,
                Z_t_list=Zt_b if is_th else None,
                clq3_data=clq3,
                use_m_absent=True, use_cxc=True, use_clq3=True, use_lov3=True,
                tol_gap=1e-8, tol_feas=1e-8, max_iter=200,
            )
            checks.append(r)
    return {
        "mode": "quick",
        "clarabel_d12": checks,
        "cached_clarabel_d123_exists": (HERE / "clarabel_d123.json").is_file(),
        "cached_d4_scs_exists": (HERE / "d4_clq3_active.json").is_file(),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=["quick", "d123", "d4"], default="quick")
    args = parser.parse_args()
    if args.mode == "quick":
        res = run_quick()
        print(json.dumps(res, indent=2))
    elif args.mode == "d123":
        from solve_clarabel_direct import run_benchmark_d123
        run_benchmark_d123()
    else:
        from run_d4_sweep import main as run_d4_main
        run_d4_main()


if __name__ == "__main__":
    main()
