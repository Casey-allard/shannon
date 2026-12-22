#!/usr/bin/env python3
"""Entry point for Chunk 11 (Team Alpha-2Step-Schrijver-D4).

Reproduces all Chunk 11 computations and independent verifications:
  - sym_transform.py         : Exact Z_2 x G_0 Artin-Wedderburn + R-row Frobenius-isometric transform
  - goal_a_2step_d4.py       : ADMM (with rigorous dual UB) & DRS feasibility for C_7^4 2-step & calibration
  - goal_a_c5_and_clarabel.py: Exact CLARABEL (+ Ruiz-10, col-major PSD) for C_5^4 2-step & C_7^3 2-step
  - deep_d4_admm.py          : Deep rho=200 ADMM runs on all 6 C_7^4 2-step anchors
  - deep_drs.py              : Deep DRS primal feasibility & verified Z_tilde >= 0 witnesses
  - exact_theta_drs_d4.py    : DRS Lovasz theta (no X>=0) rigorous lower-bound certifier
  - goal_b_3step_clean.py    : Complete (d, k) table (d=1..3, k=1..3) for C_7 and C_5
  - consolidate_and_verify.py: Independent raw-witness verifier & strict RFC 8259 results.json builder
"""
from __future__ import annotations

import json
import os
import sys

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)

import consolidate_and_verify
import deep_d4_admm
import deep_drs
import exact_theta_drs_d4
import goal_a_2step_d4
import goal_a_c5_and_clarabel
import goal_b_3step_clean
from sym_transform import ExactGeneralOrbitTransform, vartheta_cn


def verify_existing_results() -> None:
    """Re-run independent raw-witness verification and confirm strict RFC 8259 JSON."""
    consolidate_and_verify.main()
    res_path = os.path.join(BASE_DIR, "results.json")
    with open(res_path, "r", encoding="utf-8") as f:
        data = json.load(f)
    # Re-serialize with allow_nan=False to guarantee strict RFC 8259
    _ = json.dumps(data, allow_nan=False)
    print(f"Strict RFC 8259 OK: {res_path}", flush=True)


def run_all() -> None:
    goal_a_c5_and_clarabel.main()
    goal_b_3step_clean.main()
    for u, it_th, it_sch in [
        ((0, 0, 0, 3), 6000, 10000),
        ((0, 0, 0, 2), 6000, 10000),
        ((0, 0, 2, 2), 3000, 5000),
        ((0, 0, 3, 3), 3000, 5000),
        ((2, 2, 2, 2), 6000, 10000),
        ((3, 3, 3, 3), 6000, 10000),
    ]:
        tag = "".join(map(str, u))
        deep_d4_admm.run_one(
            u=u,
            iters_theta=it_th,
            iters_sch=it_sch,
            rho_theta=200.0,
            rho_sch=200.0,
            check_every=500,
            out_path=os.path.join(BASE_DIR, f"d4_{tag}_deep.json"),
        )
    for u, tgt, iters, fn in [
        ((0, 0, 0, 3), 118.80, 4000, "d4_0003_theta_lb_118_80.json"),
        ((0, 0, 0, 2), 119.10, 4000, "d4_0002_theta_lb_119_10.json"),
        ((0, 0, 2, 2), 119.12, 6000, "d4_0022_theta_lb_119_12.json"),
        ((0, 0, 3, 3), 119.14, 6500, "d4_0033_theta_lb_119_14_6500.json"),
        ((2, 2, 2, 2), 119.15, 10000, "d4_2222_theta_lb_119_150_10k.json"),
        ((3, 3, 3, 3), 119.15, 7000, "d4_3333_theta_lb_119_150.json"),
    ]:
        r = exact_theta_drs_d4.drs_theta_feas(7, u, tgt, max_iters=iters, check_every=500)
        with open(os.path.join(BASE_DIR, fn), "w", encoding="utf-8") as f:
            json.dump(r, f, indent=2, allow_nan=False)
    for u, tgt, iters, fn in [
        ((0, 0, 0, 3), 118.64, 4000, "d4_0003_drs_lb.json"),
        ((0, 0, 0, 2), 118.97, 4000, "d4_0002_drs_lb.json"),
        ((2, 2, 2, 2), vartheta_cn(7) ** 4 - 2.0, 12000, "d4_2222_drs_deep.json"),
        ((3, 3, 3, 3), vartheta_cn(7) ** 4 - 2.0, 12000, "d4_3333_drs_deep.json"),
    ]:
        deep_drs.run_deep_drs(7, u, tgt, iters, 500, 1e-9, os.path.join(BASE_DIR, fn))
    verify_existing_results()


if __name__ == "__main__":
    if "--verify-only" in sys.argv:
        verify_existing_results()
    elif "--run-all" in sys.argv:
        run_all()
    else:
        verify_existing_results()
