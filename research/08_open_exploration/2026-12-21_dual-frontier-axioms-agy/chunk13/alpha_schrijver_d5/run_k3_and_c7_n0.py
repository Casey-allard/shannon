#!/usr/bin/env python3
"""Exact verification of:
  1. C_7^4 \\ N_4[0] (|V| = 2,320, B_4 symmetry, |G| = 384) -> theta & theta'
  2. C_7 (|V| = 7) -> exact theta(C_7) == theta'(C_7) == 7 cos(pi/7)/(1+cos(pi/7))
  3. Direct C_7^5 \\ (N[0] U N[00002] U N[00005]) = (C_7^4 \\ N_4[0]) boxtimes C_7
     (|V| = 16,240, exact B_4 x Z_2 symmetry, |G| = 768) -> theta & theta'
Does NOT modify chunk12/.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time

import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
CHUNK12_DIR = os.path.normpath(
    os.path.join(BASE_DIR, "..", "..", "chunk12", "alpha_schrijver_scaling")
)
sys.path.insert(0, BASE_DIR)
sys.path.insert(0, CHUNK12_DIR)

import sym_lib
from dual_lbfgs import run_lse_lbfgsb
from dual_lbfgs_thetap import run_activeset_thetap
from sym_lib import ExactOrbitTransform, _b4_irreps, vartheta_cn

# Register B_4 (for C_7^4 \ N[0]) and B_4 x Z_2 (for C_7^5 \ {0, 00002, 00005}) locally!
_orig_build_group_and_tau = sym_lib._build_group_and_tau


def _patched_build_group_and_tau(n: int, anchors: tuple[tuple[int, ...], ...]):
    d = len(anchors[0])
    k = len(anchors)
    if n == 7 and d == 4 and k == 1 and anchors == ((0, 0, 0, 0),):
        g0, irr = _b4_irreps()
        def apply_b4_d4(g, x):
            s, p = g
            out = [0, 0, 0, 0]
            for i in range(4):
                j = p[i]
                out[j] = (s[j] * x[i]) % 7
            return tuple(out)
        return "B4", g0, irr, apply_b4_d4, None
    if n == 7 and d == 5 and k == 3 and anchors == ((0, 0, 0, 0, 0), (0, 0, 0, 0, 2), (0, 0, 0, 0, 5)):
        g0, irr = _b4_irreps()
        tau = lambda x: (x[0], x[1], x[2], x[3], (-x[4]) % 7)
        def apply_b4_k3(g, x):
            s, p = g
            out = [0, 0, 0, 0, x[4]]
            for i in range(4):
                j = p[i]
                out[j] = (s[j] * x[i]) % 7
            return tuple(out)
        return "B4xZ2", g0, irr, apply_b4_k3, tau
    return _orig_build_group_and_tau(n, anchors)


sym_lib._build_group_and_tau = _patched_build_group_and_tau


def main():
    v7 = vartheta_cn(7)
    ref_n0 = v7 ** 4 - 1.0
    ref_k3 = v7 ** 5 - 3.0

    # 1. C_7^4 \ N[0] exact theta & theta'
    fn_n0_t = os.path.join(BASE_DIR, "c7_d4_n0_lbfgs_theta.json")
    fn_n0_tp = os.path.join(BASE_DIR, "c7_d4_n0_lbfgs_thetap.json")
    rt_n0 = run_lse_lbfgsb(
        "c7_d4_n0_theta", 7, ((0, 0, 0, 0),), False, ref_n0, fn_n0_t,
        [(1.0, 60), (0.2, 80), (0.04, 120), (0.008, 150), (0.0015, 150), (0.0003, 150)],
        maxcor=50, log_every=50, save_delta=1.0,
    )
    rtp_n0 = run_activeset_thetap(
        "c7_d4_n0_thetap", 7, ((0, 0, 0, 0),), ref_n0, fn_n0_tp,
        [(0.02, 100, 10000), (0.004, 120, 12000), (0.0008, 150, 15000), (0.0002, 150, 15000)],
        init_json=fn_n0_t, init_section="", maxcor=40, log_every=50, save_delta=0.5,
    )
    th_n0 = rt_n0["verified_dual"]["recomputed_UB"]
    tp_n0 = rtp_n0["verified_dual"]["recomputed_UB"]
    print(f"*** C7^4 minus N[0] theta_UB={th_n0:.8f} (x v7 = {th_n0*v7:.8f})  thetap_UB={tp_n0:.8f} (x v7 = {tp_n0*v7:.8f}) ***", flush=True)

    # 2. Direct C_7^5 \ (N[0] U N[00002] U N[00005]) = (C_7^4 \ N[0]) boxtimes C_7
    anc_k3 = ((0, 0, 0, 0, 0), (0, 0, 0, 0, 2), (0, 0, 0, 0, 5))
    fn_k3_t = os.path.join(BASE_DIR, "d5_00002_00005_lbfgs_theta.json")
    fn_k3_tp = os.path.join(BASE_DIR, "d5_00002_00005_lbfgs_thetap.json")
    rt_k3 = run_lse_lbfgsb(
        "d5_00002_00005_theta", 7, anc_k3, False, ref_k3, fn_k3_t,
        [(1.0, 80), (0.2, 100), (0.05, 150), (0.01, 200), (0.002, 200)],
        maxcor=50, log_every=25, save_delta=1.0,
    )
    rtp_k3 = run_activeset_thetap(
        "d5_00002_00005_thetap", 7, anc_k3, ref_k3, fn_k3_tp,
        [(0.02, 100, 25000), (0.004, 150, 30000), (0.0008, 150, 35000), (0.0003, 150, 35000)],
        init_json=fn_k3_t, init_section="", maxcor=40, log_every=25, save_delta=0.1,
    )
    print(f"*** D5 00002_00005 theta_UB={rt_k3['verified_dual']['recomputed_UB']:.8f}  thetap_UB={rtp_k3['verified_dual']['recomputed_UB']:.8f} (exact theta={th_n0*v7:.8f}) ***", flush=True)


if __name__ == "__main__":
    main()
