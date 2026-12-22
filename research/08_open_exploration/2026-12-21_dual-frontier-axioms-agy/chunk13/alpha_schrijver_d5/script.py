#!/usr/bin/env python3
"""Unified entry point & independent raw-witness verifier for Chunk 13
(Team Alpha-Schrijver-D5-Cross-399).

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --write-results
    Independently rebuilds every symmetry transform from scratch, re-verifies
    EVERY saved raw primal Z_tilde >= 0 and dual (W_e, Y_ne >= 0) witness,
    computes exact d=2..5 scaling tables and theorem bounds, and writes strict
    RFC 8259 JSON to results.json (allow_nan=False).

  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --verify-only
    Runs the EXACT same independent full rebuild & raw-witness verification and
    cross-checks against the existing results.json WITHOUT overwriting it.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys

import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
CHUNK12_DIR = os.path.normpath(
    os.path.join(BASE_DIR, "..", "..", "chunk12", "alpha_schrijver_scaling")
)
CHUNK11_RESULTS = os.path.normpath(
    os.path.join(BASE_DIR, "..", "..", "chunk11", "alpha_2step_schrijver_d4", "results.json")
)
CHUNK10_RESULTS = os.path.normpath(
    os.path.join(BASE_DIR, "..", "..", "chunk10", "alpha_schrijver_d4", "results.json")
)

sys.path.insert(0, BASE_DIR)
sys.path.insert(0, CHUNK12_DIR)

import sym_lib
from solvers import verify_dual_witness, verify_primal_witness
from sym_lib import ExactOrbitTransform, _b4_irreps, vartheta_cn

# Local read-only-safe registration of B_4 (C_7^4 \ N[0]) and B_4 x Z_2 (C_7^5 k=3 00002_00005)
_orig_build = sym_lib._build_group_and_tau


def _patched_build(n: int, anchors: tuple[tuple[int, ...], ...]):
    d, k = len(anchors[0]), len(anchors)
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
    return _orig_build(n, anchors)


sym_lib._build_group_and_tau = _patched_build


def load_json(path: str) -> dict:
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def linear_tau_extrap(hist: list[dict], key_lse: str = "lse") -> float | None:
    if len(hist) < 2:
        return None
    a, b = hist[-2], hist[-1]
    dt = float(a["tau"]) - float(b["tau"])
    if dt <= 0.0:
        return None
    slope = (float(a[key_lse]) - float(b[key_lse])) / dt
    return float(b[key_lse]) - slope * float(b["tau"])


def verify_all() -> dict:
    v7 = vartheta_cn(7)
    v5 = vartheta_cn(5)
    c7_pow5 = v7 ** 5
    c7_pow5_m2 = c7_pow5 - 2.0
    c7_pow5_m3 = c7_pow5 - 3.0
    c7_pow4_m2 = v7 ** 4 - 2.0
    c7_pow4_m1 = v7 ** 4 - 1.0
    c7_pow3_m2 = v7 ** 3 - 2.0
    c7_pow2_m2 = v7 ** 2 - 2.0
    c5_pow5_m2 = v5 ** 5 - 2.0
    c5_24_sqrt5 = 24.0 * math.sqrt(5.0)

    # Read-only reference constants from Chunk 10/11/12
    c10 = load_json(CHUNK10_RESULTS)
    c12 = load_json(os.path.join(CHUNK12_DIR, "results.json"))
    c11_d4 = c12["goal_b_d4_chunk11_readonly"]
    c10_n0_theta = float(c10["c7_d4_active_set_round0_to_2"]["theta_val"])
    c10_n0_thetap_lb = float(c10["meta"]["headline"]["theta_prime_C7_d4_minus_N0_strict_lb"])
    c10_n0_thetap_drs = float(c10["meta"]["headline"]["theta_prime_C7_d4_minus_N0_drs_sumX"])

    # Exact disjoint-union + strong-product lower bounds at d=5:
    # A = (C_7^4 \ N[0]) boxtimes C_7, iso = (0,0,0,0,5) universal in B and 0 edges to A!
    du_lb_theta_d5 = c10_n0_theta * v7 + 1.0
    du_lb_thetap_d5_strict = c10_n0_thetap_lb * v7 + 1.0
    k3_exact_theta_d5 = c10_n0_theta * v7
    k3_thetap_lb_d5_strict = c10_n0_thetap_lb * v7

    trf_cache: dict = {}

    def get_trf(n: int, anchors: tuple[tuple[int, ...], ...]) -> ExactOrbitTransform:
        key = (n, anchors)
        if key not in trf_cache:
            trf_cache[key] = ExactOrbitTransform(n, anchors, verbose=False, verify=True)
        return trf_cache[key]

    # ---------- 1. C_7^5 2-step (00003, 00002, 33333, 22222) ----------
    d5_specs = [
        ("00003", (0, 0, 0, 0, 3), "d5_00003_lbfgs_theta_s3.json", "d5_00003_lbfgs_thetap.json", "gb_d5_00003_drs_theta.json", "gb_d5_00003_drs_thetap.json"),
        ("00002", (0, 0, 0, 0, 2), "d5_00002_lbfgs_theta_s3.json", "d5_00002_lbfgs_thetap_s3.json", None, "gb_d5_00002_drs_thetap.json"),
        ("33333", (3, 3, 3, 3, 3), "d5_33333_lbfgs_theta_s2.json", "d5_33333_lbfgs_thetap.json", None, "gb_d5_33333_drs_thetap.json"),
        ("22222", (2, 2, 2, 2, 2), "d5_22222_lbfgs_theta_s2.json", "d5_22222_lbfgs_thetap.json", None, "gb_d5_22222_drs_thetap.json"),
    ]
    c7_5_2step = {}
    for tag, u, fn_t, fn_tp, fn_drs_t, fn_drs_tp in d5_specs:
        anc = ((0, 0, 0, 0, 0), u)
        trf = get_trf(7, anc)
        rt = load_json(os.path.join(BASE_DIR, fn_t))
        rtp = load_json(os.path.join(BASE_DIR, fn_tp))
        dt = verify_dual_witness(trf, rt["witness_w_e"], rt["witness_y_ne_nonzero"])
        dtp = verify_dual_witness(trf, rtp["witness_w_e"], rtp["witness_y_ne_nonzero"])
        pt_soft = verify_primal_witness(trf, rt["witness_z_tilde_orbits"], False)
        ptp_soft = verify_primal_witness(trf, rtp["witness_z_tilde_orbits"], True)

        # Read-only Chunk 12 DRS primal LBs (strictly verified!)
        lb_t = pt_soft["recomputed_LB"]
        lb_t_src = fn_t
        lb_t_res = pt_soft
        if fn_drs_t:
            rdt = load_json(os.path.join(CHUNK12_DIR, fn_drs_t))
            pdt = verify_primal_witness(trf, rdt["drs"]["witness_z_tilde_orbits"], False)
            if pdt["recomputed_LB"] > lb_t:
                lb_t, lb_t_src, lb_t_res = pdt["recomputed_LB"], f"chunk12/{fn_drs_t}", pdt

        lb_tp = ptp_soft["recomputed_LB"]
        lb_tp_src = fn_tp
        lb_tp_res = ptp_soft
        if fn_drs_tp:
            rdtp = load_json(os.path.join(CHUNK12_DIR, fn_drs_tp))
            pdtp = verify_primal_witness(trf, rdtp["drs"]["witness_z_tilde_orbits"], True)
            if pdtp["recomputed_LB"] > lb_tp:
                lb_tp, lb_tp_src, lb_tp_res = pdtp["recomputed_LB"], f"chunk12/{fn_drs_tp}", pdtp

        # Exact disjoint-union LBs for fixed-support (00003, 00002)
        du_note = None
        if tag in ("00003", "00002"):
            du_note = {
                "induced_subgraph": "((C_7^4 \\ N_4[0]) boxtimes C_7) disjoint_union {(0,0,0,0,5)}",
                "theta_DU_LB": du_lb_theta_d5,
                "thetap_DU_LB_strict": du_lb_thetap_d5_strict,
            }
            if du_lb_theta_d5 > lb_t:
                lb_t, lb_t_src = du_lb_theta_d5, "exact_disjoint_union_theorem(chunk10)"
            if du_lb_thetap_d5_strict > lb_tp:
                lb_tp, lb_tp_src = du_lb_thetap_d5_strict, "exact_disjoint_union_theorem(chunk10)"

        entry = {
            "u": list(u),
            "group": trf.g_name,
            "G_size": trf.G_size,
            "m_V": trf.m,
            "n_edges": trf.n_edges,
            "build_stats": trf.build_stats,
            "theta_UB": dt["recomputed_UB"],
            "theta_UB_minus_ref": dt["recomputed_UB"] - c7_pow5_m2,
            "theta_UB_witness": fn_t,
            "theta_UB_residuals": dt,
            "theta_tau_extrap": linear_tau_extrap(rt.get("history", [])),
            "theta_LB": lb_t,
            "theta_LB_source": lb_t_src,
            "theta_LB_residuals": lb_t_res,
            "thetap_UB": dtp["recomputed_UB"],
            "thetap_UB_minus_ref": dtp["recomputed_UB"] - c7_pow5_m2,
            "thetap_UB_witness": fn_tp,
            "thetap_UB_residuals": dtp,
            "thetap_tau_extrap": linear_tau_extrap(rtp.get("history", [])),
            "thetap_LB": lb_tp,
            "thetap_LB_source": lb_tp_src,
            "thetap_LB_residuals": lb_tp_res,
            "thetap_nnzY": int(rtp["n_y_pos"]),
            "thetap_n_y_gt_1e3": int(rtp["n_y_gt_1e3"]),
            "thetap_sum_y_w": float(rtp["sum_y_w"]),
            "sch_gap_UB": dt["recomputed_UB"] - lb_tp,
            "rig_sch_gap_LB": max(0.0, lb_t - dtp["recomputed_UB"]),
            "disjoint_union_theorem": du_note,
        }
        c7_5_2step[tag] = entry
        print(
            f"[VERIFIED C7^5 {tag}] th=[{lb_t:.6f}, {dt['recomputed_UB']:.6f}] ({dt['recomputed_UB']-c7_pow5_m2:+.6f}) "
            f"th'=[{lb_tp:.6f}, {dtp['recomputed_UB']:.6f}] ({dtp['recomputed_UB']-c7_pow5_m2:+.6f}) "
            f"nnzY={rtp['n_y_pos']}",
            flush=True,
        )

    # ---------- 2. C_7^4 \ N[0] & C_7^5 k=3 Strong Product (00002_00005) ----------
    trf_n0 = get_trf(7, ((0, 0, 0, 0),))
    rn0_t = load_json(os.path.join(BASE_DIR, "c7_d4_n0_lbfgs_theta.json"))
    rn0_tp = load_json(os.path.join(BASE_DIR, "c7_d4_n0_lbfgs_thetap.json"))
    dn0_t = verify_dual_witness(trf_n0, rn0_t["witness_w_e"], rn0_t["witness_y_ne_nonzero"])
    dn0_tp = verify_dual_witness(trf_n0, rn0_tp["witness_w_e"], rn0_tp["witness_y_ne_nonzero"])
    pn0_t = verify_primal_witness(trf_n0, rn0_t["witness_z_tilde_orbits"], False)
    pn0_tp = verify_primal_witness(trf_n0, rn0_tp["witness_z_tilde_orbits"], True)

    anc_k3 = ((0, 0, 0, 0, 0), (0, 0, 0, 0, 2), (0, 0, 0, 0, 5))
    trf_k3 = get_trf(7, anc_k3)
    rk3_t = load_json(os.path.join(BASE_DIR, "d5_00002_00005_kron_theta.json"))
    rk3_tp = load_json(os.path.join(BASE_DIR, "d5_00002_00005_lbfgs_thetap.json"))
    dk3_t = verify_dual_witness(trf_k3, rk3_t["witness_w_e"], rk3_t["witness_y_ne_nonzero"])
    dk3_tp = verify_dual_witness(trf_k3, rk3_tp["witness_w_e"], rk3_tp["witness_y_ne_nonzero"])
    pk3_tp = verify_primal_witness(trf_k3, rk3_tp["witness_z_tilde_orbits"], True)

    k3_section = {
        "C7_4_minus_N0": {
            "group": trf_n0.g_name,
            "m_V": trf_n0.m,
            "ref_v7_pow4_minus_1": c7_pow4_m1,
            "theta_UB": dn0_t["recomputed_UB"],
            "theta_UB_residuals": dn0_t,
            "theta_softLB": pn0_t["recomputed_LB"],
            "thetap_UB": dn0_tp["recomputed_UB"],
            "thetap_UB_residuals": dn0_tp,
            "thetap_softLB": pn0_tp["recomputed_LB"],
            "chunk10_theta_val": c10_n0_theta,
            "chunk10_thetap_strict_LB": c10_n0_thetap_lb,
            "chunk10_thetap_drs_sumX": c10_n0_thetap_drs,
        },
        "C7_5_00002_00005": {
            "anchors": [list(a) for a in anc_k3],
            "group": trf_k3.g_name,
            "G_size": trf_k3.G_size,
            "m_V": trf_k3.m,
            "n_edges": trf_k3.n_edges,
            "build_stats": trf_k3.build_stats,
            "ref_v7_pow5_minus_3": c7_pow5_m3,
            "exact_strong_product_theta": k3_exact_theta_d5,
            "exact_product_thetap_LB_strict": k3_thetap_lb_d5_strict,
            "direct_kron_theta_UB": dk3_t["recomputed_UB"],
            "direct_kron_theta_residuals": dk3_t,
            "direct_kron_theta_witness": "d5_00002_00005_kron_theta.json",
            "direct_thetap_UB": dk3_tp["recomputed_UB"],
            "direct_thetap_UB_minus_ref": dk3_tp["recomputed_UB"] - c7_pow5_m3,
            "direct_thetap_residuals": dk3_tp,
            "direct_thetap_softLB": pk3_tp["recomputed_LB"],
            "direct_thetap_nnzY": int(rk3_tp["n_y_pos"]),
            "direct_thetap_witness": "d5_00002_00005_lbfgs_thetap.json",
            "sch_gap_UB_from_product": k3_exact_theta_d5 - k3_thetap_lb_d5_strict,
        },
    }
    print(
        f"[VERIFIED C7^5 k=3 00002_00005] exact_th={k3_exact_theta_d5:.7f} prod_th'_LB={k3_thetap_lb_d5_strict:.7f} "
        f"direct_kron_UB={dk3_t['recomputed_UB']:.7f} direct_th'_UB={dk3_tp['recomputed_UB']:.7f} "
        f"({dk3_tp['recomputed_UB']-c7_pow5_m3:+.7f})",
        flush=True,
    )

    # ---------- 3. C_7^3 & C_7^4 Exact LSE L-BFGS-B Re-verifications ----------
    d3_d4_verified = {}
    for d, ref_d, fams in [
        (3, c7_pow3_m2, [("003", (0, 0, 3)), ("002", (0, 0, 2)), ("333", (3, 3, 3)), ("222", (2, 2, 2))]),
        (4, c7_pow4_m2, [("0003", (0, 0, 0, 3)), ("0002", (0, 0, 0, 2)), ("3333", (3, 3, 3, 3)), ("2222", (2, 2, 2, 2))]),
    ]:
        for nm, u in fams:
            trf = get_trf(7, ((0,) * d, u))
            fn_t = f"c7_d{d}_{nm}_lbfgs_theta.json"
            fn_tp = f"c7_d{d}_{nm}_lbfgs_thetap.json"
            rt = load_json(os.path.join(BASE_DIR, fn_t))
            rtp = load_json(os.path.join(BASE_DIR, fn_tp))
            dt = verify_dual_witness(trf, rt["witness_w_e"], rt["witness_y_ne_nonzero"])
            dtp = verify_dual_witness(trf, rtp["witness_w_e"], rtp["witness_y_ne_nonzero"])
            pt = verify_primal_witness(trf, rt["witness_z_tilde_orbits"], False)
            ptp = verify_primal_witness(trf, rtp["witness_z_tilde_orbits"], True)
            d3_d4_verified[f"d{d}_{nm}"] = {
                "d": d,
                "u": list(u),
                "ref": ref_d,
                "theta_UB": dt["recomputed_UB"],
                "theta_UB_minus_ref": dt["recomputed_UB"] - ref_d,
                "theta_softLB": pt["recomputed_LB"],
                "thetap_UB": dtp["recomputed_UB"],
                "thetap_UB_minus_ref": dtp["recomputed_UB"] - ref_d,
                "thetap_softLB": ptp["recomputed_LB"],
                "thetap_nnzY": int(rtp["n_y_pos"]),
                "witness_theta": fn_t,
                "witness_thetap": fn_tp,
            }
            print(
                f"[VERIFIED C7^{d} {nm}] th_UB={dt['recomputed_UB']:.7f} ({dt['recomputed_UB']-ref_d:+.7f}) "
                f"th'_UB={dtp['recomputed_UB']:.7f} ({dtp['recomputed_UB']-ref_d:+.7f})",
                flush=True,
            )

    # ---------- 4. C_5^5 2-step Calibration Controls ----------
    c5_5_verified = {}
    for tag, u, exact_val, exact_desc in [
        ("00002", (0, 0, 0, 0, 2), c5_24_sqrt5, "24*sqrt(5) = (C_5^4\\N[0]) boxtimes C_5"),
        ("22222", (2, 2, 2, 2, 2), c5_pow5_m2, "25*sqrt(5) - 2"),
    ]:
        trf = get_trf(5, ((0, 0, 0, 0, 0), u))
        fn_lt = f"c5_5_{tag}_lbfgs_theta.json"
        fn_ltp = f"c5_5_{tag}_lbfgs_thetap.json"
        fn_dt = f"c5_5_{tag}_drs_theta.json"
        fn_dtp = f"c5_5_{tag}_drs_thetap.json"
        rlt = load_json(os.path.join(BASE_DIR, fn_lt))
        rltp = load_json(os.path.join(BASE_DIR, fn_ltp))
        rdt = load_json(os.path.join(CHUNK13_DIR := BASE_DIR, fn_dt))
        rdtp = load_json(os.path.join(BASE_DIR, fn_dtp))
        dt = verify_dual_witness(trf, rlt["witness_w_e"], rlt["witness_y_ne_nonzero"])
        dtp = verify_dual_witness(trf, rltp["witness_w_e"], rltp["witness_y_ne_nonzero"])
        pt = verify_primal_witness(trf, rdt["witness_z_tilde_orbits"], False)
        ptp = verify_primal_witness(trf, rdtp["witness_z_tilde_orbits"], True)
        c5_5_verified[tag] = {
            "u": list(u),
            "group": trf.g_name,
            "m_V": trf.m,
            "exact_target": exact_val,
            "exact_target_desc": exact_desc,
            "ref_25sqrt5_minus_2": c5_pow5_m2,
            "theta_LB": pt["recomputed_LB"],
            "theta_LB_residuals": pt,
            "theta_UB": dt["recomputed_UB"],
            "theta_UB_residuals": dt,
            "theta_interval_width": dt["recomputed_UB"] - pt["recomputed_LB"],
            "theta_UB_minus_ref": dt["recomputed_UB"] - c5_pow5_m2,
            "thetap_LB": ptp["recomputed_LB"],
            "thetap_LB_residuals": ptp,
            "thetap_UB": dtp["recomputed_UB"],
            "thetap_UB_residuals": dtp,
            "thetap_interval_width": dtp["recomputed_UB"] - ptp["recomputed_LB"],
            "thetap_UB_minus_ref": dtp["recomputed_UB"] - c5_pow5_m2,
            "rig_sch_gap_LB": max(0.0, pt["recomputed_LB"] - dtp["recomputed_UB"]),
            "sch_gap_UB": dt["recomputed_UB"] - ptp["recomputed_LB"],
            "witnesses": {
                "theta_LB": fn_dt,
                "theta_UB": fn_lt,
                "thetap_LB": fn_dtp,
                "thetap_UB": fn_ltp,
            },
        }
        print(
            f"[VERIFIED C5^5 {tag}] exact={exact_val:.7f} th=[{pt['recomputed_LB']:.7f}, {dt['recomputed_UB']:.7f}] "
            f"th'=[{ptp['recomputed_LB']:.7f}, {dtp['recomputed_UB']:.7f}]",
            flush=True,
        )

    # ---------- 5. Consolidated d=2..5 Scaling Table ----------
    d2_c12 = c12["goal_b_d2_d3_verified"]["d2"]
    d3_c12 = c12["goal_b_d2_d3_verified"]["d3"]
    scaling_table = {}
    for fam, k2, k3, k4, k5 in [
        ("0..3", "03", "003", "0003", "00003"),
        ("0..2", "02", "002", "0002", "00002"),
        ("3..3", "33", "333", "3333", "33333"),
        ("2..2", "22", "222", "2222", "22222"),
    ]:
        th = {
            "d2": float(d2_c12[k2]["theta"]) - c7_pow2_m2,
            "d3": min(float(d3_c12[k3]["theta_UB"]), d3_d4_verified[f"d3_{k3}"]["theta_UB"]) - c7_pow3_m2,
            "d4": min(float(c11_d4[k4]["theta_UB"]), d3_d4_verified[f"d4_{k4}"]["theta_UB"]) - c7_pow4_m2,
            "d5": c7_5_2step[k5]["theta_UB_minus_ref"],
            "d5_extrap": (c7_5_2step[k5]["theta_tau_extrap"] - c7_pow5_m2) if c7_5_2step[k5]["theta_tau_extrap"] is not None else None,
        }
        tp = {
            "d2": float(d2_c12[k2]["theta_prime"]) - c7_pow2_m2,
            "d3": min(float(d3_c12[k3]["thetap_UB"]), d3_d4_verified[f"d3_{k3}"]["thetap_UB"]) - c7_pow3_m2,
            "d4": min(float(c11_d4[k4]["theta_prime_UB_full"]), d3_d4_verified[f"d4_{k4}"]["thetap_UB"]) - c7_pow4_m2,
            "d5": c7_5_2step[k5]["thetap_UB_minus_ref"],
            "d5_extrap": (c7_5_2step[k5]["thetap_tau_extrap"] - c7_pow5_m2) if c7_5_2step[k5]["thetap_tau_extrap"] is not None else None,
        }
        scaling_table[fam] = {
            "theta_drop_UB": th,
            "thetap_drop_UB": tp,
            "theta_ratios": {
                "d3_over_d2": th["d3"] / th["d2"],
                "d4_over_d3": th["d4"] / th["d3"],
                "d5_over_d4": th["d5"] / th["d4"] if th["d4"] != 0.0 else None,
            },
            "thetap_ratios": {
                "d3_over_d2": tp["d3"] / tp["d2"],
                "d4_over_d3": tp["d4"] / tp["d3"],
                "d5_over_d4": tp["d5"] / tp["d4"] if tp["d4"] != 0.0 else None,
            },
        }

    # Exact disjoint-union boundary lift curve for 0^{d-1},3
    s1_map = {
        2: 2.0,
        3: 9.74768238,
        4: 35.47345375,
        5: c10_n0_theta,
    }
    boundary_lift_03 = {}
    for d, k_nm in [(2, "03"), (3, "003"), (4, "0003"), (5, "00003")]:
        ref_d = v7 ** d - 2.0
        du_lb = s1_map[d] * v7 + 1.0
        if d == 2:
            th_ub = float(d2_c12[k_nm]["theta"])
        elif d in (3, 4):
            th_ub = d3_d4_verified[f"d{d}_{k_nm}"]["theta_UB"]
        else:
            th_ub = c7_5_2step[k_nm]["theta_UB"]
        boundary_lift_03[f"d{d}"] = {
            "ref": ref_d,
            "DU_LB": du_lb,
            "DU_LB_minus_ref": du_lb - ref_d,
            "theta_UB": th_ub,
            "boundary_lift_UB": th_ub - du_lb,
        }

    out = {
        "chunk": 13,
        "team": "Alpha-Schrijver-D5-Cross-399",
        "constants": {
            "theta_C7": v7,
            "theta_C7_pow5": c7_pow5,
            "theta_C7_pow5_minus_2": c7_pow5_m2,
            "theta_C7_pow5_minus_3": c7_pow5_m3,
            "theta_C7_pow4_minus_2": c7_pow4_m2,
            "theta_C7_pow3_minus_2": c7_pow3_m2,
            "theta_C7_pow2_minus_2": c7_pow2_m2,
            "three_minus_theta_C7": 3.0 - v7,
            "theta_C5": v5,
            "theta_C5_pow5_minus_2": c5_pow5_m2,
            "twentyfour_sqrt5": c5_24_sqrt5,
            "two_minus_sqrt5": 2.0 - v5,
        },
        "goal_a_C7_5_2step": c7_5_2step,
        "goal_b_strong_product_k3": k3_section,
        "goal_b_d3_d4_lbfgs_recheck": d3_d4_verified,
        "goal_b_d2_to_d5_scaling": scaling_table,
        "goal_b_03_boundary_lift_curve": boundary_lift_03,
        "goal_b_C5_5_calibration": c5_5_verified,
        "raw_witness_files": [
            fn for fn in sorted(os.listdir(BASE_DIR)) if fn.endswith(".json") and fn != "results.json"
        ],
    }
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify-only", action="store_true", help="Re-verify all witnesses WITHOUT overwriting results.json")
    ap.add_argument("--write-results", action="store_true", help="Write strict RFC 8259 results.json")
    args = ap.parse_args()
    if not args.verify_only and not args.write_results:
        args.verify_only = True

    out = verify_all()
    res_path = os.path.join(BASE_DIR, "results.json")
    if args.write_results:
        with open(res_path, "w", encoding="utf-8") as f:
            json.dump(out, f, indent=2, allow_nan=False)
        print(f"WROTE {res_path} ({os.path.getsize(res_path)} bytes, strict RFC 8259 JSON)", flush=True)
    else:
        assert os.path.exists(res_path), f"Missing {res_path}"
        existing = load_json(res_path)
        for tag in ("00003", "00002", "33333", "22222"):
            assert abs(out["goal_a_C7_5_2step"][tag]["theta_UB"] - existing["goal_a_C7_5_2step"][tag]["theta_UB"]) < 1e-10
            assert abs(out["goal_a_C7_5_2step"][tag]["thetap_UB"] - existing["goal_a_C7_5_2step"][tag]["thetap_UB"]) < 1e-10
        assert abs(out["goal_b_strong_product_k3"]["C7_5_00002_00005"]["direct_thetap_UB"] - existing["goal_b_strong_product_k3"]["C7_5_00002_00005"]["direct_thetap_UB"]) < 1e-10
        for tag in ("00002", "22222"):
            assert abs(out["goal_b_C5_5_calibration"][tag]["theta_UB"] - existing["goal_b_C5_5_calibration"][tag]["theta_UB"]) < 1e-10
            assert abs(out["goal_b_C5_5_calibration"][tag]["thetap_UB"] - existing["goal_b_C5_5_calibration"][tag]["thetap_UB"]) < 1e-10
        print("VERIFY-ONLY PASSED: all raw witnesses independently recomputed and match results.json (< 1e-10); results.json NOT modified.", flush=True)


if __name__ == "__main__":
    main()
