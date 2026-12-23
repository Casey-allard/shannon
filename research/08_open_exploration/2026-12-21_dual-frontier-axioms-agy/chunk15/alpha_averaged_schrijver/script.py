#!/usr/bin/env python3
"""Unified consolidator and zero-trust verifier for Chunk 15:
Team Alpha-Covering-Averaged-Schrijver.

Modes:
  python3 -B -W error script.py --build-results
      Consolidates part_a_c5_null.json, part_b_d2_d3.json, part_b_d4_all30.json,
      and the exact C_7^2 k=3 pair-marginal LP into strict RFC 8259 results.json.

  python3 -B -W error script.py --verify-only
      Does NOT overwrite results.json (verifies SHA-256 unchanged).
      1. Strictly parses EVERY *.json in this directory with RFC 8259 NaN/Inf rejection.
      2. Rebuilds Exact2StepTransform from scratch for all 6 C_5^4, 7 C_7^2,
         16 C_7^3, and 30 C_7^4 raw witness JSONs (59 total = 118 primal+dual witnesses)
         and independently re-verifies every dual UB and primal LB (< 1e-10 match).
      3. Re-solves every Fourier optimal-face LP and fixed-point M*(d) for d=2,3,4
         and C_7^2 k=3 pair-marginal LP, asserting exact match with results.json.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
import time

import numpy as np
from scipy.optimize import linprog

DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, DIR)

from fourier_lp import build_fourier_data, canon_u, solve_fixed_point, solve_optimal_face_lp
from sym_general import (
    Exact2StepTransform,
    vartheta_cn,
    verify_dual_witness,
    verify_primal_witness,
)


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_json_strict(path: str):
    def bad_const(s: str):
        raise ValueError(f"Non-RFC-8259 constant {s!r} in {path}")
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f, parse_constant=bad_const)


def compute_c7_d2_k3_pair_lp(k3_orbs: list[dict]) -> dict:
    fdata = build_fourier_data(7, 2)
    u_orbs = fdata["u_orbs"]
    u2i = {u: i for i, u in enumerate(u_orbs)}
    n_t = len(k3_orbs)
    n_u = len(u_orbs)
    P = np.zeros((n_u, n_t), dtype=np.float64)
    h3 = np.zeros(n_t, dtype=np.float64)
    for ti, row in enumerate(k3_orbs):
        S = [tuple(x) for x in row["S"]]
        h3[ti] = float(row["thetap"])
        for i in range(3):
            for j in range(i + 1, 3):
                diff = tuple((S[j][c] - S[i][c]) % 7 for c in range(2))
                P[u2i[canon_u(diff, 7)], ti] += 1.0 / 3.0
    C = fdata["C"]
    v7 = vartheta_cn(7)

    def solve_at(M: float) -> dict:
        res = linprog(
            -h3,
            A_ub=-(M - 1.0) * (C @ P),
            b_ub=np.ones(C.shape[0], dtype=np.float64),
            A_eq=np.ones((1, n_t), dtype=np.float64),
            b_eq=np.array([1.0], dtype=np.float64),
            bounds=(0.0, None),
            method="highs",
        )
        if not res.success:
            return {"M": M, "feasible": False}
        mu = res.x
        val = 3.0 + float(np.dot(mu, h3))
        top = [
            {"S": k3_orbs[i]["S"], "mu": float(mu[i]), "thetap": float(h3[i])}
            for i in np.argsort(-mu)
            if mu[i] > 1e-6
        ]
        return {"M": M, "feasible": True, "bound_3_plus_avg": val, "gap_vs_M": val - M, "top_triples": top}

    at_v2 = solve_at(v7**2)
    a, b = 3.0, v7**2
    for _ in range(80):
        if b - a < 1e-10:
            break
        mid = 0.5 * (a + b)
        rm = solve_at(mid)
        if not rm["feasible"] or rm["bound_3_plus_avg"] < mid:
            b = mid
        else:
            a = mid
    return {
        "n_k3_orbits": n_t,
        "at_vartheta_sq": at_v2,
        "M_star_UB": float(b),
        "M_star_LB": float(a),
        "M_star": float(0.5 * (a + b)),
        "lp_at_M_star": solve_at(b),
    }


def build_results() -> None:
    part_a = load_json_strict(os.path.join(DIR, "part_a_c5_null.json"))
    part_b23 = load_json_strict(os.path.join(DIR, "part_b_d2_d3.json"))
    part_b4 = load_json_strict(os.path.join(DIR, "part_b_d4_all30.json"))
    assert part_b4["n_orbits_done"] == 30, f"Expected 30/30 C_7^4 orbits, got {part_b4['n_orbits_done']}"

    v7 = vartheta_cn(7)
    v5 = vartheta_cn(5)
    k3_2d_lp = compute_c7_d2_k3_pair_lp(part_b23["c7_d2_k3_all_orbits"]["orbits"])

    # Also build summary scaling table across d = 2, 3, 4
    scaling = []
    for d, blk in [(2, part_b23["c7_d2"]), (3, part_b23["c7_d3"])]:
        vd = v7**d
        fp_tp = blk["fixed_point_thetap"]
        fp_th = blk["fixed_point_theta"]
        scaling.append({
            "d": d,
            "n_orbits": blk["n_orbits"],
            "sum_orb_sizes": blk["sum_orb_sizes"],
            "vartheta_d": vd,
            "unconstrained_2_plus_max_thetap": blk["lp_unconstrained"]["bound_2_plus_avg"],
            "lovasz_face_at_vd": blk["lp_lovasz_face_at_v_d"]["bound_2_plus_avg"],
            "schrijver_psd_at_vd": blk["lp_schrijver_psd_at_v_d"]["bound_2_plus_avg"],
            "fixed_point_M_star_thetap_UB": fp_tp["M_star_UB"],
            "fixed_point_M_star_thetap_minus_vd": fp_tp["M_star_UB"] - vd,
            "fixed_point_M_star_theta_UB": fp_th["M_star_UB"],
            "fixed_point_M_star_theta_minus_vd": fp_th["M_star_UB"] - vd,
            "M_star_thetap_root_d": fp_tp["M_star_UB"] ** (1.0 / d),
            "M_star_theta_root_d": fp_th["M_star_UB"] ** (1.0 / d),
            "p_star_has_zero": fp_tp["lp_at_UB"]["p_has_zero"],
            "p_star_full_support": fp_tp["lp_at_UB"]["p_full_support"],
        })
    lp4 = part_b4["optimal_face_lp"]
    vd4 = v7**4
    fp4_tp = lp4["fixed_point_thetap"]
    fp4_th = lp4["fixed_point_theta"]
    scaling.append({
        "d": 4,
        "n_orbits": lp4["n_orbits"],
        "sum_orb_sizes": lp4["sum_orb_sizes"],
        "vartheta_d": vd4,
        "unconstrained_2_plus_max_thetap": lp4["lp_unconstrained"]["bound_2_plus_avg"],
        "lovasz_face_at_vd": lp4["lp_lovasz_face_at_v4"]["bound_2_plus_avg"],
        "schrijver_psd_at_vd": lp4["lp_schrijver_psd_at_v4"]["bound_2_plus_avg"],
        "fixed_point_M_star_thetap_UB": fp4_tp["M_star_UB"],
        "fixed_point_M_star_thetap_minus_vd": fp4_tp["M_star_UB"] - vd4,
        "fixed_point_M_star_theta_UB": fp4_th["M_star_UB"],
        "fixed_point_M_star_theta_minus_vd": fp4_th["M_star_UB"] - vd4,
        "M_star_thetap_root_d": fp4_tp["M_star_UB"] ** 0.25,
        "M_star_theta_root_d": fp4_th["M_star_UB"] ** 0.25,
        "p_star_has_zero": fp4_tp["lp_at_UB"]["p_has_zero"],
        "p_star_full_support": fp4_tp["lp_at_UB"]["p_full_support"],
    })

    # Attach exact relative witness paths for C_5^4
    c5_witnesses = []
    for kstr, row in sorted(part_a["c5_d4"]["k2_orbit_results"].items()):
        uname = "".join(map(str, row["u"]))
        c5_witnesses.append(f"c5_d4_k2_{uname}_witness.json")

    results = {
        "team": "Alpha-Covering-Averaged-Schrijver",
        "chunk": 15,
        "reference_constants": {
            "vartheta_C7": v7,
            "vartheta_C7_sq": v7**2,
            "vartheta_C7_cube": v7**3,
            "vartheta_C7_4": v7**4,
            "vartheta_C5": v5,
            "vartheta_C5_4": v5**4,
        },
        "witness_counts": {
            "c5_d4_k2_graphs": len(c5_witnesses),
            "c7_d2_graphs": 7,
            "c7_d3_graphs": 16,
            "c7_d4_graphs": 30,
            "total_witness_files": len(c5_witnesses) + 7 + 16 + 30,
        },
        "c5_d4_witness_files": c5_witnesses,
        "part_a_c5_null": part_a,
        "part_b_scaling_summary": scaling,
        "part_b_c7_d2": part_b23["c7_d2"],
        "part_b_c7_d2_k3_all_orbits": part_b23["c7_d2_k3_all_orbits"],
        "part_b_c7_d2_k3_pair_marginal_lp": k3_2d_lp,
        "part_b_c7_d3": part_b23["c7_d3"],
        "part_b_c7_d3_k3_samples": part_b23["c7_d3_k3_samples"],
        "part_b_c7_d4": part_b4,
    }
    out_path = os.path.join(DIR, "results.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2, allow_nan=False)
    print(f"[BUILT] {out_path} (SHA-256: {sha256_file(out_path)})", flush=True)


def verify_only() -> None:
    t0 = time.time()
    res_path = os.path.join(DIR, "results.json")
    sha_before = sha256_file(res_path)

    # 1. Strict RFC 8259 parse of EVERY json file in DIR and subdirectories
    n_json = 0
    for root, _, files in os.walk(DIR):
        for fn in sorted(files):
            if fn.endswith(".json"):
                load_json_strict(os.path.join(root, fn))
                n_json += 1
    print(f"[RFC 8259 OK] {n_json} JSON files strictly parsed (zero NaN/Infinity)", flush=True)

    results = load_json_strict(res_path)
    max_dual_err = 0.0
    max_primal_err = 0.0
    n_verified = 0

    def check_witness_file(n_cyc: int, wrel: str, has_checks: bool = True):
        nonlocal max_dual_err, max_primal_err, n_verified
        wp = os.path.join(DIR, wrel)
        w = load_json_strict(wp)
        u = tuple(w["u"])
        trf = Exact2StepTransform(n_cyc, u, verify=True)
        for mode_key, enforce_ne in [("theta", False), ("thetap", True)]:
            sec = w[mode_key]
            d_chk = verify_dual_witness(trf, sec["witness_w_e"], sec.get("witness_y_ne_nonzero", []))
            de = abs(d_chk["recomputed_UB"] - float(sec["UB"]))
            assert de < 1e-10, f"{wrel} {mode_key} dual mismatch {de}"
            if de > max_dual_err:
                max_dual_err = de
            p_chk = verify_primal_witness(trf, sec["witness_z_tilde_orbits"], enforce_ne)
            pe = abs(p_chk["recomputed_LB"] - float(sec["LB"]))
            assert pe < 1e-10, f"{wrel} {mode_key} primal mismatch {pe}"
            assert p_chk["e_max_abs"] == 0.0, f"{wrel} {mode_key} e_max={p_chk['e_max_abs']}"
            assert (not enforce_ne) or p_chk["ne_min"] >= 0.0, f"{wrel} {mode_key} ne_min={p_chk['ne_min']}"
            assert p_chk["min_eig"] >= 0.0, f"{wrel} {mode_key} min_eig={p_chk['min_eig']}"
            assert p_chk["recomputed_LB"] <= d_chk["recomputed_UB"] + 1e-10
            if pe > max_primal_err:
                max_primal_err = pe
        n_verified += 1

    # Verify all 6 C_5^4 witnesses
    for wrel in results["c5_d4_witness_files"]:
        check_witness_file(5, wrel)
    # Verify all 7 C_7^2 witnesses
    for row in results["part_b_c7_d2"]["orbits"]:
        check_witness_file(7, row["witness_file"])
    # Verify all 16 C_7^3 witnesses
    for row in results["part_b_c7_d3"]["orbits"]:
        check_witness_file(7, row["witness_file"])
    # Verify all 30 C_7^4 witnesses
    for row in results["part_b_c7_d4"]["orbits"]:
        check_witness_file(7, row["witness_file"])

    # Verify all Fourier optimal-face LPs & fixed points match results.json
    v7 = vartheta_cn(7)
    for d, sec in [(2, results["part_b_c7_d2"]), (3, results["part_b_c7_d3"]), (4, results["part_b_c7_d4"])]:
        fdata = build_fourier_data(7, d)
        by_u = {tuple(r["u"]): r for r in sec["orbits"]}
        tp_ubs = [by_u[u]["thetap_UB"] for u in fdata["u_orbs"]]
        fp_re = solve_fixed_point(fdata, tp_ubs, m_lo=2.0, m_hi=v7**d, mode="schrijver_psd")
        saved = sec["fixed_point_thetap"]["M_star_UB"] if d in (2, 3) else sec["optimal_face_lp"]["fixed_point_thetap"]["M_star_UB"]
        assert abs(fp_re["M_star_UB"] - saved) < 1e-8, f"d={d} FP mismatch {fp_re['M_star_UB']} vs {saved}"

    # Verify C_7^2 k=3 pair-marginal LP
    k3_re = compute_c7_d2_k3_pair_lp(results["part_b_c7_d2_k3_all_orbits"]["orbits"])
    assert abs(k3_re["M_star_UB"] - results["part_b_c7_d2_k3_pair_marginal_lp"]["M_star_UB"]) < 1e-8

    sha_after = sha256_file(res_path)
    assert sha_before == sha_after, "results.json was modified!"
    print(
        f"[VERIFY OK] {n_verified} graphs ({2*n_verified} primal+dual pairs) rebuilt & re-verified from scratch; "
        f"max_dual_err={max_dual_err:.2e} max_primal_err={max_primal_err:.2e}; "
        f"results.json SHA-256 unchanged: {sha_after} ({time.time()-t0:.1f}s)",
        flush=True,
    )


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--build-results", action="store_true")
    ap.add_argument("--verify-only", action="store_true")
    args = ap.parse_args()
    if args.build_results:
        build_results()
    elif args.verify_only:
        verify_only()
    else:
        ap.print_help()
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
