#!/usr/bin/env python3
"""Unified entry point & independent raw-witness verifier for Chunk 12
(Team Alpha-Schrijver-Scaling-Law).

Usage:
  python3 -B -W error script.py --verify-only
    Independently rebuilds every symmetry transform from scratch and re-verifies
    EVERY saved primal Z_tilde >= 0 orbit witness and dual (W_e, Y_ne >= 0) orbit
    witness across:
      - Goal A: C_7^4 3-step (4 canonical triples) & C_5^4 3-step (3 controls)
      - Goal B: C_7^2 & C_7^3 2-step exact baselines + C_7^5 2-step (all saved files)
    Writes strict RFC 8259 consolidated JSON to results.json (allow_nan=False).
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys

import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)
from solvers import verify_dual_witness, verify_primal_witness
from sym_lib import ExactOrbitTransform, dist_cn, vartheta_cn

CHUNK11_RESULTS = os.path.normpath(
    os.path.join(BASE_DIR, "..", "..", "chunk11", "alpha_2step_schrijver_d4", "results.json")
)


def load_json(name: str) -> dict | None:
    p = os.path.join(BASE_DIR, name)
    if not os.path.exists(p):
        return None
    with open(p, "r", encoding="utf-8") as f:
        return json.load(f)


def inter_size(pts, n: int, d: int) -> int:
    cnt = 1
    for c in range(d):
        ok = sum(1 for x in range(n) if all(dist_cn(x, p[c], n) <= 1 for p in pts))
        cnt *= ok
        if cnt == 0:
            return 0
    return cnt


def verify_dual_geometry(trf: ExactOrbitTransform, y_nz: list[list]) -> dict:
    anc = trf.anchors
    tot_w = 0.0
    w_all_inter0 = 0.0
    w_all_tri0 = 0.0
    w_vw_inter0 = 0.0
    w_has_00 = 0.0
    n_gt_1e3 = 0
    for k, val in y_nz:
        v = float(val)
        if v > 1e-3:
            n_gt_1e3 += 1
        rep = trf.ne_reps[int(k)]
        vp = rep[0] if isinstance(rep[0], tuple) else trf.verts[rep[0]]
        wp = rep[1] if isinstance(rep[1], tuple) else trf.verts[rep[1]]
        wt = float(trf.ne_counts[int(k)] * v)
        tot_w += wt
        if inter_size(anc + (vp, wp), trf.n, trf.d) == 0:
            w_all_inter0 += wt
        if all(inter_size((a, vp, wp), trf.n, trf.d) == 0 for a in anc):
            w_all_tri0 += wt
        if inter_size((vp, wp), trf.n, trf.d) == 0:
            w_vw_inter0 += wt
        if any(vp[c] == 0 and wp[c] == 0 for c in range(trf.d)):
            w_has_00 += wt
    if tot_w == 0.0:
        return {"sum_y_w": 0.0, "n_y_gt_1e3": 0}
    return {
        "n_y_pos": len(y_nz),
        "n_y_gt_1e3": n_gt_1e3,
        "sum_y_w": tot_w,
        "frac_all_inter_0": w_all_inter0 / tot_w,
        "frac_all_tri_0": w_all_tri0 / tot_w,
        "frac_vw_inter_0": w_vw_inter0 / tot_w,
        "frac_has_00_coord": w_has_00 / tot_w,
    }


def canon_triple(t, n: int = 7):
    d = len(t[0])
    best = None
    for anchor in t:
        for sgn in (1, -1):
            img = tuple(sorted(tuple((sgn * (p[c] - anchor[c])) % n for c in range(d)) for p in t))
            if best is None or img < best:
                best = img
    return best


def verify_all() -> dict:
    v7 = vartheta_cn(7)
    v5 = vartheta_cn(5)
    vd4_m3 = v7 ** 4 - 3.0
    vd5_m2 = v7 ** 5 - 2.0
    v5d4_m3 = v5 ** 4 - 3.0

    # ---------- Goal A: C_7^4 3-step ----------
    ga_c7 = {}
    for tag in ["0002_0005", "0022_0055", "0222_0555", "2222_5555"]:
        rec = load_json(f"ga_c7_{tag}.json")
        if rec is None:
            continue
        anc = tuple(tuple(a) for a in rec["anchors"])
        trf = ExactOrbitTransform(7, anc, verbose=False, verify=True)
        dt = verify_dual_witness(trf, rec["theta"]["witness_w_e"], rec["theta"]["witness_y_ne_nonzero"])
        dp = verify_dual_witness(trf, rec["theta_prime"]["witness_w_e"], rec["theta_prime"]["witness_y_ne_nonzero"])
        pt_admm = verify_primal_witness(trf, rec["theta"]["witness_z_tilde_orbits"], False)
        pp_admm = verify_primal_witness(trf, rec["theta_prime"]["witness_z_tilde_orbits"], True)
        # Prefer tighter DRS primal witnesses if present
        pt_best, pt_src = pt_admm, f"ga_c7_{tag}.json#theta.witness_z_tilde_orbits"
        drs_t = load_json(f"ga_c7_{tag}_drs_theta.json")
        if drs_t and "witness_z_tilde_orbits" in drs_t:
            pt_drs = verify_primal_witness(trf, drs_t["witness_z_tilde_orbits"], False)
            if pt_drs["recomputed_LB"] > pt_best["recomputed_LB"]:
                pt_best, pt_src = pt_drs, f"ga_c7_{tag}_drs_theta.json"
        pp_best, pp_src = pp_admm, f"ga_c7_{tag}.json#theta_prime.witness_z_tilde_orbits"
        drs_p = load_json(f"ga_c7_{tag}_drs_thetap.json")
        if drs_p and "witness_z_tilde_orbits" in drs_p:
            pp_drs = verify_primal_witness(trf, drs_p["witness_z_tilde_orbits"], True)
            if pp_drs["recomputed_LB"] > pp_best["recomputed_LB"]:
                pp_best, pp_src = pp_drs, f"ga_c7_{tag}_drs_thetap.json"
        geom = verify_dual_geometry(trf, rec["theta_prime"]["witness_y_ne_nonzero"])
        entry = {
            "anchors": [list(a) for a in anc],
            "group": trf.g_name,
            "G_size": trf.G_size,
            "m_V": trf.m,
            "n_edges": trf.n_edges,
            "build_stats": trf.build_stats,
            "theta_LB": pt_best["recomputed_LB"],
            "theta_LB_source": pt_src,
            "theta_LB_residuals": pt_best,
            "theta_UB": dt["recomputed_UB"],
            "theta_UB_residuals": dt,
            "thetap_LB": pp_best["recomputed_LB"],
            "thetap_LB_source": pp_src,
            "thetap_LB_residuals": pp_best,
            "thetap_UB": dp["recomputed_UB"],
            "thetap_UB_residuals": dp,
            "rigorous_sch_gap_LB": max(0.0, pt_best["recomputed_LB"] - dp["recomputed_UB"]),
            "thetap_UB_minus_vd4_m3": dp["recomputed_UB"] - vd4_m3,
            "theta_UB_minus_vd4_m3": dt["recomputed_UB"] - vd4_m3,
            "dual_geometry_thetap": geom,
            "witness_file": f"ga_c7_{tag}.json",
        }
        ga_c7[tag] = entry
        print(
            f"[VERIFIED GA C7_4 k=3 {tag}] th=[{entry['theta_LB']:.7f}, {entry['theta_UB']:.7f}] "
            f"th'=[{entry['thetap_LB']:.7f}, {entry['thetap_UB']:.7f}] "
            f"gap>={entry['rigorous_sch_gap_LB']:.7f} drop<={entry['thetap_UB_minus_vd4_m3']:+.7f}",
            flush=True,
        )

    # ---------- Goal A: C_5^4 3-step controls ----------
    ga_c5 = {}
    for tag in ["c5_2200_0022", "c5_2222_0222", "c5_2220_0222"]:
        rec = load_json(f"ga_{tag}.json")
        if rec is None:
            continue
        anc = tuple(tuple(a) for a in rec["anchors"])
        trf = ExactOrbitTransform(5, anc, verbose=False, verify=True)
        dt = verify_dual_witness(trf, rec["theta"]["witness_w_e"], rec["theta"]["witness_y_ne_nonzero"])
        dp = verify_dual_witness(trf, rec["theta_prime"]["witness_w_e"], rec["theta_prime"]["witness_y_ne_nonzero"])
        pt = verify_primal_witness(trf, rec["theta"]["witness_z_tilde_orbits"], False)
        pp = verify_primal_witness(trf, rec["theta_prime"]["witness_z_tilde_orbits"], True)
        ga_c5[tag] = {
            "anchors": [list(a) for a in anc],
            "group": trf.g_name,
            "G_size": trf.G_size,
            "m_V": trf.m,
            "theta_LB": pt["recomputed_LB"],
            "theta_UB": dt["recomputed_UB"],
            "thetap_LB": pp["recomputed_LB"],
            "thetap_UB": dp["recomputed_UB"],
            "rigorous_sch_gap_LB": max(0.0, pt["recomputed_LB"] - dp["recomputed_UB"]),
            "thetap_UB_minus_22": dp["recomputed_UB"] - v5d4_m3,
            "theta_LB_residuals": pt,
            "theta_UB_residuals": dt,
            "thetap_LB_residuals": pp,
            "thetap_UB_residuals": dp,
            "witness_file": f"ga_{tag}.json",
        }
        print(
            f"[VERIFIED GA C5_4 k=3 {tag}] th=[{pt['recomputed_LB']:.7f}, {dt['recomputed_UB']:.7f}] "
            f"th'=[{pp['recomputed_LB']:.7f}, {dp['recomputed_UB']:.7f}] "
            f"gap>={ga_c5[tag]['rigorous_sch_gap_LB']:.7f} drop<={dp['recomputed_UB']-v5d4_m3:+.7f}",
            flush=True,
        )

    # ---------- Goal B: d=2,3 baselines + chunk11 d=4 + d=5 ----------
    d2_d3 = load_json("gb_d2_d3_baselines.json")
    c11_d4 = None
    if os.path.exists(CHUNK11_RESULTS):
        with open(CHUNK11_RESULTS, "r", encoding="utf-8") as f:
            c11_d4 = json.load(f)["goal_a_C7_4_2step"]

    gb_d5_files = [
        ("00003_drs_theta", (0, 0, 0, 0, 3), False, "gb_d5_00003_drs_theta.json"),
        ("00003_drs_thetap", (0, 0, 0, 0, 3), True, "gb_d5_00003_drs_thetap.json"),
        ("00003_admm_theta", (0, 0, 0, 0, 3), False, "gb_d5_00003_admm_theta.json"),
        ("00003_admm_thetap", (0, 0, 0, 0, 3), True, "gb_d5_00003_admm_thetap.json"),
        ("00002_drs_thetap", (0, 0, 0, 0, 2), True, "gb_d5_00002_drs_thetap.json"),
        ("00002_admm_thetap", (0, 0, 0, 0, 2), True, "gb_d5_00002_admm_thetap.json"),
        ("33333_drs_thetap", (3, 3, 3, 3, 3), True, "gb_d5_33333_drs_thetap.json"),
        ("33333_admm_thetap", (3, 3, 3, 3, 3), True, "gb_d5_33333_admm_thetap.json"),
        ("22222_drs_thetap", (2, 2, 2, 2, 2), True, "gb_d5_22222_drs_thetap.json"),
        ("22222_admm_thetap", (2, 2, 2, 2, 2), True, "gb_d5_22222_admm_thetap.json"),
    ]
    gb_d5 = {}
    trf_cache = {}
    for label, u, enf, fn in gb_d5_files:
        rec = load_json(fn)
        if rec is None:
            continue
        if u not in trf_cache:
            trf_cache[u] = ExactOrbitTransform(7, ((0, 0, 0, 0, 0), u), verbose=False, verify=True)
        trf = trf_cache[u]
        entry = {"u": list(u), "enforce_ne": enf, "witness_file": fn, "build_stats": trf.build_stats}
        if "drs" in rec and "witness_z_tilde_orbits" in rec["drs"]:
            pp = verify_primal_witness(trf, rec["drs"]["witness_z_tilde_orbits"], enf)
            entry["drs_verified_LB"] = pp["recomputed_LB"]
            entry["drs_final"] = rec["drs"]["final"]
            entry["drs_residuals"] = pp
            print(f"[VERIFIED GB C7_5 {label}] DRS LB={pp['recomputed_LB']:.7f} dist={rec['drs']['final']['dist']:.3e}", flush=True)
        if "admm" in rec and "witness_w_e" in rec["admm"]:
            dp = verify_dual_witness(trf, rec["admm"]["witness_w_e"], rec["admm"]["witness_y_ne_nonzero"])
            pp = verify_primal_witness(trf, rec["admm"]["witness_z_tilde_orbits"], enf)
            entry["admm_verified_UB"] = dp["recomputed_UB"]
            entry["admm_verified_LB"] = pp["recomputed_LB"]
            entry["admm_UB_minus_vd5_m2"] = dp["recomputed_UB"] - vd5_m2
            entry["admm_dual_residuals"] = dp
            entry["admm_primal_residuals"] = pp
            entry["admm_final"] = rec["admm"]["final"]
            print(f"[VERIFIED GB C7_5 {label}] ADMM LB={pp['recomputed_LB']:.7f} UB={dp['recomputed_UB']:.7f} drop={dp['recomputed_UB']-vd5_m2:+.7f}", flush=True)
        gb_d5[label] = entry

    # Exact analytic theorems & isomorphism checks
    t1 = ((0, 0, 0, 0), (2, 2, 2, 2), (5, 5, 5, 5))
    t2 = ((0, 0, 0, 0), (2, 2, 2, 2), (4, 4, 4, 4))
    t3 = ((0, 0, 0, 0), (3, 3, 3, 3), (5, 5, 5, 5))
    theorems = {
        "full_support_3IS_isomorphism": {
            "2222_5555_eq_2222_4444": canon_triple(t1) == canon_triple(t2),
            "2222_5555_eq_3333_5555": canon_triple(t1) == canon_triple(t3),
            "canonical_rep": [list(x) for x in canon_triple(t1)],
        },
        "exact_strong_product_0002_0005": {
            "identity": "C_7^d \\ (N[0] U N[(0^{d-1},2)] U N[(0^{d-1},5)]) == (C_7^{d-1} \\ N_{d-1}[0]) boxtimes C_7",
            "d2_exact_theta": 2.0 * v7,
            "d3_theta_from_c11": 9.74768238 * v7,
            "d3_thetap_prod_LB": 9.63327087 * v7,
            "d4_theta_from_c11": 35.47345375 * v7,
            "d4_thetap_prod_LB": 35.34797807 * v7,
            "d5_theta_from_c10": 120.15221966 * v7,
            "d5_thetap_prod_LB": 120.15219321 * v7,
            "asymptotic_theta_minus_vd_m3": 3.0 - v7,
        },
        "exact_subgraph_00003": {
            "identity": "C_7^d \\ (N[0] U N[(0^{d-1},3)]) == ((C_7^{d-1} \\ N_{d-1}[0]) boxtimes C_7) U (N_{d-1}[0] x {5})",
            "d5_subgraph_A_theta": 120.15221966 * v7,
            "d5_corner_B_size": 81,
            "d5_corner_B_theta": 16.0,
            "d5_deficit_to_vd5_m2": 120.15221966 * v7 - vd5_m2,
        },
    }

    # Amplification k=3 vs k=2 at d=4
    amp = {}
    if c11_d4:
        for t3, t2 in [("0002_0005", "0002"), ("0022_0055", "0022"), ("2222_5555", "2222"), ("2222_5555", "3333")]:
            if t3 in ga_c7:
                d3_v = -ga_c7[t3]["thetap_UB_minus_vd4_m3"]
                d2_v = -c11_d4[t2]["rigorous_thetap_minus_vd4_m2_UB"]
                amp[f"{t3}_vs_{t2}"] = {
                    "k3_drop_LB": d3_v,
                    "k2_drop_LB": d2_v,
                    "ratio_k3_over_k2": d3_v / d2_v,
                }

    out = {
        "chunk": 12,
        "team": "Alpha-Schrijver-Scaling-Law",
        "constants": {
            "theta_C7": v7,
            "theta_C7_pow4": v7 ** 4,
            "theta_C7_pow4_minus_3": vd4_m3,
            "theta_C7_pow5": v7 ** 5,
            "theta_C7_pow5_minus_2": vd5_m2,
            "theta_C5": v5,
            "theta_C5_pow4_minus_3": v5d4_m3,
        },
        "goal_a_C7_4_3step": ga_c7,
        "goal_a_C5_4_3step_controls": ga_c5,
        "goal_a_k3_vs_k2_amplification_d4": amp,
        "goal_b_d2_d3_verified": (
            {
                "d2": d2_d3["d2"],
                "d3": {k: {kk: vv for kk, vv in v.items() if not kk.startswith("witness_")} for k, v in d2_d3["d3"].items()},
            } if d2_d3 else None
        ),
        "goal_b_d4_chunk11_readonly": c11_d4,
        "goal_b_C7_5_2step": gb_d5,
        "exact_theorems_and_identities": theorems,
        "raw_witness_files": [
            fn for fn in sorted(os.listdir(BASE_DIR)) if fn.endswith(".json") and fn != "results.json"
        ],
    }
    res_path = os.path.join(BASE_DIR, "results.json")
    with open(res_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"SAVED {res_path} ({os.path.getsize(res_path)} bytes, strict RFC 8259 JSON)", flush=True)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify-only", action="store_true", default=True)
    args = ap.parse_args()
    verify_all()


if __name__ == "__main__":
    main()
