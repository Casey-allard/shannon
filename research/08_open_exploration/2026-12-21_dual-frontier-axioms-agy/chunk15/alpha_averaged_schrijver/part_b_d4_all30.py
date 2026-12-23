#!/usr/bin/env python3
"""Part B (d = 4) — Complete ALL-30-Orbit Atlas of C_7^4 \\ (N[0] U N[u])!

Computes rigorous Lovasz theta and Schrijver theta' dual UBs + certified primal
LBs (with full raw witness JSONs saved in witnesses_c7_d4/) for EVERY SINGLE ONE
of the 30 B_4 non-adjacent pair orbits of C_7^4 (sum |orb(u)| = 2,320 = 2401 - 81).

Then solves the exact Fourier-domain optimal-face LP:
  M <= 2 + max_{w in F_4(M)} sum_{u in O_4} (w_u / (M - 1)) * theta'_UB(H_u)
across:
  (i)   unconstrained simplex Delta
  (ii)  exact Lovasz optimal-face (k_hat(xi) = 0 outside {xi : 3 in xi} U {0})
  (iii) exact B_4-symmetrized Schrijver 2-point SDP polytope F_4(M)
  (iii*)exact fixed point M* solving M* = 2 + max_{w in F_4(M*)} E_w[theta'_UB(H_u)]!

Supports incremental resume (skips already-saved witness JSONs unless --force)
and parallel worker execution via --orbits or --shard.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, DIR)

from fourier_lp import build_fourier_data, solve_fixed_point, solve_optimal_face_lp
from sym_general import (
    Exact2StepTransform,
    solve_lse_dual,
    vartheta_cn,
)

WITNESS_DIR = os.path.join(DIR, "witnesses_c7_d4")


def solve_one_orbit(args_tuple):
    u, force, mode_cfg = args_tuple
    os.makedirs(WITNESS_DIR, exist_ok=True)
    uname = "".join(map(str, u))
    wpath = os.path.join(WITNESS_DIR, f"c7_d4_{uname}.json")
    v7 = vartheta_cn(7)
    ref = v7**4 - 2.0

    if os.path.exists(wpath) and not force:
        with open(wpath, "r", encoding="utf-8") as f:
            d = json.load(f)
        return {
            "u": list(u),
            "cached": True,
            "m": d["invariants"]["m"],
            "g_name": d["invariants"]["g_name"],
            "Gu_order": d["invariants"]["Gu_order"],
            "max_blk": d["invariants"]["max_blk"],
            "n_e": d["invariants"]["n_e"],
            "n_ne": d["invariants"]["n_ne"],
            "theta_UB": d["theta"]["UB"],
            "theta_LB": d["theta"]["LB"],
            "thetap_UB": d["thetap"]["UB"],
            "thetap_LB": d["thetap"]["LB"],
            "elapsed_s": d.get("elapsed_s", 0.0),
            "witness_file": f"witnesses_c7_d4/c7_d4_{uname}.json",
        }

    t0 = time.time()
    trf = Exact2StepTransform(7, u)
    g0_ord = trf.G

    # Adaptive iteration schedule: fast & ultra-tight for all group sizes!
    if g0_ord >= 12:
        tau_sched = [(0.5, 60), (0.12, 80), (0.035, 100), (0.01, 100), (0.003, 90)]
        as_cfg = [
            (0.15, 70, 2500),
            (0.05, 80, 3500),
            (0.015, 90, 5000),
            (0.005, 90, 6000),
            (0.002, 80, 6000),
        ]
        maxcor = 25
    elif g0_ord >= 4:
        tau_sched = [(0.6, 50), (0.15, 65), (0.04, 75), (0.012, 75), (0.004, 65)]
        as_cfg = [
            (0.18, 55, 3000),
            (0.06, 65, 4500),
            (0.02, 70, 6000),
            (0.007, 70, 8000),
        ]
        maxcor = 20
    else:
        # Smallest groups (G0=2, |Gu|=4): max_blk ~ 560-634
        # Still fast on Apple Silicon BLAS with focused schedule!
        tau_sched = [(0.8, 40), (0.2, 50), (0.06, 55), (0.02, 55)]
        as_cfg = [
            (0.20, 45, 4000),
            (0.07, 50, 6000),
            (0.025, 50, 8000),
            (0.009, 45, 10000),
        ]
        maxcor = 15

    if mode_cfg == "polish":
        # Deeper polish schedule for highest-weight orbits in LP
        tau_sched = [(0.5, 60), (0.1, 80), (0.025, 100), (0.008, 120), (0.0025, 120), (0.001, 100)]
        as_cfg = [
            (0.12, 80, 4000),
            (0.035, 100, 6000),
            (0.01, 110, 9000),
            (0.003, 120, 12000),
            (0.001, 100, 15000),
        ]
        maxcor = 25

    rt = solve_lse_dual(trf, False, tau_schedule=tau_sched, maxcor=maxcor, verbose=False)
    rp = solve_lse_dual(
        trf, True,
        init_w_e=np.array(rt["witness_w_e"]),
        activeset_cfg=as_cfg,
        maxcor=maxcor,
        verbose=False,
    )
    el = round(time.time() - t0, 2)

    rec = {
        "graph": "C_7^4",
        "u": list(u),
        "ref_v7_4_minus_2": ref,
        "solver": "LSE_LBFGSB_ACTIVESET_FROB_PRECOND",
        "schedule": mode_cfg,
        "elapsed_s": el,
        "invariants": trf.invariants,
        "theta": {
            "UB": rt["UB"], "LB": rt["LB"], "gap": rt["gap"],
            "elapsed_s": rt["elapsed_s"], "tot_fev": rt["tot_fev"],
            "dual_check": rt["dual_check"], "primal_check": rt["primal_check"],
            "primal_residuals": rt["primal_residuals"],
            "witness_w_e": rt["witness_w_e"],
            "witness_z_tilde_orbits": rt["witness_z_tilde_orbits"],
        },
        "thetap": {
            "UB": rp["UB"], "LB": rp["LB"], "gap": rp["gap"],
            "elapsed_s": rp["elapsed_s"], "tot_fev": rp["tot_fev"],
            "dual_check": rp["dual_check"], "primal_check": rp["primal_check"],
            "primal_residuals": rp["primal_residuals"],
            "witness_w_e": rp["witness_w_e"],
            "witness_y_ne_nonzero": rp["witness_y_ne_nonzero"],
            "witness_z_tilde_orbits": rp["witness_z_tilde_orbits"],
        },
    }
    tmp = wpath + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(rec, f, allow_nan=False)
    os.replace(tmp, wpath)

    return {
        "u": list(u),
        "cached": False,
        "m": trf.m,
        "g_name": trf.invariants["g_name"],
        "Gu_order": trf.invariants["Gu_order"],
        "max_blk": trf.invariants["max_blk"],
        "n_e": trf.invariants["n_e"],
        "n_ne": trf.invariants["n_ne"],
        "theta_UB": rt["UB"],
        "theta_LB": rt["LB"],
        "thetap_UB": rp["UB"],
        "thetap_LB": rp["LB"],
        "elapsed_s": el,
        "witness_file": f"witnesses_c7_d4/c7_d4_{uname}.json",
    }


def analyze_lp(fdata: dict, rows_by_u: dict) -> dict:
    v7 = vartheta_cn(7)
    M_v = v7**4
    u_orbs = fdata["u_orbs"]
    thetap_ubs = [rows_by_u[u]["thetap_UB"] for u in u_orbs]
    theta_ubs = [rows_by_u[u]["theta_UB"] for u in u_orbs]

    lp_uncon = solve_optimal_face_lp(fdata, thetap_ubs, M_v, mode="unconstrained")
    lp_lov_face = solve_optimal_face_lp(fdata, thetap_ubs, M_v, mode="lovasz_face")
    lp_sch_at_v = solve_optimal_face_lp(fdata, thetap_ubs, M_v, mode="schrijver_psd")
    lp_sch_no_nn = solve_optimal_face_lp(fdata, thetap_ubs, M_v, mode="lovasz_psd_no_nn")
    fp_thetap = solve_fixed_point(fdata, thetap_ubs, m_lo=2.0, m_hi=M_v, mode="schrijver_psd")
    fp_theta = solve_fixed_point(fdata, theta_ubs, m_lo=2.0, m_hi=M_v, mode="schrijver_psd")

    # Also evaluate exact averaging at M = 121.0, 120.5, 120.0
    sweep = {}
    for M_test in [121.15219320863992, 121.0, 120.5, 120.0, 119.5]:
        r = solve_optimal_face_lp(fdata, thetap_ubs, M_test, mode="schrijver_psd")
        sweep[f"{M_test:.4f}"] = {
            "M": M_test,
            "bound_2_plus_avg": r["bound_2_plus_avg"],
            "gap_vs_M": r["gap_vs_M"],
            "p_has_zero": r["p_has_zero"],
            "p_full_support": r["p_full_support"],
            "top_orbits": r["p_top_orbits"][:8],
        }

    return {
        "d": 4,
        "vartheta_4": M_v,
        "n_orbits": len(u_orbs),
        "sum_orb_sizes": int(np.sum(fdata["sizes"])),
        "lp_unconstrained": lp_uncon,
        "lp_lovasz_face_at_v4": lp_lov_face,
        "lp_schrijver_psd_at_v4": lp_sch_at_v,
        "lp_lovasz_psd_no_nn_at_v4": lp_sch_no_nn,
        "fixed_point_thetap": fp_thetap,
        "fixed_point_theta": fp_theta,
        "sweep_M": sweep,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--mode", choices=["standard", "polish"], default="standard")
    ap.add_argument("--only", nargs="*", help="Only run specific orbits like 0003 2222")
    ap.add_argument("--summarize-only", action="store_true")
    args = ap.parse_args()

    t_all = time.time()
    v7 = vartheta_cn(7)
    ref = v7**4 - 2.0
    fdata = build_fourier_data(7, 4)
    u_orbs = fdata["u_orbs"]
    sizes = fdata["sizes"]
    assert len(u_orbs) == 30 and int(np.sum(sizes)) == 2320

    if args.only:
        sel = set(args.only)
        todo = [u for u in u_orbs if "".join(map(str, u)) in sel]
    else:
        todo = list(u_orbs)

    rows_by_u = {}
    if not args.summarize_only:
        # Sort largest group first so fast orbits finish right away and log progress
        def g0_est(u):
            from collections import Counter
            c = Counter(u)
            return (2**c[0] * math.factorial(c[0])) * math.factorial(c[1]) * math.factorial(c[2]) * math.factorial(c[3])
        todo_sorted = sorted(todo, key=lambda u: -g0_est(u))
        print(f"=== Running {len(todo_sorted)} C_7^4 orbits with {args.workers} workers (mode={args.mode}) ===", flush=True)

        if args.workers <= 1:
            for idx, u in enumerate(todo_sorted, 1):
                r = solve_one_orbit((u, args.force, args.mode))
                rows_by_u[tuple(r["u"])] = r
                print(
                    f"  [{idx:2d}/{len(todo_sorted)}] u={tuple(r['u'])} ({r['g_name']}, m={r['m']}, blk={r['max_blk']}) "
                    f"theta={r['theta_UB']:.6f} thetap={r['thetap_UB']:.6f} "
                    f"drop={r['thetap_UB']-ref:+.6f} sch={r['theta_UB']-r['thetap_UB']:+.6f} "
                    f"({'cached' if r['cached'] else str(r['elapsed_s'])+'s'})",
                    flush=True,
                )
        else:
            tasks = [(u, args.force, args.mode) for u in todo_sorted]
            with ProcessPoolExecutor(max_workers=args.workers) as ex:
                futs = {ex.submit(solve_one_orbit, t): t[0] for t in tasks}
                done = 0
                for fut in as_completed(futs):
                    done += 1
                    r = fut.result()
                    rows_by_u[tuple(r["u"])] = r
                    print(
                        f"  [{done:2d}/{len(todo_sorted)}] u={tuple(r['u'])} ({r['g_name']}, m={r['m']}, blk={r['max_blk']}) "
                        f"theta={r['theta_UB']:.6f} thetap={r['thetap_UB']:.6f} "
                        f"drop={r['thetap_UB']-ref:+.6f} sch={r['theta_UB']-r['thetap_UB']:+.6f} "
                        f"({'cached' if r['cached'] else str(r['elapsed_s'])+'s'})",
                        flush=True,
                    )

    # Load all available cached orbits
    all_rows = []
    for u in u_orbs:
        uname = "".join(map(str, u))
        wp = os.path.join(WITNESS_DIR, f"c7_d4_{uname}.json")
        if os.path.exists(wp):
            with open(wp, "r", encoding="utf-8") as f:
                d = json.load(f)
            row = {
                "u": list(u),
                "orb_size": int(sizes[u_orbs.index(u)]),
                "g_name": d["invariants"]["g_name"],
                "Gu_order": d["invariants"]["Gu_order"],
                "m": d["invariants"]["m"],
                "max_blk": d["invariants"]["max_blk"],
                "n_e": d["invariants"]["n_e"],
                "n_ne": d["invariants"]["n_ne"],
                "witness_file": f"witnesses_c7_d4/c7_d4_{uname}.json",
                "theta_UB": d["theta"]["UB"],
                "theta_LB": d["theta"]["LB"],
                "thetap_UB": d["thetap"]["UB"],
                "thetap_LB": d["thetap"]["LB"],
                "sch_gap_est": d["theta"]["UB"] - d["thetap"]["UB"],
                "drop_thetap_UB": d["thetap"]["UB"] - ref,
                "drop_theta_UB": d["theta"]["UB"] - ref,
                "elapsed_s": d.get("elapsed_s", 0.0),
                "n_y_pos": d["thetap"]["dual_check"]["n_y_pos"],
                "n_y_gt_1e3": d["thetap"]["dual_check"]["n_y_gt_1e3"],
                "sum_y_w": d["thetap"]["dual_check"]["sum_y_w"],
            }
            all_rows.append(row)
            rows_by_u[u] = row

    out = {
        "d": 4,
        "vartheta_C7": v7,
        "vartheta_4": v7**4,
        "ref_v7_4_minus_2": ref,
        "n_orbits_done": len(all_rows),
        "n_orbits_total": 30,
        "orbits": all_rows,
        "total_elapsed_s": round(time.time() - t_all, 2),
    }

    if len(all_rows) == 30:
        lp_sum = analyze_lp(fdata, rows_by_u)
        out["optimal_face_lp"] = lp_sum
        print(f"=== COMPLETE 30/30 C_7^4 Optimal-Face Summary (vartheta^4 = {v7**4:.6f}) ===", flush=True)
        print(f"  (i)   unconstrained:          2 + max = {lp_sum['lp_unconstrained']['bound_2_plus_avg']:.6f} (vs v^4: {lp_sum['lp_unconstrained']['bound_2_plus_avg']-v7**4:+.6f})", flush=True)
        print(f"  (ii)  lovasz_face (at v^4):   2 + avg = {lp_sum['lp_lovasz_face_at_v4']['bound_2_plus_avg']:.6f} (vs v^4: {lp_sum['lp_lovasz_face_at_v4']['bound_2_plus_avg']-v7**4:+.6f})", flush=True)
        print(f"  (iii) schrijver_psd (at v^4): 2 + avg = {lp_sum['lp_schrijver_psd_at_v4']['bound_2_plus_avg']:.6f} (vs v^4: {lp_sum['lp_schrijver_psd_at_v4']['bound_2_plus_avg']-v7**4:+.6f})", flush=True)
        fp = lp_sum["fixed_point_thetap"]
        fpt = lp_sum["fixed_point_theta"]
        print(f"  (iii*)fixed point M*(thetap): {fp['M_star']:.6f} (UB={fp['M_star_UB']:.6f}, vs v^4: {fp['M_star_UB']-v7**4:+.6f})", flush=True)
        print(f"  (iii*)fixed point M*(theta):  {fpt['M_star']:.6f} (UB={fpt['M_star_UB']:.6f}, vs v^4: {fpt['M_star_UB']-v7**4:+.6f})", flush=True)
        lp_b = fp["lp_at_UB"]
        print(f"  p* has_zero={lp_b['p_has_zero']:.4f}, full_supp={lp_b['p_full_support']:.4f}", flush=True)
        for item in lp_b["p_top_orbits"][:10]:
            print(f"    u={item['u']} p={item['p']:.5f} h={item['h']:.6f} (drop={item['h']-ref:+.6f})", flush=True)

    out_path = os.path.join(DIR, "part_b_d4_all30.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"[SAVED] {out_path} ({len(all_rows)}/30 orbits, {out['total_elapsed_s']}s)", flush=True)


if __name__ == "__main__":
    main()
