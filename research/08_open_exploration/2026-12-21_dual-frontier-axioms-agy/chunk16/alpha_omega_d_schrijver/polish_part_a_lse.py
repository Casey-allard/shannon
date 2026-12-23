#!/usr/bin/env python3
"""Ultra-deep LSE L-BFGS-B + active-set continuation polish on the active
LP-support + top-tightest orbits of Part A (C_7^3, k = 3), checking exact
primal-dual convergence and updating part_a_c7_d3_k3.json cleanly.
"""
from __future__ import annotations

import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, DIR)
CHUNK15_DIR = os.path.abspath(os.path.join(DIR, "..", "..", "chunk15", "alpha_averaged_schrijver"))
sys.path.insert(0, CHUNK15_DIR)

from common import VARTHETA_C7, build_induced_hs, load_json_strict, save_json_strict, solve_hs_lse
from fourier_lp import build_fourier_data
from part_a_c7_d3_k3 import solve_k3_fourier_lp

WIT_DIR = os.path.join(DIR, "witnesses_c7_d3_k3")


def polish_one(args):
    tid, S_list = args
    S = [tuple(x) for x in S_list]
    wpath = os.path.join(WIT_DIR, f"t{tid:03d}.json")
    rec = load_json_strict(wpath)
    hs = build_induced_hs(7, 3, S)
    old_th = rec["theta"]["UB"]
    old_tp = rec["thetap"]["UB"]

    # Deep theta polish (warm-started from saved w_e)
    rt = solve_hs_lse(
        hs, False,
        init_w_e=np.array(rec["theta"]["witness_w_e"], dtype=np.float64),
        tau_schedule=[(0.005, 80), (0.0012, 100), (0.0003, 120)],
        maxcor=25,
        use_z2_blocks=True,
        certify_primal=True,
    )
    if rt["UB"] < old_th:
        rec["theta"] = {
            "init_UB": rt["init_UB"],
            "UB": rt["UB"],
            "LB": rt["LB"],
            "gap": rt["gap"],
            "tot_fev": rt["tot_fev"],
            "primal_info": rt["primal_info"],
            "witness_w_e": rt["witness_w_e"],
        }

    # Deep theta' polish (warm-started from saved w_e, y_ne)
    y0 = np.zeros(hs["n_ne"], dtype=np.float64)
    for k, v in rec["thetap"]["witness_y_ne_nonzero"]:
        y0[int(k)] = max(0.0, float(v))
    rp = solve_hs_lse(
        hs, True,
        init_w_e=np.array(rec["thetap"]["witness_w_e"], dtype=np.float64),
        init_y_ne=y0,
        activeset_cfg=[(0.005, 90, 4000), (0.0015, 110, 6000), (0.0004, 120, 9000)],
        maxcor=25,
        use_z2_blocks=True,
        tol_drop_ne=1e-7,
        certify_primal=True,
    )
    if rp["UB"] < old_tp:
        rec["thetap"] = {
            "init_UB": rp["init_UB"],
            "UB": rp["UB"],
            "LB": rp["LB"],
            "gap": rp["gap"],
            "tot_fev": rp["tot_fev"],
            "n_y_pos": rp["n_y_pos"],
            "primal_info": rp["primal_info"],
            "witness_w_e": rp["witness_w_e"],
            "witness_y_ne_nonzero": rp["witness_y_ne_nonzero"],
        }
    rec["polished"] = True
    save_json_strict(wpath, rec, indent=None)
    return {
        "tid": tid,
        "old_th": old_th,
        "new_th": rec["theta"]["UB"],
        "old_tp": old_tp,
        "new_tp": rec["thetap"]["UB"],
        "tp_LB": rec["thetap"]["LB"],
        "n_y": rec["thetap"]["n_y_pos"],
    }


def main():
    t0 = time.time()
    p_json = os.path.join(DIR, "part_a_c7_d3_k3.json")
    data = load_json_strict(p_json)
    orbits = data["orbits_meta"]
    rows = data["orbit_results"]
    fdata = build_fourier_data(7, 3)

    # Polish ALL LP-support triples (both thetap and theta and lovasz_face) + top 25 tightest!
    for round_i in range(2):
        h_tp = np.array([r["best_thetap_UB"] for r in rows], dtype=np.float64)
        h_th = np.array([r["best_theta_UB"] for r in rows], dtype=np.float64)
        lp_tp = solve_k3_fourier_lp(orbits, h_tp, fdata)
        lp_th = solve_k3_fourier_lp(orbits, h_th, fdata)
        tids = sorted(set(
            [int(x["tid"]) for x in lp_tp["lp_at_UB"]["top_triples"]]
            + [int(x["tid"]) for x in lp_tp["lp_lovasz_face_at_v3"]["top_triples"]]
            + [int(x["tid"]) for x in lp_th["lp_at_UB"]["top_triples"]]
            + [int(x) for x in np.argsort(-h_tp)[:25]]
        ))
        print(f"[Polish round {round_i+1}] Polishing {len(tids)} orbits (current M*^(3)(3)={lp_tp['M_star_UB']:.8f})...", flush=True)
        with ProcessPoolExecutor(max_workers=3) as ex:
            futs = [ex.submit(polish_one, (tid, orbits[tid]["S"])) for tid in tids]
            for fut in as_completed(futs):
                pr = fut.result()
                tid = pr["tid"]
                rows[tid]["theta_UB"] = pr["new_th"]
                rows[tid]["best_theta_UB"] = pr["new_th"]
                rows[tid]["thetap_UB"] = pr["new_tp"]
                rows[tid]["best_thetap_UB"] = pr["new_tp"]
                rows[tid]["thetap_LB"] = pr["tp_LB"]
                rows[tid]["drop_thetap_UB"] = pr["new_tp"] - (VARTHETA_C7**3 - 3.0)
                rows[tid]["sch_gap"] = pr["new_th"] - pr["new_tp"]
                if pr["old_tp"] - pr["new_tp"] > 1e-5:
                    print(
                        f"  tid={tid:3d}: tp {pr['old_tp']:.6f} -> {pr['new_tp']:.6f} (d={pr['new_tp']-pr['old_tp']:+.6f}) "
                        f"LB={pr['tp_LB']:.4f} n_y={pr['n_y']}",
                        flush=True,
                    )

    h_tp = np.array([r["best_thetap_UB"] for r in rows], dtype=np.float64)
    h_th = np.array([r["best_theta_UB"] for r in rows], dtype=np.float64)
    lp_tp = solve_k3_fourier_lp(orbits, h_tp, fdata)
    lp_th = solve_k3_fourier_lp(orbits, h_th, fdata)
    orb_tot = np.array([o["orb_total_size"] for o in orbits], dtype=np.float64)
    orb_tot /= orb_tot.sum()
    avg_unif_tp = 3.0 + float(np.dot(orb_tot, h_tp))
    v3 = VARTHETA_C7 ** 3

    data["lp_thetap_best"] = lp_tp
    data["lp_theta_best"] = lp_th
    data["lp_thetap_lse"] = lp_tp
    data["lp_theta_lse"] = lp_th
    data["stats_thetap_UB"] = {
        "min": float(np.min(h_tp)),
        "median": float(np.median(h_tp)),
        "max": float(np.max(h_tp)),
        "uniform_3is_avg_3_plus_h": avg_unif_tp,
        "uniform_3is_rel_gap_pct": float(100.0 * (avg_unif_tp - v3) / v3),
    }
    data["comparison"]["M_star_d3_k3"] = lp_tp["M_star_UB"]
    data["comparison"]["delta_ratio_k3_over_k2_at_d3"] = float((v3 - lp_tp["M_star_UB"]) / (v3 - data["comparison"]["M_star_d3_k2"]))
    data["polished_elapsed_s"] = round(time.time() - t0, 2)
    save_json_strict(p_json, data, indent=2)
    print(f"\n[DONE] Polished M*^(3)(3, thetap) = {lp_tp['M_star_UB']:.8f} ({lp_tp['M_star_minus_v3']:+.6f}, {lp_tp['rel_gap_pct']:+.4f}%)", flush=True)
    print(f"       Polished M*^(3)(3, theta)  = {lp_th['M_star_UB']:.8f} ({lp_th['M_star_minus_v3']:+.6f}, {lp_th['rel_gap_pct']:+.4f}%)", flush=True)
    print(f"       Unconstr 3 + max(thetap)   = {lp_tp['lp_unconstrained']['bound_3_plus_avg']:.8f} ({lp_tp['lp_unconstrained']['bound_3_plus_avg']-v3:+.6f})", flush=True)
    print(f"       LP elapsed = {data['polished_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
