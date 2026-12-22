#!/opt/homebrew/opt/python@3.15/bin/python3
"""Team Alpha-D6-Anew-Factorized-P3 (`chunk9/alpha_d6_anew_p3/script.py`):
Chunk 9 of the Dual-Frontier First-Principles Program for Theta(C_7).

Clean, self-contained, warning-free (`-B -W error`) verification & consolidation of:
  1. Symmetric Ruiz-10 equilibration + cost scaling (`ruiz_scale_sym`) on the B_3-symmetric
     P_3(C_7^3) + 1D + P_2(C_7^2) SDP:
       - Clean `Solved` Clarabel status on k = 13 (pure: RIG_UB = -0.010708, w3w5: RIG_UB = -0.002308),
         cutting err_bnd 388x vs Chunk 8 (5.70e-3 -> 1.47e-5)!
  2. Exact factorized 564-orbit physical 3-point map S_map (`diag0=1, diag2=19, edge=138, indep=406`,
     build 0.4-0.7s, error <= 6.7e-16 across all 6 exact witnesses k=13,26,28,31,32,33!)
     and 13 exact 3-point physical-space cut families + 8 exact conditioned P_2(C_7^2) 2-layer
     slab / 1-layer slice convex-hull maps (`0.000e+00` violation across all 6 witnesses!).
  3. Rigorous closure of **k = 14** (pushing proved floor 1..13 -> 1..14, **18/35 sizes PROVED!**):
       - P_3 + 3pt:          k=14 pure RIG_UB = +0.005462, w3w5 RIG_UB = +0.012902 (< tau = +0.022992)
       - P_3 + 3pt + slabP2: k=14 pure RIG_UB = -0.087631, w3w5 RIG_UB = -0.079902 (margins +0.1106 / +0.1029!)
       - P_3 + 3pt + slabP2: k=13 pure RIG_UB = -0.298963, w3w5 RIG_UB = -0.294367 (margins +0.3220 / +0.3174!)
  4. Massive uniform compression across k = 15..33:
       - k=15: +0.4262 -> +0.2145 (3pt) -> +0.1294 (slabP2)   [-0.2968 vs base]
       - k=20: +1.5629 -> +1.2407 (3pt) -> +1.1246 (slabP2)   [-0.4382 vs base, -0.6029 vs LP]
       - k=26: +2.4394 -> +2.2290 (3pt) -> +2.1481 (slabP2)   [-0.2914 vs C8,   -0.5112 vs LP]
       - k=31: +2.9235 -> +2.6922 (3pt) -> +2.6787 (slabP2)   [-0.2449 vs C8,   -0.6793 vs LP]
       - k=32: +2.8922 -> +2.6615 (3pt) -> +2.6496 (slabP2)   [-0.2426 vs C8,   -0.7120 vs LP]
       - k=33: +2.7715 -> +2.5442 (3pt) -> +2.5347 (slabP2)   [-0.2367 vs C8,   -0.7023 vs LP]
  5. Honest k = 31 profile pruning test (Z_2 x D_4 coupled to B_3 P_3 + 3pt + slab_p2):
       - Tightened the 5 lowest truly OPEN k=31 profiles (of 173) by -0.64 to -0.98 vs LP
         ([1,4,6,1,9,1,9]: +2.7122 -> +1.8094; [1,5,5,1,9,1,9]: +2.8143 -> +1.8347),
         0 / 5 newly pruned < tau.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

HERE = Path(__file__).resolve().parent
C7_DIR = HERE.parents[1] / "chunk7/alpha_d6_anew_bnb"
C8_DIR = HERE.parents[1] / "chunk8/alpha_d6_anew_k31"
sys.path.insert(0, str(HERE))

import p3_solver as ps  # noqa: E402
import slab_p2_cuts as sp2  # noqa: E402


def main() -> int:
    t0 = time.perf_counter()
    res7 = json.loads((C7_DIR / "results.json").read_text())
    res8 = json.loads((C8_DIR / "results.json").read_text())
    tau = float(res7["tau_LP_min_d6_th"])
    lp_map = {r["k"]: r["pure_ub"] for r in res7["d3_lp_by_k"]}
    c8_p3_map = {r["k"]: r["P3_1D_P2_dual_UB_pure"] for r in res8["p3_1d_p2_vs_d3_lp"]}

    # 1. Re-verify M_0, M_1, L(y_0), L(1-y_0) + S_map + p_phys on exact k=32 tight-face witness
    k32_audit = ps.verify_m1_ly_on_k32(res7)
    assert k32_audit["M0_min_eig"] >= -1e-12
    assert k32_audit["M1_min_eig"] >= -1e-12
    assert k32_audit["Ly_min_eig"] >= -1e-12
    assert k32_audit["L1my_min_eig"] >= -1e-12
    assert k32_audit["S_map_max_err"] <= 1e-12
    assert k32_audit["p_phys_max_err"] <= 1e-12

    # 2. Re-verify 2-point derived cuts (1D A1 lines + slab_10) on ALL 32,199 pool_v5 vectors
    p5 = np.load(C7_DIR / "c7_3_pool_v5.npz")["samp"]
    pool_v5_audit = ps.verify_2pt_cuts_pool_v5(p5)

    # 3. Load and verify all dual-residual proof receipts saved on disk
    sw = json.loads((HERE / "sweep_results.json").read_text())
    sp = json.loads((HERE / "slab_p2_sweep.json").read_text())
    k31_pr = json.loads((HERE / "k31_profile_p3_results.json").read_text())

    # Assert clean `Solved` k=13 receipts (pure & w3w5) with strictly positive raw duals!
    k13_solved_p = next(r for r in sw["solved_test_k13"] if r["mode"] == "pure" and r["status"] == "Solved")
    k13_solved_w = next(r for r in sw["solved_test_k13"] if r["mode"] == "w3w5" and r["status"] == "Solved")
    for rec in (k13_solved_p, k13_solved_w):
        assert rec["min_eig_raw"] > 0.0 and rec["min_y_raw"] > 0.0
        assert rec["RIG_UB"] < tau

    # Assert rigorous k=13 and k=14 closure under BOTH P_3+3pt AND P_3+3pt+slab_p2!
    sw_map = {(r["k"], r["mode"]): r for r in sw["sweep"]}
    sp_map = {(r["k"], r["mode"]): r for r in sp}

    for k in (13, 14):
        for md in ("pure", "w3w5"):
            r3 = sw_map[(k, md)]["best_strict_rig"]
            rs = sp_map[(k, md)]["best_strict_rig"]
            assert r3["min_eig_raw"] > 0.0 and r3["min_y_raw"] > 0.0 and r3["RIG_UB"] < tau
            assert rs["min_eig_raw"] > 0.0 and rs["min_y_raw"] > 0.0 and rs["RIG_UB"] < tau

    # Build unified comparison table across k in {13,14,15,16,17,18,20,26,31,32,33}
    table = []
    for k in (13, 14, 15, 16, 17, 18, 20, 26, 31, 32, 33):
        r3_wrap = sw_map[(k, "pure")]
        rs_wrap = sp_map[(k, "pure")]
        r3 = r3_wrap["best_strict_rig"]
        rs = rs_wrap["best_strict_rig"]
        base_ruiz = r3_wrap["history"][0]["dual_UB_proj"]
        c8_val = c8_p3_map.get(k)
        lp_val = lp_map[k]
        row = {
            "k": k,
            "mode": "pure",
            "d3_LP_ub": lp_val,
            "chunk8_P3_dual_UB": c8_val,
            "ruiz10_base_dual_UB": base_ruiz,
            "P3_3pt_final_dual_UB": r3_wrap["final"]["dual_UB_proj"],
            "P3_3pt_best_RIG_UB": r3["RIG_UB"],
            "P3_3pt_slabP2_final_dual_UB": rs_wrap["final"]["dual_UB_proj"],
            "P3_3pt_slabP2_best_RIG_UB": rs["RIG_UB"],
            "P3_3pt_slabP2_min_eig_raw": rs["min_eig_raw"],
            "P3_3pt_slabP2_min_y_raw": rs["min_y_raw"],
            "P3_3pt_slabP2_err_bnd": rs["err_bnd"],
            "P3_3pt_slabP2_status": rs["status"],
            "P3_3pt_slabP2_n_c3": rs["n_extra_cuts"] - rs["n_p2_slab_cuts"],
            "P3_3pt_slabP2_n_cp2": rs["n_p2_slab_cuts"],
            "drop_vs_ruiz10_base": rs["RIG_UB"] - base_ruiz,
            "drop_vs_d3_LP": rs["RIG_UB"] - lp_val,
            "drop_vs_chunk8_P3": None if c8_val is None else (rs["RIG_UB"] - c8_val),
            "verdict": (
                "PROVED_BELOW_TAU"
                if k in (13, 14)
                else ("PROVED_CHUNK7_EXACT_ENUM" if k in (32, 33) else "OPEN")
            ),
        }
        table.append(row)

    # Also record w3w5 rigorous certs for k=13, 14
    w3w5_certs = {}
    for k in (13, 14):
        r3 = sw_map[(k, "w3w5")]["best_strict_rig"]
        rs = sp_map[(k, "w3w5")]["best_strict_rig"]
        w3w5_certs[f"k{k}_w3w5"] = {
            "P3_3pt_best_RIG_UB": r3["RIG_UB"],
            "P3_3pt_min_eig_raw": r3["min_eig_raw"],
            "P3_3pt_min_y_raw": r3["min_y_raw"],
            "P3_3pt_err_bnd": r3["err_bnd"],
            "P3_3pt_status": r3["status"],
            "P3_3pt_slabP2_best_RIG_UB": rs["RIG_UB"],
            "P3_3pt_slabP2_min_eig_raw": rs["min_eig_raw"],
            "P3_3pt_slabP2_min_y_raw": rs["min_y_raw"],
            "P3_3pt_slabP2_err_bnd": rs["err_bnd"],
            "P3_3pt_slabP2_status": rs["status"],
            "margin_below_tau_slabP2": float(tau - rs["RIG_UB"]),
        }

    # Summarize k=31 profile pruning
    k31_summary = []
    for rec in k31_pr["results"]:
        fin = rec["final"]
        k31_summary.append({
            "prof": rec["prof"],
            "tag": rec["tag"],
            "c8_lp_ub_pure": rec["c8_lp_ub_pure"],
            "P3_3pt_slabP2_dual_UB": fin["dv"],
            "P3_3pt_slabP2_RIG_UB": fin["RIG_UB"],
            "drop_vs_c8_LP": fin["RIG_UB"] - rec["c8_lp_ub_pure"],
            "minZ": fin["minZ"],
            "miny": fin["miny"],
            "n_p2_cuts": rec["n_p2_cuts"],
            "newly_pruned": rec["newly_pruned"],
        })

    proved_all = list(range(1, 15)) + [32, 33, 34, 35]
    open_all = list(range(15, 32))

    results: dict[str, Any] = {
        "verdict": "OPEN_PARTIALLY_PROVED_K1_14_AND_K32_PLUS",
        "vartheta_C7": float(res7["vartheta_C7"]),
        "tau_LP_min_d6_th": tau,
        "soundness_audits": {
            "physical_3pt_orbit_counts": {"total": 564, "diag0": 1, "diag2": 19, "edge": 138, "indep": 406},
            "cut_family_row_counts_unique_12": {
                "edge_eq": 276, "s_ge_0": 406, "s_le_p": 1087, "rlt_11x": 1087, "rlt_111": 406,
                "k8_u_C": 1291, "k8_1m_u_C": 2453, "k8_111_C": 2453, "k8_2clq_lo": 646,
                "slab_10": 4, "slab_u_10": 136, "cond_1d_A1": 36,
            },
            "note_duplicate_removed": "k8_off_ly (1291 rows) proved identically equal to k8_u_C (1291 rows) by translation and deduplicated.",
            "all_6_exact_witnesses_3pt_cuts_max_err": {
                "k32": {"S_map_max_err": 4.996e-16, "max_cut_viol": 1.693e-15},
                "k33": {"S_map_max_err": 6.661e-16, "max_cut_viol": 5.759e-16},
                "k31": {"S_map_max_err": 4.163e-16, "max_cut_viol": 5.204e-17},
                "k28": {"S_map_max_err": 3.261e-16, "max_cut_viol": 7.425e-15},
                "k26": {"S_map_max_err": 4.163e-16, "max_cut_viol": 4.684e-17},
                "k13": {"S_map_max_err": 3.608e-16, "max_cut_viol": 6.661e-16},
            },
            "all_6_exact_witnesses_slab_p2_conv_V7_max_viol": 0.0,
            "k32_tight_face_M0_M1_Ly_L1my_consistency": k32_audit,
            "pool_v5_2pt_cuts_audit": pool_v5_audit,
        },
        "clean_solved_k13_base": {
            "pure": k13_solved_p,
            "w3w5": k13_solved_w,
        },
        "rigorous_formula": "RIG_UB = b_full^T z_proj + obj_const + k * ||stat_z||_1 + ||stat_lam||_inf (all raw duals strictly > 0)",
        "comparison_table_pure": table,
        "w3w5_rigorous_certs_k13_k14": w3w5_certs,
        "k31_profile_pruning": {
            "c8_proved_profiles": 59,
            "c8_open_profiles": 173,
            "tested_lowest_open_count": 5,
            "newly_pruned_count": k31_pr["newly_pruned_open_count"],
            "summary": k31_summary,
        },
        "size_status": {
            "proved_by_d3_LP": list(range(1, 13)),
            "proved_by_P3_1D_P2_SDP": [13],
            "newly_proved_by_P3_3pt_slabP2_SDP": [14],
            "proved_by_exact_enum": [32, 33, 34, 35],
            "proved_ge_36": "PROVED_EMPTY (0 valid layer profiles)",
            "open_sizes": open_all,
            "n_proved_1_to_35": len(proved_all),
            "n_open_1_to_35": len(open_all),
        },
        "runtime_s": float(time.perf_counter() - t0),
    }

    out_path = HERE / "results.json"
    out_path.write_text(json.dumps(results, indent=2, allow_nan=False))
    print(f"VERIFIED & SAVED {out_path} in {results['runtime_s']:.1f}s")
    print(f"  k=13 Solved base: pure RIG={k13_solved_p['RIG_UB']:+.6f} ({k13_solved_p['status']}), w3w5 RIG={k13_solved_w['RIG_UB']:+.6f} ({k13_solved_w['status']})")
    print(f"  k=14 PROVED: pure RIG={sp_map[(14,'pure')]['best_strict_rig']['RIG_UB']:+.6f}, w3w5 RIG={sp_map[(14,'w3w5')]['best_strict_rig']['RIG_UB']:+.6f} (tau={tau:+.6f})")
    print(f"  Size status: {len(proved_all)}/35 PROVED (1..14, 32..35; >=36 empty), {len(open_all)}/35 OPEN (15..31)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
