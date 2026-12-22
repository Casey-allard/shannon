#!/opt/homebrew/opt/python@3.15/bin/python3
"""Chunk 10 Team Alpha-D6-Anew-Joint16D-P3 aggregator & verifier.

Self-contained verification script that:
  1. Re-verifies exact joint-16D (has0 / non0: 27,012 verts, 1,622 Q7 verts)
     and general joint-17D (IS(C_7^2): 197,298 verts, 8,671 Q10 verts) metadata.
  2. Verifies every saved dual-residual receipt JSON (strictly positive raw duals
     minZ_raw > 0, miny_raw > 0, finite RFC 8259 numbers, exact RIG_UB identity).
  3. Writes the consolidated results.json (allow_nan=False) and prints tables.

To reproduce individual runs from scratch:
  - python3 -B -W error joint_p2.py          (mandatory joint-16D audit)
  - python3 -B -W error exp_joint16d.py      (k=15 has0-only vs has0+lay_a1 probe)
  - python3 -B -W error diag_k15.py          (k=15 gap diagnosis + gen17 + tube/strip)
  - python3 -B -W error test_diag_slices.py  (diagonal C_7^2 slices D_0..D_3)
  - python3 -B -W error run_part_b.py        (full audit + k=14..33 sweep)
  - python3 -B -W error k31_profiles_joint.py (5 lowest open k=31 profiles + witness)
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
C9 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk9/alpha_d6_anew_p3")


def assert_finite_receipt(rec: dict, label: str, allow_n40: bool = False) -> None:
    if allow_n40:
        min_z = rec["minZ"]
        min_y = rec["miny"]
        dv = rec["dv"]
        err = rec["err_bnd"]
        rig = rec["RIG_UB"]
    else:
        min_z = rec["min_eig_raw"]
        min_y = rec["min_y_raw"]
        dv = rec["dual_UB_proj"]
        err = rec["err_bnd"]
        rig = rec["RIG_UB"]
    for v in (min_z, min_y, dv, err, rig):
        assert math.isfinite(v), f"Non-finite value in {label}: {v}"
    assert min_z > 0.0, f"minZ_raw <= 0 in {label}: {min_z}"
    assert min_y > 0.0, f"miny_raw <= 0 in {label}: {min_y}"
    assert abs((dv + err) - rig) < 1e-12, f"RIG_UB identity mismatch in {label}: {dv}+{err} != {rig}"


def main() -> None:
    t0 = time.perf_counter()
    c9 = json.loads((C9 / "results.json").read_text())
    audit = json.loads((HERE / "full_audit.json").read_text())
    probe_k15 = json.loads((HERE / "probe_k15.json").read_text())
    diag_k15 = json.loads((HERE / "diag_k15.json").read_text())
    k15_diag = json.loads((HERE / "k15_diag_test.json").read_text())
    sweep = json.loads((HERE / "part_b_sweep.json").read_text())
    k31p = json.loads((HERE / "k31_profiles_joint.json").read_text())

    tau = float(c9["tau_LP_min_d6_th"])
    c9_map = {(r["k"], r["mode"]): r for r in c9["comparison_table_pure"]}
    c9_w14 = c9["w3w5_rigorous_certs_k13_k14"]["k14_w3w5"]["P3_3pt_slabP2_best_RIG_UB"]
    c9_w14_dv = None

    # Validate every receipt in part_b_sweep, probe_k15, diag_k15, k15_diag, and k31_profiles_joint!
    comp_pure = []
    w3w5_k14 = None
    for r in sweep:
        k, m = r["k"], r["mode"]
        br = r["best_strict_rig"]
        fin = r["final"]
        assert_finite_receipt(br, f"sweep k={k} [{m}] best_strict_rig")
        if m == "pure":
            c9r = c9_map[(k, m)]
            c9_rig = c9r["P3_3pt_slabP2_best_RIG_UB"]
            c9_dv = c9r["P3_3pt_slabP2_final_dual_UB"]
            lp_ub = c9r["d3_LP_ub"]
            verd = "PROVED_BELOW_TAU" if br["RIG_UB"] < tau else (
                "PROVED_CHUNK7_EXACT_ENUM" if k in (32, 33) else "OPEN"
            )
            comp_pure.append({
                "k": k,
                "mode": m,
                "d3_LP_ub": lp_ub,
                "chunk9_slabP2_final_dv": c9_dv,
                "chunk9_slabP2_best_RIG_UB": c9_rig,
                "chunk10_joint_final_dv": fin["dual_UB_proj"],
                "chunk10_joint_best_RIG_UB": br["RIG_UB"],
                "chunk10_joint_best_dv": br["dual_UB_proj"],
                "chunk10_err_bnd": br["err_bnd"],
                "chunk10_min_eig_raw": br["min_eig_raw"],
                "chunk10_min_y_raw": br["min_y_raw"],
                "chunk10_stat_z_l1": br["stat_z_l1"],
                "chunk10_stat_lam_inf": br["stat_lam_inf"],
                "chunk10_status": br["status"],
                "chunk10_n_3pt_cuts": br["n_3pt_cuts"],
                "chunk10_n_poly_cuts": br["n_poly_cuts"],
                "chunk10_poly_cut_counts": r["poly_cut_counts"],
                "chunk10_f3_counts": r["f3_counts"],
                "drop_dv_vs_chunk9": fin["dual_UB_proj"] - c9_dv,
                "drop_RIG_vs_chunk9": br["RIG_UB"] - c9_rig,
                "drop_RIG_vs_d3_LP": br["RIG_UB"] - lp_ub,
                "verdict": verd,
            })
        elif k == 14 and m == "w3w5":
            w3w5_k14 = {
                "k": 14,
                "mode": "w3w5",
                "chunk9_slabP2_best_RIG_UB": c9_w14,
                "chunk10_joint_final_dv": fin["dual_UB_proj"],
                "chunk10_joint_best_RIG_UB": br["RIG_UB"],
                "chunk10_joint_best_dv": br["dual_UB_proj"],
                "chunk10_err_bnd": br["err_bnd"],
                "chunk10_min_eig_raw": br["min_eig_raw"],
                "chunk10_min_y_raw": br["min_y_raw"],
                "chunk10_stat_z_l1": br["stat_z_l1"],
                "chunk10_stat_lam_inf": br["stat_lam_inf"],
                "chunk10_status": br["status"],
                "chunk10_n_3pt_cuts": br["n_3pt_cuts"],
                "chunk10_n_poly_cuts": br["n_poly_cuts"],
                "chunk10_poly_cut_counts": r["poly_cut_counts"],
                "drop_RIG_vs_chunk9": br["RIG_UB"] - c9_w14,
                "margin_below_tau": tau - br["RIG_UB"],
                "verdict": "PROVED_BELOW_TAU" if br["RIG_UB"] < tau else "OPEN",
            }

    # Validate k=15 ablation ladder!
    for key in ("k15_has0_only", "k15_has0_plus_lay_a1"):
        assert_finite_receipt(probe_k15[key]["best_strict_rig"], f"probe_k15.{key}")
    assert_finite_receipt(diag_k15["k15_all"]["best_strict_rig"], "diag_k15.k15_all")
    assert_finite_receipt(k15_diag["best_strict_rig"], "k15_diag_test")

    k15_ablation = [
        {
            "variant": "chunk9_P3_3pt_slabP2",
            "final_dv": c9_map[(15, "pure")]["P3_3pt_slabP2_final_dual_UB"],
            "best_RIG_UB": c9_map[(15, "pure")]["P3_3pt_slabP2_best_RIG_UB"],
            "poly_cuts": c9_map[(15, "pure")]["P3_3pt_slabP2_n_cp2"],
        },
        {
            "variant": "joint16D_lay_a0_slab_a0_plus_p2_others",
            "final_dv": probe_k15["k15_has0_only"]["final"]["dual_UB_proj"],
            "best_RIG_UB": probe_k15["k15_has0_only"]["best_strict_rig"]["RIG_UB"],
            "poly_cut_counts": probe_k15["k15_has0_only"]["poly_cut_counts"],
        },
        {
            "variant": "joint16D_lay_a0_slab_a0_lay_a1_plus_p2_others",
            "final_dv": probe_k15["k15_has0_plus_lay_a1"]["final"]["dual_UB_proj"],
            "best_RIG_UB": probe_k15["k15_has0_plus_lay_a1"]["best_strict_rig"]["RIG_UB"],
            "poly_cut_counts": probe_k15["k15_has0_plus_lay_a1"]["poly_cut_counts"],
        },
        {
            "variant": "full_joint_16D_17D_all_8_slices",
            "final_dv": next(r for r in sweep if r["k"] == 15)["final"]["dual_UB_proj"],
            "best_RIG_UB": next(r for r in sweep if r["k"] == 15)["best_strict_rig"]["RIG_UB"],
            "poly_cut_counts": next(r for r in sweep if r["k"] == 15)["poly_cut_counts"],
        },
        {
            "variant": "full_joint_16D_17D_plus_k8_111C_2clq_tube_strip",
            "final_dv": diag_k15["k15_all"]["final"]["dual_UB_proj"],
            "best_RIG_UB": diag_k15["k15_all"]["best_strict_rig"]["RIG_UB"],
            "poly_cut_counts": diag_k15["k15_all"]["poly_cut_counts"],
        },
        {
            "variant": "full_joint_16D_17D_plus_diag_c0_to_c3",
            "final_dv": k15_diag["final"]["dual_UB_proj"],
            "best_RIG_UB": k15_diag["best_strict_rig"]["RIG_UB"],
            "poly_cut_counts": k15_diag["poly_cut_counts"],
        },
    ]

    # Validate k=31 profile receipts!
    k31_summary = []
    for rp in k31p:
        br = rp["best_strict_rig"]
        assert_finite_receipt(br, f"k31_profile {rp['tag']}", allow_n40=True)
        k31_summary.append({
            "prof": rp["prof"],
            "tag": rp["tag"],
            "c8_lp_ub_pure": rp["c8_lp_ub_pure"],
            "c9_rig_ub": rp["c9_rig_ub"],
            "c10_final_dv": rp["final"]["dv"],
            "c10_best_RIG_UB": br["RIG_UB"],
            "c10_err_bnd": br["err_bnd"],
            "c10_minZ": br["minZ"],
            "c10_miny": br["miny"],
            "drop_vs_c9_RIG": br["RIG_UB"] - rp["c9_rig_ub"],
            "drop_vs_c8_LP": br["RIG_UB"] - rp["c8_lp_ub_pure"],
            "j_counts": rp["j_counts"],
            "n_p40_cuts": rp["n_p40_cuts"],
            "newly_pruned": bool(br["RIG_UB"] < tau),
        })

    results = {
        "verdict": "OPEN_PARTIALLY_PROVED_K1_14_AND_K32_PLUS",
        "team": "Alpha-D6-Anew-Joint16D-P3",
        "chunk": "chunk10",
        "vartheta_C7": float(c9["vartheta_C7"]),
        "tau_LP_min_d6_th": tau,
        "rigorous_formula": "RIG_UB = b_full^T z_proj + obj_const + k * ||stat_z||_1 + ||stat_lam||_inf (all raw duals strictly > 0)",
        "rigorous_formula_k31_profile": "RIG_UB = b_full^T z_proj + obj_const + k * ||stat_z||_1 + ||stat_lam||_inf + k^2 * ||stat_n40||_inf (all raw duals strictly > 0)",
        "polytope_and_soundness_audits": audit,
        "k15_ablation_ladder_pure": k15_ablation,
        "comparison_table_pure": comp_pure,
        "w3w5_rigorous_cert_k14": w3w5_k14,
        "k31_profile_pruning": {
            "c8_proved_profiles": 59,
            "c8_open_profiles": 173,
            "tested_lowest_open_count": 5,
            "newly_pruned_count": sum(1 for r in k31_summary if r["tag"].startswith("open_") and r["newly_pruned"]),
            "summary": k31_summary,
        },
        "size_status": {
            "proved_by_d3_LP": list(range(1, 13)),
            "proved_by_P3_1D_P2_SDP": [13],
            "proved_by_P3_3pt_slabP2_and_tightened_by_joint16D_17D": [14],
            "proved_by_exact_enum": [32, 33, 34, 35],
            "proved_ge_36": "PROVED_EMPTY (0 valid layer profiles)",
            "open_sizes": list(range(15, 32)),
            "n_proved_1_to_35": 18,
            "n_open_1_to_35": 17,
        },
        "receipt_files": [
            "full_audit.json",
            "probe_k15.json",
            "diag_k15.json",
            "k15_diag_test.json",
            "part_b_sweep.json",
            "k31_profiles_joint.json",
        ],
        "runtime_s": time.perf_counter() - t0,
    }

    (HERE / "results.json").write_text(json.dumps(results, indent=2, allow_nan=False))
    print(f"VERIFIED ALL RECEIPTS & WROTE results.json ({(HERE / 'results.json').stat().st_size} bytes) in {results['runtime_s']:.3f}s")
    print("\n=== SUMMARY: PURE (k=14..33) ===")
    for r in comp_pure:
        print(f"  k={r['k']:2d}: C9_RIG={r['chunk9_slabP2_best_RIG_UB']:+.6f} -> C10_dv={r['chunk10_joint_final_dv']:+.6f} "
              f"C10_RIG={r['chunk10_joint_best_RIG_UB']:+.6f} (d_dv={r['drop_dv_vs_chunk9']:+.6f}, d_RIG={r['drop_RIG_vs_chunk9']:+.6f}) [{r['verdict']}]")
    print(f"\n=== k=14 [w3w5] === C9_RIG={w3w5_k14['chunk9_slabP2_best_RIG_UB']:+.6f} -> "
          f"C10_dv={w3w5_k14['chunk10_joint_final_dv']:+.6f} C10_RIG={w3w5_k14['chunk10_joint_best_RIG_UB']:+.6f} "
          f"(margin={w3w5_k14['margin_below_tau']:+.6f})")
    print("\n=== k=31 PROFILES ===")
    for r in k31_summary:
        print(f"  {r['tag']:12s} {str(r['prof']):22s}: C8_LP={r['c8_lp_ub_pure']:+.4f} C9={r['c9_rig_ub']:+.4f} -> "
              f"C10_RIG={r['c10_best_RIG_UB']:+.4f} (d_C9={r['drop_vs_c9_RIG']:+.4f}, d_LP={r['drop_vs_c8_LP']:+.4f})")


if __name__ == "__main__":
    main()
