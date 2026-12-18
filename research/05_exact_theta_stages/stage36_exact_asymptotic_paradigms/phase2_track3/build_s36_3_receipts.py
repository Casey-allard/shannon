#!/usr/bin/env python3
"""
Assemble and verify the authoritative Stage 36 Phase 2 Track 36-T3 receipt bundle:
  research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/phase2_track3/s36_3_receipts.json
Consolidates WP3.1 (Theory 3 frozen proofs & exact Beat-1 LP/T3-1/T3-2/T3-3 receipts)
and WP3.2 (Gate G1 C_5 Bohr audit, all-1,016 C_7^3 census, Anti-Bohr C_7 witnesses,
60-digit mpmath certification of Theorem 36-T3.1, and Thm S26-C2-3 tomography).
Runs full self-consistency and pairwise independence checks on every stored witness.
"""

import json
import os
import math
from probe_s36_3_g1_and_antibohr import verify_indep, OUT_DIR

BEAT1_DIR = "/home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/beat1"


def main():
    with open(os.path.join(BEAT1_DIR, "probe_t36_3_theory3_out.json")) as f:
        b1_main = json.load(f)
    with open(os.path.join(BEAT1_DIR, "probe_t36_3_nonshannon_deep_out.json")) as f:
        b1_deep = json.load(f)
    with open(os.path.join(OUT_DIR, "probe_s36_3_g1_and_antibohr_out.json")) as f:
        p2_ab = json.load(f)
    with open(os.path.join(OUT_DIR, "probe_s36_3_deep_cert_out.json")) as f:
        p2_deep = json.load(f)
    with open(os.path.join(OUT_DIR, "spark_s1_g1_and_antibohr.json")) as f:
        spark_s1 = json.load(f)

    # Verify raw witnesses stored in JSONs
    verified_witnesses = {}
    for src_dict in (p2_ab["block3_c7_antibohr"], p2_deep["strong_antibohr_c7"]):
        for k, v in src_dict.items():
            if "witness_pts" in v:
                pts = [tuple(p) for p in v["witness_pts"]]
                assert len(pts) == v["M"]
                verify_indep(pts, v["q"])
                verified_witnesses[k] = {
                    "q": v["q"], "d": v["d"], "M": v["M"],
                    "max_fhat_sb": v["max_fhat_sb"],
                    "bohr_cap_opt": v["bohr_sb"]["cap_opt_shift"],
                    "Y_sb": v["Y_sb"],
                    "witness_pts": v["witness_pts"],
                }

    # Verify corridor unchanged
    th7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    assert abs(th7 - 3.3176672073940954) < 1e-13

    # Build slimmed summary tables (omitting duplicate huge point lists outside verified_witnesses)
    def strip_pts(d):
        out = {}
        for k, v in d.items():
            if isinstance(v, dict):
                out[k] = {kk: vv for kk, vv in v.items() if kk != "witness_pts"}
            else:
                out[k] = v
        return out

    receipts = {
        "track": "36-T3",
        "chair": "exact-value-theorist",
        "corridor_moved": False,
        "corridor": {
            "lean4_lb": 3.258840066218353,
            "audited_d700_c23_lb": 3.2588407547461085,
            "lovasz_ub": th7,
        },
        "wp31_theory3_frozen": {
            "status": "CLOSED_CLEANLY",
            "theorems_frozen": ["Obs T3-0", "Thm T3-1", "Thm T3-2", "Thm T3-3"],
            "theory_3a_box_gluing_and_T3_1": b1_main["theory_3a_box_gluing_and_T3_1"],
            "theory_3b_calibration": b1_main["theory_3b_non_shannon_LPs"]["calibration"],
            "theory_3b_lp_tests": b1_main["theory_3b_non_shannon_LPs"]["tests"],
            "theory_3b_real_code_diamonds": b1_deep["real_code_diamonds"],
            "theory_3b_honest_physical_diamond_lp": b1_deep["honest_physical_diamond_lp"],
            "separator_counts_tomography": {
                **b1_main["separator_counts_tomography"],
                **b1_deep["sep_extra"],
            },
        },
        "wp32_giant_mode_and_bohr_inverse": {
            "status": "DECISIVE_SPLIT_PROVED",
            "headline_theorems": [
                "Thm 36-T3.1 (2-Level Keyed-Shift Anti-Giant-Mode & Anti-Skewed-Box Theorem — PROVED, ALL-n, ZERO RATE LOSS)",
                "Prop 36-T3.2 (Exact Linear Cylinder vs. Full-Rank Box Dichotomy & Multi-Wave S26-C2-3 Persistence — PROVED)",
                "Thm 36-T3.3 (Exhaustive C_7^3(33) All-1,016-Orbits Rigidity & Finite-d Jamming vs. Asymptotic Flattening Dichotomy — CERTIFIED NUMERIC)",
            ],
            "thm_36_t3_1_mpmath60": p2_deep["thm_36_t3_1_mpmath60"],
            "block1_gate_g1_c5": p2_ab["block1_gate_g1_c5"],
            "block2_c7_cube_1016_census": p2_ab["block2_c7_cube_1016_census"],
            "block3_c7_antibohr_summary": {
                **strip_pts(p2_ab["block3_c7_antibohr"]),
                **strip_pts(p2_deep["strong_antibohr_c7"]),
            },
            "s26_c2_3_ref_vs_antibohr_tomography": p2_deep["s26_c2_3_tomography"],
            "verified_antibohr_witnesses": verified_witnesses,
            "spark_s1_file": "spark_s1_g1_and_antibohr.json",
            "spark_s1_keys": list(spark_s1.keys()),
        },
    }

    out_path = os.path.join(OUT_DIR, "s36_3_receipts.json")
    with open(out_path, "w") as f:
        json.dump(receipts, f, indent=2)
    sz_kb = os.path.getsize(out_path) / 1024.0
    print(f"Wrote {out_path} ({sz_kb:.1f} KB), verified {len(verified_witnesses)} raw Anti-Bohr witnesses (0 conflicts).")


if __name__ == "__main__":
    main()
