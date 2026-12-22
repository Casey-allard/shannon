#!/usr/bin/env python3
"""Phase 80 c7-e-w3: compile summary JSON + submission.json from outputs."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
OUT = os.path.join(ROOT, "outputs")


def load(name):
    with open(os.path.join(OUT, name), "r", encoding="utf-8") as fh:
        return json.load(fh)


def main():
    b = load("01_verify_baseline.json")
    g = load("02_gauge_theory.json")
    dec = b["decimal150_converged"]
    chk01 = [{"check": c["check"], "ok": c["ok"]} for c in b["checks"]]
    chk02 = [{"check": c["check"], "ok": c["ok"]} for c in g["checks"]]
    all_ok = bool(b["all_checks_ok"] and g["all_checks_ok"])

    summary = {
        "phase": 80, "pod": "pod_e_entropy", "member": "c7-pod-e/p80-w3",
        "role": ("independent D7721 baseline verification (exact) + gauge-theory "
                 "guidance + fresh-seed order/structural-gauge probes"),
        "status": "completed",
        "all_checks_ok": all_ok,
        "n_checks_total": len(chk01) + len(chk02),
        "checks": {"01_verify_baseline": {"ok": bool(b["all_checks_ok"]),
                                          "n": len(chk01)},
                   "02_gauge_theory": {"ok": bool(g["all_checks_ok"]),
                                       "n": len(chk02)}},
        "baseline_D7721": {
            "K_rows": b["input"]["K_rows"],
            "rank": b["input"]["rank"], "pivots": b["input"]["pivots"],
            "hitting_bad": b["hitting"]["bad_own"],
            "hitting_bad_hit_lib": b["hitting"]["bad_hit_lib"],
            "nonzero_codewords": b["hitting"]["nonzero"],
            "D_size": b["D"]["size"],
            "D_weight_histogram": b["D"]["weight_histogram"],
            "single_hit_words": b["hitting"]["single_hit_words"],
            "single_hit_by_coord": b["hitting"]["single_hit_by_coord"],
            "trie_nodes_by_level": b["trie_float_structure"]["nodes_by_level"],
            "first_injective_level": b["trie_float_structure"]["first_injective_level"],
            "R_phi_decimal150": dec["R_phi"],
            "R2_decimal150": dec["R2"],
            "R_J_decimal150": dec["R_J"],
            "R_full_decimal150": dec["R_full"],
            "R_phi_decimal80": b["decimal80"]["R_phi"],
            "R2_decimal80": b["decimal80"]["R2"],
            "R_J_decimal80": b["decimal80"]["R_J"],
            "R_full_decimal80": b["decimal80"]["R_full"],
            "R_phi_float_own": b["float_trie"]["R_phi"],
            "R2_float_own": b["float_trie"]["R2"],
            "R_J_float_own": b["float_trie"]["R_J"],
            "R_full_float_own": b["float_trie"]["R_full"],
            "Ea_decimal150": dec["Ea"], "target_decimal150": dec["target"],
            "Z_decimal150": dec["Z"], "C_full_decimal150": dec["C_full"],
            "HminusL_decimal150": dec["HminusL"],
            "decimal150_vs_decimal200_max_abs_diff":
                b["decimal150_vs_decimal200_max_abs_diff"],
            "brief_decimal_token_comparison": b["brief_decimal_token_comparison"],
            "all_positive_Rphi_R2_RJ": bool(
                float(dec["R_phi"]) > 0 and float(dec["R2"]) > 0
                and float(dec["R_J"]) > 0),
        },
        "gauge_theory": {
            "true_gauges": g["theory_guidance"]["true_coordinate_gauges"],
            "not_symmetries": g["theory_guidance"]["not_a_symmetry_of_fixed_order_Rphi"],
            "guidance": g["theory_guidance"]["guidance_for_fresh_seed_workers"],
            "row_GL_invariance_trials": g["row_GL_invariance"],
            "signed_permutation_invariance":
                {"float_trials": g["signed_coordinate_permutation_invariance"]["float_trials"],
                 "decimal80_ok": g["signed_coordinate_permutation_invariance"]["decimal80_trial"]["ok"],
                 "decimal80_abs_diffs":
                     g["signed_coordinate_permutation_invariance"]["decimal80_trial"]["abs_diffs"]},
        },
        "fresh_seed_probes": {
            "seeds": g["seeds"],
            "seed_provenance": g["seed_provenance"],
            "random_full_orders_60": g["random_order_probes"]["full_random_orders"],
            "random_prefix_orders_60": g["random_order_probes"]["active_prefix_random_orders_first12"],
            "wide_one_move_order_neighbourhood":
                g["wide_one_move_order_neighbourhood"],
            "random_column_shears":
                g["random_column_shears_structural_probe"],
        },
        "no_overclaim": g["theory_guidance"]["no_overclaim"],
        "checks_01": chk01, "checks_02": chk02,
        "outputs": ["outputs/00_summary.json", "outputs/01_verify_baseline.json",
                    "outputs/02_gauge_theory.json"],
        "scripts": ["scripts/01_verify_baseline.py", "scripts/02_gauge_theory.py",
                    "scripts/03_finalize.py", "scripts/baseline_data.py",
                    "scripts/own_lib.py", "scripts/hit_lib.py", "scripts/mitm_lib.py",
                    "scripts/neighbor_lib.py", "scripts/run_all.sh"],
    }
    with open(os.path.join(OUT, "00_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)

    submission = {
        "phase": 80, "pod": "pod_e_entropy", "member": "c7-pod-e/p80-w3",
        "parent": "c7-pod-e", "role": "baseline verification / theory / guidance",
        "status": "completed", "all_checks_ok": all_ok,
        "n_checks_total": summary["n_checks_total"],
        "checks": summary["checks"],
        "task": ("Independently verify n21 D7721 baseline exact rank7 "
                 "piv[0,1,2,3,4,7,11] bad0/823542 D7721 Rphi/R2/RJ/Rfull Decimal; "
                 "theory/guidance on coordinate gauge vs structural random gauge; "
                 "fresh-seed order/gauge probes; no overclaim."),
        "baseline_verified": summary["baseline_D7721"],
        "headline": {
            "new_best": False, "R_phi_le_0": False, "R2_le_0": False,
            "record_remains": "D7721 n21 R_phi 0.94689781016811920848... > 0",
            "corridor": "3.2588407547461085 <= Theta(C7) <= 3.3176672073940954",
        },
        "theory": summary["gauge_theory"],
        "fresh_seed_probes": summary["fresh_seed_probes"],
        "no_overclaim": summary["no_overclaim"],
        "outputs": summary["outputs"],
        "scripts": summary["scripts"],
        "deliverables": ["README.md", "submission.json", "scripts/", "outputs/"],
    }
    with open(os.path.join(ROOT, "submission.json"), "w") as fh:
        json.dump(submission, fh, indent=1)
    print("FINALIZE all_checks_ok", all_ok, "n_checks", summary["n_checks_total"])
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
