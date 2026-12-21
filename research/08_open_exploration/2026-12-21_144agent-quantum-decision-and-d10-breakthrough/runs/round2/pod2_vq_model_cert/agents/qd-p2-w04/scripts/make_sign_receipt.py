#!/usr/bin/env python3
"""Extract a focused corrected sign/order/hash receipt from vq_block_audit.json."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
OUT = os.path.join(AGENT, "outputs")


def main():
    with open(os.path.join(OUT, "vq_block_audit.json"), "r", encoding="utf-8") as fh:
        a = json.load(fh)
    ex = a["checks"]["exported_model"]
    h = a["checks"]["hashes"]
    receipt = {
        "agent": "qd-p2-w04",
        "status": "corrected_export_verified; old_plus_R_export_superseded",
        "round1_and_round2_vq_blocks_sha256": h["round1_hashes"]["vq_blocks.npz"],
        "round1_meta_sha256": h["round1_hashes"]["vq_blocks_meta.json"],
        "round1_equals_round2_blocks": h["round1_equals_round2_blocks"],
        "round1_equals_round2_meta": h["round1_equals_round2_meta"],
        "superseded_buggy_export_hashes": {
            k: v for k, v in h["superseded_buggy_sign_export"].items()
            if isinstance(v, dict) and "sha256" in v
        },
        "superseded_bug": h["superseded_buggy_sign_export"]["bug"],
        "corrected_export_hashes": a["verdict"]["corrected_export_hashes"],
        "current_manifest_sha256": h["model_hash_json_sha256"],
        "current_sign_convention_declaration": h["current_sign_convention_declaration"],
        "sign_receipts": {
            "VQ_tail_equals_minus_R": ex["vq_sign_summary"]["vq_rows_negative_R_verified"],
            "max_abs_A_minus_minusR": ex["vq_sign_summary"]["max_abs_A_minus_minusR"],
            "max_abs_A_minus_plusR": ex["vq_sign_summary"]["max_abs_A_minus_plusR"],
            "A19496_minus_R0row0_maxabs": ex["first_vq_row_receipt"]["max_abs_A19496_minus_minusR0row0"],
            "A19496_plus_R0row0_maxabs": ex["first_vq_row_receipt"]["max_abs_A19496_minus_R0row0"],
            "A19496_equals_minus_R0row0": ex["first_vq_row_receipt"]["A19496_equals_minus_R0row0"],
            "A19496_equals_plus_R0row0": ex["first_vq_row_receipt"]["A19496_equals_plus_R0row0"],
            "old_rows_equal_prior_export": ex["old_rows_vs_prior_export"]["old_rows_equal_prior_A_0_19496"],
            "old_rows_max_abs_diff": ex["old_rows_vs_prior_export"]["old_rows_max_abs_diff"],
            "old_slack_psd_min_eig_scs_x": ex["old_rows_slack_psd_at_scs_x"]["min_eig_over_old_blocks"],
            "bpsd_vq_all_zero": ex["bpsd_vq_all_zero"],
            "bpsd_nonzero": ex["bpsd_nonzero_indices"],
            "bineq_nonzero": ex["bineq_nonzero_indices"],
            "q_nonzero": ex["qfull_nonzero_indices"],
            "Acol_equals_Arow_perm": ex["Acol_equals_Arow_perm"],
            "perm_matches_colmajor_definition": ex["perm_matches_blockwise_colmajor_definition"],
            "reduced_row_diff": ex["reduced_model"],
            "Aeq793_T": {"nnz": ex["equalities"]["Aeq793_T_nnz"], "max_abs": ex["equalities"]["Aeq793_T_max_abs"]},
            "Aeq749_equals_Aeq793_subset": ex["equalities"]["Aeq749_equals_Aeq793_eqidx"],
        },
        "corrected_sign_fix": ex["vq_sign_summary"]["corrected_fix"],
        "R_blocks_svec_convention": {
            "detected": "row-major upper-triangle, off-diagonal sqrt(2), realified [[Re,-Im],[Im,Re]]",
            "scs_x_full_vs_reduced_multiset_max_abs_eig_diff": a["checks"]["full_space"]["scs_probe"]["full_vs_union_mult_max_abs"],
            "scs_x_reported_union_min_eig_diff": a["checks"]["scs_reported_comparison"]["union_min_abs_diff"],
            "alternative_conventions_spectral_max_abs": {
                k: v["spectral_max_abs_vs_full"] for k, v in a["checks"]["convention_alternatives"].items()
            },
        },
        "verdict": a["verdict"],
    }
    with open(os.path.join(OUT, "corrected_sign_receipt.json"), "w", encoding="utf-8") as fh:
        json.dump(receipt, fh, indent=2)
    print("wrote outputs/corrected_sign_receipt.json")


if __name__ == "__main__":
    main()
