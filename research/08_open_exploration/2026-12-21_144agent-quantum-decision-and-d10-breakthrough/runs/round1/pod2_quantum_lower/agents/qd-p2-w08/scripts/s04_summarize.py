#!/usr/bin/env python3
"""s04: aggregate key results of qd-p2-w08 into outputs/summary.json
(no new heavy computation; reads previously captured outputs and hashes files)."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w08_lib as L  # noqa: E402


def main():
    out = {}
    with open(L.OUTPUTS / "weyl_checks.json") as f:
        import json
        weyl = json.load(f)
    with open(L.OUTPUTS / "s01_structural.json") as f:
        s01 = json.load(f)
    with open(L.OUTPUTS / "s02_sdp_results.json") as f:
        s02 = json.load(f)
    with open(L.OUTPUTS / "s02b_cyclic_sdp.json") as f:
        s02b = json.load(f)
    with open(L.OUTPUTS / "prior_r7_residuals.json") as f:
        r7 = json.load(f)

    out["agent"] = "qd-p2-w08"
    out["pod"] = "pod2_quantum_lower"
    out["assignment"] = "d=7 Z7^2/Weyl-Heisenberg-covariant general PSD beta and block-frame search"
    out["weyl_identities"] = {
        k: weyl[k] for k in (
            "max_unitarity_error", "max_weyl_relation_error",
            "max_conjugation_relation_error", "max_orthogonality_error",
            "basis_expansion_error", "twirl_identity_error",
            "conjugation_exponents_linear_in_t")
    }
    st = s01["structural"]
    out["exact_structural_no_go"] = {
        "statement": ("Full site-translation covariance beta_i^{u+t}=D_t beta_i^u D_t^* "
                      "on V=Z7^2 with 7x7 Weyl D forces beta_i^u=D_u B_i D_u^*, B_i PSD. "
                      "Same-site cross condition (u=v, i!=j) gives B_i B_j=0, so the "
                      "ranges of the nonzero B_i are pairwise orthogonal in C^7. "
                      "Moreover sum_u D_u B_i D_u^* = 7 Tr(B_i) I = rho, Tr rho=1 gives "
                      "Tr(B_i)=1/49 and rho=I/7. Every nonzero B_i has rank>=1, hence "
                      "sum_i rank(B_i) <= 7 and m <= 7 < 11. This holds for GENERAL PSD "
                      "B_i (any rank per site), strengthening prior rank-one L2 m<=r."),
        "full_covariant_m11_infeasible_d7": bool(st["full_covariant_m11_infeasible_d7"]),
        "full_covariant_max_m_d7": int(st["full_covariant_max_m_d7"]),
        "twirl_identity_max_error_random_PSD": st["twirl_identity_max_error_random_PSD"],
        "PSD_orthogonal_ranges_product_max": st["PSD_orthogonal_ranges_product_max"],
        "nontrivial_Z7xZ7_characters_nonreal": bool(st["nontrivial_Z7xZ7_characters_have_nonreal_values"]),
        "single_nontrivial_weyl_sector_has_no_nonzero_hermitian_op":
            bool(st["single_nontrivial_weyl_sector_has_no_nonzero_hermitian_op"]),
        "span_Dw_v_random_counts": st["span_Dw_v_for_w_in_S_random"],
        "span_full_all_checked": bool(st["span_full_for_all_tested"]),
    }
    sdp_rows = []
    for r in s02.get("runs", []) + s02b.get("runs", []):
        sdp_rows.append({k: r.get(k) for k in (
            "family", "m", "s", "direction", "rho_mode", "dloc",
            "n_eq_constraints", "status", "solve_time_sec",
            "min_eig_P", "min_eig_Q",
            "max_linear_eq_residual", "max_cross_eq_residual",
            "max_norm_eq_residual")})
    out["sdp_relaxation"] = {
        "solver": "CLARABEL via cvxpy; complex Hermitian P/Q outer-product Gram relaxation, message-permutation-symmetrized",
        "note": ("Relaxation replaces rank-1 outer product X=xx^* by X>=0; it is "
                 "loose: optimal (feasible) even at m=11 for full covariance where the "
                 "exact rank-count no-go excludes the actual ensemble. Feasible "
                 "relaxation is NOT a code/witness; infeasibility would have excluded "
                 "the factor model. Only completed rows are listed."),
        "completed_runs": sdp_rows,
        "not_completed": ("full-cov s=7; cyclic s=1 remaining directions/rho modes "
                          "(t=(1,2),(0,1),(1,1), free_diag) and s=2+ were stopped "
                          "during wrap-up; no results claimed."),
    }
    cands = sorted(r7["candidates"], key=lambda c: c["residual_metric"])
    out["prior_r7_numeric_baseline"] = {
        "method": "pinned PRIOR/common/c7sq.verify_ensemble re-audit (read-only inputs)",
        "best_residual_metric": r7["best_residual_metric"],
        "best_candidate": r7["best_candidate"],
        "n_candidates": r7["n_candidates"],
        "n_below_1e-12": r7["n_below_1e-12"],
        "top_table": [{"name": c["name"], "residual_metric": c["residual_metric"],
                       "sum_residual": c["sum_residual"],
                       "cross_product_fro_max": c["cross_product_fro_max"],
                       "min_eig_rho": c["min_eig_rho"],
                       "min_eig_beta": c["min_eig_beta"]} for c in cands[:10]],
    }
    out["overall_status"] = {
        "claim": "no exact covariant m=11 ensemble at d=7: full site-translation covariance excluded exactly (m<=7); cyclic/character-sector relaxed SDP optimal/loose; no residual <1e-12 found among re-audited r=7 candidates; alpha*(C7^2) remains in {10,11}.",
        "best_residual": r7["best_residual_metric"],
        "best_residual_is_witness": False,
        "m11_povm_code_manifest": None,
        "witness_found": False,
        "no_go_only_for_full_site_translation_covariance_general_PSD": True,
        "blockframe_s2_to_s7_optimization_completed": False,
        "blockframe_prior_r7_reverified": {
            "W11_K4_warm": 0.0035523417677486148,
            "W11_K7_warm": 0.0036369795761579805,
            "W11_K1_warm": 0.004026977543795418,
        },
    }
    files = []
    for p in sorted(list((L.AGENT_DIR / "scripts").glob("*.py")) +
                    list((L.OUTPUTS).glob("*.json")) +
                    list((L.OUTPUTS).glob("*.npz"))):
        files.append({"path": str(p.relative_to(L.AGENT_DIR)),
                      "bytes": p.stat().st_size,
                      "sha256": L.sha256_file(p)})
    out["file_hashes"] = files
    L.save_json("summary.json", out)
    print("saved outputs/summary.json; best r7 residual =", r7["best_residual_metric"],
          "(" + r7["best_candidate"] + ")")


if __name__ == "__main__":
    main()
