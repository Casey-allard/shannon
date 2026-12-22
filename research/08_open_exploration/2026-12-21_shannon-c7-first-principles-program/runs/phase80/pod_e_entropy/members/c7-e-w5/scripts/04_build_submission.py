#!/usr/bin/env python3
"""p80-w5 Phase 80: build submission.json from the compiled report."""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
getcontext().prec = 120


def main():
    rep = json.loads((OUT / "ptc_phase80_report.json").read_text())
    base = json.loads((OUT / "ptc_phase80_baseline_D7721_audit.json").read_text())["baseline_n21_D7721"]
    bdec = base["stats_decimal100"]
    ca = rep["candidate_audits"]
    poll = rep["peer_poll"]
    res = ca["results_sorted"]
    r2_ties = ca["R2_strictly_better_with_Rphi_tie"]
    sub = {
        "auditor": "c7-pod-e/p80-w5 (c7-e-w5)",
        "phase": 80,
        "pod": "pod_e_entropy",
        "role": "independent PTC audit (baseline + peer candidates)",
        "tree": "tree-6be26c8968d658d3",
        "write_scope": "runs/phase80/pod_e_entropy/members/c7-e-w5/",
        "status": "FINAL" if not poll.get("n_nearband_unaudited") else "CHECKPOINT",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "baseline": {
            "label": "n21 D7721",
            "rank": base["rank"],
            "pivots": base["pivots"],
            "K_is_RREF": base["K_is_RREF"],
            "bad_nonzero": base["hitting"]["bad_nonzero"],
            "nonzero_words": base["hitting"]["nonzero_words"],
            "D": base["D"],
            "D_digest_lex": base["D_digest_lex"],
            "D_splits_equal": sorted(int(k) for k in base["D_splits"]),
            "D_nullspace_enum_equal": base["D_nullspace_enum_equals_mitm_lex"],
            "D_weight_histogram_dp_equal": base["D_weight_histogram_dp_matches_mitm"],
            "D_valid": base["D_validity"]["all_valid"],
            "R_phi_decimal100": bdec["R_phi"],
            "R_phi_float64": base["stats_float"]["R_phi"],
            "R2_decimal100": bdec["R2"],
            "R2_float64": base["stats_float"]["R2"],
            "R_J_float64": base["stats_float"]["R_J"],
            "R_full_float64": base["stats_float"]["R_full"],
            "Ea_float64": base["stats_float"]["Ea"],
            "target_float64": base["stats_float"]["target"],
            "C_full_float64": base["stats_float"]["C_full"],
            "Z_float64": base["stats_float"]["Z"],
            "R_phi_positive": bool(Decimal(bdec["R_phi"]) > 0),
            "R2_positive": bool(Decimal(bdec["R2"]) > 0),
            "verdict": base["verdict"],
            "all_structural_and_claim_checks_true": base["all_claims_agree"],
        },
        "candidate_audits": {
            "file": "outputs/ptc_phase80_candidate_audits.json",
            "peer_json_files_scanned": poll.get("n_files_scanned"),
            "peer_distinct_rref_matrices": poll.get("n_distinct_rref_matrices"),
            "n_nonbaseline_n21_in_poll": poll.get("n_nonbaseline_n21"),
            "n_unique_nonbaseline_candidates_audited": ca["n_audited_unique_RREF"],
            "n_nonbaseline_unaudited_archive": poll.get("n_nonbaseline_n21_unaudited"),
            "n_nearband_n21": poll.get("n_nearband_n21"),
            "n_nearband_audited": poll.get("n_nearband_audited"),
            "n_nearband_unaudited": poll.get("n_nearband_unaudited"),
            "counts": ca["counts"],
            "n_structurally_PASS": sum(1 for e in res if e["verdict_structural"] == "PASS"),
            "n_strictly_better_Rphi": ca["counts"]["strictly_better_Rphi"],
            "n_numerically_equivalent_Rphi": ca["counts"]["numerically_equivalent"],
            "n_worse_Rphi": ca["counts"]["worse_Rphi"],
            "max_abs_delta_Rphi_among_equivalent": ca["max_abs_delta_for_equivalent"],
            "all_audited_D": ca["all_audited_D"],
            "all_audited_rank": ca["all_audited_rank"],
            "all_audited_bad_nonzero": ca["all_audited_bad_nonzero"],
            "any_Rphi_le_0": ca["any_Rphi_le_0"],
            "any_R2_le_0": ca["any_R2_le_0"],
            "any_structural_FAIL": ca["any_structural_FAIL"],
            "R2_strictly_better_with_Rphi_tie": r2_ties,
            "candidates": [
                {"sha16": e["sha16"], "D": e["D"], "rank": e["rank"], "pivots": e["pivots"],
                 "R_phi_decimal100": e["R_phi_decimal100"], "R2_decimal100": e["R2_decimal100"],
                 "improvement_baseline_minus_candidate": e["improvement_baseline_minus_candidate"],
                 "candidate_numerically_equivalent": e["candidate_numerically_equivalent"],
                 "candidate_strictly_better_R_phi": e["candidate_strictly_better_R_phi"],
                 "R2_strictly_better_Rphi_tie": e["R2_strictly_better_Rphi_tie"],
                 "verdict_structural": e["verdict_structural"],
                 "reported_claims_all_agree": e["reported_claims_all_agree"],
                 "provenance_first": e["provenance_first"]}
                for e in res
            ],
        },
        "peer_reported_artifacts": rep.get("peer_reported_artifacts"),
        "report_files": [
            "outputs/ptc_phase80_baseline_D7721_audit.json",
            "outputs/ptc_phase80_candidate_audits.json",
            "outputs/ptc_phase80_peer_candidates.json",
            "outputs/ptc_phase80_report.json",
            "outputs/ptc_phase80_report.txt",
            "README.md",
        ],
        "verdict": rep["verdict"],
        "caveats": rep["caveats"],
    }
    (ROOT / "submission.json").write_text(json.dumps(sub, indent=1))
    print("wrote", ROOT / "submission.json")
    print(json.dumps({k: sub[k] for k in ("status", "verdict")}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
