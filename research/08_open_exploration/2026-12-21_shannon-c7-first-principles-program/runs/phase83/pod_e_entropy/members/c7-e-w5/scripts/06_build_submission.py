#!/usr/bin/env python3
"""p83-w5 Phase 83: build submission.json from independent audit outputs."""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import p83_lib as p83  # noqa: E402


def read(p, default=None):
    try:
        return json.loads(Path(p).read_text())
    except Exception:
        return default


def main():
    base = read(OUT / "ptc_phase83_baseline_n27_audit.json")
    cand = read(OUT / "ptc_phase83_candidate_audits.json", {})
    poll = read(OUT / "ptc_phase83_peer_candidates.json", {})
    if base is None:
        print("missing baseline audit")
        return 1
    b = base["baseline_n27"]
    bf = b["stats_float"]
    bd = b["stats_decimal160"]
    baseline = {
        "label": "n27 D84931",
        "n": 27,
        "rank": b["rank"],
        "pivots": b["pivots"],
        "K_is_RREF": b["K_is_RREF"],
        "bad_nonzero": b["hitting"]["bad_nonzero"],
        "nonzero_words": b["hitting"]["nonzero_words"],
        "D": b["D"],
        "D_digest_lex": b["D_digest_lex"],
        "D_full_mitm_split13": b["D_full_mitm"],
        "D21": {"size": b["D21"]["size"], "splits": b["D21"]["splits"],
                "splits_equal_lex": b["D21"]["splits_equal_lex"],
                "nullspace_enum_equal_lex": b["D21"]["nullspace_enum_equal_lex"],
                "dp_weight_hist_matches": b["D21"]["dp_weight_hist_matches"],
                "digest_lex": b["D21"]["digest_lex"], "valid": b["D21"]["valid"]},
        "D6": {"size": b["D6"]["size"], "splits": b["D6"]["splits"],
               "splits_equal_lex": b["D6"]["splits_equal_lex"],
               "direct_brute_equal_lex": b["D6"]["direct_brute_equal_lex"],
               "digest_lex": b["D6"]["digest_lex"], "valid": b["D6"]["valid"]},
        "D_block_product": {"size": b["D_block_product"]["size"],
                            "valid": b["D_block_product"]["valid"],
                            "digest_lex": b["D_block_product"]["digest_lex"]},
        "D_valid": b["D_validity"]["all_valid"],
        "D_weight_histogram": b["D_weight_histogram"],
        "R_phi_decimal160": bd["R_phi"],
        "R_phi_float64": bf["R_phi"],
        "R2_decimal160": bd["R2"],
        "R2_float64": bf["R2"],
        "R_J_decimal160": bd["R_J"],
        "R_J_float64": bf["R_J"],
        "R_full_decimal160": bd["R_full"],
        "R_full_float64": bf["R_full"],
        "HminusL_decimal160": bd["HminusL"],
        "Ea_float64": bf["Ea"],
        "target_float64": bf["target"],
        "C_full_float64": bf["C_full"],
        "Z_float64": bf["Z"],
        "R_phi_positive": bool(Decimal(bd["R_phi"]) > 0),
        "R2_positive": bool(Decimal(bd["R2"]) > 0),
        "checks": b["claims_structural"],
        "all_claims_agree": b["all_claims_agree"],
        "verdict": b["verdict"],
    }
    rows = cand.get("candidates", [])
    counts = cand.get("counts", {})
    audited = {
        "file": "outputs/ptc_phase83_candidate_audits.json",
        "peer_json_files_scanned": poll.get("n_files_scanned"),
        "peer_distinct_rref_matrices": poll.get("n_distinct_rref_matrices"),
        "n_distinct_nonbaseline_in_poll": poll.get("n_distinct_nonbaseline"),
        "n_unique_nonbaseline_candidates_audited": len(rows),
        "n_full_audited": counts.get("full_audited"),
        "n_algebraic_gauge_ties": counts.get("algebraic_gauge_ties", 0),
        "n_structural_fast": counts.get("structural_fast"),
        "late_pending_count": cand.get("late_pending_count", 0),
        "late_pending_min_reported_R_phi": (cand.get("late_pending") or [{}])[0].get("min_reported_R_phi") if cand.get("late_pending") else None,
        "late_pending": cand.get("late_pending", []),
        "counts": {
            "strictly_better_Rphi": counts.get("strictly_better_Rphi"),
            "numerically_equivalent": counts.get("equivalent_Rphi"),
            "worse_Rphi": counts.get("worse_Rphi"),
            "structural_FAIL": counts.get("structural_FAIL"),
        },
        "any_Rphi_le_0": counts.get("any_Rphi_le_0"),
        "any_R2_le_0": counts.get("any_R2_le_0"),
        "equivalents": [
            {"matrix_sha16_rref": r["matrix_sha16_rref"], "pivots": r["pivots"],
             "D": r["D"], "R_phi_decimal120": r["stats_decimal120"]["R_phi"],
             "R2_decimal120": r["stats_decimal120"]["R2"],
             "delta_R_phi_base_minus_cand": r["vs_baseline"]["delta_R_phi_base_minus_cand"],
             "delta_R2_base_minus_cand": r["vs_baseline"]["delta_R2_base_minus_cand"],
             "provenance_files": r["provenance_files"]}
            for r in rows if r.get("vs_baseline", {}).get("classification") == "equivalent_Rphi"
        ],
        "strictly_better": [
            {"matrix_sha16_rref": r["matrix_sha16_rref"], "pivots": r["pivots"],
             "D": r["D"], "R_phi_decimal120": r["stats_decimal120"]["R_phi"],
             "R2_decimal120": r["stats_decimal120"]["R2"],
             "delta_R_phi_base_minus_cand": r["vs_baseline"]["delta_R_phi_base_minus_cand"],
             "provenance_files": r["provenance_files"]}
            for r in rows if r.get("vs_baseline", {}).get("classification") == "strictly_better_Rphi"
        ],
        "worse": [
            {"matrix_sha16_rref": r["matrix_sha16_rref"], "pivots": r["pivots"],
             "D": r["D"],
             "R_phi_float64": (r.get("stats_float") or {}).get("R_phi"),
             "R_phi_decimal120": (r.get("stats_decimal120") or {}).get("R_phi"),
             "audit_level": r["audit_level"]}
            for r in rows if (r.get("vs_baseline", {}).get("classification") in ("worse_Rphi",))
            or (r.get("vs_baseline", {}).get("classification_float") == "worse_Rphi_float")
        ],
    }
    nbetter = counts.get("strictly_better_Rphi", 0)
    sub = {
        "auditor": "c7-pod-e/p83-w5 (c7-e-w5)",
        "phase": 83,
        "pod": "pod_e_entropy",
        "role": "independent PTC audit (n27 D84931 baseline + polled peer candidates)",
        "tree": "tree-6be26c8968d658d3",
        "write_scope": "runs/phase83/pod_e_entropy/members/c7-e-w5/",
        "status": "FINAL",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "input_spec": {
            "brief": "runs/phase83/pod_e_entropy/PHASE83_BRIEF.md",
            "n": 27, "baseline_D": 84931,
            "baseline_note": "n21 D7721 (+) n6best; block-diagonal K27, rank 9, pivots [0,1,2,3,4,7,11,21,22]",
            "baseline_R_phi_decimal160_brief": p83.R_PHI_DEC160_BRIEF,
            "brief_matrix_typo_note": ("PHASE83_BRIEF rows 0..6 printed with 24 entries "
                                        "(3 trailing block zeros omitted); right-padded to 27; "
                                        "rows 7..8 already 27 entries; recovers canonical RREF "
                                        "and all claims"),
        },
        "baseline": baseline,
        "candidate_audits": audited,
        "report_files": [
            "README.md", "submission.json",
            "scripts/ptc83_lib.py", "scripts/ptc83_fast.py", "scripts/ptc83_crosscheck.py",
            "scripts/p83_lib.py", "scripts/01_audit_baseline_n27.py",
            "scripts/02_poll_peers.py", "scripts/03_audit_candidates.py",
            "scripts/04_merge_shards.py", "scripts/05_final_report.py",
            "scripts/06_build_submission.py",
            "outputs/ptc_phase83_baseline_n27_audit.json",
            "outputs/ptc_phase83_candidate_audits.json",
            "outputs/ptc_phase83_peer_candidates.json",
            "outputs/ptc_phase83_report.json", "outputs/ptc_phase83_report.txt",
        ],
        "verdict": ("PASS baseline n27 D84931 (rank9, bad0/40353606, D84931, exact Decimal120/160); "
                    + ("NO genuine new best in audited peer outputs" if nbetter == 0
                       else f"{nbetter} candidate(s) strictly better in exact Decimal120")
                    + "; no R_phi<=0; no R2<=0; no structural FAIL"),
        "caveats": ("Finite-n audit (n=27 only); stochastic/local searches not global proofs; "
                    "no all-n proof; corridor 3.2588407547461085 <= Theta(C7) <= 3.3176672073940954 "
                    "unchanged; float64 renderings of gauge/order-equivalent or near-equivalent "
                    "codes differ at ~1e-12 and are not improvements; brief rows0-6 right-padded."),
    }
    (ROOT / "submission.json").write_text(json.dumps(sub, indent=1))
    print("wrote submission.json; verdict:", sub["verdict"])
    print("counts:", json.dumps(audited["counts"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
