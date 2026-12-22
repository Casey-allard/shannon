#!/usr/bin/env python3
"""Build submission.json for p79-w5 from the archived final reports."""
from __future__ import annotations

import json
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"


def main():
    fa = json.loads((OUT / "ptc_phase79_factor_audits.json").read_text())
    fr = json.loads((OUT / "ptc_phase79_final_report.json").read_text())
    raw = json.loads((OUT / "ptc_phase79_product_audits.json").read_text())
    pa = json.loads((OUT / "ptc_phase79_peer_product_audit.json").read_text())
    polls = sorted(OUT.glob("ptc_phase79_peer_poll_*.json"))
    sub = {
        "auditor": "c7-pod-e/p79-w5",
        "phase": 79,
        "pod": "pod_e_entropy",
        "role": "independent PTC audit of additive products n24,n27,n33,n36,n39,n42 and factor baselines",
        "tree": "tree-6be26c8968d658d3",
        "write_scope": "runs/phase79/pod_e_entropy/members/c7-e-w5/",
        "status": "FINAL",
        "verdict": "PASS" if fr["overall_pass"] else "FAIL",
        "overall_pass": fr["overall_pass"],
        "factors_pass": fa["overall_factor_pass"],
        "products_pass": fr["overall_product_pass_final"],
        "headline": (
            "All six factor baselines PASS and all six additive products PASS independent PTC audit. "
            "New R_phi records: n27 1.2437452145094772325..., n33 1.5059860904577344141..., "
            "n36 1.6343827662191055278..., n39 1.7670465138281473743..., n42 1.8937956203362384169... "
            "(improve old lattice mins by .002828, .001648, .005915, .013782, .027564); "
            "n24=n21(D7721)+line confirms current record 1.0993884731217695325... inside brief range, no change."
        ),
        "method_independence": fa["independence"],
        "factor_provenance": fa["provenance"],
        "factors": {},
        "products": {},
        "float_tolerance_adjudication": fr["float_tolerance_adjudication"],
        "peer_product_audit": {
            "all_available_peer_products_agree": pa["all_available_peer_products_agree"],
            "peer_status": {k: v["status"] for k, v in pa["peers"].items()},
            "peer_reported_all_pass": {k: v.get("peer_reported_all_pass") for k, v in pa["peers"].items()},
            "note": "w1/w2/w3 all report identical decimal R_phi values (agreement <=1e-70 w1, <=1e-90 w2, <=1e-77 w3) and same record labels; n24 unchanged, n27/n33/n36/n39/n42 improved.",
        },
        "peer_poll_files": [p.name for p in polls],
        "scripts": [
            "scripts/audit_lib.py", "scripts/crosscheck.py", "scripts/p79_lib.py",
            "scripts/01_audit_factors.py", "scripts/02_audit_products.py",
            "scripts/03_peer_poll.py", "scripts/04_finalize.py", "scripts/05_build_submission.py",
        ],
        "outputs": [
            "outputs/ptc_phase79_factor_audits.json",
            "outputs/ptc_phase79_product_audits.json",
            "outputs/ptc_phase79_peer_product_audit.json",
            "outputs/ptc_phase79_final_report.json",
            "outputs/ptc_phase79_final_report.txt",
        ] + [f"outputs/{p.name}" for p in polls] + [
            "outputs/01_factor_audit.log", "outputs/02_product_audit.log",
            "outputs/03_peer_poll.log", "outputs/03_peer_poll_final.log",
            "outputs/04_finalize.log", "outputs/05_submission.log",
        ],
        "caveats": [
            "Finite-n additive products only (n<=42); no all-n proof and no unconditional Theta(C7) claim; certified corridor unchanged 3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954.",
            "R_phi > 0 and R2 > 0 for all factors/products; R_phi far above n9 best .429682791149; no R_phi<=0 and no negative R2.",
            "Direct float64 product trie accumulates ~1e-11..1e-10 rounding at n>=33; exact Decimal100 additive metrics are authoritative. Raw strict-5e-12 run flagged n33/n36/n39 on float-only flags; finalizer reclassified float64 comparison flags at 1e-9 while exact Decimal checks and all structural checks pass unchanged.",
            "n42 full 59,613,841-row Cartesian D was streamed in chunks (count, box, syndrome, SHA-256) rather than stored in memory; direct float trie was not run for n42 (exact additivity from n21+n21 used).",
        ],
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    }
    for name, r in fa["factors"].items():
        sub["factors"][name] = {
            "verdict": r["verdict"],
            "n": r["n"], "rank": r["rank"], "pivots": r["pivots"], "K_is_RREF": r["K_is_RREF"],
            "D": r["D"], "D_splits": r["D_splits"], "D_splits_all_equal_lex": r["D_splits_all_equal_lex"],
            "D_nullspace_enum_size": r["D_nullspace_enum_size"],
            "D_nullspace_enum_equals_mitm_lex": r["D_nullspace_enum_equals_mitm_lex"],
            "D_size_dp": r["D_size_dp"], "D_weight_histogram_dp_matches_mitm": r["D_weight_histogram_dp_matches_mitm"],
            "hitting": r["hitting"],
            "D_digest_lex": r["D_digest_lex"],
            "R_phi_decimal100": r["stats_decimal100"]["R_phi"],
            "R2_decimal100": r["stats_decimal100"]["R2"],
            "R_J_decimal100": r["stats_decimal100"]["R_J"],
            "R_full_decimal100": r["stats_decimal100"]["R_full"],
            "HminusL_decimal100": r["stats_decimal100"]["HminusL"],
            "Ea_decimal100": r["stats_decimal100"]["Ea"],
            "target_decimal100": r["stats_decimal100"]["target"],
            "Z_decimal100": r["stats_decimal100"]["Z"],
            "C_full_decimal100": r["stats_decimal100"]["C_full"],
            "R_phi_float64": r["stats_float"]["R_phi"],
            "R2_float64": r["stats_float"]["R2"],
            "R_J_float64": r["stats_float"]["R_J"],
            "R_full_float64": r["stats_float"]["R_full"],
            "HminusL_float64": r["stats_float"]["HminusL"],
            "Ea_float64": r["stats_float"]["Ea"],
            "target_float64": r["stats_float"]["target"],
            "Z_float64": r["stats_float"]["Z"],
            "C_full_float64": r["stats_float"]["C_full"],
            "all_claims_agree": r["all_claim_checks_true"],
            "R_phi_positive": r["R_phi_positive"], "R2_positive": r["R2_positive"],
            "HminusL_equals_lnZ": r["HminusL_equals_lnZ"],
        }
    for name, p in fr["products"].items():
        rawp = raw["products"][name]
        sub["products"][name] = {
            "n": p["n"], "rank": p["rank"], "pivots": p["pivots"], "K_is_RREF": p["K_is_RREF"],
            "D": p["D"], "D_digest_construction_order": p["D_digest_construction_order"],
            "D_digest_lex": p["D_digest_lex"],
            "hitting_full_brute": p["hitting_full_brute"],
            "hitting_nonzero_words": p["hitting_nonzero_words"],
            "hitting_all_nonzero_verified": p["hitting_all_nonzero_verified"],
            "D_validity_all": rawp["D_validity_all"],
            "R_phi_decimal100": p["R_phi_decimal100"],
            "R_phi_float_exact_additive": p["R_phi_float_exact_additive"],
            "R_phi_direct_float_trie": p["R_phi_direct_float_trie"],
            "R2_decimal100": p["R2_decimal100"],
            "R_J_decimal100": p["R_J_decimal100"],
            "R_full_decimal100": p["R_full_decimal100"],
            "HminusL_decimal100": p["HminusL_decimal100"],
            "Ea_decimal100": p["Ea_decimal100"],
            "target_decimal100": p["target_decimal100"],
            "Z_decimal100": p["Z_decimal100"],
            "C_full_decimal100": p["C_full_decimal100"],
            "float_additivity_max_abs_diff": p["float_additivity_max_abs_diff"],
            "levelwise_concat_max_abs_diff": p["levelwise_concat_max_abs_diff"],
            "swapped_block_order_max_abs_diff": p["swapped_block_order_max_abs_diff"],
            "decimal70_direct_additivity_ok_1e-60": p["decimal70_direct_additivity_ok_1e-60"],
            "record": p["record"],
            "final_verdict": p["final_verdict"],
            "raw_verdict_strict_5e-12": fr["float_tolerance_adjudication"]["raw_verdicts"][name],
        }
    (MEMBER / "submission.json").write_text(json.dumps(sub, indent=1))
    print("wrote", MEMBER / "submission.json")


if __name__ == "__main__":
    main()
