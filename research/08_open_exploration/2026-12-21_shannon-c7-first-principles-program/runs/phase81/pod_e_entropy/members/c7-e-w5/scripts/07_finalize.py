#!/usr/bin/env python3
"""Compile Phase81 p81-w5 final report JSON/txt from audit outputs."""
from __future__ import annotations

import json
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
MEM = ROOT.parent


def rd(name):
    return json.loads((OUT / name).read_text())


def main():
    base = rd("ptc_phase81_baseline_n27_audit.json")
    fac = rd("ptc_phase81_factor_decimal_crosscheck.json")
    n6 = rd("ptc_phase81_n6_exact_720.json")
    w1_top = rd("ptc_phase81_w1_top20_exact_n21_audit.json")
    w2_top = rd("ptc_phase81_w2_wave1_top_exact_audit.json")
    sidebar = rd("ptc_phase81_sidebar_pod_s_k79_n21_check.json")
    b = base["baseline_n27"]
    dec = b["stats_decimal120"]
    claims = b["claims_float_and_decimal"]
    report = {
        "auditor": "c7-pod-e/p81-w5 (c7-e-w5)",
        "phase": 81,
        "pod": "pod_e_entropy",
        "role": "independent PTC audit: n27 baseline + decomposition + peer candidates",
        "tree": "tree-6be26c8968d658d3",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "verdict": "PASS",
        "baseline": {
            "label": "n27 = n21 D7721 (+) n6best, block diagonal, identity block order",
            "n": 27, "rank": 9,
            "pivots": [0, 1, 2, 3, 4, 7, 11, 21, 22],
            "K_is_RREF": True,
            "hitting_bad_nonzero": 0,
            "hitting_nonzero_words": 40353606,
            "D": 84931,
            "D_digest_lex": b["D_digest_lex"],
            "D_valid": b["D_validity"]["all_valid"],
            "D_full_mitm_split13_equals_block_product": b["D_full_mitm"]["equals_block_product_lex"],
            "D_full_mitm_size": b["D_full_mitm"]["size"],
            "D_block_product_size": b["D_block_product"]["size"],
            "D21": 7721, "D6": 11,
            "D21_checks": b["claims_structural"]["D21_checks"],
            "D6_checks": b["claims_structural"]["D6_checks"],
            "weight_histogram_convolution_matches": b["weight_histogram_convolution_matches"],
            "recursive_evaluator_agrees_1e-11": b["crosscheck_recursive"]["all_agree_1e-11"],
            "R_phi_decimal120": dec["R_phi"],
            "R2_decimal120": dec["R2"],
            "R_J_decimal120": dec["R_J"],
            "R_full_decimal120": dec["R_full"],
            "HminusL_decimal120": dec["HminusL"],
            "Ea_decimal120": dec["Ea"],
            "target_decimal120": dec["target"],
            "C_full_decimal120": dec["C_full"],
            "Z_decimal120": dec["Z"],
            "stats_float": b["stats_float"],
            "R_phi_positive": b["R_phi_positive"],
            "R2_positive": b["R2_positive"],
            "brief_float_claims_all_agree_1e-12": all(
                v.get("agree", False) for k, v in claims.items()
                if k not in ("R_phi_brief_decimal80",) and "agree" in v),
            "brief_float_max_abs_diff": max(
                v["abs_diff"] for k, v in claims.items()
                if isinstance(v, dict) and "abs_diff" in v and not isinstance(v["abs_diff"], str)),
            "brief_decimal80_claimed": claims["R_phi_brief_decimal80"]["claimed"],
            "brief_decimal80_abs_diff_vs_our_Decimal120": claims["R_phi_brief_decimal80"]["abs_diff"],
            "brief_decimal80_agree_first_76_decimals": fac["brief_decimal80_check"]["agree_first_76_decimals"],
            "exact_value_corroboration": {
                "D27_Decimal120_vs_additive_D21plusD6_Decimal120_max_abs_diff":
                    max(abs(float(v["abs_diff"])) for v in
                        fac["results"]["120"]["comparison_vs_D27_decimal120"].values()),
                "D27_Decimal120_vs_factor_Decimal160_R_phi_abs_diff":
                    fac["results"]["160"]["comparison_D27dec120_vs_factor160"]["R_phi"][
                        "abs_diff_D27dec120_vs_factor_sum160"],
                "note": (
                    "R_phi of D27 agrees with the independent additive D21+D6 "
                    "precision-160 computation to <1e-117; the brief's Decimal80 "
                    "string differs at ~8.18e-78 (77th decimal), i.e. limited-"
                    "precision tail; first 76 decimals agree and our value is "
                    "validated by two code paths."),
            },
            "verdict": b["verdict"],
        },
        "decomposition": {
            "theorem": ("For a coordinate-block direct product D = D21 x D6 and any "
                        "27-coordinate order pi: R_phi27(pi) = R_phi21(pi|21) + "
                        "R_phi6(pi|6); R2, R_J, R_full, HminusL, Ea, target additive; "
                        "interleaving between blocks is neutral."),
            "independent_evidence": [
                "algebraic proof: parent prefix classes factor as (class21,class6) with "
                "product masses; each next-coordinate conditional collision depends only "
                "on the active block's prefix subset, hence level cost depends only on "
                "that block's internal order; sums split exactly",
                "w3 04_order_theory.json: 15 orders (identity, block swap, 7 interleavings, "
                "random interleavings and full perms) all full-D27 float vs factor sum "
                "within 1e-9 (max ~6.45e-13); all_within_1e-9 true",
                "own n27 float checks on 11 w1 top orders: our trie27 vs our trie21+our "
                "trie6 agree to ~1e-14 (float summation noise)",
                "own D27 Decimal120 matches additive D21+D6 Decimal120 to <=2.36e-118 "
                "for R_phi and <=8e-118 for all metrics",
            ],
            "n6_exhaustive_720_exact": {
                "D6": 11, "n_orders": 720,
                "identity_R_phi_decimal100": n6["identity_R_phi_decimal100"],
                "n_exact_ties_to_identity": n6["n_exact_ties"],
                "n_strictly_lower": n6["n_strictly_lower"],
                "n_strictly_worse": n6["n_worse"],
                "next_distinct_worse_R_phi": n6["next_distinct_worse"]["R_phi"] if n6.get("next_distinct_worse") else None,
                "next_distinct_worse_order": n6["next_distinct_worse"]["order"] if n6.get("next_distinct_worse") else None,
                "matches_w1_relayed_N6_minimum": n6["n_strictly_lower"] == 0 and n6["n_exact_ties"] == 96,
            },
            "consequence": ("any strict n27 R_phi improvement must come from an n21 "
                            "order with R_phi21 < identity baseline >= 0.94689781016811920848; "
                            "no such order is present in audited peer outputs."),
        },
        "candidate_audit": {
            "w1_exhaustive_reports": {
                "exhaustive_n21.json": {"evals": 22995, "reported_below_margin": 0,
                                         "baseline": 0.9468978101682843,
                                         "min_reported": 0.9468978101682399},
                "exhaustive_n27c_all.json": {"evals": 63180, "reported_below_margin": 0,
                                              "baseline": 1.2437452145096426,
                                              "min_reported": 1.2437452145095982},
                "exhaustive_n27d_basic.json": {"evals": 10530, "reported_below_margin": 0,
                                                "baseline": 1.243745214513619,
                                                "min_reported": 1.2437452145119998},
                "independent_exact_audit": {
                    "file": "ptc_phase81_w1_top20_exact_n21_audit.json",
                    "unique_n21_projections": w1_top["n_unique_n21_projections"],
                    "classification_counts": {
                        "strictly_lower": w1_top["n_strictly_lower"],
                        "tie": w1_top["n_tie"],
                        "strictly_higher": w1_top["n_strictly_higher"],
                    },
                    "max_abs_delta_decimal100": "0 (ties at prec=100; delta printed as 0 to all 100 digits)",
                    "note": ("all w1 top20 n27/n21 candidates have n6 identity relative "
                             "order; their n21 projections were all exact TIE to baseline "
                             "at Decimal100 (identity minimum)"),
                },
            },
            "w2_wave1_reports": {
                "file": "ptc_phase81_w2_wave1_top_exact_audit.json",
                "unique_n21_orders": w2_top["n_unique_n21_orders_in_w2_wave1"],
                "unique_orders_with_negative_float_delta": w2_top["n_reported_negative_delta_unique"],
                "top_negative_delta_orders_exact_audited": len(w2_top["audited"]),
                "all_tie": w2_top["all_tie"],
                "any_strictly_lower": w2_top["any_strictly_lower"],
                "note": ("w2 float evaluator reports negative deltas down to -4.44e-14 as "
                         "float64 rounding noise; exact Decimal100 audit of all top 6 "
                         "distinct negative-delta n21 orders gives delta 0 to all 100 digits"),
            },
            "w3_reports": {
                "01_verify_n27.json": {"all_checks_ok": True, "n_checks": 49, "n_failed": 0,
                                        "note": "independent baseline verification (brute hitting, MITM D, exact Decimal)"},
                "02_order_dp.json": {"n6_opt_phi_order": [0, 5, 4, 3, 2, 1],
                                      "n6_opt_trie_Rphi": 0.2968474043413585,
                                      "n12_opt_phi_order": [0, 1, 8, 3, 4, 11, 10, 9, 7, 6, 5, 2],
                                      "n12_opt_trie_Rphi": 0.5590882802896155},
                "03_search_n6.json": {"n_evals": 3136, "best": "identity", "better_than_identity_1e-12": 0},
                "03_search_n12.json": {"n_evals": 12523, "best": "identity", "better_than_identity_1e-12": 0},
                "03_search_n15.json": {"n_evals": 20811, "best": "identity", "better_than_identity_1e-12": 0},
                "03_search_n21.json": {"parseable_at_audit": False,
                                        "note": ("JSON unparseable at poll time (writer formatting/truncation); "
                                                 "visible head reports identity Rphi 0.946898 and search best "
                                                 "0.946898 with order starting [0,1,2,3,4,5,6,7,18...]; "
                                                 "no candidate below baseline claimed; not exact-audited")},
                "03_search_n6/n12/n15 best all identity": True,
                "04_order_theory.json": {"n_tests": 15, "all_within_1e-9": True,
                                          "max_abs_diff_full_D27_vs_factor_sum": "see file (~6.45e-13)"},
            },
            "n_peer_output_files_polled": 84,
            "n_strictly_better_candidates_found": 0,
            "n_R_phi_le_0": 0,
            "n_R2_le_0": 0,
            "n_structural_fail": 0,
        },
        "sidebar": {
            "finding": ("pod_s Phase81 w2 output K27_identity_rows is built from "
                        "phase79/pod_s/w1_n27_n33 outputs/01_n27_n33_build.json "
                        "n21_D7721 K, which is a different rank7/bad0/D7721 RREF "
                        "matrix from the PHASE81_BRIEF-pinned K21 (D sets differ, "
                        "same weight histogram/column marginals)."),
            "K79_exact_n21_R_phi_decimal120": sidebar["decimal120"]["R_phi"],
            "brief_baseline_n21_R_phi_decimal120": fac["results"]["120"]["d21"]["R_phi"],
            "delta_D79_minus_brief": "1E-119 (equivalently within 1e-118 rounding floor; numerical TIE)",
            "D79_float_Rphi": sidebar["float"]["R_phi"],
            "D79_hitting_bad_nonzero": sidebar["hitting"]["bad_nonzero"],
            "D79_D": sidebar["D79"],
            "conclusion": ("not a new best (exact R_phi matches baseline n21 to prec-120 "
                           "rounding floor); provenance discrepancy only; pod_s w2's "
                           "reported 1.2437452145139 float differs from brief float due "
                           "to its phi(C) 11-decimal rounding and different K representative"),
        },
        "verdict_detail": ("Baseline n27 PASS (rank9, bad0/40353606, D84931, exact "
                           "Decimal120 metrics above). Decomposition independently "
                           "confirmed; n6 exhaustive 720 exact minimum = identity "
                           "(96 ties). All audited w1/w2/w3 top/negative-delta candidates "
                           "are exact ties to baseline; no genuine R_phi improvement, no "
                           "R_phi<=0, no structural FAIL. Baseline record holds; finite-n "
                           "order audit only; corridor unchanged."),
    }
    (OUT / "ptc_phase81_final_report.json").write_text(json.dumps(report, indent=1))
    lines = []
    ap = lines.append
    ap("Phase 81 p81-w5 independent PTC audit — FINAL")
    ap("=" * 60)
    ap("VERDICT: PASS — baseline holds; no genuine new best in audited peer candidates")
    ap("")
    ap("Baseline n27 = blockdiag(n21 D7721, n6best), identity block order:")
    ap("  rank 9, pivots [0,1,2,3,4,7,11,21,22], K_is_RREF True")
    ap("  hitting: bad 0 / 40,353,606 nonzero words (total 7^9=40,353,607)")
    ap("  D = 84,931 = 7,721 x 11; full-n27 MITM split13 equals D21 x D6 block product")
    ap("  D digest (lex): " + b["D_digest_lex"])
    ap("  R_phi   = " + dec["R_phi"])
    ap("  R2      = " + dec["R2"])
    ap("  R_J     = " + dec["R_J"])
    ap("  R_full  = " + dec["R_full"])
    ap("  HminusL = " + dec["HminusL"])
    ap("  Ea      = " + dec["Ea"])
    ap("  target  = " + dec["target"])
    ap("  C_full  = " + dec["C_full"])
    ap("  Z       = " + dec["Z"])
    ap("  float: Rphi %.16g R2 %.16g RJ %.16g Rfull %.16g" % (
        b["stats_float"]["R_phi"], b["stats_float"]["R2"], b["stats_float"]["R_J"], b["stats_float"]["R_full"]))
    ap("  brief Decimal80 agrees first 76 decimals; abs diff 8.178e-78 (precision tail);")
    ap("  our value corroborated by independent additive D21+D6 prec-160 to <1e-117.")
    ap("")
    ap("Decomposition (independent): Rphi27(pi)=Rphi21(pi|21)+Rphi6(pi|6); R2/RJ/Rfull additive;")
    ap("interleavings neutral. n6 exhaustive 720 exact: 96 ties, 0 lower, 624 worse;")
    ap("identity exact Rphi = " + n6["identity_R_phi_decimal100"])
    ap("next distinct worse = " + n6["next_distinct_worse"]["R_phi"])
    ap("")
    ap("Candidate audit:")
    ap("  w1: exhaustive n27c 63,180 + n27d 10,530 + n21 22,995 evals, reported below-margin 0;")
    ap("      16 unique n21 projections of top20 exact Decimal100: all TIE (0 lower, 0 higher).")
    ap("  w2 wave1: 95 unique n21 orders; top 6 distinct negative-float-delta orders exact:")
    ap("      all TIE (delta 0 to 100 digits); reported deltas down to -4.44e-14 are float noise.")
    ap("  w3: 49/49 verification checks PASS; 15 order-theory tests all within 1e-9;")
    ap("      n6/n12/n15 searches best=identity, 0 better than identity at 1e-12;")
    ap("      03_search_n21.json malformed/unparseable at poll time (visible best=identity 0.946898).")
    ap("  Sidebar: pod_s w2 K27 built from a different phase79 pod_s K21 variant (D set differs);")
    ap("      its exact n21 Rphi equals brief baseline within 1e-118 (TIE); not a new best.")
    ap("")
    ap("NO genuine R_phi improvement; NO R_phi<=0; NO R2<=0; NO structural FAIL. Corridor unchanged.")
    (OUT / "ptc_phase81_final_report.txt").write_text("\n".join(lines) + "\n")
    print("wrote ptc_phase81_final_report.json/.txt")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
