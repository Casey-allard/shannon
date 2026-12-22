#!/usr/bin/env python3
"""c7-e-w5 Phase 75: assemble final report (JSON + TXT) from audit + peer poll."""
from __future__ import annotations

import json
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"


def main():
    audit = json.loads((OUT / "ptc_phase75_audit.json").read_text())
    poll = json.loads((OUT / "ptc_phase75_peer_poll.json").read_text())
    n21 = audit["n21_D7633"]
    ln = audit["line_123"]
    n24 = audit["n24_product"]
    old = audit["old_n24"]
    rc = audit["record_comparison_decimal70"]
    KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]

    def vals(rec):
        d = {"D": rec["D"], "rank": rec["rank"], "pivots": rec["pivots"],
             "D_digest_lex": rec["D_digest_lex"],
             "D_weight_histogram": rec["D_weight_histogram"],
             "hitting": {k: rec["hitting"][k] for k in
                         ("bad_nonzero", "nonzero_words", "total_words")},
             "stats_float": {k: rec["stats_float"][k] for k in KEYS},
             "stats_decimal70": {k: rec["stats_decimal"]["70"][k] for k in KEYS}}
        if "80" in rec["stats_decimal"]:
            d["stats_decimal80"] = {k: rec["stats_decimal"]["80"][k] for k in KEYS}
        if "100" in rec["stats_decimal"]:
            d["stats_decimal100"] = {k: rec["stats_decimal"]["100"][k] for k in KEYS}
        return d

    peers = {}
    for who in ("c7-e-w1", "c7-e-w2", "c7-e-w3", "c7-pod-e"):
        r = poll["peers"].get(who, {})
        peers[who] = {
            "n_files": r.get("n_files"),
            "file_names": [f["rel"] for f in r.get("files", [])],
            "submission_status": r.get("submission_status"),
            "json_summaries": {
                fn: {k: v for k, v in sm.items()
                     if k in ("status", "verdict", "overall_pass", "all_pass", "all_ok",
                              "all_checks_ok", "n_checks", "n_pass", "n_checks_pass",
                              "best_Rphi", "baseline_Rphi")}
                for fn, sm in r.get("json_summaries", {}).items() if isinstance(sm, dict)
            },
        }

    report = {
        "member": "c7-e-w5", "name": "p75-w5", "phase": 75, "pod": "pod_e_entropy",
        "timeline": "tree-6be26c8968d658d3",
        "role": "independent PTC audit: n21 D7633 baseline + n24 product",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "verdict": audit["verdict"], "overall_pass": audit["overall_pass"],
        "checks": audit["checks"],
        "auditor_environment": {"python": audit["python"], "numpy": audit["numpy"],
                                "pinned_python": "/opt/homebrew/opt/python@3.15/bin/python3",
                                "flags": "CUDA_VISIBLE_DEVICES='' PYTHONDONTWRITEBYTECODE=1 -B -W error"},
        "n21_D7633": vals(n21),
        "n21_D7633_verification": {
            "K_is_RREF": n21["K_is_RREF"], "D_splits": n21["D_splits"],
            "D_nullspace_enum_size": n21["D_nullspace_enum_size"],
            "D_nullspace_enum_equals_mitm": n21["D_nullspace_enum_equals_mitm_lex"],
            "D_dp_size": n21["D_dp_size"],
            "D_dp_histogram_matches": n21["D_dp_histogram_matches_mitm"],
            "D_validity": n21["D_validity"],
            "recursive_eval_all_agree_1e-11": n21["crosscheck_recursive"]["all_agree_1e-11"],
            "claims_all_agree": n21["claims_all_agree"],
        },
        "line_123": vals(ln),
        "n24_product": vals(n24),
        "n24_product_verification": {
            "K24_rows": n24["K_input"],
            "K_is_RREF": n24["K_is_RREF"],
            "D_splits": n24["D_splits"],
            "D_nullspace_enum_size": n24["D_nullspace_enum_size"],
            "D_nullspace_enum_equals_mitm": n24["D_nullspace_enum_equals_mitm_lex"],
            "D_dp_size": n24["D_dp_size"],
            "D_dp_histogram_matches": n24["D_dp_histogram_matches_mitm"],
            "D_validity": n24["D_validity"],
            "product_D_equals_cartesian": n24["product_D_equals_cartesian"],
            "recursive_eval_all_agree_1e-11": n24["crosscheck_recursive"]["all_agree_1e-11"],
            "claims_all_agree": n24["claims_all_agree"],
        },
        "additivity": n24["additivity"],
        "old_n24_recomputation": {
            **vals(old),
            "product_D_equals_cartesian": old["product_D_equals_cartesian"],
            "claims_all_agree": old["claims_all_agree"],
        },
        "record_comparison_decimal70": rc,
        "brief_discrepancy_notes": {
            "R_phi_range": n24["brief_R_phi_range_note"],
            "C_full_estimate": n24["brief_C_full_note"],
        },
        "peer_snapshot": {
            "poll_generated_at": poll["generated_at"],
            "tag": poll["tag"],
            "peers": peers,
        },
        "honest_scope": (
            "Exact finite-code evaluation only: n21 D7633 and the block-diagonal "
            "n24 product n21 D7633 (+) line(1,2,3). Exhaustive F7 hitting, exact D by "
            "multiple MITM splits + nullspace enumeration + full-syndrome DP, "
            "float/Decimal70/80/100 tries and a separate pure-Python recursive "
            "evaluator. Old n24 record recomputed from its pinned factors. No "
            "global-optimality or all-n claim; Theta(C7) corridor unchanged "
            "(3.2588407547461085 <= Theta(C7) <= 3.3176672073940954); EOH out of scope."
        ),
    }
    (OUT / "ptc_phase75_report.json").write_text(json.dumps(report, indent=1))

    L = []
    A = L.append
    A("c7-e-w5 (p75-w5) — Phase 75 independent PTC audit — VERDICT: %s" % report["verdict"])
    A("=" * 78)
    A("n21 D7633 baseline (Phase74 w2 FINAL) + n24 = n21 D7633 oplus line(1,2,3)")
    A("")
    A("CHECKS: " + json.dumps(audit["checks"]))
    A("")
    A("[n21_D7633] rank=%d pivots=%s D=%d bad=%d/%d digest=%s" % (
        n21["rank"], n21["pivots"], n21["D"], n21["hitting"]["bad_nonzero"],
        n21["hitting"]["nonzero_words"], n21["D_digest_lex"]))
    A("  MITM splits: %s all_equal=%s; nullspace enum=%d equal=%s; DP=%d hist_match=%s" % (
        n21["D_splits"], n21["D_splits_all_equal_lex"], n21["D_nullspace_enum_size"],
        n21["D_nullspace_enum_equals_mitm_lex"], n21["D_dp_size"],
        n21["D_dp_histogram_matches_mitm"]))
    for k in KEYS:
        A("  %-8s dec70=%s" % (k, n21["stats_decimal"]["70"][k]))
    A("  R_phi dec80=%s" % n21["stats_decimal"]["80"]["R_phi"])
    A("")
    A("[line_123] rank=%d pivots=%s D=%d bad=%d/%d digest=%s" % (
        ln["rank"], ln["pivots"], ln["D"], ln["hitting"]["bad_nonzero"],
        ln["hitting"]["nonzero_words"], ln["D_digest_lex"]))
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Z"):
        A("  %-8s dec70=%s" % (k, ln["stats_decimal"]["70"][k]))
    A("")
    A("[n24 product] rank=%d pivots=%s D=%d bad=%d/%d digest=%s" % (
        n24["rank"], n24["pivots"], n24["D"], n24["hitting"]["bad_nonzero"],
        n24["hitting"]["nonzero_words"], n24["D_digest_lex"]))
    A("  K_is_RREF=%s MITM splits=%s all_equal=%s" % (
        n24["K_is_RREF"], n24["D_splits"], n24["D_splits_all_equal_lex"]))
    A("  nullspace enum=%d equal=%s; DP=%d hist_match=%s; D_valid=%s" % (
        n24["D_nullspace_enum_size"], n24["D_nullspace_enum_equals_mitm_lex"],
        n24["D_dp_size"], n24["D_dp_histogram_matches_mitm"],
        n24["D_validity"]["all_valid"]))
    A("  product D == D21 x D3 lex: %s (len %s)" % (
        n24["product_D_equals_cartesian"]["cartesian_equals_mitm_lex"],
        n24["product_D_equals_cartesian"]["len_product"]))
    for k in KEYS:
        A("  %-8s dec70=%s" % (k, n24["stats_decimal"]["70"][k]))
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"):
        A("  %-8s dec80=%s" % (k, n24["stats_decimal"]["80"][k]))
    A("  R_phi dec100=%s" % n24["stats_decimal"]["100"]["R_phi"])
    A("  float64: " + json.dumps({k: n24["stats_float"][k] for k in KEYS}))
    A("")
    A("[additivity] n24 = n21 + line (float abs diffs; Decimal80 abs diffs)")
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"):
        fv = n24["additivity"]["float"].get(k)
        A("  %-8s float_abs_diff=%s dec80_abs_diff=%s" % (
            k, (fv or {}).get("abs_diff"), n24["additivity"]["decimal80"][k]["abs_diff"]))
    import math as _math
    lnz_f = abs(_math.log(n24["stats_float"]["Z"])
                - _math.log(n21["stats_float"]["Z"])
                - _math.log(ln["stats_float"]["Z"]))
    A("  %-8s float_abs_diff=%s dec80_abs_diff=%s" % (
        "lnZ", lnz_f, n24["additivity"]["decimal80"]["lnZ"]["abs_diff"]))
    for k in ("Z", "C_full"):
        A("  %-8s float_rel_diff=%s dec80_abs_diff=%s" % (
            k, n24["additivity"]["float"][k]["rel_diff"],
            n24["additivity"]["decimal80"][k]["abs_diff"]))
    A("")
    A("[old n24] rank=%d pivots=%s D=%d bad=%d/%d digest=%s" % (
        old["rank"], old["pivots"], old["D"], old["hitting"]["bad_nonzero"],
        old["hitting"]["nonzero_words"], old["D_digest_lex"]))
    for k in ("R_phi", "R2", "R_J", "R_full"):
        A("  old %-7s dec70=%s" % (k, old["stats_decimal"]["70"][k]))
    A("")
    A("[record comparison: new - old, Decimal70]")
    for k in KEYS:
        A("  %-8s delta=%s  new_better=%s new_worse=%s" % (
            k, rc[k]["new_minus_old"], rc[k]["new_better"], rc[k]["new_worse"]))
    A("  R_phi improvement old-new=%s" % rc["R_phi_record"]["improvement_old_minus_new"])
    A("")
    A("[brief discrepancy notes]")
    A("  R_phi: " + n24["brief_R_phi_range_note"]["finding"])
    A("  C_full: " + n24["brief_C_full_note"]["finding"])
    A("")
    A("[peer snapshot] %s (tag %s)" % (poll["generated_at"], poll["tag"]))
    for who in ("c7-e-w1", "c7-e-w2", "c7-e-w3", "c7-pod-e"):
        r = poll["peers"].get(who, {})
        A("  %-10s files=%s submission=%s" % (who, r.get("n_files"),
                                               r.get("submission_status")))
    A("")
    A("Honest scope: " + report["honest_scope"])
    txt = "\n".join(L) + "\n"
    (OUT / "ptc_phase75_report.txt").write_text(txt)
    print(txt)


if __name__ == "__main__":
    main()
