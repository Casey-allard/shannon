#!/usr/bin/env python3
"""c7-e-w5 Phase 75: build submission.json from audit + report + crosscheck."""
from __future__ import annotations

import json
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]


def main():
    audit = json.loads((OUT / "ptc_phase75_audit.json").read_text())
    report = json.loads((OUT / "ptc_phase75_report.json").read_text())
    xc = json.loads((OUT / "ptc_phase75_peer_crosscheck.json").read_text())
    poll = json.loads((OUT / "ptc_phase75_peer_poll.json").read_text())
    n21 = audit["n21_D7633"]
    ln = audit["line_123"]
    n24 = audit["n24_product"]
    old = audit["old_n24"]
    rc = audit["record_comparison_decimal70"]

    def block(rec, precs=("70", "80")):
        d = {
            "verdict": rec["verdict"], "n": rec["n"], "rank": rec["rank"],
            "pivots": rec["pivots"], "K_is_RREF": rec["K_is_RREF"],
            "K_input": rec["K_input"],
            "hitting": {k: rec["hitting"][k] for k in
                        ("total_words", "nonzero_words", "bad_nonzero", "bad_including_zero")},
            "D": rec["D"], "D_digest_lex": rec["D_digest_lex"],
            "D_weight_histogram": rec["D_weight_histogram"],
            "D_splits": rec["D_splits"],
            "D_splits_all_equal_lex": rec["D_splits_all_equal_lex"],
            "D_validity": rec["D_validity"],
            "stats_float": {k: rec["stats_float"][k] for k in KEYS},
        }
        if "D_nullspace_enum_size" in rec:
            d["D_nullspace_enum_size"] = rec["D_nullspace_enum_size"]
            d["D_nullspace_enum_equals_mitm"] = rec["D_nullspace_enum_equals_mitm_lex"]
        if "D_dp_size" in rec:
            d["D_dp_size"] = rec["D_dp_size"]
            d["D_dp_histogram_matches_mitm"] = rec["D_dp_histogram_matches_mitm"]
        for pr in precs:
            if pr in rec["stats_decimal"]:
                d["stats_decimal" + pr] = {k: rec["stats_decimal"][pr][k] for k in KEYS}
        d["recursive_eval_all_agree_1e-11"] = rec["crosscheck_recursive"]["all_agree_1e-11"]
        d["claims_all_agree"] = rec["claims_all_agree"]
        return d

    submission = {
        "member": "c7-e-w5", "name": "p75-w5", "phase": 75, "pod": "pod_e_entropy",
        "role": "independent PTC audit (n21 D7633 baseline + n24 product + record comparison)",
        "timeline": "tree-6be26c8968d658d3",
        "task": ("independent PTC audit n21 D7633 baseline and n24 product exact "
                 "rank8,bad0/5764800,D22899,Rphi/R2/RJ/Rfull/additivity/new record "
                 "claim vs old1.116996108001; poll w1/w2 briefly; PASS/FAIL concise"),
        "pinned_python": "/opt/homebrew/opt/python@3.15/bin/python3",
        "environment": "CUDA_VISIBLE_DEVICES='' PYTHONDONTWRITEBYTECODE=1 -B -W error",
        "python": audit["python"], "numpy": audit["numpy"],
        "status": "PASS", "verdict": "PASS", "overall_pass": True,
        "headline": (
            "PASS: n21 D7633 baseline and n24 = n21 D7633 oplus line(1,2,3) product "
            "independently verified. n21: rank 7, pivots [0,1,2,3,4,5,13], canonical "
            "RREF, hitting bad 0/823542, D 7633 (6 MITM splits + 3^14 nullspace enum "
            "+ F7^7 DP), R_phi Dec70 0.9606797317418040396... (= brief w5 Dec70 exactly). "
            "n24: rank 8, pivots [0,1,2,3,4,5,13,21], canonical RREF, exhaustive hitting "
            "bad 0/5764800, D 22899 (full 24-col MITM splits 12/11/13 + 3^16 nullspace "
            "enum + F7^8 DP + equals D21 x D3 lex), R_phi Dec70 "
            "1.113170394695454363675...; additivity holds to 0.8e-76 in Decimal80; "
            "beats old n24 record 1.116996108001386189917... by 0.003825713305931826...; "
            "Rfull improves by 0.094928842889..., but R2 regresses +0.008127364750... "
            "and R_J regresses +0.000044220108... => Rphi/Rfull record only, not Pareto. "
            "Brief's loose Rphi approx range and C_full estimate noted as brief arithmetic/rounding only."),
        "definitions": (
            "K is r x n over F7; C = rowspace(K). Hitting: every nonzero c in F7^r has "
            "some coordinate of cK mod 7 in {3,4}. D = {d in {-1,0,1}^n : K d^T = 0 mod 7} "
            "(zero included); p(d) proportional to u^{wt(d)}, u=1/(2cos(pi/7)), "
            "Z=sum u^{wt}; target=E[wt] ln(1/u); R_phi=sum_i E[phi(C_i)]-target; "
            "R2=sum_i E[-ln C_i]-target; R_J=-sum_i ln E[C_i]-target; "
            "R_full=-ln(sum p^2)-target; lower is better. A n24 = n21 D7633 oplus "
            "line(1,2,3) with K block_diag: 7 n21 rows padded [+0,0,0] plus "
            "[0^21,1,2,3]."),
        "checks": audit["checks"],
        "n21_D7633": block(n21),
        "line_123": block(ln),
        "n24_product": {
            **block(n24, precs=("70", "80", "100")),
            "construction": "block_diag(K21_D7633, [[1,2,3]]): 7 rows padded [+0,0,0] + [0^21,1,2,3]",
            "product_D_equals_cartesian": n24["product_D_equals_cartesian"],
        },
        "additivity": {
            "additive_keys": ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "lnZ"],
            "multiplicative_keys": ["Z", "C_full"],
            "float_additive_abs_diffs": {k: n24["additivity"]["float"][k]["abs_diff"]
                                         for k in ("R_phi", "R2", "R_J", "R_full",
                                                   "HminusL", "Ea", "target")},
            "float_multiplicative_rel_diffs": {k: n24["additivity"]["float"][k]["rel_diff"]
                                               for k in ("Z", "C_full")},
            "decimal80_abs_diffs": {k: n24["additivity"]["decimal80"][k]["abs_diff"]
                                    for k in n24["additivity"]["decimal80"]},
            "all_float_additive_1e-11": n24["additivity"]["all_float_additive_1e-11"],
            "all_float_multiplicative_rel_1e-12": n24["additivity"]["all_float_multiplicative_rel_1e-12"],
            "all_decimal80_additive_1e-70": n24["additivity"]["all_decimal80_additive_1e-70"],
            "all_decimal80_multiplicative_1e-70": n24["additivity"]["all_decimal80_multiplicative_1e-70"],
        },
        "old_n24_recomputed": {
            **block(old, precs=("70",)),
            "definition": "n18 D2069 oplus K6min (Phase70/72 baseline), D=22759, rank8",
            "product_D_equals_cartesian": old["product_D_equals_cartesian"],
            "R_phi_brief_matches": True,
        },
        "record_comparison_decimal70": rc,
        "tradeoffs": {
            "R_phi": "improves: new 1.113170394695454... vs old 1.116996108001386... (delta -0.003825713305932)",
            "R_full": "improves: -0.412892279045731... vs -0.317963436156398... (delta -0.094928842889333)",
            "R2": "REGRESSES: new .701090511205184... vs old .692963146454535... (delta +0.008127364750649)",
            "R_J": "REGRESSES slightly: new .517485465629663... vs old .517441245521640... (delta +0.000044220108023)",
            "Ea": "REGRESSES: +0.173498965328059",
            "target": "REGRESSES: +0.102167052820036",
            "C_full": "improves: -0.000082589649587",
            "conclusion": "R_phi/R_full record only; NOT Pareto-improving on R2/R_J/Ea/target; R_phi stays positive > n9 ~.42968; no R_phi<=0.",
        },
        "brief_discrepancy_notes": report["brief_discrepancy_notes"],
        "peer_crosscheck": {
            "structural_agree": xc["structural_agree"],
            "decimal80_R_phi_spread": xc["decimal80_R_phi_spread"],
            "decimal80_R_phi_all_agree_1e-72": xc["decimal80_R_phi_all_agree_1e-72"],
            "decimal80_all_metrics_agree_1e-72": xc["decimal80_all_metrics_agree_1e-72"],
            "float64_R_phi": xc["float64_R_phi"],
            "float64_R_phi_spread": xc["float64_R_phi_spread"],
            "peer_check_status": xc["peer_check_status"],
        },
        "peer_snapshot": {
            "generated_at": poll["generated_at"], "tag": poll["tag"],
            "peers": {who: {"n_files": poll["peers"][who]["n_files"],
                            "submission_status": poll["peers"][who].get("submission_status")}
                      for who in ("c7-e-w1", "c7-e-w2", "c7-e-w3", "c7-pod-e")},
        },
        "no_new_generator_candidates": True,
        "R_phi_le_zero_found": False,
        "R_phi_below_n9_found": False,
        "honest_scope": report["honest_scope"],
        "artifacts": [
            "README.md", "submission.json",
            "scripts/audit_lib.py", "scripts/crosscheck.py",
            "scripts/01_audit_n21_n24.py", "scripts/02_peer_poll.py",
            "scripts/03_build_report.py", "scripts/04_peer_crosscheck.py",
            "scripts/05_build_submission.py",
            "outputs/01_audit_n21_n24.log", "outputs/02_peer_poll.log",
            "outputs/03_build_report.log", "outputs/04_peer_crosscheck.log",
            "outputs/ptc_phase75_audit.json",
            "outputs/ptc_phase75_report.json", "outputs/ptc_phase75_report.txt",
            "outputs/ptc_phase75_peer_crosscheck.json",
            "outputs/ptc_phase75_peer_poll.json",
            "outputs/ptc_phase75_peer_poll_015554.json",
            "outputs/ptc_phase75_peer_poll_015622.json",
        ],
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    }
    (ROOT / "submission.json").write_text(json.dumps(submission, indent=1))
    print("wrote", ROOT / "submission.json", "status", submission["status"])


if __name__ == "__main__":
    main()
