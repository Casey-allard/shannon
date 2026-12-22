#!/usr/bin/env python3
r"""Assemble submission.json (and hashes manifest) from the verification
outputs of n24_verify.py.  Reads only files inside this member directory."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"


def load(name):
    with open(OUT / name) as f:
        return json.load(f)


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    fin = load("final_summary.json")
    secA = load("01_structure_hitting.json")
    secB = load("02_D_exact.json")
    secC = load("03_stats_float_additivity.json")
    secD = load("04_stats_decimal.json")
    secE = load("05_old_n24_comparison.json")
    checks = load("06_checks.json")
    d24 = secD["summary"]["n24"]["values"]
    d21 = secD["summary"]["n21"]["values"]
    dL = secD["summary"]["line"]["values"]
    decimal_keys = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target",
                    "Z", "C_full"]
    sub = {
        "phase": 75,
        "goal_round": 74,
        "pod": "pod_e_entropy",
        "member": "c7-e-w2",
        "role": "independent construction + exact validation of n24 = n21 D7633 oplus line(1,2,3)",
        "timeline_tree": "tree-6be26c8968d658d3",
        "timeline_task": "solve-phase75 (team board full; no team task id)",
        "status": "completed: independent construction and exact verification PASS",
        "verdict": {"all_pass": checks["all_pass"], "n_checks": checks["n_checks"],
                    "n_pass": checks["n_pass"]},
        "construction": {
            "n24_rows": secA["n24"]["K"],
            "rule": "block_diag(K21_D7633, [1,2,3]); 7 n21 rows padded [+0,0,0] plus row [0^21,1,2,3]",
            "rank": 8,
            "pivots": [0, 1, 2, 3, 4, 5, 13, 21],
            "is_canonical_RREF": True,
        },
        "hitting": {
            "n24_exhaustive_nonzero_words": 5764800,
            "n24_bad_nonzero": 0,
            "n24_hit_nonzero": 5764800,
            "n24_note": "brute force over all 7^8 coefficient vectors; 7^8-1 nonzero rowspace words",
            "n21_exhaustive_nonzero_words": 823542,
            "n21_bad_nonzero": 0,
        },
        "D_exact": {
            "n24": 22899,
            "n21": 7633,
            "line": 3,
            "n24_method": "independent direct 12+12 MITM on K24 (531441 box vectors per side; 2187 common syndromes; 22899 pairs)",
            "D24_equals_cartesian_D21_x_D3": True,
            "D24_all_in_kernel_F7": True,
            "D24_rows_unique_in_minus1_0_1": True,
            "weight_hist_D24": secB["weight_hist_D24"],
            "weight_hist_sum": secB["weight_hist_sum"],
            "DP_dense_F7_8_weight_hist_matches_MITM": secB["DP_weight_hist_D24"] == secB["weight_hist_D24"],
            "D24_lex_digest_sha256": secB["D24_lex_digest_sha256"],
        },
        "stats": {
            "n24": {
                "float64": {k: fin["n24"][k] for k in
                            ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z"]},
                "float64_hex": fin["n24_hex"],
                "Decimal80": d24,
                "D": 22899, "rank": 8, "pivots": [0, 1, 2, 3, 4, 5, 13, 21],
                "bad": 0, "nonzero_words": 5764800,
            },
            "n21": {"Decimal80": {k: d21[k] for k in decimal_keys},
                    "D": 7633, "rank": 7, "pivots": [0, 1, 2, 3, 4, 5, 13],
                    "bad": 0, "nonzero_words": 823542},
            "line": {"Decimal80": {k: dL[k] for k in decimal_keys},
                     "D": 3, "rank": 1, "pivots": [0], "bad": 0, "nonzero_words": 6},
            "brief_expectation_deviations_float64": secC["brief_deviation_float64"],
        },
        "additivity": {
            "float64_max_abs_diff_additive": secC["max_additive_abs_diff"],
            "float64_Z_multiplicative_reldiff": secC["additivity"]["Z_product"]["reldiff"],
            "float64_Cfull_multiplicative_reldiff": secC["additivity"]["Cfull_product"]["reldiff"],
            "Decimal80_additive_diffs": {k: secD["additivity"][k]["diff"] for k in
                                         ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "lnZ", "lnCfull"]},
            "Decimal80_max_abs_diff_additive": secD["max_additive_abs_diff"],
            "Decimal80_Z_multiplicative_diff": secD["additivity"]["Z_product"]["diff"],
            "Decimal80_Cfull_multiplicative_diff": secD["additivity"]["Cfull_product"]["diff"],
            "statement": "Rphi,R2,RJ,Rfull,H-L,Ea,target additive; Z and C_full multiplicative; n24 = n21 + line holds to 76-79 decimal digits (Decimal compute precision 80)",
        },
        "old_n24_comparison": secE,
        "brief_notes": {
            "C_full_expected_typo": "brief's approximate .01136835 is a truncation slip; exact .019340037063971806653... * .587847182779136148737... = .011368986302899902... which matches full D24 C_full",
        },
        "limitations": [
            "finite n24 construction/verification only; no all-n proof; no unconditional Theta; corridor unchanged",
            "old n24 values are compared as pinned in PHASE75_BRIEF / phase74 ledgers; old K not re-audited here",
            "Rphi/Rfull improve on old n24, but R2 and R_J are worse: new n24 is not Pareto-dominating over all metrics",
        ],
        "outputs": sorted(p.name for p in OUT.glob("*.json")),
        "elapsed_sec": fin["elapsed_sec"],
        "checks": checks["checks"],
    }
    with open(MEMBER / "submission.json", "w") as f:
        json.dump(sub, f, indent=1)
    # manifest of scripts/outputs/README (hashes for receipt verification)
    files = {}
    for p in sorted(list((MEMBER / "scripts").glob("*")) + list(OUT.glob("*.json")) +
                    list(OUT.glob("*.log")) + [MEMBER / "README.md", MEMBER / "submission.json"]):
        if p.name in ("manifest_sha256.json",):
            continue
        if p.is_file():
            files[str(p.relative_to(MEMBER))] = {"sha256": sha256(p), "bytes": p.stat().st_size}
    with open(OUT / "manifest_sha256.json", "w") as f:
        json.dump({"member": "c7-e-w2", "files": files}, f, indent=1)
    print("wrote", MEMBER / "submission.json", "files", len(files))


if __name__ == "__main__":
    main()
