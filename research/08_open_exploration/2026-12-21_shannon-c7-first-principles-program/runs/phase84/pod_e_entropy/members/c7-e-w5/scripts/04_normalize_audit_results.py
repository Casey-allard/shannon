#!/usr/bin/env python3
"""Normalize candidate-audit structural flags: validity does NOT require the
candidate RREF pivot positions to equal the baseline pivots (column-order/sign
variants legitimately have different pivots while remaining valid rank-6
hitting codes over F7 with D valid).
"""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
P = ROOT / "outputs" / "ptc_phase84_candidate_audits.json"


def structural_ok(r):
    try:
        return bool(
            r.get("K_is_RREF") and r.get("rank") == 6 and r.get("n") == 18 and
            r["hitting"]["bad_nonzero"] == 0 and
            r["hitting"]["nonzero_words"] == 117648 and
            r["D_splits_all_equal_lex"] and
            r["D_validity"]["all_valid"])
    except Exception:
        return False


def main():
    d = json.loads(P.read_text())
    n_fixed = 0
    for r in d["results"]:
        if r.get("rank") == 18:
            continue
        ok = structural_ok(r)
        r["pivots_match_baseline"] = (r.get("pivots") == [0, 1, 2, 3, 5, 9])
        if r.get("verdict_structural") != ("PASS" if ok else "FAIL"):
            n_fixed += 1
        r["structural_pass"] = ok
        r["verdict_structural"] = "PASS" if ok else "FAIL"
    d["structural_flag_note"] = (
        "structural_pass requires rank6, n18, canonical RREF of the candidate, exhaustive hitting "
        "bad0/117648, MITM D splits lex-equal, D_valid; pivot positions may differ from baseline "
        "(column-order/sign variants) and are reported separately via pivots_match_baseline.")
    P.write_text(json.dumps(d, indent=1))
    okc = sum(1 for r in d["results"] if r.get("structural_pass"))
    print("normalized", len(d["results"]), "results; fixed flags:", n_fixed,
          "structural PASS:", okc, "FAIL:", len(d["results"]) - okc)


if __name__ == "__main__":
    main()
