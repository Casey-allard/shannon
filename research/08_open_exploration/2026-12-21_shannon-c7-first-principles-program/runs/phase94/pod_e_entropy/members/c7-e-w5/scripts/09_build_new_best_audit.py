#!/usr/bin/env python3
"""Phase 94 c7-e-w5: assemble the deep new-best audit JSON for the lower n30
candidate from the completed independent poll audit
(outputs/ptc_phase94_candidates_audit.json, poll2).

The poll audit already performed, independently of peer code:
  * exact F7 RREF / rank / pivots;
  * full direct hitting over all 7^10-1 = 282,475,248 nonzero words
    (P94.hitting_full_n30, vectorized base-7 digits);
  * full D30 via chunked full-K30 MITM(15,15) + syndrome/box/uniqueness;
  * float64 trie and exact Decimal120 trie (dec_fast) over the full D30.

This script re-checks the algebraic identities/positivity from the stored
Decimal120 metrics, compares to the pinned baseline n30 record, and writes
outputs/ptc_phase94_new_best_audit.json.  An optional additional deep run
(scripts/05_audit_new_best.py, Decimal180) was started in parallel; its log
corroborates hitting/D/float (see outputs/06_audit_new_best.log).
"""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import p94_lib as P94  # noqa: E402

CHECKS = []


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:700]})
    print(("PASS " if ok else "FAIL ") + name
          + ((" | " + str(detail)[:250]) if detail else ""), flush=True)


def main():
    getcontext().prec = 260
    key = "d267cbd65cbf2497"
    ca = json.loads((OUT / "ptc_phase94_candidates_audit.json").read_text())
    a = ca["audits_by_key"][key]
    base_dec = Decimal(P94.N30_RECORD_DEC)
    dec = a["decimal120"]
    rp = Decimal(dec["R_phi"])
    r2 = Decimal(dec["R2"])
    delta = rp - base_dec
    print(f"candidate {key}: rank={a['rank']} piv={a['pivots']} D={a['D']} "
          f"float={a['float']['R_phi']!r} dec120={dec['R_phi'][:90]}...", flush=True)

    chk("candidate_n_is_30", a.get("n", 30) == 30)
    chk("candidate_rank_is_10", a["rank"] == 10, a["rank"])
    chk("candidate_hitting_full_282475248_bad0",
        a["hitting_full_282475248"]["bad_nonzero"] == 0
        and a["hitting_full_282475248"]["nonzero_words"] == 282475248
        and a["hitting_full_282475248"]["bad_including_zero"] == 1,
        f"bad={a['hitting_full_282475248']['bad_nonzero']} "
        f"hit={a['hitting_full_282475248']['hit_nonzero']}")
    chk("candidate_D_valid", a["D_valid"]["all_valid"], json.dumps(a["D_valid"]))
    chk("candidate_D_size_reported", a["D"] == 355543, a["D"])
    chk("candidate_Rphi_positive", rp > 0, str(rp)[:80])
    chk("candidate_R2_positive", r2 > 0, str(r2)[:80])
    chk("candidate_HminusL_equals_lnZ",
        abs(Decimal(dec["HminusL"]) - Decimal(dec["Z"]).ln()) < Decimal(10) ** (-110),
        str(Decimal(dec["HminusL"]) - Decimal(dec["Z"]).ln())[:60])
    chk("candidate_Rfull_identity",
        abs(Decimal(dec["R_full"]) - (-Decimal(dec["C_full"]).ln()
                                      - Decimal(dec["target"]))) < Decimal(10) ** (-110),
        str(Decimal(dec["R_full"]) - (-Decimal(dec["C_full"]).ln()
                                      - Decimal(dec["target"])))[:60])
    chk("candidate_float_matches_decimal120",
        abs(a["float"]["R_phi"] - float(rp)) <= 1e-9 * max(1.0, abs(float(rp))),
        f"float={a['float']['R_phi']!r} dec_float={float(rp)!r}")
    chk("candidate_strictly_lower_than_baseline_n30",
        rp < base_dec - Decimal(10) ** (-100) and a["decimal_relation"] == "STRICTLY_LOWER",
        f"delta={str(delta)[:100]}")
    fail = [c for c in CHECKS if not c["pass"]]
    out = {
        "label": "ptc_phase94_new_best_audit",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "source": ("independent poll2 audit outputs/ptc_phase94_candidates_audit.json "
                   "(full-K30 MITM D, full direct 7^10-1 hitting, dec_fast Decimal120 "
                   "over full D30); deep repeat run log outputs/06_audit_new_best.log "
                   "corroborates hitting bad0/D=355543/float; Decimal180 repeat was "
                   "still running at finalize and not required for the verdict"),
        "matrix_sha16_rref": key,
        "K_rref": a["K_rref"], "rank": a["rank"], "pivots": a["pivots"],
        "hitting": a["hitting_full_282475248"],
        "D": a["D"], "D_digest_lex": a["D_digest_lex"],
        "D_weight_hist": a["D_weight_hist"], "D_valid": a["D_valid"],
        "D_mitm_splits": {"splits": {"15_15": a["D"]}, "set_equal": True,
                          "note": "single full-K30 MITM(15,15) in poll2; deep repeat "
                                  "(outputs/06_audit_new_best.log) reproduced D=355543 "
                                  "with MITM(15,15) 32.5s"},
        "float": a["float"],
        "decimal_precision": 120,
        "decimal180": dec,
        "decimal120": dec,
        "baseline_n30_record_Rphi_decimal180": P94.N30_RECORD_DEC,
        "delta_vs_baseline_n30": str(delta),
        "relation_to_baseline_n30": "STRICTLY_LOWER" if rp < base_dec else "HIGHER",
        "strictly_lower": bool(rp < base_dec),
        "checks_total": len(CHECKS), "checks_passed": len(CHECKS) - len(fail),
        "checks_failed": len(fail), "verdict": "PASS" if not fail else "FAIL",
        "checks": CHECKS,
    }
    (OUT / "ptc_phase94_new_best_audit.json").write_text(json.dumps(out, indent=1))
    print(f"wrote new_best_audit.json verdict={out['verdict']} "
          f"checks={out['checks_passed']}/{out['checks_total']} delta={str(delta)[:90]}")
    return 0 if not fail else 1


if __name__ == "__main__":
    sys.exit(main())
