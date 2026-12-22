#!/usr/bin/env python3
"""Post-process outputs/ptc_phase94_direct_decimal80.json after fixing the
record-prefix comparison length in 05_direct_decimal80.py.

The expensive direct Decimal80 trie result is stored in the JSON; the only
defect in the first run was an over-long prefix comparison (120 chars against
an ~80-digit direct value).  Re-evaluate that one check from the stored values
and recompute the verdict.  No numerical result is changed.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import p94_lib as P94  # noqa: E402


def main():
    p = OUT / "ptc_phase94_direct_decimal80.json"
    o = json.loads(p.read_text())
    val = o["direct_decimal80"]["R_phi"]
    pref = P94.CLAIMS["R_phi_prefix"][:70]
    ok = val.startswith(pref)
    for c in o["checks"]:
        if c["check"] == "n30_direct_decimal80_Rphi_matches_record_prefix":
            c["pass"] = bool(ok)
            c["detail"] = val[:100]
    fail = [c for c in o["checks"] if not c["pass"]]
    o["checks_total"] = len(o["checks"])
    o["checks_passed"] = len(o["checks"]) - len(fail)
    o["checks_failed"] = len(fail)
    o["verdict"] = "PASS" if not fail else "FAIL"
    o["reclassified_at_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    o["reclassification_note"] = (
        "First run failed only the record-prefix check because the script "
        "compared 120 chars against an ~80-digit direct Decimal80 value; "
        "the script was fixed to compare 70 chars and the stored check is "
        "re-evaluated here. All numerical residuals/positivity/level checks "
        "already passed; no numerical result changed.")
    p.write_text(json.dumps(o, indent=1))
    print(f"reclassified: verdict={o['verdict']} "
          f"checks={o['checks_passed']}/{o['checks_total']}; "
          f"R_phi_prefix_ok={ok}")
    return 0 if not fail else 1


if __name__ == "__main__":
    sys.exit(main())
