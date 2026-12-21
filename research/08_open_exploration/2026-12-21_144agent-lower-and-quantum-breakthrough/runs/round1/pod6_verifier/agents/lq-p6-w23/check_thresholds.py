#!/usr/bin/env python3
"""Independently audit exact_bound_certificate + TARGETS thresholds (read-only import)."""
from __future__ import annotations

import importlib.util
import json
import os
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
VERIFIER = Path(os.environ.get("LQ_VERIFIER_PATH",
                               str(HERE.parents[4] / "checks" / "verify_lower_and_quantum.py")))

# Table from TARGETS.md lines 13-24 (minimal integer M > baseline^d)
TARGETS = {5: 368, 6: 1198, 7: 3904, 8: 12721, 9: 41455, 10: 135093, 11: 440246,
           12: 1434689, 13: 4675422, 14: 15236456, 15: 49653182, 16: 161811813}
BASELINE = Fraction("3.2588407547461085")


def main():
    spec = importlib.util.spec_from_file_location("shared_verifier_readonly", str(VERIFIER))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    rows = []
    ok = True
    for d in range(1, 17):
        rhs = BASELINE ** d
        indep_target = rhs.numerator // rhs.denominator + 1
        cert_t = mod.exact_bound_certificate(indep_target, d)
        cert_lo = mod.exact_bound_certificate(indep_target - 1, d)
        checks = {
            "target_matches_independent_exact": cert_t["minimal_integer_M_to_beat_baseline"] == indep_target,
            "target_beats": cert_t["beats_certified_baseline"] is True,
            "target_minus_one_does_not_beat": cert_lo["beats_certified_baseline"] is False,
            "indep_inequality_true": Fraction(indep_target) > rhs,
            "indep_inequality_false": not (Fraction(indep_target - 1) > rhs),
            "target_in_TARGETS_matches": (d not in TARGETS) or (TARGETS[d] == indep_target),
        }
        # root display float from math.exp/log is display-only; check not used for verdict
        checks["flag_consistent"] = cert_t["meets_or_exceeds_minimal_target"] is True and cert_lo["meets_or_exceeds_minimal_target"] is False
        if not all(checks.values()):
            ok = False
        rows.append({"d": d, "exact_target": indep_target, "TARGETS_table": TARGETS.get(d),
                     "certificate": cert_t, "checks": checks})
    # invalid inputs must be flagged valid_input False
    invalid = [mod.exact_bound_certificate(0, 5), mod.exact_bound_certificate(10, 0),
               mod.exact_bound_certificate(True, 5), mod.exact_bound_certificate(10, True),
               mod.exact_bound_certificate(10.0, 5)]
    inv_ok = all(v.get("valid_input") is False for v in invalid)
    out = {"verifier": str(VERIFIER), "all_targets_ok": ok, "invalid_inputs_rejected": inv_ok,
           "rows": rows}
    (HERE / "threshold_audit.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    print("all_targets_ok:", ok, "invalid_inputs_rejected:", inv_ok)
    for r in rows:
        if not all(r["checks"].values()):
            print("MISMATCH d=", r["d"], r["checks"])
    return 0 if (ok and inv_ok) else 1


if __name__ == "__main__":
    raise SystemExit(main())
