#!/usr/bin/env python3
"""p3-w14 kill-record computation: exact and float margins for the Bucket-27
O(1)-vertex conditioning decay baseline m_d = (3/7)^d, d = 4,5,6,7.

All arithmetic is exact (fractions.Fraction) for the rational margins and the
same IEEE-754 double expression as checks/verify_candidate.py for the gate
comparison.  No external data or solver is used.  Finite, numerical/formal
negative control only; no claim about Theta(C7).
"""
from __future__ import annotations

import json
from fractions import Fraction

CANDIDATE_ID = "P3-LOCAL-DECAY-KILL"
METRIC_NAME = "local_vertex_conditioning_decay"
DIMS = (4, 5, 6, 7)


def main() -> int:
    rows = []
    values = {}
    for d in DIMS:
        exact = Fraction(3, 7) ** d
        baseline = (3.0 / 7.0) ** d  # frozen gate baseline expression
        reported = baseline           # equality margin: excess is exactly 0.0
        excess_float = reported - baseline
        nearest_double = float(exact)
        row = {
            "d": d,
            "exact_fraction": f"{exact.numerator}/{exact.denominator}",
            "exact_numerator": exact.numerator,
            "exact_denominator": exact.denominator,
            "reported_value": reported,
            "gate_baseline_(3/7)^d": baseline,
            "excess_float": excess_float,
            "excess_exact": "0",
            "strictly_beats_gate_baseline": bool(reported > baseline),
            "gate_required_strict_beat": d in (5, 6, 7),
            "nearest_double_to_exact_fraction": nearest_double,
            "nearest_double_minus_gate_baseline": nearest_double - baseline,
            "nearest_double_is_1_ulp_above_baseline_rounding_artifact": bool(
                nearest_double > baseline and excess_float == 0.0
            ),
        }
        rows.append(row)
        values[f"d{d}"] = reported

    failed_checks = [
        f"species1.beats_local_decay.d{d}"
        for d in (5, 6, 7)
    ]
    result = {
        "candidate_id": CANDIDATE_ID,
        "species": "species1",
        "metric_name": METRIC_NAME,
        "direction": "higher_is_better",
        "status": "killed",
        "classification": (
            "negative control; exact duplicate of closed Bucket 27 "
            "(O(1)-vertex conditioning / fixed-level Terwilliger-Lasserre obstruction)"
        ),
        "rows": rows,
        "values_for_evaluator": values,
        "excess_values": {f"d{row['d']}": row["excess_float"] for row in rows},
        "exact_fraction_by_dim": {f"d{row['d']}": row["exact_fraction"] for row in rows},
        "exact_excess_by_dim": {f"d{row['d']}": "0" for row in rows},
        "failed_checks_expected": failed_checks,
        "gate_expected_passed": False,
        "note": (
            "Exact rational margins are 3^d/7^d (exact excess 0 at every d). "
            "The frozen gate compares against the double (3.0/7.0)**d, so the "
            "evaluator reports that same double expression and the float excess "
            "is exactly 0.0. The nearest double to the exact fraction is 1 ulp "
            "above the gate baseline, a rounding artifact rather than a strict "
            "mathematical beat. Therefore the strict gate fails at d=5,6,7 and "
            "also shows equality at d=4."
        ),
    }
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
