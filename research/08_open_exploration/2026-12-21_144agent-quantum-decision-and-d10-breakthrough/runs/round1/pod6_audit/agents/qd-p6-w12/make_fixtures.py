#!/usr/bin/env python3
"""Deterministically generate the qd-p6-w12 rational-torus fixtures.

Writes fixtures/*.json and fixtures/expected.json under this agent directory.
Every fixture is a complete continuous_torus witness in the campaign format,
with unique witness_id, except one intentionally malformed duplicate-key JSON
file used to test strict parsing.
"""
from __future__ import annotations

import itertools
import json
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIXDIR = HERE / "fixtures"
SOURCE = {
    "pod": "pod6_audit",
    "agent": "qd-p6-w12",
    "method": "fixture_for_independent_torus_checker",
}


def frac_str(value: Fraction) -> str:
    if value.denominator == 1:
        return str(value.numerator)
    return f"{value.numerator}/{value.denominator}"


def main() -> int:
    FIXDIR.mkdir(parents=True, exist_ok=True)
    fixtures = []   # list of dict(entry=..., raw=bytes or None, obj=dict or None)

    def add(file, *, d, points, claimed=None, category, expected_ok,
            expected_failed, expected_verifier_method=None, kind="continuous_torus",
            witness_id=None, source=True, notes=None, overrides=None,
            omit=(), raw_text=None, extra_meta=None):
        stem = file[:-5] if file.endswith(".json") else file
        fname = file if file.endswith(".json") else file + ".json"
        wid = witness_id if witness_id is not None else f"qd-p6-w12-{stem}"
        if raw_text is not None:
            raw = raw_text.encode("utf-8")
            obj = None
            # For the malformed-JSON fixture the documented witness_id is still
            # recorded in expected.json but the verifier reports id None.
            exp = {
                "file": fname,
                "witness_id": None,
                "category": category,
                "kind": "parse_error",
                "d": None,
                "M": None,
                "expected_ok": False,
                "expected_accepted": False,
                "expected_status": "rejected",
                "expected_failed_checks": expected_failed,
                "expected_verifier_method": None,
            }
            if extra_meta:
                exp.update(extra_meta)
            fixtures.append({"entry": exp, "raw": raw, "obj": None})
            return
        obj = {
            "witness_id": wid,
            "kind": kind,
            "d": d,
            "claimed_M": len(points) if claimed is None else claimed,
            "points": points,
            "source": dict(SOURCE),
        }
        if notes is not None:
            obj["notes"] = notes
        if overrides:
            obj.update(overrides)
        for key in omit:
            obj.pop(key, None)
        raw = (json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True,
                          allow_nan=False) + "\n").encode("utf-8")
        exp = {
            "file": fname,
            "witness_id": wid,
            "category": category,
            "kind": kind,
            "d": obj.get("d"),
            "M": obj.get("claimed_M"),
            "len_points": len(points) if isinstance(points, list) else None,
            "expected_ok": expected_ok,
            "expected_accepted": bool(expected_ok and category == "valid"),
            "expected_status": "verified" if expected_ok and category == "valid" else "rejected",
            "expected_failed_checks": expected_failed,
            "expected_verifier_method": expected_verifier_method,
        }
        if extra_meta:
            exp.update(extra_meta)
        fixtures.append({"entry": exp, "raw": raw, "obj": obj})

    # ------------------------------------------------------------------
    # Valid packings
    # ------------------------------------------------------------------
    add("pos_d1_M1_single_point.json", d=1, points=[["0"]], category="valid",
        expected_ok=True, expected_failed=[],
        expected_verifier_method="exact_fraction_pairwise",
        notes="Single point is trivially a valid packing.")
    add("pos_d1_M3_ints.json", d=1, points=[["0"], ["1"], ["2"]], category="valid",
        expected_ok=True, expected_failed=[],
        expected_verifier_method="exact_fraction_pairwise",
        notes="M=3 optimal d=1: half-grid image of Z7 independent set {0,2,4}.")
    add("pos_d1_M3_json_ints.json", d=1, points=[[0], [1], [2]], category="valid",
        expected_ok=True, expected_failed=[],
        expected_verifier_method="exact_fraction_pairwise",
        notes="JSON integer coordinates (not only rational strings) are accepted.")
    add("pos_d1_M3_rationals_offgrid.json", d=1,
        points=[["0"], ["7/6"], ["7/3"]], category="valid",
        expected_ok=True, expected_failed=[],
        expected_verifier_method="exact_fraction_pairwise",
        notes="Off-half-grid valid 3-packing with exact rational coordinates.")
    add("pos_d1_M3_mixed_boundary.json", d=1,
        points=[["0"], ["5/4"], ["5/2"]], category="valid",
        expected_ok=True, expected_failed=[],
        expected_verifier_method="exact_fraction_pairwise",
        notes="Pair (0, 5/2) has cyclic distance exactly 1; boundary equality passes.")
    add("pos_d1_wrap_exact_boundary.json", d=1,
        points=[["3"], ["1/2"]], category="valid",
        expected_ok=True, expected_failed=[],
        expected_verifier_method="exact_fraction_pairwise",
        notes="Cyclic wrap distance min(5/2, 7/2-5/2)=1 exactly; accepted.")
    add("pos_d1_M3_noncanonical_strings.json", d=1,
        points=[["+0"], ["01/1"], ["2/1"]], category="valid",
        expected_ok=True, expected_failed=[],
        expected_verifier_method="exact_fraction_pairwise",
        notes="Regex permits leading +, leading zeros and explicit denominator 1; Fraction canonicalizes to {0,1,2}.")
    add("pos_d2_M9_grid.json", d=2,
        points=[[str(x), f"{y}/1"] for x in range(3) for y in range(3)],
        category="valid", expected_ok=True, expected_failed=[],
        expected_verifier_method="exact_fraction_pairwise",
        notes="9-point product grid {0,1,2}^2.")
    # A 10-point independent set in C7 strong C7 found offline, mapped by z/2.
    z7_m10 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2),
              (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    halfgrid_m10 = [[frac_str(Fraction(z[0], 2)), frac_str(Fraction(z[1], 2))]
                    for z in z7_m10]
    add("pos_d2_M10_halfgrid.json", d=2, points=halfgrid_m10, category="valid",
        expected_ok=True, expected_failed=[],
        expected_verifier_method="exact_fraction_pairwise",
        notes="Half-grid image (z/2) of a 10-point zero-conflict set in Z7^2.")
    shifted_m10 = []
    for z in z7_m10:
        shifted_m10.append([
            frac_str(Fraction(z[0], 2) + Fraction(1, 100)),
            frac_str(Fraction(z[1], 2) + Fraction(1, 100)),
        ])
    add("pos_d2_M10_offgrid_shift.json", d=2, points=shifted_m10,
        category="valid", expected_ok=True, expected_failed=[],
        expected_verifier_method="exact_fraction_pairwise",
        notes="Translate half-grid M=10 packing by (1/100,1/100): torus isometry, all coords off half-grid.")
    add("pos_d2_exact_boundary_1.json", d=2,
        points=[["0", "0"], ["1", "0"]], category="valid",
        expected_ok=True, expected_failed=[],
        expected_verifier_method="exact_fraction_pairwise",
        notes="Exact distance 1 boundary passes.")
    add("pos_d2_boundary_one_coord.json", d=2,
        points=[["0", "0"], ["1", "9/10"]], category="valid",
        expected_ok=True, expected_failed=[],
        expected_verifier_method="exact_fraction_pairwise",
        notes="One far coordinate at exactly 1 suffices even though the other coordinate is 9/10 < 1.")
    add("pos_d3_one_far_coord.json", d=3,
        points=[["0", "0", "0"], ["0", "0", "2"]], category="valid",
        expected_ok=True, expected_failed=[],
        expected_verifier_method="exact_fraction_pairwise",
        notes="Two coordinates equal, one at cyclic distance min(2,3/2)=3/2; accepted: conflict requires ALL coords <1.")

    prod5 = list(itertools.product(range(3), repeat=5))
    pts219 = [[str(v) for v in p] for p in prod5[:219]]
    pts220 = [[str(v) for v in p] for p in prod5[:220]]
    add("pos_d5_M219_fraction_branch.json", d=5, points=pts219,
        category="valid", expected_ok=True, expected_failed=[],
        expected_verifier_method="exact_fraction_pairwise",
        notes="M=219,d=5: M(M-1)/2*d = 119355 <= 120000, verifier Fraction branch.")
    add("pos_d5_M220_lcm_branch.json", d=5, points=pts220,
        category="valid", expected_ok=True, expected_failed=[],
        expected_verifier_method="exact_integer_lcm_pairwise",
        notes="M=220,d=5: M(M-1)/2*d = 120450 > 120000, verifier integer-LCM branch although schema says Fraction direct up to 2e6.")
    add("pos_d1_M3_unsorted_order.json", d=1,
        points=[["2"], ["0"], ["1"]], category="valid",
        expected_ok=True, expected_failed=[],
        expected_verifier_method="exact_fraction_pairwise",
        notes="Point order is irrelevant; same set as pos_d1_M3_ints with a different order.")

    # ------------------------------------------------------------------
    # Conflicting packings
    # ------------------------------------------------------------------
    add("neg_d1_near_below1.json", d=1,
        points=[["0"], ["999999/1000000"]], category="conflict",
        expected_ok=False, expected_failed=["conflict_certificate"],
        expected_verifier_method="exact_fraction_pairwise",
        notes="Cyclic distance 1/1000000 < 1 -> first conflict at (0,1).")
    add("neg_d1_wrap_conflict.json", d=1,
        points=[["1/4"], ["13/4"]], category="conflict",
        expected_ok=False, expected_failed=["conflict_certificate"],
        expected_verifier_method="exact_fraction_pairwise",
        notes="Linear gap 3 but cyclic distance min(3, 7/2-3)=1/2 < 1 -> conflict via wrap.")
    add("neg_d1_duplicate_equal_fraction.json", d=1,
        points=[["1/2"], ["2/4"]], category="conflict",
        expected_ok=False,
        expected_failed=["duplicates_unique", "conflict_certificate"],
        expected_verifier_method="exact_fraction_pairwise",
        notes="Equal fractions normalize to same tuple: duplicate AND conflict (distance 0).")
    add("neg_d2_all_coords_close.json", d=2,
        points=[["0", "0"], ["9/10", "9/10"]], category="conflict",
        expected_ok=False, expected_failed=["conflict_certificate"],
        expected_verifier_method="exact_fraction_pairwise",
        notes="Both coordinates 9/10 < 1 -> conflict.")
    add("neg_d2_wrap_plus_close.json", d=2,
        points=[["1/4", "0"], ["13/4", "9/10"]], category="conflict",
        expected_ok=False, expected_failed=["conflict_certificate"],
        expected_verifier_method="exact_fraction_pairwise",
        notes="Coordinate 0 conflicts via wrap distance 1/2; coordinate 1 distance 9/10; conflict.")
    pts221 = pts220 + [["1/4", "0", "0", "0", "0"]]
    add("neg_d5_M221_conflict_lcm_branch.json", d=5, points=pts221,
        category="conflict", expected_ok=False,
        expected_failed=["conflict_certificate"],
        expected_verifier_method="exact_integer_lcm_pairwise",
        notes="First 220 product points valid; appended [1/4,0,0,0,0] conflicts with point 0 at (0,220). d=5,M=221 -> integer-LCM branch.")

    # ------------------------------------------------------------------
    # Schema / coordinate parsing failures
    # ------------------------------------------------------------------
    add("schema_endpoint_7over2.json", d=1, points=[["0"], ["7/2"]],
        category="schema", expected_ok=False,
        expected_failed=["schema.coords_exact_rational_in_range"],
        notes="Endpoint 7/2 is excluded by [0,7/2) even though it equals 0 mod period.")
    add("schema_negative_coord.json", d=1, points=[["-1/7"], ["1"]],
        category="schema", expected_ok=False,
        expected_failed=["schema.coords_exact_rational_in_range"],
        notes="Negative torus representative rejected rather than normalized.")
    add("schema_float_coord.json", d=1, points=[[0.5], ["1"]],
        category="schema", expected_ok=False,
        expected_failed=["schema.coords_exact_rational_in_range"],
        notes="JSON float rejected even though 0.5 is exactly representable.")
    add("schema_bool_coord.json", d=1, points=[[True], ["1"]],
        category="schema", expected_ok=False,
        expected_failed=["schema.coords_exact_rational_in_range"],
        notes="JSON boolean rejected despite bool being an int subclass in Python.")
    add("schema_zero_denominator.json", d=1, points=[["1/0"], ["1"]],
        category="schema", expected_ok=False,
        expected_failed=["schema.coords_exact_rational_in_range"],
        notes="Regex accepts '1/0', Fraction raises ZeroDivisionError, reported as coordinate parse error.")
    add("schema_whitespace_string.json", d=1, points=[[" 1/2 "], ["1"]],
        category="schema", expected_ok=False,
        expected_failed=["schema.coords_exact_rational_in_range"],
        notes="Whitespace around a rational string is rejected.")
    add("schema_trailing_newline.json", d=1, points=[["1/2\n"], ["2"]],
        category="schema", expected_ok=False,
        expected_failed=["schema.coords_exact_rational_in_range"],
        notes="Trailing newline rejected (regex fullmatch, not $).")
    add("schema_negative_denominator.json", d=1, points=[["1/-2"], ["1"]],
        category="schema", expected_ok=False,
        expected_failed=["schema.coords_exact_rational_in_range"],
        notes="Negative denominator string rejected by the rational-string regex.")
    add("schema_coord_4_out_of_range.json", d=1, points=[["4"]],
        category="schema", expected_ok=False,
        expected_failed=["schema.coords_exact_rational_in_range"],
        notes="Coordinate 4 >= 7/2 rejected rather than reduced modulo period.")
    add("schema_point_length_mismatch.json", d=2, points=[["0", "1"], ["1"]],
        category="schema", expected_ok=False,
        expected_failed=["schema.coords_exact_rational_in_range"],
        notes="Second point has length 1 != d=2.")
    add("schema_claimed_mismatch.json", d=1, points=[["0"], ["1"]],
        claimed=3, category="schema", expected_ok=False,
        expected_failed=["schema.claimed_M_matches"],
        expected_verifier_method="exact_fraction_pairwise",
        notes="Claimed_M=3 while len(points)=2; packing itself is valid but schema fails.")
    add("schema_missing_source.json", d=1, points=[["0"], ["1"]],
        category="schema", expected_ok=False, expected_failed=["schema.source"],
        expected_verifier_method="exact_fraction_pairwise",
        omit=("source",),
        notes="source field omitted.")
    add("schema_missing_witness_id.json", d=1, points=[["0"], ["1"]],
        category="schema", expected_ok=False,
        expected_failed=["schema.witness_id"],
        expected_verifier_method="exact_fraction_pairwise", omit=("witness_id",),
        notes="witness_id omitted.")
    add("schema_empty_witness_id.json", d=1, points=[["0"], ["1"]],
        category="schema", expected_ok=False,
        expected_failed=["schema.witness_id"],
        expected_verifier_method="exact_fraction_pairwise", witness_id="",
        notes="witness_id empty string.")
    add("schema_notes_nonstring.json", d=1, points=[["0"], ["1"]],
        category="schema", expected_ok=False,
        expected_failed=["schema.notes_type"],
        expected_verifier_method="exact_fraction_pairwise", overrides={"notes": 5},
        notes="notes present but not a string.")
    add("schema_d_zero.json", d=0, points=[[]], claimed=1,
        category="schema", expected_ok=False,
        expected_failed=["schema.d"],
        notes="d=0 outside 1..16; deeper checks skipped.")
    add("schema_d_17.json", d=17, points=[["0"] * 17], claimed=1,
        category="schema", expected_ok=False,
        expected_failed=["schema.d"],
        notes="d=17 outside 1..16; deeper checks skipped.")
    add("schema_points_not_list.json", d=1, points={"0": 0}, claimed=1,
        category="schema", expected_ok=False,
        expected_failed=["schema.points_list"],
        notes="points is a JSON object, not a list.")
    add("schema_claimed_not_int.json", d=1, points=[["0"]], claimed="1",
        category="schema", expected_ok=False,
        expected_failed=["schema.claimed_M"],
        notes="claimed_M is a string, not a JSON integer.")

    # Strict JSON duplicate-key fixture (raw bytes, intentionally malformed
    # for strict parsing; standard json.loads would silently accept it).
    dup_raw = (
        "{\n"
        '  "witness_id": "qd-p6-w12-schema-duplicate-json-key",\n'
        '  "kind": "continuous_torus",\n'
        '  "d": 1,\n'
        '  "d": 1,\n'
        '  "claimed_M": 1,\n'
        '  "points": [["0"]],\n'
        '  "source": {"pod": "pod6_audit", "agent": "qd-p6-w12", '
        '"method": "fixture_for_independent_torus_checker"}\n'
        "}\n"
    )
    add("schema_duplicate_json_key.json", d=None, points=None, category="schema",
        expected_ok=False, expected_failed=["json.strict_parse"],
        raw_text=dup_raw,
        notes="Duplicate JSON object key 'd'; strict loader must reject at parse time.")

    # Write fixture files.
    for item in fixtures:
        (FIXDIR / item["entry"]["file"]).write_bytes(item["raw"])

    manifest = {
        "schema": "qd-p6-w12-fixtures-v1",
        "agent": "qd-p6-w12",
        "fixture_count": len(fixtures),
        "fixtures": [item["entry"] for item in fixtures],
    }
    (FIXDIR / "expected.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(f"wrote {len(fixtures)} fixtures + expected.json under {FIXDIR}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
