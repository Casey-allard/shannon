#!/usr/bin/env python3
"""Deterministic adversarial fixture generator for the verifier's discrete_z7 path.

Writes only under this script's directory:
  fixtures/<name>.json          one fixture per case
  fixtures_batch/<name>.json    witnesses used only in multi-witness invocation tests
  fixtures_manifest.json        exact sha256 + expected verifier outcome per case

Usage (pinned interpreter):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error generate_fixtures.py
  ... generate_fixtures.py --check     # verify on-disk bytes match generator (no writes)

The expectations below were authored against the pinned verifier's discrete_z7
validation logic (schema, strict JSON parser, structural checks, duplicate and
conflict checks, and the CLI accept/reject gate).  `run_fixtures.py` executes the
real pinned verifier on every fixture and fails loudly on any mismatch.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIXTURES_DIR = HERE / "fixtures"
BATCH_DIR = HERE / "fixtures_batch"
MANIFEST_PATH = HERE / "fixtures_manifest.json"

VERIFIER_REL = "checks/verify_lower_and_quantum.py"
PINNED_VERIFIER_SHA256 = "da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d"
SUITE = "qd-p6-w02-discrete-z7-adversarial-fixtures-v1"

SRC = {
    "pod": "pod6_audit",
    "agent": "qd-p6-w02",
    "method": "adversarial-discrete-fixture",
}
SRC_JSON = json.dumps(SRC)
SOURCE_FAIL_DETAIL = "source.pod, source.agent and source.method must be non-empty strings"


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def wid(name: str) -> str:
    return "p6w02-" + name


def base_obj(name: str, d, points, claimed="auto", kind="discrete_z7"):
    if claimed == "auto":
        claimed = len(points)
    return {
        "witness_id": wid(name),
        "kind": kind,
        "d": d,
        "claimed_M": claimed,
        "points": points,
        "source": dict(SRC),
    }


def dumps_fixture(obj) -> bytes:
    return (json.dumps(obj, indent=2, ensure_ascii=True) + "\n").encode("utf-8")


def raw_fields(*, name, d_txt="1", claimed_txt="1", points_txt="[[0]]",
               kind_txt='"discrete_z7"', wid_txt=None, source_txt=None, extra=""):
    if wid_txt is None:
        wid_txt = json.dumps(wid(name))
    if source_txt is None:
        source_txt = SRC_JSON
    return (
        '{"witness_id": ' + wid_txt + ', "kind": ' + kind_txt
        + ', "d": ' + d_txt + ', "claimed_M": ' + claimed_txt
        + ', "points": ' + points_txt + ', "source": ' + source_txt
        + extra + '}\n'
    )


# ---------------------------------------------------------------------------
# Structural prediction (only used to assert the exact list of checks run)
# ---------------------------------------------------------------------------

def is_int_exact(v) -> bool:
    return type(v) is int


def has_structural_error(obj) -> bool:
    """Mirror of the verifier's structural gate: True iff errors is non-empty."""
    d = obj.get("d")
    errors = []
    if not is_int_exact(d) or not (1 <= d <= 16):
        errors.append("d must be an integer in 1..16")
    points = obj.get("points")
    if not isinstance(points, list):
        errors.append("points must be a list")
        return True
    if is_int_exact(d) and 1 <= d <= 16:
        for point in points:
            if not isinstance(point, list):
                errors.append("point is not a list")
                return True
            if len(point) != d:
                errors.append("bad length")
                return True
            for coord in point:
                if not is_int_exact(coord):
                    errors.append("non-integer coordinate")
                    return True
                if not (0 <= coord <= 6):
                    errors.append("coordinate outside [0,6]")
                    return True
    return bool(errors)


def predict_check_names(obj, raw_parse_error: bool = False, raw_non_object: bool = False):
    if raw_parse_error:
        return ["json.strict_parse"]
    if raw_non_object or not isinstance(obj, dict):
        return ["schema.kind"]
    kind = obj.get("manifest_kind", obj.get("kind"))
    if kind != "discrete_z7":
        return ["schema.kind"]
    names = ["schema.kind", "schema.witness_id", "schema.source"]
    if "notes" in obj:
        names.append("schema.notes_type")
    names += ["schema.d", "schema.claimed_M"]
    points = obj.get("points")
    claimed = obj.get("claimed_M")
    if isinstance(points, list) and is_int_exact(claimed):
        names.append("schema.claimed_M_matches")
    names.append("schema.points_integer_range")
    if not has_structural_error(obj):
        names += [
            "duplicates_unique",
            "conflict_bigint_bitmask",
            "conflict_direct_cyclic",
            "methods_agree",
        ]
    return names


# ---------------------------------------------------------------------------
# Fixture specs: accepted controls
# ---------------------------------------------------------------------------

def build_specs():
    specs = []

    def add_dict(name, category, description, obj, *, fail=(), details=None,
                 detail_substrings=None, result_kind="discrete_z7", expected_id="auto",
                 method_a=None, extra_assert=None):
        specs.append({
            "name": name,
            "category": category,
            "description": description,
            "filename": name + ".json",
            "data": dumps_fixture(obj),
            "obj": obj,
            "raw_parse_error": False,
            "raw_non_object": False,
            "result_kind": result_kind,
            "expected_id": (wid(name) if expected_id == "auto" else expected_id),
            "fail": list(fail),
            "details": dict(details or {}),
            "detail_substrings": dict(detail_substrings or {}),
            "method_a": method_a,
            "extra_assert": extra_assert,
        })

    def add_raw(name, category, description, data: bytes, *, result_kind,
                expected_id, fail=(), details=None, detail_substrings=None,
                raw_parse_error=False, raw_non_object=False):
        if isinstance(data, str):
            data = data.encode("utf-8")
        specs.append({
            "name": name,
            "category": category,
            "description": description,
            "filename": name + ".json",
            "data": data,
            "obj": None,
            "raw_parse_error": raw_parse_error,
            "raw_non_object": raw_non_object,
            "result_kind": result_kind,
            "expected_id": expected_id,
            "fail": list(fail),
            "details": dict(details or {}),
            "detail_substrings": dict(detail_substrings or {}),
            "method_a": None,
            "extra_assert": None,
        })

    # ------------------------- positive accepted controls -----------------
    add_dict("pos_d1_M1_single_zero", "positive",
             "Minimal non-empty witness: one point at the origin in d=1; must be accepted.",
             base_obj("pos_d1_M1_single_zero", 1, [[0]]),
             method_a="bigint_grid_shifted_union")
    add_dict("pos_d1_M2_exact_gap2", "positive",
             "Two points at cyclic distance exactly 2 in d=1; conflict threshold is <=1, so accepted.",
             base_obj("pos_d1_M2_exact_gap2", 1, [[0], [2]]),
             method_a="bigint_grid_shifted_union")
    add_dict("pos_d1_M3_wrap", "positive",
             "d=1 M=3 wrapping around 7: {6,1,3}; pairwise cyclic gaps >=2; accepted.",
             base_obj("pos_d1_M3_wrap", 1, [[6], [1], [3]]),
             method_a="bigint_grid_shifted_union")
    add_dict("pos_d2_M1_single_nonzero", "positive",
             "Single non-origin point in d=2; no pairs can conflict; accepted.",
             base_obj("pos_d2_M1_single_nonzero", 2, [[6, 3]]),
             method_a="bigint_grid_shifted_union")
    add_dict("pos_d2_M2_exact_distance2", "positive",
             "Exact non-conflict boundary in d=2: differ by 2 in one coordinate; accepted.",
             base_obj("pos_d2_M2_exact_distance2", 2, [[0, 0], [2, 0]]),
             method_a="bigint_grid_shifted_union")
    add_dict("pos_d2_M2_one_coord_near_other_far", "positive",
             "Deltas (1,3) in d=2 are NOT confusable: a pair conflicts only if every coordinate has cyclic distance <=1; accepted.",
             base_obj("pos_d2_M2_one_coord_near_other_far", 2, [[0, 0], [1, 3]]),
             method_a="bigint_grid_shifted_union")
    add_dict("pos_d2_M6_two_rows", "positive",
             "Non-product witness: rows y=0 x in {0,2,4} and y=3 x in {1,3,5}; rows are 3 apart; accepted.",
             base_obj("pos_d2_M6_two_rows", 2,
                      [[0, 0], [2, 0], [4, 0], [1, 3], [3, 3], [5, 3]]),
             method_a="bigint_grid_shifted_union")
    add_dict("pos_d2_M9_product_024", "positive",
             "Product code {0,2,4}^2 in d=2, M=9; accepted.",
             base_obj("pos_d2_M9_product_024", 2,
                      [[x, y] for x in (0, 2, 4) for y in (0, 2, 4)]),
             method_a="bigint_grid_shifted_union")
    add_dict("pos_d3_M3_diagonal_wrap", "positive",
             "Diagonal wrap witness [[6,6,6],[1,1,1],[4,4,4]]; every coordinate gap >=2; accepted.",
             base_obj("pos_d3_M3_diagonal_wrap", 3, [[6, 6, 6], [1, 1, 1], [4, 4, 4]]),
             method_a="bigint_grid_shifted_union")
    add_dict("pos_d3_M27_product_024", "positive",
             "Product code {0,2,4}^3 in d=3, M=27; accepted.",
             base_obj("pos_d3_M27_product_024", 3,
                      [[x, y, z] for x in (0, 2, 4) for y in (0, 2, 4) for z in (0, 2, 4)]),
             method_a="bigint_grid_shifted_union")
    add_dict("pos_d4_M81_product_024", "positive",
             "Product code {0,2,4}^4 in d=4, M=81; accepted.",
             base_obj("pos_d4_M81_product_024", 4,
                      [[a, b, c, e] for a in (0, 2, 4) for b in (0, 2, 4)
                       for c in (0, 2, 4) for e in (0, 2, 4)]),
             method_a="bigint_grid_shifted_union")
    add_dict("pos_d5_M243_product_024", "positive",
             "Product code {0,2,4}^5 in d=5, M=243; accepted (below the certified baseline).",
             base_obj("pos_d5_M243_product_024", 5,
                      [[a, b, c, e, f]
                       for a in (0, 2, 4) for b in (0, 2, 4) for c in (0, 2, 4)
                       for e in (0, 2, 4) for f in (0, 2, 4)]),
             method_a="bigint_grid_shifted_union")
    add_dict("pos_d11_M3_alt_bigint_path", "positive",
             "d=11 exercises the d>10 bigint index coordinate-value bitsets method; M=3; accepted.",
             base_obj("pos_d11_M3_alt_bigint_path", 11,
                      [[0] * 11, [2] * 11, [4] * 11]),
             method_a="bigint_index_coordinate_value_bitsets")
    add_dict("pos_d16_M2_upper_d_boundary", "positive",
             "d=16 is the allowed upper boundary; two constant points 0^16 and 2^16; accepted.",
             base_obj("pos_d16_M2_upper_d_boundary", 16,
                      [[0] * 16, [2] * 16]),
             method_a="bigint_index_coordinate_value_bitsets")
    pos_notes = base_obj("pos_notes_string", 1, [[0]])
    pos_notes["notes"] = "optional deterministic notes field"
    add_dict("pos_notes_string", "positive",
             "Valid witness with the optional notes field present and a string; accepted.",
             pos_notes,
             method_a="bigint_grid_shifted_union")
    pos_extra = base_obj("pos_extra_unknown_fields", 1, [[0], [2]])
    pos_extra["extra"] = {"unused": [1, 2, 3]}
    pos_extra["experiment"] = "ignored"
    add_dict("pos_extra_unknown_fields", "positive",
             "Unknown extra top-level fields are ignored by the schema; valid witness still accepted.",
             pos_extra,
             method_a="bigint_grid_shifted_union")

    # ------------------------- duplicate coordinates ----------------------
    add_dict("neg_duplicate_adjacent_pair_d1", "duplicate_point",
             "Exact duplicate point twice in d=1; duplicates_unique and both conflict methods fail.",
             base_obj("neg_duplicate_adjacent_pair_d1", 1, [[0], [0]]),
             fail=["duplicates_unique", "conflict_bigint_bitmask", "conflict_direct_cyclic"],
             details={
                 "duplicates_unique": "unique=1 len=2",
                 "conflict_bigint_bitmask": {"pair": [0, 1]},
                 "conflict_direct_cyclic": {"pair": [0, 1]},
             },
             method_a="bigint_grid_shifted_union")
    add_dict("neg_duplicate_nonadjacent_d2", "duplicate_point",
             "Duplicate at indices (0,2) in d=2; bigint reports (0,2), bucketed direct reports (0,2).",
             base_obj("neg_duplicate_nonadjacent_d2", 2, [[0, 0], [2, 0], [0, 0]]),
             fail=["duplicates_unique", "conflict_bigint_bitmask", "conflict_direct_cyclic"],
             details={
                 "duplicates_unique": "unique=2 len=3",
                 "conflict_bigint_bitmask": {"pair": [0, 2]},
                 "conflict_direct_cyclic": {"pair": [0, 2]},
             },
             method_a="bigint_grid_shifted_union")
    add_dict("neg_duplicate_all_same_d2", "duplicate_point",
             "Degenerate set of three identical points in d=2; rejected.",
             base_obj("neg_duplicate_all_same_d2", 2, [[3, 3], [3, 3], [3, 3]]),
             fail=["duplicates_unique", "conflict_bigint_bitmask", "conflict_direct_cyclic"],
             details={
                 "duplicates_unique": "unique=1 len=3",
                 "conflict_bigint_bitmask": {"pair": [0, 1]},
                 "conflict_direct_cyclic": {"pair": [0, 1]},
             },
             method_a="bigint_grid_shifted_union")

    # ------------------------- claimed_M mismatches -----------------------
    add_dict("neg_claimed_M_too_high", "claimed_M",
             "claimed_M=4 while points has length 3; only claimed_M_matches fails.",
             base_obj("neg_claimed_M_too_high", 1, [[0], [2], [4]], claimed=4),
             fail=["schema.claimed_M_matches"],
             details={"schema.claimed_M_matches": "claimed_M=4 len(points)=3"},
             method_a="bigint_grid_shifted_union")
    add_dict("neg_claimed_M_too_low", "claimed_M",
             "claimed_M=2 while points has length 3; only claimed_M_matches fails.",
             base_obj("neg_claimed_M_too_low", 1, [[0], [2], [4]], claimed=2),
             fail=["schema.claimed_M_matches"],
             details={"schema.claimed_M_matches": "claimed_M=2 len(points)=3"},
             method_a="bigint_grid_shifted_union")
    add_dict("neg_claimed_M_zero", "claimed_M",
             "claimed_M=0 for a one-point witness; schema.claimed_M and claimed_M_matches fail.",
             base_obj("neg_claimed_M_zero", 1, [[0]], claimed=0),
             fail=["schema.claimed_M", "schema.claimed_M_matches"],
             details={"schema.claimed_M": 0,
                      "schema.claimed_M_matches": "claimed_M=0 len(points)=1"},
             method_a="bigint_grid_shifted_union")
    add_dict("neg_claimed_M_float", "claimed_M",
             "claimed_M=1.0 is a JSON float, not an integer; schema.claimed_M fails and matches is not run.",
             base_obj("neg_claimed_M_float", 1, [[0]], claimed=1.0),
             fail=["schema.claimed_M"],
             details={"schema.claimed_M": 1.0},
             method_a="bigint_grid_shifted_union")
    add_dict("neg_claimed_M_bool_true", "claimed_M",
             "claimed_M=true is a bool (not an accepted integer); schema.claimed_M fails.",
             base_obj("neg_claimed_M_bool_true", 1, [[0]], claimed=True),
             fail=["schema.claimed_M"],
             details={"schema.claimed_M": True},
             method_a="bigint_grid_shifted_union")
    add_dict("neg_claimed_M_string", "claimed_M",
             "claimed_M=\"1\" is a string; schema.claimed_M fails.",
             base_obj("neg_claimed_M_string", 1, [[0]], claimed="1"),
             fail=["schema.claimed_M"],
             details={"schema.claimed_M": "1"},
             method_a="bigint_grid_shifted_union")
    add_dict("neg_claimed_M_negative", "claimed_M",
             "claimed_M=-1; schema.claimed_M and claimed_M_matches both fail.",
             base_obj("neg_claimed_M_negative", 1, [[0]], claimed=-1),
             fail=["schema.claimed_M", "schema.claimed_M_matches"],
             details={"schema.claimed_M": -1,
                      "schema.claimed_M_matches": "claimed_M=-1 len(points)=1"},
             method_a="bigint_grid_shifted_union")
    add_dict("neg_claimed_M_null", "claimed_M",
             "claimed_M=null; schema.claimed_M fails (detail omitted because value is None).",
             base_obj("neg_claimed_M_null", 1, [[0]], claimed=None),
             fail=["schema.claimed_M"],
             details={"schema.claimed_M": None},
             method_a="bigint_grid_shifted_union")
    add_dict("neg_claimed_M_huge", "claimed_M",
             "claimed_M=10^20 as an arbitrary-precision JSON integer; parsed exactly then mismatches len=1.",
             base_obj("neg_claimed_M_huge", 1, [[0]], claimed=10 ** 20),
             fail=["schema.claimed_M_matches"],
             details={"schema.claimed_M_matches": "claimed_M=100000000000000000000 len(points)=1"},
             method_a="bigint_grid_shifted_union")

    # ------------------------- out-of-range coordinates -------------------
    add_dict("neg_out_of_range_7_d2", "out_of_range",
             "Coordinate 7 is outside [0,6] in d=2.",
             base_obj("neg_out_of_range_7_d2", 2, [[0, 0], [7, 0]]),
             fail=["schema.points_integer_range"],
             details={"schema.points_integer_range": ["point 1 coordinate 7 outside [0,6]"]},
             method_a=None)
    add_dict("neg_out_of_range_negative_d1", "out_of_range",
             "Coordinate -1 is outside [0,6] in d=1.",
             base_obj("neg_out_of_range_negative_d1", 1, [[-1], [2]]),
             fail=["schema.points_integer_range"],
             details={"schema.points_integer_range": ["point 0 coordinate -1 outside [0,6]"]})
    add_dict("neg_out_of_range_huge_d1", "out_of_range",
             "Arbitrary-precision huge coordinate is outside [0,6].",
             base_obj("neg_out_of_range_huge_d1", 1, [[0], [10 ** 20]]),
             fail=["schema.points_integer_range"],
             details={"schema.points_integer_range":
                      ["point 1 coordinate 100000000000000000000 outside [0,6]"]})
    add_dict("neg_out_of_range_late_point_d3", "out_of_range",
             "First two points valid, last point has coordinate 7; error names point 2.",
             base_obj("neg_out_of_range_late_point_d3", 3, [[0, 0, 0], [2, 2, 2], [4, 4, 7]]),
             fail=["schema.points_integer_range"],
             details={"schema.points_integer_range": ["point 2 coordinate 7 outside [0,6]"]})

    # ------------------------- non-integer coordinates --------------------
    add_dict("neg_coord_float_zero", "non_integer_coord",
             "JSON float 0.0 in a coordinate (even though numerically integral) is rejected.",
             base_obj("neg_coord_float_zero", 2, [[0.0, 0], [2, 0]]),
             fail=["schema.points_integer_range"],
             details={"schema.points_integer_range": ["point 0 has non-integer coordinate 0.0"]})
    add_dict("neg_coord_float_half", "non_integer_coord",
             "Non-integral JSON float 0.5 coordinate rejected.",
             base_obj("neg_coord_float_half", 1, [[0.5], [2]]),
             fail=["schema.points_integer_range"],
             details={"schema.points_integer_range": ["point 0 has non-integer coordinate 0.5"]})
    add_dict("neg_coord_float_exp_integral", "non_integer_coord",
             "JSON token 2e0 parses as float 2.0 and is rejected as non-integer.",
             base_obj("neg_coord_float_exp_integral", 1, [[2e0], [4]]),
             fail=["schema.points_integer_range"],
             details={"schema.points_integer_range": ["point 0 has non-integer coordinate 2.0"]})
    add_dict("neg_coord_string", "non_integer_coord",
             "String coordinate \"0\" is not coerced to an integer.",
             base_obj("neg_coord_string", 2, [["0", 0], [2, 0]]),
             fail=["schema.points_integer_range"],
             details={"schema.points_integer_range": ["point 0 has non-integer coordinate '0'"]})
    add_dict("neg_coord_bool_true", "non_integer_coord",
             "JSON bool true in a coordinate is rejected (bool is not an accepted integer).",
             base_obj("neg_coord_bool_true", 2, [[True, 0], [2, 0]]),
             fail=["schema.points_integer_range"],
             details={"schema.points_integer_range": ["point 0 has non-integer coordinate True"]})
    add_dict("neg_coord_bool_false", "non_integer_coord",
             "JSON bool false in a coordinate is rejected.",
             base_obj("neg_coord_bool_false", 1, [[False], [2]]),
             fail=["schema.points_integer_range"],
             details={"schema.points_integer_range": ["point 0 has non-integer coordinate False"]})
    add_dict("neg_coord_null", "non_integer_coord",
             "JSON null in a coordinate is rejected.",
             base_obj("neg_coord_null", 2, [[0, None], [2, 0]]),
             fail=["schema.points_integer_range"],
             details={"schema.points_integer_range": ["point 0 has non-integer coordinate None"]})
    add_dict("neg_coord_list", "non_integer_coord",
             "Nested list in a coordinate is rejected.",
             base_obj("neg_coord_list", 2, [[[0], 0], [2, 0]]),
             fail=["schema.points_integer_range"],
             details={"schema.points_integer_range": ["point 0 has non-integer coordinate [0]"]})
    add_dict("neg_coord_object", "non_integer_coord",
             "Nested object in a coordinate is rejected.",
             base_obj("neg_coord_object", 1, [[{"x": 0}], [2]]),
             fail=["schema.points_integer_range"],
             details={"schema.points_integer_range": ["point 0 has non-integer coordinate {'x': 0}"]})
    add_dict("neg_coord_string_late_d2", "non_integer_coord",
             "Late point coordinate \"0\" is a string; error names point 1.",
             base_obj("neg_coord_string_late_d2", 2, [[0, 0], [2, "0"]]),
             fail=["schema.points_integer_range"],
             details={"schema.points_integer_range": ["point 1 has non-integer coordinate '0'"]})
    add_dict("neg_coord_float_late_d2", "non_integer_coord",
             "Late point coordinate 2.0 is a float; error names point 1.",
             base_obj("neg_coord_float_late_d2", 2, [[0, 0], [2, 2.0]]),
             fail=["schema.points_integer_range"],
             details={"schema.points_integer_range": ["point 1 has non-integer coordinate 2.0"]})

    # ------------------------- conflicting pairs --------------------------
    conflict_fail = ["conflict_bigint_bitmask", "conflict_direct_cyclic"]

    add_dict("neg_conflict_adjacent_d2", "conflict",
             "Pair (0,1) differs by 1 in one coordinate; both methods flag a conflict, bigint pair is diagnostic-only null.",
             base_obj("neg_conflict_adjacent_d2", 2, [[0, 0], [1, 0]]),
             fail=conflict_fail,
             details={"conflict_bigint_bitmask": {"pair": None},
                      "conflict_direct_cyclic": {"pair": [0, 1]}},
             method_a="bigint_grid_shifted_union")
    add_dict("neg_conflict_cyclic_wrap_d1", "conflict",
             "Pair (0,1) conflicts by cyclic wrap: 0 and 6 differ by min(6,1)=1.",
             base_obj("neg_conflict_cyclic_wrap_d1", 1, [[0], [6]]),
             fail=conflict_fail,
             details={"conflict_bigint_bitmask": {"pair": None},
                      "conflict_direct_cyclic": {"pair": [0, 1]}},
             method_a="bigint_grid_shifted_union")
    add_dict("neg_conflict_diagonal_unit", "conflict",
             "Pair differs by (1,1) in d=2; conflict requires every coordinate within cyclic distance 1.",
             base_obj("neg_conflict_diagonal_unit", 2, [[2, 4], [3, 5]]),
             fail=conflict_fail,
             details={"conflict_bigint_bitmask": {"pair": None},
                      "conflict_direct_cyclic": {"pair": [0, 1]}},
             method_a="bigint_grid_shifted_union")
    add_dict("neg_conflict_late_pair", "conflict",
             "Only the last pair (1,2) conflicts in a 3-point d=2 set; pair indices must be (1,2).",
             base_obj("neg_conflict_late_pair", 2, [[0, 0], [2, 2], [3, 3]]),
             fail=conflict_fail,
             details={"conflict_bigint_bitmask": {"pair": None},
                      "conflict_direct_cyclic": {"pair": [1, 2]}},
             method_a="bigint_grid_shifted_union")
    add_dict("neg_conflict_wrap_coord0_d2", "conflict",
             "Deltas (6,1) wrap cyclically to (1,1); conflict reported.",
             base_obj("neg_conflict_wrap_coord0_d2", 2, [[6, 4], [0, 5]]),
             fail=conflict_fail,
             details={"conflict_bigint_bitmask": {"pair": None},
                      "conflict_direct_cyclic": {"pair": [0, 1]}},
             method_a="bigint_grid_shifted_union")
    add_dict("neg_conflict_self_wrap_both_d2", "conflict",
             "Deltas (6,6) wrap cyclically to (1,1); conflict reported.",
             base_obj("neg_conflict_self_wrap_both_d2", 2, [[0, 6], [6, 0]]),
             fail=conflict_fail,
             details={"conflict_bigint_bitmask": {"pair": None},
                      "conflict_direct_cyclic": {"pair": [0, 1]}},
             method_a="bigint_grid_shifted_union")
    add_dict("neg_conflict_M4_middle_pair_d3", "conflict",
             "M=4 diagonal d=3; the conflicting pair is (2,3) (differ by 1 each); direct report must name it.",
             base_obj("neg_conflict_M4_middle_pair_d3", 3,
                      [[0, 0, 0], [2, 2, 2], [4, 4, 4], [5, 5, 5]]),
             fail=conflict_fail,
             details={"conflict_bigint_bitmask": {"pair": None},
                      "conflict_direct_cyclic": {"pair": [2, 3]}},
             method_a="bigint_grid_shifted_union")

    # ------------------------- missing fields / source defects ------------
    o = base_obj("neg_missing_witness_id", 1, [[0], [2]])
    del o["witness_id"]
    add_dict("neg_missing_witness_id", "missing_field",
             "Required witness_id is absent; schema.witness_id fails (detail omitted).",
             o, fail=["schema.witness_id"], details={"schema.witness_id": None},
             expected_id=None, method_a="bigint_grid_shifted_union")
    o = base_obj("neg_missing_kind", 1, [[0], [2]])
    del o["kind"]
    add_dict("neg_missing_kind", "missing_field",
             "Required kind is absent: generic dispatcher rejects as unrecognized kind None (not verify_discrete).",
             o, fail=["schema.kind"],
             details={"schema.kind": "unrecognized kind None"},
             result_kind="unknown")
    o = base_obj("neg_missing_d", 1, [[0], [2]])
    del o["d"]
    add_dict("neg_missing_d", "missing_field",
             "Required d is absent; schema.d and schema.points_integer_range fail; no conflict stage runs.",
             o, fail=["schema.d", "schema.points_integer_range"],
             details={"schema.d": None,
                      "schema.points_integer_range": ["d must be an integer in 1..16"]})
    o = base_obj("neg_missing_claimed_M", 1, [[0], [2]])
    del o["claimed_M"]
    add_dict("neg_missing_claimed_M", "missing_field",
             "Required claimed_M is absent; schema.claimed_M fails, claimed_M_matches is not run; conflict stage still runs.",
             o, fail=["schema.claimed_M"], details={"schema.claimed_M": None},
             method_a="bigint_grid_shifted_union")
    o = base_obj("neg_missing_points", 1, [[0], [2]])
    del o["points"]
    add_dict("neg_missing_points", "missing_field",
             "Required points is absent; schema.points_integer_range reports points must be a list.",
             o, fail=["schema.points_integer_range"],
             details={"schema.points_integer_range": ["points must be a list"]})
    o = base_obj("neg_missing_source", 1, [[0], [2]])
    del o["source"]
    add_dict("neg_missing_source", "missing_field",
             "Required source is absent; schema.source fails.",
             o, fail=["schema.source"], details={"schema.source": SOURCE_FAIL_DETAIL},
             method_a="bigint_grid_shifted_union")
    for suffix, drop_key in (("neg_source_missing_pod", "pod"),
                             ("neg_source_missing_agent", "agent"),
                             ("neg_source_missing_method", "method")):
        o = base_obj(suffix, 1, [[0], [2]])
        del o["source"][drop_key]
        add_dict(suffix, "missing_field",
                 f"source.{drop_key} is absent; schema.source fails.",
                 o, fail=["schema.source"], details={"schema.source": SOURCE_FAIL_DETAIL},
                 method_a="bigint_grid_shifted_union")
    o = base_obj("neg_source_empty_method", 1, [[0], [2]])
    o["source"]["method"] = ""
    add_dict("neg_source_empty_method", "missing_field",
             "source.method is the empty string; schema.source fails.",
             o, fail=["schema.source"], details={"schema.source": SOURCE_FAIL_DETAIL},
             method_a="bigint_grid_shifted_union")
    o = base_obj("neg_source_whitespace_pod", 1, [[0], [2]])
    o["source"]["pod"] = "   "
    add_dict("neg_source_whitespace_pod", "missing_field",
             "source.pod is whitespace only; is_nonempty_str strips and rejects.",
             o, fail=["schema.source"], details={"schema.source": SOURCE_FAIL_DETAIL},
             method_a="bigint_grid_shifted_union")
    o = base_obj("neg_source_wrong_type_string", 1, [[0], [2]])
    o["source"] = "pod6_audit"
    add_dict("neg_source_wrong_type_string", "missing_field",
             "source is a string instead of an object; schema.source fails without crashing.",
             o, fail=["schema.source"], details={"schema.source": SOURCE_FAIL_DETAIL},
             method_a="bigint_grid_shifted_union")
    o = base_obj("neg_notes_wrong_type_list", 1, [[0], [2]])
    o["notes"] = ["not", "a", "string"]
    add_dict("neg_notes_wrong_type_list", "missing_field",
             "Optional notes present with list type; schema.notes_type fails (detail is type name list).",
             o, fail=["schema.notes_type"], details={"schema.notes_type": "list"},
             method_a="bigint_grid_shifted_union")
    o = base_obj("neg_notes_wrong_type_int", 1, [[0], [2]])
    o["notes"] = 7
    add_dict("neg_notes_wrong_type_int", "missing_field",
             "Optional notes present with int type; schema.notes_type fails (detail is type name int).",
             o, fail=["schema.notes_type"], details={"schema.notes_type": "int"},
             method_a="bigint_grid_shifted_union")
    add_raw("neg_empty_object", "missing_field",
            "Empty JSON object {} has no kind: generic dispatcher rejects with schema.kind and id null.",
            b"{}\n", result_kind="unknown", expected_id=None,
            fail=["schema.kind"], details={"schema.kind": "unrecognized kind None"},
            raw_non_object=False)
    # note: {} is a dict, but raw spec sets obj None; predicted check_names is overridden below
    specs[-1]["raw_valid_dict_for_prediction"] = {}

    # ------------------------- malformed JSON / strict parser -------------
    def add_parse_error(name, description, data, substrings, category="malformed_json"):
        add_raw(name, category, description, data, result_kind="parse_error", expected_id=None,
                fail=["json.strict_parse"],
                detail_substrings={"json.strict_parse": list(substrings)},
                raw_parse_error=True)

    add_parse_error("neg_json_empty_file", "Zero-byte file is invalid JSON.",
                    b"", ["invalid JSON"])
    add_parse_error("neg_json_truncated",
                    "Truncated witness JSON (missing closing brace) is invalid JSON.",
                    b'{"witness_id": "p6w02-neg_json_truncated", "kind": "discrete_z7", '
                    b'"d": 1, "claimed_M": 1, "points": [[0]]',
                    ["invalid JSON"])
    good_raw = raw_fields(name="neg_json_trailing_comma_object")
    add_parse_error("neg_json_trailing_comma_object",
                    "Trailing comma before the closing object brace is invalid JSON.",
                    good_raw[:-2] + ",}\n", ["invalid JSON"])
    add_parse_error("neg_json_trailing_comma_array",
                    "Trailing comma inside the points array is invalid JSON.",
                    raw_fields(name="neg_json_trailing_comma_array",
                               points_txt="[[0],]"),
                    ["invalid JSON"])
    add_parse_error("neg_json_single_quotes",
                    "Single-quoted JSON strings are invalid JSON.",
                    "{'witness_id': 'p6w02-neg_json_single_quotes', 'kind': 'discrete_z7', "
                    "'d': 1, 'claimed_M': 1, 'points': [[0]], "
                    "'source': {'pod': 'pod6_audit', 'agent': 'qd-p6-w02', 'method': 'fixture'}}\n",
                    ["invalid JSON"])
    add_parse_error("neg_json_trailing_data",
                    "A valid witness object followed by a second JSON object is rejected as trailing data.",
                    raw_fields(name="neg_json_trailing_data") + '{"extra": true}\n',
                    ["invalid JSON", "Extra data"])
    add_parse_error("neg_json_comment",
                    "A // comment before JSON is invalid JSON.",
                    "// adversarial comment\n" + raw_fields(name="neg_json_comment"),
                    ["invalid JSON"])
    add_parse_error("neg_json_unquoted_key",
                    "An unquoted object key is invalid JSON.",
                    '{witness_id: "p6w02-neg_json_unquoted_key", "kind": "discrete_z7", '
                    '"d": 1, "claimed_M": 1, "points": [[0]], "source": ' + SRC_JSON + '}\n',
                    ["invalid JSON"])
    add_parse_error("neg_json_utf8_bom",
                    "UTF-8 BOM before a valid witness is rejected (raw.decode('utf-8') keeps U+FEFF).",
                    b"\xef\xbb\xbf" + raw_fields(name="neg_json_utf8_bom").encode("utf-8"),
                    ["invalid JSON"])
    add_parse_error("neg_json_invalid_utf8",
                    "Invalid UTF-8 byte in the witness is rejected at decode time.",
                    b'{"witness_id": "\xff"}\n',
                    ["invalid UTF-8"])
    add_parse_error("neg_json_nan_coordinate",
                    "Bare NaN token in a coordinate is rejected by parse_constant.",
                    raw_fields(name="neg_json_nan_coordinate", claimed_txt="2",
                               points_txt="[[0], [NaN]]"),
                    ["non-finite JSON constant rejected: NaN"])
    add_parse_error("neg_json_infinity_coordinate",
                    "Bare Infinity token in a coordinate is rejected by parse_constant.",
                    raw_fields(name="neg_json_infinity_coordinate", claimed_txt="2",
                               points_txt="[[0], [Infinity]]"),
                    ["non-finite JSON constant rejected: Infinity"])
    add_parse_error("neg_json_negative_infinity_coordinate",
                    "Bare -Infinity token in a coordinate is rejected by parse_constant.",
                    raw_fields(name="neg_json_negative_infinity_coordinate", claimed_txt="2",
                               points_txt="[[0], [-Infinity]]"),
                    ["non-finite JSON constant rejected: -Infinity"])
    add_parse_error("neg_json_overflow_positive_1e999",
                    "1e999 overflows float to +inf and is rejected as a non-finite JSON number.",
                    raw_fields(name="neg_json_overflow_positive_1e999", claimed_txt="2",
                               points_txt="[[0], [1e999]]"),
                    ["non-finite JSON number rejected: 1e999"])
    add_parse_error("neg_json_overflow_negative_1e999",
                    "-1e999 overflows float to -inf and is rejected as a non-finite JSON number.",
                    raw_fields(name="neg_json_overflow_negative_1e999", claimed_txt="2",
                               points_txt="[[0], [-1e999]]"),
                    ["non-finite JSON number rejected: -1e999"])
    add_parse_error("neg_json_nan_claimed_M",
                    "NaN in claimed_M is rejected by parse_constant before any schema check.",
                    raw_fields(name="neg_json_nan_claimed_M", claimed_txt="NaN"),
                    ["non-finite JSON constant rejected: NaN"])
    add_parse_error("neg_json_infinity_in_source",
                    "Infinity nested inside source.pod is rejected by parse_constant.",
                    raw_fields(name="neg_json_infinity_in_source",
                               source_txt='{"pod": Infinity, "agent": "qd-p6-w02", '
                                          '"method": "adversarial-discrete-fixture"}'),
                    ["non-finite JSON constant rejected: Infinity"])

    # ------------------------- duplicate JSON object keys -----------------
    add_parse_error("neg_dup_key_top_level_d",
                    "Duplicate top-level key d (values 1 then 2) is rejected by the strict object_pairs_hook.",
                    raw_fields(name="neg_dup_key_top_level_d", d_txt='1, "d": 2'),
                    ["duplicate JSON object key: 'd'"], category="duplicate_key")
    add_parse_error("neg_dup_key_top_level_points",
                    "Duplicate top-level key points is rejected even before the second value could replace the first.",
                    raw_fields(name="neg_dup_key_top_level_points",
                               points_txt='[[0]], "points": []'),
                    ["duplicate JSON object key: 'points'"], category="duplicate_key")
    add_parse_error("neg_dup_key_nested_source_pod",
                    "Duplicate nested key pod inside source is rejected (hook applies to all objects).",
                    raw_fields(name="neg_dup_key_nested_source_pod",
                               source_txt='{"pod": "first", "pod": "second", '
                                          '"agent": "qd-p6-w02", '
                                          '"method": "adversarial-discrete-fixture"}'),
                    ["duplicate JSON object key: 'pod'"], category="duplicate_key")
    add_parse_error("neg_dup_key_identical_value",
                    "Duplicate witness_id keys with identical values are still rejected.",
                    raw_fields(name="neg_dup_key_identical_value",
                               wid_txt='"p6w02-neg_dup_key_identical_value", '
                                       '"witness_id": "p6w02-neg_dup_key_identical_value"'),
                    ["duplicate JSON object key: 'witness_id'"], category="duplicate_key")
    add_parse_error("neg_dup_key_unicode_escape",
                    "Keys witness_id and witness\\u005fid decode to the same string and are rejected as duplicates.",
                    raw_fields(name="neg_dup_key_unicode_escape",
                               wid_txt='"p6w02-neg_dup_key_unicode_escape", '
                                       '"witness\\u005fid": "shadow"'),
                    ["duplicate JSON object key: 'witness_id'"], category="duplicate_key")
    add_parse_error("neg_dup_key_nested_unknown_object",
                    "Duplicate key a inside an otherwise-unknown extra object is still rejected.",
                    raw_fields(name="neg_dup_key_nested_unknown_object",
                               extra=', "meta": {"a": 1, "a": 2}'),
                    ["duplicate JSON object key: 'a'"], category="duplicate_key")

    # ------------------------- wrong JSON top-level type ------------------
    for name, data in (("neg_top_level_json_array_empty", b"[]\n"),
                       ("neg_top_level_json_string", b'"discrete_z7"\n'),
                       ("neg_top_level_json_null", b"null\n"),
                       ("neg_top_level_json_number", b"7\n")):
        add_raw(name, "wrong_kind",
                "Valid JSON but not an object: generic dispatcher rejects with schema.kind unrecognized kind None.",
                data, result_kind="unknown", expected_id=None,
                fail=["schema.kind"], details={"schema.kind": "unrecognized kind None"},
                raw_non_object=True)

    # ------------------------- wrong kind ---------------------------------
    for name, kind_val, detail in (
        ("neg_wrong_kind_typo", "discrete_z7_bad", "unrecognized kind 'discrete_z7_bad'"),
        ("neg_wrong_kind_uppercase", "DISCRETE_Z7", "unrecognized kind 'DISCRETE_Z7'"),
        ("neg_wrong_kind_trailing_space", "discrete_z7 ", "unrecognized kind 'discrete_z7 '"),
        ("neg_wrong_kind_integer", 7, "unrecognized kind 7"),
        ("neg_wrong_kind_null", None, "unrecognized kind None"),
    ):
        o = base_obj(name, 1, [[0], [2]])
        o["kind"] = kind_val
        add_dict(name, "wrong_kind",
                 f"kind is {kind_val!r}, not the exact string discrete_z7; generic dispatcher rejects.",
                 o, fail=["schema.kind"], details={"schema.kind": detail},
                 result_kind=kind_val if isinstance(kind_val, str) else "unknown")
    o = base_obj("neg_manifest_kind_override_to_bad", 1, [[0], [2]])
    o["manifest_kind"] = "discrete_z7_bad"
    add_dict("neg_manifest_kind_override_to_bad", "wrong_kind",
             "manifest_kind takes precedence over kind in dispatch; a bad manifest_kind is rejected.",
             o, fail=["schema.kind"],
             details={"schema.kind": "unrecognized kind 'discrete_z7_bad'"},
             result_kind="discrete_z7_bad")

    # ------------------------- empty / degenerate point sets / d ----------
    add_dict("neg_empty_points_claimed_M0", "empty_or_degenerate",
             "Empty points list with claimed_M=0: claimed_M must be >=1 so only schema.claimed_M fails; no conflict found on zero pairs.",
             base_obj("neg_empty_points_claimed_M0", 1, [], claimed=0),
             fail=["schema.claimed_M"], details={"schema.claimed_M": 0},
             method_a="bigint_grid_shifted_union")
    add_dict("neg_empty_points_claimed_M1", "empty_or_degenerate",
             "Empty points list with claimed_M=1: claimed_M_matches fails (1 != 0).",
             base_obj("neg_empty_points_claimed_M1", 1, [], claimed=1),
             fail=["schema.claimed_M_matches"],
             details={"schema.claimed_M_matches": "claimed_M=1 len(points)=0"},
             method_a="bigint_grid_shifted_union")
    add_dict("neg_empty_points_claimed_M5_d3", "empty_or_degenerate",
             "Empty points list in d=3 with claimed_M=5: only claimed_M_matches fails.",
             base_obj("neg_empty_points_claimed_M5_d3", 3, [], claimed=5),
             fail=["schema.claimed_M_matches"],
             details={"schema.claimed_M_matches": "claimed_M=5 len(points)=0"},
             method_a="bigint_grid_shifted_union")
    o = base_obj("neg_points_object_not_list", 1, [[0]], claimed=1)
    o["points"] = {"0": [0]}
    add_dict("neg_points_object_not_list", "empty_or_degenerate",
             "points is a JSON object, not a list; schema.points_integer_range fails; conflict stage skipped.",
             o, fail=["schema.points_integer_range"],
             details={"schema.points_integer_range": ["points must be a list"]})
    o = base_obj("neg_points_null_not_list", 1, [[0]], claimed=1)
    o["points"] = None
    add_dict("neg_points_null_not_list", "empty_or_degenerate",
             "points is null, not a list; schema.points_integer_range fails.",
             o, fail=["schema.points_integer_range"],
             details={"schema.points_integer_range": ["points must be a list"]})
    o = base_obj("neg_point_not_list_string", 2, [[0, 0], "12"])
    add_dict("neg_point_not_list_string", "empty_or_degenerate",
             "Second point is a string instead of a list; structural check fails on point 1.",
             o, fail=["schema.points_integer_range"],
             details={"schema.points_integer_range": ["point 1 is not a list"]})
    o = base_obj("neg_point_not_list_object", 2, [[0, 0], {"x": 1}])
    add_dict("neg_point_not_list_object", "empty_or_degenerate",
             "Second point is an object instead of a list; structural check fails on point 1.",
             o, fail=["schema.points_integer_range"],
             details={"schema.points_integer_range": ["point 1 is not a list"]})
    add_dict("neg_point_length_short", "empty_or_degenerate",
             "Second point has length 1 instead of d=2.",
             base_obj("neg_point_length_short", 2, [[0, 0], [2]]),
             fail=["schema.points_integer_range"],
             details={"schema.points_integer_range": ["point 1 has length 1 != d=2"]})
    add_dict("neg_point_length_long", "empty_or_degenerate",
             "Second point has length 2 instead of d=1.",
             base_obj("neg_point_length_long", 1, [[0], [2, 0]]),
             fail=["schema.points_integer_range"],
             details={"schema.points_integer_range": ["point 1 has length 2 != d=1"]})
    add_dict("neg_point_empty_list", "empty_or_degenerate",
             "A point is the empty list while d=2; length mismatch rejected.",
             base_obj("neg_point_empty_list", 2, [[]], claimed=1),
             fail=["schema.points_integer_range"],
             details={"schema.points_integer_range": ["point 0 has length 0 != d=2"]})
    # d defects: schema.d fails, structural check reports d must be an integer in 1..16.
    d_base = base_obj("neg_d_zero", 0, [[0]], claimed=1)
    add_dict("neg_d_zero", "empty_or_degenerate",
             "d=0 is outside 1..16; schema.d and schema.points_integer_range fail; no conflict stage.",
             d_base, fail=["schema.d", "schema.points_integer_range"],
             details={"schema.d": 0,
                      "schema.points_integer_range": ["d must be an integer in 1..16"]})
    add_dict("neg_d_17", "empty_or_degenerate",
             "d=17 is outside 1..16 even with a length-17 point vector.",
             base_obj("neg_d_17", 17, [[0] * 17], claimed=1),
             fail=["schema.d", "schema.points_integer_range"],
             details={"schema.d": 17,
                      "schema.points_integer_range": ["d must be an integer in 1..16"]})
    add_dict("neg_d_negative", "empty_or_degenerate",
             "d=-1 is outside 1..16.",
             base_obj("neg_d_negative", -1, [[0]], claimed=1),
             fail=["schema.d", "schema.points_integer_range"],
             details={"schema.d": -1,
                      "schema.points_integer_range": ["d must be an integer in 1..16"]})
    add_dict("neg_d_float", "empty_or_degenerate",
             "d=2.0 is a float, not an integer.",
             base_obj("neg_d_float", 2.0, [[0, 0]], claimed=1),
             fail=["schema.d", "schema.points_integer_range"],
             details={"schema.d": 2.0,
                      "schema.points_integer_range": ["d must be an integer in 1..16"]})
    add_dict("neg_d_bool_true", "empty_or_degenerate",
             "d=true is a bool, not an accepted integer.",
             base_obj("neg_d_bool_true", True, [[0]], claimed=1),
             fail=["schema.d", "schema.points_integer_range"],
             details={"schema.d": True,
                      "schema.points_integer_range": ["d must be an integer in 1..16"]})
    add_dict("neg_d_string", "empty_or_degenerate",
             "d=\"2\" is a string, not an integer.",
             base_obj("neg_d_string", "2", [[0, 0]], claimed=1),
             fail=["schema.d", "schema.points_integer_range"],
             details={"schema.d": "2",
                      "schema.points_integer_range": ["d must be an integer in 1..16"]})
    add_dict("neg_d_null", "empty_or_degenerate",
             "d=null; schema.d and structural d check fail.",
             base_obj("neg_d_null", None, [[0]], claimed=1),
             fail=["schema.d", "schema.points_integer_range"],
             details={"schema.d": None,
                      "schema.points_integer_range": ["d must be an integer in 1..16"]})

    # ------------------------------------------------------------------
    # Finalize expectation records
    # ------------------------------------------------------------------
    for spec in specs:
        name = spec["name"]
        raw_parse = spec["raw_parse_error"]
        raw_nonobject = spec["raw_non_object"]
        if "raw_valid_dict_for_prediction" in spec:
            obj = spec["raw_valid_dict_for_prediction"]
            check_names = predict_check_names(obj)
        elif raw_parse or raw_nonobject or spec["obj"] is None:
            check_names = predict_check_names(None, raw_parse_error=raw_parse,
                                              raw_non_object=raw_nonobject)
        else:
            check_names = predict_check_names(spec["obj"])
        fail = spec["fail"]
        unknown_fail = [n for n in fail if n not in check_names]
        if unknown_fail:
            raise SystemExit(f"generator bug: {name}: fail names not in check_names: {unknown_fail}")
        failed_checks = [n for n in check_names if n in set(fail)]
        if failed_checks != fail:
            # fail list must be given in verifier check order
            if set(failed_checks) == set(fail):
                failed_checks = failed_checks
            else:
                raise SystemExit(f"generator bug: {name}: fail order/content mismatch")
            spec["fail"] = failed_checks
        details = {}
        for n in failed_checks:
            if n in spec["details"]:
                details[n] = spec["details"][n]
            elif n in spec["detail_substrings"]:
                continue  # exact detail asserted via substring only (parse errors)
            else:
                raise SystemExit(f"generator bug: {name}: missing expected detail for {n}")
        for n in spec["detail_substrings"]:
            if n not in failed_checks:
                raise SystemExit(f"generator bug: {name}: substring detail for non-failed {n}")
        accepted = spec["category"] == "positive"
        if spec["category"] == "positive" and failed_checks:
            raise SystemExit(f"generator bug: {name}: positive must not fail checks")
        if not accepted and not failed_checks:
            raise SystemExit(f"generator bug: {name}: negative must fail at least one check")
        spec["expect"] = {
            "result_kind": spec["result_kind"],
            "id": spec["expected_id"],
            "accepted": accepted,
            "ok": accepted,
            "status": "verified" if accepted else "rejected",
            "exit_code": 0 if accepted else 1,
            "check_names": check_names,
            "failed_checks": failed_checks,
            "failed_details": details,
            "detail_substrings": spec["detail_substrings"],
            "method_a": spec["method_a"],
        }

    names = [s["name"] for s in specs]
    if len(names) != len(set(names)):
        raise SystemExit("generator bug: duplicate fixture names")
    return specs


def build_batch_fixtures():
    """Multi-witness invocation fixtures (not part of the one-fixture-per-run manifest)."""
    a = base_obj("batch_dup_id_shared", 1, [[0], [2]])
    b = base_obj("batch_dup_id_shared", 2, [[0, 0], [2, 2]])  # same witness_id on purpose
    pos = base_obj("batch_mixed_positive_unique", 1, [[0], [2], [4]])
    neg = base_obj("batch_mixed_negative_unique", 1, [[0], [2], [4]], claimed=9)
    return {
        "dup_id_a.json": dumps_fixture(a),
        "dup_id_b.json": dumps_fixture(b),
        "mixed_positive.json": dumps_fixture(pos),
        "mixed_negative.json": dumps_fixture(neg),
    }


def build_manifest(specs) -> dict:
    fixtures = []
    for spec in specs:
        fixtures.append({
            "name": spec["name"],
            "category": spec["category"],
            "description": spec["description"],
            "file": spec["filename"],
            "bytes": len(spec["data"]),
            "sha256": sha256_bytes(spec["data"]),
            "expect": spec["expect"],
        })
    batches = []
    for fname, data in sorted(build_batch_fixtures().items()):
        batches.append({"file": fname, "bytes": len(data), "sha256": sha256_bytes(data)})
    return {
        "suite": SUITE,
        "generator": "generate_fixtures.py",
        "generator_sha256": sha256_bytes(Path(__file__).resolve().read_bytes()),
        "pinned_verifier": {
            "path": VERIFIER_REL,
            "sha256": PINNED_VERIFIER_SHA256,
        },
        "source": {"pod": "pod6_audit", "agent": "qd-p6-w02"},
        "fixture_count": len(specs),
        "positive_count": sum(1 for s in specs if s["category"] == "positive"),
        "negative_count": sum(1 for s in specs if s["category"] != "positive"),
        "categories": sorted(set(s["category"] for s in specs)),
        "fixtures": fixtures,
        "batch_fixtures": batches,
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true",
                    help="verify existing fixture/manifest bytes match generator; write nothing")
    args = ap.parse_args(argv)

    specs = build_specs()
    manifest = build_manifest(specs)
    manifest_bytes = (json.dumps(manifest, indent=2, ensure_ascii=True) + "\n").encode("utf-8")

    batches = build_batch_fixtures()
    files = {FIXTURES_DIR / f["file"]: s["data"] for f, s in zip(manifest["fixtures"], specs)}
    for fname, data in batches.items():
        files[BATCH_DIR / fname] = data

    if args.check:
        problems = []
        for path, data in sorted(files.items()):
            if not path.is_file():
                problems.append(f"missing {path.relative_to(HERE)}")
            elif path.read_bytes() != data:
                problems.append(f"byte mismatch {path.relative_to(HERE)}")
        if not MANIFEST_PATH.is_file():
            problems.append("missing fixtures_manifest.json")
        elif MANIFEST_PATH.read_bytes() != manifest_bytes:
            problems.append("fixtures_manifest.json differs from generator output")
        # no stale/unexpected fixture files
        for subdir in (FIXTURES_DIR, BATCH_DIR):
            if subdir.is_dir():
                expected = {p.name for p in files if p.parent == subdir}
                for p in sorted(subdir.iterdir()):
                    if p.name not in expected:
                        problems.append(f"unexpected file {p.relative_to(HERE)}")
        if problems:
            for p in problems:
                print("CHECK FAIL:", p, file=sys.stderr)
            return 1
        print(f"CHECK OK: {len(files)} fixture files + manifest match generator "
              f"({len(specs)} single fixtures, {len(batches)} batch files)")
        return 0

    for subdir in (FIXTURES_DIR, BATCH_DIR):
        subdir.mkdir(parents=True, exist_ok=True)
        # remove stale fixture files only (never touches other dirs)
        expected = {p.name for p in files if p.parent == subdir}
        for p in sorted(subdir.iterdir()):
            if p.is_file() and p.name not in expected and p.suffix == ".json":
                p.unlink()
    for path, data in sorted(files.items()):
        if not path.is_file() or path.read_bytes() != data:
            path.write_bytes(data)
    if not MANIFEST_PATH.is_file() or MANIFEST_PATH.read_bytes() != manifest_bytes:
        MANIFEST_PATH.write_bytes(manifest_bytes)
    pos = manifest["positive_count"]
    neg = manifest["negative_count"]
    print(f"WROTE {len(files)} fixture files ({len(specs)} fixtures: {pos} positive, {neg} negative; "
          f"{len(batches)} batch files) + fixtures_manifest.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
