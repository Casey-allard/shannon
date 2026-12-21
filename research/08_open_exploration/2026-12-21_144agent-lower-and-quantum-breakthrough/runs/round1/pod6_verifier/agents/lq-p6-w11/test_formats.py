"""Deterministic strictness tests for discrete Z7^d JSON witnesses (w11)."""

from __future__ import annotations

import copy
import hashlib
import json
import tempfile
from pathlib import Path

from discrete_format import (
    StrictJSONError,
    loads_strict,
    validate_collection,
    validate_discrete_bytes,
    validate_discrete_file,
    validate_discrete_witness,
)

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
RESULTS.mkdir(exist_ok=True)
OUT = RESULTS / "format_tests.json"

SOURCE = {"pod": "pod6_verifier", "agent": "lq-p6-w11", "method": "strict-format-selftest"}


def base():
    return {
        "witness_id": "t-valid-baseline",
        "kind": "discrete_z7",
        "d": 2,
        "claimed_M": 3,
        "points": [[0, 0], [2, 2], [4, 4]],
        "source": dict(SOURCE),
        "notes": "baseline valid fixture",
    }


def raw_of(obj) -> bytes:
    return json.dumps(obj, ensure_ascii=True).encode("utf-8")


def with_changes(obj=None, drop=(), **changes):
    w = copy.deepcopy(base() if obj is None else obj)
    for k in drop:
        w.pop(k, None)
    w.update(changes)
    return w


CASES = []


def add(name, payload, expected_ok, *, required_codes=(), exact_codes=None,
        forbidden_codes=(), second_method="direct_numpy", check=None):
    CASES.append({
        "name": name,
        "payload_kind": "bytes" if isinstance(payload, (bytes, bytearray)) else "object",
        "payload": payload,
        "expected_ok": expected_ok,
        "required_codes": list(required_codes),
        "exact_codes": list(exact_codes) if exact_codes is not None else None,
        "forbidden_codes": list(forbidden_codes),
        "second_method": second_method,
        "check": check,
    })


def expect_conflict_checks(res):
    c = res["checks"]
    return (c.get("method_i_valid") is False and c.get("method_ii_valid") is False
            and res["conflict_free"] is False)


def expect_clean_checks(res):
    c = res["checks"]
    return (c.get("method_i_valid") is True and c.get("method_ii_valid") is True
            and res["conflict_free"] is True)


# ---------------------------------------------------------------------------
# A. Valid controls and boundary values
# ---------------------------------------------------------------------------
add("valid_baseline_object", base(), True,
    check=lambda r: expect_clean_checks(r) and r["witness_id"] == "t-valid-baseline"
    and r["d"] == 2 and r["claimed_M"] == 3 and r["format_ok"] is True)
add("valid_raw_bytes", raw_of(base()) + b"\n", True,
    check=lambda r: expect_clean_checks(r) and len(r["file_sha256"]) == 64 and r["file_bytes"] > 0
    and len(r["canonical_points_sha256"]) == 64)
add("valid_minimal_no_notes", with_changes(drop=("notes",)), True,
    check=lambda r: expect_clean_checks(r) and r["warnings"] == [])
add("valid_extra_fields_warn_only",
    with_changes(extra_top=123, source={**SOURCE, "run": "r1"}), True,
    check=lambda r: expect_clean_checks(r)
    and {w["code"] for w in r["warnings"]} == {"UNKNOWN_FIELD", "UNKNOWN_SOURCE_FIELD"})
add("valid_d1_M3_max", with_changes(witness_id="t-d1", d=1, claimed_M=3,
                                     points=[[0], [2], [4]]), True,
    check=expect_clean_checks)
add("valid_d1_wrap_M3", with_changes(witness_id="t-d1-wrap", d=1, claimed_M=3,
                                      points=[[6], [1], [3]]), True,
    check=expect_clean_checks)
add("valid_d16_M1", with_changes(witness_id="t-d16-m1", d=16, claimed_M=1,
                                  points=[[0] * 16]), True, check=expect_clean_checks)
add("valid_d16_M2", with_changes(witness_id="t-d16-m2", d=16, claimed_M=2,
                                  points=[[0] * 16, [2] + [0] * 15]), True,
    check=expect_clean_checks)
add("valid_distance_exactly_2", with_changes(witness_id="t-dist2", d=2, claimed_M=2,
                                              points=[[0, 0], [2, 1]]), True,
    check=expect_clean_checks)
add("valid_wrap_distance_2", with_changes(witness_id="t-dist2w", d=2, claimed_M=2,
                                           points=[[0, 0], [5, 1]]), True,
    check=expect_clean_checks)
add("valid_wrap_both_coords", with_changes(witness_id="t-wrap-valid", d=2, claimed_M=2,
                                            points=[[6, 6], [1, 1]]), True,
    check=expect_clean_checks)
add("valid_second_method_direct_python", with_changes(witness_id="t-py"), True,
    second_method="direct_python", check=expect_clean_checks)
add("valid_second_method_trie", with_changes(witness_id="t-trie"), True,
    second_method="trie", check=expect_clean_checks)
add("valid_with_bom_is_rejected", b"\xef\xbb\xbf" + raw_of(base()), False,
    exact_codes=["JSON_PARSE_ERROR"])

# ---------------------------------------------------------------------------
# B. JSON typing pitfalls: bool / float / string / null / containers
# ---------------------------------------------------------------------------
add("d_bool_true", with_changes(d=True), False, exact_codes=["D_TYPE"])
add("d_bool_false", with_changes(d=False), False, exact_codes=["D_TYPE"])
add("d_float_2_0", with_changes(d=2.0), False, exact_codes=["D_TYPE"])
add("d_float_2_5", with_changes(d=2.5), False, exact_codes=["D_TYPE"])
add("d_string", with_changes(d="2"), False, exact_codes=["D_TYPE"])
add("d_null", with_changes(d=None), False, exact_codes=["D_TYPE"])
add("d_list", with_changes(d=[2]), False, exact_codes=["D_TYPE"])
add("claimed_M_bool_true_numerically_1", with_changes(witness_id="t-boolM", d=2,
                                                       claimed_M=True, points=[[0, 0]]),
    False, exact_codes=["CLAIMED_M_TYPE"])
add("claimed_M_bool_false", with_changes(claimed_M=False), False,
    exact_codes=["CLAIMED_M_TYPE"])
add("claimed_M_float_3_0", with_changes(claimed_M=3.0), False,
    exact_codes=["CLAIMED_M_TYPE"])
add("claimed_M_string", with_changes(claimed_M="3"), False,
    exact_codes=["CLAIMED_M_TYPE"])
add("claimed_M_null", with_changes(claimed_M=None), False,
    exact_codes=["CLAIMED_M_TYPE"])
add("coord_bool_true", with_changes(witness_id="t-boolc", d=2, claimed_M=3,
                                     points=[[True, 0], [2, 2], [4, 4]]), False,
    exact_codes=["COORD_TYPE"])
add("coord_bool_false", with_changes(witness_id="t-boolc2", d=2, claimed_M=3,
                                      points=[[False, 0], [2, 2], [4, 4]]), False,
    exact_codes=["COORD_TYPE"])
add("coord_float_zero", with_changes(witness_id="t-f0", d=2, claimed_M=3,
                                      points=[[0.0, 0], [2, 2], [4, 4]]), False,
    exact_codes=["COORD_TYPE"])
add("coord_float_one", with_changes(witness_id="t-f1", d=2, claimed_M=3,
                                     points=[[1.0, 0], [2, 2], [4, 4]]), False,
    exact_codes=["COORD_TYPE"])
add("coord_sci_float", with_changes(witness_id="t-fsci", d=2, claimed_M=3,
                                     points=[[1e0, 0], [2, 2], [4, 4]]), False,
    exact_codes=["COORD_TYPE"])
add("coord_string", with_changes(witness_id="t-strc", d=2, claimed_M=3,
                                  points=[[0, "0"], [2, 2], [4, 4]]), False,
    exact_codes=["COORD_TYPE"])
add("coord_null", with_changes(witness_id="t-nullc", d=2, claimed_M=3,
                                points=[[0, None], [2, 2], [4, 4]]), False,
    exact_codes=["COORD_TYPE"])
add("coord_nested_list_unhashable", with_changes(witness_id="t-nest", d=2, claimed_M=3,
                                                  points=[[0, [1]], [2, 2], [4, 4]]), False,
    exact_codes=["COORD_TYPE"])
add("coord_dict_unhashable", with_changes(witness_id="t-dictc", d=2, claimed_M=3,
                                           points=[[0, {"v": 1}], [2, 2], [4, 4]]), False,
    exact_codes=["COORD_TYPE"])
add("point_not_list_int", with_changes(witness_id="t-pint", points=[[0, 0], 3, [4, 4]]),
    False, exact_codes=["POINT_TYPE"])
add("point_not_list_string", with_changes(witness_id="t-pstr", points=[[0, 0], "2,2", [4, 4]]),
    False, exact_codes=["POINT_TYPE"])
add("point_not_list_dict", with_changes(witness_id="t-pdict", points=[[0, 0], {"a": 1}, [4, 4]]),
    False, exact_codes=["POINT_TYPE"])
add("point_not_list_null", with_changes(witness_id="t-pnull", points=[[0, 0], None, [4, 4]]),
    False, exact_codes=["POINT_TYPE"])
add("points_not_list_dict", with_changes(points={"0": [0, 0]}), False,
    exact_codes=["POINTS_TYPE"])
add("points_not_list_string", with_changes(points="[[0,0]]"), False,
    exact_codes=["POINTS_TYPE"])
add("points_not_list_null", with_changes(points=None), False,
    exact_codes=["POINTS_TYPE"])
add("top_level_list", b"[[0,0]]", False, exact_codes=["NOT_OBJECT"])
add("top_level_null", b"null", False, exact_codes=["NOT_OBJECT"])
add("top_level_string", b'"hello"', False, exact_codes=["NOT_OBJECT"])
add("raw_true_coordinate", raw_of(with_changes(witness_id="t-rawbool", d=2, claimed_M=3,
                                                points=[[True, 0], [2, 2], [4, 4]]))
    .replace(b"true", b"true"), False, exact_codes=["COORD_TYPE"])
add("raw_0_0_coordinate", raw_of(with_changes(witness_id="t-rawf0")).replace(
    b"[[0, 0]", b"[[0.0, 0]"), False, exact_codes=["COORD_TYPE"])
add("raw_null_coordinate", raw_of(with_changes(witness_id="t-rawnull")).replace(
    b"[[0, 0]", b"[[0, null]"), False, exact_codes=["COORD_TYPE"])

# ---------------------------------------------------------------------------
# C. Raw JSON strictness: NaN/Infinity, duplicate keys, malformed, huge ints
# ---------------------------------------------------------------------------
add("raw_nan_coordinate", b'{"witness_id":"t-nan","kind":"discrete_z7","d":2,"claimed_M":1,'
    b'"points":[[NaN,0]],"source":{"pod":"p","agent":"a","method":"m"}}', False,
    exact_codes=["JSON_PARSE_ERROR"])
add("raw_infinity_claimed_M",
    b'{"witness_id":"t-inf","kind":"discrete_z7","d":2,"claimed_M":Infinity,'
    b'"points":[[0,0]],"source":{"pod":"p","agent":"a","method":"m"}}', False,
    exact_codes=["JSON_PARSE_ERROR"])
add("raw_neg_infinity_d",
    b'{"witness_id":"t-ninf","kind":"discrete_z7","d":-Infinity,"claimed_M":1,'
    b'"points":[[0,0]],"source":{"pod":"p","agent":"a","method":"m"}}', False,
    exact_codes=["JSON_PARSE_ERROR"])
add("raw_1e400_claimed_M_float_inf", raw_of(with_changes(witness_id="t-1e400")).replace(
    b'"claimed_M": 3', b'"claimed_M": 1e400'), False, exact_codes=["CLAIMED_M_TYPE"])
add("raw_duplicate_json_keys", b'{"witness_id":"t-dupkey","kind":"discrete_z7","d":2,"d":3,'
    b'"claimed_M":1,"points":[[0,0]],"source":{"pod":"p","agent":"a","method":"m"}}', False,
    exact_codes=["JSON_PARSE_ERROR"])
add("raw_truncated", b'{"witness_id":"t-trunc","kind":"discrete_z7"', False,
    exact_codes=["JSON_PARSE_ERROR"])
add("raw_trailing_garbage",
    raw_of(base()) + b" trailing", False, exact_codes=["JSON_PARSE_ERROR"])
add("raw_single_quotes", b"{'witness_id':'x'}", False, exact_codes=["JSON_PARSE_ERROR"])
add("raw_empty_bytes", b"", False, exact_codes=["JSON_PARSE_ERROR"])
add("raw_whitespace_only", b"  \n\t ", False, exact_codes=["JSON_PARSE_ERROR"])
add("raw_invalid_utf8", b'{"witness_id":"\xff"}', False, exact_codes=["UTF8_ERROR"])
add("raw_huge_int_literal_5000_digits",
    b'{"witness_id":"t-biglit","kind":"discrete_z7","d":2,"claimed_M":'
    + b"9" * 5000 +
    b',"points":[[0,0]],"source":{"pod":"p","agent":"a","method":"m"}}', False,
    exact_codes=["JSON_PARSE_ERROR"])
add("coord_huge_int_python", with_changes(witness_id="t-hugec", d=2, claimed_M=3,
                                           points=[[10 ** 100, 0], [2, 2], [4, 4]]), False,
    exact_codes=["COORD_RANGE"])
add("coord_2pow100_negative", with_changes(witness_id="t-hugec2", d=2, claimed_M=3,
                                            points=[[-(2 ** 100), 0], [2, 2], [4, 4]]), False,
    exact_codes=["COORD_RANGE"])
add("d_huge_int", with_changes(d=10 ** 100), False, exact_codes=["D_RANGE"])
add("claimed_M_huge_int", with_changes(claimed_M=10 ** 100), False,
    required_codes=["CLAIMED_M_MISMATCH", "CLAIMED_M_EXCEEDS_UNIVERSE"])
add("witness_id_bool", with_changes(witness_id=True), False,
    exact_codes=["WITNESS_ID_TYPE"])
add("witness_id_int", with_changes(witness_id=7), False,
    exact_codes=["WITNESS_ID_TYPE"])
add("witness_id_null", with_changes(witness_id=None), False,
    exact_codes=["WITNESS_ID_TYPE"])
add("kind_bool", with_changes(kind=True), False, exact_codes=["KIND_TYPE"])
add("kind_int", with_changes(kind=42), False, exact_codes=["KIND_TYPE"])
add("kind_null", with_changes(kind=None), False, exact_codes=["KIND_TYPE"])

# ---------------------------------------------------------------------------
# D. Ranges, canonical coordinates, no modulo reduction, d/m boundaries
# ---------------------------------------------------------------------------
add("d_zero", with_changes(d=0), False, exact_codes=["D_RANGE"])
add("d_17", with_changes(d=17), False, exact_codes=["D_RANGE"])
add("d_negative", with_changes(d=-1), False, exact_codes=["D_RANGE"])
add("coord_minus_1_no_mod", with_changes(witness_id="t-neg1", d=2, claimed_M=1,
                                          points=[[-1, 0]]), False,
    exact_codes=["COORD_RANGE"])
add("coord_7_no_mod", with_changes(witness_id="t-7", d=2, claimed_M=1,
                                    points=[[7, 0]]), False, exact_codes=["COORD_RANGE"])
add("coord_8_no_mod", with_changes(witness_id="t-8", d=2, claimed_M=1,
                                    points=[[8, 0]]), False, exact_codes=["COORD_RANGE"])
add("coord_13_no_mod", with_changes(witness_id="t-13", d=2, claimed_M=1,
                                     points=[[13, 0]]), False, exact_codes=["COORD_RANGE"])
add("coord_minus7_no_mod", with_changes(witness_id="t-n7", d=2, claimed_M=1,
                                         points=[[-7, 0]]), False, exact_codes=["COORD_RANGE"])
add("coord_boundary_0_ok", with_changes(witness_id="t-b0", d=2, claimed_M=2,
                                         points=[[0, 6], [2, 1]]), True,
    check=expect_clean_checks)
add("coord_boundary_6_ok", with_changes(witness_id="t-b6", d=2, claimed_M=2,
                                         points=[[6, 6], [1, 1]]), True,
    check=expect_clean_checks)
add("claimed_M_zero_empty_points", with_changes(witness_id="t-m0", claimed_M=0, points=[]),
    False, required_codes=["CLAIMED_M_RANGE", "POINTS_EMPTY"])
add("claimed_M_zero_nonempty", with_changes(claimed_M=0), False,
    required_codes=["CLAIMED_M_RANGE", "CLAIMED_M_MISMATCH"])
add("claimed_M_negative", with_changes(claimed_M=-1), False,
    exact_codes=["CLAIMED_M_RANGE", "CLAIMED_M_MISMATCH"])
add("claimed_M_mismatch_high", with_changes(claimed_M=4), False,
    exact_codes=["CLAIMED_M_MISMATCH"])
add("claimed_M_mismatch_low", with_changes(claimed_M=2), False,
    exact_codes=["CLAIMED_M_MISMATCH"])
add("points_empty_claimed_1", with_changes(claimed_M=1, points=[]), False,
    required_codes=["POINTS_EMPTY", "CLAIMED_M_MISMATCH"])

# ---------------------------------------------------------------------------
# E. Non-square lists / ragged rows / missing fields
# ---------------------------------------------------------------------------
add("row_short", with_changes(witness_id="t-short", d=2, claimed_M=3,
                               points=[[0, 0], [2], [4, 4]]), False,
    exact_codes=["ROW_ARITY"])
add("row_long", with_changes(witness_id="t-long", d=2, claimed_M=3,
                              points=[[0, 0], [2, 2, 2], [4, 4]]), False,
    exact_codes=["ROW_ARITY"])
add("row_empty_list", with_changes(witness_id="t-emptrow", d=2, claimed_M=3,
                                    points=[[0, 0], [], [4, 4]]), False,
    exact_codes=["ROW_ARITY"])
add("rows_ragged_all", with_changes(witness_id="t-ragged", d=3, claimed_M=3,
                                     points=[[0], [0, 0], [0, 0, 0]]), False,
    exact_codes=["ROW_ARITY", "ROW_ARITY"])
for missing in ("witness_id", "kind", "d", "claimed_M", "points"):
    add("missing_" + missing, with_changes(drop=(missing,)), False,
        required_codes=["MISSING_FIELD"])
add("missing_source", with_changes(drop=("source",)), False,
    exact_codes=["SOURCE_MISSING"])
add("missing_notes_is_ok", with_changes(drop=("notes",)), True, check=expect_clean_checks)

# ---------------------------------------------------------------------------
# F. kind / witness_id / source mandatory provenance
# ---------------------------------------------------------------------------
add("kind_wrong_torus", with_changes(kind="continuous_torus"), False,
    exact_codes=["KIND_INVALID"])
add("kind_wrong_case", with_changes(kind="DISCRETE_Z7"), False,
    exact_codes=["KIND_INVALID"])
add("kind_whitespace", with_changes(kind=" discrete_z7 "), False,
    exact_codes=["KIND_INVALID"])
add("witness_id_empty", with_changes(witness_id=""), False,
    exact_codes=["WITNESS_ID_EMPTY"])
add("witness_id_whitespace_only", with_changes(witness_id="   "), False,
    exact_codes=["WITNESS_ID_EMPTY"])
for bad in (None, [], {}, 3, "x", True):
    if type(bad) is dict:
        add("source_empty_object", with_changes(source={}), False,
            required_codes=["SOURCE_FIELD_MISSING", "SOURCE_FIELD_MISSING", "SOURCE_FIELD_MISSING"])
    else:
        add("source_bad_type_" + type(bad).__name__, with_changes(source=bad), False,
            exact_codes=["SOURCE_TYPE"])
for field in ("pod", "agent", "method"):
    add("source_missing_" + field, with_changes(source={k: v for k, v in SOURCE.items() if k != field}),
        False, exact_codes=["SOURCE_FIELD_MISSING"])
    for label, bad in (("int", 3), ("bool", True), ("null", None), ("list", ["x"])):
        add("source_%s_%s" % (field, label),
            with_changes(source={**SOURCE, field: bad}), False,
            exact_codes=["SOURCE_FIELD_TYPE"])
    add("source_%s_empty" % field, with_changes(source={**SOURCE, field: ""}),
        False, exact_codes=["SOURCE_FIELD_EMPTY"])
    add("source_%s_whitespace" % field, with_changes(source={**SOURCE, field: "  "}),
        False, exact_codes=["SOURCE_FIELD_EMPTY"])
add("notes_null", with_changes(notes=None), False, exact_codes=["NOTES_TYPE"])
add("notes_int", with_changes(notes=3), False, exact_codes=["NOTES_TYPE"])
add("notes_list", with_changes(notes=["x"]), False, exact_codes=["NOTES_TYPE"])
add("notes_bool", with_changes(notes=True), False, exact_codes=["NOTES_TYPE"])

# ---------------------------------------------------------------------------
# G. Duplicates and zero-conflict failures (both methods must catch)
# ---------------------------------------------------------------------------
add("duplicate_exact_pair", with_changes(witness_id="t-dup", d=2, claimed_M=3,
                                          points=[[0, 0], [2, 2], [2, 2]]), False,
    exact_codes=["DUPLICATE_POINT"],
    check=lambda r: r["checks"].get("distinct") is False)
add("duplicate_adjacent_values_not_deduped", with_changes(witness_id="t-dup2", d=2,
                                                           claimed_M=4,
                                                           points=[[0, 0], [2, 2], [4, 4], [2, 2]]),
    False, exact_codes=["DUPLICATE_POINT"])
add("conflict_last_pair_only", with_changes(witness_id="t-lastpair", d=4, claimed_M=3,
                                             points=[[0, 0, 0, 0], [2, 2, 2, 2], [3, 3, 3, 3]]),
    False, exact_codes=["CONFLICT", "CONFLICT"], check=expect_conflict_checks)
add("conflict_single_coord", with_changes(witness_id="t-1coord", d=3, claimed_M=2,
                                           points=[[0, 0, 0], [0, 0, 1]]), False,
    exact_codes=["CONFLICT", "CONFLICT"], check=expect_conflict_checks)
add("conflict_wrap_x", with_changes(witness_id="t-wrapx", d=2, claimed_M=2,
                                     points=[[0, 0], [6, 1]]), False,
    exact_codes=["CONFLICT", "CONFLICT"], check=expect_conflict_checks)
add("conflict_wrap_both", with_changes(witness_id="t-wrapb", d=2, claimed_M=2,
                                        points=[[6, 6], [0, 0]]), False,
    exact_codes=["CONFLICT", "CONFLICT"], check=expect_conflict_checks)
add("conflict_identical_except_wrap", with_changes(witness_id="t-wrapc", d=3, claimed_M=2,
                                                    points=[[6, 6, 0], [0, 0, 1]]), False,
    exact_codes=["CONFLICT", "CONFLICT"], check=expect_conflict_checks)
add("conflict_caught_by_direct_python_second", with_changes(witness_id="t-cpy", d=2,
                                                             claimed_M=2, points=[[0, 0], [1, 1]]),
    False, second_method="direct_python",
    exact_codes=["CONFLICT", "CONFLICT"], check=expect_conflict_checks)
add("conflict_caught_by_trie_second", with_changes(witness_id="t-ctrie", d=2,
                                                    claimed_M=2, points=[[0, 0], [1, 1]]),
    False, second_method="trie", exact_codes=["CONFLICT", "CONFLICT"],
    check=expect_conflict_checks)

# ---------------------------------------------------------------------------
# runner
# ---------------------------------------------------------------------------
def main():
    rows = []
    passed = 0
    failed = 0
    for case in CASES:
        payload = case["payload"]
        if case["payload_kind"] == "bytes":
            res = validate_discrete_bytes(payload, second_method=case["second_method"])
        else:
            res = validate_discrete_witness(payload, second_method=case["second_method"])
        codes = [e["code"] for e in res["errors"]]
        problems = []
        if bool(res["ok"]) != case["expected_ok"]:
            problems.append("ok=%r expected %r" % (res["ok"], case["expected_ok"]))
        for rc in case["required_codes"]:
            if rc not in codes:
                problems.append("missing required code %s in %s" % (rc, codes))
        if case["exact_codes"] is not None and sorted(codes) != sorted(case["exact_codes"]):
            problems.append("codes=%s expected exactly %s" % (codes, case["exact_codes"]))
        for fc in case["forbidden_codes"]:
            if fc in codes:
                problems.append("forbidden code %s present" % fc)
        if case["check"] is not None:
            try:
                if not case["check"](res):
                    problems.append("custom check failed")
            except Exception as exc:  # noqa: BLE001
                problems.append("custom check raised %s: %s" % (type(exc).__name__, exc))
        good = not problems
        passed += int(good)
        failed += int(not good)
        rows.append({
            "name": case["name"],
            "pass": good,
            "expected_ok": case["expected_ok"],
            "actual_ok": bool(res["ok"]),
            "format_ok": bool(res["format_ok"]),
            "conflict_free": res["conflict_free"],
            "error_codes": codes,
            "errors": res["errors"] if not good or not res["ok"] else [],
            "warnings": res["warnings"],
            "method_i_valid": res["checks"].get("method_i_valid"),
            "method_ii_valid": res["checks"].get("method_ii_valid"),
            "problems": problems,
        })
        status = "PASS" if good else "FAIL"
        print("%s  %-48s ok=%-5s codes=%s%s"
              % (status, case["name"], res["ok"], codes,
                 ("  " + "; ".join(problems)) if problems else ""))

    # collection-level unique witness_id test
    collection_result = {}
    try:
        with tempfile.TemporaryDirectory(prefix="lq_p6_w11_") as td:
            dpath = Path(td)
            w1 = with_changes(witness_id="same-id", extra_top=1)
            w2 = with_changes(witness_id="same-id", d=1, claimed_M=3, points=[[0], [2], [4]])
            w3 = with_changes(witness_id="other-id", d=1, claimed_M=3, points=[[6], [1], [3]])
            p1, p2, p3 = dpath / "a.json", dpath / "b.json", dpath / "c.json"
            p1.write_text(json.dumps(w1), encoding="utf-8")
            p2.write_text(json.dumps(w2), encoding="utf-8")
            p3.write_text(json.dumps(w3), encoding="utf-8")
            results, dup = validate_collection([p1, p2, p3])
            col_ok = (
                set(dup) == {"same-id"}
                and results[0]["ok"] is False and results[1]["ok"] is False
                and results[2]["ok"] is True
                and "DUPLICATE_WITNESS_ID" in [e["code"] for e in results[0]["errors"]]
                and "DUPLICATE_WITNESS_ID" in [e["code"] for e in results[1]["errors"]]
                and "DUPLICATE_WITNESS_ID" not in [e["code"] for e in results[2]["errors"]]
            )
            collection_result = {
                "pass": col_ok,
                "duplicate_ids": {k: len(v) for k, v in dup.items()},
                "oks": [r["ok"] for r in results],
                "error_codes": [[e["code"] for e in r["errors"]] for r in results],
            }
            passed += int(col_ok)
            failed += int(not col_ok)
            print("%s  %-48s dup=%s oks=%s"
                  % ("PASS" if col_ok else "FAIL", "collection_unique_witness_id",
                     list(dup), [r["ok"] for r in results]))
    except Exception as exc:  # noqa: BLE001
        failed += 1
        collection_result = {"pass": False, "exception": "%s: %s" % (type(exc).__name__, exc)}
        print("FAIL  collection_unique_witness_id raised", collection_result)

    # file validation smoke (read-only seed, canonical valid bytes via tmp file)
    seed_path = HERE.parents[4] / "seeds" / "d4_M108.txt"
    file_result = {"seed_available": seed_path.exists()}
    try:
        if seed_path.exists():
            pts = []
            with open(seed_path, encoding="utf-8") as fh:
                for line in fh:
                    s = line.strip()
                    if not s or s.startswith("#"):
                        continue
                    pts.append([int(x) for x in s.split()])
            obj = {
                "witness_id": "seed-d4-M108",
                "kind": "discrete_z7",
                "d": 4,
                "claimed_M": len(pts),
                "points": pts,
                "source": {"pod": "seed", "agent": "campaign", "method": "materialized_record"},
                "notes": "read-only seed smoke test",
            }
            with tempfile.TemporaryDirectory(prefix="lq_p6_w11_file_") as td:
                pp = Path(td) / "seed_d4.json"
                pp.write_text(json.dumps(obj), encoding="utf-8")
                r = validate_discrete_file(pp)
            file_ok = bool(r["ok"] and r["conflict_free"] and r["claimed_M"] == 108
                           and len(r["file_sha256"]) == 64)
            file_result.update({"pass": file_ok, "ok": r["ok"],
                                "error_codes": [e["code"] for e in r["errors"]],
                                "file_sha256": r.get("file_sha256")})
            passed += int(file_ok)
            failed += int(not file_ok)
            print("%s  %-48s ok=%s M=%s" % ("PASS" if file_ok else "FAIL",
                                            "seed_d4_file_validation", r["ok"], r.get("claimed_M")))
    except Exception as exc:  # noqa: BLE001
        failed += 1
        file_result.update({"pass": False, "exception": "%s: %s" % (type(exc).__name__, exc)})
        print("FAIL  seed_d4_file_validation raised", file_result)

    summary = {
        "agent": "lq-p6-w11",
        "suite": "discrete_format_strictness",
        "cases_total": len(CASES),
        "passed": passed,
        "failed": failed,
        "collection_unique_witness_id": collection_result,
        "seed_d4_file_validation": file_result,
        "rows": rows,
    }
    OUT.write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print("\nTOTAL passed=%d failed=%d (format cases=%d) -> %s"
          % (passed, failed, len(CASES), OUT))
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
