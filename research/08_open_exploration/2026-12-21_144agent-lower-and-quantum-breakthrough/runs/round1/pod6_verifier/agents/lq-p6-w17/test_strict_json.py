"""Deterministic stdlib-only self-tests for strict_json.py (task w17).

Run with exactly:

    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
        /opt/homebrew/opt/python@3.15/bin/python3 -B -W error test_strict_json.py

Optional: ``--summary-out PATH`` writes a canonical JSON summary.

Only stdlib is imported (unittest, tempfile, pathlib, ast, json, math,
fractions).  All filesystem fixtures live in a temporary directory and are
removed automatically.
"""

from __future__ import annotations

import ast
import json
import math
import os
import sys
import tempfile
import unittest
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

import strict_json as sj


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


def valid_discrete() -> dict:
    return {
        "witness_id": "selftest-discrete-d5-M2",
        "kind": "discrete_z7",
        "d": 5,
        "claimed_M": 2,
        "points": [[0, 0, 0, 0, 0], [1, 2, 3, 4, 5]],
        "source": {
            "pod": "pod6_verifier",
            "agent": "lq-p6-w17",
            "method": "selftest fixture",
        },
        "notes": "structural fixture only; not a record candidate",
    }


def valid_torus() -> dict:
    return {
        "witness_id": "selftest-torus-d5-M2",
        "kind": "continuous_torus",
        "d": 5,
        "claimed_M": 2,
        "points": [
            ["0", "1/7", "2/7", "3/7", "4/7"],
            ["1/2", "9/14", 0, "1/3", "5/7"],
        ],
        "source": {
            "pod": "pod6_verifier",
            "agent": "lq-p6-w17",
            "method": "selftest fixture",
        },
    }


def issue_paths(exc: sj.SchemaValidationError) -> list[str]:
    return [issue.path for issue in exc.issues]


def issue_messages(exc: sj.SchemaValidationError) -> list[str]:
    return [issue.message for issue in exc.issues]


# ---------------------------------------------------------------------------
# 1. Strict UTF-8
# ---------------------------------------------------------------------------


class TestStrictUTF8(unittest.TestCase):
    def test_valid_utf8_bytes_and_escapes(self) -> None:
        raw = '{"x": "héllo 😀", "esc": "\\u00e9\\ud83d\\ude00"}'.encode("utf-8")
        obj = sj.loads_strict(raw)
        self.assertEqual(obj["x"], "héllo 😀")
        self.assertEqual(obj["esc"], "é😀")

    def test_invalid_utf8_byte_sequences_rejected(self) -> None:
        bad = [
            b'{"x":"\xff"}',          # invalid lead byte
            b'{"x":"\xc3"}',          # truncated 2-byte sequence
            b'{"x":"\xc0\xaf"}',      # overlong encoding of '/'
            b'{"x":"\xed\xa0\x80"}',  # CESU-8 encoding of a surrogate
            b'{"x":"\xf0\x9f\x98"}',  # truncated 4-byte sequence
            b'{"x":"\x80"}',          # lone continuation byte
            "{}".encode("utf-16"),    # UTF-16 (BOM ff fe)
            "{}".encode("utf-32"),    # UTF-32
        ]
        for data in bad:
            with self.subTest(data=data):
                with self.assertRaises(sj.InvalidUTF8Error) as ctx:
                    sj.loads_strict(data)
                self.assertEqual(ctx.exception.code, "INVALID_UTF8")
                self.assertIsInstance(ctx.exception, sj.StrictJSONError)

    def test_bom_rejected_bytes_and_str(self) -> None:
        for data in (b"\xef\xbb\xbf{}", "\ufeff{}"):
            with self.subTest(data=data):
                with self.assertRaises(sj.InvalidUTF8Error) as ctx:
                    sj.loads_strict(data)
                self.assertEqual(ctx.exception.code, "UTF8_BOM")

    def test_str_with_lone_surrogate_rejected_before_parse(self) -> None:
        with self.assertRaises(sj.InvalidUTF8Error) as ctx:
            sj.loads_strict('"\ud800"')
        self.assertEqual(ctx.exception.code, "INVALID_UTF8")

    def test_escaped_lone_surrogate_in_value_and_key_rejected(self) -> None:
        for data in (b'"\\ud800"', b'{"\\ud800": 1}', b'{"x": "a\\udc00b"}'):
            with self.subTest(data=data):
                with self.assertRaises(sj.InvalidStringError) as ctx:
                    sj.loads_strict(data)
                self.assertEqual(ctx.exception.code, "INVALID_UNICODE")

    def test_valid_surrogate_pair_accepted(self) -> None:
        self.assertEqual(sj.loads_strict(b'"\\ud83d\\ude00"'), "😀")

    def test_decode_strict_utf8_rejects_non_text_types(self) -> None:
        with self.assertRaises(TypeError):
            sj.decode_strict_utf8(123)  # type: ignore[arg-type]
        self.assertEqual(sj.decode_strict_utf8(memoryview(b"{}")), "{}")
        self.assertEqual(sj.decode_strict_utf8(bytearray(b"{}")), "{}")


# ---------------------------------------------------------------------------
# 2. Syntax, NaN/Infinity, overflow, reject_floats
# ---------------------------------------------------------------------------


class TestStrictNumbersAndSyntax(unittest.TestCase):
    def test_valid_document_matches_stdlib(self) -> None:
        text = (
            '{"b":[1,-2,3.5,true,false,null],"a":{"k":"v","u":"\\u00e9"},'
            '"empty":{},"arr":[]}'
        )
        self.assertEqual(sj.loads_strict(text), json.loads(text))

    def test_syntax_errors_carry_line_and_column(self) -> None:
        for text in ('{"a":1,}', "[1,2,]", "{'a':1}", '{"a":1} extra', "// c\n{}", ""):
            with self.subTest(text=text):
                with self.assertRaises(sj.JSONSyntaxError) as ctx:
                    sj.loads_strict(text)
                self.assertEqual(ctx.exception.code, "INVALID_JSON")
                self.assertIsInstance(ctx.exception.line, int)
                self.assertIsInstance(ctx.exception.column, int)

    def test_nan_infinity_tokens_rejected(self) -> None:
        for token in ("NaN", "Infinity", "-Infinity"):
            for text in (token, f"[{token}]", f'{{"x": {token}}}', f'{{"x": [1, {token}]}}'):
                with self.subTest(text=text):
                    with self.assertRaises(sj.NonFiniteNumberError) as ctx:
                        sj.loads_strict(text)
                    self.assertEqual(ctx.exception.code, "NONFINITE_NUMBER")

    def test_tokens_inside_strings_are_fine(self) -> None:
        obj = sj.loads_strict('{"a": "NaN", "b": "Infinity", "c": "-Infinity"}')
        self.assertEqual(obj, {"a": "NaN", "b": "Infinity", "c": "-Infinity"})

    def test_float64_overflow_literals_rejected(self) -> None:
        for text in ("1e400", "-1e400", "1e309", "[1e999]", '{"x": 1e400}', "-1e400"):
            with self.subTest(text=text):
                with self.assertRaises(sj.NonFiniteNumberError) as ctx:
                    sj.loads_strict(text)
                self.assertEqual(ctx.exception.code, "NONFINITE_NUMBER")

    def test_finite_extremes_and_underflow_accepted(self) -> None:
        self.assertEqual(sj.loads_strict("1e-400"), 0.0)
        self.assertEqual(sj.loads_strict("1.5"), 1.5)
        self.assertEqual(sj.loads_strict("1e308"), 1e308)
        self.assertEqual(sj.loads_strict("1e-323"), 1e-323)

    def test_reject_floats_mode(self) -> None:
        for text in ("1.0", "1e3", "-0.0", "[1, 2.5]", '{"x": 1e-3}'):
            with self.subTest(text=text):
                with self.assertRaises(sj.FloatNotAllowedError) as ctx:
                    sj.loads_strict(text, reject_floats=True)
                self.assertEqual(ctx.exception.code, "FLOAT_NOT_ALLOWED")
        self.assertEqual(sj.loads_strict('{"x": [0, -7, "1/2"]}', reject_floats=True),
                         {"x": [0, -7, "1/2"]})

    def test_excessive_nesting_reported_not_crash(self) -> None:
        text = "[" * 200000 + "0" + "]" * 200000
        with self.assertRaises(sj.StrictJSONError) as ctx:
            sj.loads_strict(text)
        self.assertEqual(ctx.exception.code, "NESTING_TOO_DEEP")

    def test_large_integers(self) -> None:
        big = "9" * 100
        self.assertEqual(sj.loads_strict(big), int(big))  # exact arbitrary precision
        # Python 3.15 default int-conversion digit limit is an interpreter limit,
        # not an arbitrary verifier limit; surface it as a clear error code.
        with self.assertRaises(sj.StrictJSONError) as ctx:
            sj.loads_strict("9" * 5000)
        self.assertEqual(ctx.exception.code, "NUMBER_LITERAL_REJECTED")

    def test_assert_finite_numbers_walker(self) -> None:
        sj.assert_finite_numbers({"a": [1, 2.5, {"b": None}], "c": "x"})
        for bad in (math.nan, math.inf, -math.inf, [1, [math.nan]], {"a": {"b": math.inf}}):
            with self.subTest(bad=bad):
                with self.assertRaises(sj.NonFiniteNumberError) as ctx:
                    sj.assert_finite_numbers(bad)
                self.assertEqual(ctx.exception.code, "NONFINITE_NUMBER")


# ---------------------------------------------------------------------------
# 3. Duplicate keys
# ---------------------------------------------------------------------------


class TestDuplicateKeys(unittest.TestCase):
    def test_duplicate_keys_rejected_everywhere(self) -> None:
        docs = [
            '{"a": 1, "a": 2}',
            '{"x": {"a": 1, "a": 2}}',
            '[{"a": 1}, {"a": 2, "a": 3}]',
            '{"a": {"b": 1}, "a": {"b": 2}}',
            '{"a": 1, "a": 1}',
        ]
        for text in docs:
            with self.subTest(text=text):
                with self.assertRaises(sj.DuplicateKeyError) as ctx:
                    sj.loads_strict(text)
                self.assertEqual(ctx.exception.code, "DUPLICATE_KEY")
                self.assertEqual(ctx.exception.key, "a")

    def test_escaped_equivalent_keys_are_duplicates(self) -> None:
        text = '{"a": 1, "\\u0061": 2}'
        with self.assertRaises(sj.DuplicateKeyError) as ctx:
            sj.loads_strict(text)
        self.assertEqual(ctx.exception.key, "a")

    def test_same_key_in_separate_objects_is_allowed(self) -> None:
        self.assertEqual(sj.loads_strict('[{"a":1},{"a":2}]'), [{"a": 1}, {"a": 2}])

    def test_opt_out_keeps_last_value(self) -> None:
        self.assertEqual(sj.loads_strict('{"a": 1, "a": 2}', reject_duplicate_keys=False),
                         {"a": 2})


# ---------------------------------------------------------------------------
# 4. Exact rational coordinate parsing
# ---------------------------------------------------------------------------


class TestRationalParsing(unittest.TestCase):
    def test_accepted_integers_and_strings(self) -> None:
        cases = {
            0: Fraction(0),
            7: Fraction(7),
            -3: Fraction(-3),
            10**30: Fraction(10**30),
            "0": Fraction(0),
            "5": Fraction(5),
            "+5": Fraction(5),
            "-3": Fraction(-3),
            "1/2": Fraction(1, 2),
            "6/4": Fraction(3, 2),
            "-3/4": Fraction(-3, 4),
            "0/5": Fraction(0),
            "123456789012345678901234567890/7": Fraction(123456789012345678901234567890, 7),
            "007/010": Fraction(7, 10),
        }
        for raw, expected in cases.items():
            with self.subTest(raw=raw):
                got = sj.parse_rational(raw)
                self.assertIsInstance(got, Fraction)
                self.assertEqual(got, expected)

    def test_rejected_malformed_strings(self) -> None:
        bad = [
            "", " ", "1/2 ", " 1/2", "1 / 2", "1.5", "0.5", "1e3", "1E3",
            "1_000", "1/-2", "1/+2", "1/2/3", "abc", "½", "nan", "inf",
            "Infinity", "NaN", "1/", "/2", "1//2", "0x10", "--1", "1/0", "0/0",
        ]
        for raw in bad:
            with self.subTest(raw=raw):
                with self.assertRaises(sj.InvalidRationalError) as ctx:
                    sj.parse_rational(raw)
                self.assertEqual(ctx.exception.code, "INVALID_RATIONAL")

    def test_floats_rejected_with_distinct_nonfinite_code(self) -> None:
        for raw in (0.5, -0.0, 1e300):
            with self.subTest(raw=raw):
                with self.assertRaises(sj.FloatNotAllowedError) as ctx:
                    sj.parse_rational(raw)
                self.assertEqual(ctx.exception.code, "FLOAT_NOT_ALLOWED")
        for raw in (math.nan, math.inf, -math.inf):
            with self.subTest(raw=raw):
                with self.assertRaises(sj.NonFiniteNumberError) as ctx:
                    sj.parse_rational(raw)
                self.assertEqual(ctx.exception.code, "NONFINITE_NUMBER")

    def test_non_number_types_rejected(self) -> None:
        for raw in (True, False, None, [1], {"p": 1}, Fraction(1, 2), Decimal("1.5")):
            with self.subTest(raw=raw):
                with self.assertRaises(sj.InvalidRationalError) as ctx:
                    sj.parse_rational(raw)
                self.assertEqual(ctx.exception.code, "INVALID_RATIONAL")


# ---------------------------------------------------------------------------
# 5. Safe declarative schema helper
# ---------------------------------------------------------------------------


class TestSchemaHelpers(unittest.TestCase):
    def test_any_none_bool(self) -> None:
        for value in (None, 1, "x", [], {}):
            self.assertEqual(sj.ANY.check(value), [])
        self.assertEqual(sj.NULL.check(None), [])
        self.assertEqual(issue_paths(sj.SchemaValidationError(sj.NULL.check(0))), ["$"])
        self.assertEqual(sj.BoolSchema().check(True), [])
        self.assertEqual(sj.BoolSchema().check(False), [])
        for bad in (0, 1, "true", None):
            self.assertEqual(len(sj.BoolSchema().check(bad)), 1)

    def test_int_schema_is_bool_and_float_proof(self) -> None:
        schema = sj.IntSchema(0, 6)
        for good in (0, 6, 3):
            self.assertEqual(schema.check(good), [])
        for bad in (True, False, 1.0, "1", None, -1, 7):
            with self.subTest(bad=bad):
                self.assertEqual(len(schema.check(bad)), 1)
        self.assertEqual(sj.IntSchema().check(10**100), [])
        with self.assertRaises(TypeError):
            sj.IntSchema(minimum=True)  # type: ignore[arg-type]
        with self.assertRaises(TypeError):
            sj.IntSchema(maximum=1.0)  # type: ignore[arg-type]
        with self.assertRaises(ValueError):
            sj.IntSchema(minimum=5, maximum=4)

    def test_number_and_float_schemas_reject_nonfinite(self) -> None:
        number = sj.NumberSchema(0, 2)
        for good in (0, 1, 2, 1.5, 0.0):
            self.assertEqual(number.check(good), [])
        for bad in (True, -0.5, 2.5, "1", math.nan, math.inf, -math.inf):
            with self.subTest(bad=bad):
                issues = number.check(bad)
                self.assertEqual(len(issues), 1)
        for bad in (math.nan, math.inf, -math.inf, True, 1):
            with self.subTest(bad=bad):
                self.assertEqual(len(sj.FloatSchema().check(bad)), 1)
        self.assertEqual(sj.FloatSchema().check(1.5), [])
        with self.assertRaises(TypeError):
            sj.NumberSchema(minimum=math.nan)
        with self.assertRaises(TypeError):
            sj.FloatSchema(maximum=True)  # type: ignore[arg-type]

    def test_string_schema(self) -> None:
        schema = sj.StrSchema(min_length=1, max_length=3, regex="[a-z0-9]+")
        for good in ("a", "ab", "a1z", "123"):
            self.assertEqual(schema.check(good), [])
        for bad in ("", "abcd", "A", "a-b", "a\n", 1, None, "a\ud800"):
            with self.subTest(bad=bad):
                self.assertGreaterEqual(len(schema.check(bad)), 1)
        self.assertEqual(sj.StrSchema().check("anything\n\u00e9"), [])
        with self.assertRaises(ValueError):
            sj.StrSchema(min_length=-1)
        with self.assertRaises(ValueError):
            sj.StrSchema(min_length=3, max_length=2)

    def test_const_and_enum_are_type_sensitive(self) -> None:
        self.assertEqual(sj.ConstSchema(1).check(1), [])
        for bad in (True, 1.0, "1", 2):
            self.assertEqual(len(sj.ConstSchema(1).check(bad)), 1)
        self.assertEqual(sj.ConstSchema(True).check(True), [])
        self.assertEqual(len(sj.ConstSchema(True).check(1)), 1)
        enum = sj.EnumSchema(["a", "b", None, 3])
        for good in ("a", "b", None, 3):
            self.assertEqual(enum.check(good), [])
        for bad in ("c", True, 3.0, [3]):
            self.assertEqual(len(enum.check(bad)), 1)
        with self.assertRaises(ValueError):
            sj.EnumSchema([])

    def test_list_schema_paths_and_bounds(self) -> None:
        schema = sj.ListSchema(sj.IntSchema(0, 6), min_items=1, max_items=4)
        self.assertEqual(schema.check([0, 6, 3]), [])
        issues = schema.check([0, 7, True, "x"])
        self.assertEqual([i.path for i in issues], ["$[1]", "$[2]", "$[3]"])
        self.assertEqual([i.path for i in schema.check([])], ["$"])
        self.assertEqual([i.path for i in schema.check([1, 2, 3, 4, 5])], ["$"])
        self.assertEqual([i.path for i in schema.check("not-a-list")], ["$"])
        with self.assertRaises(ValueError):
            sj.ListSchema(min_items=-1)
        with self.assertRaises(ValueError):
            sj.ListSchema(min_items=3, max_items=2)

    def test_object_schema_required_optional_additional(self) -> None:
        schema = sj.ObjectSchema(
            {"id": sj.StrSchema(min_length=1), "d": sj.IntSchema(1, 16), "notes": sj.StrSchema()},
            optional=("notes",),
        )
        self.assertEqual(schema.check({"id": "x", "d": 5}), [])
        self.assertEqual(schema.check({"id": "x", "d": 5, "notes": "ok"}), [])
        issues = schema.check({})
        self.assertEqual([i.path for i in issues], ["$.id", "$.d"])
        self.assertIn("missing required field", issues[0].message)
        issues = schema.check({"id": "x", "d": 5, "extra": 1})
        self.assertEqual([i.path for i in issues], ["$.extra"])
        self.assertIn("unknown field", issues[0].message)
        issues = schema.check({"id": 3, "d": True, "notes": None})
        self.assertEqual([i.path for i in issues], ["$.id", "$.d", "$.notes"])
        self.assertEqual(len(schema.check([1, 2])), 1)

    def test_object_schema_optional_and_additional_relaxations(self) -> None:
        open_schema = sj.ObjectSchema({"a": sj.IntSchema()}, optional=("a",), additional=True)
        self.assertEqual(open_schema.check({}), [])
        self.assertEqual(open_schema.check({"extra": "kept"}), [])
        self.assertEqual(open_schema.check({"a": "bad", "extra": 1})[0].path, "$.a")
        with self.assertRaises(ValueError):
            sj.ObjectSchema({"a": sj.IntSchema()}, optional=("missing",))

    def test_object_schema_odd_key_paths_and_non_string_keys(self) -> None:
        schema = sj.ObjectSchema({"a-b": sj.IntSchema()})
        self.assertEqual([i.path for i in schema.check({})], ["$['a-b']"])
        self.assertEqual([i.path for i in schema.check({"a-b": "x"})], ["$['a-b']"])
        issues = schema.check({"a-b": 1, 5: "bad"})
        self.assertEqual(len(issues), 1)
        self.assertIn("not a string", issues[0].message)
        # non-string keys are rejected even when additional=True
        open_schema = sj.ObjectSchema({"a": sj.IntSchema()}, optional=("a",), additional=True)
        issues = open_schema.check({1: "bad", "a": 1})
        self.assertEqual(len(issues), 1)
        self.assertIn("not a string", issues[0].message)

    def test_predicate_schema(self) -> None:
        even = sj.PredicateSchema(lambda v: isinstance(v, int) and v % 2 == 0, "expected even int")
        self.assertEqual(even.check(4), [])
        self.assertEqual([i.message for i in even.check(3)], ["expected even int"])
        def boom(_: object) -> bool:
            raise RuntimeError("predicate exploded")
        issues = sj.PredicateSchema(boom, "never").check(0)
        self.assertEqual(len(issues), 1)
        self.assertIn("predicate raised RuntimeError", issues[0].message)

    def test_validate_value_aggregates_all_issues(self) -> None:
        schema = sj.ObjectSchema({"a": sj.IntSchema(), "b": sj.StrSchema(min_length=1)})
        with self.assertRaises(sj.SchemaValidationError) as ctx:
            sj.validate_value(schema, {"a": True, "b": ""})
        self.assertEqual(set(issue_paths(ctx.exception)), {"$.a", "$.b"})
        self.assertEqual(ctx.exception.code, "SCHEMA_INVALID")
        self.assertIn("schema validation failed", str(ctx.exception))
        with self.assertRaises(ValueError):
            sj.SchemaValidationError([])
        # __call__ convenience
        with self.assertRaises(sj.SchemaValidationError):
            sj.IntSchema(0, 1)(2)


# ---------------------------------------------------------------------------
# 6. Witness envelope validators
# ---------------------------------------------------------------------------


class TestWitnessSchemas(unittest.TestCase):
    def test_valid_discrete_and_torus_pass(self) -> None:
        sj.validate_discrete_witness(valid_discrete())
        sj.validate_torus_witness(valid_torus())
        sj.validate_witness(valid_discrete())
        sj.validate_witness(valid_torus())
        sj.validate_discrete_witness(valid_discrete(), allow_extra_keys=False)
        sj.validate_torus_witness(valid_torus(), allow_extra_keys=False)

    def test_extra_keys_policy(self) -> None:
        w = valid_discrete()
        w["extra_top"] = {"anything": [1, 2]}
        w["source"]["timestamp"] = "2026-12-21"
        sj.validate_witness(w)  # allowed by default
        with self.assertRaises(sj.SchemaValidationError) as ctx:
            sj.validate_discrete_witness(w, allow_extra_keys=False)
        paths = issue_paths(ctx.exception)
        self.assertIn("$.extra_top", paths)
        self.assertIn("$.source.timestamp", paths)

    def test_notes_is_optional_but_must_be_string(self) -> None:
        w = valid_discrete()
        del w["notes"]
        sj.validate_discrete_witness(w)
        w["notes"] = None
        with self.assertRaises(sj.SchemaValidationError) as ctx:
            sj.validate_discrete_witness(w)
        self.assertEqual(issue_paths(ctx.exception), ["$.notes"])

    def test_missing_required_fields_reported(self) -> None:
        for field in ("witness_id", "kind", "d", "claimed_M", "points", "source"):
            with self.subTest(field=field):
                w = valid_discrete()
                del w[field]
                with self.assertRaises(sj.SchemaValidationError) as ctx:
                    sj.validate_discrete_witness(w)
                self.assertIn("missing required field", issue_messages(ctx.exception)[0])
        w = valid_discrete()
        del w["source"]["agent"]
        with self.assertRaises(sj.SchemaValidationError) as ctx:
            sj.validate_discrete_witness(w)
        self.assertEqual(issue_paths(ctx.exception), ["$.source.agent"])

    def test_kind_dispatch_and_wrong_kind(self) -> None:
        w = valid_discrete()
        w["kind"] = "unknown_kind"
        with self.assertRaises(sj.SchemaValidationError) as ctx:
            sj.validate_witness(w)
        self.assertEqual(issue_paths(ctx.exception), ["$.kind"])
        with self.assertRaises(sj.SchemaValidationError):
            sj.validate_witness([])
        with self.assertRaises(sj.SchemaValidationError):
            sj.validate_torus_witness(valid_discrete())
        with self.assertRaises(ValueError):
            sj.load_witness_file("ignored.json", kind="bogus")

    def test_d_and_claimed_M_types_ranges(self) -> None:
        for bad_d in (0, 17, True, "5", 5.0, None):
            with self.subTest(d=bad_d):
                w = valid_discrete()
                w["d"] = bad_d
                with self.assertRaises(sj.SchemaValidationError) as ctx:
                    sj.validate_discrete_witness(w)
                self.assertIn("$.d", issue_paths(ctx.exception))
        for bad_m in (0, -1, True, "2", 2.0):
            with self.subTest(claimed_M=bad_m):
                w = valid_discrete()
                w["claimed_M"] = bad_m
                with self.assertRaises(sj.SchemaValidationError) as ctx:
                    sj.validate_discrete_witness(w)
                self.assertIn("$.claimed_M", issue_paths(ctx.exception))

    def test_claimed_M_must_equal_len_points(self) -> None:
        w = valid_discrete()
        w["claimed_M"] = 3
        with self.assertRaises(sj.SchemaValidationError) as ctx:
            sj.validate_discrete_witness(w)
        self.assertEqual(issue_paths(ctx.exception), ["$.claimed_M"])
        self.assertIn("does not match len(points)=2", issue_messages(ctx.exception)[0])
        w = valid_torus()
        w["points"].append(list(w["points"][0]))
        with self.assertRaises(sj.SchemaValidationError) as ctx:
            sj.validate_torus_witness(w)
        self.assertEqual(issue_paths(ctx.exception), ["$.claimed_M"])

    def test_discrete_coordinate_rules(self) -> None:
        for bad, needle in (
            (7, "outside"),
            (-1, "outside"),
            (True, "expected integer"),
            ("1", "expected integer"),
            (1.0, "floating-point coordinate"),
            (math.nan, "non-finite"),
            (math.inf, "non-finite"),
            (None, "expected integer"),
        ):
            with self.subTest(bad=bad):
                w = valid_discrete()
                w["points"][1][3] = bad
                with self.assertRaises(sj.SchemaValidationError) as ctx:
                    sj.validate_discrete_witness(w)
                self.assertEqual(issue_paths(ctx.exception), ["$.points[1][3]"])
                self.assertIn(needle, issue_messages(ctx.exception)[0])

    def test_discrete_point_shape_and_points_type(self) -> None:
        w = valid_discrete()
        w["points"][0] = [0, 0, 0]
        with self.assertRaises(sj.SchemaValidationError) as ctx:
            sj.validate_discrete_witness(w)
        self.assertEqual(issue_paths(ctx.exception), ["$.points[0]"])
        self.assertIn("expected vector of length d=5", issue_messages(ctx.exception)[0])
        w = valid_discrete()
        w["points"][1] = "not-a-point"
        with self.assertRaises(sj.SchemaValidationError) as ctx:
            sj.validate_discrete_witness(w)
        self.assertEqual(issue_paths(ctx.exception), ["$.points[1]"])
        w = valid_discrete()
        w["points"] = {"0": [0, 0, 0, 0, 0]}
        with self.assertRaises(sj.SchemaValidationError) as ctx:
            sj.validate_discrete_witness(w)
        self.assertEqual(issue_paths(ctx.exception), ["$.points"])

    def test_torus_coordinate_rules(self) -> None:
        sj.validate_torus_witness(valid_torus())
        w = valid_torus()
        w["points"][0][0] = "3499/1000"  # < 7/2
        w["points"][0][1] = "3"           # integer string accepted
        w["points"][0][2] = 3             # JSON int accepted
        w["points"][0][3] = "7/2"
        w["points"][0][4] = "-1/2"
        with self.assertRaises(sj.SchemaValidationError) as ctx:
            sj.validate_torus_witness(w)
        self.assertEqual(issue_paths(ctx.exception), ["$.points[0][3]", "$.points[0][4]"])
        self.assertTrue(all("outside [0, 7/2)" in m for m in issue_messages(ctx.exception)))

    def test_torus_rejects_floats_and_nonfinite_explicitly(self) -> None:
        for bad, code_or_needle in (
            (0.5, "floating-point coordinate"),
            (-0.0, "floating-point coordinate"),
            (math.nan, "non-finite"),
            (math.inf, "non-finite"),
            (-math.inf, "non-finite"),
            (True, "expected exact integer"),
            (None, "expected exact integer"),
            ("1.5", "invalid rational"),
            ("1/0", "zero denominator"),
            ("", "invalid rational"),
            (" 1", "invalid rational"),
            (Fraction(1, 2), "expected exact integer"),
        ):
            with self.subTest(bad=bad):
                w = valid_torus()
                w["points"][1][2] = bad
                with self.assertRaises(sj.SchemaValidationError) as ctx:
                    sj.validate_torus_witness(w)
                self.assertEqual(issue_paths(ctx.exception), ["$.points[1][2]"])
                self.assertIn(code_or_needle, issue_messages(ctx.exception)[0])

    def test_all_errors_aggregated_for_points(self) -> None:
        w = valid_discrete()
        w["claimed_M"] = 5
        w["d"] = 3
        w["points"] = [[0, 0, 9], [0, 0, 0], [True]]
        with self.assertRaises(sj.SchemaValidationError) as ctx:
            sj.validate_discrete_witness(w)
        paths = issue_paths(ctx.exception)
        self.assertIn("$.claimed_M", paths)
        self.assertIn("$.points[0][2]", paths)
        # points[0] and points[1] have length 3 == d, so their only issue is
        # the out-of-range / boolean coordinate; points[2] has length 1 != 3
        # AND a boolean coordinate.
        self.assertNotIn("$.points[0]", paths)
        self.assertIn("$.points[2]", paths)
        self.assertIn("$.points[2][0]", paths)

    def test_schema_is_structural_only(self) -> None:
        # Duplicate points pass the structural schema; the exact verifier must
        # catch them (and cyclic L_inf / conflicts / bound improvement).
        w = valid_discrete()
        w["points"] = [[0, 0, 0, 0, 0], [0, 0, 0, 0, 0]]
        sj.validate_discrete_witness(w)
        t = valid_torus()
        t["points"] = [["0", "0", "0", "0", "0"], ["0", "0", "0", "0", "0"]]
        sj.validate_torus_witness(t)

    def test_float_free_roundtrip_example(self) -> None:
        for w, validator in ((valid_discrete(), sj.validate_discrete_witness),
                             (valid_torus(), sj.validate_torus_witness)):
            text = sj.canonical_json_dumps(w)
            parsed = sj.loads_strict(text, reject_floats=True)
            validator(parsed)
            self.assertEqual(parsed, w)
            self.assertEqual(sj.canonical_sha256(parsed), sj.canonical_sha256(w))


# ---------------------------------------------------------------------------
# 7. Canonical serialization and hashing
# ---------------------------------------------------------------------------


class TestCanonicalAndHashing(unittest.TestCase):
    def test_known_canonical_string(self) -> None:
        obj = {"b": 1, "a": [True, None, "x"]}
        self.assertEqual(sj.canonical_json_dumps(obj), '{"a":[true,null,"x"],"b":1}')
        self.assertEqual(sj.canonical_json_bytes(obj), b'{"a":[true,null,"x"],"b":1}')

    def test_key_order_independent(self) -> None:
        a = {"z": {"b": 2, "a": 1}, "y": [3, {"d": 4, "c": 5}]}
        b = {"y": [3, {"c": 5, "d": 4}], "z": {"a": 1, "b": 2}}
        self.assertEqual(sj.canonical_json_dumps(a), sj.canonical_json_dumps(b))
        self.assertEqual(sj.canonical_json_bytes(a), sj.canonical_json_bytes(b))
        self.assertEqual(sj.canonical_sha256(a), sj.canonical_sha256(b))

    def test_unicode_direct_and_ascii_escaped(self) -> None:
        obj = {"é": "😀", "a": "\n"}
        direct = sj.canonical_json_dumps(obj)
        self.assertEqual(direct, '{"a":"\\n","é":"😀"}')
        self.assertEqual(sj.canonical_json_bytes(obj), direct.encode("utf-8"))
        escaped = sj.canonical_json_dumps(obj, ensure_ascii=True)
        self.assertIn("\\u00e9", escaped)
        self.assertIn("\\ud83d\\ude00", escaped)
        self.assertEqual(sj.loads_strict(escaped), obj)

    def test_tuple_serializes_as_array(self) -> None:
        self.assertEqual(sj.canonical_json_dumps((1, (2, 3))), "[1,[2,3]]")

    def test_rejects_nonfinite_nested(self) -> None:
        for bad in (math.nan, math.inf, -math.inf, {"a": [1, math.nan]},
                    [{"b": {"c": math.inf}}], (1, math.nan)):
            with self.subTest(bad=bad):
                with self.assertRaises(sj.NonFiniteNumberError):
                    sj.canonical_json_dumps(bad)

    def test_rejects_non_string_or_surrogate_keys_and_strings(self) -> None:
        for bad in ({1: "a"}, {True: "a"}, {None: "a"}, {("x",): 1}):
            with self.subTest(bad=bad):
                with self.assertRaises(sj.StrictJSONError) as ctx:
                    sj.canonical_json_dumps(bad)
                self.assertEqual(ctx.exception.code, "NON_STRING_KEY")
        for bad in ("a\ud800", {"k\udc00": 1}, {"k": "v\ud800"}):
            with self.subTest(bad=bad):
                with self.assertRaises(sj.InvalidStringError) as ctx:
                    sj.canonical_json_dumps(bad)
                self.assertEqual(ctx.exception.code, "INVALID_UNICODE")

    def test_rejects_unsupported_objects(self) -> None:
        for bad in ({1, 2}, b"bytes", Decimal("1.5"), Fraction(1, 2), object(), 1 + 2j):
            with self.subTest(bad=bad):
                with self.assertRaises(sj.StrictJSONError) as ctx:
                    sj.canonical_json_dumps(bad)
                self.assertEqual(ctx.exception.code, "NON_SERIALIZABLE")

    def test_cycle_detection(self) -> None:
        a: list = []
        a.append(a)
        with self.assertRaises(sj.StrictJSONError) as ctx:
            sj.canonical_json_dumps(a)
        self.assertEqual(ctx.exception.code, "CIRCULAR_REFERENCE")
        d: dict = {}
        d["self"] = d
        with self.assertRaises(sj.StrictJSONError) as ctx:
            sj.canonical_json_dumps(d)
        self.assertEqual(ctx.exception.code, "CIRCULAR_REFERENCE")
        # shared (non-cyclic) container is fine
        shared = [1, 2]
        self.assertEqual(sj.canonical_json_dumps([shared, shared]), "[[1,2],[1,2]]")

    def test_known_sha256_constants(self) -> None:
        self.assertEqual(
            sj.sha256_bytes(b""),
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
        )
        self.assertEqual(
            sj.sha256_bytes(b"abc"),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
        )
        obj = {"b": 1, "a": [True, None, "x"]}
        self.assertEqual(
            sj.canonical_sha256(obj),
            sj.sha256_bytes(b'{"a":[true,null,"x"],"b":1}'),
        )

    def test_write_canonical_json_atomic_and_returns_bytes(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            target = Path(td) / "sub" / "receipt.json"
            obj = {"b": 2, "a": 1}
            data = sj.write_canonical_json(target, obj)
            self.assertEqual(data, b'{"a":1,"b":2}')
            self.assertEqual(target.read_bytes(), data)
            self.assertEqual(sj.loads_strict(target.read_bytes()), obj)
            # overwrite works and leaves no temp files
            data2 = sj.write_canonical_json(target, {"c": 3})
            self.assertEqual(target.read_bytes(), data2)
            self.assertEqual([p.name for p in target.parent.iterdir()], ["receipt.json"])

    def test_sha256_file_raw_bytes(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            path = Path(td) / "data.json"
            payload = b'{"a": 1}\n'
            path.write_bytes(payload)
            self.assertEqual(sj.sha256_file(path), sj.sha256_bytes(payload))
            empty = Path(td) / "empty"
            empty.write_bytes(b"")
            self.assertEqual(sj.sha256_file(empty), sj.sha256_bytes(b""))


# ---------------------------------------------------------------------------
# 8. Path-hardened file loading / symlinks / FIFOs / size policy
# ---------------------------------------------------------------------------


class TestFileSafety(unittest.TestCase):
    def _fixture_dir(self) -> tuple[tempfile.TemporaryDirectory, Path]:
        td = tempfile.TemporaryDirectory()
        base = Path(td.name).resolve()
        root = base / "root"
        root.mkdir()
        (base / "outside.json").write_text('{"where": "outside"}', encoding="utf-8")
        (root / "inside.json").write_text('{"where": "inside", "v": [1, 2]}', encoding="utf-8")
        (root / "sub").mkdir()
        (root / "sub" / "nested.json").write_text('{"nested": true}', encoding="utf-8")
        return td, root

    def test_load_with_root_containment(self) -> None:
        td, root = self._fixture_dir()
        with td:
            self.assertEqual(sj.load_path_strict(root / "inside.json", root=root)["where"], "inside")
            self.assertEqual(sj.load_path_strict(str(root / "inside.json"), root=root)["where"], "inside")
            self.assertEqual(sj.load_path_strict(root / "sub" / "nested.json", root=root)["nested"], True)
            # dot-dot traversal and absolute outside path are refused
            with self.assertRaises(sj.UnsafePathError):
                sj.load_path_strict(root / ".." / "outside.json", root=root)
            with self.assertRaises(sj.UnsafePathError):
                sj.load_path_strict(root.parent / "outside.json", root=root)
            # containment is opt-in
            self.assertEqual(sj.load_path_strict(root.parent / "outside.json")["where"], "outside")
            with self.assertRaises(FileNotFoundError):
                sj.load_path_strict(root / "missing.json", root=root)
            with self.assertRaises(FileNotFoundError):
                sj.load_path_strict(root / "inside.json", root=root / "no-such-root")
            not_a_dir = root / "inside.json"
            with self.assertRaises(sj.UnsafePathError):
                sj.load_path_strict(root / "inside.json", root=not_a_dir)

    def test_symlink_target_rejected_by_default_and_controlled(self) -> None:
        td, root = self._fixture_dir()
        with td:
            link_inside = root / "link_inside.json"
            os.symlink(root / "inside.json", link_inside)
            with self.assertRaises(sj.UnsafePathError) as ctx:
                sj.load_path_strict(link_inside)
            self.assertEqual(ctx.exception.errno, sj.errno.ELOOP)
            with self.assertRaises(sj.UnsafePathError):
                sj.load_path_strict(link_inside, root=root)
            # explicit opt-in still enforces root containment
            self.assertEqual(
                sj.load_path_strict(link_inside, root=root, allow_symlinks=True)["where"], "inside"
            )
            self.assertEqual(sj.load_path_strict(link_inside, allow_symlinks=True)["where"], "inside")

            link_escape = root / "link_escape.json"
            os.symlink(root.parent / "outside.json", link_escape)
            with self.assertRaises(sj.UnsafePathError):
                sj.load_path_strict(link_escape, root=root)
            with self.assertRaises(sj.UnsafePathError):
                sj.load_path_strict(link_escape, root=root, allow_symlinks=True)
            self.assertEqual(
                sj.load_path_strict(link_escape, allow_symlinks=True)["where"], "outside"
            )

    def test_non_regular_files_rejected_without_blocking(self) -> None:
        td, root = self._fixture_dir()
        with td:
            with self.assertRaises(sj.UnsafePathError):
                sj.load_path_strict(root)
            with self.assertRaises(sj.UnsafePathError):
                sj.sha256_file(root)
            fifo = root / "pipe.json"
            os.mkfifo(fifo)
            with self.assertRaises(sj.UnsafePathError):
                sj.load_path_strict(fifo)
            with self.assertRaises(sj.UnsafePathError):
                sj.sha256_file(fifo)

    def test_read_bytes_and_optional_max_bytes(self) -> None:
        td, root = self._fixture_dir()
        with td:
            data = (root / "inside.json").read_bytes()
            self.assertEqual(sj.read_file_bytes_strict(root / "inside.json", root=root), data)
            self.assertEqual(
                sj.read_file_bytes_strict(root / "inside.json", root=root, max_bytes=len(data)), data
            )
            with self.assertRaises(sj.StrictJSONError) as ctx:
                sj.read_file_bytes_strict(root / "inside.json", root=root, max_bytes=len(data) - 1)
            self.assertEqual(ctx.exception.code, "INPUT_TOO_LARGE")
            for bad in (-1, True, 1.0, "5"):
                with self.subTest(bad=bad):
                    with self.assertRaises(ValueError):
                        sj.read_file_bytes_strict(root / "inside.json", max_bytes=bad)  # type: ignore[arg-type]
            self.assertEqual(sj.sha256_file(root / "inside.json"), sj.sha256_bytes(data))
            self.assertEqual(sj.sha256_file(root / "inside.json", root=root), sj.sha256_bytes(data))
            link = root / "link.json"
            os.symlink(root / "inside.json", link)
            with self.assertRaises(sj.UnsafePathError):
                sj.sha256_file(link)
            self.assertEqual(sj.sha256_file(link, allow_symlinks=True), sj.sha256_bytes(data))

    def test_file_parse_errors_are_strict(self) -> None:
        td, root = self._fixture_dir()
        with td:
            (root / "bad_utf8.json").write_bytes(b'{"x": "\xff"}')
            (root / "dup.json").write_text('{"a": 1, "a": 2}', encoding="utf-8")
            (root / "nan.json").write_text('{"x": NaN}', encoding="utf-8")
            (root / "float.json").write_text('{"x": 1.0}', encoding="utf-8")
            with self.assertRaises(sj.InvalidUTF8Error):
                sj.load_path_strict(root / "bad_utf8.json", root=root)
            with self.assertRaises(sj.DuplicateKeyError):
                sj.load_path_strict(root / "dup.json", root=root)
            with self.assertRaises(sj.NonFiniteNumberError):
                sj.load_path_strict(root / "nan.json", root=root)
            with self.assertRaises(sj.FloatNotAllowedError):
                sj.load_witness_file(root / "float.json", root=root)
            # opt-in float parsing works for non-witness receipts
            self.assertEqual(sj.load_path_strict(root / "float.json", root=root), {"x": 1.0})


# ---------------------------------------------------------------------------
# 9. Witness file integration + stdlib-only import audit
# ---------------------------------------------------------------------------


class TestWitnessFileIntegration(unittest.TestCase):
    def test_load_valid_witness_files_both_kinds(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td).resolve()
            d_path = root / "discrete.json"
            t_path = root / "torus.json"
            d_path.write_bytes(sj.canonical_json_bytes(valid_discrete()))
            t_path.write_bytes(sj.canonical_json_bytes(valid_torus()))
            got_d = sj.load_witness_file(d_path, root=root)
            got_t = sj.load_witness_file(t_path, root=root)
            self.assertEqual(got_d, valid_discrete())
            self.assertEqual(got_t, valid_torus())
            self.assertEqual(sj.load_witness_file(d_path, kind="discrete_z7", root=root), got_d)
            with self.assertRaises(sj.SchemaValidationError):
                sj.load_witness_file(d_path, kind="continuous_torus", root=root)

    def test_invalid_witness_files_rejected_at_parse_or_schema(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td).resolve()
            cases = []

            dup = root / "dup.json"
            dup.write_text('{"witness_id": "x", "witness_id": "y"}', encoding="utf-8")
            cases.append((dup, sj.DuplicateKeyError))

            nan = root / "nan.json"
            nan.write_text('{"d": NaN}', encoding="utf-8")
            cases.append((nan, sj.NonFiniteNumberError))

            inf = root / "inf.json"
            inf.write_text('{"d": 1e400}', encoding="utf-8")
            cases.append((inf, sj.NonFiniteNumberError))

            bad_utf8 = root / "bad_utf8.json"
            bad_utf8.write_bytes(b'{"witness_id": "\x80"}')
            cases.append((bad_utf8, sj.InvalidUTF8Error))

            surf = root / "surrogate.json"
            surf.write_bytes(b'{"witness_id": "\\ud800"}')
            cases.append((surf, sj.InvalidStringError))

            w = valid_torus()
            w["points"][0][0] = 0.5
            float_coord = root / "float_coord.json"
            float_coord.write_text(json.dumps(w), encoding="utf-8")
            cases.append((float_coord, sj.FloatNotAllowedError))

            w = valid_discrete()
            w["points"][0][0] = 7
            out_of_range = root / "oor.json"
            out_of_range.write_bytes(sj.canonical_json_bytes(w))
            cases.append((out_of_range, sj.SchemaValidationError))

            for path, exc_type in cases:
                with self.subTest(path=path.name):
                    with self.assertRaises(exc_type):
                        sj.load_witness_file(path, root=root)


class TestStdlibOnly(unittest.TestCase):
    def test_module_imports_are_stdlib_only(self) -> None:
        source = Path(sj.__file__).read_text(encoding="utf-8")
        tree = ast.parse(source)
        imported: set[str] = set()
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    imported.add(alias.name.split(".")[0])
            elif isinstance(node, ast.ImportFrom):
                if node.module is not None:
                    imported.add(node.module.split(".")[0])
        allowed = set(sys.stdlib_module_names) | {"__future__"}
        self.assertTrue(imported, "expected at least one import")
        self.assertEqual(imported - allowed, set())
        for forbidden in ("numpy", "scipy", "cvxpy", "clarabel", "scs", "jsonschema"):
            self.assertNotIn(forbidden, imported)
            self.assertNotIn(forbidden, sys.modules)


# ---------------------------------------------------------------------------
# Runner
# ---------------------------------------------------------------------------


def main(argv: list[str] | None = None) -> int:
    import argparse

    ap = argparse.ArgumentParser(description="strict_json.py deterministic self-tests")
    ap.add_argument("--summary-out", default=None, help="optional canonical JSON summary path")
    args = ap.parse_args(argv)

    suite = unittest.defaultTestLoader.loadTestsFromModule(sys.modules[__name__])
    runner = unittest.TextTestRunner(verbosity=2, stream=sys.stdout)
    result = runner.run(suite)
    summary = {
        "script": "test_strict_json.py",
        "tests_run": result.testsRun,
        "failures": len(result.failures),
        "errors": len(result.errors),
        "skipped": len(result.skipped),
        "expected_failures": len(result.expectedFailures),
        "unexpected_successes": len(result.unexpectedSuccesses),
        "passed": result.wasSuccessful(),
    }
    print("SELFTEST_SUMMARY " + sj.canonical_json_dumps(summary))
    if args.summary_out:
        sj.write_canonical_json(args.summary_out, summary)
    return 0 if result.wasSuccessful() else 1


if __name__ == "__main__":
    raise SystemExit(main())
