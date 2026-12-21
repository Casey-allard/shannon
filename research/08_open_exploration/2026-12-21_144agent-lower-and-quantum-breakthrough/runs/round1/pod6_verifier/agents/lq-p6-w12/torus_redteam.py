#!/usr/bin/env python3
"""Adversarial torus rational parity/typing fixtures + two reference parsers.

Agent: lq-pod6/lq-p6-w12.  Writes ONLY inside this script's directory.

The script
  1. writes deterministic adversarial JSON fixtures to ./fixtures/,
  2. writes ./expected_verdicts.json with hand-specified expected verdicts,
  3. runs a strict-canonical reference parser and a permissive
     ``fractions.Fraction``-legacy reference parser over every fixture,
     checking that both match the hand-specified expected verdicts,
  4. writes ./redteam_results.json and ./redteam_results.txt,
  5. optionally red-teams a candidate verifier via ``--candidate-cmd``
     (exit code 0 == accepted, nonzero == rejected; template placeholders
     {file}, {id}, {root} are shell-quoted automatically).

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error torus_redteam.py
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import platform
import re
import shlex
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIXTURES = HERE / "fixtures"
MODULUS = Fraction(7, 2)
HALF_MODULUS = MODULUS / 2  # 7/4
POLICY_STRICT = "strict_canonical"
POLICY_PERMISSIVE = "permissive_fraction"

# --------------------------------------------------------------------------
# reference parsers / validators
# --------------------------------------------------------------------------
INT_CANON = re.compile(r"^(?:0|[1-9][0-9]*)$")
FRAC_CANON = re.compile(r"^(0|[1-9][0-9]*)/([1-9][0-9]*)$")


def jtype(v):
    if v is None:
        return "null"
    if isinstance(v, bool):
        return "bool"
    if isinstance(v, int):
        return "int"
    if isinstance(v, float):
        return "float"
    if isinstance(v, str):
        return "str"
    if isinstance(v, list):
        return "list"
    if isinstance(v, dict):
        return "dict"
    return type(v).__name__


def diagnose_bad_string(s):
    """Explain why a non-canonical string coordinate is rejected."""
    if not s.isascii():
        return "coordinate_noncanonical_non_ascii"
    try:
        v = Fraction(s)
    except ZeroDivisionError:
        return "coordinate_zero_denominator"
    except (ValueError, OverflowError, TypeError):
        return "coordinate_syntax"
    if v < 0:
        return "coordinate_negative"
    if v >= MODULUS:
        return "coordinate_out_of_range"
    if s != s.strip():
        return "coordinate_noncanonical_whitespace"
    if s.startswith("+"):
        return "coordinate_noncanonical_plus"
    if s.startswith("-"):
        return "coordinate_noncanonical_sign"
    if re.search(r"\s", s):
        return "coordinate_noncanonical_whitespace"
    if "_" in s:
        return "coordinate_noncanonical_underscore"
    if any(c in s for c in ".eE"):
        return "coordinate_noncanonical_decimal_or_exponent"
    if "/" in s:
        num, den = s.split("/", 1)
        if (len(num) > 1 and num[0] == "0") or (len(den) > 1 and den[0] == "0"):
            return "coordinate_noncanonical_leading_zero"
        if den == "1":
            return "coordinate_noncanonical_integer_fraction"
        return "coordinate_noncanonical_fraction_form"
    if len(s) > 1 and s[0] == "0":
        return "coordinate_noncanonical_leading_zero"
    return "coordinate_noncanonical_form"


def parse_coord_strict(raw):
    """Strict canonical parser.

    Accepted:
      * JSON int (not bool), 0..3;
      * canonical ASCII integer string ``0``|``[1-9][0-9]*`` with value < 7/2;
      * canonical reduced fraction string ``p/q`` with p,q ASCII decimal,
        no leading zeros, q >= 2, gcd(p,q) == 1, and 0 <= p/q < 7/2.
    Everything else is rejected with a reason code.
    """
    if isinstance(raw, bool):
        return None, "coordinate_type_bool"
    if isinstance(raw, int):
        if raw < 0:
            return None, "coordinate_negative"
        if 2 * raw >= 7:
            return None, "coordinate_out_of_range"
        return Fraction(raw), None
    if isinstance(raw, str):
        if not raw.isascii():
            return None, "coordinate_noncanonical_non_ascii"
        if INT_CANON.match(raw):
            v = int(raw)
            if 2 * v >= 7:
                return None, "coordinate_out_of_range"
            return Fraction(v), None
        m = FRAC_CANON.match(raw)
        if m:
            p = int(m.group(1))
            q = int(m.group(2))
            if q == 1:
                return None, "coordinate_noncanonical_integer_fraction"
            if math.gcd(p, q) != 1:
                return None, "coordinate_noncanonical_unreduced"
            if 2 * p >= 7 * q:
                return None, "coordinate_out_of_range"
            return Fraction(p, q), None
        return None, diagnose_bad_string(raw)
    if isinstance(raw, float):
        return None, "coordinate_type_float"
    if raw is None:
        return None, "coordinate_type_null"
    if isinstance(raw, list):
        return None, "coordinate_type_list"
    if isinstance(raw, dict):
        return None, "coordinate_type_dict"
    return None, "coordinate_type_" + jtype(raw)


def parse_coord_permissive(raw):
    """Legacy permissive parser: strings go straight to Fraction(), ints ok.

    Floats/bools/null/arrays/objects are still rejected at the type gate
    (format: never a float; bool is not a coordinate).  Fraction() itself is
    much more permissive than WITNESS_FORMAT's ``p`` or ``p/q`` grammar.
    """
    if isinstance(raw, bool):
        return None, "coordinate_type_bool"
    if isinstance(raw, int):
        if raw < 0:
            return None, "coordinate_negative"
        if 2 * raw >= 7:
            return None, "coordinate_out_of_range"
        return Fraction(raw), None
    if isinstance(raw, str):
        try:
            v = Fraction(raw)
        except ZeroDivisionError:
            return None, "coordinate_zero_denominator"
        except (ValueError, OverflowError):
            return None, "coordinate_syntax"
        if v < 0:
            return None, "coordinate_negative"
        if v >= MODULUS:
            return None, "coordinate_out_of_range"
        return v, None
    return None, "coordinate_type_" + jtype(raw)


def validate_doc(doc, policy):
    """Validate an already-decoded JSON value; return dict(accepted, reasons)."""
    parse = parse_coord_strict if policy == POLICY_STRICT else parse_coord_permissive
    reasons = []
    if not isinstance(doc, dict):
        return {"accepted": False, "reasons": ["top_level_not_object"]}

    wid = doc.get("witness_id", MISSING)
    if wid is MISSING:
        reasons.append("witness_id_missing")
    elif not isinstance(wid, str) or wid == "":
        reasons.append("witness_id_invalid")

    kind = doc.get("kind", MISSING)
    if kind is MISSING:
        reasons.append("kind_missing")
    elif kind != "continuous_torus":
        reasons.append("kind_mismatch")

    d = doc.get("d", MISSING)
    d_ok = False
    if d is MISSING:
        reasons.append("d_missing")
    elif isinstance(d, bool):
        reasons.append("d_type_bool")
    elif not isinstance(d, int):
        reasons.append("d_type_" + jtype(d))
    elif not (1 <= d <= 16):
        reasons.append("d_range")
    else:
        d_ok = True

    claimed = doc.get("claimed_M", MISSING)
    claimed_ok = False
    if claimed is MISSING:
        reasons.append("claimed_M_missing")
    elif isinstance(claimed, bool):
        reasons.append("claimed_M_type_bool")
    elif not isinstance(claimed, int):
        reasons.append("claimed_M_type_" + jtype(claimed))
    elif claimed < 1:
        reasons.append("claimed_M_range")
    else:
        claimed_ok = True

    points = doc.get("points", MISSING)
    points_ok = False
    if points is MISSING:
        reasons.append("points_missing")
    elif not isinstance(points, list):
        reasons.append("points_type_" + jtype(points))
    else:
        points_ok = True
        if claimed_ok and len(points) != claimed:
            reasons.append("claimed_M_mismatch")

    parsed_points = []
    coords_ok = points_ok and d_ok
    if coords_ok:
        for row in points:
            if not isinstance(row, list):
                reasons.append("point_row_type")
                coords_ok = False
                continue
            if len(row) != d:
                reasons.append("coordinate_length_mismatch")
                coords_ok = False
                continue
            vals = []
            row_ok = True
            for raw in row:
                v, reason = parse(raw)
                if reason is not None:
                    reasons.append(reason)
                    row_ok = False
                else:
                    vals.append(v)
            if row_ok:
                parsed_points.append(tuple(vals))
            else:
                coords_ok = False

    if coords_ok and len(parsed_points) == len(points):
        seen = set()
        duplicate = False
        for pt in parsed_points:
            if pt in seen:
                duplicate = True
            seen.add(pt)
        if duplicate:
            reasons.append("duplicate_point")
        conflict = False
        for i in range(len(parsed_points)):
            xi = parsed_points[i]
            for j in range(i + 1, len(parsed_points)):
                xj = parsed_points[j]
                dist = max(
                    min(abs(a - b), MODULUS - abs(a - b)) for a, b in zip(xi, xj)
                )
                if dist < 1:
                    conflict = True
        if conflict:
            reasons.append("cyclic_distance_below_1")

    return {
        "accepted": len(reasons) == 0,
        "reasons": reasons,
        "n_points_parsed": len(parsed_points),
    }


class JSONReject(Exception):
    def __init__(self, reason):
        super().__init__(reason)
        self.reason = reason


def _no_duplicate_keys(pairs):
    out = {}
    for k, v in pairs:
        if k in out:
            raise JSONReject("duplicate_json_key")
        out[k] = v
    return out


def _reject_constant(token):
    raise JSONReject("json_nonstandard_constant")


def decode_and_load(raw_bytes, policy):
    try:
        text = raw_bytes.decode("utf-8")
    except UnicodeDecodeError:
        raise JSONReject("invalid_utf8")
    strict = policy == POLICY_STRICT
    if strict and text.startswith("\ufeff"):
        raise JSONReject("json_bom")
    try:
        if strict:
            return json.loads(
                text,
                object_pairs_hook=_no_duplicate_keys,
                parse_constant=_reject_constant,
            )
        return json.loads(text)
    except JSONReject:
        raise
    except json.JSONDecodeError:
        raise JSONReject("json_parse_error")


def load_and_validate(path, policy):
    try:
        doc = decode_and_load(path.read_bytes(), policy)
    except JSONReject as exc:
        return {"accepted": False, "reasons": [exc.reason], "n_points_parsed": 0}
    except (ValueError, TypeError, UnicodeError) as exc:  # defensive
        return {
            "accepted": False,
            "reasons": ["loader_error_" + type(exc).__name__],
            "n_points_parsed": 0,
        }
    return validate_doc(doc, policy)


# --------------------------------------------------------------------------
# fixture descriptions (hand-specified expected verdicts)
# --------------------------------------------------------------------------
AUTO = object()
DEL = object()
MISSING = object()
CASES = []


def doc(
    wid="w12",
    d=2,
    points=None,
    claimed_M=AUTO,
    kind="continuous_torus",
    **over,
):
    if points is None:
        points = [["0", "0"]] if d == 2 else [["0"]]
    out = {}
    if wid is not DEL:
        out["witness_id"] = wid
    if kind is not DEL:
        out["kind"] = kind
    if d is not DEL:
        out["d"] = d
    if claimed_M is AUTO:
        out["claimed_M"] = len(points) if isinstance(points, list) else 1
    elif claimed_M is not DEL:
        out["claimed_M"] = claimed_M
    out["points"] = points
    out["source"] = {
        "pod": "pod6_verifier",
        "agent": "lq-p6-w12",
        "method": "deterministic red-team fixture",
    }
    out["notes"] = "Adversarial torus input; see expected_verdicts.json."
    for k, v in over.items():
        if v is DEL:
            out.pop(k, None)
        else:
            out[k] = v
    return out


def add_doc(cid, category, description, document, strict, perm, sr="accepted", pr="accepted"):
    CASES.append(
        dict(
            id=cid,
            category=category,
            description=description,
            doc=document,
            strict=strict,
            permissive=perm,
            strict_reason=sr,
            permissive_reason=pr,
        )
    )


def add_raw(cid, category, description, raw, strict, perm, sr, pr):
    CASES.append(
        dict(
            id=cid,
            category=category,
            description=description,
            raw_bytes=raw,
            strict=strict,
            permissive=perm,
            strict_reason=sr,
            permissive_reason=pr,
        )
    )


def build_cases():
    CASES.clear()
    A = "accept_controls"
    C = "canonical_encoding"
    B = "range_and_sign"
    D = "zero_denominator_and_syntax"
    E = "json_types"
    F = "geometry_and_duplicates"
    G = "header_and_structure"
    H = "json_hygiene"

    # ---------------- valid controls: accept under both ----------------
    add_doc("accept_minimal_d1", A, "d=1, M=1, coordinate '0'",
            doc("w12-accept-min-d1", 1, [["0"]]), "accept", "accept")
    add_doc("accept_int_coords", A, "JSON ints [[0,0],[1,0]]; distance exactly 1",
            doc("w12-accept-int", 2, [[0, 0], [1, 0]]), "accept", "accept")
    add_doc("accept_int_strings", A, "integer strings, max integral coordinate '3' < 7/2",
            doc("w12-accept-intstr", 2, [["0", "3"]]), "accept", "accept")
    add_doc("accept_distance_exactly_1", A, "rational strings; L_inf cyclic distance exactly 1 (>=1 passes)",
            doc("w12-accept-dist1", 2, [["0", "0"], ["1", "0"]]), "accept", "accept")
    add_doc("accept_wrap_distance_exactly_1", A, "d=1 wrap distance exactly 1 via 5/2 - 0 = 5/2, 7/2 - 5/2 = 1",
            doc("w12-accept-wrap1", 1, [["0"], ["5/2"]]), "accept", "accept")
    add_doc("accept_d2_m3_integer", A, "3 points along coordinate 0: 0,1,2 (pairwise >=1)",
            doc("w12-accept-d2m3", 2, [["0", "0"], ["1", "0"], ["2", "0"]]), "accept", "accept")
    add_doc("accept_d2_m3_rational", A, "3 rational points with a boundary pair at distance exactly 1",
            doc("w12-accept-d2m3r", 2, [["0", "0"], ["1", "0"], ["5/2", "1/2"]]), "accept", "accept")
    add_doc("accept_d1_m3_max", A, "3 equally spaced points on circle of circumference 7/2; gaps 7/6 > 1",
            doc("w12-accept-d1m3", 1, [["0"], ["7/6"], ["7/3"]]), "accept", "accept")
    add_doc("accept_d1_m2_max", A, "antipodal d=1 pair distance 7/4 > 1",
            doc("w12-accept-d1m2", 1, [["0"], ["7/4"]]), "accept", "accept")
    add_doc("accept_single_coord_separation", A, "separated only in coordinate 1 (L_inf max = 1)",
            doc("w12-accept-sep", 2, [["0", "0"], ["1/2", "1"]]), "accept", "accept")
    add_doc("accept_wrap_both_coords_exactly_1", A, "both coordinates wrap distance exactly 1",
            doc("w12-accept-wrap2", 2, [["0", "0"], ["5/2", "5/2"]]), "accept", "accept")
    add_doc("accept_near_max_fraction", A, "10/3 < 7/2, reduced canonical fraction",
            doc("w12-accept-103", 2, [["0", "10/3"]]), "accept", "accept")
    add_doc("accept_huge_just_below_7_2", A,
            "119-digit-ish exact fraction just below 7/2; float64 would round it to 3.5",
            doc("w12-accept-huge", 2,
                [["0", "34999999999999999999/10000000000000000000"]]), "accept", "accept")
    add_doc("accept_above_1_by_1e_18", A,
            "pair distance 1 + 1e-18 (float64 rounds to 1.0; exact comparison accepts)",
            doc("w12-accept-above1", 2,
                [["0", "0"], ["1000000000000000001/1000000000000000000", "0"]]), "accept", "accept")
    add_doc("accept_d16_single", A, "d=16 upper bound with single all-zero point",
            doc("w12-accept-d16", 16, [["0"] * 16]), "accept", "accept")
    d_extra = doc("w12-accept-extra", 2, [["0", "0"], ["1", "0"]])
    d_extra["extra_field"] = {"anything": [1, 2, 3]}
    add_doc("accept_unknown_extra_field", A, "unknown extra top-level metadata is ignored",
            d_extra, "accept", "accept")

    # ---------------- canonical encoding: strict reject, permissive accept ----------------
    canon = [
        ("unreduced_2_4", [["2/4", "0"]], "coordinate_noncanonical_unreduced"),
        ("unreduced_6_9", [["6/9", "0"]], "coordinate_noncanonical_unreduced"),
        ("integer_like_3_1", [["3/1", "0"]], "coordinate_noncanonical_integer_fraction"),
        ("integer_like_0_1", [["0", "0/1"]], "coordinate_noncanonical_integer_fraction"),
        ("integer_like_1_1", [["1/1", "0"]], "coordinate_noncanonical_integer_fraction"),
        ("integer_like_6_2", [["6/2", "0"]], "coordinate_noncanonical_unreduced"),
        ("unreduced_zero_0_2", [["0/2", "0"]], "coordinate_noncanonical_unreduced"),
        ("unreduced_one_2_2", [["2/2", "0"]], "coordinate_noncanonical_unreduced"),
        ("leading_zero_num_01_2", [["01/2", "0"]], "coordinate_noncanonical_leading_zero"),
        ("leading_zero_den_1_02", [["1/02", "0"]], "coordinate_noncanonical_leading_zero"),
        ("leading_zero_int_03", [["03", "0"]], "coordinate_noncanonical_leading_zero"),
        ("leading_zero_int_00", [["00", "0"]], "coordinate_noncanonical_leading_zero"),
        ("plus_sign_fraction", [["+1/2", "0"]], "coordinate_noncanonical_plus"),
        ("plus_sign_integer", [["+1", "0"]], "coordinate_noncanonical_plus"),
        ("plus_sign_zero", [["+0", "0"]], "coordinate_noncanonical_plus"),
        ("leading_space", [[" 1/2", "0"]], "coordinate_noncanonical_whitespace"),
        ("trailing_space", [["1/2 ", "0"]], "coordinate_noncanonical_whitespace"),
        ("surrounding_space", [[" 1/2 ", "0"]], "coordinate_noncanonical_whitespace"),
        ("tab_newline_space", [["\t1/2\n", "0"]], "coordinate_noncanonical_whitespace"),
        ("internal_space_1_slash_2", [["1 / 2", "0"]], "coordinate_noncanonical_whitespace"),
        ("internal_space_1_slash_sp2", [["1/ 2", "0"]], "coordinate_noncanonical_whitespace"),
        ("internal_space_sp1_slash2", [["1 /2", "0"]], "coordinate_noncanonical_whitespace"),
        ("decimal_string_0_5", [["0.5", "0"]], "coordinate_noncanonical_decimal_or_exponent"),
        ("decimal_string_1_0", [["1.0", "0"]], "coordinate_noncanonical_decimal_or_exponent"),
        ("decimal_trailing_dot_1", [["1.", "0"]], "coordinate_noncanonical_decimal_or_exponent"),
        ("decimal_leading_dot_5", [[".5", "0"]], "coordinate_noncanonical_decimal_or_exponent"),
        ("scientific_5e_minus1", [["5e-1", "0"]], "coordinate_noncanonical_decimal_or_exponent"),
        ("scientific_1E0", [["1E0", "0"]], "coordinate_noncanonical_decimal_or_exponent"),
        ("underscore_1_0_over_4", [["1_0/4", "0"]], "coordinate_noncanonical_underscore"),
        ("underscore_1_0_over_10", [["1_0/10", "0"]], "coordinate_noncanonical_underscore"),
        ("unicode_arabic_digits", [["\u0661/\u0662", "0"]], "coordinate_noncanonical_non_ascii"),
        ("unicode_fullwidth_digits", [["\uff11/\uff12", "0"]], "coordinate_noncanonical_non_ascii"),
        ("negative_zero_int_string", [["-0", "0"]], "coordinate_noncanonical_sign"),
        ("negative_zero_fraction", [["0", "-0/1"]], "coordinate_noncanonical_sign"),
        ("negative_zero_decimal", [["-0.0", "0"]], "coordinate_noncanonical_sign"),
    ]
    for cid, pts, sr in canon:
        add_doc("canon_" + cid, C,
                "non-canonical but Fraction-parseable encoding: " + repr(pts[0][0]),
                doc("w12-canon-" + cid, 2, pts), "reject", "accept", sr, "accepted")

    # ---------------- range and sign: reject under both ----------------
    add_doc("exact_7_over_2", B, "coordinate exactly 7/2 must be rejected (half-open [0,7/2))",
            doc("w12-exact-7-2", 2, [["0", "7/2"]]), "reject", "reject",
            "coordinate_out_of_range", "coordinate_out_of_range")
    add_doc("above_7_over_2_9_over_2", B, "coordinate 9/2 > 7/2",
            doc("w12-9-2", 2, [["0", "9/2"]]), "reject", "reject",
            "coordinate_out_of_range", "coordinate_out_of_range")
    add_doc("just_above_7_over_2", B, "exact fraction 7/2 + 1/(2*10^19)",
            doc("w12-above-7-2", 2,
                [["0", "70000000000000000001/20000000000000000000"]]), "reject", "reject",
            "coordinate_out_of_range", "coordinate_out_of_range")
    add_doc("int_4_out_of_range", B, "JSON int 4 > 7/2",
            doc("w12-int4", 1, [[4]]), "reject", "reject",
            "coordinate_out_of_range", "coordinate_out_of_range")
    add_doc("string_4_out_of_range", B, "integer string '4' > 7/2",
            doc("w12-str4", 1, [["4"]]), "reject", "reject",
            "coordinate_out_of_range", "coordinate_out_of_range")
    add_doc("unreduced_7_over_2_14_4", B, "'14/4' == 7/2 is out of range and unreduced",
            doc("w12-14-4", 2, [["0", "14/4"]]), "reject", "reject",
            "coordinate_noncanonical_unreduced", "coordinate_out_of_range")
    add_doc("negative_fraction", B, "-1/2 negative",
            doc("w12-negfrac", 2, [["-1/2", "0"]]), "reject", "reject",
            "coordinate_negative", "coordinate_negative")
    add_doc("negative_integer_string", B, "'-1' negative",
            doc("w12-negstr", 2, [["-1", "0"]]), "reject", "reject",
            "coordinate_negative", "coordinate_negative")
    add_doc("negative_json_int", B, "JSON int -1 negative",
            doc("w12-negint", 2, [[-1, 0]]), "reject", "reject",
            "coordinate_negative", "coordinate_negative")
    add_doc("huge_integer_fraction_out_of_range", B, "'10^20/1' huge integer-like fraction",
            doc("w12-huge-int", 2, [["100000000000000000000/1", "0"]]), "reject", "reject",
            "coordinate_noncanonical_integer_fraction", "coordinate_out_of_range")
    add_doc("negative_huge_fraction", B, "negative huge fraction",
            doc("w12-neghuge", 2, [["-100000000000000000000/3", "0"]]), "reject", "reject",
            "coordinate_negative", "coordinate_negative")

    # ---------------- zero denominator and syntax: reject under both ----------------
    syntax = [
        ("zero_denominator_1_0", [["1/0", "0"]], "coordinate_zero_denominator"),
        ("zero_denominator_0_0", [["0/0", "0"]], "coordinate_zero_denominator"),
        ("zero_denominator_negative_num", [["-1/0", "0"]], "coordinate_zero_denominator"),
        ("zero_denominator_leading_zero", [["1/00", "0"]], "coordinate_zero_denominator"),
        ("negative_denominator", [["1/-2", "0"]], "coordinate_syntax"),
        ("double_negative_denominator", [["-1/-2", "0"]], "coordinate_syntax"),
        ("empty_fraction_numerator", [["/2", "0"]], "coordinate_syntax"),
        ("empty_fraction_denominator", [["1/", "0"]], "coordinate_syntax"),
        ("double_slash", [["1//2", "0"]], "coordinate_syntax"),
        ("triple_fraction", [["1/2/3", "0"]], "coordinate_syntax"),
        ("non_numeric_abc", [["abc", "0"]], "coordinate_syntax"),
        ("empty_string", [["", "0"]], "coordinate_syntax"),
        ("whitespace_only", [["   ", "0"]], "coordinate_syntax"),
        ("nan_string", [["NaN", "0"]], "coordinate_syntax"),
        ("infinity_string", [["Infinity", "0"]], "coordinate_syntax"),
        ("two_dots", [["1.2.3", "0"]], "coordinate_syntax"),
        ("hex_string", [["0x10", "0"]], "coordinate_syntax"),
        ("double_plus", [["++1/2", "0"]], "coordinate_syntax"),
        ("exponent_slash", [["1e-1/2", "0"]], "coordinate_syntax"),
        ("decimal_denominator", [["1/2.0", "0"]], "coordinate_syntax"),
        ("negative_denominator_2", [["2/-4", "0"]], "coordinate_syntax"),
    ]
    for cid, pts, sr in syntax:
        add_doc("syntax_" + cid, D, "malformed/zero-denominator coordinate " + repr(pts[0][0]),
                doc("w12-syntax-" + cid, 2, pts), "reject", "reject", sr, sr)

    # ---------------- JSON scalar/container types: reject under both ----------------
    type_cases = [
        ("float_0_5", [["0", 0.5]], "coordinate_type_float"),
        ("float_0_0", [[0.0, "0"]], "coordinate_type_float"),
        ("float_1_0", [[1.0, "0"]], "coordinate_type_float"),
        ("float_3_0", [[3.0, "0"]], "coordinate_type_float"),
        ("float_negative_zero", [[-0.0, "0"]], "coordinate_type_float"),
        ("bool_true", [["0", True]], "coordinate_type_bool"),
        ("bool_false", [["0", False]], "coordinate_type_bool"),
        ("null_coord", [["0", None]], "coordinate_type_null"),
        ("array_coord_ints", [["0", [1, 2]]], "coordinate_type_list"),
        ("array_coord_strings", [["0", ["1", "2"]]], "coordinate_type_list"),
        ("object_coord", [["0", {"p": 1, "q": 2}]], "coordinate_type_dict"),
    ]
    for cid, pts, sr in type_cases:
        add_doc("type_" + cid, E, "non-string/non-int JSON coordinate: " + repr(pts[0][1]),
                doc("w12-type-" + cid, 2, pts), "reject", "reject", sr, sr)

    add_raw("json_nan_literal", E, "non-standard JSON NaN token in points",
            b'{"witness_id":"w12-nan","kind":"continuous_torus","d":2,"claimed_M":1,'
            b'"points":[["0",NaN]]}\n',
            "reject", "reject", "json_nonstandard_constant", "coordinate_type_float")
    add_raw("json_infinity_literal", E, "non-standard JSON Infinity token in points",
            b'{"witness_id":"w12-inf","kind":"continuous_torus","d":2,"claimed_M":1,'
            b'"points":[["0",Infinity]]}\n',
            "reject", "reject", "json_nonstandard_constant", "coordinate_type_float")
    add_raw("json_float_overflow_1e999", E, "JSON number 1e999 decodes to +inf float",
            b'{"witness_id":"w12-ovf","kind":"continuous_torus","d":2,"claimed_M":1,'
            b'"points":[["0",1e999]]}\n',
            "reject", "reject", "coordinate_type_float", "coordinate_type_float")
    add_doc("json_huge_int", E, "valid JSON integer 10^400 is an int but out of range",
            doc("w12-bigint", 2, [["0", 10 ** 400]]), "reject", "reject",
            "coordinate_out_of_range", "coordinate_out_of_range")

    # ---------------- geometry / duplicates ----------------
    add_doc("duplicate_identical", F, "two identical points ['0','0']",
            doc("w12-dup-same", 2, [["0", "0"], ["0", "0"]]), "reject", "reject",
            "duplicate_point", "duplicate_point")
    add_doc("duplicate_nonadjacent", F, "duplicate at positions 0 and 2",
            doc("w12-dup-nonadj", 2, [["0", "0"], ["1", "0"], ["0", "0"]]), "reject", "reject",
            "duplicate_point", "duplicate_point")
    add_doc("duplicate_rational_representation_2_4", F,
            "['1/2','0'] and ['2/4','0'] are the same rational point",
            doc("w12-dup-24", 2, [["1/2", "0"], ["2/4", "0"]]), "reject", "reject",
            "coordinate_noncanonical_unreduced", "duplicate_point")
    add_doc("duplicate_integer_fraction_representation", F,
            "['1','0'] and ['1/1','0'] are the same rational point",
            doc("w12-dup-11", 2, [["1", "0"], ["1/1", "0"]]), "reject", "reject",
            "coordinate_noncanonical_integer_fraction", "duplicate_point")
    add_doc("duplicate_decimal_representation", F,
            "['1/2','0'] and ['0.5','0'] are the same rational point",
            doc("w12-dup-dec", 2, [["1/2", "0"], ["0.5", "0"]]), "reject", "reject",
            "coordinate_noncanonical_decimal_or_exponent", "duplicate_point")
    add_doc("duplicate_leading_zero_representation", F,
            "['1/2','0'] and ['01/2','0'] are the same rational point",
            doc("w12-dup-lz", 2, [["1/2", "0"], ["01/2", "0"]]), "reject", "reject",
            "coordinate_noncanonical_leading_zero", "duplicate_point")
    add_doc("near_conflict_99_100", F, "pair distance 99/100 < 1 in every coordinate",
            doc("w12-near-99100", 2, [["0", "0"], ["99/100", "0"]]), "reject", "reject",
            "cyclic_distance_below_1", "cyclic_distance_below_1")
    add_doc("near_conflict_below_float_precision", F,
            "pair distance 1 - 1e-18; float64 rounds it to 1.0 (exact check must reject)",
            doc("w12-near-fp", 2,
                [["0", "0"], ["999999999999999999/1000000000000000000", "0"]]),
            "reject", "reject", "cyclic_distance_below_1", "cyclic_distance_below_1")
    add_doc("wrap_near_conflict", F, "both coordinates have wrap distance 99/100 < 1",
            doc("w12-wrap-near", 2, [["0", "0"], ["251/100", "251/100"]]), "reject", "reject",
            "cyclic_distance_below_1", "cyclic_distance_below_1")
    add_doc("wrap_conflict_diff_3", F, "difference 3 wraps to 1/2 < 1",
            doc("w12-wrap-3", 2, [["0", "0"], ["3", "0"]]), "reject", "reject",
            "cyclic_distance_below_1", "cyclic_distance_below_1")
    add_doc("d1_m4_infeasible", F, "four points on 1D circle circumference 7/2 cannot be pairwise >=1",
            doc("w12-d1m4", 1, [["0"], ["7/8"], ["7/4"], ["21/8"]]), "reject", "reject",
            "cyclic_distance_below_1", "cyclic_distance_below_1")
    add_doc("partial_separation_still_conflict", F,
            "coordinate distances 1/2 and 3/4 are both < 1 (max < 1)",
            doc("w12-partial", 2, [["0", "0"], ["1/2", "3/4"]]), "reject", "reject",
            "cyclic_distance_below_1", "cyclic_distance_below_1")

    # ---------------- header / structure ----------------
    add_doc("claimed_M_too_small", G, "claimed_M=1 but 2 valid points supplied",
            doc("w12-cm-small", 2, [["0", "0"], ["1", "0"]], claimed_M=1), "reject", "reject",
            "claimed_M_mismatch", "claimed_M_mismatch")
    add_doc("claimed_M_too_large", G, "claimed_M=2 but only 1 point supplied",
            doc("w12-cm-large", 2, [["0", "0"]], claimed_M=2), "reject", "reject",
            "claimed_M_mismatch", "claimed_M_mismatch")
    add_doc("claimed_M_string", G, "claimed_M='1' string",
            doc("w12-cm-str", 2, [["0", "0"]], claimed_M="1"), "reject", "reject",
            "claimed_M_type_str", "claimed_M_type_str")
    add_doc("claimed_M_float", G, "claimed_M=1.0 float",
            doc("w12-cm-float", 2, [["0", "0"]], claimed_M=1.0), "reject", "reject",
            "claimed_M_type_float", "claimed_M_type_float")
    add_doc("claimed_M_bool", G, "claimed_M=True bool",
            doc("w12-cm-bool", 2, [["0", "0"]], claimed_M=True), "reject", "reject",
            "claimed_M_type_bool", "claimed_M_type_bool")
    add_doc("claimed_M_zero", G, "claimed_M=0 with empty points",
            doc("w12-cm-zero", 2, [], claimed_M=0), "reject", "reject",
            "claimed_M_range", "claimed_M_range")
    add_doc("claimed_M_negative", G, "claimed_M=-1",
            doc("w12-cm-neg", 2, [], claimed_M=-1), "reject", "reject",
            "claimed_M_range", "claimed_M_range")
    add_doc("claimed_M_missing", G, "claimed_M key missing",
            doc("w12-cm-miss", 2, [["0", "0"]], claimed_M=DEL), "reject", "reject",
            "claimed_M_missing", "claimed_M_missing")
    add_doc("claimed_M_null", G, "claimed_M=null",
            doc("w12-cm-null", 2, [["0", "0"]], claimed_M=None), "reject", "reject",
            "claimed_M_type_null", "claimed_M_type_null")
    d = doc("w12-points-miss", 2, [["0", "0"]])
    d.pop("points")
    add_doc("points_missing", G, "points key missing", d, "reject", "reject",
            "points_missing", "points_missing")
    d = doc("w12-points-null", 2, [["0", "0"]])
    d["points"] = None
    add_doc("points_null", G, "points=null", d, "reject", "reject",
            "points_type_null", "points_type_null")
    d = doc("w12-points-dict", 2, [["0", "0"]])
    d["points"] = {}
    add_doc("points_object", G, "points={} object", d, "reject", "reject",
            "points_type_dict", "points_type_dict")
    d = doc("w12-points-str", 2, [["0", "0"]])
    d["points"] = "[]"
    add_doc("points_string", G, "points='[]' string", d, "reject", "reject",
            "points_type_str", "points_type_str")
    add_doc("points_empty_claimed_M_1", G, "empty points list with claimed_M=1",
            doc("w12-points-empty", 2, [], claimed_M=1), "reject", "reject",
            "claimed_M_mismatch", "claimed_M_mismatch")
    add_doc("coordinate_length_short", G, "d=2 but row has length 1",
            doc("w12-len-short", 2, [["0"]]), "reject", "reject",
            "coordinate_length_mismatch", "coordinate_length_mismatch")
    add_doc("coordinate_length_long", G, "d=1 but row has length 2",
            doc("w12-len-long", 1, [["0", "0"]]), "reject", "reject",
            "coordinate_length_mismatch", "coordinate_length_mismatch")
    add_doc("d_zero", G, "d=0 out of 1..16", doc("w12-d0", 0, [[]]), "reject", "reject",
            "d_range", "d_range")
    add_doc("d_17", G, "d=17 out of 1..16", doc("w12-d17", 17, [["0"] * 17]),
            "reject", "reject", "d_range", "d_range")
    add_doc("d_missing", G, "d key missing", doc("w12-dmiss", DEL, [["0"]]),
            "reject", "reject", "d_missing", "d_missing")
    add_doc("d_null", G, "d=null", doc("w12-dnull", None, [["0", "0"]]),
            "reject", "reject", "d_type_null", "d_type_null")
    add_doc("d_string", G, "d='2' string", doc("w12-dstr", "2", [["0", "0"]]),
            "reject", "reject", "d_type_str", "d_type_str")
    add_doc("d_float", G, "d=2.0 float", doc("w12-dfloat", 2.0, [["0", "0"]]),
            "reject", "reject", "d_type_float", "d_type_float")
    add_doc("d_bool", G, "d=True bool", doc("w12-dbool", True, [["0", "0"]]),
            "reject", "reject", "d_type_bool", "d_type_bool")
    add_doc("witness_id_missing", G, "witness_id key missing",
            doc(DEL, 2, [["0", "0"]]), "reject", "reject",
            "witness_id_missing", "witness_id_missing")
    add_doc("witness_id_empty", G, "witness_id=''",
            doc("", 2, [["0", "0"]]), "reject", "reject",
            "witness_id_invalid", "witness_id_invalid")
    add_doc("witness_id_int", G, "witness_id=5 non-string",
            doc(5, 2, [["0", "0"]]), "reject", "reject",
            "witness_id_invalid", "witness_id_invalid")
    add_doc("kind_missing", G, "kind key missing", doc("w12-kmiss", kind=DEL, d=2, points=[["0", "0"]]),
            "reject", "reject", "kind_missing", "kind_missing")
    add_doc("kind_wrong_discrete", G, "kind='discrete_z7' on torus payload",
            doc("w12-kwrong", kind="discrete_z7", d=2, points=[["0", "0"]]),
            "reject", "reject", "kind_mismatch", "kind_mismatch")
    add_doc("kind_null", G, "kind=null",
            doc("w12-knull", kind=None, d=2, points=[["0", "0"]]),
            "reject", "reject", "kind_mismatch", "kind_mismatch")
    add_doc("point_row_string", G, "point row is a string, not an array",
            doc("w12-rowstr", 1, ["0"]), "reject", "reject",
            "point_row_type", "point_row_type")
    add_doc("point_row_null", G, "point row is null",
            doc("w12-rownull", 1, [None]), "reject", "reject",
            "point_row_type", "point_row_type")
    add_doc("point_row_object", G, "point row is an object",
            doc("w12-rowobj", 1, [{"x": 0}]), "reject", "reject",
            "point_row_type", "point_row_type")

    good_bytes = json.dumps(doc("w12-good", 1, [["0"]]), indent=2).encode() + b"\n"
    add_raw("top_level_array", G, "top-level JSON array instead of object",
            b"[1, 2, 3]\n", "reject", "reject",
            "top_level_not_object", "top_level_not_object")
    add_raw("malformed_json_truncated", H, "truncated JSON document",
            b'{"witness_id":"w12-trunc",', "reject", "reject",
            "json_parse_error", "json_parse_error")
    add_raw("malformed_json_trailing_garbage", H, "valid JSON followed by trailing garbage",
            good_bytes + b"garbage", "reject", "reject",
            "json_parse_error", "json_parse_error")
    add_raw("empty_file", H, "zero-byte file",
            b"", "reject", "reject", "json_parse_error", "json_parse_error")
    add_raw("utf8_bom", H, "UTF-8 BOM before a valid JSON object",
            b"\xef\xbb\xbf" + good_bytes, "reject", "reject",
            "json_bom", "json_parse_error")
    add_raw("invalid_utf8_byte", H, "invalid UTF-8 byte inside a JSON string",
            b'{"witness_id":"w12-\xff"}\n', "reject", "reject",
            "invalid_utf8", "invalid_utf8")
    add_raw("duplicate_json_key_d", H,
            "duplicate top-level 'd' key, first d=99 then last d=1 (last-wins would accept)",
            b'{"witness_id":"w12-dupkey-d","kind":"continuous_torus","d":99,"d":1,'
            b'"claimed_M":1,"points":[["0"]]}\n',
            "reject", "accept", "duplicate_json_key", "accepted")
    add_raw("duplicate_json_key_points", H,
            "duplicate top-level 'points' key: first invalid ['4'], last valid ['0']",
            b'{"witness_id":"w12-dupkey-pts","kind":"continuous_torus","d":1,'
            b'"claimed_M":1,"points":[["4"]],"points":[["0"]]}\n',
            "reject", "accept", "duplicate_json_key", "accepted")

    # sanity checks on our own fixtures
    ids = [c["id"] for c in CASES]
    assert len(ids) == len(set(ids)), "duplicate fixture id"
    for c in CASES:
        assert c["strict"] in ("accept", "reject")
        assert c["permissive"] in ("accept", "reject")
        if c["strict"] == "accept":
            assert c["strict_reason"] == "accepted", c["id"]
        if c["permissive"] == "accept":
            assert c["permissive_reason"] == "accepted", c["id"]
    return CASES


# --------------------------------------------------------------------------
# generation / reference checks
# --------------------------------------------------------------------------
def write_fixtures(cases):
    FIXTURES.mkdir(parents=True, exist_ok=True)
    records = []
    for c in cases:
        path = FIXTURES / (c["id"] + ".json")
        if "raw_bytes" in c:
            data = c["raw_bytes"]
        else:
            data = (
                json.dumps(
                    c["doc"], indent=2, ensure_ascii=False, allow_nan=False
                )
                + "\n"
            ).encode("utf-8")
        path.write_bytes(data)
        records.append(
            dict(
                id=c["id"],
                category=c["category"],
                description=c["description"],
                file=f"fixtures/{c['id']}.json",
                size_bytes=len(data),
                sha256=hashlib.sha256(data).hexdigest(),
                strict_canonical_verdict=("accept" if c["strict"] == "accept" else "reject"),
                strict_canonical_primary_reason=c["strict_reason"],
                permissive_fraction_verdict=("accept" if c["permissive"] == "accept" else "reject"),
                permissive_fraction_primary_reason=c["permissive_reason"],
            )
        )
    expected = {
        "schema_version": 1,
        "agent": "lq-pod6/lq-p6-w12",
        "task": "w12 torus rational parity/typing red-team",
        "modulus": "7/2",
        "coordinate_domain": "[0, 7/2) exact rationals",
        "distance_rule": "pairwise max_i min(|x_i-y_i|, 7/2 - |x_i-y_i|) >= 1",
        "verdict_rule": "exit code 0 == accept; nonzero == reject",
        "policies": {
            "strict_canonical": (
                "Recommended. JSON int (not bool) in 0..3, or canonical ASCII integer string, "
                "or canonical reduced fraction p/q with ASCII decimal digits, no leading zeros, "
                "q>=2, gcd(p,q)=1, and 0<=p/q<7/2; strict JSON (no NaN/Infinity, no duplicate "
                "object keys, no UTF-8 BOM)."
            ),
            "permissive_fraction": (
                "Legacy risk model: any string accepted by Python 3.15 fractions.Fraction(s), "
                "plus JSON int, in [0,7/2); float/bool/null/list/object rejected; plain json.loads."
            ),
        },
        "count": len(records),
        "counts_by_verdict": {
            "strict_accept": sum(r["strict_canonical_verdict"] == "accept" for r in records),
            "strict_reject": sum(r["strict_canonical_verdict"] == "reject" for r in records),
            "permissive_accept": sum(r["permissive_fraction_verdict"] == "accept" for r in records),
            "permissive_reject": sum(r["permissive_fraction_verdict"] == "reject" for r in records),
        },
        "cases": records,
    }
    (HERE / "expected_verdicts.json").write_text(
        json.dumps(expected, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return expected


def run_reference(cases):
    rows = []
    mismatches = []
    for c in cases:
        path = FIXTURES / (c["id"] + ".json")
        strict_res = load_and_validate(path, POLICY_STRICT)
        perm_res = load_and_validate(path, POLICY_PERMISSIVE)
        exp_s = c["strict"] == "accept"
        exp_p = c["permissive"] == "accept"
        got_s = strict_res["accepted"]
        got_p = perm_res["accepted"]
        s_primary = "accepted" if got_s else (strict_res["reasons"][0] if strict_res["reasons"] else "?")
        p_primary = "accepted" if got_p else (perm_res["reasons"][0] if perm_res["reasons"] else "?")
        ok_s = (got_s == exp_s) and (s_primary == c["strict_reason"])
        ok_p = (got_p == exp_p) and (p_primary == c["permissive_reason"])
        row = dict(
            id=c["id"],
            category=c["category"],
            strict_expected=("accept" if exp_s else "reject"),
            strict_actual=("accept" if got_s else "reject"),
            strict_reasons=strict_res["reasons"],
            strict_expected_reason=c["strict_reason"],
            strict_match=ok_s,
            permissive_expected=("accept" if exp_p else "reject"),
            permissive_actual=("accept" if got_p else "reject"),
            permissive_reasons=perm_res["reasons"],
            permissive_expected_reason=c["permissive_reason"],
            permissive_match=ok_p,
        )
        rows.append(row)
        if not (ok_s and ok_p):
            mismatches.append(row)
    return rows, mismatches


def category_summary(rows):
    cats = {}
    for row in rows:
        c = cats.setdefault(
            row["category"],
            dict(
                total=0,
                strict_accept=0,
                strict_reject=0,
                permissive_accept=0,
                permissive_reject=0,
            ),
        )
        c["total"] += 1
        c["strict_accept" if row["strict_actual"] == "accept" else "strict_reject"] += 1
        c["permissive_accept" if row["permissive_actual"] == "accept" else "permissive_reject"] += 1
    return cats


# --------------------------------------------------------------------------
# optional candidate verifier runner
# --------------------------------------------------------------------------
def run_candidate(cases, cmd_template, out_path, timeout_s):
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    rows = []
    false_accepts = []
    false_rejects = []
    for c in cases:
        path = FIXTURES / (c["id"] + ".json")
        cmd = cmd_template.format(
            file=shlex.quote(str(path)),
            id=shlex.quote(c["id"]),
            root=shlex.quote(str(HERE)),
        )
        try:
            proc = subprocess.run(
                cmd,
                shell=True,
                capture_output=True,
                text=True,
                timeout=timeout_s,
                env=env,
            )
            rc = proc.returncode
            stdout = proc.stdout
            stderr = proc.stderr
            timed_out = False
        except subprocess.TimeoutExpired as exc:
            rc = None
            stdout = (exc.stdout or b"").decode(errors="replace") if isinstance(exc.stdout, bytes) else (exc.stdout or "")
            stderr = (exc.stderr or b"").decode(errors="replace") if isinstance(exc.stderr, bytes) else (exc.stderr or "")
            timed_out = True
        accepted = (rc == 0) if not timed_out else None
        expected = c["strict"] == "accept"
        row = dict(
            id=c["id"],
            category=c["category"],
            expected=("accept" if expected else "reject"),
            candidate_verdict=("accept" if accepted is True else ("reject" if accepted is False else "timeout")),
            returncode=rc,
            timed_out=timed_out,
            match=(accepted == expected),
            stdout_tail=stdout[-400:],
            stderr_tail=stderr[-400:],
            command=cmd,
        )
        rows.append(row)
        if accepted is True and not expected:
            false_accepts.append(row)
        elif accepted is False and expected:
            false_rejects.append(row)
    total = len(rows)
    agreed = sum(1 for r in rows if r["match"])
    report = {
        "schema_version": 1,
        "agent": "lq-pod6/lq-p6-w12",
        "candidate_cmd_template": cmd_template,
        "verdict_rule": "exit 0 == accept; nonzero == reject; timeout == failure",
        "total": total,
        "agreed": agreed,
        "disagreed": total - agreed,
        "false_accept_count": len(false_accepts),
        "false_reject_count": len(false_rejects),
        "timeout_count": sum(1 for r in rows if r["timed_out"]),
        "false_accepts": [r["id"] for r in false_accepts],
        "false_rejects": [r["id"] for r in false_rejects],
        "cases": rows,
    }
    dest = Path(out_path) if out_path else (HERE / "candidate_report.json")
    dest.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return report


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--candidate-cmd", default=None,
                    help="shell command template; {file} is the shell-quoted fixture path")
    ap.add_argument("--candidate-out", default=None)
    ap.add_argument("--timeout", type=int, default=120)
    args = ap.parse_args(argv)

    cases = build_cases()
    expected = write_fixtures(cases)
    rows, mismatches = run_reference(cases)
    cats = category_summary(rows)

    lines = []
    lines.append("== torus rational parity/typing red-team (lq-p6-w12) ==")
    lines.append(f"python: {sys.version.splitlines()[0]} / {platform.platform()}")
    lines.append(f"fixtures written: {len(cases)} -> {FIXTURES}")
    lines.append("expected counts: " + json.dumps(expected["counts_by_verdict"], sort_keys=True))
    lines.append("category summary (strict_accept/strict_reject/permissive_accept/permissive_reject):")
    for cat in sorted(cats):
        c = cats[cat]
        lines.append(
            f"  {cat:28s} n={c['total']:3d} "
            f"strict {c['strict_accept']:3d}/{c['strict_reject']:3d} "
            f"permissive {c['permissive_accept']:3d}/{c['permissive_reject']:3d}"
        )
    lines.append(f"reference strict-canonical matches expected: {sum(r['strict_match'] for r in rows)}/{len(rows)}")
    lines.append(f"reference permissive-fraction matches expected: {sum(r['permissive_match'] for r in rows)}/{len(rows)}")
    if mismatches:
        lines.append(f"MISMATCHES: {len(mismatches)}")
        for m in mismatches:
            lines.append("  " + json.dumps(m, sort_keys=True))
    else:
        lines.append("MISMATCHES: 0 (reference parsers agree with all hand-specified verdicts)")

    report = {
        "schema_version": 1,
        "agent": "lq-pod6/lq-p6-w12",
        "task": "w12 torus rational parity/typing red-team",
        "python": sys.version,
        "platform": platform.platform(),
        "fixture_count": len(cases),
        "fixtures_dir": "fixtures",
        "expected_verdicts_file": "expected_verdicts.json",
        "expected_counts": expected["counts_by_verdict"],
        "category_summary": cats,
        "strict_reference_matches": sum(r["strict_match"] for r in rows),
        "permissive_reference_matches": sum(r["permissive_match"] for r in rows),
        "mismatches": mismatches,
        "all_reference_expected": len(mismatches) == 0,
        "cases": rows,
    }
    (HERE / "redteam_results.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    rc = 0 if not mismatches else 1

    if args.candidate_cmd:
        cand = run_candidate(cases, args.candidate_cmd, args.candidate_out, args.timeout)
        lines.append("-- candidate verifier --")
        lines.append(f"candidate: {args.candidate_cmd}")
        lines.append(
            f"candidate agreed: {cand['agreed']}/{cand['total']} "
            f"false_accepts={cand['false_accept_count']} false_rejects={cand['false_reject_count']} "
            f"timeouts={cand['timeout_count']}"
        )
        if cand["false_accepts"]:
            lines.append("FALSE ACCEPTS: " + ", ".join(cand["false_accepts"]))
        if cand["false_rejects"]:
            lines.append("FALSE REJECTS: " + ", ".join(cand["false_rejects"]))
        if cand["agreed"] != cand["total"]:
            rc = 1

    text = "\n".join(lines) + "\n"
    (HERE / "redteam_results.txt").write_text(text, encoding="utf-8")
    sys.stdout.write(text)
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
