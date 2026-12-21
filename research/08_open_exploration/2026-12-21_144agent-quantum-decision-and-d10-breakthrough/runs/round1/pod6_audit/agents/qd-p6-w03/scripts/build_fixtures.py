#!/usr/bin/env python3
"""Deterministic adversarial fixture builder for the exact Fraction continuous_torus path.

Writes fixtures/*.json and EXPECTED.json under the agent workspace.
Only stdlib; run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/build_fixtures.py
"""
from __future__ import annotations

import itertools
import json
import shutil
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
FIX = HERE / "fixtures"

SOURCE = {
    "pod": "pod6_audit",
    "agent": "qd-p6-w03",
    "method": "deterministic adversarial fixture",
}
HALF = Fraction(7, 2)
D30 = 10 ** 30
D20 = 10 ** 20


def rat(value):
    """Canonical exact rational string for a Fraction/int."""
    x = Fraction(value)
    if x.denominator == 1:
        return str(x.numerator)
    return f"{x.numerator}/{x.denominator}"


def tor(wid, d, points, claimed=None):
    return {
        "witness_id": wid,
        "kind": "continuous_torus",
        "d": d,
        "claimed_M": len(points) if claimed is None else claimed,
        "points": points,
        "source": dict(SOURCE),
    }


def product(values, d):
    return [list(t) for t in itertools.product(values, repeat=d)]


def raw_with_points(wid, d, claimed, points_literal):
    src = json.dumps(SOURCE, sort_keys=True)
    return (
        "{\n"
        f'  "witness_id": {json.dumps(wid)},\n'
        '  "kind": "continuous_torus",\n'
        f'  "d": {d},\n'
        f'  "claimed_M": {claimed},\n'
        f'  "points": {points_literal},\n'
        f'  "source": {src}\n'
        "}\n"
    )


FIXTURES = []


def add(wid, category, description, *, obj=None, raw=None, accepted,
        result_kind="continuous_torus", failed=(), required_ok=(),
        conflict_pair=None, method=None, duplicates_detail=None,
        parse_errors_contains=None, parse_detail_contains=None,
        extra_note=""):
    """Register one fixture (+ exact expectations derived from verifier semantics)."""
    assert not any(f["id"] == wid for f in FIXTURES), wid
    entry = {
        "id": wid,
        "category": category,
        "description": description,
        "file": f"{wid}.json",
        "obj": obj,
        "raw": raw,
        "expected": {
            "accepted": bool(accepted),
            "ok": bool(accepted),
            "status": "verified" if accepted else "rejected",
            "exit_code": 0 if accepted else 1,
            "result_kind": result_kind,
            "failed_checks": list(failed),
        },
        "assertions": {},
        "note": extra_note,
    }
    if required_ok:
        entry["assertions"]["required_checks_ok"] = list(required_ok)
    if conflict_pair is not None:
        entry["assertions"]["conflict_pair"] = list(conflict_pair)
    if method is not None:
        entry["assertions"]["method"] = method
    if duplicates_detail is not None:
        entry["assertions"]["duplicates_detail"] = duplicates_detail
    if parse_errors_contains is not None:
        entry["assertions"]["parse_errors_contains"] = list(parse_errors_contains)
    if parse_detail_contains is not None:
        entry["assertions"]["parse_detail_contains"] = list(parse_detail_contains)
    FIXTURES.append(entry)
    return entry


def add_accept(wid, category, description, obj, *, method="exact_fraction_pairwise",
               required_ok=("duplicates_unique", "conflict_certificate"), **kw):
    return add(wid, category, description, obj=obj, accepted=True, method=method,
               required_ok=required_ok, **kw)


def add_conflict(wid, description, obj, pair, *, method="exact_fraction_pairwise",
                 failed=None, required_ok=(), **kw):
    if failed is None:
        failed = ["conflict_certificate"]
    if required_ok == () and method == "exact_fraction_pairwise":
        required_ok = ("duplicates_unique",)
    return add(wid, "conflict_strictly_below_one", description, obj=obj, accepted=False,
               failed=failed, required_ok=required_ok, conflict_pair=pair,
               method=method, **kw)


def add_coords_error(wid, category, description, obj=None, *, contains=(), **kw):
    return add(wid, category, description, obj=obj, accepted=False,
               failed=["schema.coords_exact_rational_in_range"],
               parse_errors_contains=contains, **kw)


# ===========================================================================
# A. Valid exact rational packings (must be accepted)
# ===========================================================================

add_accept("acc_d1_M1_single_zero_string", "accept_boundary",
           "single point, d=1, string coordinate; M=1 has zero pairs",
           tor("acc_d1_M1_single_zero_string", 1, [["0"]]))

add_accept("acc_d1_M1_single_json_int_3", "accept_boundary",
           "single point with JSON integer coordinate 3 (inside [0,7/2)); schema allows JSON ints",
           tor("acc_d1_M1_single_json_int_3", 1, [[3]]))

add_accept("acc_d1_M2_exact_dist_1", "accept_boundary",
           "d=1 pair at cyclic distance exactly 1 (0 and 1): boundary is accepted (>=1)",
           tor("acc_d1_M2_exact_dist_1", 1, [["0"], ["1"]]))

add_accept("acc_d1_M2_exact_wrap_boundary_5_2", "accept_boundary",
           "d=1 pair (0, 5/2): raw diff 5/2, wrap distance min(5/2, 7/2-5/2)=1 exactly",
           tor("acc_d1_M2_exact_wrap_boundary_5_2", 1, [["0"], ["5/2"]]))

add_accept("acc_d1_M2_json_ints", "accept_boundary",
           "d=1 pair of JSON integer coordinates (0,1), distance exactly 1",
           tor("acc_d1_M2_json_ints", 1, [[0], [1]]))

add_accept("acc_d1_M2_huge_denominator_above_boundary", "huge_denominator",
           "d=1 pair (0, 1+1/10^30): exact cyclic distance 1+10^-30 >= 1; 30-digit denominator",
           tor("acc_d1_M2_huge_denominator_above_boundary", 1,
               [["0"], [f"{D30 + 1}/{D30}"]]))

add_accept("acc_d1_M2_huge_denominator_wrap_above_boundary", "huge_denominator",
           "d=1 pair (0, 5/2 - 1/10^30): wrap distance 1+10^-30 >= 1 exactly; floats would round to 5/2",
           tor("acc_d1_M2_huge_denominator_wrap_above_boundary", 1,
               [["0"], [rat(Fraction(5, 2) - Fraction(1, D30))]]))

add_accept("acc_d1_M3_integers_0_1_2", "accept_boundary",
           "d=1 maximal integer packing {0,1,2}: cyclic distances 1, 1.5, 1.5",
           tor("acc_d1_M3_integers_0_1_2", 1, [["0"], ["1"], ["2"]]))

add_accept("acc_d1_M3_tight_wrap_0_1_5_2", "accept_boundary",
           "d=1 3-point packing {0,1,5/2}: gaps 1, 1.5, wrap boundary exactly 1",
           tor("acc_d1_M3_tight_wrap_0_1_5_2", 1, [["0"], ["1"], ["5/2"]]))

add_accept("acc_d1_M3_thirds_wrap", "accept_boundary",
           "d=1 3-point packing {1/3,4/3,17/6}: wrap distance 1 exactly with non-dyadic rationals",
           tor("acc_d1_M3_thirds_wrap", 1, [["1/3"], ["4/3"], ["17/6"]]))

add_accept("acc_d2_M2_asymmetric_far_only_one_coord", "accept_boundary",
           "d=2 pair ((0,0),(999/1000,1)): coord 1 is 0.999 < 1 but coord 2 is exactly 1; far in one coordinate suffices",
           tor("acc_d2_M2_asymmetric_far_only_one_coord", 2, [["0", "0"], ["999/1000", "1"]]))

add_accept("acc_d2_M2_asymmetric_far_only_wrap_coord", "accept_boundary",
           "d=2 pair ((0,0),(0,5/2)): first coord equal, second coord wrap-boundary exactly 1",
           tor("acc_d2_M2_asymmetric_far_only_wrap_coord", 2, [["0", "0"], ["0", "5/2"]]))

add_accept("acc_d2_M2_diagonal_7_4", "accept_boundary",
           "d=2 pair ((0,0),(7/4,7/4)): each coord is at maximum torus distance 7/4 >= 1",
           tor("acc_d2_M2_diagonal_7_4", 2, [["0", "0"], ["7/4", "7/4"]]))

add_accept("acc_d2_M2_exact_opposite_boundary", "accept_boundary",
           "d=2 pair ((0,0),(5/2,5/2)): both coordinates at wrap boundary exactly 1",
           tor("acc_d2_M2_exact_opposite_boundary", 2, [["0", "0"], ["5/2", "5/2"]]))

add_accept("acc_d2_M2_noncanonical_exact_strings", "format_tolerance",
           "d=2 pair ((+0/7,00),(02/2,1/01)): exact non-canonical strings accepted by the strict regex+Fraction",
           tor("acc_d2_M2_noncanonical_exact_strings", 2,
               [["+0/7", "00"], ["02/2", "1/01"]]))

add_accept("acc_d2_M2_json_int_and_string_mix", "format_tolerance",
           "d=2 pair with JSON int coordinate and rational string coordinate; both exact forms are schema-valid",
           tor("acc_d2_M2_json_int_and_string_mix", 2, [["0", "0"], [1, "1/1"]]))

add_accept("acc_d2_M4_grid_corners", "accept_boundary",
           "d=2 four corners {0,1}^2: every pair differs by exactly 1 in some coordinate",
           tor("acc_d2_M4_grid_corners", 2,
               [["0", "0"], ["1", "0"], ["0", "1"], ["1", "1"]]))

add_accept("acc_d2_M9_product_integers", "accept_boundary",
           "d=2 full 3x3 integer grid {0,1,2}^2, M=9",
           tor("acc_d2_M9_product_integers", 2, product(["0", "1", "2"], 2)))

add_accept("acc_d2_M9_product_rational_sevenths", "accept_boundary",
           "d=2 product {0,7/6,7/3}^2, M=9: pairwise cyclic spacing 7/6 >= 1 (wrap included)",
           tor("acc_d2_M9_product_rational_sevenths", 2, product(["0", "7/6", "7/3"], 2)))

add_accept("acc_d3_M2_one_far_coord", "accept_boundary",
           "d=3 pair ((0,0,0),(999/1000,0,7/4)): two coordinates <1 (0.999 and 0), third = 7/4 >= 1",
           tor("acc_d3_M2_one_far_coord", 3,
               [["0", "0", "0"], ["999/1000", "0", "7/4"]]))

add_accept("acc_d3_M2_boundary_coord_and_far", "accept_boundary",
           "d=3 pair ((0,0,0),(1/2,1/2,5/2)): two coordinates 1/2 <1, third exactly wrap boundary 1",
           tor("acc_d3_M2_boundary_coord_and_far", 3,
               [["0", "0", "0"], ["1/2", "1/2", "5/2"]]))

add_accept("acc_d3_M27_product_boundary_values", "accept_boundary",
           "d=3 product {0,1,5/2}^3, M=27: all pairwise one-coordinate distances are 1, 1 or 3/2",
           tor("acc_d3_M27_product_boundary_values", 3, product(["0", "1", "5/2"], 3)))

add_accept("acc_d3_M27_product_thirds", "accept_boundary",
           "d=3 product {1/3,4/3,17/6}^3, M=27: rational product with tight wrap boundaries",
           tor("acc_d3_M27_product_thirds", 3, product(["1/3", "4/3", "17/6"], 3)))

add_accept("acc_d4_M81_product_integers", "accept_boundary",
           "d=4 product {0,1,2}^4, M=81 (Fraction pairwise path, 12,960 coordinate-pair checks)",
           tor("acc_d4_M81_product_integers", 4, product(["0", "1", "2"], 4)))

add_accept("acc_d6_M2_far_only_last_coord", "accept_boundary",
           "d=6 pair equal in five coordinates, wrap-boundary exactly 1 in the last coordinate",
           tor("acc_d6_M2_far_only_last_coord", 6, [["1/2"] * 5 + ["0"], ["1/2"] * 5 + ["5/2"]]))

add_accept("acc_d6_M729_int64_lcm_boundary", "large_M_integer_lcm",
           "d=6 product {0,1,5/2}^6, M=729: pairs*d exceeds 120000, triggering exact integer LCM pairwise (numpy int64 branch)",
           tor("acc_d6_M729_int64_lcm_boundary", 6, product(["0", "1", "5/2"], 6)),
           method="exact_integer_lcm_pairwise",
           required_ok=("duplicates_unique", "fraction_crosscheck_sample", "conflict_certificate"))

v0 = "0"
v1 = rat(1 + Fraction(1, D20))
v2 = rat(2 + Fraction(2, D20))
big_grid_243 = product([v0, v1, v2], 5)
add_accept("acc_d5_M243_bigint_lcm_huge_denom", "large_M_integer_lcm",
           "d=5 product {0, 1+1/10^20, 2+2/10^20}^5, M=243: integer LCM path with P=7*10^20/2 > 2^62, exercising pure-Python big-int fallback",
           tor("acc_d5_M243_bigint_lcm_huge_denom", 5, big_grid_243),
           method="exact_integer_lcm_pairwise",
           required_ok=("duplicates_unique", "fraction_crosscheck_sample", "conflict_certificate"))

add_accept("acc_d16_M1_single_point", "accept_boundary",
           "d=16 upper schema boundary with a single all-zero point; still accepted since d in 1..16",
           tor("acc_d16_M1_single_point", 16, [["0"] * 16]))

notes_obj = tor("acc_notes_string_and_extra_fields", 1, [["0"], ["1"]])
notes_obj["notes"] = "optional string notes are allowed"
notes_obj["extra_unused_field"] = {"ignored": True}
add_accept("acc_notes_string_and_extra_fields", "format_tolerance",
           "valid witness with optional notes string and an unknown extra top-level field; verifier ignores extras",
           notes_obj)


# ===========================================================================
# B. Conflicting pairs strictly below distance 1 (must be rejected)
# ===========================================================================

add_conflict("rej_d1_conflict_below_one_999999_1000000",
             "d=1 pair (0, 999999/1000000): cyclic distance 0.999999 < 1",
             tor("rej_d1_conflict_below_one_999999_1000000", 1,
                 [["0"], ["999999/1000000"]]), [0, 1])

add_conflict("rej_d1_conflict_wrap_side_2501_1000",
             "d=1 pair (0, 2501/1000): raw diff 2.501, wrap distance 7/2-2.501 = 0.999 < 1",
             tor("rej_d1_conflict_wrap_side_2501_1000", 1,
                 [["0"], ["2501/1000"]]), [0, 1])

add_conflict("rej_d1_M4_pigeonhole_conflict",
             "d=1 points {0,1,2,3}: 0 and 3 have cyclic distance 7/2-3 = 1/2 < 1; 4 points cannot fit on circumference 7/2 with spacing >=1",
             tor("rej_d1_M4_pigeonhole_conflict", 1,
                 [["0"], ["1"], ["2"], ["3"]]), [0, 3])

add_conflict("rej_d1_conflict_beyond_float_precision",
             "d=1 pair (0, (10^30-1)/10^30): exact distance 1-10^-30 < 1, but rounds to 1.0 in float64; exact Fraction path must reject",
             tor("rej_d1_conflict_beyond_float_precision", 1,
                 [["0"], [f"{D30 - 1}/{D30}"]]), [0, 1])

add_conflict("rej_d1_conflict_wrap_beyond_float_precision",
             "d=1 pair (0, 5/2+10^-30): exact wrap distance 1-10^-30 < 1, but coordinate rounds to 5/2 in float64; exact Fraction path must reject",
             tor("rej_d1_conflict_wrap_beyond_float_precision", 1,
                 [["0"], [rat(Fraction(5, 2) + Fraction(1, D30))]]), [0, 1])

add_conflict("rej_d2_conflict_both_coords_below_one",
             "d=2 pair ((0,0),(1/2,3/4)): both coordinates < 1, so the pair is near/conflicting",
             tor("rej_d2_conflict_both_coords_below_one", 2,
                 [["0", "0"], ["1/2", "3/4"]]), [0, 1])

add_conflict("rej_d2_conflict_wrap_both_coords",
             "d=2 pair ((0,0),(2501/1000,13/5)): wrap distances 0.999 and 0.9, both < 1",
             tor("rej_d2_conflict_wrap_both_coords", 2,
                 [["0", "0"], ["2501/1000", "13/5"]]), [0, 1])

add_conflict("rej_d2_conflict_wrap_second_coord_only",
             "d=2 pair ((7/4,0),(7/4,13/5)): first coord equal (distance 0), second coord wraps to 0.9 < 1",
             tor("rej_d2_conflict_wrap_second_coord_only", 2,
                 [["7/4", "0"], ["7/4", "13/5"]]), [0, 1])

dense10 = [["0", "0"], ["0", "1"], ["0", "2"],
           ["1", "0"], ["1", "1"], ["1", "2"],
           ["2", "0"], ["2", "1"], ["2", "2"],
           ["1/2", "1/2"]]
add_conflict("rej_d2_M10_dense_grid_plus_interior",
             "d=2 3x3 grid plus interior point (1/2,1/2): the interior point conflicts with (0,0) (both coords 1/2 < 1)",
             tor("rej_d2_M10_dense_grid_plus_interior", 2, dense10), [0, 9])

add_conflict("rej_d2_boundary_broken_by_micro_shift",
             "d=2 accepted boundary pair ((0,0),(0,1)) tampered to ((0,0),(0,999999/1000000)): now strictly below 1",
             tor("rej_d2_boundary_broken_by_micro_shift", 2,
                 [["0", "0"], ["0", "999999/1000000"]]), [0, 1])

add_conflict("rej_d2_huge_denominator_conflict_both_coords",
             "d=2 pair ((0,0),((10^30-1)/10^30,(10^30-1)/10^30)): both exact distances 1-10^-30, float64 would round to (1,1) and wrongly accept",
             tor("rej_d2_huge_denominator_conflict_both_coords", 2,
                 [["0", "0"], [f"{D30 - 1}/{D30}", f"{D30 - 1}/{D30}"]]), [0, 1])

add_conflict("rej_d3_conflict_near_center",
             "d=3 pair ((0,0,0),(1/2,1/2,1/2)): all three coordinates 1/2 < 1",
             tor("rej_d3_conflict_near_center", 3,
                 [["0", "0", "0"], ["1/2", "1/2", "1/2"]]), [0, 1])

add_conflict("rej_d3_conflict_wrap_one_coord",
             "d=3 pair ((7/4,0,0),(7/4,13/5,0)): equal/far coordinates: 0, 0.9, 0 -> third coordinate 0.9 < 1 makes conflict",
             tor("rej_d3_conflict_wrap_one_coord", 3,
                 [["7/4", "0", "0"], ["7/4", "13/5", "0"]]), [0, 1])

conflict_243 = [list(p) for p in big_grid_243]
conflict_243[0][4] = rat(1 - Fraction(1, D20))
add_conflict("rej_d5_M243_bigint_lcm_huge_denom_conflict",
             "d=5 huge-denominator product grid with point 0 last coordinate tampered from 0 to 1-1/10^20; conflicts with point 1 (last coord 1+1/10^20) in integer-LCM big-int path",
             tor("rej_d5_M243_bigint_lcm_huge_denom_conflict", 5, conflict_243), [0, 1],
             method="exact_integer_lcm_pairwise",
             failed=["fraction_crosscheck_sample", "conflict_certificate"],
             required_ok=("duplicates_unique",))

conflict_729 = product(["0", "1", "5/2"], 6)
conflict_729[0][5] = "999/1000"
add_conflict("rej_d6_M729_int64_lcm_conflict",
             "d=6 product {0,1,5/2}^6 with point 0 last coordinate tampered to 999/1000; conflicts with point 1 (last coord 1) in integer-LCM int64 path",
             tor("rej_d6_M729_int64_lcm_conflict", 6, conflict_729), [0, 1],
             method="exact_integer_lcm_pairwise",
             failed=["fraction_crosscheck_sample", "conflict_certificate"],
             required_ok=("duplicates_unique",))


# ===========================================================================
# C. Rational format, range, NaN/Inf strings (must be rejected)
# ===========================================================================

add_coords_error("rej_float_json_0_5", "format_float",
                 "JSON float 0.5 where exact rational string/int required",
                 tor("rej_float_json_0_5", 1, [[0.5], ["1"]]),
                 contains=["got float"])

add_coords_error("rej_float_json_1_0", "format_float",
                 "JSON float 1.0 (integral value, wrong type): floats are rejected even when integral",
                 tor("rej_float_json_1_0", 1, [[0], [1.0]]),
                 contains=["got float"])

add_coords_error("rej_float_json_0_0", "format_float",
                 "JSON float 0.0 (integral zero, wrong type): rejected",
                 tor("rej_float_json_0_0", 1, [[0.0], ["1"]]),
                 contains=["got float"])

add_coords_error("rej_raw_scientific_json_1e0_float", "format_float",
                 "raw JSON literal 1e0 parses to float 1.0: rejected as float coordinate",
                 raw=raw_with_points("rej_raw_scientific_json_1e0_float", 1, 2, '[[1e0], ["2"]]'),
                 contains=["got float"])

add_coords_error("rej_decimal_string_0_5", "format_string",
                 "decimal string '0.5' is not a p or p/q rational string",
                 tor("rej_decimal_string_0_5", 1, [["0.5"], ["1"]]),
                 contains=["bad rational string"])

add_coords_error("rej_decimal_string_1_0", "format_string",
                 "decimal string '1.0' is rejected even though its value is integral",
                 tor("rej_decimal_string_1_0", 1, [["1.0"], ["2"]]),
                 contains=["bad rational string"])

add_coords_error("rej_decimal_string_dot5", "format_string",
                 "decimal string '.5' is rejected (no leading-digit-less decimal form)",
                 tor("rej_decimal_string_dot5", 1, [[".5"], ["1"]]),
                 contains=["bad rational string"])

add_coords_error("rej_scientific_string_1e0", "format_string",
                 "scientific-notation string '1e0' is rejected",
                 tor("rej_scientific_string_1e0", 1, [["1e0"], ["2"]]),
                 contains=["bad rational string"])

add_coords_error("rej_zero_denominator_1_0", "format_string",
                 "zero denominator '1/0' matches the regex but Fraction raises ZeroDivisionError -> parse error",
                 tor("rej_zero_denominator_1_0", 1, [["1/0"], ["1"]]),
                 contains=["bad rational"])

add_coords_error("rej_zero_denominator_0_0", "format_string",
                 "zero denominator with zero numerator '0/0' is rejected",
                 tor("rej_zero_denominator_0_0", 1, [["0/0"], ["1"]]),
                 contains=["bad rational"])

add_coords_error("rej_negative_denominator_1_over_neg2", "format_string",
                 "negative denominator string '1/-2' fails the strict regex (denominator must be digits only)",
                 tor("rej_negative_denominator_1_over_neg2", 1, [["1/-2"], ["1"]]),
                 contains=["bad rational string"])

add_coords_error("rej_positive_sign_denominator_1_over_plus2", "format_string",
                 "explicit plus sign on denominator '1/+2' fails the strict regex",
                 tor("rej_positive_sign_denominator_1_over_plus2", 1, [["1/+2"], ["1"]]),
                 contains=["bad rational string"])

add_coords_error("rej_negative_numerator", "format_string",
                 "negative numerator '-1/2' matches the regex but is outside the half-open range [0,7/2)",
                 tor("rej_negative_numerator", 1, [["-1/2"], ["1"]]),
                 contains=["outside [0, 7/2)"])

add_coords_error("rej_malformed_space_around_slash", "format_string",
                 "whitespace around slash '1 / 2' is rejected",
                 tor("rej_malformed_space_around_slash", 1, [["1 / 2"], ["2"]]),
                 contains=["bad rational string"])

add_coords_error("rej_malformed_leading_space", "format_string",
                 "leading whitespace ' 1/2' is rejected (Fraction would strip it, regex does not)",
                 tor("rej_malformed_leading_space", 1, [[" 1/2"], ["2"]]),
                 contains=["bad rational string"])

add_coords_error("rej_malformed_trailing_space", "format_string",
                 "trailing whitespace '1/2 ' is rejected",
                 tor("rej_malformed_trailing_space", 1, [["1/2 "], ["2"]]),
                 contains=["bad rational string"])

add_coords_error("rej_malformed_trailing_newline_fraction", "format_string",
                 "trailing newline '1/2\\n' is rejected (fullmatch, not Python $)",
                 tor("rej_malformed_trailing_newline_fraction", 1, [["1/2\n"], ["2"]]),
                 contains=["bad rational string"])

add_coords_error("rej_malformed_trailing_newline_integer", "format_string",
                 "trailing newline '1\\n' is rejected",
                 tor("rej_malformed_trailing_newline_integer", 1, [["1\n"], ["2"]]),
                 contains=["bad rational string"])

add_coords_error("rej_malformed_double_slash", "format_string",
                 "double slash '1//2' is rejected",
                 tor("rej_malformed_double_slash", 1, [["1//2"], ["2"]]),
                 contains=["bad rational string"])

add_coords_error("rej_malformed_empty_string", "format_string",
                 "empty coordinate string is rejected",
                 tor("rej_malformed_empty_string", 1, [[""], ["2"]]),
                 contains=["bad rational string"])

add_coords_error("rej_malformed_missing_denominator", "format_string",
                 "missing denominator '1/' is rejected",
                 tor("rej_malformed_missing_denominator", 1, [["1/"], ["2"]]),
                 contains=["bad rational string"])

add_coords_error("rej_malformed_missing_numerator", "format_string",
                 "missing numerator '/2' is rejected",
                 tor("rej_malformed_missing_numerator", 1, [["/2"], ["2"]]),
                 contains=["bad rational string"])

add_coords_error("rej_malformed_parentheses", "format_string",
                 "parenthesized rational '(1/2)' is rejected",
                 tor("rej_malformed_parentheses", 1, [["(1/2)"], ["2"]]),
                 contains=["bad rational string"])

add_coords_error("rej_malformed_underscore", "format_string",
                 "underscore digit separator '1_0/2' is rejected",
                 tor("rej_malformed_underscore", 1, [["1_0/2"], ["2"]]),
                 contains=["bad rational string"])

add_coords_error("rej_malformed_unicode_arabic_indic_digits", "format_string",
                 "Unicode Arabic-Indic digits are rejected (regex is ASCII [0-9])",
                 tor("rej_malformed_unicode_arabic_indic_digits", 1, [["\u0661/\u0662"], ["2"]]),
                 contains=["bad rational string"])

add_coords_error("rej_malformed_fullwidth_digits", "format_string",
                 "Unicode fullwidth digits are rejected",
                 tor("rej_malformed_fullwidth_digits", 1, [["\uff11/\uff12"], ["2"]]),
                 contains=["bad rational string"])

add_coords_error("rej_string_NaN", "nan_inf",
                 "string 'NaN' is not a rational p/q string",
                 tor("rej_string_NaN", 1, [["NaN"], ["1"]]),
                 contains=["bad rational string"])

add_coords_error("rej_string_Infinity", "nan_inf",
                 "string 'Infinity' is not a rational p/q string",
                 tor("rej_string_Infinity", 1, [["Infinity"], ["1"]]),
                 contains=["bad rational string"])

add_coords_error("rej_string_neg_Infinity", "nan_inf",
                 "string '-Infinity' is not a rational p/q string",
                 tor("rej_string_neg_Infinity", 1, [["-Infinity"], ["1"]]),
                 contains=["bad rational string"])

add_coords_error("rej_string_inf_lowercase", "nan_inf",
                 "string 'inf' is not a rational p/q string",
                 tor("rej_string_inf_lowercase", 1, [["inf"], ["1"]]),
                 contains=["bad rational string"])

add_coords_error("rej_string_nan_lowercase", "nan_inf",
                 "string 'nan' is not a rational p/q string",
                 tor("rej_string_nan_lowercase", 1, [["nan"], ["1"]]),
                 contains=["bad rational string"])

add_coords_error("rej_negative_tiny_beyond_float_precision", "range",
                 "coordinate -1/10^30: negative but rounds to 0.0 in float64; exact range check must reject",
                 tor("rej_negative_tiny_beyond_float_precision", 1,
                     [[f"-1/{D30}"], ["1"]]),
                 contains=["outside [0, 7/2)"])

add_coords_error("rej_just_above_7_over_2_huge_denominator", "range",
                 "coordinate 7/2 + 1/10^30: above the half-open upper bound but rounds to 3.5 in float64; exact check must reject",
                 tor("rej_just_above_7_over_2_huge_denominator", 1,
                     [[rat(Fraction(7, 2) + Fraction(1, D30))], ["1"]]),
                 contains=["outside [0, 7/2)"])

add_coords_error("rej_half_open_upper_endpoint_7_over_2", "range",
                 "coordinate exactly '7/2' is outside the half-open range [0,7/2)",
                 tor("rej_half_open_upper_endpoint_7_over_2", 1, [["7/2"], ["0"]]),
                 contains=["outside [0, 7/2)"])

add_coords_error("rej_negative_json_int", "range",
                 "negative JSON integer coordinate -1 is outside [0,7/2)",
                 tor("rej_negative_json_int", 1, [[-1], ["1"]]),
                 contains=["outside [0, 7/2)"])

add_coords_error("rej_json_int_4_out_of_range", "range",
                 "JSON integer coordinate 4 is outside [0,7/2)",
                 tor("rej_json_int_4_out_of_range", 1, [[4], ["1"]]),
                 contains=["outside [0, 7/2)"])

add_coords_error("rej_huge_json_int_out_of_range", "huge_denominator",
                 "huge JSON integer 10^40 is in-range-typed but far outside [0,7/2)",
                 tor("rej_huge_json_int_out_of_range", 1, [[10 ** 40], ["1"]]),
                 contains=["outside [0, 7/2)"])


# ===========================================================================
# D. Strict JSON parser rejections (NaN / Infinity tokens, malformed JSON)
# ===========================================================================

add("rej_raw_json_NaN_token", "strict_json",
    "raw bare JSON NaN token is rejected by strict loads (parse_constant)",
    raw=raw_with_points("rej_raw_json_NaN_token", 1, 2, '[[NaN], ["1"]]'),
    accepted=False, result_kind="parse_error", failed=["json.strict_parse"],
    parse_detail_contains=["non-finite JSON constant rejected: NaN"])

add("rej_raw_json_Infinity_token", "strict_json",
    "raw bare JSON Infinity token is rejected by strict loads",
    raw=raw_with_points("rej_raw_json_Infinity_token", 1, 2, '[[Infinity], ["1"]]'),
    accepted=False, result_kind="parse_error", failed=["json.strict_parse"],
    parse_detail_contains=["non-finite JSON constant rejected: Infinity"])

add("rej_raw_json_neg_Infinity_token", "strict_json",
    "raw bare JSON -Infinity token is rejected by strict loads",
    raw=raw_with_points("rej_raw_json_neg_Infinity_token", 1, 2, '[[-Infinity], ["1"]]'),
    accepted=False, result_kind="parse_error", failed=["json.strict_parse"],
    parse_detail_contains=["non-finite JSON constant rejected: -Infinity"])

add("rej_raw_json_overflow_1e400", "strict_json",
    "raw numeric literal 1e400 overflows to float inf and is rejected by finite-JSON parse_float",
    raw=raw_with_points("rej_raw_json_overflow_1e400", 1, 2, '[[1e400], ["1"]]'),
    accepted=False, result_kind="parse_error", failed=["json.strict_parse"],
    parse_detail_contains=["non-finite JSON number rejected: 1e400"])

dup_key_raw = (
    '{\n'
    '  "witness_id": "rej_raw_json_duplicate_key",\n'
    '  "kind": "continuous_torus",\n'
    '  "d": 1,\n'
    '  "claimed_M": 2,\n'
    '  "claimed_M": 2,\n'
    '  "points": [["0"], ["1"]],\n'
    '  "source": {"pod": "pod6_audit", "agent": "qd-p6-w03", "method": "deterministic adversarial fixture"}\n'
    '}\n'
)
add("rej_raw_json_duplicate_key", "strict_json",
    "duplicate JSON object key 'claimed_M' is rejected by the strict object_pairs_hook",
    raw=dup_key_raw, accepted=False, result_kind="parse_error",
    failed=["json.strict_parse"],
    parse_detail_contains=["duplicate JSON object key"])

trailing_raw = (
    '{\n'
    '  "witness_id": "rej_raw_json_trailing_comma",\n'
    '  "kind": "continuous_torus",\n'
    '  "d": 1,\n'
    '  "claimed_M": 2,\n'
    '  "points": [["0"], ["1"],],\n'
    '  "source": {"pod": "pod6_audit", "agent": "qd-p6-w03", "method": "deterministic adversarial fixture"}\n'
    '}\n'
)
add("rej_raw_json_trailing_comma", "strict_json",
    "raw JSON trailing comma is invalid JSON and rejected",
    raw=trailing_raw, accepted=False, result_kind="parse_error",
    failed=["json.strict_parse"], parse_detail_contains=["invalid JSON"])

add("rej_invalid_utf8", "strict_json",
    "witness file bytes are not valid UTF-8 and rejected before JSON parsing",
    raw=b'{"witness_id": "rej_invalid_utf8-\xff", "kind": "continuous_torus"}\n',
    accepted=False, result_kind="parse_error", failed=["json.strict_parse"],
    parse_detail_contains=["invalid UTF-8"])

bom_valid = raw_with_points("rej_raw_json_bom", 1, 2, '[["0"], ["1"]]')
add("rej_raw_json_bom", "strict_json",
    "UTF-8 BOM before otherwise valid JSON is rejected by json.loads",
    raw=("\ufeff" + bom_valid).encode("utf-8"), accepted=False,
    result_kind="parse_error", failed=["json.strict_parse"],
    parse_detail_contains=["invalid JSON"])


# ===========================================================================
# E. Dimensions and point-shape violations
# ===========================================================================

add("rej_d_zero", "dimension_schema",
    "d=0 below allowed range 1..16; only schema.d is inspected (point length is not checked once d invalid)",
    obj=tor("rej_d_zero", 0, [["0"]]), accepted=False,
    failed=["schema.d"])

add("rej_d_negative", "dimension_schema",
    "d=-1 below allowed range 1..16",
    obj=tor("rej_d_negative", -1, [["0"]]), accepted=False,
    failed=["schema.d"])

add("rej_d_17_above_max", "dimension_schema",
    "d=17 above allowed range 1..16 (even though point length is 17)",
    obj=tor("rej_d_17_above_max", 17, [["0"] * 17]), accepted=False,
    failed=["schema.d"])

d_missing_obj = tor("rej_d_missing", 1, [["0"]])
del d_missing_obj["d"]
add("rej_d_missing", "dimension_schema",
    "missing d field fails schema.d; point length validation is skipped",
    obj=d_missing_obj, accepted=False, failed=["schema.d"])

add("rej_d_float_2_0", "dimension_schema",
    "d=2.0 is a float, not a JSON integer (is_int excludes floats)",
    obj=tor("rej_d_float_2_0", 2.0, [["0", "0"]]), accepted=False,
    failed=["schema.d"])

add("rej_d_string_2", "dimension_schema",
    "d='2' is a string, not a JSON integer",
    obj=tor("rej_d_string_2", "2", [["0", "0"]]), accepted=False,
    failed=["schema.d"])

add("rej_d_bool_true", "dimension_schema",
    "d=true is a JSON boolean, explicitly excluded from integer d",
    obj=tor("rej_d_bool_true", True, [["0"]]), accepted=False,
    failed=["schema.d"])

add_coords_error("rej_point_too_short", "dimension_schema",
                 "d=2 but point 1 has length 1",
                 tor("rej_point_too_short", 2, [["0", "0"], ["1"]]),
                 contains=["point 1 length 1 != d=2"])

add_coords_error("rej_point_too_long", "dimension_schema",
                 "d=2 but point 1 has length 3",
                 tor("rej_point_too_long", 2, [["0", "0"], ["1", "0", "0"]]),
                 contains=["point 1 length 3 != d=2"])

add_coords_error("rej_point_not_list_string", "dimension_schema",
                 "point 1 is a bare string, not a list of coordinates",
                 tor("rej_point_not_list_string", 1, [["0"], "1"]),
                 contains=["point 1 is not a list"])

add_coords_error("rej_point_coordinate_null", "dimension_schema",
                 "coordinate null is rejected",
                 tor("rej_point_coordinate_null", 1, [["0"], [None]]),
                 contains=["got NoneType"])

add_coords_error("rej_point_coordinate_bool_true", "dimension_schema",
                 "coordinate true (JSON boolean, an int subclass in Python) is explicitly rejected",
                 tor("rej_point_coordinate_bool_true", 1, [["0"], [True]]),
                 contains=["boolean is not a rational coordinate"])

add_coords_error("rej_point_coordinate_list", "dimension_schema",
                 "coordinate is a nested list, not an int/rational string",
                 tor("rej_point_coordinate_list", 1, [["0"], [["1"]]]),
                 contains=["got list"])

add_coords_error("rej_point_coordinate_object", "dimension_schema",
                 "coordinate is a JSON object, not an int/rational string",
                 tor("rej_point_coordinate_object", 1, [["0"], [{"num": "1"}]]),
                 contains=["got dict"])

add("rej_points_not_list_object", "dimension_schema",
    "points is a JSON object rather than a list; only schema.points_list fails",
    obj=tor("rej_points_not_list_object", 1, [["0"]]), accepted=False,
    failed=["schema.points_list"])
# overwrite points with a non-list after tor() computed claimed_M=1
FIXTURES[-1]["_points_override"] = {"0": ["0"]}

points_missing_obj = tor("rej_points_missing", 1, [["0"]])
del points_missing_obj["points"]
add("rej_points_missing", "dimension_schema",
    "missing points field fails schema.points_list; coordinate checks are skipped",
    obj=points_missing_obj, accepted=False, failed=["schema.points_list"])


# ===========================================================================
# F. Kind dispatch and top-level shape
# ===========================================================================

kind_missing_obj = tor("rej_missing_kind", 1, [["0"], ["1"]])
del kind_missing_obj["kind"]
add("rej_missing_kind", "dispatch_schema",
    "missing kind cannot be dispatched; verifier emits single schema.kind failure and kind='unknown'",
    obj=kind_missing_obj, accepted=False, result_kind="unknown",
    failed=["schema.kind"])

kind_wrong_obj = tor("rej_wrong_kind_hyphen", 1, [["0"], ["1"]])
kind_wrong_obj["kind"] = "continuous-torus"
add("rej_wrong_kind_hyphen", "dispatch_schema",
    "kind 'continuous-torus' (hyphen) is not the exact recognized tag 'continuous_torus'",
    obj=kind_wrong_obj, accepted=False, result_kind="continuous-torus",
    failed=["schema.kind"])

add("rej_top_level_list", "dispatch_schema",
    "top-level JSON array is not an object; verifier treats kind as None and emits schema.kind failure",
    raw='[{"witness_id": "rej_top_level_list", "kind": "continuous_torus"}]\n',
    accepted=False, result_kind="unknown", failed=["schema.kind"])

add("rej_empty_object", "dispatch_schema",
    "empty JSON object has no kind and is rejected with the single schema.kind dispatch failure",
    raw="{}\n", accepted=False, result_kind="unknown", failed=["schema.kind"])


# ===========================================================================
# G. Envelope: witness_id, source, notes, claimed_M
# ===========================================================================

wid_missing = tor("rej_missing_witness_id", 1, [["0"], ["1"]])
del wid_missing["witness_id"]
add("rej_missing_witness_id", "envelope",
    "missing witness_id fails schema.witness_id but coordinates are still fully checked",
    obj=wid_missing, accepted=False, failed=["schema.witness_id"],
    method="exact_fraction_pairwise", required_ok=("duplicates_unique", "conflict_certificate"))

add("rej_empty_witness_id", "envelope",
    "whitespace-only witness_id fails is_nonempty_str",
    obj=tor("rej_empty_witness_id", 1, [["0"], ["1"]]), accepted=False,
    failed=["schema.witness_id"], method="exact_fraction_pairwise",
    required_ok=("duplicates_unique", "conflict_certificate"))
FIXTURES[-1]["_witness_id_override"] = "   "

add("rej_witness_id_nonstring", "envelope",
    "numeric witness_id fails schema.witness_id",
    obj=tor("rej_witness_id_nonstring", 1, [["0"], ["1"]]), accepted=False,
    failed=["schema.witness_id"], method="exact_fraction_pairwise",
    required_ok=("duplicates_unique", "conflict_certificate"))
FIXTURES[-1]["_witness_id_override"] = 123

src_missing = tor("rej_missing_source", 1, [["0"], ["1"]])
del src_missing["source"]
add("rej_missing_source", "envelope",
    "missing source object fails schema.source",
    obj=src_missing, accepted=False, failed=["schema.source"],
    method="exact_fraction_pairwise", required_ok=("duplicates_unique", "conflict_certificate"))

src_empty = tor("rej_source_empty_object", 1, [["0"], ["1"]])
src_empty["source"] = {}
add("rej_source_empty_object", "envelope",
    "empty source object misses pod/agent/method",
    obj=src_empty, accepted=False, failed=["schema.source"],
    method="exact_fraction_pairwise", required_ok=("duplicates_unique", "conflict_certificate"))

src_no_agent = tor("rej_source_missing_agent", 1, [["0"], ["1"]])
src_no_agent["source"] = {"pod": "pod6_audit", "method": "deterministic adversarial fixture"}
add("rej_source_missing_agent", "envelope",
    "source missing agent field fails schema.source",
    obj=src_no_agent, accepted=False, failed=["schema.source"],
    method="exact_fraction_pairwise", required_ok=("duplicates_unique", "conflict_certificate"))

src_empty_method = tor("rej_source_empty_method", 1, [["0"], ["1"]])
src_empty_method["source"] = {"pod": "pod6_audit", "agent": "qd-p6-w03", "method": "   "}
add("rej_source_empty_method", "envelope",
    "source.method whitespace-only fails is_nonempty_str",
    obj=src_empty_method, accepted=False, failed=["schema.source"],
    method="exact_fraction_pairwise", required_ok=("duplicates_unique", "conflict_certificate"))

notes_bad = tor("rej_notes_wrong_type", 1, [["0"], ["1"]])
notes_bad["notes"] = 123
add("rej_notes_wrong_type", "envelope",
    "optional notes present but non-string fails schema.notes_type; rest still checked",
    obj=notes_bad, accepted=False, failed=["schema.notes_type"],
    method="exact_fraction_pairwise", required_ok=("duplicates_unique", "conflict_certificate"))

add("rej_claimed_M_mismatch_high", "envelope",
    "claimed_M=3 with 2 points fails schema.claimed_M_matches; coordinate checks still run and pass",
    obj=tor("rej_claimed_M_mismatch_high", 1, [["0"], ["2"]], claimed=3),
    accepted=False, failed=["schema.claimed_M_matches"],
    method="exact_fraction_pairwise",
    required_ok=("schema.coords_exact_rational_in_range", "duplicates_unique", "conflict_certificate"))

add("rej_claimed_M_mismatch_low", "envelope",
    "claimed_M=1 with 2 points fails schema.claimed_M_matches",
    obj=tor("rej_claimed_M_mismatch_low", 1, [["0"], ["2"]], claimed=1),
    accepted=False, failed=["schema.claimed_M_matches"],
    method="exact_fraction_pairwise",
    required_ok=("schema.coords_exact_rational_in_range", "duplicates_unique", "conflict_certificate"))

add("rej_claimed_M_zero_with_empty_points", "envelope",
    "claimed_M=0 fails schema.claimed_M (must be >=1); coordinate block is skipped",
    obj=tor("rej_claimed_M_zero_with_empty_points", 1, [], claimed=0),
    accepted=False, failed=["schema.claimed_M"])

add("rej_claimed_M_negative", "envelope",
    "claimed_M=-1 fails schema.claimed_M",
    obj=tor("rej_claimed_M_negative", 1, [], claimed=-1),
    accepted=False, failed=["schema.claimed_M"])

add("rej_claimed_M_float", "envelope",
    "claimed_M=2.0 is a float, rejected by is_int",
    obj=tor("rej_claimed_M_float", 1, [["0"], ["2"]], claimed=2.0),
    accepted=False, failed=["schema.claimed_M"])

add("rej_claimed_M_bool", "envelope",
    "claimed_M=true is a boolean, excluded from integer claimed_M",
    obj=tor("rej_claimed_M_bool", 1, [["0"]], claimed=True),
    accepted=False, failed=["schema.claimed_M"])

cm_missing = tor("rej_claimed_M_missing", 1, [["0"], ["2"]])
del cm_missing["claimed_M"]
add("rej_claimed_M_missing", "envelope",
    "missing claimed_M fails schema.claimed_M",
    obj=cm_missing, accepted=False, failed=["schema.claimed_M"])

add("rej_claimed_M_positive_with_empty_points", "envelope",
    "claimed_M=1 with points=[]: schema.claimed_M passes and matches fails; the empty coordinate block still adds passing duplicates/conflict checks",
    obj=tor("rej_claimed_M_positive_with_empty_points", 1, [], claimed=1),
    accepted=False, failed=["schema.claimed_M_matches"],
    method="exact_fraction_pairwise",
    required_ok=("duplicates_unique", "conflict_certificate"))


# ===========================================================================
# H. Duplicate points (exact and rational-equivalent)
# ===========================================================================

add("rej_duplicate_exact_d1", "duplicates",
    "exact duplicate point ('0','0'): fails duplicates_unique and conflict_certificate (distance 0 < 1)",
    obj=tor("rej_duplicate_exact_d1", 1, [["0"], ["0"]]),
    accepted=False, failed=["duplicates_unique", "conflict_certificate"],
    conflict_pair=[0, 1], method="exact_fraction_pairwise",
    duplicates_detail="unique=1 len=2")

add("rej_duplicate_equivalent_fractions_d2", "duplicates",
    "equivalent rationals ('1/2' vs '2/4', '0' vs '0/3'): canonical Fraction tuples collide",
    obj=tor("rej_duplicate_equivalent_fractions_d2", 2,
            [["1/2", "0"], ["2/4", "0/3"]]),
    accepted=False, failed=["duplicates_unique", "conflict_certificate"],
    conflict_pair=[0, 1], method="exact_fraction_pairwise",
    duplicates_detail="unique=1 len=2")

add("rej_duplicate_int_vs_fraction_string", "duplicates",
    "JSON integer 1 and string '2/2' are the same Fraction: duplicate and conflict",
    obj=tor("rej_duplicate_int_vs_fraction_string", 1, [[1], ["2/2"]]),
    accepted=False, failed=["duplicates_unique", "conflict_certificate"],
    conflict_pair=[0, 1], method="exact_fraction_pairwise",
    duplicates_detail="unique=1 len=2")

add("rej_duplicate_huge_denominator", "duplicates",
    "huge-denominator representation 5*10^29/10^30 equals 1/2: canonical Fraction duplicate with first point",
    obj=tor("rej_duplicate_huge_denominator", 1,
            [["1/2"], [f"{5 * 10 ** 29}/{D30}"]]),
    accepted=False, failed=["duplicates_unique", "conflict_certificate"],
    conflict_pair=[0, 1], method="exact_fraction_pairwise",
    duplicates_detail="unique=1 len=2")


# ===========================================================================
# Emit deterministic files
# ===========================================================================

def main():
    if FIX.exists():
        # only remove files we own (fixtures directory under this agent workspace)
        for p in sorted(FIX.iterdir()):
            if p.is_file():
                p.unlink()
    FIX.mkdir(parents=True, exist_ok=True)
    expected_entries = []
    for entry in FIXTURES:
        raw = entry.get("raw")
        obj = entry.get("obj")
        if raw is None:
            obj = json.loads(json.dumps(obj, sort_keys=True))  # deep copy
            if "_points_override" in entry:
                obj["points"] = entry["_points_override"]
            if "_witness_id_override" in entry:
                obj["witness_id"] = entry["_witness_id_override"]
            data = (json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode("utf-8")
        elif isinstance(raw, bytes):
            data = raw
        else:
            data = raw.encode("utf-8")
        (FIX / entry["file"]).write_bytes(data)
        clean = {k: v for k, v in entry.items() if not k.startswith("_") and k not in ("obj", "raw")}
        expected_entries.append(clean)
    document = {
        "schema": "pod6-torus-adversarial-expectations/1",
        "agent": "qd-p6-w03",
        "pod": "pod6_audit",
        "pinned_verifier": {
            "path": "checks/verify_lower_and_quantum.py",
            "version": "1.1.0",
            "sha256": "da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d",
        },
        "conventions": {
            "torus": "(R / (7/2) Z)^d",
            "cyclic_distance_per_coord": "min(|a-b|, 7/2 - |a-b|)",
            "conflict": "a pair is confusable iff EVERY coordinate has cyclic distance < 1",
            "accept": "all pairs have at least one coordinate with cyclic distance >= 1; boundary distance exactly 1 passes",
            "range": "0 <= x < 7/2 (half-open)",
        },
        "counts": {
            "total": len(expected_entries),
            "expected_accept": sum(1 for e in expected_entries if e["expected"]["accepted"]),
            "expected_reject": sum(1 for e in expected_entries if not e["expected"]["accepted"]),
        },
        "fixtures": expected_entries,
    }
    (HERE / "EXPECTED.json").write_text(
        json.dumps(document, indent=2, sort_keys=True, ensure_ascii=False) + "\n",
        encoding="utf-8")
    print(json.dumps({"fixtures": len(expected_entries),
                      "accept": document["counts"]["expected_accept"],
                      "reject": document["counts"]["expected_reject"]},
                     sort_keys=True))


if __name__ == "__main__":
    main()
