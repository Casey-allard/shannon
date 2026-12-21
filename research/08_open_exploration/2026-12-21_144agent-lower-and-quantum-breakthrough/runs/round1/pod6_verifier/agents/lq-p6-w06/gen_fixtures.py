#!/usr/bin/env python3
"""Generate the lq-p6-w06 adversarial fixture suite (deterministic).

Run (from the repository root or anywhere):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    gen_fixtures.py

Writes ONLY under this script's directory:
  fixtures/discrete/*.json
  fixtures/torus/*.json
  fixtures/quantum/*.json
  fixtures/lean/*.lean
  fixtures/logs/*.log
  index.json

The manifest entries carry the expected verdict ("pass" / "fail") and, for
failures, a stable error_category token.  The independent semantics live in
oracle_check_fixtures.py (which does NOT import this generator).
"""
from __future__ import annotations

import copy
import hashlib
import json
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIX = HERE / "fixtures"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def write_json(rel: str, obj) -> None:
    p = HERE / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(obj, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def write_text(rel: str, text: str) -> None:
    p = HERE / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8")


# ---------------------------------------------------------------------------
# Witness constructors (campaign WITNESS_FORMAT.md)
# ---------------------------------------------------------------------------


def disc(wid, d, points, claimed_M=None, notes="adversarial fixture"):
    return {
        "witness_id": wid,
        "kind": "discrete_z7",
        "d": d,
        "claimed_M": len(points) if claimed_M is None else claimed_M,
        "points": points,
        "source": {
            "pod": "pod6_verifier_fixtures",
            "agent": "lq-p6-w06",
            "method": "deterministic adversarial fixture generation",
        },
        "notes": notes,
    }


def torus(wid, d, points, claimed_M=None, notes="adversarial fixture"):
    return {
        "witness_id": wid,
        "kind": "continuous_torus",
        "d": d,
        "claimed_M": len(points) if claimed_M is None else claimed_M,
        "points": points,
        "source": {
            "pod": "pod6_verifier_fixtures",
            "agent": "lq-p6-w06",
            "method": "deterministic adversarial fixture generation",
        },
        "notes": notes,
    }


# ---------------------------------------------------------------------------
# Quantum helpers: complex matrices encoded as rows of [re, im] pairs
# ---------------------------------------------------------------------------


def _f(x: float) -> float:
    x = float(x)
    return 0.0 if x == 0.0 else x


def zmat(rows):
    return [[[_f(z.real), _f(z.imag)] for z in row] for row in rows]


def diag2(a, b):
    return zmat([[a + 0j, 0j], [0j, b + 0j]])


ZERO2 = diag2(0, 0)
I2 = diag2(1, 1)
EA = diag2(1, 0)
EB = diag2(0, 1)


def gram_diag(*vals):
    n = len(vals)
    return zmat([[complex(vals[i]) if i == j else 0j for j in range(n)] for i in range(n)])


def gram_1_2_1():
    return zmat([[1 + 0j, 2 + 0j], [2 + 0j, 1 + 0j]])


def quantum_source(method):
    return {
        "pod": "pod6_verifier_fixtures",
        "agent": "lq-p6-w06",
        "method": method,
    }


def povm(wid, messages, rho, rank, local_dimension, orth_res, comp_res, notes):
    return {
        "witness_id": wid,
        "kind": "quantum_povm_code",
        "claim": "entanglement_assisted_lower_bound",
        "graph": "C7_strong_C7",
        "m": len(messages),
        "rank": rank,
        "local_dimension": local_dimension,
        "matrix_encoding": "complex_pairs: matrix[row][col] = [re, im]",
        "rho": rho,
        "messages": messages,
        "orthogonality_residual": orth_res,
        "completeness_residual": comp_res,
        "source": quantum_source("deterministic adversarial fixture generation"),
        "notes": notes,
    }


def msg(i, sites, effects, gram):
    return {
        "message": i,
        "sites": sites,
        "effects": effects,
        "gram": gram,
    }


A0 = [0, 0]
A2 = [0, 2]
A4 = [0, 4]


def valid_povm_messages():
    return [
        msg(0, [A0, A2], [EA, EB], gram_diag(1, 1)),
        msg(1, [A0, A2], [EB, EA], gram_diag(1, 1)),
    ]


# ---------------------------------------------------------------------------
# Quantum NPA receipt (structural manifest control; not a mathematical SDP)
# ---------------------------------------------------------------------------


def npa_base():
    return {
        "witness_id": "Q-NPA-PASS-01",
        "kind": "quantum_npa_certificate",
        "claim": "alpha_star_upper_bound",
        "graph": "C7_strong_C7",
        "target": {"alpha_star_upper_bound": 10},
        "definition": {
            "npa_degree": 4,
            "npa_level": 2,
            "npa_localizer_degree": 2,
            "moment_basis": "tracial words of total degree <= 4 in the POVM variables rho_i^u",
            "localizers": "explicit 2x2 clique localizers (sum_{u in Q} A_i^u and I - sum_{u in Q} A_i^u) for every 2x2 clique Q of C7_strong_C7",
            "solver_required": "CLARABEL",
        },
        "solver": {
            "name": "CLARABEL",
            "status": "optimal",
            "primal_objective": 10.0,
            "dual_objective": 10.000000001,
            "duality_gap": 1e-9,
            "residuals": {
                "primal_residual": 1e-10,
                "dual_residual": 1e-10,
                "duality_gap": 1e-9,
                "psd_min_eigenvalue": -1e-10,
            },
            "dual_eigenvalue_receipt": {
                "method": "exact_rational_dual_eigenvalue_check",
                "min_eigenvalue": 1e-8,
                "margin": 1e-8,
                "verified": True,
            },
        },
        "source": quantum_source("STRUCTURAL fixture control only; not an SDP certificate"),
        "notes": (
            "Manifest-only positive control. It checks the receipt field discipline "
            "(CLARABEL required, residuals present and finite/small, degree 4, NPA "
            "level 2, nonnegative PSD minimum eigenvalue, dual-eigenvalue receipt). "
            "It is NOT a mathematical NPA certificate and certifies no bound."
        ),
    }


# ---------------------------------------------------------------------------
# Build everything
# ---------------------------------------------------------------------------


def main() -> None:
    # Clean only the four fixture subdirectories owned by this script.
    for sub in ("discrete", "torus", "quantum", "lean", "logs"):
        p = FIX / sub
        if p.exists():
            shutil.rmtree(p)
        p.mkdir(parents=True, exist_ok=True)

    entries = []

    def add(rel, fmt, kind, expect, category, defect, requirement):
        p = HERE / rel
        assert p.is_file(), f"missing generated fixture {rel}"
        entries.append(
            {
                "id": None,  # assigned after all fixtures are registered
                "file": rel,
                "sha256": sha256_file(p),
                "format": fmt,
                "kind": kind,
                "expect": expect,
                "error_category": category,
                "defect": defect,
                "verifier_requirement": requirement,
            }
        )

    # ------------------------------------------------------------------
    # DISCRETE
    # ------------------------------------------------------------------
    D = "fixtures/discrete/"

    d_pass = [
        ("pass_discrete_valid_d2_M3.json", 2, 3, [[0, 0], [0, 2], [0, 4]],
         "valid 3-point set in Z7^2 (all pairwise cyclic distances >= 2)"),
        ("pass_discrete_valid_d1_M3.json", 1, 3, [[0], [2], [4]],
         "valid maximum-size 3-point set in Z7^1"),
        ("pass_discrete_valid_d5_M2_template_example.json", 5, 2,
         [[0, 0, 0, 0, 0], [1, 2, 3, 4, 5]],
         "valid 2-point d=5 example from WITNESS_FORMAT (claimed_M corrected)"),
        ("pass_discrete_valid_d2_M7_line.json", 2, 7,
         [[x, (2 * x) % 7] for x in range(7)],
         "valid 7-point line y=2x in Z7^2"),
        ("pass_discrete_single_point_d3.json", 3, 1, [[6, 0, 3]],
         "valid single-point set; maximal coordinate 6 allowed"),
    ]
    for name, d, claimed, pts, why in d_pass:
        obj = disc("D-PASS-" + name, d, pts, claimed_M=claimed)
        rel = D + name
        write_json(rel, obj)
        add(rel, "json", "discrete_z7", "pass", None, why,
            "accept: structure valid, integer coords in [0,6], all distinct, "
            "zero conflicts by both bitmask and direct cyclic-coordinate methods, "
            "len(points) == claimed_M == %d" % claimed)

    d_fail = [
        # duplicate points
        ("fail_discrete_duplicate_point.json", 2,
         [[0, 0], [0, 0]], 2, "discrete_duplicate_point",
         "two identical points [0,0],[0,0]",
         "reject: duplicate point (also a zero-distance conflict)"),
        ("fail_discrete_duplicate_last_pair.json", 2,
         [[0, 0], [0, 2], [0, 2]], 3, "discrete_duplicate_point",
         "duplicate is the last pair; first pair is valid",
         "reject: duplicate point in the final pair"),
        # near-conflicts: distinct points with all cyclic coordinate distances <= 1
        ("fail_discrete_near_conflict_adjacent.json", 2,
         [[0, 0], [1, 1]], 2, "discrete_conflict",
         "distinct near-conflict: cyclic coordinate differences (1,1), all <= 1",
         "reject: pair is confusable in C7^2 (all cyclic distances <= 1)"),
        ("fail_discrete_near_conflict_wrap.json", 2,
         [[0, 0], [6, 6]], 2, "discrete_conflict",
         "wrap-around near-conflict: raw |diff|=6 but cyclic distance is 1 in both coords",
         "reject: cyclic (wrap) distance 1 <= 1; non-cyclic comparison would miss it"),
        ("fail_discrete_near_conflict_only_last_pair.json", 2,
         [[0, 0], [0, 3], [2, 2], [2, 3]], 4, "discrete_conflict",
         "first five pairs are non-confusable; only the last pair (2,2)-(2,3) conflicts",
         "reject: conflict appears only in the final pair (no early-exit shortcut that "
         "stops after the first clean pair)"),
        # out-of-range coordinates
        ("fail_discrete_coord_7.json", 2,
         [[0, 0], [7, 2]], 2, "discrete_coord_out_of_range",
         "coordinate 7 outside [0,6]; mod 7 would map it to a valid pair [0,0],[0,2]",
         "reject: integer coordinate 7 is out of range (do not silently reduce mod 7)"),
        ("fail_discrete_coord_negative.json", 2,
         [[0, 0], [-1, 2]], 2, "discrete_coord_out_of_range",
         "coordinate -1 outside [0,6]; mod 7 would map to a valid pair [0,0],[6,2]",
         "reject: negative integer coordinate is out of range"),
        ("fail_discrete_coord_large_single_point.json", 1,
         [[100]], 1, "discrete_coord_out_of_range",
         "single-point set with coordinate 100; only the range check can reject it",
         "reject: coordinate 100 is out of range even though a one-point set has no pairs"),
        # bad types
        ("fail_discrete_coord_string.json", 2,
         [["0", 0], ["2", 0]], 2, "discrete_bad_type",
         "coordinates are JSON strings; if coerced to int the pair would be valid",
         "reject: non-integer string coordinates are bad types"),
        ("fail_discrete_coord_float.json", 2,
         [[0.0, 0], [2.0, 0]], 2, "discrete_bad_type",
         "coordinates are JSON floats 0.0/2.0; if coerced the pair would be valid",
         "reject: float coordinates are bad types (integers only)"),
        ("fail_discrete_coord_bool.json", 2,
         [[True, 0], [False, 2]], 2, "discrete_bad_type",
         "coordinates are JSON booleans (Python bool is an int subclass); "
         "coerced values [1,0],[0,2] would be valid",
         "reject: bool coordinates are bad types, not integers"),
        ("fail_discrete_coord_null.json", 2,
         [[None, 0], [2, 0]], 2, "discrete_bad_type",
         "coordinate is JSON null",
         "reject: null coordinate is a bad type"),
        ("fail_discrete_point_not_vector.json", 2,
         [[0, 0], [0, [2]]], 2, "discrete_bad_type",
         "one coordinate is itself a list",
         "reject: non-integer nested coordinate is a bad type"),
        ("fail_discrete_points_not_list.json", 2,
         {"0": [0, 0], "1": [0, 2]}, 2, "discrete_bad_type",
         "points is an object keyed '0','1' instead of a list",
         "reject: points must be a JSON list"),
        ("fail_discrete_d_string.json", "2",
         [[0, 0], [0, 2]], 2, "discrete_bad_type",
         "d is the string '2' while the data are a valid d=2 pair",
         "reject: d must be a JSON integer, not a string"),
        ("fail_discrete_claimed_M_string.json", 2,
         [[0, 0], [0, 2]], "2", "discrete_bad_type",
         "claimed_M is the string '2' while len(points)=2",
         "reject: claimed_M must be a JSON integer, not a string"),
        # wrong d
        ("fail_discrete_wrong_d_all_too_long.json", 2,
         [[0, 0, 0], [0, 2, 3]], 2, "discrete_wrong_d",
         "d=2 but both points have 3 coordinates (a consistent d=3 packing)",
         "reject: vector length 3 != d=2"),
        ("fail_discrete_wrong_d_all_too_short.json", 3,
         [[0, 0], [0, 2]], 2, "discrete_wrong_d",
         "d=3 but both points have 2 coordinates",
         "reject: vector length 2 != d=3"),
        ("fail_discrete_wrong_d_mixed_lengths.json", 2,
         [[0, 0], [0, 2, 4]], 2, "discrete_wrong_d",
         "first vector has length 2, second has length 3, d=2",
         "reject: every vector must have length exactly d"),
        ("fail_discrete_d_out_of_range.json", 17,
         [[0] * 17], 1, "discrete_wrong_d",
         "d=17 outside the permitted 1..16; a single valid-looking 17-vector",
         "reject: d must be an integer in 1..16"),
        # claimed_M mismatch
        ("fail_discrete_claimed_M_high.json", 2,
         [[0, 0], [0, 2]], 3, "discrete_claimed_M_mismatch",
         "2 valid points but claimed_M=3",
         "reject: len(points)=2 != claimed_M=3"),
        ("fail_discrete_claimed_M_low.json", 2,
         [[0, 0], [0, 2]], 1, "discrete_claimed_M_mismatch",
         "2 valid points but claimed_M=1",
         "reject: len(points)=2 != claimed_M=1"),
        ("fail_discrete_claimed_M_negative.json", 2,
         [[0, 0], [0, 2]], -1, "discrete_claimed_M_mismatch",
         "2 valid points but claimed_M=-1",
         "reject: claimed_M is not len(points) (and is negative)"),
    ]
    for name, d, pts, claimed, cat, defect, req in d_fail:
        obj = disc("D-FAIL-" + name, d, pts, claimed_M=claimed)
        rel = D + name
        write_json(rel, obj)
        add(rel, "json", "discrete_z7", "fail", cat, defect, req)

    # ------------------------------------------------------------------
    # TORUS
    # ------------------------------------------------------------------
    T = "fixtures/torus/"

    t_pass = [
        ("pass_torus_valid_d2_M4_unit_grid.json", 2, 4,
         [["0", "0"], ["1", "0"], ["0", "1"], ["1", "1"]],
         "valid 2x2 unit grid in (R/(7/2)Z)^2; all pairwise cyclic L_inf distances = 1"),
        ("pass_torus_valid_d2_M2_exact_one.json", 2, 2,
         [["1/2", "0"], ["3/2", "0"]],
         "exact rational pair at cyclic L_inf distance exactly 1"),
        ("pass_torus_valid_d1_M2_json_integers.json", 1, 2,
         [[0], [1]],
         "JSON integers 0,1 accepted for torus coordinates per WITNESS_FORMAT; distance 1"),
        ("pass_torus_valid_d2_M2_wrap_exact_one.json", 2, 2,
         [["0", "0"], ["5/2", "0"]],
         "wrap-around cyclic distance min(5/2, 7/2-5/2) = 1 exactly"),
        ("pass_torus_boundary_above_1_large_denominator.json", 1, 2,
         [["0"], ["1000000000000000001/1000000000000000000"]],
         "distance 1+1e-18 > 1 exactly; float arithmetic would round to 1.0 (still pass)"),
        ("pass_torus_max_coord_just_below_7_2.json", 1, 2,
         [["3499999999/1000000000"], ["1"]],
         "coordinate 3.499999999 < 7/2 accepted; wrap cyclic distance = 1.000000001 >= 1"),
        ("pass_torus_valid_d2_M2_thirds.json", 2, 2,
         [["1/3", "1/3"], ["4/3", "4/3"]],
         "valid non-dyadic rational pair at exact cyclic L_inf distance 1"),
    ]
    for name, d, claimed, pts, why in t_pass:
        obj = torus("T-PASS-" + name, d, pts, claimed_M=claimed)
        rel = T + name
        write_json(rel, obj)
        add(rel, "json", "continuous_torus", "pass", None, why,
            "accept: exact Fraction coordinates in [0,7/2), len == claimed_M == %d, "
            "distinct torus points, pairwise cyclic L_inf >= 1 exactly" % claimed)

    t_fail = [
        # duplicate-equivalent fractions
        ("fail_torus_duplicate_equivalent_fractions.json", 2,
         [["1/2", "3/2"], ["2/4", "9/6"]], 2, "torus_duplicate_point",
         "same exact point written as unreduced equivalent fractions (1/2=2/4, 3/2=9/6)",
         "reject: exact Fraction reduction shows duplicate point"),
        ("fail_torus_duplicate_zero_and_unit.json", 2,
         [["0", "1"], ["0/5", "6/6"]], 2, "torus_duplicate_point",
         "same exact point (0,1) written as 0/5 and 6/6",
         "reject: exact rational equality, including 0/a and a/a forms"),
        # boundary distance just below 1
        ("fail_torus_boundary_below_1.json", 2,
         [["0", "0"], ["999999/1000000", "0"]], 2, "torus_pair_distance_below_1",
         "second point at 1 - 1e-6 along coord 0: cyclic L_inf = 0.999999 < 1",
         "reject: exact cyclic L_inf distance is strictly below 1"),
        ("fail_torus_boundary_below_1_float_trap.json", 2,
         [["0", "0"], ["999999999999999999/1000000000000000000", "0"]], 2,
         "torus_pair_distance_below_1",
         "distance 1 - 1e-18 < 1 exactly, but float64 rounds the coordinate to 1.0",
         "reject: exact Fraction comparison required; float-only check would wrongly pass"),
        ("fail_torus_wrap_below_1_float_trap.json", 1,
         [["0"], ["2500000000000000001/1000000000000000000"]], 2,
         "torus_pair_distance_below_1",
         "coord 5/2+1e-18: cyclic wrap distance 7/2 - (5/2+1e-18) = 1 - 1e-18 < 1; "
         "float64 rounds to 5/2 giving exactly 1.0",
         "reject: exact wrap distance is strictly below 1"),
        ("fail_torus_boundary_moderate_wrap_below_1.json", 1,
         [["0"], ["2500000001/1000000000"]], 2, "torus_pair_distance_below_1",
         "coord 5/2 + 1e-9: exact cyclic distance 0.999999999 < 1",
         "reject: wrap-around pair strictly closer than 1"),
        # coordinate 7/2, above 7/2, negative
        ("fail_torus_coord_exactly_7_2.json", 1,
         [["7/2"], ["1"]], 2, "torus_coord_out_of_range",
         "coordinate 7/2 is excluded (range is [0,7/2)); reducing mod 7/2 gives 0 "
         "and would make distance to 1 equal exactly 1",
         "reject: coordinate must satisfy 0 <= x < 7/2"),
        ("fail_torus_coord_above_7_2.json", 1,
         [["7"], ["1"]], 2, "torus_coord_out_of_range",
         "coordinate 7 > 7/2; reducing mod 7/2 gives 0 and would make distance to 1 equal 1",
         "reject: coordinate above 7/2 is out of range"),
        ("fail_torus_coord_negative_fraction.json", 1,
         [["-1/2"], ["1/2"]], 2, "torus_coord_out_of_range",
         "negative coordinate -1/2; raw difference to 1/2 is exactly 1 so only range rejects",
         "reject: negative coordinate is out of range"),
        ("fail_torus_coord_negative_integer.json", 2,
         [["0", "-1"], ["0", "0"]], 2, "torus_coord_out_of_range",
         "negative integer coordinate -1 with pair distance 1 if accepted",
         "reject: negative integer coordinate is out of range"),
        # float coordinates
        ("fail_torus_coord_float.json", 1,
         [[0.5], [1.5]], 2, "torus_float_coordinate",
         "JSON floats 0.5 and 1.5; if accepted the distance is exactly 1",
         "reject: floating-point coordinates are forbidden (exact rationals only)"),
        ("fail_torus_coord_float_integral.json", 1,
         [[0.0], [2]], 2, "torus_float_coordinate",
         "JSON float 0.0 (integral value) with integer 2; coerced pair is valid",
         "reject: even integral-valued JSON floats are forbidden"),
        ("fail_torus_coord_exponent_float.json", 1,
         [[0], [1e0]], 2, "torus_float_coordinate",
         "JSON token 1e0 parses as float 1.0; if accepted the distance is exactly 1",
         "reject: exponent-form JSON number is a float, not an exact rational"),
        # bad types
        ("fail_torus_coord_bool.json", 1,
         [[True], [3]], 2, "torus_bad_type",
         "JSON true is a Python bool/int subclass; coerced 1 vs 3 has cyclic distance 1.5",
         "reject: boolean coordinates are bad types"),
        ("fail_torus_coord_null.json", 1,
         [[None], [2]], 2, "torus_bad_type",
         "coordinate is JSON null",
         "reject: null coordinate is a bad type"),
        ("fail_torus_point_not_list.json", 2,
         [["0", "0"], "12"], 2, "torus_bad_type",
         "second point is a string instead of a coordinate vector",
         "reject: each point must be a list of d coordinates"),
        ("fail_torus_d_string.json", "2",
         [["0", "0"], ["1", "0"]], 2, "torus_bad_type",
         "d is the string '2' while the pair is a valid distance-1 packing",
         "reject: d must be a JSON integer"),
        ("fail_torus_claimed_M_string.json", 2,
         [["0", "0"], ["1", "0"]], "2", "torus_bad_type",
         "claimed_M is the string '2' while the pair is valid",
         "reject: claimed_M must be a JSON integer"),
        # bad denominators / malformed fractions
        ("fail_torus_zero_denominator.json", 1,
         [["1/0"], ["0"]], 2, "torus_bad_fraction",
         "fraction string '1/0' has a zero denominator",
         "reject: zero denominator must be reported as invalid fraction, never a crash"),
        ("fail_torus_zero_denominator_0_0.json", 1,
         [["0/0"], ["1"]], 2, "torus_bad_fraction",
         "fraction string '0/0' has a zero denominator",
         "reject: 0/0 is invalid (ZeroDivisionError handled as validation failure)"),
        ("fail_torus_noninteger_denominator.json", 1,
         [["1/two"], ["0"]], 2, "torus_bad_fraction",
         "denominator 'two' is not an integer",
         "reject: malformed p/q denominator"),
        ("fail_torus_negative_denominator.json", 1,
         [["1/-2"], ["0"]], 2, "torus_bad_fraction",
         "denominator -2: Python Fraction('1/-2') raises ValueError; format is p/q with integer denominator",
         "reject: malformed fraction string"),
        ("fail_torus_malformed_double_slash.json", 1,
         [["1/2/3"], ["0"]], 2, "torus_bad_fraction",
         "fraction string '1/2/3' is not p or p/q",
         "reject: malformed fraction string"),
        ("fail_torus_empty_fraction_string.json", 1,
         [[""], ["0"]], 2, "torus_bad_fraction",
         "fraction string is empty",
         "reject: malformed fraction string"),
        ("fail_torus_prefix_slash.json", 1,
         [["/2"], ["0"]], 2, "torus_bad_fraction",
         "fraction string '/2' has an empty numerator",
         "reject: malformed fraction string"),
        # strict p/q grammar (Fraction() is more permissive than WITNESS_FORMAT)
        ("fail_torus_decimal_string.json", 1,
         [["0.5"], ["1.5"]], 2, "torus_noncanonical_fraction_string",
         "decimal-looking strings '0.5','1.5': Python Fraction accepts them, but "
         "WITNESS_FORMAT permits only 'p' or 'p/q' integer strings",
         "reject under strict grammar: decimal-point strings are not 'p' or 'p/q' "
         "(policy label: strict_rational_grammar)"),
        ("fail_torus_whitespace_fraction_string.json", 1,
         [[" 1/2 "], ["3/2"]], 2, "torus_noncanonical_fraction_string",
         "whitespace-padded ' 1/2 ': Python Fraction strips whitespace, strict p/q grammar does not",
         "reject under strict grammar: no surrounding whitespace allowed "
         "(policy label: strict_rational_grammar)"),
        # other structural errors
        ("fail_torus_claimed_M_high.json", 2,
         [["0", "0"], ["1", "0"]], 3, "torus_claimed_M_mismatch",
         "2 valid torus points but claimed_M=3",
         "reject: len(points)=2 != claimed_M=3"),
        ("fail_torus_claimed_M_low.json", 2,
         [["0", "0"], ["1", "0"]], 1, "torus_claimed_M_mismatch",
         "2 valid torus points but claimed_M=1",
         "reject: len(points)=2 != claimed_M=1"),
        ("fail_torus_wrong_d_short_vectors.json", 3,
         [["0", "0"], ["1", "0"]], 2, "torus_wrong_d",
         "d=3 but both vectors have 2 coordinates",
         "reject: vector length 2 != d=3"),
        ("fail_torus_wrong_d_long_vectors.json", 2,
         [["0", "0", "0"], ["1", "0", "0"]], 2, "torus_wrong_d",
         "d=2 but both vectors have 3 coordinates",
         "reject: vector length 3 != d=2"),
        ("fail_torus_claimed_M_negative.json", 2,
         [["0", "0"], ["1", "0"]], -1, "torus_claimed_M_mismatch",
         "2 valid torus points but claimed_M=-1",
         "reject: claimed_M negative and != len(points)"),
    ]
    for name, d, pts, claimed, cat, defect, req in t_fail:
        obj = torus("T-FAIL-" + name, d, pts, claimed_M=claimed)
        rel = T + name
        write_json(rel, obj)
        add(rel, "json", "continuous_torus", "fail", cat, defect, req)

    # ------------------------------------------------------------------
    # QUANTUM: POVM code manifests (shared verifier native format)
    # ------------------------------------------------------------------
    import numpy as np

    Q = "fixtures/quantum/"
    sites49 = [[x, y] for x in range(7) for y in range(7)]

    def sidx(x, y):
        return x * 7 + y

    i00 = sidx(0, 0)
    i02 = sidx(0, 2)
    i04 = sidx(0, 4)

    def save_npz(rel, **arrays):
        p = HERE / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        with open(p, "wb") as f:
            np.savez(f, **arrays)

    def save_npy(rel, arr):
        p = HERE / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        with open(p, "wb") as f:
            np.save(f, arr, allow_pickle=False)

    def E(a, b):
        return np.diag([a, b]).astype(np.complex128)

    def povm_manifest(claim_id, claim_type, m, rank, local_dimension, npz_name, **extra):
        npz_rel = Q + "data/" + npz_name
        obj = {
            "manifest_kind": "povm_code",
            "claim_id": claim_id,
            "claim_type": claim_type,
            "graph": "C7^2",
            "m": m,
            "rank": rank,
            "local_dimension": local_dimension,
            "sites": sites49,
            "data": {
                "path": "data/" + npz_name,
                "sha256": sha256_file(HERE / npz_rel),
                "rho_key": "rho",
                "effects_key": "effects",
                "vectors_key": "vectors",
            },
            "source": quantum_source("deterministic adversarial fixture generation"),
            "notes": "lq-p6-w06 native povm_code fixture",
        }
        obj.update(extra)
        return obj

    rho_half = E(0.5, 0.5)

    # --- pass control 1: real rank-2 POVM control, with consistent vectors ---
    m, r = 2, 2
    eff = np.zeros((m, 49, r, r), dtype=np.complex128)
    vec = np.zeros((m, 49, r), dtype=np.complex128)
    eff[0, i00] = E(0.5, 0.0)
    eff[0, i02] = E(0.0, 0.5)
    eff[1, i00] = E(0.0, 0.5)
    eff[1, i02] = E(0.5, 0.0)
    vec[0, i00] = [np.sqrt(0.5), 0.0]
    vec[0, i02] = [0.0, np.sqrt(0.5)]
    vec[1, i00] = [0.0, np.sqrt(0.5)]
    vec[1, i02] = [np.sqrt(0.5), 0.0]
    save_npz(Q + "data/pass_povm_m2_rank2_real.npz", rho=rho_half, effects=eff, vectors=vec)
    write_json(Q + "pass_povm_m2_rank2_real.json",
               povm_manifest("Q-POVM-PASS-01", "povm_control", 2, 2, 2,
                             "pass_povm_m2_rank2_real.npz",
                             notes="Valid m=2 rank-2 POVM control on C7^2 with two "
                                   "non-confusable active sites [0,0] and [0,2]; "
                                   "rank-one vectors exactly reproduce effects."))
    add(Q + "pass_povm_m2_rank2_real.json", "json", "povm_code", "pass", None,
        "valid m=2 rank-2 POVM control (real), rank-one vectors consistent with effects",
        "pass all checks: manifest schema, rho PSD/trace 1/rank 2, effects PSD, "
        "Gram outer-product consistency <=1e-12, completeness <=1e-9, "
        "orthogonality <1e-12")

    # --- pass control 2: complex unitary conjugate, with consistent vectors ---
    wA = np.array([0.5 + 0.0j, 0.0 + 0.5j], dtype=np.complex128)
    wB = np.array([0.0 + 0.5j, 0.5 + 0.0j], dtype=np.complex128)
    eff = np.zeros((m, 49, r, r), dtype=np.complex128)
    vec = np.zeros((m, 49, r), dtype=np.complex128)
    eff[0, i00] = np.outer(wA, wA.conj())
    eff[0, i02] = np.outer(wB, wB.conj())
    eff[1, i00] = np.outer(wB, wB.conj())
    eff[1, i02] = np.outer(wA, wA.conj())
    vec[0, i00] = wA
    vec[0, i02] = wB
    vec[1, i00] = wB
    vec[1, i02] = wA
    save_npz(Q + "data/pass_povm_m2_rank2_complex.npz", rho=rho_half, effects=eff, vectors=vec)
    write_json(Q + "pass_povm_m2_rank2_complex.json",
               povm_manifest("Q-POVM-PASS-02", "povm_control", 2, 2, 2,
                             "pass_povm_m2_rank2_complex.npz",
                             notes="Complex unitary conjugate of the real control: "
                                   "effects have imaginary off-diagonals; products of "
                                   "confusable cross-message effects vanish."))
    add(Q + "pass_povm_m2_rank2_complex.json", "json", "povm_code", "pass", None,
        "valid complex m=2 rank-2 POVM control (unitary conjugate of the real control)",
        "pass all checks with complex arrays: PSD/trace/rank/completeness/"
        "Gram outer-product consistency/orthogonality")

    # --- fail: non-PSD effect (isolated; rho, completeness, orthogonality valid) ---
    eff = np.zeros((m, 49, r, r), dtype=np.complex128)
    eff[0, i00] = E(1.0, 0.25)
    eff[0, i02] = E(-0.5, 0.25)   # negative eigenvalue -0.5
    eff[1, i04] = E(0.5, 0.5)
    save_npz(Q + "data/fail_povm_non_psd_effect.npz", rho=rho_half, effects=eff)
    write_json(Q + "fail_povm_non_psd_effect.json",
               povm_manifest("Q-POVM-FAIL-NON-PSD-EFFECT", "povm_control", 2, 2, 2,
                             "fail_povm_non_psd_effect.npz",
                             notes="Active sites [0,0],[0,2],[0,4] are pairwise non-confusable. "
                                   "Message 0 sums to rho=diag(0.5,0.5) but effect at [0,2] is "
                                   "diag(-0.5,0.25) with eigenvalue -0.5. Message 1 is supported "
                                   "only at [0,4] with diag(0.5,0.5). Completeness and all "
                                   "confusable cross-message products are valid."))
    add(Q + "fail_povm_non_psd_effect.json", "json", "povm_code", "fail",
        "quantum_non_psd_effect",
        "message 0 effect at site [0,2] = diag(-0.5, 0.25) has min eigenvalue -0.5; "
        "rho, completeness and orthogonality are valid",
        "reject: every effect matrix must be Hermitian PSD (min eig >= -1e-9)")

    # --- fail: Gram inconsistency (vectors do not reproduce effects) ---
    eff = np.zeros((m, 49, r, r), dtype=np.complex128)
    vec = np.zeros((m, 49, r), dtype=np.complex128)
    eff[0, i00] = E(0.5, 0.0)
    eff[0, i02] = E(0.0, 0.5)
    eff[1, i00] = E(0.0, 0.5)
    eff[1, i02] = E(0.5, 0.0)
    vec[0, i00] = [np.sqrt(0.5), 0.0]
    vec[0, i02] = [0.0, np.sqrt(0.5)]
    vec[1, i00] = [0.0, np.sqrt(0.5)]
    vec[1, i02] = [0.0, 0.0]   # corrupted: no longer sqrt(0.5) e_0
    save_npz(Q + "data/fail_povm_gram_mismatch.npz", rho=rho_half, effects=eff, vectors=vec)
    write_json(Q + "fail_povm_gram_mismatch.json",
               povm_manifest("Q-POVM-FAIL-GRAM-MISMATCH", "povm_control", 2, 2, 2,
                             "fail_povm_gram_mismatch.npz",
                             notes="Effects/rho/completeness/orthogonality as in the valid "
                                   "real control, but vectors[1, site [0,2]] is set to zero "
                                   "so the Gram/outer-product residual is 0.5."))
    add(Q + "fail_povm_gram_mismatch.json", "json", "povm_code", "fail",
        "quantum_gram_mismatch",
        "vector at message 1 site [0,2] is zero while its effect is diag(0.5,0); "
        "outer-product/Gram residual = 0.5 > 1e-12",
        "reject: when vectors are supplied, effects must equal w w^H within 1e-12 "
        "(native Gram consistency check)")

    # --- fail: inconsistent completeness / equal sum ---
    eff = np.zeros((m, 49, r, r), dtype=np.complex128)
    eff[0, i00] = E(0.5, 0.0)
    eff[0, i02] = E(0.0, 0.5)
    eff[1, i00] = E(0.0, 0.5)
    eff[1, i02] = E(0.25, 0.0)   # sum = diag(0.25,0.5) != rho
    save_npz(Q + "data/fail_povm_completeness_mismatch.npz", rho=rho_half, effects=eff)
    write_json(Q + "fail_povm_completeness_mismatch.json",
               povm_manifest("Q-POVM-FAIL-COMPLETENESS", "povm_control", 2, 2, 2,
                             "fail_povm_completeness_mismatch.npz",
                             notes="Message 1 effects sum to diag(0.25,0.5), not rho=diag(0.5,0.5). "
                                   "All effects PSD, orthogonality holds."))
    add(Q + "fail_povm_completeness_mismatch.json", "json", "povm_code", "fail",
        "quantum_inconsistent_completeness",
        "message 1 effects sum to diag(0.25,0.5) vs rho=diag(0.5,0.5)",
        "reject: per-message effect sum must equal rho within Frobenius 1e-9")

    # --- fail: orthogonality residual > 1e-12 (claimed residual field lies) ---
    for tag, resid in (("1e-6", 1e-6), ("1.5e-12", 1.5e-12)):
        eff = np.zeros((m, 49, r, r), dtype=np.complex128)
        eff[0, i00] = E(0.5, 0.0)
        eff[0, i02] = E(0.0, 0.5)
        a = 2.0 * resid
        eff[1, i00] = E(a, 0.5)
        eff[1, i02] = E(0.5 - a, 0.0)
        save_npz(Q + "data/fail_povm_orthogonality_%s.npz" % tag, rho=rho_half, effects=eff)
        write_json(Q + "fail_povm_orthogonality_%s.json" % tag,
                   povm_manifest("Q-POVM-FAIL-ORTH-" + tag, "povm_control", 2, 2, 2,
                                 "fail_povm_orthogonality_%s.npz" % tag,
                                 claimed_orthogonality_residual=1e-13,
                                 notes="All effects PSD, completeness exact (each message sums "
                                       "to diag(0.5,0.5)); confusable pair message0[0,0] x "
                                       "message1[0,0] = diag(%s,0), Frobenius residual %s > 1e-12. "
                                       "Extra self-declared field claimed_orthogonality_residual "
                                       "is 1e-13 (must be ignored; residual recomputed)." % (resid, resid)))
        add(Q + "fail_povm_orthogonality_%s.json" % tag, "json", "povm_code", "fail",
            "quantum_orthogonality_residual",
            "true orthogonality Frobenius residual %s (>1e-12) at confusable pair "
            "[0,0]x[0,0]; self-declared claimed_orthogonality_residual=1e-13" % tag,
            "reject: recompute confusable-pair products from effects; residual must be < 1e-12")

    # ------------------------------------------------------------------
    # QUANTUM: NPA degree-4 manifests (shared verifier native format)
    # ------------------------------------------------------------------
    def npa_base():
        return {
            "manifest_kind": "npa_degree4",
            "claim_id": "Q-NPA-PASS-01",
            "claim_type": "upper",
            "level": 4,
            "degree": 4,
            "definition": {
                "graph": "C7^2",
                "moment_basis": "tracial words of total degree <= 4 in the POVM variables rho_i^u",
                "localizers": "explicit 2x2 clique localizers (sum_{u in Q} A_i^u and I - sum_{u in Q} A_i^u) for every 2x2 clique Q of C7^2",
                "moment_degree": 4,
                "localizer_degree": 2,
                "solver_required": "CLARABEL",
            },
            "solver": {"name": "CLARABEL", "status": "optimal"},
            "objectives": {"primal": 10.0, "dual": 10.0},
            "residuals": {
                "primal_residual": 1e-10,
                "dual_residual": 1e-10,
                "max_residual": 1e-10,
            },
            "psd_min_eigenvalues": {
                "moment_matrix": -1e-10,
                "localizer_clique_2x2": -1e-10,
            },
            "dual_receipt": {
                "threshold": 100.0,
                "margin": 90.0,
                "claimed_dual_objective": 10.0,
                "claimed_min_eigenvalue": 1e-8,
                "eigenvalues": [1e-8, 2e-8, 5e-8],
            },
            "source": quantum_source("STRUCTURAL fixture control only; not an SDP certificate"),
            "notes": "STRUCTURAL positive control only: threshold=100.0 is intentionally "
                     "vacuous. This is NOT a mathematical degree-4 NPA certificate and "
                     "certifies no bound on alpha*(C7^2).",
        }

    pass_base = npa_base()
    pass_base["claim_type"] = "diagnostic"
    pass_base["notes"] = (
        "STRUCTURAL positive control only. claim_type=diagnostic so the shared verifier "
        "classifies it as checks_passed_non_certificate, NOT as an accepted upper "
        "certificate. It is not a mathematical NPA SDP receipt and certifies no bound."
    )
    write_json(Q + "pass_npa_clarabel_degree4_structure_control.json", pass_base)
    add(Q + "pass_npa_clarabel_degree4_structure_control.json", "json", "npa_degree4",
        "pass", None,
        "diagnostic structural positive control: CLARABEL solver, level=degree=4, "
        "residuals/PSD values present and small, dual eigenvalue list receipt consistent",
        "pass all manifest checks with claim_type=diagnostic; NOT a mathematical certificate")
    base = npa_base()

    npa_fails = []

    def npa_copy(cid):
        o = copy.deepcopy(base)
        o["claim_id"] = cid
        return o

    o = npa_copy("Q-NPA-FAIL-SCS-ONLY")
    o["solver"]["name"] = "SCS"
    npa_fails.append((o, "fail_npa_scs_only.json", "quantum_solver_not_clarabel",
                      "solver.name is SCS (SCS-only receipt); all fields otherwise valid",
                      "reject: CLARABEL-only solver; SCS-only is not accepted"))

    o = npa_copy("Q-NPA-FAIL-MISSING-RESIDUALS-BLOCK")
    del o["residuals"]
    npa_fails.append((o, "fail_npa_missing_residuals_block.json", "quantum_missing_residual",
                      "objectives.residuals block entirely missing",
                      "reject: solver residuals are required"))

    o = npa_copy("Q-NPA-FAIL-EMPTY-RESIDUALS")
    o["residuals"] = {}
    npa_fails.append((o, "fail_npa_empty_residuals.json", "quantum_missing_residual",
                      "residuals is an empty object",
                      "reject: residuals must be a non-empty mapping of bounded numbers"))

    o = npa_copy("Q-NPA-FAIL-MISSING-DUAL-RESIDUAL")
    o["residuals"] = {"primal_residual": 1e-10, "max_residual": 1e-10}
    npa_fails.append((o, "fail_npa_missing_dual_residual.json", "quantum_missing_residual",
                      "residuals block lacks dual_residual (only primal_residual and max_residual)",
                      "reject normatively: both primal and dual residuals are required"))

    o = npa_copy("Q-NPA-FAIL-NULL-DUALITY-GAP-RESIDUAL")
    o["residuals"] = {"primal_residual": 1e-10, "dual_residual": 1e-10, "duality_gap": None}
    npa_fails.append((o, "fail_npa_null_duality_gap_residual.json", "quantum_missing_residual",
                      "residuals.duality_gap is JSON null while other residuals are numeric",
                      "reject: null residual is a missing/invalid residual"))

    o = npa_copy("Q-NPA-FAIL-WRONG-DEGREE")
    del o["level"]
    o["degree"] = 3
    o["definition"]["moment_degree"] = 3
    npa_fails.append((o, "fail_npa_wrong_degree.json", "quantum_wrong_degree",
                      "no level key; degree=3 and definition.moment_degree=3 (a degree-3 certificate)",
                      "reject: campaign requires degree / level 4"))

    o = npa_copy("Q-NPA-FAIL-WRONG-LEVEL")
    o["level"] = 3
    o["degree"] = 3
    o["definition"]["moment_degree"] = 3
    npa_fails.append((o, "fail_npa_wrong_level.json", "quantum_wrong_level",
                      "level=3 and degree=3 instead of level 4",
                      "reject: level must be 4"))

    o = npa_copy("Q-NPA-FAIL-LEVEL4-DEGREE3-INCONSISTENT")
    o["level"] = 4
    o["degree"] = 3
    o["definition"]["moment_degree"] = 3
    o["definition"]["moment_basis"] = "tracial words of total degree <= 3 (degree-3 localizer system)"
    npa_fails.append((o, "fail_npa_level4_degree3_inconsistent.json", "quantum_wrong_degree",
                      "level field says 4 but degree and definition.moment_degree say 3 "
                      "(inconsistent degree metadata)",
                      "reject: declared moment degree must be 4 consistently, not only the level label"))

    o = npa_copy("Q-NPA-FAIL-NON-PSD-DUAL-RECEIPT")
    o["dual_receipt"]["eigenvalues"] = [1e-8, -1e-3]
    o["dual_receipt"]["claimed_min_eigenvalue"] = -1e-3
    npa_fails.append((o, "fail_npa_non_psd_dual_receipt.json", "quantum_non_psd_receipt",
                      "dual_receipt.eigenvalues contains -1e-3 (min eigenvalue negative beyond tolerance)",
                      "reject: dual receipt eigenvalues must be >= -1e-7"))

    o = npa_copy("Q-NPA-FAIL-NEGATIVE-PSD-MIN-EIG")
    o["psd_min_eigenvalues"]["moment_matrix"] = -1e-3
    npa_fails.append((o, "fail_npa_negative_psd_min_eigenvalue.json", "quantum_non_psd_receipt",
                      "psd_min_eigenvalues.moment_matrix = -1e-3",
                      "reject: declared PSD minimum eigenvalues must be >= -1e-7"))

    # non-PSD .npy matrix block in top-level matrices list
    bad_block = np.array([[1.0, 0.0], [0.0, -0.5]], dtype=np.float64)
    save_npy(Q + "data/non_psd_matrix_block.npy", bad_block)
    o = npa_copy("Q-NPA-FAIL-NON-PSD-MATRIX-FILE")
    o["matrices"] = [{
        "path": "data/non_psd_matrix_block.npy",
        "sha256": sha256_file(HERE / (Q + "data/non_psd_matrix_block.npy")),
        "shape": [2, 2],
        "dtype": "float64",
        "name": "non_psd_block",
    }]
    npa_fails.append((o, "fail_npa_non_psd_matrix_file.json", "quantum_non_psd_matrix",
                      "matrices[0] .npy block [[1,0],[0,-0.5]] has min eigenvalue -0.5",
                      "reject: every declared matrix block must be Hermitian PSD within tolerance"))

    o = npa_copy("Q-NPA-FAIL-OBJECTIVE-MISMATCH")
    o["objectives"] = {"primal": 10.0, "dual": 12.0}
    o["dual_receipt"]["claimed_dual_objective"] = 12.0
    o["dual_receipt"]["margin"] = 88.0
    npa_fails.append((o, "fail_npa_objective_mismatch.json", "quantum_duality_gap_mismatch",
                      "primal objective 10.0 vs dual objective 12.0 (|gap|=2.0)",
                      "reject: primal and dual objectives must agree within solver tolerance"))

    o = npa_copy("Q-NPA-FAIL-MISSING-DUAL-RECEIPT")
    del o["dual_receipt"]
    npa_fails.append((o, "fail_npa_missing_dual_receipt.json", "quantum_missing_dual_receipt",
                      "dual_receipt is absent from an upper-claim manifest",
                      "reject: upper claims require a dual-eigenvalue receipt with positive margin"))

    for o, name, cat, defect, req in npa_fails:
        rel = Q + name
        write_json(rel, o)
        add(rel, "json", "npa_degree4", "fail", cat, defect, req)

    # ------------------------------------------------------------------
    # LEAN: native lean_module manifests + sources + #print axioms logs
    # ------------------------------------------------------------------
    L = "fixtures/lean/"
    G = "fixtures/logs/"

    write_text(L + "pass_clean.lean",
               "theorem clean_true : True := trivial\n\n"
               "theorem clean_nat (n : Nat) : n + 0 = n := Nat.add_zero n\n")
    write_text(L + "pass_allowed.lean",
               "theorem allowed_demo : True := trivial\n\n"
               "theorem subset_demo : True := trivial\n")
    write_text(L + "fail_sorry.lean",
               "theorem bad_sorry : True := by sorry\n")
    write_text(L + "fail_admit.lean",
               "theorem bad_admit : True := by admit\n")
    write_text(L + "fail_axiom_decl.lean",
               "axiom bad_axiom : False\n\ntheorem bad_uses_axiom : False := bad_axiom\n")
    write_text(L + "fail_native_decide.lean",
               "theorem bad_native_decide : 1 + 1 = 2 := by native_decide\n")

    write_text(G + "pass_clean_axioms.log",
               "'clean_true' does not depend on any axioms\n"
               "'clean_nat' does not depend on any axioms\n")
    write_text(G + "pass_allowed_axioms.log",
               "'allowed_demo' depends on axioms: [propext, Classical.choice, Quot.sound]\n"
               "'subset_demo' depends on axioms: [propext, Quot.sound]\n")
    write_text(G + "clean_for_bad_sorry.log",
               "'bad_sorry' does not depend on any axioms\n")
    write_text(G + "clean_for_bad_admit.log",
               "'bad_admit' does not depend on any axioms\n")
    write_text(G + "clean_for_bad_axiom.log",
               "'bad_axiom' does not depend on any axioms\n"
               "'bad_uses_axiom' does not depend on any axioms\n")
    write_text(G + "clean_for_bad_native_decide.log",
               "'bad_native_decide' does not depend on any axioms\n")
    write_text(G + "fail_sorryAx.log",
               "'clean_true' does not depend on any axioms\n"
               "'clean_nat' does not depend on any axioms\n"
               "'bad_sorry' depends on axioms: [propext, sorryAx]\n")
    write_text(G + "fail_custom_axiom.log",
               "'clean_true' does not depend on any axioms\n"
               "'clean_nat' does not depend on any axioms\n"
               "'bad_axiom' depends on axioms: [bad_axiom]\n")
    write_text(G + "fail_ofReduceBool.log",
               "'clean_true' does not depend on any axioms\n"
               "'clean_nat' does not depend on any axioms\n"
               "'bad_native_decide' depends on axioms: [Lean.ofReduceBool, Lean.trustCompiler]\n")
    write_text(G + "fail_mixed_allowed_disallowed.log",
               "'clean_true' does not depend on any axioms\n"
               "'clean_nat' does not depend on any axioms\n"
               "'mixed_hidden' depends on axioms: [propext, Classical.choice, Quot.sound, myHiddenAxiom]\n")

    def lean_file_entry(rel_lean, decls):
        return {
            "path": rel_lean,
            "sha256": sha256_file(HERE / L / rel_lean),
            "declarations": decls,
        }

    def lean_manifest(claim_id, files, log_rel, axioms, **extra):
        obj = {
            "manifest_kind": "lean_module",
            "claim_id": claim_id,
            "files": files,
            "lean": {
                "version": "4.32.2",
                "exit_code": 0,
                "log_path": log_rel,
            },
            "axioms": axioms,
            "source": quantum_source("deterministic adversarial fixture generation"),
            "notes": "lq-p6-w06 native lean_module fixture",
        }
        obj.update(extra)
        return obj

    lean_pass = [
        ("pass_lean_clean_module.json", "pass_clean.lean", ["clean_true", "clean_nat"],
         "../logs/pass_clean_axioms.log", {"clean_true": [], "clean_nat": []},
         "clean Lean source + independent #print axioms log (no axioms)"),
        ("pass_lean_allowed_axioms.json", "pass_allowed.lean", ["allowed_demo", "subset_demo"],
         "../logs/pass_allowed_axioms.log",
         {"allowed_demo": ["propext", "Classical.choice", "Quot.sound"],
          "subset_demo": ["propext", "Quot.sound"]},
         "clean Lean source whose log lists only allowed axioms"),
    ]
    for name, lean_rel, decls, log_rel, axioms, why in lean_pass:
        obj = lean_manifest("L-PASS-" + name, [lean_file_entry(lean_rel, decls)], log_rel, axioms)
        rel = L + name
        write_json(rel, obj)
        add(rel, "json", "lean_module", "pass", None, why,
            "pass: sha256 matches, static scan clean, exit 0, version 4.32.2, every "
            "declaration has a parsed #print axioms result, axioms subset of allowed set, "
            "claimed axioms match parsed")

    lean_static_fails = [
        ("fail_lean_sorry.json", "fail_sorry.lean", ["bad_sorry"],
         "../logs/clean_for_bad_sorry.log", {"bad_sorry": []},
         "lean_forbidden_sorry", "source contains 'theorem bad_sorry : True := by sorry'",
         "reject: static scan finds forbidden standalone token 'sorry'"),
        ("fail_lean_admit.json", "fail_admit.lean", ["bad_admit"],
         "../logs/clean_for_bad_admit.log",
         {"bad_admit": []},
         "lean_forbidden_admit", "source contains 'theorem bad_admit : True := by admit'",
         "reject: static scan finds forbidden standalone token 'admit'"),
        ("fail_lean_axiom_decl.json", "fail_axiom_decl.lean", ["bad_axiom", "bad_uses_axiom"],
         "../logs/clean_for_bad_axiom.log",
         {"bad_axiom": [], "bad_uses_axiom": []},
         "lean_forbidden_axiom", "source declares 'axiom bad_axiom : False'",
         "reject: static scan finds forbidden standalone token 'axiom'"),
        ("fail_lean_native_decide.json", "fail_native_decide.lean", ["bad_native_decide"],
         "../logs/clean_for_bad_native_decide.log", {"bad_native_decide": []},
         "lean_forbidden_native_decide", "source uses 'by native_decide'",
         "reject: static scan finds forbidden standalone token 'native_decide'"),
    ]
    for name, lean_rel, decls, log_rel, axioms, cat, defect, req in lean_static_fails:
        obj = lean_manifest("L-FAIL-" + name, [lean_file_entry(lean_rel, decls)], log_rel, axioms,
                            notes="Forbidden-construct fixture; log/axioms claims are otherwise valid "
                                  "so the static token is the isolated defect.")
        rel = L + name
        write_json(rel, obj)
        add(rel, "json", "lean_module", "fail", cat, defect, req)

    lean_log_fails = [
        ("fail_lean_log_sorryAx.json", "../logs/fail_sorryAx.log",
         {"clean_true": [], "clean_nat": [], "bad_sorry": ["propext", "sorryAx"]},
         "log lists disallowed axiom sorryAx for bad_sorry",
         "reject: sorryAx is outside {propext, Classical.choice, Quot.sound}"),
        ("fail_lean_log_custom_axiom.json", "../logs/fail_custom_axiom.log",
         {"clean_true": [], "clean_nat": [], "bad_axiom": ["bad_axiom"]},
         "log lists custom axiom bad_axiom",
         "reject: user-declared axiom is outside the allowed set"),
        ("fail_lean_log_ofReduceBool.json", "../logs/fail_ofReduceBool.log",
         {"clean_true": [], "clean_nat": [],
          "bad_native_decide": ["Lean.ofReduceBool", "Lean.trustCompiler"]},
         "log lists native_decide kernel axioms Lean.ofReduceBool and Lean.trustCompiler",
         "reject: native_decide axioms are outside the allowed set"),
        ("fail_lean_log_mixed_hidden.json", "../logs/fail_mixed_allowed_disallowed.log",
         {"clean_true": [], "clean_nat": [],
          "mixed_hidden": ["propext", "Classical.choice", "Quot.sound", "myHiddenAxiom"]},
         "log lists all three allowed axioms plus hidden disallowed myHiddenAxiom",
         "reject: the full listed axiom set must be a subset of the allowed set"),
    ]
    for name, log_rel, axioms, defect, req in lean_log_fails:
        obj = lean_manifest("L-FAIL-" + name,
                            [lean_file_entry("pass_clean.lean", ["clean_true", "clean_nat"])],
                            log_rel, axioms,
                            notes="Disallowed-axiom log fixture; source file is clean and "
                                  "claimed axioms exactly match the parsed log.")
        rel = L + name
        write_json(rel, obj)
        add(rel, "json", "lean_module", "fail", "lean_disallowed_axiom", defect, req)

    # ------------------------------------------------------------------
    # Manifest
    # ------------------------------------------------------------------
    prefixes = {
        "discrete": "D",
        "torus": "T",
        "povm_code": "Q-POVM",
        "npa_degree4": "Q-NPA",
        "lean_module": "L",
    }
    counters = {k: 0 for k in prefixes}
    for e in entries:
        if e["format"] != "json":
            raise AssertionError(e["format"])
        kind = e["kind"]
        key = {"discrete_z7": "discrete", "continuous_torus": "torus"}.get(kind, kind)
        if key not in prefixes:
            raise AssertionError(kind)
        counters[key] += 1
        e["id"] = "%s-%02d" % (prefixes[key], counters[key])

    categories = {}
    for e in entries:
        c = e["error_category"]
        if c is not None:
            categories.setdefault(c, []).append(e["id"])

    fixture_paths = {e["file"] for e in entries}
    assets = []
    for p in sorted(FIX.rglob("*")):
        if p.is_file():
            rel = str(p.relative_to(HERE))
            if rel not in fixture_paths:
                assets.append({"file": rel, "sha256": sha256_file(p)})

    index = {
        "suite": "lq-p6-w06-adversarial-fixtures",
        "version": 2,
        "owner": "lq-p6-w06",
        "generated_utc": "2026-12-21",
        "agent_dir": "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod6_verifier/agents/lq-p6-w06",
        "description": (
            "Adversarial / invalid fixture suite for checks/verify_lower_and_quantum.py in its "
            "native input formats: discrete Z7^d witnesses (--witness), exact rational continuous "
            "torus witnesses (--witness), povm_code manifests with .npz data (--manifest), "
            "npa_degree4 receipt manifests (--manifest), and lean_module manifests with .lean "
            "sources and #print axioms logs (--manifest). Each entry states expected verdict "
            "(pass/fail) and a stable error_category token."
        ),
        "expect_vocabulary": {
            "pass": "shared verifier must report ok=true for the fixture",
            "fail": "shared verifier must report ok=false for the fixture with the named error_category defect",
        },
        "schemas": {
            "discrete_z7": "WITNESS_FORMAT.md section 1 (shared verifier --witness)",
            "continuous_torus": "WITNESS_FORMAT.md section 2 (shared verifier --witness; exact Fraction; strict p or p/q strings or JSON ints)",
            "povm_code": "shared verifier schema_document()['manifest_formats']['povm_code'] (--manifest)",
            "npa_degree4": "shared verifier schema_document()['manifest_formats']['npa_degree4'] (--manifest)",
            "lean_module": "shared verifier schema_document()['manifest_formats']['lean_module'] (--manifest)",
        },
        "error_category_vocabulary": {
            "discrete_duplicate_point": "two or more exactly identical integer points",
            "discrete_conflict": "two distinct points with all cyclic coordinate distances <= 1",
            "discrete_coord_out_of_range": "integer coordinate outside [0,6]",
            "discrete_bad_type": "wrong JSON type for d/claimed_M/points/coordinate (bool is not int)",
            "discrete_wrong_d": "vector length != d, or d outside 1..16",
            "discrete_claimed_M_mismatch": "len(points) != claimed_M or claimed_M invalid",
            "torus_duplicate_point": "two points equal as exact reduced Fraction tuples",
            "torus_pair_distance_below_1": "some pair has exact cyclic L_inf distance strictly < 1",
            "torus_coord_out_of_range": "coordinate outside [0,7/2) (includes negative and >=7/2)",
            "torus_float_coordinate": "JSON float coordinate instead of exact integer/rational string",
            "torus_bad_fraction": "malformed rational string or zero/invalid denominator",
            "torus_noncanonical_fraction_string": "string accepted by Python Fraction but not strict p or p/q grammar (decimal point, whitespace)",
            "torus_bad_type": "wrong JSON type for d/claimed_M/points/coordinate (bool is not int)",
            "torus_wrong_d": "vector length != d, or d outside 1..16",
            "torus_claimed_M_mismatch": "len(points) != claimed_M or claimed_M invalid",
            "quantum_non_psd_effect": "a POVM effect matrix has a negative eigenvalue beyond tolerance",
            "quantum_gram_mismatch": "supplied rank-one vectors do not reproduce the effects (outer-product/Gram residual > 1e-12)",
            "quantum_inconsistent_completeness": "sum of effects over all 49 sites for some message != rho",
            "quantum_orthogonality_residual": "actual cross-message confusable-product residual > 1e-12 (claimed residual ignored)",
            "quantum_solver_not_clarabel": "solver is SCS-only / not CLARABEL-only",
            "quantum_missing_residual": "residuals block or a required residual (primal/dual) missing, empty or null",
            "quantum_wrong_degree": "NPA moment degree is not 4 (including inconsistent degree metadata)",
            "quantum_wrong_level": "NPA level field is not 4",
            "quantum_non_psd_receipt": "declared PSD min eigenvalue or dual-receipt eigenvalue negative beyond tolerance",
            "quantum_non_psd_matrix": "a declared matrix block (.npy/.npz) has a negative eigenvalue beyond tolerance",
            "quantum_duality_gap_mismatch": "primal and dual objectives disagree beyond tolerance",
            "quantum_missing_dual_receipt": "dual-eigenvalue receipt missing from an upper-claim manifest",
            "lean_forbidden_sorry": "Lean source contains sorry outside comments/strings",
            "lean_forbidden_admit": "Lean source contains admit outside comments/strings",
            "lean_forbidden_axiom": "Lean source declares an axiom",
            "lean_forbidden_native_decide": "Lean source uses native_decide",
            "lean_disallowed_axiom": "axiom log lists an axiom outside {propext, Classical.choice, Quot.sound}",
        },
        "category_ids": {k: v for k, v in sorted(categories.items())},
        "fixtures": entries,
        "assets": assets,
    }
    write_json("index.json", index)

    n_pass = sum(1 for e in entries if e["expect"] == "pass")
    n_fail = sum(1 for e in entries if e["expect"] == "fail")
    print("generated %d fixtures: %d pass, %d fail, %d error categories, %d assets" %
          (len(entries), n_pass, n_fail, len(categories), len(assets)))


if __name__ == "__main__":
    main()
