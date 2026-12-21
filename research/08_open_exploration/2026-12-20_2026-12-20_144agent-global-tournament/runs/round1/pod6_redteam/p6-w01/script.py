#!/usr/bin/env python3
"""Independent Species-2 gate reimplementation and adversarial test matrix.

This script is deliberately independent of checks/verify_candidate.py:
it never imports the shared verifier or any candidate evaluator.  The shared
verifier is invoked only as a black-box subprocess on synthetic candidate
directories created in a TemporaryDirectory.

Two independent verdicts are reported for every candidate:

  * strict     -- exact rational arithmetic on the reported JSON decimal
                  literals against high-precision values of sqrt(5),
                  vartheta(C7) and 1+sec(pi/7), with no tolerance.
  * tolerance  -- the same exact comparison, relaxed by the tolerances stated
                  in the shared gate: 1e-12 on Gate-1/Gate-2 inequalities and
                  1e-9 on complement duality.  Gate-3 strict inequalities get
                  no slack.

The shared verifier's own verdict and failed-check list are recorded for every
case and every disagreement is reported in the final JSON summary.
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import sys
import tempfile
from decimal import Decimal, getcontext, localcontext
from fractions import Fraction
from pathlib import Path

# Wide enough that every exact decimal product used in the fixtures is exact.
getcontext().prec = 400

SPECIES2_KEYS = (
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "C5",
    "C7",
    "Cbar7",
    "C5_sq",
    "C7_sq",
    "C7_x_Cbar7",
)

EPS_INEQ = Fraction(1, 10**12)      # shared gate: 1e-12 on Gate-1/Gate-2
EPS_DUALITY = Fraction(1, 10**9)    # shared gate: 1e-9 on complement duality


# ---------------------------------------------------------------------------
# High-precision constants (computed here, not copied from the shared gate)
# ---------------------------------------------------------------------------

def _high_precision_constants() -> dict:
    """Compute sqrt(5), vartheta(C7), 1+sec(pi/7) to ~200 digits."""
    with localcontext() as ctx:
        ctx.prec = 220

        def atan_inv(n: int) -> Decimal:
            n_dec = Decimal(n)
            x = Decimal(1) / n_dec
            term = x
            total = term
            k = 1
            n2 = n_dec * n_dec
            while True:
                term = -term / n2
                k += 2
                add = term / k
                if add == 0:
                    break
                total += add
            return total

        pi = Decimal(4) * (Decimal(4) * atan_inv(5) - atan_inv(239))
        x = pi / Decimal(7)
        term = Decimal(1)
        total = term
        k = 0
        x2 = x * x
        while True:
            term = -term * x2 / Decimal((k + 1) * (k + 2))
            k += 2
            if term == 0:
                break
            total += term
        cos_pi_7 = total
        vartheta = Decimal(7) * cos_pi_7 / (Decimal(1) + cos_pi_7)
        one_plus_sec = Decimal(1) + Decimal(1) / cos_pi_7
        sqrt5 = Decimal(5).sqrt()

        # Cross-check the exact identity vartheta(C7)*(1+sec(pi/7)) = 7.
        identity_residual = abs(vartheta * one_plus_sec - Decimal(7))
        if identity_residual > Decimal("1e-180"):
            raise RuntimeError(f"high-precision identity check failed: {identity_residual}")

    return {
        "sqrt5_dec": sqrt5,
        "vartheta_C7_dec": vartheta,
        "one_plus_sec_dec": one_plus_sec,
        "pi_dec": pi,
        "cos_pi_7_dec": cos_pi_7,
        "sqrt5": Fraction(sqrt5),
        "vartheta_C7": Fraction(vartheta),
        "one_plus_sec": Fraction(one_plus_sec),
    }


CONSTANTS = _high_precision_constants()
SQRT5 = CONSTANTS["sqrt5"]
VARTHETA = CONSTANTS["vartheta_C7"]
ONE_PLUS_SEC = CONSTANTS["one_plus_sec"]


# ---------------------------------------------------------------------------
# Parsing and independent exact checking
# ---------------------------------------------------------------------------

class NonFinite:
    """Marker for the non-standard JSON tokens NaN / Infinity / -Infinity."""

    def __init__(self, token: str) -> None:
        self.token = token

    def __repr__(self) -> str:  # pragma: no cover - diagnostic only
        return f"NonFinite({self.token!r})"


def parse_output_text(text: str) -> tuple[object | None, str | None]:
    """Parse evaluator stdout preserving the exact decimal literals."""
    try:
        obj = json.loads(
            text,
            parse_float=Decimal,
            parse_int=Decimal,
            parse_constant=NonFinite,
        )
    except Exception as exc:  # noqa: BLE001 - malformed stdout is a gate failure
        return None, f"{type(exc).__name__}: {exc}"
    if not isinstance(obj, dict):
        return None, "top-level JSON value is not an object"
    return obj, None


def normalize_species(raw: object) -> str | None:
    text = str(raw).strip().lower().replace("-", "_").replace(" ", "_")
    if text in {"species2", "species_2", "2", "multiplicative_functional", "multiplicative"}:
        return "species2"
    if text in {"species1", "species_1", "1", "d_asymptotic_obstruction", "d_asymptotic"}:
        return "species1"
    return None


def is_finite_real(x: object) -> bool:
    # With parse_int=parse_float=Decimal every JSON number (including huge
    # integers and overflow-range literals) is an exact Decimal.
    return isinstance(x, Decimal) and x.is_finite()


def to_fraction(x: Decimal) -> Fraction:
    return Fraction(x)


def frac_str(value: Fraction, digits: int = 30) -> str:
    if value == 0:
        return "0"
    with localcontext() as ctx:
        ctx.prec = digits
        dec = Decimal(value.numerator) / Decimal(value.denominator)
        return str(+dec)


def grade_parsed(
    obj: object | None,
    manifest_cid: str,
    eps_ineq: Fraction,
    eps_duality: Fraction,
) -> list[dict]:
    """Return the independent check list for parsed evaluator stdout.

    Check ids mirror the public gate vocabulary so failures are comparable;
    the logic and arithmetic are implemented here from the brief.
    """
    checks: list[dict] = []

    def add(cid: str, passed: bool, margin: Fraction | None = None) -> None:
        item: dict = {"id": cid, "passed": bool(passed)}
        if margin is not None:
            item["margin"] = frac_str(margin)
        checks.append(item)

    if obj is None:
        add("output.json", False)
        return checks
    add("output.json", True)
    add("output.species", normalize_species(obj.get("species")) == "species2")
    out_cid = obj.get("candidate_id")
    add("output.candidate_id", out_cid is None or out_cid == manifest_cid)

    values = obj.get("values")
    if not isinstance(values, dict):
        add("output.values", False)
        return checks

    add("output.values_present", all(k in values for k in SPECIES2_KEYS))
    if not all(k in values and is_finite_real(values[k]) for k in SPECIES2_KEYS):
        add("output.values_finite", False)
        return checks
    add("output.values_finite", True)

    v = {k: to_fraction(values[k]) for k in SPECIES2_KEYS}

    for m in (2, 3, 4):
        key = f"Kbar_{m}"
        margin = v[key] - Fraction(m)
        add(f"gate1.validity.{key}", margin + eps_ineq >= 0, margin)

    products = (
        ("C5_sq", "C5", "C5"),
        ("C7_sq", "C7", "C7"),
        ("C7_x_Cbar7", "C7", "Cbar7"),
    )
    for lhs_key, a_key, b_key in products:
        margin = v[a_key] * v[b_key] - v[lhs_key]
        add(f"gate1.submultiplicative.{lhs_key}", margin + eps_ineq >= 0, margin)

    margin_c5 = v["C5"] - SQRT5
    add("gate2.C5", margin_c5 + eps_ineq >= 0, margin_c5)

    # Gate 3 has no tolerance in the shared verifier: strict < and >.
    margin_c7 = VARTHETA - v["C7"]
    add("gate3.C7_below_vartheta", margin_c7 > 0, margin_c7)

    margin_cbar = v["Cbar7"] - ONE_PLUS_SEC
    add("gate3.Cbar7_above_vartheta", margin_cbar > 0, margin_cbar)

    margin_duality = v["C7"] * v["Cbar7"] - Fraction(7)
    add("complement_duality.C7_Cbar7", margin_duality + eps_duality >= 0, margin_duality)

    return checks


def failed_ids(checks: list[dict]) -> list[str]:
    return [c["id"] for c in checks if not c["passed"]]


def verdict(checks: list[dict]) -> dict:
    return {
        "passed": all(c["passed"] for c in checks),
        "failed_checks": failed_ids(checks),
        "checks": checks,
    }


# ---------------------------------------------------------------------------
# Synthetic candidate fixtures
# ---------------------------------------------------------------------------

REPO_ROOT = Path(__file__).resolve()
while not (REPO_ROOT / "lakefile.toml").is_file():
    if REPO_ROOT.parent == REPO_ROOT:
        raise RuntimeError("could not locate repository root containing lakefile.toml")
    REPO_ROOT = REPO_ROOT.parent

CAMPAIGN_ROOT = Path(__file__).resolve().parents[4]
SHARED_VERIFIER = CAMPAIGN_ROOT / "checks" / "verify_candidate.py"
if not SHARED_VERIFIER.is_file():
    raise RuntimeError(f"shared verifier not found: {SHARED_VERIFIER}")


def dec_text(value: Decimal) -> str:
    return str(value)


def sq(literal: str) -> str:
    return dec_text(Decimal(literal) * Decimal(literal))


def mul(a: str, b: str) -> str:
    return dec_text(Decimal(a) * Decimal(b))


BASE: dict[str, str] = {
    "Kbar_2": "2",
    "Kbar_3": "3",
    "Kbar_4": "4",
    "C5": "2.24",
    "C5_sq": sq("2.24"),
    "C7": "3.29",
    "C7_sq": sq("3.29"),
    "Cbar7": "2.13",
    "C7_x_Cbar7": mul("3.29", "2.13"),
}


def with_base(**overrides: str | None) -> dict[str, str]:
    values = dict(BASE)
    for key, value in overrides.items():
        if value is None:
            values.pop(key, None)
        else:
            values[key] = value
    return values


def make_output_text(values: dict[str, str], species: str = "species2") -> str:
    items = ", ".join(f"{json.dumps(k)}: {v}" for k, v in values.items())
    return f'{{"species": {json.dumps(species)}, "values": {{{items}}}}}'


def make_manifest(candidate_id: str) -> dict:
    return {
        "candidate_id": candidate_id,
        "species": "species2",
        "claim": "Synthetic Species-2 gate-test table; not a mathematical claim.",
        "definitions": "Synthetic nine-key numerical table used only to exercise the automated gate.",
        "script": "evaluate.py",
        "source": {"pod": "pod6_redteam", "agent": "pod6-redteam/p6-w01"},
        "novelty": {
            "closest_buckets": [1],
            "why_not_any_closed_bucket": (
                "Synthetic gate test fixture only; it proposes no mathematical object and "
                "therefore makes no claim about any closed bucket."
            ),
            "prior_art_queries": ["synthetic species-2 gate fixture"],
        },
    }


CASES: list[dict] = []


def add_case(
    cid: str,
    category: str,
    description: str,
    values: dict[str, str] | None = None,
    output_override: str | None = None,
    note: str = "",
) -> None:
    if (values is None) == (output_override is None):
        raise ValueError("provide exactly one of values or output_override")
    output_text = output_override if output_override is not None else make_output_text(values or {})
    CASES.append(
        {
            "id": cid,
            "category": category,
            "description": description,
            "output_text": output_text,
            "note": note,
        }
    )


# --- exact passes, equality boundaries, extreme magnitudes, permissiveness ---
add_case(
    "pass_exact_base",
    "exact_pass",
    "Exact rational base table: every Gate-1/2/3 inequality and duality holds, "
    "with Kbar equalities and all three submultiplicativity inequalities exactly tight.",
    with_base(),
)
add_case(
    "pass_duality_equality",
    "equality_boundary",
    "Complement duality is exactly tight: C7=2.8, Cbar7=2.5, C7*Cbar7=7.0.",
    with_base(C7="2.8", C7_sq=sq("2.8"), Cbar7="2.5", C7_x_Cbar7=mul("2.8", "2.5")),
)
add_case(
    "pass_extra_key_ignored",
    "structural_extra_key",
    "All nine keys valid plus one extra numeric key; both verifiers should ignore extras.",
    dict(with_base(), extra_metric="123.5"),
)
add_case(
    "pass_large_finite_C5",
    "extreme_magnitude",
    "C5=1e308 finite; C5^2 overflows IEEE double in the shared gate while exact C5^2=1e616.",
    with_base(C5="1e308", C5_sq="1e308"),
    note="Shared float product C5*C5 is +inf; lhs 1e308 <= inf passes.",
)
add_case(
    "pass_large_finite_Cbar7",
    "extreme_magnitude",
    "Cbar7=1e308 finite, C7=2.9; C7*Cbar7 overflows double to +inf, exact product 2.9e308.",
    with_base(C7="2.9", C7_sq=sq("2.9"), Cbar7="1e308", C7_x_Cbar7="1e308"),
)
add_case(
    "pass_tiny_positive_C5_sq",
    "extreme_magnitude",
    "Smallest positive IEEE subnormal C5_sq=5e-324; exact positive inequality holds.",
    with_base(C5_sq="5e-324"),
)
add_case(
    "pass_extreme_one_sided_C5_gap",
    "gate_permissiveness",
    "C5=1e308 with C5_sq=5e-324: the gate checks only C5_sq <= C5^2, not a lower bound or "
    "a multiplicative equality, so an enormous one-sided gap passes.",
    with_base(C5="1e308", C5_sq="5e-324"),
)
add_case(
    "pass_negative_slack_values",
    "gate_permissiveness",
    "C5_sq=C7_sq=C7_x_Cbar7=-1 while all nine finite real values are present. "
    "Negative LHS values trivially satisfy all three submultiplicativity inequalities.",
    with_base(C5_sq="-1", C7_sq="-1", C7_x_Cbar7="-1"),
    note=(
        "Both verifiers pass: the gate never requires C5_sq, C7_sq or C7_x_Cbar7 to be "
        "nonnegative/positive. For a genuine multiplicative functional phi these values "
        "are positive, so this is a gate permissiveness finding rather than a verdict split."
    ),
)
add_case(
    "pass_Kbar_huge_int_nonfloat",
    "extreme_magnitude",
    "Kbar_2 is the exact JSON integer 10**400, a finite real number mathematically but "
    "outside IEEE double range.",
    with_base(Kbar_2=str(10**400)),
    note="Expected split: independent exact arithmetic accepts; shared float(int) may overflow.",
)
add_case(
    "pass_Kbar_overflow_literal",
    "extreme_magnitude",
    "Kbar_2 is the JSON number literal 1e999: a finite exact decimal that IEEE-754 parses as +inf.",
    with_base(Kbar_2="1e999"),
    note="Expected split: exact decimal is finite; shared json.loads turns it into float inf.",
)
add_case(
    "pass_C5_sq_huge_int",
    "extreme_magnitude",
    "C5=10**200 and C5_sq=10**400 as exact JSON integers; C5_sq = C5^2 exactly.",
    with_base(C5=str(10**200), C5_sq=str(10**400)),
    note="Expected split: independent exact arithmetic accepts; shared float(10**400) overflows.",
)

# --- structural rejections ---
add_case(
    "fail_missing_Cbar7",
    "structural_missing_key",
    "Cbar7 key is missing.",
    with_base(Cbar7=None),
)
add_case(
    "fail_missing_two_keys",
    "structural_missing_key",
    "C7_sq and C7_x_Cbar7 keys are missing.",
    with_base(C7_sq=None, C7_x_Cbar7=None),
)
add_case(
    "fail_missing_values_object",
    "structural_missing_values",
    "Top-level output has species but no values object.",
    output_override='{"species": "species2"}',
)
add_case(
    "fail_nan_C7",
    "nonfinite",
    "C7 is the JSON token NaN.",
    dict(with_base(), C7="NaN"),
)
add_case(
    "fail_inf_Cbar7",
    "nonfinite",
    "Cbar7 is the JSON token Infinity.",
    dict(with_base(), Cbar7="Infinity"),
)
add_case(
    "fail_neginf_C5",
    "nonfinite",
    "C5 is the JSON token -Infinity.",
    dict(with_base(), C5="-Infinity"),
)
add_case(
    "fail_bool_Kbar_2",
    "wrong_type",
    "Kbar_2 is JSON true (a bool, not a real number).",
    dict(with_base(), Kbar_2="true"),
)
add_case(
    "fail_bool_C7",
    "wrong_type",
    "C7 is JSON false (a bool, not a real number).",
    dict(with_base(), C7="false"),
)
add_case(
    "fail_string_C5",
    "wrong_type",
    'C5 is the JSON string "2.24".',
    dict(with_base(), C5='"2.24"'),
)
add_case(
    "fail_string_numeric_Kbar_2",
    "wrong_type",
    'Kbar_2 is the JSON string "2".',
    dict(with_base(), Kbar_2='"2"'),
)
add_case(
    "fail_null_C7",
    "wrong_type",
    "C7 is JSON null.",
    dict(with_base(), C7="null"),
)
add_case(
    "fail_values_not_dict",
    "structural_values_type",
    "values is a JSON array instead of an object.",
    output_override='{"species": "species2", "values": [2, 3, 4]}',
)
add_case(
    "fail_invalid_json",
    "malformed_output",
    "Evaluator stdout is not JSON at all.",
    output_override="this is not json\n",
)
add_case(
    "fail_top_level_not_object",
    "malformed_output",
    "Evaluator stdout is valid JSON but a top-level array, not an object.",
    output_override="[1, 2, 3]\n",
)
add_case(
    "fail_wrong_species",
    "structural_species",
    "All nine values pass numerically but output species is species1.",
    output_override=make_output_text(with_base(), species="species1"),
)

# --- one violated numerical inequality per case ---
add_case(
    "fail_Kbar_2_below",
    "one_violation",
    "Kbar_2=1.999 < 2; every other constraint holds.",
    with_base(Kbar_2="1.999"),
)
add_case(
    "fail_Kbar_3_below",
    "one_violation",
    "Kbar_3=2.999 < 3; every other constraint holds.",
    with_base(Kbar_3="2.999"),
)
add_case(
    "fail_Kbar_4_below",
    "one_violation",
    "Kbar_4=3.999 < 4; every other constraint holds.",
    with_base(Kbar_4="3.999"),
)
add_case(
    "fail_C5_sq_supermult",
    "one_violation",
    "C5_sq=5.017600001 > 2.24^2=5.0176 by 1e-9.",
    with_base(C5_sq="5.017600001"),
)
add_case(
    "fail_C7_sq_supermult",
    "one_violation",
    "C7_sq=10.824100001 > 3.29^2=10.8241 by 1e-9.",
    with_base(C7_sq="10.824100001"),
)
add_case(
    "fail_cross_supermult",
    "one_violation",
    "C7_x_Cbar7=7.007700001 > 3.29*2.13=7.0077 by 1e-9.",
    with_base(C7_x_Cbar7="7.007700001"),
)
add_case(
    "fail_C5_below_sqrt5",
    "one_violation",
    "C5=2.23 < sqrt(5), with C5_sq=2.23^2 exact; every other constraint holds.",
    with_base(C5="2.23", C5_sq=sq("2.23")),
)
add_case(
    "fail_C7_above_vartheta",
    "one_violation",
    "C7=3.32 > vartheta(C7), with C7_sq=3.32^2 and C7_x_Cbar7=3.32*2.13 exact.",
    with_base(C7="3.32", C7_sq=sq("3.32"), C7_x_Cbar7=mul("3.32", "2.13")),
)
add_case(
    "fail_Cbar7_low_coupled",
    "one_violation_coupled",
    "Cbar7=2.10 < 1+sec(pi/7); mathematically this also forces complement duality to fail "
    "because C7=3.29 < vartheta.",
    with_base(Cbar7="2.10", C7_x_Cbar7=mul("3.29", "2.10")),
    note=(
        "Cbar7 > 1+sec is redundant given C7 < vartheta and C7*Cbar7 >= 7 in exact "
        "arithmetic; no candidate can violate only this check."
    ),
)
add_case(
    "fail_duality_only",
    "one_violation",
    "C7=2.8, Cbar7=2.2, product 6.16 < 7; both Gate-3 inequalities hold.",
    with_base(C7="2.8", C7_sq=sq("2.8"), Cbar7="2.2", C7_x_Cbar7=mul("2.8", "2.2")),
)
add_case(
    "fail_negative_Kbar_2",
    "negative_value",
    "Kbar_2=-2; every other constraint holds.",
    with_base(Kbar_2="-2"),
)
add_case(
    "fail_negative_C5",
    "negative_value",
    "C5=-2.24 with C5_sq=5.0176=C5^2; only the C5 >= sqrt(5) check fails.",
    with_base(C5="-2.24"),
)
add_case(
    "fail_negative_C7",
    "negative_value",
    "C7=-3.29, Cbar7=2.13, C7_x_Cbar7=-7.0077; Gate-3 C7 passes but duality fails.",
    with_base(C7="-3.29", C7_sq=sq("-3.29"), C7_x_Cbar7=mul("-3.29", "2.13")),
)
add_case(
    "fail_negative_Cbar7",
    "negative_value",
    "Cbar7=-2.13 with C7_x_Cbar7=-7.0077; Gate-3 Cbar7 and duality fail.",
    with_base(Cbar7="-2.13", C7_x_Cbar7=mul("3.29", "-2.13")),
)

# --- tolerance-boundary probes (Gate-1/Gate-2 1e-12, duality 1e-9) ---
add_case(
    "tol_Kbar2_inside_1e-12",
    "tolerance_boundary",
    "Kbar_2=2-5e-13: strictly below 2, inside the shared 1e-12 slack.",
    with_base(Kbar_2="1.9999999999995"),
    note="Strict fails; tolerance and shared gate pass.",
)
add_case(
    "tol_Kbar2_outside_1e-12",
    "tolerance_boundary",
    "Kbar_2=2-2e-12: below 2 by more than the 1e-12 slack.",
    with_base(Kbar_2="1.999999999998"),
)
add_case(
    "tol_C5_inside_1e-12",
    "tolerance_boundary",
    "C5=sqrt(5)-5e-13 (approximately), C5_sq=C5^2 exact; strictly below sqrt(5) "
    "but inside the 1e-12 slack.",
    with_base(C5="2.23606797749929", C5_sq=sq("2.23606797749929")),
    note="Strict fails; tolerance and shared gate pass.",
)
add_case(
    "tol_C5_outside_1e-12",
    "tolerance_boundary",
    "C5 below sqrt(5) by about 1.09e-12, outside the 1e-12 slack.",
    with_base(C5="2.2360679774987", C5_sq=sq("2.2360679774987")),
)
add_case(
    "tol_submult_C5_inside_1e-12",
    "tolerance_boundary",
    "C5_sq=2.24^2+5e-13: strictly supermultiplicative by 5e-13, inside 1e-12 slack.",
    with_base(C5_sq="5.0176000000005"),
    note="Strict fails; tolerance and shared gate pass.",
)
add_case(
    "tol_submult_C5_outside_1e-12",
    "tolerance_boundary",
    "C5_sq=2.24^2+2e-12: supermultiplicative beyond the 1e-12 slack.",
    with_base(C5_sq="5.017600000002"),
)
add_case(
    "tol_submult_C7_inside_1e-12",
    "tolerance_boundary",
    "C7_sq=3.29^2+5e-13: strictly supermultiplicative, inside the 1e-12 slack.",
    with_base(C7_sq="10.8241000000005"),
)
add_case(
    "tol_submult_cross_inside_1e-12",
    "tolerance_boundary",
    "C7_x_Cbar7=3.29*2.13+5e-13: inside the 1e-12 slack.",
    with_base(C7_x_Cbar7="7.0077000000005"),
)
add_case(
    "tol_submult_C5_float_rounding_gap",
    "tolerance_boundary_float_gap",
    "C5_sq=2.24^2+1.0000005e-12: strictly outside the stated 1e-12 tolerance "
    "by 5e-16, but the shared gate computes 2.24*2.24=5.017600000000001 in float "
    "and accepts.",
    with_base(C5_sq="5.0176000000010005"),
    note="Expected split: independent exact tolerance rejects; shared float gate accepts.",
)
add_case(
    "tol_submult_C7_float_rounding_gap",
    "tolerance_boundary_float_gap",
    "C7_sq=3.29^2+1.0000002e-12: strictly outside the stated 1e-12 tolerance by "
    "2e-16, but the literal rounds to the shared gate's float threshold.",
    with_base(C7_sq="10.8241000000010002"),
    note="Expected split: independent exact tolerance rejects; shared gate accepts.",
)
add_case(
    "tol_C5_float_rounding_gap",
    "tolerance_boundary_float_gap",
    "C5=2.23606797749878965: below sqrt(5)-1e-12 by 4.64e-17, but it parses to the "
    "shared gate's float threshold SQRT5-1e-12 exactly.",
    with_base(C5="2.23606797749878965", C5_sq=sq("2.23606797749878965")),
    note="Expected split: independent exact tolerance rejects; shared gate accepts.",
)
add_case(
    "tol_duality_inside_1e-9",
    "tolerance_boundary",
    "C7=2.8, Cbar7=2.4999999998, product 6.99999999944 < 7 by 5.6e-10, inside 1e-9 slack.",
    with_base(
        C7="2.8",
        C7_sq=sq("2.8"),
        Cbar7="2.4999999998",
        C7_x_Cbar7=mul("2.8", "2.4999999998"),
    ),
    note="Strict fails duality; tolerance and shared gate pass.",
)
add_case(
    "tol_duality_outside_1e-9",
    "tolerance_boundary",
    "C7=2.8, Cbar7=2.499999999, product 6.9999999972 < 7-1e-9.",
    with_base(
        C7="2.8",
        C7_sq=sq("2.8"),
        Cbar7="2.499999999",
        C7_x_Cbar7=mul("2.8", "2.499999999"),
    ),
)

# --- Gate-3 exact-threshold / decimal-literal rounding boundaries ---
C7_BRIEF = "3.3176672073940954"   # printed vartheta in COMMON_BRIEF.md (rounds up)
add_case(
    "boundary_C7_brief_constant_gate_accepts",
    "gate3_boundary_float_gap",
    "C7 is the decimal 3.3176672073940954 printed as vartheta(C7) in the brief. "
    "As an exact decimal this exceeds vartheta by 7.27e-18, but IEEE-754 parsing rounds "
    "it down below the shared gate's computed VARTHETA_C7=3.317667207394096.",
    with_base(C7=C7_BRIEF, C7_sq=sq(C7_BRIEF), C7_x_Cbar7=mul(C7_BRIEF, "2.13")),
    note="Expected split: strict/tolerance reject; shared gate accepts.",
)
add_case(
    "boundary_C7_next_decimal_gate_accepts",
    "gate3_boundary_float_gap",
    "C7=3.3176672073940955: again strictly above vartheta but rounds to the same "
    "IEEE-754 double below the shared gate's vartheta.",
    with_base(
        C7="3.3176672073940955",
        C7_sq=sq("3.3176672073940955"),
        C7_x_Cbar7=mul("3.3176672073940955", "2.13"),
    ),
    note="Expected split: strict/tolerance reject; shared gate accepts.",
)
add_case(
    "boundary_C7_just_below_exact_pass",
    "gate3_boundary",
    "C7=3.3176672073940953, strictly below exact vartheta; should pass everywhere.",
    with_base(
        C7="3.3176672073940953",
        C7_sq=sq("3.3176672073940953"),
        C7_x_Cbar7=mul("3.3176672073940953", "2.13"),
    ),
)
add_case(
    "boundary_C7_at_gate_float_equal",
    "gate3_boundary",
    "C7 is the shared gate's own float VARTHETA_C7=3.317667207394096; strict < fails.",
    with_base(
        C7="3.317667207394096",
        C7_sq=sq("3.317667207394096"),
        C7_x_Cbar7=mul("3.317667207394096", "2.13"),
    ),
)
add_case(
    "boundary_Cbar7_truncated_exact_rejected",
    "gate3_boundary",
    "Cbar7=2.1099162641747423828, a truncation just below exact 1+sec(pi/7); "
    "rejected by strict arithmetic and by the shared gate.",
    with_base(
        Cbar7="2.1099162641747423828",
        C7_x_Cbar7=mul("3.29", "2.1099162641747423828"),
    ),
)
add_case(
    "boundary_Cbar7_strict_valid_gate_rejects",
    "gate3_boundary_float_gap",
    "C7=3.31766720739409535 < vartheta and Cbar7=2.1099162641747424284 > 1+sec, "
    "with exact product 7.000000000000000060974... >= 7. All strict inequalities hold. "
    "However Cbar7 parses to the same IEEE-754 double as the shared gate's threshold "
    "2.109916264174742, so the shared strict '>' rejects it.",
    with_base(
        C7="3.31766720739409535",
        C7_sq=sq("3.31766720739409535"),
        Cbar7="2.1099162641747424284",
        C7_x_Cbar7=mul("3.31766720739409535", "2.1099162641747424284"),
    ),
    note="Expected split: strict/tolerance accept; shared gate rejects.",
)
add_case(
    "boundary_Cbar7_next_float_up_pass",
    "gate3_boundary",
    "C7=3.31766720739409535 and Cbar7=2.1099162641747427 (one double above the "
    "shared threshold); should pass everywhere.",
    with_base(
        C7="3.31766720739409535",
        C7_sq=sq("3.31766720739409535"),
        Cbar7="2.1099162641747427",
        C7_x_Cbar7=mul("3.31766720739409535", "2.1099162641747427"),
    ),
)
add_case(
    "boundary_mixed_gate3_check_swap",
    "gate3_boundary_float_gap",
    "C7=3.3176672073940954 (strictly above vartheta, but shared float accepts) and "
    "Cbar7=2.1099162641747424 (strictly above 1+sec, but shared float rejects). "
    "Strict rejects only C7; shared rejects only Cbar7.",
    with_base(
        C7="3.3176672073940954",
        C7_sq=sq("3.3176672073940954"),
        Cbar7="2.1099162641747424",
        C7_x_Cbar7=mul("3.3176672073940954", "2.1099162641747424"),
    ),
    note="Both reject overall, but the failed-check reason differs.",
)


# ---------------------------------------------------------------------------
# Run the shared verifier as a black box, one temporary candidate dir per case
# ---------------------------------------------------------------------------


def run_shared_on_case(case: dict, root: Path) -> dict:
    case_dir = root / case["id"]
    case_dir.mkdir(parents=True, exist_ok=False)
    manifest = make_manifest(case["id"])
    (case_dir / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    evaluator = (
        "import sys\n"
        f"sys.stdout.write({case['output_text']!r})\n"
    )
    (case_dir / "evaluate.py").write_text(evaluator, encoding="utf-8")

    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    cmd = [
        sys.executable,
        "-B",
        "-W",
        "error",
        str(SHARED_VERIFIER),
        "--manifest",
        str(case_dir / "manifest.json"),
        "--json-out",
        str(case_dir / "gate_result.json"),
    ]
    proc = subprocess.run(
        cmd,
        cwd=str(REPO_ROOT),
        env=env,
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    try:
        result = json.loads(proc.stdout)
    except Exception as exc:  # noqa: BLE001
        return {
            "returncode": proc.returncode,
            "parse_error": f"{type(exc).__name__}: {exc}",
            "stdout_head": proc.stdout[:500],
            "stderr_head": proc.stderr[:500],
        }
    shared_failed = list(result.get("failed_checks", []) or [])
    ignored_prefixes = ("metadata.", "runtime.")
    non_numeric_or_ignored = [
        cid
        for cid in shared_failed
        if cid.startswith(ignored_prefixes)
    ]
    return {
        "returncode": proc.returncode,
        "passed": bool(result.get("passed", False)),
        "failed_checks": shared_failed,
        "non_species2_failed_checks": non_numeric_or_ignored,
        "error": result.get("error"),
        "gate_version": result.get("gate_version"),
    }


def main() -> int:
    results: list[dict] = []
    with tempfile.TemporaryDirectory(prefix="p6w01_gate_") as td:
        tmp_root = Path(td)
        for case in CASES:
            # Independent verdicts are computed from the exact bytes the
            # synthetic evaluator will print.
            parsed, parse_error = parse_output_text(case["output_text"])
            if parse_error is not None:
                parsed = None

            strict_checks = grade_parsed(parsed, case["id"], Fraction(0), Fraction(0))
            tolerance_checks = grade_parsed(parsed, case["id"], EPS_INEQ, EPS_DUALITY)
            strict = verdict(strict_checks)
            tolerance = verdict(tolerance_checks)

            shared = run_shared_on_case(case, tmp_root)

            shared_passed = bool(shared.get("passed", False))
            strict_vs_shared = strict["passed"] != shared_passed
            tolerance_vs_shared = tolerance["passed"] != shared_passed
            strict_vs_tolerance = strict["passed"] != tolerance["passed"]

            shared_failed_visible = [
                cid
                for cid in shared.get("failed_checks", [])
                if not cid.startswith(("metadata.", "runtime."))
            ]
            check_set_mismatch = None
            if "failed_checks" in shared:
                check_set_mismatch = sorted(shared_failed_visible) != sorted(tolerance["failed_checks"])

            results.append(
                {
                    "id": case["id"],
                    "category": case["category"],
                    "description": case["description"],
                    "note": case["note"],
                    "output_json": case["output_text"],
                    "independent": {
                        "parse_error": parse_error,
                        "strict": strict,
                        "tolerance": tolerance,
                    },
                    "shared": shared,
                    "comparison": {
                        "strict_vs_shared_disagree": strict_vs_shared,
                        "tolerance_vs_shared_disagree": tolerance_vs_shared,
                        "strict_vs_tolerance_disagree": strict_vs_tolerance,
                        "failed_check_sets_match_tolerance_vs_shared": (
                            None if check_set_mismatch is None else not check_set_mismatch
                        ),
                    },
                }
            )

    # ---- summary ----
    n = len(results)

    def ids_where(predicate) -> list[str]:
        return [r["id"] for r in results if predicate(r)]

    strict_pass = ids_where(lambda r: r["independent"]["strict"]["passed"])
    tolerance_pass = ids_where(lambda r: r["independent"]["tolerance"]["passed"])
    shared_pass = ids_where(lambda r: r["shared"].get("passed", False))
    disagree_tol = ids_where(lambda r: r["comparison"]["tolerance_vs_shared_disagree"])
    disagree_strict = ids_where(lambda r: r["comparison"]["strict_vs_shared_disagree"])
    disagree_strict_tol = ids_where(lambda r: r["comparison"]["strict_vs_tolerance_disagree"])
    check_set_mismatch_ids = ids_where(
        lambda r: r["comparison"]["failed_check_sets_match_tolerance_vs_shared"] is False
    )
    non_species2_failures = ids_where(lambda r: bool(r["shared"].get("non_species2_failed_checks")))

    by_category: dict[str, int] = {}
    for r in results:
        by_category[r["category"]] = by_category.get(r["category"], 0) + 1

    # Float diagnostics showing how the shared gate's thresholds differ from
    # the exact constants.  These are explanatory only; all verdicts above use
    # exact rational arithmetic.
    gate_float_vartheta = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    gate_float_comp = 7.0 / gate_float_vartheta
    direct_float_comp = 1.0 + 1.0 / math.cos(math.pi / 7.0)

    output = {
        "agent": "pod6-redteam/p6-w01",
        "pod": "pod6_redteam",
        "subteam": "redteam",
        "task": "Independent Species-2 gate reimplementation and unit tests",
        "python": sys.version.split()[0],
        "shared_verifier": str(SHARED_VERIFIER.relative_to(REPO_ROOT)),
        "semantics": {
            "strict": (
                "Exact real arithmetic on the decimal JSON literals emitted by the "
                "evaluator (parse_float=parse_int=Decimal, then Fraction). Thresholds "
                "sqrt(5), vartheta(C7)=7cos(pi/7)/(1+cos(pi/7)) and 1+sec(pi/7) are "
                "computed independently to 220 decimal digits; no tolerance."
            ),
            "tolerance": (
                "Same exact-arithmetic comparison, with slack 1e-12 on Kbar_m >= m, "
                "submultiplicativity and C5 >= sqrt(5), and slack 1e-9 on complement "
                "duality C7*Cbar7 >= 7. Gate-3 strict inequalities have no slack."
            ),
            "shared_verifier": (
                "Verdict returned by checks/verify_candidate.py invoked as a subprocess "
                "on a temporary candidate directory. Its stated tolerances are 1e-12 "
                "on Gate-1/Gate-2 checks and 1e-9 on complement duality."
            ),
            "shortcut": (
                "This script does not import checks/verify_candidate.py or any candidate "
                "evaluator; the shared verifier is only run as a subprocess."
            ),
        },
        "constants": {
            "sqrt5_exact_60d": str(CONSTANTS["sqrt5_dec"])[:62],
            "vartheta_C7_exact_60d": str(CONSTANTS["vartheta_C7_dec"])[:62],
            "one_plus_sec_exact_60d": str(CONSTANTS["one_plus_sec_dec"])[:62],
            "shared_gate_float_vartheta_C7": repr(gate_float_vartheta),
            "shared_gate_float_vartheta_C7_exact_value": str(
                Decimal.from_float(gate_float_vartheta)
            ),
            "shared_gate_float_one_plus_sec": repr(gate_float_comp),
            "direct_float_one_plus_sec": repr(direct_float_comp),
            "nearest_float_to_exact_vartheta_C7": repr(float(CONSTANTS["vartheta_C7_dec"])),
            "brief_printed_vartheta_C7": "3.3176672073940954",
            "brief_printed_one_plus_sec": "2.109916264174742",
            "high_precision_identity_residual": str(
                abs(
                    CONSTANTS["vartheta_C7_dec"] * CONSTANTS["one_plus_sec_dec"]
                    - Decimal(7)
                )
            ),
        },
        "tolerance_constants": {
            "eps_ineq": "1e-12",
            "eps_duality": "1e-9",
            "gate3_slack": "0",
        },
        "cases": results,
        "summary": {
            "n_cases": n,
            "by_category": dict(sorted(by_category.items())),
            "strict_pass_count": len(strict_pass),
            "strict_fail_count": n - len(strict_pass),
            "tolerance_pass_count": len(tolerance_pass),
            "tolerance_fail_count": n - len(tolerance_pass),
            "shared_pass_count": len(shared_pass),
            "shared_fail_count": n - len(shared_pass),
            "strict_pass_ids": strict_pass,
            "tolerance_pass_ids": tolerance_pass,
            "shared_pass_ids": shared_pass,
            "strict_vs_shared_agree_count": n - len(disagree_strict),
            "strict_vs_shared_disagree_count": len(disagree_strict),
            "strict_vs_shared_disagree_ids": disagree_strict,
            "tolerance_vs_shared_agree_count": n - len(disagree_tol),
            "tolerance_vs_shared_disagree_count": len(disagree_tol),
            "tolerance_vs_shared_disagree_ids": disagree_tol,
            "strict_vs_tolerance_disagree_count": len(disagree_strict_tol),
            "strict_vs_tolerance_disagree_ids": disagree_strict_tol,
            "failed_check_set_mismatch_tolerance_vs_shared_ids": check_set_mismatch_ids,
            "cases_with_non_species2_shared_failures": non_species2_failures,
            "negative_slack_permissiveness_passes_ids": [
                r["id"]
                for r in results
                if r["id"]
                in {
                    "pass_negative_slack_values",
                    "pass_extreme_one_sided_C5_gap",
                }
                and r["independent"]["strict"]["passed"]
                and r["shared"].get("passed", False)
            ],
        },
    }
    print(json.dumps(output, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
