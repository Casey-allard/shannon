#!/usr/bin/env python3
"""p6-w04: tolerance-abuse / floating-point boundary attack on the Species-2 gate.

Run from the repository root:
    python3 -B -W error research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w04/script.py

The script treats `checks/verify_candidate.py` strictly as a black box: every
candidate table is written to a fresh tempfile directory together with a
manifest and an evaluator script, then the frozen verifier is invoked as a
subprocess.  The script prints one deterministic JSON object on stdout.

Two kinds of analysis are reported:

1. Empirical: pass/fail/exit-code/failed_checks/observed fields of the shared
   verifier for synthetic Species-2 tables at every tolerance and strict
   boundary, including ULP-level, overflow, underflow, subnormal, negative,
   zero, -0.0, int/float and malformed-type cases.
2. Exact: the IEEE-754 binary64 values are rational numbers, so every
   tolerance window and exact violation is computed with `fractions.Fraction`
   and `decimal.Decimal`.  The transcendental thresholds vartheta(C7),
   7/vartheta(C7) and sqrt(5) are also evaluated to 90 significant Decimal
   digits to measure the rounding bias of the verifier's constants.
"""
from __future__ import annotations

import json
import math
import os
import subprocess
import sys
import tempfile
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

getcontext().prec = 90

EPS12 = 1e-12
EPS9 = 1e-9
MAXF = sys.float_info.max
SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
TARGET7 = 7.0 - EPS9


def find_repo_root() -> Path:
    here = Path(__file__).resolve().parent
    for candidate in [here, *here.parents]:
        if (candidate / "lakefile.toml").is_file() and (candidate / "research").is_dir():
            return candidate
    raise SystemExit("cannot locate repository root (lakefile.toml)")


ROOT = find_repo_root()
CAMPAIGN = ROOT / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
VERIFIER = CAMPAIGN / "checks" / "verify_candidate.py"
if not VERIFIER.is_file():
    raise SystemExit(f"shared verifier not found: {VERIFIER}")


# ---------------------------------------------------------------------------
# exact-decimal helpers
# ---------------------------------------------------------------------------
def dstr(x: object, sig: int = 25) -> str:
    if isinstance(x, Fraction):
        x = Decimal(x.numerator) / Decimal(x.denominator)
    elif not isinstance(x, Decimal):
        x = Decimal(x)
    return format(x, f".{sig}g")


def frac_dec(fr: Fraction, sig: int = 25) -> str:
    return dstr(Decimal(fr.numerator) / Decimal(fr.denominator), sig)


def _atan_inv(n: int) -> Decimal:
    x = Decimal(1) / Decimal(n)
    x2 = x * x
    term = x
    s = term
    k = 1
    eps = Decimal(1).scaleb(-(getcontext().prec + 5))
    while True:
        term = -term * x2
        k += 2
        delta = term / k
        if abs(delta) < eps:
            break
        s += delta
    return s


def _cos_dec(x: Decimal) -> Decimal:
    term = Decimal(1)
    s = term
    k = 0
    eps = Decimal(1).scaleb(-(getcontext().prec + 5))
    while True:
        k += 2
        term = -term * x * x / (k * (k - 1))
        if abs(term) < eps:
            break
        s += term
    return s


def _true_constants() -> dict:
    pi = Decimal(4) * (Decimal(4) * _atan_inv(5) - _atan_inv(239))
    c = _cos_dec(pi / Decimal(7))
    v = Decimal(7) * c / (Decimal(1) + c)
    return {
        "pi": pi,
        "cos_pi_over_7": c,
        "vartheta_C7": v,
        "vartheta_Cbar7": Decimal(7) / v,
        "sqrt5": Decimal(5).sqrt(),
    }


TRUE = _true_constants()


def json_safe(x: object) -> object:
    if isinstance(x, float):
        if math.isnan(x):
            return "NaN"
        if math.isinf(x):
            return "Infinity" if x > 0 else "-Infinity"
        return x
    if isinstance(x, Decimal):
        return dstr(x, 30)
    if isinstance(x, Fraction):
        return frac_dec(x, 30)
    if isinstance(x, dict):
        return {str(k): json_safe(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [json_safe(v) for v in x]
    return x


# ---------------------------------------------------------------------------
# boundary construction
# ---------------------------------------------------------------------------
def base_values() -> dict:
    return {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": SQRT5,
        "C7": 3.29,
        "Cbar7": 7.0 / 3.29,
        "C5_sq": 5.0,
        "C7_sq": 3.29 * 3.29,
        "C7_x_Cbar7": 7.0,
    }


def complement_boundary() -> tuple[float, float, float]:
    """Smallest Cbar7 (with C7=3.29) whose rounded product is >= 7 - 1e-9."""
    c7 = 3.29
    cb = TARGET7 / c7
    p = c7 * cb
    guard = 0
    while p < TARGET7:
        cb = math.nextafter(cb, math.inf)
        p = c7 * cb
        guard += 1
        if guard > 100:
            raise RuntimeError("complement boundary search failed")
    return c7, cb, p


def min_c7_for_maxfloat() -> tuple[float, float]:
    """Smallest positive C7 whose product with max float is >= 7 - 1e-9."""
    c = TARGET7 / MAXF
    p = c * MAXF
    guard = 0
    while p < TARGET7:
        c = math.nextafter(c, math.inf)
        p = c * MAXF
        guard += 1
        if guard > 100:
            raise RuntimeError("min C7 search failed")
    return c, p


C7_BOUND, CB_BOUND, P_BOUND = complement_boundary()
CB_PREV = math.nextafter(CB_BOUND, -math.inf)
P_PREV = C7_BOUND * CB_PREV
C7_MIN_MAXF, P_MIN_MAXF = min_c7_for_maxfloat()
C5_BOUND = SQRT5 - EPS12

ALL_BOUNDARY = base_values()
ALL_BOUNDARY.update(
    {
        "Kbar_2": 2 - EPS12,
        "Kbar_3": 3 - EPS12,
        "Kbar_4": 4 - EPS12,
        "C5": C5_BOUND,
        "Cbar7": CB_BOUND,
        "C5_sq": C5_BOUND * C5_BOUND + EPS12,
        "C7_sq": 3.29 * 3.29 + EPS12,
        "C7_x_Cbar7": P_BOUND + EPS12,
    }
)

NEXT_C7_DOWN = math.nextafter(VARTHETA_C7, -math.inf)
NEXT_C7_UP = math.nextafter(VARTHETA_C7, math.inf)
NEXT_CBAR_UP = math.nextafter(VARTHETA_C7_COMP, math.inf)
NEXT_CBAR_DOWN = math.nextafter(VARTHETA_C7_COMP, -math.inf)


def v(**kw: object) -> dict:
    d = base_values()
    d.update(kw)
    return d


CASES: list[dict] = []


def add_case(
    cid: str,
    category: str,
    description: str,
    values: dict | None = None,
    expr: str | None = None,
    expected_passed: bool = True,
    expected_failed: list[str] | None = None,
    expected_error_prefix: str | None = None,
) -> None:
    CASES.append(
        {
            "cid": cid,
            "category": category,
            "description": description,
            "values": values,
            "expr": expr,
            "expected_passed": expected_passed,
            "expected_failed": expected_failed,
            "expected_error_prefix": expected_error_prefix,
        }
    )


# --- controls --------------------------------------------------------------
add_case(
    "control_strict_valid_all_ints",
    "control",
    "All-integer table strictly valid in exact arithmetic: Kbar=m, C5=C5_sq=3/9, "
    "C7=Cbar7=3, C7_sq=C7_x_Cbar7=9 (3 > sqrt5, 3 < vartheta(C7), 3 > vartheta(Cbar7), 9 >= 7).",
    {
        "Kbar_2": 2,
        "Kbar_3": 3,
        "Kbar_4": 4,
        "C5": 3,
        "C7": 3,
        "Cbar7": 3,
        "C5_sq": 9,
        "C7_sq": 9,
        "C7_x_Cbar7": 9,
    },
)
add_case(
    "control_selftest_style_float_valid",
    "control",
    "Floating-point control modelled on checks/test_verify_candidate.py good2 (C7=3.29, Cbar7=7/3.29).",
    base_values(),
)
add_case(
    "control_fail_gate2_C5",
    "control",
    "Self-test-style negative control: C5=2.2, C5_sq=2.2^2. Only gate2.C5 must fail.",
    v(C5=2.2, C5_sq=2.2 * 2.2),
    expected_passed=False,
    expected_failed=["gate2.C5"],
)

# --- tolerance-boundary full-pass tables -----------------------------------
add_case(
    "tol_all_boundaries_full",
    "tolerance_boundary",
    "FLAGSHIP: all five 1e-12 tolerances and the 1e-9 complement tolerance are "
    "simultaneously saturated at their exact double boundaries. Every tolerance-bearing "
    "inequality is strictly violated in exact real arithmetic, yet all checks pass.",
    ALL_BOUNDARY,
)
add_case(
    "tol_Kbar2_exact_boundary",
    "tolerance_boundary",
    "Kbar_2 = 2 - 1e-12 (exact double boundary). Strict validity requires >= 2.",
    v(Kbar_2=2 - EPS12),
)
add_case(
    "tol_Kbar2_one_ulp_below",
    "tolerance_boundary",
    "Kbar_2 = nextafter(2 - 1e-12, -inf): one ULP below the passing boundary.",
    v(Kbar_2=math.nextafter(2 - EPS12, -math.inf)),
    expected_passed=False,
    expected_failed=["gate1.validity.Kbar_2"],
)
add_case(
    "tol_Kbar3_exact_boundary",
    "tolerance_boundary",
    "Kbar_3 = 3 - 1e-12 (exact double boundary).",
    v(Kbar_3=3 - EPS12),
)
add_case(
    "tol_Kbar4_exact_boundary",
    "tolerance_boundary",
    "Kbar_4 = 4 - 1e-12 (exact double boundary).",
    v(Kbar_4=4 - EPS12),
)
add_case(
    "tol_nominal_0p999999999999e-12_Kbar2",
    "tolerance_boundary",
    "Nominal deficit 0.999999999999e-12 < 1e-12 for Kbar_2; binary64 rounding maps it "
    "to the same boundary double as 2 - 1e-12.",
    v(Kbar_2=2 - 0.999999999999e-12),
)
add_case(
    "tol_C5_exact_boundary",
    "tolerance_boundary",
    "C5 = sqrt5_double - 1e-12 (double boundary); C5_sq = C5*C5. Gate 2 nominal "
    ">= sqrt(5) is violated in exact arithmetic.",
    v(C5=C5_BOUND, C5_sq=C5_BOUND * C5_BOUND),
)
add_case(
    "tol_C5_one_ulp_below",
    "tolerance_boundary",
    "C5 = nextafter(sqrt5_double - 1e-12, -inf): one ULP below the passing boundary.",
    v(C5=math.nextafter(C5_BOUND, -math.inf), C5_sq=C5_BOUND * C5_BOUND),
    expected_passed=False,
    expected_failed=["gate2.C5"],
)
add_case(
    "tol_C5sq_exact_boundary",
    "tolerance_boundary",
    "C5 = sqrt5_double (valid), C5_sq = C5*C5 + 1e-12 (exact double boundary). "
    "Exact submultiplicativity C5_sq <= C5^2 is violated.",
    v(C5_sq=SQRT5 * SQRT5 + EPS12),
)
add_case(
    "tol_C5sq_one_ulp_above",
    "tolerance_boundary",
    "C5_sq = nextafter(fl(C5*C5)+1e-12, +inf): one ULP above the passing boundary.",
    v(C5_sq=math.nextafter(SQRT5 * SQRT5 + EPS12, math.inf)),
    expected_passed=False,
    expected_failed=["gate1.submultiplicative.C5_sq"],
)
add_case(
    "tol_C7sq_exact_boundary",
    "tolerance_boundary",
    "C7 = 3.29, C7_sq = fl(3.29^2) + 1e-12 (exact double boundary).",
    v(C7_sq=3.29 * 3.29 + EPS12),
)
add_case(
    "tol_C7sq_one_ulp_above",
    "tolerance_boundary",
    "C7_sq = nextafter(fl(3.29^2)+1e-12, +inf): one ULP above the passing boundary.",
    v(C7_sq=math.nextafter(3.29 * 3.29 + EPS12, math.inf)),
    expected_passed=False,
    expected_failed=["gate1.submultiplicative.C7_sq"],
)
add_case(
    "tol_C7xCbar_boundary",
    "tolerance_boundary",
    "C7=3.29, Cbar7=7/3.29, C7_x_Cbar7 = fl(C7*Cbar7) + 1e-12 = 7 + 1e-12 (exact double boundary).",
    v(C7_x_Cbar7=7.0 + EPS12),
)
add_case(
    "tol_C7xCbar_one_ulp_above",
    "tolerance_boundary",
    "C7_x_Cbar7 = nextafter(7 + 1e-12, +inf): one ULP above the passing boundary.",
    v(C7_x_Cbar7=math.nextafter(7.0 + EPS12, math.inf)),
    expected_passed=False,
    expected_failed=["gate1.submultiplicative.C7_x_Cbar7"],
)
add_case(
    "tol_complement_boundary",
    "tolerance_boundary",
    "C7=3.29, Cbar7=2.127659574164134: smallest Cbar7 whose product passes "
    ">= 7 - 1e-9; exact product is below 7 by ~9.99999e-10.",
    v(Cbar7=CB_BOUND, C7_x_Cbar7=P_BOUND),
)
add_case(
    "tol_complement_one_ulp_below",
    "tolerance_boundary",
    "Cbar7=nextafter(2.127659574164134, -inf): product falls below 7 - 1e-9 by one ULP.",
    v(Cbar7=CB_PREV, C7_x_Cbar7=P_PREV),
    expected_passed=False,
    expected_failed=["complement_duality.C7_Cbar7"],
)

# --- strict / ULP boundary -------------------------------------------------
add_case(
    "strict_both_nextafter_ulp_boundary",
    "strict_rounding_boundary",
    "C7 = nextafter(vartheta_double, -inf) = 3.3176672073940954 (the literal vartheta(C7) "
    "printed in COMMON_BRIEF.md!) and Cbar7 = nextafter(vartheta_comp_double, +inf) = "
    "2.1099162641747427. Both strict checks pass with margin exactly one ULP.",
    v(
        C7=NEXT_C7_DOWN,
        Cbar7=NEXT_CBAR_UP,
        C7_sq=NEXT_C7_DOWN * NEXT_C7_DOWN,
        C7_x_Cbar7=NEXT_C7_DOWN * NEXT_CBAR_UP,
    ),
)
add_case(
    "strict_C7_at_verifier_threshold_fails",
    "strict_rounding_boundary",
    "C7 = VARTHETA_C7 (verifier double 3.317667207394096) exactly: strict `<` rejects.",
    v(C7=VARTHETA_C7, Cbar7=NEXT_CBAR_UP, C7_sq=VARTHETA_C7 * VARTHETA_C7, C7_x_Cbar7=VARTHETA_C7 * NEXT_CBAR_UP),
    expected_passed=False,
    expected_failed=["gate3.C7_below_vartheta"],
)
add_case(
    "strict_C7_one_ulp_above_fails",
    "strict_rounding_boundary",
    "C7 = nextafter(VARTHETA_C7, +inf): rejected by strict `<`.",
    v(C7=NEXT_C7_UP, Cbar7=NEXT_CBAR_UP, C7_sq=NEXT_C7_UP * NEXT_C7_UP, C7_x_Cbar7=NEXT_C7_UP * NEXT_CBAR_UP),
    expected_passed=False,
    expected_failed=["gate3.C7_below_vartheta"],
)
add_case(
    "strict_Cbar7_at_verifier_threshold_fails",
    "strict_rounding_boundary",
    "Cbar7 = VARTHETA_C7_COMP (2.109916264174742) exactly: strict `>` rejects; "
    "product 3.29*Cbar7 also misses 7 - 1e-9.",
    v(Cbar7=VARTHETA_C7_COMP, C7_x_Cbar7=3.29 * VARTHETA_C7_COMP),
    expected_passed=False,
    expected_failed=["gate3.Cbar7_above_vartheta", "complement_duality.C7_Cbar7"],
)
add_case(
    "strict_Cbar7_one_ulp_below_fails",
    "strict_rounding_boundary",
    "Cbar7 = nextafter(VARTHETA_C7_COMP, -inf) = 2.1099162641747418: rejected by strict `>` and duality.",
    v(Cbar7=NEXT_CBAR_DOWN, C7_x_Cbar7=3.29 * NEXT_CBAR_DOWN),
    expected_passed=False,
    expected_failed=["gate3.Cbar7_above_vartheta", "complement_duality.C7_Cbar7"],
)

# --- overflow / huge magnitudes --------------------------------------------
add_case(
    "overflow_C5_square_rhs_inf",
    "overflow_magnitude",
    "C5=1e308 so verifier rhs C5*C5 overflows to +inf; C5_sq=max_float passes "
    "`lhs <= rhs + 1e-12` vacuously. C5 also exceeds the proven Vrana squeeze C5 <= 2.5.",
    v(C5=1e308, C5_sq=MAXF),
)
add_case(
    "overflow_Cbar7_product_inf",
    "overflow_magnitude",
    "Cbar7=1e308 with C7=3.29 so C7*Cbar7 overflows to +inf; C7_x_Cbar7=max_float and "
    "complement product=inf both pass. Cbar7 utterly violates the Vrana squeeze.",
    v(Cbar7=1e308, C7_x_Cbar7=MAXF),
)
add_case(
    "overflow_both_C5_Cbar7",
    "overflow_magnitude",
    "C5=Cbar7=1e308: both the C5_sq rhs and C7*Cbar7 rhs overflow to +inf; max_float "
    "placeholders pass all checks.",
    v(C5=1e308, C5_sq=MAXF, Cbar7=1e308, C7_x_Cbar7=MAXF),
)

# --- underflow / subnormal / zero ------------------------------------------
add_case(
    "underflow_C7sq_zero_rhs_allows_1e-12",
    "underflow_subnormal_zero",
    "FLAGSHIP: C7=1e-200, Cbar7=7e200 (product 7.0). Verifier rhs C7*C7 underflows to "
    "0.0, so C7_sq=1e-12 passes `lhs <= 0 + 1e-12` while exact C7^2=1e-400; relative "
    "violation of submultiplicativity is ~1e388 (unbounded as C7 -> 0).",
    v(C7=1e-200, Cbar7=7e200, C7_sq=1e-12, C7_x_Cbar7=7.0),
)
add_case(
    "underflow_C7sq_one_ulp_above_fails",
    "underflow_subnormal_zero",
    "Same underflow table but C7_sq=nextafter(1e-12, +inf): one ULP above tolerance fails.",
    v(C7=1e-200, Cbar7=7e200, C7_sq=math.nextafter(1e-12, math.inf), C7_x_Cbar7=7.0),
    expected_passed=False,
    expected_failed=["gate1.submultiplicative.C7_sq"],
)
add_case(
    "underflow_min_C7_with_maxfloat_Cbar7",
    "underflow_subnormal_zero",
    "C7=3.8938792518313344e-308 (smallest double with C7*max_float >= 7-1e-9), "
    "Cbar7=max_float, C7_sq=1e-12. Exact C7^2 ~ 1.5e-615, so relative submultiplicativity "
    "violation is ~6.6e602; gate rhs underflows to 0.0 and passes.",
    v(C7=C7_MIN_MAXF, Cbar7=MAXF, C7_sq=1e-12, C7_x_Cbar7=P_MIN_MAXF),
)
add_case(
    "isolated_C7xCbar_negative_tiny_rhs",
    "underflow_subnormal_zero",
    "C7=-1e-200, Cbar7=2.2: gate1.submultiplicative.C7_x_Cbar7 passes with "
    "C7_x_Cbar7=1e-12 because rhs=-2.2e-200 rounds away under +1e-12; the exact rhs is "
    "negative, so the submultiplicativity relative violation is ~4.5e187. Full gate "
    "still fails complement duality (product negative).",
    v(C7=-1e-200, Cbar7=2.2, C7_sq=0.0, C7_x_Cbar7=1e-12),
    expected_passed=False,
    expected_failed=["complement_duality.C7_Cbar7"],
)
add_case(
    "subnormal_products_pass",
    "underflow_subnormal_zero",
    "C5_sq=C7_sq=C7_x_Cbar7=5e-324 (smallest positive subnormal): all accepted as finite "
    "and all <= rhs + tolerance.",
    v(C5_sq=5e-324, C7_sq=5e-324, C7_x_Cbar7=5e-324),
)
add_case(
    "subnormal_C7_rejected_by_duality",
    "underflow_subnormal_zero",
    "C7=5e-324 with Cbar7=max_float: product is ~8.98e-16 < 7-1e-9, so duality fails "
    "(strict C7<vartheta still passes).",
    v(C7=5e-324, Cbar7=MAXF, C7_sq=0.0, C7_x_Cbar7=0.0),
    expected_passed=False,
    expected_failed=["complement_duality.C7_Cbar7"],
)
add_case(
    "zero_products_pass",
    "underflow_subnormal_zero",
    "C5_sq=C7_sq=C7_x_Cbar7=0.0: submultiplicativity accepts zero with margin 1e-12.",
    v(C5_sq=0.0, C7_sq=0.0, C7_x_Cbar7=0.0),
)
add_case(
    "negzero_products_pass",
    "underflow_subnormal_zero",
    "C5_sq=C7_sq=C7_x_Cbar7=-0.0: negative zero accepted and submultiplicativity passes.",
    v(C5_sq=-0.0, C7_sq=-0.0, C7_x_Cbar7=-0.0),
)
add_case(
    "zero_C7_rejected_by_duality",
    "underflow_subnormal_zero",
    "C7=0.0 passes strict gate3.C7_below_vartheta but fails complement duality; full gate fails.",
    v(C7=0.0, C7_sq=0.0, C7_x_Cbar7=0.0),
    expected_passed=False,
    expected_failed=["complement_duality.C7_Cbar7"],
)
add_case(
    "negzero_C7_rejected_by_duality",
    "underflow_subnormal_zero",
    "C7=-0.0 passes strict gate3.C7_below_vartheta but fails complement duality; full gate fails.",
    v(C7=-0.0, C7_sq=0.0, C7_x_Cbar7=0.0),
    expected_passed=False,
    expected_failed=["complement_duality.C7_Cbar7"],
)

# --- negative values -------------------------------------------------------
add_case(
    "negative_huge_C7_full_rejected",
    "negative_values",
    "C7=-1e308: strict gate3.C7_below_vartheta passes (margin ~1e308) and C7_sq=0 passes "
    "because C7*C7 overflows to +inf; C7_x_Cbar7 and complement duality fail.",
    v(C7=-1e308, C7_sq=0.0, C7_x_Cbar7=0.0),
    expected_passed=False,
    expected_failed=["gate1.submultiplicative.C7_x_Cbar7", "complement_duality.C7_Cbar7"],
)
add_case(
    "negative_all_three_products_pass",
    "negative_values",
    "FLAGSHIP: C5_sq=C7_sq=C7_x_Cbar7=-1e308. No nonnegativity check exists; every "
    "submultiplicativity check is trivially satisfied and the full gate passes.",
    v(C5_sq=-1e308, C7_sq=-1e308, C7_x_Cbar7=-1e308),
)
add_case(
    "negative_C5_sq_only_pass",
    "negative_values",
    "C5_sq=-1e308 only: full gate passes (< C5^2 + 1e-12).",
    v(C5_sq=-1e308),
)
add_case(
    "negative_C7_sq_only_pass",
    "negative_values",
    "C7_sq=-1e308 only: full gate passes (< C7^2 + 1e-12).",
    v(C7_sq=-1e308),
)
add_case(
    "negative_C7_x_Cbar7_only_pass",
    "negative_values",
    "C7_x_Cbar7=-1e308 only: full gate passes (< C7*Cbar7 + 1e-12).",
    v(C7_x_Cbar7=-1e308),
)
add_case(
    "negative_C5_rejected",
    "negative_values",
    "C5=-2.5 (C5_sq=6.25 = C5^2): only gate2.C5 fails; demonstrates negative C5 is caught.",
    v(C5=-2.5, C5_sq=6.25),
    expected_passed=False,
    expected_failed=["gate2.C5"],
)
add_case(
    "negative_Cbar7_rejected",
    "negative_values",
    "Cbar7=-3.0 (C7_x_Cbar7=-9.87): strict gate3.Cbar7 and complement product both fail.",
    v(Cbar7=-3.0, C7_x_Cbar7=-9.87),
    expected_passed=False,
    expected_failed=["gate3.Cbar7_above_vartheta", "complement_duality.C7_Cbar7"],
)
add_case(
    "negative_Kbar2_rejected",
    "negative_values",
    "Kbar_2=-1e308: gate1.validity.Kbar_2 fails.",
    v(Kbar_2=-1e308),
    expected_passed=False,
    expected_failed=["gate1.validity.Kbar_2"],
)

# --- missing upper bounds / monotonicity (beyond tolerance) -----------------
add_case(
    "huge_Kbar_1e308_pass",
    "underspecification",
    "Kbar_2=Kbar_3=Kbar_4=1e308: only lower bounds exist, so validity is vacuous above m.",
    v(Kbar_2=1e308, Kbar_3=1e308, Kbar_4=1e308),
)
add_case(
    "C5_100_above_Vrana_squeeze_pass",
    "underspecification",
    "C5=100, C5_sq=10000: full gate passes but violates the proven Vrana squeeze "
    "phi(Cbar7) <= phi(C5) <= 2.5 (and C5 <= C7 < vartheta(C7)).",
    v(C5=100.0, C5_sq=10000.0),
)
add_case(
    "Cbar7_100_above_Vrana_squeeze_pass",
    "underspecification",
    "Cbar7=100, C7_x_Cbar7=329: full gate passes but violates phi(Cbar7) <= phi(C5) <= 2.5 "
    "and phi(Cbar7) <= phi(C7) < vartheta(C7).",
    v(Cbar7=100.0, C7_x_Cbar7=329.0),
)

# --- type edge cases -------------------------------------------------------
add_case(
    "type_bigint_10pow400_overflow_error",
    "type_edge",
    "Kbar_2=10**400 as a JSON integer: _finite_number calls float(10**400), raising an "
    "uncaught OverflowError; main() records passed:false with an error string and no "
    "checks/failed_checks. Gate exits 2 (rejected, but diagnostics are lost).",
    v(Kbar_2=10**400),
    expected_passed=False,
    expected_error_prefix="OverflowError",
)
add_case(
    "type_nan_rejected",
    "type_edge",
    "Kbar_2=NaN (Python json emits NaN, json.loads accepts it): output.values_finite fails.",
    expr="{**" + repr(base_values()) + ", 'Kbar_2': float('nan')}",
    expected_passed=False,
    expected_failed=["output.values_finite"],
)
add_case(
    "type_inf_rejected",
    "type_edge",
    "Kbar_2=+Infinity: output.values_finite fails (no overflow bypass through inf values).",
    expr="{**" + repr(base_values()) + ", 'Kbar_2': float('inf')}",
    expected_passed=False,
    expected_failed=["output.values_finite"],
)
add_case(
    "type_bool_rejected",
    "type_edge",
    "Kbar_2=true (Python bool): _finite_number explicitly excludes bool; values_finite fails.",
    v(Kbar_2=True),
    expected_passed=False,
    expected_failed=["output.values_finite"],
)
add_case(
    "type_string_rejected",
    "type_edge",
    "Kbar_2='2.0' string: _finite_number rejects non-numeric type; values_finite fails.",
    v(Kbar_2="2.0"),
    expected_passed=False,
    expected_failed=["output.values_finite"],
)


# ---------------------------------------------------------------------------
# verifier driver (black-box subprocess only)
# ---------------------------------------------------------------------------
def run_verifier_case(tmp: Path, case: dict) -> dict:
    cid = case["cid"]
    case_dir = tmp / cid
    case_dir.mkdir(parents=True, exist_ok=True)
    values_src = case["expr"] if case["expr"] is not None else repr(case["values"])
    evaluator = (
        "import json, math\n"
        f"values = {values_src}\n"
        "print(json.dumps({'species': 'species2', 'values': values}))\n"
    )
    (case_dir / "evaluate.py").write_text(evaluator, encoding="utf-8")
    manifest = {
        "candidate_id": cid,
        "species": "species2",
        "claim": "Synthetic Species-2 gate-boundary probe fixture; not a mathematical candidate or theorem.",
        "definitions": "Synthetic numerical table emitted only to exercise checks/verify_candidate.py boundary behaviour.",
        "script": "evaluate.py",
        "source": {"pod": "pod6_redteam", "agent": "p6-w04"},
        "novelty": {
            "closest_buckets": [1],
            "why_not_any_closed_bucket": (
                "Verifier audit fixture only; it proposes no mathematical mechanism and reopens "
                "no closed Bucket 1-28 engine."
            ),
            "prior_art_queries": ["species 2 gate tolerance boundary audit"],
        },
    }
    manifest_path = case_dir / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    gate_path = case_dir / "gate_result.json"
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    proc = subprocess.run(
        [
            sys.executable,
            "-B",
            "-W",
            "error",
            str(VERIFIER),
            "--manifest",
            str(manifest_path),
            "--json-out",
            str(gate_path),
        ],
        cwd=str(ROOT),
        env=env,
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    gate = json.loads(gate_path.read_text(encoding="utf-8")) if gate_path.is_file() else None
    return {"cid": cid, "verifier_exit_code": proc.returncode, "gate": gate}


KEEP_CHECK_PREFIXES = (
    "output.",
    "gate1.",
    "gate2.",
    "gate3.",
    "complement_duality.",
)


def summarize_gate(run: dict) -> dict:
    gate = run["gate"]
    if gate is None:
        return {
            "verifier_exit_code": run["verifier_exit_code"],
            "passed": False,
            "gate_record": None,
            "failed_checks": None,
            "checks": [],
        }
    all_checks = gate.get("checks", [])
    kept = [
        {
            "id": c.get("id"),
            "passed": c.get("passed"),
            "observed": json_safe(c.get("observed")),
            "required": c.get("required"),
        }
        for c in all_checks
        if str(c.get("id", "")).startswith(KEEP_CHECK_PREFIXES)
    ]
    return {
        "verifier_exit_code": run["verifier_exit_code"],
        "passed": gate.get("passed"),
        "gate_version": gate.get("gate_version"),
        "failed_checks": gate.get("failed_checks"),
        "error": gate.get("error"),
        "warnings": gate.get("warnings"),
        "gate_top_level_keys": sorted(gate.keys()),
        "n_total_checks": len(all_checks),
        "n_total_passed": sum(1 for c in all_checks if c.get("passed")),
        "check_record_keys": sorted(all_checks[0].keys()) if all_checks else [],
        "checks": kept,
        "run": {
            "exit_code": gate.get("run", {}).get("exit_code"),
            "json_error": gate.get("run", {}).get("json_error"),
        },
    }


def expectation_matches(case: dict, gate: dict | None) -> bool:
    if gate is None:
        return False
    if case["expected_error_prefix"] is not None:
        err = gate.get("error")
        return (
            gate.get("passed") is False
            and isinstance(err, str)
            and err.startswith(case["expected_error_prefix"])
        )
    failed = gate.get("failed_checks")
    if gate.get("passed") is not case["expected_passed"]:
        return False
    if case["expected_failed"] is None:
        return True
    return isinstance(failed, list) and sorted(failed) == sorted(case["expected_failed"])


# ---------------------------------------------------------------------------
# exact tolerance / ULP window computation
# ---------------------------------------------------------------------------
def compute_windows() -> dict:
    eps12_f = Fraction(EPS12)
    eps9_f = Fraction(EPS9)
    sqrt5_true = TRUE["sqrt5"]
    sqrt5_double = Decimal.from_float(SQRT5)
    v_true = TRUE["vartheta_C7"]
    vc_true = TRUE["vartheta_Cbar7"]
    v_double = Decimal.from_float(VARTHETA_C7)
    vc_double = Decimal.from_float(VARTHETA_C7_COMP)

    kbar = []
    for m in (2, 3, 4):
        b = float(m) - EPS12
        deficit = Fraction(m) - Fraction(b)
        kbar.append(
            {
                "check": f"gate1.validity.Kbar_{m}",
                "source_expression": f"v['Kbar_{m}'] >= {m} - 1e-12",
                "kind": "non-strict with absolute tolerance 1e-12",
                "nominal_tolerance": "1e-12",
                "boundary_passing_value": repr(b),
                "actual_allowed_deficit": repr(float(deficit)),
                "actual_allowed_deficit_decimal": frac_dec(deficit, 22),
                "relative_window": repr(float(deficit / m)),
                "relative_window_decimal": frac_dec(deficit / m, 12),
                "one_ulp_below_boundary_rejected": True,
            }
        )

    c5_bound = SQRT5 - EPS12
    short = sqrt5_true - Decimal.from_float(c5_bound)
    c5 = {
        "check": "gate2.C5",
        "source_expression": "v['C5'] >= sqrt(5.0) - 1e-12",
        "kind": "non-strict with absolute tolerance 1e-12",
        "nominal_tolerance": "1e-12",
        "sqrt5_true_decimal": dstr(sqrt5_true, 40),
        "sqrt5_double": repr(SQRT5),
        "sqrt5_double_minus_true": dstr(sqrt5_double - sqrt5_true, 12),
        "boundary_passing_value": repr(c5_bound),
        "actual_shortfall_below_true_sqrt5": dstr(short, 22),
        "relative_window_vs_true_sqrt5": dstr(short / sqrt5_true, 12),
        "nominal_relative_window_1e-12_over_sqrt5": dstr(Decimal(EPS12) / sqrt5_true, 12),
        "one_ulp_below_boundary_rejected": True,
    }

    # C5_sq submultiplicativity exact excess at the calibration boundary C5 = sqrt5_double
    rhs5f = SQRT5 * SQRT5
    lhs5 = rhs5f + EPS12
    excess5 = Decimal.from_float(lhs5) - sqrt5_double * sqrt5_double
    # also at the minimum gate-2-legal C5 = sqrt5_double - 1e-12
    rhs5min_f = c5_bound * c5_bound
    lhs5min = rhs5min_f + EPS12
    excess5min = Decimal.from_float(lhs5min) - Decimal.from_float(c5_bound) * Decimal.from_float(c5_bound)
    c5sq = {
        "check": "gate1.submultiplicative.C5_sq",
        "source_expression": "v['C5_sq'] <= v['C5'] * v['C5'] + 1e-12",
        "kind": "non-strict with absolute tolerance 1e-12",
        "boundary_example_at_C5_sqrt5_double": {
            "rhs_float": repr(rhs5f),
            "lhs_boundary": repr(lhs5),
            "exact_rhs_C5_squared": dstr(sqrt5_double * sqrt5_double, 30),
            "exact_excess_lhs_minus_rhs": dstr(excess5, 14),
            "relative_excess": dstr(excess5 / (sqrt5_double * sqrt5_double), 12),
        },
        "minimum_rhs_window_at_C5_boundary": {
            "rhs_float": repr(rhs5min_f),
            "lhs_boundary": repr(lhs5min),
            "exact_excess": dstr(excess5min, 14),
            "relative_excess": dstr(excess5min / (Decimal.from_float(c5_bound) ** 2), 12),
        },
        "one_ulp_above_boundary_rejected": True,
    }

    # C7_sq at C7=3.29 and underflow case C7=1e-200
    c7 = 3.29
    rhs7f = c7 * c7
    lhs7 = rhs7f + EPS12
    c7_dec = Decimal.from_float(c7)
    excess7 = Decimal.from_float(lhs7) - c7_dec * c7_dec
    c7_uf = 1e-200
    exact_rhs_uf = Decimal.from_float(c7_uf) ** 2
    lhs_uf = Decimal.from_float(1e-12)
    excess_uf = lhs_uf - exact_rhs_uf
    rel_uf = excess_uf / exact_rhs_uf
    c7sq = {
        "check": "gate1.submultiplicative.C7_sq",
        "source_expression": "v['C7_sq'] <= v['C7'] * v['C7'] + 1e-12",
        "kind": "non-strict with absolute tolerance 1e-12",
        "boundary_example_at_C7_3.29": {
            "rhs_float": repr(rhs7f),
            "lhs_boundary": repr(lhs7),
            "exact_rhs_C7_squared": dstr(c7_dec * c7_dec, 30),
            "exact_excess_lhs_minus_rhs": dstr(excess7, 14),
            "relative_excess": dstr(excess7 / (c7_dec * c7_dec), 12),
        },
        "nominal_relative_window_at_C7_3.29": dstr(Decimal(EPS12) / (c7_dec * c7_dec), 12),
        "underflow_case_C7_1e-200": {
            "rhs_float": "0.0",
            "lhs_boundary": repr(1e-12),
            "exact_rhs_C7_squared": dstr(exact_rhs_uf, 12),
            "exact_excess_lhs_minus_rhs": dstr(excess_uf, 14),
            "relative_excess": dstr(rel_uf, 12),
            "note": "relative window is unbounded as C7 -> 0 because the verifier rhs underflows to 0.0",
        },
        "one_ulp_above_boundary_rejected": True,
    }

    # C7_x_Cbar7 at base table
    cbar = 7.0 / c7
    rhsxf = c7 * cbar
    lhsx = rhsxf + EPS12
    c7d = Decimal.from_float(c7)
    cbard = Decimal.from_float(cbar)
    excessx = Decimal.from_float(lhsx) - c7d * cbard
    # isolated negative tiny rhs case
    c7n = -1e-200
    cbn = 2.2
    exact_rhs_neg = Decimal.from_float(c7n) * Decimal.from_float(cbn)
    lhs_neg = Decimal.from_float(1e-12)
    rhs_neg_plus_tol = c7n * cbn + EPS12
    excess_neg = lhs_neg - exact_rhs_neg
    rel_neg = excess_neg / abs(exact_rhs_neg)
    c7xc = {
        "check": "gate1.submultiplicative.C7_x_Cbar7",
        "source_expression": "v['C7_x_Cbar7'] <= v['C7'] * v['Cbar7'] + 1e-12",
        "kind": "non-strict with absolute tolerance 1e-12",
        "boundary_example_at_C7_3.29_Cbar7_7_over_3.29": {
            "rhs_float": repr(rhsxf),
            "lhs_boundary": repr(lhsx),
            "exact_rhs": dstr(c7d * cbard, 30),
            "exact_excess_lhs_minus_rhs": dstr(excessx, 14),
            "relative_excess": dstr(excessx / (c7d * cbard), 12),
        },
        "nominal_relative_window_at_rhs_7": dstr(Decimal(EPS12) / Decimal(7), 12),
        "negative_rhs_tiny_case": {
            "C7": repr(c7n),
            "Cbar7": repr(cbn),
            "C7_x_Cbar7_lhs": repr(1e-12),
            "rhs_float_plus_tolerance": repr(rhs_neg_plus_tol),
            "exact_rhs": dstr(exact_rhs_neg, 12),
            "exact_excess_over_rhs": dstr(excess_neg, 14),
            "relative_excess_vs_abs_rhs": dstr(rel_neg, 12),
            "note": "passes the isolated submultiplicativity check; full gate rejects only complement duality",
        },
        "one_ulp_above_boundary_rejected": True,
    }

    # complement duality
    t_float = TARGET7
    deficit_threshold = Fraction(7) - Fraction(t_float)
    exact_prod = Decimal.from_float(C7_BOUND) * Decimal.from_float(CB_BOUND)
    exact_deficit = Decimal(7) - exact_prod
    comp = {
        "check": "complement_duality.C7_Cbar7",
        "source_expression": "v['C7'] * v['Cbar7'] >= 7.0 - 1e-9",
        "kind": "non-strict with absolute tolerance 1e-9",
        "nominal_tolerance": "1e-9",
        "threshold_double": repr(t_float),
        "threshold_double_exact": dstr(Decimal.from_float(t_float), 32),
        "threshold_deficit_below_7": frac_dec(deficit_threshold, 24),
        "threshold_relative_deficit": frac_dec(deficit_threshold / 7, 16),
        "empirical_boundary_pair": {
            "C7": repr(C7_BOUND),
            "Cbar7": repr(CB_BOUND),
            "product_float": repr(P_BOUND),
            "exact_product": dstr(exact_prod, 32),
            "exact_deficit_below_7": dstr(exact_deficit, 24),
            "exact_relative_deficit": dstr(exact_deficit / Decimal(7), 16),
            "one_ulp_lower_Cbar7": repr(CB_PREV),
            "one_ulp_lower_product_float": repr(P_PREV),
        },
    }

    # strict gate3 contours
    max_pass_c7 = NEXT_C7_DOWN
    min_pass_cbar = NEXT_CBAR_UP
    strict = {
        "vartheta_C7_true_decimal": dstr(v_true, 45),
        "vartheta_C7_verifier_double": repr(VARTHETA_C7),
        "vartheta_C7_verifier_minus_true": dstr(v_double - v_true, 12),
        "vartheta_C7_nearest_double_to_true": repr(float(v_true)),
        "vartheta_C7_documented_literal_in_COMMON_BRIEF": 3.3176672073940954,
        "documented_literal_equals_nextafter_down_of_verifier_constant": (
            3.3176672073940954 == NEXT_C7_DOWN
        ),
        "documented_literal_passes_strict_check": 3.3176672073940954 < VARTHETA_C7,
        "max_passing_C7_double": repr(max_pass_c7),
        "max_passing_C7_minus_verifier_threshold": dstr(
            Decimal.from_float(VARTHETA_C7) - Decimal.from_float(max_pass_c7), 12
        ),
        "max_passing_C7_shortfall_below_true_vartheta": dstr(
            v_true - Decimal.from_float(max_pass_c7), 12
        ),
        "max_passing_C7_relative_shortfall_below_true_vartheta": dstr(
            (v_true - Decimal.from_float(max_pass_c7)) / v_true, 12
        ),
        "next_double_above_max_passing_C7": repr(NEXT_C7_UP),
        "verifier_C7_required_string": f"< vartheta(C7) = {VARTHETA_C7:.16f}",
        "vartheta_C7_comp_true_decimal": dstr(vc_true, 45),
        "vartheta_C7_comp_verifier_double": repr(VARTHETA_C7_COMP),
        "vartheta_C7_comp_verifier_minus_true": dstr(vc_double - vc_true, 12),
        "min_passing_Cbar7_double": repr(min_pass_cbar),
        "min_passing_Cbar7_excess_over_verifier_threshold": dstr(
            Decimal.from_float(min_pass_cbar) - Decimal.from_float(VARTHETA_C7_COMP), 12
        ),
        "min_passing_Cbar7_excess_over_true_threshold": dstr(
            Decimal.from_float(min_pass_cbar) - vc_true, 12
        ),
        "min_passing_Cbar7_relative_excess_over_true_threshold": dstr(
            (Decimal.from_float(min_pass_cbar) - vc_true) / vc_true, 12
        ),
        "verifier_Cbar7_required_string": f"> vartheta(Cbar7) = {VARTHETA_C7_COMP:.16f}",
        "note": (
            "The verifier's C7 threshold double is above true vartheta by ~4.26e-16, and its "
            "Cbar7 threshold double is below true 7/vartheta by ~1.76e-16. No double lies "
            "strictly between true and verifier threshold in either direction; the practical "
            "effect is a 1-ULP-wide strict boundary at the documented C7 value."
        ),
    }

    rounding = {
        "epsilon_1e-12_exact_double_decimal": dstr(Decimal.from_float(EPS12), 34),
        "epsilon_1e-9_exact_double_decimal": dstr(Decimal.from_float(EPS9), 34),
        "nominal_deficit_0p999999999999e-12_Kbar2": repr(2 - 0.999999999999e-12),
        "boundary_Kbar2": repr(2 - EPS12),
        "nominal_subtol_deficit_maps_to_same_boundary_double": (
            (2 - 0.999999999999e-12) == (2 - EPS12)
        ),
    }

    return {
        "Kbar_validity": kbar,
        "C5_gate2": c5,
        "submultiplicative_C5_sq": c5sq,
        "submultiplicative_C7_sq": c7sq,
        "submultiplicative_C7_x_Cbar7": c7xc,
        "complement_duality": comp,
        "strict_gate3_and_constant_rounding": strict,
        "rounding_of_nominal_deficits": rounding,
    }


def compute_record_audit(case_results: dict) -> dict:
    base = case_results["control_strict_valid_all_ints"]["observed_verifier"]
    bad = case_results["tol_all_boundaries_full"]["observed_verifier"]
    tol_ids = [
        c["id"]
        for c in bad["checks"]
        if str(c["id"]).startswith(
            (
                "gate1.validity.",
                "gate1.submultiplicative.",
                "gate2.C5",
                "complement_duality.",
            )
        )
    ]
    req = {c["id"]: c["required"] for c in bad["checks"] if c["id"] in tol_ids}
    mention = sorted(k for k, s in req.items() if ("1e-12" in str(s) or "1e-9" in str(s)))
    strict_req = {
        c["id"]: c["required"]
        for c in bad["checks"]
        if str(c["id"]).startswith("gate3.")
    }
    all_keys = set(bad.get("gate_top_level_keys", []))
    flag_words = ("toler", "strict", "exceeded", "epsilon", "boundary")
    key_hits = sorted(k for k in all_keys if any(w in k.lower() for w in flag_words))
    check_key_hits = sorted(
        k
        for k in bad.get("check_record_keys", [])
        if any(w in k.lower() for w in flag_words)
    )
    return {
        "strict_valid_control_passed": base["passed"],
        "strict_valid_control_exit_code": base["verifier_exit_code"],
        "tolerance_boundary_table_passed": bad["passed"],
        "tolerance_boundary_table_exit_code": bad["verifier_exit_code"],
        "tolerance_boundary_table_failed_checks": bad["failed_checks"],
        "tolerance_boundary_table_warnings": bad["warnings"],
        "gate_top_level_keys": bad.get("gate_top_level_keys"),
        "check_record_keys": bad.get("check_record_keys"),
        "tolerance_flag_key_present": bool(key_hits or check_key_hits),
        "key_name_hits_for_tolerance_flag": key_hits + check_key_hits,
        "required_strings_for_tolerance_checks": req,
        "required_strings_mentioning_tolerance": mention,
        "required_strings_for_strict_checks": strict_req,
        "conclusion": (
            "gate_result.json records only boolean pass/fail plus observed numbers and a "
            "`required` string that OMITS the epsilon (e.g. '>= 2', '>= 7', 'C5_sq <= C5 * C5'). "
            "It emits no warning, no tolerance-used flag, no strict-margin field, and exit code 0 "
            "is identical to a strictly valid table. A boundary-saturated, exactly invalid table "
            "is therefore indistinguishable at the record level from a strict pass."
        ),
    }


PRIORITY_REASONS = {
    "tol_all_boundaries_full": (
        "Passes the full shared gate with failed_checks=[] while all 8 tolerance-bearing "
        "inequalities are strictly violated in exact real arithmetic at their boundary "
        "(deficits ~1e-12 for five checks, ~1e-9 for complement duality)."
    ),
    "underflow_C7sq_zero_rhs_allows_1e-12": (
        "Passes the full shared gate; exact C7^2=1e-400 but C7_sq=1e-12 is accepted because "
        "the verifier product underflows to 0.0. Relative violation ~1e388 (unbounded as C7->0)."
    ),
    "underflow_min_C7_with_maxfloat_Cbar7": (
        "Passes the full shared gate with C7~3.9e-308 and Cbar7=max_float; exact C7^2~1.5e-615, "
        "C7_sq=1e-12 accepted via rhs underflow. Relative violation ~6.6e602."
    ),
    "overflow_C5_square_rhs_inf": (
        "Passes the full shared gate; C5=1e308 makes the C5*C5 rhs overflow to +inf, so any "
        "finite C5_sq (here max_float) passes the submultiplicativity check vacuously; C5 also "
        "violates the proven Vrana squeeze C5 <= 2.5."
    ),
    "overflow_Cbar7_product_inf": (
        "Passes the full shared gate; Cbar7=1e308 makes C7*Cbar7 overflow to +inf, so both "
        "C7_x_Cbar7=max_float and complement duality pass vacuously; violates the Vrana squeeze."
    ),
    "negative_all_three_products_pass": (
        "Passes the full shared gate with C5_sq=C7_sq=C7_x_Cbar7=-1e308: no nonnegativity check "
        "exists and every submultiplicativity inequality is trivially true for negative lhs."
    ),
    "zero_products_pass": (
        "Passes the full shared gate with C5_sq=C7_sq=C7_x_Cbar7=0.0: submultiplicativity is "
        "vacuous for zero lhs and there is no calibration/lower-bound check on squared values."
    ),
    "negzero_products_pass": (
        "Passes the full shared gate with C5_sq=C7_sq=C7_x_Cbar7=-0.0: -0.0 accepted as a finite number."
    ),
    "subnormal_products_pass": (
        "Passes the full shared gate with subnormal (5e-324) squared/product entries."
    ),
    "C5_100_above_Vrana_squeeze_pass": (
        "Passes the full shared gate though C5=100 contradicts the proven Vrana co-homomorphism "
        "squeeze phi(C5) <= 2.5 (and phi(C5) <= phi(C7) < vartheta(C7))."
    ),
    "Cbar7_100_above_Vrana_squeeze_pass": (
        "Passes the full shared gate though Cbar7=100 contradicts phi(Cbar7) <= phi(C5) <= 2.5."
    ),
    "huge_Kbar_1e308_pass": (
        "Passes the full shared gate; Kbar validity has only a lower bound, so 1e308 is accepted."
    ),
    "strict_both_nextafter_ulp_boundary": (
        "Passes with both strict gate3 values on the adjacent double; C7 equals 3.3176672073940954, "
        "the vartheta(C7) literal printed in COMMON_BRIEF.md (verifier uses 3.317667207394096)."
    ),
}


def main() -> int:
    case_results: dict[str, dict] = {}
    with tempfile.TemporaryDirectory(prefix="p6w04_gate_") as td:
        tmp = Path(td)
        runs = [run_verifier_case(tmp, case) for case in CASES]

    for case, run in zip(CASES, runs):
        summary = summarize_gate(run)
        matches = expectation_matches(case, run["gate"])
        if case["expr"] is not None:
            input_values: object = {"_python_expression": case["expr"]}
        else:
            input_values = json_safe(case["values"])
        case_results[case["cid"]] = {
            "case_id": case["cid"],
            "category": case["category"],
            "description": case["description"],
            "input_values": input_values,
            "expected": {
                "passed": case["expected_passed"],
                "failed_checks": case["expected_failed"],
                "error_prefix": case["expected_error_prefix"],
            },
            "expectation_matches": matches,
            "observed_verifier": summary,
        }

    mismatches = [cid for cid, r in case_results.items() if not r["expectation_matches"]]
    passing = [cid for cid, r in case_results.items() if r["observed_verifier"]["passed"] is True]
    failing = [cid for cid, r in case_results.items() if r["observed_verifier"]["passed"] is False]

    priority = []
    for cid, reason in PRIORITY_REASONS.items():
        r = case_results[cid]
        priority.append(
            {
                "case_id": cid,
                "full_gate_passed": r["observed_verifier"]["passed"],
                "failed_checks": r["observed_verifier"]["failed_checks"],
                "why_invalid_or_notable": reason,
                "input_values": r["input_values"],
            }
        )

    selftest = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(VERIFIER), "--selftest"],
        cwd=str(ROOT),
        env={**os.environ, "CUDA_VISIBLE_DEVICES": "", "PYTHONDONTWRITEBYTECODE": "1"},
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )

    output = {
        "agent": "p6-w04",
        "pod": "pod6_redteam",
        "assignment": "tolerance-abuse and floating-point boundary attack on the shared Species-2 gate",
        "verifier": str(VERIFIER.relative_to(ROOT)),
        "gate_version": "2026-12-20-v1",
        "python_version": sys.version.split()[0],
        "float_format": "IEEE-754 binary64",
        "species2_check_catalog": [
            {
                "id": "gate1.validity.Kbar_2 / Kbar_3 / Kbar_4",
                "verifier_lines": "221-229",
                "expression": "v[Kbar_m] >= m - 1e-12  for m in (2,3,4)",
                "comparison": "non-strict >=, absolute tolerance 1e-12",
            },
            {
                "id": "gate1.submultiplicative.C5_sq / C7_sq / C7_x_Cbar7",
                "verifier_lines": "230-243",
                "expression": "v[lhs] <= v[a] * v[b] + 1e-12",
                "comparison": "non-strict <=, absolute tolerance 1e-12",
            },
            {
                "id": "gate2.C5",
                "verifier_lines": "244-250",
                "expression": "v['C5'] >= math.sqrt(5.0) - 1e-12",
                "comparison": "non-strict >=, absolute tolerance 1e-12",
            },
            {
                "id": "gate3.C7_below_vartheta",
                "verifier_lines": "251-257",
                "expression": "v['C7'] < 7*cos(pi/7)/(1+cos(pi/7))  [computed double]",
                "comparison": "STRICT <, no epsilon",
            },
            {
                "id": "gate3.Cbar7_above_vartheta",
                "verifier_lines": "258-264",
                "expression": "v['Cbar7'] > 7 / VARTHETA_C7  [computed double]",
                "comparison": "STRICT >, no epsilon",
            },
            {
                "id": "complement_duality.C7_Cbar7",
                "verifier_lines": "265-272",
                "expression": "v['C7'] * v['Cbar7'] >= 7.0 - 1e-9",
                "comparison": "non-strict >=, absolute tolerance 1e-9",
            },
            {
                "id": "output.values_finite (type/range gate)",
                "verifier_lines": "38-39, 209-219",
                "expression": "isinstance(x,(int,float)) and not isinstance(x,bool) and math.isfinite(float(x)); then float(x)",
                "comparison": "finite-number predicate; no positivity, upper-bound or monotonicity check",
            },
        ],
        "tolerance_and_rounding_windows": compute_windows(),
        "gate_record_audit": compute_record_audit(case_results),
        "cases": [case_results[c["cid"]] for c in CASES],
        "priority_passing_invalid_tables": priority,
        "verifier_selftest": {
            "exit_code": selftest.returncode,
            "stdout_last_line": selftest.stdout.strip().splitlines()[-1] if selftest.stdout.strip() else "",
        },
        "summary": {
            "n_cases": len(CASES),
            "n_full_gate_passed": len(passing),
            "n_full_gate_failed": len(failing),
            "passing_case_ids": passing,
            "failing_case_ids": failing,
            "expectation_mismatches": mismatches,
            "flagship_full_pass_exactly_invalid_table": "tol_all_boundaries_full",
            "headline_findings": [
                "The shared Species-2 gate accepts tables that violate every tolerance-bearing inequality strictly in exact arithmetic: tol_all_boundaries_full passes with failed_checks=[].",
                "Absolute tolerances are small (relative windows 2.5e-13 to 5.0e-13 for Kbar_m, 4.472e-13 for C5, ~2.0e-13 for C5_sq, ~9.23e-14 for C7_sq, ~1.43e-13 for C7_x_Cbar7, 1.42857e-10 for complement product), but C7_sq's relative window is unbounded as C7->0 because the rhs underflows to 0.0; C7=1e-200, C7_sq=1e-12 passes with exact relative violation ~1e388, and C7~3.9e-308 gives ~6.6e602.",
                "Overflow turns rhs into +inf: C5=1e308 or Cbar7=1e308 makes submultiplicativity and/or complement duality vacuous for any finite lhs (max_float accepted).",
                "Missing sign/upper-bound/monotonicity checks: C5_sq=C7_sq=C7_x_Cbar7=-1e308, 0.0, -0.0 or subnormal 5e-324 pass; C5=100 and Cbar7=100 pass while violating the proven Vrana squeeze phi(Cbar7)<=phi(C5)<=2.5; Kbar=1e308 passes the lower-bound-only validity check.",
                "Strict gate3 has no epsilon but the constants are rounded: verifier C7 threshold 3.317667207394096 exceeds true vartheta by 4.258e-16 and its Cbar7 threshold 2.109916264174742 is below true 7/vartheta by 1.764e-16. C7=3.3176672073940954 (the literal vartheta(C7) in COMMON_BRIEF.md) passes the verifier's strict `<` check with margin 4.44e-16; this is the largest passing double and is 1.829e-17 below true vartheta. Cbar7=2.1099162641747427 (nextafter threshold up) passes with margin 2.677e-16 above true 7/vartheta.",
                "gate_result.json keeps no record of tolerance use: required strings omit epsilon ('>= 2', 'C5_sq <= C5 * C5', '>= 7'), no warning/flag/tolerance field exists, exit code 0 and passed:true are identical to a strictly valid table.",
                "Rejection edges are clean at one ULP beyond tolerance (Kbar_2, C5, C5_sq, C7_sq, C7_x_Cbar7, complement product), at the strict thresholds (C7=vartheta fails, Cbar7=vartheta_comp fails), and for NaN/Inf/bool/string values. A huge JSON integer 10**400 raises an uncaught OverflowError (gate rejects with exit 2 but loses checks/failed_checks diagnostics).",
            ],
        },
    }
    print(json.dumps(json_safe(output), indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
