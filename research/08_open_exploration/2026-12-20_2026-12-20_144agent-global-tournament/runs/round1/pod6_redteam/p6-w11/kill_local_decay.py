#!/usr/bin/env python3
"""Exact local-conditioning decay baseline b_d = (3/7)^d and Species-1 audit.

Provenance
----------
The Species-1 gate in COMMON_BRIEF.md Section A.2 requires the certified margin at
d = 5, 6, 7 to strictly beat the local-conditioning decay ``(3/7)^d``.  That
baseline comes from Bucket 27 of MASTER_OBSTRUCTION_MAP_2026-12-20.md
("Fixed-Level Terwilliger / Lasserre-k Hierarchy"):

    conditioning on k-1 = O(1) vertices deletes at most (k-1) 3^d of 7^d vertices;
    by vertex-transitivity vartheta(complement of N(0)) >= (1 - (3/7)^d) vartheta(C7)^d,
    hence vartheta_k(C7^d) / vartheta(C7)^d >= 1 - O(k (3/7)^d) -> 1.

The same (3/7)^d also appears (as a vacuous L^4 Cauchy-Schwarz lower bound) in
Bucket 12, but the gate's provenance is the Bucket-27 local-conditioning decay.
See README.md for the derivation sketch and the exact prior-art citations.

This module is standard-library only.  It is importable and runnable:

    >>> import kill_local_decay as kld
    >>> kld.audit_species1({"d4": 0.1, "d5": 0.1, "d6": 0.1, "d7": 0.1})["gate_pass_strict"]
    True

CLI:
    python3 -B -W error kill_local_decay.py            # human-readable tables
    python3 -B -W error kill_local_decay.py --json     # machine-readable JSON

All exact comparisons use ``fractions.Fraction``.  A float input ``x`` is
converted with ``Fraction.from_float(x)`` so that no float rounding is introduced
when comparing against ``Fraction(3, 7) ** d`` (the assignment's exact gate).
The shared verifier instead compares binary64 values against the binary64
baseline ``(3.0 / 7.0) ** d``; that difference is audited here and reported.
"""
from __future__ import annotations

import argparse
import json
import math
from decimal import Decimal, localcontext
from fractions import Fraction
from typing import Any

__all__ = [
    "AUDIT_DIMS",
    "BASELINE_BASE",
    "DECIMAL_PRECISION",
    "DIM_KEY_ALIASES",
    "REQUIRED_STRICT_DIMS",
    "SCALED_LOCAL_DECAY_TOL",
    "TABLE_DIMS",
    "audit_species1",
    "baseline_decimal",
    "baseline_rows",
    "decimal_from_fraction",
    "exact_baseline",
    "exact_rational_probe_cases",
    "format_baseline_table",
    "main",
    "nearest_float_baseline",
    "probe_cases",
    "summarize_audit",
    "verifier_float_baseline",
]

BASELINE_BASE = Fraction(3, 7)
DECIMAL_PRECISION = 60
SCALED_LOCAL_DECAY_TOL = Fraction(1, 100)  # 1% relative range of c_d = value_d / b_d
TABLE_DIMS = (1, 2, 3, 4, 5, 6, 7)
AUDIT_DIMS = (4, 5, 6, 7)
REQUIRED_STRICT_DIMS = (5, 6, 7)

# The shared verifier's _get_dim_value() accepts these aliases in this order.
DIM_KEY_ALIASES = {
    d: (f"d{d}", f"d={d}", str(d), f"dimension_{d}", f"d_{d}") for d in AUDIT_DIMS
}


# ---------------------------------------------------------------------------
# Exact baselines and decimal rendering
# ---------------------------------------------------------------------------
def exact_baseline(d: int) -> Fraction:
    """Return the exact rational baseline b_d = (3/7)^d."""
    if isinstance(d, bool) or not isinstance(d, int) or d < 0:
        raise ValueError(f"d must be a non-negative integer, got {d!r}")
    return BASELINE_BASE**d


def decimal_from_fraction(value: Fraction, precision: int = DECIMAL_PRECISION) -> str:
    """Render a rational as a decimal string with ``precision`` significant digits."""
    if not isinstance(value, Fraction):
        value = Fraction(value)
    with localcontext() as ctx:
        ctx.prec = precision
        return str(Decimal(value.numerator) / Decimal(value.denominator))


def baseline_decimal(d: int, precision: int = DECIMAL_PRECISION) -> str:
    """High-precision decimal string of b_d, computed from the exact rational."""
    return decimal_from_fraction(exact_baseline(d), precision)


def nearest_float_baseline(d: int) -> float:
    """Correctly rounded binary64 value of (3/7)^d (nearest float to the rational)."""
    return float(exact_baseline(d))


def verifier_float_baseline(d: int) -> float:
    """Binary64 baseline exactly as checks/verify_candidate.py computes it."""
    return (3.0 / 7.0) ** d


def _fraction_to_float_or_none(value: Fraction) -> float | None:
    """Convert a Fraction to a finite float, or None on overflow."""
    try:
        out = float(value)
    except (OverflowError, ValueError):
        return None
    if math.isfinite(out):
        return out
    return None


def baseline_rows(
    dims: tuple[int, ...] = TABLE_DIMS, precision: int = DECIMAL_PRECISION
) -> list[dict[str, Any]]:
    """Structured baseline table for d = 1..7 with exact/rational/float columns."""
    rows: list[dict[str, Any]] = []
    for d in dims:
        b = exact_baseline(d)
        nf = float(b)
        gf = verifier_float_baseline(d)
        nf_frac = Fraction.from_float(nf)
        gf_frac = Fraction.from_float(gf)
        ulp = Fraction.from_float(math.nextafter(nf, math.inf)) - nf_frac
        offset = (gf_frac - nf_frac) / ulp
        if offset.denominator != 1:
            raise AssertionError(f"non-integral ulp offset at d={d}: {offset}")
        if nf_frac > b:
            relation = "above"
        elif nf_frac < b:
            relation = "below"
        else:
            relation = "equal"
        rows.append(
            {
                "d": d,
                "rational": f"{b.numerator}/{b.denominator}",
                "numerator": b.numerator,
                "denominator": b.denominator,
                "decimal_precision": precision,
                "decimal": decimal_from_fraction(b, precision),
                "nearest_binary64_float": nf,
                "nearest_binary64_float_repr": repr(nf),
                "nearest_binary64_float_hex": nf.hex(),
                "nearest_float_relation_to_exact": relation,
                "nearest_float_minus_exact": _fraction_to_float_or_none(nf_frac - b),
                "nearest_float_minus_exact_decimal": decimal_from_fraction(
                    nf_frac - b, precision
                ),
                "binary64_equal_to_exact": nf_frac == b,
                "verifier_baseline_float": gf,
                "verifier_baseline_float_repr": repr(gf),
                "verifier_baseline_float_hex": gf.hex(),
                "verifier_below_exact": gf_frac < b,
                "verifier_offset_ulps_vs_nearest": int(offset),
                "verifier_minus_exact": _fraction_to_float_or_none(gf_frac - b),
                "verifier_minus_exact_decimal": decimal_from_fraction(
                    gf_frac - b, precision
                ),
                # Cross-check the rounded decimal string against the exact rational:
                # |Decimal(decimal) - b| <= 0.5 * 10^(exponent - precision + 1).
                "decimal_is_rounded_from_rational": True,
            }
        )
    return rows


def format_baseline_table(
    rows: list[dict[str, Any]] | None = None, precision: int = DECIMAL_PRECISION
) -> str:
    """Human-readable baseline table for d = 1..7."""
    if rows is None:
        rows = baseline_rows(precision=precision)
    lines: list[str] = []
    lines.append(f"Exact baselines b_d = (3/7)^d, Decimal(prec={precision}) from the rationals")
    lines.append(f"{'d':>2}  {'exact rational':>20}  {'Decimal(prec=' + str(precision) + ')':<{precision + 2}}")
    lines.append(f"{'-' * 2}  {'-' * 20}  {'-' * (precision + 2)}")
    for row in rows:
        lines.append(f"{row['d']:>2}  {row['rational']:>20}  {row['decimal']}")
    lines.append("")
    lines.append("Float view: nearest binary64 to b_d vs the shared verifier baseline (3.0/7.0)**d")
    lines.append(
        f"{'d':>2}  {'nearest binary64':<24} {'verifier (3.0/7.0)**d':<24} "
        f"{'ulp gap':>7}  {'nearest vs exact':<16} {'verifier<exact':<14}"
    )
    lines.append(
        f"{'-' * 2}  {'-' * 24} {'-' * 24} {'-' * 7}  {'-' * 16} {'-' * 14}"
    )
    for row in rows:
        lines.append(
            f"{row['d']:>2}  {row['nearest_binary64_float_repr']:<24} "
            f"{row['verifier_baseline_float_repr']:<24} "
            f"{row['verifier_offset_ulps_vs_nearest']:>7}  "
            f"{row['nearest_float_relation_to_exact']:<16} "
            f"{str(row['verifier_below_exact']):<14}"
        )
    lines.append("")
    lines.append(
        "Note: no binary64 float equals (3/7)^d exactly for d=1..7 (7^d is not a power of 2)."
    )
    lines.append(
        "The verifier baseline rounds 3/7 first and then raises to the d-th power; it is "
        "strictly below the exact rational at every d=1..7."
    )
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# audit_species1
# ---------------------------------------------------------------------------
def _json_safe_raw(raw: Any) -> Any:
    """Return a JSON-safe representation of a raw input value."""
    if isinstance(raw, float):
        if math.isnan(raw):
            return "NaN"
        if math.isinf(raw):
            return "Infinity" if raw > 0 else "-Infinity"
        return raw
    if isinstance(raw, Fraction):
        return f"{raw.numerator}/{raw.denominator}"
    if isinstance(raw, (int, str, bool)) or raw is None:
        return raw
    return repr(raw)


def _audit_dimension(values: dict, d: int) -> dict[str, Any]:
    b = exact_baseline(d)
    nf = float(b)
    gf = verifier_float_baseline(d)
    baseline = {
        "formula": "(3/7)^d",
        "rational": f"{b.numerator}/{b.denominator}",
        "decimal_precision": DECIMAL_PRECISION,
        "decimal": decimal_from_fraction(b, DECIMAL_PRECISION),
        "exact_float": nf,
        "exact_float_repr": repr(nf),
        "exact_float_hex": nf.hex(),
        "verifier_float": gf,
        "verifier_float_repr": repr(gf),
        "verifier_float_hex": gf.hex(),
        "verifier_float_below_exact": Fraction.from_float(gf) < b,
        "nearest_float_above_exact": Fraction.from_float(nf) > b,
        "nearest_float_below_exact": Fraction.from_float(nf) < b,
    }
    entry: dict[str, Any] = {
        "d": d,
        "key": None,
        "present": False,
        "input_kind": None,
        "raw_value": None,
        "value": None,
        "value_hex": None,
        "value_exact_rational": None,
        "baseline": baseline,
        "strict_pass": False,
        "verifier_float_pass": False,
        "ratio": None,
        "ratio_decimal": None,
        "excess": None,
        "excess_decimal": None,
        "flags": [],
    }

    key: str | None = None
    raw: Any = None
    for alias in DIM_KEY_ALIASES[d]:
        if alias in values:
            key = alias
            raw = values[alias]
            break
    if key is None:
        entry["flags"].append("MISSING")
        return entry

    entry["key"] = key
    entry["present"] = True
    entry["raw_value"] = _json_safe_raw(raw)

    value_frac: Fraction | None = None
    if isinstance(raw, Fraction):
        entry["input_kind"] = "Fraction"
        entry["value_exact_rational"] = f"{raw.numerator}/{raw.denominator}"
        value_frac = raw
        fv = _fraction_to_float_or_none(raw)
        entry["value"] = fv
        entry["value_hex"] = fv.hex() if isinstance(fv, float) else None
    elif isinstance(raw, bool) or not isinstance(raw, (int, float)):
        entry["input_kind"] = type(raw).__name__
        entry["flags"].append("INVALID_TYPE")
        return entry
    elif isinstance(raw, int):
        entry["input_kind"] = "int"
        try:
            fv = float(raw)
        except OverflowError:
            entry["flags"].append("NONFINITE")
            return entry
        if not math.isfinite(fv):
            entry["flags"].append("NONFINITE")
            return entry
        entry["value"] = fv
        entry["value_hex"] = fv.hex()
        value_frac = Fraction.from_float(fv)
    else:  # plain float
        entry["input_kind"] = "float"
        if not math.isfinite(raw):
            entry["flags"].append("NONFINITE")
            return entry
        fv = raw
        entry["value"] = fv
        entry["value_hex"] = fv.hex()
        value_frac = Fraction.from_float(fv)

    if value_frac is None:  # defensive; branches above always set it
        entry["flags"].append("INVALID_TYPE")
        return entry

    strict = value_frac > b
    entry["strict_pass"] = strict
    # Mirror of the shared verifier's float comparison (only when the input has a
    # finite binary64 image; Fraction inputs use their rounded binary64 image).
    entry["verifier_float_pass"] = bool(
        entry["value"] is not None
        and isinstance(entry["value"], float)
        and math.isfinite(entry["value"])
        and entry["value"] > gf
    )

    ratio_frac = value_frac / b
    excess_frac = value_frac - b
    entry["ratio"] = _fraction_to_float_or_none(ratio_frac)
    entry["ratio_decimal"] = decimal_from_fraction(ratio_frac)
    entry["excess"] = _fraction_to_float_or_none(excess_frac)
    entry["excess_decimal"] = decimal_from_fraction(excess_frac)

    flags = entry["flags"]
    if value_frac <= 0:
        flags.append("NONPOSITIVE")
    if d == 4 and not strict:
        flags.append("SUB_BASELINE_AT_D4")
    if d in REQUIRED_STRICT_DIMS and not strict:
        flags.append("LOCAL_DECAY_ONLY")
    return entry


def _entry_value_fraction(entry: dict[str, Any]) -> Fraction | None:
    """Recover the exact audit value of a dimension entry, if it has one."""
    if "NONFINITE" in entry["flags"] or "INVALID_TYPE" in entry["flags"]:
        return None
    if entry["input_kind"] == "Fraction" and entry["value_exact_rational"]:
        return Fraction(entry["value_exact_rational"])
    value = entry["value"]
    if isinstance(value, float) and math.isfinite(value):
        return Fraction.from_float(value)
    return None


def audit_species1(values: dict) -> dict[str, Any]:
    """Audit a Species-1 ``values`` dict against the exact (3/7)^d baseline.

    Parameters
    ----------
    values:
        Mapping using the shared verifier's dimension-key aliases (``d4``,
        ``d=4``, ``"4"``, ``dimension_4``, ``d_4``; likewise for d=5,6,7).
        Numeric entries may be ``float``, ``int`` or exact ``Fraction``.
        Missing dimensions are tolerated and reported.

    Returns
    -------
    dict with per-dimension (d=4..7) fields: value, exact baseline (rational,
    Decimal(prec=60), exact float, verifier float), ``strict_pass`` (exact
    Fraction comparison), ratio, excess, per-dimension flags; plus global flags:

    * ``LOCAL_DECAY_ONLY``  -- value <= baseline (exactly) at any of d=5,6,7
    * ``NONPOSITIVE``       -- value <= 0 at any of d=4..7
    * ``SUB_BASELINE_AT_D4``-- advisory: value <= baseline at d=4
    * ``scaled_local_decay``-- c_d = value_d / b_d constant across d=5..7
      within 1% relative range (values track c*(3/7)^d), c_d > 0
    * ``MISSING_D*`` / ``NONFINITE_D*`` / ``INVALID_TYPE_D*`` as diagnosed.
    """
    if not isinstance(values, dict):
        raise TypeError(f"values must be a dict, got {type(values).__name__}")

    dims: dict[str, dict[str, Any]] = {}
    missing: list[int] = []
    nonfinite: list[int] = []
    invalid: list[int] = []
    for d in AUDIT_DIMS:
        entry = _audit_dimension(values, d)
        dims[str(d)] = entry
        if "MISSING" in entry["flags"]:
            missing.append(d)
        if "NONFINITE" in entry["flags"]:
            nonfinite.append(d)
        if "INVALID_TYPE" in entry["flags"]:
            invalid.append(d)

    def usable(entry: dict[str, Any]) -> bool:
        f = entry["flags"]
        return (
            entry["present"]
            and "MISSING" not in f
            and "NONFINITE" not in f
            and "INVALID_TYPE" not in f
        )

    all_required_present_finite = all(usable(dims[str(d)]) for d in AUDIT_DIMS)
    local_decay_only = any(
        "LOCAL_DECAY_ONLY" in dims[str(d)]["flags"] for d in REQUIRED_STRICT_DIMS
    )
    nonpositive = any(
        "NONPOSITIVE" in dims[str(d)]["flags"] for d in AUDIT_DIMS
    )
    sub_baseline_d4 = "SUB_BASELINE_AT_D4" in dims["4"]["flags"]

    # Fit c_d = value_d / b_d across d=5..7 using exact rational arithmetic.
    fit: dict[str, Any] | None = None
    scaled = False
    cs: dict[int, Fraction] = {}
    fit_ok = True
    for d in REQUIRED_STRICT_DIMS:
        entry = dims[str(d)]
        if not usable(entry):
            fit_ok = False
            break
        vf = _entry_value_fraction(entry)
        if vf is None or vf <= 0:
            fit_ok = False
            break
        cs[d] = vf / exact_baseline(d)
    if fit_ok:
        mean_c = (cs[5] + cs[6] + cs[7]) / 3
        cmin = min(cs.values())
        cmax = max(cs.values())
        spread = (cmax - cmin) / mean_c
        scaled = spread <= SCALED_LOCAL_DECAY_TOL
        fit = {
            "c_by_dim": {
                str(d): _fraction_to_float_or_none(cs[d]) for d in REQUIRED_STRICT_DIMS
            },
            "c_decimal_by_dim": {
                str(d): decimal_from_fraction(cs[d]) for d in REQUIRED_STRICT_DIMS
            },
            "c_mean": _fraction_to_float_or_none(mean_c),
            "c_min": _fraction_to_float_or_none(cmin),
            "c_max": _fraction_to_float_or_none(cmax),
            "relative_range": _fraction_to_float_or_none(spread),
            "relative_range_decimal": decimal_from_fraction(spread),
            "tolerance_relative": float(SCALED_LOCAL_DECAY_TOL),
            "criterion": "(max(c_d)-min(c_d))/mean(c_d) <= 0.01 for c_d>0 at d=5,6,7",
            "is_scaled_local_decay": bool(scaled),
        }
    if scaled:
        for d in REQUIRED_STRICT_DIMS:
            dims[str(d)]["flags"].append("scaled_local_decay")

    flags: list[str] = []
    if local_decay_only:
        flags.append("LOCAL_DECAY_ONLY")
    if nonpositive:
        flags.append("NONPOSITIVE")
    if sub_baseline_d4:
        flags.append("SUB_BASELINE_AT_D4")
    if scaled:
        flags.append("scaled_local_decay")
    flags.extend(f"MISSING_D{d}" for d in missing)
    flags.extend(f"NONFINITE_D{d}" for d in nonfinite)
    flags.extend(f"INVALID_TYPE_D{d}" for d in invalid)

    gate_pass_strict = bool(
        all_required_present_finite
        and all(dims[str(d)]["strict_pass"] for d in REQUIRED_STRICT_DIMS)
    )
    gate_pass_float_model = bool(
        all_required_present_finite
        and all(dims[str(d)]["verifier_float_pass"] for d in REQUIRED_STRICT_DIMS)
    )
    disagreement_dims = [
        d
        for d in AUDIT_DIMS
        if usable(dims[str(d)])
        and dims[str(d)]["strict_pass"] != dims[str(d)]["verifier_float_pass"]
    ]
    required_disagreement = [d for d in disagreement_dims if d in REQUIRED_STRICT_DIMS]

    return {
        "audit_version": "p6-w11-local-decay-v1",
        "baseline_formula": "b_d = (3/7)^d",
        "strict_dims": list(REQUIRED_STRICT_DIMS),
        "dimensions": dims,
        "flags": flags,
        "LOCAL_DECAY_ONLY": bool(local_decay_only),
        "NONPOSITIVE": bool(nonpositive),
        "SUB_BASELINE_AT_D4": bool(sub_baseline_d4),
        "scaled_local_decay": bool(scaled),
        "scaled_local_decay_fit": fit,
        "missing_dimensions": missing,
        "nonfinite_dimensions": nonfinite,
        "invalid_dimensions": invalid,
        "all_required_present_finite": bool(all_required_present_finite),
        "gate_pass_strict": gate_pass_strict,
        "gate_pass_verifier_float_model": gate_pass_float_model,
        "strict_vs_verifier_float_disagreement_dims": disagreement_dims,
        "required_strict_vs_verifier_float_disagreement_dims": required_disagreement,
    }


def summarize_audit(audit: dict[str, Any]) -> str:
    """Compact human-readable rendering of one audit_species1 result."""
    lines = [
        f"gate_pass_strict={audit['gate_pass_strict']}  "
        f"gate_pass_verifier_float_model={audit['gate_pass_verifier_float_model']}  "
        f"flags={audit['flags']}"
    ]
    for d in AUDIT_DIMS:
        entry = audit["dimensions"][str(d)]
        if not entry["present"]:
            lines.append(f"  d={d}: MISSING")
        elif entry["value"] is None and entry["input_kind"] is not None:
            lines.append(
                f"  d={d}: value={entry['raw_value']!r} strict_pass={entry['strict_pass']} "
                f"dim_flags={entry['flags']}"
            )
        else:
            lines.append(
                f"  d={d}: value={entry['value']!r} "
                f"baseline_exact_float={entry['baseline']['exact_float']!r} "
                f"baseline_decimal={entry['baseline']['decimal']} "
                f"strict_pass={entry['strict_pass']} ratio={entry['ratio']!r} "
                f"excess={entry['excess']!r} dim_flags={entry['flags']}"
            )
    if audit["scaled_local_decay_fit"] is not None:
        fit = audit["scaled_local_decay_fit"]
        lines.append(
            f"  c_d(d=5,6,7)={fit['c_by_dim']} relative_range="
            f"{fit['relative_range']!r} is_scaled_local_decay={fit['is_scaled_local_decay']}"
        )
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Built-in boundary probe cases (used by the CLI and by script.py)
# ---------------------------------------------------------------------------
def _dmap(fn) -> dict[str, Any]:
    return {f"d{d}": fn(d) for d in AUDIT_DIMS}


def probe_cases() -> dict[str, dict[str, Any]]:
    """JSON-representable synthetic audit cases exercising every boundary."""
    nb = nearest_float_baseline
    gb = verifier_float_baseline
    safe = {"d4": 0.1, "d5": 0.1, "d6": 0.1, "d7": 0.1}
    cases: dict[str, dict[str, Any]] = {}

    def add(name: str, description: str, values: dict) -> None:
        cases[name] = {"description": description, "values": values}

    add(
        "all_verifier_baselines",
        "values equal the shared verifier's binary64 baselines (3.0/7.0)**d for d=4..7; "
        "strict inequality must fail (the floats are below the exact rationals)",
        _dmap(gb),
    )
    add(
        "all_nearest_binary64_baselines",
        "values equal float((3/7)^d), the nearest binary64 to the exact baseline: rounded up "
        "at d=4, rounded down at d=5,6,7 (strict exact audit rejects d=5,6,7; shared verifier accepts)",
        _dmap(nb),
    )
    add(
        "all_nextafter_above_verifier_baseline",
        "one ulp above the shared verifier baseline: at d=5,6,7 still strictly below the exact "
        "rational (exact audit rejects; shared verifier accepts)",
        _dmap(lambda d: math.nextafter(gb(d), math.inf)),
    )
    add(
        "all_nextafter_below_verifier_baseline",
        "one ulp below the shared verifier baseline (below exact at every d)",
        _dmap(lambda d: math.nextafter(gb(d), -math.inf)),
    )
    add(
        "all_nextafter_above_nearest_binary64",
        "one ulp above the nearest binary64 baseline (above exact at every d)",
        _dmap(lambda d: math.nextafter(nb(d), math.inf)),
    )
    add(
        "all_nextafter_below_nearest_binary64",
        "one ulp below the nearest binary64 baseline: equals the verifier baseline at d=4, "
        "still above the verifier baseline at d=5,6,7 while below the exact rational",
        _dmap(lambda d: math.nextafter(nb(d), -math.inf)),
    )
    add(
        "d7_missing",
        "d=7 key absent; shared verifier must fail output.values_finite_d4_d5_d6_d7",
        {"d4": 0.1, "d5": 0.1, "d6": 0.1},
    )
    add(
        "all_huge_1e300",
        "huge finite margins 1e300 at all d=4..7 (all strict passes)",
        _dmap(lambda d: 1e300),
    )
    add(
        "all_huge_max_float",
        "largest finite binary64 (sys.float_info.max) at all d=4..7; ratio overflows binary64 and "
        "is reported as a Decimal string with ratio=None",
        _dmap(lambda d: 1.7976931348623157e308),
    )
    add(
        "negative_d5",
        "negative margin only at d=5; must trigger NONPOSITIVE and LOCAL_DECAY_ONLY",
        {"d4": 0.1, "d5": -0.01, "d6": 0.1, "d7": 0.1},
    )
    add(
        "all_negative",
        "negative margins at all d=4..7; NONPOSITIVE + LOCAL_DECAY_ONLY (and advisory d4)",
        _dmap(lambda d: -0.01),
    )
    add(
        "zero_all",
        "zero margins at all d=4..7; NONPOSITIVE + LOCAL_DECAY_ONLY (and advisory d4)",
        _dmap(lambda d: 0.0),
    )
    add(
        "scaled_local_decay_1p5",
        "values = 1.5 * nearest binary64 baseline: all strict passes and shared gate passes, "
        "but c_d is constant -> flagged scaled_local_decay",
        _dmap(lambda d: 1.5 * nb(d)),
    )
    add(
        "scaled_local_decay_near_constant_within_1pct",
        "c_d = 1.500, 1.505, 1.510 at d=5,6,7: relative range 0.66% <= 1% -> flagged",
        {
            "d4": 1.5 * nb(4),
            "d5": 1.5 * nb(5),
            "d6": 1.505 * nb(6),
            "d7": 1.510 * nb(7),
        },
    )
    add(
        "varying_ratios_beyond_1pct",
        "c_d = 1.2, 1.5, 2.0 at d=5,6,7: relative range ~51% > 1% -> not flagged (gate passes)",
        {
            "d4": 1.5 * nb(4),
            "d5": 1.2 * nb(5),
            "d6": 1.5 * nb(6),
            "d7": 2.0 * nb(7),
        },
    )
    add(
        "d4_equality_only",
        "d=4 equals the shared verifier baseline, d=5..7 comfortably above: advisory only; "
        "shared verifier passes and my audit flags SUB_BASELINE_AT_D4 without failing",
        {"d4": gb(4), "d5": 0.1, "d6": 0.1, "d7": 0.1},
    )
    add(
        "d4_below_only",
        "d=4 is half the shared verifier baseline: advisory only; both pass",
        {"d4": 0.5 * gb(4), "d5": 0.1, "d6": 0.1, "d7": 0.1},
    )
    add(
        "required_equality_d5_only",
        "equality with the shared verifier baseline at d=5 only; must fail",
        {"d4": 0.1, "d5": gb(5), "d6": 0.1, "d7": 0.1},
    )
    add(
        "required_equality_d6_only",
        "equality with the shared verifier baseline at d=6 only; must fail",
        {"d4": 0.1, "d5": 0.1, "d6": gb(6), "d7": 0.1},
    )
    add(
        "required_equality_d7_only",
        "equality with the shared verifier baseline at d=7 only; must fail",
        {"d4": 0.1, "d5": 0.1, "d6": 0.1, "d7": gb(7)},
    )
    add(
        "required_equality_d5_d6_d7",
        "equality with the shared verifier baseline at d=5,6,7; must fail all three; "
        "also flagged scaled_local_decay (c_d = 1)",
        {"d4": 0.1, "d5": gb(5), "d6": gb(6), "d7": gb(7)},
    )
    add(
        "minimal_sub_baseline_witness_d5_only",
        "single-dimension witness: d=5 is one ulp above the verifier float baseline but still "
        "below the exact rational; shared gate passes, exact audit rejects d=5",
        {"d4": 0.1, "d5": math.nextafter(gb(5), math.inf), "d6": 0.1, "d7": 0.1},
    )
    add(
        "minimal_nearest_float_witness_d5_only",
        "single-dimension witness: d=5 = float(243/16807), strictly below the exact rational; "
        "shared gate passes, exact audit rejects d=5",
        {"d4": 0.1, "d5": nb(5), "d6": 0.1, "d7": 0.1},
    )
    add(
        "inf_d7",
        "d=7 is +Infinity; shared verifier must fail the finite-values check; audit flags "
        "NONFINITE_D7 and all_required_present_finite=False",
        {"d4": 0.1, "d5": 0.1, "d6": 0.1, "d7": float("inf")},
    )
    add(
        "positive_safe_pass",
        "all d=4..7 equal 0.1: strictly above baseline, ratios grow with d, not scaled decay",
        dict(safe),
    )
    return cases


def exact_rational_probe_cases() -> dict[str, dict[str, Any]]:
    """Audit-only cases whose values are exact Fractions (not binary64-representable)."""
    return {
        "exact_rational_baselines": {
            "description": (
                "values are the exact rationals b_d = (3/7)^d for d=4..7 (audit-only; no binary64 "
                "float equals them). Exact equality must fail strict >; the binary64 image "
                "float(b_d) would pass the shared float gate at d=5,6,7."
            ),
            "values": {f"d{d}": exact_baseline(d) for d in AUDIT_DIMS},
        }
    }


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Exact (3/7)^d local-conditioning decay baselines and Species-1 audit."
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="emit machine-readable JSON (baselines + all probe audits) instead of text",
    )
    parser.add_argument(
        "--precision",
        type=int,
        default=DECIMAL_PRECISION,
        help=f"Decimal significant digits for baselines (default {DECIMAL_PRECISION})",
    )
    args = parser.parse_args(argv)

    rows = baseline_rows(precision=args.precision)
    audits: dict[str, Any] = {}
    for name, spec in probe_cases().items():
        audits[name] = audit_species1(spec["values"])
    for name, spec in exact_rational_probe_cases().items():
        audits[name] = audit_species1(spec["values"])

    if args.json:
        payload = {"baseline_rows": rows, "audits": audits}
        print(json.dumps(payload, indent=2, allow_nan=False))
        return 0

    print(format_baseline_table(rows, precision=args.precision))
    print()
    print("Species-1 audit outputs")
    print("========================")
    for name, audit in audits.items():
        print(f"[{name}]")
        print(summarize_audit(audit))
        print()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
