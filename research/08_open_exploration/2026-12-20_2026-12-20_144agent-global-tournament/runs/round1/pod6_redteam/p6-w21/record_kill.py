#!/usr/bin/env python3
"""Benchmark sanity and Lovasz-theta kill rules for C7 strong powers d=1..7.

This module is importable and also provides a CLI.

Facts encoded (from the master obstruction map and COMMON_BRIEF):
  * alpha(C7) = 3, alpha(C7^2) = 10, alpha(C7^3) = 33 (trusted map benchmarks).
  * Staged record code sizes: M = 108 (d=4), 367 (d=5), 1109 (d=6),
    3670 and 3686 (d=7).
  * vartheta(C7) = 7*cos(pi/7)/(1+cos(pi/7)).
  * Lovasz theta is multiplicative for the strong product and alpha(G) <= theta(G),
    so alpha(C7^boxtimes d) <= theta(C7)^d.  Since alpha is an integer:
        alpha(C7^boxtimes d) <= floor(theta(C7)^d).

The floor ceilings for d=1..7 are certified twice:
  1. 120-digit Decimal pi/cos (used for the 60-digit reporting strings), and
  2. exact rational interval bisection on the minimal polynomial
        8c^3 - 4c^2 - 4c + 1 = 0,  c = cos(pi/7),
     followed by exact Fraction arithmetic for vartheta^d.
The relative placement of the float floors is also reported.

Nothing here is a new upper-bound engine: this is a sanity/kill filter built on
the already-known Lovasz-theta ceiling.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
from decimal import Decimal, ROUND_FLOOR, localcontext
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

AGENT = "p6-w21"
POD = "pod6_redteam"
SUBTEAM = "redteam"
VERSION = "1.0"

DECIMAL_DIGITS = 60
DECIMAL_WORK_PREC = 120
BISECTION_STEPS = 120

# Trusted benchmark tables from the map / COMMON_BRIEF.
ALPHA_EXACT = {1: 3, 2: 10, 3: 33}
KNOWN_RECORD_SIZES = {4: (108,), 5: (367,), 6: (1109,), 7: (3670, 3686)}
KNOWN_LOWER_BOUND = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367, 6: 1109, 7: 3686}

# Certified below by exact rational interval arithmetic and by 120-digit Decimal.
FLOOR_CEILINGS = {1: 3, 2: 11, 3: 36, 4: 121, 5: 401, 6: 1333, 7: 4424}

# Certified Lean lower bound on Theta(C7), map opening line 4 / COMMON_BRIEF line 40.
CERTIFIED_THETA_LOWER_BOUND = "3.258840066218353"

VERDICT_ABOVE = "IMPOSSIBLE_ABOVE_VARTHETA_CEILING"
VERDICT_PLAUSIBLE = "PLAUSIBLE_NOT_VERIFIED"
VERDICT_BELOW = "IMPOSSIBLE_BELOW_KNOWN_LOWER"
VERDICT_EXACT = "IMPOSSIBLE_EXACT_KNOWN"
VERDICT_VOCABULARY = (
    VERDICT_ABOVE,
    VERDICT_PLAUSIBLE,
    VERDICT_BELOW,
    VERDICT_EXACT,
)

MAP_CITATION = (
    "research/01_spectral_and_upper_atlas/"
    "MASTER_OBSTRUCTION_MAP_2026-12-20.md"
)
BRIEF_CITATION = (
    "research/08_open_exploration/"
    "2026-12-20_2026-12-20_144agent-global-tournament/COMMON_BRIEF.md"
)

RECORD_ROWS = (
    {
        "d": 4,
        "M": 108,
        "format": "txt",
        "seed": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
    },
    {
        "d": 5,
        "M": 367,
        "format": "txt",
        "seed": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
    },
    {
        "d": 6,
        "M": 1109,
        "format": "txt",
        "seed": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt",
    },
    {
        "d": 7,
        "M": 3670,
        "format": "json",
        "seed": "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json",
    },
    {
        "d": 7,
        "M": 3686,
        "format": "txt",
        "seed": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
    },
)


# ---------------------------------------------------------------------------
# High-precision Decimal constants
# ---------------------------------------------------------------------------


def _atan_inv(n: int) -> Decimal:
    """arctan(1/n) from its Taylor series, evaluated at DECIMAL_WORK_PREC."""
    with localcontext() as ctx:
        ctx.prec = DECIMAL_WORK_PREC
        x = Decimal(1) / Decimal(n)
        x2 = x * x
        term = x
        total = x
        k = 1
        while True:
            term = -term * x2
            add = term / Decimal(2 * k + 1)
            if add == 0:
                break
            total += add
            k += 1
        return +total


def _decimal_pi() -> Decimal:
    """Machin's formula: pi = 16*arctan(1/5) - 4*arctan(1/239)."""
    with localcontext() as ctx:
        ctx.prec = DECIMAL_WORK_PREC
        return +(Decimal(16) * _atan_inv(5) - Decimal(4) * _atan_inv(239))


def _decimal_cos(x: Decimal) -> Decimal:
    """cos(x) from its Taylor series, evaluated at DECIMAL_WORK_PREC."""
    with localcontext() as ctx:
        ctx.prec = DECIMAL_WORK_PREC
        term = Decimal(1)
        total = term
        k = 1
        while True:
            term = -term * x * x / Decimal((2 * k - 1) * (2 * k))
            if term == 0:
                break
            total += term
            k += 1
        return +total


@lru_cache(maxsize=1)
def high_precision_constants() -> dict:
    """pi, cos(pi/7), vartheta(C7), and vartheta(C7)^d for d=1..7."""
    with localcontext() as ctx:
        ctx.prec = DECIMAL_WORK_PREC
        pi = _decimal_pi()
        cos_pi_7 = _decimal_cos(pi / Decimal(7))
        vartheta = Decimal(7) * cos_pi_7 / (Decimal(1) + cos_pi_7)
        powers = {d: +(vartheta**d) for d in range(1, 8)}
    return {
        "pi": pi,
        "cos_pi_7": cos_pi_7,
        "vartheta": vartheta,
        "powers": powers,
    }


def fmt_decimal(x: Decimal, digits: int = DECIMAL_DIGITS) -> str:
    """Fixed-point decimal string rounded to `digits` fractional digits."""
    with localcontext() as ctx:
        ctx.prec = max(DECIMAL_WORK_PREC, digits + 20)
        quantum = Decimal(1).scaleb(-digits)
        return format(x.quantize(quantum), "f")


def decimal_floor_of_power(d: int) -> int:
    with localcontext() as ctx:
        ctx.prec = DECIMAL_WORK_PREC
        power = high_precision_constants()["powers"][d]
        return int(power.to_integral_value(rounding=ROUND_FLOOR))


# ---------------------------------------------------------------------------
# Exact rational certification of the floor ceilings
# ---------------------------------------------------------------------------


def _cos_pi_7_polynomial(x: Fraction) -> Fraction:
    """p(x) = 8x^3 - 4x^2 - 4x + 1; cos(pi/7) is its root in (0.9, 0.91)."""
    return 8 * x**3 - 4 * x**2 - 4 * x + 1


@lru_cache(maxsize=1)
def exact_rational_certification() -> dict:
    """Certify floor(vartheta(C7)^d), d=1..7, using Fraction arithmetic only.

    p(0.9) = -1/125 < 0 and p(0.91) = 9521/125000 > 0; p'(x)=4(6x^2-2x-1)>0
    on [0.9,0.91], so p has a unique root c in that interval, which is
    cos(pi/7).  v(c)=7c/(1+c) is increasing for c>0.  Bisection brackets c,
    hence brackets v(c), hence brackets v(c)^d; if both endpoints have the
    same integer floor, that floor is exact.
    """
    lo = Fraction(9, 10)
    hi = Fraction(91, 100)
    if not (_cos_pi_7_polynomial(lo) < 0 < _cos_pi_7_polynomial(hi)):
        raise AssertionError("bad initial bracket for cos(pi/7)")

    for _ in range(BISECTION_STEPS):
        mid = (lo + hi) / 2
        if _cos_pi_7_polynomial(mid) < 0:
            lo = mid
        else:
            hi = mid

    vlo = 7 * lo / (1 + lo)
    vhi = 7 * hi / (1 + hi)
    rows: dict[int, dict] = {}
    for d in range(1, 8):
        low_power = vlo**d
        high_power = vhi**d
        floor_low = low_power.numerator // low_power.denominator
        floor_high = high_power.numerator // high_power.denominator
        if floor_low != floor_high:
            raise AssertionError(
                f"integer boundary not resolved at d={d}: "
                f"[{float(low_power)}, {float(high_power)}]"
            )
        floor_value = floor_low
        if not (low_power >= Fraction(floor_value, 1) and high_power < Fraction(floor_value + 1, 1)):
            raise AssertionError("inconsistent floor bracket")
        # Guaranteed lower bound on distance from vartheta^d to an integer.
        gap = min(low_power - Fraction(floor_value, 1), Fraction(floor_value + 1, 1) - high_power)
        rows[d] = {
            "floor": floor_value,
            "lower_power": low_power,
            "upper_power": high_power,
            "distance_to_integer_lower_bound": gap,
        }
    return {
        "steps": BISECTION_STEPS,
        "cos_lo": lo,
        "cos_hi": hi,
        "vartheta_lo": vlo,
        "vartheta_hi": vhi,
        "rows": rows,
    }


# ---------------------------------------------------------------------------
# Float cross-check (reporting only; never used for a verdict)
# ---------------------------------------------------------------------------


@lru_cache(maxsize=1)
def float_ceiling_checks() -> dict:
    v_float = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    rows: dict[int, dict] = {}
    for d in range(1, 8):
        value = v_float**d
        floor_value = math.floor(value)
        frac = value - floor_value
        distance = min(frac, 1.0 - frac)
        rows[d] = {
            "float_value": value,
            "float_floor": floor_value,
            "fractional_part": frac,
            "distance_to_nearest_integer": distance,
        }
    minimum_d = min(rows, key=lambda k: rows[k]["distance_to_nearest_integer"])
    return {
        "vartheta_float": v_float,
        "rows": rows,
        "min_distance_to_integer": rows[minimum_d]["distance_to_nearest_integer"],
        "min_distance_at_d": minimum_d,
        "all_float_floors_match": all(
            rows[d]["float_floor"] == FLOOR_CEILINGS[d] for d in range(1, 8)
        ),
        "float_boundary_safe": rows[minimum_d]["distance_to_nearest_integer"] > 1e-6,
    }


# ---------------------------------------------------------------------------
# Claim audits
# ---------------------------------------------------------------------------


def _validate_d(d: int) -> None:
    if isinstance(d, bool) or not isinstance(d, int) or d not in FLOOR_CEILINGS:
        raise ValueError(f"d must be an integer in 1..7, got {d!r}")


def _validate_M(M: int) -> None:
    if isinstance(M, bool) or not isinstance(M, int) or M < 0:
        raise ValueError(f"M must be a nonnegative integer, got {M!r}")


def theta_ceiling_verdict(d: int, M: int) -> str:
    """Pure Lovasz-theta ceiling check (ignores exact-known alpha values)."""
    _validate_d(d)
    _validate_M(M)
    if M > FLOOR_CEILINGS[d]:
        return VERDICT_ABOVE
    return "WITHIN_VARTHETA_CEILING"


def audit_claimed_alpha(d: int, M: int) -> str:
    """Audit an integer M claimed to be alpha(C7^boxtimes d), for d=1..7.

    Verdicts, in priority order:
      1. M > floor(vartheta^d)            -> IMPOSSIBLE_ABOVE_VARTHETA_CEILING
      2. M < known lower bound L_d        -> IMPOSSIBLE_BELOW_KNOWN_LOWER
      3. d<=3 and M != known exact alpha  -> IMPOSSIBLE_EXACT_KNOWN
      4. otherwise                        -> PLAUSIBLE_NOT_VERIFIED

    `M` is a claimed EXACT value of alpha(C7^d).  A claimed independent-set
    SIZE (a lower-bound witness) is audited by `audit_record_size`, because a
    subset of a larger code is still an independent set.
    """
    _validate_d(d)
    _validate_M(M)
    if M > FLOOR_CEILINGS[d]:
        return VERDICT_ABOVE
    if M < KNOWN_LOWER_BOUND[d]:
        return VERDICT_BELOW
    if d in ALPHA_EXACT and M != ALPHA_EXACT[d]:
        return VERDICT_EXACT
    return VERDICT_PLAUSIBLE


def audit_claimed_alpha_detailed(d: int, M: int) -> dict:
    _validate_d(d)
    _validate_M(M)
    verdict = audit_claimed_alpha(d, M)
    floor_value = FLOOR_CEILINGS[d]
    lower = KNOWN_LOWER_BOUND[d]
    exact = ALPHA_EXACT.get(d)
    reasons: list[str] = []
    if M > floor_value:
        reasons.append(
            f"M={M} exceeds floor(vartheta^{d})={floor_value}, so no independent "
            f"set of that size exists."
        )
    else:
        reasons.append(f"ceiling: {M} <= floor(vartheta^{d})={floor_value}.")
    if M < lower:
        reasons.append(
            f"M={M} is below the known lower bound alpha(C7^{d}) >= {lower}."
        )
    if exact is not None:
        if M == exact:
            reasons.append(f"d={d} is an exact-known row: alpha={exact} (trusted map benchmark).")
        else:
            reasons.append(
                f"d={d} is an exact-known row: alpha={exact}, so claimed {M} is false "
                f"even though it may pass the theta ceiling."
            )
    return {
        "d": d,
        "M": M,
        "verdict": verdict,
        "plausible": verdict == VERDICT_PLAUSIBLE,
        "ceiling_floor": floor_value,
        "vartheta_pow_decimal_60": fmt_decimal(
            high_precision_constants()["powers"][d], 60
        ),
        "known_exact_alpha": exact,
        "known_lower_bound": lower,
        "known_record_sizes": list(KNOWN_RECORD_SIZES.get(d, ())),
        "theta_ceiling_only_verdict": theta_ceiling_verdict(d, M),
        "reasons": reasons,
    }


def audit_record_size(d: int, M: int) -> dict:
    """Audit M as a claimed independent-set SIZE (lower-bound witness).

    This does NOT check whether a witness actually exists; it only applies the
    necessary ceiling.  Any M <= floor(vartheta^d) is consistent (a subset of a
    larger independent set is still independent), but not thereby verified.
    """
    _validate_d(d)
    _validate_M(M)
    floor_value = FLOOR_CEILINGS[d]
    within = M <= floor_value
    return {
        "d": d,
        "M": M,
        "within_vartheta_ceiling": within,
        "verdict": (
            "CONSISTENT_AS_INDEPENDENT_SET_SIZE"
            if within
            else VERDICT_ABOVE
        ),
        "max_allowed_integer_size": floor_value,
        "floor_headroom": floor_value - M,
        "vartheta_pow_minus_M": (
            fmt_decimal(high_precision_constants()["powers"][d] - Decimal(M), 60)
            if within
            else None
        ),
    }


# ---------------------------------------------------------------------------
# Brute-force check of alpha(C7) = 3 and record-seed independence checks
# ---------------------------------------------------------------------------


def bruteforce_alpha_c7() -> dict:
    """Exhaust all 2^7 subsets of the 7-cycle."""
    best = 0
    maximizers: list[list[int]] = []
    for mask in range(1 << 7):
        vertices = [i for i in range(7) if (mask >> i) & 1]
        independent = True
        for i in range(len(vertices)):
            for j in range(i + 1, len(vertices)):
                diff = (vertices[i] - vertices[j]) % 7
                if diff in (1, 6):
                    independent = False
                    break
            if not independent:
                break
        if independent:
            size = len(vertices)
            if size > best:
                best = size
                maximizers = [vertices]
            elif size == best:
                maximizers.append(vertices)
    return {
        "subsets_enumerated": 1 << 7,
        "alpha_C7": best,
        "maximum_independent_sets": maximizers,
        "maximum_independent_set_count": len(maximizers),
    }


def _find_repo_root(start: Path | None = None) -> Path | None:
    here = Path(__file__).resolve().parent if start is None else start.resolve()
    candidates = [here, *here.parents]
    for candidate in candidates:
        if (candidate / "lakefile.toml").is_file() and (candidate / "research").is_dir():
            return candidate
    return None


def _load_seed_points(d: int, path: Path, fmt: str) -> dict:
    if fmt == "txt":
        with path.open("r", encoding="utf-8") as handle:
            lines = [line.strip() for line in handle if line.strip()]
        points = []
        for line_no, line in enumerate(lines, start=1):
            tokens = line.split()
            if len(tokens) != d:
                raise ValueError(f"{path}:{line_no}: expected {d} coordinates")
            point = tuple(int(token) for token in tokens)
            if any(value < 0 or value >= 7 for value in point):
                raise ValueError(f"{path}:{line_no}: coordinate outside 0..6")
            points.append(point)
        return {"points": points, "header": None}
    if fmt == "json":
        with path.open("r", encoding="utf-8") as handle:
            payload = json.load(handle)
        if not isinstance(payload, dict) or not isinstance(payload.get("vertices"), list):
            raise ValueError(f"{path}: expected object with 'vertices' list")
        points = []
        for index, raw_point in enumerate(payload["vertices"]):
            if not isinstance(raw_point, list) or len(raw_point) != d:
                raise ValueError(f"{path}: vertex {index} has wrong dimension")
            point = tuple(int(value) for value in raw_point)
            if any(value < 0 or value >= 7 for value in point):
                raise ValueError(f"{path}: vertex {index} coordinate outside 0..6")
            points.append(point)
        header = {key: payload.get(key) for key in ("d", "size", "min_1d_slice", "raw_inv")}
        return {"points": points, "header": header}
    raise ValueError(f"unknown seed format {fmt!r}")


def _independence_conflicts(d: int, points: list[tuple[int, ...]]) -> dict:
    """Check C7^d strong-product independence using neighbor lookup.

    A vertex q is adjacent to p iff q = p + delta (mod 7) for some nonzero
    delta in {-1,0,1}^d.  Only deltas whose first nonzero entry is +1 are
    enumerated, so every unordered adjacent pair is tested once.
    """
    codes: set[int] = set()
    for point in points:
        code = 0
        for coordinate in point:
            code = code * 7 + coordinate
        codes.add(code)
    unique_count = len(codes)

    deltas: list[tuple[int, ...]] = []
    for delta in itertools.product((-1, 0, 1), repeat=d):
        for entry in delta:
            if entry != 0:
                if entry == 1:
                    deltas.append(delta)
                break

    conflicts = 0
    examples: list[dict] = []
    for point in points:
        for delta in deltas:
            code = 0
            for j in range(d):
                code = code * 7 + ((point[j] + delta[j]) % 7)
            if code in codes:
                conflicts += 1
                if len(examples) < 5:
                    examples.append({"point": list(point), "delta": list(delta)})
    return {
        "vertex_count": len(points),
        "unique_vertices": unique_count,
        "neighbor_offsets_checked": len(deltas),
        "conflicts": conflicts,
        "conflict_examples": examples,
        "independent": conflicts == 0 and unique_count == len(points),
        "direction_rule": "first nonzero delta coordinate = +1 (each unordered pair once)",
    }


def verify_record_seeds(rows: tuple[dict, ...] = RECORD_ROWS) -> dict:
    """Load staged record codes from the repository and check independence exactly."""
    root = _find_repo_root()
    if root is None:
        return {
            "status": "SKIPPED_REPO_ROOT_NOT_FOUND",
            "files": [],
        }
    results = []
    for row in rows:
        relative = row["seed"]
        path = root / relative
        item = {
            "d": row["d"],
            "M": row["M"],
            "seed_path": relative,
            "format": row["format"],
            "present": path.is_file(),
        }
        if not path.is_file():
            item.update({"parsed_vertices": None, "independent": False})
            results.append(item)
            continue
        loaded = _load_seed_points(row["d"], path, row["format"])
        points = loaded["points"]
        check = _independence_conflicts(row["d"], points)
        item.update(
            {
                "present": True,
                "parsed_vertices": len(points),
                "count_matches_M": len(points) == row["M"],
                "header": loaded["header"],
                **check,
            }
        )
        results.append(item)
    status = "CHECKED" if all(item["present"] for item in results) else "PARTIAL"
    return {"status": status, "files": results}


# ---------------------------------------------------------------------------
# Report assembly
# ---------------------------------------------------------------------------


def _decimal_root(M: int, d: int) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = DECIMAL_WORK_PREC
        return (Decimal(M).ln() / Decimal(d)).exp()


def _root_row(d: int, M: int, kind: str, source: str, seed_result: dict | None) -> dict:
    constants = high_precision_constants()
    with localcontext() as ctx:
        ctx.prec = DECIMAL_WORK_PREC
        vartheta = constants["vartheta"]
        power = constants["powers"][d]
        root = _decimal_root(M, d)
        headroom = vartheta - root
        theta_lb = Decimal(CERTIFIED_THETA_LOWER_BOUND)
        theta_lb_pow = theta_lb**d
        floor_value = FLOOR_CEILINGS[d]
        ratio_floor = Decimal(M) / Decimal(floor_value)
        ratio_power = Decimal(M) / power
    return {
        "d": d,
        "M": M,
        "kind": kind,
        "source": source,
        "M_root_d_decimal_40": fmt_decimal(root, 40),
        "M_root_d_float": round(float(root), 15),
        "vartheta_decimal_40": fmt_decimal(vartheta, 40),
        "headroom_root_to_vartheta_decimal_40": fmt_decimal(headroom, 40),
        "headroom_root_to_vartheta_float": round(float(headroom), 15),
        "theta_lower_bound_pow_d_decimal_30": fmt_decimal(theta_lb_pow, 30),
        "M_minus_theta_lower_bound_pow_d_decimal_30": fmt_decimal(
            Decimal(M) - theta_lb_pow, 30
        ),
        "M_root_d_minus_certified_theta_lower_bound_decimal_40": fmt_decimal(
            root - theta_lb, 40
        ),
        "floor_ceiling": floor_value,
        "floor_headroom": floor_value - M,
        "vartheta_pow_minus_M_decimal_30": fmt_decimal(power - Decimal(M), 30),
        "M_over_floor_ceiling_decimal_30": fmt_decimal(ratio_floor, 30),
        "M_over_vartheta_pow_decimal_30": fmt_decimal(ratio_power, 30),
        "within_vartheta_ceiling": M <= floor_value,
        "seed_independence_check": seed_result,
    }


def build_ceiling_table() -> list[dict]:
    constants = high_precision_constants()
    exact = exact_rational_certification()
    float_checks = float_ceiling_checks()
    rows = []
    for d in range(1, 8):
        power = constants["powers"][d]
        floor_value = FLOOR_CEILINGS[d]
        frac = power - Decimal(floor_value)
        exact_row = exact["rows"][d]
        float_row = float_checks["rows"][d]
        rows.append(
            {
                "d": d,
                "vartheta_pow_decimal_60": fmt_decimal(power, 60),
                "floor_vartheta_pow": floor_value,
                "fractional_part_decimal_60": fmt_decimal(frac, 60),
                "decimal_floor": decimal_floor_of_power(d),
                "float_value": float_row["float_value"],
                "float_floor": float_row["float_floor"],
                "float_distance_to_nearest_integer": float_row[
                    "distance_to_nearest_integer"
                ],
                "exact_rational_floor_certified": exact_row["floor"],
                "exact_distance_to_integer_lower_bound": float(
                    exact_row["distance_to_integer_lower_bound"]
                ),
                "known_exact_alpha": ALPHA_EXACT.get(d),
                "known_record_sizes": list(KNOWN_RECORD_SIZES.get(d, ())),
                "known_lower_bound": KNOWN_LOWER_BOUND[d],
                "ceiling_minus_known_lower_bound": floor_value - KNOWN_LOWER_BOUND[d],
            }
        )
    return rows


def build_benchmark_growth_rows() -> list[dict]:
    """Best known witness/lower bound at every d=1..7, plus both d=7 records."""
    rows = []
    for d in range(1, 8):
        if d in ALPHA_EXACT:
            rows.append(
                _root_row(
                    d,
                    ALPHA_EXACT[d],
                    "known_exact",
                    "map exact alpha benchmark (d=1 also brute-forced here)",
                    None,
                )
            )
        else:
            best = KNOWN_LOWER_BOUND[d]
            rows.append(
                _root_row(
                    d,
                    best,
                    "staged_record_best",
                    "COMMON_BRIEF staged record code; best known lower bound",
                    None,
                )
            )
    return rows


def build_record_rows(seed_verification: dict) -> list[dict]:
    seed_lookup = {
        (item["d"], item["M"]): item for item in seed_verification.get("files", [])
    }
    rows = []
    for record in RECORD_ROWS:
        d = record["d"]
        M = record["M"]
        rows.append(
            _root_row(
                d,
                M,
                "staged_record",
                f"COMMON_BRIEF staged record code; seed {record['seed']}",
                seed_lookup.get((d, M)),
            )
        )
    return rows


def build_audit_examples() -> list[dict]:
    examples = [
        (1, 4),
        (2, 10),
        (2, 11),
        (3, 33),
        (3, 34),
        (3, 35),
        (3, 36),
        (3, 37),
        (4, 107),
        (4, 108),
        (4, 121),
        (4, 122),
        (5, 367),
        (5, 401),
        (5, 402),
        (6, 1109),
        (6, 1333),
        (6, 1334),
        (7, 3670),
        (7, 3686),
        (7, 4424),
        (7, 4425),
    ]
    return [audit_claimed_alpha_detailed(d, M) for d, M in examples]


# ---------------------------------------------------------------------------
# Self-tests
# ---------------------------------------------------------------------------


def selftest(seed_verification: dict | None = None) -> dict:
    checks: list[dict] = []

    def check(name: str, condition: bool, detail: object = "") -> None:
        checks.append({"name": name, "passed": bool(condition), "detail": detail})

    constants = high_precision_constants()
    exact = exact_rational_certification()
    float_checks = float_ceiling_checks()

    # Exact-rational and Decimal floor tables agree with the frozen constants.
    check(
        "exact_rational_floors_match_constants",
        all(exact["rows"][d]["floor"] == FLOOR_CEILINGS[d] for d in range(1, 8)),
        {str(d): exact["rows"][d]["floor"] for d in range(1, 8)},
    )
    check(
        "decimal_floors_match_constants",
        all(decimal_floor_of_power(d) == FLOOR_CEILINGS[d] for d in range(1, 8)),
        {str(d): decimal_floor_of_power(d) for d in range(1, 8)},
    )

    # The 120-digit Decimal values lie inside the certified rational intervals.
    decimal_inside = True
    with localcontext() as ctx:
        ctx.prec = DECIMAL_WORK_PREC
        for d in range(1, 8):
            low = exact["rows"][d]["lower_power"]
            high = exact["rows"][d]["upper_power"]
            low_dec = Decimal(low.numerator) / Decimal(low.denominator)
            high_dec = Decimal(high.numerator) / Decimal(high.denominator)
            value = constants["powers"][d]
            if not (low_dec <= value <= high_dec):
                decimal_inside = False
    check(
        "decimal_powers_inside_exact_rational_intervals",
        decimal_inside,
        "120-digit Decimal vartheta^d lies between exact Fraction endpoints for d=1..7",
    )
    check(
        "rational_root_bracket_narrow",
        exact["cos_hi"] - exact["cos_lo"] < Fraction(1, 10**30),
        f"cos(pi/7) bracket width < 1e-30 after {exact['steps']} bisections",
    )
    check(
        "float_floors_match_all_tables",
        float_checks["all_float_floors_match"],
        {str(d): float_checks["rows"][d]["float_floor"] for d in range(1, 8)},
    )
    check(
        "float_not_near_integer_boundary",
        float_checks["float_boundary_safe"],
        {
            "min_distance_to_integer": float_checks["min_distance_to_integer"],
            "at_d": float_checks["min_distance_at_d"],
            "threshold": 1e-6,
        },
    )
    check(
        "float_vartheta_matches_map_value",
        abs(float(constants["vartheta"]) - 3.3176672073940954) < 1e-15,
        fmt_decimal(constants["vartheta"], 25),
    )
    check(
        "decimal_pi_cos_vartheta_prefixes",
        fmt_decimal(constants["pi"], 20) == "3.14159265358979323846"
        and fmt_decimal(constants["cos_pi_7"], 20) == "0.90096886790241912624"
        and fmt_decimal(constants["vartheta"], 20) == "3.31766720739409539273",
        {
            "pi": fmt_decimal(constants["pi"], 20),
            "cos_pi_7": fmt_decimal(constants["cos_pi_7"], 20),
            "vartheta": fmt_decimal(constants["vartheta"], 20),
        },
    )

    bf = bruteforce_alpha_c7()
    check(
        "bruteforce_alpha_C7_is_3",
        bf["alpha_C7"] == 3 and bf["maximum_independent_set_count"] == 7,
        {"alpha_C7": bf["alpha_C7"], "count": bf["maximum_independent_set_count"]},
    )

    # Theta-ceiling-only: floor is accepted for every d=1..7; floor+1 and
    # floor+2 are rejected.
    for d in range(1, 8):
        floor_value = FLOOR_CEILINGS[d]
        check(
            f"theta_only_accepts_floor_d{d}",
            theta_ceiling_verdict(d, floor_value) == "WITHIN_VARTHETA_CEILING",
            {"floor": floor_value},
        )
        check(
            f"theta_only_rejects_floor_plus_1_d{d}",
            theta_ceiling_verdict(d, floor_value + 1) == VERDICT_ABOVE,
            {"M": floor_value + 1},
        )
        check(
            f"theta_only_rejects_floor_plus_2_d{d}",
            theta_ceiling_verdict(d, floor_value + 2) == VERDICT_ABOVE,
            {"M": floor_value + 2},
        )
        check(
            f"audit_rejects_floor_plus_2_d{d}",
            audit_claimed_alpha(d, floor_value + 2) == VERDICT_ABOVE,
            {"M": floor_value + 2},
        )
        check(
            f"record_size_accepts_floor_d{d}",
            audit_record_size(d, floor_value)["within_vartheta_ceiling"] is True,
            {"M": floor_value},
        )
        check(
            f"record_size_rejects_floor_plus_1_d{d}",
            audit_record_size(d, floor_value + 1)["within_vartheta_ceiling"] is False,
            {"M": floor_value + 1},
        )

    # Requested explicit checks.
    check(
        "d1_M4_above_ceiling_3",
        audit_claimed_alpha(1, 4) == VERDICT_ABOVE and FLOOR_CEILINGS[1] == 3,
        {"M": 4, "floor": 3},
    )
    check(
        "d2_M11_within_theta_ceiling_but_exact_known_rejects",
        theta_ceiling_verdict(2, 11) == "WITHIN_VARTHETA_CEILING"
        and audit_claimed_alpha(2, 11) == VERDICT_EXACT
        and ALPHA_EXACT[2] == 10,
        {"ceiling_floor": 11, "known_exact_alpha": 10},
    )
    check(
        "d3_M34_exact_known_rejects",
        audit_claimed_alpha(3, 34) == VERDICT_EXACT and ALPHA_EXACT[3] == 33,
        {"ceiling_floor": 36, "known_exact_alpha": 33},
    )
    check(
        "d3_M35_M36_exact_known_reject",
        audit_claimed_alpha(3, 35) == VERDICT_EXACT
        and audit_claimed_alpha(3, 36) == VERDICT_EXACT,
        {"M": [35, 36], "known_exact_alpha": 33},
    )
    check(
        "d3_M37_above_ceiling",
        audit_claimed_alpha(3, 37) == VERDICT_ABOVE,
        {"M": 37, "ceiling_floor": 36},
    )
    check(
        "known_exact_values_plausible",
        all(audit_claimed_alpha(d, ALPHA_EXACT[d]) == VERDICT_PLAUSIBLE for d in (1, 2, 3)),
        {str(d): ALPHA_EXACT[d] for d in (1, 2, 3)},
    )
    check(
        "below_known_lower_rejected",
        audit_claimed_alpha(1, 2) == VERDICT_BELOW
        and audit_claimed_alpha(2, 9) == VERDICT_BELOW
        and audit_claimed_alpha(3, 32) == VERDICT_BELOW,
        {"M": [2, 9, 32]},
    )
    for d in (4, 5, 6, 7):
        check(
            f"below_staged_record_lower_bound_d{d}",
            audit_claimed_alpha(d, KNOWN_LOWER_BOUND[d] - 1) == VERDICT_BELOW,
            {"M": KNOWN_LOWER_BOUND[d] - 1, "lower": KNOWN_LOWER_BOUND[d]},
        )

    # At-ceiling rows for d=4..7 and one step above.
    for d in (4, 5, 6, 7):
        floor_value = FLOOR_CEILINGS[d]
        check(
            f"boundary_at_floor_d{d}_plausible",
            audit_claimed_alpha(d, floor_value) == VERDICT_PLAUSIBLE,
            {"M": floor_value},
        )
        check(
            f"boundary_above_floor_d{d}_rejected",
            audit_claimed_alpha(d, floor_value + 1) == VERDICT_ABOVE,
            {"M": floor_value + 1},
        )

    check(
        "d7_M3670_below_known_lower_d7_M3686_plausible",
        audit_claimed_alpha(7, 3670) == VERDICT_BELOW
        and audit_claimed_alpha(7, 3686) == VERDICT_PLAUSIBLE,
        {"lower": 3686, "M": [3670, 3686]},
    )
    check(
        "all_staged_record_sizes_within_ceiling",
        all(
            row["M"] <= FLOOR_CEILINGS[row["d"]]
            and audit_record_size(row["d"], row["M"])["within_vartheta_ceiling"]
            for row in RECORD_ROWS
        ),
        {f"d{row['d']}_M{row['M']}": row["M"] <= FLOOR_CEILINGS[row["d"]] for row in RECORD_ROWS},
    )

    # Roots of record sizes remain strictly below vartheta.
    roots_below = True
    root_details = {}
    with localcontext() as ctx:
        ctx.prec = DECIMAL_WORK_PREC
        vartheta = constants["vartheta"]
        for row in RECORD_ROWS:
            root = _decimal_root(row["M"], row["d"])
            roots_below = roots_below and root < vartheta
            root_details[f"d{row['d']}_M{row['M']}"] = fmt_decimal(root, 20)
    check("staged_record_roots_below_vartheta", roots_below, root_details)

    if seed_verification is not None:
        if seed_verification.get("status") == "CHECKED":
            for item in seed_verification["files"]:
                check(
                    f"seed_independent_d{item['d']}_M{item['M']}",
                    bool(
                        item.get("present")
                        and item.get("independent")
                        and item.get("conflicts") == 0
                        and item.get("parsed_vertices") == item["M"]
                        and item.get("unique_vertices") == item["M"]
                        and item.get("count_matches_M")
                    ),
                    {
                        "conflicts": item.get("conflicts"),
                        "parsed_vertices": item.get("parsed_vertices"),
                        "seed_path": item.get("seed_path"),
                    },
                )
        else:
            check(
                "seed_verification_skipped",
                True,
                seed_verification.get("status"),
            )

    passed = sum(1 for entry in checks if entry["passed"])
    total = len(checks)
    return {
        "total": total,
        "passed": passed,
        "failed": total - passed,
        "all_passed": passed == total,
        "checks": checks,
    }


def build_citations() -> dict:
    return {
        "master_obstruction_map": MAP_CITATION,
        "common_brief": BRIEF_CITATION,
        "vartheta_C7_formula_and_value": (
            "map opening line 4 and section 1 line 12; COMMON_BRIEF.md lines 40-41"
        ),
        "alpha_leq_vartheta_and_multiplicativity": (
            "standard Lovasz theta: alpha(G)<=vartheta(G) and "
            "vartheta(G boxtimes H)=vartheta(G)vartheta(H); the map uses "
            "vartheta(C7^d)=vartheta(C7)^d in Bucket 27 (line 46) and the "
            "vartheta(C7)<3.3176672073940954 threshold in section 1"
        ),
        "exact_benchmarks": (
            "alpha(C7)=3: map Bucket 26 line 45 (also brute-forced here); "
            "alpha(C7^2)=10: map Bucket 19 line 38 and Bucket 26 line 45; "
            "alpha(C7^3)=33: map Bucket 26 line 45"
        ),
        "staged_records": (
            "M=108,367,1109,3670,3686: COMMON_BRIEF.md line 83; "
            "map section 5 line 97 (exp108/exp111 record codes); "
            "map section 3 lines 53-54 (d6 M=1109, d7 M=3670)"
        ),
        "certified_theta_lower_bound": (
            "3.258840066218353: map opening line 4; COMMON_BRIEF.md line 40"
        ),
    }


def run_full_audit(verify_seeds: bool = True) -> dict:
    seed_verification = (
        verify_record_seeds() if verify_seeds else {"status": "DISABLED", "files": []}
    )
    tests = selftest(seed_verification)
    constants = high_precision_constants()
    exact = exact_rational_certification()
    floats = float_ceiling_checks()

    ceilings = build_ceiling_table()
    growth = build_benchmark_growth_rows()
    records = build_record_rows(seed_verification)
    examples = build_audit_examples()

    seed_all_ok = seed_verification.get("status") != "CHECKED" or all(
        item.get("independent") and item.get("count_matches_M")
        for item in seed_verification["files"]
    )
    records_all_within = all(row["within_vartheta_ceiling"] for row in records)
    all_expectations_ok = bool(tests["all_passed"] and seed_all_ok and records_all_within)

    report = {
        "agent": AGENT,
        "pod": POD,
        "subteam": SUBTEAM,
        "module": "record_kill.py",
        "version": VERSION,
        "claim": (
            "Known C7 strong-power benchmarks pass the Lovasz-theta ceiling "
            "alpha(C7^boxtimes d) <= floor(vartheta(C7)^d) = "
            "[3, 11, 36, 121, 401, 1333, 4424] for d=1..7; any claimed "
            "independent-set size above the ceiling is impossible, and any "
            "claimed exact alpha above the ceiling or below/away from known "
            "exact values is rejected."
        ),
        "citations": build_citations(),
        "vartheta_c7": {
            "formula": "7*cos(pi/7)/(1+cos(pi/7))",
            "decimal_precision_work": DECIMAL_WORK_PREC,
            "reported_fractional_digits": DECIMAL_DIGITS,
            "pi_decimal_60": fmt_decimal(constants["pi"], 60),
            "cos_pi_over_7_decimal_60": fmt_decimal(constants["cos_pi_7"], 60),
            "vartheta_decimal_60": fmt_decimal(constants["vartheta"], 60),
            "vartheta_float": float(constants["vartheta"]),
            "map_value_float": 3.3176672073940954,
            "complement_duality_note": (
                "vartheta(C7)*vartheta(C7bar)=7 and "
                "vartheta(C7bar)=1+sec(pi/7)=2.109916264174742 (map line 4/12); "
                "the present script only needs the vartheta(C7) upper ceiling."
            ),
        },
        "exact_rational_floor_certification": {
            "method": (
                "Fraction bisection on 8c^3-4c^2-4c+1=0 in [9/10,91/100] "
                "for c=cos(pi/7); p is strictly increasing there and "
                "p(9/10)=-1/125<0<p(91/100)=9521/125000; v(c)=7c/(1+c) is "
                "increasing for c>0; each vlo^d, vhi^d bracket has one integer."
            ),
            "bisection_steps": exact["steps"],
            "cos_pi_over_7_bracket_width_float": float(exact["cos_hi"] - exact["cos_lo"]),
            "vartheta_bracket_width_float": float(
                exact["vartheta_hi"] - exact["vartheta_lo"]
            ),
            "certified_floors_by_d": {
                str(d): exact["rows"][d]["floor"] for d in range(1, 8)
            },
            "distance_to_integer_lower_bound_by_d_float": {
                str(d): float(exact["rows"][d]["distance_to_integer_lower_bound"])
                for d in range(1, 8)
            },
            "matches_decimal_floors": all(
                exact["rows"][d]["floor"] == decimal_floor_of_power(d)
                for d in range(1, 8)
            ),
            "matches_float_floors": floats["all_float_floors_match"],
        },
        "float_boundary_check": {
            "vartheta_float": floats["vartheta_float"],
            "all_float_floors_match": floats["all_float_floors_match"],
            "min_distance_to_nearest_integer": floats["min_distance_to_integer"],
            "min_distance_at_d": floats["min_distance_at_d"],
            "float_boundary_safe_threshold_1e-6": floats["float_boundary_safe"],
            "per_d": {
                str(d): {
                    "vartheta_pow_float": floats["rows"][d]["float_value"],
                    "float_floor": floats["rows"][d]["float_floor"],
                    "fractional_part": floats["rows"][d]["fractional_part"],
                    "distance_to_nearest_integer": floats["rows"][d][
                        "distance_to_nearest_integer"
                    ],
                }
                for d in range(1, 8)
            },
        },
        "ceiling_table": ceilings,
        "kill_rule": {
            "ceiling": (
                "alpha(C7^boxtimes d) <= floor(vartheta(C7)^d); any independent "
                "set size M > floor(vartheta(C7)^d) is impossible."
            ),
            "below_ceiling": (
                "M <= floor(vartheta(C7)^d) is consistent with the theta "
                "ceiling but is not thereby verified; an explicit conflict-free "
                "witness or proof is still required."
            ),
            "claimed_exact_alpha": (
                "For a claimed exact value alpha(C7^d)=M, also reject M below "
                "the known lower bound (record/exact), and reject M!=known exact "
                "alpha for d<=3."
            ),
            "verdict_vocabulary": list(VERDICT_VOCABULARY),
            "priority_order": [
                f"{VERDICT_ABOVE}: M > floor(vartheta^d)",
                f"{VERDICT_BELOW}: M < known lower bound at d",
                f"{VERDICT_EXACT}: d in {{1,2,3}} and M != known exact alpha(d)",
                f"{VERDICT_PLAUSIBLE}: all necessary checks pass, no verification",
            ],
            "record_size_vs_claimed_alpha_note": (
                "audit_record_size audits an independent-set SIZE (subset of a "
                "larger code is still independent), while audit_claimed_alpha "
                "audits a claimed EXACT maximum; e.g. d=7 M=3670 is a valid "
                "witness size but cannot be the exact alpha because M=3686 exists."
            ),
        },
        "benchmark_growth_table_best_known_per_d": growth,
        "staged_record_rows": records,
        "record_seed_verification": seed_verification,
        "bruteforce_alpha_c7": bruteforce_alpha_c7(),
        "audit_examples": examples,
        "selftests": tests,
        "summary": {
            "ceilings_floor_by_d": {str(d): FLOOR_CEILINGS[d] for d in range(1, 8)},
            "known_exact_alpha_by_d": {str(d): ALPHA_EXACT[d] for d in (1, 2, 3)},
            "known_lower_bound_by_d": {
                str(d): KNOWN_LOWER_BOUND[d] for d in range(1, 8)
            },
            "staged_records_all_within_ceiling": records_all_within,
            "staged_record_seeds_status": seed_verification.get("status"),
            "staged_record_seeds_all_independent_zero_conflicts": (
                seed_all_ok if seed_verification.get("status") == "CHECKED" else None
            ),
            "selftest_passed": f"{tests['passed']}/{tests['total']}",
            "all_expectations_ok": all_expectations_ok,
        },
    }
    return report


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--selftest",
        action="store_true",
        help="run the built-in self-tests and print JSON",
    )
    parser.add_argument(
        "--audit",
        nargs=2,
        type=int,
        metavar=("D", "M"),
        help="audit a claimed exact alpha(C7^D)=M; exit 0 if plausible, 2 if impossible",
    )
    parser.add_argument(
        "--table",
        action="store_true",
        help="print only the d=1..7 ceiling table as JSON",
    )
    parser.add_argument(
        "--full",
        action="store_true",
        help="print the full JSON audit (default)",
    )
    parser.add_argument(
        "--no-seeds",
        action="store_true",
        help="skip the exact independence check of staged record seed files",
    )
    args = parser.parse_args(argv)

    if args.selftest:
        seed_info = None if args.no_seeds else verify_record_seeds()
        tests = selftest(seed_info)
        print(json.dumps(tests, indent=2))
        return 0 if tests["all_passed"] else 1
    if args.audit is not None:
        d, M = args.audit
        result = audit_claimed_alpha_detailed(d, M)
        print(json.dumps(result, indent=2))
        return 0 if result["plausible"] else 2
    if args.table:
        print(json.dumps(build_ceiling_table(), indent=2))
        return 0

    report = run_full_audit(verify_seeds=not args.no_seeds)
    print(json.dumps(report, indent=2))
    return 0 if report["summary"]["all_expectations_ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
