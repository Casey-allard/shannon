#!/usr/bin/env python3
"""Independent exact rational checker for continuous-torus packings on (R / (7/2) Z)^d.

This module is written from first principles and uses only the Python standard
library (fractions.Fraction, math, json, re, hashlib, argparse).  It does NOT
import any verifier code.

Convention implemented (matching the campaign's pinned verifier v1.1.0):

* A point is a tuple of d rationals x_i with 0 <= x_i < 7/2.
* For one coordinate the cyclic distance on R / (7/2)Z is
      cyc(a, b) = min(|a - b|, 7/2 - |a - b|).
* The cyclic L_infinity distance of two points is
      max_i cyc(x_i, y_i).
* A pair is "conflicting" iff its cyclic L_infinity distance is strictly
  less than 1, i.e. cyc(x_i, y_i) < 1 for EVERY coordinate i.
* A packing is valid iff no two DISTINCT points conflict, equivalently for
  every pair some coordinate has cyc(x_i, y_i) >= 1.  Distance exactly 1 in a
  single coordinate is allowed.

The primary certification route below is exact Fraction pairwise arithmetic
for every pair.  A redundant integer-LCM scaling route is also implemented to
independently cross-check the pinned verifier's large-M fallback and to test
the equivalence of the two formulations.

Half-grid rounding equivalence to the discrete Z7 model is also implemented:

    embed:  e(z_1,...,z_d) = (z_1/2,...,z_d/2) in [0, 7/2)^d
    round:  R(x_1,...,x_d) = (floor(2 x_1 + 1/2) mod 7, ...)

On half-grid points the torus conflict relation is exactly the C7^strong d
conflict relation (all Z7 cyclic distances <= 1).  For arbitrary torus
packings, rounding R maps any valid packing to a zero-conflict Z7 code of the
same size (rounding preserves the "far" relation by at least 2 in some Z7
coordinate), so M_torus(d) = alpha(C7^strong d).  See run_equivalence_tests().
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import random
import re
import sys
from fractions import Fraction
from pathlib import Path

TOOL = "independent_torus_checker.py"
VERSION = "1.0.0"

PERIOD = Fraction(7, 2)          # torus period / side in every coordinate
ONE = Fraction(1)
BASELINE_STR = "3.2588407547461085"
BASELINE = Fraction(BASELINE_STR)

_RAT_COORD_RE = re.compile(r"[+-]?[0-9]+(?:/[0-9]+)?")


class InputError(ValueError):
    """Strict input/parse error."""


# ---------------------------------------------------------------------------
# Strict JSON helpers
# ---------------------------------------------------------------------------

def _reject_duplicate_keys(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise InputError(f"duplicate JSON object key: {key!r}")
        out[key] = value
    return out


def _reject_constant(token):
    raise InputError(f"non-finite JSON constant rejected: {token}")


def _finite_float(token):
    try:
        value = float(token)
    except (ValueError, OverflowError) as exc:
        raise InputError(f"bad JSON float {token!r}: {exc}") from exc
    if not math.isfinite(value):
        raise InputError(f"non-finite JSON number rejected: {token}")
    return value


def loads_strict(raw: bytes):
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise InputError(f"invalid UTF-8: {exc}") from exc
    try:
        return json.loads(
            text,
            object_pairs_hook=_reject_duplicate_keys,
            parse_constant=_reject_constant,
            parse_float=_finite_float,
        )
    except InputError:
        raise
    except (json.JSONDecodeError, ValueError, RecursionError) as exc:
        raise InputError(f"invalid JSON: {exc}") from exc


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------

def is_int(value) -> bool:
    """True for JSON integers, explicitly excluding bool."""
    return type(value) is int


def is_nonempty_str(value) -> bool:
    return isinstance(value, str) and bool(value.strip())


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def frac_to_str(value: Fraction) -> str:
    if value.denominator == 1:
        return str(value.numerator)
    return f"{value.numerator}/{value.denominator}"


# ---------------------------------------------------------------------------
# Exact rational parsing and exact cyclic torus arithmetic
# ---------------------------------------------------------------------------

def parse_rational_coord(value, where: str) -> Fraction:
    """Parse one coordinate exactly: JSON int or strict rational string.

    Floats, bools, whitespace, trailing newlines, negative denominators and
    any other string form are rejected.  This mirrors the campaign witness
    format: decimal strings 'p' or 'p/q' (optional leading sign in numerator),
    with the exact value checked afterwards to lie in [0, 7/2).
    """
    if type(value) is int:
        return Fraction(value)
    if type(value) is bool:
        raise InputError(f"{where}: boolean is not a rational coordinate")
    if isinstance(value, str):
        if not _RAT_COORD_RE.fullmatch(value):
            raise InputError(f"{where}: bad rational string {value!r}")
        try:
            return Fraction(value)
        except (ValueError, ZeroDivisionError) as exc:
            raise InputError(f"{where}: bad rational {value!r}: {exc}") from exc
    raise InputError(
        f"{where}: coordinate must be integer or rational string, "
        f"got {type(value).__name__}"
    )


def cyclic_distance_1d(a: Fraction, b: Fraction) -> Fraction:
    """Exact circular distance on R / (7/2)Z for coordinates in [0, 7/2)."""
    if not (0 <= a < PERIOD and 0 <= b < PERIOD):
        raise ValueError("cyclic_distance_1d requires coordinates in [0, 7/2)")
    dx = a - b
    if dx < 0:
        dx = -dx
    alt = PERIOD - dx
    return dx if dx <= alt else alt


def cyclic_linf(a, b) -> Fraction:
    """Cyclic L_infinity distance max_i cyc(a_i, b_i)."""
    if len(a) != len(b):
        raise ValueError("dimension mismatch")
    best = Fraction(0)
    for x, y in zip(a, b):
        c = cyclic_distance_1d(x, y)
        if c > best:
            best = c
    return best


def pair_is_conflict(a, b) -> bool:
    """True iff every coordinate has cyclic distance strictly below 1."""
    return all(cyclic_distance_1d(x, y) < ONE for x, y in zip(a, b))


def find_conflict(points):
    """Return the lexicographically first conflicting pair (i, j), or None."""
    m = len(points)
    for i in range(m - 1):
        for j in range(i + 1, m):
            if pair_is_conflict(points[i], points[j]):
                return (i, j)
    return None


def min_cyclic_linf(points):
    """Minimum pairwise cyclic L_infinity distance, or None if M < 2."""
    m = len(points)
    if m < 2:
        return None
    best = None
    for i in range(m - 1):
        for j in range(i + 1, m):
            d = cyclic_linf(points[i], points[j])
            if best is None or d < best:
                best = d
    return best


# ---------------------------------------------------------------------------
# Redundant exact integer-LCM scaling route (validation of large-M fallback)
# ---------------------------------------------------------------------------

def lcm_scaled_denominator(points) -> int:
    d = 2
    for point in points:
        for x in point:
            d = math.lcm(d, x.denominator)
    return d


def lcm_scaled_find_conflict(points):
    """Exact integer scaling check, written independently of the verifier.

    D = lcm(2, all coordinate denominators), P = 7D/2.
    Every coordinate is x = a/D with 0 <= a < P.  Then the cyclic distance is
    min(|a-b|, P-|a-b|)/D and a pair conflicts iff every coordinate has
    min(|a-b|, P-|a-b|) < D.  All arithmetic is exact Python integers.
    """
    m = len(points)
    if m < 2:
        return None
    d_scale = lcm_scaled_denominator(points)
    p_period = 7 * d_scale // 2
    a_rows = [[int(x * d_scale) for x in point] for point in points]
    for i in range(m - 1):
        a = a_rows[i]
        for j in range(i + 1, m):
            b = a_rows[j]
            near = True
            for k in range(len(a)):
                delta = a[k] - b[k]
                if delta < 0:
                    delta = -delta
                alt = p_period - delta
                cyc = delta if delta <= alt else alt
                if cyc >= d_scale:
                    near = False
                    break
            if near:
                return (i, j)
    return None


# ---------------------------------------------------------------------------
# Discrete Z7 model and half-grid maps
# ---------------------------------------------------------------------------

def z7_cyclic_distance(a: int, b: int) -> int:
    delta = abs(a - b) % 7
    return min(delta, 7 - delta)


def z7_pair_conflict(a, b) -> bool:
    """C7^strong d conflict: every coordinate at Z7 cyclic distance <= 1."""
    return all(z7_cyclic_distance(x, y) <= 1 for x, y in zip(a, b))


def z7_find_conflict(points):
    m = len(points)
    for i in range(m - 1):
        for j in range(i + 1, m):
            if z7_pair_conflict(points[i], points[j]):
                return (i, j)
    return None


def embed_z7_to_torus(point):
    """Half-grid embedding e(z) = z/2, landing in [0, 3]^d subset [0, 7/2)^d."""
    return tuple(Fraction(z, 2) for z in point)


def round_torus_to_z7(point):
    """R(x) = floor(2x + 1/2) mod 7 applied coordinatewise."""
    return tuple(math.floor(2 * x + Fraction(1, 2)) % 7 for x in point)


# ---------------------------------------------------------------------------
# Bound certificate (exact rational comparison only for the verdict)
# ---------------------------------------------------------------------------

def exact_bound_certificate(M, d):
    if not (is_int(M) and is_int(d) and M >= 1 and d >= 1):
        return {"valid_input": False}
    lhs = Fraction(M)
    rhs = BASELINE ** d
    beats = lhs > rhs
    target = rhs.numerator // rhs.denominator + 1
    try:
        root_float = math.exp(math.log(M) / d)
        root_display = f"{root_float:.15g}"
    except (OverflowError, ValueError):
        root_display = None
    return {
        "valid_input": True,
        "M": M,
        "d": d,
        "baseline": BASELINE_STR,
        "exact_inequality": f"Fraction({M}) > Fraction('{BASELINE_STR}') ** {d}",
        "beats_certified_baseline": bool(beats),
        "minimal_integer_M_to_beat_baseline": int(target),
        "meets_or_exceeds_minimal_target": bool(M >= target),
        "root_M": root_display,
    }


# ---------------------------------------------------------------------------
# Witness checking
# ---------------------------------------------------------------------------

def _add(checks, name, ok, detail=None):
    entry = {"name": name, "ok": bool(ok)}
    if detail is not None:
        entry["detail"] = detail
    checks.append(entry)
    return bool(ok)


def parse_points_for_tests(obj):
    """Test helper: return (d, parsed_points, errors) for a witness dict."""
    d = obj.get("d")
    points_raw = obj.get("points")
    errors = []
    parsed = []
    if not (is_int(d) and 1 <= d <= 16) or not isinstance(points_raw, list):
        return d, None, ["invalid d or points"]
    for idx, point in enumerate(points_raw):
        if not isinstance(point, list):
            errors.append(f"point {idx} is not a list")
            continue
        if len(point) != d:
            errors.append(f"point {idx} length {len(point)} != d={d}")
            continue
        row = []
        for k, value in enumerate(point):
            try:
                x = parse_rational_coord(value, f"point {idx} coord {k}")
            except InputError as exc:
                errors.append(str(exc))
                row = None
                break
            if not (0 <= x < PERIOD):
                errors.append(
                    f"point {idx} coord {k} = {frac_to_str(x)} outside [0, 7/2)"
                )
                row = None
                break
            row.append(x)
        if row is not None:
            parsed.append(tuple(row))
    return d, parsed, errors


def check_witness(obj, path_str: str = "", raw: bytes = b""):
    """Independently check one continuous_torus witness object.

    Returns a report with the same mathematical verdict fields as the campaign
    protocol: ok, accepted, status, checks, details.
    """
    checks = []
    _add(checks, "schema.kind", obj.get("kind") == "continuous_torus", obj.get("kind"))
    wid = obj.get("witness_id")
    _add(checks, "schema.witness_id", is_nonempty_str(wid),
         wid if isinstance(wid, str) else None)
    source = obj.get("source")
    source_ok = (
        isinstance(source, dict)
        and is_nonempty_str(source.get("pod"))
        and is_nonempty_str(source.get("agent"))
        and is_nonempty_str(source.get("method"))
    )
    _add(checks, "schema.source", source_ok,
         "source.pod, source.agent and source.method must be non-empty strings")
    if "notes" in obj:
        _add(checks, "schema.notes_type", isinstance(obj.get("notes"), str),
             type(obj.get("notes")).__name__)

    d = obj.get("d")
    d_ok = is_int(d) and 1 <= d <= 16
    _add(checks, "schema.d", d_ok, d)
    claimed = obj.get("claimed_M")
    _add(checks, "schema.claimed_M", is_int(claimed) and claimed >= 1, claimed)
    points_raw = obj.get("points")
    points_ok = isinstance(points_raw, list)
    _add(checks, "schema.points_list", points_ok,
         None if points_ok else "points must be a list")

    details = {
        "d": d,
        "claimed_M": claimed,
        "len_points": len(points_raw) if points_ok else None,
        "sha256": sha256_bytes(raw),
        "independent_method": "exact_fraction_pairwise",
    }
    accepted = False
    if d_ok and points_ok and is_int(claimed) and claimed >= 1:
        _add(checks, "schema.claimed_M_matches", claimed == len(points_raw),
             f"claimed_M={claimed} len(points)={len(points_raw)}")
        errors = []
        parsed = []
        for idx, point in enumerate(points_raw):
            if not isinstance(point, list):
                errors.append(f"point {idx} is not a list")
                continue
            if len(point) != d:
                errors.append(f"point {idx} length {len(point)} != d={d}")
                continue
            row = []
            for k, value in enumerate(point):
                try:
                    x = parse_rational_coord(value, f"point {idx} coord {k}")
                except InputError as exc:
                    errors.append(str(exc))
                    row = None
                    break
                if not (0 <= x < PERIOD):
                    errors.append(
                        f"point {idx} coord {k} = {frac_to_str(x)} outside [0, 7/2)"
                    )
                    row = None
                    break
                row.append(x)
            if row is not None:
                parsed.append(tuple(row))
        _add(checks, "schema.coords_exact_rational_in_range", not errors,
             errors or "ok")
        details["rational_parse_errors"] = errors
        if not errors and len(parsed) == len(points_raw):
            unique = set(parsed)
            dup_ok = len(unique) == len(parsed)
            _add(checks, "duplicates_unique", dup_ok,
                 f"unique={len(unique)} len={len(parsed)}")
            M = len(parsed)
            pairs = M * (M - 1) // 2
            conflict_pair = find_conflict(parsed)
            _add(checks, "conflict_certificate", conflict_pair is None,
                 None if conflict_pair is None else {
                     "pair": list(conflict_pair),
                     "method": "exact_fraction_pairwise",
                 })
            lcm_pair = lcm_scaled_find_conflict(parsed)
            lcm_agrees = (lcm_pair == conflict_pair)
            _add(checks, "internal.lcm_scaling_agrees_with_fraction", lcm_agrees,
                 {"fraction_conflict": (list(conflict_pair)
                                        if conflict_pair is not None else None),
                  "integer_scaled_conflict": (list(lcm_pair)
                                              if lcm_pair is not None else None)})
            details["method"] = "exact_fraction_pairwise"
            details["pairs_checked"] = pairs
            md = min_cyclic_linf(parsed)
            details["min_cyclic_linf"] = None if md is None else frac_to_str(md)
            if md is not None:
                details["min_cyclic_linf_geq_1"] = bool(md >= ONE)
            details["conflict_pair"] = (list(conflict_pair)
                                        if conflict_pair is not None else None)
            rounded = [round_torus_to_z7(p) for p in parsed]
            rconf = z7_find_conflict(rounded)
            details["rounding"] = {
                "map": "R(2x)=floor(2x+1/2) mod 7 coordinatewise",
                "rounded_M": len(rounded),
                "rounded_unique_M": len(set(rounded)),
                "rounded_z7_zero_conflict": rconf is None,
                "rounded_z7_conflict_pair": list(rconf) if rconf is not None else None,
            }
            details["exact_bound_certificate"] = exact_bound_certificate(M, d)
            accepted = bool(dup_ok and conflict_pair is None and lcm_agrees)
    ok = all(c["ok"] for c in checks)
    return {
        "kind": "continuous_torus",
        "id": wid if isinstance(wid, str) else None,
        "path": path_str,
        "ok": ok,
        "accepted": bool(ok and accepted),
        "status": "verified" if (ok and accepted) else "rejected",
        "checks": checks,
        "details": details,
    }


def check_path(path: Path, display_path: str = ""):
    """Read and check one witness file, producing protocol-shaped results."""
    disp = display_path or str(path)
    try:
        raw = path.read_bytes()
    except Exception as exc:
        return {
            "kind": "io_error", "id": None, "path": disp, "ok": False,
            "accepted": False, "status": "rejected",
            "checks": [{"name": "io.exists", "ok": False,
                        "detail": f"{type(exc).__name__}: {exc}"}],
            "details": {},
        }
    try:
        obj = loads_strict(raw)
    except InputError as exc:
        return {
            "kind": "parse_error", "id": None, "path": disp, "ok": False,
            "accepted": False, "status": "rejected",
            "checks": [{"name": "json.strict_parse", "ok": False,
                        "detail": str(exc)}],
            "details": {"sha256": sha256_bytes(raw)},
        }
    return check_witness(obj, disp, raw)


# ---------------------------------------------------------------------------
# Half-grid rounding equivalence tests
# ---------------------------------------------------------------------------

def run_equivalence_tests():
    """Deterministic computer checks of the half-grid equivalence and of the
    exact integer-LCM scaling fallback."""
    tests = []

    def record(name, ok, detail=None):
        entry = {"name": name, "ok": bool(ok)}
        if detail is not None:
            entry["detail"] = detail
        tests.append(entry)
        return bool(ok)

    import itertools

    # T1: exhaustive d=1 embedding is a scaled isometry and preserves conflict.
    violations = 0
    count = 0
    for a in itertools.product(range(7), repeat=1):
        for b in itertools.product(range(7), repeat=1):
            count += 1
            ea, eb = embed_z7_to_torus(a), embed_z7_to_torus(b)
            for k in range(1):
                if cyclic_distance_1d(ea[k], eb[k]) != Fraction(
                        z7_cyclic_distance(a[k], b[k]), 2):
                    violations += 1
            if z7_pair_conflict(a, b) != pair_is_conflict(ea, eb):
                violations += 1
    record("embed_scaled_isometry_d1_exhaustive", violations == 0,
           {"pairs": count, "violations": violations})

    # T2: exhaustive d=2.
    violations = 0
    count = 0
    for a in itertools.product(range(7), repeat=2):
        for b in itertools.product(range(7), repeat=2):
            count += 1
            ea, eb = embed_z7_to_torus(a), embed_z7_to_torus(b)
            for k in range(2):
                if cyclic_distance_1d(ea[k], eb[k]) != Fraction(
                        z7_cyclic_distance(a[k], b[k]), 2):
                    violations += 1
            if z7_pair_conflict(a, b) != pair_is_conflict(ea, eb):
                violations += 1
    record("embed_scaled_isometry_d2_exhaustive", violations == 0,
           {"pairs": count, "violations": violations})

    # T3: exhaustive d=3 conflict equivalence.
    violations = 0
    count = 0
    z3 = list(itertools.product(range(7), repeat=3))
    emb3 = [embed_z7_to_torus(z) for z in z3]
    for i in range(len(z3)):
        for j in range(i + 1, len(z3)):
            count += 1
            if z7_pair_conflict(z3[i], z3[j]) != pair_is_conflict(emb3[i], emb3[j]):
                violations += 1
    record("embed_conflict_equivalence_d3_exhaustive", violations == 0,
           {"pairs": count, "violations": violations})

    # T4: R(e(z)) = z for all z in Z7^d, d=1,2,3.
    bad = []
    checked = 0
    for d in (1, 2, 3):
        for z in itertools.product(range(7), repeat=d):
            checked += 1
            if round_torus_to_z7(embed_z7_to_torus(z)) != z:
                bad.append((d, z))
    record("round_embed_identity_d1_d2_d3_exhaustive", not bad,
           {"checked": checked, "violations": len(bad), "examples": bad[:5]})

    # T5: fine rational grid N=56: torus far (>=1) => rounded Z7 far (>=2).
    N = 56
    vals = [Fraction(k, N) for k in range(0, 7 * N // 2)]
    ro = [math.floor(2 * x + Fraction(1, 2)) % 7 for x in vals]
    pairs_total = 0
    far_tested = 0
    violations = 0
    example = None
    for i in range(len(vals)):
        for j in range(i + 1, len(vals)):
            pairs_total += 1
            cyc = cyclic_distance_1d(vals[i], vals[j])
            if cyc >= ONE:
                far_tested += 1
                if z7_cyclic_distance(ro[i], ro[j]) < 2:
                    violations += 1
                    if example is None:
                        example = {"a": frac_to_str(vals[i]),
                                   "b": frac_to_str(vals[j]),
                                   "cyc": frac_to_str(cyc),
                                   "ra": ro[i], "rb": ro[j]}
    record("rounding_preserves_far_grid_N56_d1", violations == 0,
           {"N": N, "pairs_total": pairs_total, "far_pairs_tested": far_tested,
            "violations": violations, "example": example})

    # T6: direct one-coordinate rounding difference lies in {2,3,4} on grid.
    # For Y in [0,7) and delta' in [2,7/2], R(Y+delta')-R(Y) mod 7 is one of
    # floor(delta'), floor(delta')+1, hence in {2,3,4}.
    N2 = 56
    y_vals = [Fraction(k, N2) for k in range(0, 7 * N2)]
    d_vals = [Fraction(k, N2) for k in range(2 * N2, 7 * N2 // 2 + 1)]
    combo = 0
    bad = 0
    example = None
    for y in y_vals:
        ry = math.floor(y + Fraction(1, 2)) % 7
        for delta in d_vals:
            combo += 1
            x = y + delta
            if x >= 7:
                x -= 7
            rx = math.floor(x + Fraction(1, 2)) % 7
            diff = (rx - ry) % 7
            if diff not in (2, 3, 4):
                bad += 1
                if example is None:
                    example = {"y": frac_to_str(y), "delta": frac_to_str(delta),
                               "diff": diff}
    record("rounding_difference_subset_2_3_4_grid_N56", bad == 0,
           {"grid_denominator": N2, "combinations": combo,
            "violations": bad, "example": example})

    # T7: exact rational random pairs (multi-coordinate) rounding + conflict.
    rng = random.Random(20261221)
    def rand_coord():
        den = rng.randint(1, 997)
        num = rng.randrange(0, (7 * den) // 2)
        return Fraction(num, den)

    samples = 5000
    bad = 0
    far_pairs = 0
    for _ in range(samples):
        d = rng.randint(1, 5)
        a = tuple(rand_coord() for _ in range(d))
        b = tuple(rand_coord() for _ in range(d))
        if not pair_is_conflict(a, b):
            far_pairs += 1
            ra = round_torus_to_z7(a)
            rb = round_torus_to_z7(b)
            if z7_pair_conflict(ra, rb):
                bad += 1
    record("rounding_preserves_far_random_rationals", bad == 0,
           {"samples": samples, "far_pairs_tested": far_pairs, "violations": bad})

    # T7b: adversarial near-boundary rational pairs delta' = 2 +/- eps.
    bad = 0
    tested = 0
    for eps_num in (1, 2, 3, 5, 10, 50, 100):
        for den in (100, 1000, 1000000):
            delta = Fraction(2, 1) + Fraction(eps_num, den)
            y_fracs = [Fraction(k, 97) for k in range(0, 97 * 7, 13)]
            for y in y_fracs:
                x = y + delta
                if x >= 7:
                    x -= 7
                tested += 1
                ry = math.floor(y + Fraction(1, 2)) % 7
                rx = math.floor(x + Fraction(1, 2)) % 7
                diff = (rx - ry) % 7
                if diff not in (2, 3, 4):
                    bad += 1
                # Also upper side: delta' = 3.5 - eps, orient the other way.
                delta2 = Fraction(7, 2) - Fraction(eps_num, den)
                x2 = y + delta2
                if x2 >= 7:
                    x2 -= 7
                tested += 1
                rx2 = math.floor(x2 + Fraction(1, 2)) % 7
                diff2 = (rx2 - ry) % 7
                if diff2 not in (2, 3, 4):
                    bad += 1
    record("rounding_difference_adversarial_near_boundary", bad == 0,
           {"tested": tested, "violations": bad})

    # T8: random valid torus packings round to zero-conflict Z7 codes of the
    # same size, and embedding the rounded code is again a valid packing.
    rng2 = random.Random(31415926)
    d_totals = {}
    bad = []
    for d in (1, 2, 3, 4):
        # Build a random conflict-free subset on a rational grid by greedy.
        pool = []
        for _ in range(140):
            den = rng2.choice((2, 3, 5, 7, 11, 20, 56))
            pool.append(tuple(
                Fraction(rng2.randrange(0, (7 * den) // 2), den)
                for _ in range(d)))
        chosen = []
        for pt in pool:
            if all(not pair_is_conflict(pt, q) for q in chosen):
                chosen.append(pt)
        d_totals[str(d)] = len(chosen)
        if not chosen:
            bad.append({"d": d, "why": "empty greedy sample"})
            continue
        rc = [round_torus_to_z7(p) for p in chosen]
        if len(set(rc)) != len(rc):
            bad.append({"d": d, "why": "rounding not injective"})
        if z7_find_conflict(rc) is not None:
            bad.append({"d": d, "why": "rounded code has Z7 conflict"})
        back = [embed_z7_to_torus(z) for z in rc]
        if find_conflict(back) is not None:
            bad.append({"d": d, "why": "re-embedded code has torus conflict"})
        if len(back) != len(chosen):
            bad.append({"d": d, "why": "size changed"})
    record("random_torus_packings_round_to_same_size_z7_code", not bad,
           {"dimensions": [1, 2, 3, 4], "greedy_packing_sizes": d_totals,
            "violations": len(bad), "examples": bad[:5]})

    # T9: random Z7 codes embed to valid torus packings and round back exactly.
    bad = []
    checked = 0
    for d in (1, 2, 3, 4, 5):
        # Greedy independent set from random Z7^d points.
        seen = set()
        chosen = []
        for _ in range(200):
            z = tuple(rng2.randrange(7) for _ in range(d))
            if z in seen:
                continue
            seen.add(z)
            if all(not z7_pair_conflict(z, q) for q in chosen):
                chosen.append(z)
        checked += len(chosen)
        emb = [embed_z7_to_torus(z) for z in chosen]
        if find_conflict(emb) is not None:
            bad.append({"d": d, "why": "embed conflict"})
        if [round_torus_to_z7(p) for p in emb] != chosen:
            bad.append({"d": d, "why": "round(embed)!=id"})
        if len(set(emb)) != len(emb):
            bad.append({"d": d, "why": "embed not injective"})
    record("random_z7_codes_embed_to_valid_torus_packings", not bad,
           {"points_checked": checked, "violations": len(bad),
            "examples": bad[:5]})

    # T10: exhaustive enumeration of alpha(C7) = 3.
    import itertools as _it
    max_size = 0
    witness = None
    for size in range(1, 8):
        for subset in _it.combinations(range(7), size):
            if z7_find_conflict([(x,) for x in subset]) is None:
                if size > max_size:
                    max_size = size
                    witness = subset
    record("z7_alpha_C7_equals_3_exhaustive", max_size == 3,
           {"alpha": max_size, "witness": list(witness) if witness else None})

    # T11: integer-LCM scaling equals exact Fraction conflict on random pairs.
    def lcm_pair_conflict(a, b):
        d_scale = 2
        for x in a:
            d_scale = math.lcm(d_scale, x.denominator)
        for y in b:
            d_scale = math.lcm(d_scale, y.denominator)
        p_period = 7 * d_scale // 2
        for x, y in zip(a, b):
            ax = int(x * d_scale)
            ay = int(y * d_scale)
            delta = abs(ax - ay)
            alt = p_period - delta
            cyc = delta if delta <= alt else alt
            if cyc >= d_scale:
                return False
        return True

    rng3 = random.Random(27182818)
    mismatches = 0
    tested = 0
    for _ in range(5000):
        d = rng3.randint(1, 6)
        # Use a common random denominator per point to generate valid coords.
        den_a = rng3.choice((1, 2, 3, 5, 7, 13, 56, 100, 997))
        den_b = rng3.choice((1, 2, 3, 5, 7, 13, 56, 100, 997))
        a = tuple(Fraction(rng3.randrange(0, (7 * den_a) // 2), den_a)
                  for _ in range(d))
        b = tuple(Fraction(rng3.randrange(0, (7 * den_b) // 2), den_b)
                  for _ in range(d))
        tested += 1
        if pair_is_conflict(a, b) != lcm_pair_conflict(a, b):
            mismatches += 1
    record("integer_lcm_scaling_equals_fraction_random", mismatches == 0,
           {"tested": tested, "mismatches": mismatches})

    passed = sum(1 for t in tests if t["ok"])
    return {
        "tool": TOOL,
        "version": VERSION,
        "ok": passed == len(tests),
        "total": len(tests),
        "passed": passed,
        "failed": len(tests) - passed,
        "tests": tests,
    }


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def build_report(results):
    return {
        "tool": TOOL,
        "version": VERSION,
        "results": results,
        "summary": {
            "checked": len(results),
            "passed": sum(1 for r in results if r.get("ok")),
            "failed": sum(1 for r in results if not r.get("ok")),
            "accepted_as_certificate": sum(1 for r in results if r.get("accepted")),
        },
        "ok": all(r.get("ok") for r in results),
    }


def apply_global_id_uniqueness(results):
    ids = {}
    for res in results:
        wid = res.get("id")
        if wid is not None and res.get("ok") is not None:
            ids.setdefault(wid, []).append(res)
    for wid, group in sorted(ids.items()):
        if len(group) > 1:
            for res in group:
                res["checks"].append({
                    "name": "global.unique_id", "ok": False,
                    "detail": f"id {wid!r} appears in {len(group)} objects",
                })
                res["ok"] = False
                res["accepted"] = False
                res["status"] = "rejected"
    return results


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog=TOOL,
        description="Independent exact Fraction checker for (R/(7/2)Z)^d packings",
    )
    parser.add_argument("--witness", action="append", default=[],
                        help="continuous_torus witness JSON path (repeatable)")
    parser.add_argument("--json-out", default=None, help="also write JSON report")
    parser.add_argument("--equiv-tests", action="store_true",
                        help="run half-grid rounding / LCM equivalence tests")
    args = parser.parse_args(argv)
    if args.equiv_tests:
        report = run_equivalence_tests()
        text = json.dumps(report, sort_keys=True, indent=2, allow_nan=False) + "\n"
        if args.json_out:
            Path(args.json_out).write_text(text, encoding="utf-8")
        sys.stdout.write(text)
        return 0 if report["ok"] else 1
    if not args.witness:
        parser.print_usage(sys.stderr)
        print("error: specify --witness PATH ... or --equiv-tests", file=sys.stderr)
        return 2
    results = [check_path(Path(p), p) for p in args.witness]
    apply_global_id_uniqueness(results)
    report = build_report(results)
    text = json.dumps(report, sort_keys=True, indent=2, allow_nan=False) + "\n"
    if args.json_out:
        Path(args.json_out).write_text(text, encoding="utf-8")
    sys.stdout.write(text)
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
