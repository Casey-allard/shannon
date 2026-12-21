#!/usr/bin/env python3
"""Exact reference verifier for discrete Z_7^d witnesses (WITNESS_FORMAT.md).

Scope
-----
This module verifies the discrete JSON witness format described in
``WITNESS_FORMAT.md`` of the 2026-12-21 144-agent campaign.  It uses only the
Python standard library and exact integer / ``fractions.Fraction`` arithmetic;
no floating-point value ever participates in an acceptance decision.

Two independent exact conflict methods
--------------------------------------
Method A (``conflict_pairs_bitmask``): bit-parallel big-integer bitsets over
point indices.  For each coordinate ``i`` and residue ``r`` in ``0..6`` an
arbitrary-precision Python ``int`` stores which points have ``points[j][i] ==
r``.  For a point ``j`` with coordinate value ``r``, the bitset of points whose
``i``-th coordinate is cyclically within 1 of ``r`` is::

    coord_masks[i][(r - 1) % 7] | coord_masks[i][r] | coord_masks[i][(r + 1) % 7]

Intersecting those bitsets over all coordinates and clearing bit ``j`` gives
every point that conflicts with ``j``.  The predicate is pure big-integer
bit-shift / OR / AND / bit_count arithmetic and shares no predicate code with
the direct method.

Method B (``conflict_pairs_direct``): direct unordered-pair loop computing the
cyclic Chebyshev (L_infinity) distance coordinate by coordinate: two points
conflict iff every coordinate has cyclic distance ``min(|a-b|, 7-|a-b|) <= 1``.

Both functions return the complete list of conflicting unordered point-index
pairs, sorted lexicographically as ``(j, k)`` with ``j < k``.  A zero-conflict
witness returns ``[]`` from both.

Recommended strict validation rules (all enforced by
``validate_discrete_witness``)
-------------------------------------------------------------------------------
* UTF-8 JSON object; strict JSON only (no NaN/Infinity, no duplicate object
  keys, no trailing data).
* ``witness_id``: non-empty (after ``strip()``) string.  Cross-file id
  uniqueness is a campaign-registry check, not a per-file check.
* ``kind``: exact string ``"discrete_z7"``.
* ``d``: exact JSON integer (``type(x) is int``; booleans and floats such as
  ``5.0`` are rejected), ``1 <= d <= 16``.
* ``claimed_M``: exact JSON integer (booleans rejected), ``>= 0`` and exactly
  equal to ``len(points)``.
* ``points``: JSON array; every entry is a JSON array of exactly ``d`` exact
  integers (booleans, floats, strings, null, nested arrays are rejected) in
  ``[0, 6]``.
* ``source``: JSON object with non-empty string fields ``pod``, ``agent``,
  ``method`` (extra source fields allowed).
* ``notes``: optional; if present must be a string.
* Unknown top-level fields are allowed (forward compatibility).
* All point vectors must be pairwise distinct (duplicate points are reported
  explicitly by index; they are also conflicting pairs in both methods).
* Zero conflicts under both independent exact methods; the two methods must
  agree pair-for-pair.
* ``ok`` means "format valid and zero-conflict verified".  A lower-bound
  improvement additionally requires ``Fraction(claimed_M) >
  Fraction("3.2588407547461085") ** d``, which is reported separately as
  ``bound.claimed_M_beats_certified_baseline``.

Notable edge cases
------------------
* ``d = 1``: the graph is the 7-cycle with edges between cyclic distance 1
  (i.e. differences 1 or 6).  ``alpha(C_7) = 3``; no 4-point d=1 witness can
  pass.  Points ``0`` and ``6`` are adjacent (cyclic distance 1), while
  ``0`` and ``5`` are at cyclic distance 2.
* ``claimed_M = 0`` is format-valid and vacuously zero-conflict, but it cannot
  beat any positive baseline.
* Negative zero (``-0``) in JSON parses to integer ``0`` and is accepted.
* JSON exponent/float notation (``1e0``) parses as ``float`` and is rejected.

CLI
---
::

    CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
        discrete_z7_verifier.py --verify witness.json
    ... discrete_z7_verifier.py --seed-file coords.txt --d 4 [--claimed-M 108]
    ... discrete_z7_verifier.py --selftest

Exit codes: 0 = ``ok`` true, 1 = witness invalid / conflict / disagreement,
2 = bad CLI usage or unreadable file.  Output is deterministic canonical JSON.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any

Q = 7
D_MIN = 1
D_MAX = 16
KIND_DISCRETE = "discrete_z7"
CERTIFIED_BASELINE = Fraction("3.2588407547461085")

# Exact minimal integer M with M > CERTIFIED_BASELINE ** d, from TARGETS.md.
TARGET_MINIMAL_M: dict[int, int] = {
    5: 368,
    6: 1198,
    7: 3904,
    8: 12721,
    9: 41455,
    10: 135093,
    11: 440246,
    12: 1434689,
    13: 4675422,
    14: 15236456,
    15: 49653182,
    16: 161811813,
}

_SEED_TOKEN_RE = re.compile(r"[0-9]+")
_MISSING = object()


# ---------------------------------------------------------------------------
# Exact certified-baseline arithmetic (no floating point)
# ---------------------------------------------------------------------------
def minimal_M_above_baseline(d: int) -> int:
    """Least integer M with M > CERTIFIED_BASELINE**d (exact Fraction)."""
    if type(d) is not int or not (D_MIN <= d <= D_MAX):
        raise ValueError(f"d must be an int in [{D_MIN}, {D_MAX}]")
    value = CERTIFIED_BASELINE**d
    return value.numerator // value.denominator + 1


def beats_certified_baseline(d: int, m: int) -> bool:
    """Exact test Fraction(m) > CERTIFIED_BASELINE**d."""
    if type(d) is not int or not (D_MIN <= d <= D_MAX):
        raise ValueError(f"d must be an int in [{D_MIN}, {D_MAX}]")
    if type(m) is not int:
        raise TypeError("m must be an exact int")
    return Fraction(m) > CERTIFIED_BASELINE**d


# ---------------------------------------------------------------------------
# Strict JSON loading
# ---------------------------------------------------------------------------
def _reject_constant(token: str) -> Any:
    raise ValueError(f"non-finite JSON constant {token!r} is not permitted")


def _object_pairs_no_duplicates(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    obj: dict[str, Any] = {}
    for key, value in pairs:
        if key in obj:
            raise ValueError(f"duplicate JSON object key {key!r}")
        obj[key] = value
    return obj


def parse_strict_json(text: str) -> Any:
    """Parse JSON rejecting NaN/Infinity and duplicate object keys."""
    if type(text) is not str:
        raise TypeError("JSON text must be str")
    return json.loads(
        text,
        parse_constant=_reject_constant,
        object_pairs_hook=_object_pairs_no_duplicates,
    )


def load_witness_file(path: str | Path) -> Any:
    """Read a UTF-8 JSON witness file strictly and parse it."""
    data = Path(path).read_bytes()
    text = data.decode("utf-8")  # strict UTF-8; BOM is not stripped
    return parse_strict_json(text)


# ---------------------------------------------------------------------------
# Method A -- big-integer bitmask conflict check
# ---------------------------------------------------------------------------
def conflict_pairs_bitmask(points: list[tuple[int, ...]], d: int) -> list[tuple[int, int]]:
    """Exact conflict pairs via big-integer coordinate/residue bitmasks.

    Precondition: every point is a length-d tuple of ints in [0, 6].
    Returns every conflicting unordered pair (j, k), j < k, sorted.
    """
    m = len(points)
    if m < 2:
        return []
    # coord_masks[i][r]: bit j is set iff points[j][i] == r.
    coord_masks = [[0] * Q for _ in range(d)]
    for j in range(m):
        bit = 1 << j
        point = points[j]
        for i in range(d):
            coord_masks[i][point[i]] |= bit
    full_mask = (1 << m) - 1
    pairs: list[tuple[int, int]] = []
    for j in range(m - 1):
        point = points[j]
        near = full_mask
        for i in range(d):
            r = point[i]
            masks_i = coord_masks[i]
            near &= masks_i[(r - 1) % Q] | masks_i[r] | masks_i[(r + 1) % Q]
            if not near:
                break
        if near:
            # Keep only partners k > j; bit j and all lower bits are cleared.
            near &= ~((1 << (j + 1)) - 1)
            while near:
                low_bit = near & -near
                k = low_bit.bit_length() - 1
                pairs.append((j, k))
                near ^= low_bit
    return pairs


def has_conflict_bitmask(points: list[tuple[int, ...]], d: int) -> bool:
    """Fast boolean-only Method A (stops at the first conflict)."""
    m = len(points)
    if m < 2:
        return False
    coord_masks = [[0] * Q for _ in range(d)]
    for j in range(m):
        bit = 1 << j
        point = points[j]
        for i in range(d):
            coord_masks[i][point[i]] |= bit
    full_mask = (1 << m) - 1
    for j in range(m - 1):
        point = points[j]
        near = full_mask
        for i in range(d):
            r = point[i]
            masks_i = coord_masks[i]
            near &= masks_i[(r - 1) % Q] | masks_i[r] | masks_i[(r + 1) % Q]
            if not near:
                break
        if near & ~((1 << (j + 1)) - 1):
            return True
    return False


# ---------------------------------------------------------------------------
# Method B -- direct cyclic-coordinate Chebyshev / L_infinity check
# ---------------------------------------------------------------------------
def conflict_pairs_direct(points: list[tuple[int, ...]], d: int) -> list[tuple[int, int]]:
    """Exact conflict pairs via direct cyclic-coordinate pairwise checks.

    Precondition: every point is a length-d tuple of ints in [0, 6].
    Returns every conflicting unordered pair (j, k), j < k, sorted.
    """
    m = len(points)
    pairs: list[tuple[int, int]] = []
    for j in range(m - 1):
        pj = points[j]
        for k in range(j + 1, m):
            pk = points[k]
            conflict = True
            for i in range(d):
                diff = pj[i] - pk[i]
                if diff < 0:
                    diff = -diff
                # Cyclic distance on Z_7 is min(diff, 7 - diff).
                # With diff in 0..6 this is <= 1 exactly for {0, 1, 6}.
                if diff > 1 and diff != 6:
                    conflict = False
                    break
            if conflict:
                pairs.append((j, k))
    return pairs


def has_conflict_direct(points: list[tuple[int, ...]], d: int) -> bool:
    """Fast boolean-only Method B (stops at the first conflict)."""
    m = len(points)
    for j in range(m - 1):
        pj = points[j]
        for k in range(j + 1, m):
            pk = points[k]
            conflict = True
            for i in range(d):
                diff = pj[i] - pk[i]
                if diff < 0:
                    diff = -diff
                if diff > 1 and diff != 6:
                    conflict = False
                    break
            if conflict:
                return True
    return False


# ---------------------------------------------------------------------------
# Validation
# ---------------------------------------------------------------------------
def _add_error(errors: list[dict[str, Any]], code: str, message: str, **extra: Any) -> None:
    entry: dict[str, Any] = {"code": code, "message": message}
    entry.update(extra)
    errors.append(entry)


def validate_discrete_witness(doc: Any) -> dict[str, Any]:
    """Validate WITNESS_FORMAT.md discrete structure and exact integer types.

    Returns a deterministic dict with ``format_ok``, ``errors``, parsed
    ``witness_id``/``d``/``claimed_M``, ``duplicates`` and
    ``point_structure_ok``.  Does not run the conflict methods.
    """
    errors: list[dict[str, Any]] = []
    witness_id: str | None = None
    d: int | None = None
    claimed_M: int | None = None
    kind_raw: Any = _MISSING
    points: list[Any] | None = None
    num_points: int | None = None
    duplicates: list[dict[str, int]] = []
    point_structure_ok = False

    if type(doc) is not dict:
        _add_error(
            errors,
            "witness.not_object",
            f"top-level JSON value must be an object, got {type(doc).__name__}",
        )
        return {
            "format_ok": False,
            "errors": errors,
            "witness_id": None,
            "kind": None,
            "d": None,
            "claimed_M": None,
            "num_points": None,
            "duplicates": [],
            "point_structure_ok": False,
        }

    # witness_id ------------------------------------------------------------
    wid_raw = doc.get("witness_id", _MISSING)
    if wid_raw is _MISSING:
        _add_error(errors, "witness_id.missing", "missing required field 'witness_id'")
    elif type(wid_raw) is not str:
        _add_error(
            errors,
            "witness_id.type",
            f"'witness_id' must be a string, got {type(wid_raw).__name__}",
        )
    elif wid_raw.strip() == "":
        _add_error(errors, "witness_id.empty", "'witness_id' must be non-empty")
    else:
        witness_id = wid_raw

    # kind ------------------------------------------------------------------
    kind_raw = doc.get("kind", _MISSING)
    if kind_raw is _MISSING:
        _add_error(errors, "kind.missing", "missing required field 'kind'")
    elif type(kind_raw) is not str:
        _add_error(
            errors,
            "kind.type",
            f"'kind' must be a string, got {type(kind_raw).__name__}",
        )
    elif kind_raw != KIND_DISCRETE:
        _add_error(
            errors,
            "kind.value",
            f"'kind' must be {KIND_DISCRETE!r}, got {kind_raw!r}",
        )

    # d ---------------------------------------------------------------------
    d_raw = doc.get("d", _MISSING)
    if d_raw is _MISSING:
        _add_error(errors, "d.missing", "missing required field 'd'")
    elif type(d_raw) is not int:
        _add_error(
            errors,
            "d.type",
            f"'d' must be an exact integer, got {type(d_raw).__name__}",
        )
    elif not (D_MIN <= d_raw <= D_MAX):
        _add_error(
            errors,
            "d.range",
            f"'d' must satisfy {D_MIN} <= d <= {D_MAX}, got {d_raw}",
            value=d_raw,
        )
    else:
        d = d_raw

    # claimed_M -------------------------------------------------------------
    cm_raw = doc.get("claimed_M", _MISSING)
    if cm_raw is _MISSING:
        _add_error(errors, "claimed_M.missing", "missing required field 'claimed_M'")
    elif type(cm_raw) is not int:
        _add_error(
            errors,
            "claimed_M.type",
            f"'claimed_M' must be an exact integer, got {type(cm_raw).__name__}",
        )
    elif cm_raw < 0:
        _add_error(
            errors,
            "claimed_M.negative",
            f"'claimed_M' must be >= 0, got {cm_raw}",
            value=cm_raw,
        )
    else:
        claimed_M = cm_raw

    # source ----------------------------------------------------------------
    src_raw = doc.get("source", _MISSING)
    if src_raw is _MISSING:
        _add_error(errors, "source.missing", "missing required field 'source'")
    elif type(src_raw) is not dict:
        _add_error(
            errors,
            "source.type",
            f"'source' must be an object, got {type(src_raw).__name__}",
        )
    else:
        for field in ("pod", "agent", "method"):
            value = src_raw.get(field, _MISSING)
            if value is _MISSING:
                _add_error(
                    errors,
                    f"source.{field}.missing",
                    f"'source' is missing required field {field!r}",
                )
            elif type(value) is not str:
                _add_error(
                    errors,
                    f"source.{field}.type",
                    f"'source.{field}' must be a string, got {type(value).__name__}",
                )
            elif value.strip() == "":
                _add_error(
                    errors,
                    f"source.{field}.empty",
                    f"'source.{field}' must be non-empty",
                )

    # notes (optional) ------------------------------------------------------
    if "notes" in doc and type(doc["notes"]) is not str:
        _add_error(
            errors,
            "notes.type",
            f"'notes' must be a string when present, got {type(doc['notes']).__name__}",
        )

    # points ----------------------------------------------------------------
    pts_raw = doc.get("points", _MISSING)
    if pts_raw is _MISSING:
        _add_error(errors, "points.missing", "missing required field 'points'")
    elif type(pts_raw) is not list:
        _add_error(
            errors,
            "points.type",
            f"'points' must be an array, got {type(pts_raw).__name__}",
        )
    else:
        points = pts_raw
        num_points = len(points)
        if claimed_M is not None and claimed_M != num_points:
            _add_error(
                errors,
                "claimed_M.mismatch",
                f"'claimed_M' ({claimed_M}) != len(points) ({num_points})",
                claimed_M=claimed_M,
                actual_M=num_points,
            )
        structure_ok = d is not None
        for idx, point in enumerate(points):
            if type(point) is not list:
                _add_error(
                    errors,
                    "point.not_array",
                    f"point[{idx}] must be an array, got {type(point).__name__}",
                    index=idx,
                )
                structure_ok = False
                continue
            if d is None:
                structure_ok = False
                continue
            if len(point) != d:
                _add_error(
                    errors,
                    "point.length",
                    f"point[{idx}] has length {len(point)}, expected d={d}",
                    index=idx,
                    length=len(point),
                    expected_d=d,
                )
                structure_ok = False
                continue
            for c, value in enumerate(point):
                if type(value) is not int:
                    _add_error(
                        errors,
                        "coord.type",
                        f"point[{idx}][{c}] must be an exact integer, "
                        f"got {type(value).__name__}",
                        index=idx,
                        coord=c,
                    )
                    structure_ok = False
                elif not (0 <= value <= 6):
                    _add_error(
                        errors,
                        "coord.range",
                        f"point[{idx}][{c}]={value} is outside [0, 6]",
                        index=idx,
                        coord=c,
                        value=value,
                    )
                    structure_ok = False
        point_structure_ok = structure_ok

    # duplicate point vectors (only meaningful once structure is clean) -----
    if point_structure_ok and points is not None:
        seen: dict[tuple[int, ...], int] = {}
        for idx, point in enumerate(points):
            key = tuple(point)
            first = seen.get(key)
            if first is None:
                seen[key] = idx
            else:
                duplicates.append({"index": idx, "first_index": first})
                _add_error(
                    errors,
                    "duplicate.point",
                    f"point[{idx}] duplicates earlier point[{first}]",
                    index=idx,
                    first_index=first,
                )

    return {
        "format_ok": not errors,
        "errors": errors,
        "witness_id": witness_id,
        "kind": kind_raw if type(kind_raw) is str else None,
        "d": d,
        "claimed_M": claimed_M,
        "num_points": num_points,
        "duplicates": duplicates,
        "point_structure_ok": point_structure_ok,
    }


# ---------------------------------------------------------------------------
# Full deterministic verification
# ---------------------------------------------------------------------------
def verify_discrete_witness(doc: Any) -> dict[str, Any]:
    """Validate and run both independent exact conflict methods.

    The returned dict is deterministic and JSON-serializable (no timings, no
    set iteration order, conflict pairs sorted).
    """
    validation = validate_discrete_witness(doc)
    errors: list[dict[str, Any]] = list(validation["errors"])
    d = validation["d"]
    claimed_M = validation["claimed_M"]
    num_points = validation["num_points"]

    methods_run = False
    pairs_a: list[list[int]] | None = None
    pairs_b: list[list[int]] | None = None
    agree: bool | None = None
    zero_conflict = False

    if validation["point_structure_ok"] and d is not None:
        points = [tuple(point) for point in doc["points"]]
        pairs_a = [[j, k] for j, k in conflict_pairs_bitmask(points, d)]
        pairs_b = [[j, k] for j, k in conflict_pairs_direct(points, d)]
        methods_run = True
        agree = pairs_a == pairs_b
        if not agree:
            _add_error(
                errors,
                "internal.method_disagreement",
                "bitmask and direct conflict methods returned different pair lists",
                bitmask_count=len(pairs_a),
                direct_count=len(pairs_b),
            )
        else:
            if pairs_a:
                _add_error(
                    errors,
                    "conflict.detected",
                    f"{len(pairs_a)} conflicting point pair(s) found "
                    f"(first pair: {pairs_a[0]})",
                    count=len(pairs_a),
                    first_pair=pairs_a[0],
                )
            zero_conflict = not pairs_a

    bound: dict[str, Any] | None = None
    if d is not None:
        bound = {
            "certified_baseline": "3.2588407547461085",
            "certified_baseline_fraction": (
                f"{CERTIFIED_BASELINE.numerator}/{CERTIFIED_BASELINE.denominator}"
            ),
            "minimal_M_to_beat": minimal_M_above_baseline(d),
        }
        if claimed_M is not None:
            bound["claimed_M_beats_certified_baseline"] = beats_certified_baseline(
                d, claimed_M
            )

    return {
        "ok": bool(validation["format_ok"] and zero_conflict),
        "format_ok": bool(validation["format_ok"]),
        "witness_id": validation["witness_id"],
        "kind": validation["kind"],
        "d": d,
        "claimed_M": claimed_M,
        "num_points": num_points,
        "errors": errors,
        "duplicates": validation["duplicates"],
        "conflict_check": {
            "methods_run": methods_run,
            "bitmask": {
                "pairs": pairs_a
                if pairs_a is not None
                else None,
                "conflict_count": len(pairs_a) if pairs_a is not None else None,
                "passed": (pairs_a == []) if pairs_a is not None else None,
            },
            "direct": {
                "pairs": pairs_b
                if pairs_b is not None
                else None,
                "conflict_count": len(pairs_b) if pairs_b is not None else None,
                "passed": (pairs_b == []) if pairs_b is not None else None,
            },
            "agree": agree,
        },
        "zero_conflict": zero_conflict,
        "bound": bound,
    }


def _empty_error_result(errors: list[dict[str, Any]]) -> dict[str, Any]:
    """Result skeleton for witnesses that could not even be parsed."""
    return {
        "ok": False,
        "format_ok": False,
        "witness_id": None,
        "kind": None,
        "d": None,
        "claimed_M": None,
        "num_points": None,
        "errors": errors,
        "duplicates": [],
        "conflict_check": {
            "methods_run": False,
            "bitmask": {"pairs": None, "conflict_count": None, "passed": None},
            "direct": {"pairs": None, "conflict_count": None, "passed": None},
            "agree": None,
        },
        "zero_conflict": False,
        "bound": None,
    }


def verify_witness_text(text: str) -> dict[str, Any]:
    """Strictly parse JSON text and verify it (never raises on bad JSON)."""
    try:
        doc = parse_strict_json(text)
    except Exception as exc:  # json.JSONDecodeError, ValueError, TypeError
        return _empty_error_result(
            [{"code": "json.invalid", "message": f"{type(exc).__name__}: {exc}"}]
        )
    return verify_discrete_witness(doc)


# ---------------------------------------------------------------------------
# Read-only seed coordinate files (whitespace separated, '#' comments)
# ---------------------------------------------------------------------------
def parse_seed_coordinates(text: str, d: int) -> dict[str, Any]:
    """Parse a seed coordinate file into a discrete witness document.

    Blank lines and lines whose first non-whitespace character is '#' are
    ignored.  Every other line must contain exactly ``d`` decimal integers in
    ``[0, 6]`` separated by whitespace.  Returns either
    ``{"ok": True, "points": [...]}`` or ``{"ok": False, "errors": [...]}``.
    """
    errors: list[dict[str, Any]] = []
    points: list[list[int]] = []
    for lineno, raw_line in enumerate(text.splitlines(), 1):
        line = raw_line.strip()
        if line == "" or line.startswith("#"):
            continue
        tokens = line.split()
        if len(tokens) != d:
            _add_error(
                errors,
                "seed.length",
                f"line {lineno}: expected {d} coordinates, got {len(tokens)}",
                line=lineno,
                length=len(tokens),
            )
            continue
        coords: list[int] = []
        line_ok = True
        for col, token in enumerate(tokens):
            if not _SEED_TOKEN_RE.fullmatch(token):
                _add_error(
                    errors,
                    "seed.token",
                    f"line {lineno} column {col}: token {token!r} is not a "
                    "non-negative decimal integer",
                    line=lineno,
                    column=col,
                )
                line_ok = False
                continue
            value = int(token)
            if not (0 <= value <= 6):
                _add_error(
                    errors,
                    "seed.range",
                    f"line {lineno} column {col}: value {value} outside [0, 6]",
                    line=lineno,
                    column=col,
                    value=value,
                )
                line_ok = False
                continue
            coords.append(value)
        if line_ok:
            points.append(coords)
    if errors:
        return {"ok": False, "errors": errors}
    return {"ok": True, "points": points}


def seed_file_to_witness(
    path: str | Path,
    d: int,
    claimed_M: int | None = None,
    witness_id: str | None = None,
) -> dict[str, Any]:
    """Load a seed coordinate file (read-only) as a discrete witness doc."""
    seed_path = Path(path)
    text = seed_path.read_bytes().decode("utf-8")
    parsed = parse_seed_coordinates(text, d)
    if not parsed["ok"]:
        return {"ok": False, "parse_errors": parsed["errors"], "doc": None}
    points = parsed["points"]
    doc = {
        "witness_id": witness_id if witness_id is not None else f"seed:{seed_path.name}",
        "kind": KIND_DISCRETE,
        "d": d,
        "claimed_M": claimed_M if claimed_M is not None else len(points),
        "points": points,
        "source": {
            "pod": "seeds_input_read_only",
            "agent": "lq-p6-w01",
            "method": "whitespace seed coordinate parser (read-only input)",
        },
        "notes": f"Read-only seed input {seed_path.name}; not a new candidate.",
    }
    return {"ok": True, "parse_errors": [], "doc": doc}


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def _canonical_json(obj: Any) -> str:
    return json.dumps(obj, sort_keys=True, indent=2, ensure_ascii=True) + "\n"


def _run_module_selftest() -> int:
    """Small self-contained smoke test for the CLI ``--selftest`` flag."""
    checks: list[tuple[str, bool]] = []

    good = {
        "witness_id": "selftest-d1",
        "kind": KIND_DISCRETE,
        "d": 1,
        "claimed_M": 3,
        "points": [[0], [2], [4]],
        "source": {"pod": "selftest", "agent": "lq-p6-w01", "method": "exact"},
    }
    res_good = verify_discrete_witness(good)
    checks.append(("valid_d1_zero_conflict", res_good["ok"] is True))
    checks.append(
        (
            "both_methods_pass",
            res_good["conflict_check"]["bitmask"]["passed"] is True
            and res_good["conflict_check"]["direct"]["passed"] is True
            and res_good["conflict_check"]["agree"] is True,
        )
    )

    bad = {
        "witness_id": "selftest-d1-bad",
        "kind": KIND_DISCRETE,
        "d": 1,
        "claimed_M": 4,
        "points": [[0], [1], [3], [5]],
        "source": {"pod": "selftest", "agent": "lq-p6-w01", "method": "exact"},
    }
    res_bad = verify_discrete_witness(bad)
    checks.append(("near_conflict_rejected", res_bad["ok"] is False))
    checks.append(
        (
            "near_conflict_pair_detected",
            res_bad["conflict_check"]["bitmask"]["pairs"] == [[0, 1]]
            and res_bad["conflict_check"]["direct"]["pairs"] == [[0, 1]],
        )
    )

    bool_bad = dict(good)
    bool_bad["points"] = [[True], [2], [4]]
    res_bool = verify_discrete_witness(bool_bad)
    checks.append(
        (
            "bool_coordinate_rejected",
            res_bool["ok"] is False
            and any(e["code"] == "coord.type" for e in res_bool["errors"]),
        )
    )

    ok = True
    for name, passed in checks:
        print(("PASS " if passed else "FAIL ") + name)
        ok = ok and passed
    print(f"SUMMARY {sum(1 for _, p in checks if p)}/{len(checks)} passed")
    return 0 if ok else 1


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Exact reference verifier for discrete Z_7^d witnesses "
            "(two independent exact conflict methods)."
        )
    )
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument(
        "--verify",
        metavar="WITNESS.json",
        help="verify a discrete_z7 JSON witness file ('-' reads stdin)",
    )
    group.add_argument(
        "--seed-file",
        metavar="COORDS.txt",
        help="verify a whitespace-separated seed coordinate file (read-only input)",
    )
    group.add_argument(
        "--selftest",
        action="store_true",
        help="run the small built-in smoke test",
    )
    parser.add_argument("--d", type=int, default=None, help="dimension for --seed-file")
    parser.add_argument(
        "--claimed-M",
        type=int,
        default=None,
        help="optional expected M for --seed-file (defaults to parsed count)",
    )
    parser.add_argument(
        "--witness-id",
        default=None,
        help="optional witness_id for --seed-file",
    )
    args = parser.parse_args(argv)

    if args.selftest:
        return _run_module_selftest()

    if args.verify is not None:
        if args.verify == "-":
            try:
                text = sys.stdin.buffer.read().decode("utf-8")
            except UnicodeDecodeError as exc:
                sys.stdout.write(
                    _canonical_json(
                        _empty_error_result(
                            [
                                {
                                    "code": "json.invalid_utf8",
                                    "message": f"UnicodeDecodeError: {exc}",
                                }
                            ]
                        )
                    )
                )
                return 1
            result = verify_witness_text(text)
        else:
            path = Path(args.verify)
            try:
                data = path.read_bytes()
            except OSError as exc:
                print(f"ERROR: cannot read {path}: {exc}", file=sys.stderr)
                return 2
            try:
                text = data.decode("utf-8")
            except UnicodeDecodeError as exc:
                result = _empty_error_result(
                    [
                        {
                            "code": "json.invalid_utf8",
                            "message": f"UnicodeDecodeError: {exc}",
                        }
                    ]
                )
            else:
                result = verify_witness_text(text)
        sys.stdout.write(_canonical_json(result))
        return 0 if result["ok"] else 1

    # --seed-file
    if args.d is None:
        print("ERROR: --seed-file requires --d", file=sys.stderr)
        return 2
    path = Path(args.seed_file)
    try:
        loaded = seed_file_to_witness(
            path, args.d, claimed_M=args.claimed_M, witness_id=args.witness_id
        )
    except OSError as exc:
        print(f"ERROR: cannot read {path}: {exc}", file=sys.stderr)
        return 2
    except UnicodeDecodeError as exc:
        sys.stdout.write(
            _canonical_json(
                _empty_error_result(
                    [
                        {
                            "code": "seed.invalid_utf8",
                            "message": f"UnicodeDecodeError: {exc}",
                        }
                    ]
                )
            )
        )
        return 1
    if not loaded["ok"]:
        result = _empty_error_result(loaded["parse_errors"])
        sys.stdout.write(_canonical_json(result))
        return 1
    result = verify_discrete_witness(loaded["doc"])
    sys.stdout.write(_canonical_json(result))
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
