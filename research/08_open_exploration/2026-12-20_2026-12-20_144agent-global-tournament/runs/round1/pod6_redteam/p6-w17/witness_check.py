#!/usr/bin/env python3
"""Exact independent-set witness validator for strong powers of C7.

A vertex of C7^{boxtimes d} is an element of Z_7^d.  Two distinct
vertices u, v are adjacent iff, for every coordinate i,

    (u_i - v_i) mod 7 in {0, 1, 6}.

The validator accepts either coordinate tuples or big-endian base-7
integers (the convention used by the existing repository witnesses):

    id = sum_j coord[j] * 7**(d-1-j),   0 <= id < 7**d.

All checks use exact integer arithmetic.  Adjacency is checked by
enumerating the 3**d - 1 nonzero offsets in {0, 1, 6}^d and performing
vectorized membership lookups in a Boolean table over Z_7^d.  This is
equivalent to checking every unordered pair, but uses O(3**d * M)
lookups instead of O(M**2) pairs.
"""
from __future__ import annotations

import argparse
import itertools
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np

D_MIN = 1
D_MAX = 7
_MOD = 7
_ADJ_DIGITS = (0, 1, 6)


def _is_python_int(value: object) -> bool:
    """True for JSON-style integers, excluding booleans."""
    return isinstance(value, int) and not isinstance(value, bool)


def _is_integer_scalar(value: object) -> bool:
    """True for Python/NumPy integer scalars, excluding booleans."""
    return isinstance(value, (int, np.integer)) and not isinstance(value, (bool, np.bool_))


def _weights(d: int) -> np.ndarray:
    """Big-endian base-7 place values."""
    return np.power(7, np.arange(d - 1, -1, -1, dtype=np.int64), dtype=np.int64)


def _error_list_json(errors: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Ensure every error payload is directly JSON serializable."""
    return json.loads(json.dumps(errors))


def _add_error(errors: list[dict[str, Any]], code: str, detail: str) -> None:
    errors.append({"code": code, "detail": detail})


def _finish(result: dict[str, Any], errors: list[dict[str, Any]]) -> dict[str, Any]:
    result["errors"] = errors
    result["error_codes"] = sorted({entry["code"] for entry in errors})
    result["valid"] = len(errors) == 0
    result["verdict"] = "accept" if result["valid"] else "reject"
    return result


def _base_result(d: int | None, claimed_size: object) -> dict[str, Any]:
    return {
        "verdict": "reject",
        "valid": False,
        "d": d,
        "declared_d": None,
        "claimed_size": claimed_size if _is_python_int(claimed_size) else None,
        "actual_vertices": 0,
        "unique_vertices": 0,
        "duplicate_vertices": 0,
        "invalid_type_vertices": 0,
        "out_of_range_vertices": 0,
        "representation": None,
        "adjacency_checked": False,
        "unordered_pairs": 0,
        "neighbor_offsets_enumerated": 0,
        "ordered_adjacency_hits": 0,
        "adjacent_pairs": 0,
        "first_adjacent_pair": None,
        "errors": [],
        "error_codes": [],
    }


def _decode_base7(ids: np.ndarray, d: int) -> np.ndarray:
    """Decode validated big-endian base-7 integer IDs to int16 coordinates."""
    rem = ids.astype(np.int64, copy=True)
    coords = np.empty((ids.shape[0], d), dtype=np.int16)
    for j in range(d - 1, -1, -1):
        coords[:, j] = rem % 7
        rem //= 7
    return coords


def _encode_coords(coords: np.ndarray, d: int) -> np.ndarray:
    """Encode coordinate rows to big-endian base-7 integer IDs."""
    return coords.astype(np.int64, copy=False) @ _weights(d)


def _scan_adjacency(
    coords: np.ndarray,
    d: int,
    ids: np.ndarray,
) -> tuple[int, int, list[list[int]] | None]:
    """Return (ordered_hits, unordered_adjacent_pairs, first_pair).

    The Boolean membership table has size 7**d <= 823543.  Each offset
    chunk has at most roughly two million coordinate entries (~4 MB int16
    temporary coordinates, ~2.3 MB int64 targets at d=7), keeping peak
    memory small.
    """
    m = int(coords.shape[0])
    if m == 0:
        return 0, 0, None

    universe = 7**d
    present = np.zeros(universe, dtype=np.bool_)
    present[ids] = True

    offsets = np.asarray(
        [digits for digits in itertools.product(_ADJ_DIGITS, repeat=d) if any(digits)],
        dtype=np.int16,
    )
    n_offsets = int(offsets.shape[0])
    if n_offsets != 3**d - 1:
        raise AssertionError("offset enumeration is incomplete")

    weights = _weights(d)
    coords_i16 = coords.astype(np.int16, copy=False)

    # Bound each temporary tensor.  For d=7, M=3686 this uses ~77 offsets
    # per chunk and ~29 chunks, with targets of shape (chunk, M).
    element_budget = 2_000_000
    chunk = max(1, min(n_offsets, element_budget // max(1, m * d)))

    ordered_hits = 0
    first_pair: list[list[int]] | None = None

    for start in range(0, n_offsets, chunk):
        block = offsets[start : start + chunk]
        target_coords = (coords_i16[None, :, :] + block[:, None, :]) % 7
        target_ids = target_coords.astype(np.int64) @ weights
        hit_mask = present[target_ids]
        count = int(np.count_nonzero(hit_mask))
        ordered_hits += count
        if count and first_pair is None:
            pos = np.argwhere(hit_mask)[0]
            offset_index = start + int(pos[0])
            source_row = int(pos[1])
            u = coords[source_row].tolist()
            v = ((coords[source_row].astype(np.int16) + offsets[offset_index]) % 7).tolist()
            first_pair = [[int(x) for x in u], [int(x) for x in v]]

    if ordered_hits % 2 != 0:
        # Every unordered edge is discovered once from each endpoint because
        # {0,1,6}^d is closed under negation modulo 7.
        raise AssertionError("ordered adjacency hit count is not even")

    return ordered_hits, ordered_hits // 2, first_pair


def _validate_raw_vertices(
    raw_vertices: object,
    d: int,
) -> tuple[np.ndarray | None, str | None, int, int, int, list[dict[str, Any]]]:
    """Validate types and ranges; return (coords, representation, counts, errors)."""
    errors: list[dict[str, Any]] = []
    invalid_type = 0
    out_of_range = 0
    actual = 0

    if isinstance(raw_vertices, np.ndarray):
        arr = raw_vertices
        actual = int(arr.shape[0]) if arr.ndim >= 1 else 0
        if arr.dtype == np.bool_ or not np.issubdtype(arr.dtype, np.integer):
            _add_error(errors, "invalid_vertex_type", f"ndarray dtype must be integer, got {arr.dtype}")
            return None, "numpy", actual, actual, 0, errors
        if arr.ndim != 2 or arr.shape[1] != d:
            _add_error(
                errors,
                "invalid_vertex_type",
                f"ndarray must have shape (M,{d}), got {tuple(arr.shape)}",
            )
            return None, "numpy", actual, actual, 0, errors
        bad_rows = np.any((arr < 0) | (arr > 6), axis=1)
        out_of_range = int(np.count_nonzero(bad_rows))
        if out_of_range:
            examples = arr[bad_rows][:3].tolist()
            _add_error(
                errors,
                "out_of_range",
                f"{out_of_range} vertex/vertices outside {{0,...,6}}^d; examples={examples}",
            )
            return None, "numpy", actual, 0, out_of_range, errors
        return arr.astype(np.int16, copy=True), "numpy_integer_coords", actual, 0, 0, errors

    if not isinstance(raw_vertices, (list, tuple)):
        _add_error(
            errors,
            "invalid_vertices_container",
            f"vertices must be a JSON array, got {type(raw_vertices).__name__}",
        )
        return None, None, 0, 1, 0, errors

    actual = len(raw_vertices)
    if actual == 0:
        return np.empty((0, d), dtype=np.int16), "empty", 0, 0, 0, errors

    first = raw_vertices[0]

    if _is_integer_scalar(first):
        representation = "base7_int"
        ids = np.empty(actual, dtype=np.int64)
        first_bad_type: list[object] = []
        first_out_of_range: list[object] = []
        for idx, value in enumerate(raw_vertices):
            if not _is_integer_scalar(value):
                invalid_type += 1
                if len(first_bad_type) < 3:
                    first_bad_type.append(value)
                continue
            integer = int(value)
            if integer < 0 or integer >= 7**d:
                out_of_range += 1
                if len(first_out_of_range) < 3:
                    first_out_of_range.append(integer)
                continue
            ids[idx] = integer

        if invalid_type:
            _add_error(
                errors,
                "invalid_vertex_type",
                f"{invalid_type} base-7 vertex/vertices are not exact integers "
                f"(floats and booleans are rejected); examples={first_bad_type!r}",
            )
        if out_of_range:
            _add_error(
                errors,
                "out_of_range",
                f"{out_of_range} base-7 vertex/vertices outside [0,{7**d - 1}]; "
                f"examples={first_out_of_range}",
            )
        if errors:
            return None, representation, actual, invalid_type, out_of_range, errors
        return _decode_base7(ids, d), representation, actual, 0, 0, errors

    if isinstance(first, (list, tuple)):
        representation = "coordinate_tuple"
        first_bad_type_rows: list[object] = []
        first_out_of_range_rows: list[object] = []
        rows: list[list[int]] = []
        for value in raw_vertices:
            if not isinstance(value, (list, tuple)) or len(value) != d:
                invalid_type += 1
                if len(first_bad_type_rows) < 3:
                    first_bad_type_rows.append(value)
                continue
            row_bad_type = False
            row_out_of_range = False
            row: list[int] = []
            for component in value:
                if not _is_integer_scalar(component):
                    row_bad_type = True
                    break
                integer = int(component)
                if integer < 0 or integer > 6:
                    row_out_of_range = True
                row.append(integer)
            if row_bad_type:
                invalid_type += 1
                if len(first_bad_type_rows) < 3:
                    first_bad_type_rows.append(value)
            elif row_out_of_range:
                out_of_range += 1
                if len(first_out_of_range_rows) < 3:
                    first_out_of_range_rows.append(value)
            else:
                rows.append(row)

        if invalid_type:
            _add_error(
                errors,
                "invalid_vertex_type",
                f"{invalid_type} coordinate row(s) are not length-{d} exact-integer tuples "
                f"(floats, booleans, wrong lengths are rejected); examples={first_bad_type_rows!r}",
            )
        if out_of_range:
            _add_error(
                errors,
                "out_of_range",
                f"{out_of_range} coordinate row(s) have entries outside {{0,...,6}}; "
                f"examples={first_out_of_range_rows!r}",
            )
        if errors:
            return None, representation, actual, invalid_type, out_of_range, errors
        return np.asarray(rows, dtype=np.int16), representation, actual, 0, 0, errors

    invalid_type = actual
    _add_error(
        errors,
        "invalid_vertex_type",
        "vertices must be all base-7 integers or all coordinate tuples; "
        f"first entry has type {type(first).__name__}",
    )
    return None, None, actual, invalid_type, 0, errors


def check_vertices(
    raw_vertices: object,
    d: int,
    claimed_size: int | None = None,
) -> dict[str, Any]:
    """Validate a raw vertex collection at dimension d.

    Parameters
    ----------
    raw_vertices:
        A JSON-style list of coordinate tuples, a list of big-endian base-7
        integer IDs, or an integer NumPy array of shape (M, d).
    d:
        Dimension, an exact integer in 1..7.
    claimed_size:
        If supplied, it must be an exact nonnegative integer and equal both
        len(raw_vertices) and the number of distinct vertices.  If omitted,
        no claimed-size check is performed (use check_witness for the CLI
        JSON schema, where the size field is mandatory).
    """
    result = _base_result(d, claimed_size)
    errors: list[dict[str, Any]] = []

    if not _is_python_int(d) or d < D_MIN or d > D_MAX:
        _add_error(errors, "invalid_dimension", f"d must be an exact integer in 1..{D_MAX}, got {d!r}")
        return _finish(result, errors)

    if claimed_size is not None and (not _is_python_int(claimed_size) or claimed_size < 0):
        _add_error(
            errors,
            "invalid_claimed_size",
            f"claimed size must be a nonnegative exact integer, got {claimed_size!r}",
        )
        claimed_size = None
        result["claimed_size"] = None

    coords, representation, actual, invalid_type, out_of_range, vertex_errors = _validate_raw_vertices(
        raw_vertices, d
    )
    errors.extend(vertex_errors)
    result["representation"] = representation
    result["actual_vertices"] = actual
    result["invalid_type_vertices"] = invalid_type
    result["out_of_range_vertices"] = out_of_range

    if coords is None:
        return _finish(result, errors)

    ids = _encode_coords(coords, d)
    unique_ids, counts = np.unique(ids, return_counts=True)
    unique_count = int(unique_ids.shape[0])
    duplicate_count = actual - unique_count
    result["unique_vertices"] = unique_count
    result["duplicate_vertices"] = duplicate_count

    if duplicate_count:
        duplicate_positions = np.flatnonzero(counts > 1)[:3]
        examples: list[list[int]] = []
        for pos in duplicate_positions:
            duplicate_id = int(unique_ids[int(pos)])
            rows = np.flatnonzero(ids == duplicate_id)[:3]
            examples.extend(coords[int(row)].tolist() for row in rows)
        _add_error(
            errors,
            "duplicate_vertices",
            f"{duplicate_count} duplicate occurrence(s) among {actual} vertices; examples={examples}",
        )

    if claimed_size is not None:
        if claimed_size != actual:
            _add_error(
                errors,
                "claimed_size_mismatch_raw_length",
                f"claimed size {claimed_size} != len(vertices) {actual}",
            )
        if claimed_size != unique_count:
            _add_error(
                errors,
                "claimed_size_mismatch_unique",
                f"claimed size {claimed_size} != number of distinct vertices {unique_count}",
            )

    # Adjacency on a duplicated list is already invalid; skip the expensive
    # scan in that case.  If only the claimed size is wrong, still report
    # the exact adjacency result for the underlying point set.
    if duplicate_count == 0:
        result["adjacency_checked"] = True
        result["unordered_pairs"] = actual * (actual - 1) // 2
        result["neighbor_offsets_enumerated"] = 3**d - 1
        hits, pairs, first_pair = _scan_adjacency(coords, d, ids)
        result["ordered_adjacency_hits"] = hits
        result["adjacent_pairs"] = pairs
        result["first_adjacent_pair"] = first_pair
        if pairs:
            _add_error(
                errors,
                "adjacent_pair",
                f"{pairs} unordered adjacent pair(s) found; first={first_pair}",
            )

    return _finish(result, errors)


def check_witness(witness: object, d: int | None = None) -> dict[str, Any]:
    """Validate a canonical witness object.

    Canonical JSON schema:

        {"d": d, "size": M, "vertices": [[...], ...] or [int, ...]}

    If d is supplied it is the required dimension from --d and must match
    the declared "d".  The declared "size" is mandatory and must equal
    len(vertices) and the number of distinct vertices.
    """
    if isinstance(witness, dict):
        raw_claimed = witness.get("size", None)
        result = _base_result(d, raw_claimed)
    else:
        result = _base_result(d, None)

    errors: list[dict[str, Any]] = []

    if not isinstance(witness, dict):
        _add_error(
            errors,
            "witness_not_object",
            f"top-level JSON value must be an object, got {type(witness).__name__}",
        )
        return _finish(result, errors)

    declared_raw = witness.get("d", None)
    declared_d: int | None = None
    if not _is_python_int(declared_raw):
        _add_error(
            errors,
            "invalid_declared_d",
            f"witness.d must be an exact integer in 1..{D_MAX}, got {declared_raw!r}",
        )
    else:
        declared_d = int(declared_raw)
        result["declared_d"] = declared_d
        if declared_d < D_MIN or declared_d > D_MAX:
            _add_error(
                errors,
                "invalid_declared_d",
                f"witness.d must be in 1..{D_MAX}, got {declared_d}",
            )

    if d is None:
        if declared_d is None or declared_d < D_MIN or declared_d > D_MAX:
            _add_error(errors, "invalid_dimension", "no valid dimension supplied or declared")
            return _finish(result, errors)
        target_d = declared_d
    else:
        if not _is_python_int(d) or d < D_MIN or d > D_MAX:
            _add_error(errors, "invalid_dimension", f"--d must be an exact integer in 1..{D_MAX}, got {d!r}")
            return _finish(result, errors)
        target_d = int(d)
        result["d"] = target_d
        if declared_d is not None and declared_d != target_d:
            _add_error(
                errors,
                "dimension_mismatch",
                f"CLI/requested d={target_d} != witness.declared_d={declared_d}",
            )

    if "size" not in witness:
        _add_error(errors, "invalid_claimed_size", "witness.size is required")
        claimed_size = None
    elif not _is_python_int(witness["size"]) or witness["size"] < 0:
        _add_error(
            errors,
            "invalid_claimed_size",
            f"witness.size must be a nonnegative exact integer, got {witness['size']!r}",
        )
        claimed_size = None
    else:
        claimed_size = int(witness["size"])

    if "vertices" not in witness:
        _add_error(errors, "missing_vertices", "witness.vertices is required")
        raw_vertices: object = []
    else:
        raw_vertices = witness["vertices"]

    checked = check_vertices(raw_vertices, target_d, claimed_size)
    checked["declared_d"] = declared_d

    if errors:
        combined = _error_list_json(errors) + checked["errors"]
        checked = _finish(checked, combined)
    return checked


def is_independent_set(
    raw_vertices: object,
    d: int,
    claimed_size: int | None = None,
) -> bool:
    """Convenience Boolean wrapper around check_vertices."""
    return bool(check_vertices(raw_vertices, d, claimed_size)["valid"])


def validate_witness(witness: object, d: int | None = None) -> dict[str, Any]:
    """Alias for check_witness."""
    return check_witness(witness, d)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--witness", required=True, help="JSON witness file path")
    parser.add_argument("--d", required=True, type=int, help="ambient dimension d in 1..7")
    parser.add_argument("--json-out", help="optional path to also write the verdict JSON")
    args = parser.parse_args(argv)

    path = Path(args.witness)
    if not path.is_file():
        verdict = _base_result(args.d, None)
        errors: list[dict[str, Any]] = []
        _add_error(errors, "witness_io_error", f"witness file not found: {path}")
        verdict = _finish(verdict, errors)
        text = json.dumps(verdict, indent=2, sort_keys=True)
        print(text)
        return 2

    try:
        raw_text = path.read_text(encoding="utf-8")
        payload = json.loads(raw_text)
    except Exception as exc:  # noqa: BLE001 - malformed input must yield a verdict
        verdict = _base_result(args.d, None)
        errors = []
        _add_error(errors, "witness_io_or_json_error", f"{type(exc).__name__}: {exc}")
        verdict = _finish(verdict, errors)
        text = json.dumps(verdict, indent=2, sort_keys=True)
        if args.json_out:
            Path(args.json_out).write_text(text + "\n", encoding="utf-8")
        print(text)
        return 2

    verdict = check_witness(payload, args.d)
    text = json.dumps(verdict, indent=2, sort_keys=True)
    if args.json_out:
        Path(args.json_out).write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0 if verdict["valid"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
