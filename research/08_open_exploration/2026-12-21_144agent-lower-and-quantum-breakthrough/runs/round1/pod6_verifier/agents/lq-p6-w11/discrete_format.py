"""Strict prototype validator for discrete Z7^d witnesses (WITNESS_FORMAT.md).

Focus: JSON typing pitfalls and mandatory-field semantics.  This is a worker
prototype for Pod 6 integration into checks/verify_lower_and_quantum.py; it is
not the authoritative campaign verifier.

Strict policy summary (see rules_for_integration.md for the full list):
  * UTF-8 JSON object only.  Raw NaN/Infinity/-Infinity tokens and duplicate
    JSON object keys are rejected by the strict loader.
  * Python ``type(v) is int`` is required for d, claimed_M and coordinates.
    bool is rejected even though isinstance(True, int) is True; floats
    (including 0.0 and 1.0), strings ("0"), null and containers are rejected.
  * Coordinates are canonical integers in [0,6]; no modulo reduction is done
    (7, -1, 10**100 are rejected, never reduced).
  * d in 1..16 inclusive, claimed_M an int >= 1, len(points) == claimed_M.
  * points is a non-empty list of lists, each row length d (square, not ragged).
  * Coordinates are validated BEFORE any tuple/hash conversion, so unhashable
    coordinate values (nested lists/dicts) produce a validation error rather
    than a TypeError.
  * Distinct points are required (exact tuple equality; no mod reduction).
  * Zero conflicts are checked by two independent exact methods:
      (i) big-int point-index bitset intersection, and
      (ii) direct cyclic-coordinate / Chebyshev test (numpy or pure Python).
  * Mandatory ids/provenance: witness_id non-empty str; kind exactly
    "discrete_z7"; source is an object with non-empty str pod, agent, method.
    notes is optional but must be a string if present.  Unknown extra fields
    are tolerated with a warning (forward-compatibility).
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

from exact_methods import (
    MethodUnavailable,
    conflicts_point_bitsets,
    conflicts_trie,
    direct_numpy,
    direct_python,
)

DISCRETE_KIND = "discrete_z7"
D_MIN, D_MAX = 1, 16
COORD_MIN, COORD_MAX = 0, 6
REQUIRED_TOP = ("witness_id", "kind", "d", "claimed_M", "points", "source")
REQUIRED_SOURCE = ("pod", "agent", "method")
KNOWN_TOP = set(REQUIRED_TOP) | {"notes"}
KNOWN_SOURCE = set(REQUIRED_SOURCE)


class StrictJSONError(ValueError):
    """Raised by loads_strict for malformed/non-standard JSON input."""


def _reject_constant(token):
    raise StrictJSONError("non-standard JSON constant %r is not allowed" % (token,))


def _no_duplicate_keys(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise StrictJSONError("duplicate JSON object key %r" % (key,))
        out[key] = value
    return out


def loads_strict(text):
    """json.loads with NaN/Infinity rejection and duplicate-key rejection."""
    try:
        return json.loads(
            text,
            parse_constant=_reject_constant,
            object_pairs_hook=_no_duplicate_keys,
        )
    except StrictJSONError:
        raise
    except json.JSONDecodeError as exc:
        raise StrictJSONError("invalid JSON: %s" % (exc,)) from None
    except RecursionError:
        raise StrictJSONError("invalid JSON: nesting too deep") from None
    except ValueError as exc:
        # e.g. Python's integer-string digit limit on huge int literals
        raise StrictJSONError("invalid JSON value: %s" % (exc,)) from None


def _add(errors, code, path, message, **extra):
    item = {"code": code, "path": path, "message": message}
    item.update(extra)
    errors.append(item)


def _typename(v):
    return type(v).__name__


def validate_discrete_witness(
    obj,
    *,
    run_conflicts=True,
    second_method="auto",
    max_report=5,
    include_hash=True,
    max_direct_n=40000,
    max_trie_nodes=4_000_000,
):
    """Validate one already-parsed JSON object against the discrete format.

    Returns a JSON-serialisable dict:
      ok, format_ok, conflict_free (True/False/None), errors, warnings,
      checks, witness_id, d, claimed_M, source, canonical_points_sha256.
    """
    errors = []
    warnings = []
    checks = {}
    result = {
        "ok": False,
        "format_ok": False,
        "conflict_free": None,
        "errors": errors,
        "warnings": warnings,
        "checks": checks,
        "witness_id": None,
        "d": None,
        "claimed_M": None,
        "source": None,
    }
    if type(obj) is not dict:
        _add(errors, "NOT_OBJECT", "$", "top-level JSON value must be an object, got %s" % _typename(obj))
        return result

    for key in obj:
        if key not in KNOWN_TOP:
            warnings.append({"code": "UNKNOWN_FIELD", "path": "$.%s" % key,
                             "message": "unknown top-level field is ignored"})

    # ---- witness_id -------------------------------------------------------
    if "witness_id" not in obj:
        _add(errors, "MISSING_FIELD", "$.witness_id", "witness_id is required")
    else:
        wid = obj["witness_id"]
        if type(wid) is not str:
            _add(errors, "WITNESS_ID_TYPE", "$.witness_id",
                 "witness_id must be a JSON string, got %s" % _typename(wid))
        elif not wid.strip():
            _add(errors, "WITNESS_ID_EMPTY", "$.witness_id",
                 "witness_id must be a non-empty string")
        else:
            result["witness_id"] = wid

    # ---- kind -------------------------------------------------------------
    if "kind" not in obj:
        _add(errors, "MISSING_FIELD", "$.kind", "kind is required")
    else:
        kind = obj["kind"]
        if type(kind) is not str:
            _add(errors, "KIND_TYPE", "$.kind",
                 "kind must be a JSON string, got %s" % _typename(kind))
        elif kind != DISCRETE_KIND:
            _add(errors, "KIND_INVALID", "$.kind",
                 "kind must be exactly %r, got %r" % (DISCRETE_KIND, kind))
        else:
            checks["kind"] = kind

    # ---- d ----------------------------------------------------------------
    d_valid = None
    if "d" not in obj:
        _add(errors, "MISSING_FIELD", "$.d", "d is required")
    else:
        d = obj["d"]
        if type(d) is not int:
            # IMPORTANT: type(True) is bool, not int -> bool rejected here.
            _add(errors, "D_TYPE", "$.d",
                 "d must be a JSON integer (not bool/float/string/null), got %s"
                 % _typename(d))
        elif not (D_MIN <= d <= D_MAX):
            _add(errors, "D_RANGE", "$.d",
                 "d must satisfy %d <= d <= %d, got %d" % (D_MIN, D_MAX, d))
        else:
            d_valid = d
            result["d"] = d

    # ---- claimed_M --------------------------------------------------------
    cm_valid = None
    cm_is_int = None
    if "claimed_M" not in obj:
        _add(errors, "MISSING_FIELD", "$.claimed_M", "claimed_M is required")
    else:
        cm = obj["claimed_M"]
        if type(cm) is not int:
            _add(errors, "CLAIMED_M_TYPE", "$.claimed_M",
                 "claimed_M must be a JSON integer (not bool/float/string/null), got %s"
                 % _typename(cm))
        else:
            cm_is_int = cm
            if cm < 1:
                _add(errors, "CLAIMED_M_RANGE", "$.claimed_M",
                     "claimed_M must be an integer >= 1, got %d" % cm)
            else:
                cm_valid = cm
                result["claimed_M"] = cm

    # ---- points -----------------------------------------------------------
    pts_raw = obj.get("points", None)
    pts_valid_list = False
    clean_rows = None
    if "points" not in obj:
        _add(errors, "MISSING_FIELD", "$.points", "points is required")
    elif type(pts_raw) is not list:
        _add(errors, "POINTS_TYPE", "$.points",
             "points must be a JSON array, got %s" % _typename(pts_raw))
    elif len(pts_raw) == 0:
        _add(errors, "POINTS_EMPTY", "$.points",
             "points must be a non-empty list of vertices")
    else:
        pts_valid_list = True
        clean_rows = []
        rows_ok = True
        for j, row in enumerate(pts_raw):
            path = "$.points[%d]" % j
            if type(row) is not list:
                _add(errors, "POINT_TYPE", path,
                     "each point must be a JSON array, got %s" % _typename(row))
                rows_ok = False
                continue
            if d_valid is not None and len(row) != d_valid:
                _add(errors, "ROW_ARITY", path,
                     "point has length %d but d=%d" % (len(row), d_valid),
                     actual=len(row), expected=d_valid)
                rows_ok = False
                continue
            row_clean = []
            row_good = True
            if d_valid is None:
                # d invalid: cannot do square/range checks meaningfully
                row_good = False
            else:
                for i, val in enumerate(row):
                    cpath = "%s[%d]" % (path, i)
                    if type(val) is not int:
                        # bool is a subclass of int in Python; type(v) is int
                        # rejects True/False, 0.0/1.0, strings, null, lists...
                        _add(errors, "COORD_TYPE", cpath,
                             "coordinate must be a JSON integer (not bool/float/string/null), got %s"
                             % _typename(val))
                        row_good = False
                    elif not (COORD_MIN <= val <= COORD_MAX):
                        _add(errors, "COORD_RANGE", cpath,
                             "coordinate must be a canonical integer in [0,6] (no modulo "
                             "reduction), got %r" % (val,))
                        row_good = False
                    else:
                        row_clean.append(val)
            if not row_good:
                rows_ok = False
            else:
                clean_rows.append(tuple(row_clean))
        if not rows_ok:
            clean_rows = None
        checks["points_list"] = True
        checks["rows_valid"] = rows_ok

    # claimed_M must equal len(points)
    if cm_is_int is not None and type(pts_raw) is list:
        if cm_is_int != len(pts_raw):
            _add(errors, "CLAIMED_M_MISMATCH", "$.claimed_M",
                 "claimed_M=%d != len(points)=%d" % (cm_is_int, len(pts_raw)))
        if d_valid is not None and cm_is_int > 7 ** d_valid:
            _add(errors, "CLAIMED_M_EXCEEDS_UNIVERSE", "$.claimed_M",
                 "claimed_M=%d exceeds |Z7^%d|=%d" % (cm_is_int, d_valid, 7 ** d_valid))

    # ---- source -----------------------------------------------------------
    source_clean = None
    if "source" not in obj:
        _add(errors, "SOURCE_MISSING", "$.source",
             "source provenance object is required")
    else:
        src = obj["source"]
        if type(src) is not dict:
            _add(errors, "SOURCE_TYPE", "$.source",
                 "source must be a JSON object, got %s" % _typename(src))
        else:
            source_clean = {}
            for field in REQUIRED_SOURCE:
                spath = "$.source.%s" % field
                if field not in src:
                    _add(errors, "SOURCE_FIELD_MISSING", spath,
                         "source.%s is required" % field)
                else:
                    val = src[field]
                    if type(val) is not str:
                        _add(errors, "SOURCE_FIELD_TYPE", spath,
                             "source.%s must be a JSON string, got %s"
                             % (field, _typename(val)))
                    elif not val.strip():
                        _add(errors, "SOURCE_FIELD_EMPTY", spath,
                             "source.%s must be a non-empty string" % field)
                    else:
                        source_clean[field] = val
            for key in src:
                if key not in KNOWN_SOURCE:
                    warnings.append({"code": "UNKNOWN_SOURCE_FIELD",
                                     "path": "$.source.%s" % key,
                                     "message": "unknown source field is ignored"})
            result["source"] = {k: src.get(k) for k in src}

    # ---- notes (optional) -------------------------------------------------
    if "notes" in obj and type(obj["notes"]) is not str:
        _add(errors, "NOTES_TYPE", "$.notes",
             "notes is optional but must be a JSON string when present, got %s"
             % _typename(obj["notes"]))

    # ---- distinct points --------------------------------------------------
    distinct_ok = False
    if clean_rows is not None:
        seen = {}
        duplicate_at = None
        for j, row in enumerate(clean_rows):
            if row in seen:
                duplicate_at = (j, seen[row])
                break
            seen[row] = j
        if duplicate_at is not None:
            _add(errors, "DUPLICATE_POINT", "$.points[%d]" % duplicate_at[0],
                 "duplicate of points[%d] (exact integer tuple equality)"
                 % duplicate_at[1], first=duplicate_at[1], second=duplicate_at[0])
        else:
            distinct_ok = True
        checks["distinct"] = distinct_ok

    format_ok = len(errors) == 0
    result["format_ok"] = format_ok

    if clean_rows is not None and include_hash:
        canonical = json.dumps([list(r) for r in clean_rows], separators=(",", ":")).encode("ascii")
        result["canonical_points_sha256"] = hashlib.sha256(canonical).hexdigest()
        result["canonical_points_bytes"] = len(canonical)

    if not format_ok:
        return result

    if not run_conflicts:
        checks["conflicts_skipped"] = True
        return result

    # ---- exact conflict checks: two independent methods -------------------
    assert d_valid is not None and clean_rows is not None
    m = len(clean_rows)
    method_i = conflicts_point_bitsets(clean_rows, d_valid, max_report=max_report)
    checks["method_i_bigint_point_bitsets"] = method_i
    i_ok = bool(method_i["valid"])

    if second_method == "auto":
        second = "direct_numpy" if m <= max_direct_n else "trie"
    else:
        second = second_method
    method_ii = None
    ii_ok = None
    try:
        if second == "direct_numpy":
            method_ii = direct_numpy(clean_rows, d_valid, max_report=max_report, max_n=max_direct_n)
        elif second == "direct_python":
            method_ii = direct_python(clean_rows, d_valid, max_report=max_report)
        elif second == "trie":
            method_ii = conflicts_trie(clean_rows, d_valid, max_report=max_report,
                                      max_nodes=max_trie_nodes)
        elif second == "none":
            method_ii = None
        else:
            raise ValueError("unknown second_method %r" % (second,))
    except MethodUnavailable as exc:
        method_ii = {"method": second, "unavailable": True, "reason": str(exc)}
        _add(errors, "SECOND_METHOD_UNAVAILABLE", "$", str(exc))
    if method_ii is not None:
        checks["method_ii_direct"] = method_ii
        if method_ii.get("unavailable"):
            ii_ok = None
        else:
            ii_ok = bool(method_ii["valid"])

    checks["method_i_valid"] = i_ok
    checks["method_ii_valid"] = ii_ok

    if not i_ok:
        _add(errors, "CONFLICT", "$.points",
             "conflict detected by method_i big-int point bitsets",
             first_conflicts=method_i.get("first_conflicts", []))
    if ii_ok is False:
        _add(errors, "CONFLICT", "$.points",
             "conflict detected by method_ii %s" % second,
             first_conflicts=method_ii.get("first_conflicts", []))
    if ii_ok is not None and i_ok != ii_ok:
        _add(errors, "METHOD_DISAGREEMENT", "$",
             "method_i valid=%s but method_ii valid=%s" % (i_ok, ii_ok))

    result["conflict_free"] = bool(i_ok and ii_ok is True)
    result["ok"] = bool(result["conflict_free"] and len(errors) == 0)
    return result


def validate_discrete_bytes(raw, *, source_name=None, **kwargs):
    """Strict-decode raw UTF-8 JSON bytes, hash them, then validate."""
    result = {
        "ok": False,
        "format_ok": False,
        "conflict_free": None,
        "errors": [],
        "warnings": [],
        "checks": {},
        "witness_id": None,
        "d": None,
        "claimed_M": None,
        "source": None,
    }
    if source_name is not None:
        result["file"] = str(source_name)
    if type(raw) is not bytes:
        result["errors"].append({"code": "RAW_TYPE", "path": "$",
                                 "message": "raw witness must be bytes"})
        return result
    result["file_sha256"] = hashlib.sha256(raw).hexdigest()
    result["file_bytes"] = len(raw)
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        result["errors"].append({"code": "UTF8_ERROR", "path": "$",
                                 "message": "witness is not valid UTF-8: %s" % exc})
        return result
    try:
        obj = loads_strict(text)
    except StrictJSONError as exc:
        result["errors"].append({"code": "JSON_PARSE_ERROR", "path": "$",
                                 "message": str(exc)})
        return result
    inner = validate_discrete_witness(obj, **kwargs)
    # keep raw-file hashes alongside the validated content
    inner["file_sha256"] = result["file_sha256"]
    inner["file_bytes"] = result["file_bytes"]
    if source_name is not None:
        inner["file"] = str(source_name)
    return inner


def validate_discrete_file(path, **kwargs):
    p = Path(path)
    try:
        raw = p.read_bytes()
    except OSError as exc:
        return {
            "ok": False, "format_ok": False, "conflict_free": None,
            "errors": [{"code": "IO_ERROR", "path": "$", "message": str(exc)}],
            "warnings": [], "checks": {}, "witness_id": None, "d": None,
            "claimed_M": None, "source": None, "file": str(p),
        }
    return validate_discrete_bytes(raw, source_name=p, **kwargs)


def validate_collection(paths, **kwargs):
    """Validate several files and enforce unique witness_id across them.

    WITNESS_FORMAT.md: "Use unique ids".  Per-file schema cannot detect a
    collision across candidates, so uniqueness is enforced here.
    """
    results = []
    id_to_files = {}
    for path in paths:
        res = validate_discrete_file(path, **kwargs)
        results.append(res)
        wid = res.get("witness_id")
        if wid is not None:
            id_to_files.setdefault(wid, []).append(str(path))
    duplicate_ids = {k: v for k, v in id_to_files.items() if len(v) > 1}
    for res in results:
        wid = res.get("witness_id")
        if wid in duplicate_ids:
            res["errors"].append({
                "code": "DUPLICATE_WITNESS_ID", "path": "$.witness_id",
                "message": "witness_id %r appears in multiple files: %s"
                           % (wid, ", ".join(duplicate_ids[wid])),
            })
            res["format_ok"] = False
            res["ok"] = False
    return results, duplicate_ids
