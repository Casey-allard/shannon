#!/usr/bin/env python3
"""dsh-provenance-v1: canonical SHA-256 provenance helpers.

Scope: witness JSON documents (discrete_z7 / continuous_torus) and large
numeric arrays stored as .npy / .npz.  Stdlib only for hashing and JSON;
NumPy is imported lazily only by the array receipt functions.

This module is deliberately passive: it records and compares provenance,
it does NOT certify that a witness is a valid packing or a valid code.
See README.md for the exact canonicalization rules and verifier guidance.
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import io
import json
import math
import os
import re
import sys
import zipfile
from fractions import Fraction
from pathlib import Path
from typing import Any

SCHEMA_VERSION = "dsh-provenance-v1"
WITNESS_PAYLOAD_SCHEMA = "dsh-witness-payload-v1"
ARRAY_CONTENT_SCHEMA = "dsh-array-content-v1"
NPZ_MEMBERS_SCHEMA = "dsh-npz-members-v1"

CANONICAL_JSON_RULE = (
    "UTF-8 without BOM of a strict JSON value re-encoded as: object keys "
    "sorted by Unicode code point; separators ',' and ':' with no whitespace; "
    "no trailing newline; strings emitted as UTF-8 without ASCII-escaping of "
    "non-ASCII code points; integer literals in base 10; JSON floating-point "
    "literals rejected in strict mode; NaN/Infinity rejected; duplicate object "
    "keys rejected; no Unicode normalization."
)

RAW_SHA256_RULE = (
    "SHA-256 over the exact stored file bytes (streamed in chunks), lowercase "
    "64-hex digest; no newline normalization, BOM stripping, JSON parsing, "
    "Unicode normalization, decompression, or re-encoding."
)

ARRAY_CONTENT_RULE = (
    "SHA-256 of ASCII('dsh-array-content-v1') || LF || canonical_json_bytes("
    "{schema,dtype,dtype_descr,shape,order:'C'}) || LF || arr.tobytes(order='C'). "
    "Raw logical value bytes in the array's stored dtype/endianness; layout is "
    "normalized to C order.  This is not a numeric-value normalization across "
    "dtypes or endianness."
)

MAX_D = 16
TORUS_MODULUS = Fraction(7, 2)
_RATIONAL_RE = re.compile(r"^[+-]?[0-9]+(?:/[0-9]+)?$")
_NPY_MAGIC = b"\x93NUMPY"


class ProvenanceError(Exception):
    """Base class for provenance errors."""


class CanonicalJSONError(ProvenanceError):
    """Raised when a document is outside the canonical JSON domain."""


class WitnessFormatError(ProvenanceError):
    """Raised when a witness document cannot be normalized structurally."""


class PathSafetyError(ProvenanceError):
    """Raised when a claimed artifact path escapes its manifest directory."""


class ArrayFormatError(ProvenanceError):
    """Raised when a .npy/.npz artifact cannot be decoded safely."""


# ---------------------------------------------------------------------------
# Byte hashing
# ---------------------------------------------------------------------------

def sha256_bytes(data: bytes) -> str:
    """Return the lowercase 64-hex SHA-256 digest of ``data``."""
    return hashlib.sha256(data).hexdigest()


def raw_sha256(path: str | os.PathLike, *, chunk_size: int = 1 << 20) -> str:
    """Streamed SHA-256 of the exact file bytes (no transformations)."""
    if chunk_size <= 0:
        raise ValueError("chunk_size must be positive")
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while True:
            chunk = handle.read(chunk_size)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


# ---------------------------------------------------------------------------
# Canonical JSON
# ---------------------------------------------------------------------------

def _no_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    obj: dict[str, Any] = {}
    for key, value in pairs:
        if key in obj:
            raise CanonicalJSONError(f"duplicate object key: {key!r}")
        obj[key] = value
    return obj


def _reject_json_constant(token: str) -> Any:
    raise CanonicalJSONError(f"non-finite JSON constant rejected: {token!r}")


def _reject_json_float(token: str) -> Any:
    raise CanonicalJSONError(
        f"JSON floating-point literal rejected in strict mode: {token!r}"
    )


def loads_strict(text: str, *, allow_floats: bool = False) -> Any:
    """Parse strict JSON: unique keys, no NaN/Infinity, no floats by default.

    ``allow_floats=True`` exists only for diagnostic manifests that contain
    solver residuals.  It is NOT part of the ``witness-v1`` canonical domain.
    """
    kwargs: dict[str, Any] = {
        "object_pairs_hook": _no_duplicate_keys,
        "parse_constant": _reject_json_constant,
    }
    if not allow_floats:
        kwargs["parse_float"] = _reject_json_float
    try:
        return json.loads(text, **kwargs)
    except CanonicalJSONError:
        raise
    except json.JSONDecodeError as exc:
        raise CanonicalJSONError(f"invalid JSON: {exc}") from exc


def _encode_canonical(obj: Any, allow_floats: bool, out: list[str]) -> None:
    if obj is None:
        out.append("null")
    elif isinstance(obj, bool):
        out.append("true" if obj else "false")
    elif isinstance(obj, int):
        out.append(str(obj))
    elif isinstance(obj, float):
        if not allow_floats:
            raise CanonicalJSONError(
                "JSON float is outside the strict canonical domain; encode "
                "exact values as integers or strings (e.g. rational strings)"
            )
        if not math.isfinite(obj):
            raise CanonicalJSONError("non-finite float rejected")
        out.append(json.dumps(obj, allow_nan=False))
    elif isinstance(obj, str):
        out.append(json.dumps(obj, ensure_ascii=False))
    elif isinstance(obj, (list, tuple)):
        out.append("[")
        for index, item in enumerate(obj):
            if index:
                out.append(",")
            _encode_canonical(item, allow_floats, out)
        out.append("]")
    elif isinstance(obj, dict):
        keys = list(obj.keys())
        for key in keys:
            if not isinstance(key, str):
                raise CanonicalJSONError(
                    f"object keys must be strings, got {type(key).__name__}"
                )
        out.append("{")
        for index, key in enumerate(sorted(keys)):
            if index:
                out.append(",")
            out.append(json.dumps(key, ensure_ascii=False))
            out.append(":")
            _encode_canonical(obj[key], allow_floats, out)
        out.append("}")
    else:
        raise CanonicalJSONError(f"unsupported JSON value type: {type(obj).__name__}")


def canonical_json_bytes(obj: Any, *, allow_floats: bool = False) -> bytes:
    """Return the canonical UTF-8 JSON encoding defined by CANONICAL_JSON_RULE."""
    parts: list[str] = []
    _encode_canonical(obj, allow_floats, parts)
    try:
        return "".join(parts).encode("utf-8")
    except UnicodeEncodeError as exc:
        raise CanonicalJSONError(f"string is not encodable as UTF-8: {exc}") from exc


def canonical_json_sha256(obj: Any, *, allow_floats: bool = False) -> str:
    """SHA-256 of :func:`canonical_json_bytes`."""
    return sha256_bytes(canonical_json_bytes(obj, allow_floats=allow_floats))


def parse_witness_bytes(data: bytes) -> dict[str, Any]:
    """Strictly parse witness JSON bytes (UTF-8, no BOM, no floats, unique keys)."""
    if data.startswith(b"\xef\xbb\xbf"):
        raise CanonicalJSONError("UTF-8 BOM is not allowed in witness files")
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise CanonicalJSONError(f"witness file is not valid UTF-8: {exc}") from exc
    doc = loads_strict(text, allow_floats=False)
    if not isinstance(doc, dict):
        raise CanonicalJSONError("witness JSON top level must be an object")
    return doc


# ---------------------------------------------------------------------------
# Witness normalization and validation (format only, not packing validity)
# ---------------------------------------------------------------------------

def _is_int(value: Any) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def _torus_fraction(value: Any, *, where: str) -> Fraction:
    if isinstance(value, bool):
        raise WitnessFormatError(f"{where}: boolean is not a rational coordinate")
    if isinstance(value, int):
        frac = Fraction(value)
    elif isinstance(value, str):
        if not _RATIONAL_RE.fullmatch(value):
            raise WitnessFormatError(
                f"{where}: rational string must be 'p' or 'p/q' (digits only), "
                f"got {value!r}"
            )
        if "/" in value and int(value.split("/", 1)[1]) == 0:
            raise WitnessFormatError(f"{where}: zero denominator in {value!r}")
        frac = Fraction(value)
    else:
        hint = " (floating-point coordinates are forbidden)" if isinstance(value, float) else ""
        raise WitnessFormatError(
            f"{where}: rational torus coordinate must be a string 'p'/'p/q' or "
            f"int, got {type(value).__name__}{hint}"
        )
    if not (Fraction(0) <= frac < TORUS_MODULUS):
        raise WitnessFormatError(
            f"{where}: coordinate {frac} outside [0, 7/2)"
        )
    return frac


def normalize_witness(doc: dict[str, Any]) -> dict[str, Any]:
    """Return the normalized mathematical payload used for payload_sha256.

    * discrete_z7: integer coordinates kept as JSON integers;
    * continuous_torus: coordinates parsed with ``fractions.Fraction`` and
      re-emitted in canonical ``str(Fraction)`` form (so ``"2/4"`` and
      ``"1/2"`` both normalize to ``"1/2"``; ``"0"`` stays ``"0"``).

    Point order is preserved.  Distinctness and packing validity are NOT
    checked here; they belong to the authoritative verifier.
    """
    if not isinstance(doc, dict):
        raise WitnessFormatError("witness top level must be an object")
    kind = doc.get("kind")
    if kind not in ("discrete_z7", "continuous_torus"):
        raise WitnessFormatError(
            "kind must be 'discrete_z7' or 'continuous_torus', got "
            f"{kind!r}"
        )
    d = doc.get("d")
    if not _is_int(d) or not (1 <= d <= MAX_D):
        raise WitnessFormatError(f"d must be an integer in 1..{MAX_D}, got {d!r}")
    claimed_m = doc.get("claimed_M")
    if not _is_int(claimed_m) or claimed_m < 0:
        raise WitnessFormatError(
            f"claimed_M must be a non-negative integer, got {claimed_m!r}"
        )
    points = doc.get("points")
    if not isinstance(points, list):
        raise WitnessFormatError("points must be a JSON array")
    normalized: list[Any] = []
    for point_index, point in enumerate(points):
        if not isinstance(point, list):
            raise WitnessFormatError(f"points[{point_index}] must be an array")
        if len(point) != d:
            raise WitnessFormatError(
                f"points[{point_index}] has length {len(point)}, expected d={d}"
            )
        where_prefix = f"points[{point_index}]"
        if kind == "discrete_z7":
            row: list[int] = []
            for coord_index, value in enumerate(point):
                if not _is_int(value):
                    raise WitnessFormatError(
                        f"{where_prefix}[{coord_index}]: integer coordinate "
                        f"required, got {type(value).__name__}"
                    )
                if not (0 <= value <= 6):
                    raise WitnessFormatError(
                        f"{where_prefix}[{coord_index}]: coordinate {value} "
                        "outside [0,6]"
                    )
                row.append(value)
            normalized.append(row)
        else:
            normalized.append(
                [
                    str(
                        _torus_fraction(
                            value, where=f"{where_prefix}[{coord_index}]"
                        )
                    )
                    for coord_index, value in enumerate(point)
                ]
            )
    return {
        "schema": WITNESS_PAYLOAD_SCHEMA,
        "kind": kind,
        "d": d,
        "claimed_M": claimed_m,
        "actual_M": len(normalized),
        "points": normalized,
    }


def validate_witness_format(doc: Any) -> list[str]:
    """Return structural WITNESS_FORMAT errors (empty list means format-ok).

    This checks JSON shape and provenance fields only.  It does not check
    distinctness, zero-conflict, or cyclic L-infinity separation.
    """
    errors: list[str] = []
    if not isinstance(doc, dict):
        return ["witness top level must be an object"]
    witness_id = doc.get("witness_id")
    if not isinstance(witness_id, str) or not witness_id.strip():
        errors.append("witness_id must be a non-empty string")
    source = doc.get("source")
    if not isinstance(source, dict):
        errors.append("source must be an object carrying pod/agent/method provenance")
    else:
        for key in ("pod", "agent", "method"):
            if key in source and not isinstance(source[key], str):
                errors.append(f"source.{key} must be a string when present")
    try:
        payload = normalize_witness(doc)
        if payload["claimed_M"] != payload["actual_M"]:
            errors.append(
                f"claimed_M ({payload['claimed_M']}) != len(points) "
                f"({payload['actual_M']})"
            )
    except WitnessFormatError as exc:
        errors.append(str(exc))
    return errors


def _lenient_witness_identity(doc: dict[str, Any]) -> dict[str, Any]:
    witness_id = doc.get("witness_id")
    kind = doc.get("kind")
    d = doc.get("d")
    claimed_m = doc.get("claimed_M")
    points = doc.get("points")
    source = doc.get("source")
    notes = doc.get("notes")
    return {
        "witness_id": witness_id if isinstance(witness_id, str) else None,
        "kind": kind if isinstance(kind, str) else None,
        "d": d if _is_int(d) else None,
        "claimed_M": claimed_m if _is_int(claimed_m) else None,
        "actual_M": len(points) if isinstance(points, list) else None,
        "source": source if isinstance(source, dict) else None,
        "notes": notes if isinstance(notes, str) else None,
    }


def witness_receipt(path: str | os.PathLike) -> dict[str, Any]:
    """Compute the provenance receipt for one witness JSON file.

    Reads the file once into memory, hashes those exact bytes, and parses the
    same buffer so raw and canonical hashes cannot refer to different bytes.
    """
    file_path = Path(path)
    data = file_path.read_bytes()
    raw = sha256_bytes(data)
    receipt: dict[str, Any] = {
        "schema": SCHEMA_VERSION,
        "file": file_path.name,
        "size_bytes": len(data),
        "hashes": {
            "raw_sha256": raw,
            "raw_sha256_prefix16": raw[:16],
            "canonical_json_sha256": None,
            "payload_sha256": None,
        },
        "witness": {
            "witness_id": None,
            "kind": None,
            "d": None,
            "claimed_M": None,
            "actual_M": None,
        },
        "provenance_labels": {
            "source": None,
            "notes": None,
            "untrusted_self_declared": True,
        },
        "format_errors": [],
        "status": "invalid_json",
    }
    try:
        doc = parse_witness_bytes(data)
    except CanonicalJSONError as exc:
        receipt["format_errors"] = [str(exc)]
        return receipt
    receipt["hashes"]["canonical_json_sha256"] = canonical_json_sha256(doc)
    identity = _lenient_witness_identity(doc)
    for key in ("witness_id", "kind", "d", "claimed_M", "actual_M"):
        receipt["witness"][key] = identity[key]
    receipt["provenance_labels"]["source"] = identity["source"]
    receipt["provenance_labels"]["notes"] = identity["notes"]
    errors = validate_witness_format(doc)
    receipt["format_errors"] = errors
    try:
        payload = normalize_witness(doc)
    except WitnessFormatError:
        payload = None
    if payload is not None:
        receipt["hashes"]["payload_sha256"] = canonical_json_sha256(payload)
    receipt["status"] = "ok" if not errors else "format_error"
    return receipt


# ---------------------------------------------------------------------------
# Safe path resolution for manifest-referenced artifacts
# ---------------------------------------------------------------------------

def resolve_artifact_path(
    manifest_dir: str | os.PathLike, relative_path: Any
) -> dict[str, Any]:
    """Resolve a manifest-relative artifact path, forbidding escapes.

    Absolute paths, ``..`` components, NUL bytes, and symlinks whose resolved
    target leaves the manifest directory are rejected.  Returns the resolved
    absolute path plus audit metadata; callers must open/read exactly once.
    """
    if not isinstance(relative_path, str) or not relative_path or "\x00" in relative_path:
        raise PathSafetyError("artifact path must be a non-empty string without NUL")
    rel = Path(relative_path)
    if rel.is_absolute():
        raise PathSafetyError(f"absolute artifact path is forbidden: {relative_path!r}")
    if any(part == ".." for part in rel.parts):
        raise PathSafetyError(f"'..' path component is forbidden: {relative_path!r}")
    root_real = Path(manifest_dir).resolve()
    requested = root_real / rel
    target = requested.resolve()
    try:
        common = os.path.commonpath([str(root_real), str(target)])
    except ValueError as exc:
        raise PathSafetyError(f"path cannot be compared to root: {relative_path!r}") from exc
    if common != str(root_real):
        raise PathSafetyError(
            f"artifact path resolves outside manifest directory: {relative_path!r}"
        )
    if not target.exists():
        raise FileNotFoundError(f"artifact does not exist: {relative_path!r}")
    if not target.is_file():
        raise PathSafetyError(f"artifact is not a regular file: {relative_path!r}")
    return {
        "resolved_path": target,
        "root_real": root_real,
        "requested": relative_path,
        "resolved_relative": target.relative_to(root_real).as_posix(),
        "symlink_in_requested_path": requested.is_symlink(),
    }


# ---------------------------------------------------------------------------
# Array receipts (.npy / .npz)
# ---------------------------------------------------------------------------

def _numpy():  # imported lazily so stdlib-only callers avoid NumPy
    import numpy as np  # noqa: PLC0415

    return np


def _json_safe_dtype_descr(dtype: Any) -> Any:
    def convert(value: Any) -> Any:
        if isinstance(value, (tuple, list)):
            return [convert(item) for item in value]
        if isinstance(value, (str, int)):
            return value
        return str(value)

    return convert(dtype.descr)


def _parse_npy_header(data: bytes) -> dict[str, Any]:
    if len(data) < 10 or not data.startswith(_NPY_MAGIC):
        raise ArrayFormatError("not a .npy file (bad magic)")
    major, minor = data[6], data[7]
    if major == 1:
        header_len = int.from_bytes(data[8:10], "little")
        header_start = 10
        charset = "latin1"
    elif major in (2, 3):
        if len(data) < 12:
            raise ArrayFormatError("truncated .npy version-2/3 preamble")
        header_len = int.from_bytes(data[8:12], "little")
        header_start = 12
        charset = "latin1" if major == 2 else "utf-8"
    else:
        raise ArrayFormatError(f"unsupported .npy format version {major}.{minor}")
    header_end = header_start + header_len
    if header_end > len(data):
        raise ArrayFormatError("truncated .npy header")
    raw_header = data[header_start:header_end]
    try:
        text = raw_header.decode(charset)
        header = ast.literal_eval(text)
    except Exception as exc:
        raise ArrayFormatError(f"unparseable .npy header: {exc}") from exc
    if not isinstance(header, dict):
        raise ArrayFormatError(".npy header is not a dict")
    for key in ("descr", "fortran_order", "shape"):
        if key not in header:
            raise ArrayFormatError(f".npy header missing {key!r}")
    if not isinstance(header["fortran_order"], bool):
        raise ArrayFormatError(".npy fortran_order must be a bool")
    shape = header["shape"]
    if not isinstance(shape, tuple) or any(
        not _is_int(size) or size < 0 for size in shape
    ):
        raise ArrayFormatError(".npy shape must be a tuple of non-negative ints")
    return {
        "version": f"{major}.{minor}",
        "fortran_order": header["fortran_order"],
        "shape": list(shape),
        "header_bytes": header_len,
        "data_offset": header_end,
    }


def array_receipt_from_bytes(data: bytes, *, name: str | None = None) -> dict[str, Any]:
    """Compute the provenance receipt for one .npy byte string."""
    np = _numpy()
    header = _parse_npy_header(data)
    try:
        array = np.load(io.BytesIO(data), allow_pickle=False)
    except Exception as exc:
        raise ArrayFormatError(
            f"NumPy failed to decode .npy: {type(exc).__name__}: {exc}"
        ) from exc
    if not isinstance(array, np.ndarray):
        raise ArrayFormatError("decoded .npy payload is not an ndarray")
    if array.dtype.hasobject:
        raise ArrayFormatError("object arrays are forbidden (pickle-free policy)")
    if list(array.shape) != header["shape"]:
        raise ArrayFormatError("decoded shape disagrees with .npy header")
    dtype_descr = _json_safe_dtype_descr(array.dtype)
    content_descriptor = {
        "schema": ARRAY_CONTENT_SCHEMA,
        "dtype": array.dtype.str,
        "dtype_descr": dtype_descr,
        "shape": list(array.shape),
        "order": "C",
    }
    digest = hashlib.sha256()
    digest.update(ARRAY_CONTENT_SCHEMA.encode("ascii") + b"\n")
    digest.update(canonical_json_bytes(content_descriptor) + b"\n")
    digest.update(array.tobytes(order="C"))
    content_sha = digest.hexdigest()
    raw = sha256_bytes(data)
    trailing = len(data) - (header["data_offset"] + int(array.nbytes))
    anomalies: list[str] = []
    if trailing != 0:
        anomalies.append(f"trailing_bytes={trailing}")
    return {
        "schema": SCHEMA_VERSION,
        "kind": "npy",
        "file": name,
        "size_bytes": len(data),
        "sha256": raw,
        "sha256_prefix16": raw[:16],
        "content_sha256": content_sha,
        "shape": list(array.shape),
        "dtype": array.dtype.str,
        "dtype_name": array.dtype.name,
        "dtype_descr": dtype_descr,
        "fortran_order": header["fortran_order"],
        "npy_version": header["version"],
        "header_bytes": header["header_bytes"],
        "data_offset": header["data_offset"],
        "declared_nbytes": int(array.nbytes),
        "trailing_bytes": int(trailing),
        "anomalies": anomalies,
    }


def npz_receipt_from_bytes(data: bytes, *, name: str | None = None) -> dict[str, Any]:
    """Compute the provenance receipt for one .npz archive.

    Raw bytes are hashed as stored.  Because ZIP metadata (timestamps,
    compression) is not canonical, a layout-independent ``members_sha256`` is
    also defined over sorted member names and each member's raw SHA-256,
    shape, dtype, and content hash.
    """
    raw = sha256_bytes(data)
    try:
        archive = zipfile.ZipFile(io.BytesIO(data))
    except Exception as exc:
        raise ArrayFormatError(f"not a readable .npz/ZIP archive: {exc}") from exc
    with archive:
        names = [info.filename for info in archive.infolist()]
        if not names:
            raise ArrayFormatError(".npz archive has no members")
        if len(set(names)) != len(names):
            raise ArrayFormatError(".npz archive has duplicate member names")
        bad = [n for n in names if n.endswith("/") or not n.endswith(".npy")]
        if bad:
            raise ArrayFormatError(
                f".npz members must be individual .npy arrays; bad members: {bad}"
            )
        members: list[dict[str, Any]] = []
        for member_name in sorted(names):
            member_bytes = archive.read(member_name)
            receipt = array_receipt_from_bytes(member_bytes, name=member_name)
            if receipt["trailing_bytes"] != 0:
                raise ArrayFormatError(
                    f"npz member {member_name!r} has trailing bytes"
                )
            members.append(
                {
                    "name": member_name,
                    "size_bytes": receipt["size_bytes"],
                    "sha256": receipt["sha256"],
                    "sha256_prefix16": receipt["sha256_prefix16"],
                    "content_sha256": receipt["content_sha256"],
                    "shape": receipt["shape"],
                    "dtype": receipt["dtype"],
                    "dtype_name": receipt["dtype_name"],
                    "dtype_descr": receipt["dtype_descr"],
                    "fortran_order": receipt["fortran_order"],
                }
            )
    members_sha = canonical_json_sha256(
        {"schema": NPZ_MEMBERS_SCHEMA, "members": members}
    )
    return {
        "schema": SCHEMA_VERSION,
        "kind": "npz",
        "file": name,
        "size_bytes": len(data),
        "sha256": raw,
        "sha256_prefix16": raw[:16],
        "members_sha256": members_sha,
        "members": members,
        "anomalies": [],
    }


def array_receipt(path: str | os.PathLike) -> dict[str, Any]:
    """Compute a .npy or .npz receipt from a file path (suffix dispatch)."""
    file_path = Path(path)
    data = file_path.read_bytes()
    suffix = file_path.suffix.lower()
    if suffix == ".npy":
        return array_receipt_from_bytes(data, name=file_path.name)
    if suffix == ".npz":
        return npz_receipt_from_bytes(data, name=file_path.name)
    raise ArrayFormatError(f"unsupported array suffix {suffix!r}; use .npy or .npz")


# ---------------------------------------------------------------------------
# Manifest claim comparison
# ---------------------------------------------------------------------------

_WITNESS_CLAIM_FIELDS = (
    "raw_sha256",
    "canonical_json_sha256",
    "payload_sha256",
    "size_bytes",
    "witness_id",
    "kind",
    "d",
    "claimed_M",
    "actual_M",
)

_ARRAY_CLAIM_FIELDS = (
    "sha256",
    "raw_sha256",  # accepted alias of sha256 for the raw file hash
    "content_sha256",
    "members_sha256",
    "size_bytes",
    "shape",
    "dtype",
    "dtype_name",
    "dtype_descr",
    "fortran_order",
)

_ARRAY_REQUIRED_CLAIMS = ("sha256", "shape", "dtype")


def _lookup_claim(entry: dict[str, Any], field: str) -> tuple[bool, Any]:
    if field in entry:
        return True, entry[field]
    hashes = entry.get("hashes")
    if isinstance(hashes, dict) and field in hashes:
        return True, hashes[field]
    return False, None


def _compare_receipt_claims(
    receipt: dict[str, Any],
    claims: dict[str, Any],
    *,
    field_map: dict[str, str],
    required: tuple[str, ...],
) -> dict[str, Any]:
    checks: list[dict[str, Any]] = []
    missing: list[str] = []
    mismatches: list[dict[str, Any]] = []
    for claim_field, receipt_field in field_map.items():
        present, claimed = _lookup_claim(claims, claim_field)
        if not present:
            continue
        actual = receipt.get(receipt_field)
        ok = claimed == actual
        check = {
            "field": claim_field,
            "receipt_field": receipt_field,
            "claimed": claimed,
            "computed": actual,
            "ok": ok,
        }
        checks.append(check)
        if not ok:
            mismatches.append(
                {"field": claim_field, "claimed": claimed, "computed": actual}
            )
    for required_field in required:
        if required_field == "sha256":
            if not any(
                _lookup_claim(claims, alias)[0] for alias in ("sha256", "raw_sha256")
            ):
                missing.append("sha256")
        elif not _lookup_claim(claims, required_field)[0]:
            missing.append(required_field)
    status = "match"
    if mismatches:
        status = "mismatch"
    elif missing:
        status = "incomplete"
    return {
        "status": status,
        "checks": checks,
        "missing_claims": missing,
        "mismatches": mismatches,
    }


def verify_witness_entry(
    manifest_dir: str | os.PathLike, entry: dict[str, Any]
) -> dict[str, Any]:
    """Verify a manifest witness entry against the file on disk.

    ``entry`` must contain ``path`` (relative to ``manifest_dir``) and should
    contain at least ``raw_sha256``; optional claims: canonical_json_sha256,
    payload_sha256, size_bytes, witness_id, kind, d, claimed_M, actual_M.
    Hashes may be nested under ``entry['hashes']``.
    """
    report: dict[str, Any] = {
        "schema": SCHEMA_VERSION,
        "kind": "witness_entry",
        "entry_name": entry.get("name") if isinstance(entry, dict) else None,
        "path": entry.get("path") if isinstance(entry, dict) else None,
        "status": "error",
        "error": None,
        "computed": None,
        "checks": [],
        "missing_claims": [],
        "mismatches": [],
    }
    if not isinstance(entry, dict):
        report["error"] = "manifest entry must be an object"
        return report
    try:
        resolved = resolve_artifact_path(manifest_dir, entry.get("path"))
    except PathSafetyError as exc:
        report["status"] = "rejected"
        report["error"] = str(exc)
        return report
    except OSError as exc:
        report["error"] = f"{type(exc).__name__}: {exc}"
        return report
    try:
        receipt = witness_receipt(resolved["resolved_path"])
    except Exception as exc:  # noqa: BLE001 - report, never crash the verifier
        report["error"] = f"{type(exc).__name__}: {exc}"
        return report
    report["computed"] = receipt
    report["path_resolution"] = {
        "requested": resolved["requested"],
        "resolved_relative": resolved["resolved_relative"],
        "symlink_in_requested_path": resolved["symlink_in_requested_path"],
    }
    # Flatten receipt fields compared by witness claims.
    flat_receipt: dict[str, Any] = {
        "raw_sha256": receipt["hashes"]["raw_sha256"],
        "canonical_json_sha256": receipt["hashes"]["canonical_json_sha256"],
        "payload_sha256": receipt["hashes"]["payload_sha256"],
        "size_bytes": receipt["size_bytes"],
        "witness_id": receipt["witness"]["witness_id"],
        "kind": receipt["witness"]["kind"],
        "d": receipt["witness"]["d"],
        "claimed_M": receipt["witness"]["claimed_M"],
        "actual_M": receipt["witness"]["actual_M"],
    }
    claims = dict(entry)
    if isinstance(entry.get("hashes"), dict):
        for key, value in entry["hashes"].items():
            claims.setdefault(key, value)
    comparison = _compare_receipt_claims(
        flat_receipt,
        claims,
        field_map={field: field for field in _WITNESS_CLAIM_FIELDS},
        required=("raw_sha256",),
    )
    if receipt["status"] != "ok":
        # The file is structurally invalid even if raw hash claims match.
        comparison["status"] = "invalid_witness"
        comparison["format_errors"] = receipt["format_errors"]
    report.update(comparison)
    return report


def _compare_members(
    computed_members: list[dict[str, Any]], claimed_members: Any
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    checks: list[dict[str, Any]] = []
    mismatches: list[dict[str, Any]] = []
    missing: list[dict[str, Any]] = []
    if not isinstance(claimed_members, list):
        mismatches.append(
            {
                "field": "members",
                "claimed": claimed_members,
                "computed": "list of member receipts",
            }
        )
        return checks, mismatches, missing
    computed_map = {m["name"]: m for m in computed_members}
    claimed_names: list[str] = []
    for index, claimed in enumerate(claimed_members):
        if not isinstance(claimed, dict) or not isinstance(claimed.get("name"), str):
            mismatches.append(
                {
                    "field": f"members[{index}]",
                    "claimed": claimed,
                    "computed": "object with string 'name'",
                }
            )
            continue
        name = claimed["name"]
        claimed_names.append(name)
        if name not in computed_map:
            mismatches.append(
                {
                    "field": f"members[{name}]",
                    "claimed": "present in manifest",
                    "computed": "absent from .npz",
                }
            )
            continue
        actual_member = computed_map[name]
        for field in (
            "sha256",
            "content_sha256",
            "size_bytes",
            "shape",
            "dtype",
            "dtype_name",
            "dtype_descr",
            "fortran_order",
        ):
            if field not in claimed:
                continue
            ok = claimed[field] == actual_member.get(field)
            check = {
                "field": f"members[{name}].{field}",
                "claimed": claimed[field],
                "computed": actual_member.get(field),
                "ok": ok,
            }
            checks.append(check)
            if not ok:
                mismatches.append(
                    {
                        "field": f"members[{name}].{field}",
                        "claimed": claimed[field],
                        "computed": actual_member.get(field),
                    }
                )
    for name in sorted(set(computed_map) - set(claimed_names)):
        missing.append(
            {
                "field": f"members[{name}]",
                "claimed": None,
                "computed": "member present in .npz but not claimed",
            }
        )
    return checks, mismatches, missing


def verify_array_entry(
    manifest_dir: str | os.PathLike, entry: dict[str, Any]
) -> dict[str, Any]:
    """Verify a manifest array entry against the stored .npy/.npz file.

    The file is read once; raw SHA-256, size, shape/dtype, and content hash are
    computed from the same byte buffer.  Required claims: sha256 (or
    raw_sha256 alias), shape, dtype (``dtype.str`` form such as ``"<f8"``).
    Optional claims: content_sha256, members_sha256, size_bytes, dtype_name,
    dtype_descr, fortran_order, and ``members`` for .npz archives.
    """
    report: dict[str, Any] = {
        "schema": SCHEMA_VERSION,
        "kind": "array_entry",
        "entry_name": entry.get("name") if isinstance(entry, dict) else None,
        "path": entry.get("path") if isinstance(entry, dict) else None,
        "status": "error",
        "error": None,
        "computed": None,
        "checks": [],
        "missing_claims": [],
        "mismatches": [],
    }
    if not isinstance(entry, dict):
        report["error"] = "manifest entry must be an object"
        return report
    try:
        resolved = resolve_artifact_path(manifest_dir, entry.get("path"))
    except PathSafetyError as exc:
        report["status"] = "rejected"
        report["error"] = str(exc)
        return report
    except OSError as exc:
        report["error"] = f"{type(exc).__name__}: {exc}"
        return report
    target: Path = resolved["resolved_path"]
    suffix = target.suffix.lower()
    if suffix not in (".npy", ".npz"):
        report["status"] = "error"
        report["error"] = f"unsupported array suffix {suffix!r}; use .npy or .npz"
        return report
    try:
        data = target.read_bytes()  # single read; hash and decode same buffer
        if suffix == ".npy":
            receipt = array_receipt_from_bytes(data, name=target.name)
        else:
            receipt = npz_receipt_from_bytes(data, name=target.name)
    except Exception as exc:  # noqa: BLE001 - report, never crash the verifier
        report["error"] = f"{type(exc).__name__}: {exc}"
        return report
    report["computed"] = receipt
    report["path_resolution"] = {
        "requested": resolved["requested"],
        "resolved_relative": resolved["resolved_relative"],
        "symlink_in_requested_path": resolved["symlink_in_requested_path"],
    }
    claims = dict(entry)
    if isinstance(entry.get("hashes"), dict):
        for key, value in entry["hashes"].items():
            claims.setdefault(key, value)
    # Detect conflicting alias claims for the raw hash.
    alias_mismatches: list[dict[str, Any]] = []
    if "sha256" in claims and "raw_sha256" in claims and claims["sha256"] != claims["raw_sha256"]:
        alias_mismatches.append(
            {
                "field": "sha256/raw_sha256",
                "claimed": {"sha256": claims["sha256"], "raw_sha256": claims["raw_sha256"]},
                "computed": receipt["sha256"],
            }
        )
    field_map = {
        field: ("sha256" if field == "raw_sha256" else field)
        for field in _ARRAY_CLAIM_FIELDS
    }
    # .npy: raw hash + shape + dtype are required.  .npz: raw archive hash +
    # layout-independent members_sha256 are required; per-member shape/dtype
    # are checked through the optional ``members`` claim list.
    required_claims = (
        _ARRAY_REQUIRED_CLAIMS if receipt["kind"] == "npy" else ("sha256", "members_sha256")
    )
    comparison = _compare_receipt_claims(
        receipt,
        claims,
        field_map=field_map,
        required=required_claims,
    )
    if alias_mismatches:
        comparison["mismatches"] = alias_mismatches + comparison["mismatches"]
        comparison["status"] = "mismatch"
    # Verify raw alias too, if present, so both spellings must equal computed.
    if "raw_sha256" in claims and claims["raw_sha256"] != receipt["sha256"]:
        if not any(m["field"] == "raw_sha256" for m in comparison["mismatches"]):
            comparison["mismatches"].append(
                {
                    "field": "raw_sha256",
                    "claimed": claims["raw_sha256"],
                    "computed": receipt["sha256"],
                }
            )
        comparison["status"] = "mismatch"
    extra_checks: list[dict[str, Any]] = []
    extra_mismatches: list[dict[str, Any]] = []
    extra_missing: list[dict[str, Any]] = []
    if "members" in claims:
        if receipt["kind"] != "npz":
            extra_mismatches.append(
                {
                    "field": "members",
                    "claimed": "member list",
                    "computed": f"not applicable to {receipt['kind']}",
                }
            )
        else:
            member_checks, member_mismatches, member_missing = _compare_members(
                receipt["members"], claims["members"]
            )
            extra_checks.extend(member_checks)
            extra_mismatches.extend(member_mismatches)
            extra_missing.extend(member_missing)
    anomalies = list(receipt.get("anomalies", []))
    report["anomalies"] = anomalies
    report["checks"] = comparison["checks"] + extra_checks
    report["mismatches"] = comparison["mismatches"] + extra_mismatches
    if anomalies:
        report["mismatches"].append(
            {"field": "anomalies", "claimed": "none", "computed": anomalies}
        )
    report["missing_claims"] = comparison["missing_claims"]
    report["unclaimed_members"] = extra_missing
    status = comparison["status"]
    if extra_mismatches or anomalies:
        status = "mismatch"
    elif extra_missing and status == "match":
        status = "incomplete"
    report["status"] = status
    return report


def verify_witness_entries(
    manifest_dir: str | os.PathLike, entries: list[dict[str, Any]]
) -> dict[str, Any]:
    """Verify a list of witness entries; overall pass only if every entry matches."""
    reports = [verify_witness_entry(manifest_dir, entry) for entry in entries]
    counts = {
        status: sum(1 for r in reports if r["status"] == status)
        for status in ("match", "mismatch", "incomplete", "invalid_witness", "rejected", "error")
    }
    overall = "pass" if reports and counts["match"] == len(reports) else ("empty" if not reports else "fail")
    return {"schema": SCHEMA_VERSION, "overall": overall, "counts": counts, "entries": reports}


def verify_array_entries(
    manifest_dir: str | os.PathLike, entries: list[dict[str, Any]]
) -> dict[str, Any]:
    """Verify a list of array entries; overall pass only if every entry matches."""
    reports = [verify_array_entry(manifest_dir, entry) for entry in entries]
    counts = {
        status: sum(1 for r in reports if r["status"] == status)
        for status in ("match", "mismatch", "incomplete", "rejected", "error")
    }
    overall = "pass" if reports and counts["match"] == len(reports) else ("empty" if not reports else "fail")
    return {"schema": SCHEMA_VERSION, "overall": overall, "counts": counts, "entries": reports}


# ---------------------------------------------------------------------------
# CLI: print receipts for ad-hoc inspection
# ---------------------------------------------------------------------------

def _print_json(obj: Any) -> None:
    print(json.dumps(obj, indent=2, ensure_ascii=False, sort_keys=True))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="command", required=True)
    p_witness = sub.add_parser("witness", help="print provenance receipt for a witness JSON file")
    p_witness.add_argument("path")
    p_array = sub.add_parser("array", help="print provenance receipt for a .npy/.npz file")
    p_array.add_argument("path")
    args = parser.parse_args(argv)
    if args.command == "witness":
        _print_json(witness_receipt(args.path))
        return 0
    if args.command == "array":
        _print_json(array_receipt(args.path))
        return 0
    parser.error("unknown command")
    return 2


if __name__ == "__main__":
    sys.exit(main())
