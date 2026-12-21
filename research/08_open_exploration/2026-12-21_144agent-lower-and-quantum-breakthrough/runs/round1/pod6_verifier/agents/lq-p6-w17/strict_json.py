"""Strict, stdlib-only JSON + schema hygiene helpers for verifier inputs.

Task w17 (Pod 6, 2026-12-21 lower-bound / quantum campaign).

Design goals
------------
* No third-party dependencies (no ``jsonschema``, no numpy, no solver imports).
* Reject ambiguous or non-standard JSON instead of silently accepting it:

  - invalid UTF-8 bytes (including truncated/overlong sequences, CESU-8
    surrogates, and a leading UTF-8 BOM);
  - duplicate object keys (RFC 8259 says names SHOULD be unique; silently
    keeping the last value is a verifier hazard);
  - the non-standard ``NaN`` / ``Infinity`` / ``-Infinity`` tokens;
  - finite-looking literals that overflow float64 to ``inf`` (e.g. ``1e400``);
  - unpaired UTF-16 surrogates produced by JSON escapes such as ``"\\ud800"``;
  - optionally all floating-point literals (``reject_floats=True``), which is
    the right mode for exact rational witness files.

* Exact rational coordinate parsing: only JSON integers and canonical
  ``"p"`` / ``"p/q"`` strings are accepted.  Python allows ``bool`` where an
  ``int`` is expected and ``Fraction("1.5")`` silently accepts decimals, so
  both traps are closed here.

* A small declarative schema validator (no ``jsonschema``) with JSON-path
  error locations and aggregation of all errors.  Schema validation checks
  *structure* only; mathematical predicates (distinctness, zero conflicts,
  cyclic L_inf >= 1, claimed bound improvement) remain the verifier's job.

* Deterministic canonical JSON output (sorted object keys, compact separators,
  UTF-8, strict strings, finite numbers only) and SHA-256 helpers.

Security notes
--------------
``read_file_bytes_strict`` / ``load_path_strict`` / ``sha256_file`` offer
optional path hardening: containment under a caller-supplied root directory,
rejection of symlink targets by default, ``O_NOFOLLOW`` opens, and a
regular-file-only policy.  There is no default byte-size limit.  See README.md
for the threat model and residual TOCTOU caveats.

This module performs no I/O at import time and writes nothing on import.
"""

from __future__ import annotations

import errno
import hashlib
import json
import math
import os
import re
import stat
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Any, Callable, Iterable, Mapping

__all__ = [
    # errors
    "StrictJSONError",
    "InvalidUTF8Error",
    "DuplicateKeyError",
    "NonFiniteNumberError",
    "FloatNotAllowedError",
    "InvalidStringError",
    "JSONSyntaxError",
    "InvalidRationalError",
    "UnsafePathError",
    "SchemaIssue",
    "SchemaValidationError",
    # strict decoding / encoding
    "decode_strict_utf8",
    "loads_strict",
    "assert_finite_numbers",
    "read_file_bytes_strict",
    "load_path_strict",
    # canonical output / hashing
    "canonical_json_dumps",
    "canonical_json_bytes",
    "write_canonical_json",
    "sha256_bytes",
    "canonical_sha256",
    "sha256_file",
    # schema helper
    "Schema",
    "AnySchema",
    "NoneSchema",
    "BoolSchema",
    "IntSchema",
    "FloatSchema",
    "NumberSchema",
    "StrSchema",
    "ConstSchema",
    "EnumSchema",
    "ListSchema",
    "ObjectSchema",
    "PredicateSchema",
    "ANY",
    "NULL",
    "collect_issues",
    "validate_value",
    # exact rationals / witness formats
    "MAX_D",
    "DISCRETE_SIDE",
    "TORUS_PERIOD",
    "DISCRETE_KIND",
    "TORUS_KIND",
    "parse_rational",
    "validate_discrete_witness",
    "validate_torus_witness",
    "validate_witness",
    "load_witness_file",
]


# ---------------------------------------------------------------------------
# Error hierarchy
# ---------------------------------------------------------------------------


class StrictJSONError(ValueError):
    """Base class for strict JSON / rational-input rejections.

    ``code`` is a stable machine-readable identifier; ``str(exc)`` is a human
    message.  ``detail`` may carry extra structured data (never required).
    """

    code = "STRICT_JSON_ERROR"

    def __init__(
        self,
        message: str,
        *,
        code: str | None = None,
        detail: Mapping[str, Any] | None = None,
    ) -> None:
        self.code = code or type(self).code
        self.detail = dict(detail) if detail is not None else {}
        super().__init__(message)


class InvalidUTF8Error(StrictJSONError):
    """Input is not strict UTF-8 (or is a string with unpaired surrogates)."""

    code = "INVALID_UTF8"


class DuplicateKeyError(StrictJSONError):
    """A JSON object repeats a key (after escape decoding)."""

    code = "DUPLICATE_KEY"

    def __init__(self, message: str, *, key: str | None = None) -> None:
        self.key = key
        super().__init__(message, detail={"key": key} if key is not None else None)


class NonFiniteNumberError(StrictJSONError):
    """NaN/Infinity token, float64 overflow to inf, or a non-finite float."""

    code = "NONFINITE_NUMBER"


class FloatNotAllowedError(StrictJSONError):
    """A floating-point literal/value was found in an exact-only context."""

    code = "FLOAT_NOT_ALLOWED"


class InvalidStringError(StrictJSONError):
    """A JSON string contains an unpaired UTF-16 surrogate (e.g. ``\\ud800``)."""

    code = "INVALID_UNICODE"


class JSONSyntaxError(StrictJSONError):
    """The text is not syntactically valid RFC 8259 JSON."""

    code = "INVALID_JSON"

    def __init__(self, message: str, *, line: int | None = None, column: int | None = None) -> None:
        self.line = line
        self.column = column
        detail: dict[str, Any] = {}
        if line is not None:
            detail["line"] = line
        if column is not None:
            detail["column"] = column
        super().__init__(message, detail=detail)


class InvalidRationalError(StrictJSONError):
    """Value is not an accepted exact rational integer / ``p`` / ``p/q`` form."""

    code = "INVALID_RATIONAL"


class UnsafePathError(OSError):
    """Path failed the caller-requested containment / symlink / file-type policy."""


@dataclass(frozen=True)
class SchemaIssue:
    """One schema validation failure at a JSONPath-like location."""

    path: str
    message: str

    def __str__(self) -> str:  # pragma: no cover - trivial
        return f"{self.path}: {self.message}"


class SchemaValidationError(ValueError):
    """One or more schema validation failures; ``issues`` is never empty."""

    code = "SCHEMA_INVALID"

    def __init__(self, issues: Iterable[SchemaIssue]) -> None:
        self.issues: tuple[SchemaIssue, ...] = tuple(issues)
        if not self.issues:
            raise ValueError("SchemaValidationError requires at least one issue")
        rendered = "; ".join(str(issue) for issue in self.issues)
        super().__init__(f"schema validation failed: {rendered}")


# ---------------------------------------------------------------------------
# Type naming helpers (used in messages and schema checks)
# ---------------------------------------------------------------------------


def _json_type(value: Any) -> str:
    """Human name for a Python value in JSON terms (exact builtin types)."""
    t = type(value)
    if value is None:
        return "null"
    if t is bool:
        return "boolean"
    if t is int:
        return "integer"
    if t is float:
        return "float"
    if t is str:
        return "string"
    if t is list:
        return "array"
    if t is tuple:
        return "tuple"
    if t is dict:
        return "object"
    return f"{t.__name__} instance"


# ---------------------------------------------------------------------------
# Strict UTF-8 decoding
# ---------------------------------------------------------------------------


_UTF8_BOM = b"\xef\xbb\xbf"


def decode_strict_utf8(data: bytes | bytearray | memoryview | str) -> str:
    """Decode strict UTF-8, rejecting a BOM, invalid bytes and lone surrogates.

    ``str`` input is first encoded to UTF-8 strictly, so unpaired surrogates
    hidden in a Python string are rejected too.  No ``errors="replace"`` or
    ``utf-8-sig`` fallback is ever used.
    """
    if isinstance(data, str):
        try:
            raw = data.encode("utf-8", "strict")
        except UnicodeEncodeError as exc:
            raise InvalidUTF8Error(
                "input string contains an unpaired surrogate and is not valid Unicode: "
                f"{exc.reason} at index {exc.start}"
            ) from exc
    elif isinstance(data, (bytes, bytearray, memoryview)):
        raw = bytes(data)
    else:
        raise TypeError(f"strict JSON input must be bytes-like or str, got {_json_type(data)}")

    if raw.startswith(_UTF8_BOM):
        raise InvalidUTF8Error(
            "leading UTF-8 BOM is not permitted; RFC 8259 JSON must not start with U+FEFF",
            code="UTF8_BOM",
        )
    try:
        return raw.decode("utf-8", "strict")
    except UnicodeDecodeError as exc:
        raise InvalidUTF8Error(
            f"invalid UTF-8 at byte {exc.start}: {exc.reason}",
            detail={"start": exc.start, "end": exc.end, "reason": exc.reason},
        ) from exc


# ---------------------------------------------------------------------------
# Strict JSON loader
# ---------------------------------------------------------------------------


class _DecoderHooks:
    def __init__(
        self,
        *,
        reject_duplicate_keys: bool,
        reject_nonfinite: bool,
        reject_floats: bool,
    ) -> None:
        self.reject_duplicate_keys = reject_duplicate_keys
        self.reject_nonfinite = reject_nonfinite
        self.reject_floats = reject_floats

    def object_pairs_hook(self, pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        if not self.reject_duplicate_keys:
            return dict(pairs)
        result: dict[str, Any] = {}
        for key, value in pairs:
            if key in result:
                raise DuplicateKeyError(
                    f"duplicate object key {key!r} is not allowed", key=key
                )
            result[key] = value
        return result

    def parse_float(self, token: str) -> float:
        if self.reject_nonfinite:
            value = float(token)
            if not math.isfinite(value):
                raise NonFiniteNumberError(
                    f"JSON number {token!r} is not finite as a float64 (overflow to {value!r})",
                    detail={"token": token},
                )
            if self.reject_floats:
                raise FloatNotAllowedError(
                    f"floating-point literal {token!r} is not allowed in exact-only JSON"
                )
            return value
        if self.reject_floats:
            raise FloatNotAllowedError(
                f"floating-point literal {token!r} is not allowed in exact-only JSON"
            )
        return float(token)

    def parse_constant(self, token: str) -> float:
        if self.reject_nonfinite:
            raise NonFiniteNumberError(
                f"non-finite JSON constant {token!r} is not allowed "
                "(RFC 8259 JSON has no NaN/Infinity tokens)"
            )
        constants = {"NaN": math.nan, "Infinity": math.inf, "-Infinity": -math.inf}
        return constants[token]


def _check_loaded_strings(obj: Any) -> None:
    """Reject unpaired surrogates anywhere in strings or object keys."""
    stack: list[Any] = [obj]
    while stack:
        value = stack.pop()
        t = type(value)
        if t is str:
            try:
                value.encode("utf-8", "strict")
            except UnicodeEncodeError as exc:
                raise InvalidStringError(
                    "JSON string contains an unpaired UTF-16 surrogate and cannot be "
                    f"encoded as UTF-8: {exc.reason}"
                ) from exc
        elif t is list:
            stack.extend(value)
        elif t is dict:
            for key, item in value.items():
                stack.append(key)
                stack.append(item)


def assert_finite_numbers(value: Any) -> None:
    """Walk parsed JSON-like data and reject any non-finite float.

    The strict loader already rejects non-finite numbers at parse time; this
    helper is defense in depth for Python data assembled elsewhere, and it is
    the explicit non-finite gate for rational witnesses built in memory.
    """
    stack: list[Any] = [value]
    while stack:
        item = stack.pop()
        t = type(item)
        if t is float:
            if not math.isfinite(item):
                raise NonFiniteNumberError(
                    f"non-finite float value {item!r} is not allowed", detail={"value": repr(item)}
                )
        elif t is list:
            stack.extend(item)
        elif t is dict:
            stack.extend(item.values())


def loads_strict(
    data: bytes | bytearray | memoryview | str,
    *,
    reject_duplicate_keys: bool = True,
    reject_nonfinite: bool = True,
    reject_floats: bool = False,
    reject_unpaired_surrogates: bool = True,
) -> Any:
    """Parse strict RFC 8259 JSON from UTF-8 bytes or a string.

    Parameters
    ----------
    data:
        UTF-8 bytes (recommended) or ``str``.  ``str`` input is validated by a
        strict UTF-8 round trip, so lone surrogates are rejected.
    reject_duplicate_keys:
        Default ``True``: any object repeating a key (after escape decoding)
        is rejected with :class:`DuplicateKeyError`.
    reject_nonfinite:
        Default ``True``: ``NaN`` / ``Infinity`` / ``-Infinity`` tokens and
        float literals that overflow to infinity are rejected.  Must remain
        true for verifier inputs; exposed only for tests/interoperability.
    reject_floats:
        Default ``False``.  Set ``True`` for exact rational witness files so
        every float literal is rejected at parse time.  The witness validators
        also reject floats structurally.
    reject_unpaired_surrogates:
        Default ``True``: strings/keys that decode to unpaired surrogates
        (possible via ``"\\ud800"`` escapes) are rejected as invalid Unicode.
    """
    text = decode_strict_utf8(data)
    hooks = _DecoderHooks(
        reject_duplicate_keys=reject_duplicate_keys,
        reject_nonfinite=reject_nonfinite,
        reject_floats=reject_floats,
    )
    try:
        obj = json.loads(
            text,
            object_pairs_hook=hooks.object_pairs_hook,
            parse_float=hooks.parse_float,
            parse_constant=hooks.parse_constant,
        )
    except StrictJSONError:
        # Our hooks (and nothing else in json) raise these; keep the code.
        raise
    except json.JSONDecodeError as exc:
        raise JSONSyntaxError(
            f"invalid JSON at line {exc.lineno} column {exc.colno}: {exc.msg}",
            line=exc.lineno,
            column=exc.colno,
        ) from exc
    except RecursionError as exc:
        raise StrictJSONError(
            "JSON nesting exceeds Python's recursion capacity",
            code="NESTING_TOO_DEEP",
        ) from exc
    except ValueError as exc:
        # e.g. Python's int-conversion digit limit (sys.get_int_max_str_digits).
        raise StrictJSONError(
            f"JSON number literal rejected by Python: {exc}", code="NUMBER_LITERAL_REJECTED"
        ) from exc

    if reject_nonfinite:
        assert_finite_numbers(obj)
    if reject_unpaired_surrogates:
        _check_loaded_strings(obj)
    return obj


# ---------------------------------------------------------------------------
# Path-hardened file reading
# ---------------------------------------------------------------------------


def _open_regular_fd(
    path: str | os.PathLike[str],
    *,
    root: str | os.PathLike[str] | None = None,
    allow_symlinks: bool = False,
) -> int:
    """Open ``path`` as a regular file after containment/symlink checks.

    * A symlink in the final path component is rejected unless
      ``allow_symlinks=True``.
    * If ``root`` is given, the fully resolved target must stay inside the
      fully resolved root directory (this blocks ``..`` traversal and symlink
      escapes).
    * The opened descriptor must refer to a regular file (no directories,
      FIFOs, sockets or devices).
    * ``O_NOFOLLOW`` is used on the open to close the lstat/open race for the
      final component.  See README.md for the residual parent-directory TOCTOU
      caveat under a hostile concurrent filesystem.
    """
    p = Path(path)
    try:
        lst = os.lstat(p)
    except FileNotFoundError:
        raise
    if stat.S_ISLNK(lst.st_mode) and not allow_symlinks:
        raise UnsafePathError(
            errno.ELOOP, f"refusing symlink input (allow_symlinks=False): {p}"
        )
    if not stat.S_ISLNK(lst.st_mode) and not stat.S_ISREG(lst.st_mode):
        raise UnsafePathError(
            errno.EINVAL, f"input is not a regular file (mode={oct(lst.st_mode)}): {p}"
        )

    root_resolved: Path | None = None
    if root is not None:
        root_resolved = Path(root).resolve(strict=True)
        if not root_resolved.is_dir():
            raise UnsafePathError(
                errno.ENOTDIR, f"allowed root is not a directory: {root_resolved}"
            )
    try:
        resolved = p.resolve(strict=True)
    except RuntimeError as exc:  # symlink loop
        raise UnsafePathError(errno.ELOOP, f"cannot resolve path: {p}") from exc
    if root_resolved is not None and not resolved.is_relative_to(root_resolved):
        raise UnsafePathError(
            errno.EACCES,
            f"path {p} resolves to {resolved}, outside allowed root {root_resolved}",
        )

    open_target = resolved if allow_symlinks else p
    flags = os.O_RDONLY
    if hasattr(os, "O_NOFOLLOW"):
        flags |= os.O_NOFOLLOW
    if hasattr(os, "O_CLOEXEC"):
        flags |= os.O_CLOEXEC
    # O_NONBLOCK has no effect on regular files, but prevents a FIFO from
    # blocking the open before fstat() can reject it as a non-regular file.
    if hasattr(os, "O_NONBLOCK"):
        flags |= os.O_NONBLOCK
    try:
        fd = os.open(open_target, flags)
    except OSError as exc:
        if exc.errno == errno.ELOOP:
            raise UnsafePathError(
                errno.ELOOP, f"refusing symlink input (allow_symlinks=False): {p}"
            ) from exc
        raise

    try:
        st = os.fstat(fd)
        if not stat.S_ISREG(st.st_mode):
            raise UnsafePathError(
                errno.EINVAL, f"input is not a regular file (mode={oct(st.st_mode)}): {p}"
            )
    except BaseException:
        os.close(fd)
        raise
    return fd


def read_file_bytes_strict(
    path: str | os.PathLike[str],
    *,
    root: str | os.PathLike[str] | None = None,
    allow_symlinks: bool = False,
    max_bytes: int | None = None,
) -> bytes:
    """Read a regular file's bytes with optional containment/symlink checks.

    ``max_bytes`` is ``None`` by default: there is NO arbitrary size cap.
    A caller may pass an explicit non-negative limit derived from its own
    policy; ``INPUT_TOO_LARGE`` is then raised before reading past it.
    """
    if max_bytes is not None:
        if type(max_bytes) is not int or max_bytes < 0:
            raise ValueError("max_bytes must be None or a non-negative int")
    fd = _open_regular_fd(path, root=root, allow_symlinks=allow_symlinks)
    try:
        st = os.fstat(fd)
        if max_bytes is not None and st.st_size > max_bytes:
            raise StrictJSONError(
                f"input size {st.st_size} bytes exceeds caller max_bytes={max_bytes}",
                code="INPUT_TOO_LARGE",
                detail={"size": st.st_size, "max_bytes": max_bytes},
            )
        with os.fdopen(fd, "rb") as fh:
            fd = -1  # ownership transferred to file object
            if max_bytes is None:
                return fh.read()
            data = fh.read(max_bytes + 1)
            if len(data) > max_bytes:
                raise StrictJSONError(
                    f"input grew beyond caller max_bytes={max_bytes} while reading",
                    code="INPUT_TOO_LARGE",
                    detail={"max_bytes": max_bytes},
                )
            return data
    finally:
        if fd >= 0:
            os.close(fd)


def load_path_strict(
    path: str | os.PathLike[str],
    *,
    root: str | os.PathLike[str] | None = None,
    allow_symlinks: bool = False,
    max_bytes: int | None = None,
    reject_duplicate_keys: bool = True,
    reject_nonfinite: bool = True,
    reject_floats: bool = False,
    reject_unpaired_surrogates: bool = True,
) -> Any:
    """Read a file with safety checks and parse it with :func:`loads_strict`."""
    data = read_file_bytes_strict(
        path, root=root, allow_symlinks=allow_symlinks, max_bytes=max_bytes
    )
    return loads_strict(
        data,
        reject_duplicate_keys=reject_duplicate_keys,
        reject_nonfinite=reject_nonfinite,
        reject_floats=reject_floats,
        reject_unpaired_surrogates=reject_unpaired_surrogates,
    )


# ---------------------------------------------------------------------------
# Canonical JSON serialization + hashing
# ---------------------------------------------------------------------------


def _check_scalar_string(value: str, what: str = "string") -> None:
    try:
        value.encode("utf-8", "strict")
    except UnicodeEncodeError as exc:
        raise InvalidStringError(
            f"{what} contains an unpaired surrogate and cannot be encoded as UTF-8"
        ) from exc


def _check_canonical_value(root: Any) -> None:
    """Validate that ``root`` is strict-JSON-serializable (iterative, cycle-safe)."""
    stack: list[tuple[Any, bool]] = [(root, False)]
    active: set[int] = set()
    while stack:
        value, leaving = stack.pop()
        if leaving:
            active.discard(id(value))
            continue
        t = type(value)
        if value is None or t is bool or t is int:
            continue
        if t is float:
            if not math.isfinite(value):
                raise NonFiniteNumberError(
                    f"non-finite float value {value!r} cannot be serialized to canonical JSON"
                )
            continue
        if t is str:
            _check_scalar_string(value)
            continue
        if t is list or t is tuple:
            if id(value) in active:
                raise StrictJSONError(
                    "circular reference in container; cannot serialize", code="CIRCULAR_REFERENCE"
                )
            active.add(id(value))
            stack.append((value, True))
            for item in reversed(value):
                stack.append((item, False))
            continue
        if t is dict:
            if id(value) in active:
                raise StrictJSONError(
                    "circular reference in container; cannot serialize", code="CIRCULAR_REFERENCE"
                )
            active.add(id(value))
            stack.append((value, True))
            for key, item in reversed(list(value.items())):
                if type(key) is not str:
                    raise StrictJSONError(
                        "canonical JSON object keys must be exact str, got "
                        f"{_json_type(key)} ({key!r})",
                        code="NON_STRING_KEY",
                    )
                _check_scalar_string(key, what="object key")
                stack.append((item, False))
            continue
        raise StrictJSONError(
            f"object of type {t.__name__} is not JSON-serializable", code="NON_SERIALIZABLE"
        )


def canonical_json_dumps(obj: Any, *, ensure_ascii: bool = False) -> str:
    """Return deterministic compact JSON for ``obj``.

    Canonical form defined here:
      * object keys sorted by Python Unicode code-point order (identical to
        RFC 8785 UTF-16 code-unit order for ASCII keys);
      * separators ``","`` and ``":"`` with no insignificant whitespace;
      * ``ensure_ascii=False`` by default, so UTF-8 output is emitted directly;
      * only exact builtin JSON types (``None, bool, int, float, str, list,
        tuple, dict``); non-finite floats, non-string keys, lone surrogates
        and unsupported objects raise :class:`StrictJSONError`;
      * finite floats use Python's shortest round-trip ``repr``.

    This is a deterministic repository canonical form, not a claim to be
    byte-identical to RFC 8785 / JCS for every floating-point value
    (exponent formatting can differ).  Integers are emitted exactly.
    """
    _check_canonical_value(obj)
    try:
        return json.dumps(
            obj,
            ensure_ascii=ensure_ascii,
            sort_keys=True,
            separators=(",", ":"),
            allow_nan=False,
        )
    except (TypeError, ValueError) as exc:
        if isinstance(exc, StrictJSONError):
            raise
        raise StrictJSONError(
            f"canonical JSON serialization failed: {exc}", code="SERIALIZATION_ERROR"
        ) from exc
    except RecursionError as exc:
        raise StrictJSONError(
            "object nesting exceeds Python's recursion capacity", code="NESTING_TOO_DEEP"
        ) from exc


def canonical_json_bytes(obj: Any, *, ensure_ascii: bool = False) -> bytes:
    """Strict UTF-8 bytes of :func:`canonical_json_dumps` (no trailing newline)."""
    return canonical_json_dumps(obj, ensure_ascii=ensure_ascii).encode("utf-8")


def write_canonical_json(
    path: str | os.PathLike[str], obj: Any, *, ensure_ascii: bool = False
) -> bytes:
    """Atomically write canonical JSON bytes to ``path`` and return the bytes.

    Writes a temporary file in the same directory and ``os.replace``s it, so a
    reader never sees a half-written receipt.  The temporary file is removed on
    failure.
    """
    data = canonical_json_bytes(obj, ensure_ascii=ensure_ascii)
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp = target.with_name(f".{target.name}.{os.getpid()}.tmp")
    try:
        with open(tmp, "wb") as fh:
            fh.write(data)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, target)
    except BaseException:
        try:
            tmp.unlink()
        except FileNotFoundError:
            pass
        raise
    return data


def sha256_bytes(data: bytes | bytearray | memoryview) -> str:
    """Lowercase hex SHA-256 of raw bytes."""
    return hashlib.sha256(bytes(data)).hexdigest()


def canonical_sha256(obj: Any, *, ensure_ascii: bool = False) -> str:
    """SHA-256 of the canonical JSON serialization of ``obj``.

    Binds parsed content (key-order independent), not raw file bytes.  Use
    :func:`sha256_file` when binding exact on-disk bytes/provenance is wanted.
    SHA-256 is an integrity digest, not a signature; it does not authenticate
    an untrusted producer.
    """
    return sha256_bytes(canonical_json_bytes(obj, ensure_ascii=ensure_ascii))


def sha256_file(
    path: str | os.PathLike[str],
    *,
    root: str | os.PathLike[str] | None = None,
    allow_symlinks: bool = False,
) -> str:
    """Streaming SHA-256 of a regular file's raw bytes (default 1 MiB buffer)."""
    fd = _open_regular_fd(path, root=root, allow_symlinks=allow_symlinks)
    with os.fdopen(fd, "rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


# ---------------------------------------------------------------------------
# Safe declarative schema helper (no jsonschema)
# ---------------------------------------------------------------------------


class Schema:
    """Base class for declarative schema nodes."""

    def validate(self, value: Any, path: str, issues: list[SchemaIssue]) -> None:
        raise NotImplementedError

    def check(self, value: Any, *, path: str = "$") -> list[SchemaIssue]:
        issues: list[SchemaIssue] = []
        self.validate(value, path, issues)
        return issues

    def __call__(self, value: Any, *, path: str = "$") -> None:
        validate_value(self, value, path=path)


class AnySchema(Schema):
    def validate(self, value: Any, path: str, issues: list[SchemaIssue]) -> None:
        return


class NoneSchema(Schema):
    def validate(self, value: Any, path: str, issues: list[SchemaIssue]) -> None:
        if value is not None:
            issues.append(SchemaIssue(path, f"expected null, got {_json_type(value)}"))


class BoolSchema(Schema):
    def validate(self, value: Any, path: str, issues: list[SchemaIssue]) -> None:
        if type(value) is not bool:
            issues.append(SchemaIssue(path, f"expected boolean, got {_json_type(value)}"))


class IntSchema(Schema):
    def __init__(self, minimum: int | None = None, maximum: int | None = None) -> None:
        if minimum is not None and type(minimum) is not int:
            raise TypeError("minimum must be an exact int or None")
        if maximum is not None and type(maximum) is not int:
            raise TypeError("maximum must be an exact int or None")
        if minimum is not None and maximum is not None and minimum > maximum:
            raise ValueError("minimum cannot exceed maximum")
        self.minimum = minimum
        self.maximum = maximum

    def _range_text(self) -> str:
        if self.minimum is not None and self.maximum is not None:
            return f"integer in [{self.minimum}, {self.maximum}]"
        if self.minimum is not None:
            return f"integer >= {self.minimum}"
        if self.maximum is not None:
            return f"integer <= {self.maximum}"
        return "integer"

    def validate(self, value: Any, path: str, issues: list[SchemaIssue]) -> None:
        if type(value) is not int:
            # bool is deliberately NOT accepted even though bool is a subclass of int.
            issues.append(SchemaIssue(path, f"expected {self._range_text()}, got {_json_type(value)}"))
            return
        if self.minimum is not None and value < self.minimum:
            issues.append(SchemaIssue(path, f"expected {self._range_text()}, got {value}"))
        elif self.maximum is not None and value > self.maximum:
            issues.append(SchemaIssue(path, f"expected {self._range_text()}, got {value}"))


class NumberSchema(Schema):
    """JSON number: exact int (not bool) or finite float."""

    def __init__(self, minimum: int | float | None = None, maximum: int | float | None = None) -> None:
        for name, bound in (("minimum", minimum), ("maximum", maximum)):
            if bound is not None and (type(bound) not in (int, float) or not math.isfinite(float(bound))):
                raise TypeError(f"{name} must be a finite number or None")
        if minimum is not None and maximum is not None and minimum > maximum:
            raise ValueError("minimum cannot exceed maximum")
        self.minimum = minimum
        self.maximum = maximum

    def _range_text(self) -> str:
        if self.minimum is not None and self.maximum is not None:
            return f"number in [{self.minimum}, {self.maximum}]"
        if self.minimum is not None:
            return f"number >= {self.minimum}"
        if self.maximum is not None:
            return f"number <= {self.maximum}"
        return "finite number"

    def validate(self, value: Any, path: str, issues: list[SchemaIssue]) -> None:
        t = type(value)
        if t is float and not math.isfinite(value):
            issues.append(SchemaIssue(path, f"non-finite float {value!r} is not allowed"))
            return
        if t is not int and t is not float:
            issues.append(SchemaIssue(path, f"expected {self._range_text()}, got {_json_type(value)}"))
            return
        if self.minimum is not None and value < self.minimum:
            issues.append(SchemaIssue(path, f"expected {self._range_text()}, got {value!r}"))
        elif self.maximum is not None and value > self.maximum:
            issues.append(SchemaIssue(path, f"expected {self._range_text()}, got {value!r}"))


class FloatSchema(Schema):
    """Finite float only (JSON int is not accepted)."""

    def __init__(self, minimum: float | None = None, maximum: float | None = None) -> None:
        for name, bound in (("minimum", minimum), ("maximum", maximum)):
            if bound is not None and (type(bound) not in (int, float) or not math.isfinite(float(bound))):
                raise TypeError(f"{name} must be a finite number or None")
        if minimum is not None and maximum is not None and minimum > maximum:
            raise ValueError("minimum cannot exceed maximum")
        self.minimum = minimum
        self.maximum = maximum

    def validate(self, value: Any, path: str, issues: list[SchemaIssue]) -> None:
        if type(value) is not float:
            issues.append(SchemaIssue(path, f"expected finite float, got {_json_type(value)}"))
            return
        if not math.isfinite(value):
            issues.append(SchemaIssue(path, f"non-finite float {value!r} is not allowed"))
            return
        if self.minimum is not None and value < self.minimum:
            issues.append(SchemaIssue(path, f"expected float >= {self.minimum}, got {value!r}"))
        elif self.maximum is not None and value > self.maximum:
            issues.append(SchemaIssue(path, f"expected float <= {self.maximum}, got {value!r}"))


class StrSchema(Schema):
    def __init__(
        self,
        *,
        min_length: int | None = None,
        max_length: int | None = None,
        regex: str | None = None,
        description: str | None = None,
    ) -> None:
        for name, bound in (("min_length", min_length), ("max_length", max_length)):
            if bound is not None and (type(bound) is not int or bound < 0):
                raise ValueError(f"{name} must be a non-negative int or None")
        if min_length is not None and max_length is not None and min_length > max_length:
            raise ValueError("min_length cannot exceed max_length")
        self.min_length = min_length
        self.max_length = max_length
        self._pattern = re.compile(regex) if regex is not None else None
        self.regex = regex
        self.description = description

    def _expected(self) -> str:
        if self.description:
            return self.description
        return "string"

    def validate(self, value: Any, path: str, issues: list[SchemaIssue]) -> None:
        if type(value) is not str:
            issues.append(SchemaIssue(path, f"expected {self._expected()}, got {_json_type(value)}"))
            return
        try:
            value.encode("utf-8", "strict")
        except UnicodeEncodeError as exc:
            issues.append(SchemaIssue(path, "string contains an unpaired surrogate"))
            return
        if self.min_length is not None and len(value) < self.min_length:
            issues.append(SchemaIssue(path, f"expected length >= {self.min_length}, got {len(value)}"))
        elif self.max_length is not None and len(value) > self.max_length:
            issues.append(SchemaIssue(path, f"expected length <= {self.max_length}, got {len(value)}"))
        if self._pattern is not None and self._pattern.fullmatch(value) is None:
            issues.append(SchemaIssue(path, f"string {value!r} does not match {self.regex!r}"))


class ConstSchema(Schema):
    def __init__(self, expected: Any) -> None:
        self.expected = expected

    def validate(self, value: Any, path: str, issues: list[SchemaIssue]) -> None:
        if type(value) is not type(self.expected) or value != self.expected:
            issues.append(
                SchemaIssue(path, f"expected constant {self.expected!r}, got {value!r}")
            )


class EnumSchema(Schema):
    def __init__(self, values: Iterable[Any]) -> None:
        self.values = tuple(values)
        if not self.values:
            raise ValueError("enum requires at least one value")

    def validate(self, value: Any, path: str, issues: list[SchemaIssue]) -> None:
        for candidate in self.values:
            if type(value) is type(candidate) and value == candidate:
                return
        allowed = ", ".join(repr(v) for v in self.values)
        issues.append(SchemaIssue(path, f"expected one of [{allowed}], got {value!r}"))


class ListSchema(Schema):
    def __init__(
        self,
        items: Schema | None = None,
        *,
        min_items: int | None = None,
        max_items: int | None = None,
    ) -> None:
        for name, bound in (("min_items", min_items), ("max_items", max_items)):
            if bound is not None and (type(bound) is not int or bound < 0):
                raise ValueError(f"{name} must be a non-negative int or None")
        if min_items is not None and max_items is not None and min_items > max_items:
            raise ValueError("min_items cannot exceed max_items")
        self.items = items if items is not None else ANY
        self.min_items = min_items
        self.max_items = max_items

    def validate(self, value: Any, path: str, issues: list[SchemaIssue]) -> None:
        if type(value) is not list:
            issues.append(SchemaIssue(path, f"expected array, got {_json_type(value)}"))
            return
        if self.min_items is not None and len(value) < self.min_items:
            issues.append(SchemaIssue(path, f"expected at least {self.min_items} items, got {len(value)}"))
        elif self.max_items is not None and len(value) > self.max_items:
            issues.append(SchemaIssue(path, f"expected at most {self.max_items} items, got {len(value)}"))
        for index, item in enumerate(value):
            self.items.validate(item, f"{path}[{index}]", issues)


def _field_path(path: str, key: str) -> str:
    if key and (key[0].isalpha() or key[0] == "_") and key.replace("_", "a").isalnum():
        return f"{path}.{key}"
    return f"{path}[{key!r}]"


class ObjectSchema(Schema):
    """Object shape: declared field schemas, required/optional, additional policy.

    By default every declared field is required and unknown keys are rejected.
    Pass ``optional=(...)`` (or ``optional=fields.keys()`` for an all-optional
    open shape) and/or ``additional=True`` to relax.
    """

    def __init__(
        self,
        fields: Mapping[str, Schema],
        *,
        optional: Iterable[str] = (),
        additional: bool = False,
    ) -> None:
        self.fields: dict[str, Schema] = dict(fields)
        self.optional: frozenset[str] = frozenset(optional)
        unknown_optional = self.optional - set(self.fields)
        if unknown_optional:
            raise ValueError(f"optional names not in fields: {sorted(unknown_optional)!r}")
        self.required = frozenset(self.fields) - self.optional
        self.additional = additional

    def validate(self, value: Any, path: str, issues: list[SchemaIssue]) -> None:
        if type(value) is not dict:
            issues.append(SchemaIssue(path, f"expected object, got {_json_type(value)}"))
            return
        for key, schema in self.fields.items():
            field_path = _field_path(path, key)
            if key not in value:
                if key in self.required:
                    issues.append(SchemaIssue(field_path, "missing required field"))
                continue
            schema.validate(value[key], field_path, issues)
        for key in value:
            if type(key) is not str:
                issues.append(
                    SchemaIssue(path, f"object key {key!r} is not a string ({_json_type(key)})")
                )
            elif not self.additional and key not in self.fields:
                issues.append(SchemaIssue(_field_path(path, key), "unknown field (additional=False)"))


class PredicateSchema(Schema):
    """Escape hatch: check fn(value) truthy, else report ``message``."""

    def __init__(self, check: Callable[[Any], Any], message: str) -> None:
        self.check_fn = check
        self.message = message

    def validate(self, value: Any, path: str, issues: list[SchemaIssue]) -> None:
        try:
            ok = self.check_fn(value)
        except Exception as exc:  # predicate itself failed -> report, do not crash
            issues.append(SchemaIssue(path, f"predicate raised {type(exc).__name__}: {exc}"))
            return
        if not ok:
            issues.append(SchemaIssue(path, self.message))


ANY = AnySchema()
NULL = NoneSchema()


def collect_issues(schema: Schema, value: Any, *, path: str = "$") -> list[SchemaIssue]:
    """Collect all schema issues without raising."""
    issues: list[SchemaIssue] = []
    schema.validate(value, path, issues)
    return issues


def validate_value(schema: Schema, value: Any, *, path: str = "$") -> None:
    """Validate and raise :class:`SchemaValidationError` with all issues."""
    issues = collect_issues(schema, value, path=path)
    if issues:
        raise SchemaValidationError(issues)


# ---------------------------------------------------------------------------
# Exact rational coordinates and witness envelope validators
# ---------------------------------------------------------------------------


MAX_D = 16
DISCRETE_SIDE = 7
TORUS_PERIOD = Fraction(7, 2)
DISCRETE_KIND = "discrete_z7"
TORUS_KIND = "continuous_torus"

#: ``"p"`` or ``"p/q"`` with optional leading sign on the numerator and a
#: non-negative digit-only denominator.  No whitespace, no underscores, no
#: decimal point, no exponent, no second slash.
_RATIONAL_RE = re.compile(r"([+-]?[0-9]+)(?:/([0-9]+))?", re.ASCII)


def parse_rational(value: Any) -> Fraction:
    """Parse an exact rational coordinate from a JSON int or ``"p"``/``"p/q"``.

    Rejected:
      * any ``float`` -- non-finite floats raise :class:`NonFiniteNumberError`,
        finite floats raise :class:`FloatNotAllowedError` (rational witnesses
        must never contain floats);
      * ``bool`` (Python's ``bool`` is an ``int`` subclass and is NOT accepted);
      * strings with whitespace, decimals, exponents, underscores, signs on
        the denominator, multiple slashes, or zero denominator;
      * every other type.

    Accepted integers and strings are returned as exact :class:`Fraction`.
    """
    t = type(value)
    if t is float:
        if not math.isfinite(value):
            raise NonFiniteNumberError(
                f"non-finite float coordinate {value!r} is not allowed in a rational witness"
            )
        raise FloatNotAllowedError(
            f"floating-point coordinate {value!r} is not allowed; "
            "use an exact integer or 'p'/'p/q' string"
        )
    if t is bool or t is None:
        raise InvalidRationalError(
            f"expected exact integer or 'p'/'p/q' string coordinate, got {_json_type(value)}"
        )
    if t is int:
        return Fraction(value)
    if t is str:
        match = _RATIONAL_RE.fullmatch(value)
        if match is None:
            raise InvalidRationalError(
                f"invalid rational coordinate string {value!r}; expected 'p' or 'p/q' "
                "with digit-only numerator/denominator"
            )
        numerator_text, denominator_text = match.group(1), match.group(2)
        if denominator_text is None:
            try:
                return Fraction(int(numerator_text))
            except ValueError as exc:  # e.g. Python int digit limit
                raise InvalidRationalError(
                    f"cannot parse integer coordinate string {value!r}: {exc}"
                ) from exc
        denominator = int(denominator_text)
        if denominator == 0:
            raise InvalidRationalError(f"zero denominator in rational coordinate {value!r}")
        try:
            return Fraction(int(numerator_text), denominator)
        except ValueError as exc:
            raise InvalidRationalError(
                f"cannot parse rational coordinate string {value!r}: {exc}"
            ) from exc
    raise InvalidRationalError(
        f"expected exact integer or 'p'/'p/q' string coordinate, got {_json_type(value)}"
    )


_SOURCE_FIELDS = {
    "pod": StrSchema(min_length=1),
    "agent": StrSchema(min_length=1),
    "method": StrSchema(min_length=1),
}


def _base_witness_fields(kind: str, allow_extra_keys: bool) -> dict[str, Schema]:
    return {
        "witness_id": StrSchema(min_length=1),
        "kind": ConstSchema(kind),
        "d": IntSchema(1, MAX_D),
        "claimed_M": IntSchema(1),
        "points": ANY,  # validated in detail below
        "source": ObjectSchema(_SOURCE_FIELDS, additional=allow_extra_keys),
        "notes": StrSchema(),
    }


def _validate_points_into(
    obj: dict[str, Any], kind: str, issues: list[SchemaIssue]
) -> None:
    points = obj.get("points")
    if "points" not in obj:
        return  # missing required field already reported by ObjectSchema
    if type(points) is not list:
        issues.append(SchemaIssue("$.points", f"expected array, got {_json_type(points)}"))
        return
    claimed_M = obj.get("claimed_M")
    d = obj.get("d")
    if type(claimed_M) is int and claimed_M >= 1 and len(points) != claimed_M:
        issues.append(
            SchemaIssue(
                "$.claimed_M",
                f"claimed_M={claimed_M} does not match len(points)={len(points)}",
            )
        )
    d_ok = type(d) is int and 1 <= d <= MAX_D
    for i, point in enumerate(points):
        p_path = f"$.points[{i}]"
        if type(point) is not list:
            expected_len = f" length {d}" if d_ok else ""
            issues.append(
                SchemaIssue(p_path, f"expected array{expected_len}, got {_json_type(point)}")
            )
            continue
        if d_ok and len(point) != d:
            issues.append(
                SchemaIssue(p_path, f"expected vector of length d={d}, got length {len(point)}")
            )
        for j, coord in enumerate(point):
            c_path = f"{p_path}[{j}]"
            if kind == DISCRETE_KIND:
                if type(coord) is not int:
                    if type(coord) is float and not math.isfinite(coord):
                        msg = f"non-finite float coordinate {coord!r} is not allowed"
                    elif type(coord) is float:
                        msg = (
                            f"floating-point coordinate {coord!r} is not allowed; "
                            f"discrete witness requires integers in [0, {DISCRETE_SIDE - 1}]"
                        )
                    else:
                        msg = (
                            f"expected integer coordinate in [0, {DISCRETE_SIDE - 1}], "
                            f"got {_json_type(coord)}"
                        )
                    issues.append(SchemaIssue(c_path, msg))
                elif not (0 <= coord <= DISCRETE_SIDE - 1):
                    issues.append(
                        SchemaIssue(
                            c_path,
                            f"integer coordinate {coord!r} outside [0, {DISCRETE_SIDE - 1}]",
                        )
                    )
            else:  # torus
                try:
                    frac = parse_rational(coord)
                except StrictJSONError as exc:
                    issues.append(SchemaIssue(c_path, str(exc)))
                    continue
                if not (Fraction(0) <= frac < TORUS_PERIOD):
                    issues.append(
                        SchemaIssue(
                            c_path,
                            f"rational coordinate {frac} outside [0, 7/2) "
                            f"(raw value {coord!r})",
                        )
                    )


def _validate_witness_common(
    obj: Any, kind: str, *, allow_extra_keys: bool
) -> None:
    issues: list[SchemaIssue] = []
    schema = ObjectSchema(
        _base_witness_fields(kind, allow_extra_keys),
        optional=("notes",),
        additional=allow_extra_keys,
    )
    schema.validate(obj, "$", issues)
    if type(obj) is dict:
        _validate_points_into(obj, kind, issues)
    if issues:
        raise SchemaValidationError(issues)


def validate_discrete_witness(obj: Any, *, allow_extra_keys: bool = True) -> None:
    """Structural validation of a ``discrete_z7`` witness (WITNESS_FORMAT.md).

    Enforces: witness_id/kind/d/claimed_M, points length ``claimed_M`` each of
    length ``d`` with integer coordinates in ``[0, 6]``; source pod/agent/
    method strings; optional notes string.  Does NOT check distinctness,
    zero conflicts, or bound improvement -- those are exact verifier checks.
    """
    _validate_witness_common(obj, DISCRETE_KIND, allow_extra_keys=allow_extra_keys)


def validate_torus_witness(obj: Any, *, allow_extra_keys: bool = True) -> None:
    """Structural validation of a ``continuous_torus`` witness.

    Every coordinate must be an exact JSON integer or ``"p"``/``"p/q"`` string
    with value in ``[0, 7/2)``; floats are rejected (non-finite floats with
    :class:`NonFiniteNumberError`-style message; finite floats as float
    coordinates).  Does NOT check distinctness or cyclic L_inf >= 1.
    """
    _validate_witness_common(obj, TORUS_KIND, allow_extra_keys=allow_extra_keys)


def validate_witness(obj: Any, *, allow_extra_keys: bool = True) -> None:
    """Dispatch on ``obj['kind']`` and validate the witness envelope."""
    if type(obj) is not dict:
        raise SchemaValidationError(
            [SchemaIssue("$", f"expected object, got {_json_type(obj)}")]
        )
    kind = obj.get("kind")
    if kind == DISCRETE_KIND:
        validate_discrete_witness(obj, allow_extra_keys=allow_extra_keys)
    elif kind == TORUS_KIND:
        validate_torus_witness(obj, allow_extra_keys=allow_extra_keys)
    else:
        raise SchemaValidationError(
            [
                SchemaIssue(
                    "$.kind",
                    f"expected one of [{DISCRETE_KIND!r}, {TORUS_KIND!r}], got {kind!r}",
                )
            ]
        )


def load_witness_file(
    path: str | os.PathLike[str],
    *,
    kind: str | None = None,
    allow_extra_keys: bool = True,
    root: str | os.PathLike[str] | None = None,
    allow_symlinks: bool = False,
) -> dict[str, Any]:
    """Strictly load + structurally validate one witness JSON file.

    ``kind`` may be ``"discrete_z7"``, ``"continuous_torus"`` or ``None``
    (dispatch on the file's own ``kind``).  Always parses with
    ``reject_floats=True`` first: a rational/discrete witness must contain no
    floating-point literal anywhere, and ``loads_strict`` gives a clear
    parse-time code (``FLOAT_NOT_ALLOWED``) before schema checks run.
    Returns the parsed dict on success; raises on any hygiene/schema failure.
    """
    if kind is not None and kind not in (DISCRETE_KIND, TORUS_KIND):
        raise ValueError(f"unsupported witness kind {kind!r}")
    obj = load_path_strict(
        path,
        root=root,
        allow_symlinks=allow_symlinks,
        reject_floats=True,
    )
    if kind is None:
        validate_witness(obj, allow_extra_keys=allow_extra_keys)
    elif kind == DISCRETE_KIND:
        validate_discrete_witness(obj, allow_extra_keys=allow_extra_keys)
    else:
        validate_torus_witness(obj, allow_extra_keys=allow_extra_keys)
    return obj
