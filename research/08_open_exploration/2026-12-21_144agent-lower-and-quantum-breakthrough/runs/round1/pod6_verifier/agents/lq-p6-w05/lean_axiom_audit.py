#!/usr/bin/env python3
"""Static and Lean-kernel `#print axioms` audit for standalone Pod-5 Lean files.

This module is stdlib-only.  It provides:

1. `scan_lean_source` / `scan_lean_file`
   A Lean-aware lexical scan which rejects the four required tokens
   `sorry`, `admit`, `axiom`, `native_decide` in code, while ignoring
   line comments, nested block comments, ordinary/raw-less string
   literals, character literals, interpolated-string *literal* parts,
   and identifier names which merely contain one of the forbidden words.
   Interpolation holes `{...}` inside `s!"..."` / `m!"..."` / `f!"..."`
   are scanned as code (with nested braces/strings/comments handled).

2. `parse_print_axioms_output` / `verify_print_axioms`
   A parser and verifier for the real output of Lean 4.32.2
   `#print axioms`, including the multi-line wrapped form Lean emits for
   long axiom lists.  Allowed axioms are exactly
   {propext, Classical.choice, Quot.sound}.

3. `audit_one` / `build_manifest` / `validate_manifest`
   Fresh kernel capture for a standalone Init-only Lean module in a
   temporary directory using a verified standalone Lean 4.32.2 binary,
   plus a JSON manifest format (schema `lq-p6-lean-axiom-manifest/v1`)
   recording path, sha256, declarations, command, stdout/stderr, axioms.

No package installation, no git commands, no `__pycache__` (run with -B).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Sequence

SCHEMA = "lq-p6-lean-axiom-manifest/v1"
ALLOWED_AXIOMS = frozenset({"propext", "Classical.choice", "Quot.sound"})
ALLOWED_AXIOMS_ORDERED = ["propext", "Classical.choice", "Quot.sound"]
FORBIDDEN_TOKENS = ("sorry", "admit", "axiom", "native_decide")
EXPECTED_LEAN_VERSION = "4.32.2"
EXPECTED_LEAN_VERSION_PREFIX = f"Lean (version {EXPECTED_LEAN_VERSION},"

# The exact module name / file layout used inside the temporary capture dir.
_CAPTURE_MODULE = "Pod5Target"
_CAPTURE_FILE = "Pod5Capture.lean"


# ---------------------------------------------------------------------------
# Static scan
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Finding:
    token: str
    line: int
    column: int
    kind: str = "forbidden_token"

    def to_dict(self) -> dict[str, Any]:
        return {
            "token": self.token,
            "line": self.line,
            "column": self.column,
            "kind": self.kind,
        }


@dataclass
class ScanResult:
    ok: bool
    findings: list[Finding]
    lex_errors: list[dict[str, Any]]
    forbidden_tokens: list[str]

    def to_dict(self) -> dict[str, Any]:
        return {
            "ok": self.ok,
            "forbidden_tokens": list(self.forbidden_tokens),
            "findings": [f.to_dict() for f in self.findings],
            "lex_errors": list(self.lex_errors),
        }


def _is_id_start(ch: str) -> bool:
    return ch.isalpha() or ch == "_"


def _is_id_rest(ch: str) -> bool:
    # Lean identifier continuation characters.  The four forbidden words
    # are all ASCII letters/underscore, so including the extra Unicode
    # categories only makes identifier tokens strictly larger (safer for
    # not splitting real identifiers such as `sorryᵢ` or `sorry'`).
    if ch.isalnum() or ch in "_'!?":
        return True
    return ch.isidentifier() or ch == "\u2032"  # prime symbol


class _LeanSourceScanner:
    """Character-state scanner for comments / strings / identifiers."""

    def __init__(self, source: str, forbidden: Iterable[str]) -> None:
        self.source = source
        self.length = len(source)
        self.i = 0
        self.line = 1
        self.line_start = 0
        self.forbidden = frozenset(forbidden)
        self.findings: list[Finding] = []
        self.lex_errors: list[dict[str, Any]] = []

    # -- position helpers -------------------------------------------------

    def _pos(self) -> tuple[int, int]:
        return self.line, self.i - self.line_start + 1

    def _advance(self, count: int = 1) -> None:
        n = self.length
        s = self.source
        for _ in range(count):
            if self.i >= n:
                return
            if s[self.i] == "\n":
                self.line += 1
                self.line_start = self.i + 1
            self.i += 1

    def _error_at(self, line: int, column: int, message: str) -> None:
        self.lex_errors.append({"line": line, "column": column, "message": message})

    # -- tokens -----------------------------------------------------------

    def _identifier(self) -> None:
        start_i = self.i
        start_line, start_col = self._pos()
        s = self.source
        j = self.i + 1
        while j < self.length and _is_id_rest(s[j]):
            j += 1
        token = s[start_i:j]
        if token in self.forbidden:
            self.findings.append(Finding(token, start_line, start_col))
        self._advance(j - start_i)

    def _guillemet_identifier(self) -> None:
        start_i = self.i
        start_line, start_col = self._pos()
        self._advance()  # consume opening «
        while self.i < self.length and self.source[self.i] != "»":
            if self.source[self.i] == "\n":
                self._error_at(start_line, start_col, "unterminated «...» identifier")
                return
            self._advance()
        if self.i >= self.length:
            self._error_at(start_line, start_col, "unterminated «...» identifier")
            return
        inner = self.source[start_i + 1 : self.i]
        self._advance()  # consume closing »
        if inner in self.forbidden:
            self.findings.append(
                Finding(f"«{inner}»", start_line, start_col, "forbidden_escaped_identifier")
            )

    def _line_comment(self) -> None:
        self._advance(2)  # --
        while self.i < self.length and self.source[self.i] != "\n":
            self._advance()

    def _block_comment(self) -> None:
        start_line, start_col = self._pos()
        self._advance(2)  # /-
        depth = 1
        while self.i < self.length and depth > 0:
            if self.source.startswith("/-", self.i):
                depth += 1
                self._advance(2)
            elif self.source.startswith("-/", self.i):
                depth -= 1
                self._advance(2)
            else:
                self._advance()
        if depth > 0:
            self._error_at(start_line, start_col, "unterminated block comment")

    def _char_literal_or_punct(self) -> None:
        """Skip a Lean character literal ('a', '\\n', '\\'', '\"', '\\u{...}')."""
        s = self.source
        j = self.i + 1
        limit = min(self.length, self.i + 64)
        while j < limit and s[j] != "\n":
            c = s[j]
            if c == "\\":
                j += 2
                continue
            if c == "'":
                self._advance(j - self.i + 1)
                return
            j += 1
        # Not a recognizable char literal: treat the quote as punctuation.
        self._advance()

    def _string_literal(self, interpolated: bool) -> None:
        start_line, start_col = self._pos()
        self._advance()  # opening "
        while self.i < self.length:
            c = self.source[self.i]
            if c == "\\":
                self._advance()
                if self.i < self.length:
                    self._advance()
                continue
            if c == '"':
                self._advance()
                return
            if interpolated and c == "{":
                self._advance()  # consume {
                self._scan(stop_on_rbrace=True)
                continue
            self._advance()
        self._error_at(start_line, start_col, "unterminated string literal")

    def _scan(self, stop_on_rbrace: bool) -> None:
        """Scan code.  If stop_on_rbrace, stop after the matching `}`.

        Nested `{ ... }` braces inside an interpolation hole are balanced.
        Comments, strings and char literals are consumed atomically so
        their contents never produce code findings.
        """
        depth = 0
        s = self.source
        while self.i < self.length:
            c = s[self.i]
            if stop_on_rbrace and c == "{":
                depth += 1
                self._advance()
                continue
            if stop_on_rbrace and c == "}":
                self._advance()
                if depth == 0:
                    return
                depth -= 1
                continue
            if c == "\n":
                self._advance()
                continue
            if c == "-" and s.startswith("--", self.i):
                self._line_comment()
                continue
            if c == "/" and s.startswith("/-", self.i):
                self._block_comment()
                continue
            if c == '"':
                self._string_literal(interpolated=False)
                continue
            if c == "'":
                self._char_literal_or_punct()
                continue
            if c == "«":
                self._guillemet_identifier()
                continue
            if c in ("s", "m", "f") and s.startswith(c + '!"', self.i):
                self._advance(2)  # consume s! / m! / f!
                self._string_literal(interpolated=True)
                continue
            if _is_id_start(c) or c.isdigit():
                self._identifier()
                continue
            self._advance()
        if stop_on_rbrace:
            self._error_at(self.line, self.i - self.line_start + 1, "unterminated interpolated-string hole")


def scan_lean_source(
    source: str, forbidden: Iterable[str] = FORBIDDEN_TOKENS
) -> ScanResult:
    """Return static-scan findings for Lean source text."""
    forbidden_list = list(dict.fromkeys(forbidden))
    scanner = _LeanSourceScanner(source, forbidden_list)
    scanner._scan(stop_on_rbrace=False)
    ok = not scanner.findings and not scanner.lex_errors
    return ScanResult(
        ok=ok,
        findings=scanner.findings,
        lex_errors=scanner.lex_errors,
        forbidden_tokens=forbidden_list,
    )


def file_sha256(path: os.PathLike[str] | str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def scan_lean_file(
    path: os.PathLike[str] | str, forbidden: Iterable[str] = FORBIDDEN_TOKENS
) -> dict[str, Any]:
    """Static-scan a file; returns a JSON-serializable dict with sha256."""
    p = Path(path)
    digest = file_sha256(p)
    forbidden_list = list(dict.fromkeys(forbidden))
    raw = p.read_bytes()
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        return {
            "path": str(path),
            "sha256": digest,
            "ok": False,
            "forbidden_tokens": forbidden_list,
            "findings": [],
            "lex_errors": [{"line": 1, "column": 1, "message": f"invalid UTF-8: {exc}"}],
        }
    result = scan_lean_source(text, forbidden_list)
    out = result.to_dict()
    out["path"] = str(path)
    out["sha256"] = digest
    return out


# ---------------------------------------------------------------------------
# `#print axioms` output parser / verifier
# ---------------------------------------------------------------------------


_DOES_NOT_DEPEND_RE = re.compile(r"^'(.+)' does not depend on any axioms$")
_DEPENDS_RE = re.compile(r"^'(.+)' depends on axioms: \[(.*)$")


def _split_axiom_list(inner: str) -> tuple[list[str], list[str]]:
    """Split the text between ``[`` and ``]`` into axiom tokens."""
    errors: list[str] = []
    tokens: list[str] = []
    if inner.strip() == "":
        return tokens, errors
    # Axiom names are delimited by commas.  Whitespace (including the
    # newline+leading-space inserted by Lean's pretty-printer) is ignored.
    for raw_part in inner.split(","):
        token = raw_part.strip()
        if token == "":
            errors.append("empty axiom token (stray/trailing comma)")
            continue
        if any(ch.isspace() for ch in token):
            # Could be a pretty-printed fragment; keep the token so the
            # allow-list rejects it, but report the malformed shape.
            errors.append(f"axiom token contains internal whitespace: {token!r}")
        tokens.append(token)
    return tokens, errors


def parse_print_axioms_output(text: str) -> dict[str, Any]:
    """Parse stdout of one or more Lean `#print axioms` commands.

    Recognized forms (actual Lean 4.32.2 output):

        'decl' does not depend on any axioms
        'decl' depends on axioms: [propext, Classical.choice, Quot.sound]

    Long lists are wrapped by Lean across multiple lines, e.g.::

        'uses_many' depends on axioms: [ax1,
         ax2,
         ax3]

    Only complete, well-formed statements are returned.  Any other
    non-empty line is reported in `unparsed_lines` (strict verification
    therefore fails closed on compiler diagnostics / forged extra output).
    """
    statements: list[dict[str, Any]] = []
    unparsed_lines: list[dict[str, Any]] = []
    errors: list[str] = []
    duplicates: list[str] = []
    seen: set[str] = set()

    lines = text.replace("\r\n", "\n").replace("\r", "\n").split("\n")
    i = 0
    nlines = len(lines)
    while i < nlines:
        raw_line = lines[i]
        line = raw_line.rstrip()
        if line.strip() == "":
            i += 1
            continue
        m = _DOES_NOT_DEPEND_RE.match(line)
        if m:
            name = m.group(1)
            if name in seen:
                duplicates.append(name)
            seen.add(name)
            statements.append({"declaration": name, "axioms": []})
            i += 1
            continue
        m = _DEPENDS_RE.match(line)
        if m:
            name = m.group(1)
            first = m.group(2)
            accumulated = first
            consumed = 1
            # The bracket closes either on this line or on a later line.
            while not accumulated.rstrip().endswith("]"):
                j = i + consumed
                if j >= nlines:
                    errors.append(
                        f"unterminated axiom list for declaration {name!r} starting at line {i + 1}"
                    )
                    break
                nxt = lines[j]
                # Do not swallow a following statement if a ']' is missing.
                if _DOES_NOT_DEPEND_RE.match(nxt.rstrip()) or _DEPENDS_RE.match(nxt.rstrip()):
                    errors.append(
                        f"unterminated axiom list for declaration {name!r} before line {j + 1}"
                    )
                    break
                accumulated += "\n" + nxt
                consumed += 1
            closed = accumulated.rstrip().endswith("]")
            if closed:
                inner = accumulated.rstrip()[:-1]
                tokens, list_errors = _split_axiom_list(inner)
                for err in list_errors:
                    errors.append(f"{name}: {err}")
                if name in seen:
                    duplicates.append(name)
                seen.add(name)
                statements.append({"declaration": name, "axioms": tokens})
                i += consumed
                continue
            # Record error and skip only the first line; continuation lines
            # will be reported as unparsed below if not valid statements.
            errors.append(f"malformed axiom list for declaration {name!r}")
            unparsed_lines.append({"line": i + 1, "text": raw_line})
            i += 1
            continue
        unparsed_lines.append({"line": i + 1, "text": raw_line})
        i += 1

    by_declaration: dict[str, list[str]] = {}
    for stmt in statements:
        by_declaration.setdefault(stmt["declaration"], stmt["axioms"])

    return {
        "statements": statements,
        "by_declaration": by_declaration,
        "duplicates": duplicates,
        "unparsed_lines": unparsed_lines,
        "errors": errors,
        "ok": not errors and not duplicates and not unparsed_lines,
    }


def verify_print_axioms(
    parsed: dict[str, Any],
    expected_declarations: Sequence[str],
    allowed_axioms: Iterable[str] = ALLOWED_AXIOMS,
) -> dict[str, Any]:
    """Verify a parsed `#print axioms` output against expected declarations."""
    allowed = frozenset(allowed_axioms)
    expected_list = list(expected_declarations)
    expected_set = set(expected_list)
    by_decl = parsed.get("by_declaration", {})

    seen_expected: set[str] = set()
    duplicate_expected: list[str] = []
    for decl in expected_list:
        if decl in seen_expected:
            duplicate_expected.append(decl)
        seen_expected.add(decl)

    missing = [d for d in expected_list if d not in by_decl]
    unexpected = [d for d in by_decl if d not in expected_set]
    duplicates = list(parsed.get("duplicates", [])) + duplicate_expected

    disallowed: dict[str, list[str]] = {}
    for decl, axioms in by_decl.items():
        bad = sorted({ax for ax in axioms if ax not in allowed})
        if bad:
            disallowed[decl] = bad

    parse_errors = list(parsed.get("errors", []))
    unparsed = list(parsed.get("unparsed_lines", []))

    error_messages: list[str] = []
    if missing:
        error_messages.append(f"missing #print axioms output for: {missing}")
    if unexpected:
        error_messages.append(f"unexpected printed declarations: {unexpected}")
    if duplicates:
        error_messages.append(f"duplicate declarations: {sorted(set(duplicates))}")
    for decl, bad in sorted(disallowed.items()):
        error_messages.append(
            f"declaration {decl!r} depends on disallowed axiom(s): {bad}"
        )
    error_messages.extend(f"parse error: {e}" for e in parse_errors)
    if unparsed:
        error_messages.append(
            f"{len(unparsed)} unparsed output line(s): "
            + "; ".join(f"L{u['line']}: {u['text']!r}" for u in unparsed[:5])
        )

    ok = not error_messages
    return {
        "ok": ok,
        "missing_declarations": missing,
        "unexpected_declarations": unexpected,
        "duplicate_declarations": sorted(set(duplicates)),
        "disallowed_axioms": disallowed,
        "parse_errors": parse_errors,
        "unparsed_lines": unparsed,
        "errors": error_messages,
        "axioms": {d: sorted(axs) for d, axs in by_decl.items()},
    }


# ---------------------------------------------------------------------------
# Standalone Lean 4.32.2 discovery
# ---------------------------------------------------------------------------


class LeanBinaryError(RuntimeError):
    pass


@dataclass(frozen=True)
class LeanBinaryInfo:
    path: str
    version_output: str
    version: str | None
    commit: str | None

    def to_dict(self) -> dict[str, Any]:
        return {
            "path": self.path,
            "version_output": self.version_output.strip(),
            "version": self.version,
            "commit": self.commit,
        }


_VERSION_RE = re.compile(r"^Lean \(version ([^,]+),.*?, commit ([0-9a-fA-F]+),")


def parse_lean_version_output(output: str) -> tuple[str | None, str | None]:
    m = _VERSION_RE.match(output.strip().splitlines()[0] if output.strip() else "")
    if not m:
        return None, None
    return m.group(1), m.group(2)


def _probe_one_lean(path: str) -> LeanBinaryInfo:
    """Run `lean --version` from a neutral cwd (avoid repo lean-toolchain)."""
    try:
        cp = subprocess.run(
            [path, "--version"],
            cwd="/",
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
        )
    except OSError as exc:
        return LeanBinaryInfo(path, f"<failed: {exc}>", None, None)
    output = (cp.stdout or "") + (cp.stderr or "")
    version, commit = parse_lean_version_output(output)
    return LeanBinaryInfo(path, output, version, commit)


def _candidate_lean_binaries() -> list[str]:
    candidates: list[str] = []
    home = Path.home()
    exact = home / ".elan/toolchains/leanprover--lean4---v4.32.2/bin/lean"
    candidates.append(str(exact))
    for p in sorted(home.glob(".elan/toolchains/*4.32.2*/bin/lean")):
        candidates.append(str(p))
    for name in ("lean",):
        w = shutil.which(name)
        if w:
            candidates.append(w)
    for p in ("/opt/homebrew/bin/lean", "/usr/local/bin/lean"):
        candidates.append(p)
    return list(dict.fromkeys(candidates))


def probe_lean_binaries() -> list[dict[str, Any]]:
    """Probe all candidate binaries; returns JSON-serializable rows."""
    rows: list[dict[str, Any]] = []
    env_explicit = os.environ.get("LQ_LEAN_BIN")
    paths = ([env_explicit] if env_explicit else []) + _candidate_lean_binaries()
    seen: set[str] = set()
    for path in paths:
        if not path or path in seen:
            continue
        seen.add(path)
        p = Path(path)
        exists = p.exists()
        is_exec = exists and os.access(p, os.X_OK)
        if not exists:
            rows.append(
                {"path": path, "exists": False, "executable": False, "version": None,
                 "commit": None, "version_output": None}
            )
            continue
        info = _probe_one_lean(path) if is_exec else LeanBinaryInfo(path, "", None, None)
        rows.append(
            {
                "path": path,
                "exists": True,
                "executable": is_exec,
                "version": info.version,
                "commit": info.commit,
                "version_output": info.version_output.strip() or None,
            }
        )
    return rows


def resolve_lean_binary(explicit: str | None = None) -> LeanBinaryInfo:
    """Resolve an executable standalone Lean 4.32.2 binary.

    Order: explicit argument, `LQ_LEAN_BIN`, exact elan v4.32.2 toolchain
    path, other *4.32.2* toolchains, `which lean`, homebrew/local paths.
    Every candidate is probed from cwd `/` so a repo-local `lean-toolchain`
    cannot make a different default toolchain masquerade as v4.32.2.
    """
    explicit = explicit or os.environ.get("LQ_LEAN_BIN")
    if explicit:
        p = Path(explicit)
        if not p.exists():
            raise LeanBinaryError(f"Lean binary does not exist: {explicit}")
        info = _probe_one_lean(str(p))
        if info.version != EXPECTED_LEAN_VERSION:
            raise LeanBinaryError(
                f"Lean binary {explicit} reports version {info.version!r}, "
                f"required exactly {EXPECTED_LEAN_VERSION!r}; output={info.version_output!r}"
            )
        return info

    probes: list[str] = []
    for path in _candidate_lean_binaries():
        p = Path(path)
        if not (p.exists() and os.access(p, os.X_OK)):
            continue
        info = _probe_one_lean(path)
        probes.append(f"{path} -> {info.version or info.version_output.strip()}")
        if info.version == EXPECTED_LEAN_VERSION:
            return info
    raise LeanBinaryError(
        "No standalone Lean 4.32.2 binary found. Probes: " + "; ".join(probes)
    )


# ---------------------------------------------------------------------------
# Fresh capture + manifest
# ---------------------------------------------------------------------------


def _validate_declarations(declarations: Sequence[str]) -> list[str]:
    cleaned: list[str] = []
    for d in declarations:
        if not isinstance(d, str):
            raise ValueError("declaration names must be strings")
        name = d.strip()
        if not name:
            raise ValueError("empty declaration name")
        if any(ch in name for ch in ("\n", "\r", "\x00")):
            raise ValueError(f"declaration name contains control/newline characters: {d!r}")
        cleaned.append(name)
    if not cleaned:
        raise ValueError("at least one declaration name is required for capture")
    if len(set(cleaned)) != len(cleaned):
        raise ValueError("duplicate declaration names supplied")
    return cleaned


def audit_one(
    lean_file: os.PathLike[str] | str,
    declarations: Sequence[str],
    lean_binary: str | None = None,
    forbidden: Iterable[str] = FORBIDDEN_TOKENS,
    allowed_axioms: Iterable[str] = ALLOWED_AXIOMS,
    timeout: float | None = None,
) -> dict[str, Any]:
    """Fresh static scan + kernel `#print axioms` capture for one Lean file.

    The file is copied to a fresh TemporaryDirectory as `Pod5Target.lean`,
    compiled to `Pod5Target.olean`, then a separate generated
    `Pod5Capture.lean` (`import Pod5Target` + `#print axioms <decl>` for
    each declaration) is elaborated and its stdout parsed.  The temporary
    directory is always removed.
    """
    path_str = str(lean_file)
    path = Path(lean_file)
    decls = _validate_declarations(declarations)
    forbidden_list = list(dict.fromkeys(forbidden))
    allowed = frozenset(allowed_axioms)

    errors: list[str] = []
    try:
        raw = path.read_bytes()
    except OSError as exc:
        return {
            "path": path_str,
            "sha256": None,
            "declarations": decls,
            "command": None,
            "compile_command": None,
            "exit_code": None,
            "compile_exit_code": None,
            "stdout": "",
            "stderr": "",
            "compile_stdout": "",
            "compile_stderr": "",
            "capture_source": None,
            "axioms": {},
            "static_scan": {
                "ok": False,
                "path": path_str,
                "sha256": None,
                "forbidden_tokens": forbidden_list,
                "findings": [],
                "lex_errors": [{"line": 1, "column": 1, "message": f"cannot read file: {exc}"}],
            },
            "kernel": {
                "ok": False,
                "errors": [f"cannot read file: {exc}"],
                "missing_declarations": decls,
                "unexpected_declarations": [],
                "duplicate_declarations": [],
                "disallowed_axioms": {},
                "parse_errors": [],
                "unparsed_lines": [],
                "axioms": {},
            },
            "lean_binary": None,
            "lean_version": None,
            "verdict": {"ok": False, "errors": [f"cannot read file: {exc}"]},
        }

    digest = hashlib.sha256(raw).hexdigest()
    static_scan = scan_lean_file(path, forbidden_list)
    if not static_scan["ok"]:
        errors.append(
            "static scan failed: "
            + ", ".join(
                f"{f['token']}@{f['line']}:{f['column']}"
                for f in static_scan["findings"]
            )
            + ("; " if static_scan["findings"] and static_scan["lex_errors"] else "")
            + "; ".join(
                f"lex_error@{e['line']}:{e['column']}: {e['message']}"
                for e in static_scan["lex_errors"]
            )
        )

    lean_info: LeanBinaryInfo | None = None
    try:
        lean_info = resolve_lean_binary(lean_binary)
    except LeanBinaryError as exc:
        errors.append(str(exc))

    compile_argv: list[str] | None = None
    capture_argv: list[str] | None = None
    compile_stdout = ""
    compile_stderr = ""
    compile_rc: int | None = None
    capture_stdout = ""
    capture_stderr = ""
    capture_rc: int | None = None
    capture_source: str | None = None
    parsed: dict[str, Any] = {
        "statements": [],
        "by_declaration": {},
        "duplicates": [],
        "unparsed_lines": [],
        "errors": [],
        "ok": False,
    }
    kernel_verdict: dict[str, Any] = {
        "ok": False,
        "errors": [],
        "missing_declarations": decls,
        "unexpected_declarations": [],
        "duplicate_declarations": [],
        "disallowed_axioms": {},
        "parse_errors": [],
        "unparsed_lines": [],
        "axioms": {},
    }

    if lean_info is not None:
        try:
            with tempfile.TemporaryDirectory(prefix="lq-p6-w05-lean-") as tmp:
                tdir = Path(tmp)
                target = tdir / f"{_CAPTURE_MODULE}.lean"
                target.write_bytes(raw)
                env = os.environ.copy()
                env["CUDA_VISIBLE_DEVICES"] = ""
                compile_argv = [
                    lean_info.path,
                    "-o",
                    f"{_CAPTURE_MODULE}.olean",
                    f"{_CAPTURE_MODULE}.lean",
                ]
                try:
                    cp = subprocess.run(
                        compile_argv,
                        cwd=tdir,
                        env=env,
                        capture_output=True,
                        text=True,
                        encoding="utf-8",
                        errors="replace",
                        timeout=timeout,
                    )
                    compile_stdout, compile_stderr, compile_rc = (
                        cp.stdout or "",
                        cp.stderr or "",
                        cp.returncode,
                    )
                except subprocess.TimeoutExpired as exc:
                    compile_stdout = (exc.stdout or "") if isinstance(exc.stdout, str) else ""
                    compile_stderr = (exc.stderr or "") if isinstance(exc.stderr, str) else ""
                    compile_rc = None
                    errors.append(f"Lean compile timed out after {timeout}s")
                except OSError as exc:
                    errors.append(f"Lean compile could not start: {exc}")

                olean = tdir / f"{_CAPTURE_MODULE}.olean"
                if compile_rc == 0 and olean.exists():
                    capture_source = "\n".join(
                        [f"import {_CAPTURE_MODULE}"]
                        + [f"#print axioms {d}" for d in decls]
                    ) + "\n"
                    cap_file = tdir / _CAPTURE_FILE
                    cap_file.write_text(capture_source, encoding="utf-8")
                    capture_argv = [lean_info.path, _CAPTURE_FILE]
                    env_cap = env.copy()
                    old_lean_path = env_cap.get("LEAN_PATH")
                    env_cap["LEAN_PATH"] = (
                        tmp + (os.pathsep + old_lean_path if old_lean_path else "")
                    )
                    try:
                        ccp = subprocess.run(
                            capture_argv,
                            cwd=tdir,
                            env=env_cap,
                            capture_output=True,
                            text=True,
                            encoding="utf-8",
                            errors="replace",
                            timeout=timeout,
                        )
                        capture_stdout, capture_stderr, capture_rc = (
                            ccp.stdout or "",
                            ccp.stderr or "",
                            ccp.returncode,
                        )
                    except subprocess.TimeoutExpired as exc:
                        capture_stdout = (
                            (exc.stdout or "") if isinstance(exc.stdout, str) else ""
                        )
                        capture_stderr = (
                            (exc.stderr or "") if isinstance(exc.stderr, str) else ""
                        )
                        capture_rc = None
                        errors.append(f"Lean capture timed out after {timeout}s")
                    except OSError as exc:
                        errors.append(f"Lean capture could not start: {exc}")
                    parsed = parse_print_axioms_output(capture_stdout)
                    kernel_verdict = verify_print_axioms(parsed, decls, allowed)
                else:
                    if compile_rc is not None and compile_rc != 0:
                        errors.append(f"Lean compile failed with exit code {compile_rc}")
                    elif compile_rc == 0 and not olean.exists():
                        errors.append("Lean compile exited 0 but produced no .olean")
        except Exception as exc:  # noqa: BLE001 - capture must always yield a verdict
            errors.append(f"capture harness error: {type(exc).__name__}: {exc}")

    if compile_rc is not None and compile_rc != 0 and not any(
        "Lean compile failed" in e for e in errors
    ):
        errors.append(f"Lean compile failed with exit code {compile_rc}")
    if capture_rc is not None and capture_rc != 0:
        errors.append(f"Lean capture failed with exit code {capture_rc}")
    for e in kernel_verdict.get("errors", []):
        if e not in errors:
            errors.append(e)

    axioms = {
        d: sorted(axs) for d, axs in parsed.get("by_declaration", {}).items()
    }
    ok = (not errors) and static_scan["ok"] and kernel_verdict.get("ok", False)

    return {
        "path": path_str,
        "sha256": digest,
        "declarations": decls,
        "command": capture_argv,
        "compile_command": compile_argv,
        "exit_code": capture_rc,
        "compile_exit_code": compile_rc,
        "stdout": capture_stdout,
        "stderr": capture_stderr,
        "compile_stdout": compile_stdout,
        "compile_stderr": compile_stderr,
        "capture_source": capture_source,
        "axioms": axioms,
        "static_scan": static_scan,
        "kernel": kernel_verdict,
        "lean_binary": lean_info.path if lean_info else None,
        "lean_version": lean_info.version_output.strip() if lean_info else None,
        "verdict": {"ok": ok, "errors": errors},
    }


def build_manifest(
    entries: Sequence[dict[str, Any]],
    lean_info: LeanBinaryInfo | None = None,
    extra: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Wrap entries in the v1 manifest envelope."""
    if lean_info is None:
        try:
            lean_info = resolve_lean_binary()
        except LeanBinaryError:
            lean_info = None
    failed = [
        e.get("path") for e in entries if not (e.get("verdict") or {}).get("ok", False)
    ]
    manifest: dict[str, Any] = {
        "schema": SCHEMA,
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "lean_binary": lean_info.path if lean_info else None,
        "lean_version": lean_info.version_output.strip() if lean_info else None,
        "lean_version_number": lean_info.version if lean_info else None,
        "lean_commit": lean_info.commit if lean_info else None,
        "allowed_axioms": list(ALLOWED_AXIOMS_ORDERED),
        "forbidden_tokens": list(FORBIDDEN_TOKENS),
        "entries": list(entries),
        "verdict": {
            "ok": bool(entries) and not failed,
            "entries": len(entries),
            "failed_entries": failed,
            "errors": [f"failed entry: {p}" for p in failed]
            + ([] if entries else ["manifest has no entries"]),
        },
    }
    if extra:
        manifest.update(extra)
    return manifest


def validate_manifest(
    manifest: dict[str, Any],
    base_dir: os.PathLike[str] | str = ".",
    recapture: bool = False,
    lean_binary: str | None = None,
) -> dict[str, Any]:
    """Re-validate a v1 manifest (hashes, logs, axioms; optional fresh capture)."""
    base = Path(base_dir)
    errors: list[str] = []
    entry_reports: list[dict[str, Any]] = []
    if manifest.get("schema") != SCHEMA:
        errors.append(f"schema mismatch: {manifest.get('schema')!r}")
    entries = manifest.get("entries")
    if not isinstance(entries, list) or not entries:
        errors.append("manifest has no entries")
        entries = []
    allowed = frozenset(manifest.get("allowed_axioms", ALLOWED_AXIOMS_ORDERED))
    if allowed != ALLOWED_AXIOMS:
        errors.append(f"manifest allowed_axioms is not the strict allowed set: {sorted(allowed)}")
    if not (manifest.get("verdict") or {}).get("ok", False):
        errors.append("manifest verdict.ok is not true")

    required_keys = (
        "path",
        "sha256",
        "declarations",
        "command",
        "stdout",
        "stderr",
        "axioms",
        "verdict",
    )
    for idx, entry in enumerate(entries):
        e_errs: list[str] = []
        label = f"entry[{idx}]"
        if not isinstance(entry, dict):
            e_errs.append("entry is not an object")
            entry_reports.append({"index": idx, "ok": False, "errors": e_errs})
            errors.extend(f"{label}: {e}" for e in e_errs)
            continue
        for key in required_keys:
            if key not in entry:
                e_errs.append(f"missing required key {key!r}")
        path_str = entry.get("path")
        if isinstance(path_str, str):
            p = Path(path_str)
            if not p.is_absolute():
                p = base / p
            label = f"{path_str}"
            if not p.exists():
                e_errs.append(f"file not found: {p}")
            else:
                actual_sha = file_sha256(p)
                if actual_sha != entry.get("sha256"):
                    e_errs.append(
                        f"sha256 mismatch: manifest={entry.get('sha256')} actual={actual_sha}"
                    )
                static_scan = scan_lean_file(p)
                if not static_scan["ok"]:
                    e_errs.append(f"fresh static scan failed: {static_scan['findings']} {static_scan['lex_errors']}")
        else:
            e_errs.append("path is not a string")
        decls = entry.get("declarations")
        if not isinstance(decls, list) or not all(isinstance(d, str) for d in decls) or not decls:
            e_errs.append("declarations must be a non-empty list of strings")
            decls = []
        stdout = entry.get("stdout")
        if not isinstance(stdout, str):
            e_errs.append("stdout is not a string")
            stdout = ""
        parsed = parse_print_axioms_output(stdout)
        verdict = verify_print_axioms(parsed, decls, ALLOWED_AXIOMS)
        if not verdict["ok"]:
            e_errs.extend(f"recorded stdout verification: {e}" for e in verdict["errors"])
        recorded_axioms = entry.get("axioms")
        parsed_axioms = {d: sorted(v) for d, v in parsed.get("by_declaration", {}).items()}
        if not isinstance(recorded_axioms, dict) or {
            d: sorted(v) if isinstance(v, list) else v
            for d, v in recorded_axioms.items()
        } != parsed_axioms:
            e_errs.append("recorded axioms mapping does not match recorded stdout")
        if entry.get("exit_code") != 0:
            e_errs.append(f"recorded exit_code is not 0: {entry.get('exit_code')!r}")
        if not (entry.get("verdict") or {}).get("ok", False):
            e_errs.append("recorded entry verdict.ok is not true")
        if recapture and isinstance(path_str, str) and decls:
            p = Path(path_str)
            if not p.is_absolute():
                p = base / p
            if p.exists():
                fresh = audit_one(p, decls, lean_binary=lean_binary)
                if not fresh["verdict"]["ok"]:
                    e_errs.append(f"fresh capture failed: {fresh['verdict']['errors']}")
                else:
                    if fresh["sha256"] != entry.get("sha256"):
                        e_errs.append("fresh capture sha256 differs")
                    if fresh["axioms"] != parsed_axioms:
                        e_errs.append(
                            f"fresh capture axioms differ: fresh={fresh['axioms']} recorded={parsed_axioms}"
                        )
        entry_reports.append(
            {"index": idx, "path": path_str, "ok": not e_errs, "errors": e_errs}
        )
        errors.extend(f"{label}: {e}" for e in e_errs)

    return {
        "ok": not errors,
        "errors": errors,
        "entries": entry_reports,
        "recapture": recapture,
    }


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def _dump_json(obj: Any) -> str:
    return json.dumps(obj, indent=2, ensure_ascii=False, sort_keys=False) + "\n"


def _cmd_scan(args: argparse.Namespace) -> int:
    forbidden = list(FORBIDDEN_TOKENS) + list(args.extra_forbidden or [])
    results = [scan_lean_file(p, forbidden) for p in args.paths]
    all_ok = all(r["ok"] for r in results)
    if args.json:
        print(_dump_json({"ok": all_ok, "results": results}))
    else:
        for r in results:
            status = "PASS" if r["ok"] else "FAIL"
            print(f"{status} {r['path']} sha256={r['sha256']}")
            for f in r["findings"]:
                print(f"  forbidden token {f['token']!r} at {f['line']}:{f['column']} ({f['kind']})")
            for e in r["lex_errors"]:
                print(f"  lex error at {e['line']}:{e['column']}: {e['message']}")
        print(f"STATIC SCAN {'PASSED' if all_ok else 'FAILED'}: {len(results)} file(s)")
    return 0 if all_ok else 1


def _cmd_parse(args: argparse.Namespace) -> int:
    if args.logfile == "-":
        text = sys.stdin.read()
    else:
        text = Path(args.logfile).read_text(encoding="utf-8")
    parsed = parse_print_axioms_output(text)
    verdict = verify_print_axioms(parsed, args.declaration, ALLOWED_AXIOMS)
    if args.json:
        print(_dump_json({"parsed": parsed, "verdict": verdict}))
    else:
        for stmt in parsed["statements"]:
            axs = stmt["axioms"]
            print(
                f"{stmt['declaration']}: "
                + ("no axioms" if not axs else ", ".join(axs))
            )
        status = "PASS" if verdict["ok"] else "FAIL"
        print(f"PRINT-AXIOMS {status}")
        for e in verdict["errors"]:
            print(f"  {e}")
    return 0 if verdict["ok"] else 1


def _cmd_probe(args: argparse.Namespace) -> int:
    rows = probe_lean_binaries()
    resolved = None
    try:
        resolved = resolve_lean_binary(args.lean_bin).to_dict()
    except LeanBinaryError as exc:
        resolved = {"error": str(exc)}
    out = {"probes": rows, "resolved": resolved}
    if args.json:
        print(_dump_json(out))
    else:
        for row in rows:
            print(
                f"{row['path']}: exists={row['exists']} executable={row['executable']} "
                f"version={row['version']} commit={row['commit']}"
            )
        print("RESOLVED:", resolved)
    return 0 if "path" in (resolved or {}) else 1


def _cmd_capture(args: argparse.Namespace) -> int:
    jobs: list[tuple[str, list[str]]] = []
    if args.spec:
        spec = json.loads(Path(args.spec).read_text(encoding="utf-8"))
        raw_entries = spec.get("entries", spec) if isinstance(spec, dict) else spec
        if not isinstance(raw_entries, list):
            raise SystemExit("spec must be a list or have an 'entries' list")
        for item in raw_entries:
            if not isinstance(item, dict) or "path" not in item or "declarations" not in item:
                raise SystemExit("each spec entry needs 'path' and 'declarations'")
            jobs.append((str(item["path"]), list(item["declarations"])))
    elif args.lean_file:
        if not args.declaration:
            raise SystemExit("--lean-file requires at least one --declaration")
        jobs.append((args.lean_file, list(args.declaration)))
    else:
        raise SystemExit("provide --lean-file/--declaration or --spec")

    entries: list[dict[str, Any]] = []
    for lean_file, declarations in jobs:
        entries.append(audit_one(lean_file, declarations, lean_binary=args.lean_bin))

    lean_info = None
    try:
        lean_info = resolve_lean_binary(args.lean_bin)
    except LeanBinaryError:
        pass
    manifest = build_manifest(entries, lean_info=lean_info)
    if args.out:
        out_path = Path(args.out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(_dump_json(manifest), encoding="utf-8")
    if args.quiet:
        for e in entries:
            status = "PASS" if e["verdict"]["ok"] else "FAIL"
            print(f"{status} {e['path']} axioms={e['axioms']}")
            for err in e["verdict"]["errors"]:
                print(f"  {err}")
        print(f"MANIFEST {'PASSED' if manifest['verdict']['ok'] else 'FAILED'}: {len(entries)} entry/entries")
    else:
        print(_dump_json(manifest))
    return 0 if manifest["verdict"]["ok"] else 1


def _cmd_check_manifest(args: argparse.Namespace) -> int:
    manifest = json.loads(Path(args.manifest).read_text(encoding="utf-8"))
    report = validate_manifest(
        manifest,
        base_dir=args.base,
        recapture=args.recapture,
        lean_binary=args.lean_bin,
    )
    if args.json:
        print(_dump_json(report))
    else:
        for e in report["entries"]:
            status = "PASS" if e["ok"] else "FAIL"
            print(f"{status} entry[{e['index']}] {e.get('path')}")
            for err in e["errors"]:
                print(f"  {err}")
        print(f"MANIFEST CHECK {'PASSED' if report['ok'] else 'FAILED'}")
    return 0 if report["ok"] else 1


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Static scan and Lean 4.32.2 kernel #print axioms audit for Pod-5 "
            "standalone Lean modules."
        )
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_scan = sub.add_parser("scan", help="static-scan Lean source files")
    p_scan.add_argument("paths", nargs="+")
    p_scan.add_argument("--extra-forbidden", action="append", default=[])
    p_scan.add_argument("--json", action="store_true")
    p_scan.set_defaults(func=_cmd_scan)

    p_parse = sub.add_parser("parse", help="parse and verify captured #print axioms stdout")
    p_parse.add_argument("logfile", help="stdout log file, or - for stdin")
    p_parse.add_argument("--declaration", action="append", required=True)
    p_parse.add_argument("--json", action="store_true")
    p_parse.set_defaults(func=_cmd_parse)

    p_probe = sub.add_parser("probe-lean", help="probe candidate Lean binaries/versions")
    p_probe.add_argument("--lean-bin", default=None)
    p_probe.add_argument("--json", action="store_true")
    p_probe.set_defaults(func=_cmd_probe)

    p_cap = sub.add_parser("capture", help="fresh static scan + kernel capture -> manifest")
    p_cap.add_argument("--lean-file", default=None)
    p_cap.add_argument("--declaration", action="append", default=[])
    p_cap.add_argument("--spec", default=None, help="JSON spec: [{'path':..., 'declarations':[...]}]")
    p_cap.add_argument("--out", default=None, help="write manifest JSON to this path")
    p_cap.add_argument("--lean-bin", default=None)
    p_cap.add_argument("--quiet", action="store_true")
    p_cap.set_defaults(func=_cmd_capture)

    p_chk = sub.add_parser("check-manifest", help="re-validate a v1 manifest")
    p_chk.add_argument("manifest")
    p_chk.add_argument("--base", default=".")
    p_chk.add_argument("--recapture", action="store_true")
    p_chk.add_argument("--lean-bin", default=None)
    p_chk.add_argument("--json", action="store_true")
    p_chk.set_defaults(func=_cmd_check_manifest)

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
