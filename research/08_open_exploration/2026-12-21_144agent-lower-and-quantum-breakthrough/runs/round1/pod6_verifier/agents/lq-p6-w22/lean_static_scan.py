#!/usr/bin/env python3
"""Lean 4 static token scanner and `#print axioms` output auditor (prototype, stdlib only).

Two independent pieces, both fail-closed:

1. ``scan_lean_source`` / ``scan_lean_file``: a single-pass, linear-time,
   comment/string-aware lexical scan for the exact identifier tokens
   ``sorry``, ``admit``, ``axiom``, ``native_decide``.

2. ``audit_print_axioms`` / ``parse_print_axioms``: parse real Lean 4
   ``#print axioms`` output (single-line, line-wrapped, primed and
   French-quoted names, empty axiom lists, ``does not depend on any axioms``)
   and validate every referenced axiom against the allowed kernel-axiom set
   ``{propext, Classical.choice, Quot.sound}``.

This module is a prototype for integration into
``checks/verify_lower_and_quantum.py``; it writes nothing and never invokes
Lean or a subprocess by itself.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import unicodedata
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Sequence

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

FORBIDDEN_TOKENS: frozenset[str] = frozenset(
    {"sorry", "admit", "axiom", "native_decide"}
)
ALLOWED_AXIOMS: frozenset[str] = frozenset(
    {"propext", "Classical.choice", "Quot.sound"}
)
ALLOWED_AXIOMS_TEXT: str = "{propext, Classical.choice, Quot.sound}"

# A Lean 4 char literal: one non-quote/non-backslash character, or one escape.
_CHAR_LITERAL_RE = re.compile(
    r"'(?:[^'\\\n]|\\[nrt\\'\"0]|\\x[0-9a-fA-F]{2}|\\u[0-9a-fA-F]{4})'"
)
_BLOCK_TOKEN_RE = re.compile(r"/-|-/")
_ANSI_ESCAPE_RE = re.compile(r"\x1b\[[0-9;]*[A-Za-z]")


# ---------------------------------------------------------------------------
# Static scanner
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Token:
    """An identifier token emitted by the scanner."""

    kind: str  # "ident" or "french_ident"
    text: str  # decoded identifier text (French quotes stripped)
    line: int  # 1-based line (code-point columns)
    col: int  # 1-based column
    start: int  # 0-based code-point start offset in source
    end: int  # 0-based exclusive end offset


@dataclass(frozen=True)
class Hit:
    """One exact forbidden-token occurrence in live code."""

    token: str
    line: int
    col: int
    start: int
    end: int
    form: str  # "ident" or "french_ident"


@dataclass
class ScanResult:
    ok: bool
    hits: list[Hit] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)
    tokens: list[Token] = field(default_factory=list)
    path: str | None = None

    def to_json_dict(self) -> dict:
        return {
            "path": self.path,
            "ok": self.ok,
            "hits": [
                {
                    "token": h.token,
                    "line": h.line,
                    "col": h.col,
                    "start": h.start,
                    "end": h.end,
                    "form": h.form,
                }
                for h in self.hits
            ],
            "errors": list(self.errors),
            "ident_tokens": len(self.tokens),
        }


def _is_ident_start(ch: str) -> bool:
    """Lean identifier first character: ASCII letter/underscore or Unicode letter."""
    if ch == "_":
        return True
    if ch.isascii():
        return ("A" <= ch <= "Z") or ("a" <= ch <= "z")
    return unicodedata.category(ch).startswith("L")


def _is_ident_cont(ch: str) -> bool:
    """Lean identifier continuation: letters, digits, marks, _, ', !, ?."""
    if ch in "_'!?":
        return True
    if ch.isascii():
        return ("A" <= ch <= "Z") or ("a" <= ch <= "z") or ("0" <= ch <= "9")
    cat = unicodedata.category(ch)
    # L* letters, N* numbers (incl. subscripts/superscripts), M* combining marks,
    # Pc connector punctuation.
    return cat[0] in {"L", "N", "M"} or cat == "Pc"


class _LeanScanner:
    """Single left-to-right pass over Lean source (O(N), no backtracking regex)."""

    def __init__(
        self,
        source: str,
        forbidden: frozenset[str] = FORBIDDEN_TOKENS,
        *,
        flag_french_quoted: bool = True,
    ) -> None:
        self.src = source
        self.n = len(source)
        self.forbidden = forbidden
        self.flag_french_quoted = flag_french_quoted
        self.i = 0
        self.line = 1
        self.col = 1
        self.hits: list[Hit] = []
        self.errors: list[str] = []
        self.tokens: list[Token] = []

    # -- position bookkeeping -------------------------------------------------

    def _advance_to(self, j: int) -> None:
        """Move to offset j (j >= self.i), updating 1-based line/col."""
        if j <= self.i:
            return
        seg = self.src[self.i : j]
        nl = seg.count("\n")
        if nl:
            self.line += nl
            self.col = len(seg) - seg.rfind("\n")
        else:
            self.col += len(seg)
        self.i = j

    def _error(self, line: int, col: int, message: str) -> None:
        self.errors.append(f"line {line}:{col}: {message}")

    # -- token emission -------------------------------------------------------

    def _emit_ident(self, kind: str, text: str, start: int, end: int, line: int, col: int) -> None:
        self.tokens.append(Token(kind, text, line, col, start, end))
        matched = text in self.forbidden
        if kind == "french_ident" and not self.flag_french_quoted:
            matched = False
        if matched:
            self.hits.append(Hit(text, line, col, start, end, kind))

    # -- literals and comments ------------------------------------------------

    def _skip_block_comment(self) -> None:
        start_line, start_col = self.line, self.col
        j = self.i + 2
        depth = 1
        while depth > 0:
            m = _BLOCK_TOKEN_RE.search(self.src, j)
            if m is None:
                self._advance_to(self.n)
                self._error(start_line, start_col, "unterminated block comment")
                return
            if m.group(0) == "/-":
                depth += 1
            else:
                depth -= 1
            j = m.end()
        self._advance_to(j)

    def _skip_line_comment(self) -> None:
        nl = self.src.find("\n", self.i + 2)
        self._advance_to(self.n if nl == -1 else nl)

    def _skip_plain_string(self) -> None:
        """Skip a normal `"..."` literal beginning at self.i (handles backslash escapes)."""
        start_line, start_col = self.line, self.col
        j = self.i + 1
        closed = False
        while j < self.n:
            c = self.src[j]
            if c == "\\":
                j += 2
                continue
            if c == '"':
                j += 1
                closed = True
                break
            j += 1
        if not closed:
            self._advance_to(self.n)
            self._error(start_line, start_col, "unterminated string literal")
            return
        self._advance_to(j)

    def _try_skip_raw_string(self) -> bool:
        """If `r` at self.i starts a raw string (`r"..."`, `r#"..."#`), skip it."""
        j = self.i + 1
        while j < self.n and self.src[j] == "#":
            j += 1
        if j >= self.n or self.src[j] != '"':
            return False
        hashes = j - (self.i + 1)
        start_line, start_col = self.line, self.col
        k = j + 1
        closed_end = -1
        if hashes == 0:
            q = self.src.find('"', k)
            if q != -1:
                closed_end = q + 1
        else:
            suffix = "#" * hashes
            while True:
                q = self.src.find('"', k)
                if q == -1:
                    break
                if self.src.startswith(suffix, q + 1):
                    closed_end = q + 1 + hashes
                    break
                k = q + 1
        if closed_end == -1:
            self._advance_to(self.n)
            self._error(start_line, start_col, "unterminated raw string literal")
            return True
        self._advance_to(closed_end)
        return True

    def _scan_interp_body(self) -> None:
        """Scan an interpolated string body; `{...}` regions are live code."""
        start_line, start_col = self.line, self.col
        while self.i < self.n:
            c = self.src[self.i]
            if c == "\\":
                self._advance_to(min(self.i + 2, self.n))
            elif c == '"':
                self._advance_to(self.i + 1)
                return
            elif c == "{":
                self._advance_to(self.i + 1)
                closed = self._scan_code(stop_at_rbrace=True)
                if not closed:
                    self._error(
                        start_line,
                        start_col,
                        "unterminated interpolated string (unclosed `{`)",
                    )
                    return
            else:
                self._advance_to(self.i + 1)
        self._error(start_line, start_col, "unterminated interpolated string literal")

    # -- main code loop -------------------------------------------------------

    def _scan_code(self, *, stop_at_rbrace: bool = False) -> bool:
        """Scan code. If stop_at_rbrace, return True after consuming the matching `}`."""
        brace_depth = 0
        while self.i < self.n:
            ch = self.src[self.i]

            if ch == "\x00":
                self._error(self.line, self.col, "NUL byte in source")
                self._advance_to(self.i + 1)
                continue
            if ch.isspace():
                self._advance_to(self.i + 1)
                continue

            # Comments (must be checked before generic operators/punctuation).
            if ch == "-" and self.src.startswith("--", self.i):
                self._skip_line_comment()
                continue
            if ch == "/" and self.src.startswith("/-", self.i):
                self._skip_block_comment()
                continue

            # String and character literals.
            if ch == '"':
                self._skip_plain_string()
                continue
            if ch == "'":
                m = _CHAR_LITERAL_RE.match(self.src, self.i)
                if m is not None:
                    self._advance_to(m.end())
                else:
                    self._advance_to(self.i + 1)
                continue

            # French-quoted identifier: «...» (one atomic name component).
            if ch == "«":
                end_g = self.src.find("»", self.i + 1)
                start_line, start_col, start = self.line, self.col, self.i
                if end_g == -1:
                    self._advance_to(self.n)
                    self._error(start_line, start_col, "unterminated French-quoted identifier")
                    continue
                inner = self.src[self.i + 1 : end_g]
                self._advance_to(end_g + 1)
                self._emit_ident("french_ident", inner, start, end_g + 1, start_line, start_col)
                continue

            # Raw strings: r"..." / r#"..."# / r##"..."## (no escapes/interpolation).
            if ch == "r" and self._try_skip_raw_string():
                continue

            # Identifier / keyword / interpolated-string prefix.
            if _is_ident_start(ch):
                start = self.i
                start_line, start_col = self.line, self.col
                j = self.i + 1
                while j < self.n and _is_ident_cont(self.src[j]):
                    j += 1
                text = self.src[start:j]
                self._advance_to(j)
                self._emit_ident("ident", text, start, j, start_line, start_col)
                # `s!"..."`, `m!"..."`, `f!"..."`, `println!"..."`, etc.:
                # any `ident!` immediately followed by `"` is lexed as an
                # interpolated string whose `{...}` bodies are live code.
                if (
                    text.endswith("!")
                    and self.i < self.n
                    and self.src[self.i] == '"'
                ):
                    self._advance_to(self.i + 1)  # opening quote
                    self._scan_interp_body()
                continue

            # Braces only matter when scanning an interpolation expression.
            if stop_at_rbrace:
                if ch == "{":
                    brace_depth += 1
                    self._advance_to(self.i + 1)
                    continue
                if ch == "}":
                    self._advance_to(self.i + 1)
                    if brace_depth == 0:
                        return True
                    brace_depth -= 1
                    continue

            self._advance_to(self.i + 1)

        return False

    def run(self) -> ScanResult:
        self._scan_code(stop_at_rbrace=False)
        ok = not self.hits and not self.errors
        return ScanResult(ok, self.hits, self.errors, self.tokens)


def scan_lean_source(
    source: str,
    forbidden: Iterable[str] = FORBIDDEN_TOKENS,
    *,
    flag_french_quoted: bool = True,
) -> ScanResult:
    """Scan Lean 4 source text for exact forbidden identifier tokens."""
    forbidden_set = frozenset(forbidden)
    return _LeanScanner(
        source, forbidden_set, flag_french_quoted=flag_french_quoted
    ).run()


def scan_lean_file(
    path: str | Path,
    forbidden: Iterable[str] = FORBIDDEN_TOKENS,
    *,
    flag_french_quoted: bool = True,
) -> ScanResult:
    """Read a UTF-8 Lean file strictly and scan it. Invalid UTF-8 fails closed."""
    p = Path(path)
    try:
        raw = p.read_bytes()
    except OSError as exc:
        return ScanResult(False, [], [f"read error: {exc}"], [], str(p))
    try:
        source = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        return ScanResult(False, [], [f"invalid UTF-8: {exc}"], [], str(p))
    result = scan_lean_source(
        source, forbidden, flag_french_quoted=flag_french_quoted
    )
    result.path = str(p)
    return result


# ---------------------------------------------------------------------------
# `#print axioms` output parsing / whitelist audit
# ---------------------------------------------------------------------------

# Single-quoted Lean declaration name as printed by `#print axioms`.
# Handles French-quoted segments (`'«a:b;c»'`) and primed names (`'foo''` = name `foo'`).
_NAME_SQ = r"'(?:«[^»\n]*»|[^'\n]|'(?=[^\s]))*'"
# Backtick-quoted declaration name (not emitted by Lean 4.32.2 in our probe, accepted defensively).
_NAME_BT = r"`[^`\n]+`"
_NAME_ALT = rf"(?:{_NAME_SQ}|{_NAME_BT})"

_REPORT_NONE_RE = re.compile(
    rf"^[ \t]*(?P<name>{_NAME_ALT})[ \t]+does not depend on any axioms[ \t\r]*$"
)
_REPORT_DEPENDS_HEAD_RE = re.compile(
    rf"^[ \t]*(?P<name>{_NAME_ALT})[ \t]+depends on axioms:[ \t]*\[(?P<tail>.*)$"
)


@dataclass
class AxiomViolation:
    decl: str
    disallowed: list[str]
    axioms: list[str]


@dataclass
class AxiomAudit:
    ok: bool
    parsed: dict[str, list[str]] = field(default_factory=dict)
    none_reported: list[str] = field(default_factory=list)
    violations: list[AxiomViolation] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)
    missing: list[str] = field(default_factory=list)
    unexpected: list[str] = field(default_factory=list)
    report_count: int = 0

    def to_json_dict(self) -> dict:
        return {
            "ok": self.ok,
            "report_count": self.report_count,
            "parsed": {k: list(v) for k, v in sorted(self.parsed.items())},
            "none_reported": list(self.none_reported),
            "violations": [
                {
                    "decl": v.decl,
                    "disallowed": list(v.disallowed),
                    "axioms": list(v.axioms),
                }
                for v in self.violations
            ],
            "errors": list(self.errors),
            "missing": list(self.missing),
            "unexpected": list(self.unexpected),
        }


def canonical_decl_name(quoted: str) -> str:
    """Decode `'Foo'` / `'foo''` / `'«a:b;c»'` / `` `Foo` `` / `«a:b;c»` to a canonical name.

    Outer quote marks are stripped, then French quotes are stripped from each
    dot-separated segment; dots inside French quotes are retained inside that
    segment. The transformation is idempotent on canonical names.
    """
    s = quoted.strip()
    if len(s) >= 2 and s[0] == "`" and s[-1] == "`":
        inner = s[1:-1]
    elif len(s) >= 2 and s[0] == "'" and s[-1] == "'":
        inner = s[1:-1]
    else:
        inner = s

    parts: list[str] = []
    cur: list[str] = []
    in_french = False
    for ch in inner:
        if ch == "«":
            in_french = True
            cur.append(ch)
        elif ch == "»":
            in_french = False
            cur.append(ch)
        elif ch == "." and not in_french:
            parts.append("".join(cur))
            cur = []
        else:
            cur.append(ch)
    parts.append("".join(cur))

    decoded: list[str] = []
    for part in parts:
        if len(part) >= 2 and part[0] == "«" and part[-1] == "»":
            part = part[1:-1]
        decoded.append(part)
    return ".".join(decoded)


def _split_axiom_body(body: str) -> tuple[list[str], str | None]:
    """Split `a, b, c` (possibly containing newlines) into axiom names."""
    if not body.strip():
        return [], None
    names: list[str] = []
    for item in body.split(","):
        name = item.strip()
        if not name:
            return [], f"empty axiom item in list {body!r}"
        if any(ch.isspace() for ch in name):
            return [], f"whitespace inside axiom name {name!r}"
        if "[" in name or "]" in name:
            return [], f"bracket inside axiom name {name!r}"
        names.append(name)
    return names, None


def parse_print_axioms(output: str) -> AxiomAudit:
    """Parse Lean 4 `#print axioms` output. Syntax errors are reported in `.errors`.

    This layer does not apply the whitelist; use ``audit_print_axioms`` for that.
    Duplicate reports for one declaration are merged by set union, so a later
    clean report can never mask an earlier unauthorized axiom.
    """
    text = _ANSI_ESCAPE_RE.sub("", output)
    text = text.replace("\r\n", "\n").replace("\r", "\n")
    if text.startswith("\ufeff"):
        text = text[1:]
    lines = text.split("\n")

    raw_axioms: dict[str, set[str]] = {}
    none_reported: set[str] = set()
    errors: list[str] = []
    report_count = 0
    i = 0
    nlines = len(lines)
    while i < nlines:
        line = lines[i]
        lineno = i + 1

        m_none = _REPORT_NONE_RE.match(line)
        if m_none is not None:
            name = canonical_decl_name(m_none.group("name"))
            raw_axioms.setdefault(name, set())
            none_reported.add(name)
            report_count += 1
            i += 1
            continue

        m_dep = _REPORT_DEPENDS_HEAD_RE.match(line)
        if m_dep is not None:
            name = canonical_decl_name(m_dep.group("name"))
            tail = m_dep.group("tail")
            body_parts: list[str] = []
            close = tail.find("]")
            if close != -1:
                body_parts.append(tail[:close])
                rest = tail[close + 1 :]
                if rest.strip():
                    errors.append(
                        f"line {lineno}: trailing text after `]` in #print axioms report: {rest!r}"
                    )
                    i += 1
                    continue
                i += 1
            else:
                body_parts.append(tail)
                i += 1
                found = False
                while i < nlines:
                    cont = lines[i]
                    close = cont.find("]")
                    if close != -1:
                        body_parts.append(cont[:close])
                        rest = cont[close + 1 :]
                        if rest.strip():
                            errors.append(
                                f"line {i + 1}: trailing text after `]` in wrapped #print axioms report: {rest!r}"
                            )
                        i += 1
                        found = True
                        break
                    body_parts.append(cont)
                    i += 1
                if not found:
                    errors.append(
                        f"line {lineno}: unterminated `[` in #print axioms report for {name!r}"
                    )
                    continue
            body = "\n".join(body_parts)
            names, err = _split_axiom_body(body)
            if err is not None:
                errors.append(f"line {lineno}: {err}")
                continue
            raw_axioms.setdefault(name, set()).update(names)
            report_count += 1
            continue

        # Any leftover line that mentions an axioms report is malformed or
        # uses an unsupported prefix/format: fail closed rather than ignore it.
        if "does not depend on any axioms" in line or "depends on axioms" in line:
            errors.append(f"line {lineno}: unparsed #print axioms statement: {line!r}")
        i += 1

    none_sorted = sorted(none_reported)
    return AxiomAudit(
        ok=not errors,
        parsed={k: sorted(v) for k, v in raw_axioms.items()},
        none_reported=none_sorted,
        violations=[],
        errors=errors,
        missing=[],
        unexpected=[],
        report_count=report_count,
    )


def audit_print_axioms(
    output: str,
    allowed: Iterable[str] = ALLOWED_AXIOMS,
    *,
    required: Iterable[str] = (),
    forbid_unexpected: bool = False,
    require_nonempty: bool = True,
) -> AxiomAudit:
    """Parse #print axioms output and enforce allowed-axiom whitelist + required decls.

    ``parsed`` maps canonical declaration names to sorted union of axioms.
    Any axiom not exactly in ``allowed`` is a violation; any required
    declaration absent from the output is ``missing``; malformed reports and
    zero reports (when require_nonempty) fail closed.
    """
    allowed_set = frozenset(allowed)
    report = parse_print_axioms(output)

    # Re-key (parse already canonicalized) and compute violations.
    violations: list[AxiomViolation] = []
    for decl, axioms in sorted(report.parsed.items()):
        bad = sorted(set(axioms) - allowed_set)
        if bad:
            violations.append(AxiomViolation(decl, bad, list(axioms)))

    required_norm: list[str] = []
    for req in required:
        cname = canonical_decl_name(req)
        if cname not in required_norm:
            required_norm.append(cname)
    missing = [d for d in required_norm if d not in report.parsed]
    unexpected = (
        [d for d in report.parsed if d not in set(required_norm)]
        if forbid_unexpected and required_norm
        else []
    )

    errors = list(report.errors)
    if require_nonempty and report.report_count == 0:
        errors.append("no #print axioms reports found")

    ok = (
        not errors
        and not violations
        and not missing
        and not unexpected
        and not (require_nonempty and report.report_count == 0)
    )
    return AxiomAudit(
        ok=ok,
        parsed=report.parsed,
        none_reported=report.none_reported,
        violations=violations,
        errors=errors,
        missing=missing,
        unexpected=unexpected,
        report_count=report.report_count,
    )


def parse_axiom_set(text: str) -> frozenset[str]:
    """Parse an allowed-axiom set literal such as `{propext, Classical.choice, Quot.sound}`.

    Accepts `{...}`, `[...]`, or a bare comma-separated list; whitespace and
    newlines around items are ignored. Empty `{}` / `[]` / blank -> empty set.
    Raises ValueError on empty items or whitespace embedded in a name.
    """
    t = text.strip()
    if not t:
        return frozenset()
    if (t[0] == "{" and t[-1] == "}") or (t[0] == "[" and t[-1] == "]"):
        inner = t[1:-1]
    elif t[0] in "{[," or t[-1] in "}],":
        raise ValueError(f"unbalanced axiom set literal: {text!r}")
    else:
        inner = t
    if not inner.strip():
        return frozenset()
    names: list[str] = []
    for item in inner.split(","):
        name = item.strip()
        if not name:
            raise ValueError(f"empty axiom name in set literal: {text!r}")
        if any(ch.isspace() for ch in name):
            raise ValueError(f"whitespace inside axiom name {name!r}")
        names.append(name)
    return frozenset(names)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def _cmd_scan(args: argparse.Namespace) -> int:
    results = []
    all_ok = True
    for p in args.files:
        r = scan_lean_file(p)
        results.append(r.to_json_dict())
        all_ok = all_ok and r.ok
    print(json.dumps({"ok": all_ok, "results": results}, indent=2, sort_keys=True))
    return 0 if all_ok else 1


def _read_output_file(path: str) -> str:
    if path == "-":
        return sys.stdin.read()
    return Path(path).read_text(encoding="utf-8")


def _cmd_print_axioms(args: argparse.Namespace) -> int:
    allowed = (
        parse_axiom_set(args.allowed) if args.allowed is not None else ALLOWED_AXIOMS
    )
    text = _read_output_file(args.file)
    report = audit_print_axioms(
        text,
        allowed=allowed,
        required=args.required or (),
        forbid_unexpected=args.forbid_unexpected,
        require_nonempty=not args.allow_empty_output,
    )
    print(json.dumps(report.to_json_dict(), indent=2, sort_keys=True))
    return 0 if report.ok else 1


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    p_scan = sub.add_parser("scan", help="statically scan Lean 4 source files")
    p_scan.add_argument("files", nargs="+", help="Lean 4 source file(s)")
    p_scan.set_defaults(func=_cmd_scan)

    p_ax = sub.add_parser("print-axioms", help="audit captured #print axioms output")
    p_ax.add_argument("file", help="captured stdout file, or - for stdin")
    p_ax.add_argument(
        "--allowed",
        default=None,
        help=(
            "allowed axiom set literal; default "
            + ALLOWED_AXIOMS_TEXT
        ),
    )
    p_ax.add_argument(
        "--required",
        nargs="*",
        default=None,
        help="declaration name(s) that must each be reported",
    )
    p_ax.add_argument(
        "--forbid-unexpected",
        action="store_true",
        help="fail if a report exists for a declaration outside --required",
    )
    p_ax.add_argument(
        "--allow-empty-output",
        action="store_true",
        help="do not fail merely because zero reports were parsed",
    )
    p_ax.set_defaults(func=_cmd_print_axioms)

    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
