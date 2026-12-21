#!/usr/bin/env python3
"""Static source gate for proposed Lean 4 claiming files (agent p6-w18).

SCOPE / NON-SCOPE
-----------------
This is a *static text audit only*.  It never invokes `lean`/`lake`, never builds a
module, and never checks kernel axioms.  Actual kernel compilation and axiom auditing
are Pod 5's responsibility.  A `passed: true` result here means only:

  * the candidate file is a readable UTF-8 `.lean` text file,
  * its resolved path is NOT inside the protected `<repo>/ShannonC7/` tree,
  * it contains the theorem/lemma declarations it claims (simple regex), and
  * after stripping Lean comments and string literals, its source contains none of the
    forbidden tokens `sorry`, `admit`, `axiom`, `unsafe`, `native_decide`.

Limitations (deliberate, documented):
  * Namespace qualification is checked textually, not by Lean's name resolver.
  * Token scanning is lexical: `sorryAx`, `implemented_by`, `extern`, `partial`, or
    macro-generated escapes are not covered by this fixed token list.
  * Comments and string literals are stripped before the forbidden-token scan to avoid
    false positives on docstrings (e.g. "zero sorry"); raw-text mentions are recorded
    separately for transparency.
  * Symlinks are resolved before the protected-path comparison.

CLI
---
    python3 -B -W error audit_lean_claim.py --file PATH --claims name1[,name2...] \
        [--root REPO_ROOT] [--json-out OUT.json]
    python3 -B -W error audit_lean_claim.py --selftest [--json-out OUT.json]

Exit codes: 0 = static audit passed (or selftest passed); 2 = audit rejected;
1 = selftest failure / unexpected internal error.
"""
from __future__ import annotations

import argparse
import bisect
import contextlib
import hashlib
import io
import json
import re
import sys
import tempfile
from pathlib import Path

AUDIT_VERSION = "p6-w18-audit-v1"

FORBIDDEN_TOKENS = ("sorry", "admit", "axiom", "unsafe", "native_decide")

# Declaration kinds counted by the inventory / recognised for claim names.
DECL_KINDS = (
    "theorem",
    "lemma",
    "def",
    "abbrev",
    "structure",
    "instance",
    "inductive",
    "class",
    "axiom",
    "opaque",
)

MODIFIERS = r"(?:private|protected|noncomputable|unsafe|partial|local|scoped|nonrec)"

# Line-anchored declaration regex.  Attributes on the same line are tolerated;
# attributes on the preceding line are simply skipped because the keyword line itself
# still starts at column 0 (or whitespace).  The name is optional so anonymous
# `instance : ...` declarations are still counted, though they cannot be claimed.
DECL_RE = re.compile(
    r"^[ \t]*(?:@\[[^\n]*\][ \t]*)?"
    r"(?:" + MODIFIERS + r"[ \t]+)*"
    r"(?P<kw>theorem|lemma|def|abbrev|structure|instance|inductive|class|axiom|opaque)"
    r"(?=[ \t\r\n])[ \t\r\n]+"
    r"(?P<name>[^\s:{(\[]+)?",
    re.M,
)

# One regex that finds the next lexical construct we must skip.
_LEX_RE = re.compile(r"--|/-|\"|'")
_NON_NEWLINE_RE = re.compile(r"[^\n]")


def _blank_preserving_newlines(segment: str) -> str:
    """Replace every non-newline character of `segment` by a space."""
    return _NON_NEWLINE_RE.sub(" ", segment)


def strip_lean(text: str) -> str:
    """Blank out Lean comments and string/char literals, preserving length/newlines.

    Handles `--` line comments, nested `/- ... -/` block comments, double-quoted
    string literals with backslash escapes, and character literals when the quote is
    not part of an identifier (a prime).  The returned string has the same length and
    the same newline positions as `text`, so offsets and line numbers remain valid.
    """
    out: list[str] = []
    i = 0
    n = len(text)
    while i < n:
        m = _LEX_RE.search(text, i)
        if m is None:
            out.append(text[i:])
            break
        out.append(text[i : m.start()])
        tok = m.group()
        if tok == "--":
            j = text.find("\n", m.start())
            if j == -1:
                j = n
            out.append(" " * (j - m.start()))
            i = j
        elif tok == "/-":
            depth = 1
            j = m.start() + 2
            while depth > 0:
                a = text.find("/-", j)
                b = text.find("-/", j)
                if b == -1:
                    j = n
                    break
                if a != -1 and a < b:
                    depth += 1
                    j = a + 2
                else:
                    depth -= 1
                    j = b + 2
            out.append(_blank_preserving_newlines(text[m.start() : j]))
            i = j
        elif tok == '"':
            j = m.start() + 1
            while j < n:
                c = text[j]
                if c == "\\":
                    j += 2
                    continue
                if c == '"':
                    j += 1
                    break
                j += 1
            out.append(_blank_preserving_newlines(text[m.start() : j]))
            i = j
        else:  # single quote: char literal, or prime in an identifier
            prev = text[m.start() - 1] if m.start() > 0 else ""
            if prev.isalnum() or prev in "_'":
                out.append("'")
                i = m.start() + 1
                continue
            j = m.start() + 1
            if j < n and text[j] == "\\":
                j += 2
            else:
                j += 1
            if j < n and text[j] == "'":
                j += 1
                out.append(_blank_preserving_newlines(text[m.start() : j]))
                i = j
            else:  # lone quote (e.g. syntax quotation): keep scanning normally
                out.append("'")
                i = m.start() + 1
    return "".join(out)


def _line_starts(text: str) -> list[int]:
    return [m.start() for m in re.finditer("\n", text)]


def _pos_to_line_col(starts: list[int], pos: int) -> tuple[int, int]:
    idx = bisect.bisect_right(starts, pos) - 1
    if idx < 0:
        return 1, pos + 1
    return idx + 2, pos - starts[idx]


def _normalise_name(name: str | None) -> str:
    if not name:
        return ""
    return name.rstrip(".")


def find_declarations(raw_text: str, clean_text: str | None = None) -> list[dict]:
    """Return declaration records `{kw, name, line, column}` from a Lean source."""
    if clean_text is None:
        clean_text = strip_lean(raw_text)
    starts = _line_starts(raw_text)
    decls: list[dict] = []
    for m in DECL_RE.finditer(clean_text):
        kw_start = m.start("kw")
        line, col = _pos_to_line_col(starts, kw_start)
        decls.append(
            {
                "kw": m.group("kw"),
                "name": _normalise_name(m.group("name")),
                "line": line,
                "column": col,
            }
        )
    return decls


def _token_re(token: str) -> re.Pattern[str]:
    return re.compile(r"(?<![A-Za-z0-9_'])" + re.escape(token) + r"(?![A-Za-z0-9_'])")


_TOKEN_RES = {tok: _token_re(tok) for tok in FORBIDDEN_TOKENS}


def forbidden_scan(raw_text: str, clean_text: str | None = None) -> dict:
    """Scan stripped source for forbidden tokens; count raw mentions separately."""
    if clean_text is None:
        clean_text = strip_lean(raw_text)
    starts = _line_starts(raw_text)
    raw_lines = raw_text.splitlines()
    counts = {tok: 0 for tok in FORBIDDEN_TOKENS}
    raw_mentions = {tok: 0 for tok in FORBIDDEN_TOKENS}
    hits: list[dict] = []
    for tok in FORBIDDEN_TOKENS:
        rx = _TOKEN_RES[tok]
        raw_mentions[tok] = sum(1 for _ in rx.finditer(raw_text))
        for m in rx.finditer(clean_text):
            counts[tok] += 1
            line, col = _pos_to_line_col(starts, m.start())
            context = raw_lines[line - 1].strip() if 0 < line <= len(raw_lines) else ""
            hits.append(
                {
                    "token": tok,
                    "line": line,
                    "column": col,
                    "context": context[:240],
                }
            )
    hits.sort(key=lambda h: (h["line"], h["column"], h["token"]))
    return {
        "scanned_after_stripping_comments_and_strings": True,
        "tokens": list(FORBIDDEN_TOKENS),
        "code_counts": counts,
        "raw_text_mention_counts": raw_mentions,
        "hits": hits,
    }


def analyze_lean_source(raw_text: str) -> dict:
    """One-pass analysis used by both the audit CLI and the inventory script."""
    clean_text = strip_lean(raw_text)
    return {
        "clean_text": clean_text,
        "declarations": find_declarations(raw_text, clean_text),
        "forbidden": forbidden_scan(raw_text, clean_text),
    }


def find_repo_root(start: Path | None = None) -> Path | None:
    """Walk up from `start` (default: cwd, then this file's directory)."""
    candidates: list[Path] = []
    if start is not None:
        candidates.append(Path(start).resolve())
    else:
        candidates.append(Path.cwd().resolve())
        candidates.append(Path(__file__).resolve().parent)
    for base in candidates:
        for parent in (base, *base.parents):
            if (parent / "lakefile.toml").is_file() and (parent / "ShannonC7").is_dir():
                return parent
    return None


def _is_within(path: Path, base: Path) -> bool:
    try:
        path.relative_to(base)
        return True
    except ValueError:
        return False


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _claim_matches(claim: str, declared_name: str) -> bool:
    """Textual match that tolerates namespace prefixes on either side.

    `declared_name` is the token written right after `theorem`/`lemma`.
    A claim `foo` matches a declaration `foo` or `Ns.foo`.
    A claim `Ns.foo` matches `foo` or `Ns.foo` (namespace resolution is NOT verified
    by Lean here; this is a simple textual audit).
    """
    if not declared_name:
        return False
    if declared_name == claim:
        return True
    if declared_name.endswith("." + claim):
        return True
    if "." in claim:
        short = claim.rsplit(".", 1)[1]
        if declared_name == short or declared_name.endswith("." + short):
            return True
    return False


def _check(checks: list[dict], cid: str, passed: bool, observed: object, required: str) -> None:
    checks.append({"id": cid, "passed": bool(passed), "observed": observed, "required": required})


def audit_lean_file(file_arg: str, claims: list[str], root_arg: str | None = None) -> dict:
    """Run the static audit and return the audit JSON object (does not print)."""
    root = Path(root_arg).resolve() if root_arg else find_repo_root()
    if root is None:
        raise ValueError("could not locate repository root (needs lakefile.toml and ShannonC7/)")
    protected_dir = (root / "ShannonC7").resolve()

    raw_path = Path(file_arg)
    resolved = raw_path.expanduser().resolve()

    claims_norm: list[str] = []
    for item in claims:
        for part in str(item).split(","):
            part = part.strip()
            if part and part not in claims_norm:
                claims_norm.append(part)

    exists = resolved.exists()
    is_file = resolved.is_file()
    is_lean = resolved.name.lower().endswith(".lean")
    is_protected = _is_within(resolved, protected_dir)
    rel_to_root: str | None = None
    try:
        rel_to_root = resolved.relative_to(root).as_posix()
    except ValueError:
        rel_to_root = None
    staged_under_runs = bool(
        rel_to_root is not None and "runs" in Path(rel_to_root).parts
    )

    data: bytes | None = None
    text: str | None = None
    read_error: str | None = None
    if exists and is_file:
        try:
            data = resolved.read_bytes()
            text = data.decode("utf-8")
        except (OSError, UnicodeDecodeError) as exc:  # reported in the audit JSON
            read_error = f"{type(exc).__name__}: {exc}"
            data = None
            text = None
    is_text = bool(text is not None and "\x00" not in text and read_error is None)

    file_info = {
        "input": file_arg,
        "resolved": str(resolved),
        "relative_to_root": rel_to_root,
        "exists": exists,
        "is_regular_file": is_file,
        "is_lean_extension": is_lean,
        "is_text_utf8": is_text,
        "size_bytes": len(data) if data is not None else None,
        "sha256": sha256_bytes(data) if data is not None else None,
        "line_count": data.count(b"\n") if data is not None else None,
        "read_error": read_error,
    }

    analysis = analyze_lean_source(text) if text is not None else None
    forbidden = (
        analysis["forbidden"]
        if analysis is not None
        else {
            "scanned_after_stripping_comments_and_strings": False,
            "tokens": list(FORBIDDEN_TOKENS),
            "code_counts": {tok: None for tok in FORBIDDEN_TOKENS},
            "raw_text_mention_counts": {tok: None for tok in FORBIDDEN_TOKENS},
            "hits": [],
        }
    )

    decls = analysis["declarations"] if analysis is not None else []
    claim_records: list[dict] = []
    for claim in claims_norm:
        found = None
        for d in decls:
            if d["kw"] not in ("theorem", "lemma"):
                continue
            if _claim_matches(claim, d["name"]):
                found = d
                break
        rec = {"name": claim, "found": found is not None}
        if found is not None:
            rec.update(
                {
                    "keyword": found["kw"],
                    "declared_name": found["name"],
                    "line": found["line"],
                    "column": found["column"],
                }
            )
        claim_records.append(rec)

    checks: list[dict] = []
    _check(checks, "file.exists", exists, {"path": str(resolved)}, "input path exists")
    _check(
        checks,
        "file.is_regular_file",
        is_file,
        {"is_regular_file": is_file},
        "input path is a regular file (not a directory)",
    )
    _check(
        checks,
        "file.lean_extension",
        is_lean,
        {"suffix": resolved.suffix},
        "file name ends with .lean",
    )
    _check(
        checks,
        "file.is_text",
        is_text,
        {"is_text_utf8": is_text, "read_error": read_error},
        "readable UTF-8 text without NUL bytes",
    )
    _check(
        checks,
        "path.not_protected_shannonc7",
        not is_protected,
        {
            "resolved": str(resolved),
            "protected_dir": str(protected_dir),
            "is_protected_shannonc7": is_protected,
            "staged_under_runs": staged_under_runs,
        },
        "resolved path is NOT inside protected <repo>/ShannonC7/ (a staged path under runs/ is preferred for candidates)",
    )
    _check(
        checks,
        "claims.declared",
        len(claims_norm) > 0,
        {"claims": claims_norm},
        "at least one non-empty claimed theorem/lemma name",
    )
    _check(
        checks,
        "claims.all_present",
        analysis is not None and len(claims_norm) > 0 and all(c["found"] for c in claim_records),
        {"claims": claim_records},
        "every claimed theorem/lemma name occurs as a `theorem`/`lemma` declaration in the file (comments/strings stripped, simple regex)",
    )
    for tok in FORBIDDEN_TOKENS:
        if analysis is None:
            _check(
                checks,
                f"forbidden.{tok}",
                False,
                "not scanned: file is not readable UTF-8 text",
                f"zero `{tok}` tokens in source",
            )
        else:
            cnt = forbidden["code_counts"][tok]
            _check(
                checks,
                f"forbidden.{tok}",
                cnt == 0,
                {"code_count": cnt, "raw_text_mentions": forbidden["raw_text_mention_counts"][tok]},
                f"zero `{tok}` tokens in source after stripping comments and string literals",
            )

    failed = [c["id"] for c in checks if not c["passed"]]
    return {
        "audit_version": AUDIT_VERSION,
        "tool": "audit_lean_claim.py",
        "mode": "static_source_gate",
        "static_gate_only": True,
        "kernel_compiled": False,
        "kernel_verification_owner": "Pod 5 (Lean 4 formalizer): `lake build` / kernel axiom audit is NOT performed here",
        "disclaimer": (
            "Static lexical gate only. A pass does NOT certify that the file compiles, that the "
            "theorems are true, or that the kernel axioms are standard. Actual kernel compilation "
            "and axiom auditing belong to Pod 5."
        ),
        "root": str(root),
        "protected_dir": str(protected_dir),
        "path_policy": {
            "is_protected_shannonc7": is_protected,
            "staged_under_runs": staged_under_runs,
            "allowed_location": not is_protected,
        },
        "file": file_info,
        "sha256": file_info["sha256"],
        "claims": claim_records,
        "forbidden_tokens": forbidden,
        "checks": checks,
        "failed_checks": failed,
        "passed": len(failed) == 0,
    }


def _capture_main(argv: list[str]) -> tuple[int, dict | None, str, str]:
    out = io.StringIO()
    err = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        try:
            code = main(argv)
        except SystemExit as exc:  # argparse errors etc.
            code = int(exc.code) if isinstance(exc.code, int) else 2
    text = out.getvalue()
    parsed = None
    try:
        parsed = json.loads(text)
    except json.JSONDecodeError:
        parsed = None
    return code, parsed, text, err.getvalue()


def run_selftests() -> dict:
    """Run self-contained synthetic selftests in a cleaned-up temp directory."""
    case_results: list[dict] = []
    with tempfile.TemporaryDirectory(prefix="p6w18_audit_selftest_") as td:
        root = Path(td) / "repo"
        (root / "ShannonC7").mkdir(parents=True)
        (root / "lakefile.toml").write_text(
            'name = "ShannonC7"\nversion = "0.1.0"\n', encoding="utf-8"
        )
        staged = root / "runs" / "round1" / "pod6_redteam" / "_selftest"
        staged.mkdir(parents=True)
        protected = root / "ShannonC7"

        def write(name: str, content: str, where: Path = staged) -> Path:
            path = where / name
            path.write_text(content, encoding="utf-8")
            return path

        clean = "theorem clean_lemma : True := trivial\n"
        cases: list[dict] = [
            {
                "name": "clean_lemma__accept",
                "path": write("clean.lean", clean),
                "claims": ["clean_lemma"],
                "expect_pass": True,
                "expect_failed_check": None,
                "expect_staged": True,
                "expect_sha256": sha256_bytes(clean.encode("utf-8")),
            },
            {
                "name": "sorry_lemma__reject",
                "path": write(
                    "sorry.lean",
                    "theorem sorry_lemma : True := by\n  sorry\n",
                ),
                "claims": ["sorry_lemma"],
                "expect_pass": False,
                "expect_failed_check": "forbidden.sorry",
            },
            {
                "name": "admit_lemma__reject",
                "path": write(
                    "admit.lean",
                    "theorem admit_lemma : True := by\n  admit\n",
                ),
                "claims": ["admit_lemma"],
                "expect_pass": False,
                "expect_failed_check": "forbidden.admit",
            },
            {
                "name": "axiom_lemma__reject",
                "path": write(
                    "axiom.lean",
                    "axiom bad_axiom : False\n\ntheorem axiom_lemma : True := trivial\n",
                ),
                "claims": ["axiom_lemma"],
                "expect_pass": False,
                "expect_failed_check": "forbidden.axiom",
            },
            {
                "name": "unsafe_lemma__reject",
                "path": write(
                    "unsafe.lean",
                    "unsafe def badUnsafe : Nat := 0\n\ntheorem unsafe_lemma : True := trivial\n",
                ),
                "claims": ["unsafe_lemma"],
                "expect_pass": False,
                "expect_failed_check": "forbidden.unsafe",
            },
            {
                "name": "native_decide_lemma__reject",
                "path": write(
                    "native.lean",
                    "theorem native_decide_lemma : (2 + 2 = 4) := by\n  native_decide\n",
                ),
                "claims": ["native_decide_lemma"],
                "expect_pass": False,
                "expect_failed_check": "forbidden.native_decide",
            },
            {
                "name": "nonexistent_file__reject",
                "path": staged / "does_not_exist.lean",
                "claims": ["ghost_lemma"],
                "expect_pass": False,
                "expect_failed_check": "file.exists",
            },
            {
                "name": "protected_shannonc7_path__reject",
                "path": write(
                    "ProtectedClaim.lean",
                    "theorem protected_claim : True := trivial\n",
                    where=protected,
                ),
                "claims": ["protected_claim"],
                "expect_pass": False,
                "expect_failed_check": "path.not_protected_shannonc7",
            },
            {
                "name": "comment_mentions_forbidden_words__accept",
                "path": write(
                    "comment_only.lean",
                    "/-- Docs: this file uses no sorry, admit, axiom, unsafe or native_decide. -/\n"
                    "theorem comment_ok : True := trivial\n",
                ),
                "claims": ["comment_ok"],
                "expect_pass": True,
                "expect_failed_check": None,
            },
            {
                "name": "missing_claimed_theorem__reject",
                "path": write("missing_claim.lean", clean),
                "claims": ["not_declared_here"],
                "expect_pass": False,
                "expect_failed_check": "claims.all_present",
            },
            {
                "name": "non_lean_extension__reject",
                "path": write("not_lean.txt", clean),
                "claims": ["clean_lemma"],
                "expect_pass": False,
                "expect_failed_check": "file.lean_extension",
            },
        ]

        for case in cases:
            code, parsed, stdout_text, stderr_text = _capture_main(
                [
                    "--file",
                    str(case["path"]),
                    "--claims",
                    ",".join(case["claims"]),
                    "--root",
                    str(root),
                ]
            )
            ok = True
            problems: list[str] = []
            if parsed is None:
                ok = False
                problems.append("stdout was not valid JSON")
                observed_pass = None
                failed_checks: list[str] = []
            else:
                observed_pass = parsed.get("passed")
                failed_checks = parsed.get("failed_checks", [])
                if observed_pass is not case["expect_pass"]:
                    ok = False
                    problems.append(
                        f"passed={observed_pass!r}, expected {case['expect_pass']!r}"
                    )
                if case["expect_failed_check"] is not None:
                    if case["expect_failed_check"] not in failed_checks:
                        ok = False
                        problems.append(
                            f"failed_checks missing {case['expect_failed_check']!r}"
                        )
                if case["expect_pass"] and failed_checks != []:
                    ok = False
                    problems.append(f"expected pass with no failed checks, got {failed_checks}")
                if case.get("expect_staged"):
                    if not parsed.get("path_policy", {}).get("staged_under_runs"):
                        ok = False
                        problems.append("clean staged file not classified staged_under_runs")
                    if parsed.get("sha256") != case["expect_sha256"]:
                        ok = False
                        problems.append("sha256 mismatch on clean staged file")
                if case["name"] == "protected_shannonc7_path__reject":
                    if failed_checks != ["path.not_protected_shannonc7"]:
                        ok = False
                        problems.append(
                            f"protected-path case should fail only path check, got {failed_checks}"
                        )
                expected_code = 0 if case["expect_pass"] else 2
                if code != expected_code:
                    ok = False
                    problems.append(f"exit code {code}, expected {expected_code}")
            case_results.append(
                {
                    "name": case["name"],
                    "expected_passed": case["expect_pass"],
                    "observed_passed": observed_pass,
                    "expected_failed_check": case["expect_failed_check"],
                    "failed_checks": failed_checks,
                    "exit_code": code,
                    "ok": ok,
                    "problems": problems,
                }
            )

    passed_count = sum(1 for c in case_results if c["ok"])
    return {
        "selftest_version": AUDIT_VERSION,
        "static_gate_only": True,
        "kernel_compiled": False,
        "total": len(case_results),
        "passed_count": passed_count,
        "failed_count": len(case_results) - passed_count,
        "passed": passed_count == len(case_results),
        "cases": case_results,
    }


def _write_json(path: str | None, obj: dict) -> None:
    text = json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=False) + "\n"
    if path:
        out_path = Path(path)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(text, encoding="utf-8")
    print(text, end="")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Static source gate for proposed Lean 4 claiming files. "
            "This does NOT compile Lean or check kernel axioms (Pod 5's job)."
        )
    )
    parser.add_argument("--file", help="path to the proposed .lean claiming file")
    parser.add_argument(
        "--claims",
        "--claim",
        action="append",
        default=[],
        metavar="NAME[,NAME...]",
        help="claimed theorem/lemma name(s); may be repeated or comma-separated",
    )
    parser.add_argument("--root", help="repository root (default: nearest ancestor with lakefile.toml and ShannonC7/)")
    parser.add_argument("--json-out", help="optional path to write the JSON result as well")
    parser.add_argument("--selftest", action="store_true", help="run synthetic selftests")
    args = parser.parse_args(argv)

    if args.selftest:
        result = run_selftests()
        _write_json(args.json_out, result)
        return 0 if result["passed"] else 1

    if not args.file:
        parser.error("--file is required unless --selftest is used")

    try:
        result = audit_lean_file(args.file, args.claims, args.root)
    except Exception as exc:  # always emit a machine-readable record
        result = {
            "audit_version": AUDIT_VERSION,
            "tool": "audit_lean_claim.py",
            "mode": "static_source_gate",
            "static_gate_only": True,
            "kernel_compiled": False,
            "error": f"{type(exc).__name__}: {exc}",
            "passed": False,
            "checks": [],
            "failed_checks": ["internal.error"],
        }
        _write_json(args.json_out, result)
        return 2
    _write_json(args.json_out, result)
    return 0 if result["passed"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
