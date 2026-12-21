#!/usr/bin/env python3
"""Independent Lean 4.32.2 cross-audit quick-check for Pod 5 Round-2 staging modules.

Checks performed on every ``*.lean`` file in ``runs/round2_agy/pod5_lean/staging/``
(read-only; staging files are never modified):

1. Fresh compilation via ``/opt/homebrew/bin/lean`` with exit code 0, zero error lines,
   and inspection of every warning line.
2. Lean-aware lexical stripping of ``--`` line comments, nested ``/- ... -/`` block
   comments, and string literals (preserving line numbers), followed by token checks:
   - Hard-forbidden tokens in code: ``sorry``, ``admit``, ``native_decide``,
     ``decide_native``, ``sorryAx``, ``ofReduceBool``, ``trustCompiler``,
     ``lcProof``, ``implemented_by``, ``extern``, ``csimp``.
   - Forbidden escape-hatch keywords in code: ``axiom``, ``unsafe``, ``partial``,
     ``opaque``, ``constant``, ``import``, ``set_option``, ``initialize``,
     ``builtin_initialize``, ``elab``, ``macro``, ``syntax``, ``run_cmd``, ``run_meta``.
   - Raw (unstripped) matches for ``sorry``/``admit``/``native_decide``/``axiom`` are
     also recorded so reviewers can verify they appear solely in comments/docstrings.
3. Inline ``#print axioms`` capture & verification:
   - Parses every ``#print axioms`` output emitted by the original file.
   - Verifies every axiom reported is in ``{"propext", "Classical.choice", "Quot.sound"}``
     (or empty: "does not depend on any axioms").
   - Flags forbidden axioms (``sorryAx``, ``Lean.ofReduceBool``, ``Lean.trustCompiler``)
     and any custom/unknown axiom.
4. Independent full-theorem ``#print axioms`` sweep (via ``lean --stdin``, zero temp files):
   - Extracts every declared ``theorem``/``lemma`` (and ``private``/``protected``
     variants) with its enclosing ``namespace``/``section`` stack.
   - Appends ``#print axioms <qualified_name>`` to an in-memory copy and runs ``lean --stdin``.
   - Confirms every resolved theorem depends only on standard kernel axioms and that
     every inline ``#print axioms`` output matches the independent sweep identically.
   - Separately reports inline ``#print axioms`` coverage (e.g., files with 0 inline
     ``#print axioms`` statements vs. theorems checked by the independent sweep).

Exit code is 0 iff every file passes all hard checks (compile pass, zero forbidden
tokens in code, zero external imports, zero non-standard axioms across both inline and
independent sweeps, zero inline/independent mismatches).
"""

from __future__ import annotations

import argparse
import concurrent.futures
import datetime as dt
import hashlib
import json
import re
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

DEFAULT_REPO_ROOT = Path(__file__).resolve().parents[7]
DEFAULT_STAGING_DIR = Path(__file__).resolve().parents[2] / "pod5_lean" / "staging"
DEFAULT_LEAN_BIN = Path("/opt/homebrew/bin/lean")

ALLOWED_AXIOMS = frozenset({"propext", "Classical.choice", "Quot.sound"})
FORBIDDEN_AXIOMS = frozenset({"sorryAx", "Lean.ofReduceBool", "Lean.trustCompiler"})

FORBIDDEN_CODE_TOKENS = (
    "sorry",
    "admit",
    "native_decide",
    "decide_native",
    "sorryAx",
    "ofReduceBool",
    "trustCompiler",
    "lcProof",
    "implemented_by",
    "extern",
    "csimp",
)

FORBIDDEN_KEYWORD_PATTERNS: dict[str, re.Pattern[str]] = {
    "axiom_decl": re.compile(r"(?m)^[ \t]*(?:private[ \t]+|protected[ \t]+)?axiom\b"),
    "axiom_kw": re.compile(r"\baxiom\b"),
    "unsafe": re.compile(r"\bunsafe\b"),
    "partial": re.compile(r"\bpartial\b"),
    "opaque": re.compile(r"\bopaque\b"),
    "constant": re.compile(r"(?m)^[ \t]*(?:private[ \t]+|protected[ \t]+)?constant\b"),
    "import": re.compile(r"(?m)^[ \t]*import\b"),
    "set_option": re.compile(r"(?m)^[ \t]*set_option\b"),
    "initialize": re.compile(r"\b(?:builtin_initialize|initialize)\b"),
    "elab_macro_syntax": re.compile(r"(?m)^[ \t]*(?:elab|macro|syntax|run_cmd|run_meta)\b"),
    "open_lean": re.compile(r"(?m)^[ \t]*open[ \t]+Lean\b"),
}

RAW_AUDIT_RE = re.compile(r"\b(sorry|admit|native_decide|ofReduceBool|trustCompiler|axiom)\b")

PRINT_AXIOMS_BLOCK_RE = re.compile(
    r"^'([^\n]+?)'\s+(depends on axioms:\s*\[([^\]]*)\]|does not depend on any axioms)",
    re.DOTALL | re.MULTILINE,
)
PRIVATE_PREFIX_RE = re.compile(r"^_private\.[^.]+\.\d+\.")
PRINT_AXIOMS_CMD_RE = re.compile(r"(?m)^[ \t]*#print[ \t]+axioms[ \t]+([^\s]+)")
WARNING_RE = re.compile(r"(?m)^.*:\d+:\d+:\s*warning:.*$")
UNSOUND_WARNING_RE = re.compile(
    r"\b(sorry|admit|native_decide|ofReduceBool|trustCompiler|sorryAx)\b",
    re.IGNORECASE,
)
ERROR_RE = re.compile(r"(?m)^.*:\d+:\d+:\s*error:.*$")

SCOPE_RE = re.compile(
    r"^(?P<kind>namespace|section|end|mutual)\b(?:[ \t]+(?P<name>[A-Za-z_][A-Za-z0-9_.'\u2070-\u209f]*))?"
)
DECL_RE = re.compile(
    r"^(?:@\[[^\]]*\]\s*)*(?:(private|protected|noncomputable)\s+)*(theorem|lemma)\s+([A-Za-z_][A-Za-z0-9_.'\u2070-\u209f]*)"
)


def strip_lean_comments_and_strings(source: str) -> str:
    """Replace Lean comments (nested ``/- -/`` and ``--``) and string literals with spaces.

    Newlines are preserved so line numbers remain exact.
    """
    out: list[str] = []
    n = len(source)
    i = 0
    block_depth = 0
    in_line_comment = False
    in_string = False

    while i < n:
        ch = source[i]
        nxt = source[i + 1] if i + 1 < n else ""

        if in_line_comment:
            if ch == "\n":
                in_line_comment = False
                out.append("\n")
            else:
                out.append(" ")
            i += 1
            continue

        if block_depth > 0:
            if ch == "/" and nxt == "-":
                block_depth += 1
                out.append("  ")
                i += 2
            elif ch == "-" and nxt == "/":
                block_depth -= 1
                out.append("  ")
                i += 2
            elif ch == "\n":
                out.append("\n")
                i += 1
            else:
                out.append(" ")
                i += 1
            continue

        if in_string:
            if ch == "\\" and i + 1 < n:
                out.append(" ")
                out.append("\n" if nxt == "\n" else " ")
                i += 2
            elif ch == '"':
                in_string = False
                out.append(" ")
                i += 1
            elif ch == "\n":
                out.append("\n")
                i += 1
            else:
                out.append(" ")
                i += 1
            continue

        if ch == "-" and nxt == "-":
            in_line_comment = True
            out.append("  ")
            i += 2
        elif ch == "/" and nxt == "-":
            block_depth = 1
            out.append("  ")
            i += 2
        elif ch == '"':
            in_string = True
            out.append(" ")
            i += 1
        else:
            out.append(ch)
            i += 1

    return "".join(out)


def find_line_number(text: str, offset: int) -> int:
    return text.count("\n", 0, offset) + 1


def scan_static(source: str, stripped: str) -> dict[str, Any]:
    """Scan stripped Lean code and raw source for forbidden tokens and escape hatches."""
    code_hits: dict[str, list[int]] = {}
    for tok in FORBIDDEN_CODE_TOKENS:
        pat = re.compile(rf"\b{re.escape(tok)}\b")
        lines = sorted({find_line_number(stripped, m.start()) for m in pat.finditer(stripped)})
        if lines:
            code_hits[tok] = lines

    keyword_hits: dict[str, list[int]] = {}
    for label, pat in FORBIDDEN_KEYWORD_PATTERNS.items():
        lines = sorted({find_line_number(stripped, m.start()) for m in pat.finditer(stripped)})
        if lines:
            keyword_hits[label] = lines

    raw_comment_only_hits = 0
    for m in RAW_AUDIT_RE.finditer(source):
        raw_comment_only_hits += 1

    inline_print_cmds = [m.group(1) for m in PRINT_AXIOMS_CMD_RE.finditer(stripped)]

    return {
        "forbidden_code_hits": code_hits,
        "forbidden_keyword_hits": keyword_hits,
        "raw_text_matches_count": raw_comment_only_hits,
        "inline_print_axioms_cmds": inline_print_cmds,
    }


def extract_declarations(stripped: str) -> tuple[list[dict[str, Any]], list[str]]:
    """Extract top-level/namespaced theorem & lemma declarations from stripped code."""
    stack: list[tuple[str, str]] = []
    decls: list[dict[str, Any]] = []
    warnings: list[str] = []
    pending_attr = False

    def current_namespace() -> str:
        parts = [name for kind, name in stack if kind == "namespace" and name]
        return ".".join(parts)

    for lineno, raw_line in enumerate(stripped.splitlines(), start=1):
        line = raw_line.strip()
        if not line:
            continue

        # Track standalone scope commands (column 0 in stripped source).
        if not raw_line[0].isspace():
            ms = SCOPE_RE.match(raw_line)
            if ms:
                kind = ms.group("kind")
                name = ms.group("name") or ""
                if kind == "namespace":
                    stack.append(("namespace", name))
                    continue
                if kind == "section":
                    stack.append(("section", name))
                    continue
                if kind == "mutual":
                    stack.append(("mutual", ""))
                    continue
                if kind == "end":
                    if not stack:
                        warnings.append(f"line {lineno}: unmatched 'end {name}'")
                    elif name:
                        # Pop until matching name (checking dotted suffix too).
                        found = None
                        for idx in range(len(stack) - 1, -1, -1):
                            if stack[idx][1] == name or stack[idx][1].endswith("." + name):
                                found = idx
                                break
                        if found is not None:
                            del stack[found:]
                        else:
                            warnings.append(f"line {lineno}: unmatched 'end {name}' (stack={stack})")
                            stack.pop()
                    else:
                        stack.pop()
                    continue

            if line.startswith("@[") and line.endswith("]"):
                pending_attr = True
                continue

            md = DECL_RE.match(raw_line)
            if md:
                is_private = "private" in raw_line.split(md.group(2))[0].split()
                kind = md.group(2)
                short_name = md.group(3)
                ns = current_namespace()
                full_name = f"{ns}.{short_name}" if ns else short_name
                decls.append(
                    {
                        "line": lineno,
                        "kind": kind,
                        "private": is_private,
                        "short_name": short_name,
                        "full_name": full_name,
                        "namespace": ns,
                    }
                )
                pending_attr = False
                continue

            pending_attr = False
        else:
            # Indented theorem inside a block would be unusual; keep pending_attr reset clean.
            if pending_attr:
                pending_attr = False

    if stack:
        warnings.append(f"unclosed scopes at EOF: {stack}")
    return decls, warnings


def parse_print_axioms_output(output: str) -> dict[str, list[str]]:
    """Parse Lean's ``#print axioms`` output (including line-wrapped blocks)."""
    results: dict[str, list[str]] = {}
    for m in PRINT_AXIOMS_BLOCK_RE.finditer(output):
        name = m.group(1)
        if m.group(2).startswith("does not depend"):
            axioms: list[str] = []
        else:
            raw_list = re.sub(r"\s+", " ", m.group(3)).strip()
            axioms = sorted(a.strip() for a in raw_list.split(",") if a.strip())
        results[name] = axioms
    return results


def normalize_decl_name(name: str) -> str:
    """Strip Lean's internal ``_private.<mod>.<idx>.`` prefix when matching queries."""
    return PRIVATE_PREFIX_RE.sub("", name)


def audit_axiom_map(axioms_by_decl: dict[str, list[str]]) -> dict[str, Any]:
    """Classify axioms across all parsed ``#print axioms`` entries."""
    unique_axioms: set[str] = set()
    forbidden_hits: dict[str, list[str]] = {}
    unknown_hits: dict[str, list[str]] = {}
    zero_axiom_count = 0

    for decl, ax_list in axioms_by_decl.items():
        if not ax_list:
            zero_axiom_count += 1
        for ax in ax_list:
            unique_axioms.add(ax)
            if ax in FORBIDDEN_AXIOMS:
                forbidden_hits.setdefault(decl, []).append(ax)
            elif ax not in ALLOWED_AXIOMS:
                unknown_hits.setdefault(decl, []).append(ax)

    return {
        "checked_count": len(axioms_by_decl),
        "zero_axiom_count": zero_axiom_count,
        "unique_axioms": sorted(unique_axioms),
        "forbidden_hits": forbidden_hits,
        "unknown_hits": unknown_hits,
        "clean": not forbidden_hits and not unknown_hits,
    }


def run_lean(lean_bin: Path, target: list[str], timeout: int, stdin_text: str | None = None) -> tuple[int, str, str, float]:
    t0 = time.monotonic()
    proc = subprocess.run(
        [str(lean_bin), *target],
        input=stdin_text,
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )
    elapsed = time.monotonic() - t0
    return proc.returncode, proc.stdout, proc.stderr, elapsed


def audit_one_file(lean_path: Path, lean_bin: Path, timeout: int, sweep_all: bool) -> dict[str, Any]:
    raw_bytes = lean_path.read_bytes()
    sha256 = hashlib.sha256(raw_bytes).hexdigest()
    source = raw_bytes.decode("utf-8")
    stripped = strip_lean_comments_and_strings(source)
    line_count = source.count("\n") + (0 if source.endswith("\n") or not source else 1)

    static = scan_static(source, stripped)
    decls, scope_warnings = extract_declarations(stripped)

    # 1. Direct compilation of untouched staging file.
    rc, stdout, stderr, compile_s = run_lean(lean_bin, [str(lean_path)], timeout)
    combined = stdout + ("\n" if stdout and stderr else "") + stderr
    warnings = WARNING_RE.findall(combined)
    unsound_warnings = [w for w in warnings if UNSOUND_WARNING_RE.search(w)]
    errors = ERROR_RE.findall(combined)
    inline_axioms = parse_print_axioms_output(stdout)
    inline_audit = audit_axiom_map(inline_axioms)

    # 2. Independent full-theorem #print axioms sweep via lean --stdin (never touches disk).
    sweep_result: dict[str, Any] | None = None
    mismatches: list[dict[str, Any]] = []
    if sweep_all and rc == 0:
        query_names = [d["full_name"] for d in decls]
        if query_names:
            suffix_lines = ["", "-- r2_p6_w17 independent #print axioms sweep"]
            for qn in query_names:
                suffix_lines.append(f"#print axioms {qn}")
            augmented = source + "\n" + "\n".join(suffix_lines) + "\n"
            s_rc, s_out, s_err, s_elapsed = run_lean(lean_bin, ["--stdin"], timeout, stdin_text=augmented)
            s_combined = s_out + ("\n" if s_out and s_err else "") + s_err
            s_errors = ERROR_RE.findall(s_combined)
            s_axioms = parse_print_axioms_output(s_out)
            s_audit = audit_axiom_map(s_axioms)

            # Match every declared theorem against sweep output (normalizing _private prefixes).
            s_axioms_norm = {normalize_decl_name(k): v for k, v in s_axioms.items()}
            missing_decls = [qn for qn in query_names if qn not in s_axioms_norm]

            # Cross-check every inline #print axioms line against the independent sweep.
            for decl_name, inline_ax in sorted(inline_axioms.items()):
                norm_name = normalize_decl_name(decl_name)
                if norm_name not in s_axioms_norm:
                    mismatches.append(
                        {"decl": decl_name, "inline": inline_ax, "sweep": None, "reason": "missing_in_sweep"}
                    )
                elif s_axioms_norm[norm_name] != inline_ax:
                    mismatches.append(
                        {"decl": decl_name, "inline": inline_ax, "sweep": s_axioms_norm[norm_name], "reason": "axiom_diff"}
                    )

            sweep_result = {
                "exit_code": s_rc,
                "elapsed_s": round(s_elapsed, 3),
                "queried_theorems": len(query_names),
                "resolved_theorems": len(query_names) - len(missing_decls),
                "missing_theorems": missing_decls,
                "error_count": len(s_errors),
                "errors_sample": s_errors[:10],
                "axiom_summary": s_audit,
                "axioms_by_decl": s_axioms_norm,
            }

    inline_cmds_count = len(static["inline_print_axioms_cmds"])
    inline_matches_cmd_count = inline_audit["checked_count"] == inline_cmds_count
    inline_covered_names = {normalize_decl_name(k) for k in inline_axioms.keys()}
    all_decl_names = {d["full_name"] for d in decls}
    uncovered_inline_count = len(all_decl_names - inline_covered_names)

    hard_pass = (
        rc == 0
        and len(errors) == 0
        and len(unsound_warnings) == 0
        and len(static["forbidden_code_hits"]) == 0
        and len(static["forbidden_keyword_hits"]) == 0
        and inline_audit["clean"]
        and inline_matches_cmd_count
        and len(mismatches) == 0
        and (
            sweep_result is None
            or (
                sweep_result["exit_code"] == 0
                and sweep_result["error_count"] == 0
                and len(sweep_result["missing_theorems"]) == 0
                and sweep_result["axiom_summary"]["clean"]
            )
        )
    )

    # Compact axioms list for JSON readability (store full per-theorem map summary counts).
    sweep_compact = None
    if sweep_result is not None:
        nonempty_decls = {k: v for k, v in sweep_result["axioms_by_decl"].items() if v}
        sweep_compact = {
            "exit_code": sweep_result["exit_code"],
            "elapsed_s": sweep_result["elapsed_s"],
            "queried_theorems": sweep_result["queried_theorems"],
            "resolved_theorems": sweep_result["resolved_theorems"],
            "missing_theorems": sweep_result["missing_theorems"],
            "error_count": sweep_result["error_count"],
            "errors_sample": sweep_result["errors_sample"],
            "axiom_summary": sweep_result["axiom_summary"],
            "nonempty_axiom_theorems": nonempty_decls,
        }

    return {
        "file": lean_path.name,
        "sha256": sha256,
        "bytes": len(raw_bytes),
        "lines": line_count,
        "compile": {
            "exit_code": rc,
            "elapsed_s": round(compile_s, 3),
            "error_count": len(errors),
            "errors": errors,
            "warning_count": len(warnings),
            "unsound_warning_count": len(unsound_warnings),
            "warnings": warnings,
        },
        "static_scan": static,
        "declarations": {
            "theorem_or_lemma_count": len(decls),
            "private_count": sum(1 for d in decls if d["private"]),
            "scope_warnings": scope_warnings,
        },
        "inline_axioms": {
            "cmd_count": inline_cmds_count,
            "parsed_count": inline_audit["checked_count"],
            "cmd_count_matches_parsed": inline_matches_cmd_count,
            "uncovered_declared_theorems": uncovered_inline_count,
            "summary": inline_audit,
            "entries": inline_axioms,
        },
        "independent_sweep": sweep_compact,
        "inline_vs_sweep_mismatches": mismatches,
        "passed": hard_pass,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Independent Lean 4.32.2 cross-audit for Pod 5 staging files.")
    parser.add_argument("--staging-dir", type=Path, default=DEFAULT_STAGING_DIR)
    parser.add_argument("--lean-bin", type=Path, default=DEFAULT_LEAN_BIN)
    parser.add_argument("--timeout", type=int, default=180)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--no-sweep", action="store_true", help="Skip appended full-theorem #print axioms sweep.")
    parser.add_argument("--json-out", type=Path, default=Path(__file__).resolve().parent / "output.json")
    args = parser.parse_args()

    staging_dir: Path = args.staging_dir.resolve()
    lean_bin: Path = args.lean_bin
    if not staging_dir.is_dir():
        print(f"ERROR: staging directory not found: {staging_dir}", file=sys.stderr)
        return 2
    if not lean_bin.is_file():
        print(f"ERROR: lean binary not found: {lean_bin}", file=sys.stderr)
        return 2

    ver_rc, ver_out, ver_err, _ = run_lean(lean_bin, ["--version"], timeout=15)
    lean_version = (ver_out or ver_err).strip().splitlines()[0] if (ver_out or ver_err) else f"rc={ver_rc}"

    lean_files = sorted(staging_dir.glob("*.lean"))
    if not lean_files:
        print(f"ERROR: no *.lean files found in {staging_dir}", file=sys.stderr)
        return 2

    t_start = time.monotonic()
    results_by_name: dict[str, dict[str, Any]] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
        futs = {
            pool.submit(audit_one_file, p, lean_bin, args.timeout, not args.no_sweep): p.name
            for p in lean_files
        }
        for fut in concurrent.futures.as_completed(futs):
            name = futs[fut]
            res = fut.result()
            results_by_name[name] = res
            status = "PASS" if res["passed"] else "FAIL"
            sw = res["independent_sweep"]
            sw_txt = (
                f"sweep={sw['resolved_theorems']}/{sw['queried_theorems']} ax={sw['axiom_summary']['unique_axioms']}"
                if sw
                else "sweep=skipped"
            )
            print(
                f"[{status}] {name:28s} lines={res['lines']:4d} "
                f"t={res['compile']['elapsed_s']:5.2f}s warn={res['compile']['warning_count']} "
                f"inline_ax={res['inline_axioms']['parsed_count']:2d}/{res['declarations']['theorem_or_lemma_count']:3d} "
                f"{sw_txt}"
            )

    results = [results_by_name[p.name] for p in lean_files]
    total_elapsed = round(time.monotonic() - t_start, 3)

    all_inline_axioms = sorted({ax for r in results for ax in r["inline_axioms"]["summary"]["unique_axioms"]})
    all_sweep_axioms = sorted(
        {
            ax
            for r in results
            if r["independent_sweep"] is not None
            for ax in r["independent_sweep"]["axiom_summary"]["unique_axioms"]
        }
    )

    files_with_zero_inline_axioms = [r["file"] for r in results if r["inline_axioms"]["cmd_count"] == 0]
    total_theorems = sum(r["declarations"]["theorem_or_lemma_count"] for r in results)
    total_inline_cmds = sum(r["inline_axioms"]["cmd_count"] for r in results)
    total_inline_parsed = sum(r["inline_axioms"]["parsed_count"] for r in results)
    total_sweep_queried = sum(
        r["independent_sweep"]["queried_theorems"] for r in results if r["independent_sweep"] is not None
    )
    total_sweep_resolved = sum(
        r["independent_sweep"]["resolved_theorems"] for r in results if r["independent_sweep"] is not None
    )
    total_sweep_zero_ax = sum(
        r["independent_sweep"]["axiom_summary"]["zero_axiom_count"]
        for r in results
        if r["independent_sweep"] is not None
    )
    total_warnings = sum(r["compile"]["warning_count"] for r in results)
    total_unsound_warnings = sum(r["compile"]["unsound_warning_count"] for r in results)
    total_mismatches = sum(len(r["inline_vs_sweep_mismatches"]) for r in results)
    passed_count = sum(1 for r in results if r["passed"])
    failed_files = [r["file"] for r in results if not r["passed"]]

    report: dict[str, Any] = {
        "audit_agent": "r2_p6_w17",
        "pod": "pod6_redteam",
        "timestamp_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "lean_bin": str(lean_bin),
        "lean_version": lean_version,
        "staging_dir": str(staging_dir.relative_to(DEFAULT_REPO_ROOT))
        if staging_dir.is_relative_to(DEFAULT_REPO_ROOT)
        else str(staging_dir),
        "allowed_axioms": sorted(ALLOWED_AXIOMS),
        "forbidden_axioms": sorted(FORBIDDEN_AXIOMS),
        "forbidden_code_tokens": list(FORBIDDEN_CODE_TOKENS),
        "sweep_enabled": not args.no_sweep,
        "summary": {
            "total_files": len(results),
            "passed_files": passed_count,
            "failed_files": len(failed_files),
            "failed_file_names": failed_files,
            "total_lines": sum(r["lines"] for r in results),
            "total_bytes": sum(r["bytes"] for r in results),
            "total_warnings": total_warnings,
            "total_unsound_warnings": total_unsound_warnings,
            "total_theorems_declared": total_theorems,
            "total_inline_print_axioms_cmds": total_inline_cmds,
            "total_inline_print_axioms_parsed": total_inline_parsed,
            "files_with_zero_inline_print_axioms": files_with_zero_inline_axioms,
            "total_sweep_theorems_queried": total_sweep_queried,
            "total_sweep_theorems_resolved": total_sweep_resolved,
            "total_sweep_zero_axiom_theorems": total_sweep_zero_ax,
            "total_inline_vs_sweep_mismatches": total_mismatches,
            "unique_inline_axioms": all_inline_axioms,
            "unique_sweep_axioms": all_sweep_axioms,
            "all_passed": len(failed_files) == 0,
            "elapsed_s": total_elapsed,
        },
        "files": results,
    }

    args.json_out.parent.mkdir(parents=True, exist_ok=True)
    args.json_out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    print("-" * 92)
    print(
        f"TOTAL: {passed_count}/{len(results)} PASS | lines={report['summary']['total_lines']} | "
        f"warn={total_warnings} | inline_ax={total_inline_parsed}/{total_theorems} | "
        f"sweep={total_sweep_resolved}/{total_sweep_queried} (zero_ax={total_sweep_zero_ax}) | "
        f"mismatches={total_mismatches} | elapsed={total_elapsed:.2f}s"
    )
    print(f"unique_inline_axioms={all_inline_axioms} | unique_sweep_axioms={all_sweep_axioms}")
    if files_with_zero_inline_axioms:
        print(f"files_with_zero_inline_print_axioms={files_with_zero_inline_axioms}")
    if failed_files:
        print(f"FAILED: {failed_files}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
