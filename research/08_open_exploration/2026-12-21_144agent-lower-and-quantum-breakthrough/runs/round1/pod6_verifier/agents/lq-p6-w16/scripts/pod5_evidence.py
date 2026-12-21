#!/usr/bin/env python3
"""Pod-5 standalone Lean 4.32.2 evidence emitter and independent verifier.

Scope: Init-only standalone Lean modules compiled with the pinned toolchain
`leanprover/lean4:v4.32.2` (commit f3b06c705e6c85f5314019d5d3baab0fec5b580c).
The kernel `#print axioms` result is the authority; static scanning is
defense-in-depth.  This module never executes the `lean_command` recorded in a
manifest: it copies the source into an isolated temporary directory (after
SHA-256 verification), appends its own `#print axioms` commands, and runs the
pinned binary itself.

Run with:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/pod5_evidence.py <command> ...

Commands:
  emit      Build a canonical manifest + raw captures for one Lean source file.
  verify    Independently re-verify an existing manifest (or a directory of
            manifests with --manifest-dir).
  selftest  Deterministic positive/negative self-tests (uses a temp dir only).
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
from pathlib import Path
from typing import Any

SCHEMA_ID = "pod5-lean-evidence/1"
EXPECTED_TOOLCHAIN = "leanprover/lean4:v4.32.2"
EXPECTED_SHORT_VERSION = "4.32.2"
EXPECTED_COMMIT = "f3b06c705e6c85f5314019d5d3baab0fec5b580c"
EXPECTED_BIN_SHA256 = (
    "1b370cfcbf44e80d1b004ab1b1ab9a4c73951f9f7c242140bcff9bc577576554"
)
DEFAULT_LEAN = (
    Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.32.2" / "bin" / "lean"
)
ALLOWED_AXIOMS = frozenset({"propext", "Classical.choice", "Quot.sound"})

# Plain-name declarations only: unicode word chars, dot, apostrophe.  This
# excludes whitespace/newlines/guillemets/semicolons so a manifest declaration
# can never inject a second Lean command into the appended `#print axioms` line.
DECL_RE = re.compile(r"^[\w][\w'.]*$", re.UNICODE)
MODULE_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")
HEX64_RE = re.compile(r"^[0-9a-f]{64}$")
BASENAME_RE = re.compile(r"^[A-Za-z0-9_.-]+\.lean$")
INIT_IMPORT_RE = re.compile(r"^Init(?:\.[A-Za-z0-9_]+)*$")

AXIOM_NONE_RE = re.compile(r"^'(?P<name>.+)' does not depend on any axioms$", re.DOTALL)
AXIOM_DEP_RE = re.compile(
    r"^'(?P<name>.+)' depends on axioms: \[(?P<body>.*)\]$", re.DOTALL
)
PLAIN_AXIOM_START_RE = re.compile(
    r"(?m)^'(?P<name>[^\n]+)' "
    r"(?P<tail>does not depend on any axioms|depends on axioms: \[)"
)
PLAIN_DIAG_RE = re.compile(
    r"(?m)^(?P<loc>.+?):(?P<line>\d+):(?P<col>\d+): "
    r"(?P<sev>error|warning|information)(?:\((?P<kind>[^)]*)\))?: "
)

# Static defense-in-depth blocklist (identifier-word tokens, checked after
# comments/strings are blanked).  Mirrors the pure-kernel policy of
# scripts/verify_axioms.sh, trimmed to standalone Init-only modules.
FORBIDDEN_WORD_TOKENS = [
    "sorry",
    "admit",
    "sorryAx",
    "axiom",
    "unsafe",
    "partial",
    "implemented_by",
    "extern",
    "csimp",
    "native_decide",
    "bv_decide",
    "ofReduceBool",
    "ofReduceNat",
    "trustCompiler",
    "skipKernelTC",
    "by_elab",
    "by_elabq",
    "run_cmd",
    "run_elab",
    "run_meta",
    "run_tac",
    "run_tacq",
    "run_io",
    "initialize",
    "builtin_initialize",
    "macro",
    "macro_rules",
    "syntax",
    "elab",
    "elab_rules",
    "declare_syntax_cat",
    "simproc",
    "addDecl",
    "addDeclCore",
    "addAndCompile",
    "addAsAxiom",
    "addDeclWithoutChecking",
    "mkSorry",
    "evalExpr",
    "evalConst",
    "dbg_trace",
    "dbgTrace",
    "prelude",
    "leading_parser",
    "trailing_parser",
]
FORBIDDEN_WORD_RE = re.compile(
    r"(?<![A-Za-z0-9_'])(?P<tok>"
    + "|".join(sorted((re.escape(t) for t in FORBIDDEN_WORD_TOKENS), key=len, reverse=True))
    + r")(?![A-Za-z0-9_'])"
)
FORBIDDEN_HASH_TOKENS = ["#eval", "#eval!", "#exit", "#guard_msgs", "#guard_panic", "#info_trees"]
FORBIDDEN_HASH_RE = re.compile(
    r"(?<![A-Za-z0-9_'])(?P<tok>"
    + "|".join(re.escape(t) for t in sorted(FORBIDDEN_HASH_TOKENS, key=len, reverse=True))
    + r")(?![A-Za-z0-9_])"
)
FORBIDDEN_OPTION_RE = re.compile(
    r"(?<![A-Za-z0-9_'])set_option[ \t]+"
    r"(?P<opt>(?:debug|compiler|sat|bootstrap|internal|interpreter|aesop)\.[A-Za-z0-9_.]+"
    r"|warn\.sorry|trace\.profiler\.[A-Za-z0-9_.]+)"
)


class EvidenceError(Exception):
    """Verification failure with a short machine-readable code."""

    def __init__(self, code: str, message: str):
        super().__init__(f"{code}: {message}")
        self.code = code
        self.message = message


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def is_int(x: Any) -> bool:
    return type(x) is int


def _safe_rel_path(p: Any) -> bool:
    if not isinstance(p, str) or not p or "\x00" in p or "\\" in p:
        return False
    if p.startswith("/") or p.startswith("~"):
        return False
    parts = p.split("/")
    if any(part in ("", ".", "..") for part in parts):
        return False
    return True


def _resolve_under(root: Path, rel: str) -> Path:
    """Resolve a validated relative POSIX path, refusing symlink escapes."""
    root_real = root.resolve()
    cand = (root_real / rel).resolve()
    if not cand.is_relative_to(root_real):
        raise EvidenceError("path_escape", f"{rel!r} escapes root {root_real}")
    return cand


def _lean_env(tmpdir: Path) -> dict[str, str]:
    """Sanitized environment: no LEAN_PATH / ELAN_TOOLCHAIN inherited."""
    return {
        "HOME": os.environ.get("HOME", ""),
        "PATH": "/usr/bin:/bin",
        "TMPDIR": str(tmpdir),
        "LANG": "en_US.UTF-8",
        "LC_ALL": "en_US.UTF-8",
    }


def lean_identity(lean_bin: Path) -> dict[str, str]:
    if not lean_bin.is_file():
        raise EvidenceError("lean_binary_missing", f"not found: {lean_bin}")

    def run(args: list[str]) -> str:
        proc = subprocess.run(
            [str(lean_bin), *args], capture_output=True, text=True, check=False
        )
        if proc.returncode != 0:
            raise EvidenceError(
                "lean_identity_failed",
                f"lean {' '.join(args)} exited {proc.returncode}: {proc.stderr.strip()}",
            )
        return proc.stdout.strip()

    version_line = run(["--version"])
    short = run(["--short-version"])
    commit = run(["--githash"])
    if short != EXPECTED_SHORT_VERSION:
        raise EvidenceError(
            "wrong_lean_version", f"expected {EXPECTED_SHORT_VERSION}, got {short!r}"
        )
    if commit != EXPECTED_COMMIT:
        raise EvidenceError(
            "wrong_lean_commit", f"expected {EXPECTED_COMMIT}, got {commit!r}"
        )
    if "Lean (version 4.32.2" not in version_line:
        raise EvidenceError("unexpected_version_line", version_line)
    return {
        "toolchain": EXPECTED_TOOLCHAIN,
        "version": EXPECTED_SHORT_VERSION,
        "commit": commit,
        "binary": str(lean_bin),
        "binary_sha256": sha256_file(lean_bin),
        "version_line": version_line,
    }


# ---------------------------------------------------------------------------
# Parsing `#print axioms` output
# ---------------------------------------------------------------------------


def parse_axiom_data(data: str) -> dict[str, Any]:
    """Parse one Lean message `data` string (`#print axioms` output).

    Returns {"ok": bool, "name": str|None, "axioms": list[str], "error": str|None}.
    Handles wrapped multi-line lists: Lean 4.32.2 prints long lists as
    `'t_many' depends on axioms: [ax_alpha,\n ax_beta,\n ... ]`.
    """
    s = data.strip()
    m = AXIOM_NONE_RE.fullmatch(s)
    if m:
        return {"ok": True, "name": m.group("name"), "axioms": [], "error": None, "kind": "none"}
    m = AXIOM_DEP_RE.fullmatch(s)
    if m:
        body = m.group("body").strip()
        if body == "":
            return {"ok": True, "name": m.group("name"), "axioms": [], "error": None, "kind": "depends"}
        raw = re.split(r",\s*", body)
        axioms: list[str] = []
        for tok in raw:
            tok = tok.strip()
            # Tokens may legitimately be guillemet names with spaces, but
            # never brackets or newlines; wrapped tokens were already stripped.
            if not tok or "[" in tok or "]" in tok or "\n" in tok:
                return {
                    "ok": False,
                    "name": m.group("name"),
                    "axioms": [],
                    "error": f"malformed axiom token {tok!r}",
                    "kind": "depends",
                }
            axioms.append(tok)
        return {"ok": True, "name": m.group("name"), "axioms": axioms, "error": None, "kind": "depends"}
    if "depends on axioms" in s:
        return {"ok": False, "name": None, "axioms": [], "error": "does not match axiom grammar", "kind": None}
    return {"ok": False, "name": None, "axioms": [], "error": "not an axiom message", "kind": None}


def parse_json_messages(stdout_bytes: bytes) -> list[dict[str, Any]]:
    """Parse Lean `--json` stdout: exactly one JSON object per non-empty line."""
    text = stdout_bytes.decode("utf-8", errors="replace")
    msgs: list[dict[str, Any]] = []
    for lineno, line in enumerate(text.splitlines(), 1):
        if not line.strip():
            continue
        try:
            obj = json.loads(line)
        except json.JSONDecodeError as exc:
            raise EvidenceError("json_parse", f"stdout line {lineno}: {exc}") from exc
        if not isinstance(obj, dict):
            raise EvidenceError("json_parse", f"stdout line {lineno}: not an object")
        for key in ("severity", "data", "pos", "kind"):
            if key not in obj:
                raise EvidenceError("json_shape", f"stdout line {lineno}: missing {key!r}")
        if obj["severity"] not in ("information", "warning", "error"):
            raise EvidenceError("json_shape", f"stdout line {lineno}: bad severity {obj['severity']!r}")
        if not isinstance(obj["data"], str):
            raise EvidenceError("json_shape", f"stdout line {lineno}: data not a string")
        pos = obj.get("pos")
        if not isinstance(pos, dict) or not is_int(pos.get("line")):
            raise EvidenceError("json_shape", f"stdout line {lineno}: bad pos")
        msgs.append(obj)
    return msgs


def parse_plain_axiom_messages(text: str) -> list[dict[str, Any]]:
    """Parse plain (non-JSON) Lean stdout for all `#print axioms` messages.

    Scans for a line-start `'name' does not depend on any axioms` or
    `'name' depends on axioms: [` and, in the latter case, consumes through the
    matching closing `]` (lists may wrap across lines).  Other diagnostic text
    is ignored; callers also run error/warning detection separately.
    """
    out: list[dict[str, Any]] = []
    pos = 0
    while True:
        m = PLAIN_AXIOM_START_RE.search(text, pos)
        if not m:
            break
        name = m.group("name")
        tail = m.group("tail")
        if tail == "does not depend on any axioms":
            out.append({"name": name, "axioms": [], "ok": True})
            pos = m.end()
        else:
            # tail ends with '['; consume through the next ']'
            bracket = m.end()
            close = text.find("]", bracket)
            if close == -1:
                out.append({"name": name, "axioms": [], "ok": False})
                break
            body = text[bracket:close].strip()
            axioms = [t.strip() for t in re.split(r",\s*", body) if t.strip()] if body else []
            out.append({"name": name, "axioms": axioms, "ok": True})
            pos = close + 1
    return out


# ---------------------------------------------------------------------------
# Static source scan (defense-in-depth; kernel output remains authoritative)
# ---------------------------------------------------------------------------


def strip_lean_comments_strings(src: str) -> str:
    """Blank comments, string/char literals and raw strings, preserving newlines.

    Handles `--` line comments, nested `/- ... -/` block comments, standard
    `"..."` strings with backslash escapes, `r"..."` / `r#"..."#` raw strings,
    and simple `'c'` / `'\\n'` char literals.  This is a scanner, not a Lean
    parser; exotic syntax is covered by the kernel `#print axioms` authority.
    """
    n = len(src)
    out = list(src)

    def blank(lo: int, hi: int) -> None:
        for k in range(lo, min(hi, n)):
            if out[k] != "\n":
                out[k] = " "

    i = 0
    while i < n:
        if src.startswith("--", i):
            j = src.find("\n", i)
            if j == -1:
                j = n
            blank(i, j)
            i = j
            continue
        if src.startswith("/-", i):
            depth = 1
            j = i + 2
            while j < n and depth > 0:
                if src.startswith("/-", j):
                    depth += 1
                    j += 2
                elif src.startswith("-/", j):
                    depth -= 1
                    j += 2
                else:
                    j += 1
            blank(i, j)
            i = j
            continue
        c = src[i]
        # Raw string: r"..." or r#"..."# (also R variants)
        if c in "rR":
            k = i + 1
            hashes = 0
            while k < n and src[k] == "#":
                hashes += 1
                k += 1
            if k < n and src[k] == '"':
                k += 1
                end_marker = '"' + "#" * hashes
                e = src.find(end_marker, k)
                if e == -1:
                    e = n
                else:
                    e += len(end_marker)
                blank(i, e)
                i = e
                continue
        if c == '"':
            j = i + 1
            while j < n:
                if src[j] == "\\":
                    j += 2
                elif src[j] == '"':
                    j += 1
                    break
                else:
                    j += 1
            blank(i, min(j, n))
            i = j
            continue
        if c == "'":
            # Simple char literal: 'x' or '\x' (not identifier primes like foo')
            if i + 2 < n and src[i + 1] != "\\" and src[i + 2] == "'" and src[i + 1] != "'":
                blank(i, i + 3)
                i += 3
                continue
            if i + 3 < n and src[i + 1] == "\\" and src[i + 3] == "'":
                blank(i, i + 4)
                i += 4
                continue
        i += 1
    return "".join(out)


def static_scan(src: str) -> dict[str, Any]:
    stripped = strip_lean_comments_strings(src)
    imports: list[str] = []
    import_issues: list[dict[str, Any]] = []
    for m in re.finditer(r"(?m)^[ \t]*import[ \t]+([^\s]+)[ \t]*$", stripped):
        target = m.group(1)
        line = stripped.count("\n", 0, m.start()) + 1
        imports.append(target)
        if not INIT_IMPORT_RE.match(target):
            import_issues.append(
                {"code": "import_not_init", "token": target, "line": line}
            )
    for m in re.finditer(r"(?m)^[ \t]*import\b", stripped):
        line = stripped.count("\n", 0, m.start()) + 1
        # If the line did not match the strict single-token form, flag it.
        line_text = stripped[m.start(): stripped.find("\n", m.start()) if stripped.find("\n", m.start()) != -1 else len(stripped)]
        if not re.fullmatch(r"[ \t]*import[ \t]+[A-Za-z0-9_.]+[ \t]*", line_text):
            import_issues.append(
                {"code": "import_malformed", "token": line_text.strip(), "line": line}
            )
    violations: list[dict[str, Any]] = []
    for m in FORBIDDEN_WORD_RE.finditer(stripped):
        line = stripped.count("\n", 0, m.start()) + 1
        violations.append({"code": "forbidden_token", "token": m.group("tok"), "line": line})
    for m in FORBIDDEN_HASH_RE.finditer(stripped):
        line = stripped.count("\n", 0, m.start()) + 1
        violations.append({"code": "forbidden_token", "token": m.group("tok"), "line": line})
    for m in FORBIDDEN_OPTION_RE.finditer(stripped):
        line = stripped.count("\n", 0, m.start()) + 1
        violations.append(
            {"code": "forbidden_option", "token": m.group("opt"), "line": line}
        )
    return {
        "imports": imports,
        "import_issues": import_issues,
        "violations": violations,
        "ok": not import_issues and not violations,
    }


# ---------------------------------------------------------------------------
# Lean invocation
# ---------------------------------------------------------------------------


def _run_lean_json(
    lean_bin: Path,
    workdir: Path,
    file_basename: str,
    *,
    timeout: float | None,
    trust0: bool = True,
) -> dict[str, Any]:
    """Run the pinned binary on `file_basename` in `workdir` (JSON output)."""
    argv = [str(lean_bin), "--json"]
    if trust0:
        argv.append("--trust=0")
    argv.append(file_basename)
    try:
        proc = subprocess.run(
            argv,
            cwd=str(workdir),
            env=_lean_env(workdir),
            capture_output=True,
            timeout=timeout,
            check=False,
        )
    except subprocess.TimeoutExpired as exc:
        raise EvidenceError("lean_timeout", f"lean timed out after {timeout}s") from exc
    return {
        "argv": argv,
        "exit_status": proc.returncode,
        "stdout": proc.stdout,
        "stderr": proc.stderr,
    }


def _augment_and_print_lines(source_text: str, declarations: list[str]) -> tuple[str, dict[str, int]]:
    """Append canonical `#print axioms <decl>` commands; return line numbers."""
    augmented = source_text
    if not augmented.endswith("\n"):
        augmented += "\n"
    augmented += "\n"
    lines: dict[str, int] = {}
    for decl in declarations:
        line_no = augmented.count("\n") + 1
        lines[decl] = line_no
        augmented += f"#print axioms {decl}\n"
    return augmented, lines


def _replay_with_prints(
    lean_bin: Path,
    source_path: str,
    source_bytes: bytes,
    declarations: list[str],
    *,
    timeout: float | None,
) -> dict[str, Any]:
    """Copy source into a fresh temp dir, append prints, run pinned Lean."""
    basename = Path(source_path).name
    if not BASENAME_RE.fullmatch(basename):
        raise EvidenceError("bad_source_basename", f"unsafe source basename {basename!r}")
    try:
        source_text = source_bytes.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise EvidenceError("source_not_utf8", str(exc)) from exc
    augmented, print_lines = _augment_and_print_lines(source_text, declarations)
    with tempfile.TemporaryDirectory(prefix="pod5_evidence_") as td:
        td_path = Path(td)
        (td_path / basename).write_bytes(augmented.encode("utf-8"))
        result = _run_lean_json(lean_bin, td_path, basename, timeout=timeout)
    result["augmented_source"] = augmented
    result["print_lines"] = print_lines
    return result


def _baseline_check(
    lean_bin: Path,
    declarations: list[str],
    *,
    timeout: float | None,
) -> dict[str, Any]:
    """Check which requested names already resolve with `import Init` alone.

    A name that already exists in Init is NOT a theorem introduced by the
    submitted source (it could be `Nat.add`, `Classical.choice`, ...).
    """
    lines: list[str] = ["import Init"]
    decl_lines: dict[str, int] = {}
    for decl in declarations:
        decl_lines[decl] = len(lines) + 1
        lines.append(f"#print axioms {decl}")
    text = "\n".join(lines) + "\n"
    with tempfile.TemporaryDirectory(prefix="pod5_baseline_") as td:
        td_path = Path(td)
        (td_path / "Baseline.lean").write_text(text, encoding="utf-8")
        result = _run_lean_json(lean_bin, td_path, "Baseline.lean", timeout=timeout)
    existing: list[str] = []
    unknown: list[str] = []
    unexpected: list[str] = []
    try:
        msgs = parse_json_messages(result["stdout"])
    except EvidenceError as exc:
        return {
            "ok": False,
            "existing": [],
            "unknown": [],
            "unexpected": [f"baseline_json_parse: {exc}"],
            "exit_status": result["exit_status"],
        }
    by_line: dict[int, list[dict[str, Any]]] = {}
    for m in msgs:
        by_line.setdefault(m["pos"]["line"], []).append(m)
    for decl, line in decl_lines.items():
        found = by_line.get(line, [])
        info_axiom = [
            m
            for m in found
            if m["severity"] == "information"
            and parse_axiom_data(m["data"]).get("ok")
        ]
        errors = [m for m in found if m["severity"] == "error"]
        if info_axiom:
            existing.append(decl)
        elif errors and any(
            "Unknown constant" in m["data"] or "unknownIdentifier" in str(m.get("kind", ""))
            for m in errors
        ):
            unknown.append(decl)
        else:
            unexpected.append(
                f"{decl}: baseline line {line} messages="
                + json.dumps([{"sev": m["severity"], "kind": m.get("kind"), "data": m["data"][:160]} for m in found], ensure_ascii=False)
            )
    return {
        "ok": not existing and not unexpected and result["stderr"] == b"",
        "existing": existing,
        "unknown": unknown,
        "unexpected": unexpected,
        "exit_status": result["exit_status"],
        "stderr_nonempty": result["stderr"] != b"",
    }


# ---------------------------------------------------------------------------
# Manifest structural validation (manual; no third-party dependencies)
# ---------------------------------------------------------------------------


def validate_manifest_structure(data: Any) -> list[str]:
    errors: list[str] = []

    def err(msg: str) -> None:
        errors.append(msg)

    if not isinstance(data, dict):
        return ["manifest root is not a JSON object"]
    allowed_top = {"schema", "agent", "pod", "lean", "modules", "notes", "created_utc"}
    extra_top = set(data) - allowed_top
    if extra_top:
        err(f"unknown top-level keys: {sorted(extra_top)}")
    if data.get("schema") != SCHEMA_ID:
        err(f"schema must be {SCHEMA_ID!r}, got {data.get('schema')!r}")
    if data.get("pod") != "pod5_lean":
        err(f"pod must be 'pod5_lean', got {data.get('pod')!r}")
    if not isinstance(data.get("agent"), str) or not data["agent"].strip():
        err("agent must be a non-empty string")
    lean = data.get("lean")
    if not isinstance(lean, dict):
        err("lean must be an object")
    else:
        allowed_lean = {"toolchain", "version", "commit", "binary", "binary_sha256", "libdir"}
        if set(lean) - allowed_lean:
            err(f"unknown lean keys: {sorted(set(lean) - allowed_lean)}")
        for k in ("toolchain", "version", "commit", "binary", "binary_sha256"):
            if not isinstance(lean.get(k), str) or not lean[k]:
                err(f"lean.{k} must be a non-empty string")
        if isinstance(lean.get("toolchain"), str) and lean["toolchain"] != EXPECTED_TOOLCHAIN:
            err(f"lean.toolchain must be {EXPECTED_TOOLCHAIN!r}")
        if isinstance(lean.get("version"), str) and lean["version"] != EXPECTED_SHORT_VERSION:
            err(f"lean.version must be {EXPECTED_SHORT_VERSION!r}")
        if isinstance(lean.get("commit"), str) and lean["commit"] != EXPECTED_COMMIT:
            err(f"lean.commit must be {EXPECTED_COMMIT!r}")
        if isinstance(lean.get("binary_sha256"), str) and not HEX64_RE.fullmatch(lean["binary_sha256"]):
            err("lean.binary_sha256 must be 64 lowercase hex chars")
    modules = data.get("modules")
    if not isinstance(modules, list) or not modules:
        err("modules must be a non-empty list")
        return errors
    for idx, mod in enumerate(modules):
        p = f"modules[{idx}]"
        if not isinstance(mod, dict):
            err(f"{p}: not an object")
            continue
        allowed_mod = {
            "module",
            "source_path",
            "sha256",
            "imports",
            "lean_command",
            "declarations",
            "axioms",
            "stdout",
            "stderr",
            "exit_status",
            "warnings",
            "notes",
        }
        if set(mod) - allowed_mod:
            err(f"{p}: unknown keys {sorted(set(mod) - allowed_mod)}")
        for k in (
            "module",
            "source_path",
            "sha256",
            "imports",
            "lean_command",
            "declarations",
            "axioms",
            "stdout",
            "stderr",
            "exit_status",
        ):
            if k not in mod:
                err(f"{p}: missing required key {k!r}")
        if "module" in mod and (not isinstance(mod["module"], str) or not MODULE_RE.fullmatch(mod["module"])):
            err(f"{p}.module must match {MODULE_RE.pattern}")
        sp = mod.get("source_path")
        if not _safe_rel_path(sp):
            err(f"{p}.source_path must be a safe relative POSIX path")
        elif not str(sp).endswith(".lean"):
            err(f"{p}.source_path must end with .lean")
        if not isinstance(mod.get("sha256"), str) or not HEX64_RE.fullmatch(mod["sha256"]):
            err(f"{p}.sha256 must be 64 lowercase hex chars")
        imports = mod.get("imports")
        if not isinstance(imports, list) or not all(isinstance(x, str) for x in imports):
            err(f"{p}.imports must be a list of strings")
        else:
            for imp in imports:
                if not INIT_IMPORT_RE.fullmatch(imp):
                    err(f"{p}.imports: {imp!r} is not Init/Init.*")
        lc = mod.get("lean_command")
        if not isinstance(lc, list) or not lc or not all(isinstance(x, str) for x in lc):
            err(f"{p}.lean_command must be a non-empty argv list of strings")
        decls = mod.get("declarations")
        if not isinstance(decls, list) or not decls or not all(isinstance(x, str) for x in decls):
            err(f"{p}.declarations must be a non-empty list of strings")
        elif len(set(decls)) != len(decls):
            err(f"{p}.declarations contains duplicates")
        else:
            for d in decls:
                if not DECL_RE.fullmatch(d):
                    err(f"{p}.declarations: unsafe/non-plain name {d!r}")
            ax = mod.get("axioms")
            if not isinstance(ax, dict):
                err(f"{p}.axioms must be an object")
            else:
                if set(ax) != set(decls):
                    err(f"{p}.axioms keys must equal declarations")
                for d in decls:
                    if d in ax and (
                        not isinstance(ax[d], list)
                        or not all(isinstance(a, str) and a.strip() for a in ax[d])
                    ):
                        err(f"{p}.axioms[{d!r}] must be a list of strings")
        for cap in ("stdout", "stderr"):
            c = mod.get(cap)
            if not isinstance(c, dict):
                err(f"{p}.{cap} must be an object")
                continue
            if set(c) - {"path", "sha256", "bytes"}:
                err(f"{p}.{cap}: unknown keys {sorted(set(c) - {'path', 'sha256', 'bytes'})}")
            for k in ("path", "sha256", "bytes"):
                if k not in c:
                    err(f"{p}.{cap}: missing {k!r}")
            if not _safe_rel_path(c.get("path")):
                err(f"{p}.{cap}.path must be a safe relative POSIX path")
            if not isinstance(c.get("sha256"), str) or not HEX64_RE.fullmatch(c["sha256"]):
                err(f"{p}.{cap}.sha256 must be 64 lowercase hex chars")
            if not is_int(c.get("bytes")) or c["bytes"] < 0:
                err(f"{p}.{cap}.bytes must be a non-negative integer")
        if not is_int(mod.get("exit_status")):
            err(f"{p}.exit_status must be an integer")
        if "warnings" in mod and (
            not isinstance(mod["warnings"], list)
            or not all(isinstance(w, str) for w in mod["warnings"])
        ):
            err(f"{p}.warnings must be a list of strings")
        if "notes" in mod and not isinstance(mod["notes"], str):
            err(f"{p}.notes must be a string")
    return errors


# ---------------------------------------------------------------------------
# Core verification of one module entry
# ---------------------------------------------------------------------------


def verify_module(
    mod: dict[str, Any],
    *,
    root: Path,
    lean_bin: Path,
    allow_prefix: str | None,
    timeout: float | None,
) -> dict[str, Any]:
    errors: list[str] = []
    notes: list[str] = []

    def fail(code: str, msg: str) -> None:
        errors.append(f"{code}: {msg}")

    source_rel = mod["source_path"]
    declarations: list[str] = list(mod["declarations"])
    report: dict[str, Any] = {
        "module": mod.get("module"),
        "source_path": source_rel,
        "declarations": declarations,
        "passed": False,
        "errors": errors,
        "notes": notes,
    }

    # ---- source path / hash ------------------------------------------------
    try:
        src_path = _resolve_under(root, source_rel)
    except EvidenceError as exc:
        fail(exc.code, exc.message)
        return report
    if allow_prefix is not None:
        pref = (root.resolve() / allow_prefix).resolve()
        if not src_path.is_relative_to(pref):
            fail("source_outside_allowed_prefix", f"{source_rel!r} not under {allow_prefix!r}")
    if not src_path.is_file():
        fail("source_missing", f"{source_rel!r} is not a regular file")
        return report
    source_bytes = src_path.read_bytes()
    actual_sha = sha256_bytes(source_bytes)
    report["sha256"] = actual_sha
    if actual_sha != mod["sha256"]:
        fail("source_sha256_mismatch", f"manifest {mod['sha256']} != actual {actual_sha}")
    try:
        source_text = source_bytes.decode("utf-8")
    except UnicodeDecodeError as exc:
        fail("source_not_utf8", str(exc))
        return report

    # ---- static scan -------------------------------------------------------
    static = static_scan(source_text)
    report["static"] = static
    for issue in static["import_issues"]:
        fail(issue["code"], f"line {issue['line']}: {issue['token']!r}")
    for v in static["violations"]:
        fail(v["code"], f"line {v['line']}: {v['token']!r}")
    if sorted(set(static["imports"])) != sorted(set(mod["imports"])):
        fail(
            "manifest_imports_mismatch",
            f"manifest {mod['imports']} != source {static['imports']}",
        )

    # ---- lean_command structural check (never executed) -------------------
    basename = Path(source_rel).name
    lc = mod.get("lean_command", [])
    if isinstance(lc, list) and lc:
        if not (isinstance(lc[0], str) and lc[0].endswith("lean")):
            fail("lean_command_not_canonical", "argv[0] must be a lean binary path")
        if "--json" not in lc:
            fail("lean_command_not_canonical", "argv must include --json")
        if "--trust=0" not in lc:
            fail("lean_command_not_canonical", "argv must include --trust=0")
        if lc[-1] != basename:
            fail("lean_command_not_canonical", f"last argv must be {basename!r}")
        if not isinstance(mod.get("lean", {}).get("binary"), str):
            pass  # checked at manifest level

    # ---- replay: source + appended #print axioms ---------------------------
    try:
        replay = _replay_with_prints(
            lean_bin, source_rel, source_bytes, declarations, timeout=timeout
        )
    except EvidenceError as exc:
        fail(exc.code, exc.message)
        return report

    stdout_bytes: bytes = replay["stdout"]
    stderr_bytes: bytes = replay["stderr"]
    exit_status: int = replay["exit_status"]
    report["exit_status"] = exit_status
    report["stdout_sha256"] = sha256_bytes(stdout_bytes)
    report["stderr_sha256"] = sha256_bytes(stderr_bytes)
    report["stdout_bytes"] = len(stdout_bytes)
    report["stderr_bytes"] = len(stderr_bytes)

    if exit_status != 0:
        fail("lean_exit_nonzero", f"replay exit status {exit_status}")
    if exit_status != mod["exit_status"]:
        fail(
            "manifest_exit_status_mismatch",
            f"manifest {mod['exit_status']} != replay {exit_status}",
        )
    if stderr_bytes != b"":
        fail("stderr_nonempty", f"{len(stderr_bytes)} bytes on stderr")

    try:
        msgs = parse_json_messages(stdout_bytes)
    except EvidenceError as exc:
        fail(exc.code, exc.message)
        return report

    warnings: list[dict[str, Any]] = []
    for m in msgs:
        if m["severity"] == "error":
            fail("lean_error", f"line {m['pos']['line']}: {m['data'][:200]!r}")
        elif m["severity"] == "warning":
            warnings.append({"line": m["pos"]["line"], "kind": m.get("kind"), "data": m["data"]})
            kind = str(m.get("kind", ""))
            if (
                kind == "hasSorry"
                or "declaration uses `sorry`" in m["data"]
                or re.search(r"\bsorry\b", m["data"]) is not None
            ):
                fail("sorry_warning", f"line {m['pos']['line']}: {m['data']!r}")
    report["warnings"] = warnings

    # Map appended print lines to declarations.
    print_lines: dict[str, int] = replay["print_lines"]
    by_line: dict[int, list[dict[str, Any]]] = {}
    for m in msgs:
        if m["severity"] == "information":
            by_line.setdefault(m["pos"]["line"], []).append(m)

    recomputed: dict[str, list[str]] = {}
    forbidden: dict[str, list[str]] = {}
    for decl in declarations:
        line = print_lines[decl]
        found = by_line.get(line, [])
        if len(found) != 1:
            fail(
                "missing_or_ambiguous_axioms_output",
                f"declaration {decl!r} at appended line {line}: {len(found)} information messages",
            )
            continue
        data = found[0]["data"]
        parsed = parse_axiom_data(data)
        if not parsed["ok"]:
            fail(
                "malformed_axioms_output",
                f"declaration {decl!r} line {line}: {parsed['error']} ({data[:200]!r})",
            )
            continue
        printed_name = parsed["name"]
        if printed_name != decl:
            fail(
                "printed_name_mismatch",
                f"manifest declaration {decl!r} printed as {printed_name!r}",
            )
        ax_list = sorted(set(parsed["axioms"]))
        recomputed[decl] = ax_list
        bad = sorted(set(ax_list) - ALLOWED_AXIOMS)
        if bad:
            forbidden[decl] = bad
            fail("forbidden_axioms", f"declaration {decl!r} depends on {bad}")
    report["recomputed_axioms"] = recomputed
    report["forbidden_axioms"] = forbidden

    # Any other printed axiom message (e.g. left in the source by the author)
    # is also checked: it must not expose a forbidden axiom.
    other_axiom_messages: list[dict[str, Any]] = []
    appended_line_set = set(print_lines.values())
    for m in msgs:
        if m["severity"] != "information" or m["pos"]["line"] in appended_line_set:
            continue
        if "depends on axioms" in m["data"] or "does not depend on any axioms" in m["data"]:
            parsed = parse_axiom_data(m["data"])
            if not parsed["ok"]:
                fail(
                    "malformed_axioms_output_extra",
                    f"line {m['pos']['line']}: {parsed['error']}",
                )
                continue
            other_axiom_messages.append(
                {"name": parsed["name"], "axioms": parsed["axioms"], "line": m["pos"]["line"]}
            )
            bad = sorted(set(parsed["axioms"]) - ALLOWED_AXIOMS)
            if bad:
                fail(
                    "forbidden_axioms_extra",
                    f"source-printed {parsed['name']!r} depends on {bad}",
                )
    report["other_axiom_messages"] = other_axiom_messages

    # Compare claimed axioms with recomputed (set semantics, sorted lists).
    claimed = mod.get("axioms", {})
    if isinstance(claimed, dict):
        norm_claimed = {
            k: sorted(set(v)) for k, v in claimed.items() if isinstance(v, list)
        }
        if norm_claimed != recomputed:
            fail(
                "manifest_axioms_mismatch",
                f"manifest claims {json.dumps(norm_claimed, ensure_ascii=False)} "
                f"!= recomputed {json.dumps(recomputed, ensure_ascii=False)}",
            )

    # Compare recorded captures byte-for-byte with canonical replay.
    for cap_name, actual_bytes in (("stdout", stdout_bytes), ("stderr", stderr_bytes)):
        cap = mod.get(cap_name, {})
        cap_rel = cap.get("path") if isinstance(cap, dict) else None
        if not isinstance(cap_rel, str):
            continue
        try:
            cap_path = _resolve_under(root, cap_rel)
        except EvidenceError as exc:
            fail(exc.code, exc.message)
            continue
        if not cap_path.is_file():
            fail(f"{cap_name}_capture_missing", f"{cap_rel!r} not found")
            continue
        capture_bytes = cap_path.read_bytes()
        actual_sha = sha256_bytes(actual_bytes)
        if len(capture_bytes) != cap.get("bytes"):
            fail(
                f"{cap_name}_capture_bytes_mismatch",
                f"file {len(capture_bytes)} != manifest {cap.get('bytes')}",
            )
        if sha256_bytes(capture_bytes) != cap.get("sha256"):
            fail(f"{cap_name}_capture_sha256_mismatch", f"{cap_rel!r}")
        if capture_bytes != actual_bytes:
            fail(
                f"{cap_name}_capture_content_mismatch",
                f"{cap_rel!r} differs from canonical fresh replay "
                f"(replay {actual_sha}, capture {sha256_bytes(capture_bytes)})",
            )
        report[f"{cap_name}_capture_path"] = cap_rel
        report[f"{cap_name}_capture_matches_replay"] = capture_bytes == actual_bytes

    # ---- baseline: every declared name must be NEW (not an Init constant) --
    try:
        baseline = _baseline_check(lean_bin, declarations, timeout=timeout)
    except EvidenceError as exc:
        fail(exc.code, exc.message)
        baseline = None
    if baseline is not None:
        report["baseline"] = baseline
        for decl in baseline["existing"]:
            fail(
                "not_introduced_by_source",
                f"{decl!r} already resolves with `import Init` alone",
            )
        for item in baseline["unexpected"]:
            fail("baseline_unexpected", item)
        if baseline.get("stderr_nonempty"):
            fail("baseline_stderr_nonempty", "baseline run wrote to stderr")

    report["passed"] = len(errors) == 0
    return report


# ---------------------------------------------------------------------------
# Manifest verification (global)
# ---------------------------------------------------------------------------


def verify_manifest(
    manifest_path: Path,
    *,
    root: Path,
    lean_bin: Path,
    allow_prefix: str | None = None,
    timeout: float | None = None,
) -> dict[str, Any]:
    global_errors: list[str] = []
    report: dict[str, Any] = {
        "manifest": str(manifest_path),
        "schema": SCHEMA_ID,
        "lean_binary": str(lean_bin),
        "lean_binary_sha256": None,
        "lean_short_version": None,
        "global_errors": global_errors,
        "modules": [],
        "passed": False,
    }
    try:
        lean_id = lean_identity(lean_bin)
    except EvidenceError as exc:
        global_errors.append(f"{exc.code}: {exc.message}")
        return report
    report["lean_binary_sha256"] = lean_id["binary_sha256"]
    report["lean_short_version"] = lean_id["version"]
    report["lean_commit"] = lean_id["commit"]

    if not manifest_path.is_file():
        global_errors.append("manifest_missing: file not found")
        return report
    try:
        data = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, UnicodeDecodeError) as exc:
        global_errors.append(f"manifest_json: {exc}")
        return report

    structural = validate_manifest_structure(data)
    global_errors.extend(f"manifest_schema: {e}" for e in structural)
    if structural:
        return report

    # The manifest's declared Lean identity must match the actual binary.
    lean_meta = data["lean"]
    if lean_meta.get("binary_sha256") != lean_id["binary_sha256"]:
        global_errors.append(
            "lean_binary_sha256_mismatch: manifest "
            f"{lean_meta.get('binary_sha256')} != actual {lean_id['binary_sha256']}"
        )
    if lean_meta.get("binary_sha256") != EXPECTED_BIN_SHA256:
        global_errors.append(
            "lean_binary_not_expected_pin: manifest binary_sha256 is not the v4.32.2 pin"
        )
    if len(data["modules"]) != 1:
        # The schema supports one module per manifest; a multi-module manifest
        # is allowed structurally only if each entry is verified identically.
        pass
    for mod in data["modules"]:
        mreport = verify_module(
            mod,
            root=root,
            lean_bin=lean_bin,
            allow_prefix=allow_prefix,
            timeout=timeout,
        )
        report["modules"].append(mreport)

    report["passed"] = not global_errors and all(m["passed"] for m in report["modules"])
    return report


# ---------------------------------------------------------------------------
# Emission of a canonical manifest + captures
# ---------------------------------------------------------------------------


def build_manifest_data(
    *,
    root: Path,
    source_rel: str,
    declarations: list[str],
    agent: str,
    module_name: str | None,
    capture_dir_rel: str,
    lean_bin: Path,
    timeout: float | None = None,
    notes: str | None = None,
) -> tuple[dict[str, Any], dict[str, bytes]]:
    """Run the canonical replay and build a manifest dict plus capture bytes."""
    lean_id = lean_identity(lean_bin)
    src_path = _resolve_under(root, source_rel)
    if not src_path.is_file():
        raise EvidenceError("source_missing", source_rel)
    source_bytes = src_path.read_bytes()
    source_sha = sha256_bytes(source_bytes)
    try:
        source_text = source_bytes.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise EvidenceError("source_not_utf8", str(exc)) from exc
    static = static_scan(source_text)
    cleaned_decls = list(dict.fromkeys(declarations))
    replay = _replay_with_prints(
        lean_bin, source_rel, source_bytes, cleaned_decls, timeout=timeout
    )
    stdout_bytes: bytes = replay["stdout"]
    stderr_bytes: bytes = replay["stderr"]
    exit_status: int = replay["exit_status"]

    recomputed: dict[str, list[str]] = {}
    warnings: list[str] = []
    try:
        msgs = parse_json_messages(stdout_bytes)
        print_lines = replay["print_lines"]
        by_line: dict[int, list[dict[str, Any]]] = {}
        for m in msgs:
            if m["severity"] == "information":
                by_line.setdefault(m["pos"]["line"], []).append(m)
            elif m["severity"] == "warning":
                warnings.append(f"{m['pos']['line']}: {m.get('kind')}: {m['data']}")
        for decl in cleaned_decls:
            found = by_line.get(print_lines[decl], [])
            if len(found) == 1:
                parsed = parse_axiom_data(found[0]["data"])
                if parsed["ok"]:
                    recomputed[decl] = sorted(set(parsed["axioms"]))
                else:
                    recomputed[decl] = []
            else:
                recomputed[decl] = []
    except EvidenceError:
        recomputed = {d: [] for d in cleaned_decls}

    basename = Path(source_rel).name
    safe_mod = module_name if module_name else Path(source_rel).stem
    captures: dict[str, bytes] = {
        f"{capture_dir_rel}/{safe_mod}.stdout.jsonl": stdout_bytes,
        f"{capture_dir_rel}/{safe_mod}.stderr.txt": stderr_bytes,
    }
    module_entry: dict[str, Any] = {
        "module": safe_mod,
        "source_path": source_rel,
        "sha256": source_sha,
        "imports": static["imports"],
        "lean_command": [str(lean_bin), "--json", "--trust=0", basename],
        "declarations": cleaned_decls,
        "axioms": recomputed,
        "stdout": {
            "path": f"{capture_dir_rel}/{safe_mod}.stdout.jsonl",
            "sha256": sha256_bytes(stdout_bytes),
            "bytes": len(stdout_bytes),
        },
        "stderr": {
            "path": f"{capture_dir_rel}/{safe_mod}.stderr.txt",
            "sha256": sha256_bytes(stderr_bytes),
            "bytes": len(stderr_bytes),
        },
        "exit_status": exit_status,
        "warnings": warnings,
    }
    if notes:
        module_entry["notes"] = notes
    manifest: dict[str, Any] = {
        "schema": SCHEMA_ID,
        "agent": agent,
        "pod": "pod5_lean",
        "lean": {
            "toolchain": EXPECTED_TOOLCHAIN,
            "version": EXPECTED_SHORT_VERSION,
            "commit": EXPECTED_COMMIT,
            "binary": str(lean_bin),
            "binary_sha256": lean_id["binary_sha256"],
        },
        "modules": [module_entry],
    }
    return manifest, captures


def emit_command(args: argparse.Namespace) -> int:
    root = Path(args.root).resolve()
    lean_bin = Path(args.lean).expanduser().resolve()
    source_rel = args.source
    if not _safe_rel_path(source_rel):
        # Allow an absolute path inside root, converted to relative.
        sp = Path(source_rel).resolve()
        try:
            source_rel = sp.relative_to(root).as_posix()
        except ValueError as exc:
            raise EvidenceError(
                "source_outside_root", f"{args.source!r} is not under {root}"
            ) from exc
        if not _safe_rel_path(source_rel):
            raise EvidenceError("bad_source_path", source_rel)

    manifest_path = Path(args.manifest)
    if manifest_path.is_absolute():
        manifest_path = manifest_path.resolve()
    else:
        manifest_path = (root / manifest_path).resolve()
    if not manifest_path.is_relative_to(root):
        raise EvidenceError("manifest_outside_root", "manifest must be under root")
    capture_dir_rel = args.capture_dir or manifest_path.parent.relative_to(root).as_posix()
    if not _safe_rel_path(capture_dir_rel):
        raise EvidenceError("bad_capture_dir", capture_dir_rel)

    manifest, captures = build_manifest_data(
        root=root,
        source_rel=source_rel,
        declarations=args.decl,
        agent=args.agent,
        module_name=args.module,
        capture_dir_rel=capture_dir_rel,
        lean_bin=lean_bin,
        timeout=args.timeout,
        notes=args.notes,
    )
    for rel, content in captures.items():
        if not _safe_rel_path(rel):
            raise EvidenceError("bad_capture_path", rel)
        path = _resolve_under(root, rel)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(content)
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    report = verify_manifest(
        manifest_path,
        root=root,
        lean_bin=lean_bin,
        allow_prefix=None,
        timeout=args.timeout,
    )
    print(json.dumps(report, indent=2, ensure_ascii=False))
    if report["passed"]:
        return 0
    return 0 if args.allow_invalid else 1


def verify_command(args: argparse.Namespace) -> int:
    root = Path(args.root).resolve()
    lean_bin = Path(args.lean).expanduser().resolve()
    manifests: list[Path] = []
    if args.manifest:
        p = Path(args.manifest)
        manifests.append(p if p.is_absolute() else (root / p))
    if args.manifest_dir:
        d = Path(args.manifest_dir)
        d = d if d.is_absolute() else (root / d)
        manifests.extend(sorted(d.glob("**/manifest.json")))
    if not manifests:
        print(json.dumps({"passed": False, "global_errors": ["no manifest specified"]}))
        return 2
    reports = []
    for mpath in manifests:
        reports.append(
            verify_manifest(
                mpath.resolve(),
                root=root,
                lean_bin=lean_bin,
                allow_prefix=args.allow_prefix,
                timeout=args.timeout,
            )
        )
    overall = all(r["passed"] for r in reports)
    out = {"passed": overall, "reports": reports}
    text = json.dumps(out, indent=2, ensure_ascii=False)
    if args.report_out:
        outp = Path(args.report_out)
        if not outp.is_absolute():
            outp = root / outp
        outp.parent.mkdir(parents=True, exist_ok=True)
        outp.write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0 if overall else 1


# ---------------------------------------------------------------------------
# Self-tests (deterministic; temp dirs only)
# ---------------------------------------------------------------------------


def _write_fixture(root: Path, name: str, source: str) -> str:
    rel = f"fixtures/{name}/{name}.lean"
    p = root / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(source, encoding="utf-8")
    return rel


def selftest_command(args: argparse.Namespace) -> int:
    lean_bin = Path(args.lean).expanduser().resolve()
    lean_id = lean_identity(lean_bin)
    tests: list[dict[str, Any]] = []

    def check(name: str, cond: bool, detail: str = "") -> None:
        tests.append({"name": name, "passed": bool(cond), "detail": detail})

    # ---- parser unit tests (no Lean) --------------------------------------
    p = parse_axiom_data("'t_rfl' does not depend on any axioms")
    check("parse_none", p["ok"] and p["name"] == "t_rfl" and p["axioms"] == [])
    p = parse_axiom_data("'t_em' depends on axioms: [propext, Classical.choice, Quot.sound]")
    check(
        "parse_dep_allowed",
        p["ok"] and p["axioms"] == ["propext", "Classical.choice", "Quot.sound"],
    )
    p = parse_axiom_data(
        "'t_many' depends on axioms: [ax_alpha,\n ax_beta,\n ax_delta,\n ax_zeta]"
    )
    check(
        "parse_wrapped_multiline",
        p["ok"] and p["axioms"] == ["ax_alpha", "ax_beta", "ax_delta", "ax_zeta"],
    )
    p = parse_axiom_data("'Long.Namespace.«weird name»' does not depend on any axioms")
    check("parse_guillemet_name", p["ok"] and p["name"] == "Long.Namespace.«weird name»")
    p = parse_axiom_data("'t_sorry' depends on axioms: [sorryAx]")
    check("parse_sorryAxiom", p["ok"] and set(p["axioms"]) - ALLOWED_AXIOMS == {"sorryAx"})
    p = parse_axiom_data("garbage not axioms")
    check("parse_reject_garbage", not p["ok"])
    p = parse_axiom_data("'x' depends on axioms: [a, [b]]")
    check("parse_reject_bracket", not p["ok"])

    plain = (
        "Many.lean:1:0: warning: declaration uses `sorry`\n"
        "'a' does not depend on any axioms\n"
        "'b' depends on axioms: [x,\n y,\n z]\n"
        "'c' does not depend on any axioms\n"
    )
    pm = parse_plain_axiom_messages(plain)
    check(
        "parse_plain_multi",
        len(pm) == 3
        and pm[0] == {"name": "a", "axioms": [], "ok": True}
        and pm[1] == {"name": "b", "axioms": ["x", "y", "z"], "ok": True}
        and pm[2]["name"] == "c",
        detail=str(pm),
    )

    # static scan tests
    s = static_scan("import Init\n-- sorry in a comment is fine\ntheorem ok : True := trivial\n")
    check("static_comment_ok", s["ok"] and s["imports"] == ["Init"], detail=str(s))
    s = static_scan('import Init\ntheorem bad : False := by sorry\n')
    check("static_sorry", not s["ok"] and any(v["token"] == "sorry" for v in s["violations"]))
    s = static_scan('import Init\naxiom cheat : False\n')
    check("static_axiom", not s["ok"] and any(v["token"] == "axiom" for v in s["violations"]))
    s = static_scan('import Init\n/-- nested /- sorry -/ comment -/\ndef x := 1\n')
    check("static_nested_comment_ok", s["ok"], detail=str(s))
    s = static_scan('import Mathlib\ntheorem t : True := trivial\n')
    check("static_import_not_init", (not s["ok"]) and any(i["code"] == "import_not_init" for i in s["import_issues"]))
    s = static_scan("import Init\ntheorem t : True := by\n  native_decide\n")
    check("static_native_decide", not s["ok"] and any(v["token"] == "native_decide" for v in s["violations"]))
    s = static_scan('import Init\nset_option debug.skipKernelTC true\ntheorem t : True := trivial\n')
    check("static_skip_kernel", not s["ok"] and any(v["token"] == "skipKernelTC" for v in s["violations"]), detail=str(s))

    # declaration name / path safety
    check("decl_plain_ok", bool(DECL_RE.fullmatch("W16Good.main_theorem")))
    check("decl_unicode_ok", bool(DECL_RE.fullmatch("Long.Namespace.unicode_αβ")))
    check("decl_injection_reject", not bool(DECL_RE.fullmatch("foo\n#eval 1")))
    check("decl_comment_reject", not bool(DECL_RE.fullmatch("foo--bar")))
    check("path_traversal_reject", not _safe_rel_path("../escape.lean"))
    check("path_abs_reject", not _safe_rel_path("/tmp/escape.lean"))

    # ---- full end-to-end fixture verification (temp root outside repo) ----
    with tempfile.TemporaryDirectory(prefix="pod5_selftest_") as td:
        root = Path(td)

        def emit(name: str, source: str, decls: list[str], module: str | None = None) -> Path:
            rel = _write_fixture(root, name, source)
            manifest, captures = build_manifest_data(
                root=root,
                source_rel=rel,
                declarations=decls,
                agent="w16-selftest",
                module_name=module,
                capture_dir_rel=f"fixtures/{name}",
                lean_bin=lean_bin,
            )
            for crel, content in captures.items():
                cp = root / crel
                cp.parent.mkdir(parents=True, exist_ok=True)
                cp.write_bytes(content)
            mpath = root / f"fixtures/{name}/manifest.json"
            mpath.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
            return mpath

        def verify(mpath: Path, prefix: str | None = None) -> dict[str, Any]:
            return verify_manifest(
                mpath, root=root, lean_bin=lean_bin, allow_prefix=prefix, timeout=None
            )

        # 1. Good module (uses all three allowed axioms + no-axiom theorem).
        good_src = (
            "import Init\n\n"
            "namespace W16Good\n"
            "theorem no_axioms : True := trivial\n"
            "theorem uses_em (p : Prop) : p ∨ ¬p := Classical.em p\n"
            "theorem uses_quotsound {α : Type} (r : α → α → Prop) (a b : α) (h : r a b) :\n"
            "    Quot.mk r a = Quot.mk r b := Quot.sound h\n"
            "end W16Good\n"
        )
        m_good = emit("good", good_src, ["W16Good.no_axioms", "W16Good.uses_em", "W16Good.uses_quotsound"])
        r = verify(m_good)
        check("e2e_good_passes", r["passed"], detail=json.dumps(r, ensure_ascii=False)[:2000])

        # 2. sorry must fail (kernel sorryAx + static sorry + warning).
        m_sorry = emit("bad_sorry", "import Init\ntheorem bad : False := by sorry\n", ["bad"])
        r = verify(m_sorry)
        errs = " ".join(e for m in r["modules"] for e in m["errors"])
        check(
            "e2e_sorry_fails",
            (not r["passed"]) and "forbidden_axioms" in errs and "sorryAx" in errs and "sorry_warning" in errs,
            detail=errs[:800],
        )

        # 3. custom axiom must fail (static axiom + kernel axiom name).
        m_ax = emit(
            "bad_axiom",
            "import Init\naxiom cheat : False\ntheorem bad : False := cheat\n",
            ["bad"],
        )
        r = verify(m_ax)
        errs = " ".join(e for m in r["modules"] for e in m["errors"])
        check(
            "e2e_custom_axiom_fails",
            (not r["passed"]) and "forbidden_axioms" in errs and "cheat" in errs and "'axiom'" in errs,
            detail=errs[:800],
        )

        # 4. native_decide must fail (generated *_native.native_decide.ax_* axiom).
        m_nat = emit(
            "bad_native",
            "import Init\ntheorem bad : 2 + 2 = 4 := by native_decide\n",
            ["bad"],
        )
        r = verify(m_nat)
        errs = " ".join(e for m in r["modules"] for e in m["errors"])
        check(
            "e2e_native_decide_fails",
            (not r["passed"]) and "forbidden_axioms" in errs and "native_decide" in errs,
            detail=errs[:800],
        )

        # 5. non-Init import must fail.
        m_imp = emit(
            "bad_import",
            "import Lean\ntheorem t : True := trivial\n",
            ["t"],
        )
        r = verify(m_imp)
        errs = " ".join(e for m in r["modules"] for e in m["errors"])
        gerrs = " ".join(r["global_errors"])
        check(
            "e2e_bad_import_fails",
            (not r["passed"])
            and ("import_not_init" in errs or "not Init/Init.*" in gerrs),
            detail=(errs + " | " + gerrs)[:800],
        )

        # 6. Init constant claimed as own theorem must fail baseline check.
        m_initname = emit(
            "bad_init_name",
            "import Init\ntheorem my_trivial : True := trivial\n",
            ["Nat.add"],
        )
        r = verify(m_initname)
        errs = " ".join(e for m in r["modules"] for e in m["errors"])
        check(
            "e2e_init_constant_claimed_fails",
            (not r["passed"]) and "not_introduced_by_source" in errs,
            detail=errs[:800],
        )

        # 7. Unused hidden custom axiom must fail static scan even though the
        #    declared theorem's kernel axiom set is empty.
        m_hidden = emit(
            "bad_hidden_axiom",
            "import Init\naxiom hidden : False\ntheorem good : True := trivial\n",
            ["good"],
        )
        r = verify(m_hidden)
        errs = " ".join(e for m in r["modules"] for e in m["errors"])
        check(
            "e2e_hidden_axiom_static_fails",
            (not r["passed"]) and "forbidden_token" in errs and "axiom" in errs,
            detail=errs[:800],
        )

        # 8. Tampered capture must fail capture hash/content check.
        m_tamper = emit(
            "bad_capture",
            "import Init\ntheorem good : True := trivial\n",
            ["good"],
        )
        data = json.loads(m_tamper.read_text(encoding="utf-8"))
        cpath = root / data["modules"][0]["stdout"]["path"]
        cpath.write_bytes(cpath.read_bytes() + b"\n")
        r = verify(m_tamper)
        errs = " ".join(e for m in r["modules"] for e in m["errors"])
        check(
            "e2e_tampered_capture_fails",
            (not r["passed"]) and "stdout_capture" in errs,
            detail=errs[:800],
        )

        # 9. Manifest claim mismatch (claims no axioms while sorryAx actual).
        m_claim = emit(
            "bad_claim",
            "import Init\ntheorem bad : False := by sorry\n",
            ["bad"],
        )
        data = json.loads(m_claim.read_text(encoding="utf-8"))
        data["modules"][0]["axioms"]["bad"] = []
        m_claim.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        r = verify(m_claim)
        errs = " ".join(e for m in r["modules"] for e in m["errors"])
        check(
            "e2e_claim_mismatch_fails",
            (not r["passed"]) and "manifest_axioms_mismatch" in errs,
            detail=errs[:800],
        )

        # 10. Declaration injection in manifest is rejected structurally.
        m_inj = emit(
            "bad_injection",
            "import Init\ntheorem good : True := trivial\n",
            ["good"],
        )
        data = json.loads(m_inj.read_text(encoding="utf-8"))
        data["modules"][0]["declarations"] = ["good\n#eval 1"]
        data["modules"][0]["axioms"] = {"good\n#eval 1": []}
        m_inj.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        r = verify(m_inj)
        gerr = " ".join(r["global_errors"])
        check(
            "e2e_decl_injection_rejected",
            (not r["passed"]) and "manifest_schema" in gerr,
            detail=gerr[:400],
        )

        # 11. Duplicate source #print axioms lines are accepted (identical set).
        m_dup = emit(
            "good_duplicate_print",
            "import Init\ntheorem good : True := trivial\n#print axioms good\n",
            ["good"],
        )
        r = verify(m_dup)
        check("e2e_duplicate_source_print_passes", r["passed"], detail=json.dumps(r, ensure_ascii=False)[:1000])

        # 12. Source with an open namespace still resolves qualified prints.
        m_ns = emit(
            "good_open_namespace",
            "import Init\nnamespace OpenNs\ntheorem z : True := trivial\n",
            ["OpenNs.z"],
        )
        r = verify(m_ns)
        check("e2e_open_namespace_passes", r["passed"], detail=json.dumps(r, ensure_ascii=False)[:1000])

        # 13. Allowed path prefix enforcement.
        r = verify(m_good, prefix="fixtures/good")
        check("e2e_prefix_ok", r["passed"])
        r = verify(m_good, prefix="fixtures/bad_sorry")
        errs = " ".join(e for m in r["modules"] for e in m["errors"])
        check("e2e_prefix_escape_fails", (not r["passed"]) and "source_outside_allowed_prefix" in errs)

    passed = all(t["passed"] for t in tests)
    out = {
        "selftest_passed": passed,
        "lean_binary": str(lean_bin),
        "lean_binary_sha256": lean_id["binary_sha256"],
        "lean_version": lean_id["version_line"],
        "total": len(tests),
        "passed_count": sum(1 for t in tests if t["passed"]),
        "tests": tests,
    }
    report_text = json.dumps(out, indent=2, ensure_ascii=False)
    if args.report_out:
        Path(args.report_out).write_text(report_text + "\n", encoding="utf-8")
    print(report_text)
    return 0 if passed else 1


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        "--lean",
        default=str(DEFAULT_LEAN),
        help=f"pinned standalone Lean 4.32.2 binary (default: {DEFAULT_LEAN})",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_emit = sub.add_parser("emit", help="emit canonical manifest + captures")
    p_emit.add_argument("--root", required=True, help="campaign root; all manifest paths are relative to it")
    p_emit.add_argument("--source", required=True, help="source path relative to root (or absolute inside root)")
    p_emit.add_argument("--decl", action="append", required=True, help="fully-qualified declaration name (repeatable)")
    p_emit.add_argument("--manifest", required=True, help="manifest path relative to root or absolute inside root")
    p_emit.add_argument("--capture-dir", default=None, help="capture directory relative to root (default: manifest dir)")
    p_emit.add_argument("--agent", default="pod5-agent")
    p_emit.add_argument("--module", default=None)
    p_emit.add_argument("--notes", default=None)
    p_emit.add_argument("--timeout", type=float, default=None)
    p_emit.add_argument("--allow-invalid", action="store_true", help="write manifest even if verification fails")
    p_emit.set_defaults(func=emit_command)

    p_ver = sub.add_parser("verify", help="independently verify a manifest")
    p_ver.add_argument("--root", required=True)
    p_ver.add_argument("--manifest", default=None)
    p_ver.add_argument("--manifest-dir", default=None)
    p_ver.add_argument("--allow-prefix", default=None, help="require source/captures under this root-relative prefix")
    p_ver.add_argument("--report-out", default=None, help="write JSON report to this path")
    p_ver.add_argument("--timeout", type=float, default=None)
    p_ver.set_defaults(func=verify_command)

    p_self = sub.add_parser("selftest", help="run parser + end-to-end self-tests in temp dirs")
    p_self.add_argument("--report-out", default=None)
    p_self.set_defaults(func=selftest_command)

    args = parser.parse_args(argv)
    try:
        return args.func(args)
    except EvidenceError as exc:
        print(json.dumps({"passed": False, "error": f"{exc.code}: {exc.message}"}, ensure_ascii=False))
        return 1


if __name__ == "__main__":
    sys.exit(main())
