#!/usr/bin/env python3
"""Automated zero-sorry, zero-admit, zero-axiom, and #print axioms / kernel audit
for Lean 4.32.2 files under runs/round1/pod5_lean/staging/.

Three-layer verification (zero modifications to staging/):
  Layer 1 — Lexer-aware static scan (strips nested /- -/ block comments, -- line
            comments, string literals, and non-identifier char literals while
            preserving line numbers). Rejects sorry, admit, axiom declarations,
            native_decide, unsafe, partial, implemented_by, extern, init_quot,
            spoofed _unsafe_rec, and Lean metaprogramming/sorry-synthesis escapes.
  Layer 2 — Unmodified `lean` compilation (captures rc, warnings, errors, and
            every `#print axioms` output line). Rejects nonzero exit, any
            `declaration uses 'sorry'` warning, and any axiom outside
            {propext, Classical.choice, Quot.sound}.
  Layer 3 — Full .olean kernel environment BFS (for every standalone file that
            compiles to a temporary .olean). Uses Lean 4.32.2's own `import Lean`
            + `importModules` to inspect EVERY constant declared in the module,
            flag custom axioms / quotInfo / opaqueInfo / unsafe / user partial,
            and transitively collect all reachable axioms from both safe
            declarations/theorems and all constants. All temporary .olean files
            are deleted immediately on exit.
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
import time
from pathlib import Path
from typing import Any

ALLOWED_AXIOMS: tuple[str, ...] = ("propext", "Classical.choice", "Quot.sound")
ALLOWED_AXIOM_SET: frozenset[str] = frozenset(ALLOWED_AXIOMS)

# Tokens forbidden in executable Lean code (checked after stripping comments/strings).
FORBIDDEN_WORD_PATTERNS: list[tuple[str, re.Pattern[str]]] = [
    ("sorry", re.compile(r"\bsorry\b")),
    ("sorryAx", re.compile(r"\bsorryAx\b")),
    ("admit", re.compile(r"\badmit\b")),
    ("admitGoal", re.compile(r"\badmitGoal\b")),
    ("axiom", re.compile(r"\baxiom\s+")),
    ("axiom_bare", re.compile(r"(?:^|\s)axiom(?=$|[\s«])", re.MULTILINE)),
    ("native_decide", re.compile(r"\bnative_decide\b")),
    ("ofReduceBool", re.compile(r"\bofReduceBool\b")),
    ("ofReduceNat", re.compile(r"\bofReduceNat\b")),
    ("reduceBool", re.compile(r"\breduceBool\b")),
    ("reduceNat", re.compile(r"\breduceNat\b")),
    ("unsafe", re.compile(r"\bunsafe\b")),
    ("partial", re.compile(r"\bpartial\b")),
    ("implemented_by", re.compile(r"\bimplemented_by\b")),
    ("extern", re.compile(r"\bextern\b")),
    ("init_quot", re.compile(r"\binit_quot\b")),
    ("trustCompiler", re.compile(r"\btrustCompiler\b")),
    ("skipKernelTC", re.compile(r"\bskipKernelTC\b")),
    ("unsafeCast", re.compile(r"\bunsafeCast\b")),
    ("lcProof", re.compile(r"\blcProof\b")),
    ("_unsafe_rec", re.compile(r"_unsafe_rec\b")),
    ("bv_decide", re.compile(r"\bbv_decide\b")),
    ("bv_check", re.compile(r"\bbv_check\b")),
    ("by_elab", re.compile(r"\bby_elab\b")),
    ("run_cmd", re.compile(r"\brun_cmd\b")),
    ("run_elab", re.compile(r"\brun_elab\b")),
    ("run_meta", re.compile(r"\brun_meta\b")),
    ("run_tac", re.compile(r"\brun_tac\b")),
    ("initialize", re.compile(r"\binitialize\b")),
    ("builtin_initialize", re.compile(r"\bbuiltin_initialize\b")),
    ("eval_cmd", re.compile(r"#eval!?")),
    ("include_str", re.compile(r"\binclude_str\b")),
    ("addDecl", re.compile(r"\baddDecl\w*")),
    ("addAsAxiom", re.compile(r"\baddAsAxiom\b")),
    ("evalExpr", re.compile(r"\bevalExpr\w*")),
    ("evalConst", re.compile(r"\bevalConst\w*")),
    ("mkSorry", re.compile(r"\bmkSorry\b")),
    ("mkLabeledSorry", re.compile(r"\bmkLabeledSorry\b")),
    ("mkSyntheticSorryFor", re.compile(r"\bmkSyntheticSorryFor\b")),
    ("byAsSorry", re.compile(r"\bbyAsSorry\b")),
    ("proofAsSorry", re.compile(r"\bproofAsSorry\b")),
    ("terminalTacticsAsSorry", re.compile(r"\bterminalTacticsAsSorry\b")),
    ("dbg_trace", re.compile(r"\bdbg_trace\b")),
    ("macro_escape_sorry", re.compile(r"«\s*(?:sorry|admit|sorryAx|ofReduceBool|ofReduceNat)\s*»")),
]

# Core-only raw scan patterns (for reporting informational matches that only lived in comments).
RAW_INFO_RE = re.compile(r"\b(?:sorry|admit|native_decide)\b|\baxiom\s+")

IMPORT_RE = re.compile(r"^\s*import\s+([A-Za-z0-9_.']+)", re.MULTILINE)
PRINT_AXIOMS_NONE_RE = re.compile(r"^'(.+?)'\s+does not depend on any axioms\s*$", re.MULTILINE)
PRINT_AXIOMS_LIST_RE = re.compile(r"^'(.+?)'\s+depends on axioms:\s*\[([^\]]*)\]\s*$", re.DOTALL | re.MULTILINE)
SORRY_WARN_RE = re.compile(r"uses\s+[`']?sorry[`']?", re.IGNORECASE)


def _is_ident_char(ch: str) -> bool:
    return ch.isalnum() or ch in ("_", "'", "?", "!")


def strip_lean_comments_and_strings(text: str) -> str:
    """Replace Lean comments (-- ..., nested /- ... -/) and string/char literal
    interiors with spaces while preserving all newlines and column positions.
    """
    out: list[str] = []
    n = len(text)
    i = 0
    block_depth = 0
    in_line_comment = False
    in_string = False

    while i < n:
        ch = text[i]
        nxt = text[i + 1] if i + 1 < n else ""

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
                continue
            if ch == "-" and nxt == "/":
                block_depth -= 1
                out.append("  ")
                i += 2
                continue
            out.append("\n" if ch == "\n" else " ")
            i += 1
            continue

        if in_string:
            if ch == "\\" and i + 1 < n:
                out.append(" ")
                out.append("\n" if nxt == "\n" else " ")
                i += 2
                continue
            if ch == '"':
                in_string = False
                out.append('"')
                i += 1
                continue
            out.append("\n" if ch == "\n" else " ")
            i += 1
            continue

        # Normal code state
        if ch == "/" and nxt == "-":
            block_depth = 1
            out.append("  ")
            i += 2
            continue
        if ch == "-" and nxt == "-":
            in_line_comment = True
            out.append("  ")
            i += 2
            continue
        if ch == '"':
            in_string = True
            out.append('"')
            i += 1
            continue
        # Char literal only if NOT immediately following an identifier character
        # (so Lean primes like `f'`, `A''`, `x'` stay intact).
        if ch == "'" and (i == 0 or not _is_ident_char(text[i - 1])):
            if i + 2 < n and text[i + 1] == "\\":
                end = i + 3
                if text[i + 2] == "x" and i + 4 < n:
                    end = i + 5
                elif text[i + 2] == "u" and i + 6 < n:
                    end = i + 7
                if end < n and text[end] == "'":
                    out.append("'" + " " * (end - i - 1) + "'")
                    i = end + 1
                    continue
            elif i + 2 < n and text[i + 2] == "'" and text[i + 1] != "\n":
                out.append("' '")
                i += 3
                continue

        out.append(ch)
        i += 1

    return "".join(out)


def classify_imports(stripped: str) -> tuple[list[str], bool]:
    """Return (imports, is_standalone_core_only)."""
    imports = IMPORT_RE.findall(stripped)
    for imp in imports:
        root = imp.split(".")[0]
        if root not in ("Init",):
            return imports, False
    return imports, True


def scan_static(text: str) -> dict[str, Any]:
    """Run lexer-aware static hygiene scan on Lean source text."""
    stripped = strip_lean_comments_and_strings(text)
    imports, is_standalone = classify_imports(stripped)

    violations: list[dict[str, Any]] = []
    seen_line_rule: set[tuple[str, int]] = set()
    lines_orig = text.splitlines()
    lines_stripped = stripped.splitlines()

    for rule_name, pattern in FORBIDDEN_WORD_PATTERNS:
        for line_no, sline in enumerate(lines_stripped, 1):
            if pattern.search(sline):
                # Collapse axiom_bare if axiom already reported on same line.
                if rule_name == "axiom_bare" and ("axiom", line_no) in seen_line_rule:
                    continue
                key = (rule_name, line_no)
                if key in seen_line_rule:
                    continue
                seen_line_rule.add(key)
                snippet = lines_orig[line_no - 1].strip() if line_no <= len(lines_orig) else sline.strip()
                violations.append(
                    {
                        "rule": rule_name,
                        "line": line_no,
                        "snippet": snippet[:160],
                    }
                )

    raw_comment_hits = 0
    for line_no, (oline, sline) in enumerate(zip(lines_orig, lines_stripped), 1):
        if RAW_INFO_RE.search(oline) and not RAW_INFO_RE.search(sline):
            raw_comment_hits += 1

    print_axiom_cmds = len(re.findall(r"^\s*#print\s+axioms\b", stripped, re.MULTILINE))
    theorem_decls = len(
        re.findall(
            r"^\s*(?:private\s+|protected\s+|noncomputable\s+)*(?:theorem|lemma)\b",
            stripped,
            re.MULTILINE,
        )
    )

    return {
        "imports": imports,
        "is_standalone_core": is_standalone,
        "violations": violations,
        "raw_comment_only_keyword_lines": raw_comment_hits,
        "print_axioms_commands": print_axiom_cmds,
        "approx_theorem_decls": theorem_decls,
    }


def parse_print_axioms(stdout: str) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Parse Lean `#print axioms` output blocks (including line-wrapped lists)."""
    entries: list[dict[str, Any]] = []
    disallowed: list[dict[str, Any]] = []
    for m_none in PRINT_AXIOMS_NONE_RE.finditer(stdout):
        entries.append({"decl": m_none.group(1), "axioms": []})
    for m_list in PRINT_AXIOMS_LIST_RE.finditer(stdout):
        decl = m_list.group(1)
        ax_raw = " ".join(m_list.group(2).split())
        axioms = [a.strip() for a in ax_raw.split(",") if a.strip()] if ax_raw else []
        entries.append({"decl": decl, "axioms": axioms})
        bad = [a for a in axioms if a not in ALLOWED_AXIOM_SET]
        if bad:
            disallowed.append({"decl": decl, "disallowed_axioms": bad})
    return entries, disallowed


def compile_lean(
    lean_bin: str,
    lean_path: Path,
    olean_path: Path | None,
    timeout_s: int,
) -> dict[str, Any]:
    """Compile a single unmodified .lean file with `lean`."""
    resolved = lean_path.resolve()
    cmd = [lean_bin, str(resolved)]
    if olean_path is not None:
        cmd.extend(["-o", str(olean_path.resolve())])
    t0 = time.monotonic()
    try:
        proc = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=timeout_s,
            cwd=str(resolved.parent),
        )
        elapsed = time.monotonic() - t0
        rc = proc.returncode
        stdout = proc.stdout
        stderr = proc.stderr
        timed_out = False
    except subprocess.TimeoutExpired as exc:
        elapsed = time.monotonic() - t0
        rc = -1
        stdout = (exc.stdout or b"").decode("utf-8", errors="replace") if isinstance(exc.stdout, bytes) else (exc.stdout or "")
        stderr = (exc.stderr or b"").decode("utf-8", errors="replace") if isinstance(exc.stderr, bytes) else (exc.stderr or "")
        timed_out = True

    combined = stdout + "\n" + stderr
    sorry_warnings = [
        line.strip()[:200]
        for line in combined.splitlines()
        if SORRY_WARN_RE.search(line)
    ]
    error_lines = [
        line.strip()[:240]
        for line in combined.splitlines()
        if ": error" in line or line.startswith("error:")
    ]
    warning_lines = [
        line.strip()[:240]
        for line in combined.splitlines()
        if ": warning" in line or line.startswith("warning:")
    ]
    entries, disallowed = parse_print_axioms(stdout)

    return {
        "returncode": rc,
        "timed_out": timed_out,
        "elapsed_s": round(elapsed, 3),
        "stdout_lines": len(stdout.splitlines()),
        "stderr_lines": len(stderr.splitlines()),
        "error_count": len(error_lines),
        "warning_count": len(warning_lines),
        "error_samples": error_lines[:8],
        "warning_samples": warning_lines[:8],
        "sorry_warnings": sorry_warnings[:8],
        "print_axioms_count": len(entries),
        "print_axioms_disallowed": disallowed,
        "print_axioms_unique_axioms": sorted({ax for e in entries for ax in e["axioms"]}),
        "olean_written": bool(olean_path is not None and olean_path.exists()),
    }


KERNEL_AUDITOR_LEAN = r"""
import Lean
open Lean

private def jsonEscape (s : String) : String := Id.run do
  let mut out := ""
  for c in s.toList do
    if c == '"' then out := out ++ "\\\""
    else if c == '\\' then out := out ++ "\\\\"
    else if c == '\n' then out := out ++ "\\n"
    else if c == '\r' then out := out ++ "\\r"
    else if c == '\t' then out := out ++ "\\t"
    else out := out.push c
  return out

private def jsonStr (s : String) : String := "\"" ++ jsonEscape s ++ "\""

private def jsonStrList (xs : List String) : String :=
  "[" ++ String.intercalate "," (xs.map jsonStr) ++ "]"

private def collectDeps (env : Environment) (roots : Array Name) :
    NameSet × NameSet := Id.run do
  let mut visited : NameSet := {}
  let mut stack : List Name := roots.toList
  let mut usedAxioms : NameSet := {}
  let mut usedUnsafeRec : NameSet := {}
  while !stack.isEmpty do
    match stack with
    | [] => break
    | n :: rest =>
      stack := rest
      if visited.contains n then continue
      visited := visited.insert n
      if n.toString.endsWith "._unsafe_rec" then
        usedUnsafeRec := usedUnsafeRec.insert n
      match env.find? n with
      | none => continue
      | some c =>
        match c with
        | .axiomInfo v =>
          usedAxioms := usedAxioms.insert n
          for dep in v.type.getUsedConstants do
            if !visited.contains dep then stack := dep :: stack
        | .defnInfo v =>
          for dep in v.type.getUsedConstants do
            if !visited.contains dep then stack := dep :: stack
          for dep in v.value.getUsedConstants do
            if !visited.contains dep then stack := dep :: stack
        | .thmInfo v =>
          for dep in v.type.getUsedConstants do
            if !visited.contains dep then stack := dep :: stack
          for dep in v.value.getUsedConstants do
            if !visited.contains dep then stack := dep :: stack
        | .opaqueInfo v =>
          for dep in v.type.getUsedConstants do
            if !visited.contains dep then stack := dep :: stack
          for dep in v.value.getUsedConstants do
            if !visited.contains dep then stack := dep :: stack
        | .quotInfo v =>
          for dep in v.type.getUsedConstants do
            if !visited.contains dep then stack := dep :: stack
        | .inductInfo v =>
          for dep in v.type.getUsedConstants do
            if !visited.contains dep then stack := dep :: stack
        | .ctorInfo v =>
          for dep in v.type.getUsedConstants do
            if !visited.contains dep then stack := dep :: stack
        | .recInfo v =>
          for dep in v.type.getUsedConstants do
            if !visited.contains dep then stack := dep :: stack
  return (usedAxioms, usedUnsafeRec)

private def isAllowedAxiom (n : Name) : Bool :=
  n == `propext || n == `Classical.choice || n == `Quot.sound

private def auditOneModule (modNameStr : String) : IO String := do
  let modName := Name.mkSimple modNameStr
  let env ← importModules #[{ module := modName }] {}
  let some modIdx := env.getModuleIdx? modName
    | throw (IO.userError s!"module not found: {modNameStr}")
  let modData := env.header.moduleData[modIdx.toNat]!
  let mut safeDefNames : NameSet := {}
  for c in modData.constants do
    match c with
    | .defnInfo v =>
      match v.safety with
      | .safe => safeDefNames := safeDefNames.insert c.name
      | _ => pure ()
    | _ => pure ()

  let mut allRoots : Array Name := #[]
  let mut safeRoots : Array Name := #[]
  let mut thmRoots : Array Name := #[]
  let mut badDecls : Array String := #[]
  let mut unsafeRecHelpers : Array String := #[]
  let mut thmCount : Nat := 0
  let mut defCount : Nat := 0
  let mut indCount : Nat := 0

  for c in modData.constants do
    let name := c.name
    let nstr := name.toString
    allRoots := allRoots.push name
    let isUnsafeRec := nstr.endsWith "._unsafe_rec"
    match c with
    | .axiomInfo _ =>
      if !isAllowedAxiom name then
        badDecls := badDecls.push s!"axiom:{nstr}"
      safeRoots := safeRoots.push name
    | .quotInfo _ =>
      badDecls := badDecls.push s!"quot:{nstr}"
    | .opaqueInfo _ =>
      badDecls := badDecls.push s!"opaque:{nstr}"
    | .defnInfo v =>
      defCount := defCount + 1
      match v.safety with
      | .safe =>
        safeRoots := safeRoots.push name
      | .unsafe =>
        badDecls := badDecls.push s!"unsafe:{nstr}"
      | .partial =>
        if isUnsafeRec then
          let baseStr := (nstr.dropEnd "._unsafe_rec".length).toString
          let baseName := baseStr.toName
          if safeDefNames.contains baseName then
            unsafeRecHelpers := unsafeRecHelpers.push nstr
          else
            badDecls := badDecls.push s!"orphan_unsafe_rec:{nstr}"
        else
          badDecls := badDecls.push s!"partial:{nstr}"
    | .thmInfo _ =>
      thmCount := thmCount + 1
      thmRoots := thmRoots.push name
      safeRoots := safeRoots.push name
    | .inductInfo _ =>
      indCount := indCount + 1
      if c.isUnsafe then badDecls := badDecls.push s!"unsafe_induct:{nstr}"
      safeRoots := safeRoots.push name
    | _ =>
      if c.isUnsafe then badDecls := badDecls.push s!"unsafe:{nstr}"
      if c.isPartial then badDecls := badDecls.push s!"partial:{nstr}"
      if !isUnsafeRec then safeRoots := safeRoots.push name

  let (allAxioms, _) := collectDeps env allRoots
  let (safeAxioms, _) := collectDeps env safeRoots
  let (_, thmUnsafeRec) := collectDeps env thmRoots
  let badAll := allAxioms.toList.filter (fun n => !isAllowedAxiom n)
  let badSafe := safeAxioms.toList.filter (fun n => !isAllowedAxiom n)
  let thmBadRec := thmUnsafeRec.toList.map Name.toString
  let allAxList := (allAxioms.toList.map Name.toString).mergeSort (· < ·)
  let safeAxList := (safeAxioms.toList.map Name.toString).mergeSort (· < ·)
  let badAllList := (badAll.map Name.toString).mergeSort (· < ·)
  let badSafeList := (badSafe.map Name.toString).mergeSort (· < ·)
  return "{" ++
    s!"\"module\":{jsonStr modNameStr}," ++
    s!"\"total_constants\":{modData.constants.size}," ++
    s!"\"theorem_constants\":{thmCount}," ++
    s!"\"def_constants\":{defCount}," ++
    s!"\"induct_constants\":{indCount}," ++
    s!"\"compiler_unsafe_rec_helpers\":{unsafeRecHelpers.size}," ++
    s!"\"safe_used_axioms\":{jsonStrList safeAxList}," ++
    s!"\"all_used_axioms\":{jsonStrList allAxList}," ++
    s!"\"bad_safe_axioms\":{jsonStrList badSafeList}," ++
    s!"\"bad_all_axioms\":{jsonStrList badAllList}," ++
    s!"\"bad_decls\":{jsonStrList badDecls.toList}," ++
    s!"\"thm_refs_to_unsafe_rec\":{jsonStrList thmBadRec}" ++
    "}"

def main (args : List String) : IO Unit := do
  initSearchPath (← findSysroot)
  for modNameStr in args do
    let line ← auditOneModule modNameStr
    IO.println line
"""


def run_kernel_audit_batch(
    lean_bin: str,
    temp_dir: Path,
    mod_names: list[str],
    timeout_s: int,
) -> tuple[dict[str, dict[str, Any]], str | None]:
    """Run one batched Lean 4 kernel audit over all compiled .olean module names."""
    if not mod_names:
        return {}, None
    auditor_path = temp_dir / "_KernelAxiomAuditor.lean"
    auditor_path.write_text(KERNEL_AUDITOR_LEAN, encoding="utf-8")

    libdir = subprocess.check_output([lean_bin, "--print-libdir"], text=True).strip()
    env = os.environ.copy()
    env["LEAN_PATH"] = f"{temp_dir}:{libdir}"

    try:
        proc = subprocess.run(
            [lean_bin, "--run", str(auditor_path), *mod_names],
            capture_output=True,
            text=True,
            env=env,
            timeout=max(timeout_s, 30 * len(mod_names)),
        )
    except subprocess.TimeoutExpired:
        return {}, "kernel auditor timed out"

    if proc.returncode != 0:
        err = (proc.stderr or proc.stdout).strip()[:800]
        return {}, f"kernel auditor failed (rc={proc.returncode}): {err}"

    results: dict[str, dict[str, Any]] = {}
    for line in proc.stdout.splitlines():
        s = line.strip()
        if not s.startswith("{"):
            continue
        obj = json.loads(s)
        results[obj["module"]] = obj
    missing = [m for m in mod_names if m not in results]
    if missing:
        return results, f"kernel auditor missing output for: {missing}"
    return results, None


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def audit_directory(
    staging_dir: Path,
    lean_bin: str,
    timeout_s: int,
    compile_snapshots: bool = True,
) -> dict[str, Any]:
    lean_version = subprocess.check_output([lean_bin, "--version"], text=True).strip()
    files = sorted(staging_dir.rglob("*.lean"))
    records: list[dict[str, Any]] = []
    olean_jobs: list[tuple[int, str]] = []

    t_start = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="p5_w22_lean_audit_") as td:
        temp_dir = Path(td)
        for idx, fpath in enumerate(files):
            rel = str(fpath.relative_to(staging_dir))
            raw_bytes = fpath.read_bytes()
            text = raw_bytes.decode("utf-8", errors="replace")
            digest = hashlib.sha256(raw_bytes).hexdigest()
            static = scan_static(text)
            is_standalone = static["is_standalone_core"]
            is_top_level = fpath.parent == staging_dir

            olean_path: Path | None = None
            mod_name: str | None = None
            if is_standalone:
                mod_name = f"AuditMod_{idx}"
                olean_path = temp_dir / f"{mod_name}.olean"

            if is_standalone or compile_snapshots:
                comp = compile_lean(lean_bin, fpath, olean_path, timeout_s=timeout_s if is_standalone else min(timeout_s, 20))
            else:
                comp = None

            if is_standalone and comp is not None and comp["olean_written"] and mod_name is not None:
                olean_jobs.append((idx, mod_name))

            records.append(
                {
                    "file": rel,
                    "scope": "standalone_staging" if (is_top_level and is_standalone) else ("standalone_subdir" if is_standalone else "external_import_snapshot"),
                    "bytes": len(raw_bytes),
                    "sha256": digest,
                    "static": static,
                    "compile": comp,
                    "kernel_audit": None,
                    "status": "PENDING",
                    "rejection_reasons": [],
                }
            )

        kernel_results, kernel_err = run_kernel_audit_batch(
            lean_bin=lean_bin,
            temp_dir=temp_dir,
            mod_names=[m for _, m in olean_jobs],
            timeout_s=timeout_s,
        )
        for rec_idx, mod_name in olean_jobs:
            records[rec_idx]["kernel_audit"] = kernel_results.get(mod_name)

    # Compute fail-closed verdict per file.
    for rec in records:
        reasons: list[str] = []
        static = rec["static"]
        comp = rec["compile"]
        ka = rec["kernel_audit"]

        if static["violations"]:
            rules = sorted({v["rule"] for v in static["violations"]})
            reasons.append(f"static_violations:{rules}")

        if comp is None:
            reasons.append("not_compiled_external_import")
        else:
            if comp["timed_out"]:
                reasons.append("compile_timeout")
            elif comp["returncode"] != 0:
                reasons.append(f"compile_failed_rc_{comp['returncode']}")
            if comp["sorry_warnings"]:
                reasons.append("sorry_warning")
            if comp["print_axioms_disallowed"]:
                reasons.append("disallowed_print_axioms")

        if rec["static"]["is_standalone_core"]:
            if comp is not None and comp["returncode"] == 0:
                if ka is None:
                    reasons.append(f"kernel_audit_missing:{kernel_err or 'unknown'}")
                else:
                    if ka["bad_all_axioms"]:
                        reasons.append(f"kernel_bad_all_axioms:{ka['bad_all_axioms']}")
                    if ka["bad_safe_axioms"]:
                        reasons.append(f"kernel_bad_safe_axioms:{ka['bad_safe_axioms']}")
                    if ka["bad_decls"]:
                        reasons.append(f"kernel_bad_decls:{ka['bad_decls']}")
                    if ka["thm_refs_to_unsafe_rec"]:
                        reasons.append(f"kernel_thm_refs_unsafe_rec:{ka['thm_refs_to_unsafe_rec']}")

        rec["rejection_reasons"] = reasons
        if not reasons:
            rec["status"] = "PASS"
        elif rec["static"]["is_standalone_core"]:
            rec["status"] = "REJECTED"
        else:
            rec["status"] = "REJECTED_EXTERNAL_IMPORT" if (comp and comp["returncode"] != 0 and not static["violations"]) else "REJECTED"

    standalone = [r for r in records if r["static"]["is_standalone_core"]]
    snapshots = [r for r in records if not r["static"]["is_standalone_core"]]
    standalone_passed = [r for r in standalone if r["status"] == "PASS"]
    standalone_rejected = [r for r in standalone if r["status"] != "PASS"]
    snapshot_static_viol = [r for r in snapshots if r["static"]["violations"]]
    snapshot_compile_ok = [r for r in snapshots if r["compile"] is not None and r["compile"]["returncode"] == 0]
    all_used_axioms_standalone = sorted(
        {
            ax
            for r in standalone
            if r["kernel_audit"] is not None
            for ax in r["kernel_audit"]["all_used_axioms"]
        }
    )
    total_constants_standalone = sum(
        r["kernel_audit"]["total_constants"]
        for r in standalone
        if r["kernel_audit"] is not None
    )
    total_theorems_standalone = sum(
        r["kernel_audit"]["theorem_constants"]
        for r in standalone
        if r["kernel_audit"] is not None
    )
    total_print_axioms_cmds = sum(r["static"]["print_axioms_commands"] for r in standalone)
    total_print_axioms_lines = sum(
        r["compile"]["print_axioms_count"] for r in standalone if r["compile"] is not None
    )
    total_comment_only_hits = sum(r["static"]["raw_comment_only_keyword_lines"] for r in standalone)

    return {
        "schema": "pod5_lean/audit_report/1",
        "auditor": "p5_w22/audit_lean_staging.py",
        "lean_bin": lean_bin,
        "lean_version": lean_version,
        "staging_dir": str(staging_dir),
        "allowed_axioms": list(ALLOWED_AXIOMS),
        "elapsed_s": round(time.monotonic() - t_start, 3),
        "kernel_auditor_error": kernel_err,
        "summary": {
            "total_lean_files": len(records),
            "standalone_files": len(standalone),
            "standalone_passed": len(standalone_passed),
            "standalone_rejected": len(standalone_rejected),
            "standalone_all_passed": len(standalone_rejected) == 0 and len(standalone) > 0,
            "standalone_total_constants": total_constants_standalone,
            "standalone_total_theorems": total_theorems_standalone,
            "standalone_print_axioms_commands": total_print_axioms_cmds,
            "standalone_print_axioms_output_lines": total_print_axioms_lines,
            "standalone_unique_kernel_axioms": all_used_axioms_standalone,
            "standalone_comment_only_keyword_lines_ignored": total_comment_only_hits,
            "external_snapshot_files": len(snapshots),
            "external_snapshot_compile_ok": len(snapshot_compile_ok),
            "external_snapshot_static_violations": len(snapshot_static_viol),
            "overall_all_files_passed": all(r["status"] == "PASS" for r in records),
        },
        "files": records,
    }


def run_self_test(lean_bin: str, timeout_s: int) -> dict[str, Any]:
    """Verify the auditor catches every forbidden construct and accepts clean files."""
    fixtures: list[tuple[str, str, bool]] = [
        (
            "clean_with_comments.lean",
            """/-!
Zero sorry, zero admit, zero axiom, zero native_decide, zero unsafe, zero partial.
Nested /- sorry admit -/ comment check.
-/
-- Another comment: sorry admit axiom foo : False
def s : String := "sorry admit axiom foo : False /- not a comment"
def f (x : Nat) : Nat := x + 1
def f' (x : Nat) : Nat := f x
theorem t_clean : ∀ x : Nat, f' x = x + 1 := fun _ => rfl
theorem t_prime' : ∀ x : Nat, f' x = x + 1 := fun _ => rfl
theorem t_propext (p : Prop) (hp : p) : p = True := propext ⟨fun _ => trivial, fun _ => hp⟩
#print axioms t_clean
#print axioms t_prime'
#print axioms t_propext
""",
            True,
        ),
        (
            "bad_sorry.lean",
            """theorem t_bad : 1 = 2 := by sorry
#print axioms t_bad
""",
            False,
        ),
        (
            "bad_admit.lean",
            """theorem t_bad : 1 = 2 := by admit
#print axioms t_bad
""",
            False,
        ),
        (
            "bad_custom_axiom.lean",
            """axiom cheat : False
theorem t_bad : 1 = 2 := False.elim cheat
#print axioms t_bad
""",
            False,
        ),
        (
            "bad_private_axiom.lean",
            """private axiom cheat : False
theorem t_bad : 1 = 2 := False.elim cheat
""",
            False,
        ),
        (
            "bad_native_decide.lean",
            """theorem t_bad : 2 + 2 = 4 := by native_decide
#print axioms t_bad
""",
            False,
        ),
        (
            "bad_partial.lean",
            """partial def loop : Nat := loop
""",
            False,
        ),
        (
            "bad_unsafe.lean",
            """unsafe def boom : Nat := 0
""",
            False,
        ),
        (
            "bad_disguised_macro_sorry.lean",
            """macro "magic_proof" : tactic => `(tactic| exact sorryAx _ false)
theorem t_bad : 1 = 2 := by magic_proof
""",
            False,
        ),
        (
            "bad_print_axioms_unmarked_custom_axiom.lean",
            """axiom sneaky : True
def use_sneaky : True := sneaky
""",
            False,
        ),
    ]

    with tempfile.TemporaryDirectory(prefix="p5_w22_selftest_") as td:
        staging = Path(td)
        for fname, content, _ in fixtures:
            (staging / fname).write_text(content, encoding="utf-8")
        report = audit_directory(staging, lean_bin=lean_bin, timeout_s=timeout_s, compile_snapshots=False)

    by_name = {r["file"]: r for r in report["files"]}
    cases: list[dict[str, Any]] = []
    all_ok = True
    for fname, _, expected_pass in fixtures:
        rec = by_name[fname]
        got_pass = rec["status"] == "PASS"
        ok = got_pass == expected_pass
        if not ok:
            all_ok = False
        cases.append(
            {
                "fixture": fname,
                "expected_pass": expected_pass,
                "got_pass": got_pass,
                "ok": ok,
                "status": rec["status"],
                "rejection_reasons": rec["rejection_reasons"],
            }
        )
    return {
        "schema": "pod5_lean/audit_self_test/1",
        "all_passed": all_ok,
        "cases_passed": sum(1 for c in cases if c["ok"]),
        "cases_total": len(cases),
        "cases": cases,
    }


def resolve_lean_toolchain_bin(lean_bin: str) -> str:
    """Resolve an elan shim to the concrete toolchain lean binary so cwd changes
    (e.g. compiling temp self-test files in /tmp) cannot silently switch Lean versions.
    """
    try:
        libdir = subprocess.check_output([lean_bin, "--print-libdir"], text=True).strip()
        candidate = Path(libdir).parents[1] / "bin" / "lean"
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return str(candidate)
    except Exception:
        pass
    return lean_bin


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    default_staging = Path(__file__).resolve().parent.parent / "staging"
    default_out = Path(__file__).resolve().parent / "audit_report.json"

    parser.add_argument("--staging-dir", type=Path, default=default_staging)
    parser.add_argument("--out", type=Path, default=default_out)
    parser.add_argument("--lean", type=str, default=None)
    parser.add_argument("--timeout", type=int, default=120)
    parser.add_argument(
        "--skip-snapshot-compile",
        action="store_true",
        help="Still run static scan on external-import snapshot files, but skip invoking lean on them.",
    )
    parser.add_argument(
        "--strict-all",
        action="store_true",
        help="Exit nonzero if external-import snapshot files also fail.",
    )
    parser.add_argument(
        "--self-test",
        action="store_true",
        help="Run built-in synthetic pass/fail fixture suite and write result to --out.",
    )
    args = parser.parse_args()

    lean_bin = args.lean
    if lean_bin is None:
        hb = Path("/opt/homebrew/bin/lean")
        lean_bin = str(hb) if hb.exists() else (shutil.which("lean") or "")
    if not lean_bin or not Path(lean_bin).exists():
        print(f"ERROR: lean executable not found: {lean_bin!r}", file=sys.stderr)
        return 2

    lean_bin = resolve_lean_toolchain_bin(lean_bin)

    if args.self_test:
        res = run_self_test(lean_bin=lean_bin, timeout_s=args.timeout)
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
        print(f"SELF-TEST: {res['cases_passed']}/{res['cases_total']} passed (all_passed={res['all_passed']})")
        return 0 if res["all_passed"] else 1

    if not args.staging_dir.is_dir():
        print(f"ERROR: staging dir not found: {args.staging_dir}", file=sys.stderr)
        return 2

    report = audit_directory(
        staging_dir=args.staging_dir,
        lean_bin=lean_bin,
        timeout_s=args.timeout,
        compile_snapshots=not args.skip_snapshot_compile,
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    s = report["summary"]
    print(
        f"AUDITED {s['total_lean_files']} files in {report['elapsed_s']}s | "
        f"standalone: {s['standalone_passed']}/{s['standalone_files']} PASS "
        f"(constants={s['standalone_total_constants']}, theorems={s['standalone_total_theorems']}, "
        f"axioms={s['standalone_unique_kernel_axioms']}) | "
        f"external_snapshots: {s['external_snapshot_files']} "
        f"(compile_ok={s['external_snapshot_compile_ok']}, static_viol={s['external_snapshot_static_violations']})"
    )
    if s["standalone_rejected"]:
        for rec in report["files"]:
            if rec["static"]["is_standalone_core"] and rec["status"] != "PASS":
                print(f"  REJECTED: {rec['file']} -> {rec['rejection_reasons']}")
    if args.strict_all:
        return 0 if s["overall_all_files_passed"] else 1
    return 0 if s["standalone_all_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
