#!/opt/homebrew/opt/python@3.15/bin/python3
"""Automated zero-sorry, zero-warning, and .olean kernel-axiom auditor for
Round-2 AGY Pod 5 standalone Lean 4.32.2 staging modules.

Checks performed for every `*.lean` file in the staging directory:
  1. Source-level lexical audit (with nested `/- ... -/` block comments,
     `-- ...` line comments, and string literals properly stripped):
       - forbids `import` (expects pure Init-only standalone modules)
       - forbids `sorry`, `admit`, `native_decide`, `decide!`, `axiom`,
         `unsafe`, `partial`, `extern`, `implemented_by`, `opaque`,
         `sorryAx`, `Lean.ofReduceBool`, `Lean.trustCompiler`
       - inspects `set_option` directives for warning/linter suppression
  2. Dependency audit via `lean --deps`.
  3. Fresh compilation with `lean --json -t 0 -o <tmp>/<stem>.olean <file>`:
       - enforces exit code 0, 0 errors, 0 warnings
       - parses every `#print axioms` diagnostic and checks all reported
         axioms are in {propext, Classical.choice, Quot.sound}
  4. Exhaustive `.olean` kernel-axiom audit via a single batched Lean 4.32.2
     `--run` checker (`importModules` with `trustLevel := 0`):
       - verifies all imported modules are Init / Init.*
       - inspects EVERY constant in `modData.constNames` (including
         declarations without `#print axioms` in the source file)
       - verifies 0 custom `.axiomInfo`, 0 `.opaqueInfo`, 0 `@[extern]`,
         0 user `unsafe`, 0 user `partial`, 0 theorem dependencies on
         compiler-generated `._unsafe_rec` helpers
       - performs full transitive DFS over `type` and `value` expressions
         (`thmInfo`, `defnInfo`, `opaqueInfo`, and all other `ConstantInfo`)
         and verifies every reachable `.axiomInfo` is in
         {propext, Classical.choice, Quot.sound}
       - cross-checks source `#print axioms` theorem names against `.olean`
         constants and axiom sets.

All temporary `.olean` files and the temporary Lean checker script live in a
`TemporaryDirectory` and are removed automatically when the script exits.
"""

from __future__ import annotations

import argparse
import datetime as dt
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

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = Path(__file__).resolve().parents[7]
DEFAULT_STAGING_DIR = SCRIPT_DIR.parent / "staging"
DEFAULT_JSON_OUT = SCRIPT_DIR / "output.json"
DEFAULT_LOG_OUT = SCRIPT_DIR / "compile_axiom_log.txt"
DEFAULT_LEAN = Path("/opt/homebrew/bin/lean")

ALLOWED_AXIOMS = frozenset({"propext", "Classical.choice", "Quot.sound"})
FORBIDDEN_AXIOMS = frozenset({"sorryAx", "Lean.ofReduceBool", "Lean.trustCompiler"})

# Token patterns checked on comment- and string-stripped Lean source.
# Note: `#print axioms` uses plural `axioms`, not singular `axiom`.
FORBIDDEN_CODE_PATTERNS: list[tuple[str, re.Pattern[str]]] = [
    ("import", re.compile(r"\bimport\b")),
    ("sorry", re.compile(r"\bsorry\b")),
    ("admit", re.compile(r"\badmit\b")),
    ("native_decide", re.compile(r"\bnative_decide\b")),
    ("decide_bang", re.compile(r"\bdecide!")),
    ("axiom", re.compile(r"(?<!\.)\baxiom\b")),
    ("unsafe", re.compile(r"(?<!\.)\bunsafe\b")),
    ("partial", re.compile(r"(?<!\.)\bpartial\b")),
    ("extern", re.compile(r"(?<!\.)\bextern\b")),
    ("implemented_by", re.compile(r"(?<!\.)\bimplemented_by\b")),
    ("opaque", re.compile(r"(?<!\.)\bopaque\b")),
    ("sorryAx", re.compile(r"\bsorryAx\b")),
    ("ofReduceBool", re.compile(r"\bofReduceBool\b")),
    ("trustCompiler", re.compile(r"\btrustCompiler\b")),
    ("run_cmd", re.compile(r"\brun_cmd\b")),
    ("run_meta", re.compile(r"\brun_meta\b")),
]

SUSPICIOUS_SET_OPTION_RE = re.compile(
    r"\bset_option\s+([^\s]+)\s+([^\s;]+)"
)
PRINT_AXIOMS_RE = re.compile(
    r"^'([^']+)'\s+(?:depends on axioms:\s*\[([^\]]*)\]|does not depend on any axioms)\s*$"
)

OLEAN_CHECKER_SOURCE = r"""
import Lean
open Lean

def allowedAxioms : List Name := [``propext, ``Classical.choice, ``Quot.sound]

def isAutoUnsafeRec (n : Name) : Bool :=
  match n with
  | .str _ s => s == "_unsafe_rec" || s == "_cstage2"
  | _ => false

def collectUsedFromExpr (e : Expr) (visited : NameSet) (stack : Array Name) : Array Name :=
  Id.run do
    let mut st := stack
    for u in e.getUsedConstants do
      if !visited.contains u then
        st := st.push u
    return st

partial def collectAxiomsDFS (env : Environment) (roots : Array Name) : (NameSet × Array Name) := Id.run do
  let mut visited : NameSet := {}
  let mut axioms : NameSet := {}
  let mut unsafeDeps : Array Name := #[]
  let mut stack : Array Name := roots
  while !stack.isEmpty do
    let cname := stack.back!
    stack := stack.pop
    if visited.contains cname then continue
    visited := visited.insert cname
    match env.find? cname with
    | none => continue
    | some cinfo =>
      if cinfo.isUnsafe then
        unsafeDeps := unsafeDeps.push cname
      match cinfo with
      | .axiomInfo _ =>
        axioms := axioms.insert cname
      | .thmInfo t =>
        stack := collectUsedFromExpr t.type visited stack
        stack := collectUsedFromExpr t.value visited stack
      | .defnInfo d =>
        stack := collectUsedFromExpr d.type visited stack
        stack := collectUsedFromExpr d.value visited stack
      | .opaqueInfo o =>
        stack := collectUsedFromExpr o.type visited stack
        stack := collectUsedFromExpr o.value visited stack
      | _ =>
        stack := collectUsedFromExpr cinfo.type visited stack
  return (axioms, unsafeDeps)

def isInitModule (m : Name) : Bool :=
  let s := toString m
  s == "Init" || s.startsWith "Init."

def jsonEscape (s : String) : String :=
  let s := s.replace "\\" "\\\\"
  let s := s.replace "\"" "\\\""
  let s := s.replace "\n" "\\n"
  let s := s.replace "\r" "\\r"
  s.replace "\t" "\\t"

def jsonStrList (xs : List String) : String :=
  let inner := xs.map (fun x => "\"" ++ jsonEscape x ++ "\"")
  "[" ++ String.intercalate ", " inner ++ "]"

def main (args : List String) : IO Unit := do
  initSearchPath (← findSysroot)
  for modStr in args do
    let modName := modStr.toName
    try
      let env ← importModules #[{ module := modName }] {} (trustLevel := 0)
      match env.getModuleIdx? modName with
      | none =>
        IO.println s!"\{\"module\": \"{jsonEscape modStr}\", \"ok\": false, \"error\": \"module_idx_not_found\"}"
      | some idx =>
        let modData := env.header.moduleData[idx.toNat]!
        let nonInitImports :=
          (env.header.moduleNames.toList.filter (fun m => m != modName && !isInitModule m)).map toString
        let allImports :=
          (env.header.moduleNames.toList.filter (fun m => m != modName)).map toString
        let mut checkedCount := 0
        let mut thmCount := 0
        let mut defCount := 0
        let mut autoUnsafeRecCount := 0
        let mut axiomDecls : List String := []
        let mut opaqueDecls : List String := []
        let mut userUnsafeDecls : List String := []
        let mut userPartialDecls : List String := []
        let mut externDecls : List String := []
        let mut theoremRoots : Array Name := #[]
        let mut allRoots : Array Name := #[]
        for cname in modData.constNames do
          match env.find? cname with
          | none => continue
          | some cinfo =>
            checkedCount := checkedCount + 1
            allRoots := allRoots.push cname
            let autoRec := isAutoUnsafeRec cname
            if autoRec then
              autoUnsafeRecCount := autoUnsafeRecCount + 1
            if Lean.isExtern env cname then
              externDecls := (toString cname) :: externDecls
            if cinfo.isUnsafe && !autoRec then
              userUnsafeDecls := (toString cname) :: userUnsafeDecls
            match cinfo with
            | .axiomInfo _ =>
              axiomDecls := (toString cname) :: axiomDecls
            | .opaqueInfo _ =>
              opaqueDecls := (toString cname) :: opaqueDecls
            | .thmInfo _ =>
              thmCount := thmCount + 1
              theoremRoots := theoremRoots.push cname
            | .defnInfo d =>
              defCount := defCount + 1
              if d.safety == .partial && !autoRec then
                userPartialDecls := (toString cname) :: userPartialDecls
            | _ => pure ()
        let (unionAxioms, _) := collectAxiomsDFS env allRoots
        let (thmAxioms, thmUnsafeDeps) := collectAxiomsDFS env theoremRoots
        let axList := (unionAxioms.toList.map toString).mergeSort (· < ·)
        let thmAxList := (thmAxioms.toList.map toString).mergeSort (· < ·)
        let badUnion := unionAxioms.toList.filter (fun ax => !(allowedAxioms.contains ax))
        let mut badDepSamples : List String := []
        if !badUnion.isEmpty then
          for cname in allRoots do
            let (axs, _) := collectAxiomsDFS env #[cname]
            let bad := axs.toList.filter (fun ax => !(allowedAxioms.contains ax))
            if !bad.isEmpty && badDepSamples.length < 30 then
              let badStrs := String.intercalate "," (bad.map toString)
              badDepSamples := s!"{cname}=[{badStrs}]" :: badDepSamples
        let badThmUnsafe := (thmUnsafeDeps.toList.map toString).take 20
        let ok :=
          nonInitImports.isEmpty &&
          axiomDecls.isEmpty &&
          opaqueDecls.isEmpty &&
          userUnsafeDecls.isEmpty &&
          userPartialDecls.isEmpty &&
          externDecls.isEmpty &&
          badUnion.isEmpty &&
          badThmUnsafe.isEmpty
        IO.println (
          "{"
          ++ s!"\"module\": \"{jsonEscape modStr}\", "
          ++ s!"\"ok\": {if ok then "true" else "false"}, "
          ++ s!"\"const_count\": {checkedCount}, "
          ++ s!"\"theorem_count\": {thmCount}, "
          ++ s!"\"def_count\": {defCount}, "
          ++ s!"\"auto_unsafe_rec_count\": {autoUnsafeRecCount}, "
          ++ s!"\"import_count\": {allImports.length}, "
          ++ s!"\"non_init_imports\": {jsonStrList nonInitImports}, "
          ++ s!"\"axiom_decls\": {jsonStrList axiomDecls.reverse}, "
          ++ s!"\"opaque_decls\": {jsonStrList opaqueDecls.reverse}, "
          ++ s!"\"user_unsafe_decls\": {jsonStrList userUnsafeDecls.reverse}, "
          ++ s!"\"user_partial_decls\": {jsonStrList userPartialDecls.reverse}, "
          ++ s!"\"extern_decls\": {jsonStrList externDecls.reverse}, "
          ++ s!"\"all_axioms\": {jsonStrList axList}, "
          ++ s!"\"theorem_axioms\": {jsonStrList thmAxList}, "
          ++ s!"\"non_std_axioms\": {jsonStrList ((badUnion.map toString).mergeSort (· < ·))}, "
          ++ s!"\"bad_dep_samples\": {jsonStrList badDepSamples.reverse}, "
          ++ s!"\"thm_unsafe_deps\": {jsonStrList badThmUnsafe}"
          ++ "}"
        )
    catch e =>
      IO.println s!"\{\"module\": \"{jsonEscape modStr}\", \"ok\": false, \"error\": \"{jsonEscape (toString e)}\"}"
"""


def strip_lean_comments_and_strings(src: str) -> str:
    """Replace Lean comments (nested `/- ... -/`, `-- ...`) and string/char
    literals with spaces while preserving newlines and column offsets."""
    out: list[str] = []
    n = len(src)
    i = 0
    block_depth = 0
    in_line_comment = False
    in_string = False
    in_char = False

    while i < n:
        ch = src[i]
        nxt = src[i + 1] if i + 1 < n else ""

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
                out.append("  " if nxt != "\n" else " \n")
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

        if in_char:
            if ch == "\\" and i + 1 < n:
                out.append("  ")
                i += 2
            elif ch == "'":
                in_char = False
                out.append(" ")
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
        elif ch == "'" and i + 2 < n and (src[i + 1] == "\\" or src[i + 2] == "'"):
            in_char = True
            out.append(" ")
            i += 1
        else:
            out.append(ch)
            i += 1

    return "".join(out)


def scan_source(path: Path) -> dict[str, Any]:
    raw = path.read_text(encoding="utf-8")
    stripped = strip_lean_comments_and_strings(raw)
    raw_lines = raw.splitlines()
    hits: dict[str, list[dict[str, Any]]] = {}

    for lineno, line in enumerate(stripped.splitlines(), start=1):
        for label, pat in FORBIDDEN_CODE_PATTERNS:
            for m in pat.finditer(line):
                hits.setdefault(label, []).append(
                    {
                        "line": lineno,
                        "col": m.start() + 1,
                        "snippet": raw_lines[lineno - 1].strip()[:140],
                    }
                )

    set_options: list[dict[str, Any]] = []
    for lineno, line in enumerate(stripped.splitlines(), start=1):
        for m in SUSPICIOUS_SET_OPTION_RE.finditer(line):
            opt_name, opt_val = m.group(1), m.group(2)
            flagged = (
                "linter" in opt_name.lower()
                or "warn" in opt_name.lower()
                or "sorry" in opt_name.lower()
                or "debug" in opt_name.lower()
                or "autoimplicit" in opt_name.lower()
            )
            set_options.append(
                {
                    "line": lineno,
                    "option": opt_name,
                    "value": opt_val,
                    "flagged": flagged,
                }
            )

    print_axiom_lines = sum(
        1 for line in stripped.splitlines() if "#print axioms" in line
    )

    return {
        "sha256": hashlib.sha256(raw.encode("utf-8")).hexdigest(),
        "bytes": path.stat().st_size,
        "lines": len(raw_lines),
        "forbidden_hits": hits,
        "forbidden_hit_count": sum(len(v) for v in hits.values()),
        "set_options": set_options,
        "flagged_set_options": [s for s in set_options if s["flagged"]],
        "source_print_axioms_count": print_axiom_lines,
        "ok": (
            len(hits) == 0
            and all(not s["flagged"] for s in set_options)
        ),
    }


def check_deps(lean_bin: Path, path: Path, libdir: str) -> dict[str, Any]:
    proc = subprocess.run(
        [str(lean_bin), "--deps", str(path)],
        capture_output=True,
        text=True,
        check=False,
    )
    raw_deps = [line.strip() for line in proc.stdout.splitlines() if line.strip()]
    deps = list(dict.fromkeys(raw_deps))
    init_root = Path(libdir).resolve()
    init_olean = init_root / "Init.olean"
    init_dir = init_root / "Init"
    non_init_deps: list[str] = []
    for d in deps:
        dp = Path(d).resolve()
        if dp == init_olean or dp.is_relative_to(init_dir):
            continue
        non_init_deps.append(d)
    return {
        "returncode": proc.returncode,
        "deps": deps,
        "non_init_deps": non_init_deps,
        "stderr": proc.stderr.strip(),
        "ok": proc.returncode == 0 and len(non_init_deps) == 0,
    }


def compile_and_parse_json(
    lean_bin: Path,
    path: Path,
    olean_path: Path,
    lean_path_env: str,
) -> dict[str, Any]:
    t0 = time.perf_counter()
    env = os.environ.copy()
    env["LEAN_PATH"] = lean_path_env
    proc = subprocess.run(
        [
            str(lean_bin),
            "-R",
            str(path.parent),
            "--json",
            "-t",
            "0",
            "-o",
            str(olean_path),
            str(path),
        ],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    elapsed_s = round(time.perf_counter() - t0, 3)

    errors: list[dict[str, Any]] = []
    warnings: list[dict[str, Any]] = []
    print_axioms: list[dict[str, Any]] = []
    other_infos: list[dict[str, Any]] = []
    unparsed_lines: list[str] = []

    for line in proc.stdout.splitlines():
        s = line.strip()
        if not s:
            continue
        try:
            msg = json.loads(s)
        except json.JSONDecodeError:
            unparsed_lines.append(s[:300])
            continue
        sev = msg.get("severity", "")
        data = msg.get("data", "")
        pos = msg.get("pos", {}) or {}
        entry = {
            "line": pos.get("line"),
            "col": pos.get("column"),
            "severity": sev,
            "data": data,
        }
        if sev == "error":
            errors.append(entry)
        elif sev == "warning":
            warnings.append(entry)
        elif sev == "information":
            m = PRINT_AXIOMS_RE.match(data.strip())
            if m:
                decl_name = m.group(1)
                raw_ax = m.group(2)
                if raw_ax is None:
                    axioms: list[str] = []
                else:
                    axioms = [a.strip() for a in raw_ax.split(",") if a.strip()]
                non_std = sorted(a for a in axioms if a not in ALLOWED_AXIOMS)
                print_axioms.append(
                    {
                        "decl": decl_name,
                        "axioms": axioms,
                        "non_std": non_std,
                        "line": pos.get("line"),
                    }
                )
            else:
                other_infos.append(entry)
        else:
            other_infos.append(entry)

    stderr_text = proc.stderr.strip()
    non_std_print_axioms = [p for p in print_axioms if p["non_std"]]
    axioms_union = sorted({a for p in print_axioms for a in p["axioms"]})

    return {
        "returncode": proc.returncode,
        "elapsed_s": elapsed_s,
        "olean_exists": olean_path.exists(),
        "olean_bytes": olean_path.stat().st_size if olean_path.exists() else 0,
        "error_count": len(errors),
        "warning_count": len(warnings),
        "errors": errors[:50],
        "warnings": warnings[:50],
        "print_axioms_count": len(print_axioms),
        "print_axioms_axioms_union": axioms_union,
        "print_axioms_non_std": non_std_print_axioms,
        "print_axioms": print_axioms,
        "other_info_count": len(other_infos),
        "other_infos": other_infos[:20],
        "unparsed_stdout_lines": unparsed_lines[:20],
        "stderr": stderr_text[:1000],
        "ok": (
            proc.returncode == 0
            and olean_path.exists()
            and len(errors) == 0
            and len(warnings) == 0
            and len(non_std_print_axioms) == 0
            and len(unparsed_lines) == 0
            and stderr_text == ""
        ),
    }


def run_olean_kernel_audit(
    lean_bin: Path,
    tmp_dir: Path,
    libdir: str,
    modules: list[str],
) -> tuple[dict[str, dict[str, Any]], float, int, str]:
    checker_path = tmp_dir / "_audit_check_oleans.lean"
    checker_path.write_text(OLEAN_CHECKER_SOURCE, encoding="utf-8")

    env = os.environ.copy()
    env["LEAN_PATH"] = f"{tmp_dir}:{libdir}"
    t0 = time.perf_counter()
    proc = subprocess.run(
        [str(lean_bin), "--run", str(checker_path), *modules],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    elapsed_s = round(time.perf_counter() - t0, 3)

    results: dict[str, dict[str, Any]] = {}
    for line in proc.stdout.splitlines():
        s = line.strip()
        if not s:
            continue
        try:
            obj = json.loads(s)
        except json.JSONDecodeError:
            continue
        if "module" in obj:
            results[obj["module"]] = obj

    return results, elapsed_s, proc.returncode, proc.stderr.strip()


def run_self_test(lean_bin: Path, libdir: str) -> dict[str, Any]:
    """Negative control verifying the auditor catches sorry, admit,
    native_decide, custom axiom, warning, and forbidden axioms in .olean."""
    with tempfile.TemporaryDirectory(prefix="lean_audit_selftest_") as td:
        tmp_dir = Path(td)
        bad_file = tmp_dir / "BadSample.lean"
        bad_file.write_text(
            "\n".join(
                [
                    "axiom sneakyAxiom : False",
                    "theorem bad_sorry : 1 = 2 := by sorry",
                    "theorem bad_admit : 1 = 2 := by admit",
                    "theorem bad_native : 1 + 1 = 2 := by native_decide",
                    "theorem bad_ax : False := sneakyAxiom",
                    "theorem unused_var (x : Nat) : 0 = 0 := rfl",
                    "#print axioms bad_sorry",
                    "#print axioms bad_native",
                    "#print axioms bad_ax",
                ]
            )
            + "\n",
            encoding="utf-8",
        )
        src = scan_source(bad_file)
        comp = compile_and_parse_json(
            lean_bin, bad_file, tmp_dir / "BadSample.olean", f"{tmp_dir}:{libdir}"
        )
        olean_map, _, rc, stderr = run_olean_kernel_audit(
            lean_bin, tmp_dir, libdir, ["BadSample"]
        )
        ol = olean_map.get("BadSample", {"ok": False})
        caught = {
            "source_caught_sorry": "sorry" in src["forbidden_hits"],
            "source_caught_admit": "admit" in src["forbidden_hits"],
            "source_caught_native_decide": "native_decide" in src["forbidden_hits"],
            "source_caught_axiom": "axiom" in src["forbidden_hits"],
            "compile_caught_warnings_or_non_std": (not comp["ok"])
            and comp["warning_count"] >= 1
            and len(comp["print_axioms_non_std"]) >= 2,
            "olean_caught_custom_axiom": "BadSample.sneakyAxiom" in ol.get("axiom_decls", [])
            or "sneakyAxiom" in ol.get("axiom_decls", []),
            "olean_caught_sorryAx": "sorryAx" in ol.get("non_std_axioms", []),
            "olean_caught_native_decide_axiom": any(
                a in ("Lean.ofReduceBool", "Lean.trustCompiler")
                or "native_decide" in a
                for a in ol.get("non_std_axioms", [])
            ),
            "olean_ok_is_false": not ol.get("ok", True),
        }
        return {
            "passed": all(caught.values()) and rc == 0,
            "checks": caught,
            "checker_rc": rc,
            "checker_stderr": stderr[:400],
            "source_hits": sorted(src["forbidden_hits"].keys()),
            "compile_warnings": comp["warning_count"],
            "compile_errors": comp["error_count"],
            "compile_non_std_print_axioms": [
                p["decl"] for p in comp["print_axioms_non_std"]
            ],
            "olean_non_std_axioms": ol.get("non_std_axioms", []),
            "olean_axiom_decls": ol.get("axiom_decls", []),
        }


def format_log(report: dict[str, Any]) -> str:
    lines: list[str] = [
        f"Round-2 AGY Pod 5 Lean 4.32.2 Audit Log",
        f"Timestamp: {report['timestamp_utc']}",
        f"Lean version: {report['lean_version']}",
        f"Staging dir: {report['staging_dir']}",
        f"Overall PASS: {report['all_passed']}",
        (
            f"Files: {report['summary']['files_passed']}/{report['summary']['files_total']} passed | "
            f"Errors: {report['summary']['total_errors']} | "
            f"Warnings: {report['summary']['total_warnings']} | "
            f"Forbidden src hits: {report['summary']['total_forbidden_source_hits']} | "
            f"#print axioms checks: {report['summary']['total_print_axioms_checks']} | "
            f".olean constants audited: {report['summary']['total_olean_constants']} "
            f"({report['summary']['total_olean_theorems']} theorems, "
            f"{report['summary']['total_olean_defs']} defs)"
        ),
        "",
    ]
    for rec in report["files"]:
        status = "PASS" if rec["passed"] else "FAIL"
        comp = rec["compile"]
        ol = rec["olean"]
        src = rec["source"]
        lines.append(
            f"[{status}] {rec['file']} ({src['lines']} lines, {src['bytes']} B, "
            f"sha256={src['sha256'][:12]})"
        )
        lines.append(
            f"  compile: rc={comp['returncode']} t={comp['elapsed_s']:.3f}s "
            f"err={comp['error_count']} warn={comp['warning_count']} "
            f"olean={comp['olean_bytes']} B"
        )
        lines.append(
            f"  source:  forbidden_hits={src['forbidden_hit_count']} "
            f"flagged_set_option={len(src['flagged_set_options'])} "
            f"non_init_deps={len(rec['deps']['non_init_deps'])}"
        )
        lines.append(
            f"  #print:  count={comp['print_axioms_count']} "
            f"non_std={len(comp['print_axioms_non_std'])} "
            f"axioms={comp['print_axioms_axioms_union']}"
        )
        lines.append(
            f"  .olean:  ok={ol.get('ok')} consts={ol.get('const_count')} "
            f"thm={ol.get('theorem_count')} def={ol.get('def_count')} "
            f"auto_unsafe_rec={ol.get('auto_unsafe_rec_count')} "
            f"axiom_decls={len(ol.get('axiom_decls', []))} "
            f"opaque_decls={len(ol.get('opaque_decls', []))} "
            f"user_unsafe={len(ol.get('user_unsafe_decls', []))} "
            f"user_partial={len(ol.get('user_partial_decls', []))} "
            f"extern={len(ol.get('extern_decls', []))} "
            f"non_init_imports={ol.get('non_init_imports', [])} "
            f"all_axioms={ol.get('all_axioms', [])}"
        )
        if not rec["passed"]:
            if src["forbidden_hits"]:
                lines.append(f"  FAIL source_hits={src['forbidden_hits']}")
            if comp["errors"]:
                lines.append(f"  FAIL errors={comp['errors'][:5]}")
            if comp["warnings"]:
                lines.append(f"  FAIL warnings={comp['warnings'][:5]}")
            if comp["print_axioms_non_std"]:
                lines.append(
                    f"  FAIL non_std_print_axioms={comp['print_axioms_non_std'][:10]}"
                )
            if not ol.get("ok"):
                lines.append(f"  FAIL olean={ol}")
        for pa in comp["print_axioms"]:
            lines.append(f"    #print axioms {pa['decl']} => {pa['axioms']}")
        lines.append("")
    if report.get("self_test") is not None:
        st = report["self_test"]
        lines.append(f"Self-test (negative control): passed={st['passed']}")
        lines.append(f"  checks={st['checks']}")
    return "\n".join(lines) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Audit all standalone Lean 4.32.2 staging files."
    )
    parser.add_argument(
        "--staging-dir",
        type=Path,
        default=DEFAULT_STAGING_DIR,
        help="Directory containing standalone .lean files to audit.",
    )
    parser.add_argument(
        "--lean-bin",
        type=Path,
        default=DEFAULT_LEAN,
        help="Path to Lean 4 binary.",
    )
    parser.add_argument(
        "--json-out",
        type=Path,
        default=DEFAULT_JSON_OUT,
        help="Path to write JSON audit report.",
    )
    parser.add_argument(
        "--log-out",
        type=Path,
        default=DEFAULT_LOG_OUT,
        help="Path to write plain-text compile & axiom audit log.",
    )
    parser.add_argument(
        "--self-test",
        action="store_true",
        help="Also run negative-control self-test in a temp directory.",
    )
    args = parser.parse_args()

    staging_dir = args.staging_dir.resolve()
    lean_bin = args.lean_bin
    if not lean_bin.exists():
        found = shutil.which("lean")
        if not found:
            print("ERROR: lean binary not found", file=sys.stderr)
            return 2
        lean_bin = Path(found)

    if not staging_dir.is_dir():
        print(f"ERROR: staging dir does not exist: {staging_dir}", file=sys.stderr)
        return 2

    lean_files = sorted(staging_dir.glob("*.lean"))
    if not lean_files:
        print(f"ERROR: no .lean files found in {staging_dir}", file=sys.stderr)
        return 2

    lean_version = subprocess.run(
        [str(lean_bin), "--version"], capture_output=True, text=True, check=True
    ).stdout.strip()
    libdir = subprocess.run(
        [str(lean_bin), "--print-libdir"], capture_output=True, text=True, check=True
    ).stdout.strip()

    # Check for duplicate stems
    stems = [p.stem for p in lean_files]
    if len(stems) != len(set(stems)):
        print("ERROR: duplicate .lean stems in staging dir", file=sys.stderr)
        return 2

    file_records: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="r2_p5_w22_lean_") as td:
        tmp_dir = Path(td)
        lean_path_env = f"{tmp_dir}:{libdir}"
        compiled_modules: list[str] = []

        for idx, path in enumerate(lean_files, start=1):
            src_res = scan_source(path)
            dep_res = check_deps(lean_bin, path, libdir)
            olean_path = tmp_dir / f"{path.stem}.olean"
            comp_res = compile_and_parse_json(
                lean_bin, path, olean_path, lean_path_env
            )
            print(
                f"[{idx}/{len(lean_files)}] {path.name}: "
                f"rc={comp_res['returncode']} err={comp_res['error_count']} "
                f"warn={comp_res['warning_count']} pa={comp_res['print_axioms_count']} "
                f"t={comp_res['elapsed_s']:.2f}s",
                file=sys.stderr,
                flush=True,
            )
            if comp_res["olean_exists"]:
                compiled_modules.append(path.stem)
            file_records.append(
                {
                    "file": path.name,
                    "module": path.stem,
                    "rel_path": (
                        str(path.relative_to(REPO_ROOT))
                        if path.is_relative_to(REPO_ROOT)
                        else str(path)
                    ),
                    "source": src_res,
                    "deps": dep_res,
                    "compile": comp_res,
                    "olean": {},
                    "passed": False,
                }
            )

        olean_results, olean_elapsed_s, olean_rc, olean_stderr = run_olean_kernel_audit(
            lean_bin, tmp_dir, libdir, compiled_modules
        )

        self_test_res = run_self_test(lean_bin, libdir) if args.self_test else None

    # Merge .olean audit results and cross-check with #print axioms
    for rec in file_records:
        mod = rec["module"]
        ol = olean_results.get(
            mod,
            {
                "module": mod,
                "ok": False,
                "error": f"missing_olean_result (checker_rc={olean_rc}, stderr={olean_stderr[:200]})",
            },
        )
        rec["olean"] = ol
        pa_union = set(rec["compile"]["print_axioms_axioms_union"])
        ol_all_ax = set(ol.get("all_axioms", []))
        pa_subset_of_olean = pa_union.issubset(ol_all_ax)
        rec["cross_check"] = {
            "print_axioms_subset_of_olean": pa_subset_of_olean,
            "print_axioms_not_in_olean": sorted(pa_union - ol_all_ax),
        }
        rec["passed"] = (
            rec["source"]["ok"]
            and rec["deps"]["ok"]
            and rec["compile"]["ok"]
            and bool(ol.get("ok"))
            and pa_subset_of_olean
        )

    all_passed = all(r["passed"] for r in file_records) and olean_rc == 0
    if self_test_res is not None:
        all_passed = all_passed and bool(self_test_res["passed"])

    summary = {
        "files_total": len(file_records),
        "files_passed": sum(1 for r in file_records if r["passed"]),
        "files_failed": sum(1 for r in file_records if not r["passed"]),
        "total_lines": sum(r["source"]["lines"] for r in file_records),
        "total_bytes": sum(r["source"]["bytes"] for r in file_records),
        "total_errors": sum(r["compile"]["error_count"] for r in file_records),
        "total_warnings": sum(r["compile"]["warning_count"] for r in file_records),
        "total_forbidden_source_hits": sum(
            r["source"]["forbidden_hit_count"] for r in file_records
        ),
        "total_flagged_set_options": sum(
            len(r["source"]["flagged_set_options"]) for r in file_records
        ),
        "total_external_deps": sum(len(r["deps"]["non_init_deps"]) for r in file_records),
        "total_print_axioms_checks": sum(
            r["compile"]["print_axioms_count"] for r in file_records
        ),
        "total_non_std_print_axioms": sum(
            len(r["compile"]["print_axioms_non_std"]) for r in file_records
        ),
        "total_olean_constants": sum(
            int(r["olean"].get("const_count", 0)) for r in file_records
        ),
        "total_olean_theorems": sum(
            int(r["olean"].get("theorem_count", 0)) for r in file_records
        ),
        "total_olean_defs": sum(
            int(r["olean"].get("def_count", 0)) for r in file_records
        ),
        "total_auto_unsafe_rec": sum(
            int(r["olean"].get("auto_unsafe_rec_count", 0)) for r in file_records
        ),
        "total_axiom_decls": sum(
            len(r["olean"].get("axiom_decls", [])) for r in file_records
        ),
        "total_opaque_decls": sum(
            len(r["olean"].get("opaque_decls", [])) for r in file_records
        ),
        "total_user_unsafe_decls": sum(
            len(r["olean"].get("user_unsafe_decls", [])) for r in file_records
        ),
        "total_user_partial_decls": sum(
            len(r["olean"].get("user_partial_decls", [])) for r in file_records
        ),
        "total_extern_decls": sum(
            len(r["olean"].get("extern_decls", [])) for r in file_records
        ),
        "total_non_std_olean_axioms": sum(
            len(r["olean"].get("non_std_axioms", [])) for r in file_records
        ),
        "total_thm_unsafe_deps": sum(
            len(r["olean"].get("thm_unsafe_deps", [])) for r in file_records
        ),
        "all_axioms_union": sorted(
            {
                ax
                for r in file_records
                for ax in r["olean"].get("all_axioms", [])
            }
        ),
        "total_compile_time_s": round(
            sum(r["compile"]["elapsed_s"] for r in file_records), 3
        ),
        "olean_checker_time_s": olean_elapsed_s,
        "olean_checker_rc": olean_rc,
        "olean_checker_stderr": olean_stderr[:1000],
    }

    report: dict[str, Any] = {
        "schema": "r2_p5_w22/lean_audit/1",
        "timestamp_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "lean_bin": str(lean_bin),
        "lean_version": lean_version,
        "allowed_axioms": sorted(ALLOWED_AXIOMS),
        "staging_dir": (
            str(staging_dir.relative_to(REPO_ROOT))
            if staging_dir.is_relative_to(REPO_ROOT)
            else str(staging_dir)
        ),
        "all_passed": all_passed,
        "summary": summary,
        "self_test": self_test_res,
        "files": file_records,
    }

    args.json_out.parent.mkdir(parents=True, exist_ok=True)
    args.json_out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    args.log_out.parent.mkdir(parents=True, exist_ok=True)
    args.log_out.write_text(format_log(report), encoding="utf-8")

    print(
        f"LEAN AUDIT {'PASS' if all_passed else 'FAIL'}: "
        f"{summary['files_passed']}/{summary['files_total']} files passed, "
        f"errors={summary['total_errors']}, warnings={summary['total_warnings']}, "
        f"src_hits={summary['total_forbidden_source_hits']}, "
        f"print_axioms={summary['total_print_axioms_checks']} (non_std={summary['total_non_std_print_axioms']}), "
        f"olean_consts={summary['total_olean_constants']} "
        f"(thm={summary['total_olean_theorems']}, def={summary['total_olean_defs']}), "
        f"non_std_olean={summary['total_non_std_olean_axioms']}, "
        f"axioms={summary['all_axioms_union']}, "
        f"compile={summary['total_compile_time_s']}s, "
        f"olean_check={summary['olean_checker_time_s']}s"
    )
    if self_test_res is not None:
        print(f"SELF-TEST: passed={self_test_res['passed']} checks={self_test_res['checks']}")
    return 0 if all_passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
