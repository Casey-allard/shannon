#!/opt/homebrew/opt/python@3.15/bin/python3
"""Standalone verifier for runs/round2_agy/pod5_lean/staging/BaseV8.lean.

Runs Lean 4.32.2 compilation, strips Lean comments before checking forbidden
tokens, emits `#print axioms` for every declared theorem and co-homomorphism
witness via stdin (no extra files left behind), and writes compile.log,
axioms.log, and output.json in this agent directory.
"""
from __future__ import annotations

import hashlib
import json
import re
import subprocess
import time
from pathlib import Path

AGENT_DIR = Path(__file__).resolve().parent
STAGING_DIR = AGENT_DIR.parent / "staging"
LEAN_FILE = STAGING_DIR / "BaseV8.lean"
LEAN_BIN = "/opt/homebrew/bin/lean"

ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
FORBIDDEN_PATTERNS = {
    "sorry": r"\bsorry\b",
    "admit": r"\badmit\b",
    "native_decide": r"\bnative_decide\b",
    "partial": r"\bpartial\b",
    "unsafe": r"\bunsafe\b",
    "implemented_by": r"\bimplemented_by\b",
    "extern": r"\bextern\b",
    "axiom_decl": r"^\s*(?:private\s+|protected\s+)?axiom\b",
    "import_stmt": r"^\s*import\b",
}


def strip_lean_comments(src: str) -> str:
    """Remove nested /- ... -/ block comments and -- line comments."""
    out: list[str] = []
    i = 0
    n = len(src)
    depth = 0
    in_line = False
    while i < n:
        ch = src[i]
        nxt = src[i + 1] if i + 1 < n else ""
        if in_line:
            if ch == "\n":
                in_line = False
                out.append("\n")
            i += 1
        elif depth > 0:
            if ch == "/" and nxt == "-":
                depth += 1
                i += 2
            elif ch == "-" and nxt == "/":
                depth -= 1
                i += 2
            else:
                if ch == "\n":
                    out.append("\n")
                i += 1
        else:
            if ch == "-" and nxt == "-":
                in_line = True
                i += 2
            elif ch == "/" and nxt == "-":
                depth = 1
                i += 2
            else:
                out.append(ch)
                i += 1
    return "".join(out)


def extract_public_declarations(clean_src: str) -> list[str]:
    """Track namespace nesting and collect fully qualified theorems and coHom defs."""
    ns_stack: list[str] = []
    decls: list[str] = []
    for raw_line in clean_src.splitlines():
        line = raw_line.strip()
        m_ns = re.match(r"^namespace\s+([A-Za-z0-9_'.]+)\s*$", line)
        if m_ns:
            ns_stack.append(m_ns.group(1))
            continue
        m_end = re.match(r"^end(?:\s+([A-Za-z0-9_'.]+))?\s*$", line)
        if m_end and ns_stack:
            target = m_end.group(1)
            if target is None or target == ns_stack[-1]:
                ns_stack.pop()
            continue
        m_thm = re.match(r"^(?:protected\s+)?theorem\s+([A-Za-z0-9_']+)\b", line)
        if m_thm:
            prefix = ".".join(ns_stack)
            decls.append(f"{prefix}.{m_thm.group(1)}" if prefix else m_thm.group(1))
            continue
        m_cohom = re.match(r"^def\s+([A-Za-z0-9_']*coHom[A-Za-z0-9_']*)\b", line)
        if m_cohom:
            prefix = ".".join(ns_stack)
            decls.append(f"{prefix}.{m_cohom.group(1)}" if prefix else m_cohom.group(1))
    return decls


def main() -> None:
    src = LEAN_FILE.read_text(encoding="utf-8")
    clean_src = strip_lean_comments(src)
    sha256 = hashlib.sha256(src.encode("utf-8")).hexdigest()

    ver_proc = subprocess.run([LEAN_BIN, "--version"], capture_output=True, text=True, check=True)
    lean_version = ver_proc.stdout.strip()

    # 1. Compile standalone BaseV8.lean
    t0 = time.perf_counter()
    comp = subprocess.run([LEAN_BIN, str(LEAN_FILE)], capture_output=True, text=True)
    compile_s = round(time.perf_counter() - t0, 4)
    compile_log_text = (
        f"Command: {LEAN_BIN} {LEAN_FILE}\n"
        f"Version: {lean_version}\n"
        f"Exit code: {comp.returncode}\n"
        f"Elapsed seconds: {compile_s}\n"
        f"--- STDOUT ---\n{comp.stdout}"
        f"--- STDERR ---\n{comp.stderr}"
    )
    (AGENT_DIR / "compile.log").write_text(compile_log_text, encoding="utf-8")

    # 2. Forbidden-token screen on comment-stripped source
    forbidden_hits: dict[str, int] = {}
    for label, pattern in FORBIDDEN_PATTERNS.items():
        hits = re.findall(pattern, clean_src, flags=re.MULTILINE)
        if hits:
            forbidden_hits[label] = len(hits)

    # 3. Extract theorems + co-homomorphism witness defs and check `#print axioms`
    decls = extract_public_declarations(clean_src)
    axiom_cmds = "\n".join(f"#print axioms {d}" for d in decls) + "\n"
    t1 = time.perf_counter()
    ax_proc = subprocess.run(
        [LEAN_BIN, "--stdin"],
        input=src + "\n" + axiom_cmds,
        capture_output=True,
        text=True,
    )
    axioms_s = round(time.perf_counter() - t1, 4)
    axioms_log_text = (
        f"Command: {LEAN_BIN} --stdin (BaseV8.lean + {len(decls)} #print axioms)\n"
        f"Exit code: {ax_proc.returncode}\n"
        f"Elapsed seconds: {axioms_s}\n"
        f"--- STDOUT ---\n{ax_proc.stdout}"
        f"--- STDERR ---\n{ax_proc.stderr}"
    )
    (AGENT_DIR / "axioms.log").write_text(axioms_log_text, encoding="utf-8")

    axioms_by_decl: dict[str, list[str]] = {}
    nonstandard: dict[str, list[str]] = {}
    for line in ax_proc.stdout.splitlines():
        m_dep = re.match(r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", line.strip())
        if m_dep:
            name = m_dep.group(1)
            raw_ax = m_dep.group(2).strip()
            ax_list = [a.strip() for a in raw_ax.split(",") if a.strip()] if raw_ax else []
            axioms_by_decl[name] = ax_list
            bad = [a for a in ax_list if a not in ALLOWED_AXIOMS]
            if bad:
                nonstandard[name] = bad
            continue
        m_none = re.match(r"^'([^']+)' does not depend on any axioms$", line.strip())
        if m_none:
            axioms_by_decl[m_none.group(1)] = []

    missing_decls = [d for d in decls if d not in axioms_by_decl]
    all_axioms_used = sorted({a for axs in axioms_by_decl.values() for a in axs})
    n_lines = len(src.splitlines())
    n_bytes = len(src.encode("utf-8"))

    passed = (
        comp.returncode == 0
        and comp.stdout == ""
        and comp.stderr == ""
        and ax_proc.returncode == 0
        and ax_proc.stderr == ""
        and not forbidden_hits
        and not nonstandard
        and not missing_decls
    )

    result = {
        "agent": "r2_p5_w01",
        "pod": "pod5_lean",
        "lean_file": "runs/round2_agy/pod5_lean/staging/BaseV8.lean",
        "lean_version": lean_version,
        "sha256": sha256,
        "line_count": n_lines,
        "byte_count": n_bytes,
        "compile_exit_code": comp.returncode,
        "compile_seconds": compile_s,
        "compile_has_warnings_or_errors": bool(comp.stdout or comp.stderr),
        "axioms_check_exit_code": ax_proc.returncode,
        "axioms_check_seconds": axioms_s,
        "forbidden_token_hits": forbidden_hits,
        "declarations_checked": len(decls),
        "declarations_with_axiom_reports": len(axioms_by_decl),
        "missing_axiom_reports": missing_decls,
        "nonstandard_axioms": nonstandard,
        "all_axioms_used": all_axioms_used,
        "kernel_verified_cohom_witnesses": [d for d in decls if "coHom" in d],
        "overall_passed": passed,
    }
    (AGENT_DIR / "output.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))
    if not passed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
