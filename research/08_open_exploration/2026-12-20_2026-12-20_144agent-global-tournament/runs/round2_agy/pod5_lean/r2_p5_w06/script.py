#!/usr/bin/env python3
"""Verify standalone pure Lean 4.32.2 staging/PetbarPinch.lean compilation, tokens, and axioms."""

from __future__ import annotations

import json
import re
import subprocess
import time
from pathlib import Path

LEAN_BIN = "/opt/homebrew/bin/lean"
AGENT_DIR = Path(__file__).resolve().parent
TARGET_LEAN = AGENT_DIR.parent / "staging" / "PetbarPinch.lean"
COMPILE_LOG = AGENT_DIR / "compile.log"
AXIOMS_LOG = AGENT_DIR / "axioms.log"
OUTPUT_JSON = AGENT_DIR / "output.json"

ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def strip_comments(src: str) -> str:
    """Remove Lean line comments and nested block comments."""
    out = []
    i = 0
    n = len(src)
    depth = 0
    while i < n:
        if depth == 0 and src.startswith("--", i):
            nl = src.find("\n", i)
            i = n if nl == -1 else nl + 1
            out.append("\n")
        elif src.startswith("/-", i):
            depth += 1
            i += 2
        elif depth > 0 and src.startswith("-/", i):
            depth -= 1
            i += 2
        elif depth == 0:
            out.append(src[i])
            i += 1
        else:
            if src[i] == "\n":
                out.append("\n")
            i += 1
    return "".join(out)


def extract_theorem_names(code: str) -> list[str]:
    """Extract fully qualified non-private theorem names inside namespaces."""
    ns_stack: list[str] = []
    names: list[str] = []
    for line in code.splitlines():
        m_ns = re.match(r"^\s*namespace\s+([A-Za-z0-9_'.]+)\s*$", line)
        if m_ns:
            ns_stack.append(m_ns.group(1))
            continue
        m_end = re.match(r"^\s*end\s+([A-Za-z0-9_'.]+)\s*$", line)
        if m_end and ns_stack and ns_stack[-1] == m_end.group(1):
            ns_stack.pop()
            continue
        m_thm = re.match(r"^theorem\s+([A-Za-z0-9_']+)\b", line)
        if m_thm:
            prefix = ".".join(ns_stack)
            full = f"{prefix}.{m_thm.group(1)}" if prefix else m_thm.group(1)
            names.append(full)
    return names


def main() -> int:
    src = TARGET_LEAN.read_text(encoding="utf-8")
    code = strip_comments(src)

    forbidden_patterns = {
        "import": r"\bimport\b",
        "sorry": r"\bsorry\b",
        "admit": r"\badmit\b",
        "native_decide": r"\bnative_decide\b",
        "axiom": r"\baxiom\b",
        "unsafe": r"\bunsafe\b",
        "implemented_by": r"\bimplemented_by\b",
        "extern": r"\bextern\b",
    }
    forbidden_hits = {
        k: len(re.findall(pat, code)) for k, pat in forbidden_patterns.items()
    }

    t_ver = subprocess.run(
        [LEAN_BIN, "--version"], capture_output=True, text=True, check=True
    )
    lean_version = t_ver.stdout.strip()

    t0 = time.perf_counter()
    comp = subprocess.run(
        [LEAN_BIN, str(TARGET_LEAN)], capture_output=True, text=True
    )
    elapsed_s = time.perf_counter() - t0

    COMPILE_LOG.write_text(
        f"lean_version: {lean_version}\n"
        f"file: {TARGET_LEAN}\n"
        f"command: {LEAN_BIN} {TARGET_LEAN}\n"
        f"exit_code: {comp.returncode}\n"
        f"elapsed_seconds: {elapsed_s:.4f}\n"
        f"--- stdout ---\n{comp.stdout}"
        f"--- stderr ---\n{comp.stderr}",
        encoding="utf-8",
    )

    theorems = extract_theorem_names(code)
    print_cmds = "\n".join(f"#print axioms {name}" for name in theorems)
    stdin_payload = src + "\n\n-- Automated axiom audit\n" + print_cmds + "\n"

    t1 = time.perf_counter()
    ax = subprocess.run(
        [LEAN_BIN, "--stdin"],
        input=stdin_payload,
        capture_output=True,
        text=True,
    )
    ax_elapsed_s = time.perf_counter() - t1

    AXIOMS_LOG.write_text(
        f"exit_code: {ax.returncode}\n"
        f"elapsed_seconds: {ax_elapsed_s:.4f}\n"
        f"theorem_count: {len(theorems)}\n"
        f"--- stdout ---\n{ax.stdout}"
        f"--- stderr ---\n{ax.stderr}",
        encoding="utf-8",
    )

    used_axioms: set[str] = set()
    disallowed_axioms: dict[str, list[str]] = {}
    parsed_theorems = 0
    for line in ax.stdout.splitlines():
        m_dep = re.match(
            r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", line.strip()
        )
        m_none = re.match(
            r"^'([^']+)' does not depend on any axioms$", line.strip()
        )
        if m_dep:
            parsed_theorems += 1
            thm = m_dep.group(1)
            ax_list = [x.strip() for x in m_dep.group(2).split(",") if x.strip()]
            used_axioms.update(ax_list)
            bad = [x for x in ax_list if x not in ALLOWED_AXIOMS]
            if bad:
                disallowed_axioms[thm] = bad
        elif m_none:
            parsed_theorems += 1

    ok = (
        comp.returncode == 0
        and comp.stdout.strip() == ""
        and comp.stderr.strip() == ""
        and ax.returncode == 0
        and all(v == 0 for v in forbidden_hits.values())
        and parsed_theorems == len(theorems)
        and len(disallowed_axioms) == 0
    )

    result = {
        "agent": "r2_p5_w06",
        "pod": "pod5_lean",
        "lean_file": "../staging/PetbarPinch.lean",
        "lean_version": lean_version,
        "compile_exit_code": comp.returncode,
        "compile_elapsed_seconds": round(elapsed_s, 4),
        "compile_stdout_empty": comp.stdout.strip() == "",
        "compile_stderr_empty": comp.stderr.strip() == "",
        "axiom_check_exit_code": ax.returncode,
        "axiom_check_elapsed_seconds": round(ax_elapsed_s, 4),
        "line_count": len(src.splitlines()),
        "theorem_count": len(theorems),
        "parsed_axiom_reports": parsed_theorems,
        "forbidden_token_hits": forbidden_hits,
        "used_axioms": sorted(used_axioms),
        "disallowed_axioms": disallowed_axioms,
        "all_checks_passed": ok,
    }
    OUTPUT_JSON.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
