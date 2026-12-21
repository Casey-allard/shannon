#!/usr/bin/env python3
"""Verify standalone Lean 4.32.2 staging/Base.lean compilation and axioms."""

from __future__ import annotations

import json
import re
import subprocess
import time
from pathlib import Path

LEAN_BIN = "/opt/homebrew/bin/lean"
AGENT_DIR = Path(__file__).resolve().parent
BASE_LEAN = AGENT_DIR.parent / "staging" / "Base.lean"
COMPILE_LOG = AGENT_DIR / "compile.log"
AXIOMS_LOG = AGENT_DIR / "axioms.log"
OUTPUT_JSON = AGENT_DIR / "output.json"

ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def strip_comments(src: str) -> str:
    """Remove Lean line comments and non-nested/nested block comments."""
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
    """Extract fully qualified theorem names inside namespaces."""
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
    src = BASE_LEAN.read_text(encoding="utf-8")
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
        [LEAN_BIN, str(BASE_LEAN)], capture_output=True, text=True
    )
    elapsed_s = time.perf_counter() - t0

    compile_report = (
        f"lean_version: {lean_version}\n"
        f"file: {BASE_LEAN}\n"
        f"command: {LEAN_BIN} {BASE_LEAN}\n"
        f"exit_code: {comp.returncode}\n"
        f"elapsed_seconds: {elapsed_s:.4f}\n"
        f"--- stdout ---\n{comp.stdout}"
        f"--- stderr ---\n{comp.stderr}"
    )
    COMPILE_LOG.write_text(compile_report, encoding="utf-8")

    theorems = extract_theorem_names(code)
    print_cmds = "\n".join(f"#print axioms {name}" for name in theorems)
    stdin_payload = src + "\n\n-- Automated axiom audit\n" + print_cmds + "\n"

    ax = subprocess.run(
        [LEAN_BIN, "--stdin"],
        input=stdin_payload,
        capture_output=True,
        text=True,
    )
    AXIOMS_LOG.write_text(
        f"exit_code: {ax.returncode}\n"
        f"theorem_count: {len(theorems)}\n"
        f"--- stdout ---\n{ax.stdout}"
        f"--- stderr ---\n{ax.stderr}",
        encoding="utf-8",
    )

    axiom_map: dict[str, list[str]] = {}
    all_axioms_used: set[str] = set()
    for line in ax.stdout.splitlines():
        m_none = re.match(
            r"^'([^']+)' does not depend on any axioms$", line.strip()
        )
        if m_none:
            axiom_map[m_none.group(1)] = []
            continue
        m_deps = re.match(
            r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", line.strip()
        )
        if m_deps:
            deps = [d.strip() for d in m_deps.group(2).split(",") if d.strip()]
            axiom_map[m_deps.group(1)] = deps
            all_axioms_used.update(deps)

    unexpected_axioms = sorted(all_axioms_used - ALLOWED_AXIOMS)
    missing_theorems = sorted(set(theorems) - set(axiom_map.keys()))

    ok = (
        comp.returncode == 0
        and ax.returncode == 0
        and all(v == 0 for v in forbidden_hits.values())
        and not unexpected_axioms
        and not missing_theorems
    )

    zero_axiom_theorems = sorted(k for k, v in axiom_map.items() if not v)
    classical_theorems = sorted(
        k for k, v in axiom_map.items() if "Classical.choice" in v
    )

    result = {
        "agent": "p5_w01",
        "lean_version": lean_version,
        "base_lean_path": "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/staging/Base.lean",
        "line_count": len(src.splitlines()),
        "compile_exit_code": comp.returncode,
        "compile_elapsed_seconds": round(elapsed_s, 4),
        "compile_stdout_empty": comp.stdout == "",
        "compile_stderr_empty": comp.stderr == "",
        "axiom_check_exit_code": ax.returncode,
        "forbidden_code_tokens": forbidden_hits,
        "theorem_count": len(theorems),
        "axioms_checked_count": len(axiom_map),
        "missing_theorems": missing_theorems,
        "all_axioms_used": sorted(all_axioms_used),
        "unexpected_axioms": unexpected_axioms,
        "zero_axiom_theorem_count": len(zero_axiom_theorems),
        "classical_choice_theorem_count": len(classical_theorems),
        "classical_choice_theorems": classical_theorems,
        "theorems": axiom_map,
        "all_checks_passed": ok,
    }
    OUTPUT_JSON.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

    print(json.dumps({
        "all_checks_passed": ok,
        "compile_exit_code": comp.returncode,
        "compile_elapsed_seconds": result["compile_elapsed_seconds"],
        "line_count": result["line_count"],
        "theorem_count": len(theorems),
        "axioms_checked_count": len(axiom_map),
        "zero_axiom_theorem_count": len(zero_axiom_theorems),
        "all_axioms_used": sorted(all_axioms_used),
        "unexpected_axioms": unexpected_axioms,
        "forbidden_code_tokens": forbidden_hits,
    }, indent=2))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
