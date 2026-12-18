#!/usr/bin/env python3
"""On-demand repository, archive, hook, and solver health check (diagnostic ONLY — never blocks).

Run anytime via:
  PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B /home/callard/shannon/scripts/repo_health.py
Pass --fix to self-heal archive sync, sweep stray __pycache__/*.pyc, and clear old hook error log.
"""
from __future__ import annotations

import argparse
import ast
import json
import shutil
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path("/home/callard/shannon").resolve()
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import archive_index  # noqa: E402

ERROR_LOG = REPO_ROOT / ".agents" / "state" / "hook_errors.log"
HOOKS_JSON = REPO_ROOT / ".agents" / "hooks.json"
HOOKS_DIR = REPO_ROOT / ".agents" / "hooks"
SCRATCH_DIR = REPO_ROOT / "scratch"
READONLY_PREFIXES = (
    "ShannonC7/",
    "papers/",
    "RESULTS.md",
    "research/02_discovery_stages/stage",
    "research/03_charter_probes/stage24_direct/",
    "research/04_specialized_attacks/stage25_theta_c7/",
    "research/05_exact_theta_stages/stage",
    "research/06_socratic_steps/socratic_step12_triad/",
    "research/06_socratic_steps/socratic_step13_theta_lin/",
    "research/06_socratic_steps/socratic_step14_triad/",
    "research/06_socratic_steps/socratic_step15_thm14_1_proof/",
    "research/06_socratic_steps/socratic_step16_triad/",
    "research/06_socratic_steps/socratic_step17_theta_tr_c7/",
    "research/06_socratic_steps/socratic_step18_c7_head_to_head/",
)


def check_syntax() -> list[str]:
    errors: list[str] = []
    if HOOKS_JSON.is_file():
        try:
            json.loads(HOOKS_JSON.read_text(encoding="utf-8"))
        except Exception as exc:
            errors.append(f"hooks.json invalid JSON: {exc}")
    else:
        errors.append("Missing .agents/hooks.json")

    for py_dir in (HOOKS_DIR, REPO_ROOT / "scripts"):
        if not py_dir.is_dir():
            continue
        for p in sorted(py_dir.glob("*.py")):
            try:
                ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
            except SyntaxError as exc:
                errors.append(f"{p.relative_to(REPO_ROOT)}: {exc}")
    return errors


def find_pycache() -> list[str]:
    found: list[str] = []
    for sub in ("scripts", "memory", ".agents", "verify", "search"):
        base = REPO_ROOT / sub
        if not base.is_dir():
            continue
        for p in base.rglob("__pycache__"):
            found.append(str(p.relative_to(REPO_ROOT)))
        for p in base.rglob("*.pyc"):
            found.append(str(p.relative_to(REPO_ROOT)))
    return sorted(set(found))


def check_git() -> dict:
    proc = subprocess.run(
        ["git", "status", "--porcelain"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
    ro_touched = []
    shannon_untracked = False
    for ln in lines:
        path = ln[3:].strip()
        if path == "shannon/" or path.startswith("shannon/"):
            shannon_untracked = True
        if any(path == pref.rstrip("/") or path.startswith(pref) for pref in READONLY_PREFIXES):
            ro_touched.append(path)
    return {
        "dirty_entries": len(lines),
        "shannon_nested_visible": shannon_untracked,
        "readonly_modified": ro_touched,
    }


def check_tools() -> dict:
    mods = {}
    for m in ("numpy", "scipy", "sympy", "cvxpy", "clarabel", "scs", "ortools", "sqlite3"):
        try:
            mod = __import__(m)
            mods[m] = getattr(mod, "__version__", "ok")
        except Exception:
            mods[m] = "MISSING"
    bins = {b: (shutil.which(b) is not None) for b in ("git", "g++", "rg", "lake", "lean")}
    return {"python": mods, "binaries": bins}


def main() -> int:
    ap = argparse.ArgumentParser(description="Diagnostic repo & harness health check (non-blocking)")
    ap.add_argument("--fix", action="store_true", help="Self-heal index, sweep pycache, clear error log")
    args = ap.parse_args()

    if args.fix:
        archive_index.ensure_synced(quiet=True)
        for rel in find_pycache():
            p = REPO_ROOT / rel
            if p.is_dir():
                shutil.rmtree(p, ignore_errors=True)
            elif p.is_file():
                p.unlink(missing_ok=True)
        if ERROR_LOG.is_file():
            ERROR_LOG.unlink(missing_ok=True)

    sync_info = archive_index.ensure_synced(quiet=True)
    idx_stats = archive_index.get_stats()
    syntax_errs = check_syntax()
    pycaches = find_pycache()
    scratch_items = (
        [p.name for p in SCRATCH_DIR.iterdir() if p.name != ".gitkeep"]
        if SCRATCH_DIR.is_dir()
        else []
    )
    hook_err_count = 0
    if ERROR_LOG.is_file():
        hook_err_count = sum(
            1
            for ln in ERROR_LOG.read_text(encoding="utf-8", errors="replace").splitlines()
            if ln.startswith("=== [")
        )

    report = {
        "overall": "OK" if (not syntax_errs and idx_stats.get("healthy") and hook_err_count == 0) else "ATTENTION",
        "anchors": {
            "AGENTS.md": (REPO_ROOT / "AGENTS.md").is_file(),
            "WORKING_STATE.md": (REPO_ROOT / "memory" / "WORKING_STATE.md").is_file(),
            "hooks.json": HOOKS_JSON.is_file(),
            "skills": sorted(
                p.parent.name for p in (REPO_ROOT / ".agents" / "skills").glob("*/SKILL.md")
            )
            if (REPO_ROOT / ".agents" / "skills").is_dir()
            else [],
        },
        "archive_index": {**idx_stats, "sync_action": sync_info.get("action"), "sync_seconds": sync_info.get("seconds")},
        "syntax_errors": syntax_errs,
        "hook_errors_logged": hook_err_count,
        "pycache_leftovers": pycaches,
        "scratch_items": scratch_items,
        "git": check_git(),
        "tooling": check_tools(),
    }
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
