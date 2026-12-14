#!/usr/bin/env python3
"""PostToolUse self-healing hook: incremental full-repo archive re-index + .pyc sweep.

Silent side-effect only — NEVER overwrites tool results, always emits {}.
Any unexpected failure is logged to .agents/state/hook_errors.log (zero silent failures).
"""
from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

HOOK_DIR = Path(__file__).resolve().parent
REPO_ROOT = HOOK_DIR.parent.parent
sys.path.insert(0, str(HOOK_DIR))
sys.path.insert(0, str(REPO_ROOT / "scripts"))

import _hook_utils as hu  # noqa: E402
import archive_index  # noqa: E402

CLEAN_DIRS = [
    REPO_ROOT / "scripts",
    REPO_ROOT / "memory",
    REPO_ROOT / ".agents" / "hooks",
]


def sweep_pycache() -> None:
    for d in CLEAN_DIRS:
        if not d.is_dir():
            continue
        pc = d / "__pycache__"
        if pc.is_dir():
            shutil.rmtree(pc, ignore_errors=True)
        for f in d.glob("*.pyc"):
            try:
                f.unlink()
            except OSError:
                pass


def main() -> int:
    try:
        raw = sys.stdin.read().strip()
        payload = json.loads(raw) if raw else {}
    except Exception as exc:
        hu.log_hook_error("post_tool_use.stdin", exc)
        sys.stdout.write("{}")
        return 0

    try:
        tc = payload.get("toolCall", {})
        name = str(tc.get("name", ""))
        args = tc.get("args", {}) or {}
        if name in ("write_file", "edit_file"):
            p = str(args.get("Path", ""))
            ext = Path(p).suffix.lower()
            if ext in archive_index.EXT_TO_KIND:
                archive_index.update_single_file(p, quiet=True)
        elif name == "run_command":
            sweep_pycache()
    except Exception as exc:
        hu.log_hook_error("post_tool_use", exc)

    sys.stdout.write("{}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
