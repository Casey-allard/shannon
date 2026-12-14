#!/usr/bin/env python3
"""PostToolUse self-healing hook: incremental archive re-index + .pyc cleanup.

Silent side-effect only — NEVER overwrites tool results, always emits {}.
"""
from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

REPO_ROOT = Path("/home/callard/shannon").resolve()
CLEAN_DIRS = [
    REPO_ROOT / "scripts",
    REPO_ROOT / "memory",
    REPO_ROOT / ".agents" / "hooks",
]

sys.path.insert(0, str(REPO_ROOT / "scripts"))
import archive_index  # noqa: E402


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
    except Exception:
        sys.stdout.write("{}")
        return 0

    try:
        tc = payload.get("toolCall", {})
        name = str(tc.get("name", ""))
        args = tc.get("args", {}) or {}
        if name in ("write_file", "edit_file"):
            p = str(args.get("Path", ""))
            if p.endswith((".md", ".lean")):
                archive_index.update_single_file(p, quiet=True)
        elif name == "run_command":
            sweep_pycache()
    except Exception:
        pass

    sys.stdout.write("{}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
