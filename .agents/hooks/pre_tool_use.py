#!/usr/bin/env python3
"""PreToolUse safety guard: protects read-only paths, nested clone, and RTX 4090 only.

NEVER blocks read_file, NEVER blocks mathematical exploration, NEVER imposes
artificial research caps.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

REPO_ROOT = Path("/home/callard/shannon").resolve()
ALLOW_RO_FLAG = REPO_ROOT / ".agents" / "allow_ro_write"
GPU_UNLOCK_FLAG = REPO_ROOT / ".agents" / "gpu_unlocked"

RO_TOP_PREFIXES = (
    "ShannonC7/",
    "paper/",
    "arxiv_paper_",
    "RESULTS.md",
    "shannon/",
)
CLOSED_STAGE_RE = re.compile(r"^research/stage([1-9]|[1-3][0-9]|40|41)(?:_[^/]*)?/")
STAGE26_WRITABLE_ALLOW = (
    "research/stage26_theta_c7/CORE_THEORY_MAP.md",
    "research/stage26_theta_c7/PLAN.md",
    "research/stage26_theta_c7/scratch/",
)

GIT_BAD_ADD_RE = re.compile(r"\bgit\b.*\badd\b.*(?:\s\.(?:\s|$)|\s-A(?:\s|$)|\s--all\b|\bshannon/?)")
CUDA_EXEC_RE = re.compile(r"\b(?:nvcc|torch|cupy|cuda)\b|\.cu\b")


def is_readonly_path(path_str: str) -> str | None:
    if ALLOW_RO_FLAG.exists():
        return None
    if not path_str:
        return None
    p = Path(path_str).resolve()
    sp = str(p)
    if sp.startswith("/mnt/nvme2tb"):
        return "/mnt/nvme2tb is strictly read-only."
    try:
        rel = str(p.relative_to(REPO_ROOT))
    except ValueError:
        return None
    for allowed in STAGE26_WRITABLE_ALLOW:
        if rel == allowed or rel.startswith(allowed):
            return None
    for pref in RO_TOP_PREFIXES:
        if rel == pref.rstrip("/") or rel.startswith(pref):
            return f"Read-only protected path: {rel} (create .agents/allow_ro_write to override)."
    if CLOSED_STAGE_RE.match(rel):
        return f"Closed historical stage path is read-only: {rel} (create .agents/allow_ro_write to override)."
    return None


def main() -> int:
    try:
        raw = sys.stdin.read().strip()
        payload = json.loads(raw) if raw else {}
    except Exception:
        sys.stdout.write(json.dumps({"decision": "allow"}))
        return 0

    try:
        tc = payload.get("toolCall", {})
        name = str(tc.get("name", ""))
        args = tc.get("args", {}) or {}

        if name in ("write_file", "edit_file"):
            reason = is_readonly_path(str(args.get("Path", "")))
            if reason:
                sys.stdout.write(json.dumps({"decision": "deny", "reason": reason}))
                return 0

        elif name == "run_command":
            cmd = str(args.get("CommandLine", ""))
            if GIT_BAD_ADD_RE.search(cmd):
                sys.stdout.write(
                    json.dumps(
                        {
                            "decision": "deny",
                            "reason": "Blocked unsafe git add (. / -A / shannon/). Stage explicit paths only to avoid committing the nested shannon/ clone or scratch files.",
                        }
                    )
                )
                return 0
            if (
                not GPU_UNLOCK_FLAG.exists()
                and CUDA_EXEC_RE.search(cmd)
                and 'CUDA_VISIBLE_DEVICES=""' not in cmd
                and "CUDA_VISIBLE_DEVICES=''" not in cmd
                and "CUDA_VISIBLE_DEVICES= " not in cmd
            ):
                sys.stdout.write(
                    json.dumps(
                        {
                            "decision": "deny",
                            "reason": 'Local GPU is protected by default. Prefix with CUDA_VISIBLE_DEVICES="" (or create .agents/gpu_unlocked when user authorizes RTX 4090).',
                        }
                    )
                )
                return 0
    except Exception:
        pass

    sys.stdout.write(json.dumps({"decision": "allow"}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
