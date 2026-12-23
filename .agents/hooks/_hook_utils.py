#!/usr/bin/env python3
"""Shared utilities for Shannon C7 lifecycle hooks.

Zero silent failures: any unexpected hook exception is appended with timestamp
and traceback to .agents/state/hook_errors.log while the hook still exits cleanly
so the agent loop is never wedged.
"""
from __future__ import annotations

import datetime
import json
import traceback
from pathlib import Path

REPO_ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
WORKING_STATE = REPO_ROOT / "memory" / "WORKING_STATE.md"
STATE_DIR = REPO_ROOT / ".agents" / "state"
ERROR_LOG = STATE_DIR / "hook_errors.log"


def state_file(conv_id: str) -> Path:
    safe_id = "".join(c for c in conv_id if c.isalnum() or c in "-_")[:80] or "default"
    return STATE_DIR / f"{safe_id}.json"


def load_state(conv_id: str) -> dict:
    p = state_file(conv_id)
    if p.is_file():
        try:
            return json.loads(p.read_text(encoding="utf-8"))
        except Exception as exc:
            log_hook_error("load_state", exc)
    return {"last_steps": -1, "state_sha1": "", "last_user_sha1": ""}


def save_state(conv_id: str, st: dict) -> None:
    try:
        STATE_DIR.mkdir(parents=True, exist_ok=True)
        state_file(conv_id).write_text(json.dumps(st), encoding="utf-8")
    except Exception as exc:
        log_hook_error("save_state", exc)


def log_hook_error(hook_name: str, exc: BaseException) -> None:
    try:
        STATE_DIR.mkdir(parents=True, exist_ok=True)
        ts = datetime.datetime.now(datetime.timezone.utc).isoformat()
        tb = "".join(traceback.format_exception(type(exc), exc, exc.__traceback__))
        with ERROR_LOG.open("a", encoding="utf-8") as fh:
            fh.write(f"=== [{ts}] {hook_name}: {type(exc).__name__}: {exc} ===\n{tb}\n")
    except Exception:
        pass


def recent_error_notice() -> str | None:
    if not ERROR_LOG.is_file() or ERROR_LOG.stat().st_size == 0:
        return None
    try:
        lines = ERROR_LOG.read_text(encoding="utf-8", errors="replace").splitlines()
        headers = [ln for ln in lines if ln.startswith("=== [")]
        if not headers:
            return None
        return (
            f"[HOOK DIAGNOSTIC] {len(headers)} error(s) logged in .agents/state/hook_errors.log "
            f"(latest: {headers[-1]}). Run `python -B scripts/repo_health.py` to inspect."
        )
    except Exception:
        return None
