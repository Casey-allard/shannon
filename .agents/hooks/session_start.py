#!/usr/bin/env python3
"""SessionStart hook: self-heal archive index, inject WORKING_STATE.md, report any hook errors."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

HOOK_DIR = Path(__file__).resolve().parent
REPO_ROOT = HOOK_DIR.parent.parent
sys.path.insert(0, str(HOOK_DIR))
sys.path.insert(0, str(REPO_ROOT / "scripts"))

import _hook_utils as hu  # noqa: E402
import archive_index  # noqa: E402


def main() -> int:
    try:
        raw = sys.stdin.read().strip()
        payload = json.loads(raw) if raw else {}
    except Exception as exc:
        hu.log_hook_error("session_start.stdin", exc)
        payload = {}

    try:
        stats = archive_index.ensure_synced(quiet=True)
        ws_text = hu.WORKING_STATE.read_text(encoding="utf-8") if hu.WORKING_STATE.is_file() else ""
        sha1 = hashlib.sha1(ws_text.encode("utf-8")).hexdigest()
        conv_id = str(payload.get("conversationId", "default"))
        hu.save_state(conv_id, {"last_steps": 0, "state_sha1": sha1, "last_user_sha1": ""})

        parts = [
            (
                f"[Shannon C7 Auto-Memory Active — {stats.get('files', 0)} files / "
                f"{stats.get('chunks', 0)} indexed chunks synced in "
                f"{stats.get('seconds', 0):.3f}s ({stats.get('action', 'ok')})]\n"
                "Query full archive (docs/Lean/TeX/code) at 0 context cost via: "
                "`PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py \"<terms>\"` "
                "(and `python3 -B scripts/atlas_query.py --open-seams`)"
            )
        ]
        err_notice = hu.recent_error_notice()
        if err_notice:
            parts.append(err_notice)
        if ws_text:
            parts.append(ws_text)

        out = {"injectSteps": [{"systemMessage": {"systemMessage": "\n\n".join(parts)}}]}
    except Exception as exc:
        hu.log_hook_error("session_start", exc)
        out = {}

    sys.stdout.write(json.dumps(out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
