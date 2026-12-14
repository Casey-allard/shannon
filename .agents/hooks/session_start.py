#!/usr/bin/env python3
"""SessionStart hook: self-heal archive index and inject compact WORKING_STATE.md."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path("/home/callard/shannon").resolve()
WORKING_STATE = REPO_ROOT / "memory" / "WORKING_STATE.md"
STATE_DIR = REPO_ROOT / ".agents" / "state"

sys.path.insert(0, str(REPO_ROOT / "scripts"))
import archive_index  # noqa: E402


def save_state(conv_id: str, state_sha1: str) -> None:
    try:
        STATE_DIR.mkdir(parents=True, exist_ok=True)
        safe_id = "".join(c for c in conv_id if c.isalnum() or c in "-_")[:80] or "default"
        p = STATE_DIR / f"{safe_id}.json"
        p.write_text(
            json.dumps({"last_steps": 0, "state_sha1": state_sha1, "last_user_sha1": ""}),
            encoding="utf-8",
        )
    except OSError:
        pass


def main() -> int:
    try:
        raw = sys.stdin.read().strip()
        payload = json.loads(raw) if raw else {}
    except Exception:
        payload = {}

    try:
        stats = archive_index.ensure_synced(quiet=True)
        ws_text = WORKING_STATE.read_text(encoding="utf-8") if WORKING_STATE.is_file() else ""
        sha1 = hashlib.sha1(ws_text.encode("utf-8")).hexdigest()
        conv_id = str(payload.get("conversationId", "default"))
        save_state(conv_id, sha1)

        msg = (
            f"[Shannon C7 Auto-Memory Active — {stats.get('files', 0)} files / "
            f"{stats.get('chunks', 0)} indexed chunks synced in "
            f"{stats.get('seconds', 0):.3f}s ({stats.get('action', 'ok')})]\n"
            "Query full 50-campaign prior art at 0 context cost via: "
            "`PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B "
            "/home/callard/shannon/scripts/archive_search.py \"<terms>\"`\n\n"
            + ws_text
        )
        out = {"injectSteps": [{"systemMessage": {"systemMessage": msg}}]}
    except Exception:
        out = {}

    sys.stdout.write(json.dumps(out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
