#!/usr/bin/env python3
"""PreInvocation hook: compaction recovery + silent diagnostic prior-art recall.

- Strictly gated on invocationNum == 0 (never spams mid-turn tool loops).
- Automatically detects compaction or WORKING_STATE.md edits and re-injects
  WORKING_STATE.md seamlessly.
- Silently runs a < 40 ms FTS5 recall query on lastUserInput and injects top
  diagnostic prior-art hits (NEVER blocks, NEVER bans).
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path("/home/callard/shannon").resolve()
WORKING_STATE = REPO_ROOT / "memory" / "WORKING_STATE.md"
STATE_DIR = REPO_ROOT / ".agents" / "state"

sys.path.insert(0, str(REPO_ROOT / "scripts"))
import archive_search  # noqa: E402


def state_file(conv_id: str) -> Path:
    safe_id = "".join(c for c in conv_id if c.isalnum() or c in "-_")[:80] or "default"
    return STATE_DIR / f"{safe_id}.json"


def load_state(conv_id: str) -> dict:
    p = state_file(conv_id)
    if p.is_file():
        try:
            return json.loads(p.read_text(encoding="utf-8"))
        except Exception:
            pass
    return {"last_steps": -1, "state_sha1": "", "last_user_sha1": ""}


def save_state(conv_id: str, st: dict) -> None:
    try:
        STATE_DIR.mkdir(parents=True, exist_ok=True)
        state_file(conv_id).write_text(json.dumps(st), encoding="utf-8")
    except OSError:
        pass


def main() -> int:
    try:
        raw = sys.stdin.read().strip()
        payload = json.loads(raw) if raw else {}
    except Exception:
        payload = {}

    # Gate strictly on turn start (invocationNum == 0)
    if payload.get("invocationNum", 0) != 0:
        sys.stdout.write("{}")
        return 0

    try:
        conv_id = str(payload.get("conversationId", "default"))
        init_steps = int(payload.get("initialNumSteps", 0))
        last_user = str(payload.get("lastUserInput", "")).strip()

        st = load_state(conv_id)
        ws_text = WORKING_STATE.read_text(encoding="utf-8") if WORKING_STATE.is_file() else ""
        ws_sha1 = hashlib.sha1(ws_text.encode("utf-8")).hexdigest()
        user_sha1 = hashlib.sha1(last_user.encode("utf-8")).hexdigest() if last_user else ""

        injected_parts: list[str] = []

        # 1. Self-healing compaction & state-sync check
        compacted = st["last_steps"] > 0 and init_steps < st["last_steps"]
        needs_state = (st["state_sha1"] != ws_sha1) or compacted
        if needs_state and ws_text:
            tag = "POST-COMPACTION RECOVERY" if compacted else "WORKING STATE SYNC"
            injected_parts.append(f"[{tag} — memory/WORKING_STATE.md]\n{ws_text}")

        # 2. Automatic silent prior-art recall on new substantive user input
        if last_user and user_sha1 != st.get("last_user_sha1", ""):
            terms = archive_search.extract_terms(last_user)
            if len(terms) >= 2:
                res = archive_search.search(
                    last_user,
                    limit=4,
                    expand=True,
                    skip_sync=True,
                )
                if res["hits"]:
                    injected_parts.append(
                        "[AUTO PRIOR-ART RECALL (diagnostic ONLY, NOT a ban) — "
                        "verify exact stage before proposing overlapping work]\n"
                        + archive_search.format_hits(res, compact=False)
                    )

        st["last_steps"] = init_steps
        st["state_sha1"] = ws_sha1
        st["last_user_sha1"] = user_sha1
        save_state(conv_id, st)

        if injected_parts:
            out = {
                "injectSteps": [
                    {"systemMessage": {"systemMessage": "\n\n".join(injected_parts)}}
                ]
            }
        else:
            out = {}
    except Exception:
        out = {}

    sys.stdout.write(json.dumps(out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
