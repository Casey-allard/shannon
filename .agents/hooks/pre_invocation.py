#!/usr/bin/env python3
"""PreInvocation hook: compaction recovery + zero-noise domain prior-art recall.

- Strictly gated on invocationNum == 0 (never fires mid-turn tool loops).
- Detects compaction or WORKING_STATE.md updates and re-injects WORKING_STATE.md.
- Automatically runs diagnostic prior-art recall ONLY when lastUserInput contains
  genuine mathematical/domain signal (never injects noise on meta/harness chat).
- NEVER blocks, NEVER bans ideas, and logs any unexpected failure to hook_errors.log.
"""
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
import archive_search  # noqa: E402


def main() -> int:
    try:
        raw = sys.stdin.read().strip()
        payload = json.loads(raw) if raw else {}
    except Exception as exc:
        hu.log_hook_error("pre_invocation.stdin", exc)
        payload = {}

    if payload.get("invocationNum", 0) != 0:
        sys.stdout.write("{}")
        return 0

    try:
        conv_id = str(payload.get("conversationId", "default"))
        init_steps = int(payload.get("initialNumSteps", 0))
        last_user = str(payload.get("lastUserInput", "")).strip()

        st = hu.load_state(conv_id)
        ws_text = hu.WORKING_STATE.read_text(encoding="utf-8") if hu.WORKING_STATE.is_file() else ""
        ws_sha1 = hashlib.sha1(ws_text.encode("utf-8")).hexdigest()
        user_sha1 = hashlib.sha1(last_user.encode("utf-8")).hexdigest() if last_user else ""

        injected_parts: list[str] = []

        # 1. Self-healing compaction & state-sync recovery
        compacted = st["last_steps"] > 0 and init_steps < st["last_steps"]
        needs_state = (st["state_sha1"] != ws_sha1) or compacted
        if needs_state and ws_text:
            tag = "POST-COMPACTION RECOVERY" if compacted else "WORKING STATE SYNC"
            injected_parts.append(f"[{tag} — memory/WORKING_STATE.md]\n{ws_text}")

        # 2. Zero-noise domain-signal diagnostic prior-art recall on new user turns
        if (
            last_user
            and user_sha1 != st.get("last_user_sha1", "")
            and archive_search.has_domain_signal(last_user)
        ):
            res = archive_search.search(
                last_user,
                limit=4,
                kind="research",
                expand=False,
                skip_sync=True,
                strict_tiers_only=True,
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
        hu.save_state(conv_id, st)

        if injected_parts:
            out = {
                "injectSteps": [
                    {"systemMessage": {"systemMessage": "\n\n".join(injected_parts)}}
                ]
            }
        else:
            out = {}
    except Exception as exc:
        hu.log_hook_error("pre_invocation", exc)
        out = {}

    sys.stdout.write(json.dumps(out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
