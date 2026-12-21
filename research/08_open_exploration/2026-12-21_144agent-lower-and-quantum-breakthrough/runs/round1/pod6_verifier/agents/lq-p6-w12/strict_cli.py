#!/usr/bin/env python3
"""Reference strict-canonical torus validator CLI (exit 0 accept / nonzero reject).

Used only to exercise the candidate harness in torus_redteam.py.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import torus_redteam as tr  # noqa: E402


def main() -> int:
    if len(sys.argv) != 2:
        print("usage: strict_cli.py <fixture.json>", file=sys.stderr)
        return 2
    path = Path(sys.argv[1])
    res = tr.load_and_validate(path, tr.POLICY_STRICT)
    print(json.dumps({"file": str(path), "accepted": res["accepted"], "reasons": res["reasons"]}))
    return 0 if res["accepted"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
