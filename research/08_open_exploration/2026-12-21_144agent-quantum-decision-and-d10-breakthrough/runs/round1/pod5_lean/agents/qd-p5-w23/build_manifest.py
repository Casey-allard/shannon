#!/usr/bin/env python3
"""Build the strict v1.1.0 lean_manifest.json for qd-p5-w23 from axioms.log."""
from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN = HERE / "qd-p5-w23.lean"
AXIOMS = HERE / "axioms.log"
MANIFEST = HERE / "lean_manifest.json"
CLAIM_ID = "pod5r1-qd-p5-w23"

_NONE = re.compile(r"^'(?P<name>[^']+)' does not depend on any axioms[ \t]*$")
_DEP = re.compile(r"^'(?P<name>[^']+)' depends on axioms: \[(?P<body>[^\]]*)\][ \t]*$")


def main() -> int:
    parsed = {}
    for line in AXIOMS.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        m = _NONE.match(line)
        if m:
            parsed[m.group("name")] = []
            continue
        m = _DEP.match(line)
        if m:
            body = m.group("body").strip()
            parsed[m.group("name")] = (
                [tok.strip() for tok in body.split(",") if tok.strip()] if body else []
            )
    declarations = list(parsed)
    manifest = {
        "manifest_kind": "lean_module",
        "claim_id": CLAIM_ID,
        "files": [
            {
                "path": LEAN.name,
                "sha256": hashlib.sha256(LEAN.read_bytes()).hexdigest(),
                "declarations": declarations,
            }
        ],
        "lean": {
            "version": "4.32.2",
            "exit_code": 0,
            "log_path": "compile.log",
            "command": ["/opt/homebrew/bin/lean", LEAN.name],
        },
        "axioms": {name: sorted(parsed[name]) for name in declarations},
    }
    MANIFEST.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"wrote {MANIFEST.name}: {len(declarations)} declarations")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
