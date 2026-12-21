#!/usr/bin/env python3
"""qd-p2-w03 step 10: sha256/size manifest of all files in this agent directory."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    entries = []
    for p in sorted(AGENT.rglob("*")):
        if not p.is_file():
            continue
        rel = str(p.relative_to(AGENT))
        if rel == "outputs/MANIFEST.json":
            continue
        entries.append({
            "path": rel,
            "size": p.stat().st_size,
            "sha256": sha256_file(p),
        })
    out = {"agent": "qd-p2-w03", "root": str(AGENT),
           "n_files": len(entries), "files": entries}
    with open(AGENT / "outputs/MANIFEST.json", "w") as fh:
        json.dump(out, fh, indent=2)
    print("manifest:", len(entries), "files")


if __name__ == "__main__":
    main()
