#!/usr/bin/env python3
"""Verify outputs/hashes.json and hygiene (no pycache/pyc)."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main() -> int:
    manifest = json.loads((ROOT / "outputs" / "hashes.json").read_text(encoding="utf-8"))
    bad = []
    for rel, expected in manifest["files"].items():
        p = ROOT / rel
        if not p.is_file():
            bad.append({"file": rel, "reason": "missing"})
            continue
        actual = hashlib.sha256(p.read_bytes()).hexdigest()
        if actual != expected:
            bad.append({"file": rel, "reason": "hash_mismatch",
                        "expected": expected, "actual": actual})
    pycache = [str(p.relative_to(ROOT)) for p in ROOT.rglob("__pycache__")]
    pyc = [str(p.relative_to(ROOT)) for p in ROOT.rglob("*.pyc")]
    report = {
        "files_checked": len(manifest["files"]),
        "mismatches": bad,
        "pycache_dirs": pycache,
        "pyc_files": pyc,
        "status": "HASHES_AND_HYGIENE_OK" if not bad and not pycache and not pyc else "FAILED",
    }
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0 if report["status"] == "HASHES_AND_HYGIENE_OK" else 1


if __name__ == "__main__":
    raise SystemExit(main())
