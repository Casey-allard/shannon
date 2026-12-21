#!/usr/bin/env python3
"""Verify build_fixtures.py is byte-deterministic: regenerate and compare manifest."""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
FIX = HERE / "fixtures"
EXPECTED = HERE / "EXPECTED.json"
OUT = HERE / "captured" / "build_determinism.json"


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def manifest():
    rows = []
    for p in sorted(FIX.iterdir()):
        if p.is_file():
            rows.append({"file": p.name, "sha256": sha(p.read_bytes())})
    combined = sha(json.dumps(rows, sort_keys=True).encode() + EXPECTED.read_bytes())
    return rows, combined


def main():
    before_rows, before = manifest()
    env = os.environ.copy()
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    proc = subprocess.run([sys.executable, "-B", "-W", "error",
                           str(HERE / "scripts" / "build_fixtures.py")],
                          cwd=str(HERE), env=env,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
    after_rows, after = manifest()
    doc = {
        "schema": "pod6-torus-build-determinism/1",
        "exit_code": proc.returncode,
        "stderr_empty": proc.stderr == b"",
        "fixture_count_before": len(before_rows),
        "fixture_count_after": len(after_rows),
        "manifest_sha256_before": before,
        "manifest_sha256_after": after,
        "all_identical": (before == after and before_rows == after_rows
                          and proc.returncode == 0 and proc.stderr == b""),
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(doc, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(doc, sort_keys=True))
    return 0 if doc["all_identical"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
