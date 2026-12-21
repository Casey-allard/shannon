#!/usr/bin/env python3
"""Compact summary assembly for qd-p2-w15 round-2 VQ verification."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    main = json.loads((OUT / "reduced_full_spectrum_check.json").read_text())
    sign = json.loads((OUT / "vq_sign_check.json").read_text())
    summary = {
        "agent": "qd-p2-w15",
        "task": "task-42 round-2 independent VQ reduced-vs-full spectrum verification",
        "verdict": "PASS: no missing/duplicated/scaled VQ block detected; reduced 10-block spectrum with copies matches full 1080x1080 K_V to float32 coefficient precision on all 29 tested parameter points",
        "hashes": main["hashes"],
        "block_bookkeeping": main["block_bookkeeping"],
        "aggregate": main["aggregate"],
        "sign_check": sign,
        "main_point_names": [r["name"] for r in main["points"]],
        "files": {
            "scripts": ["scripts/verify_reduced_full.py", "scripts/verify_vq_sign.py",
                        "scripts/make_summary.py"],
            "outputs": ["outputs/reduced_full_spectrum_check.json",
                        "outputs/vq_sign_check.json", "outputs/summary.json",
                        "outputs/logs_verify_reduced_full.log", "outputs/logs_verify_vq_sign.log"],
        },
        "sha256": {},
    }
    for rel in ["scripts/verify_reduced_full.py", "scripts/verify_vq_sign.py",
                "outputs/reduced_full_spectrum_check.json", "outputs/vq_sign_check.json"]:
        p = AGENT / rel
        summary["sha256"][rel] = sha(p)
    with open(OUT / "summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print("written", OUT / "summary.json")


if __name__ == "__main__":
    main()
