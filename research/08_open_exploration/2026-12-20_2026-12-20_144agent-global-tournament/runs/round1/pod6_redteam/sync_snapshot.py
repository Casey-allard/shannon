#!/usr/bin/env python3
"""Snapshot hashes of every file under the Round-1 pod roots at the hard-sync barrier.

Usage (only after the root sends the hard-sync signal):
  python3 -B -W error sync_snapshot.py [--out sync_snapshot.json]
Does not modify any pod output.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

POD = Path(__file__).resolve().parent
ROUND1 = POD.parent


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(POD / "sync_snapshot.json"))
    args = ap.parse_args()
    rows = []
    pods = sorted(p for p in ROUND1.iterdir() if p.is_dir() and p.name.startswith("pod"))
    for pod in pods:
        files = sorted(f for f in pod.rglob("*") if f.is_file())
        for f in files:
            try:
                st = f.stat()
                rows.append({
                    "pod": pod.name,
                    "rel": str(f.relative_to(ROUND1)),
                    "size": st.st_size,
                    "mtime_ns": st.st_mtime_ns,
                    "sha256": sha256(f),
                })
            except OSError as exc:
                rows.append({"pod": pod.name, "rel": str(f.relative_to(ROUND1)),
                             "error": f"{type(exc).__name__}: {exc}"})
    snap = {
        "taken_at_utc": datetime.now(timezone.utc).isoformat(),
        "round1": str(ROUND1),
        "pod_file_counts": {p.name: sum(1 for r in rows if r["pod"] == p.name) for p in pods},
        "file_count": len(rows),
        "files": rows,
    }
    Path(args.out).write_text(json.dumps(snap, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"out": args.out, "file_count": len(rows),
                      "pod_file_counts": snap["pod_file_counts"]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
