#!/usr/bin/env python3
"""Snapshot all files currently in Pod S (read-only) into one evidence JSON in my scope.

Usage: python3 -B 04_snapshot_pod_s.py <pod_s_dir> <out.json> [tag]
Records relative path, size, mtime (UTC ISO), sha256, and UTF-8 text content
(truncated to 400 KB per file) for evidence/quotation. Never writes into Pod S.
"""
from __future__ import annotations

import datetime
import hashlib
import json
import os
import sys

TEXT_EXT = {".md", ".txt", ".json", ".py", ".tex", ".csv", ".out", ".log", ".lean", ".sh"}
MAX_TEXT = 400_000


def main():
    pod = sys.argv[1]
    outpath = sys.argv[2]
    tag = sys.argv[3] if len(sys.argv) > 3 else ""
    snap = {"pod_dir": pod, "tag": tag,
            "taken_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
            "files": []}
    if os.path.isdir(pod):
        for dp, _dn, fns in os.walk(pod):
            for fn in sorted(fns):
                p = os.path.join(dp, fn)
                if not os.path.isfile(p):
                    continue
                try:
                    raw = open(p, "rb").read()
                except OSError:
                    continue
                rel = os.path.relpath(p, pod)
                rec = {"path": rel, "size": len(raw),
                       "mtime_utc": datetime.datetime.fromtimestamp(
                           os.path.getmtime(p), datetime.timezone.utc).isoformat(),
                       "sha256": hashlib.sha256(raw).hexdigest()}
                ext = os.path.splitext(fn)[1].lower()
                if ext in TEXT_EXT and len(raw) <= MAX_TEXT:
                    rec["text"] = raw.decode("utf-8", "replace")
                snap["files"].append(rec)
    else:
        snap["note"] = "pod dir does not exist"
    with open(outpath, "w") as fh:
        json.dump(snap, fh, indent=2)
    print(f"snapshot {snap['taken_utc']}: {len(snap['files'])} files -> {outpath}")
    for f in snap["files"]:
        print(f"  {f['size']:>8}  {f['mtime_utc'][11:19]}Z  {f['path']}")


if __name__ == "__main__":
    main()
