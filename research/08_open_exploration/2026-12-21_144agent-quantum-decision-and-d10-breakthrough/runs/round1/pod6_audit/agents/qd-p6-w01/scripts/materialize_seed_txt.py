#!/usr/bin/env python3
"""Materialize the plain-text seed coordinate lists as discrete_z7 witnesses.

Read-only on <campaign>/seeds/*.txt; writes JSON only under this worker's
evidence/ directory.  The emitted witnesses are audited with the pinned
checks/verify_lower_and_quantum.py exactly like any other discrete witness.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path


def find_campaign_root(start: Path) -> Path:
    for cand in (start, *start.parents):
        if (cand / "checks" / "verify_lower_and_quantum.py").is_file() and (cand / "COMMON_BRIEF.md").is_file():
            return cand
    raise SystemExit(f"cannot locate campaign root from {start}")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def parse_txt(path: Path, d: int):
    points = []
    comments = 0
    for lineno, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        s = line.strip()
        if not s:
            continue
        if s.startswith("#"):
            comments += 1
            continue
        parts = s.split()
        if len(parts) != d:
            raise SystemExit(f"{path}:{lineno}: expected {d} coordinates, got {len(parts)}")
        row = []
        for tok in parts:
            try:
                v = int(tok)
            except ValueError:
                raise SystemExit(f"{path}:{lineno}: non-integer coordinate {tok!r}")
            if not (0 <= v <= 6):
                raise SystemExit(f"{path}:{lineno}: coordinate {v} outside [0,6]")
            row.append(v)
        points.append(row)
    return points, comments


def main(argv=None) -> int:
    here = Path(__file__).resolve().parent
    agent_dir = here.parent
    root = find_campaign_root(here)
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", default=str(root / "seeds"))
    ap.add_argument("--out", default=str(agent_dir / "evidence" / "materialized_seeds"))
    args = ap.parse_args(argv)
    seeds = Path(args.seeds)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    specs = [
        ("d5_M367.txt", 5, "d5_M367", "seed-txt-materialized-d5-M367"),
        ("d8_M12143.txt", 8, "d8_M12143", "seed-txt-materialized-d8-M12143"),
    ]
    manifest = {"tool": "materialize_seed_txt.py", "seeds_dir": str(seeds), "outputs": []}
    for fname, d, stem, wid in specs:
        src = seeds / fname
        raw = src.read_bytes()
        points, comments = parse_txt(src, d)
        obj = {
            "witness_id": wid,
            "kind": "discrete_z7",
            "d": d,
            "claimed_M": len(points),
            "points": points,
            "source": {
                "pod": "pod6_audit",
                "agent": "qd-p6-w01",
                "method": f"materialized read-only from seeds/{fname} (comments skipped)",
            },
            "notes": "Audit fixture derived from the pre-existing plain-text campaign seed; not a new claim.",
        }
        dst = out / f"{stem}.json"
        text = json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n"
        dst.write_text(text, encoding="utf-8")
        rec = {
            "source": fname,
            "source_sha256": sha256_bytes(raw),
            "source_comments": comments,
            "d": d,
            "M": len(points),
            "out": dst.name,
            "out_sha256": sha256_bytes(text.encode("utf-8")),
        }
        manifest["outputs"].append(rec)
        print(f"{fname} -> {dst.name}: d={d} M={len(points)} comments={comments}")
    (out / "MATERIALIZED.json").write_text(
        json.dumps(manifest, sort_keys=True, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
