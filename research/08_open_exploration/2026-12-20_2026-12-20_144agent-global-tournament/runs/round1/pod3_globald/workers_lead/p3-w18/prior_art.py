#!/usr/bin/env python3
"""p3-w18 prior-art queries for P3-PAIRMI-KILL (read-only FTS5 lookup).

The repository CLI scripts/archive_search.py hardcodes REPO_ROOT=/home/callard/shannon,
which does not exist in this macOS checkout, so this script queries the existing
memory/ARCHIVE_INDEX.sqlite in read-only mode directly.  It writes
prior_art_queries.json next to itself.
"""
from __future__ import annotations

import json
import sqlite3
from pathlib import Path

HERE = Path(__file__).resolve().parent


def _find_root() -> Path:
    probe = Path("memory/ARCHIVE_INDEX.sqlite")
    for base in [HERE, *HERE.parents]:
        if (base / probe).is_file():
            return base
    raise SystemExit("memory/ARCHIVE_INDEX.sqlite not found")


QUERIES = [
    "mutual information",
    "Shearer",
    "pairwise mutual",
    "entropy AND independent AND coordinate",
    "coordinate entropy",
    '"two-point" AND entropy',
    '"mutual information" AND "odd cycle"',
    "pair marginal",
    "Shearer AND Marton",
    '"fractional-cover" AND "block-Marton"',
    '"FI-4"',
    '"pairwise mutual information"',
]


def main() -> int:
    root = _find_root()
    db = root / "memory" / "ARCHIVE_INDEX.sqlite"
    con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    out = {
        "db": str(db),
        "note": "scripts/archive_search.py failed (hardcoded /home/callard/shannon); queried sqlite FTS5 read-only instead",
        "queries": [],
    }
    for q in QUERIES:
        try:
            rows = con.execute(
                "select rel_path, heading from chunks_fts where chunks_fts match ? limit 8", (q,)
            ).fetchall()
            n = con.execute(
                "select count(*) from chunks_fts where chunks_fts match ?", (q,)
            ).fetchone()[0]
            out["queries"].append(
                {
                    "query": q,
                    "hit_count": int(n),
                    "top_paths": [
                        {"rel_path": r[0], "heading": r[1]} for r in rows[:5]
                    ],
                }
            )
        except Exception as exc:  # noqa: BLE001 - record query errors honestly
            out["queries"].append({"query": q, "error": f"{type(exc).__name__}: {exc}"})
    con.close()
    (HERE / "prior_art_queries.json").write_text(
        json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    for item in out["queries"]:
        print(item.get("query"), "->", item.get("hit_count", item.get("error")))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
