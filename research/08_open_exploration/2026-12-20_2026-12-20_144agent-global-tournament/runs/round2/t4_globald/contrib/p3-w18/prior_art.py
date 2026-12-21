#!/usr/bin/env python3
"""Round-2 T-4 p3-w18 prior-art lookup (read-only FTS5, memory/ARCHIVE_INDEX.sqlite).

scripts/archive_search.py hardcodes REPO_ROOT=/home/callard/shannon, which does
not exist in this macOS checkout, so the existing sqlite FTS5 index is queried
read-only directly. Writes prior_art_queries.json next to this script.
"""
from __future__ import annotations

import json
import sqlite3
from pathlib import Path

HERE = Path(__file__).resolve().parent

QUERIES = [
    "Shearer",
    "mutual information",
    "entropy AND clique AND Fourier",
    "clique AND packing AND independent set",
    "fractional clique cover",
    "Parseval AND autocorrelation",
    "Bregman",
    "strong product AND entropy",
    "window identity Fourier independent set",
    "autocorrelation AND independent set",
    "clique AND Boolean AND Fourier",
    '"local-conditioning"',
]


def main() -> int:
    root = None
    probe = Path("memory/ARCHIVE_INDEX.sqlite")
    for base in [HERE, *HERE.parents]:
        if (base / probe).is_file():
            root = base
            break
    if root is None:
        raise SystemExit("memory/ARCHIVE_INDEX.sqlite not found")
    db = root / "memory" / "ARCHIVE_INDEX.sqlite"
    con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    out = {
        "db": str(db),
        "note": "scripts/archive_search.py failed in this checkout (hardcoded /home/callard/shannon); queried sqlite FTS5 read-only instead",
        "queries": [],
    }
    for q in QUERIES:
        try:
            rows = con.execute(
                "select rel_path, heading from chunks_fts where chunks_fts match ? limit 6", (q,)
            ).fetchall()
            n = con.execute("select count(*) from chunks_fts where chunks_fts match ?", (q,)).fetchone()[0]
            out["queries"].append(
                {"query": q, "hit_count": int(n), "top_paths": [{"rel_path": r[0], "heading": r[1]} for r in rows[:4]]}
            )
        except Exception as exc:  # noqa: BLE001
            out["queries"].append({"query": q, "error": f"{type(exc).__name__}: {exc}"})
    con.close()
    (HERE / "prior_art_queries.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    for item in out["queries"]:
        print(item.get("query"), "->", item.get("hit_count", item.get("error")))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
