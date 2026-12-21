#!/usr/bin/env python3
"""Record prior-art FTS queries for p3-w07 (read-only archive index).

Uses the repository's SQLite FTS5 index memory/ARCHIVE_INDEX.sqlite directly
(the archive_search.py CLI hardcodes a Linux repo root, absent on this host).
Writes one JSON object on stdout: query -> top hits. Diagnostic only.
"""
from __future__ import annotations

import json
import sqlite3
from pathlib import Path


def find_root(start: Path) -> Path:
    cur = start.resolve()
    for _ in range(12):
        if (cur / "lakefile.toml").is_file():
            return cur
        if cur.parent == cur:
            break
        cur = cur.parent
    raise SystemExit("repository root not found")


QUERIES = [
    '"spectral entropy" Fourier',
    '"Shannon entropy" Fourier coefficients',
    '"non-principal" entropy Fourier',
    '"Bohr" "quasi-random" spectrum',
    '"entropy method" Shearer independent',
    'Fourier entropy uncertainty subset',
    '"flat spectrum" independent set',
]


def main() -> int:
    root = find_root(Path(__file__).resolve().parent)
    db = root / "memory" / "ARCHIVE_INDEX.sqlite"
    out = []
    con = sqlite3.connect("file:" + str(db) + "?mode=ro", uri=True)
    try:
        for q in QUERIES:
            rows = []
            try:
                for rel_path, stage, heading, content in con.execute(
                    "SELECT c.rel_path,c.stage,c.heading,c.content "
                    "FROM chunks_fts JOIN chunks c ON c.id=chunks_fts.rowid "
                    "WHERE chunks_fts MATCH ? ORDER BY bm25(chunks_fts) LIMIT 5",
                    (q,),
                ):
                    rows.append(
                        {
                            "path": rel_path,
                            "stage": stage,
                            "heading": heading,
                            "snippet": " ".join(content.split())[:200],
                        }
                    )
            except Exception as exc:  # noqa: BLE001 - record malformed query as data
                rows = [{"error": f"{type(exc).__name__}: {exc}"}]
            out.append({"query": q, "n_hits_shown": len(rows), "top_hits": rows})
    finally:
        con.close()
    print(json.dumps({"queries": out}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
