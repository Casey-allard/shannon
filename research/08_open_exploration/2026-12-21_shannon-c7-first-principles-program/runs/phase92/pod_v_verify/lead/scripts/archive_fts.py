#!/usr/bin/env python3
"""Read-only prior-art lookup in the repo FTS5 archive index (macOS path).

This does NOT modify the index or any repo file.  Mirrors the recall goal of
scripts/archive_search.py (which hard-codes /home/callard/shannon).
Usage: python3 -B archive_fts.py "fts5 query" [max_hits]
"""
import sqlite3
import sys
import re

DB = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/memory/ARCHIVE_INDEX.sqlite"


def main():
    q = sys.argv[1]
    k = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    con = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    # quote tokens for safe FTS5 query unless caller gives explicit syntax operators
    if not any(op in q for op in (" OR ", " AND ", "NEAR", '"')):
        tokens = [t for t in re.findall(r"[A-Za-z0-9_\-]+", q) if len(t) > 1]
        q = " OR ".join('"' + t.replace('"', '""') + '"' for t in tokens)
    sql = ("SELECT c.rel_path, c.stage, c.kind, c.start_line, c.end_line, c.heading, "
           "snippet(chunks_fts, 3, '[', ']', ' ... ', 22) AS sn, bm25(chunks_fts) AS r "
           "FROM chunks_fts JOIN chunks c ON c.id = chunks_fts.rowid "
           "WHERE chunks_fts MATCH ? ORDER BY r LIMIT ?")
    try:
        rows = con.execute(sql, (q, k)).fetchall()
    except sqlite3.OperationalError as e:
        print("QUERY_ERROR", e)
        return
    print(f"### QUERY: {q}  (hits shown {len(rows)})")
    for path, stage, kind, sl, el, head, sn, rank in rows:
        sn1 = " ".join(sn.split())[:300]
        print(f"- [{stage}] {path}:{sl}-{el}  | {head[:80]} | {sn1}")
    con.close()


if __name__ == "__main__":
    main()
