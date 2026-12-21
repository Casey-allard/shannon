#!/usr/bin/env python3
"""Read-only FTS5 query helper for qd-p4-w22 screening ledger.

Why this exists: scripts/archive_search.py hardcodes REPO_ROOT=/home/callard/shannon
and calls archive_index.ensure_synced(), which (a) crashes on this macOS checkout and
(b) would write outside this agent's allowed directory. This helper opens the existing
SQLite archive index (memory/ARCHIVE_INDEX.sqlite, snapshot 2026-12-20 17:52) in
immutable read-only URI mode and runs raw FTS5 MATCH queries, or LIKE scans, with no
writes. It is a recall aid only (diagnostic, never a ban).

Usage:
  python3 -B archive_query.py 'haemers AND finite' [--limit 10] [--kind all]
  python3 -B archive_query.py --like '%exp168%'
  python3 -B archive_query.py --json ...
"""
from __future__ import annotations

import argparse
import json
import sqlite3
import sys
from pathlib import Path


def find_repo_root(start: Path) -> Path:
    for p in [start, *start.parents]:
        if (p / "memory" / "ARCHIVE_INDEX.sqlite").exists():
            return p
    raise SystemExit("memory/ARCHIVE_INDEX.sqlite not found above " + str(start))


def connect(db: Path) -> sqlite3.Connection:
    # immutable=1 + mode=ro: guaranteed no write, no WAL checkpoint, no lock creation.
    uri = f"file:{db.as_posix()}?mode=ro&immutable=1"
    return sqlite3.connect(uri, uri=True)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("query", nargs="?", default=None)
    ap.add_argument("--like", default=None, help="SQL LIKE pattern on chunks.content")
    ap.add_argument("--limit", type=int, default=10)
    ap.add_argument("--kind", default="all", choices=["all", "doc", "lean", "tex", "code"])
    ap.add_argument("--stage", default=None, help="substring filter on c.stage")
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--count", action="store_true")
    args = ap.parse_args()

    repo = find_repo_root(Path(__file__).resolve())
    db = repo / "memory" / "ARCHIVE_INDEX.sqlite"
    con = connect(db)
    try:
        cur = con.cursor()
        meta = cur.execute("SELECT COUNT(*) FROM chunks").fetchone()[0]
        nfiles = cur.execute("SELECT COUNT(*) FROM files").fetchone()[0] if True else -1
        where, params = [], []
        if args.kind != "all":
            where.append("c.kind = ?")
            params.append(args.kind)
        if args.stage:
            where.append("c.stage LIKE ?")
            params.append(f"%{args.stage}%")
        extra = (" AND " + " AND ".join(where)) if where else ""
        if args.like is not None:
            sql = f"""SELECT c.rel_path, c.kind, c.start_line, c.end_line, c.heading,
                             substr(c.content, 1, 900)
                      FROM chunks c WHERE c.content LIKE ? {extra}
                      ORDER BY c.rel_path, c.start_line LIMIT ?"""
            rows = cur.execute(sql, [args.like, *params, args.limit]).fetchall()
            if args.count:
                n = cur.execute(
                    f"SELECT COUNT(*) FROM chunks c WHERE c.content LIKE ? {extra}",
                    [args.like, *params],
                ).fetchone()[0]
                print(json.dumps({"like": args.like, "count_chunks": n, "chunks_total": meta}))
                return 0
            out = [
                {"rel_path": r[0], "kind": r[1], "lines": f"{r[2]}-{r[3]}", "heading": r[4],
                 "preview": " ".join((r[5] or "").split())[:500]}
                for r in rows
            ]
        else:
            if args.query is None:
                raise SystemExit("need query or --like")
            sql = f"""SELECT c.rel_path, c.kind, c.start_line, c.end_line, c.heading,
                             snippet(chunks_fts, 3, '[', ']', ' ... ', 40),
                             bm25(chunks_fts)
                      FROM chunks_fts JOIN chunks c ON c.id = chunks_fts.rowid
                      WHERE chunks_fts MATCH ? {extra}
                      ORDER BY bm25(chunks_fts) LIMIT ?"""
            try:
                rows = cur.execute(sql, [args.query, *params, args.limit]).fetchall()
            except sqlite3.OperationalError as e:
                print(json.dumps({"query": args.query, "error": str(e)}))
                return 2
            if args.count:
                n = cur.execute(
                    f"SELECT COUNT(*) FROM chunks_fts JOIN chunks c ON c.id = chunks_fts.rowid WHERE chunks_fts MATCH ? {extra}",
                    [args.query, *params],
                ).fetchone()[0]
                print(json.dumps({"query": args.query, "count_chunks": n, "chunks_total": meta}))
                return 0
            out = [
                {"rel_path": r[0], "kind": r[1], "lines": f"{r[2]}-{r[3]}", "heading": r[4],
                 "snippet": " ".join((r[5] or "").split()), "bm25": round(float(r[6]), 3)}
                for r in rows
            ]
        if args.json:
            print(json.dumps({"index_chunks": meta, "index_files": nfiles, "results": out}, indent=1))
        else:
            print(f"[archive_query] index chunks={meta} files={nfiles} results={len(out)}")
            for h in out:
                body = h.get("snippet") or h.get("preview", "")
                print(f"- {h['rel_path']}#L{h['lines']} [{h['kind']}] {h['heading']}")
                print(f"    {body[:400]}")
    finally:
        con.close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
