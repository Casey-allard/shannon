#!/usr/bin/env python3
"""Read-only local archive search over memory/ARCHIVE_INDEX.sqlite.

The repo's scripts/archive_search.py hard-codes /home/callard/shannon (valid on the
wick clone, not on this macOS checkout).  This small wrapper queries the same local
FTS5 index in place and never writes.  It is the preferred repository-first lookup for
the pan-math synthesis agents.

Usage:
  python3 -B tools/archive_local.py "weighted pentagon fixed type" --limit 8
  python3 -B tools/archive_local.py "Delsarte type LP" --kind code
  python3 -B tools/archive_local.py '"type-ideal"' --raw
"""
import argparse
import re
import sqlite3
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
DB = ROOT / "memory" / "ARCHIVE_INDEX.sqlite"


def migration_map():
    """The FTS index predates the phase-folder migration; map old path prefixes."""
    p = ROOT / "research" / "MIGRATION_2026-12-17.json"
    if not p.exists():
        return {}
    try:
        import json
        data = json.loads(p.read_text())
        moves = data.get("moves", {})
        return {k.rstrip("/") + "/": v.rstrip("/") + "/" for k, v in moves.items()}
    except Exception:
        return {}


MOVES = migration_map()


def resolved(rel):
    for old, new in sorted(MOVES.items(), key=lambda kv: -len(kv[0])):
        if rel.startswith(old):
            return new + rel[len(old):]
    return rel


def terms(query):
    # quoted phrases kept as one FTS token; other words quoted too.
    out = re.findall(r'"([^"]+)"|([A-Za-z0-9_][A-Za-z0-9_\-]*)', query)
    toks = [a or b for a, b in out]
    seen, keep = set(), []
    stop = {"the", "and", "for", "with", "that", "this", "from", "into", "over",
            "under", "about", "what", "how", "why", "can", "does", "of", "to", "in",
            "a", "an", "is", "are", "on", "by", "as", "at", "or", "be", "it"}
    for t in toks:
        tl = t.lower()
        if tl in stop or tl in seen:
            continue
        seen.add(tl)
        keep.append(t)
    return keep


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("query")
    ap.add_argument("--limit", type=int, default=8)
    ap.add_argument("--kind", default="research",
                    choices=["research", "doc", "lean", "tex", "code", "all"])
    ap.add_argument("--raw", action="store_true")
    args = ap.parse_args()
    if not DB.exists():
        sys.exit("missing %s" % DB)
    if args.raw:
        fts = args.query
    else:
        ts = terms(args.query)
        if not ts:
            sys.exit("empty query")
        fts = " OR ".join('"%s"' % t.replace('"', '""') for t in ts)
    kind_sql = ""
    if args.kind == "research":
        kind_sql = " AND c.kind IN ('doc','lean','tex')"
    elif args.kind != "all":
        kind_sql = " AND c.kind = '%s'" % args.kind
    con = sqlite3.connect("file:%s?mode=ro" % DB, uri=True)
    try:
        rows = con.execute(
            "SELECT c.rel_path, c.stage, c.kind, c.start_line, c.end_line, c.heading,"
            " snippet(chunks_fts, 3, '[', ']', ' ... ', 40), bm25(chunks_fts)"
            " FROM chunks_fts JOIN chunks c ON c.id=chunks_fts.rowid"
            " WHERE chunks_fts MATCH ?%s ORDER BY bm25(chunks_fts) LIMIT ?" % kind_sql,
            (fts, args.limit),
        ).fetchall()
    finally:
        con.close()
    if not rows:
        print("[archive_local] 0 hits for: %s" % args.query)
        return
    print("[archive_local] %d hits for: %s" % (len(rows), args.query))
    for i, (rel, stage, kind, sl, el, hd, snip, rank) in enumerate(rows, 1):
        rel2 = resolved(rel)
        suffix = "" if rel2 == rel else "  [migrated from %s]" % rel
        print("%d. [%s|%s] %s#L%d-L%d | %s%s" % (i, stage, kind, rel2, sl, el, hd, suffix))
        print("   " + " ".join(snip.split())[:500])


if __name__ == "__main__":
    main()
