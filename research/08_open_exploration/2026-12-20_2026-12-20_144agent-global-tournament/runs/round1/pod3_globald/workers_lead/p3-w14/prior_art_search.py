#!/usr/bin/env python3
"""Read-only prior-art record for p3-w14's negative-control kill record.

Runs equivalent FTS5 queries directly against memory/ARCHIVE_INDEX.sqlite in
read-only, immutable mode.  (scripts/archive_search.py hard-codes
REPO_ROOT=/home/callard/shannon in this iCloud checkout and tries to create a
lock file outside the workspace, so it cannot run here without writing outside
the assigned directories; the same chunks_fts table is queried read-only below.)

Isolation: hits under runs/round1/pod* (Pod 1-6 outputs) are filtered out of
the recorded results.  Only the mandatory obstruction map and historical
stage documents remain.
"""
from __future__ import annotations

import json
import sqlite3
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[7]
# HERE is a directory: parents[0]=workers_lead, [1]=pod3_globald, [2]=round1,
# [3]=runs, [4]=campaign, [5]=08_open_exploration, [6]=research, [7]=repo root.
DB = ROOT / "memory" / "ARCHIVE_INDEX.sqlite"
OUT = HERE / "prior_art_search.json"

QUERIES = [
    '"local conditioning" OR "vertex conditioning"',
    '"fixed-level" OR "fixed level" Terwilliger',
    "Lasserre Terwilliger hierarchy",
    '"3/7" decay OR baseline',
    "Terwilliger Lasserre conditioning vertices",
    '"vertex conditioning" 3/7',
    '"neighborhood deletion" 3/7',
]


def main() -> int:
    uri = f"file:{DB}?mode=ro&immutable=1"
    con = sqlite3.connect(uri, uri=True, timeout=10.0)
    records = []
    try:
        for query in QUERIES:
            hits = []
            try:
                rows = con.execute(
                    "SELECT c.rel_path, c.start_line, c.end_line, c.heading, "
                    "snippet(chunks_fts, 3, '[', ']', '...', 12) "
                    "FROM chunks_fts JOIN chunks c ON c.id = chunks_fts.rowid "
                    "WHERE chunks_fts MATCH ? ORDER BY bm25(chunks_fts) LIMIT 60",
                    (query,),
                ).fetchall()
            except sqlite3.Error as exc:
                records.append({"query": query, "error": f"{type(exc).__name__}: {exc}", "hits": []})
                continue
            for rel_path, start_line, end_line, heading, snippet in rows:
                if "runs/round1/pod" in rel_path:
                    continue
                hits.append(
                    {
                        "rel_path": rel_path,
                        "start_line": int(start_line),
                        "end_line": int(end_line),
                        "heading": heading or "",
                        "snippet": " ".join((snippet or "").split()),
                    }
                )
                if len(hits) >= 8:
                    break
            records.append({"query": query, "hit_count": len(hits), "hits": hits})
    finally:
        con.close()

    payload = {
        "agent": "p3-w14",
        "pod": "pod3_globald",
        "candidate_id": "P3-LOCAL-DECAY-KILL",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "index": "memory/ARCHIVE_INDEX.sqlite (read-only, immutable)",
        "archive_search_note": (
            "scripts/archive_search.py in this checkout hard-codes "
            "REPO_ROOT=/home/callard/shannon and attempted to create a lock "
            "directory outside the workspace; equivalent FTS5 queries were run "
            "directly against the existing index in read-only mode. No index "
            "writes were made."
        ),
        "isolation_filter": "hits whose rel_path contains 'runs/round1/pod' excluded",
        "queries": records,
        "manual_prior_art_locations": [
            {
                "path": "research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md",
                "lines": "46-46",
                "relevance": "Bucket 27: fixed-level Terwilliger/Lasserre-k hierarchy; conditioning on k-1=O(1) vertices deletes at most (k-1)3^d of 7^d vertices; long-run limit vartheta(C7).",
            },
            {
                "path": "research/02_discovery_stages/stage23/cycle2/wedge_d_c2.md",
                "lines": "154-160",
                "relevance": "Las_{1.5} (1-vertex conditioning) exhausted asymptotically, relative loss O((3/7)^d); asymptotic escape must not decay with fractional neighborhood deletion (3/7)^d.",
            },
            {
                "path": "research/01_spectral_and_upper_atlas/upper_attack_v6/gen8/spectrum/gen8_proposal.md",
                "lines": "188-198",
                "relevance": "On C7^{boxtimes n}, (d+1)/N = (3/7)^n; any fixed-k-step Lasserre localization cannot give extensive decay; escaping requires globally coupled SDPs.",
            },
        ],
    }
    OUT.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "written": str(OUT),
        "queries": len(records),
        "total_hits_recorded": sum(len(r.get("hits", [])) for r in records),
        "per_query_hits": {r["query"]: r.get("hit_count", len(r.get("hits", []))) for r in records},
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
