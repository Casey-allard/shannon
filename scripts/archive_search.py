#!/usr/bin/env python3
"""Diagnostic-only full-archive search across all 50+ Shannon C7 campaigns + Lean 4.

Pure recall tool — NEVER blocks or bans ideas. Surfaces exact prior stage files,
line ranges, headings, and verbatim snippets (with conceptual neighbor expansion
so disguised terminology still surfaces prior work in < 60 ms).
"""
from __future__ import annotations

import argparse
import json
import re
import sqlite3
import sys
from pathlib import Path

REPO_ROOT = Path("/home/callard/shannon").resolve()
DB_PATH = REPO_ROOT / "memory" / "ARCHIVE_INDEX.sqlite"

sys.path.insert(0, str(REPO_ROOT / "scripts"))
import archive_index  # noqa: E402

STOPWORDS = {
    "the", "and", "for", "with", "that", "this", "from", "into", "over", "under",
    "about", "what", "how", "why", "can", "does", "use", "using", "new", "idea",
    "test", "check", "prove", "proof", "bound", "upper", "lower", "shannon",
    "capacity", "cycle", "graph", "code", "codes", "any", "all", "are", "not",
    "but", "our", "you", "have", "been", "already", "tried", "work", "space",
    "via", "its", "their", "some", "more", "than", "when", "where", "which",
    "there", "here", "just", "make", "like", "really", "think", "want", "need",
    "try", "trying", "should", "could", "would", "will", "may", "might", "also",
    "only", "still", "even", "then", "maybe", "actually", "basically", "please",
    "well", "very", "much", "many", "one", "two", "get", "got", "put", "run",
    "see", "say", "said", "tell", "give", "keep", "take", "look", "find", "know",
    "going", "doing", "thing", "things", "stuff", "way", "time", "without",
    "instead", "before", "after", "every", "single", "other", "same", "first",
    "next", "now", "let", "lets", "start", "stop", "yes", "yeah", "okay", "sure",
}

# Pure recall-broadening conceptual clusters (diagnostic ONLY, never a ban list)
RECALL_CLUSTERS = [
    {"phase", "retrieval", "lobedef", "lobe", "negative", "nu_min", "cubic", "skewness", "triad_ub", "bochner"},
    {"checkerboard", "signed", "brick", "dipole", "3-color", "three-field", "stop-band", "mix1", "pure03"},
    {"entanglement", "entropy", "b13", "psi_c", "marginal", "schmidt", "holevo", "von"},
    {"lasserre", "las_2", "las2", "npa", "parrilo", "copositive", "moment", "sdp", "sos", "chebyshev"},
    {"haemers", "minrk", "minrank", "slice", "partition", "subrank", "crossing", "crofton", "openai", "r1", "submodular"},
    {"quaternionic", "twistor", "plucker", "klein", "su2", "berry", "peierls", "magnetic", "chiral"},
    {"smeared", "column", "polytope", "domino", "bollobas", "isoperimetry", "local", "fixed-k"},
    {"keyed-flat", "bohr", "skewed-box", "inverse", "leverage", "m3-d1", "gowers", "nl-2", "giant"},
    {"baser5", "floor-snap", "continuous", "torus", "helical", "nonperron", "perron", "automaton", "transfer"},
    {"liftedgpi", "gpi", "u-erasure", "edmonds", "densev", "th_219", "nullstellensatz", "macwilliams"},
    {"fano", "octonion", "clifford", "hopf", "e8", "eisenstein", "mersenne", "heegner", "fibonacci", "golden"},
]


def extract_terms(query: str) -> list[str]:
    raw = re.findall(r"[A-Za-z0-9_'-]+", query.lower())
    terms: list[str] = []
    seen = set()
    for tok in raw:
        tok = tok.strip("'-_")
        if not tok or tok in STOPWORDS or tok.isdigit():
            continue
        # Drop plain 1-2 letter English words (keep math tokens with digits/underscores like c7, r1, t_s, l2)
        if len(tok) <= 2 and tok.isalpha() and tok not in {"lp", "sa"}:
            continue
        if tok not in seen:
            seen.add(tok)
            terms.append(tok)
    return terms[:12]


def expand_terms(terms: list[str]) -> list[str]:
    extra: list[str] = []
    seen = set(terms)
    for t in terms:
        for grp in RECALL_CLUSTERS:
            if t in grp or any(len(t) >= 4 and t in g for g in grp):
                for g in sorted(grp):
                    if g not in seen:
                        seen.add(g)
                        extra.append(g)
    return extra[:12]


def fts_escape(tok: str) -> str:
    clean = tok.replace('"', "")
    return f'"{clean}"'


def search(
    query: str,
    limit: int = 8,
    stage_filter: str | None = None,
    lean_only: bool = False,
    expand: bool = True,
    skip_sync: bool = False,
) -> dict:
    if not skip_sync:
        archive_index.ensure_synced(quiet=True)
    elif not archive_index.is_db_healthy(DB_PATH):
        archive_index.full_rebuild(quiet=True)

    terms = extract_terms(query)
    if not terms:
        return {"query": query, "terms": [], "expanded": [], "hits": []}

    expanded = expand_terms(terms) if expand else []

    # Build tiered queries:
    # (1) strict AND on all terms (up to 5),
    # (2) pairwise AND on consecutive / top pairs (catches "entanglement entropy rho_1" -> "entanglement AND entropy"!),
    # (3) direct OR on original terms,
    # (4) conceptually expanded OR
    candidate_queries: list[tuple[str, str]] = []
    if len(terms) >= 2:
        candidate_queries.append(("exact_and", " AND ".join(fts_escape(t) for t in terms[:5])))
    if len(terms) >= 3:
        top6 = terms[:6]
        pair_clauses = [
            f"({fts_escape(top6[i])} AND {fts_escape(top6[j])})"
            for i in range(len(top6))
            for j in range(i + 1, len(top6))
        ]
        candidate_queries.append(("pair_and", " OR ".join(pair_clauses)))
    candidate_queries.append(("direct_or", " OR ".join(fts_escape(t) for t in terms)))
    if expanded:
        all_t = terms + expanded
        candidate_queries.append(("expanded_or", " OR ".join(fts_escape(t) for t in all_t)))

    where_extra = []
    params_extra: list[str] = []
    if stage_filter:
        where_extra.append("c.stage LIKE ?")
        params_extra.append(f"%{stage_filter}%")
    if lean_only:
        where_extra.append("c.rel_path LIKE '%.lean'")
    extra_sql = (" AND " + " AND ".join(where_extra)) if where_extra else ""

    hits: list[dict] = []
    seen_files_per_stage: dict[str, int] = {}
    seen_ids: set[int] = set()

    conn = sqlite3.connect(str(DB_PATH), timeout=10.0)
    try:
        for tier, fts_q in candidate_queries:
            if len(hits) >= limit:
                break
            try:
                cur = conn.execute(
                    f"""
                    SELECT c.id, c.rel_path, c.stage, c.start_line, c.end_line,
                           c.heading, snippet(chunks_fts, 3, '[', ']', ' ... ', 30),
                           bm25(chunks_fts) AS rank
                    FROM chunks_fts
                    JOIN chunks c ON c.id = chunks_fts.rowid
                    WHERE chunks_fts MATCH ? {extra_sql}
                    ORDER BY rank
                    LIMIT ?
                    """,
                    [fts_q, *params_extra, limit * 4],
                )
            except sqlite3.OperationalError:
                continue
            for cid, rel, stage, sl, el, hd, snip, rank in cur.fetchall():
                if cid in seen_ids:
                    continue
                if rel == "memory/WORKING_STATE.md":
                    continue
                # Diversity guard: max 2 hits from the same file so multiple stages surface
                if seen_files_per_stage.get(rel, 0) >= 2:
                    continue
                seen_ids.add(cid)
                seen_files_per_stage[rel] = seen_files_per_stage.get(rel, 0) + 1
                hits.append(
                    {
                        "tier": tier,
                        "stage": stage,
                        "rel_path": rel,
                        "lines": f"L{sl}-L{el}",
                        "heading": hd,
                        "snippet": " ".join(snip.split()),
                        "score": round(float(rank), 3),
                    }
                )
                if len(hits) >= limit:
                    break
    finally:
        conn.close()

    return {
        "query": query,
        "terms": terms,
        "expanded": expanded,
        "hits": hits,
    }


def format_hits(res: dict, compact: bool = False) -> str:
    hits = res["hits"]
    if not hits:
        return f"[archive_search] 0 hits for: {res['query']}"
    lines = [
        f"[archive_search] {len(hits)} prior-art hits (diagnostic recall, NOT a ban) for: {res['query']}"
    ]
    for i, h in enumerate(hits, start=1):
        lines.append(
            f"  {i}. [{h['stage']}] {h['rel_path']}#{h['lines']} | {h['heading']} ({h['tier']})"
        )
        if not compact:
            lines.append(f"     {h['snippet'][:260]}")
    return "\n".join(lines)


def main() -> int:
    ap = argparse.ArgumentParser(description="Diagnostic full-archive search across all 50+ Shannon C7 campaigns")
    ap.add_argument("query", nargs="+", help="Math keywords / mechanism terms")
    ap.add_argument("--limit", type=int, default=8)
    ap.add_argument("--stage", type=str, default=None, help="Filter by stage substring")
    ap.add_argument("--lean", action="store_true", help="Search Lean 4 declarations only")
    ap.add_argument("--no-expand", action="store_true", help="Disable conceptual neighbor expansion")
    ap.add_argument("--compact", action="store_true")
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()

    res = search(
        " ".join(args.query),
        limit=args.limit,
        stage_filter=args.stage,
        lean_only=args.lean,
        expand=not args.no_expand,
    )
    if args.json:
        print(json.dumps(res, indent=2))
    else:
        print(format_hits(res, compact=args.compact))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
