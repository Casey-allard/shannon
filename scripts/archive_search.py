#!/usr/bin/env python3
"""Diagnostic-only full-archive search across all 50+ Shannon C7 campaigns, Lean 4, TeX, and code.

Pure recall tool — NEVER blocks or bans ideas, ZERO arbitrary positional term caps.
Uses live SQLite FTS5 inverse-document-frequency (IDF) ranking so rare mathematical
concepts always take priority over common words regardless of prompt length.
"""
from __future__ import annotations

import argparse
import json
import re
import sqlite3
import sys
from pathlib import Path

REPO_ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
DB_PATH = REPO_ROOT / "memory" / "ARCHIVE_INDEX.sqlite"

sys.path.insert(0, str(REPO_ROOT / "scripts"))
import archive_index  # noqa: E402

STOPWORDS = {
    # Standard English function & conversational words
    "the", "and", "for", "with", "that", "this", "from", "into", "over", "under",
    "about", "what", "how", "why", "can", "does", "use", "using", "used", "new",
    "idea", "ideas", "test", "check", "prove", "proof", "bound", "bounds", "upper",
    "lower", "shannon", "capacity", "cycle", "graph", "code", "codes", "any", "all",
    "are", "not", "but", "our", "you", "your", "have", "has", "had", "been",
    "already", "tried", "work", "working", "space", "via", "its", "their", "some",
    "more", "than", "when", "where", "which", "there", "here", "just", "make",
    "like", "really", "think", "want", "need", "try", "trying", "should", "could",
    "would", "will", "may", "might", "also", "only", "still", "even", "then",
    "maybe", "actually", "basically", "please", "well", "very", "much", "many",
    "one", "two", "get", "got", "put", "run", "running", "see", "say", "said",
    "tell", "give", "keep", "take", "look", "find", "know", "going", "doing",
    "thing", "things", "stuff", "way", "time", "without", "instead", "before",
    "after", "every", "single", "other", "same", "first", "next", "now", "let",
    "lets", "start", "stop", "yes", "yeah", "okay", "sure", "add", "everything",
    "nothing", "anything", "something", "never", "always", "right", "left", "back",
    "good", "bad", "best", "better", "real", "true", "false", "explicit", "general",
    # Client / harness / meta-conversation words (kept out of natural-language recall noise;
    # explicit --raw queries bypass stopwords completely)
    "client", "project", "successful", "success", "harness", "agent", "agents",
    "basic", "basics", "setup", "tighten", "limit", "limits", "arbitrary", "silent",
    "silently", "fail", "fails", "failed", "failure", "gate", "gates", "suggest",
    "suggesting", "hook", "hooks", "script", "scripts", "file", "files", "repo",
    "repository", "commit", "push", "git", "window", "session", "memory", "index",
    "context", "assumed", "telling", "operating", "rule", "rules", "skill", "skills",
    "tool", "tools", "fix", "fixed", "clean", "update", "updated", "delete", "remove",
}

# Pure recall-broadening conceptual clusters (diagnostic ONLY, never a ban list)
RECALL_CLUSTERS = [
    {"phase", "retrieval", "lobedef", "lobe", "negative", "nu_min", "cubic", "skewness", "triad_ub", "bochner"},
    {"checkerboard", "signed", "brick", "dipole", "3-color", "three-field", "stop-band", "mix1", "pure03"},
    {"entanglement", "entropy", "b13", "psi_c", "marginal", "schmidt", "holevo", "von"},
    {"lasserre", "las_2", "las2", "npa", "parrilo", "copositive", "moment", "sdp", "sos", "chebyshev"},
    {"haemers", "minrk", "minrank", "slice", "partition", "subrank", "crossing", "crofton", "openai", "r1", "submodular"},
    {"quaternionic", "quaternion", "twistor", "plucker", "klein", "su2", "berry", "peierls", "magnetic", "chiral", "chirality"},
    {"smeared", "column", "polytope", "domino", "bollobas", "isoperimetry", "local", "fixed-k"},
    {"keyed-flat", "keyed", "bohr", "skewed-box", "inverse", "leverage", "m3-d1", "gowers", "nl-2", "giant"},
    {"baser5", "floor-snap", "continuous", "torus", "helical", "helix", "nonperron", "perron", "automaton", "transfer"},
    {"liftedgpi", "gpi", "u-erasure", "edmonds", "densev", "th_219", "nullstellensatz", "macwilliams"},
    {"fano", "octonion", "clifford", "hopf", "e8", "eisenstein", "mersenne", "heegner", "fibonacci", "golden"},
    {"vrana", "corner", "p_lambda", "7th-vertex", "h_8", "paley", "c_schur", "anti-blocking", "polar", "pullback", "pushforward", "homotopy"},
    {"u1", "r_phi", "r_2", "r_j", "r_full", "trmi", "hitting-plane", "crystal", "phi_d", "phi_box", "q_d", "b_0", "booleanity", "idempotence"},
    {"galois", "cyclotomic", "s42", "liouville", "unit-flatness", "s_3", "lemma_c1", "algebraic", "perron", "non-perron"},
    {"q_h", "quotient", "theta-tight", "row-dependent", "c23", "d700", "m1119", "m1120", "m12143", "m134753"},
    {"alpha_q", "alpha_qc", "alpha_star", "tracial", "pvm", "povm", "3-color", "24-cell", "g_24", "positive-map", "terwilliger"},
]

# Domain signal lexicon for zero-noise automatic PreInvocation recall ONLY.
# Explicit CLI calls to archive_search.py ALWAYS run regardless of this set.
DOMAIN_VOCAB = set().union(*RECALL_CLUSTERS) | {
    "theta", "vartheta", "alpha", "omega", "lovasz", "schrijver", "fourier",
    "spectral", "spectrum", "eigenvalue", "eigenvector", "matrix", "matrices",
    "tensor", "tensors", "lattice", "packing", "clique", "independent",
    "chromatic", "hilbert", "banach", "operator", "algebra", "algebraic",
    "manifold", "cohomology", "homotopy", "polynomial", "semidefinite", "duality",
    "primal", "dual", "cone", "orbit", "orbits", "symmetry", "dihedral",
    "abelian", "subgroup", "coset", "prime", "primes", "spin", "wave",
    "harmonic", "harmonics", "resonator", "vorticity", "symplectic", "feynman",
    "gauge", "sudoku", "cellular", "ulam", "monoid", "schur", "convex", "linear",
    "lean", "mathlib", "sorry", "axiom", "schlafli", "srg", "expander",
    "ramsey", "turan", "capset", "delsarte", "cohn", "elkies", "leech",
    "kissing", "sphere", "spherical", "simplex", "birkhoff", "neumann", "tracial",
    "schatten", "norm", "projection", "idempotent", "univariate", "multivariate",
    "gibbs", "ising", "potts", "qcd", "teleportation", "bell", "chsh", "kochen",
    "specker", "contextuality", "fractional", "asymptotic", "supermultiplicative",
    "submultiplicative", "fekete", "confusable", "zero-error", "complement",
    "quantum", "channel", "border", "degeneration", "strassen", "zuiddam",
    "vrana", "wigderson", "bukh", "polak", "samorodnitsky", "cube", "cubes",
    "hypercube", "diophantine", "tropical", "lee-yang", "krein", "wedderburn",
    "clarabel", "cvxpy", "admm", "positivity", "sum-of-squares", "combinatorial",
    "topological", "geometric", "geometry", "dimension", "dimensional", "packing",
    "tiling", "tile", "rodl", "nibble", "absorption", "probabilistic", "random",
    "entropy", "renyi", "mutual", "information", "polymatroid", "ingleton",
    "bethe", "guerra", "viennot", "wilson", "loop", "lagrangian", "hamiltonian",
    "tangent", "curvature", "metric", "graphon", "flag", "razborov", "keller",
    "minkowski", "brunn", "poincare", "parseval", "plancherel", "pontryagin",
}

DOMAIN_IDENT_RE = re.compile(
    r"\b(?:"
    r"c_?\d+|g_?27|h_?27|k_?\d+|s_?\d+|p_?\d+|f_?\d+|"
    r"las_?\d+|npa_?\d+|"
    r"stage\s*\d+|thm|lemma|conj|cor|prop|"
    r"w32(?:\.\d+)?|c23|b13|m3[-_]?d1|r1|th_?219|g0|g1|"
    r"a\d{2}-\d+|b\d{2}-\d+|s\d{2}-\d+|cs\d{2}|"
    r"z/\d+z|f_\d+|r\^\d+|t\^\d+|l_\d+|l_inf|l_infty|"
    r"\\(?:vartheta|theta|alpha|boxtimes|ell|phi|pi)"
    r")\b",
    re.IGNORECASE,
)


def extract_terms(query: str) -> list[str]:
    """Extract all meaningful candidate terms without arbitrary positional cutoff."""
    raw = re.findall(r"[A-Za-z0-9_'-]+", query.lower())
    terms: list[str] = []
    seen = set()
    for tok in raw:
        tok = tok.strip("'-_")
        if not tok or tok in STOPWORDS or tok.isdigit():
            continue
        if len(tok) <= 2 and tok.isalpha() and tok not in {"lp", "sa"}:
            continue
        if tok not in seen:
            seen.add(tok)
            terms.append(tok)
    return terms


def domain_terms_in(query: str) -> list[str]:
    """Return domain/mathematical terms present in query (for PreInvocation auto-recall)."""
    found: list[str] = []
    seen = set()
    for m in DOMAIN_IDENT_RE.finditer(query.lower()):
        tok = m.group(0).strip("\\")
        if tok not in seen:
            seen.add(tok)
            found.append(tok)
    for tok in extract_terms(query):
        if tok in DOMAIN_VOCAB or any(part in DOMAIN_VOCAB for part in tok.split("-")):
            if tok not in seen:
                seen.add(tok)
                found.append(tok)
    return found


def has_domain_signal(query: str) -> bool:
    """True iff query contains genuine mathematical or Shannon-C7 research terms."""
    return len(domain_terms_in(query)) >= 1


def expand_terms(terms: list[str]) -> list[str]:
    extra: list[str] = []
    seen = set(terms)
    for t in terms:
        for grp in RECALL_CLUSTERS:
            if t in grp or any(len(t) >= 4 and (t in g or g in t) for g in grp):
                for g in sorted(grp):
                    if g not in seen:
                        seen.add(g)
                        extra.append(g)
    return extra


def fts_escape(tok: str) -> str:
    clean = tok.replace('"', "").strip()
    return f'"{clean}"'


def _term_df(conn: sqlite3.Connection, tok: str, extra_sql: str, params_extra: list[str]) -> int:
    try:
        row = conn.execute(
            f"""
            SELECT COUNT(*) FROM chunks_fts
            JOIN chunks c ON c.id = chunks_fts.rowid
            WHERE chunks_fts MATCH ? {extra_sql}
            """,
            [fts_escape(tok), *params_extra],
        ).fetchone()
        return int(row[0]) if row else 0
    except sqlite3.OperationalError:
        return 0


def search(
    query: str,
    limit: int = 8,
    stage_filter: str | None = None,
    kind: str = "research",
    expand: bool = True,
    skip_sync: bool = False,
    raw_fts: bool = False,
    strict_tiers_only: bool = False,
) -> dict:
    if not skip_sync:
        archive_index.ensure_synced(quiet=True)
    elif not archive_index.is_db_healthy(DB_PATH):
        archive_index.full_rebuild(quiet=True)

    where_extra: list[str] = []
    params_extra: list[str] = []
    if stage_filter:
        where_extra.append("c.stage LIKE ?")
        params_extra.append(f"%{stage_filter}%")
    if kind == "research":
        where_extra.append("c.kind IN ('doc', 'lean', 'tex')")
    elif kind in ("doc", "lean", "tex", "code"):
        where_extra.append("c.kind = ?")
        params_extra.append(kind)
    # kind == "all" adds no kind restriction
    extra_sql = (" AND " + " AND ".join(where_extra)) if where_extra else ""

    conn = sqlite3.connect(str(DB_PATH), timeout=10.0)
    try:
        if raw_fts:
            terms = [query]
            expanded: list[str] = []
            candidate_queries = [("raw_fts", query)]
        else:
            terms = extract_terms(query)
            if not terms:
                return {"query": query, "terms": [], "expanded": [], "hits": []}

            # Rank terms by live FTS5 inverse document frequency (rarest first, zero positional truncation)
            df_map: dict[str, int] = {}
            for t in terms:
                df_map[t] = _term_df(conn, t, extra_sql, params_extra)
            matched_terms = sorted(
                [t for t in terms if df_map[t] > 0],
                key=lambda t: (df_map[t], t),
            )
            expanded = expand_terms(terms) if expand else []

            candidate_queries: list[tuple[str, str]] = []
            if len(matched_terms) >= 2:
                and_terms = matched_terms[:6]
                candidate_queries.append(
                    ("exact_and", " AND ".join(fts_escape(t) for t in and_terms))
                )
            if len(matched_terms) >= 4:
                candidate_queries.append(
                    ("rare_and", " AND ".join(fts_escape(t) for t in matched_terms[:3]))
                )
            if len(matched_terms) >= 3:
                # First lock onto pairs containing the #1 rarest term so common words
                # can never outscore the rarest mathematical concept in the query.
                pool = matched_terms[:10]
                rarest_pairs = [
                    f"({fts_escape(pool[0])} AND {fts_escape(b)})"
                    for b in pool[1:]
                ]
                if rarest_pairs:
                    candidate_queries.append(("rarest_pair_and", " OR ".join(rarest_pairs)))

                top_rare = matched_terms[1:3]
                rare_pairs = [
                    f"({fts_escape(a)} AND {fts_escape(b)})"
                    for i, a in enumerate(top_rare, start=1)
                    for b in pool[i + 1 :]
                ]
                if rare_pairs:
                    candidate_queries.append(("rare_pair_and", " OR ".join(rare_pairs)))

                if not strict_tiers_only:
                    other_pairs = [
                        f"({fts_escape(pool[i])} AND {fts_escape(pool[j])})"
                        for i in range(3, len(pool))
                        for j in range(i + 1, len(pool))
                    ]
                    if other_pairs:
                        candidate_queries.append(("pair_and", " OR ".join(other_pairs)))

            if not strict_tiers_only:
                if matched_terms:
                    candidate_queries.append(
                        ("direct_or", " OR ".join(fts_escape(t) for t in matched_terms))
                    )
                if expanded:
                    all_t = matched_terms + expanded
                    if all_t:
                        candidate_queries.append(
                            ("expanded_or", " OR ".join(fts_escape(t) for t in all_t))
                        )
            elif len(matched_terms) == 1:
                # Single rare domain term (e.g. "th_219" or "keyed-flat")
                if df_map[matched_terms[0]] <= 250:
                    candidate_queries.append(("rare_single", fts_escape(matched_terms[0])))

        hits: list[dict] = []
        seen_files: dict[str, int] = {}
        seen_ids: set[int] = set()

        for tier, fts_q in candidate_queries:
            if len(hits) >= limit:
                break
            try:
                cur = conn.execute(
                    f"""
                    SELECT c.id, c.rel_path, c.stage, c.kind, c.start_line, c.end_line,
                           c.heading, snippet(chunks_fts, 3, '[', ']', ' ... ', 45),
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
            for cid, rel, stage, knd, sl, el, hd, snip, rank in cur.fetchall():
                if cid in seen_ids:
                    continue
                if rel in ("memory/WORKING_STATE.md", "AGENTS.md"):
                    continue
                if seen_files.get(rel, 0) >= 2:
                    continue
                seen_ids.add(cid)
                seen_files[rel] = seen_files.get(rel, 0) + 1
                hits.append(
                    {
                        "tier": tier,
                        "stage": stage,
                        "kind": knd,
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
            f"  {i}. [{h['stage']}|{h['kind']}] {h['rel_path']}#{h['lines']} | {h['heading']} ({h['tier']})"
        )
        if not compact:
            lines.append(f"     {h['snippet']}")
    return "\n".join(lines)


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Diagnostic full-archive search across all 50+ Shannon C7 campaigns"
    )
    ap.add_argument("query", nargs="+", help="Math keywords / mechanism terms")
    ap.add_argument("--limit", type=int, default=8)
    ap.add_argument("--stage", type=str, default=None, help="Filter by stage substring")
    ap.add_argument(
        "--kind",
        choices=["research", "doc", "lean", "tex", "code", "all"],
        default="research",
        help="Document kind filter (default: research = doc+lean+tex)",
    )
    ap.add_argument("--lean", action="store_true", help="Shortcut for --kind lean")
    ap.add_argument("--code", action="store_true", help="Shortcut for --kind code")
    ap.add_argument("--all", dest="search_all", action="store_true", help="Shortcut for --kind all")
    ap.add_argument("--raw", action="store_true", help="Run exact raw FTS5 query without stopword filtering")
    ap.add_argument("--no-expand", action="store_true", help="Disable conceptual neighbor expansion")
    ap.add_argument("--compact", action="store_true")
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()

    kind = args.kind
    if args.lean:
        kind = "lean"
    elif args.code:
        kind = "code"
    elif args.search_all:
        kind = "all"

    res = search(
        " ".join(args.query),
        limit=args.limit,
        stage_filter=args.stage,
        kind=kind,
        expand=not args.no_expand,
        raw_fts=args.raw,
    )
    if args.json:
        print(json.dumps(res, indent=2))
    else:
        print(format_hits(res, compact=args.compact))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
