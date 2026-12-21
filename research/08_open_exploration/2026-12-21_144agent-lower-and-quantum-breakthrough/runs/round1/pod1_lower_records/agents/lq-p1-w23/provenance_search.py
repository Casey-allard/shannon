#!/usr/bin/env python3
"""Read-only provenance audit for exp143/exp144 and Lovasz-field variance material.

Runs entirely read-only against the repository: the SQLite archive index is
opened with URI mode=ro, and the filesystem walk only stats/reads files.
Writes its JSON result only inside this agent's directory (next to this script).
"""
import json
import os
import re
import sqlite3
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[7]  # .../shannon
assert (REPO / "scripts" / "archive_search.py").is_file(), REPO
DB = REPO / "memory" / "ARCHIVE_INDEX.sqlite"

TEXT_EXT = {".md", ".py", ".json", ".txt", ".lean", ".tex", ".yaml", ".yml", ".toml"}
SKIP_DIR_PARTS = {".git", "__pycache__", "node_modules", ".venv"}


def scan_filesystem():
    exp_hits = {}          # exp number -> list of rel_paths (bounded)
    exact_143_144 = []     # any file whose text contains exp143/exp144/exp 143/exp 144
    lovasz_hits = []
    n_files = 0
    re_exp = re.compile(r"\bexp[-_ ]?(\d{2,4})\b")
    re_target = re.compile(r"exp[-_ ]?(143|144)\b", re.IGNORECASE)
    re_lov = re.compile(r"lov[aá]sz[- ]?field|variance[- ]?min|Var\s*\(\s*Phi", re.IGNORECASE)
    # Deliberately narrow read roots: prior campaigns/docs only. Other pods' current
    # Round-1 outputs (under the 2026-12-21 campaign runs/ tree) are NOT scanned.
    roots = [
        REPO / "research" / "01_spectral_and_upper_atlas",
        REPO / "research" / "05_exact_theta_stages",
        REPO / "memory",
        REPO / "docs",
        REPO / "scripts",
        REPO / "research" / "08_open_exploration" / "2026-12-20_2026-12-20_144agent-global-tournament"
             / "runs" / "round2_agy" / "orchestrator_agy",
        REPO / "research" / "08_open_exploration" / "2026-12-21_144agent-lower-and-quantum-breakthrough",
    ]
    files_to_scan = []
    for root in roots:
        if not root.exists():
            continue
        for r, dirs, files in os.walk(root):
            dirs[:] = [d for d in dirs if d not in SKIP_DIR_PARTS]
            # exclude the whole current-campaign runs/ tree (other pods' Round-1 outputs)
            rel_r = str(Path(r).relative_to(REPO))
            if "2026-12-21_144agent-lower-and-quantum-breakthrough/runs" in rel_r:
                dirs[:] = []
                if Path(r) == HERE:
                    files_to_scan.extend(Path(r) / f for f in files)
                continue
            for fn in files:
                files_to_scan.append(Path(r) / fn)
    # top-level files of the current campaign are shared protocol; include them
    camp = REPO / "research" / "08_open_exploration" / "2026-12-21_144agent-lower-and-quantum-breakthrough"
    files_to_scan.extend(sorted(camp.glob("*.md")))
    for p in files_to_scan:
            rel = str(p.relative_to(REPO))
            if p.suffix.lower() not in TEXT_EXT:
                # still record filenames that literally mention exp143/144
                if re_target.search(p.name):
                    exact_143_144.append({"rel_path": rel, "where": "filename"})
                continue
            try:
                st = p.stat()
                if st.st_size > 4_000_000:
                    continue
                n_files += 1
                text = p.read_text(errors="ignore")
            except OSError:
                continue
            nums = set(int(x) for x in re_exp.findall(text))
            for n in nums:
                exp_hits.setdefault(n, [])
                if len(exp_hits[n]) < 8:
                    exp_hits[n].append(rel)
            for mt in re_target.finditer(text):
                if len(exact_143_144) < 200:
                    line = text.count("\n", 0, mt.start()) + 1
                    exact_143_144.append({"rel_path": rel, "line": line, "match": mt.group(0)})
            if re_lov.search(text):
                if len(lovasz_hits) < 60:
                    lovasz_hits.append(rel)
    return {
        "text_files_scanned": n_files,
        "distinct_exp_numbers_found": sorted(exp_hits),
        "max_exp_number_found": max(exp_hits) if exp_hits else None,
        "exp_numbers_above_133": sorted(n for n in exp_hits if n > 133),
        "exp_139_through_150_present": sorted(n for n in exp_hits if 139 <= n <= 150),
        "exact_143_144_text_hits": exact_143_144,
        "exp_hit_paths_sample": {str(k): exp_hits[k][:4] for k in sorted(exp_hits) if k >= 126},
        "lovasz_field_or_variance_min_paths_sample": lovasz_hits,
    }


def scan_sqlite():
    out = {"db_path": str(DB), "opened_mode": "ro"}
    if not DB.is_file():
        out["error"] = "index database absent"
        return out
    con = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    try:
        cur = con.cursor()
        out["meta"] = {k: v for k, v in cur.execute("SELECT key,value FROM meta").fetchall()}
        out["table_counts"] = {
            t: cur.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0]
            for t in ("files", "chunks")
        }
        fts = {}
        for q in ["exp143", "exp144", "exp142", "exp145", "exp141",
                  '"Lovasz field"', '"Lovasz-field"', '"variance" AND "Lovasz"',
                  "Phi_I", '"local field" AND variance']:
            try:
                # join the FTS rowid to the chunks table for line numbers
                rows = cur.execute(
                    "SELECT c.rel_path, c.start_line, c.end_line, c.heading, "
                    "substr(c.content,1,220) FROM chunks_fts f JOIN chunks c ON c.id = f.rowid "
                    "WHERE chunks_fts MATCH ? LIMIT 12", (q,)).fetchall()
                fts[q] = [{"rel_path": r[0], "start_line": r[1], "end_line": r[2],
                           "heading": r[3], "snippet": r[4]} for r in rows]
            except sqlite3.Error as e:
                fts[q] = {"error": str(e)}
        out["fts_queries"] = fts
        # direct LIKE on the exp pattern in indexed chunks (bounded)
        rows = cur.execute(
            "SELECT rel_path, start_line, heading FROM chunks "
            "WHERE content LIKE '%exp143%' OR content LIKE '%exp144%' "
            "OR content LIKE '%exp 143%' OR content LIKE '%exp 144%' LIMIT 50").fetchall()
        out["like_143_144_chunks"] = [list(r) for r in rows]
        # maximum exp number appearing in the indexed corpus (scan chunk content in Python)
        mx = 0
        c = Counter()
        re_exp = re.compile(r"\bexp[-_ ]?(\d{2,4})\b")
        for (content,) in cur.execute("SELECT content FROM chunks"):
            for m in re_exp.findall(content):
                n = int(m)
                c[n] += 1
                if n > mx:
                    mx = n
        out["index_max_exp_number"] = mx
        out["index_exp_numbers_139_150"] = {str(k): c[k] for k in sorted(c) if 139 <= k <= 150}
        out["index_top_exp_numbers"] = sorted(c)[-15:]
    finally:
        con.close()
    return out


def main():
    fs = scan_filesystem()
    db = scan_sqlite()
    result = {
        "question": "Do exp143/exp144 or prior Lovasz-field variance-minimization files exist in this checkout?",
        "filesystem": fs,
        "archive_index_readonly": db,
        "verdict": {},
        "notes": [
            "scripts/archive_search.py hardcodes REPO_ROOT=/home/callard/shannon and tries to mkdir "
            "that nonexistent path; it cannot run in this macOS checkout without writing outside the "
            "agent directory. The same SQLite FTS5 index (memory/ARCHIVE_INDEX.sqlite) was therefore "
            "queried directly in read-only URI mode.",
        ],
    }
    v = result["verdict"]
    v["exp143_or_exp144_files_found"] = len(fs["exact_143_144_text_hits"]) > 0
    v["max_exp_number_filesystem"] = fs["max_exp_number_found"]
    v["max_exp_number_index"] = db.get("index_max_exp_number")
    v["exp143_144_chunk_hits"] = len(db.get("like_143_144_chunks", []))
    v["prior_lovasz_field_material_exists"] = len(fs["lovasz_field_or_variance_min_paths_sample"]) > 0
    out_json = HERE / "provenance_output.json"
    out_json.write_text(json.dumps(result, indent=2) + "\n")
    # Human-readable summary
    lines = [
        "PROVENANCE SEARCH (read-only)",
        f"text files scanned: {fs['text_files_scanned']}",
        f"distinct exp numbers found (filesystem): {len(fs['distinct_exp_numbers_found'])}",
        f"max exp number found (filesystem): {fs['max_exp_number_found']}",
        f"exp numbers >133 (filesystem): {fs['exp_numbers_above_133']}",
        f"exact exp143/exp144 text/filename hits: {len(fs['exact_143_144_text_hits'])}",
        f"sqlite table counts: {db.get('table_counts')}",
        f"sqlite max exp number in indexed chunks: {db.get('index_max_exp_number')}",
        f"sqlite exp numbers 139..150 seen: {db.get('index_exp_numbers_139_150')}",
        f"sqlite LIKE '%exp143%'/'%exp144%' chunk hits: {len(db.get('like_143_144_chunks', []))}",
        "sqlite FTS exp143/exp144/exp142/exp145 results:",
    ]
    for q in ["exp143", "exp144", "exp142", "exp145"]:
        r = db.get("fts_queries", {}).get(q, [])
        lines.append(f"  {q}: {len(r) if isinstance(r, list) else r} hits")
    lines.append("prior Lovasz-field / variance-min material (sample paths):")
    for p in fs["lovasz_field_or_variance_min_paths_sample"]:
        lines.append("  " + p)
    (HERE / "provenance_output.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
