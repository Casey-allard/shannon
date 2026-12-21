#!/usr/bin/env python3
"""p6-w14: prior-art / already-closed-mechanism search audit.

Read-only audit of:
  * memory/ARCHIVE_INDEX.sqlite (SQLite FTS5, opened mode=ro&immutable=1 + query_only)
  * a live ripgrep pass over research/, docs/, ShannonC7/ (excluding Round-1
    run outputs under **/runs/round1/ for pod isolation)
  * independent verification of the gate constants using Lean/doc sources

The repository script scripts/archive_search.py hardcodes
REPO_ROOT=/home/callard/shannon (absent on this macOS checkout) and calls
ensure_synced(), which tries to create /home/callard/shannon/.agents/state.
This script therefore queries the same local FTS5 index directly, read-only,
replicating archive_search.py's default scope (doc+lean+tex), BM25 order,
<=2 chunks per file, and WORKING_STATE/AGENTS exclusion. All FTS queries also
exclude runs/round1/ so other pods' Round-1 outputs can never enter the results.

No files outside this directory are written. The database is never modified
(sha256 and mtime are checked before and after).
"""
from __future__ import annotations

import argparse
import datetime as _dt
import hashlib
import json
import math
import os
import re
import shlex
import shutil
import sqlite3
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent


def find_repo_root(start: Path) -> Path:
    p = start
    while p != p.parent:
        if (p / "lakefile.toml").exists() and (p / "memory" / "ARCHIVE_INDEX.sqlite").exists():
            return p
        p = p.parent
    raise SystemExit("could not locate repository root containing lakefile.toml")


REPO = find_repo_root(HERE)
CAMPAIGN = HERE.parents[3]
DB_PATH = REPO / "memory" / "ARCHIVE_INDEX.sqlite"
MAP_REL = "research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md"
REL_SCRIPT = str(HERE.relative_to(REPO)).replace(os.sep, "/")
MAP_BUCKETS_REL = "checks/exclusion_buckets.json"
EXCLUDED_FROM_HITS = ("memory/WORKING_STATE.md", "AGENTS.md")
# A concurrent index rebuild can index other pods' Round-1 outputs. Exclude all of
# runs/round1/ so this audit only recalls pre-tournament prior art (pod isolation).
RUN_EXCLUSION_SQL = "c.rel_path NOT LIKE '%runs/round1/%'"
RESEARCH_KINDS = ("doc", "lean", "tex")
LIVE_ROOTS = ("research", "docs", "ShannonC7")
LIVE_GLOBS = ("*.md", "*.tex", "*.lean", "*.py")
LIVE_EXCLUDES = ("!**/runs/round1/**",)


# ---------------------------------------------------------------------------
# Mechanism / query specification
# ---------------------------------------------------------------------------
MECHANISMS = [
    {
        "id": "fixed_level_lasserre_terwilliger",
        "title": "Fixed-level Lasserre / Terwilliger theta_k on C7 strong powers",
        "queries": [
            ("lasserre_terwilliger", '"Lasserre" AND "Terwilliger"'),
            ("terwilliger_c7", '"Terwilliger" AND "C7"'),
            ("theta_k_c7", '"theta_k" AND "C7"'),
        ],
        "live_regex": r"(?i)lasserre|terwilliger|theta_k",
        "map_literal_terms": ["lasserre", "terwilliger", "theta_k"],
        "documented_in_master_map": True,
        "bucket_ids": [27],
        "related_bucket_ids": [20, 25, 26],
        "map_sections": [
            "Bucket 27 (Fixed-Level Terwilliger / Lasserre-k Hierarchy)",
            "Section 5 Target (a) (certifying Phi_d<1 needs non-degree-2 / Lasserre-2 / 3-point moments)",
        ],
        "closed_status": "closed family (auto-rejected #1: any fixed-level Lasserre / Terwilliger SDP)",
        "audit_note": (
            "Large prior-art footprint. Bucket 27 proves the fixed-level asymptotic kill "
            "vartheta_k(C7^d)^(1/d) -> vartheta(C7). Literal 'theta_k AND C7' has very few "
            "hits (1 research-kind chunk); the mechanism is indexed under Terwilliger/Lasserre "
            "phrasing and in the master map."
        ),
    },
    {
        "id": "hilbert_lovasz_theta",
        "title": "Hilbert-space / Lovasz theta (PSD / orthogonal representation)",
        "queries": [
            ("lovasz_theta_c7", '"Lovasz" AND "theta" AND "C7"'),
            ("lovasz_theta_phrase", '"Lovasz theta"'),
            ("lovasz_hilbert", '"Lovasz" AND "Hilbert"'),
        ],
        "live_regex": r"(?i)lov[aá]sz.{0,60}(theta|vartheta|ϑ)|(theta|vartheta|ϑ).{0,60}lov[aá]sz",
        "map_literal_terms": ["lovasz", "lovász", "theta"],
        "documented_in_master_map": True,
        "bucket_ids": [3],
        "related_bucket_ids": [10, 15, 17, 24],
        "map_sections": [
            "Bucket 3 (Hilbert-Space / PSD / Orthogonal Rep)",
            "Section 1 Gate 3 (vartheta(C7) upper endpoint)",
        ],
        "closed_status": "closed family (auto-rejected #2: any l2 / Hilbert norm or Hilbert-space PSD relaxation)",
        "audit_note": (
            "Lovasz theta is the target upper endpoint; the map records every contractive "
            "l2 projection collapsing to vartheta and recommends only points strictly below "
            "vartheta(C7). Very large archive footprint."
        ),
    },
    {
        "id": "fractional_haemers_rank",
        "title": "Fractional / non-commutative Haemers rank",
        "queries": [
            ("fractional_haemers", '"fractional Haemers"'),
            ("haemers_rank", '"Haemers" AND "rank"'),
        ],
        "live_regex": r"(?i)haemers",
        "map_literal_terms": ["haemers", "fractional"],
        "documented_in_master_map": True,
        "bucket_ids": [16, 2],
        "related_bucket_ids": [28, 8, 23],
        "map_sections": [
            "Bucket 2 (GL-Invariant / Rank / Haemers / CVZ)",
            "Bucket 16 (Fractional / Non-Commutative Haemers H_f^F)",
            "Bucket 28 (rank-11 / catalytic Haemers kill)",
        ],
        "closed_status": "closed family (auto-rejected #3: any field / submodular / fractional Haemers rank)",
        "audit_note": (
            "H_f^F(C7)=7/2 in all characteristics; Bukh-Cox multiplicativity locks the "
            "family at 3.5 > vartheta(C7). Large prior-art footprint."
        ),
    },
    {
        "id": "rlt2_shor_optimal_face",
        "title": "RLT-2 / Shor degree-2 optimal-face Booleanity",
        "queries": [
            ("rlt_shor", '"RLT" AND "Shor"'),
            ("rlt2_literal", '"RLT-2"'),
            ("shor_c7", '"Shor" AND "C7"'),
            ("optimal_face_booleanity", '"optimal face" AND "Booleanity"'),
        ],
        "live_regex": r"(?i)\bRLT\b|\bShor\b|optimal[- ]face.{0,40}boolean|boolean.{0,40}optimal[- ]face",
        "map_literal_terms": ["rlt", "shor", "optimal-face", "booleanity"],
        "documented_in_master_map": True,
        "bucket_ids": [25, 20],
        "related_bucket_ids": [26, 27, 21],
        "map_sections": [
            "Bucket 20 (l_infinity & Degree-2 / Shor Optimal-Face Booleanity)",
            "Bucket 25 (Complete Degree-2 RLT-2 + Shor/PSD + Edge-Zero)",
            "Bucket 26 (degree-4 / 2-point cuts wall)",
        ],
        "closed_status": "closed family (auto-rejected #4: any degree-2 RLT / Shor LP)",
        "audit_note": (
            "Base RLT-2 certifies Phi_1..Phi_3 but all three saturate at 1.000000 for d>=4. "
            "The shared index was rebuilt during the audit (2026-12-20T22:52:29Z) so the "
            "Dec-20 exp126-127 reports are now indexed; the live ripgrep pass is an "
            "independent cross-check of the post-rebuild hits."
        ),
    },
    {
        "id": "scalar_3tensor_functors",
        "title": "Scalar 3-tensor functors (strong-product / Strassen)",
        "queries": [
            ("three_tensor_functor", '"3-tensor" AND "functor"'),
            ("strassen_functor", '"Strassen" AND "functor"'),
        ],
        "live_regex": r"(?i)(3-tensor|three-tensor|tensor[ -]functor|functor.{0,30}tensor|T_G\^\{\(3\)\})",
        "map_literal_terms": ["3-tensor", "functor"],
        "documented_in_master_map": True,
        "bucket_ids": [24, 14],
        "related_bucket_ids": [2, 10, 6],
        "map_sections": [
            "Bucket 14 (Clique 3-Tensor Functor T_G^(3)(c))",
            "Bucket 24 (Non-Self-Dual Cone-Bessel & Scalar Strong-Product 3-Tensor Functors)",
        ],
        "closed_status": "closed family (auto-rejected #5: any scalar 3-tensor functor)",
        "audit_note": (
            "Complete classification in Bucket 24: only Clique3 and P3 scalar strong-product "
            "3-tensor functors survive; values 7.000 / 6.349, no signed cancellation."
        ),
    },
    {
        "id": "schatten_p_pinching",
        "title": "Schatten-p pinching (p >= 1) and non-convex Schatten-p quasi-norm",
        "queries": [
            ("schatten_pinching", '"Schatten" AND "pinching"'),
            ("schatten_p", '"Schatten-p"'),
        ],
        "live_regex": r"(?i)schatten",
        "map_literal_terms": ["schatten", "pinching"],
        "documented_in_master_map": True,
        "bucket_ids": [13],
        "related_bucket_ids": [23, 4, 10],
        "map_sections": [
            "Bucket 13 (Schatten-p Pinching & l_p-Bessel (p<2))",
            "Bucket 23 (Non-Convex Schatten-p Quasi-Norm on Fitting Matrices)",
        ],
        "closed_status": "closed family (Schatten-p pinching collapses inside TH(Gbar) via operator Jensen; p<1 locked >=3.5 by Weyl+rank)",
        "audit_note": (
            "Uniform radii on C7: 0.301417 (p=1), 0.1655 (p=1.5), 0.1389 (p=2), 0.0120 (p=4); "
            "the non-convex p<1 quasi-norm is also locked at >= 3.5."
        ),
    },
    {
        "id": "borell_bohr_heavy_mode_bias",
        "title": "Borell / Bohr heavy-mode bias and reverse hypercontractivity",
        "queries": [
            ("borell", '"Borell"'),
            ("bohr_bias", '"Bohr" AND "bias"'),
            ("bohr_heavy_mode", '"Bohr" AND "heavy-mode"'),
            ("heavy_mode", '"heavy-mode"'),
        ],
        "live_regex": r"(?i)borell|bohr.{0,40}(bias|heavy|condens|box)|heavy.{0,20}mode.{0,40}bohr|bohr.{0,40}heavy",
        "map_literal_terms": ["borell", "bohr", "heavy-mode"],
        "documented_in_master_map": True,
        "bucket_ids": [17, 18, 9],
        "related_bucket_ids": [12, 21, 22],
        "map_sections": [
            "Bucket 9 (Fourier Hypercontractivity & Motzkin-Straus saddle)",
            "Bucket 17 (Single-Kernel L^{2q} Holder & Codim-1 Bohr vartheta_bias)",
            "Bucket 18 (Multi-Mode Bohr-Set Dichotomy)",
        ],
        "closed_status": "partially closed diagnostic: single-kernel/codim-1 Bohr bounds lose only constant factors; full-rank Bohr-bias drops below vartheta but flat-spectrum sets are not ruled out (missing inverse theorem)",
        "audit_note": (
            "The literal word 'Borell' occurs 0 times in the master map (Borell-Lieb reverse "
            "hypercontractivity is recorded in the archive under Bucket-9-adjacent closures), "
            "while Bohr bias / heavy-mode mechanisms are explicitly documented in Buckets 17-18."
        ),
    },
    {
        "id": "additive_energy_u3",
        "title": "Additive energy U^2 / Gowers U^3",
        "queries": [
            ("additive_energy_u3", '"additive energy" AND "U^3"'),
            ("gowers_u3", '"Gowers" AND "U^3"'),
        ],
        "live_regex": r"(?i)(additive[ -]energy).{0,80}(U\^?3|gowers)|(U\^?3|gowers).{0,80}additive[ -]energy|gowers.{0,20}U\^?3",
        "map_literal_terms": ["additive energy", "u^3"],
        "documented_in_master_map": True,
        "bucket_ids": [12],
        "related_bucket_ids": [11, 9, 7],
        "map_sections": [
            "Bucket 12 (Low-Order (U^2) Cauchy-Schwarz Additive Energy)",
        ],
        "closed_status": "closed diagnostic: sharpest L^4 Cauchy-Schwarz LB (3/7)^d < 1 is vacuous; E_add/|I|^3 -> 0 on C7^d while C5^2 is exactly 1",
        "audit_note": (
            "Additive-energy / U^3 lower bounds are vacuous on C7^d. Note that the live regex "
            "returns many lines because U^3 is widely used in the archive."
        ),
    },
    {
        "id": "croot_lev_pach_slice_rank",
        "title": "Croot-Lev-Pach / Tao polynomial slice rank on F_7^d",
        "queries": [
            ("croot_lev_pach", '"Croot" AND "Lev" AND "Pach"'),
            ("slice_rank_f7", '"slice rank" AND "F_7"'),
            ("slice_rank_c7", '"slice-rank" AND "C7"'),
        ],
        "live_regex": r"(?i)croot|slice[ -]rank",
        "map_literal_terms": ["croot", "lev", "pach", "slice rank", "slice-rank"],
        "documented_in_master_map": True,
        "bucket_ids": [11, 8],
        "related_bucket_ids": [12, 6],
        "map_sections": [
            "Bucket 8 (Characteristic-p P_3 Slice Rank)",
            "Bucket 11 (Croot-Lev-Pach / Tao Polynomial Slice-Rank on F_7^d)",
        ],
        "closed_status": "closed: 3-var minimum degree D=10 on F_7 gives Gamma_7(10/3)=7.000000; 2-var D_2=4 gives Gamma_7(2)=6.156205",
        "audit_note": (
            "Polynomial slice-rank on F_7^d is already fully mapped; min flattening rank "
            ">= minrk_F(C7)=4 and sparse nullcone supports jump across [3.25884, 3.31767)."
        ),
    },
    {
        "id": "vrana_axioms_complement_duality",
        "title": "Exact Vrana axioms / complement duality",
        "queries": [
            ("vrana_axiom", '"Vrana" AND "axiom"'),
            ("vrana_kronecker", '"Vrana" AND "Kronecker"'),
            ("vrana_c7", '"Vrana" AND "C7"'),
            ("complement_duality", '"complement duality"'),
        ],
        "live_regex": r"(?i)vrana|complement[ -]duality",
        "map_literal_terms": ["vrana", "complement duality"],
        "documented_in_master_map": True,
        "bucket_ids": [],
        "related_bucket_ids": [1, 3, 10, 15, 16, 24],
        "map_sections": [
            "Section 1 Gate 3 / ComplementDuality.lean (proved complement duality phi(C7)phi(C7bar) >= 7)",
            "Section 4 (Exact Vrana affine-cone signature of any point with phi(C7) < vartheta(C7))",
            "Section 5 Target (b) (5-axiom asymmetric dual corner C(G)) - OPEN target, not a closed bucket",
        ],
        "closed_status": "NOT closed: complement duality is a proved Lean gate; the 5-axiom Vrana dual corner is an explicitly OPEN target (Target (b))",
        "audit_note": (
            "Largest open-target overlap in the assignment. The master map documents the exact "
            "axioms and the missing lemma; candidates here are not duplicates of a closed bucket "
            "but must still obey the five axioms plus the Gate-3 complement squeeze."
        ),
    },
    {
        "id": "alpha_c7_sq_and_record_codes",
        "title": "alpha(C7^2)=10 and record code sizes M=108,367,1109,3670,3686",
        "queries": [
            ("alpha_c7sq_ascii", '"alpha(C7^2)"'),
            ("alpha_c7sq_latex", '"alpha(C_7^2)"'),
            ("record_3686_c7", '"3686" AND "C7"'),
            ("record_3670_c7", '"3670" AND "C7"'),
            ("record_1109_c7", '"1109" AND "C7"'),
            ("record_367_c7", '"367" AND "C7"'),
            ("record_108_c7", '"108" AND "C7"'),
        ],
        "live_regex": r"3686|3670|1109|alpha_c7_pow2|alpha\(C_?7\^?2\)|alpha\s*\(\s*C_?7\s*\^\s*\{?\\boxtimes\s*2|α\(C₇²\)",
        "map_literal_terms": ["alpha(c_7", "3686", "3670", "1109", "367", "108"],
        "documented_in_master_map": True,
        "bucket_ids": [19, 18, 22],
        "related_bucket_ids": [11, 12, 17],
        "map_sections": [
            "Bucket 19 (2^d-Cube Hole-Counting proves alpha(C7^2)=10 via |U|>=9)",
            "Bucket 18 / Bucket 22 (d=4..7 record codes, Bohr structure and 3686 code)",
            "Section 5 Target (a) (record codes d=4:108, d=5:367, d=6:1109, d=7:3670,3686)",
        ],
        "closed_status": "data/benchmarks: alpha(C7)=3 and alpha(C7^2)=10 are exact Lean theorems; record sizes are certified/computational lower bounds, not obstructions",
        "audit_note": (
            "These are the finite-power benchmark records the gate's d=4..7 checks rely on. "
            "Record-code literature is enormous; FTS counts for '108/367/1109 AND C7' are broad."
        ),
    },
]


# ---------------------------------------------------------------------------
# SQLite FTS5 read-only helpers
# ---------------------------------------------------------------------------
def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def open_ro(db_path: Path) -> sqlite3.Connection:
    # immutable=1 stops SQLite from creating/locking -shm/-wal sidecars next to the
    # shared database (we must not write anything under memory/).
    uri = db_path.resolve().as_uri() + "?mode=ro&immutable=1"
    con = sqlite3.connect(uri, uri=True, timeout=10.0)
    con.execute("PRAGMA query_only = ON")
    return con


def _kw(kind: str) -> str:
    if kind == "research":
        return "c.kind IN ('doc','lean','tex')"
    if kind == "all":
        return "1=1"
    return f"c.kind = '{kind}'"


def fts_count(con: sqlite3.Connection, query: str, kind: str = "research") -> int:
    where = _kw(kind)
    sql = (
        "SELECT COUNT(*) FROM chunks_fts JOIN chunks c ON c.id = chunks_fts.rowid "
        f"WHERE chunks_fts MATCH ? AND {where} "
        "AND c.rel_path NOT IN ('memory/WORKING_STATE.md','AGENTS.md') "
        f"AND {RUN_EXCLUSION_SQL}"
    )
    return int(con.execute(sql, (query,)).fetchone()[0])


def fts_search(con: sqlite3.Connection, query: str, kind: str = "research", limit: int = 5) -> list[dict]:
    """Top `limit` hits, BM25 ordered, at most 2 chunks per file (archive_search.py convention)."""
    where = _kw(kind)
    sql = f"""
        SELECT c.id, c.rel_path, c.stage, c.kind, c.start_line, c.end_line, c.heading,
               snippet(chunks_fts, 3, '[', ']', ' ... ', 24) AS snip,
               bm25(chunks_fts) AS rank
        FROM chunks_fts JOIN chunks c ON c.id = chunks_fts.rowid
        WHERE chunks_fts MATCH ? AND {where}
          AND c.rel_path NOT IN ('memory/WORKING_STATE.md','AGENTS.md')
          AND {RUN_EXCLUSION_SQL}
        ORDER BY rank, c.id
        LIMIT ?
    """
    rows = con.execute(sql, (query, 200)).fetchall()
    hits: list[dict] = []
    seen_files: dict[str, int] = {}
    seen_ids: set[int] = set()
    for cid, rel, stage, knd, sl, el, hd, snip, rank in rows:
        if cid in seen_ids:
            continue
        if seen_files.get(rel, 0) >= 2:
            continue
        seen_ids.add(cid)
        seen_files[rel] = seen_files.get(rel, 0) + 1
        text = " ".join((snip or "").split())
        if len(text) > 260:
            text = text[:257] + "..."
        hits.append(
            {
                "rank": len(hits) + 1,
                "file": rel,
                "line": f"L{sl}-L{el}",
                "line_start": int(sl),
                "line_end": int(el),
                "stage": stage,
                "kind": knd,
                "heading": hd,
                "snippet": text,
                "bm25": round(float(rank), 4),
            }
        )
        if len(hits) >= limit:
            break
    return hits


def index_info(db_path: Path) -> dict:
    con = open_ro(db_path)
    try:
        meta = dict(con.execute("SELECT key, value FROM meta").fetchall())
        files_n = int(con.execute("SELECT COUNT(*) FROM files").fetchone()[0])
        chunks_n = int(con.execute("SELECT COUNT(*) FROM chunks").fetchone()[0])
        kinds = dict(con.execute("SELECT kind, COUNT(*) FROM files GROUP BY kind").fetchall())
        max_mtime_ns = int(con.execute("SELECT MAX(mtime_ns) FROM files").fetchone()[0])
        dec18 = int(
            con.execute(
                "SELECT COUNT(*) FROM files WHERE mtime_ns >= ?",
                (int(_dt.datetime(2026, 12, 18, tzinfo=_dt.timezone.utc).timestamp() * 1e9),),
            ).fetchone()[0]
        )
        recent_dirs = [
            r[0]
            for r in con.execute(
                "SELECT DISTINCT rel_path FROM files WHERE rel_path LIKE "
                "'research/08_open_exploration/2026-12-18%' OR rel_path LIKE "
                "'research/08_open_exploration/2026-12-19%' OR rel_path LIKE "
                "'research/08_open_exploration/2026-12-20%' LIMIT 20"
            ).fetchall()
        ]
        has_map = int(con.execute("SELECT COUNT(*) FROM files WHERE rel_path = ?", (MAP_REL,)).fetchone()[0])
        last_ts = int(meta.get("last_rebuild_ts", "0"))
        return {
            "schema_version": meta.get("schema_version"),
            "last_rebuild_ts": last_ts,
            "last_rebuild_utc": _dt.datetime.fromtimestamp(last_ts, _dt.timezone.utc).strftime(
                "%Y-%m-%dT%H:%M:%SZ"
            ),
            "files_indexed": files_n,
            "chunks_indexed": chunks_n,
            "files_by_kind": kinds,
            "latest_indexed_mtime_utc": _dt.datetime.fromtimestamp(
                max_mtime_ns / 1e9, _dt.timezone.utc
            ).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "files_with_mtime_from_2026_12_18_onwards": dec18,
            "dec18_20_campaign_paths_in_index": recent_dirs,
            "master_map_in_index": bool(has_map),
        }
    finally:
        con.close()


# ---------------------------------------------------------------------------
# Live ripgrep supplement (independent of the FTS index)
# ---------------------------------------------------------------------------
def _shorten(text: str, n: int = 240) -> str:
    s = " ".join(text.split())
    return s if len(s) <= n else s[: n - 3] + "..."


def live_scan(pattern: str) -> dict:
    rg = shutil.which("rg")
    cmd: list[str] = []
    tool = "python-re-fallback"
    hits_by_file: dict[str, list[tuple[int, str]]] = {}
    rg_rc: int | None = None
    if rg:
        tool = "ripgrep"
        cmd = [rg, "-n", "--no-heading", "--color", "never", "--no-messages"]
        for g in LIVE_GLOBS:
            cmd += ["-g", g]
        for e in LIVE_EXCLUDES:
            cmd += ["-g", e]
        cmd += ["-e", pattern] + list(LIVE_ROOTS)
        proc = subprocess.run(
            cmd,
            cwd=str(REPO),
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
        )
        rg_rc = proc.returncode
        if proc.returncode not in (0, 1):
            raise SystemExit(f"ripgrep failed rc={proc.returncode}: {proc.stderr[:300]}")
        for raw in proc.stdout.splitlines():
            parts = raw.split(":", 2)
            if len(parts) != 3:
                continue
            path, lineno_s, text = parts
            try:
                lineno = int(lineno_s)
            except ValueError:
                continue
            hits_by_file.setdefault(path, []).append((lineno, text))
    else:
        rx = re.compile(pattern, re.IGNORECASE)
        for root_name in LIVE_ROOTS:
            root = REPO / root_name
            if not root.is_dir():
                continue
            for dirpath, dirnames, filenames in os.walk(root):
                rel_dir = str(Path(dirpath).relative_to(REPO)).replace(os.sep, "/")
                if "/runs/round1/" in ("/" + rel_dir + "/"):
                    dirnames[:] = []
                    continue
                for fn in sorted(filenames):
                    if not fn.endswith((".md", ".tex", ".lean", ".py")):
                        continue
                    p = Path(dirpath) / fn
                    rel = str(p.relative_to(REPO)).replace(os.sep, "/")
                    try:
                        text_lines = p.read_text(encoding="utf-8", errors="replace").splitlines()
                    except OSError:
                        continue
                    for idx, line in enumerate(text_lines, start=1):
                        if rx.search(line):
                            hits_by_file.setdefault(rel, []).append((idx, line))
    for v in hits_by_file.values():
        v.sort(key=lambda x: x[0])
    ranked_files = sorted(hits_by_file.items(), key=lambda kv: (-len(kv[1]), kv[0]))
    top_files = [
        {"file": p, "matching_lines": len(v), "first_line": v[0][0]}
        for p, v in ranked_files[:8]
    ]
    top_hits = []
    for p, v in ranked_files[:5]:
        ln, text = v[0]
        top_hits.append({"file": p, "line": ln, "snippet": _shorten(text)})
    script_cmd = f"python3 -B {shlex.quote(REL_SCRIPT)} --live {shlex.quote(pattern)}"
    return {
        "regex": pattern,
        "tool": tool,
        "exact_command": script_cmd,
        "rg_equivalent_command": shlex.join(cmd) if cmd else None,
        "roots": list(LIVE_ROOTS),
        "globs": list(LIVE_GLOBS),
        "excludes": list(LIVE_EXCLUDES) + ["Round-1 pod outputs (pod isolation)"],
        "rg_exit_code": rg_rc,
        "matching_files": len(hits_by_file),
        "matching_lines": sum(len(v) for v in hits_by_file.values()),
        "top_5_files_by_matching_lines": top_files[:5],
        "top_5_hits": top_hits,
    }


# ---------------------------------------------------------------------------
# Source line / constant verification
# ---------------------------------------------------------------------------
_LINE_CACHE: dict[str, list[str]] = {}


def source_line(rel: str, lineno: int, expect: str | None = None) -> dict:
    if rel not in _LINE_CACHE:
        try:
            _LINE_CACHE[rel] = (REPO / rel).read_text(encoding="utf-8", errors="replace").splitlines()
        except OSError:
            _LINE_CACHE[rel] = []
    lines = _LINE_CACHE[rel]
    text = lines[lineno - 1].strip() if 1 <= lineno <= len(lines) else None
    ok = text is not None and (expect is None or expect in text)
    return {
        "file": rel,
        "line": lineno,
        "text": (text or "")[:320],
        "contains_expected": ok,
    }


def line_count(rel: str) -> int | None:
    p = REPO / rel
    if not p.is_file():
        return None
    n = 0
    with p.open("r", encoding="utf-8", errors="replace") as fh:
        for _ in fh:
            n += 1
    return n


def verify_constants() -> dict:
    sqrt5_target = 2.23606797749979
    theta_target = 3.3176672073940954
    thetac_target = 2.109916264174742
    sqrt5 = math.sqrt(5.0)
    theta = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    thetac = 1.0 + 1.0 / math.cos(math.pi / 7.0)
    product = theta * thetac
    powers = {}
    for d in (5, 6, 7):
        f = Fraction(3, 7) ** d
        powers[f"d={d}"] = {
            "exact_fraction": f"{f.numerator}/{f.denominator}",
            "numerator": f.numerator,
            "denominator": f.denominator,
            "decimal": float(f),
        }
    sources = {
        "sqrt5": [
            source_line("ShannonC7/Lovasz.lean", 367, "Real.sqrt 5"),
            source_line(
                "docs/LEAN_VERIFICATION.md",
                34,
                r"\Theta(C_5)=\sqrt{5}",
            ),
        ],
        "vartheta_C7": [
            source_line("ShannonC7/LovaszC7.lean", 21, "lovaszThetaC7"),
            source_line("ShannonC7/LovaszC7.lean", 22, "7 * Real.cos (Real.pi / 7)"),
            source_line(
                "docs/LEAN_VERIFICATION.md",
                34,
                r"\vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)}",
            ),
            source_line("docs/RESEARCH_CHRONICLE.md", 169, "7\\cos(\\pi/7)"),
        ],
        "vartheta_Cbar7": [
            source_line("ShannonC7/LovaszC7.lean", 554, "c7_compl_upper_lovasz"),
            source_line(
                "ShannonC7/LovaszC7.lean", 555, "1 + (Real.cos (Real.pi / 7))⁻¹"
            ),
            source_line(
                "docs/LEAN_VERIFICATION.md",
                34,
                r"\vartheta(\overline{C_7}) = 1 + \sec(\pi/7)",
            ),
        ],
        "alpha_C7": [
            source_line("ShannonC7/SmallPowers.lean", 76, "theorem alpha_c7_pow1"),
        ],
        "alpha_C7_squared": [
            source_line("ShannonC7/SmallPowers.lean", 97, "theorem alpha_c7_pow2"),
        ],
    }
    numeric_pair_report = source_line(
        "research/05_exact_theta_stages/stage26_theta_c7/dual/cycle14_quorum/CYCLE14_DUAL_REPORT.md",
        43,
        "3.3176672073940954",
    )
    numeric_pair_report2 = source_line(
        "research/05_exact_theta_stages/stage26_theta_c7/dual/cycle14_quorum/CYCLE14_DUAL_REPORT.md",
        43,
        "2.1099162641747425",
    )

    # Map Bucket 27 parenthetical consistency check:
    # "vartheta(Nbar(0)) >= (1-(3/7)^d) vartheta(C7)^d (giving 9.985, 34.643, 118.065 at d=2,3,4)"
    stated = {2: 9.985, 3: 34.643, 4: 118.065}
    formula = {}
    for d in (2, 3, 4):
        as_written = (1.0 - (3.0 / 7.0) ** d) * (theta ** d)
        formula[f"d={d}"] = {
            "displayed_formula_value": as_written,
            "displayed_formula_plus_1": as_written + 1.0,
            "map_parenthetical_stated": stated[d],
            "matches_formula_as_written": abs(as_written - stated[d]) < 0.0005,
            "matches_formula_plus_1": abs((as_written + 1.0) - stated[d]) < 0.0005,
            "difference_stated_minus_formula": stated[d] - as_written,
        }

    return {
        "sqrt5": {
            "value_in_brief": sqrt5_target,
            "computed": sqrt5,
            "abs_diff": abs(sqrt5 - sqrt5_target),
            "status": "verified" if abs(sqrt5 - sqrt5_target) < 1e-15 else "mismatch",
            "sources": sources["sqrt5"],
        },
        "vartheta_C7": {
            "value_in_brief": theta_target,
            "computed": theta,
            "abs_diff": abs(theta - theta_target),
            "formula": "7*cos(pi/7)/(1+cos(pi/7))",
            "status": "verified (float64 rounding; diff < 1e-15)" if abs(theta - theta_target) < 1e-15 else "mismatch",
            "sources": sources["vartheta_C7"],
        },
        "vartheta_Cbar7": {
            "value_in_brief": thetac_target,
            "computed": thetac,
            "variant_1_plus_sec": 1.0 + 1.0 / math.cos(math.pi / 7.0),
            "variant_7_over_theta": 7.0 / theta,
            "abs_diff": abs(thetac - thetac_target),
            "formula": "1 + sec(pi/7) = 7/vartheta(C7)",
            "status": "verified (float64 rounding; diff < 1e-15)" if abs(thetac - thetac_target) < 1e-15 else "mismatch",
            "report_numeric_citation": numeric_pair_report2,
            "sources": sources["vartheta_Cbar7"],
        },
        "product_vartheta_C7_times_Cbar7": {
            "computed": product,
            "abs_diff_from_7": abs(product - 7.0),
            "status": "verified up to float64 rounding",
        },
        "powers_3_over_7": powers,
        "alpha_C7": {
            "claimed_value": 3,
            "status": "verified (exact Lean theorem)",
            "sources": sources["alpha_C7"],
        },
        "alpha_C7_squared": {
            "claimed_value": 10,
            "status": "verified (exact Lean theorem)",
            "sources": sources["alpha_C7_squared"],
        },
        "complement_duality_lean": {
            "status": "source present (ComplementDuality.lean)",
            "sources": [
                source_line(
                    "ShannonC7/ComplementDuality.lean",
                    47,
                    "theorem complement_duality_bottleneck",
                ),
                source_line(
                    "ShannonC7/ComplementDuality.lean",
                    106,
                    "no_functional_le_lovasz_beats_c7",
                ),
            ],
        },
        "numeric_pair_report_line": numeric_pair_report,
        "bucket27_parenthetical_consistency": formula,
    }


def record_code_corroboration() -> dict:
    codes = [
        {
            "d": 4,
            "M": 108,
            "kind": "Lean-certified lower bound (not exact alpha)",
            "sources": [
                source_line("ShannonC7/SmallPowers.lean", 805, "alpha_c7_pow4_ge"),
                source_line("ShannonC7/SmallPowers.lean", 805, "108"),
            ],
            "seed_file": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
        },
        {
            "d": 5,
            "M": 367,
            "kind": "Lean-certified lower bound (not exact alpha)",
            "sources": [
                source_line("ShannonC7/SmallPowers.lean", 837, "alpha_c7_pow5_ge_367"),
                source_line("ShannonC7/SmallPowers.lean", 837, "367"),
            ],
            "seed_file": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
        },
        {
            "d": 6,
            "M": 1109,
            "kind": "Lean-certified lower bound (not exact alpha)",
            "sources": [
                source_line("ShannonC7/Main.lean", 478, "1109"),
                source_line("ShannonC7/Main.lean", 479, "c7_pow6_lower"),
                source_line("ShannonC7/Main.lean", 480, "1109"),
                source_line("ShannonC7/Pow6Lower.lean", 7, "1,109"),
            ],
            "seed_file": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt",
        },
        {
            "d": 7,
            "M": 3670,
            "kind": "computational witness record",
            "sources": [
                source_line(
                    "research/02_discovery_stages/stage22/cycle2/wedge_a_c2.md",
                    83,
                    "3,670",
                ),
                source_line(
                    "research/08_open_exploration/2026-12-20_global-band-repacking-and-rank4-degeneration/README.md",
                    46,
                    "M3670",
                ),
            ],
            "seed_file": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt",
        },
        {
            "d": 7,
            "M": 3686,
            "kind": "computational witness record",
            "sources": [
                source_line(
                    "research/08_open_exploration/2026-12-19_chiral-nonproduct-d6-d7/README.md",
                    73,
                    "seed_d7_3686",
                ),
                source_line(
                    "research/08_open_exploration/2026-12-19_chiral-nonproduct-d6-d7/README.md",
                    74,
                    "3686 unique points, 0 conflicts",
                ),
            ],
            "seed_file": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
        },
    ]
    for c in codes:
        n = line_count(c["seed_file"])
        c["seed_file_lines"] = n
        c["seed_file_lines_match_M"] = n == c["M"]
    return {
        "note": (
            "alpha(C7)=3 and alpha(C7^2)=10 are exact Lean theorems. "
            "M=108/367/1109 are Lean-certified lower bounds (M=1109 via Pow6Lower); "
            "M=3670/3686 are computational witness records, not exact alpha values. "
            "The historical stage12 seed files carry exactly the indicated line counts."
        ),
        "codes": codes,
        "map_reference": (
            "MASTER_OBSTRUCTION_MAP_2026-12-20.md Section 5 line 97: "
            "record codes d=4 (108), d=5 (367), d=6 (1109), d=7 (3670, 3686)"
        ),
    }


# ---------------------------------------------------------------------------
# Tooling probe
# ---------------------------------------------------------------------------
def repo_tool_probe() -> dict:
    probe_cmd = ["python3", "-B", "scripts/archive_search.py", "Lasserre Terwilliger", "--json"]
    try:
        proc = subprocess.run(
            probe_cmd,
            cwd=str(REPO),
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=60,
        )
        rc = proc.returncode
        err = proc.stderr
        out = proc.stdout
    except Exception as exc:  # pragma: no cover
        rc = -1
        err = repr(exc)
        out = ""
    tail = "\n".join([ln for ln in err.splitlines() if ln.strip()][-8:])
    return {
        "repo_tool": "scripts/archive_search.py",
        "probe_command": shlex.join(probe_cmd),
        "probe_exit_code": rc,
        "probe_stdout_nonempty": bool(out.strip()),
        "probe_stderr_tail": tail[-1200:],
        "reason_not_usable_here": (
            "archive_search.py sets REPO_ROOT = Path('/home/callard/shannon'), which does "
            "not exist on this macOS checkout, and search() calls archive_index.ensure_synced() "
            "which tries to mkdir /home/callard/shannon/.agents/state. Cannot be run read-only here."
        ),
        "workaround": (
            "Open the same local memory/ARCHIVE_INDEX.sqlite with file:...?mode=ro and "
            "PRAGMA query_only=ON; replicate default kind=research (doc+lean+tex), BM25 "
            "ordering, <=2 chunks/file cap, and WORKING_STATE/AGENTS exclusion. "
            "All FTS queries also exclude runs/round1/ (pod isolation). Live ripgrep over "
            "research/, docs/, ShannonC7/ is run as an independent cross-check."
        ),
    }


# ---------------------------------------------------------------------------
# Full audit
# ---------------------------------------------------------------------------
def build_audit() -> dict:
    map_path = REPO / MAP_REL
    map_text = map_path.read_text(encoding="utf-8")
    map_lower = map_text.lower()
    try:
        buckets_doc = json.loads((CAMPAIGN / MAP_BUCKETS_REL).read_text(encoding="utf-8"))
        bucket_names = {int(b["id"]): b["name"] for b in buckets_doc["buckets"]}
    except Exception:
        bucket_names = {}

    # Validate every bucket id we cite exists in checks/exclusion_buckets.json.
    cited_ids = sorted(
        {bid for m in MECHANISMS for bid in m["bucket_ids"] + m.get("related_bucket_ids", [])}
    )
    unknown_ids = [bid for bid in cited_ids if bid not in bucket_names]

    db_before = {"sha256": sha256_file(DB_PATH), "size": DB_PATH.stat().st_size, "mtime_ns": DB_PATH.stat().st_mtime_ns}
    info = index_info(DB_PATH)
    con = open_ro(DB_PATH)
    queries_out: list[dict] = []
    live_out: dict[str, dict] = {}
    try:
        for mech in MECHANISMS:
            live_out[mech["id"]] = live_scan(mech["live_regex"])
            for qid, fts_query in mech["queries"]:
                research_count = fts_count(con, fts_query, "research")
                all_count = fts_count(con, fts_query, "all")
                top = fts_search(con, fts_query, "research", 5)
                queries_out.append(
                    {
                        "query_id": qid,
                        "mechanism_id": mech["id"],
                        "mechanism": mech["title"],
                        "query": fts_query,
                        "kind_filter": "research (doc+lean+tex)",
                        "exact_command": f"python3 -B {shlex.quote(REL_SCRIPT)} --fts {shlex.quote(fts_query)}",
                        "hit_count": research_count,
                        "hit_count_all_kinds": all_count,
                        "top_5_hits": top,
                        "documented_in_master_map": mech["documented_in_master_map"],
                        "bucket_ids": mech["bucket_ids"],
                        "related_bucket_ids": mech.get("related_bucket_ids", []),
                        "map_sections": mech["map_sections"],
                        "closed_status": mech["closed_status"],
                        "map_literal_term_counts": {
                            t: map_lower.count(t.lower()) for t in mech["map_literal_terms"]
                        },
                    }
                )
    finally:
        con.close()
    db_after = {"sha256": sha256_file(DB_PATH), "size": DB_PATH.stat().st_size, "mtime_ns": DB_PATH.stat().st_mtime_ns}
    db_unchanged = db_before == db_after

    verification = record_codes = None
    verification = verify_constants()
    record_codes = record_code_corroboration()

    mechanism_summary = []
    for mech in MECHANISMS:
        qs = [q for q in queries_out if q["mechanism_id"] == mech["id"]]
        mechanism_summary.append(
            {
                "id": mech["id"],
                "title": mech["title"],
                "query_ids": [q["query_id"] for q in qs],
                "max_hit_count": max(q["hit_count"] for q in qs),
                "sum_hit_count": sum(q["hit_count"] for q in qs),
                "documented_in_master_map": mech["documented_in_master_map"],
                "bucket_ids": mech["bucket_ids"],
                "bucket_names": [bucket_names.get(b, "?") for b in mech["bucket_ids"]],
                "related_bucket_ids": mech.get("related_bucket_ids", []),
                "closed_status": mech["closed_status"],
                "audit_note": mech["audit_note"],
                "live_matching_files": live_out[mech["id"]]["matching_files"],
                "live_matching_lines": live_out[mech["id"]]["matching_lines"],
            }
        )

    index_fresh_note = (
        f"FTS index state: last rebuild {info['last_rebuild_utc']} "
        f"({info['files_indexed']} files, {info['chunks_indexed']} chunks); "
        f"files with mtime >= 2026-12-18: {info['files_with_mtime_from_2026_12_18_onwards']}; "
        f"master map present in index: {info['master_map_in_index']}. "
        "The shared index was rebuilt concurrently during the audit (an initial 2026-12-17 "
        "snapshot predated the Dec-18..20 campaigns); output.json reflects the fresh index. "
        "The rebuild also indexed Round-1 pod outputs, so every FTS query here explicitly "
        "excludes rel_path LIKE '%runs/round1/%' to respect pod isolation."
    )

    findings = [
        (
            "Tooling: scripts/archive_search.py cannot run on this macOS checkout "
            "(hardcoded /home/callard/shannon, mkdir under it). The local FTS5 index exists "
            f"(sha256 {db_before['sha256']}) and was queried strictly read-only."
        ),
        index_fresh_note,
        (
            "All 11 assigned closed-mechanism families are documented in the master map. "
            "10 map to numbered closed buckets (major buckets 2,3,8,9,11,12,13,14,16,17,18,19,20,22,23,24,25,26,27); "
            "Vrana axioms / complement duality maps to Section 4 and Section 5 Target (b), "
            "which is explicitly an OPEN target, not a closed bucket."
        ),
        (
            "Borell: literal 'Borell' occurs 0 times in the master map, though Borell-Lieb "
            "propagates in the archive; the Bohr-bias/heavy-mode mechanism is explicitly "
            "documented in Buckets 17-18 (and Fourier hypercontractivity in Bucket 9)."
        ),
        (
            "Numerical gate constants sqrt(5), vartheta(C7), vartheta(Cbar7), (3/7)^5..7, "
            "alpha(C7)=3, alpha(C7^2)=10 are all independently corroborated from Lean/doc "
            "sources and exact arithmetic."
        ),
        (
            "Map discrepancy: Bucket 27 line 46 states vartheta(Nbar(0)) >= (1-(3/7)^d) vartheta(C7)^d "
            "'(giving 9.985, 34.643, 118.065 at d=2,3,4)'. The displayed formula gives "
            "8.985237, 33.642745, 117.065010; the stated numbers equal the formula + 1.000000 "
            "in all three cases. Asymptotic conclusion (ratio -> 1) is unaffected, but the "
            "parenthetical does not match the formula as written."
        ),
    ]

    return {
        "meta": {
            "agent": "p6-w14",
            "pod": "pod6_redteam",
            "subteam": "redteam",
            "assignment": "prior-art / already-closed-mechanism search audit (Buckets 1-28)",
            "repo_root": str(REPO),
            "campaign_root": str(CAMPAIGN),
            "master_map": MAP_REL,
            "master_map_sha256": hashlib.sha256(map_text.encode("utf-8")).hexdigest(),
            "master_map_lines": len(map_text.splitlines()),
            "exclusion_buckets_file": str((CAMPAIGN / MAP_BUCKETS_REL).relative_to(REPO)),
            "n_mechanisms": len(MECHANISMS),
            "n_queries": len(queries_out),
            "read_only_db_verified_unchanged": db_unchanged,
        },
        "tooling": {
            "repo_tool_probe": repo_tool_probe(),
            "db_before": db_before,
            "db_after": db_after,
            "db_unchanged": db_unchanged,
            "fts_index": info,
            "live_scan_roots": list(LIVE_ROOTS),
            "live_scan_globs": list(LIVE_GLOBS),
            "live_scan_excludes": list(LIVE_EXCLUDES),
            "fts_excludes": [
                "memory/WORKING_STATE.md",
                "AGENTS.md",
                "c.rel_path LIKE '%runs/round1/%' (Round-1 isolation)",
            ],
            "live_scan_note": (
                "Ripgrep is run read-only from the repository root over research/, docs/, "
                "ShannonC7/; runs/round1 is excluded to respect Round-1 pod isolation. "
                "Matching-line counts are lines matching the mechanism regex; top_5_hits "
                "are the first matches in the five files with the most matching lines."
            ),
        },
        "mechanisms": mechanism_summary,
        "queries": queries_out,
        "live_scan": live_out,
        "bucket_names": {str(k): v for k, v in sorted(bucket_names.items())},
        "unknown_bucket_ids_cited": unknown_ids,
        "verification": verification,
        "record_code_corroboration": record_codes,
        "findings": findings,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="p6-w14 prior-art audit (read-only)")
    ap.add_argument("--fts", metavar="QUERY", help="run one raw FTS5 query read-only and print JSON")
    ap.add_argument("--live", metavar="REGEX", help="run one live ripgrep scan and print JSON")
    args = ap.parse_args()

    if args.fts is not None:
        con = open_ro(DB_PATH)
        try:
            out = {
                "query": args.fts,
                "kind_filter": "research (doc+lean+tex)",
                "exact_command": f"python3 -B {shlex.quote(REL_SCRIPT)} --fts {shlex.quote(args.fts)}",
                "hit_count": fts_count(con, args.fts, "research"),
                "hit_count_all_kinds": fts_count(con, args.fts, "all"),
                "top_5_hits": fts_search(con, args.fts, "research", 5),
            }
        finally:
            con.close()
        print(json.dumps(out, indent=2, ensure_ascii=False, sort_keys=True))
        return 0

    if args.live is not None:
        print(json.dumps(live_scan(args.live), indent=2, ensure_ascii=False, sort_keys=True))
        return 0

    audit = build_audit()
    out_text = json.dumps(audit, indent=2, ensure_ascii=False, sort_keys=True) + "\n"
    (HERE / "prior_art_audit.json").write_text(out_text, encoding="utf-8")
    sys.stdout.write(out_text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
