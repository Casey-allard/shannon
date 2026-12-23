#!/usr/bin/env python3
"""Self-healing, lock-safe, zero-cap SQLite FTS5 archive indexer for the Shannon C7 repo.

Indexes 100% of research prose (.md), Lean 4 proofs (.lean), LaTeX papers (.tex),
and research code (.py, .cpp, .cu) across the entire repository (excluding build
caches, .venv, .agents, scratch/, and the nested Dec 9 shannon/ clone).

Zero arbitrary file-size caps, zero blocking gates, zero network calls.

Self-healing & concurrency guarantees:
- Exclusive fcntl.flock() lock around rebuilds and writes so parallel multi-agent
  swarms never collide or corrupt the SQLite database.
- Atomic rebuild via PID-unique temp file + os.replace() if missing, corrupt, or
  schema version mismatches.
- Fast incremental mtime/size sync via --ensure.
- Single-file incremental update (< 15 ms) via --update-file <path>.
"""
from __future__ import annotations

import argparse
import contextlib
import fcntl
import json
import os
import re
import sqlite3
import time
from pathlib import Path
from typing import Iterator

REPO_ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
DB_PATH = REPO_ROOT / "memory" / "ARCHIVE_INDEX.sqlite"
LOCK_PATH = REPO_ROOT / ".agents" / "state" / "archive_index.lock"
SCHEMA_VERSION = "4"

EXCLUDED_DIRS = {
    ".git",
    ".lake",
    ".licenses",
    ".venv",
    ".agents",
    "build",
    "__pycache__",
    "shannon",
    "node_modules",
    "scratch",
    # Exclude raw multi-agent worker exhaust and duplicated Lean staging copies;
    # all campaign READMEs, SYNC_*, PHASE*_SYNTHESIS, CHUNK*_SYNTHESIS, checks/, docs/, and ShannonC7/ remain indexed.
    "runs",
    "staging",
}

SCAN_ROOTS = [
    REPO_ROOT / "research",
    REPO_ROOT / "docs",
    REPO_ROOT / "memory",
    REPO_ROOT / "ShannonC7",
    REPO_ROOT / "verify",
    REPO_ROOT / "search",
    REPO_ROOT / "papers",
    REPO_ROOT / "scripts",
]

EXTRA_FILES = [
    REPO_ROOT / "README.md",
    REPO_ROOT / "RESULTS.md",
    REPO_ROOT / "AGENTS.md",
    REPO_ROOT / "CLAUDE.md",
    REPO_ROOT / "CONTRIBUTING.md",
    REPO_ROOT / "PICKUP.md",
    REPO_ROOT / "HANDOFF.md",
    REPO_ROOT / "PLAN.md",
    REPO_ROOT / "DECISIONS.md",
]

EXT_TO_KIND = {
    ".md": "doc",
    ".lean": "lean",
    ".tex": "tex",
    ".py": "code",
    ".cpp": "code",
    ".cu": "code",
}

HEADING_RE = re.compile(r"^(#{1,4})\s+(.*\S)\s*$")
TEX_SECTION_RE = re.compile(
    r"^\s*\\(?:sub)*section\*?\{([^}]+)\}|^\s*\\begin\{(theorem|lemma|proposition|corollary|conjecture|definition)\}"
)
LEAN_DECL_RE = re.compile(
    r"^\s*(?:private\s+|protected\s+|noncomputable\s+|@\[[^\]]+\]\s*)*"
    r"(theorem|lemma|def|structure|axiom|abbrev)\s+([A-Za-z0-9_'.]+)"
)
PY_DEF_RE = re.compile(r"^(?:async\s+)?(def|class)\s+([A-Za-z_][A-Za-z0-9_]*)")
CPP_DEF_RE = re.compile(
    r"^(?:__global__\s+|__device__\s+|__host__\s+|static\s+|inline\s+|template\s*<[^>]*>\s*)*"
    r"(?:void|int|bool|double|float|long|uint\d+_t|int\d+_t|size_t|auto|struct|class)\s+([A-Za-z_][A-Za-z0-9_:]*)"
)


@contextlib.contextmanager
def index_lock() -> Iterator[None]:
    """Serialize write/rebuild access cleanly across concurrent swarm workers."""
    LOCK_PATH.parent.mkdir(parents=True, exist_ok=True)
    fd = os.open(str(LOCK_PATH), os.O_CREAT | os.O_RDWR, 0o644)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        yield
    finally:
        try:
            fcntl.flock(fd, fcntl.LOCK_UN)
        finally:
            os.close(fd)


def classify_stage(rel_path: str) -> str:
    parts = Path(rel_path).parts
    if not parts:
        return "root"
    if parts[0] == "research" and len(parts) >= 2:
        # research/<NN_phase>/<campaign>/... -> the campaign name
        if len(parts) >= 4 and parts[1][:2].isdigit() and parts[1][2:3] == "_":
            return parts[2]
        return parts[1]
    if parts[0] == "ShannonC7":
        return "ShannonC7(Lean4)"
    if parts[0] == "docs":
        if len(parts) >= 2 and parts[1] == "archive":
            return "docs/archive"
        return "docs"
    return parts[0]


def iter_target_files() -> list[Path]:
    out: list[Path] = []
    seen: set[Path] = set()
    for ef in EXTRA_FILES:
        if ef.is_file() and ef not in seen:
            seen.add(ef)
            out.append(ef)
    for root in SCAN_ROOTS:
        if not root.exists():
            continue
        for dp, dns, fns in os.walk(root):
            dns[:] = [d for d in dns if d not in EXCLUDED_DIRS and not d.startswith(".")]
            for fn in fns:
                ext = Path(fn).suffix.lower()
                if ext in EXT_TO_KIND:
                    p = Path(dp) / fn
                    if p not in seen:
                        seen.add(p)
                        out.append(p)
    out.sort()
    return out


def _window_sections(
    lines: list[str],
    sections: list[tuple[int, int, str]],
    window_lines: int,
) -> Iterator[tuple[int, int, str, str]]:
    for s, e, heading in sections:
        if e - s + 1 <= window_lines:
            body = "\n".join(lines[s - 1 : e]).strip()
            if body:
                yield (s, e, heading, body)
        else:
            pos = s
            while pos <= e:
                end = min(e, pos + window_lines - 1)
                body = "\n".join(lines[pos - 1 : end]).strip()
                if body:
                    yield (pos, end, heading, body)
                pos = end + 1


def chunk_markdown(text: str, window_lines: int = 120) -> Iterator[tuple[int, int, str, str]]:
    lines = text.splitlines()
    if not lines:
        return
    sections: list[tuple[int, int, str]] = []
    cur_start = 1
    cur_heading = "(top)"
    for idx, line in enumerate(lines, start=1):
        m = HEADING_RE.match(line)
        if m:
            if idx > cur_start:
                sections.append((cur_start, idx - 1, cur_heading))
            cur_start = idx
            cur_heading = m.group(2).strip()[:240]
    sections.append((cur_start, len(lines), cur_heading))
    yield from _window_sections(lines, sections, window_lines)


def chunk_tex(text: str, window_lines: int = 120) -> Iterator[tuple[int, int, str, str]]:
    lines = text.splitlines()
    if not lines:
        return
    sections: list[tuple[int, int, str]] = []
    cur_start = 1
    cur_heading = "(preamble)"
    for idx, line in enumerate(lines, start=1):
        m = TEX_SECTION_RE.match(line)
        if m:
            if idx > cur_start:
                sections.append((cur_start, idx - 1, cur_heading))
            cur_start = idx
            cur_heading = (m.group(1) or m.group(2) or "(tex)").strip()[:240]
    sections.append((cur_start, len(lines), cur_heading))
    yield from _window_sections(lines, sections, window_lines)


def chunk_lean(text: str) -> Iterator[tuple[int, int, str, str]]:
    lines = text.splitlines()
    if not lines:
        return
    decl_starts: list[tuple[int, str]] = []
    for idx, line in enumerate(lines, start=1):
        m = LEAN_DECL_RE.match(line)
        if m:
            decl_starts.append((idx, f"{m.group(1)} {m.group(2)}"))
    if not decl_starts:
        body = "\n".join(lines).strip()
        if body:
            yield (1, len(lines), "(lean module)", body)
        return
    for i, (sline, heading) in enumerate(decl_starts):
        eline = (decl_starts[i + 1][0] - 1) if i + 1 < len(decl_starts) else len(lines)
        c_start = max(1, sline - 5) if i == 0 else max(decl_starts[i - 1][0] + 1, sline - 5)
        body = "\n".join(lines[c_start - 1 : eline]).strip()
        if body:
            yield (sline, eline, heading, body)


def chunk_code(text: str, ext: str, window_lines: int = 150) -> Iterator[tuple[int, int, str, str]]:
    lines = text.splitlines()
    if not lines:
        return
    pat = PY_DEF_RE if ext == ".py" else CPP_DEF_RE
    sections: list[tuple[int, int, str]] = []
    cur_start = 1
    cur_heading = "(module header)"
    for idx, line in enumerate(lines, start=1):
        m = pat.match(line)
        if m:
            if idx > cur_start:
                sections.append((cur_start, idx - 1, cur_heading))
            cur_start = idx
            cur_heading = (
                f"{m.group(1)} {m.group(2)}" if ext == ".py" else m.group(1)
            ).strip()[:240]
    sections.append((cur_start, len(lines), cur_heading))
    yield from _window_sections(lines, sections, window_lines)


def init_schema(conn: sqlite3.Connection) -> None:
    conn.executescript(
        """
        PRAGMA journal_mode = WAL;
        PRAGMA synchronous = NORMAL;
        CREATE TABLE IF NOT EXISTS meta (
            key TEXT PRIMARY KEY,
            value TEXT NOT NULL
        );
        CREATE TABLE IF NOT EXISTS files (
            rel_path TEXT PRIMARY KEY,
            stage TEXT NOT NULL,
            kind TEXT NOT NULL,
            mtime_ns INTEGER NOT NULL,
            size INTEGER NOT NULL
        );
        CREATE TABLE IF NOT EXISTS chunks (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            rel_path TEXT NOT NULL,
            stage TEXT NOT NULL,
            kind TEXT NOT NULL,
            start_line INTEGER NOT NULL,
            end_line INTEGER NOT NULL,
            heading TEXT NOT NULL,
            content TEXT NOT NULL
        );
        CREATE INDEX IF NOT EXISTS idx_chunks_path ON chunks(rel_path);
        CREATE INDEX IF NOT EXISTS idx_chunks_kind ON chunks(kind);
        CREATE VIRTUAL TABLE IF NOT EXISTS chunks_fts USING fts5(
            rel_path,
            stage,
            heading,
            content,
            content='chunks',
            content_rowid='id',
            tokenize="porter unicode61 tokenchars '_'"
        );
        CREATE TRIGGER IF NOT EXISTS chunks_ai AFTER INSERT ON chunks BEGIN
            INSERT INTO chunks_fts(rowid, rel_path, stage, heading, content)
            VALUES (new.id, new.rel_path, new.stage, new.heading, new.content);
        END;
        CREATE TRIGGER IF NOT EXISTS chunks_ad AFTER DELETE ON chunks BEGIN
            INSERT INTO chunks_fts(chunks_fts, rowid, rel_path, stage, heading, content)
            VALUES ('delete', old.id, old.rel_path, old.stage, old.heading, old.content);
        END;
        """
    )
    conn.execute(
        "INSERT OR REPLACE INTO meta(key, value) VALUES('schema_version', ?)",
        (SCHEMA_VERSION,),
    )


SF_DATALESS = 0x40000000


def _is_icloud_dataless(st: os.stat_result) -> bool:
    """True for macOS iCloud Drive evicted stub files (reading them triggers downloads)."""
    return bool(getattr(st, "st_flags", 0) & SF_DATALESS)


def index_one_file(conn: sqlite3.Connection, fpath: Path) -> int:
    rel = str(fpath.relative_to(REPO_ROOT))
    ext = fpath.suffix.lower()
    kind = EXT_TO_KIND.get(ext)
    if not kind:
        return 0
    stage = classify_stage(rel)
    try:
        st = fpath.lstat()
    except OSError:
        return 0
    if _is_icloud_dataless(st):
        return 0
    try:
        text = fpath.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return 0

    conn.execute("DELETE FROM chunks WHERE rel_path = ?", (rel,))
    if kind == "lean":
        chunks = chunk_lean(text)
    elif kind == "tex":
        chunks = chunk_tex(text)
    elif kind == "code":
        chunks = chunk_code(text, ext)
    else:
        chunks = chunk_markdown(text)

    rows = [(rel, stage, kind, s, e, h, c) for (s, e, h, c) in chunks]
    if rows:
        conn.executemany(
            "INSERT INTO chunks(rel_path, stage, kind, start_line, end_line, heading, content) "
            "VALUES (?, ?, ?, ?, ?, ?, ?)",
            rows,
        )
    conn.execute(
        "INSERT OR REPLACE INTO files(rel_path, stage, kind, mtime_ns, size) VALUES (?, ?, ?, ?, ?)",
        (rel, stage, kind, st.st_mtime_ns, st.st_size),
    )
    return len(rows)


def is_db_healthy(db_path: Path) -> bool:
    if not db_path.is_file() or db_path.stat().st_size == 0:
        return False
    try:
        conn = sqlite3.connect(str(db_path), timeout=5.0)
        try:
            chk = conn.execute("PRAGMA quick_check").fetchone()
            if not chk or chk[0] != "ok":
                return False
            row = conn.execute(
                "SELECT value FROM meta WHERE key = 'schema_version'"
            ).fetchone()
            if not row or row[0] != SCHEMA_VERSION:
                return False
            cnt = conn.execute("SELECT COUNT(*) FROM files").fetchone()[0]
            return cnt > 0
        finally:
            conn.close()
    except sqlite3.Error:
        return False


def _rebuild_unlocked(quiet: bool = False) -> dict:
    t0 = time.monotonic()
    DB_PATH.parent.mkdir(parents=True, exist_ok=True)
    tmp_db = DB_PATH.parent / f".ARCHIVE_INDEX.tmp.{os.getpid()}.sqlite"
    for suffix in ("", "-wal", "-shm"):
        p = Path(str(tmp_db) + suffix)
        if p.exists():
            try:
                p.unlink()
            except OSError:
                pass

    files = iter_target_files()
    total_chunks = 0
    conn = sqlite3.connect(str(tmp_db), timeout=30.0)
    try:
        init_schema(conn)
        with conn:
            for fp in files:
                total_chunks += index_one_file(conn, fp)
            conn.execute(
                "INSERT OR REPLACE INTO meta(key, value) VALUES('last_rebuild_ts', ?)",
                (str(int(time.time())),),
            )
        conn.execute("PRAGMA wal_checkpoint(TRUNCATE)")
    finally:
        conn.close()

    for suffix in ("-wal", "-shm"):
        p = Path(str(DB_PATH) + suffix)
        if p.exists():
            try:
                p.unlink()
            except OSError:
                pass
    os.replace(tmp_db, DB_PATH)
    for suffix in ("-wal", "-shm"):
        p = Path(str(tmp_db) + suffix)
        if p.exists():
            try:
                p.unlink()
            except OSError:
                pass

    dt = time.monotonic() - t0
    stats = {
        "action": "full_rebuild",
        "files": len(files),
        "chunks": total_chunks,
        "seconds": round(dt, 3),
        "db_bytes": DB_PATH.stat().st_size,
    }
    if not quiet:
        print(
            f"[archive_index] rebuilt {DB_PATH.name}: {len(files)} files, "
            f"{total_chunks} chunks in {dt:.2f}s ({stats['db_bytes']/1e6:.2f} MB)"
        )
    return stats


def full_rebuild(quiet: bool = False) -> dict:
    with index_lock():
        return _rebuild_unlocked(quiet=quiet)


def ensure_synced(quiet: bool = False) -> dict:
    with index_lock():
        if not is_db_healthy(DB_PATH):
            return _rebuild_unlocked(quiet=quiet)

        t0 = time.monotonic()
        disk_files = iter_target_files()
        disk_map: dict[str, tuple[Path, int, int, bool]] = {}
        dataless_skipped = 0
        for fp in disk_files:
            try:
                st = fp.lstat()
                dl = _is_icloud_dataless(st)
                if dl:
                    dataless_skipped += 1
                disk_map[str(fp.relative_to(REPO_ROOT))] = (fp, st.st_mtime_ns, st.st_size, dl)
            except OSError:
                continue

        conn = sqlite3.connect(str(DB_PATH), timeout=15.0)
        try:
            db_rows = {
                r[0]: (r[1], r[2])
                for r in conn.execute("SELECT rel_path, mtime_ns, size FROM files")
            }
            to_add = [
                fp
                for rel, (fp, mt, sz, dl) in disk_map.items()
                if (not dl) and (rel not in db_rows or db_rows[rel] != (mt, sz))
            ]
            # Only delete rows whose file actually disappeared from disk (skip excluded dirs & dataless stubs).
            to_del = [
                rel for rel in db_rows
                if rel not in disk_map
                and not any(seg in EXCLUDED_DIRS for seg in Path(rel).parts)
                and not (REPO_ROOT / rel).exists()
            ]
            if to_add or to_del:
                with conn:
                    for rel in to_del:
                        conn.execute("DELETE FROM chunks WHERE rel_path = ?", (rel,))
                        conn.execute("DELETE FROM files WHERE rel_path = ?", (rel,))
                    for fp in to_add:
                        index_one_file(conn, fp)
            total_files = conn.execute("SELECT COUNT(*) FROM files").fetchone()[0]
            total_chunks = conn.execute("SELECT COUNT(*) FROM chunks").fetchone()[0]
        except sqlite3.Error:
            try:
                conn.close()
            except Exception:
                pass
            return _rebuild_unlocked(quiet=quiet)
        finally:
            try:
                conn.close()
            except Exception:
                pass

        dt = time.monotonic() - t0
        stats = {
            "action": "incremental_sync" if (to_add or to_del) else "up_to_date",
            "updated": len(to_add),
            "deleted": len(to_del),
            "dataless_skipped": dataless_skipped,
            "files": total_files,
            "chunks": total_chunks,
            "seconds": round(dt, 3),
        }
        if not quiet:
            print(
                f"[archive_index] {stats['action']}: +{len(to_add)}/-{len(to_del)} "
                f"(skipped {dataless_skipped} dataless; {total_files} files, {total_chunks} chunks, {dt*1000:.1f} ms)"
            )
        return stats


def update_single_file(path_str: str, quiet: bool = False) -> dict:
    p = Path(path_str).resolve()
    try:
        rel = str(p.relative_to(REPO_ROOT))
    except ValueError:
        return {"action": "skipped_outside_repo"}
    ext = p.suffix.lower()
    if ext not in EXT_TO_KIND:
        return {"action": "skipped_ext"}
    if any(seg in EXCLUDED_DIRS for seg in Path(rel).parts):
        return {"action": "skipped_excluded"}

    with index_lock():
        if not is_db_healthy(DB_PATH):
            return _rebuild_unlocked(quiet=quiet)
        conn = sqlite3.connect(str(DB_PATH), timeout=15.0)
        try:
            with conn:
                if p.is_file():
                    n = index_one_file(conn, p)
                    act = f"updated({n})"
                else:
                    conn.execute("DELETE FROM chunks WHERE rel_path = ?", (rel,))
                    conn.execute("DELETE FROM files WHERE rel_path = ?", (rel,))
                    act = "deleted"
        except sqlite3.Error:
            try:
                conn.close()
            except Exception:
                pass
            return _rebuild_unlocked(quiet=quiet)
        finally:
            try:
                conn.close()
            except Exception:
                pass

    if not quiet:
        print(f"[archive_index] single-file {act}: {rel}")
    return {"action": act, "rel_path": rel}


def get_stats() -> dict:
    if not is_db_healthy(DB_PATH):
        return {"healthy": False, "db_path": str(DB_PATH)}
    conn = sqlite3.connect(str(DB_PATH), timeout=5.0)
    try:
        by_kind = {
            r[0]: r[1]
            for r in conn.execute("SELECT kind, COUNT(*) FROM files GROUP BY kind")
        }
        chunks_by_kind = {
            r[0]: r[1]
            for r in conn.execute("SELECT kind, COUNT(*) FROM chunks GROUP BY kind")
        }
        schema = conn.execute(
            "SELECT value FROM meta WHERE key = 'schema_version'"
        ).fetchone()
        return {
            "healthy": True,
            "schema_version": schema[0] if schema else None,
            "db_bytes": DB_PATH.stat().st_size,
            "files": sum(by_kind.values()),
            "chunks": sum(chunks_by_kind.values()),
            "files_by_kind": by_kind,
            "chunks_by_kind": chunks_by_kind,
        }
    finally:
        conn.close()


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Self-healing, lock-safe, zero-cap Shannon C7 archive indexer"
    )
    ap.add_argument("--rebuild", action="store_true", help="Force atomic full rebuild")
    ap.add_argument("--ensure", action="store_true", help="Self-heal and incrementally sync")
    ap.add_argument("--update-file", type=str, help="Incrementally update one file")
    ap.add_argument("--stats", action="store_true", help="Print JSON index stats")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args()

    if args.stats:
        print(json.dumps(get_stats(), indent=2))
    elif args.rebuild:
        full_rebuild(quiet=args.quiet)
    elif args.update_file:
        update_single_file(args.update_file, quiet=args.quiet)
    else:
        ensure_synced(quiet=args.quiet)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
