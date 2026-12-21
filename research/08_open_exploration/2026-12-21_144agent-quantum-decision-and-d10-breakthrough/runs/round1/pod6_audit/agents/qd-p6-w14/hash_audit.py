#!/usr/bin/env python3
"""hash_audit.py -- read-only content-hash baseline/compare audit (Pod 6, qd-p6-w14).

Three subcommands:

  baseline --out baseline.json [--summary-out summary.json]
      Enumerate the protected/read-only targets, sha256 every regular file's
      bytes, record symlinks/non-regular entries, and write a deterministic
      content manifest plus a snapshot-stability report.  Nothing outside the
      explicit --out/--summary-out paths is written.

  compare --baseline baseline.json [--json-out report.json] [--strict-metadata]
      Re-hash the targets recorded in the baseline and classify every path as
      added / removed / modified (content sha256 or type changed) /
      type_changed / metadata_only (content identical, stat changed).
      Exit codes: 0 clean, 1 differences, 2 errors / bad baseline.

  selftest
      Deterministic fixture test of hashing, digests, stability detection and
      all compare classifications.  Uses a temporary directory under this
      script's own directory and removes it afterwards.

The only filesystem reads are os.scandir/lstat/readlink and read-only
os.open(O_RDONLY|O_NOFOLLOW) of target files.  No target is ever opened for
writing.  The script itself leaves no bytecode (run with python -B and
PYTHONDONTWRITEBYTECODE=1).
"""

from __future__ import annotations

import argparse
import concurrent.futures
import datetime as _dt
import hashlib
import json
import os
import platform
import stat
import subprocess
import sys
import tempfile
import time
from pathlib import Path

SCHEMA = "pod6-protected-content-hash-baseline/v1"
COMPARE_SCHEMA = "pod6-protected-content-hash-compare/v1"
SUMMARY_SCHEMA = "pod6-protected-content-hash-summary/v1"
AGENT = "qd-p6-w14"
CAMPAIGN_REL = (
    "research/08_open_exploration/"
    "2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
)
HASH_CHUNK = 1 << 20
DEFAULT_JOBS = 8
STAT_FIELDS = ["path", "mtime_ns", "ctime_ns", "ino", "mode", "nlink", "dev"]

# The seven protected / read-only targets named in the qd-p6-w14 assignment.
DEFAULT_TARGETS = (
    "ShannonC7",
    "papers",
    "RESULTS.md",
    "research/02_discovery_stages",
    "research/05_exact_theta_stages",
    "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament",
    "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough",
)

DIGEST_DESCRIPTION = (
    "SHA-256 over newline-terminated canonical JSON lines (ensure_ascii, "
    "separators ',',':') sorted by UTF-8 path bytes. regular: "
    "['regular',path,size,sha256]; symlink: ['symlink',path,len(target_bytes),"
    "sha256(target_bytes)]; other: ['other',path,null,null]. The per-target "
    "digest is the same construction restricted to entries under that target."
)


# --------------------------------------------------------------------------
# small helpers
# --------------------------------------------------------------------------


def utc_now() -> str:
    return _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%S.%fZ")


def _path_key(path: str) -> bytes:
    return path.encode("utf-8", "surrogateescape")


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def find_default_root() -> Path:
    """Walk upward from this script to the repository root."""
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (
            (parent / "ShannonC7").is_dir()
            and (parent / "RESULTS.md").is_file()
            and (parent / "research").is_dir()
        ):
            return parent
    raise SystemExit(
        "could not auto-detect repository root (need ShannonC7/, RESULTS.md, "
        "research/); pass --root explicitly"
    )


def normalise_targets(targets) -> list[str]:
    out: list[str] = []
    for raw in targets:
        t = str(raw).strip()
        if t.startswith("./"):
            t = t[2:]
        t = t.rstrip("/")
        if not t or t in (".", ".."):
            raise ValueError(f"invalid target path: {raw!r}")
        if t.startswith("/") or ".." in t.split("/"):
            raise ValueError(f"target must be a normalized relative path: {raw!r}")
        if t not in out:
            out.append(t)
    for i, a in enumerate(out):
        for b in out[i + 1:]:
            if a == b or a.startswith(b + "/") or b.startswith(a + "/"):
                raise ValueError(f"overlapping targets: {a!r} and {b!r}")
    return out


def target_of(path: str, targets) -> str | None:
    for t in targets:
        if path == t or path.startswith(t + "/"):
            return t
    return None


# --------------------------------------------------------------------------
# enumeration (lstat only, never follows symlinks)
# --------------------------------------------------------------------------


def _record_from_stat(rel: str, st: os.stat_result, stype: str, target=None) -> dict:
    rec = {
        "p": rel,
        "t": stype,
        "size": int(st.st_size),
        "mtime_ns": int(st.st_mtime_ns),
        "ctime_ns": int(st.st_ctime_ns),
        "ino": int(st.st_ino),
        "mode": int(st.st_mode),
        "nlink": int(st.st_nlink),
        "dev": int(st.st_dev),
    }
    if target is not None:
        rec["target"] = target
    return rec


def _sig(rec: dict) -> tuple:
    return (
        rec["t"],
        rec.get("size"),
        rec.get("mtime_ns"),
        rec.get("ctime_ns"),
        rec.get("ino"),
        rec.get("mode"),
        rec.get("nlink"),
        rec.get("dev"),
        rec.get("target"),
    )


def _scan_targets(root: Path, targets: list[str]):
    """Return (meta dict rel->record, kinds dict target->kind, dirs visited, errors)."""
    metas: dict[str, dict] = {}
    kinds: dict[str, str] = {}
    errors: list[dict] = []
    dirs_visited = 0

    def scan_dir(full_dir: str, rel_dir: str):
        nonlocal dirs_visited
        stack = [(full_dir, rel_dir)]
        while stack:
            fdir, rdir = stack.pop()
            try:
                with os.scandir(fdir) as it:
                    kids = list(it)
            except OSError as exc:
                errors.append(
                    {"path": rdir, "op": "scandir", "error": f"{type(exc).__name__}: {exc}"}
                )
                continue
            kids.sort(key=lambda de: os.fsencode(de.name))
            for de in kids:
                child_rel = de.name if not rdir else rdir + "/" + de.name
                try:
                    st = de.stat(follow_symlinks=False)
                except OSError as exc:
                    errors.append(
                        {
                            "path": child_rel,
                            "op": "lstat",
                            "error": f"{type(exc).__name__}: {exc}",
                        }
                    )
                    continue
                mode = st.st_mode
                if stat.S_ISDIR(mode):
                    dirs_visited += 1
                    stack.append((de.path, child_rel))
                elif stat.S_ISREG(mode):
                    metas[child_rel] = _record_from_stat(child_rel, st, "regular")
                elif stat.S_ISLNK(mode):
                    try:
                        link_target = os.readlink(de.path)
                    except OSError as exc:
                        errors.append(
                            {
                                "path": child_rel,
                                "op": "readlink",
                                "error": f"{type(exc).__name__}: {exc}",
                            }
                        )
                        continue
                    metas[child_rel] = _record_from_stat(
                        child_rel, st, "symlink", target=link_target
                    )
                else:
                    metas[child_rel] = _record_from_stat(child_rel, st, "other")

    for t in targets:
        full = root / t
        try:
            st = os.lstat(full)
        except OSError as exc:
            kinds[t] = "missing"
            errors.append(
                {"path": t, "op": "lstat_target", "error": f"{type(exc).__name__}: {exc}"}
            )
            continue
        if stat.S_ISDIR(st.st_mode):
            kinds[t] = "directory"
            dirs_visited += 1
            scan_dir(str(full), t)
        elif stat.S_ISREG(st.st_mode):
            kinds[t] = "file"
            metas[t] = _record_from_stat(t, st, "regular")
        elif stat.S_ISLNK(st.st_mode):
            kinds[t] = "symlink"
            try:
                link_target = os.readlink(full)
            except OSError as exc:
                errors.append(
                    {"path": t, "op": "readlink", "error": f"{type(exc).__name__}: {exc}"}
                )
                continue
            metas[t] = _record_from_stat(t, st, "symlink", target=link_target)
        else:
            kinds[t] = "other"
            metas[t] = _record_from_stat(t, st, "other")
    return metas, kinds, dirs_visited, errors


# --------------------------------------------------------------------------
# hashing (read-only, O_NOFOLLOW, fstat before/after)
# --------------------------------------------------------------------------


def _hash_regular(fullpath: str, rel: str) -> dict:
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
    try:
        fd = os.open(fullpath, flags)
    except FileNotFoundError as exc:
        return {"p": rel, "ok": False, "missing": True, "error": f"FileNotFoundError: {exc}"}
    except OSError as exc:
        return {"p": rel, "ok": False, "missing": False, "error": f"{type(exc).__name__}: {exc}"}
    try:
        try:
            st0 = os.fstat(fd)
            if not stat.S_ISREG(st0.st_mode):
                return {"p": rel, "ok": False, "error": "not a regular file at open time"}
            h = hashlib.sha256()
            total = 0
            while True:
                chunk = os.read(fd, HASH_CHUNK)
                if not chunk:
                    break
                h.update(chunk)
                total += len(chunk)
            st1 = os.fstat(fd)
        except OSError as exc:
            return {"p": rel, "ok": False, "missing": False, "error": f"{type(exc).__name__}: {exc}"}
    finally:
        os.close(fd)
    stable_read = (
        st0.st_ino == st1.st_ino
        and st0.st_dev == st1.st_dev
        and st0.st_size == st1.st_size == total
        and st0.st_mtime_ns == st1.st_mtime_ns
        and st0.st_ctime_ns == st1.st_ctime_ns
    )
    return {
        "p": rel,
        "ok": True,
        "sha256": h.hexdigest(),
        "size": total,
        "stable_read": bool(stable_read),
        "stat": {
            "mtime_ns": int(st0.st_mtime_ns),
            "ctime_ns": int(st0.st_ctime_ns),
            "ino": int(st0.st_ino),
            "mode": int(st0.st_mode),
            "nlink": int(st0.st_nlink),
            "dev": int(st0.st_dev),
        },
    }


def _hash_many(root: Path, rels, jobs: int) -> dict:
    out: dict[str, dict] = {}
    ordered = sorted(set(rels), key=_path_key)
    if jobs <= 1 or len(ordered) <= 1:
        for rel in ordered:
            out[rel] = _hash_regular(str(root / rel), rel)
        return out
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as ex:
        futs = {ex.submit(_hash_regular, str(root / rel), rel): rel for rel in ordered}
        for fut in concurrent.futures.as_completed(futs):
            rel = futs[fut]
            try:
                out[rel] = fut.result()
            except Exception as exc:  # defensive: a worker bug must be visible
                out[rel] = {
                    "p": rel,
                    "ok": False,
                    "missing": False,
                    "error": f"worker-exception: {type(exc).__name__}: {exc}",
                }
    return out


# --------------------------------------------------------------------------
# deterministic manifests
# --------------------------------------------------------------------------


def _canonical_entry_line(entry: dict) -> str:
    typ = entry["type"]
    if typ == "regular":
        payload = ["regular", entry["path"], entry["size"], entry["sha256"]]
    elif typ == "symlink":
        tb = os.fsencode(entry.get("target") or "")
        payload = ["symlink", entry["path"], len(tb), _sha256_bytes(tb)]
    else:
        payload = ["other", entry["path"], None, None]
    return json.dumps(payload, ensure_ascii=True, separators=(",", ":"))


def entries_digest(entries) -> str:
    h = hashlib.sha256()
    for entry in sorted(entries, key=lambda e: _path_key(e["path"])):
        h.update(_canonical_entry_line(entry).encode("ascii"))
        h.update(b"\n")
    return h.hexdigest()


def stat_digest(rows) -> str:
    h = hashlib.sha256()
    for row in sorted(rows, key=lambda r: _path_key(r[0])):
        h.update(
            json.dumps(row, ensure_ascii=True, separators=(",", ":")).encode("ascii")
        )
        h.update(b"\n")
    return h.hexdigest()


def _event_counts(events, key="kind") -> dict:
    counts: dict[str, int] = {}
    for ev in events:
        k = ev.get(key, "?")
        counts[k] = counts.get(k, 0) + 1
    return dict(sorted(counts.items()))


# --------------------------------------------------------------------------
# snapshot
# --------------------------------------------------------------------------


def take_snapshot(root, targets, jobs: int = DEFAULT_JOBS, command=None) -> dict:
    """Two-pass content snapshot with explicit in-snapshot instability events."""
    root = Path(root)
    targets = normalise_targets(targets)
    created = utc_now()
    t_wall = time.perf_counter()
    perf: dict[str, float] = {}
    errors: list[dict] = []
    events: list[dict] = []

    # ---- pass 1: enumerate + hash
    t = time.perf_counter()
    m1, kinds, dirs1, e1 = _scan_targets(root, targets)
    perf["scan1"] = time.perf_counter() - t
    errors.extend(e1)

    rels1 = sorted((p for p, r in m1.items() if r["t"] == "regular"), key=_path_key)
    t = time.perf_counter()
    h1 = _hash_many(root, rels1, jobs)
    perf["hash1"] = time.perf_counter() - t

    h1_ok: dict[str, dict] = {}
    read_unstable: list[str] = []
    for rel in rels1:
        r = h1.get(rel)
        if r is None:
            errors.append({"path": rel, "op": "hash1", "error": "no hash result"})
            continue
        if not r.get("ok"):
            if r.get("missing"):
                events.append(
                    {
                        "stage": "hash1",
                        "kind": "vanished_during_read",
                        "path": rel,
                        "target": target_of(rel, targets),
                    }
                )
            else:
                errors.append({"path": rel, "op": "hash1", "error": r.get("error", "")})
            continue
        h1_ok[rel] = r
        if not r["stable_read"]:
            read_unstable.append(rel)

    # ---- pass 2: verify enumeration; decide what must be re-hashed
    t = time.perf_counter()
    m2, kinds2, dirs2, e2 = _scan_targets(root, targets)
    perf["scan2"] = time.perf_counter() - t
    errors.extend(e2)
    for tgt in targets:
        if kinds2.get(tgt, "missing") == "missing" and kinds.get(tgt) != "missing":
            events.append(
                {"stage": "scan1->scan2", "kind": "removed", "path": tgt, "target": tgt}
            )

    keys1 = set(m1)
    keys2 = set(m2)
    vanished12 = sorted(keys1 - keys2, key=_path_key)
    appeared12 = sorted(keys2 - keys1, key=_path_key)
    meta_changed12 = sorted(
        (p for p in (keys1 & keys2) if _sig(m1[p]) != _sig(m2[p])), key=_path_key
    )

    need_rehash: set[str] = set(read_unstable)
    for p in appeared12:
        if m2[p]["t"] == "regular":
            need_rehash.add(p)
    for p in meta_changed12:
        if m2[p]["t"] == "regular":
            need_rehash.add(p)
    # a read-time stat that already differs from the pass-1 lstat is also suspect
    for rel, r in h1_ok.items():
        if rel not in m2 or m2[rel]["t"] != "regular":
            continue
        st = r["stat"]
        m1r = m1[rel]
        if (
            st["ino"],
            st["dev"],
            st["mtime_ns"],
            st["ctime_ns"],
        ) != (m1r["ino"], m1r["dev"], m1r["mtime_ns"], m1r["ctime_ns"]):
            need_rehash.add(rel)
    need_rehash = sorted(
        (p for p in need_rehash if p in m2 and m2[p]["t"] == "regular"), key=_path_key
    )
    t = time.perf_counter()
    h2 = _hash_many(root, need_rehash, jobs) if need_rehash else {}
    perf["rehash"] = time.perf_counter() - t

    h_final: dict[str, dict] = dict(h1_ok)
    for rel in need_rehash:
        r = h2.get(rel)
        if r is None:
            errors.append({"path": rel, "op": "rehash", "error": "no hash result"})
            continue
        if not r.get("ok"):
            if r.get("missing"):
                events.append(
                    {
                        "stage": "rehash",
                        "kind": "vanished_during_rehash",
                        "path": rel,
                        "target": target_of(rel, targets),
                    }
                )
            else:
                errors.append({"path": rel, "op": "rehash", "error": r.get("error", "")})
            continue
        h_final[rel] = r
        if not r["stable_read"]:
            read_unstable.append(rel)

    # ---- explicit events for observed in-snapshot changes
    for p in vanished12:
        ev = {
            "stage": "scan1->scan2",
            "kind": "removed",
            "path": p,
            "target": target_of(p, targets),
            "old_type": m1[p]["t"],
        }
        r = h1_ok.get(p)
        if r is not None:
            ev["old_sha256"] = r["sha256"]
            ev["old_size"] = r["size"]
        events.append(ev)
    for p in appeared12:
        ev = {
            "stage": "scan1->scan2",
            "kind": "added",
            "path": p,
            "target": target_of(p, targets),
            "new_type": m2[p]["t"],
        }
        r = h2.get(p) if m2[p]["t"] == "regular" else None
        if r is not None and r.get("ok"):
            ev["new_sha256"] = r["sha256"]
            ev["new_size"] = r["size"]
        events.append(ev)
    for p in meta_changed12:
        r1 = h1_ok.get(p)
        r2 = h_final.get(p)
        ev = {
            "stage": "scan1->scan2",
            "kind": "modified",
            "path": p,
            "target": target_of(p, targets),
            "old_type": m1[p]["t"],
            "new_type": m2[p]["t"],
            "old_mtime_ns": m1[p]["mtime_ns"],
            "new_mtime_ns": m2[p]["mtime_ns"],
        }
        if r1 is not None:
            ev["old_sha256"] = r1["sha256"]
            ev["old_size"] = r1["size"]
        if r2 is not None:
            ev["new_sha256"] = r2["sha256"]
            ev["new_size"] = r2["size"]
        if r1 is not None and r2 is not None and m1[p]["t"] == m2[p]["t"] == "regular":
            ev["content_changed"] = r1["sha256"] != r2["sha256"]
            ev["content_same"] = r1["sha256"] == r2["sha256"]
        events.append(ev)
    for rel in sorted(set(read_unstable), key=_path_key):
        r1 = h1.get(rel)
        r2 = h_final.get(rel)
        ev = {
            "stage": "read",
            "kind": "read_instability",
            "path": rel,
            "target": target_of(rel, targets),
        }
        if r1 is not None and r1.get("ok"):
            ev["first_sha256"] = r1["sha256"]
            ev["first_size"] = r1["size"]
        if r2 is not None and r2.get("ok"):
            ev["retry_sha256"] = r2["sha256"]
            ev["retry_size"] = r2["size"]
        events.append(ev)

    # ---- pass 3: verification after the re-hash; report residual drift only
    post_drift: list[dict] = []
    t = time.perf_counter()
    m3, kinds3, dirs3, e3 = _scan_targets(root, targets)
    perf["scan3"] = time.perf_counter() - t
    errors.extend(e3)
    keys3 = set(m3)
    for p in sorted(keys3 - keys2, key=_path_key):
        post_drift.append(
            {
                "stage": "scan2->scan3",
                "kind": "added",
                "path": p,
                "target": target_of(p, targets),
                "new_type": m3[p]["t"],
            }
        )
    for p in sorted(keys2 - keys3, key=_path_key):
        ev = {
            "stage": "scan2->scan3",
            "kind": "removed",
            "path": p,
            "target": target_of(p, targets),
            "old_type": m2[p]["t"],
        }
        r = h_final.get(p)
        if r is not None:
            ev["old_sha256"] = r["sha256"]
            ev["old_size"] = r["size"]
        post_drift.append(ev)
    for p in sorted(keys2 & keys3, key=_path_key):
        if _sig(m2[p]) != _sig(m3[p]):
            ev = {
                "stage": "scan2->scan3",
                "kind": "modified",
                "path": p,
                "target": target_of(p, targets),
                "old_type": m2[p]["t"],
                "new_type": m3[p]["t"],
                "old_mtime_ns": m2[p]["mtime_ns"],
                "new_mtime_ns": m3[p]["mtime_ns"],
            }
            r = h_final.get(p)
            if r is not None and m2[p]["t"] == "regular":
                ev["old_sha256"] = r["sha256"]
                ev["note"] = "modified after its successful hash; manifest entry is the pre-drift observation"
            post_drift.append(ev)

    # ---- assemble final manifest (state as of pass 2; drift is reported)
    entries: list[dict] = []
    stats: list[list] = []
    unhashed: list[str] = []
    for rel in sorted(m2, key=_path_key):
        rec = m2[rel]
        if rec["t"] == "regular":
            r = h_final.get(rel)
            if r is None or not r.get("ok"):
                unhashed.append(rel)
                continue
            entries.append(
                {
                    "path": rel,
                    "type": "regular",
                    "size": r["size"],
                    "sha256": r["sha256"],
                }
            )
            st = r["stat"]
            stats.append(
                [
                    rel,
                    st["mtime_ns"],
                    st["ctime_ns"],
                    st["ino"],
                    st["mode"],
                    st["nlink"],
                    st["dev"],
                ]
            )
        elif rec["t"] == "symlink":
            entries.append({"path": rel, "type": "symlink", "target": rec.get("target")})
            stats.append(
                [
                    rel,
                    rec["mtime_ns"],
                    rec["ctime_ns"],
                    rec["ino"],
                    rec["mode"],
                    rec["nlink"],
                    rec["dev"],
                ]
            )
        else:
            entries.append({"path": rel, "type": "other"})
            stats.append(
                [
                    rel,
                    rec["mtime_ns"],
                    rec["ctime_ns"],
                    rec["ino"],
                    rec["mode"],
                    rec["nlink"],
                    rec["dev"],
                ]
            )
    entries.sort(key=lambda e: _path_key(e["path"]))
    stats.sort(key=lambda r: _path_key(r[0]))

    regular = [e for e in entries if e["type"] == "regular"]
    syms = [e for e in entries if e["type"] == "symlink"]
    others = [e for e in entries if e["type"] == "other"]
    content_dig = entries_digest(entries)
    stat_dig = stat_digest(stats)

    all_event_paths = {e["path"] for e in events} | {e["path"] for e in post_drift}
    target_summaries: list[dict] = []
    for tgt in targets:
        te = [e for e in entries if target_of(e["path"], [tgt]) is not None]
        treg = [e for e in te if e["type"] == "regular"]
        t_events = sum(
            1 for e in events + post_drift if e.get("target") == tgt
        )
        target_summaries.append(
            {
                "path": tgt,
                "kind": kinds2.get(tgt, "missing"),
                "regular_files": len(treg),
                "total_bytes": sum(e["size"] for e in treg),
                "symlinks": sum(1 for e in te if e["type"] == "symlink"),
                "other_nonregular": sum(1 for e in te if e["type"] == "other"),
                "content_digest_sha256": entries_digest(te),
                "snapshot_events": t_events,
                "stable_during_snapshot": t_events == 0,
            }
        )

    hash_bytes = sum(r["size"] for r in h1_ok.values()) + sum(
        r["size"] for r in h2.values() if r.get("ok")
    )
    hash_seconds = perf.get("hash1", 0.0) + perf.get("rehash", 0.0)
    total_wall = time.perf_counter() - t_wall
    timings = {k: round(v, 6) for k, v in perf.items()}
    timings["total_wall_s"] = round(total_wall, 6)
    timings["hash_throughput_mib_per_s"] = round(
        (hash_bytes / (1024.0 * 1024.0)) / max(hash_seconds, 1e-9), 3
    )
    timings["hash_bytes_total_across_passes"] = hash_bytes

    stable = not events and not post_drift and not read_unstable
    snapshot = {
        "schema": SCHEMA,
        "agent": AGENT,
        "campaign": CAMPAIGN_REL,
        "created_utc": created,
        "finished_utc": utc_now(),
        "root": str(root),
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "command": list(command) if command is not None else list(sys.argv),
        "targets": target_summaries,
        "totals": {
            "entries_total": len(entries),
            "regular_files": len(regular),
            "total_bytes": sum(e["size"] for e in regular),
            "symlinks": len(syms),
            "other_nonregular": len(others),
            "directories_visited": dirs2,
            "unhashed_regular_files": len(unhashed),
        },
        "content_digest_sha256": content_dig,
        "stat_digest_sha256": stat_dig,
        "digest_algorithm": DIGEST_DESCRIPTION,
        "snapshot_stability": {
            "stable": bool(stable),
            "changed_paths": sorted(all_event_paths, key=_path_key),
            "events": events,
            "post_snapshot_drift": post_drift,
            "event_counts": _event_counts(events),
            "post_snapshot_drift_counts": _event_counts(post_drift),
            "read_instability_count": len(set(read_unstable)),
        },
        "errors": errors,
        "unhashed": unhashed,
        "timings_s": timings,
        "stat_snapshot_fields": STAT_FIELDS,
        "entries": entries,
        "stat_snapshot": stats,
    }
    return snapshot


def summary_of(snapshot: dict) -> dict:
    """Baseline snapshot without the large per-file arrays."""
    drop = {"entries", "stat_snapshot"}
    out = {k: v for k, v in snapshot.items() if k not in drop}
    out["schema"] = SUMMARY_SCHEMA
    out["manifest_schema"] = SCHEMA
    return out


# --------------------------------------------------------------------------
# comparison
# --------------------------------------------------------------------------


def validate_baseline(base: dict) -> list[str]:
    problems: list[str] = []
    if not isinstance(base, dict):
        return ["baseline is not a JSON object"]
    if base.get("schema") != SCHEMA:
        problems.append(f"unexpected schema: {base.get('schema')!r}")
    for key in ("entries", "targets", "content_digest_sha256"):
        if key not in base:
            problems.append(f"missing baseline key: {key}")
    if problems:
        return problems
    try:
        recomputed = entries_digest(base["entries"])
    except Exception as exc:  # malformed entry
        return [f"entries malformed: {type(exc).__name__}: {exc}"]
    if recomputed != base["content_digest_sha256"]:
        problems.append(
            "baseline content digest mismatch: recomputed "
            f"{recomputed} != stored {base['content_digest_sha256']}"
        )
    if "stat_snapshot" in base and "stat_digest_sha256" in base:
        try:
            rs = stat_digest(base["stat_snapshot"])
        except Exception as exc:
            problems.append(f"stat_snapshot malformed: {type(exc).__name__}: {exc}")
        else:
            if rs != base["stat_digest_sha256"]:
                problems.append(
                    "baseline stat digest mismatch: recomputed "
                    f"{rs} != stored {base['stat_digest_sha256']}"
                )
    paths = [e.get("path") for e in base["entries"]]
    if paths != sorted(paths, key=_path_key):
        problems.append("baseline entries are not sorted by path")
    if len(set(paths)) != len(paths):
        problems.append("baseline entries contain duplicate paths")
    return problems


def diff_snapshots(base: dict, cur: dict) -> dict:
    """Content-hash diff of baseline snapshot `base` vs current snapshot `cur`."""
    targets = [t["path"] for t in base["targets"]]
    bmap = {e["path"]: e for e in base["entries"]}
    cmap = {e["path"]: e for e in cur["entries"]}
    bstat = {row[0]: row[1:] for row in base.get("stat_snapshot", [])}
    cstat = {row[0]: row[1:] for row in cur.get("stat_snapshot", [])}
    stat_names = STAT_FIELDS[1:]

    added: list[dict] = []
    removed: list[dict] = []
    modified: list[dict] = []
    type_changed: list[dict] = []
    metadata_only: list[dict] = []

    for p in sorted(set(cmap) - set(bmap), key=_path_key):
        e = cmap[p]
        item = {"path": p, "target": target_of(p, targets), "type": e["type"]}
        if e["type"] == "regular":
            item["size"] = e["size"]
            item["sha256"] = e["sha256"]
        elif e["type"] == "symlink":
            item["link_target"] = e.get("target")
        added.append(item)

    for p in sorted(set(bmap) - set(cmap), key=_path_key):
        e = bmap[p]
        item = {"path": p, "target": target_of(p, targets), "type": e["type"]}
        if e["type"] == "regular":
            item["size"] = e["size"]
            item["sha256"] = e["sha256"]
        elif e["type"] == "symlink":
            item["link_target"] = e.get("target")
        removed.append(item)

    metadata_candidates: list[str] = []
    for p in sorted(set(bmap) & set(cmap), key=_path_key):
        be = bmap[p]
        ce = cmap[p]
        if be["type"] != ce["type"]:
            type_changed.append(
                {
                    "path": p,
                    "target": target_of(p, targets),
                    "baseline_type": be["type"],
                    "current_type": ce["type"],
                }
            )
            continue
        if be["type"] == "regular":
            if be["sha256"] != ce["sha256"] or be["size"] != ce["size"]:
                modified.append(
                    {
                        "path": p,
                        "target": target_of(p, targets),
                        "type": "regular",
                        "baseline_sha256": be["sha256"],
                        "current_sha256": ce["sha256"],
                        "baseline_size": be["size"],
                        "current_size": ce["size"],
                    }
                )
                continue
        elif be["type"] == "symlink":
            if be.get("target") != ce.get("target"):
                modified.append(
                    {
                        "path": p,
                        "target": target_of(p, targets),
                        "type": "symlink",
                        "baseline_link_target": be.get("target"),
                        "current_link_target": ce.get("target"),
                    }
                )
                continue
        metadata_candidates.append(p)

    for p in metadata_candidates:
        br = bstat.get(p)
        cr = cstat.get(p)
        if br is None or cr is None:
            continue
        if len(br) != len(cr):
            continue
        fields = [name for name, bv, cv in zip(stat_names, br, cr) if bv != cv]
        if fields:
            item = {
                "path": p,
                "target": target_of(p, targets),
                "fields_changed": fields,
            }
            if "mtime_ns" in fields:
                item["baseline_mtime_ns"] = br[0]
                item["current_mtime_ns"] = cr[0]
            if "ctime_ns" in fields:
                item["baseline_ctime_ns"] = br[1]
                item["current_ctime_ns"] = cr[1]
            metadata_only.append(item)

    # per-target breakdown
    per_target = {
        t: {
            "added": 0,
            "removed": 0,
            "modified": 0,
            "type_changed": 0,
            "metadata_only": 0,
        }
        for t in targets
    }
    per_target["unclaimed"] = {
        "added": 0,
        "removed": 0,
        "modified": 0,
        "type_changed": 0,
        "metadata_only": 0,
    }
    for cat, items in (
        ("added", added),
        ("removed", removed),
        ("modified", modified),
        ("type_changed", type_changed),
        ("metadata_only", metadata_only),
    ):
        for item in items:
            key = item["target"] if item["target"] in per_target else "unclaimed"
            per_target[key][cat] += 1
    return {
        "added": added,
        "removed": removed,
        "modified": modified,
        "type_changed": type_changed,
        "metadata_only": metadata_only,
        "counts": {
            "baseline_entries": len(bmap),
            "current_entries": len(cmap),
            "added": len(added),
            "removed": len(removed),
            "modified": len(modified),
            "type_changed": len(type_changed),
            "metadata_only": len(metadata_only),
            "unchanged_content": len(set(bmap) & set(cmap))
            - len(modified)
            - len(type_changed),
        },
        "per_target": per_target,
    }


def build_compare_report(
    baseline_path: str,
    base: dict,
    cur: dict,
    strict_metadata: bool,
    max_list: int,
    baseline_problems: list[str],
) -> dict:
    diff = diff_snapshots(base, cur)
    integrity_ok = not baseline_problems
    errors = list(cur.get("errors", []))
    for p in baseline_problems:
        errors.append({"op": "baseline_integrity", "error": p})
    content_clean = not (
        diff["added"] or diff["removed"] or diff["modified"] or diff["type_changed"]
    )
    meta_clean = (not strict_metadata) or (not diff["metadata_only"])
    clean = bool(content_clean and meta_clean and integrity_ok and not cur.get("errors"))
    if not integrity_ok or cur.get("errors"):
        exit_code = 2
    elif not clean:
        exit_code = 1
    else:
        exit_code = 0
    base_stab = base.get("snapshot_stability", {})
    cur_stab = cur.get("snapshot_stability", {})
    report = {
        "schema": COMPARE_SCHEMA,
        "agent": AGENT,
        "campaign": CAMPAIGN_REL,
        "compared_utc": cur.get("finished_utc") or utc_now(),
        "baseline_path": str(baseline_path),
        "baseline_created_utc": base.get("created_utc"),
        "baseline_schema": base.get("schema"),
        "root": str(cur.get("root")),
        "strict_metadata": bool(strict_metadata),
        "max_list_in_text": int(max_list),
        "baseline_integrity_ok": integrity_ok,
        "baseline_integrity_problems": list(baseline_problems),
        "baseline_snapshot_stable": base_stab.get("stable"),
        "baseline_snapshot_events_count": len(base_stab.get("events", []))
        + len(base_stab.get("post_snapshot_drift", [])),
        "baseline_content_digest_sha256": base.get("content_digest_sha256"),
        "current_content_digest_sha256": cur.get("content_digest_sha256"),
        "digest_match": base.get("content_digest_sha256")
        == cur.get("content_digest_sha256"),
        "counts": diff["counts"],
        "per_target": diff["per_target"],
        "added": diff["added"],
        "removed": diff["removed"],
        "modified": diff["modified"],
        "type_changed": diff["type_changed"],
        "metadata_only": diff["metadata_only"],
        "content_clean": bool(content_clean),
        "clean": clean,
        "exit_code": exit_code,
        "current_snapshot_stable": cur_stab.get("stable"),
        "current_snapshot_event_counts": cur_stab.get("event_counts", {}),
        "current_snapshot_post_drift_counts": cur_stab.get(
            "post_snapshot_drift_counts", {}
        ),
        "current_snapshot_changed_paths": cur_stab.get("changed_paths", []),
        "current_snapshot_events": cur_stab.get("events", []),
        "current_snapshot_post_snapshot_drift": cur_stab.get(
            "post_snapshot_drift", []
        ),
        "errors": errors,
        "current_timings_s": cur.get("timings_s", {}),
        "targets": [
            {
                "path": t["path"],
                "kind": t.get("kind"),
                "content_digest_sha256": t.get("content_digest_sha256"),
                "regular_files": t.get("regular_files"),
                "total_bytes": t.get("total_bytes"),
                "stable_during_snapshot": t.get("stable_during_snapshot"),
                "snapshot_events": t.get("snapshot_events"),
            }
            for t in cur.get("targets", [])
        ],
    }
    return report


# --------------------------------------------------------------------------
# text rendering
# --------------------------------------------------------------------------


def format_baseline_text(s: dict) -> str:
    lines = []
    lines.append(f"schema: {s['schema']}  agent: {s['agent']}")
    lines.append(f"created_utc: {s['created_utc']}  finished_utc: {s['finished_utc']}")
    lines.append(f"root: {s['root']}")
    tot = s["totals"]
    lines.append(
        "totals: regular_files={regular_files} total_bytes={total_bytes} "
        "symlinks={symlinks} other_nonregular={other_nonregular} "
        "entries_total={entries_total} directories_visited={directories_visited}".format(
            **tot
        )
    )
    lines.append(f"content_digest_sha256: {s['content_digest_sha256']}")
    lines.append(f"stat_digest_sha256:    {s['stat_digest_sha256']}")
    tm = s["timings_s"]
    lines.append(
        "timings_s: total_wall={total_wall_s} scan1={scan1} hash1={hash1} "
        "scan2={scan2} rehash={rehash} scan3={scan3} "
        "throughput_mib_s={hash_throughput_mib_per_s}".format(**tm)
    )
    lines.append("per-target:")
    for t in s["targets"]:
        lines.append(
            "  {path}  kind={kind} regular_files={regular_files} "
            "total_bytes={total_bytes} symlinks={symlinks} events={snapshot_events} "
            "stable={stable_during_snapshot} digest={content_digest_sha256}".format(**t)
        )
    stab = s["snapshot_stability"]
    lines.append(
        "snapshot_stable: {stable}  events: {ec}  post_snapshot_drift: {dc}  "
        "changed_paths: {cp}".format(
            stable=stab["stable"],
            ec=stab.get("event_counts", {}),
            dc=stab.get("post_snapshot_drift_counts", {}),
            cp=len(stab.get("changed_paths", [])),
        )
    )
    if stab.get("affected_targets"):
        lines.append(f"  affected_targets: {stab['affected_targets']}")
    lines.append(
        "errors: {n}".format(n=len(s.get("errors", [])))
    )
    return "\n".join(lines)


def format_compare_text(rep: dict, max_list: int) -> str:
    lines = []
    lines.append(f"baseline: {rep['baseline_path']}")
    lines.append(
        f"baseline_created_utc: {rep['baseline_created_utc']}  "
        f"baseline_schema: {rep['baseline_schema']}  "
        f"baseline_integrity_ok: {rep['baseline_integrity_ok']}"
    )
    lines.append(f"root: {rep['root']}")
    lines.append(
        f"baseline_snapshot_stable: {rep['baseline_snapshot_stable']} "
        f"(in-snapshot events: {rep['baseline_snapshot_events_count']})"
    )
    lines.append(
        f"baseline_content_digest_sha256: {rep['baseline_content_digest_sha256']}"
    )
    lines.append(
        f"current_content_digest_sha256:  {rep['current_content_digest_sha256']}"
    )
    lines.append(f"digest_match: {rep['digest_match']}")
    c = rep["counts"]
    lines.append(
        "counts: baseline={baseline_entries} current={current_entries} "
        "added={added} removed={removed} modified={modified} "
        "type_changed={type_changed} metadata_only={metadata_only} "
        "unchanged_content={unchanged_content}".format(**c)
    )
    lines.append(
        f"strict_metadata: {rep['strict_metadata']}  content_clean: "
        f"{rep['content_clean']}  clean: {rep['clean']}  exit_code: {rep['exit_code']}"
    )
    lines.append("per-target:")
    for t in rep["targets"]:
        pt = rep["per_target"].get(t["path"], {})
        lines.append(
            "  {path}: added={a} removed={r} modified={m} type_changed={tc} "
            "metadata_only={mo} manifest_events={ev} stable={st}".format(
                path=t["path"],
                a=pt.get("added", 0),
                r=pt.get("removed", 0),
                m=pt.get("modified", 0),
                tc=pt.get("type_changed", 0),
                mo=pt.get("metadata_only", 0),
                ev=t.get("snapshot_events", 0),
                st=t.get("stable_during_snapshot"),
            )
        )

    def emit(label, items, render):
        lines.append(f"{label} ({len(items)}):")
        if not items:
            lines.append("  (none)")
            return
        shown = items if max_list <= 0 else items[:max_list]
        for item in shown:
            lines.append("  " + render(item))
        if len(items) > len(shown):
            lines.append(f"  ... ({len(items) - len(shown)} more; use --json-out)")

    emit("ADDED", rep["added"], lambda it: f"+ {it['path']} [{it['type']}]")
    emit("REMOVED", rep["removed"], lambda it: f"- {it['path']} [{it['type']}]")
    emit(
        "MODIFIED",
        rep["modified"],
        lambda it: (
            f"~ {it['path']} [{it['type']}] "
            + (
                f"{it.get('baseline_sha256')} -> {it.get('current_sha256')}"
                if it["type"] == "regular"
                else f"{it.get('baseline_link_target')!r} -> {it.get('current_link_target')!r}"
            )
        ),
    )
    emit(
        "TYPE_CHANGED",
        rep["type_changed"],
        lambda it: f"! {it['path']} {it['baseline_type']} -> {it['current_type']}",
    )
    emit(
        "METADATA_ONLY",
        rep["metadata_only"],
        lambda it: f"* {it['path']} fields={','.join(it['fields_changed'])}",
    )
    if not rep["baseline_snapshot_stable"] or not rep["current_snapshot_stable"]:
        lines.append(
            "NOTE: snapshot instability was observed "
            f"(baseline_stable={rep['baseline_snapshot_stable']}, "
            f"current_stable={rep['current_snapshot_stable']}); "
            "diffs in a live target may be concurrent writes rather than protected-path tampering."
        )
    if rep["errors"]:
        lines.append(f"ERRORS ({len(rep['errors'])}):")
        for e in rep["errors"][: max(1, max_list)]:
            lines.append("  " + json.dumps(e, ensure_ascii=True, sort_keys=True))
    return "\n".join(lines)


# --------------------------------------------------------------------------
# commands
# --------------------------------------------------------------------------


def cmd_baseline(args) -> int:
    root = Path(args.root).resolve() if args.root else find_default_root()
    targets = list(args.targets) if args.targets else list(DEFAULT_TARGETS)
    targets = normalise_targets(targets)
    out_path = Path(args.out)
    t0 = time.perf_counter()
    snapshot = take_snapshot(root, targets, jobs=args.jobs, command=sys.argv)
    snap_text = json.dumps(snapshot, ensure_ascii=True, separators=(",", ":"))
    out_path.write_text(snap_text + "\n", encoding="ascii")
    summary = summary_of(snapshot)
    summary["baseline_file"] = str(out_path)
    summary["baseline_json_sha256"] = _sha256_bytes(snap_text.encode("ascii") + b"\n")
    if args.summary_out:
        Path(args.summary_out).write_text(
            json.dumps(summary, ensure_ascii=True, indent=2) + "\n", encoding="ascii"
        )
    print(format_baseline_text(snapshot))
    print(
        f"baseline_written: {out_path} ({out_path.stat().st_size} bytes)  "
        f"manifest_digest: {snapshot['content_digest_sha256']}  "
        f"total_command_s: {round(time.perf_counter() - t0, 3)}"
    )
    return 2 if snapshot["errors"] else 0


def load_baseline(path: str):
    try:
        with open(path, "rb") as fh:
            return json.loads(fh.read().decode("ascii")), None
    except Exception as exc:
        return None, f"{type(exc).__name__}: {exc}"


def cmd_compare(args) -> int:
    base, load_err = load_baseline(args.baseline)
    if base is None:
        report = {
            "schema": COMPARE_SCHEMA,
            "agent": AGENT,
            "baseline_path": str(args.baseline),
            "errors": [{"op": "load_baseline", "error": load_err}],
            "exit_code": 2,
        }
        print(f"ERROR: cannot load baseline: {load_err}")
        if args.json_out:
            Path(args.json_out).write_text(
                json.dumps(report, ensure_ascii=True, indent=2) + "\n", encoding="ascii"
            )
        return 2
    problems = validate_baseline(base)
    root = Path(args.root).resolve() if args.root else Path(base.get("root", ""))
    if not root or not str(root) or not root.exists():
        root = find_default_root()
    try:
        targets = normalise_targets([t["path"] for t in base["targets"]])
    except Exception as exc:
        print(f"ERROR: bad baseline targets: {exc}")
        return 2
    cur = take_snapshot(root, targets, jobs=args.jobs, command=sys.argv)
    report = build_compare_report(
        baseline_path=str(args.baseline),
        base=base,
        cur=cur,
        strict_metadata=args.strict_metadata,
        max_list=args.max_list,
        baseline_problems=problems,
    )
    if args.json_out:
        Path(args.json_out).write_text(
            json.dumps(report, ensure_ascii=True, indent=2) + "\n", encoding="ascii"
        )
    print(format_compare_text(report, args.max_list))
    if args.json_out:
        print(f"report_written: {args.json_out}")
    return int(report["exit_code"])


def cmd_selftest(args) -> int:
    here = Path(__file__).resolve().parent
    checks = 0

    def check(cond, msg):
        nonlocal checks
        checks += 1
        if not cond:
            raise AssertionError(msg)

    with tempfile.TemporaryDirectory(prefix=".selftest_tmp_", dir=str(here)) as td:
        root = Path(td) / "fixture_root"
        (root / "t_dir" / "sub").mkdir(parents=True)
        (root / "t_file.md").write_bytes(b"# single-file target\n")
        a = root / "t_dir" / "a.txt"
        a.write_bytes(b"alpha\n")
        (root / "t_dir" / "sub" / "b.bin").write_bytes(bytes(range(256)) * 10)
        (root / "t_dir" / "empty").write_bytes(b"")
        os.symlink("a.txt", root / "t_dir" / "sym_ok")
        os.symlink("does_not_exist", root / "t_dir" / "sym_broken")
        targets = ["t_dir", "t_file.md"]

        # ---- static snapshot: counts, kinds, determinism, empty-file hash
        snap_a = take_snapshot(root, targets, jobs=2)
        snap_b = take_snapshot(root, targets, jobs=2)
        check(snap_a["errors"] == [], f"static snapshot errors: {snap_a['errors']}")
        check(snap_a["snapshot_stability"]["stable"] is True, "static snapshot not stable")
        tot = snap_a["totals"]
        check(tot["regular_files"] == 4, f"regular_files={tot['regular_files']}")
        check(tot["symlinks"] == 2, f"symlinks={tot['symlinks']}")
        check(tot["other_nonregular"] == 0, "other_nonregular != 0")
        exp_bytes = 6 + 2560 + 0 + len(b"# single-file target\n")
        check(tot["total_bytes"] == exp_bytes, f"total_bytes={tot['total_bytes']}")
        check(snap_a["entries"] == snap_b["entries"], "entries not deterministic")
        check(
            snap_a["content_digest_sha256"] == snap_b["content_digest_sha256"],
            "content digest not deterministic",
        )
        check(
            snap_a["stat_digest_sha256"] == snap_b["stat_digest_sha256"],
            "stat digest not deterministic on untouched fixture",
        )
        emap = {e["path"]: e for e in snap_a["entries"]}
        check(
            emap["t_dir/empty"]["sha256"] == hashlib.sha256(b"").hexdigest(),
            "empty file hash wrong",
        )
        check(
            emap["t_dir/sym_broken"]["type"] == "symlink"
            and emap["t_dir/sym_broken"]["target"] == "does_not_exist",
            "broken symlink not recorded faithfully",
        )
        check(
            [e["path"] for e in snap_a["entries"]]
            == sorted([e["path"] for e in snap_a["entries"]], key=_path_key),
            "entries not sorted",
        )
        check(validate_baseline(snap_a) == [], "valid baseline rejected by validate_baseline")

        # ---- CLI baseline + clean compare
        script = str(Path(__file__).resolve())
        base_path = Path(td) / "cli_baseline.json"
        sum_path = Path(td) / "cli_summary.json"
        rep_path = Path(td) / "cli_compare.json"
        env = dict(os.environ)
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        r = subprocess.run(
            [
                sys.executable,
                "-B",
                script,
                "baseline",
                "--root",
                str(root),
                "--out",
                str(base_path),
                "--summary-out",
                str(sum_path),
                "--jobs",
                "2",
                "--targets",
                *targets,
            ],
            capture_output=True,
            text=True,
            env=env,
        )
        check(r.returncode == 0, f"CLI baseline rc={r.returncode}: {r.stderr[-500:]}")
        check(base_path.is_file() and sum_path.is_file(), "CLI baseline outputs missing")
        loaded, lerr = load_baseline(str(base_path))
        check(lerr is None and loaded is not None, f"baseline JSON unreadable: {lerr}")
        check(loaded["content_digest_sha256"] == snap_a["content_digest_sha256"],
              "CLI baseline digest differs from in-process snapshot digest")
        check(validate_baseline(loaded) == [], "CLI baseline failed validation")
        r = subprocess.run(
            [
                sys.executable,
                "-B",
                script,
                "compare",
                "--baseline",
                str(base_path),
                "--json-out",
                str(rep_path),
                "--jobs",
                "2",
            ],
            capture_output=True,
            text=True,
            env=env,
        )
        check(r.returncode == 0, f"clean CLI compare rc={r.returncode}: {r.stdout[-500:]}")
        rep_clean = json.loads(rep_path.read_text(encoding="ascii"))
        check(rep_clean["digest_match"] is True, "clean compare digest mismatch")
        check(rep_clean["counts"]["added"] == 0 and rep_clean["counts"]["removed"] == 0
              and rep_clean["counts"]["modified"] == 0
              and rep_clean["counts"]["metadata_only"] == 0,
              f"clean compare reported diffs: {rep_clean['counts']}")

        # ---- metadata-only change: same content, touched mtime
        st = os.stat(a)
        os.utime(a, ns=(st.st_atime_ns, st.st_mtime_ns + 1_000_000_000))
        snap_t = take_snapshot(root, targets, jobs=2)
        dt = diff_snapshots(snap_a, snap_t)
        check(dt["added"] == [] and dt["removed"] == [] and dt["modified"] == []
              and dt["type_changed"] == [], "utime-only touch seen as content change")
        check([m["path"] for m in dt["metadata_only"]] == ["t_dir/a.txt"],
              f"metadata_only={dt['metadata_only']}")
        check(set(dt["metadata_only"][0]["fields_changed"]) >= {"mtime_ns", "ctime_ns"},
              f"metadata fields={dt['metadata_only'][0]['fields_changed']}")
        check(snap_t["content_digest_sha256"] == snap_a["content_digest_sha256"],
              "content digest changed on metadata-only touch")
        check(snap_t["stat_digest_sha256"] != snap_a["stat_digest_sha256"],
              "stat digest unchanged on metadata-only touch")
        check(validate_baseline(loaded) == [], "baseline mutated by snapshot/compare")

        # ---- content tamper: modify, add, remove, retarget symlink
        a.write_bytes(b"beta!\n")
        (root / "t_dir" / "new.txt").write_bytes(b"new file\n")
        os.unlink(root / "t_dir" / "sub" / "b.bin")
        os.unlink(root / "t_dir" / "sym_ok")
        os.symlink("empty", root / "t_dir" / "sym_ok")
        (root / "t_file.md").write_bytes(b"changed single-file target\n")
        snap_u = take_snapshot(root, targets, jobs=2)
        du = diff_snapshots(snap_a, snap_u)
        check([x["path"] for x in du["added"]] == ["t_dir/new.txt"],
              f"added={du['added']}")
        check([x["path"] for x in du["removed"]] == ["t_dir/sub/b.bin"],
              f"removed={du['removed']}")
        check(sorted(x["path"] for x in du["modified"])
              == sorted(["t_dir/a.txt", "t_dir/sym_ok", "t_file.md"]),
              f"modified={[x['path'] for x in du['modified']]}")
        check(du["type_changed"] == [] and du["metadata_only"] == [],
              "unexpected type_changed/metadata_only after content tamper")
        check(du["per_target"]["t_dir"]["modified"] == 2
              and du["per_target"]["t_file.md"]["modified"] == 1
              and du["per_target"]["t_dir"]["added"] == 1
              and du["per_target"]["t_dir"]["removed"] == 1,
              f"per-target breakdown wrong: {du['per_target']}")
        check(snap_u["content_digest_sha256"] != snap_a["content_digest_sha256"],
              "content digest did not change after tamper")
        # unchanged: t_dir/empty and t_dir/sym_broken
        check(du["counts"]["unchanged_content"] == 2,
              f"unchanged_content={du['counts']['unchanged_content']}")
        r = subprocess.run(
            [
                sys.executable,
                "-B",
                script,
                "compare",
                "--baseline",
                str(base_path),
                "--json-out",
                str(rep_path),
                "--jobs",
                "2",
                "--strict-metadata",
            ],
            capture_output=True,
            text=True,
            env=env,
        )
        check(r.returncode == 1, f"tampered compare rc={r.returncode}: {r.stdout[-500:]}")
        rep_bad = json.loads(rep_path.read_text(encoding="ascii"))
        check(rep_bad["counts"]["added"] == 1 and rep_bad["counts"]["removed"] == 1
              and rep_bad["counts"]["modified"] == 3,
              f"CLI tampered counts: {rep_bad['counts']}")
        check(rep_bad["digest_match"] is False and rep_bad["clean"] is False,
              "tampered compare marked clean")

        # ---- type change at same path: regular file -> symlink
        os.unlink(root / "t_dir" / "empty")
        os.symlink("a.txt", root / "t_dir" / "empty")
        snap_v = take_snapshot(root, targets, jobs=2)
        dv = diff_snapshots(snap_a, snap_v)
        check([x["path"] for x in dv["type_changed"]] == ["t_dir/empty"],
              f"type_changed={dv['type_changed']}")
        check("t_dir/empty" not in [x["path"] for x in dv["modified"]],
              "type change also listed as modified")

        # ---- baseline integrity detection
        tampered = json.loads(json.dumps(loaded))
        for e in tampered["entries"]:
            if e["path"] == "t_dir/a.txt":
                e["sha256"] = "0" * 64
        probs = validate_baseline(tampered)
        check(any("content digest mismatch" in p for p in probs),
              f"tampered baseline not detected: {probs}")
        tampered2 = json.loads(json.dumps(loaded))
        tampered2["stat_snapshot"][0][1] += 1
        probs2 = validate_baseline(tampered2)
        check(any("stat digest mismatch" in p for p in probs2),
              f"tampered stat snapshot not detected: {probs2}")

        # ---- digest is independent of entry list order
        rev = list(reversed(snap_a["entries"]))
        check(entries_digest(rev) == snap_a["content_digest_sha256"],
              "entries digest depends on input order")
        srev = list(reversed(snap_a["stat_snapshot"]))
        check(stat_digest(srev) == snap_a["stat_digest_sha256"],
              "stat digest depends on input order")

    leftovers = sorted(p.name for p in here.iterdir() if p.name.startswith(".selftest_tmp_"))
    check(leftovers == [], f"selftest temp dirs left behind: {leftovers}")
    print(f"SELFTEST OK: {checks} checks passed")
    print("covered: counts/kinds/bytes, empty-file sha256, broken symlink, deterministic digests")
    print("covered: clean compare, metadata-only touch, added/removed/modified, symlink retarget,")
    print("covered: type_changed, per-target breakdown, CLI exit codes 0 and 1, baseline integrity")
    return 0


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="hash_audit.py",
        description="Read-only content-hash baseline/compare audit for protected paths.",
    )
    sub = ap.add_subparsers(dest="cmd", required=True)

    pb = sub.add_parser("baseline", help="hash targets and write deterministic baseline JSON")
    pb.add_argument("--root", default=None, help="repository root (default: auto-detect)")
    pb.add_argument("--out", required=True, help="path for baseline JSON")
    pb.add_argument("--summary-out", default=None, help="optional path for compact digest summary JSON")
    pb.add_argument("--jobs", type=int, default=DEFAULT_JOBS, help="hash worker threads")
    pb.add_argument("--targets", nargs="+", default=None, help="override target relative paths")
    pb.set_defaults(func=cmd_baseline)

    pc = sub.add_parser("compare", help="re-hash and compare against a saved baseline")
    pc.add_argument("--baseline", required=True, help="baseline JSON from the baseline command")
    pc.add_argument("--json-out", default=None, help="optional path for full machine-readable report")
    pc.add_argument("--root", default=None, help="repository root (default: root stored in baseline)")
    pc.add_argument("--jobs", type=int, default=DEFAULT_JOBS, help="hash worker threads")
    pc.add_argument(
        "--strict-metadata",
        action="store_true",
        help="also exit 1 when only stat metadata (mtime/ctime/inode/mode/nlink/dev) changed",
    )
    pc.add_argument(
        "--max-list",
        type=int,
        default=40,
        help="max items per category in text output (0 = all; JSON is always complete)",
    )
    pc.set_defaults(func=cmd_compare)

    ps = sub.add_parser("selftest", help="run deterministic fixture self-tests")
    ps.set_defaults(func=cmd_selftest)
    return ap


def main(argv=None) -> int:
    ap = build_parser()
    args = ap.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    sys.exit(main())
