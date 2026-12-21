#!/usr/bin/env python3
"""Metadata-only protected-path & DeepSeek-94724efc isolation checker (r2_p6_w05).

Design constraints (strict Round-2 AGY isolation):
  - ZERO git commands.
  - ZERO writes outside --out (never modifies any checked path).
  - ZERO file-content reads of protected or DeepSeek paths (uses os.lstat /
    os.scandir metadata only; follow_symlinks=False).
  - ZERO reads of other pods' outputs under runs/round2_agy/.

Modes:
  1. Baseline scan (default):
       script.py [--out output.json] [--include-entries]
     Audits all required protected repo paths, DeepSeek-94724efc isolation
     targets, and bonus Rule-5 protected paths against the mtime of
     runs/round2_agy/ROUND2_AGY_BRIEF.md, verifies phase-index timestamp
     coherence across research/*/README.md, and emits deterministic metadata
     Merkle SHA-256 digests (over sorted [rel_path, type, size, mtime_ns]).
  2. Baseline re-verification:
       script.py --verify-baseline output.json
     Re-scans every target and asserts exact match on file_count, total_bytes,
     and meta_merkle_sha256 (exits 0 iff zero drift, 1 on any drift).
  3. Isolated self-test:
       script.py --selftest
     Exercises clean/mtime/size/add/delete/post-cutoff detection in a
     temporary directory outside the repository.
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import os
import sys
import tempfile
from collections import Counter
from pathlib import Path
from typing import Any

AGENT_ID = "r2_p6_w05"
POD = "pod6_redteam"
TOURNAMENT_REL = (
    "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
)
CUTOFF_ANCHOR_REL = f"{TOURNAMENT_REL}/runs/round2_agy/ROUND2_AGY_BRIEF.md"

REQUIRED_REPO_TARGETS = [
    "ShannonC7",
    "papers",
    "RESULTS.md",
    "research/02_discovery_stages",
    "research/05_exact_theta_stages",
]

REQUIRED_DEEPSEEK_EXACT_TARGETS = [
    f"{TOURNAMENT_REL}/runs/round2",
    f"{TOURNAMENT_REL}/MASTER_OBSTRUCTION_MAP_APPEND_01.md",
    f"{TOURNAMENT_REL}/MASTER_OBSTRUCTION_MAP_APPEND_02.md",
    f"{TOURNAMENT_REL}/SYNC_02_ADDENDUM.md",
    f"{TOURNAMENT_REL}/ROUND2_BRIEF.md",
]

# Globs resolved non-recursively at tournament root (explicitly excluding AGY outputs).
DEEPSEEK_GLOB_PREFIXES = ("SYNC_01.", "SYNC_02.")
AGY_EXCLUDED_NAMES = frozenset({
    "SYNC_02_AGY.md",
    "SYNC_02_AGY.json",
    "MASTER_OBSTRUCTION_MAP_APPEND_02_AGY.md",
})

BONUS_RULE5_TARGETS = [
    "memory",
    "research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md",
]

PHASE_INDEX_FILES = [
    "research/README.md",
    "research/campaigns.json",
    "research/01_spectral_and_upper_atlas/README.md",
    "research/02_discovery_stages/README.md",
    "research/03_charter_probes/README.md",
    "research/04_specialized_attacks/README.md",
    "research/05_exact_theta_stages/README.md",
    "research/06_socratic_steps/README.md",
    "research/07_mechanism_campaigns/README.md",
    "research/08_open_exploration/README.md",
]

PHASE_README_EXCLUSIONS = frozenset({
    "research/02_discovery_stages/README.md",
    "research/05_exact_theta_stages/README.md",
})

SQLITE_SIDECAR_NAMES = frozenset({
    "ARCHIVE_INDEX.sqlite-wal",
    "ARCHIVE_INDEX.sqlite-shm",
})


def iso_local(ns: int | None) -> str | None:
    if ns is None or ns <= 0:
        return None
    tz = datetime.datetime.now().astimezone().tzinfo
    return datetime.datetime.fromtimestamp(ns / 1e9, tz=datetime.timezone.utc).astimezone(tz).isoformat(timespec="seconds")


def find_repo_root(start: Path) -> Path:
    cur = start.resolve()
    for candidate in (cur, *cur.parents):
        if (candidate / "ShannonC7").is_dir() and (candidate / TOURNAMENT_REL).is_dir():
            return candidate
    raise FileNotFoundError(
        f"Could not locate repository root containing ShannonC7/ and {TOURNAMENT_REL}/ from {start}"
    )


def discover_deepseek_glob_targets(root: Path) -> list[str]:
    camp = root / TOURNAMENT_REL
    found: list[str] = []
    with os.scandir(camp) as it:
        for entry in it:
            if entry.name in AGY_EXCLUDED_NAMES:
                continue
            if any(entry.name.startswith(pref) for pref in DEEPSEEK_GLOB_PREFIXES):
                if entry.is_file(follow_symlinks=False) or entry.is_symlink():
                    found.append(f"{TOURNAMENT_REL}/{entry.name}")
    return sorted(found)


def merkle_digest(records: list[tuple[str, str, int, int]]) -> str:
    """Deterministic SHA-256 over sorted (rel_path, kind, size_bytes, mtime_ns)."""
    h = hashlib.sha256()
    for rec in sorted(records):
        line = json.dumps(list(rec), separators=(",", ":"), ensure_ascii=True) + "\n"
        h.update(line.encode("utf-8"))
    return h.hexdigest()


def scan_target(
    root: Path,
    rel: str,
    category: str,
    cutoff_ns: int,
    include_entries: bool = False,
) -> dict[str, Any]:
    path = root / rel
    if not os.path.lexists(path):
        return {
            "rel": rel,
            "category": category,
            "exists": False,
            "kind": "missing",
            "file_count": 0,
            "dir_count": 0,
            "symlink_count": 0,
            "pycache_count": 0,
            "ds_store_count": 0,
            "total_bytes": 0,
            "meta_merkle_sha256": merkle_digest([]),
            "post_cutoff_files": [],
            "post_cutoff_dirs_count": 0,
        }

    st_root = os.lstat(path)
    if os.path.islink(path):
        rec = [(rel, "L", st_root.st_size, st_root.st_mtime_ns)]
        return {
            "rel": rel,
            "category": category,
            "exists": True,
            "kind": "symlink",
            "file_count": 0,
            "dir_count": 0,
            "symlink_count": 1,
            "pycache_count": 0,
            "ds_store_count": 0,
            "total_bytes": st_root.st_size,
            "min_file_mtime_ns": None,
            "max_file_mtime_ns": None,
            "min_file_mtime": None,
            "max_file_mtime": None,
            "max_file_rel": None,
            "max_ctime": iso_local(st_root.st_ctime_ns),
            "meta_merkle_sha256": merkle_digest(rec),
            "post_cutoff_files": [],
            "post_cutoff_dirs_count": 0,
            **({"entries": [list(r) for r in rec]} if include_entries else {}),
        }

    if not os.path.isdir(path):
        rec = [(rel, "F", st_root.st_size, st_root.st_mtime_ns)]
        post_files = []
        if st_root.st_mtime_ns > cutoff_ns:
            post_files.append({
                "rel": rel,
                "size": st_root.st_size,
                "mtime_ns": st_root.st_mtime_ns,
                "mtime": iso_local(st_root.st_mtime_ns),
                "ctime": iso_local(st_root.st_ctime_ns),
            })
        return {
            "rel": rel,
            "category": category,
            "exists": True,
            "kind": "file",
            "file_count": 1,
            "dir_count": 0,
            "symlink_count": 0,
            "pycache_count": 0,
            "ds_store_count": 1 if path.name == ".DS_Store" else 0,
            "total_bytes": st_root.st_size,
            "min_file_mtime_ns": st_root.st_mtime_ns,
            "max_file_mtime_ns": st_root.st_mtime_ns,
            "min_file_mtime": iso_local(st_root.st_mtime_ns),
            "max_file_mtime": iso_local(st_root.st_mtime_ns),
            "max_file_rel": rel,
            "max_ctime": iso_local(st_root.st_ctime_ns),
            "meta_merkle_sha256": merkle_digest(rec),
            "post_cutoff_files": post_files,
            "post_cutoff_dirs_count": 0,
            "post_cutoff_dir_minute_hist": {},
            **({"entries": [list(r) for r in rec]} if include_entries else {}),
        }

    # Directory walk using os.scandir (metadata-only, follow_symlinks=False)
    records: list[tuple[str, str, int, int]] = []
    file_count = 0
    dir_count = 0
    symlink_count = 0
    pycache_count = 0
    ds_store_count = 0
    total_bytes = 0
    min_file_ns: int | None = None
    max_file_ns: int | None = None
    max_file_rel: str | None = None
    max_ctime_ns = st_root.st_ctime_ns
    post_cutoff_files: list[dict[str, Any]] = []
    post_cutoff_dirs_count = 0
    dir_minute_hist: Counter[str] = Counter()

    if st_root.st_mtime_ns > cutoff_ns:
        post_cutoff_dirs_count += 1
        ts = iso_local(st_root.st_mtime_ns)
        if ts:
            dir_minute_hist[ts[:16]] += 1

    stack = [path]
    while stack:
        cur = stack.pop()
        with os.scandir(cur) as it:
            for entry in it:
                est = entry.stat(follow_symlinks=False)
                entry_rel = Path(entry.path).relative_to(root).as_posix()
                if est.st_ctime_ns > max_ctime_ns:
                    max_ctime_ns = est.st_ctime_ns
                if entry.name == "__pycache__":
                    pycache_count += 1
                if entry.name == ".DS_Store":
                    ds_store_count += 1

                if entry.is_symlink():
                    symlink_count += 1
                    records.append((entry_rel, "L", est.st_size, est.st_mtime_ns))
                elif entry.is_dir(follow_symlinks=False):
                    dir_count += 1
                    if est.st_mtime_ns > cutoff_ns:
                        post_cutoff_dirs_count += 1
                        ts = iso_local(est.st_mtime_ns)
                        if ts:
                            dir_minute_hist[ts[:16]] += 1
                    stack.append(Path(entry.path))
                elif entry.is_file(follow_symlinks=False):
                    file_count += 1
                    total_bytes += est.st_size
                    records.append((entry_rel, "F", est.st_size, est.st_mtime_ns))
                    if min_file_ns is None or est.st_mtime_ns < min_file_ns:
                        min_file_ns = est.st_mtime_ns
                    if max_file_ns is None or est.st_mtime_ns > max_file_ns:
                        max_file_ns = est.st_mtime_ns
                        max_file_rel = entry_rel
                    if est.st_mtime_ns > cutoff_ns:
                        post_cutoff_files.append({
                            "rel": entry_rel,
                            "size": est.st_size,
                            "mtime_ns": est.st_mtime_ns,
                            "mtime": iso_local(est.st_mtime_ns),
                            "ctime": iso_local(est.st_ctime_ns),
                        })

    post_cutoff_files.sort(key=lambda x: (x["mtime_ns"], x["rel"]))
    res: dict[str, Any] = {
        "rel": rel,
        "category": category,
        "exists": True,
        "kind": "directory",
        "file_count": file_count,
        "dir_count": dir_count,
        "symlink_count": symlink_count,
        "pycache_count": pycache_count,
        "ds_store_count": ds_store_count,
        "total_bytes": total_bytes,
        "dir_root_mtime": iso_local(st_root.st_mtime_ns),
        "min_file_mtime_ns": min_file_ns,
        "max_file_mtime_ns": max_file_ns,
        "min_file_mtime": iso_local(min_file_ns),
        "max_file_mtime": iso_local(max_file_ns),
        "max_file_rel": max_file_rel,
        "max_ctime": iso_local(max_ctime_ns),
        "meta_merkle_sha256": merkle_digest(records),
        "post_cutoff_files": post_cutoff_files,
        "post_cutoff_dirs_count": post_cutoff_dirs_count,
        "post_cutoff_dir_minute_hist": dict(sorted(dir_minute_hist.items())),
    }
    if include_entries:
        res["entries"] = [list(r) for r in sorted(records)]
    return res


def check_phase_index_coherence(root: Path) -> dict[str, Any]:
    rows = []
    seconds_seen: set[int] = set()
    for rel in PHASE_INDEX_FILES:
        p = root / rel
        if not os.path.lexists(p):
            rows.append({"rel": rel, "exists": False})
            continue
        st = os.lstat(p)
        sec = st.st_mtime_ns // 1_000_000_000
        seconds_seen.add(sec)
        rows.append({
            "rel": rel,
            "exists": True,
            "size": st.st_size,
            "mtime_ns": st.st_mtime_ns,
            "mtime": iso_local(st.st_mtime_ns),
            "ctime": iso_local(st.st_ctime_ns),
            "mtime_epoch_sec": sec,
        })
    all_exist = all(r.get("exists") for r in rows)
    same_second = all_exist and len(seconds_seen) == 1
    common_sec = next(iter(seconds_seen)) if same_second else None
    return {
        "files_checked": len(rows),
        "all_exist": all_exist,
        "all_share_exact_mtime_second": same_second,
        "common_mtime_second": iso_local(common_sec * 1_000_000_000) if common_sec else None,
        "distinct_mtime_seconds": sorted(iso_local(s * 1_000_000_000) for s in seconds_seen),
        "rows": rows,
    }


def classify_post_cutoff_file(item: dict[str, Any], phase_idx: dict[str, Any]) -> str:
    rel = item["rel"]
    name = Path(rel).name
    if (
        rel in PHASE_README_EXCLUSIONS
        and phase_idx.get("all_share_exact_mtime_second")
        and iso_local((item["mtime_ns"] // 1_000_000_000) * 1_000_000_000)
        == phase_idx.get("common_mtime_second")
    ):
        return "phase_index_regeneration"
    if rel.startswith("memory/") and name in SQLITE_SIDECAR_NAMES:
        return "sqlite_wal_shm_sidecar"
    return "unexplained_content_modification"


def build_report(root: Path, cutoff_ns: int | None = None, include_entries: bool = False) -> dict[str, Any]:
    anchor_path = root / CUTOFF_ANCHOR_REL
    if cutoff_ns is None:
        if not os.path.lexists(anchor_path):
            raise FileNotFoundError(f"Missing cutoff anchor: {CUTOFF_ANCHOR_REL}")
        cutoff_ns = os.lstat(anchor_path).st_mtime_ns
        anchor_source = CUTOFF_ANCHOR_REL
    else:
        anchor_source = "cli_override"

    deepseek_globs = discover_deepseek_glob_targets(root)
    target_specs: list[tuple[str, str]] = []
    seen: set[str] = set()
    for rel in REQUIRED_REPO_TARGETS:
        target_specs.append((rel, "required_protected_repo"))
        seen.add(rel)
    for rel in REQUIRED_DEEPSEEK_EXACT_TARGETS + deepseek_globs:
        if rel not in seen:
            target_specs.append((rel, "required_deepseek_isolation"))
            seen.add(rel)
    for rel in BONUS_RULE5_TARGETS:
        if rel not in seen:
            target_specs.append((rel, "bonus_rule5_protected"))
            seen.add(rel)

    phase_idx = check_phase_index_coherence(root)
    targets = [
        scan_target(root, rel, cat, cutoff_ns, include_entries=include_entries)
        for rel, cat in target_specs
    ]

    # Classify every post-cutoff file honestly
    unexplained: list[dict[str, Any]] = []
    infra_phase: list[dict[str, Any]] = []
    infra_sqlite: list[dict[str, Any]] = []
    missing_targets = [t["rel"] for t in targets if not t["exists"]]

    for t in targets:
        for item in t["post_cutoff_files"]:
            cls = classify_post_cutoff_file(item, phase_idx)
            enriched = {**item, "target": t["rel"], "category": t["category"], "classification": cls}
            if cls == "phase_index_regeneration":
                infra_phase.append(enriched)
            elif cls == "sqlite_wal_shm_sidecar":
                infra_sqlite.append(enriched)
            else:
                unexplained.append(enriched)

    # Also compute content-only max mtimes for research/02 and research/05 excluding top README.md
    stage_content_only: dict[str, Any] = {}
    for rel in ("research/02_discovery_stages", "research/05_exact_theta_stages"):
        base = root / rel
        if base.is_dir():
            cnt = 0
            max_ns = 0
            max_rel = None
            post_cnt = 0
            stack = [base]
            while stack:
                cur = stack.pop()
                with os.scandir(cur) as it:
                    for entry in it:
                        erel = Path(entry.path).relative_to(root).as_posix()
                        if entry.is_dir(follow_symlinks=False):
                            stack.append(Path(entry.path))
                        elif entry.is_file(follow_symlinks=False):
                            if erel == f"{rel}/README.md":
                                continue
                            cnt += 1
                            est = entry.stat(follow_symlinks=False)
                            if est.st_mtime_ns > max_ns:
                                max_ns = est.st_mtime_ns
                                max_rel = erel
                            if est.st_mtime_ns > cutoff_ns:
                                post_cnt += 1
            stage_content_only[rel] = {
                "files_excl_top_readme": cnt,
                "post_cutoff_files_excl_top_readme": post_cnt,
                "max_file_mtime": iso_local(max_ns if max_ns > 0 else None),
                "max_file_rel": max_rel,
            }

    overall_merkle_h = hashlib.sha256()
    for t in sorted(targets, key=lambda x: x["rel"]):
        line = json.dumps(
            [t["rel"], t["file_count"], t["total_bytes"], t["meta_merkle_sha256"]],
            separators=(",", ":"),
        ) + "\n"
        overall_merkle_h.update(line.encode("utf-8"))

    # Aggregate counts by category
    def cat_stats(cat: str) -> dict[str, Any]:
        sub = [t for t in targets if t["category"] == cat]
        return {
            "targets": len(sub),
            "missing": sum(1 for t in sub if not t["exists"]),
            "files": sum(t["file_count"] for t in sub),
            "dirs": sum(t["dir_count"] for t in sub),
            "bytes": sum(t["total_bytes"] for t in sub),
            "symlinks": sum(t["symlink_count"] for t in sub),
            "post_cutoff_files_raw": sum(len(t["post_cutoff_files"]) for t in sub),
            "post_cutoff_dirs": sum(t["post_cutoff_dirs_count"] for t in sub),
        }

    req_repo = cat_stats("required_protected_repo")
    req_ds = cat_stats("required_deepseek_isolation")
    bonus_r5 = cat_stats("bonus_rule5_protected")

    if missing_targets or unexplained:
        verdict = "ANOMALIES_DETECTED"
    elif infra_phase or infra_sqlite:
        verdict = "CLEAN_WITH_DOCUMENTED_INFRA_TIMESTAMPS"
    else:
        verdict = "CLEAN"

    # Check presence (metadata only) of AGY Round-2 output filenames (excluded from DeepSeek globs)
    agy_outputs_meta = {}
    for name in sorted(AGY_EXCLUDED_NAMES):
        p = root / TOURNAMENT_REL / name
        agy_outputs_meta[name] = os.path.lexists(p)

    return {
        "schema": "r2_p6_w05_isolation_report_v1",
        "agent": AGENT_ID,
        "pod": POD,
        "generated_at_local": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
        "python_version": sys.version.split()[0],
        "repo_root_name": root.name,
        "method": {
            "metadata_only": True,
            "uses_git": False,
            "opens_protected_file_bytes": False,
            "reads_other_round2_agy_pods": False,
            "merkle_tuple": ["rel_path", "kind(F|L)", "size_bytes", "mtime_ns"],
            "note_on_ctime": "ctime_ns is reported informatively and excluded from Merkle digest because iCloud sync/hydration can update ctime without modifying content.",
            "known_limitation": "Metadata-only scanning detects added/deleted/resized files and post-cutoff mtime changes, and anchors an exact baseline Merkle hash for --verify-baseline. It cannot by itself detect a same-size, backdated-mtime content overwrite (which requires content hashing against a pre-Round-2 SHA-256 snapshot or root-run git diff outside this worker's isolation rules).",
        },
        "cutoff": {
            "anchor": anchor_source,
            "cutoff_mtime_ns": cutoff_ns,
            "cutoff_mtime_local": iso_local(cutoff_ns),
        },
        "deepseek_glob_matches": deepseek_globs,
        "agy_excluded_from_deepseek_globs": agy_outputs_meta,
        "summary": {
            "verdict": verdict,
            "overall_meta_merkle_sha256": overall_merkle_h.hexdigest(),
            "targets_total": len(targets),
            "missing_targets": missing_targets,
            "required_protected_repo": req_repo,
            "required_deepseek_isolation": req_ds,
            "bonus_rule5_protected": bonus_r5,
            "unexplained_post_cutoff_files": len(unexplained),
            "phase_index_regeneration_files": len(infra_phase),
            "sqlite_sidecar_files": len(infra_sqlite),
        },
        "stage_content_excluding_top_readme": stage_content_only,
        "phase_index_coherence": phase_idx,
        "classified_post_cutoff_files": {
            "unexplained": unexplained,
            "phase_index_regeneration": infra_phase,
            "sqlite_wal_shm_sidecar": infra_sqlite,
        },
        "targets": targets,
    }


def verify_against_baseline(root: Path, baseline_path: Path) -> tuple[bool, dict[str, Any]]:
    base = json.loads(baseline_path.read_text(encoding="utf-8"))
    cutoff_ns = int(base["cutoff"]["cutoff_mtime_ns"])
    current = build_report(root, cutoff_ns=cutoff_ns, include_entries=False)

    base_map = {t["rel"]: t for t in base["targets"]}
    cur_map = {t["rel"]: t for t in current["targets"]}

    diffs: list[dict[str, Any]] = []
    for rel in sorted(set(base_map) | set(cur_map)):
        if rel not in base_map:
            diffs.append({"rel": rel, "issue": "new_target_in_current"})
            continue
        if rel not in cur_map:
            diffs.append({"rel": rel, "issue": "target_missing_in_current"})
            continue
        bt, ct = base_map[rel], cur_map[rel]
        mismatches = {}
        for key in ("exists", "kind", "file_count", "total_bytes", "meta_merkle_sha256"):
            if bt.get(key) != ct.get(key):
                mismatches[key] = {"baseline": bt.get(key), "current": ct.get(key)}
        if mismatches:
            diffs.append({"rel": rel, "issue": "metadata_drift", "mismatches": mismatches})

    ok = (
        len(diffs) == 0
        and base["summary"]["overall_meta_merkle_sha256"]
        == current["summary"]["overall_meta_merkle_sha256"]
    )
    return ok, {
        "schema": "r2_p6_w05_baseline_verification_v1",
        "baseline_file": str(baseline_path),
        "baseline_overall_merkle": base["summary"]["overall_meta_merkle_sha256"],
        "current_overall_merkle": current["summary"]["overall_meta_merkle_sha256"],
        "exact_match": ok,
        "diff_count": len(diffs),
        "diffs": diffs,
    }


def run_selftest() -> dict[str, Any]:
    """Synthetic self-test inside a temporary directory (never touches the repo)."""
    results: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="r2_p6_w05_selftest_") as td:
        tmp = Path(td)
        # Build minimal fake repo skeleton
        (tmp / "ShannonC7").mkdir()
        (tmp / "papers").mkdir()
        (tmp / "RESULTS.md").write_text("results\n", encoding="utf-8")
        (tmp / "research/02_discovery_stages").mkdir(parents=True)
        (tmp / "research/05_exact_theta_stages").mkdir(parents=True)
        (tmp / "research/01_spectral_and_upper_atlas").mkdir(parents=True)
        (tmp / "research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md").write_text("map\n", encoding="utf-8")
        (tmp / "memory").mkdir()
        camp = tmp / TOURNAMENT_REL
        (camp / "runs/round2").mkdir(parents=True)
        (camp / "runs/round2_agy").mkdir(parents=True)
        for name in (
            "SYNC_01.md",
            "SYNC_01.json",
            "SYNC_02.md",
            "SYNC_02.json",
            "SYNC_02_ADDENDUM.md",
            "MASTER_OBSTRUCTION_MAP_APPEND_01.md",
            "MASTER_OBSTRUCTION_MAP_APPEND_02.md",
            "ROUND2_BRIEF.md",
        ):
            (camp / name).write_text("ds\n", encoding="utf-8")
        # Also create an AGY output file and confirm DeepSeek globs exclude it
        (camp / "SYNC_02_AGY.md").write_text("agy\n", encoding="utf-8")

        f_sc7 = tmp / "ShannonC7/A.lean"
        f_sc7.write_text("theorem t : True := trivial\n", encoding="utf-8")
        f_r2 = camp / "runs/round2/w.json"
        f_r2.write_text("{}\n", encoding="utf-8")

        t0 = 1_766_270_000  # fixed pre-cutoff epoch sec
        cutoff_ns = (t0 + 100) * 1_000_000_000
        for p in tmp.rglob("*"):
            if p.is_file():
                os.utime(p, ns=(t0 * 1_000_000_000, t0 * 1_000_000_000))
        anchor = tmp / CUTOFF_ANCHOR_REL
        anchor.write_text("brief\n", encoding="utf-8")
        os.utime(anchor, ns=(cutoff_ns, cutoff_ns))

        # Case 1: Clean baseline
        base_rep = build_report(tmp)
        base_json = tmp / "baseline.json"
        base_json.write_text(json.dumps(base_rep, indent=2) + "\n", encoding="utf-8")
        assert base_rep["summary"]["verdict"] == "CLEAN", base_rep["summary"]
        assert f"{TOURNAMENT_REL}/SYNC_02_AGY.md" not in base_rep["deepseek_glob_matches"]
        ok1, _ = verify_against_baseline(tmp, base_json)
        assert ok1 is True
        results.append({"case": "clean_baseline_and_agy_exclusion", "passed": True})

        # Case 2: Post-cutoff mtime modification on existing file (same size)
        os.utime(f_r2, ns=((t0 + 200) * 1_000_000_000, (t0 + 200) * 1_000_000_000))
        rep2 = build_report(tmp)
        ok2, d2 = verify_against_baseline(tmp, base_json)
        assert rep2["summary"]["verdict"] == "ANOMALIES_DETECTED"
        assert rep2["summary"]["unexplained_post_cutoff_files"] == 1
        assert ok2 is False and d2["diff_count"] == 1
        os.utime(f_r2, ns=(t0 * 1_000_000_000, t0 * 1_000_000_000))
        results.append({"case": "detect_mtime_bump_same_size", "passed": True})

        # Case 3: Size change with backdated mtime (still caught by Merkle vs baseline!)
        f_sc7.write_text("theorem t : True := by exact True.intro\n", encoding="utf-8")
        os.utime(f_sc7, ns=(t0 * 1_000_000_000, t0 * 1_000_000_000))
        ok3, d3 = verify_against_baseline(tmp, base_json)
        assert ok3 is False and d3["diffs"][0]["rel"] == "ShannonC7"
        f_sc7.write_text("theorem t : True := trivial\n", encoding="utf-8")
        os.utime(f_sc7, ns=(t0 * 1_000_000_000, t0 * 1_000_000_000))
        results.append({"case": "detect_size_change_backdated_mtime", "passed": True})

        # Case 4: Added file inside runs/round2
        extra = camp / "runs/round2/intruder.txt"
        extra.write_text("x\n", encoding="utf-8")
        os.utime(extra, ns=(t0 * 1_000_000_000, t0 * 1_000_000_000))
        ok4, d4 = verify_against_baseline(tmp, base_json)
        assert ok4 is False and d4["diffs"][0]["rel"] == f"{TOURNAMENT_REL}/runs/round2"
        extra.unlink()
        results.append({"case": "detect_added_file_backdated_mtime", "passed": True})

        # Case 5: Deleted file
        f_r2.unlink()
        ok5, d5 = verify_against_baseline(tmp, base_json)
        assert ok5 is False and d5["diffs"][0]["rel"] == f"{TOURNAMENT_REL}/runs/round2"
        f_r2.write_text("{}\n", encoding="utf-8")
        os.utime(f_r2, ns=(t0 * 1_000_000_000, t0 * 1_000_000_000))
        results.append({"case": "detect_deleted_file", "passed": True})

        # Case 6: Verify back-to-clean matches baseline exactly again
        ok6, _ = verify_against_baseline(tmp, base_json)
        assert ok6 is True
        results.append({"case": "restore_exact_baseline_match", "passed": True})

        # Case 7: Confirm explicit limitation (same-size, identical-mtime overwrite is invisible to metadata-only)
        f_r2.write_text("XX\n", encoding="utf-8")  # same 3 bytes as "{}\n"
        os.utime(f_r2, ns=(t0 * 1_000_000_000, t0 * 1_000_000_000))
        ok7, _ = verify_against_baseline(tmp, base_json)
        assert ok7 is True  # confirms documented metadata-only limitation honestly
        results.append({"case": "documented_limitation_same_size_same_mtime", "passed": True})

    return {"selftest_passed": True, "cases_passed": len(results), "cases": results}


def main() -> int:
    ap = argparse.ArgumentParser(description="Metadata-only protected-path & DeepSeek isolation checker.")
    ap.add_argument("--repo-root", type=Path, default=None, help="Repository root (auto-detected if omitted).")
    ap.add_argument("--out", type=Path, default=None, help="Write JSON report to this path (stdout if omitted).")
    ap.add_argument("--verify-baseline", type=Path, default=None, help="Compare live metadata Merkle hashes against a baseline JSON.")
    ap.add_argument("--include-entries", action="store_true", help="Include full per-file metadata tuples in output JSON.")
    ap.add_argument("--selftest", action="store_true", help="Run isolated temporary-directory self-tests.")
    args = ap.parse_args()

    if args.selftest:
        res = run_selftest()
        text = json.dumps(res, indent=2) + "\n"
        if args.out:
            args.out.write_text(text, encoding="utf-8")
        else:
            sys.stdout.write(text)
        return 0

    root = args.repo_root.resolve() if args.repo_root else find_repo_root(Path.cwd())

    if args.verify_baseline:
        ok, res = verify_against_baseline(root, args.verify_baseline)
        text = json.dumps(res, indent=2) + "\n"
        if args.out:
            args.out.write_text(text, encoding="utf-8")
        else:
            sys.stdout.write(text)
        return 0 if ok else 1

    report = build_report(root, include_entries=args.include_entries)
    text = json.dumps(report, indent=2) + "\n"
    if args.out:
        args.out.write_text(text, encoding="utf-8")
    else:
        sys.stdout.write(text)
    return 0 if report["summary"]["verdict"] in ("CLEAN", "CLEAN_WITH_DOCUMENTED_INFRA_TIMESTAMPS") else 1


if __name__ == "__main__":
    raise SystemExit(main())
