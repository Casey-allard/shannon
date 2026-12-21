#!/usr/bin/env python3
"""Snapshot / integrity inventory for the Gap-track workers qd-p1-w18..w22.

This script only READS other workers' artifacts (never modifies them) and
writes outputs/gap_track_inventory.json under the auditor's own directory.
It records:
  * a content hash + size + mtime for every file of the five gap workers;
  * presence/absence of the required deliverable set (README.md,
    submission.json, runnable scripts, captured outputs);
  * hygiene scan (__pycache__, .pyc, ELF/Mach-O binaries);
  * a protected-path mtime scan (files newer than campaign launch), which is
    informational only (mtime is not authorship evidence);
  * the state of the auditor's own identity verification output.

Run with the pinned interpreter; deterministic apart from the wall clock.
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import os
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGENT_DIR = HERE.parent
OUT_DIR = AGENT_DIR / "outputs"
WORKERS = ["qd-p1-w18", "qd-p1-w19", "qd-p1-w20", "qd-p1-w21", "qd-p1-w22"]
# campaign launch window: the campaign root files were created 23:45-23:47
# (local time) on 2026-12-20; our audit starts at 23:49.
CAMPAIGN_WINDOW_START = dt.datetime(2026, 12, 20, 23, 45, 0)


def find_repo_root() -> Path:
    p = AGENT_DIR
    for _ in range(14):
        if (p / "research" / "01_spectral_and_upper_atlas").is_dir():
            return p
        p = p.parent
    raise RuntimeError("repo root not found")


REPO = find_repo_root()
POD1 = AGENT_DIR.parent.parent          # .../pod1_quantum_upper
AGENTS = POD1 / "agents"
CAMPAIGN = AGENT_DIR.parents[4]          # .../2026-12-21_..._breakthrough
# derive campaign robustly by locating its COMMON_BRIEF.md
for cand in AGENT_DIR.parents:
    if (cand / "COMMON_BRIEF.md").is_file() and (cand / "TARGETS.md").is_file():
        CAMPAIGN = cand
        break

PROTECTED = [
    REPO / "ShannonC7",
    REPO / "papers",
    REPO / "RESULTS.md",
    REPO / "research/02_discovery_stages",
    REPO / "research/05_exact_theta_stages",
    REPO / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament",
    REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough",
]


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def binary_kind(p: Path):
    try:
        with p.open("rb") as fh:
            head = fh.read(8)
    except OSError:
        return None
    if head.startswith(b"\x7fELF"):
        return "ELF"
    if head[:4] in (b"\xcf\xfa\xed\xfe", b"\xce\xfa\xed\xfe", b"\xfe\xed\xfa\xcf",
                    b"\xfe\xed\xfa\xce", b"\xca\xfe\xba\xbe", b"\xbe\xba\xfe\xca"):
        return "Mach-O"
    if head.startswith(b"!<arch>"):
        return "ar"
    if head.startswith(b"MZ"):
        return "PE"
    return None


def file_entry(p: Path, root: Path):
    rel = p.relative_to(root).as_posix()
    st = p.stat()
    return {
        "path": rel,
        "bytes": st.st_size,
        "mtime": dt.datetime.fromtimestamp(st.st_mtime).strftime("%Y-%m-%d %H:%M:%S"),
        "sha256": sha256_file(p),
        "pyc_or_pycache": bool("__pycache__" in p.parts or p.suffix == ".pyc"),
        "binary_kind": binary_kind(p),
    }


def scan_worker(name: str):
    d = AGENTS / name
    info = {"agent": name, "dir_exists": d.is_dir(), "files": []}
    if not d.is_dir():
        info.update({"status_snapshot": "no_directory_yet"})
        return info
    files = sorted([p for p in d.rglob("*") if p.is_file()])
    info["files"] = [file_entry(p, d) for p in files]
    info["num_files"] = len(files)
    info["total_bytes"] = sum(f["bytes"] for f in info["files"])
    info["has_README"] = any(f["path"].lower() == "readme.md" for f in info["files"])
    info["has_submission_json"] = any(f["path"].lower() == "submission.json" for f in info["files"])
    info["py_scripts"] = [f["path"] for f in info["files"] if f["path"].endswith(".py")]
    info["json_outputs"] = [f["path"] for f in info["files"] if f["path"].endswith(".json")]
    info["hygiene_issues"] = [
        f["path"] for f in info["files"] if f["pyc_or_pycache"] or f["binary_kind"] is not None
    ]
    ext = {Path(f["path"]).suffix.lower() for f in info["files"]}
    info["non_source_archives"] = [
        f["path"] for f in info["files"]
        if f["path"].lower().endswith((".tar", ".tgz", ".gz", ".zip", ".whl", ".zst", ".bz2", ".xz"))
    ]
    # parse submission.json if present (do not trust, just surface)
    sub = d / "submission.json"
    if sub.is_file():
        try:
            js = json.loads(sub.read_text(encoding="utf-8"))
            info["submission_keys"] = sorted(js.keys()) if isinstance(js, dict) else None
            if isinstance(js, dict):
                info["submission_status_field"] = js.get("status")
                info["submission_claim_field"] = js.get("claim")
        except Exception as e:  # noqa: BLE001
            info["submission_parse_error"] = f"{type(e).__name__}: {e}"
    # required deliverable check (as of this snapshot)
    info["required_deliverables_present"] = {
        "README.md": info["has_README"],
        "submission.json": info["has_submission_json"],
        "runnable_script": len(info["py_scripts"]) > 0,
        "captured_output": len(info["json_outputs"]) > 0,
    }
    info["status_snapshot"] = (
        "empty" if len(files) == 0 else
        ("deliverable_set_complete" if all(info["required_deliverables_present"].values())
         else "partial_in_progress")
    )
    return info


def protected_scan():
    rows = []
    for base in PROTECTED:
        if not base.exists():
            rows.append({"path": str(base.relative_to(REPO)), "exists": False})
            continue
        recent = []
        total = 0
        newest_mtime = 0.0
        for root, dirs, files in os.walk(base):
            # prune .git etc. not present; still keep traversal bounded
            dirs[:] = [x for x in dirs if x not in (".git", "__pycache__")]
            for fn in files:
                p = Path(root) / fn
                try:
                    st = p.stat()
                except OSError:
                    continue
                total += 1
                newest_mtime = max(newest_mtime, st.st_mtime)
                if st.st_mtime >= CAMPAIGN_WINDOW_START.timestamp():
                    recent.append({
                        "path": p.relative_to(REPO).as_posix(),
                        "mtime": dt.datetime.fromtimestamp(st.st_mtime).strftime("%Y-%m-%d %H:%M:%S"),
                        "bytes": st.st_size,
                    })
        recent.sort(key=lambda r: r["mtime"])
        rows.append({
            "path": str(base.relative_to(REPO)),
            "exists": True,
            "regular_files_scanned": total,
            "newest_mtime": dt.datetime.fromtimestamp(newest_mtime).strftime("%Y-%m-%d %H:%M:%S"),
            "files_modified_at_or_after_launch_window": len(recent),
            "recent_sample": recent[:40],
        })
    return {
        "launch_window_start_local": CAMPAIGN_WINDOW_START.strftime("%Y-%m-%d %H:%M:%S"),
        "method": "filesystem mtime scan only (no git commands were run)",
        "paths": rows,
    }


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    inv = {
        "schema": "shannon-c7-gap-track-inventory-v1",
        "auditor_agent": "qd-p1-w23",
        "generated_at_local": time.strftime("%Y-%m-%d %H:%M:%S"),
        "pod1_dir": str(POD1.relative_to(REPO)),
        "auditor_dir": str(AGENT_DIR.relative_to(REPO)),
        "workers": [scan_worker(w) for w in WORKERS],
        "protected_path_scan": protected_scan(),
        "notes": [
            "The five worker directories are read-only inputs to this auditor.",
            "mtime evidence is informational and cannot attribute authorship.",
            "Protected-path scan is at the filesystem level; no git commands run.",
        ],
    }
    out = OUT_DIR / "gap_track_inventory.json"
    out.write_text(json.dumps(inv, indent=1) + "\n", encoding="utf-8")
    print("== audit_gap_track.py ==")
    print("generated:", inv["generated_at_local"], "| elapsed", round(time.time() - t0, 2), "s")
    for w in inv["workers"]:
        print(f"{w['agent']}: {w.get('status_snapshot')} files={w.get('num_files', 0)} "
              f"README={w.get('has_README')} submission={w.get('has_submission_json')} "
              f"hygiene_issues={w.get('hygiene_issues')}")
    for r in inv["protected_path_scan"]["paths"]:
        if r.get("exists"):
            print(f"protected {r['path']}: files={r['regular_files_scanned']} "
                  f"newest={r['newest_mtime']} recent={r['files_modified_at_or_after_launch_window']}")
        else:
            print(f"protected {r['path']}: MISSING")
    print("wrote", out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
