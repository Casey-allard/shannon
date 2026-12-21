#!/usr/bin/env python3
"""Deterministic, read-only stat audit for the campaign's protected paths.

The tool inspects the protected/read-only paths with os.lstat/os.listdir only.
It never opens a protected file for reading, never follows symlinks, and never
writes below a protected path. A snapshot records (path, type, size, mtime_ns)
for every protected root and every descendant directory/file/symlink, sorted
by relative path. `--check` walks the same paths and reports added, removed,
and changed entries without modifying anything.

Exit codes:
  0  success; for --check: no drift
  1  --check found drift (added/removed/changed/missing-root change)
  2  usage, validation, or filesystem error
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import posixpath
import stat
import subprocess
import sys
import tempfile
from pathlib import Path

SCHEMA = "protected_path_stat_audit/v1"
CHECK_SCHEMA = SCHEMA + "/check"
BASELINE_FILENAME = "protected_paths_baseline.json"

# Fixed audit list. Order is part of the baseline format.
PROTECTED_RELPATHS = (
    "ShannonC7",
    "papers",
    "RESULTS.md",
    "research/02_discovery_stages",
    "research/05_exact_theta_stages",
    "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament",
    "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough",
)

ENTRY_FIELDS = ("type", "size", "mtime_ns")
KINDS = ("dir", "file", "symlink", "other")
COUNT_KEY = {"dir": "dirs", "file": "files", "symlink": "symlinks", "other": "other"}
SNAPSHOT_KEYS = {
    "schema",
    "root",
    "protected_relpaths",
    "entry_count",
    "missing",
    "summary",
    "entries",
}


class AuditError(RuntimeError):
    """A deterministic audit failure (never silently ignored)."""


def _kind_from_mode(mode: int) -> str:
    if stat.S_ISDIR(mode):
        return "dir"
    if stat.S_ISREG(mode):
        return "file"
    if stat.S_ISLNK(mode):
        return "symlink"
    return "other"


def _validate_relpath(rel: str) -> None:
    if not isinstance(rel, str) or not rel:
        raise AuditError(f"invalid protected relative path: {rel!r}")
    if posixpath.isabs(rel) or posixpath.normpath(rel) != rel:
        raise AuditError(f"protected relative path is not normalized: {rel!r}")
    if rel == "." or ".." in rel.split("/"):
        raise AuditError(f"protected relative path escapes the root: {rel!r}")


def resolve_root(root_arg: str | None) -> Path:
    """Resolve the workspace root, or locate it from this script's location."""
    if root_arg is None:
        here = Path(__file__).resolve()
        for candidate in here.parents:
            if all(os.path.lexists(candidate / rel) for rel in PROTECTED_RELPATHS):
                return candidate.resolve()
        raise AuditError(
            "could not locate workspace root from script location; pass --root"
        )
    try:
        root = Path(root_arg).resolve(strict=True)
    except OSError as exc:
        raise AuditError(f"cannot resolve root {root_arg!r}: {exc}") from exc
    if not root.is_dir():
        raise AuditError(f"root is not a directory: {root}")
    return root


def _root_of(entry_path: str, relpaths=PROTECTED_RELPATHS) -> str:
    for rel in relpaths:
        if entry_path == rel or entry_path.startswith(rel + "/"):
            return rel
    raise AuditError(f"entry is outside the protected path list: {entry_path!r}")


def scan_protected(root: Path, relpaths=PROTECTED_RELPATHS):
    """Walk protected paths read-only with lstat/listdir; never follow symlinks."""
    root = Path(root).resolve(strict=True)
    entries: list[dict] = []
    missing: list[str] = []

    for rel in relpaths:
        _validate_relpath(rel)
        abs_path = os.path.join(os.fspath(root), rel)
        try:
            root_st = os.lstat(abs_path)
        except FileNotFoundError:
            missing.append(rel)
            continue
        except OSError as exc:
            raise AuditError(f"lstat failed for protected root {rel!r}: {exc}") from exc

        stack = [(abs_path, rel, root_st)]
        while stack:
            path_now, rel_now, st_now = stack.pop()
            kind = _kind_from_mode(st_now.st_mode)
            entries.append(
                {
                    "path": rel_now,
                    "type": kind,
                    "size": int(st_now.st_size),
                    "mtime_ns": int(st_now.st_mtime_ns),
                }
            )
            if kind != "dir":
                continue
            try:
                names = sorted(os.listdir(path_now))
            except OSError as exc:
                raise AuditError(f"listdir failed for {rel_now!r}: {exc}") from exc
            for name in reversed(names):
                child_abs = os.path.join(path_now, name)
                child_rel = rel_now + "/" + name
                try:
                    child_st = os.lstat(child_abs)
                except OSError as exc:
                    raise AuditError(f"lstat failed for {child_rel!r}: {exc}") from exc
                # Only real directories are pushed. Symlinks are recorded, not followed.
                stack.append((child_abs, child_rel, child_st))

    entries.sort(key=lambda item: item["path"])
    for prev, cur in zip(entries, entries[1:]):
        if prev["path"] == cur["path"]:
            raise AuditError(f"duplicate entry path during scan: {cur['path']!r}")
    missing_sorted = sorted(missing)
    if len(set(missing_sorted)) != len(missing_sorted):
        raise AuditError("duplicate missing-root entry during scan")
    return entries, missing_sorted


def build_summary(entries: list[dict], missing: list[str], relpaths=PROTECTED_RELPATHS) -> dict:
    """Derive the summary from entries so it is reproducible and checkable."""
    per = {}
    for rel in relpaths:
        per[rel] = {
            "protected_path": rel,
            "status": "missing" if rel in missing else "present",
            "entries": 0,
            "dirs": 0,
            "files": 0,
            "symlinks": 0,
            "other": 0,
            "files_bytes": 0,
            "mtime_ns_min": None,
            "mtime_ns_max": None,
        }
    totals = {
        "total_entries": 0,
        "dirs": 0,
        "files": 0,
        "symlinks": 0,
        "other": 0,
        "files_bytes": 0,
    }
    for entry in entries:
        rel = _root_of(entry["path"], relpaths)
        slot = per[rel]
        slot["entries"] += 1
        slot[COUNT_KEY[entry["type"]]] += 1
        totals["total_entries"] += 1
        totals[COUNT_KEY[entry["type"]]] += 1
        if entry["type"] == "file":
            slot["files_bytes"] += entry["size"]
            totals["files_bytes"] += entry["size"]
        mtime_ns = entry["mtime_ns"]
        if slot["mtime_ns_min"] is None or mtime_ns < slot["mtime_ns_min"]:
            slot["mtime_ns_min"] = mtime_ns
        if slot["mtime_ns_max"] is None or mtime_ns > slot["mtime_ns_max"]:
            slot["mtime_ns_max"] = mtime_ns
    result = dict(totals)
    result["per_protected_path"] = [per[rel] for rel in relpaths]
    return result


def build_snapshot(root: Path, relpaths=PROTECTED_RELPATHS) -> dict:
    root = Path(root).resolve(strict=True)
    entries, missing = scan_protected(root, relpaths)
    summary = build_summary(entries, missing, relpaths)
    return {
        "schema": SCHEMA,
        "root": str(root),
        "protected_relpaths": list(relpaths),
        "entry_count": len(entries),
        "missing": missing,
        "summary": summary,
        "entries": entries,
    }


def dumps_json(obj) -> str:
    """Canonical deterministic JSON text."""
    return (
        json.dumps(
            obj,
            sort_keys=True,
            indent=2,
            ensure_ascii=False,
            separators=(",", ": "),
        )
        + "\n"
    )


def _is_within(target: Path, parent: Path) -> bool:
    return target == parent or parent in target.parents


def assert_safe_output(root: Path, target: Path) -> None:
    """Refuse to write anywhere inside a protected path."""
    root = Path(root).resolve(strict=True)
    target_resolved = Path(target).resolve(strict=False)
    for rel in PROTECTED_RELPATHS:
        protected = (root / rel).resolve(strict=False)
        if _is_within(target_resolved, protected):
            raise AuditError(
                f"refusing to write inside protected path {protected}: {target_resolved}"
            )


def write_text_output(root: Path, target: Path, text: str) -> Path:
    target = Path(target)
    assert_safe_output(root, target)
    target.parent.mkdir(parents=True, exist_ok=True)
    with open(target, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(text)
    return target.resolve()


def write_json_output(root: Path, target: Path, obj) -> Path:
    return write_text_output(root, target, dumps_json(obj))


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while True:
            chunk = handle.read(1024 * 1024)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def load_baseline(path: Path) -> dict:
    try:
        with open(path, "r", encoding="utf-8") as handle:
            return json.load(handle)
    except OSError as exc:
        raise AuditError(f"cannot read baseline {path}: {exc}") from exc
    except json.JSONDecodeError as exc:
        raise AuditError(f"baseline is not valid JSON ({path}): {exc}") from exc


def validate_snapshot(obj: dict, label: str = "baseline") -> None:
    """Validate schema, sorting, coverage, entry_count, and derived summary."""
    if not isinstance(obj, dict):
        raise AuditError(f"{label}: top-level value is not an object")
    if set(obj.keys()) != SNAPSHOT_KEYS:
        raise AuditError(
            f"{label}: unexpected top-level keys {sorted(obj.keys())!r}"
        )
    if obj["schema"] != SCHEMA:
        raise AuditError(f"{label}: schema mismatch: {obj['schema']!r}")
    if obj["protected_relpaths"] != list(PROTECTED_RELPATHS):
        raise AuditError(f"{label}: protected_relpaths do not match the fixed audit list")
    if not isinstance(obj["root"], str) or not posixpath.isabs(obj["root"]):
        raise AuditError(f"{label}: root must be an absolute path string")
    entry_count = obj["entry_count"]
    if not isinstance(entry_count, int) or isinstance(entry_count, bool):
        raise AuditError(f"{label}: entry_count must be an integer")

    missing = obj["missing"]
    if not isinstance(missing, list) or not all(isinstance(x, str) for x in missing):
        raise AuditError(f"{label}: missing must be a list of strings")
    if missing != sorted(set(missing)):
        raise AuditError(f"{label}: missing must be sorted and unique")
    if not set(missing) <= set(PROTECTED_RELPATHS):
        raise AuditError(f"{label}: missing contains an unknown protected path")

    entries = obj["entries"]
    if not isinstance(entries, list):
        raise AuditError(f"{label}: entries must be a list")
    if entry_count != len(entries):
        raise AuditError(f"{label}: entry_count does not match len(entries)")

    previous_path = None
    seen = set()
    for index, entry in enumerate(entries):
        if not isinstance(entry, dict) or set(entry.keys()) != set(ENTRY_FIELDS) | {"path"}:
            raise AuditError(f"{label}: entries[{index}] has unexpected keys")
        path = entry["path"]
        if not isinstance(path, str) or not path:
            raise AuditError(f"{label}: entries[{index}].path must be a non-empty string")
        if posixpath.isabs(path) or posixpath.normpath(path) != path:
            raise AuditError(f"{label}: invalid entry path {path!r}")
        _root_of(path, PROTECTED_RELPATHS)  # raises if outside the audit list
        if previous_path is not None and path == previous_path:
            raise AuditError(f"{label}: duplicate entry path {path!r}")
        if previous_path is not None and path < previous_path:
            raise AuditError(f"{label}: entries are not sorted by path at {path!r}")
        previous_path = path
        seen.add(path)
        if entry["type"] not in KINDS:
            raise AuditError(f"{label}: invalid type for {path!r}: {entry['type']!r}")
        for field, low_bound in (("size", 0), ("mtime_ns", None)):
            value = entry[field]
            if not isinstance(value, int) or isinstance(value, bool):
                raise AuditError(f"{label}: {field} for {path!r} must be an integer")
            if low_bound is not None and value < low_bound:
                raise AuditError(f"{label}: {field} for {path!r} must be >= {low_bound}")

    for rel in PROTECTED_RELPATHS:
        descendants = [p for p in seen if p == rel or p.startswith(rel + "/")]
        if rel in missing:
            if descendants:
                raise AuditError(
                    f"{label}: path {rel!r} is listed missing but has {len(descendants)} entries"
                )
        elif rel not in seen:
            raise AuditError(f"{label}: present protected root {rel!r} has no root entry")

    expected_summary = build_summary(entries, missing, PROTECTED_RELPATHS)
    if obj["summary"] != expected_summary:
        raise AuditError(f"{label}: summary does not match entries")


def diff_snapshots(base: dict, current: dict) -> dict:
    base_map = {entry["path"]: entry for entry in base["entries"]}
    cur_map = {entry["path"]: entry for entry in current["entries"]}
    added_paths = sorted(set(cur_map) - set(base_map))
    removed_paths = sorted(set(base_map) - set(cur_map))

    changed = []
    for path in sorted(set(base_map) & set(cur_map)):
        old = base_map[path]
        new = cur_map[path]
        fields = [field for field in ENTRY_FIELDS if old[field] != new[field]]
        if fields:
            changed.append(
                {
                    "path": path,
                    "fields": fields,
                    "old": {field: old[field] for field in ENTRY_FIELDS},
                    "new": {field: new[field] for field in ENTRY_FIELDS},
                }
            )

    missing_added = sorted(set(current["missing"]) - set(base["missing"]))
    missing_removed = sorted(set(base["missing"]) - set(current["missing"]))
    clean = not (
        added_paths or removed_paths or changed or missing_added or missing_removed
    )
    return {
        "clean": clean,
        "counts": {
            "baseline_entries": len(base["entries"]),
            "current_entries": len(current["entries"]),
            "added": len(added_paths),
            "removed": len(removed_paths),
            "changed": len(changed),
            "missing_roots_added": len(missing_added),
            "missing_roots_removed": len(missing_removed),
        },
        "missing_roots_added": missing_added,
        "missing_roots_removed": missing_removed,
        "added": [cur_map[path] for path in added_paths],
        "removed": [base_map[path] for path in removed_paths],
        "changed": changed,
    }


def format_summary_human(snapshot: dict, baseline_path: str, baseline_sha256: str) -> str:
    summary = snapshot["summary"]
    lines = [
        "protected-path stat audit baseline summary",
        f"baseline: {baseline_path}",
        f"baseline_sha256: {baseline_sha256}",
        f"root: {snapshot['root']}",
        f"schema: {snapshot['schema']}",
        f"protected_paths: {len(snapshot['protected_relpaths'])}",
        f"total_entries: {summary['total_entries']}",
        f"dirs: {summary['dirs']}",
        f"files: {summary['files']}",
        f"symlinks: {summary['symlinks']}",
        f"other: {summary['other']}",
        f"files_bytes: {summary['files_bytes']}",
        f"missing_roots: {json.dumps(snapshot['missing'], ensure_ascii=False)}",
        "per protected path:",
    ]
    for row in summary["per_protected_path"]:
        if row["status"] == "present":
            mtime_ns = f"[{row['mtime_ns_min']},{row['mtime_ns_max']}]"
        else:
            mtime_ns = "n/a"
        lines.append(
            f"  [{row['status']}] {row['protected_path']}: "
            f"entries={row['entries']} dirs={row['dirs']} files={row['files']} "
            f"symlinks={row['symlinks']} other={row['other']} "
            f"files_bytes={row['files_bytes']} mtime_ns_range={mtime_ns}"
        )
    return "\n".join(lines) + "\n"


def format_check_human(report: dict) -> str:
    summary = report["summary"]
    counts = report["counts"]
    lines = [
        "protected-path stat audit check",
        f"root: {report['root']}",
        f"baseline: {report['baseline_path']}",
        f"baseline_sha256: {report['baseline_sha256']}",
        f"schema: {report['schema']}",
        f"protected_paths: {len(PROTECTED_RELPATHS)}",
        f"baseline_entries: {counts['baseline_entries']}",
        f"current_entries: {counts['current_entries']}",
        f"current_summary: dirs={summary['dirs']} files={summary['files']} "
        f"symlinks={summary['symlinks']} other={summary['other']} "
        f"files_bytes={summary['files_bytes']}",
        f"added: {counts['added']}",
        f"removed: {counts['removed']}",
        f"changed: {counts['changed']}",
        f"missing_roots_added: {json.dumps(report['missing_roots_added'], ensure_ascii=False)}",
        f"missing_roots_removed: {json.dumps(report['missing_roots_removed'], ensure_ascii=False)}",
    ]
    for entry in report["added"]:
        lines.append(
            f"ADDED {entry['path']} type={entry['type']} "
            f"size={entry['size']} mtime_ns={entry['mtime_ns']}"
        )
    for entry in report["removed"]:
        lines.append(
            f"REMOVED {entry['path']} type={entry['type']} "
            f"size={entry['size']} mtime_ns={entry['mtime_ns']}"
        )
    for change in report["changed"]:
        details = "; ".join(
            f"{field}: {change['old'][field]} -> {change['new'][field]}"
            for field in change["fields"]
        )
        lines.append(
            f"CHANGED {change['path']} fields={','.join(change['fields'])} {details}"
        )
    lines.append("STATUS: CLEAN" if report["clean"] else "STATUS: DRIFT")
    return "\n".join(lines) + "\n"


def _run_cli(root: Path, *args: str) -> subprocess.CompletedProcess:
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["CUDA_VISIBLE_DEVICES"] = ""
    return subprocess.run(
        [
            sys.executable,
            "-B",
            "-W",
            "error",
            str(Path(__file__).resolve()),
            "--root",
            str(root),
            *args,
        ],
        capture_output=True,
        text=True,
        encoding="utf-8",
        env=env,
    )


def run_selftest() -> int:
    """End-to-end deterministic self-test in a private temporary directory."""
    passed: list[str] = []

    def ok(name: str, condition: bool, detail: str = "") -> None:
        if not condition:
            raise AuditError(f"selftest failed: {name}" + (f" ({detail})" if detail else ""))
        passed.append(name)
        print(f"PASS {name}")

    with tempfile.TemporaryDirectory(prefix="protected_path_audit_selftest_") as tmp:
        root = Path(tmp).resolve()
        for rel in PROTECTED_RELPATHS:
            target = root / rel
            if rel == "RESULTS.md":
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_text("results fixture\n", encoding="utf-8")
            else:
                target.mkdir(parents=True, exist_ok=True)
                (target / "f.txt").write_text(f"fixture for {rel}\n", encoding="utf-8")
        (root / "papers" / "sub").mkdir()
        (root / "papers" / "sub" / "g.txt").write_text("nested fixture\n", encoding="utf-8")

        # Fixed fixture timestamps, set deepest-first so directory mtimes stick.
        fixture_paths = sorted(
            (p for p in root.rglob("*") if not any(part == "baseline.json" for part in p.parts)),
            key=lambda p: len(p.parts),
            reverse=True,
        )
        for index, path in enumerate(fixture_paths):
            stamp = 1_700_000_000_000_000_000 + index * 1_000_000
            os.utime(path, ns=(stamp, stamp), follow_symlinks=False)

        snap1 = build_snapshot(root)
        snap2 = build_snapshot(root)
        text1 = dumps_json(snap1)
        text2 = dumps_json(snap2)
        ok("snapshot-byte-deterministic", text1 == text2)
        paths = [entry["path"] for entry in snap1["entries"]]
        ok("snapshot-sorted-unique", paths == sorted(paths) and len(paths) == len(set(paths)))
        types = {entry["type"] for entry in snap1["entries"]}
        ok(
            "snapshot-includes-dirs-files-roots",
            {"dir", "file"} <= types
            and all(rel in paths for rel in PROTECTED_RELPATHS)
            and "papers/sub/g.txt" in paths,
        )
        validate_snapshot(snap1, "selftest-snapshot")
        ok("snapshot-validate-roundtrip", True)

        baseline_path = root / BASELINE_FILENAME
        proc = _run_cli(root, "--snapshot", str(baseline_path))
        ok("cli-snapshot-exit-0", proc.returncode == 0 and baseline_path.is_file(), proc.stderr.strip())
        baseline_sha = sha256_file(baseline_path)
        loaded = load_baseline(baseline_path)
        validate_snapshot(loaded, "selftest-baseline")
        ok("cli-snapshot-valid-baseline", loaded["entry_count"] == snap1["entry_count"])

        proc = _run_cli(root, "--check", "--baseline", str(baseline_path))
        ok(
            "cli-check-clean-exit-0",
            proc.returncode == 0 and "STATUS: CLEAN" in proc.stdout,
            proc.stderr.strip() or proc.stdout[-200:],
        )
        proc = _run_cli(root, "--summary", "--baseline", str(baseline_path))
        ok(
            "cli-summary-exit-0",
            proc.returncode == 0
            and "protected-path stat audit baseline summary" in proc.stdout
            and baseline_sha in proc.stdout,
            proc.stderr.strip(),
        )

        guarded = False
        try:
            write_json_output(root, root / "papers" / "should_not_exist.json", {})
        except AuditError:
            guarded = True
        ok(
            "guard-refuses-write-inside-protected",
            guarded and not (root / "papers" / "should_not_exist.json").exists(),
        )

        tampered = json.loads(dumps_json(loaded))
        tampered["entries"][0]["size"] += 1
        tampered_rejected = False
        try:
            validate_snapshot(tampered, "tampered")
        except AuditError:
            tampered_rejected = True
        ok("validate-rejects-tampered-entry", tampered_rejected)

        # Drift fixture: one changed file, one added file, one removed file,
        # one added symlink (must not be followed), one type change, one dir mtime.
        changed_file = root / "ShannonC7" / "f.txt"
        old_stat = os.lstat(changed_file)
        changed_file.write_text("changed fixture with more bytes\n", encoding="utf-8")
        os.utime(
            changed_file,
            ns=(old_stat.st_atime_ns, old_stat.st_mtime_ns + 1_000_000_123),
        )
        added_file = root / "papers" / "new.txt"
        added_file.write_text("new fixture\n", encoding="utf-8")
        (root / "research" / "02_discovery_stages" / "f.txt").unlink()
        symlink_path = root / "research" / "05_exact_theta_stages" / "link"
        os.symlink("../nonexistent_target", symlink_path)
        results_path = root / "RESULTS.md"
        results_path.unlink()
        results_path.mkdir()

        report_path = root / "check_report.json"
        proc = _run_cli(
            root,
            "--check",
            "--baseline",
            str(baseline_path),
            "--json-report",
            str(report_path),
        )
        ok(
            "check-detects-drift-exit-1",
            proc.returncode == 1 and "STATUS: DRIFT" in proc.stdout and report_path.is_file(),
            proc.stderr.strip() or proc.stdout[-200:],
        )
        report = load_baseline(report_path)
        added_paths = {entry["path"] for entry in report["added"]}
        removed_paths = {entry["path"] for entry in report["removed"]}
        changed_by_path = {entry["path"]: entry for entry in report["changed"]}
        ok(
            "check-detects-added",
            {"papers/new.txt", "research/05_exact_theta_stages/link"} <= added_paths,
            repr(sorted(added_paths)),
        )
        ok(
            "check-detects-removed",
            "research/02_discovery_stages/f.txt" in removed_paths,
            repr(sorted(removed_paths)),
        )
        ok(
            "check-detects-file-size-mtime",
            set(changed_by_path.get("ShannonC7/f.txt", {}).get("fields", []))
            == {"size", "mtime_ns"},
            repr(changed_by_path.get("ShannonC7/f.txt")),
        )
        ok(
            "check-detects-type-change",
            "type" in changed_by_path.get("RESULTS.md", {}).get("fields", []),
            repr(changed_by_path.get("RESULTS.md")),
        )
        ok(
            "check-detects-dir-mtime",
            "mtime_ns" in changed_by_path.get("papers", {}).get("fields", []),
            repr(changed_by_path.get("papers")),
        )

        proc = _run_cli(root, "--snapshot", str(baseline_path))
        ok("cli-snapshot-updated-exit-0", proc.returncode == 0, proc.stderr.strip())
        proc = _run_cli(root, "--check", "--baseline", str(baseline_path))
        ok(
            "cli-check-clean-after-update",
            proc.returncode == 0 and "STATUS: CLEAN" in proc.stdout,
            proc.stderr.strip() or proc.stdout[-200:],
        )

    print(f"SELFTEST: {len(passed)}/{len(passed)} PASS")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Deterministic read-only stat audit for protected campaign paths "
            "(path/type/size/mtime_ns; lstat only, symlinks never followed)."
        )
    )
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "--snapshot",
        metavar="OUT_JSON",
        help="walk protected paths read-only and write a deterministic baseline JSON",
    )
    mode.add_argument(
        "--check",
        action="store_true",
        help="walk protected paths and report added/removed/changed entries vs baseline",
    )
    mode.add_argument(
        "--summary",
        action="store_true",
        help="print the captured baseline summary without walking the tree",
    )
    mode.add_argument(
        "--selftest",
        action="store_true",
        help="run deterministic self-tests in a private temporary directory",
    )
    parser.add_argument(
        "--root",
        default=None,
        help="workspace root (default: located by walking up from this script)",
    )
    parser.add_argument(
        "--baseline",
        default=None,
        help=(
            "baseline JSON for --check/--summary "
            f"(default: {BASELINE_FILENAME} beside this script)"
        ),
    )
    parser.add_argument(
        "--json-report",
        default=None,
        metavar="OUT_JSON",
        help="with --check: also write the full machine-readable diff report",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    default_baseline = Path(__file__).resolve().parent / BASELINE_FILENAME

    try:
        if args.selftest:
            if args.root is not None or args.baseline is not None or args.json_report is not None:
                parser.error("--selftest takes no --root/--baseline/--json-report")
            return run_selftest()

        if args.snapshot is not None:
            if args.baseline is not None or args.json_report is not None:
                parser.error("--snapshot does not take --baseline/--json-report")
            root = resolve_root(args.root)
            snapshot = build_snapshot(root)
            out_path = write_json_output(root, Path(args.snapshot), snapshot)
            digest = sha256_file(out_path)
            print(f"wrote baseline: {out_path}")
            sys.stdout.write(format_summary_human(snapshot, str(out_path), digest))
            return 0

        baseline_path = Path(args.baseline) if args.baseline is not None else default_baseline

        if args.summary:
            if args.json_report is not None:
                parser.error("--json-report is only valid with --check")
            if not baseline_path.is_file():
                raise AuditError(f"baseline does not exist: {baseline_path}")
            baseline = load_baseline(baseline_path)
            validate_snapshot(baseline, "baseline")
            digest = sha256_file(baseline_path)
            sys.stdout.write(format_summary_human(baseline, str(baseline_path.resolve()), digest))
            return 0

        # --check
        root = resolve_root(args.root)
        if not baseline_path.is_file():
            raise AuditError(f"baseline does not exist: {baseline_path}")
        baseline_sha = sha256_file(baseline_path)
        baseline = load_baseline(baseline_path)
        validate_snapshot(baseline, "baseline")
        if baseline["root"] != str(root):
            raise AuditError(
                f"baseline root mismatch: baseline={baseline['root']!r} current={str(root)!r}"
            )
        current = build_snapshot(root)
        diff = diff_snapshots(baseline, current)
        report = {
            "schema": CHECK_SCHEMA,
            "root": str(root),
            "baseline_path": str(baseline_path.resolve()),
            "baseline_sha256": baseline_sha,
            "clean": diff["clean"],
            "counts": diff["counts"],
            "summary": current["summary"],
            "missing_roots_added": diff["missing_roots_added"],
            "missing_roots_removed": diff["missing_roots_removed"],
            "added": diff["added"],
            "removed": diff["removed"],
            "changed": diff["changed"],
        }
        if args.json_report is not None:
            write_json_output(root, Path(args.json_report), report)
        sys.stdout.write(format_check_human(report))
        return 0 if report["clean"] else 1
    except AuditError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
