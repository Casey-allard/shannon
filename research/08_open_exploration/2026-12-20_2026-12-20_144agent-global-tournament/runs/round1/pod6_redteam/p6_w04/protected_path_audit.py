#!/usr/bin/env python3
"""Lightweight read-only audit verifying protected paths match HEAD blob hashes.

Checks:
  - ShannonC7/
  - papers/
  - RESULTS.md
  - research/02_discovery_stages/

Uses read-only git commands only (`rev-parse`, `ls-tree`, `hash-object`,
`ls-files`) and never modifies repository state. Exits 0 if and only if every
tracked file under those paths exists with matching git blob SHA-1 and mode
(100644/100755) and there are no untracked files under those paths.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import stat
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

PROTECTED_PATHS = (
    "ShannonC7/",
    "papers/",
    "RESULTS.md",
    "research/02_discovery_stages/",
)


def _git_run(repo_root: Path, args: list[str], *, input_text: str | None = None) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return subprocess.run(
        ["git", "-C", str(repo_root), *args],
        input=input_text,
        capture_output=True,
        text=True,
        check=False,
        env=env,
    )


def _detect_repo_root(start: Path) -> Path:
    proc = _git_run(start, ["rev-parse", "--show-toplevel"])
    if proc.returncode != 0:
        raise RuntimeError(f"cannot locate git root from {start}: {proc.stderr.strip()}")
    return Path(proc.stdout.strip()).resolve()


def _parse_ls_tree(output: str) -> list[tuple[str, str, str]]:
    """Return sorted list of (mode, blob_sha1, rel_path) from `git ls-tree -r`."""
    entries: list[tuple[str, str, str]] = []
    for line in output.splitlines():
        if not line:
            continue
        meta, rel_path = line.split("\t", 1)
        mode, obj_type, sha1 = meta.split(" ", 2)
        if obj_type != "blob":
            entries.append((f"{mode}:{obj_type}", sha1, rel_path))
        else:
            entries.append((mode, sha1, rel_path))
    entries.sort(key=lambda item: item[2])
    return entries


def _hash_working_files(repo_root: Path, rel_paths: list[str]) -> dict[str, str]:
    if not rel_paths:
        return {}
    proc = _git_run(
        repo_root,
        ["hash-object", "--stdin-paths"],
        input_text="\n".join(rel_paths) + "\n",
    )
    if proc.returncode != 0:
        raise RuntimeError(f"git hash-object failed: {proc.stderr.strip()}")
    hashes = proc.stdout.splitlines()
    if len(hashes) != len(rel_paths):
        raise RuntimeError(f"hash-object count mismatch: expected {len(rel_paths)}, got {len(hashes)}")
    return dict(zip(rel_paths, hashes))


def compare_tree_entries(
    repo_root: Path,
    entries: list[tuple[str, str, str]],
    untracked: list[str],
    ignored: list[str] | None = None,
) -> dict:
    """Compare expected (mode, blob_sha1, rel_path) entries against disk state."""
    existing_paths: list[str] = []
    missing: list[str] = []
    non_regular: list[dict[str, str]] = []
    mode_mismatches: list[dict[str, str]] = []
    unsupported_tree_entries: list[dict[str, str]] = []

    for mode, expected_sha, rel_path in entries:
        if ":" in mode:
            unsupported_tree_entries.append({"path": rel_path, "mode": mode, "expected_sha1": expected_sha})
            continue
        full = repo_root / rel_path
        try:
            st = os.lstat(full)
        except FileNotFoundError:
            missing.append(rel_path)
            continue
        if mode == "120000":
            if not stat.S_ISLNK(st.st_mode):
                mode_mismatches.append({"path": rel_path, "expected_mode": mode, "actual_mode": oct(stat.S_IMODE(st.st_mode))})
                continue
            target = os.readlink(full).encode("utf-8", errors="surrogateescape")
            actual_sha = hashlib.sha1(f"blob {len(target)}\0".encode("ascii") + target).hexdigest()
            if actual_sha != expected_sha:
                non_regular.append({"path": rel_path, "expected_sha1": expected_sha, "actual_sha1": actual_sha})
            continue
        if not stat.S_ISREG(st.st_mode):
            non_regular.append({"path": rel_path, "expected_mode": mode, "actual_kind": oct(stat.S_IFMT(st.st_mode))})
            continue
        actual_exec = bool(st.st_mode & stat.S_IXUSR)
        expected_exec = mode == "100755"
        if mode in {"100644", "100755"} and actual_exec != expected_exec:
            mode_mismatches.append(
                {
                    "path": rel_path,
                    "expected_mode": mode,
                    "actual_mode": "100755" if actual_exec else "100644",
                }
            )
        existing_paths.append(rel_path)

    actual_hashes = _hash_working_files(repo_root, existing_paths)
    hash_mismatches: list[dict[str, str]] = []
    matched = 0
    for mode, expected_sha, rel_path in entries:
        if rel_path not in actual_hashes:
            continue
        actual_sha = actual_hashes[rel_path]
        if actual_sha != expected_sha:
            hash_mismatches.append(
                {
                    "path": rel_path,
                    "expected_sha1": expected_sha,
                    "actual_sha1": actual_sha,
                }
            )
        else:
            matched += 1

    ignored_list = sorted(ignored or [])
    untracked_list = sorted(untracked)
    passed = (
        not missing
        and not non_regular
        and not mode_mismatches
        and not hash_mismatches
        and not unsupported_tree_entries
        and not untracked_list
    )

    digest = hashlib.sha256()
    for mode, sha1, rel_path in entries:
        digest.update(f"{mode} {sha1} {rel_path}\n".encode("utf-8"))

    return {
        "passed": passed,
        "tracked_file_count": len(entries),
        "matched_blob_count": matched,
        "missing": missing,
        "non_regular": non_regular,
        "mode_mismatches": mode_mismatches,
        "hash_mismatches": hash_mismatches,
        "unsupported_tree_entries": unsupported_tree_entries,
        "untracked": untracked_list,
        "ignored": ignored_list,
        "manifest_sha256": digest.hexdigest(),
    }


def audit_protected_paths(repo_root: Path, paths: tuple[str, ...] = PROTECTED_PATHS) -> dict:
    head_proc = _git_run(repo_root, ["rev-parse", "HEAD"])
    if head_proc.returncode != 0:
        raise RuntimeError(f"git rev-parse HEAD failed: {head_proc.stderr.strip()}")
    head_commit = head_proc.stdout.strip()

    tree_proc = _git_run(repo_root, ["ls-tree", "-r", "HEAD", "--", *paths])
    if tree_proc.returncode != 0:
        raise RuntimeError(f"git ls-tree failed: {tree_proc.stderr.strip()}")
    entries = _parse_ls_tree(tree_proc.stdout)

    untracked_proc = _git_run(repo_root, ["ls-files", "--others", "--exclude-standard", "--", *paths])
    if untracked_proc.returncode != 0:
        raise RuntimeError(f"git ls-files untracked failed: {untracked_proc.stderr.strip()}")
    untracked = [line for line in untracked_proc.stdout.splitlines() if line]

    ignored_proc = _git_run(repo_root, ["ls-files", "--others", "--ignored", "--exclude-standard", "--", *paths])
    if ignored_proc.returncode != 0:
        raise RuntimeError(f"git ls-files ignored failed: {ignored_proc.stderr.strip()}")
    ignored = [line for line in ignored_proc.stdout.splitlines() if line]

    summary = compare_tree_entries(repo_root, entries, untracked, ignored)

    per_path: dict[str, dict[str, int | str]] = {}
    for p in paths:
        prefix = p
        sub_entries = [e for e in entries if (e[2] == prefix if not prefix.endswith("/") else e[2].startswith(prefix))]
        sub_digest = hashlib.sha256()
        for mode, sha1, rel_path in sub_entries:
            sub_digest.update(f"{mode} {sha1} {rel_path}\n".encode("utf-8"))
        sub_missing = [x for x in summary["missing"] if (x == prefix if not prefix.endswith("/") else x.startswith(prefix))]
        sub_hash_mm = [x for x in summary["hash_mismatches"] if (x["path"] == prefix if not prefix.endswith("/") else x["path"].startswith(prefix))]
        sub_mode_mm = [x for x in summary["mode_mismatches"] if (x["path"] == prefix if not prefix.endswith("/") else x["path"].startswith(prefix))]
        sub_untracked = [x for x in summary["untracked"] if (x == prefix if not prefix.endswith("/") else x.startswith(prefix))]
        sub_ignored = [x for x in summary["ignored"] if (x == prefix if not prefix.endswith("/") else x.startswith(prefix))]
        per_path[p] = {
            "tracked_files": len(sub_entries),
            "missing": len(sub_missing),
            "hash_mismatches": len(sub_hash_mm),
            "mode_mismatches": len(sub_mode_mm),
            "untracked": len(sub_untracked),
            "ignored": len(sub_ignored),
            "tree_manifest_sha256": sub_digest.hexdigest(),
        }

    return {
        "checked_at_utc": datetime.now(timezone.utc).isoformat(),
        "repo_root": str(repo_root),
        "head_commit": head_commit,
        "protected_paths": list(paths),
        "per_path": per_path,
        **summary,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", help="repository root (defaults to git toplevel from script location)")
    parser.add_argument("--json-out", help="optional path to write JSON report")
    parser.add_argument("--path", action="append", dest="paths", help="override protected paths (repeatable)")
    args = parser.parse_args(argv)

    repo_root = Path(args.repo_root).resolve() if args.repo_root else _detect_repo_root(Path(__file__).resolve().parent)
    paths = tuple(args.paths) if args.paths else PROTECTED_PATHS
    result = audit_protected_paths(repo_root, paths)
    text = json.dumps(result, indent=2, sort_keys=True)
    if args.json_out:
        out_path = Path(args.json_out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
