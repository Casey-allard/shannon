#!/usr/bin/env python3
"""Read-only verification script for ShannonC7/ audit by p5_w02.

Checks:
1. Zero modified, staged, or untracked files under ShannonC7/ (via git status & git diff).
2. Exact SHA-256 hashes, line counts, byte sizes, and imports match shannonc7_inventory.json.
3. Exact set of public declarations (name, kind, line number, universe params) matches source.
4. Zero forbidden kernel-bypass tokens (sorry, admit, native_decide, partial, axiom) in code.
5. Writes structured JSON results to output.json in the same directory.
"""

from __future__ import annotations

import hashlib
import json
import pathlib
import re
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
# Walk up to repo root (contains ShannonC7/)
REPO_ROOT = next(p for p in [HERE, *HERE.parents] if (p / "ShannonC7").is_dir())
INVENTORY_PATH = HERE / "shannonc7_inventory.json"
OUTPUT_PATH = HERE / "output.json"

DECL_RE = re.compile(
    r"^(?:(private)\s+)?"
    r"(?:(noncomputable)\s+)?"
    r"(def|theorem|lemma|structure|instance|abbrev|class|inductive|axiom)\s+"
    r"([A-Za-z0-9_'.]+?)(\.\{[^}]+\})?(?=\s|:|\(|\{|\[|$)"
)
FORBIDDEN_TOKENS = ("sorry", "admit", "native_decide", "partial", "axiom")


def strip_lean_comments(text: str) -> str:
    cleaned = text
    while True:
        nxt = re.sub(r"/-(?:(?!/-).)*?-/", " ", cleaned, flags=re.S)
        if nxt == cleaned:
            break
        cleaned = nxt
    cleaned = re.sub(r"--[^\n]*", "", cleaned)
    return cleaned


def run_git(args: list[str]) -> str:
    proc = subprocess.run(
        ["git", *args],
        cwd=REPO_ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    return proc.stdout


def main() -> int:
    inventory = json.loads(INVENTORY_PATH.read_text(encoding="utf-8"))

    # 1. Check ShannonC7/ is completely clean / unmodified
    status_out = run_git(["status", "--porcelain", "--", "ShannonC7/"])
    diff_out = run_git(["diff", "--name-only", "--", "ShannonC7/"])
    diff_cached_out = run_git(["diff", "--cached", "--name-only", "--", "ShannonC7/"])
    git_head = run_git(["rev-parse", "HEAD"]).strip()

    modified_entries = [line for line in status_out.splitlines() if line.strip()]
    shannonc7_clean = (
        len(modified_entries) == 0
        and len(diff_out.strip()) == 0
        and len(diff_cached_out.strip()) == 0
    )

    # 2-4. Verify each audited file against shannonc7_inventory.json
    file_checks = []
    mismatches = []
    total_public_verified = 0
    total_private_verified = 0
    total_forbidden = {tok: 0 for tok in FORBIDDEN_TOKENS}

    for mod in inventory["modules"]:
        rel_path = mod["path"]
        abs_path = REPO_ROOT / rel_path
        raw_bytes = abs_path.read_bytes()
        text = raw_bytes.decode("utf-8")
        lines = text.splitlines()

        actual_sha256 = hashlib.sha256(raw_bytes).hexdigest()
        actual_lines = len(lines)
        actual_bytes = len(raw_bytes)

        # Parse declarations directly from source
        actual_pub = []
        actual_priv = []
        for idx, line in enumerate(lines, 1):
            m = DECL_RE.match(line)
            if not m:
                continue
            priv, noncomp, kind, name, univ = m.groups()
            if priv:
                actual_priv.append(name)
            else:
                actual_pub.append((name, kind, idx, bool(noncomp), univ))

        expected_pub = [
            (d["name"], d["kind"], d["line"], d["noncomputable"], d["universe_params"])
            for d in mod["public_declarations"]
        ]

        # Check forbidden tokens outside comments
        cleaned = strip_lean_comments(text)
        token_counts = {
            tok: len(re.findall(rf"\b{tok}\b", cleaned)) for tok in FORBIDDEN_TOKENS
        }
        for tok, cnt in token_counts.items():
            total_forbidden[tok] += cnt

        hash_ok = actual_sha256 == mod["sha256"]
        size_ok = actual_bytes == mod["bytes"] and actual_lines == mod["lines"]
        decls_ok = actual_pub == expected_pub and actual_priv == mod["private_declarations"]
        hygiene_ok = all(v == 0 for v in token_counts.values())

        if not (hash_ok and size_ok and decls_ok and hygiene_ok):
            mismatches.append(
                {
                    "path": rel_path,
                    "hash_ok": hash_ok,
                    "size_ok": size_ok,
                    "decls_ok": decls_ok,
                    "hygiene_ok": hygiene_ok,
                }
            )

        total_public_verified += len(actual_pub)
        total_private_verified += len(actual_priv)

        file_checks.append(
            {
                "path": rel_path,
                "sha256_match": hash_ok,
                "lines": actual_lines,
                "bytes": actual_bytes,
                "public_count": len(actual_pub),
                "private_count": len(actual_priv),
                "decls_match_inventory": decls_ok,
                "forbidden_code_tokens": token_counts,
            }
        )

    # 5. Also verify total file count in ShannonC7/ is unchanged (read-only info)
    all_shannon_files = sorted(
        str(p.relative_to(REPO_ROOT))
        for p in (REPO_ROOT / "ShannonC7").rglob("*")
        if p.is_file()
    )

    all_ok = (
        shannonc7_clean
        and len(mismatches) == 0
        and total_public_verified == inventory["summary"]["total_public_declarations"]
        and total_private_verified == inventory["summary"]["total_private_declarations"]
        and all(v == 0 for v in total_forbidden.values())
    )

    result = {
        "agent": "p5_w02",
        "pod": "pod5_lean",
        "check_passed": all_ok,
        "git_head": git_head,
        "inventory_git_head_match": git_head == inventory["git_head"],
        "shannonc7_clean": shannonc7_clean,
        "shannonc7_modified_or_untracked": modified_entries,
        "shannonc7_total_files_present": len(all_shannon_files),
        "audited_file_count": len(file_checks),
        "total_public_declarations_verified": total_public_verified,
        "total_private_declarations_verified": total_private_verified,
        "total_forbidden_code_tokens": total_forbidden,
        "mismatches": mismatches,
        "file_checks": file_checks,
    }

    OUTPUT_PATH.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"check_passed={all_ok} shannonc7_clean={shannonc7_clean} "
          f"files={len(file_checks)} pub={total_public_verified} priv={total_private_verified} "
          f"mismatches={len(mismatches)} forbidden={total_forbidden}")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
