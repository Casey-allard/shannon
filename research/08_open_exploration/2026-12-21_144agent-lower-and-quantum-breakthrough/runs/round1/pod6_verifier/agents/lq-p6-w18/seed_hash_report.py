#!/usr/bin/env python3
"""Verify campaign seed SHA-256 prefixes/sizes and emit exact provenance report.

Expected prefixes are parsed from ``seeds/README.md``; the script compares them
against a fresh SHA-256 of the exact stored bytes, checks coordinate-file
structure, and records full 64-hex hashes plus byte sizes.  Protocol documents
and templates are hashed as a snapshot of the rules the campaign was run under.

Exit code 0 iff every seed check passes; 1 otherwise.
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import os
import re
import sys
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import provenance as prov  # noqa: E402

CAMPAIGN_ROOT = HERE.parents[4]
SEEDS_DIR = CAMPAIGN_ROOT / "seeds"
SEED_README = SEEDS_DIR / "README.md"

# | `d4_M108.txt` | 4 | 108 | `fe438f33338f2401` | ...
README_ROW_RE = re.compile(
    r"^\|\s*`(?P<file>[^`]+)`\s*\|\s*(?P<d>\d+)\s*\|\s*(?P<M>[0-9,]+)\s*\|\s*`(?P<prefix>[0-9a-f]+)`\s*\|\s*$",
    re.MULTILINE,
)

PROTOCOL_DOCS = [
    "COMMON_BRIEF.md",
    "TARGETS.md",
    "WITNESS_FORMAT.md",
    "checks/README.md",
    "seeds/README.md",
    "templates/discrete_witness.json",
    "templates/torus_witness.json",
    "templates/submission_template.json",
    "README.md",
]


def parse_readme_rows(text: str) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for match in README_ROW_RE.finditer(text):
        rows.append(
            {
                "file": match.group("file"),
                "d": int(match.group("d")),
                "M": int(match.group("M").replace(",", "")),
                "prefix": match.group("prefix"),
            }
        )
    return rows


def parse_seed_coordinates(text: str, d: int) -> dict[str, Any]:
    points: list[list[int]] = []
    errors: list[str] = []
    comment_lines = 0
    blank_lines = 0
    total_lines = 0
    for line_number, line in enumerate(text.splitlines(), 1):
        total_lines += 1
        stripped = line.strip()
        if not stripped:
            blank_lines += 1
            continue
        if stripped.startswith("#"):
            comment_lines += 1
            continue
        parts = stripped.split()
        if len(parts) != d:
            errors.append(f"line {line_number}: expected {d} coordinates, got {len(parts)}")
            continue
        try:
            row = [int(token) for token in parts]
        except ValueError:
            errors.append(f"line {line_number}: non-integer coordinate token")
            continue
        if any(value < 0 or value > 6 for value in row):
            errors.append(f"line {line_number}: coordinate outside [0,6]")
            continue
        points.append(row)
    return {
        "total_lines": total_lines,
        "comment_lines": comment_lines,
        "blank_lines": blank_lines,
        "coordinate_rows": len(points),
        "points": points,
        "errors": errors,
    }


def file_evidence(path: Path) -> dict[str, Any]:
    data = path.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    stat_size = path.stat().st_size
    return {
        "size_bytes": len(data),
        "stat_size_bytes": stat_size,
        "size_consistent": stat_size == len(data),
        "sha256": digest,
        "sha256_prefix16": digest[:16],
    }


def build_report() -> dict[str, Any]:
    if not SEED_README.is_file():
        raise FileNotFoundError(f"missing seed README: {SEED_README}")
    readme_text = SEED_README.read_text(encoding="utf-8")
    readme_rows = parse_readme_rows(readme_text)
    readme_rows_by_file = {row["file"]: row for row in readme_rows}
    readme_files = sorted(p.name for p in SEEDS_DIR.glob("*.txt"))
    missing_from_readme = sorted(set(readme_files) - set(readme_rows_by_file))
    missing_files = sorted(set(readme_rows_by_file) - set(readme_files))

    seeds: list[dict[str, Any]] = []
    for filename in readme_files:
        path = SEEDS_DIR / filename
        row = readme_rows_by_file.get(filename)
        name_match = re.fullmatch(r"d(\d+)_M(\d+)\.txt", filename)
        name_d = int(name_match.group(1)) if name_match else None
        name_m = int(name_match.group(2)) if name_match else None
        evidence = file_evidence(path)
        prefix_len = len(row["prefix"]) if row else 0
        coordinates: dict[str, Any] = {
            "total_lines": 0,
            "comment_lines": 0,
            "blank_lines": 0,
            "coordinate_rows": 0,
            "errors": [],
        }
        normalized_points_sha256 = None
        text: str | None = None
        try:
            text = path.read_text(encoding="utf-8")
        except UnicodeDecodeError as exc:
            coordinates["errors"].append(f"not valid UTF-8: {exc}")
        if text is not None and name_d is not None:
            coordinates = parse_seed_coordinates(text, name_d)
            if not coordinates["errors"]:
                normalized_points_sha256 = prov.canonical_json_sha256(
                    {
                        "schema": "dsh-z7-points-v1",
                        "d": name_d,
                        "points": coordinates["points"],
                    }
                )
        checks = {
            "listed_in_seed_readme": row is not None,
            "prefix_matches": bool(
                row and evidence["sha256"].startswith(row["prefix"]) and len(row["prefix"]) == 16
            ),
            "size_consistent": evidence["size_consistent"],
            "filename_d_matches_readme": bool(row and name_d == row["d"] and name_m == row["M"]),
            "coordinate_rows_equal_expected_M": bool(
                row and coordinates["coordinate_rows"] == row["M"]
            ),
            "coordinate_format_ok": not coordinates["errors"],
        }
        seed_entry: dict[str, Any] = {
            "file": filename,
            "d": name_d,
            "M": name_m,
            "expected_from_readme": row,
            "size_bytes": evidence["size_bytes"],
            "stat_size_bytes": evidence["stat_size_bytes"],
            "sha256": evidence["sha256"],
            "sha256_prefix16": evidence["sha256_prefix16"],
            "prefix_length_checked": prefix_len,
            "total_lines": coordinates["total_lines"],
            "comment_lines": coordinates["comment_lines"],
            "blank_lines": coordinates["blank_lines"],
            "coordinate_rows": coordinates["coordinate_rows"],
            "coordinate_errors": coordinates["errors"],
            "normalized_points_sha256": normalized_points_sha256,
            "checks": checks,
            "all_checks_pass": all(checks.values()),
        }
        seeds.append(seed_entry)

    protocol_documents: list[dict[str, Any]] = []
    for rel in PROTOCOL_DOCS:
        path = CAMPAIGN_ROOT / rel
        entry: dict[str, Any] = {"path": rel, "exists": path.is_file()}
        if path.is_file():
            evidence = file_evidence(path)
            entry.update(evidence)
            if rel.endswith(".json"):
                try:
                    doc = json.loads(path.read_text(encoding="utf-8"))
                    entry["canonical_json_sha256"] = prov.canonical_json_sha256(doc)
                except Exception as exc:  # noqa: BLE001 - report template anomaly
                    entry["canonical_json_error"] = f"{type(exc).__name__}: {exc}"
        protocol_documents.append(entry)

    all_seed_checks_pass = (
        bool(seeds)
        and not missing_from_readme
        and not missing_files
        and all(seed["all_checks_pass"] for seed in seeds)
        and all(doc["exists"] for doc in protocol_documents)
    )
    readme_evidence = file_evidence(SEED_README)
    campaign_rel = CAMPAIGN_ROOT.relative_to(CAMPAIGN_ROOT.parents[2]).as_posix()
    return {
        "schema": "dsh-seed-hash-report-v1",
        "provenance_schema": prov.SCHEMA_VERSION,
        "generated_at_utc": datetime.datetime.now(datetime.timezone.utc).strftime(
            "%Y-%m-%dT%H:%M:%SZ"
        ),
        "campaign_root": campaign_rel,
        "rules": {
            "raw_sha256": prov.RAW_SHA256_RULE,
            "canonical_json": prov.CANONICAL_JSON_RULE,
            "array_content": prov.ARRAY_CONTENT_RULE,
        },
        "seed_readme": {
            "path": "seeds/README.md",
            "sha256": readme_evidence["sha256"],
            "size_bytes": readme_evidence["size_bytes"],
            "table_rows_parsed": len(readme_rows),
        },
        "seed_files_on_disk": readme_files,
        "missing_from_readme": missing_from_readme,
        "missing_files": missing_files,
        "seeds": seeds,
        "protocol_documents": protocol_documents,
        "all_seed_checks_pass": all_seed_checks_pass,
    }


def render_markdown(report: dict[str, Any]) -> str:
    lines: list[str] = []
    lines.append("# Seed hash and size verification report")
    lines.append("")
    lines.append(f"- Generated (UTC): `{report['generated_at_utc']}`")
    lines.append(f"- Provenance schema: `{report['provenance_schema']}`")
    lines.append(f"- Campaign root: `{report['campaign_root']}`")
    lines.append(f"- All seed checks pass: **{str(report['all_seed_checks_pass']).lower()}**")
    lines.append("")
    lines.append("## Seeds vs `seeds/README.md`")
    lines.append("")
    lines.append(
        "| file | d | M | rows | bytes | sha256 (full) | README prefix | prefix match | checks |"
    )
    lines.append("|---|---:|---:|---:|---:|---|---|---|---|")
    for seed in report["seeds"]:
        expected = seed["expected_from_readme"]
        expected_prefix = expected["prefix"] if expected else "—"
        failed = [name for name, ok in seed["checks"].items() if not ok]
        verdict = "PASS" if seed["all_checks_pass"] else "FAIL: " + ", ".join(failed)
        lines.append(
            f"| `{seed['file']}` | {seed['d']} | {seed['M']} | {seed['coordinate_rows']} | "
            f"{seed['size_bytes']} | `{seed['sha256']}` | `{expected_prefix}` | "
            f"{'yes' if seed['checks']['prefix_matches'] else 'NO'} | {verdict} |"
        )
    lines.append("")
    lines.append("## Protocol document snapshot (raw byte SHA-256)")
    lines.append("")
    lines.append("| path | bytes | sha256 (full) |")
    lines.append("|---|---:|---|")
    for doc in report["protocol_documents"]:
        lines.append(
            f"| `{doc['path']}` | {doc.get('size_bytes', '—')} | `{doc.get('sha256', 'MISSING')}` |"
        )
    lines.append("")
    lines.append(
        "Seed prefix claims in `seeds/README.md` were checked as 16-hex prefixes of "
        "actual raw-byte SHA-256 digests; exact 64-hex digests and byte counts are "
        "in the table and in `seed_hash_report.json`."
    )
    lines.append("")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", default=str(HERE / "seed_hash_report.json"))
    parser.add_argument("--md", default=str(HERE / "seed_hash_report.md"))
    args = parser.parse_args(argv)
    report = build_report()
    out_path = Path(args.out)
    md_path = Path(args.md)
    out_path.write_text(
        json.dumps(report, indent=2, ensure_ascii=False, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    md_path.write_text(render_markdown(report), encoding="utf-8")
    for seed in report["seeds"]:
        failed = [name for name, ok in seed["checks"].items() if not ok]
        print(
            f"{seed['file']}: bytes={seed['size_bytes']} sha256={seed['sha256']} "
            f"prefix16={seed['sha256_prefix16']} rows={seed['coordinate_rows']} "
            f"prefix_match={seed['checks']['prefix_matches']} "
            f"status={'PASS' if seed['all_checks_pass'] else 'FAIL:' + ','.join(failed)}"
        )
    if report["missing_from_readme"]:
        print(f"ERROR: seeds missing from README: {report['missing_from_readme']}", file=sys.stderr)
    if report["missing_files"]:
        print(f"ERROR: README rows without files: {report['missing_files']}", file=sys.stderr)
    print(f"all_seed_checks_pass={report['all_seed_checks_pass']}")
    return 0 if report["all_seed_checks_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
