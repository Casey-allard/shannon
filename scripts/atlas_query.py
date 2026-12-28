#!/usr/bin/env python3
"""Portable structured query & integrity validator for docs/OBSTRUCTION_MATRIX.json.

Zero external dependencies (Python stdlib only). Finds repo root via lakefile.toml.
Usage:
  python3 -B scripts/atlas_query.py --check
  python3 -B scripts/atlas_query.py --list-domains
  python3 -B scripts/atlas_query.py --domain "Spectral, PSD, Positive-Map & Operator Cones"
  python3 -B scripts/atlas_query.py --bucket 39
  python3 -B scripts/atlas_query.py --search "positive-map"
  python3 -B scripts/atlas_query.py --open-seams
  python3 -B scripts/atlas_query.py --cross-angles
  python3 -B scripts/atlas_query.py --open-seams --json
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
MATRIX_PATH = REPO_ROOT / "docs" / "OBSTRUCTION_MATRIX.json"

REQUIRED_BUCKET_KEYS = {
    "id", "name", "domain", "status", "primitives",
    "killed_mechanism", "failed_assumption", "escape_condition", "key_paths",
}
REQUIRED_SEAM_KEYS = {
    "id", "title", "branch", "status", "exact_statement",
    "why_unblocked_by_buckets_1_to_50", "cross_angle_hooks", "starter_paths",
}


def _reject_const(tok: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {tok}")


def load_matrix() -> dict[str, Any]:
    return json.loads(MATRIX_PATH.read_text(encoding="utf-8"), parse_constant=_reject_const)


def validate_matrix(data: dict[str, Any]) -> list[str]:
    errs: list[str] = []
    meta = data.get("metadata", {})
    domains = meta.get("domains", [])
    if len(domains) != 8:
        errs.append(f"Expected 8 domains, found {len(domains)}")
    domain_set = set(domains)

    buckets = data.get("buckets", [])
    expected_ids = list(range(1, len(buckets) + 1))
    actual_ids = sorted(b.get("id", -1) for b in buckets)
    if len(buckets) < 50:
        errs.append(f"Expected >= 50 buckets, found {len(buckets)}")
    if actual_ids != expected_ids:
        missing = sorted(set(expected_ids) - set(actual_ids))
        extra = sorted(set(actual_ids) - set(expected_ids))
        errs.append(f"Bucket IDs not contiguous 1..{len(buckets)} (missing={missing}, extra={extra})")
    if meta.get("total_buckets") != len(buckets):
        errs.append(f"metadata.total_buckets={meta.get('total_buckets')} != len(buckets)={len(buckets)}")

    for b in buckets:
        bid = b.get("id")
        keys_missing = REQUIRED_BUCKET_KEYS - set(b.keys())
        if keys_missing:
            errs.append(f"Bucket {bid}: missing keys {sorted(keys_missing)}")
        if b.get("domain") not in domain_set:
            errs.append(f"Bucket {bid}: unknown domain {b.get('domain')!r}")
        if not b.get("key_paths"):
            errs.append(f"Bucket {bid}: empty key_paths")
        for rel in b.get("key_paths", []):
            if not (REPO_ROOT / rel).exists():
                errs.append(f"Bucket {bid}: missing path on disk: {rel}")

    seams = data.get("open_seams", [])
    if not seams:
        errs.append("open_seams is empty")
    seen_sids: set[str] = set()
    for s in seams:
        sid = s.get("id", "?")
        if sid in seen_sids:
            errs.append(f"Duplicate seam id: {sid}")
        seen_sids.add(sid)
        keys_missing = REQUIRED_SEAM_KEYS - set(s.keys())
        if keys_missing:
            errs.append(f"Seam {sid}: missing keys {sorted(keys_missing)}")
        if not s.get("starter_paths"):
            errs.append(f"Seam {sid}: empty starter_paths")
        for rel in s.get("starter_paths", []):
            if not (REPO_ROOT / rel).exists():
                errs.append(f"Seam {sid}: missing path on disk: {rel}")

    return errs


def print_bucket(b: dict[str, Any]) -> None:
    print(f"[Bucket {b['id']:02d}] {b['name']}  ({b['status']})")
    print(f"  Domain:            {b['domain']}")
    print(f"  Primitives:        {', '.join(b['primitives'])}")
    print(f"  Killed mechanism:  {b['killed_mechanism']}")
    print(f"  Failed assumption: {b['failed_assumption']}")
    print(f"  Escape condition:  {b['escape_condition']}")
    print(f"  Key paths:         {', '.join(b['key_paths'])}")
    print()


def print_seam(s: dict[str, Any]) -> None:
    print(f"[{s['id']}] {s['title']}  ({s['branch']} | {s['status']})")
    print(f"  Statement:  {s['exact_statement']}")
    print(f"  Unblocked:  {s['why_unblocked_by_buckets_1_to_50']}")
    print("  Cross-angle hooks:")
    for h in s["cross_angle_hooks"]:
        print(f"    - {h}")
    print(f"  Starter paths: {', '.join(s['starter_paths'])}")
    print()


def main() -> int:
    ap = argparse.ArgumentParser(description="Query & validate docs/OBSTRUCTION_MATRIX.json")
    ap.add_argument("--check", action="store_true", help="Validate schema, contiguous IDs, and every repo path")
    ap.add_argument("--list-domains", action="store_true", help="List the 8 mathematical domains and bucket counts")
    ap.add_argument("--domain", type=str, help="Show all buckets in a domain (substring match, case-insensitive)")
    ap.add_argument("--bucket", type=int, help="Show one bucket by ID")
    ap.add_argument("--search", type=str, help="Case-insensitive search across buckets and all seam records")
    ap.add_argument("--open-seams", action="store_true", help="List all genuine unresolved open seams")
    ap.add_argument("--cross-angles", action="store_true", help="List cross-angle synthesis hooks for every open seam")
    ap.add_argument("--json", action="store_true", help="Emit JSON output instead of text")
    args = ap.parse_args()

    data = load_matrix()
    active = [s for s in data.get("open_seams", []) if s.get("status") == "open"]

    if args.check:
        errs = validate_matrix(data)
        if errs:
            for e in errs:
                print(f"atlas_query: ERROR: {e}", file=sys.stderr)
            print(f"atlas_query: {len(errs)} error(s)", file=sys.stderr)
            return 1
        print(
            f"atlas_query: OK ({len(data['buckets'])} buckets, "
            f"{len(data['metadata']['domains'])} domains, "
            f"{len(active)} open seams, all paths verified)"
        )
        return 0

    if args.list_domains:
        counts = {d: 0 for d in data["metadata"]["domains"]}
        for b in data["buckets"]:
            counts[b["domain"]] = counts.get(b["domain"], 0) + 1
        if args.json:
            print(json.dumps(counts, indent=2))
        else:
            for d, n in counts.items():
                print(f"  {n:2d}  {d}")
        return 0

    if args.bucket is not None:
        matches = [b for b in data["buckets"] if b["id"] == args.bucket]
        if not matches:
            print(f"No bucket with id={args.bucket}", file=sys.stderr)
            return 1
        if args.json:
            print(json.dumps(matches[0], indent=2))
        else:
            print_bucket(matches[0])
        return 0

    if args.domain:
        needle = args.domain.lower()
        matches = [b for b in data["buckets"] if needle in b["domain"].lower()]
        if args.json:
            print(json.dumps(matches, indent=2))
        else:
            print(f"Matched {len(matches)} bucket(s) for domain ~ {args.domain!r}:\n")
            for b in matches:
                print_bucket(b)
        return 0

    if args.open_seams:
        seams = active
        if args.json:
            print(json.dumps(seams, indent=2))
        else:
            for s in seams:
                print_seam(s)
        return 0

    if args.cross_angles:
        out = [{"id": s["id"], "title": s["title"], "cross_angle_hooks": s["cross_angle_hooks"]} for s in active]
        if args.json:
            print(json.dumps(out, indent=2))
        else:
            for item in out:
                print(f"[{item['id']}] {item['title']}")
                for h in item["cross_angle_hooks"]:
                    print(f"  - {h}")
                print()
        return 0

    if args.search:
        tokens = [t for t in args.search.lower().split() if t]
        b_hits = []
        for b in data["buckets"]:
            blob = " ".join([
                str(b["id"]), b["name"], b["domain"], b["status"],
                " ".join(b["primitives"]), b["killed_mechanism"],
                b["failed_assumption"], b["escape_condition"],
            ]).lower()
            if all(t in blob for t in tokens):
                b_hits.append(b)
        s_hits = []
        for s in data["open_seams"]:
            blob = " ".join([
                s["id"], s["title"], s["branch"], s["status"], s["exact_statement"],
                s["why_unblocked_by_buckets_1_to_50"], " ".join(s["cross_angle_hooks"]),
            ]).lower()
            if all(t in blob for t in tokens):
                s_hits.append(s)
        if args.json:
            print(json.dumps({"buckets": b_hits, "open_seams": s_hits}, indent=2))
        else:
            print(f"Search {args.search!r}: {len(b_hits)} bucket(s), {len(s_hits)} seam record(s)\n")
            for b in b_hits:
                print_bucket(b)
            for s in s_hits:
                print_seam(s)
        return 0

    ap.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
