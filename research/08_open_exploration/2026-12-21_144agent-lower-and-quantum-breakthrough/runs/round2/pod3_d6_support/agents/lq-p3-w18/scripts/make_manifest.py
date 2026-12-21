#!/usr/bin/env python3
"""Write manifest.json: sizes + SHA-256 for every lq-p3-w18 Round-2 artifact.

manifest.json itself is excluded from the files list (a file cannot contain its
own hash). Run last, after README.md and submission.json are final.
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
AGENT_DIR = SCRIPT_DIR.parent


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    files = []
    for p in sorted(AGENT_DIR.rglob("*")):
        if not p.is_file():
            continue
        rel = str(p.relative_to(AGENT_DIR))
        if rel == "manifest.json":
            continue
        files.append({"path": rel, "bytes": p.stat().st_size, "sha256": sha256_file(p)})
    by_path = {f["path"]: f for f in files}
    reg = json.loads((AGENT_DIR / "registry.json").read_text(encoding="utf-8"))
    best = json.loads((AGENT_DIR / "best_candidate_report.json").read_text(encoding="utf-8"))
    sel = json.loads((AGENT_DIR / "selftest_output.json").read_text(encoding="utf-8"))
    sv = json.loads((AGENT_DIR / "shared_verifier_report.json").read_text(encoding="utf-8"))
    witnesses = []
    for e in reg["registry_entries"]:
        witnesses.append({
            "path": e["path"], "sha256": e["file_sha256"], "bytes": e["file_bytes"],
            "witness_id": e["witness_id"], "role": e["role"], "d": 6, "M": e["M"],
            "kind": "discrete_z7", "representation": "explicit_points_list",
            "canonical_stream_sha256": e["canonical_stream_sha256"],
            "canonical_sorted_set_sha256": e["canonical_sorted_set_sha256"],
            "exact_independent": e["exact_independent"],
            "shared_verifier_accepted": e["shared_verifier"]["accepted"],
            "beats_baseline": e["baseline"]["beats_certified_baseline"] if e.get("baseline") else False,
        })
    manifest = {
        "agent": "lq-p3-w18",
        "pod": "pod3_d6_support",
        "round": 2,
        "timeline_tree": "tree-cf3b9aaf4be9b9c1",
        "tasks": "lq-pod3,lq-reallocate",
        "shared_task": "task-31",
        "schema": "lq-p3-w18.round2.d6_manifest.v1",
        "note": "manifest.json itself is excluded from files; sha256 over file bytes",
        "generated_at_utc": best["generated_at_utc"],
        "file_count": len(files),
        "total_bytes": sum(f["bytes"] for f in files),
        "files": files,
        "witnesses": witnesses,
        "best_candidate_summary": {
            "best_M_verified_scanned": best["best_M_verified_scanned"],
            "best_M_verified_overall": best["best_M_verified_overall"],
            "beats_certified_baseline": best["beats_certified_baseline"],
            "is_new_intermediate_record_over_1120": best["is_new_intermediate_record_over_1120"],
            "conclusion": best["conclusion"],
        },
        "verification": {
            "report": "verification_report.json",
            "report_sha256": by_path["verification_report.json"]["sha256"],
            "shared_verifier_checked": sv["checked"],
            "shared_verifier_accepted": sv["accepted"],
            "shared_verifier_report_sha256": by_path["shared_verifier_report.json"]["sha256"],
            "selftest_tests": sel["test_count"],
            "selftest_all_ok": sel["all_ok"],
            "selftest_report_sha256": by_path["selftest_output.json"]["sha256"],
            "best_candidate_report_sha256": by_path["best_candidate_report.json"]["sha256"],
            "registry_sha256": by_path["registry.json"]["sha256"],
        },
    }
    out = AGENT_DIR / "manifest.json"
    out.write_text(json.dumps(manifest, indent=1, sort_keys=True) + "\n", encoding="ascii")
    print(f"make_manifest: {len(files)} files, {manifest['total_bytes']} bytes -> manifest.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
