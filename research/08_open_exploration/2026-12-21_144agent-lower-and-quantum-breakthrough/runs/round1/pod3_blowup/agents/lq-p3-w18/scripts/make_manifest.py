#!/usr/bin/env python3
"""Write manifest.json: sizes and SHA-256 for every lq-p3-w18 artifact.

manifest.json itself is excluded from the files list (a file cannot contain its
own hash); every other file under the agent directory is listed and hashed.
Run this last, after README.md and submission.json are final.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

import genlib as G  # noqa: E402

AGENT_DIR = SCRIPT_DIR.parent


def main() -> int:
    files = []
    for p in sorted(AGENT_DIR.rglob("*")):
        if not p.is_file():
            continue
        rel = str(p.relative_to(AGENT_DIR))
        if rel == "manifest.json":
            continue
        raw = p.read_bytes()
        files.append({"path": rel, "bytes": len(raw), "sha256": G.sha256_bytes(raw)})

    build = G.load_json_file(AGENT_DIR / "build_output.json")
    ver = None
    if (AGENT_DIR / "verification_report.json").is_file():
        ver = G.load_json_file(AGENT_DIR / "verification_report.json")
    selftest = None
    if (AGENT_DIR / "selftest_output.json").is_file():
        selftest = G.load_json_file(AGENT_DIR / "selftest_output.json")
    external = None
    if (AGENT_DIR / "external_verifier_report.json").is_file():
        external = G.load_json_file(AGENT_DIR / "external_verifier_report.json")

    file_by_path = {f["path"]: f for f in files}

    # Explicit single-seed factor witnesses + materialized product witnesses
    witnesses = []
    for s in build["seed_factors"]:
        witnesses.append(
            {
                "path": s["witness_path"],
                "sha256": s["witness_sha256"],
                "bytes": s["witness_bytes"],
                "d": s["d"],
                "M": s["M"],
                "kind": "discrete_z7",
                "representation": "explicit_points_list",
                "role": "single_seed_factor",
                "witness_id": s["witness_id"],
                "beats_baseline": G.baseline_exact_info(s["M"], s["d"])["beats_certified_baseline"],
            }
        )
    for w in build["materialized_witnesses"]:
        witnesses.append(
            {
                "path": w["path"],
                "sha256": w["sha256"],
                "bytes": w["bytes"],
                "d": w["d"],
                "M": w["M"],
                "kind": "discrete_z7",
                "representation": "explicit_points_list",
                "role": "materialized_product_lift",
                "witness_id": w["witness_id"],
                "generator_id": w["generator_id"],
                "beats_baseline": w["beats_certified_baseline"],
            }
        )
    generators = [
        {
            "path": g["path"],
            "sha256": g["sha256"],
            "bytes": g["bytes"],
            "generator_id": g["generator_id"],
            "d": g["d"],
            "M": g["M"],
            "kind": "compact_generator",
            "representation": "compact_generator",
            "materialized": g["materialized"],
            "factor_witness_ids": g["factor_witness_ids"],
            "canonical_stream_sha256": g["canonical_stream_sha256"],
            "canonical_stream_sha256_status": g["canonical_stream_sha256_status"],
            "sample_digest_sha256": g["sample_digest_sha256"],
            "beats_certified_baseline": g["baseline"]["beats_certified_baseline"],
        }
        for g in build["compact_generators"]
    ]
    # consistency: every witness/generator path is in files with matching sha/bytes
    for rec in witnesses + generators:
        f = file_by_path.get(rec["path"])
        assert f is not None, rec["path"]
        assert f["sha256"] == rec["sha256"] and f["bytes"] == rec["bytes"], rec["path"]

    manifest = {
        "agent": G.AGENT,
        "pod": G.POD,
        "schema_version": "lq-p3-w18.manifest.v1",
        "timeline_tree": "tree-cf3b9aaf4be9b9c1",
        "tasks": "lq-pod3",
        "shared_task": "task-24",
        "note": "manifest.json itself is excluded from files; hashes are sha256 of file bytes",
        "baseline": build["baseline"],
        "materialization_policy": build["materialization_policy"],
        "hash_policy": build["hash_policy"],
        "file_count": len(files),
        "total_bytes": sum(f["bytes"] for f in files),
        "files": files,
        "witnesses": witnesses,
        "generators": generators,
        "explicit_materialized_witness_count": len(witnesses),
        "compact_generator_count": len(generators),
        "verification": None
        if ver is None
        else {
            "all_ok": ver.get("all_ok"),
            "counts": ver.get("counts"),
            "elapsed_s": ver.get("elapsed_s"),
            "report_path": "verification_report.json",
            "report_sha256": file_by_path["verification_report.json"]["sha256"],
        },
        "selftest": None
        if selftest is None
        else {
            "all_ok": selftest.get("all_ok"),
            "test_count": selftest.get("test_count"),
            "report_path": "selftest_output.json",
            "report_sha256": file_by_path["selftest_output.json"]["sha256"],
        },
        "external_campaign_verifier": None
        if external is None
        else {
            "all_accepted": all(r.get("accepted") for r in external.get("results", [])),
            "witness_count": len(external.get("results", [])),
            "report_path": "external_verifier_report.json",
            "report_sha256": file_by_path["external_verifier_report.json"]["sha256"],
        },
    }
    out = AGENT_DIR / "manifest.json"
    out.write_bytes(json.dumps(manifest, indent=1, sort_keys=True).encode("ascii") + b"\n")
    print(f"make_manifest: {len(files)} files, {manifest['total_bytes']} bytes -> {out.name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
