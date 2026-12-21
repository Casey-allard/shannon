#!/opt/homebrew/opt/python@3.15/bin/python3
"""Pod 5 Round-2 AGY lead verification aggregator (r2_p5_lead).

Read-only (zero git commands) verification combining:
  1. Fresh `audit_lean_r2_output.json` produced by `r2_p5_w22/audit_lean_r2.py --self-test`
     over all `.lean` files in `runs/round2_agy/pod5_lean/staging/`.
  2. Independent read-only integrity check of protected root `ShannonC7/`:
     - byte-for-byte SHA-256 comparison of all 59 core `.lean` files vs.
       `runs/round1/pod5_lean/staging/ShannonC7/`
     - canonical Merkle-like manifest SHA-256 over all 74 files (59 core + 15 Tests)
     - mtime check against Round-2 start (`2026-12-20T00:00:00Z`)
  3. Staging hygiene checks (non-`.lean` entries, R1 filename overlaps,
     duplicate copy check for `r2_p5_w04/AlphaC13Sq39.lean`, stray caches,
     worker `submission.json` inventory for `r2_p5_w01..w23`).
"""

from __future__ import annotations

import datetime as dt
import hashlib
import json
from pathlib import Path
from typing import Any

LEAD_DIR = Path(__file__).resolve().parent
POD5_DIR = LEAD_DIR.parent
STAGING_DIR = POD5_DIR / "staging"
REPO_ROOT = Path(__file__).resolve().parents[7]
ROOT_SC7 = REPO_ROOT / "ShannonC7"
R1_STAGING = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
    / "runs/round1/pod5_lean/staging"
)
R1_SC7_MIRROR = R1_STAGING / "ShannonC7"
AUDIT_JSON = LEAD_DIR / "audit_lean_r2_output.json"
W23_INDEX_JSON = POD5_DIR / "r2_p5_w23" / "staging_r2_index.json"
OUTPUT_JSON = LEAD_DIR / "output.json"

R2_CUTOFF_UTC = dt.datetime(2026, 12, 20, 0, 0, 0, tzinfo=dt.timezone.utc)


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_shannon_c7() -> dict[str, Any]:
    root_files = sorted(p for p in ROOT_SC7.rglob("*") if p.is_file())
    meta: dict[str, dict[str, Any]] = {}
    total_bytes = 0
    non_lean: list[str] = []
    modified_since_r2: list[str] = []
    min_mtime = float("inf")
    max_mtime = 0.0

    for p in root_files:
        rel = p.relative_to(ROOT_SC7).as_posix()
        st = p.stat()
        total_bytes += st.st_size
        min_mtime = min(min_mtime, st.st_mtime)
        max_mtime = max(max_mtime, st.st_mtime)
        if p.suffix != ".lean":
            non_lean.append(rel)
        if st.st_mtime >= R2_CUTOFF_UTC.timestamp():
            modified_since_r2.append(rel)
        meta[rel] = {
            "size_bytes": st.st_size,
            "mtime_utc": dt.datetime.fromtimestamp(
                st.st_mtime, tz=dt.timezone.utc
            ).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "sha256": sha256_file(p),
        }

    manifest_lines = [
        f"{k} {meta[k]['size_bytes']} {meta[k]['sha256']}\n" for k in sorted(meta)
    ]
    manifest_sha256 = hashlib.sha256(
        "".join(manifest_lines).encode("utf-8")
    ).hexdigest()

    core_files = sorted(p.name for p in ROOT_SC7.glob("*.lean"))
    test_files = sorted(
        p.relative_to(ROOT_SC7).as_posix() for p in (ROOT_SC7 / "Tests").glob("*.lean")
    )

    mirror_files = sorted(p for p in R1_SC7_MIRROR.glob("*.lean"))
    mirror_names = {p.name for p in mirror_files}
    core_names = set(core_files)
    mismatched: list[str] = []
    for name in sorted(mirror_names & core_names):
        if sha256_file(ROOT_SC7 / name) != sha256_file(R1_SC7_MIRROR / name):
            mismatched.append(name)

    w23_idx = json.loads(W23_INDEX_JSON.read_text(encoding="utf-8"))
    w23_manifest = w23_idx["shannon_c7_audit"]["root_manifest_sha256"]
    w23_files = w23_idx["shannon_c7_audit"]["files"]
    w23_per_file_matches = sum(
        1
        for k, v in meta.items()
        if k in w23_files
        and w23_files[k]["sha256"] == v["sha256"]
        and w23_files[k]["size_bytes"] == v["size_bytes"]
    )

    return {
        "method": "read-only SHA-256 + byte-size + mtime audit (zero git commands)",
        "root_file_count": len(root_files),
        "root_core_lean_count": len(core_files),
        "root_tests_lean_count": len(test_files),
        "root_non_lean_files": non_lean,
        "root_total_bytes": total_bytes,
        "root_shannon_c7_lean_exists": (REPO_ROOT / "ShannonC7.lean").exists(),
        "r1_mirror_core_count": len(mirror_files),
        "r1_mirror_exact_matches": len(mirror_names & core_names) - len(mismatched),
        "r1_mirror_mismatched": mismatched,
        "only_in_r1_mirror": sorted(mirror_names - core_names),
        "only_in_root_non_tests": sorted(core_names - mirror_names),
        "min_mtime_utc": dt.datetime.fromtimestamp(
            min_mtime, tz=dt.timezone.utc
        ).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "max_mtime_utc": dt.datetime.fromtimestamp(
            max_mtime, tz=dt.timezone.utc
        ).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "files_modified_since_2026_12_20T00_00_00Z": modified_since_r2,
        "root_manifest_sha256": manifest_sha256,
        "matches_w23_manifest_sha256": manifest_sha256 == w23_manifest,
        "w23_per_file_exact_matches": w23_per_file_matches,
        "zero_modifications_confirmed": (
            len(mismatched) == 0
            and len(mirror_names ^ core_names) == 0
            and len(modified_since_r2) == 0
            and manifest_sha256 == w23_manifest
            and w23_per_file_matches == len(root_files)
            and not (REPO_ROOT / "ShannonC7.lean").exists()
        ),
    }


def verify_pod5_hygiene() -> dict[str, Any]:
    non_lean_staging = sorted(
        p.name for p in STAGING_DIR.iterdir() if p.suffix != ".lean"
    )
    r2_names = {p.name for p in STAGING_DIR.glob("*.lean")}
    r1_names = {p.name for p in R1_STAGING.glob("*.lean")} if R1_STAGING.is_dir() else set()
    stray = sorted(
        p.relative_to(POD5_DIR).as_posix()
        for p in POD5_DIR.rglob("*")
        if p.name == "__pycache__" or p.suffix in {".olean", ".pyc", ".so", ".o"}
    )
    manifests = sorted(
        p.relative_to(POD5_DIR).as_posix() for p in POD5_DIR.rglob("manifest.json")
    )
    w04_dup = POD5_DIR / "r2_p5_w04" / "AlphaC13Sq39.lean"
    stg_alpha13 = STAGING_DIR / "AlphaC13Sq39.lean"
    w04_matches_staging = (
        w04_dup.exists()
        and stg_alpha13.exists()
        and sha256_file(w04_dup) == sha256_file(stg_alpha13)
    )

    workers = []
    for i in range(1, 24):
        wdir = POD5_DIR / f"r2_p5_w{i:02d}"
        sub_path = wdir / "submission.json"
        if not sub_path.exists():
            workers.append({"agent": f"r2_p5_w{i:02d}", "submission_present": False})
            continue
        sub = json.loads(sub_path.read_text(encoding="utf-8"))
        workers.append(
            {
                "agent": sub.get("agent"),
                "subteam": sub.get("subteam"),
                "status": sub.get("status"),
                "is_candidate": sub.get("is_candidate"),
                "gate_passed": sub.get("gate_passed"),
                "submission_present": True,
                "lean_files": [f for f in sub.get("files", []) if f.endswith(".lean")],
            }
        )

    return {
        "worker_count_present": sum(1 for w in workers if w["submission_present"]),
        "worker_count_total": 23,
        "staging_lean_count": len(r2_names),
        "staging_non_lean_entries": non_lean_staging,
        "r1_staging_filename_overlaps": sorted(r1_names & r2_names),
        "stray_caches_or_binaries": stray,
        "candidate_manifests_in_pod5": manifests,
        "w04_local_copy_matches_staging": w04_matches_staging,
        "workers": workers,
    }


def main() -> int:
    audit = json.loads(AUDIT_JSON.read_text(encoding="utf-8"))
    summary = audit["summary"]
    strict_pass_files = [r["file"] for r in audit["files"] if r["passed"]]
    warning_only_fail_files = [
        {
            "file": r["file"],
            "errors": r["compile"]["error_count"],
            "warnings": r["compile"]["warning_count"],
            "olean_ok": bool(r["olean"].get("ok")),
            "non_std_print_axioms": len(r["compile"]["print_axioms_non_std"]),
            "non_std_olean_axioms": len(r["olean"].get("non_std_axioms", [])),
            "warning_lines": [
                f"L{w['line']}:{w['col']}: {w['data'].splitlines()[0]}"
                for w in r["compile"]["warnings"]
            ],
        }
        for r in audit["files"]
        if not r["passed"]
    ]

    sc7 = verify_shannon_c7()
    hygiene = verify_pod5_hygiene()

    all_compiled_zero_errors = (
        summary["total_errors"] == 0
        and summary["total_forbidden_source_hits"] == 0
        and summary["total_flagged_set_options"] == 0
        and summary["total_external_deps"] == 0
        and summary["total_non_std_print_axioms"] == 0
        and summary["total_non_std_olean_axioms"] == 0
        and summary["total_axiom_decls"] == 0
        and summary["total_opaque_decls"] == 0
        and summary["total_user_unsafe_decls"] == 0
        and summary["total_user_partial_decls"] == 0
        and summary["total_extern_decls"] == 0
        and summary["total_thm_unsafe_deps"] == 0
        and all(bool(r["olean"].get("ok")) for r in audit["files"])
        and summary["olean_checker_rc"] == 0
    )

    out = {
        "schema": "r2_p5_lead/pod5_summary/1",
        "agent": "r2_p5_lead",
        "pod": "pod5_lean",
        "generated_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "audit_source": AUDIT_JSON.name,
        "audit_timestamp_utc": audit["timestamp_utc"],
        "lean_version": audit["lean_version"],
        "strict_audit_all_passed": bool(audit["all_passed"]),
        "strict_files_passed": summary["files_passed"],
        "strict_files_failed": summary["files_failed"],
        "files_total": summary["files_total"],
        "all_compiled_zero_errors_and_kernel_clean": all_compiled_zero_errors,
        "self_test_passed": bool(audit["self_test"]["passed"]),
        "self_test_checks_passed": sum(
            1 for v in audit["self_test"]["checks"].values() if v
        ),
        "self_test_checks_total": len(audit["self_test"]["checks"]),
        "totals": {
            "lines": summary["total_lines"],
            "bytes": summary["total_bytes"],
            "errors": summary["total_errors"],
            "warnings": summary["total_warnings"],
            "forbidden_source_hits": summary["total_forbidden_source_hits"],
            "flagged_set_options": summary["total_flagged_set_options"],
            "external_deps": summary["total_external_deps"],
            "print_axioms_checks": summary["total_print_axioms_checks"],
            "non_std_print_axioms": summary["total_non_std_print_axioms"],
            "olean_constants": summary["total_olean_constants"],
            "olean_theorems": summary["total_olean_theorems"],
            "olean_defs": summary["total_olean_defs"],
            "auto_unsafe_rec": summary["total_auto_unsafe_rec"],
            "axiom_decls": summary["total_axiom_decls"],
            "opaque_decls": summary["total_opaque_decls"],
            "user_unsafe_decls": summary["total_user_unsafe_decls"],
            "user_partial_decls": summary["total_user_partial_decls"],
            "extern_decls": summary["total_extern_decls"],
            "non_std_olean_axioms": summary["total_non_std_olean_axioms"],
            "thm_unsafe_deps": summary["total_thm_unsafe_deps"],
            "all_axioms_union": summary["all_axioms_union"],
            "compile_time_s": summary["total_compile_time_s"],
            "olean_checker_time_s": summary["olean_checker_time_s"],
        },
        "strict_pass_files": strict_pass_files,
        "strict_fail_files": warning_only_fail_files,
        "shannon_c7_integrity": sc7,
        "pod5_hygiene": hygiene,
    }

    OUTPUT_JSON.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(
        f"POD5 R2 LEAD CHECK: strict={out['strict_files_passed']}/{out['files_total']} "
        f"(fail={out['strict_files_failed']}, warn={summary['total_warnings']}, err={summary['total_errors']}), "
        f"kernel_clean={all_compiled_zero_errors}, "
        f"self_test={out['self_test_checks_passed']}/{out['self_test_checks_total']}, "
        f"sc7_zero_mod={sc7['zero_modifications_confirmed']} "
        f"(manifest={sc7['root_manifest_sha256'][:12]}..., "
        f"mirror={sc7['r1_mirror_exact_matches']}/{sc7['r1_mirror_core_count']}), "
        f"workers={hygiene['worker_count_present']}/{hygiene['worker_count_total']}, "
        f"stray={len(hygiene['stray_caches_or_binaries'])}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
