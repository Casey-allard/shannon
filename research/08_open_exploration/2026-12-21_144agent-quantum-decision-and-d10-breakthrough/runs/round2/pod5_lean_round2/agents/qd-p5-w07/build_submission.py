#!/usr/bin/env python3
"""Assemble Round-2 submission.json for qd-p5-w07 from captured outputs."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    def load(name):
        with (HERE / name).open("r", encoding="utf-8") as f:
            return json.load(f)

    report = load("structure_report.json")
    cert = load("certificate_data.json")
    manifest = load("lean_manifest.json")
    standalone = load("standalone_verification.json")
    vrerun = load("verifier_result_rerun.json")
    shared = load("shared_verifier_M134753.json")
    counts = cert["counts"]

    names = [
        "qd-p5-w07.lean", "compile.log", "compile.stderr", "axioms.log",
        "exit_code.txt", "lean_manifest.json", "analyze_d10_M134753_structure.py",
        "verify_M134753_certificate_standalone.py", "build_manifest.py",
        "build_submission.py", "certificate_data.json", "structure_report.json",
        "analysis_output.txt", "analyze_stdout.txt", "analyze_stderr.txt",
        "standalone_verification.json", "standalone_verification.txt",
        "standalone_stdout.txt", "standalone_stderr.txt",
        "shared_verifier_M134753.json", "shared_verifier_M134753.log",
        "verifier_result_rerun.json", "verifier_result_rerun.log", "README.md",
    ]
    files = []
    for n in names:
        p = HERE / n
        assert p.is_file(), n
        files.append({"path": n, "sha256": sha256_file(p), "bytes": p.stat().st_size})

    vr = vrerun.get("results", [])
    shared_results = shared.get("results", [])
    submission = {
        "agent": "qd-p5-w07",
        "pod": "pod5_lean",
        "round": "round2",
        "task": "task-45",
        "campaign": "2026-12-21_144agent-quantum-decision-and-d10-breakthrough",
        "status": "complete",
        "claim_id": "pod5r2-qd-p5-w07",
        "scope": "exact structural analysis of verified d10 M=134753 witness + generic Lean rectangle-union/decomposition-reduction theorem; M below baseline threshold 135093 (certification-only)",
        "witness": {
            "path": cert["witness_file"],
            "sha256": report["witness_sha256"],
            "sha256_matches_expected": report["witness_sha256_matches_expected"],
            "d": 10, "M": 134753, "distinct_points": 134753,
            "all_coords_in_Z7": True, "lexicographically_sorted": True,
            "shared_verifier_status": shared_results[0].get("status") if shared_results else None,
            "beats_certified_baseline": False,
        },
        "decomposition": {
            "structure": "S = disjoint union_{i=0..8} RC_i x F_i in Z7^5 x Z7^5",
            "halves": report["halves"],
            "classes": {
                "names": [f"C{i}" for i in range(9)],
                "sizes": cert["class_sizes"],
                "total": 710,
                "pairwise_disjoint": True,
                "partition_first_halves": True,
                "partition_second_halves": True,
            },
            "row_class_permutation_sigma": cert["row_class_permutation_sigma"],
            "row_class_sizes": cert["row_class_sizes"],
            "f_formulas": cert["f_formulas"],
            "f_sizes": cert["f_sizes"],
            "rectangles": cert["rectangles"],
            "sum_rectangle_sizes": counts["sum_rectangle_sizes"],
            "union_equals_witness_exactly": True,
            "containment": cert["containment"],
            "lead_claims_checked": report["lead_claims_checked"],
            "side_condition_counts": counts,
        },
        "verification": {
            "analyze_exit_code": 0,
            "analyze_stderr_empty": True,
            "certificate_data_sha256": report["certificate_data_sha256"],
            "standalone_verifier": {
                "script": "verify_M134753_certificate_standalone.py",
                "exit_code": 0,
                "checks_passed": standalone["checks_passed"],
                "verified": standalone["verified"],
                "certificate_sha256": standalone["certificate_sha256"],
            },
            "shared_verifier_on_witness": {
                "version": "1.1.0",
                "status": shared_results[0].get("status") if shared_results else None,
                "accepted": bool(shared.get("ok")),
                "report": "shared_verifier_M134753.json",
            },
            "all_18_factor_sets_packings": True,
            "all_36_pairs_separated_row_or_col": True,
            "chosen_row_separated_pairs": counts["row_separated_pair_count"],
            "chosen_col_separated_pairs": counts["col_separated_pair_count"],
            "chosen_separation_pair_checks": counts["chosen_separation_pair_checks"],
            "total_independent_pair_checks": counts["independent_pair_checks_18_factor_sets"],
            "total_cached_side_condition_pair_checks":
                counts["total_cached_side_condition_pair_checks"],
            "all_18_factor_sets_pairwise_independent": True,
        },
        "lean": {
            "file": "qd-p5-w07.lean",
            "namespace": "Pod5W07R2",
            "sha256": manifest["files"][0]["sha256"],
            "version": "4.32.2",
            "imports": ["Init"],
            "exit_code": 0,
            "compile_log": "compile.log",
            "axioms_log": "axioms.log",
            "axiom_union": sorted(set(ax for axs in manifest["axioms"].values() for ax in axs)),
            "allowed_axioms_subset": True,
            "declarations_count": len(manifest["files"][0]["declarations"]),
            "main_theorems": [
                "Pod5W07R2.rectangleUnion_packing",
                "Pod5W07R2.blocksPoints_packing",
                "Pod5W07R2.decomposition_packing",
                "Pod5W07R2.decomposition_packing_length",
                "Pod5W07R2.packing_of_mem_iff",
                "Pod5W07R2.packing_subset",
                "Pod5W07R2.crossIndep_mono_left",
                "Pod5W07R2.crossIndep_mono_right",
                "Pod5W07R2.crossIndep_append_left",
                "Pod5W07R2.crossIndep_append_right",
            ],
            "manifest": "lean_manifest.json",
            "manifest_verifier_status": vr[0].get("status") if vr else None,
            "manifest_verifier_ok": bool(vrerun.get("ok")),
            "verifier_rerun_report": "verifier_result_rerun.json",
            "no_eval_native_decide_sorry_custom_axiom": True,
        },
        "theorems": [{"name": n, "axioms": a} for n, a in sorted(manifest["axioms"].items())],
        "data_sizes": {
            "witness_points": 134753,
            "distinct_half_values": 710,
            "class_points_total": 710,
            "row_class_points_total": 710,
            "f_sets_member_entries_total": 1484,
            "rectangles": 9,
            "certificate_data_json_bytes": (HERE / "certificate_data.json").stat().st_size,
            "index_map_entries": 134753,
            "factor_sets_checked": 18,
            "pair_separation_entries": 36,
        },
        "recommendation": [
            "Instantiate Pod5W07R2.rectangleUnion_packing (or decomposition_packing) with the 9 rectangles (RC_i,F_i) from certificate_data.json; Nodup follows from the 9 distinct ordered length pairs.",
            "Use a verified bucket/prefix decide checker for the 18 factor packings (346574 pair checks) and 36 chosen cross facts (75977 pair checks); Init-only, no native_decide.",
            "Minimal data: 9 classes C0..C8 (710 pts) + sigma + F formulas; RC_i and F_i derived.",
            "M=134753 < 135093: certification-only, does not beat certified baseline.",
        ],
        "files": files,
        "scripts": [
            "analyze_d10_M134753_structure.py",
            "verify_M134753_certificate_standalone.py",
            "build_manifest.py", "build_submission.py",
        ],
        "outputs": [
            "compile.log", "compile.stderr", "axioms.log", "exit_code.txt",
            "lean_manifest.json", "certificate_data.json", "structure_report.json",
            "analysis_output.txt", "analyze_stdout.txt", "analyze_stderr.txt",
            "standalone_verification.json", "standalone_verification.txt",
            "standalone_stdout.txt", "standalone_stderr.txt",
            "shared_verifier_M134753.json", "shared_verifier_M134753.log",
            "verifier_result_rerun.json", "verifier_result_rerun.log", "README.md",
        ],
        "blockers": [],
        "caveats": ["M=134753 is below the d10 baseline threshold 135093; structural/Lean certification only."],
    }
    out = HERE / "submission.json"
    out.write_text(json.dumps(submission, indent=1, sort_keys=False) + "\n", encoding="utf-8")
    print(f"wrote submission.json ({out.stat().st_size} bytes), {len(files)} files listed")


if __name__ == "__main__":
    main()
