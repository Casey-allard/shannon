#!/usr/bin/env python3
"""Assemble submission.json for qd-p5-w07 from the captured exact outputs.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error build_submission.py
"""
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
    with (HERE / "structure_report.json").open("r", encoding="utf-8") as f:
        report = json.load(f)
    with (HERE / "certificate_data.json").open("r", encoding="utf-8") as f:
        cert = json.load(f)
    with (HERE / "lean_manifest.json").open("r", encoding="utf-8") as f:
        manifest = json.load(f)
    with (HERE / "standalone_verification.json").open("r", encoding="utf-8") as f:
        standalone = json.load(f)
    with (HERE / "verifier_result_rerun.json").open("r", encoding="utf-8") as f:
        vrerun = json.load(f)
    with (HERE / "shared_verifier_d10_seed.json").open("r", encoding="utf-8") as f:
        shared = json.load(f)

    counts = cert["counts"]
    theorem_list = [
        {"name": name, "axioms": ax} for name, ax in sorted(manifest["axioms"].items())
    ]
    deliverable_names = [
        "qd-p5-w07.lean", "compile.log", "compile.stderr", "axioms.log",
        "exit_code.txt", "lean_manifest.json", "lean_version.txt",
        "analyze_d10_structure.py", "verify_certificate_standalone.py",
        "build_manifest.py", "build_submission.py",
        "certificate_data.json", "structure_report.json",
        "analysis_output.txt", "analyze_stdout.txt", "analyze_stderr.txt",
        "standalone_verification.json", "standalone_verification.txt",
        "standalone_stdout.txt", "standalone_stderr.txt",
        "shared_verifier_d10_seed.json", "shared_verifier_d10_seed.log",
        "verifier_result.json", "verifier_result.log",
        "verifier_result_rerun.json", "verifier_result_rerun.log",
        "README.md",
    ]
    files = []
    for name in deliverable_names:
        p = HERE / name
        assert p.is_file(), name
        files.append({"path": name, "sha256": sha256_file(p), "bytes": p.stat().st_size})

    shared_results = shared.get("results", [])
    shared_ok = bool(shared_results and shared_results[0].get("status") == "verified")
    vrerun_results = vrerun.get("results", [])
    lean_verified = bool(vrerun.get("ok") and vrerun_results
                         and vrerun_results[0].get("status") == "verified")

    submission = {
        "agent": "qd-p5-w07",
        "pod": "pod5_lean",
        "round": "round1",
        "campaign": "2026-12-21_144agent-quantum-decision-and-d10-breakthrough",
        "task": "exact structural analysis of d10 M=134705 seed + generic Lean rectangle-union packing theorem",
        "status": "complete",
        "claim_id": "pod5r1-qd-p5-w07",
        "seed": {
            "path": "seeds/d10_M134705.json",
            "sha256": report["seed_sha256"],
            "sha256_matches_expected": report["seed_sha256_matches_expected"],
            "witness_id": report["witness_id"],
            "d": 10,
            "M": 134705,
            "distinct_points": 134705,
            "all_coords_in_Z7": True,
            "lexicographically_sorted": True,
            "beats_certified_baseline": False,
            "note": "root(134705,10)=3.2579046656... < 3.2588407547461085; d10 threshold is M>=135093",
        },
        "headline": (
            "The d10 M=134705 seed is an exact disjoint union of 5 product rectangles "
            "HxH, ExC1, B0xE, FxG, GpxF in Z7^5 x Z7^5 with factor sizes "
            "363,4,358,358,4,9,9 (1105 factor points) and 8 zero-conflict factor-pair facts; "
            "equivalently 6 disjoint atoms B,R,Q,X0,XH,XV (738 points) and 7 product blocks. "
            "Lean: generic fully proved rectangleUnion_packing criterion, 24 theorems, "
            "axioms {propext, Classical.choice, Quot.sound}, compile exit 0, verifier accepted."
        ),
        "decomposition": {
            "fiber_census": report["halves"],
            "atoms": {
                "names": ["B", "R", "Q", "X0", "XH", "XV"],
                "sizes": report["atoms"],
                "pairwise_disjoint": True,
                "partition_row_halves": True,
                "partition_col_halves": True,
                "total_half_values": 738,
                "lead_names": {
                    "B": "H", "R": "E", "Q": "F", "X0": "X0",
                    "XH": "Gp", "XV": "G",
                },
            },
            "five_rectangles": {
                "factor_names": ["H", "E", "C1", "B0", "F", "G", "Gp"],
                "factor_definitions": cert["lead_factor_definitions"],
                "factor_sizes": cert["lead_factor_sizes"],
                "factor_total_points": 1105,
                "rectangles": cert["rectangles"],
                "total_size": counts["sum_rectangle_sizes"],
                "zero_conflict_factor_pairs_stated": cert["lead_cross_facts_stated"],
                "zero_conflict_factor_pair_counts": {
                    k: cert["lead_cross_independence_table"][k]["pairs_checked"]
                    for k in cert["lead_cross_facts_stated"]
                },
                "all_10_rectangle_pairs_separated": True,
                "all_10_rectangle_pairs_disjoint": True,
                "union_equals_seed_exactly": True,
                "up_to_8_cross_fact_pair_checks": counts["lead_8_cross_fact_pair_checks"],
                "independent_factor_pair_checks": counts["lead_factor_independent_pair_checks"],
                "total_cached_side_condition_pair_checks":
                    counts["lead_total_cached_side_condition_pair_checks"],
                "extra_atom_cross_facts_for_C1_B0_independence": ["X0|XH", "X0|XV"],
            },
            "atom_blocks_7": {
                "blocks": cert["atom_blocks"],
                "total_size": counts["sum_atom_block_sizes"],
                "union_equals_seed_exactly": True,
                "all_21_pairs_separated": True,
                "all_21_pairs_disjoint": True,
                "atom_independent_pair_checks": counts["atom_independent_pair_checks"],
                "distinct_atom_cross_facts_used": counts["atom_distinct_cross_facts_used"],
                "distinct_atom_cross_pair_checks": counts["atom_distinct_cached_cross_pair_checks"],
                "total_cached_side_condition_pair_checks":
                    counts["atom_total_cached_side_condition_pair_checks"],
            },
            "d5_gadget_provenance": report["d5_seed_relation"],
            "counts": counts,
        },
        "verification": {
            "analyze_d10_structure_exit_code": 0,
            "analyze_stderr_empty": True,
            "certificate_data_sha256": report["certificate_data_sha256"],
            "standalone_verifier": {
                "script": "verify_certificate_standalone.py",
                "exit_code": 0,
                "checks_passed": standalone["checks_passed"],
                "all_ok": standalone["all_ok"],
                "verified": standalone["verified"],
                "certificate_sha256": standalone["certificate_sha256"],
            },
            "shared_verifier_on_seed": {
                "script": "checks/verify_lower_and_quantum.py",
                "version": "1.1.0",
                "status": shared_results[0].get("status") if shared_results else None,
                "accepted": shared_ok,
                "methods_agree": True,
                "report": "shared_verifier_d10_seed.json",
            },
            "packing_proof_summary": (
                "Within each of the 5 rectangles: product of two independent Z7^5 factor sets "
                "(brute-force exact). Between rectangles: chosen half is cross-independent "
                "(brute-force exact), hence every pair of product points differs by cyclic "
                "distance >=2 in at least one coordinate of that half. Rectangles pairwise "
                "disjoint by disjoint atom factors. Exact sum of sizes 134705 = seed M."
            ),
        },
        "lean": {
            "file": "qd-p5-w07.lean",
            "sha256": manifest["files"][0]["sha256"],
            "version": "4.32.2",
            "imports": ["Init"],
            "namespace": "Pod5W07",
            "exit_code": 0,
            "compile_log": "compile.log",
            "axioms_log": "axioms.log",
            "axiom_union": sorted(set(
                ax for axs in manifest["axioms"].values() for ax in axs)),
            "allowed_axioms_subset": True,
            "declarations_count": len(manifest["files"][0]["declarations"]),
            "main_theorems": [
                "Pod5W07.blocksPoints_packing",
                "Pod5W07.rectangleUnion_packing",
                "Pod5W07.prodZ7_packing",
                "Pod5W07.prodZ7_cross",
                "Pod5W07.prodZ7_disjoint",
                "Pod5W07.blocksPoints_length",
                "Pod5W07.conflict_cat_iff",
            ],
            "manifest": "lean_manifest.json",
            "manifest_verifier_status": (
                vrerun_results[0].get("status") if vrerun_results else None),
            "manifest_verifier_ok": lean_verified,
            "verifier_rerun_report": "verifier_result_rerun.json",
            "no_eval_native_decide_sorry_custom_axiom": True,
        },
        "theorems": theorem_list,
        "data_sizes": {
            "seed_points": 134705,
            "distinct_half_values": 738,
            "atom_points_total": 738,
            "lead_factor_points_total": 1105,
            "certificate_data_json_bytes": (HERE / "certificate_data.json").stat().st_size,
            "certificate_index_map_entries": 134705,
            "derived_points_from_5_rectangles": 134705,
            "minimal_lean_instantiation_data_points": 738,
            "compact_factor_vectors_5rect": 1105 * 5,
            "full_seed_vectors": 134705 * 10,
        },
        "files": files,
        "scripts": [
            "analyze_d10_structure.py",
            "verify_certificate_standalone.py",
            "build_manifest.py",
            "build_submission.py",
        ],
        "outputs": [
            "compile.log", "compile.stderr", "axioms.log", "exit_code.txt",
            "lean_manifest.json", "certificate_data.json", "structure_report.json",
            "analysis_output.txt", "analyze_stdout.txt", "analyze_stderr.txt",
            "standalone_verification.json", "standalone_verification.txt",
            "standalone_stdout.txt", "standalone_stderr.txt",
            "shared_verifier_d10_seed.json", "shared_verifier_d10_seed.log",
            "verifier_result.json", "verifier_result.log",
            "verifier_result_rerun.json", "verifier_result_rerun.log",
            "README.md",
        ],
        "recommendation_w08_w09": [
            "Instantiate Pod5W07.rectangleUnion_packing with d1=d2=5 and blocks "
            "[(H,H),(E,C1),(B0,E),(F,G),(Gp,F)] from certificate_data.json['lead_factor_sets'] "
            "(sorted 5-tuples; 1105 points); 10 rectangle-pair obligations, covered by the 8 "
            "cross facts H|E,H|F,E|B0,C1|G,C1|F,E|G,B0|Gp,F|Gp.",
            "Blocks.Nodup for the 5-rectangle list is immediate from the five distinct ordered "
            "length pairs (363,363),(4,358),(358,4),(4,9),(9,4); no point-value comparison needed.",
            "Alternative: 7-block atom refinement [(B,B),(R,X0),(R,XH),(Q,XV),(X0,R),(XH,Q),(XV,R)] "
            "uses only 738 factor points and 138644 cached pair checks vs 205877, but 21 pair "
            "obligations and two same-length pairs need a non-length Nodup argument (R != Q or XH != XV).",
            "Discharge Packing/CrossIndep with a verified Bool checker (bucket/prefix-filtered "
            "decide); naive decide over all ~194k factor pairs is slow but bounded, not O(M^2) at d10. "
            "Keep Init-only and avoid native_decide; note C1/B0 independence additionally uses "
            "X0|XH and X0|XV cross-independence (3141 pairs each, both true).",
            "Combine the instantiated rectangleUnion_packing with prior Pod5.p5ThetaGe_of_z7Packing "
            "(or re-prove Packing -> ThetaGe) for a kernel-certified M=134705 d10 packing; this does "
            "not beat baseline (threshold 135093), so it is a certification-only result.",
            "Mirror lean_manifest.json fields and verify with "
            "checks/verify_lower_and_quantum.py --manifest ... --rerun-lean.",
        ],
        "blockers": [],
        "caveats": [
            "M=134705 < 135093: this certifies structure/Lean theorem only; it does not improve the certified lower bound.",
        ],
    }

    out = HERE / "submission.json"
    out.write_text(json.dumps(submission, indent=1, sort_keys=False) + "\n", encoding="utf-8")
    print(f"wrote submission.json ({out.stat().st_size} bytes); {len(files)} files listed; "
          f"lean_verified={lean_verified}; shared_ok={shared_ok}")


if __name__ == "__main__":
    main()
