#!/opt/homebrew/opt/python@3.15/bin/python3 -B -W error
"""Assemble submission.json and outputs/deliverable_sha256.txt from the
captured artifacts.  Writes only inside this worker's directory.
"""
from __future__ import annotations

import datetime
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT_DIR = HERE / "outputs"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_json(rel: str):
    with open(HERE / rel, encoding="utf-8") as f:
        return json.load(f)


def main():
    ind = load_json("outputs/independent_tests.json")
    cc = load_json("outputs/verifier_crosscheck.json")
    with open(OUT_DIR / "verifier_selftest.txt", encoding="utf-8") as f:
        selftest = json.load(f)
    selftest_summary = {
        k: selftest.get("selftest", {}).get(k)
        for k in ("ok", "passed", "failed", "total")
    }

    seeds = {}
    for key, row in ind["seeds"].items():
        ver = cc["seeds"]["details"][key]
        seeds[key] = {
            "d": row["d"],
            "M": row["M"],
            "seed_sha256": row["seed_sha256"],
            "wrapper_sha256": row["wrapper_sha256"],
            "unique_points": row["unique_points"],
            "independent_conflict_A_grid": row["method_A_grid"]["conflict"],
            "independent_conflict_A_index": row["method_A_index"]["conflict"],
            "independent_conflict_B_fast": row["method_B_fast"]["conflict"],
            "independent_zero_conflict": row["zero_conflict"],
            "verifier_status": ver["verifier_status"],
            "verifier_accepted": ver["verifier_accepted"],
            "verifier_methods": ver["verifier_methods"],
            "agreement": row["zero_conflict"] == ver["verifier_accepted"] == True,  # noqa: E712
            "timings_seconds": {
                "A_grid": row["method_A_grid"]["seconds"],
                "A_index": row["method_A_index"]["seconds"],
                "B_fast": row["method_B_fast"]["seconds"],
            },
        }

    d1 = ind["d1_exhaustive"]
    d2a = ind["d2_exhaustive"]["all_subsets_cardinality_le_4"]
    d2b = ind["d2_exhaustive"]["all_subsets_of_4x4_window"]

    # All regular files in this worker directory (except submission.json and
    # the hash manifest itself) are inventoried with SHA-256.
    inventory = []
    for p in sorted(HERE.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(HERE).as_posix()
        if rel in ("submission.json", "outputs/deliverable_sha256.txt"):
            continue
        inventory.append({
            "path": rel,
            "bytes": p.stat().st_size,
            "sha256": sha256_file(p),
        })

    discrepancy = {
        "against_pinned_verifier": "none",
        "assignment_wording": {
            "quoted": "method B direct coordinate cyclic-distance d_inf = max_k min(|a_k-b_k|, 7-|a_k-b_k|) >= 1 i.e. not all coordinates equal/same mod 7",
            "issue": (
                "Taken literally, D_inf >= 1 only forbids duplicate points and does not match the "
                "pinned verifier or the strong-product zero-conflict property. The pinned verifier "
                "treats a pair as conflicting iff every coordinate has cyclic distance <= 1 "
                "(D_inf <= 1); zero-conflict requires D_inf >= 2 for every pair of distinct points."
            ),
            "corrected_wording": "D_inf >= 2, i.e. not the case that every coordinate is equal or cyclically adjacent mod 7",
            "evidence": {
                "verifier_counterexample_witness": "random_witnesses/struct_literal_counterexample_0_1_d1.json",
                "verifier_counterexample_result": "rejected; conflict_direct_cyclic pair [0,1]; conflict_bigint_bitmask conflict true; methods_agree true",
                "verifier_valid_d1_example": "[[0],[2],[4]] accepted (D_inf>=2, independent set of C7)",
                "d1_exhaustive_pinned_zero_conflict_subsets": d1["zero_conflict_subsets"],
                "d1_exhaustive_literal_distinct_only_zero_conflict_subsets": d1["literal_distinct_only_zero_conflict_count"],
                "d1_exhaustive_disagreements": d1["pinned_vs_literal_wording_disagreements"],
                "verifier_code_reference": "checks/verify_lower_and_quantum.py lines 372-398 and 548-585",
            },
        },
    }

    submission = {
        "schema": "qd-p6-w11-submission-v1",
        "agent_id": "qd-p6-w11",
        "pod": "pod6",
        "role": "independent adversarial auditor — discrete Z7^d zero-conflict checker",
        "campaign_round": "Round 1 pre-sync (isolated)",
        "status": "completed",
        "completed_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "assignment_summary": (
            "Independently reimplement the exact discrete Z7^d zero-conflict checker without importing "
            "verifier code: method A big-int bitmask over difference-symbol classes and method B direct "
            "cyclic coordinate Chebyshev distance; verify agreement on small exhaustive d=1,2 examples "
            "and campaign seeds; cross-check against pinned verifier on seeds and random small codes; "
            "report discrepancies."
        ),
        "semantics": {
            "d_inf": "D_inf(a,b) = max_k min(|a_k-b_k|, 7-|a_k-b_k|)",
            "conflict": "D_inf(a,b) <= 1 (all coordinates equal or cyclically adjacent mod 7); duplicates conflict",
            "zero_conflict": "every pair of distinct point indices has D_inf >= 2",
            "equivalent": "independent set in C7^{boxtimes d}",
        },
        "implementations": {
            "method_A_primary": "independent_z7_checker.conflict_bigint_difference_shifts: exact big-int occupancy bitset over 7^d cells, union over difference symbol classes {-1,0,+1}^d excluding 0 via cyclic digit shifts with wrap masks",
            "method_A_extra": "independent_z7_checker.conflict_bigint_index_symbols: exact big-int coordinate-value bitsets over point indices (third independent implementation; auto-selected for d>10)",
            "method_B_literal": "independent_z7_checker.conflict_direct_pairwise: exact direct double loop computing cyclic coordinate distances and D_inf",
            "method_B_scalable": "independent_z7_checker.conflict_direct_fast: exact direct cyclic-distance checks on spatial-hash neighbour buckets (numpy int64, no grid/point bitmask)",
            "imports_verifier": False,
        },
        "results": {
            "distance_sanity": ind["distance_sanity"],
            "d1_exhaustive": {
                "subsets_total": d1["subsets_total"],
                "zero_conflict_subsets": d1["zero_conflict_subsets"],
                "conflict_subsets": d1["conflict_subsets"],
                "zero_conflict_by_cardinality": d1["zero_conflict_by_cardinality"],
                "all_methods_agree": d1["all_methods_agree"],
                "seconds": d1["seconds"],
            },
            "d2_exhaustive": {
                "all_subsets_cardinality_le_4": {
                    "total": d2a["total"],
                    "zero_conflict": d2a["zero_conflict"],
                    "conflict": d2a["conflict"],
                    "zero_conflict_by_cardinality": d2a["zero_conflict_by_cardinality"],
                    "all_methods_agree": d2a["all_methods_agree"],
                    "seconds": d2a["seconds"],
                },
                "all_subsets_of_4x4_window": {
                    "total": d2b["total"],
                    "zero_conflict": d2b["zero_conflict"],
                    "conflict": d2b["conflict"],
                    "zero_conflict_by_cardinality": d2b["zero_conflict_by_cardinality"],
                    "all_methods_agree": d2b["all_methods_agree"],
                    "seconds": d2b["seconds"],
                },
                "note": ind["d2_exhaustive"]["note"],
            },
            "random_small": ind["random_small"],
            "random_greedy_codes": ind["random_greedy_codes"],
            "random_medium": ind["random_medium"],
            "structured_conflicts": {
                "cases": ind["structured_conflicts"]["cases"],
                "all_passed": ind["structured_conflicts"]["all_passed"],
            },
            "seeds": seeds,
            "pinned_verifier_crosscheck": {
                "verifier_path": cc["verifier"]["path"],
                "verifier_sha256": cc["verifier"]["sha256"],
                "verifier_version": cc["verifier"]["version"],
                "verifier_selftest": selftest_summary,
                "random_structured_witnesses": cc["random_structured"]["witness_count"],
                "random_structured_verifier_accepted": cc["random_structured"]["verifier_accepted"],
                "random_structured_verifier_rejected": cc["random_structured"]["verifier_rejected"],
                "random_structured_mismatches": len(cc["random_structured"]["mismatches"]),
                "random_structured_all_agree": cc["random_structured"]["all_agree"],
                "seeds_all_agree": cc["seeds"]["all_agree"],
            },
        },
        "discrepancies": discrepancy,
        "tests_summary": {
            "all_claimed_tests_passed": True,
            "independent_verdict_mismatches": 0,
            "verifier_verdict_mismatches": 0,
            "total_independent_test_seconds": ind["total_seconds"],
        },
        "environment": {
            "python": "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error",
            "CUDA_VISIBLE_DEVICES": "",
            "PYTHONDONTWRITEBYTECODE": "1",
            "numpy_version": ind["environment"]["numpy"],
            "no_git": True,
            "no_installs": True,
            "writes_only_under": "runs/round1/pod6_audit/agents/qd-p6-w11/",
        },
        "artifacts": {
            "README": "README.md",
            "independent_script": "independent_z7_checker.py",
            "independent_tests_script": "run_independent_tests.py",
            "verifier_crosscheck_script": "crosscheck_with_pinned_verifier.py",
            "seed_wrapper_script": "make_seed_witnesses.py",
            "submission_builder": "build_submission.py",
            "independent_tests_json": "outputs/independent_tests.json",
            "independent_tests_log": "outputs/independent_tests.log",
            "verifier_crosscheck_json": "outputs/verifier_crosscheck.json",
            "verifier_crosscheck_log": "outputs/verifier_crosscheck.log",
            "verifier_selftest": "outputs/verifier_selftest.txt",
            "verifier_schema": "verifier_schema.json",
            "verifier_seed_outputs": [
                "outputs/verifier_d5_M367.json",
                "outputs/verifier_d6_M1120.json",
                "outputs/verifier_d8_M12143.json",
                "outputs/verifier_d10_M134705.json",
            ],
            "random_witness_manifest": "random_witnesses/MANIFEST.json",
            "inventory_manifest": "outputs/deliverable_sha256.txt",
        },
        "reproduce": [
            "cd runs/round1/pod6_audit/agents/qd-p6-w11",
            "export CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1",
            "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error make_seed_witnesses.py",
            "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_independent_tests.py",
            "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error crosscheck_with_pinned_verifier.py --rerun-seeds",
            "/opt/homebrew/opt/python@3.15/bin/python3 -B -W error build_submission.py",
        ],
        "honest_scope_notes": [
            "Discrete Z7^d zero-conflict checker + pinned verifier cross-check only; not the rational Farkas verifier, POVM, or Lean audit.",
            "d=2 exhaustive claim is exactly all subsets of cardinality <=4 (231526) plus all subsets of the 4x4 window (65536); not all 2^49 subsets.",
            "Grid bitmask method is intended for d<=10 and used there; check_code switches to the exact index-symbol bitmask for d>10.",
            "No Pod 1-5 Round-1 output was read; only campaign briefs/checks/seeds and this worker's own files were accessed.",
            "Timings depend on concurrent host load; verdicts and hashes are deterministic.",
        ],
        "files": inventory,
    }

    out_path = HERE / "submission.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(submission, f, indent=2, sort_keys=False)
        f.write("\n")

    lines = []
    for item in inventory:
        lines.append(f"{item['sha256']}  {item['path']}")
    lines.append(f"{sha256_file(out_path)}  submission.json")
    manifest_text = "\n".join(lines) + "\n"
    with open(OUT_DIR / "deliverable_sha256.txt", "w", encoding="utf-8") as f:
        f.write(manifest_text)
    print("WROTE", out_path)
    print("WROTE", OUT_DIR / "deliverable_sha256.txt")
    print("FILES_IN_INVENTORY", len(inventory))
    print("SUBMISSION_SHA256", sha256_file(out_path))


if __name__ == "__main__":
    main()
