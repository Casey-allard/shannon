#!/usr/bin/env python3
"""Measure dual-method agreement on the read-only campaign seed files.

Run with:

    CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
        measure_seeds.py

The seed files under ``<campaign>/seeds/`` are inputs only and are never
modified.  This script verifies every full seed file with both exact methods
of ``discrete_z7_verifier.py`` and additionally runs two deterministic
seed-derived negative mutations per seed (append a duplicate point; append a
point at cyclic offset +1 in every coordinate from point 0).  Agreement is
measured on the complete conflict-pair lists, not only on booleans.

Writes ``outputs/seed_agreement.json`` and prints one PASS/FAIL line per check.
Timings are measured once and are informational only; they are not used in any
acceptance decision.
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
import time
from pathlib import Path

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
import discrete_z7_verifier as V  # noqa: E402

CAMPAIGN_ROOT = BASE.parents[4]
SEED_DIR = CAMPAIGN_ROOT / "seeds"
OUT_DIR = BASE / "outputs"
OUT_PATH = OUT_DIR / "seed_agreement.json"
FILENAME_RE = re.compile(r"^d(\d+)_M(\d+)\.txt$")
# Mutations (duplicate / injected near-conflict) are evaluated on a
# deterministic prefix of at most this many seed points.  The unmodified
# seed is always verified in full with both methods.
MUTATION_PREFIX = 2000

CHECKS: list[dict] = []


def record(name: str, passed: bool, detail=None) -> bool:
    entry = {"name": name, "pass": bool(passed)}
    if detail is not None:
        entry["detail"] = detail
    CHECKS.append(entry)
    suffix = "" if detail is None else f" :: {detail}"
    print(("PASS " if passed else "FAIL ") + name + suffix, flush=True)
    return bool(passed)


def pair_digest(pairs: list[tuple[int, int]]) -> str:
    text = "\n".join(f"{j},{k}" for j, k in pairs).encode("ascii")
    return hashlib.sha256(text).hexdigest()


def as_lists(pairs: list[tuple[int, int]]) -> list[list[int]]:
    return [[j, k] for j, k in pairs]


def run_both(points: list[tuple[int, ...]], d: int) -> dict:
    """Run both exact methods once, timed, and compare complete pair lists."""
    t0 = time.perf_counter()
    pairs_a = V.conflict_pairs_bitmask(points, d)
    t_a = time.perf_counter() - t0
    t0 = time.perf_counter()
    pairs_b = V.conflict_pairs_direct(points, d)
    t_b = time.perf_counter() - t0
    hc_a = V.has_conflict_bitmask(points, d)
    hc_b = V.has_conflict_direct(points, d)
    agree = pairs_a == pairs_b
    return {
        "bitmask_conflict_count": len(pairs_a),
        "direct_conflict_count": len(pairs_b),
        "agree": agree,
        "bitmask_elapsed_s": round(t_a, 6),
        "direct_elapsed_s": round(t_b, 6),
        "bitmask_has_conflict": hc_a,
        "direct_has_conflict": hc_b,
        "booleans_agree": hc_a == hc_b == bool(pairs_a),
        "pair_list_sha256": pair_digest(pairs_a),
        "first_pair": as_lists(pairs_a[:1]),
        "pairs": as_lists(pairs_a),
    }


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    if not SEED_DIR.is_dir():
        print(f"ERROR: seed directory not found: {SEED_DIR}", file=sys.stderr)
        return 2
    seed_paths = sorted(SEED_DIR.glob("d*_M*.txt"))
    if not seed_paths:
        print(f"ERROR: no seed files under {SEED_DIR}", file=sys.stderr)
        return 2

    report = {
        "tool": "measure_seeds.py",
        "agent": "lq-p6-w01",
        "seeds_dir": "seeds/",
        "method_a": "conflict_pairs_bitmask (big-integer coordinate/residue bitsets)",
        "method_b": "conflict_pairs_direct (direct cyclic-coordinate Chebyshev pair loop)",
        "files": [],
        "checks": CHECKS,
    }

    total_points = 0
    total_conflict_pairs_base = 0
    total_conflict_pairs_mutations = 0
    all_base_agree = True
    all_base_zero = True
    all_format_ok = True
    all_mutations_agree = True
    all_duplicate_expected = True
    all_near_expected = True

    for seed_path in seed_paths:
        match = FILENAME_RE.match(seed_path.name)
        if match is None:
            record(f"seed_name_{seed_path.name}", False, "filename does not match d<D>_M<M>.txt")
            all_format_ok = False
            continue
        d = int(match.group(1))
        expected_M = int(match.group(2))
        raw_bytes = seed_path.read_bytes()
        sha256 = hashlib.sha256(raw_bytes).hexdigest()
        loaded = V.seed_file_to_witness(
            seed_path,
            d,
            claimed_M=expected_M,
            witness_id=f"seed:{seed_path.name}",
        )
        if not loaded["ok"]:
            record(
                f"seed_parse_{seed_path.name}",
                False,
                f"parse errors: {loaded['parse_errors'][:3]}",
            )
            all_format_ok = False
            continue
        doc = loaded["doc"]
        validation = V.validate_discrete_witness(doc)
        format_ok = validation["format_ok"]
        points = [tuple(p) for p in doc["points"]]
        parse_ok = len(points) == expected_M
        record(
            f"seed_{seed_path.name}_parse_and_format",
            format_ok and parse_ok,
            f"d={d} expected_M={expected_M} parsed={len(points)} format_ok={format_ok} "
            f"sha256={sha256[:16]}",
        )
        all_format_ok = all_format_ok and format_ok and parse_ok
        total_points += len(points)

        # ---- base full seed -------------------------------------------------
        base = run_both(points, d)
        zero_conflict = (
            base["agree"]
            and base["bitmask_conflict_count"] == 0
            and base["direct_conflict_count"] == 0
            and base["booleans_agree"]
        )
        record(
            f"seed_{seed_path.name}_dual_method_zero_conflict",
            zero_conflict,
            f"M={len(points)} bitmask_pairs={base['bitmask_conflict_count']} "
            f"direct_pairs={base['direct_conflict_count']} agree={base['agree']} "
            f"t_bitmask={base['bitmask_elapsed_s']}s t_direct={base['direct_elapsed_s']}s",
        )
        all_base_agree = all_base_agree and base["agree"] and base["booleans_agree"]
        all_base_zero = all_base_zero and zero_conflict
        total_conflict_pairs_base += base["bitmask_conflict_count"]

        mut_points = points[:MUTATION_PREFIX]

        # ---- mutation 1: append duplicate of point 0 ------------------------
        dup_points = mut_points + [mut_points[0]]
        dup = run_both(dup_points, d)
        expected_dup_pairs = [[0, len(mut_points)]]
        dup_agree = dup["agree"] and dup["booleans_agree"]
        dup_expected = dup["pairs"] == expected_dup_pairs and dup["bitmask_conflict_count"] == 1
        record(
            f"seed_{seed_path.name}_mutation_duplicate_agrees",
            dup_agree and dup_expected,
            f"pairs={dup['pairs']} expected={expected_dup_pairs} agree={dup['agree']}",
        )
        all_mutations_agree = all_mutations_agree and dup_agree
        all_duplicate_expected = all_duplicate_expected and dup_expected
        total_conflict_pairs_mutations += dup["bitmask_conflict_count"]

        # ---- mutation 2: append a point at +1 mod 7 in every coordinate -----
        q = [(c + 1) % 7 for c in mut_points[0]]
        near_points = mut_points + [tuple(q)]
        near = run_both(near_points, d)
        near_agree = near["agree"] and near["booleans_agree"]
        expected_pair = [0, len(mut_points)]
        near_expected = expected_pair in (near["pairs"] or [])
        record(
            f"seed_{seed_path.name}_mutation_near_conflict_agrees",
            near_agree and near_expected,
            f"pairs={near['bitmask_conflict_count']} first={near['first_pair']} "
            f"contains_{expected_pair}={near_expected} agree={near['agree']}",
        )
        all_mutations_agree = all_mutations_agree and near_agree
        all_near_expected = all_near_expected and near_expected
        total_conflict_pairs_mutations += near["bitmask_conflict_count"]

        beats = V.beats_certified_baseline(d, len(points))
        report["files"].append(
            {
                "file": seed_path.name,
                "d": d,
                "claimed_M": expected_M,
                "num_points": len(points),
                "sha256": sha256,
                "format_ok": format_ok,
                "validation_errors": validation["errors"],
                "beats_certified_baseline": beats,
                "base": base,
                "mutation_input_points": len(mut_points),
                "mutations": {
                    "duplicate_append": {
                        **dup,
                        "expected_pairs": expected_dup_pairs,
                        "expected_exact": dup_expected,
                    },
                    "near_conflict_append": {
                        **near,
                        "expected_pair_present": expected_pair,
                        "expected_present": near_expected,
                    },
                },
            }
        )
        # Checkpoint the report after each completed seed file.
        report["checks"] = CHECKS
        OUT_PATH.write_text(
            json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )

    summary = {
        "files": len(report["files"]),
        "total_points": total_points,
        "all_format_ok": all_format_ok,
        "all_base_methods_agree": all_base_agree,
        "all_base_zero_conflict": all_base_zero,
        "base_conflict_pairs_total": total_conflict_pairs_base,
        "mutation_cases": 2 * len(report["files"]),
        "all_mutations_methods_agree": all_mutations_agree,
        "all_duplicate_mutations_expected_exact_pair": all_duplicate_expected,
        "all_near_conflict_mutations_contain_expected_pair": all_near_expected,
        "mutation_conflict_pairs_total": total_conflict_pairs_mutations,
        "all_passed": (
            all_format_ok
            and all_base_agree
            and all_base_zero
            and all_mutations_agree
            and all_duplicate_expected
            and all_near_expected
        ),
    }
    report["summary"] = summary
    OUT_PATH.write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    record(
        "seed_agreement_summary",
        summary["all_passed"],
        json.dumps(summary, sort_keys=True),
    )
    # Checks list lives in the report; refresh the saved copy with final check.
    report["checks"] = CHECKS
    OUT_PATH.write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    passed = sum(1 for c in CHECKS if c["pass"])
    print(f"SUMMARY {passed}/{len(CHECKS)} checks passed; report={OUT_PATH.name}")
    return 0 if passed == len(CHECKS) else 1


if __name__ == "__main__":
    raise SystemExit(main())
