#!/usr/bin/env python3
"""Self-test driver for witness_check.py (p6-w17).

The driver:
  1. constructs exact maximum independent sets of C7^{boxtimes d} for
     d = 1 and d = 2 by exhaustive bitset branch-and-bound;
  2. exercises the importable API and the CLI on valid coordinate and
     base-7-integer witnesses;
  3. verifies rejection of duplicates, adjacent pairs, out-of-range
     coordinates, float vertices, claimed-size mismatches, dimension
     mismatches, and a deterministic random 50-vertex d=4 set;
  4. canonicalizes and validates every staged record-code witness found
     in the permitted non-pod repository paths for M in
     {108, 367, 1109, 3670, 3686}, plus the bundled M=10 and M=33 records,
     recording full SHA-256 hashes and exact verdicts.

All arithmetic is exact integer arithmetic.  No candidate evaluator is
imported.  The script is deterministic and prints one JSON object.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import os
import random
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import witness_check as wc  # noqa: E402


def find_repo_root(start: Path) -> Path:
    for candidate in (start, *start.parents):
        if (candidate / "lakefile.toml").is_file():
            return candidate
    raise RuntimeError(f"could not locate lakefile.toml above {start}")


REPO_ROOT = find_repo_root(HERE)
WITNESS_CHECK_PATH = HERE / "witness_check.py"


def encode_big_endian(coords: list[list[int]], d: int) -> list[int]:
    return [sum(int(coords_row[j]) * 7 ** (d - 1 - j) for j in range(d)) for coords_row in coords]


def decode_big_endian(value: int, d: int) -> list[int]:
    return [(int(value) // (7 ** (d - 1 - j))) % 7 for j in range(d)]


def is_adjacent_oracle(u: list[int], v: list[int]) -> bool:
    if u == v:
        return False
    return all(((u[j] - v[j]) % 7) in (0, 1, 6) for j in range(len(u)))


def pairwise_adjacency_oracle(
    coords: list[list[int]],
) -> tuple[int, list[list[list[int]]] | None]:
    """Independent direct all-pairs O(M^2) oracle, used on small sets."""
    count = 0
    first: list[list[list[int]]] | None = None
    n = len(coords)
    for i in range(n):
        for j in range(i + 1, n):
            if is_adjacent_oracle(coords[i], coords[j]):
                count += 1
                if first is None:
                    first = [list(coords[i]), list(coords[j])]
    return count, first


def exact_maximum_independent_set_d1_d2(d: int) -> tuple[list[list[int]], int]:
    """Exhaustive maximum-independent-set search for d=1 or d=2.

    We work in the complement graph (a clique in the complement is an
    independent set in C7^{boxtimes d}).  The search fixes vertex 0 by
    translation invariance of Z_7^d and uses a greedy-colouring upper bound
    (standard bitset maximum-clique branch-and-bound).  Thus the returned
    cardinalities 3 and 10 are machine-checked upper bounds, not guesses.
    """
    if d not in (1, 2):
        raise ValueError("this exact constructor is only for d=1,2")

    vertices = list(itertools.product(range(7), repeat=d))
    n = len(vertices)
    adjacency = [0] * n
    for i, u in enumerate(vertices):
        mask = 0
        for j, v in enumerate(vertices):
            if i == j:
                continue
            if all(((u[k] - v[k]) % 7) in (0, 1, 6) for k in range(d)):
                mask |= 1 << j
        adjacency[i] = mask

    all_mask = (1 << n) - 1
    complement = [all_mask & ~adjacency[i] & ~(1 << i) for i in range(n)]
    best: list[int] = []
    nodes = 0

    def colour_sort(candidates: int) -> tuple[list[int], list[int]]:
        order: list[int] = []
        bounds: list[int] = []
        remaining = candidates
        colour = 0
        while remaining:
            colour += 1
            available = remaining
            while available:
                lsb = available & -available
                v = lsb.bit_length() - 1
                order.append(v)
                bounds.append(colour)
                remaining ^= lsb
                available ^= lsb
                available &= ~complement[v]
        return order, bounds

    def expand(clique: list[int], candidates: int) -> None:
        nonlocal best, nodes
        nodes += 1
        if not candidates:
            if len(clique) > len(best):
                best = clique.copy()
            return
        order, bounds = colour_sort(candidates)
        for idx in range(len(order) - 1, -1, -1):
            if len(clique) + bounds[idx] <= len(best):
                return
            v = order[idx]
            bit = 1 << v
            if not (candidates & bit):
                continue
            candidates ^= bit
            expand(clique + [v], candidates & complement[v])

    # Translation invariance: a translate of every independent set contains 0.
    expand([0], complement[0])

    coords = [list(vertices[v]) for v in sorted(best)]
    oracle_pairs, _ = pairwise_adjacency_oracle(coords)
    if oracle_pairs != 0:
        raise AssertionError("exact constructor returned a non-independent set")
    return coords, nodes


RECORD_SPECS: list[dict[str, Any]] = [
    {
        "label": "external_bundle_k2_10",
        "path": "external/c7_proof_bundle/certificates/witness_k2_10.json",
        "d": 2,
        "size": 10,
        "schema": "bundle_words",
    },
    {
        "label": "external_bundle_k3_33",
        "path": "external/c7_proof_bundle/certificates/witness_k3_33.json",
        "d": 3,
        "size": 33,
        "schema": "bundle_words",
    },
    {
        "label": "external_bundle_k4_108",
        "path": "external/c7_proof_bundle/certificates/witness_k4_108.json",
        "d": 4,
        "size": 108,
        "schema": "bundle_words",
    },
    {
        "label": "external_bundle_k5_367",
        "path": "external/c7_proof_bundle/certificates/witness_k5_367.json",
        "d": 5,
        "size": 367,
        "schema": "bundle_words",
    },
    {
        "label": "external_bundle_k7_3686",
        "path": "external/c7_proof_bundle/certificates/witness_k7_3686.json",
        "d": 7,
        "size": 3686,
        "schema": "bundle_words",
    },
    {
        "label": "stage12_seed_d4_108",
        "path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
        "d": 4,
        "size": 108,
        "schema": "coord_txt",
    },
    {
        "label": "stage12_seed_d5_367",
        "path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
        "d": 5,
        "size": 367,
        "schema": "coord_txt",
    },
    {
        "label": "stage12_seed_d6_1109",
        "path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt",
        "d": 6,
        "size": 1109,
        "schema": "coord_txt",
    },
    {
        "label": "stage12_seed_d7_3686",
        "path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
        "d": 7,
        "size": 3686,
        "schema": "coord_txt",
    },
    {
        "label": "stage12_decoded_core_d6_1109",
        "path": "research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_r2b_batch_core_M1109.json",
        "d": 6,
        "size": 1109,
        "schema": "decoded_json",
    },
    {
        "label": "stage20_c3_c7_d7_3686",
        "path": "research/02_discovery_stages/stage20/engines/witness_c3_c7_d7.json",
        "d": 7,
        "size": 3686,
        "schema": "stage20_wrapped_json",
    },
    {
        "label": "stage5_WIT_CAL4_d4_108",
        "path": "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL4_d4_sz108.txt",
        "d": 4,
        "size": 108,
        "schema": "int_txt",
    },
    {
        "label": "stage5_WIT_CAL5_d5_367",
        "path": "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL5_d5_sz367.txt",
        "d": 5,
        "size": 367,
        "schema": "int_txt",
    },
    {
        "label": "stage5_WIT_STRIKE2_d5_367",
        "path": "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_STRIKE2_D5_FINAL_d5_sz367.txt",
        "d": 5,
        "size": 367,
        "schema": "int_txt",
    },
    {
        "label": "stage5_WIT_STRIKE3_d7_3670",
        "path": "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_STRIKE3_D7_FINAL_d7_sz3670.txt",
        "d": 7,
        "size": 3670,
        "schema": "int_txt",
    },
    {
        "label": "stage22_wa_c2_d7_3670",
        "path": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt",
        "d": 7,
        "size": 3670,
        "schema": "coord_txt",
    },
    {
        "label": "stage25_d7_seed_3670_chiral",
        "path": "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json",
        "d": 7,
        "size": 3670,
        "schema": "canonical_json",
    },
]


def canonicalize_source(
    repo_root: Path,
    spec: dict[str, Any],
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Read a permitted staged witness file and return (canonical witness, metadata)."""
    path = repo_root / spec["path"]
    raw_bytes = path.read_bytes()
    meta = {
        "bytes": len(raw_bytes),
        "sha256": hashlib.sha256(raw_bytes).hexdigest(),
    }
    schema = spec["schema"]
    d = int(spec["d"])
    expected = int(spec["size"])

    if schema == "bundle_words":
        payload = json.loads(raw_bytes.decode("utf-8"))
        meta["source_d"] = payload.get("k")
        meta["source_size"] = payload.get("size")
        meta["source_pairs_verified"] = payload.get("pairs_verified")
        canonical = {"d": payload["k"], "size": payload["size"], "vertices": payload["words"]}
        return canonical, meta

    if schema == "decoded_json":
        payload = json.loads(raw_bytes.decode("utf-8"))
        meta["source_d"] = payload.get("d")
        meta["source_size"] = payload.get("M")
        canonical = {"d": payload["d"], "size": payload["M"], "vertices": payload["words"]}
        return canonical, meta

    if schema == "canonical_json":
        payload = json.loads(raw_bytes.decode("utf-8"))
        meta["source_d"] = payload.get("d")
        meta["source_size"] = payload.get("size")
        canonical = {"d": payload["d"], "size": payload["size"], "vertices": payload["vertices"]}
        return canonical, meta

    if schema == "stage20_wrapped_json":
        payload = json.loads(raw_bytes.decode("utf-8"))
        meta["source_d"] = payload.get("d")
        meta["source_size"] = payload.get("size")
        vertices: list[list[int]] = []
        for entry in payload["vertices"]:
            if not (isinstance(entry, list) and len(entry) == 2 and entry[0] == 0):
                raise ValueError("unexpected non-hyperplane-wrapper entry in stage20 witness")
            vertices.append(entry[1])
        canonical = {"d": payload["d"], "size": payload["size"], "vertices": vertices}
        return canonical, meta

    if schema == "coord_txt":
        lines = [line.strip() for line in raw_bytes.decode("utf-8").splitlines() if line.strip()]
        vertices = [[int(token) for token in line.split()] for line in lines]
        meta["source_d"] = d if all(len(row) == d for row in vertices) else None
        meta["source_size"] = expected
        canonical = {"d": d, "size": expected, "vertices": vertices}
        return canonical, meta

    if schema == "int_txt":
        tokens: list[int] = []
        for line in raw_bytes.decode("utf-8").splitlines():
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            tokens.extend(int(token) for token in stripped.split())
        meta["source_d"] = None
        meta["source_size"] = expected
        canonical = {"d": d, "size": expected, "vertices": tokens}
        return canonical, meta

    raise ValueError(f"unknown schema {schema!r}")


def validate_record_witnesses() -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    for spec in RECORD_SPECS:
        path = REPO_ROOT / spec["path"]
        if not path.is_file():
            records.append(
                {
                    "label": spec["label"],
                    "path": spec["path"],
                    "d": spec["d"],
                    "expected_size": spec["size"],
                    "source_format": spec["schema"],
                    "found": False,
                    "valid": False,
                    "error_codes": ["missing_file"],
                }
            )
            continue
        try:
            canonical, meta = canonicalize_source(REPO_ROOT, spec)
            verdict = wc.check_witness(canonical, spec["d"])
        except Exception as exc:  # noqa: BLE001 - report malformed records, do not hide
            records.append(
                {
                    "label": spec["label"],
                    "path": spec["path"],
                    "d": spec["d"],
                    "expected_size": spec["size"],
                    "source_format": spec["schema"],
                    "found": True,
                    "valid": False,
                    "error_codes": ["adapter_error"],
                    "adapter_error": f"{type(exc).__name__}: {exc}",
                }
            )
            continue

        records.append(
            {
                "label": spec["label"],
                "path": spec["path"],
                "d": spec["d"],
                "expected_size": spec["size"],
                "source_format": spec["schema"],
                "found": True,
                "bytes": meta["bytes"],
                "sha256": meta["sha256"],
                "source_declared_d": meta.get("source_d"),
                "source_declared_size": meta.get("source_size"),
                "source_declared_pairs_verified": meta.get("source_pairs_verified"),
                "valid": verdict["valid"],
                "verdict": verdict["verdict"],
                "representation": verdict["representation"],
                "actual_vertices": verdict["actual_vertices"],
                "unique_vertices": verdict["unique_vertices"],
                "duplicate_vertices": verdict["duplicate_vertices"],
                "invalid_type_vertices": verdict["invalid_type_vertices"],
                "out_of_range_vertices": verdict["out_of_range_vertices"],
                "adjacency_checked": verdict["adjacency_checked"],
                "unordered_pairs": verdict["unordered_pairs"],
                "neighbor_offsets_enumerated": verdict["neighbor_offsets_enumerated"],
                "ordered_adjacency_hits": verdict["ordered_adjacency_hits"],
                "adjacent_pairs": verdict["adjacent_pairs"],
                "first_adjacent_pair": verdict["first_adjacent_pair"],
                "error_codes": verdict["error_codes"],
            }
        )
    return records


def run_cli_case(
    tmpdir: Path,
    env: dict[str, str],
    name: str,
    payload: object,
    cli_d: int,
) -> tuple[int, dict[str, Any] | None, str]:
    path = tmpdir / f"{name}.json"
    path.write_text(json.dumps(payload), encoding="utf-8")
    proc = subprocess.run(
        [
            sys.executable,
            "-B",
            "-W",
            "error",
            str(WITNESS_CHECK_PATH),
            "--witness",
            str(path),
            "--d",
            str(cli_d),
        ],
        cwd=str(REPO_ROOT),
        env=env,
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    try:
        stdout_json = json.loads(proc.stdout)
    except Exception:  # noqa: BLE001 - recorded as a failed CLI test
        stdout_json = None
    return proc.returncode, stdout_json, proc.stderr


def main() -> int:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"

    # 1. Exact synthetic maximum sets for d=1 and d=2.
    synthetic: dict[str, Any] = {}
    synthetic_coords: dict[int, list[list[int]]] = {}
    for d, expected_max in ((1, 3), (2, 10)):
        coords, nodes = exact_maximum_independent_set_d1_d2(d)
        if len(coords) != expected_max:
            raise AssertionError(f"exact search d={d} returned {len(coords)}, expected {expected_max}")
        verdict = wc.check_witness({"d": d, "size": len(coords), "vertices": coords}, d)
        oracle_pairs, _ = pairwise_adjacency_oracle(coords)
        synthetic_coords[d] = coords
        synthetic[str(d)] = {
            "d": d,
            "exact_maximum_size": len(coords),
            "vertices": coords,
            "exact_search_nodes": nodes,
            "exhaustive_branch_and_bound": True,
            "validator_valid": verdict["valid"],
            "validator_adjacent_pairs": verdict["adjacent_pairs"],
            "pairwise_oracle_adjacent_pairs": oracle_pairs,
        }

    # 2. Deterministic random 50-vertex set in C7^{boxtimes 4}.
    rng = random.Random(20261220)
    random_ids = rng.sample(range(7**4), 50)
    random_coords = [decode_big_endian(value, 4) for value in random_ids]
    random_oracle_pairs, random_oracle_first = pairwise_adjacency_oracle(random_coords)

    # 3. CLI tests (valid formats and adversarial corruptions).
    d1_coords = synthetic_coords[1]
    d2_coords = synthetic_coords[2]
    d2_base7 = encode_big_endian(d2_coords, 2)
    duplicate_coords = [row.copy() for row in d2_coords] + [d2_coords[0].copy()]
    adjacent_coords = [[0], [2], [1]]
    adjacent_oracle_pairs, _ = pairwise_adjacency_oracle(adjacent_coords)

    cli_cases: list[tuple[str, object, int, bool, list[str], str | None]] = [
        (
            "valid_d1_coordinate_tuple",
            {"d": 1, "size": 3, "vertices": d1_coords},
            1,
            True,
            [],
            "The d=1 exact maximum set from exhaustive search must be accepted.",
        ),
        (
            "valid_d2_big_endian_base7",
            {"d": 2, "size": 10, "vertices": d2_base7},
            2,
            True,
            [],
            "The d=2 exact maximum set encoded as big-endian base-7 IDs must be accepted.",
        ),
        (
            "reject_d2_duplicate_vertex",
            {"d": 2, "size": len(duplicate_coords), "vertices": duplicate_coords},
            2,
            False,
            ["duplicate_vertices", "claimed_size_mismatch_unique"],
            "Appending a duplicate of vertex 0 must be rejected.",
        ),
        (
            "reject_d1_adjacent_pair",
            {"d": 1, "size": 3, "vertices": adjacent_coords},
            1,
            False,
            ["adjacent_pair"],
            "Set [[0],[2],[1]] contains the adjacent pairs {0,1} and {1,2}.",
        ),
        (
            "reject_d1_out_of_range_base7",
            {"d": 1, "size": 3, "vertices": [0, 2, 7]},
            1,
            False,
            ["out_of_range"],
            "For d=1 the base-7 ID 7 is outside [0,6].",
        ),
        (
            "reject_d1_float_vertex",
            {"d": 1, "size": 3, "vertices": [[0.0], [2], [4]]},
            1,
            False,
            ["invalid_vertex_type"],
            "Integral-valued float 0.0 must still be rejected as a non-integer type.",
        ),
        (
            "reject_d1_claimed_size_mismatch",
            {"d": 1, "size": 4, "vertices": d1_coords},
            1,
            False,
            ["claimed_size_mismatch_raw_length", "claimed_size_mismatch_unique"],
            "Claiming M=4 for three distinct vertices must be rejected.",
        ),
        (
            "reject_dimension_mismatch",
            {"d": 1, "size": 3, "vertices": d1_coords},
            2,
            False,
            ["dimension_mismatch"],
            "A witness declared d=1 must not be accepted under --d 2.",
        ),
        (
            "reject_random_d4_50_vertices",
            {"d": 4, "size": 50, "vertices": random_coords},
            4,
            False,
            ["adjacent_pair"],
            "A deterministic random 50-vertex set in C7^{boxtimes 4} must be rejected.",
        ),
    ]

    cli_tests: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="p6_w17_selftest_") as tmp:
        tmpdir = Path(tmp)
        for name, payload, cli_d, expected_valid, required_errors, description in cli_cases:
            exit_code, verdict, stderr = run_cli_case(tmpdir, env, name, payload, cli_d)
            expected_exit = 0 if expected_valid else 1
            observed_valid = bool(verdict.get("valid")) if isinstance(verdict, dict) else False
            error_codes = list(verdict.get("error_codes", [])) if isinstance(verdict, dict) else []
            passed = (
                exit_code == expected_exit
                and stderr == ""
                and verdict is not None
                and observed_valid == expected_valid
                and all(code in error_codes for code in required_errors)
            )
            entry: dict[str, Any] = {
                "name": name,
                "description": description,
                "cli_d": cli_d,
                "expected_valid": expected_valid,
                "expected_exit_code": expected_exit,
                "observed_exit_code": exit_code,
                "stderr": stderr,
                "passed": passed,
                "verdict": verdict,
            }
            if name == "reject_random_d4_50_vertices" and isinstance(verdict, dict):
                oracle_match = verdict.get("adjacent_pairs") == random_oracle_pairs
                entry["pairwise_oracle_adjacent_pairs"] = random_oracle_pairs
                entry["pairwise_oracle_first_pair"] = random_oracle_first
                entry["validator_matches_pairwise_oracle"] = oracle_match
                entry["passed"] = bool(passed and oracle_match)
            if name == "reject_d1_adjacent_pair" and isinstance(verdict, dict):
                oracle_match = verdict.get("adjacent_pairs") == adjacent_oracle_pairs
                entry["pairwise_oracle_adjacent_pairs"] = adjacent_oracle_pairs
                entry["validator_matches_pairwise_oracle"] = oracle_match
                entry["passed"] = bool(passed and oracle_match)
            cli_tests.append(entry)

    # 4. Validate every staged record-code witness located in permitted paths.
    record_witnesses = validate_record_witnesses()

    required_sizes = [108, 367, 1109, 3670, 3686]
    size_summary: dict[str, Any] = {}
    for size in required_sizes:
        matching = [entry for entry in record_witnesses if entry["expected_size"] == size]
        size_summary[str(size)] = {
            "found": len(matching) > 0,
            "files_checked": len(matching),
            "all_valid": bool(matching) and all(entry["valid"] for entry in matching),
            "labels": [entry["label"] for entry in matching],
        }

    cli_passed = sum(1 for entry in cli_tests if entry["passed"])
    records_accepted = sum(1 for entry in record_witnesses if entry["valid"])
    all_cli_passed = cli_passed == len(cli_tests)
    all_records_accepted = records_accepted == len(record_witnesses)
    all_required_sizes_valid = all(item["all_valid"] for item in size_summary.values())
    synthetic_ok = all(
        item["exhaustive_branch_and_bound"]
        and item["validator_valid"]
        and item["validator_adjacent_pairs"] == 0
        and item["pairwise_oracle_adjacent_pairs"] == 0
        for item in synthetic.values()
    )
    random_test = next(entry for entry in cli_tests if entry["name"] == "reject_random_d4_50_vertices")
    random_rejected = bool(random_test["verdict"]["valid"] is False and random_test["verdict"]["adjacent_pairs"] > 0)
    all_ok = (
        all_cli_passed
        and all_records_accepted
        and all_required_sizes_valid
        and synthetic_ok
        and random_rejected
    )

    output: dict[str, Any] = {
        "agent": "p6-w17",
        "pod": "pod6_redteam",
        "tool": "witness_check.py",
        "arithmetic": "exact integer",
        "graph": "C7^{boxtimes d}, d=1..7, vertices in Z7^d",
        "adjacency_predicate": "u != v and for every coordinate j, (u_j - v_j) mod 7 in {0,1,6}",
        "base7_encoding": "big-endian: id = sum_j coord_j * 7**(d-1-j); matches existing repository witnesses",
        "adjacency_method": "enumerate 3**d-1 nonzero offsets in {0,1,6}^d and membership-lookup target IDs in a Boolean table of size 7**d",
        "search_scope": {
            "permitted_paths": ["external/", "search/", "docs/", "research/ (non-pod existing files)"],
            "excluded": ["runs/round1/pod1_*", "runs/round1/pod2_*", "runs/round1/pod3_*", "runs/round1/pod4_*", "runs/round1/pod5_*", "other pod6 worker directories"],
            "required_sizes": required_sizes,
        },
        "summary": {
            "all_ok": all_ok,
            "importable_api_loaded": True,
            "cli_tests_passed": cli_passed,
            "cli_tests_total": len(cli_tests),
            "all_cli_tests_passed": all_cli_passed,
            "record_files_checked": len(record_witnesses),
            "record_files_accepted": records_accepted,
            "record_files_rejected": len(record_witnesses) - records_accepted,
            "all_record_files_accepted": all_records_accepted,
            "required_sizes_all_valid": all_required_sizes_valid,
            "required_size_summary": size_summary,
            "synthetic_exact_d1_size": synthetic["1"]["exact_maximum_size"],
            "synthetic_exact_d2_size": synthetic["2"]["exact_maximum_size"],
            "synthetic_exact_ok": synthetic_ok,
            "random_d4_50_rejected": random_rejected,
            "random_d4_50_adjacent_pairs": random_test["verdict"]["adjacent_pairs"],
            "random_d4_50_pairwise_oracle_pairs": random_oracle_pairs,
            "corruption_rejections": {
                "duplicate": next(e for e in cli_tests if e["name"] == "reject_d2_duplicate_vertex")["passed"],
                "adjacent": next(e for e in cli_tests if e["name"] == "reject_d1_adjacent_pair")["passed"],
                "out_of_range": next(e for e in cli_tests if e["name"] == "reject_d1_out_of_range_base7")["passed"],
                "float": next(e for e in cli_tests if e["name"] == "reject_d1_float_vertex")["passed"],
                "size_mismatch": next(e for e in cli_tests if e["name"] == "reject_d1_claimed_size_mismatch")["passed"],
                "dimension_mismatch": next(e for e in cli_tests if e["name"] == "reject_dimension_mismatch")["passed"],
            },
        },
        "synthetic_exact_sets": synthetic,
        "cli_tests": cli_tests,
        "record_witnesses": record_witnesses,
        "notes": [
            "Every validation result is exact integer arithmetic; there are no floating-point tolerances.",
            "The external proof bundle contains k=2,3,4,5,7 witnesses but no k=6 witness; d=6 M=1109 was found and validated in two stage12 files.",
            "M=3670 record witnesses were found in stage5 (big-endian integer IDs), stage22 (coordinate tuples), and stage25 (canonical JSON); all three were validated.",
            "The offset scan is complete: every adjacent pair differs by one of the enumerated offsets and is encountered from both endpoints.",
            "No candidate evaluator was imported and no file outside the p6-w17 directory was modified.",
        ],
    }
    print(json.dumps(output, indent=2, sort_keys=True))
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
