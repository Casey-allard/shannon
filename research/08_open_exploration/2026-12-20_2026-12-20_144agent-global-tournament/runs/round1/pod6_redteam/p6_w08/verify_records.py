#!/usr/bin/env python3
"""Independent zero-shared-code verifier for the five staged C_7^{\\boxtimes d} record codes.

Verifies (read-only, without importing any repository modules):
  - d=4, M=108 : research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json
  - d=5, M=367 : research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json
  - d=6, M=1109: research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt
  - d=7, M=3670: research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt
  - d=7, M=3686: research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt

For each witness, asserts:
  1. Strict integer parsing (no bool/float/str coercion, no malformed lines).
  2. Exact vertex count M and exact dimension d on every vertex (and metadata cross-check).
  3. Every coordinate is strictly in {0, 1, 2, 3, 4, 5, 6}.
  4. Exact uniqueness (zero duplicate vertices).
  5. Exact zero-conflict independence in C_7^{\\boxtimes d} via TWO independent algorithms:
     - Method A: Exhaustive pairwise check over all C(M, 2) unordered pairs (NumPy exact int8).
     - Method B: Disjoint 2^d-cube packing bijection in Z_7^d (pure-Python bytearray, O(M * 2^d)).
     Plus Method C (pure-Python exhaustive pairwise check) cross-checking Method A on d=4 and d=5.

Also runs negative self-tests confirming the verifier catches wrap-around conflicts,
duplicates, out-of-range coordinates, wrong counts/dimensions, bad JSON types, and bad TXT lines.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

MODULUS = 7
INT_TOKEN_RE = re.compile(r"^[+-]?[0-9]+$")
# Exact Lovasz theta of C_7: 7*cos(pi/7)/(1 + cos(pi/7))
THETA_C7 = (7.0 * math.cos(math.pi / 7.0)) / (1.0 + math.cos(math.pi / 7.0))

STAGED_RECORDS: list[dict[str, Any]] = [
    {
        "label": "d4_M108",
        "d": 4,
        "expected_m": 108,
        "format": "json",
        "rel_path": "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json",
    },
    {
        "label": "d5_M367",
        "d": 5,
        "expected_m": 367,
        "format": "json",
        "rel_path": "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json",
    },
    {
        "label": "d6_M1109",
        "d": 6,
        "expected_m": 1109,
        "format": "txt",
        "rel_path": "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt",
    },
    {
        "label": "d7_M3670",
        "d": 7,
        "expected_m": 3670,
        "format": "txt",
        "rel_path": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt",
    },
    {
        "label": "d7_M3686",
        "d": 7,
        "expected_m": 3686,
        "format": "txt",
        "rel_path": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt",
    },
]


class WitnessValidationError(ValueError):
    """Raised when a witness fails any structural or independence assertion."""


def find_repo_root(start: Path) -> Path:
    for candidate in (start, *start.parents):
        if (candidate / "research" / "02_discovery_stages").is_dir():
            return candidate
    raise RuntimeError(f"Could not locate repository root above {start}")


def sha256_file(path: Path) -> tuple[str, int]:
    digest = hashlib.sha256()
    size = 0
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(65536)
            if not chunk:
                break
            digest.update(chunk)
            size += len(chunk)
    return digest.hexdigest(), size


def parse_json_witness(
    raw_text: str,
    expected_d: int,
    expected_m: int,
) -> tuple[list[tuple[int, ...]], dict[str, Any]]:
    data = json.loads(raw_text)
    if not isinstance(data, dict):
        raise WitnessValidationError("JSON root must be an object")
    if "vertices" not in data:
        raise WitnessValidationError("JSON object missing 'vertices' key")

    meta: dict[str, Any] = {}
    if "name" in data:
        meta["name"] = data["name"]
    if "d" in data:
        if type(data["d"]) is not int:
            raise WitnessValidationError(f"JSON metadata 'd' must be exact int, got {type(data['d']).__name__}")
        if data["d"] != expected_d:
            raise WitnessValidationError(f"JSON metadata 'd'={data['d']} != expected {expected_d}")
        meta["d"] = data["d"]
    if "size" in data:
        if type(data["size"]) is not int:
            raise WitnessValidationError(
                f"JSON metadata 'size' must be exact int, got {type(data['size']).__name__}"
            )
        if data["size"] != expected_m:
            raise WitnessValidationError(f"JSON metadata 'size'={data['size']} != expected {expected_m}")
        meta["size"] = data["size"]
    if "pure_function_graph" in data:
        if type(data["pure_function_graph"]) is not bool:
            raise WitnessValidationError("JSON metadata 'pure_function_graph' must be bool")
        meta["claimed_pure_function_graph"] = data["pure_function_graph"]

    raw_vertices = data["vertices"]
    if not isinstance(raw_vertices, list):
        raise WitnessValidationError("JSON 'vertices' must be a list")

    vertices: list[tuple[int, ...]] = []
    for idx, row in enumerate(raw_vertices):
        if not isinstance(row, list):
            raise WitnessValidationError(f"Vertex {idx} is not a list")
        coords: list[int] = []
        for k, val in enumerate(row):
            if type(val) is not int:
                raise WitnessValidationError(
                    f"Vertex {idx} coord {k} must be exact int, got {type(val).__name__} ({val!r})"
                )
            coords.append(val)
        vertices.append(tuple(coords))
    return vertices, meta


def parse_txt_witness(raw_text: str) -> tuple[list[tuple[int, ...]], dict[str, Any]]:
    vertices: list[tuple[int, ...]] = []
    blank_lines = 0
    for line_no, line in enumerate(raw_text.splitlines(), start=1):
        stripped = line.strip()
        if not stripped:
            blank_lines += 1
            continue
        tokens = stripped.split()
        coords: list[int] = []
        for k, tok in enumerate(tokens):
            if not INT_TOKEN_RE.match(tok):
                raise WitnessValidationError(
                    f"Line {line_no} token {k} is not a strict base-10 integer: {tok!r}"
                )
            coords.append(int(tok, 10))
        vertices.append(tuple(coords))
    return vertices, {"non_empty_lines": len(vertices), "blank_lines": blank_lines}


def validate_basic_structure(
    vertices: list[tuple[int, ...]],
    expected_d: int,
    expected_m: int,
) -> None:
    if len(vertices) != expected_m:
        raise WitnessValidationError(f"Vertex count {len(vertices)} != expected {expected_m}")

    for idx, v in enumerate(vertices):
        if len(v) != expected_d:
            raise WitnessValidationError(f"Vertex {idx} has dimension {len(v)} != expected {expected_d}: {v}")
        for k, c in enumerate(v):
            if type(c) is not int:
                raise WitnessValidationError(f"Vertex {idx} coord {k} is not exact int: {c!r}")
            if not (0 <= c < MODULUS):
                raise WitnessValidationError(
                    f"Vertex {idx} coord {k}={c} out of range 0..{MODULUS - 1}: {v}"
                )

    seen: set[tuple[int, ...]] = set()
    for idx, v in enumerate(vertices):
        if v in seen:
            raise WitnessValidationError(f"Duplicate vertex at index {idx}: {v}")
        seen.add(v)


def verify_pairwise_numpy(
    vertices: list[tuple[int, ...]],
    d: int,
    chunk_size: int = 128,
) -> dict[str, Any]:
    """Method A: Exhaustive pairwise check over all C(M, 2) unordered pairs using exact int8."""
    m = len(vertices)
    arr = np.asarray(vertices, dtype=np.int8)
    if arr.shape != (m, d):
        raise WitnessValidationError(f"Unexpected array shape {arr.shape}, expected {(m, d)}")

    total_pairs_checked = 0
    conflict_count = 0
    first_conflict: dict[str, Any] | None = None
    sep_hist = np.zeros(d + 1, dtype=np.int64)
    min_sep = d
    min_cyc_l1 = 3 * d
    min_cyc_linf = 3

    for i_start in range(0, m, chunk_size):
        i_end = min(i_start + chunk_size, m)
        a = arr[i_start:i_end]  # (c, d)
        b = arr[i_start + 1 :]  # (m - i_start - 1, d)
        if b.shape[0] == 0:
            continue

        # Exact difference in [-6, 6] fits comfortably in signed int8.
        diff = np.abs(a[:, None, :] - b[None, :, :])  # (c, r, d), values in 0..6
        cyc = np.minimum(diff, np.int8(MODULUS) - diff)  # values in 0..3

        # Mask strictly upper-triangular pairs: global_i < global_j.
        gi = np.arange(i_start, i_end)[:, None]
        gj = np.arange(i_start + 1, m)[None, :]
        upper = gi < gj

        sep_counts = (cyc >= 2).sum(axis=2, dtype=np.int8)
        cyc_l1 = cyc.sum(axis=2, dtype=np.int16)
        cyc_linf = cyc.max(axis=2)

        valid_sep = sep_counts[upper]
        n_pairs = int(valid_sep.size)
        total_pairs_checked += n_pairs

        if n_pairs > 0:
            binc = np.bincount(valid_sep.astype(np.int64), minlength=d + 1)
            sep_hist += binc
            chunk_min_sep = int(valid_sep.min())
            if chunk_min_sep < min_sep:
                min_sep = chunk_min_sep
            chunk_min_l1 = int(cyc_l1[upper].min())
            if chunk_min_l1 < min_cyc_l1:
                min_cyc_l1 = chunk_min_l1
            chunk_min_linf = int(cyc_linf[upper].min())
            if chunk_min_linf < min_cyc_linf:
                min_cyc_linf = chunk_min_linf

            conflicts_here = int(binc[0])
            conflict_count += conflicts_here
            if conflicts_here > 0 and first_conflict is None:
                loc_i, loc_j = np.argwhere(upper & (sep_counts == 0))[0]
                g_i = int(i_start + loc_i)
                g_j = int(i_start + 1 + loc_j)
                first_conflict = {
                    "i": g_i,
                    "j": g_j,
                    "u": list(vertices[g_i]),
                    "v": list(vertices[g_j]),
                }

    expected_pairs = m * (m - 1) // 2
    if total_pairs_checked != expected_pairs:
        raise AssertionError(f"Pair count mismatch: checked {total_pairs_checked} != expected {expected_pairs}")
    if int(sep_hist.sum()) != expected_pairs:
        raise AssertionError(f"Histogram sum mismatch: {int(sep_hist.sum())} != expected {expected_pairs}")

    return {
        "method": "exhaustive_pairwise_numpy_int8",
        "pairs_checked": total_pairs_checked,
        "expected_pairs": expected_pairs,
        "conflict_count": conflict_count,
        "first_conflict": first_conflict,
        "min_separating_coords": min_sep if expected_pairs > 0 else None,
        "min_cyclic_linf": min_cyc_linf if expected_pairs > 0 else None,
        "min_cyclic_l1": min_cyc_l1 if expected_pairs > 0 else None,
        "separating_coord_histogram": {str(k): int(sep_hist[k]) for k in range(d + 1)},
    }


def verify_pairwise_pure_python(vertices: list[tuple[int, ...]], d: int) -> dict[str, Any]:
    """Method C: Pure-Python exhaustive pairwise check (no NumPy) used as cross-check."""
    m = len(vertices)
    pairs_checked = 0
    conflict_count = 0
    sep_hist = [0] * (d + 1)
    min_sep = d
    min_cyc_l1 = 3 * d
    min_cyc_linf = 3

    for i in range(m):
        u = vertices[i]
        for j in range(i + 1, m):
            v = vertices[j]
            pairs_checked += 1
            sep = 0
            l1 = 0
            linf = 0
            for k in range(d):
                diff = u[k] - v[k]
                if diff < 0:
                    diff = -diff
                if diff > 3:
                    diff = 7 - diff
                if diff >= 2:
                    sep += 1
                l1 += diff
                if diff > linf:
                    linf = diff
            sep_hist[sep] += 1
            if sep == 0:
                conflict_count += 1
            if sep < min_sep:
                min_sep = sep
            if l1 < min_cyc_l1:
                min_cyc_l1 = l1
            if linf < min_cyc_linf:
                min_cyc_linf = linf

    expected_pairs = m * (m - 1) // 2
    if pairs_checked != expected_pairs:
        raise AssertionError(f"Pure-Python pair count mismatch: {pairs_checked} != {expected_pairs}")

    return {
        "method": "exhaustive_pairwise_pure_python",
        "pairs_checked": pairs_checked,
        "conflict_count": conflict_count,
        "min_separating_coords": min_sep if expected_pairs > 0 else None,
        "min_cyclic_linf": min_cyc_linf if expected_pairs > 0 else None,
        "min_cyclic_l1": min_cyc_l1 if expected_pairs > 0 else None,
        "separating_coord_histogram": {str(k): sep_hist[k] for k in range(d + 1)},
    }


def verify_cube_packing_pure_python(vertices: list[tuple[int, ...]], d: int) -> dict[str, Any]:
    """Method B: Disjoint 2^d-cube packing check in Z_7^d (pure Python).

    Equivalence: For u_k, v_k in Z_7,
        {u_k, u_k + 1} cap {v_k, v_k + 1} != empty  iff  (v_k - u_k) mod 7 in {0, 1, 6}
                                                    iff  d_7(u_k, v_k) <= 1.
    Thus distinct u, v in Z_7^d have disjoint cubes u + {0,1}^d iff they are non-adjacent
    in C_7^{\\boxtimes d}.
    """
    space_size = MODULUS**d
    cube_size = 1 << d
    occupied = bytearray(space_size)

    # Precompute base-7 weights [7^(d-1), ..., 7, 1].
    weights = [MODULUS ** (d - 1 - k) for k in range(d)]

    # Precompute base-7 integer offset deltas for each mask in 0..(2^d - 1) by recursive
    # coordinate expansion is even cleaner; we compute directly per vertex using carry-free
    # mod-7 coordinate increments so wrap-around is exact.
    bit_shifts = [[(mask >> k) & 1 for k in range(d)] for mask in range(cube_size)]

    cells_attempted = 0
    cells_unique = 0
    collisions = 0
    first_collision_cell: int | None = None

    for v in vertices:
        base_plus_one = [(c + 1) if c < 6 else 0 for c in v]
        base_terms = [v[k] * weights[k] for k in range(d)]
        next_terms = [base_plus_one[k] * weights[k] for k in range(d)]
        for bits in bit_shifts:
            idx = 0
            for k in range(d):
                idx += next_terms[k] if bits[k] else base_terms[k]
            cells_attempted += 1
            if occupied[idx]:
                collisions += 1
                if first_collision_cell is None:
                    first_collision_cell = idx
            else:
                occupied[idx] = 1
                cells_unique += 1

    hole_count = space_size - cells_unique
    return {
        "method": "disjoint_2d_cube_packing_pure_python",
        "space_size_7_pow_d": space_size,
        "cube_size_2_pow_d": cube_size,
        "cells_attempted": cells_attempted,
        "cells_unique": cells_unique,
        "cube_collision_count": collisions,
        "first_collision_cell": first_collision_cell,
        "hole_count": hole_count,
        "coverage_fraction": cells_unique / space_size,
    }


def compute_structural_stats(vertices: list[tuple[int, ...]], d: int) -> dict[str, Any]:
    m = len(vertices)
    func_axes: dict[str, bool] = {}
    slice_counts_by_axis: dict[str, list[int]] = {}
    empty_slices_by_axis: dict[str, int] = {}

    for k in range(d):
        seen_proj: set[tuple[int, ...]] = set()
        injective = True
        counts = [0] * MODULUS
        for v in vertices:
            counts[v[k]] += 1
            if injective:
                proj = v[:k] + v[k + 1 :]
                if proj in seen_proj:
                    injective = False
                else:
                    seen_proj.add(proj)
        func_axes[str(k)] = injective
        slice_counts_by_axis[str(k)] = counts
        empty_slices_by_axis[str(k)] = sum(1 for c in counts if c == 0)

    theta_pow_d = THETA_C7**d
    return {
        "rate_m_pow_inv_d": m ** (1.0 / d),
        "theta_c7_pow_d": theta_pow_d,
        "floor_theta_c7_pow_d": math.floor(theta_pow_d),
        "m_le_floor_theta_pow_d": m <= math.floor(theta_pow_d),
        "ratio_to_theta_pow_d": m / theta_pow_d,
        "is_function_graph_by_axis": func_axes,
        "last_coord_is_function_of_rest": func_axes[str(d - 1)],
        "slice_counts_by_axis": slice_counts_by_axis,
        "empty_slices_by_axis": empty_slices_by_axis,
    }


def run_self_tests(d4_vertices: list[tuple[int, ...]]) -> dict[str, Any]:
    results: list[dict[str, Any]] = []

    def record(name: str, passed: bool, detail: str) -> None:
        if not passed:
            raise AssertionError(f"Self-test failed: {name} ({detail})")
        results.append({"name": name, "passed": passed, "detail": detail})

    # 1. Valid tiny set passes both Method A and Method B.
    good = [(0, 0), (2, 0), (4, 0)]
    validate_basic_structure(good, 2, 3)
    ra = verify_pairwise_numpy(good, 2)
    rb = verify_cube_packing_pure_python(good, 2)
    rc = verify_pairwise_pure_python(good, 2)
    record(
        "valid_tiny_d2",
        ra["conflict_count"] == 0 and rb["cube_collision_count"] == 0 and ra["separating_coord_histogram"] == rc["separating_coord_histogram"],
        f"conflicts={ra['conflict_count']}, collisions={rb['cube_collision_count']}",
    )

    # 2. Wrap-around diagonal adjacency {(0,0), (6,1)} caught by both A, B, C.
    bad_wrap = [(0, 0), (6, 1)]
    ra_b = verify_pairwise_numpy(bad_wrap, 2)
    rb_b = verify_cube_packing_pure_python(bad_wrap, 2)
    rc_b = verify_pairwise_pure_python(bad_wrap, 2)
    record(
        "catch_wraparound_conflict",
        ra_b["conflict_count"] == 1 and rb_b["cube_collision_count"] == 1 and rc_b["conflict_count"] == 1,
        f"A={ra_b['conflict_count']}, B={rb_b['cube_collision_count']}, C={rc_b['conflict_count']}",
    )

    # 3. Duplicate rejected.
    try:
        validate_basic_structure([(0, 0), (0, 0)], 2, 2)
        record("catch_duplicate", False, "did not raise")
    except WitnessValidationError as exc:
        record("catch_duplicate", True, str(exc))

    # 4. Out-of-range coordinates (7 and -1) rejected.
    for bad_coord in (7, -1):
        try:
            validate_basic_structure([(0, bad_coord)], 2, 1)
            record(f"catch_range_{bad_coord}", False, "did not raise")
        except WitnessValidationError as exc:
            record(f"catch_range_{bad_coord}", True, str(exc))

    # 5. Wrong count and wrong dimension rejected.
    try:
        validate_basic_structure([(0, 0)], 2, 2)
        record("catch_wrong_count", False, "did not raise")
    except WitnessValidationError as exc:
        record("catch_wrong_count", True, str(exc))
    try:
        validate_basic_structure([(0, 0, 0)], 2, 1)
        record("catch_wrong_dim", False, "did not raise")
    except WitnessValidationError as exc:
        record("catch_wrong_dim", True, str(exc))

    # 6. Exact JSON type enforcement (reject bool and float).
    for payload in ('{"vertices": [[0, true]]}', '{"vertices": [[0, 1.0]]}'):
        try:
            parse_json_witness(payload, 2, 1)
            record("catch_json_bad_type", False, f"accepted {payload}")
        except WitnessValidationError as exc:
            record("catch_json_bad_type", True, str(exc))

    # 7. Malformed TXT line rejected.
    try:
        parse_txt_witness("0 1 abc\n")
        record("catch_txt_bad_token", False, "accepted bad token")
    except WitnessValidationError as exc:
        record("catch_txt_bad_token", True, str(exc))

    # 8. Real d=4 perturbation: replace last vertex with vertex[0] + (1,1,1,1) mod 7.
    perturbed = list(d4_vertices)
    perturbed[-1] = tuple((c + 1) % MODULUS for c in d4_vertices[0])
    validate_basic_structure(perturbed, 4, len(d4_vertices))
    pa = verify_pairwise_numpy(perturbed, 4)
    pb = verify_cube_packing_pure_python(perturbed, 4)
    record(
        "catch_perturbed_d4_conflict",
        pa["conflict_count"] >= 1 and pb["cube_collision_count"] >= 1,
        f"A_conflicts={pa['conflict_count']}, B_collisions={pb['cube_collision_count']}",
    )

    return {"all_passed": True, "count": len(results), "checks": results}


def verify_all(repo_root: Path) -> dict[str, Any]:
    t0 = time.perf_counter()
    records_out: list[dict[str, Any]] = []
    d4_vertices_for_selftest: list[tuple[int, ...]] | None = None
    all_passed = True

    for spec in STAGED_RECORDS:
        rt0 = time.perf_counter()
        full_path = repo_root / spec["rel_path"]
        if not full_path.is_file():
            raise FileNotFoundError(f"Missing staged witness file: {full_path}")

        sha256, byte_size = sha256_file(full_path)
        raw_text = full_path.read_text(encoding="utf-8")

        if spec["format"] == "json":
            vertices, parse_meta = parse_json_witness(raw_text, spec["d"], spec["expected_m"])
        elif spec["format"] == "txt":
            vertices, parse_meta = parse_txt_witness(raw_text)
        else:
            raise ValueError(f"Unknown format: {spec['format']}")

        validate_basic_structure(vertices, spec["d"], spec["expected_m"])
        if spec["label"] == "d4_M108":
            d4_vertices_for_selftest = vertices

        method_a = verify_pairwise_numpy(vertices, spec["d"])
        method_b = verify_cube_packing_pure_python(vertices, spec["d"])

        # Independent pure-Python exhaustive pairwise cross-check on d=4 and d=5.
        method_c: dict[str, Any] | None = None
        if spec["d"] in (4, 5):
            method_c = verify_pairwise_pure_python(vertices, spec["d"])
            assert method_c["conflict_count"] == method_a["conflict_count"]
            assert method_c["separating_coord_histogram"] == method_a["separating_coord_histogram"]
            assert method_c["min_separating_coords"] == method_a["min_separating_coords"]
            assert method_c["min_cyclic_linf"] == method_a["min_cyclic_linf"]
            assert method_c["min_cyclic_l1"] == method_a["min_cyclic_l1"]

        stats = compute_structural_stats(vertices, spec["d"])
        zero_conflict = (
            method_a["conflict_count"] == 0
            and method_b["cube_collision_count"] == 0
            and method_b["cells_unique"] == spec["expected_m"] * (1 << spec["d"])
            and (method_c is None or method_c["conflict_count"] == 0)
        )
        if not zero_conflict:
            all_passed = False

        elapsed = time.perf_counter() - rt0
        entry: dict[str, Any] = {
            "label": spec["label"],
            "path": spec["rel_path"],
            "format": spec["format"],
            "sha256": sha256,
            "byte_size": byte_size,
            "d": spec["d"],
            "expected_m": spec["expected_m"],
            "verified_m": len(vertices),
            "unique_count": len(set(vertices)),
            "coords_in_0_to_6": True,
            "parse_metadata": parse_meta,
            "zero_conflict_verified": zero_conflict,
            "method_a_pairwise": method_a,
            "method_b_cube_packing": method_b,
            "method_c_pure_python_pairwise": method_c,
            "structural_stats": stats,
            "elapsed_seconds": round(elapsed, 6),
        }
        records_out.append(entry)

    assert d4_vertices_for_selftest is not None
    self_tests = run_self_tests(d4_vertices_for_selftest)
    total_elapsed = time.perf_counter() - t0

    return {
        "verifier": "verify_records.py",
        "role": "p6_w08",
        "zero_shared_code": True,
        "python_version": sys.version.split()[0],
        "numpy_version": np.__version__,
        "theta_c7_reference": THETA_C7,
        "all_records_verified": all_passed,
        "record_count": len(records_out),
        "self_tests": self_tests,
        "records": records_out,
        "total_elapsed_seconds": round(total_elapsed, 6),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Independent verifier for the 5 staged C_7^{\\boxtimes d} records.")
    parser.add_argument(
        "--json-out",
        type=Path,
        default=None,
        help="Optional path to write full JSON verification receipt.",
    )
    args = parser.parse_args()

    repo_root = find_repo_root(Path(__file__).resolve().parent)
    receipt = verify_all(repo_root)

    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")

    for rec in receipt["records"]:
        a = rec["method_a_pairwise"]
        b = rec["method_b_cube_packing"]
        st = rec["structural_stats"]
        status = "PASS" if rec["zero_conflict_verified"] else "FAIL"
        print(
            f"[{status}] {rec['label']:8s} d={rec['d']} M={rec['verified_m']:4d} "
            f"pairs={a['pairs_checked']:7d} conflicts_A={a['conflict_count']} "
            f"collisions_B={b['cube_collision_count']} "
            f"min_sep={a['min_separating_coords']} min_L1={a['min_cyclic_l1']} "
            f"holes={b['hole_count']:6d} rate={st['rate_m_pow_inv_d']:.10f} "
            f"func_last={st['last_coord_is_function_of_rest']} "
            f"t={rec['elapsed_seconds']:.3f}s"
        )
    print(
        f"[SELF-TEST] {receipt['self_tests']['count']}/{receipt['self_tests']['count']} passed "
        f"(total={receipt['total_elapsed_seconds']:.3f}s)"
    )
    return 0 if (receipt["all_records_verified"] and receipt["self_tests"]["all_passed"]) else 1


if __name__ == "__main__":
    raise SystemExit(main())
