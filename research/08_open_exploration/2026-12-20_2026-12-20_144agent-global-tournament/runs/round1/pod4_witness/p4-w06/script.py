#!/usr/bin/env python3
"""Independent exact verification of the d=7 and d=8 headline records.

This worker (p4-w06) deliberately does NOT use the lead's coordinate-bitmask
algorithm.  Independence in C_7^{⊠d} is checked here by two other exact methods:

  1. Exact open-neighborhood enumeration/hashing: for every u in I, enumerate
     all 3^d - 1 nonzero offsets in {-1,0,1}^d, reduce u+offset mod 7, and query
     a dense base-7 membership table of I.  Every hit is an ordered conflicting
     pair; zero hits is equivalent to independence.
  2. NumPy chunked pairwise differences: for every unordered pair {u,v}, test
     |u_j-v_j| in {0,1,6} (equivalently cyclic distance <= 1 mod 7) in every
     coordinate.  This directly counts all conflicting pairs.

It also independently verifies the 70-vertex C_5 ⊠ C_7^3 catalyst, parses the
six baseR5 Trie7 5 sets directly from ShannonC7/TandonDataLower.lean, checks the
742-vertex zero-split embedding in C_5 ⊠ C_7^5, and verifies exact set equality
between the tau(h)=2h mod 5 lift and the staged 12,143 d=8 tuples.

All combinatorial computations are exact integer/bool operations.  The only
floating-point value is the printed finite record rate M^(1/d).
"""

from __future__ import annotations

import hashlib
import itertools
import json
import re
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[6]
STAGED_DIR = HERE.parent / "data"

D8_NAME = "d8_stage21_12143.txt"
D7_NAME = "seed_d7_3686.txt"
D8_PATH = HERE / D8_NAME
D7_PATH = HERE / D7_NAME
CATALYST_PATH = (
    ROOT
    / "research/02_discovery_stages/stage21/cycle1"
    / "witness_wa_c1_c5_c7_d3_pow8_12143.json"
)
LEAN_PATH = ROOT / "ShannonC7/TandonDataLower.lean"

EXPECTED_H_COUNTS = [28, 5, 10, 22, 5]
EXPECTED_BASE_FIBER_SIZES = [359, 8, 341, 26, 8]
EXPECTED_D8_M = 12143


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def parse_coordinate_file(path: Path, dimension: int) -> tuple[dict, list[tuple[int, ...]]]:
    """Parse one coordinate per line, ignoring blank and # comment lines."""
    raw = path.read_bytes()
    text = raw.decode("utf-8")
    rows: list[tuple[int, ...]] = []
    comments = 0
    blank = 0
    malformed = 0
    for line in text.splitlines():
        s = line.strip()
        if not s:
            blank += 1
            continue
        if s.startswith("#"):
            comments += 1
            continue
        try:
            row = tuple(int(tok, 10) for tok in s.split())
        except ValueError:
            malformed += 1
            continue
        rows.append(row)

    unique_rows = set(rows)
    wrong_dimension_rows = sum(1 for row in rows if len(row) != dimension)
    out_of_range_coord_count = sum(
        1 for row in rows for x in row if x < 0 or x > 6
    )
    rows_out_of_range = sum(
        1 for row in rows if any(x < 0 or x > 6 for x in row)
    )
    info = {
        "path": str(path.relative_to(HERE)),
        "sha256": sha256_bytes(raw),
        "bytes": len(raw),
        "expected_dimension": dimension,
        "comment_lines": comments,
        "blank_lines": blank,
        "malformed_lines": malformed,
        "parsed_rows": len(rows),
        "unique_rows": len(unique_rows),
        "duplicate_rows": len(rows) - len(unique_rows),
        "coordinate_count": sum(len(row) for row in rows),
        "out_of_range_coordinates": out_of_range_coord_count,
        "rows_out_of_range": rows_out_of_range,
        "wrong_dimension_rows": wrong_dimension_rows,
    }
    return info, rows


def exact_neighborhood_hash(
    vertices: list[tuple[int, ...]], dimension: int, chunk_size: int = 256
) -> dict:
    """Exact 3^d open-neighborhood enumeration against a base-7 table."""
    v = np.asarray(vertices, dtype=np.int16)
    m_vertices = int(v.shape[0])
    weights = (7 ** np.arange(dimension, dtype=np.int64)).astype(np.int64)
    table_size = 7**dimension
    codes = v.astype(np.int64) @ weights
    present = np.zeros(table_size, dtype=np.bool_)
    present[codes] = True

    offsets_all = np.asarray(
        list(itertools.product((-1, 0, 1), repeat=dimension)), dtype=np.int16
    )
    offsets = offsets_all[~np.all(offsets_all == 0, axis=1)]
    offsets_per_vertex = int(offsets.shape[0])
    directed_hits = 0

    for start in range(0, m_vertices, chunk_size):
        stop = min(start + chunk_size, m_vertices)
        block = v[start:stop]
        targets = (block[:, None, :] + offsets[None, :, :]) % 7
        target_codes = targets.astype(np.int64) @ weights
        directed_hits += int(np.count_nonzero(present[target_codes]))

    if directed_hits % 2 != 0:
        raise RuntimeError("directed conflict hits must be even by symmetry")
    conflict_pairs = directed_hits // 2
    return {
        "method": (
            "enumerate all 3^d-1 nonzero offsets in {-1,0,1}^d; "
            "reduce u+offset mod 7; query dense base-7 membership table"
        ),
        "lookup_table_entries": table_size,
        "neighborhoods_checked": m_vertices,
        "offsets_per_neighborhood": offsets_per_vertex,
        "membership_probes": m_vertices * offsets_per_vertex,
        "directed_conflict_hits": directed_hits,
        "conflict_pairs": conflict_pairs,
        "passed": conflict_pairs == 0,
    }


def exact_chunked_pairwise(
    vertices: list[tuple[int, ...]], dimension: int, chunk_size: int = 256
) -> dict:
    """NumPy chunked pairwise-difference exact conflict count."""
    v = np.asarray(vertices, dtype=np.int16)
    m_vertices = int(v.shape[0])
    ordered_nonself_conflicts = 0

    for start in range(0, m_vertices, chunk_size):
        stop = min(start + chunk_size, m_vertices)
        block = v[start:stop]
        all_close = np.ones((stop - start, m_vertices), dtype=np.bool_)
        for j in range(dimension):
            # For entries in 0..6, cyclic distance <= 1 mod 7 is equivalent to
            # |a-b| in {0,1,6}.
            diff = np.abs(block[:, j, None] - v[None, :, j])
            all_close &= (diff <= 1) | (diff >= 6)
        # Includes the diagonal (u,u), which is always all-close; remove it.
        including_self = int(np.count_nonzero(all_close))
        ordered_nonself_conflicts += including_self - (stop - start)

    if ordered_nonself_conflicts % 2 != 0:
        raise RuntimeError("ordered nonself conflicts must be even by symmetry")
    conflict_pairs = ordered_nonself_conflicts // 2
    pairs_checked = m_vertices * (m_vertices - 1) // 2
    return {
        "method": (
            "chunked NumPy pairwise differences; close iff every coordinate "
            "has |u_j-v_j| in {0,1,6} (cyclic distance <=1 mod 7)"
        ),
        "chunk_size": chunk_size,
        "unordered_pairs_checked": pairs_checked,
        "ordered_directed_pairs_checked": m_vertices * (m_vertices - 1),
        "matrix_entries_including_self": m_vertices * m_vertices,
        "directed_conflict_hits": ordered_nonself_conflicts,
        "conflict_pairs": conflict_pairs,
        "passed": conflict_pairs == 0,
    }


def exact_strong_product_conflicts(
    vertices: list[tuple[int, ...]], moduli: tuple[int, ...]
) -> dict:
    """Direct exact conflict count in a strong product of cycles C_moduli."""
    n = len(vertices)
    conflicts = 0
    pairs_checked = 0
    first_witness: list[int] | None = None
    for i in range(n):
        u = vertices[i]
        for j in range(i + 1, n):
            pairs_checked += 1
            w = vertices[j]
            close = True
            for a, b, modulus in zip(u, w, moduli):
                d = (a - b) % modulus
                if d != 0 and d != 1 and d != modulus - 1:
                    close = False
                    break
            if close:
                conflicts += 1
                if first_witness is None:
                    first_witness = [i, j]
    return {
        "moduli": list(moduli),
        "vertices": n,
        "pairs_checked": pairs_checked,
        "conflict_count": conflicts,
        "first_conflict_witness_indices": first_witness,
        "passed": conflicts == 0,
    }


TRIE_TOKEN_RE = re.compile(r"\.node|\.leaf|\.empty|\(|\)")


def parse_trie7_lean(text: str, name: str) -> list[tuple[int, ...]]:
    """Parse a `def <name> : Trie7 5 := ...` term into its 5-tuples."""
    match = re.search(
        rf"(?m)^def\s+{re.escape(name)}\s*:\s*Trie7\s+5\s*:=\s*", text
    )
    if match is None:
        raise ValueError(f"Could not locate Lean definition {name}")
    tokens = TRIE_TOKEN_RE.findall(text[match.end() :])
    idx = 0

    def parse_node(depth: int) -> list[tuple[int, ...]]:
        nonlocal idx
        if idx >= len(tokens):
            raise ValueError(f"Truncated trie while parsing {name}")
        tok = tokens[idx]
        idx += 1
        if tok == "(":
            value = parse_node(depth)
            if idx >= len(tokens) or tokens[idx] != ")":
                raise ValueError(f"Missing ')' in trie {name}")
            idx += 1
            return value
        if tok == ".empty":
            return []
        if tok == ".leaf":
            if depth != 0:
                raise ValueError(f".leaf at depth {depth} in {name}")
            return [()]
        if tok == ".node":
            if depth <= 0:
                raise ValueError(f".node at depth {depth} in {name}")
            children = [parse_node(depth - 1) for _ in range(7)]
            out: list[tuple[int, ...]] = []
            for digit, child in enumerate(children):
                for tail in child:
                    out.append((digit,) + tail)
            return out
        raise ValueError(f"Unexpected token {tok!r} in trie {name}")

    values = parse_node(5)
    return values


def verify_structure_12143(
    staged_d8_rows: list[tuple[int, ...]],
) -> tuple[dict, dict]:
    """Independently verify catalyst, Lean baseR5, embedding, and lift equality."""
    # ------------------------------------------------------------------
    # 1. Parse and verify the 70-vertex C_5 ⊠ C_7^3 catalyst.
    # ------------------------------------------------------------------
    cat_raw = CATALYST_PATH.read_bytes()
    cat_doc = json.loads(cat_raw.decode("utf-8"))
    raw_vertices = cat_doc["vertices"]
    catalyst: list[tuple[int, ...]] = []
    malformed_catalyst_entries = 0
    for entry in raw_vertices:
        try:
            h = int(entry[0])
            vec = tuple(int(x) for x in entry[1])
        except (TypeError, ValueError, IndexError):
            malformed_catalyst_entries += 1
            continue
        if len(vec) != 3:
            malformed_catalyst_entries += 1
            continue
        catalyst.append((h,) + vec)

    h_counts = [sum(1 for vertex in catalyst if vertex[0] == h) for h in range(5)]
    cat_out_of_range = sum(
        1
        for vertex in catalyst
        for j, x in enumerate(vertex)
        if (j == 0 and not 0 <= x <= 4) or (j > 0 and not 0 <= x <= 6)
    )
    catalyst_unique = len(set(catalyst))
    catalyst_independence = exact_strong_product_conflicts(catalyst, (5, 7, 7, 7))
    catalyst_info = {
        "path": str(CATALYST_PATH.relative_to(ROOT)),
        "sha256": sha256_bytes(cat_raw),
        "bytes": len(cat_raw),
        "record_id": cat_doc.get("record_id"),
        "target_graph": cat_doc.get("target_graph"),
        "catalyst_graph": cat_doc.get("catalyst_graph"),
        "json_size_metadata": cat_doc.get("size"),
        "parsed_vertices": len(catalyst),
        "unique_vertices": catalyst_unique,
        "duplicate_vertices": len(catalyst) - catalyst_unique,
        "malformed_entries": malformed_catalyst_entries,
        "out_of_range_coordinates": cat_out_of_range,
        "h_counts_actual": h_counts,
        "h_counts_metadata": cat_doc.get("h_counts"),
        "h_counts_match": h_counts == list(cat_doc.get("h_counts", [])),
        "matches_expected_h_counts": h_counts == EXPECTED_H_COUNTS,
        "json_tau_metadata": cat_doc.get("baseR5_lift_tau"),
        "json_lift_size_metadata": cat_doc.get("baseR5_lift_size"),
        "independence_in_C5_strong_C7_pow3": catalyst_independence,
        "passed": (
            len(catalyst) == 70
            and catalyst_unique == 70
            and malformed_catalyst_entries == 0
            and cat_out_of_range == 0
            and h_counts == EXPECTED_H_COUNTS
            and catalyst_independence["passed"]
        ),
    }

    # ------------------------------------------------------------------
    # 2. Parse baseR5 directly from ShannonC7/TandonDataLower.lean.
    # ------------------------------------------------------------------
    lean_raw = LEAN_PATH.read_bytes()
    lean_text = lean_raw.decode("utf-8")
    component_names = ["tB5", "tPH5", "tXV5", "tX05", "tXH5", "tPV5"]
    components: dict[str, list[tuple[int, ...]]] = {}
    component_sizes: dict[str, int] = {}
    component_unique_sizes: dict[str, int] = {}
    component_validation: dict[str, bool] = {}
    for name in component_names:
        vals = parse_trie7_lean(lean_text, name)
        components[name] = vals
        component_sizes[name] = len(vals)
        component_unique_sizes[name] = len(set(vals))
        component_validation[name] = (
            len(vals) == len(set(vals))
            and all(len(v) == 5 for v in vals)
            and all(0 <= x <= 6 for v in vals for x in v)
        )

    t_xv = set(components["tXV5"])
    t_x0 = set(components["tX05"])
    x_intersection = len(t_xv & t_x0)
    base_fibers: list[list[tuple[int, ...]]] = [
        sorted(components["tB5"]),
        sorted(components["tPH5"]),
        sorted(t_xv | t_x0),
        sorted(components["tXH5"]),
        sorted(components["tPV5"]),
    ]
    base_fiber_sizes = [len(fiber) for fiber in base_fibers]

    # Extra structural check: the 742-vertex zero-split embedding is independent
    # in C_5 ⊠ C_7^5.
    base_embedding_points: list[tuple[int, ...]] = []
    for h in range(5):
        for v in base_fibers[h]:
            base_embedding_points.append((h,) + v)
    base_embedding_independence = exact_strong_product_conflicts(
        base_embedding_points, (5, 7, 7, 7, 7, 7)
    )
    lean_info = {
        "path": str(LEAN_PATH.relative_to(ROOT)),
        "sha256": sha256_bytes(lean_raw),
        "bytes": len(lean_raw),
        "parsed_component_sizes": component_sizes,
        "parsed_component_unique_sizes": component_unique_sizes,
        "component_unique_and_in_range": component_validation,
        "tXV5_tX05_intersection": x_intersection,
        "base_fiber_order": [
            "tB5",
            "tPH5",
            "tXV5 union tX05",
            "tXH5",
            "tPV5",
        ],
        "base_fiber_sizes": base_fiber_sizes,
        "expected_base_fiber_sizes": EXPECTED_BASE_FIBER_SIZES,
        "base_fiber_sizes_match_expected": (
            base_fiber_sizes == EXPECTED_BASE_FIBER_SIZES
        ),
        "zero_split_C5_embedding": {
            "vertices": len(base_embedding_points),
            **base_embedding_independence,
        },
        "passed": (
            base_fiber_sizes == EXPECTED_BASE_FIBER_SIZES
            and all(component_validation.values())
            and x_intersection == 0
            and base_embedding_independence["passed"]
        ),
    }

    # ------------------------------------------------------------------
    # 3. Lift via tau(h)=2h mod 5 and compare exact sets with staged 12143.
    # ------------------------------------------------------------------
    tau_values = [(2 * h) % 5 for h in range(5)]
    contributions_by_h = [
        h_counts[h] * base_fiber_sizes[tau_values[h]] for h in range(5)
    ]
    expected_rows: list[tuple[int, ...]] = []
    for vertex in catalyst:
        h = vertex[0]
        catalyst_triple = vertex[1:]
        base_index = tau_values[h]
        for base_vec in base_fibers[base_index]:
            expected_rows.append(catalyst_triple + base_vec)

    expected_set = set(expected_rows)
    staged_set = set(staged_d8_rows)
    expected_only = expected_set - staged_set
    staged_only = staged_set - expected_set
    lift_info = {
        "tau_formula": "tau(h) = (2*h) mod 5",
        "tau_values_h0_to_h4": tau_values,
        "h_counts": h_counts,
        "baseR5_fiber_sizes": base_fiber_sizes,
        "contributions_by_h": contributions_by_h,
        "formula_total": sum(contributions_by_h),
        "expected_rows": len(expected_rows),
        "expected_unique_rows": len(expected_set),
        "expected_duplicate_rows": len(expected_rows) - len(expected_set),
        "staged_rows": len(staged_d8_rows),
        "staged_unique_rows": len(staged_set),
        "expected_only_count": len(expected_only),
        "staged_only_count": len(staged_only),
        "symmetric_difference_count": len(expected_only) + len(staged_only),
        "set_equality": expected_set == staged_set,
        "ordered_equality": expected_rows == staged_d8_rows,
        "passed": (
            len(expected_rows) == EXPECTED_D8_M
            and len(expected_set) == EXPECTED_D8_M
            and expected_set == staged_set
        ),
    }

    structure = {
        "catalyst": catalyst_info,
        "lean_baseR5": lean_info,
        "tau_lift": lift_info,
        "passed": (
            catalyst_info["passed"]
            and lean_info["passed"]
            and lift_info["passed"]
        ),
    }
    return structure, {
        "catalyst": catalyst,
        "base_fibers": base_fibers,
        "tau_values": tau_values,
        "contributions_by_h": contributions_by_h,
    }


def verify_record(path: Path, dimension: int) -> tuple[dict, list[tuple[int, ...]]]:
    info, rows = parse_coordinate_file(path, dimension)
    input_sound = (
        info["malformed_lines"] == 0
        and info["wrong_dimension_rows"] == 0
        and info["out_of_range_coordinates"] == 0
        and info["duplicate_rows"] == 0
    )
    unique_rows = list(dict.fromkeys(rows))

    neighborhood = exact_neighborhood_hash(unique_rows, dimension)
    pairwise = exact_chunked_pairwise(unique_rows, dimension)
    methods_agree = (
        neighborhood["conflict_pairs"] == pairwise["conflict_pairs"]
        and neighborhood["directed_conflict_hits"]
        == pairwise["directed_conflict_hits"]
    )

    m = len(unique_rows)
    record = {
        "filename": path.name,
        "input_path": str(path.relative_to(HERE)),
        "input_sha256": info["sha256"],
        "dimension": dimension,
        "parsed_rows": info["parsed_rows"],
        "unique_rows": info["unique_rows"],
        "duplicate_rows": info["duplicate_rows"],
        "out_of_range_coordinates": info["out_of_range_coordinates"],
        "rows_out_of_range": info["rows_out_of_range"],
        "wrong_dimension_rows": info["wrong_dimension_rows"],
        "malformed_lines": info["malformed_lines"],
        "coordinate_count": info["coordinate_count"],
        "input_sound": input_sound,
        "M": m,
        "rate_M_pow_1_over_d": float(m ** (1.0 / dimension)),
        "conflict_count": pairwise["conflict_pairs"],
        "neighborhood_hash": neighborhood,
        "chunked_pairwise": pairwise,
        "methods_agree": methods_agree,
        "passed": (
            input_sound
            and neighborhood["passed"]
            and pairwise["passed"]
            and methods_agree
        ),
    }
    return record, rows


def main() -> None:
    d8_record, d8_rows = verify_record(D8_PATH, 8)
    d7_record, _ = verify_record(D7_PATH, 7)

    # Copy/provenance check against the lead's staged read-only inputs.
    staged_d8 = STAGED_DIR / D8_NAME
    staged_d7 = STAGED_DIR / D7_NAME
    d8_record["staged_source_path"] = str(staged_d8.relative_to(ROOT))
    d8_record["staged_source_sha256"] = sha256_file(staged_d8)
    d8_record["copy_matches_staged_source"] = (
        d8_record["input_sha256"] == d8_record["staged_source_sha256"]
    )
    d7_record["staged_source_path"] = str(staged_d7.relative_to(ROOT))
    d7_record["staged_source_sha256"] = sha256_file(staged_d7)
    d7_record["copy_matches_staged_source"] = (
        d7_record["input_sha256"] == d7_record["staged_source_sha256"]
    )
    d8_record["passed"] = d8_record["passed"] and d8_record["copy_matches_staged_source"]
    d7_record["passed"] = d7_record["passed"] and d7_record["copy_matches_staged_source"]

    # Positive control: two d=8 tuples differing only by +1 mod 7 in the last
    # coordinate are adjacent in C_7^{⊠8}; both verifiers must report one pair.
    u = d8_rows[0]
    v = u[:-1] + ((u[-1] + 1) % 7,)
    control_neighborhood = exact_neighborhood_hash([u, v], 8)
    control_pairwise = exact_chunked_pairwise([u, v], 8)
    positive_control = {
        "description": (
            "two d=8 tuples differing only by +1 mod 7 in the last coordinate"
        ),
        "neighborhood_conflict_pairs": control_neighborhood["conflict_pairs"],
        "pairwise_conflict_pairs": control_pairwise["conflict_pairs"],
        "passed": (
            control_neighborhood["conflict_pairs"] == 1
            and control_pairwise["conflict_pairs"] == 1
        ),
    }

    structure, _ = verify_structure_12143(d8_rows)

    # Link lift quantities to the catalyst/Lean verification and record the
    # structural equality explicitly against the staged set.
    structure["tau_lift"]["staged_set_equals_expected_set"] = structure["tau_lift"][
        "set_equality"
    ]
    structure["tau_lift"]["staged_file_sha256"] = d8_record["input_sha256"]

    all_passed = (
        d8_record["passed"]
        and d7_record["passed"]
        and positive_control["passed"]
        and structure["passed"]
    )

    output = {
        "agent": "p4-w06",
        "pod": "pod4_witness",
        "task": "second independent exact verifier for d=8 M=12143 and d=7 M=3686",
        "status": "computer-assisted (exact arithmetic)",
        "method_independence": {
            "lead_method_not_used": "coordinate bitmasks over Python big integers",
            "methods_used_here": [
                "exact 3^d open-neighborhood enumeration with dense base-7 membership table",
                "exact NumPy chunked pairwise cyclic-difference counting",
            ],
        },
        "records": {
            "d8_stage21_12143": d8_record,
            "d7_seed_3686": d7_record,
        },
        "positive_control": positive_control,
        "structure_12143": structure,
        "summary": {
            "d8_M": d8_record["M"],
            "d8_rate_M_pow_1_over_d": d8_record["rate_M_pow_1_over_d"],
            "d8_conflicts": d8_record["conflict_count"],
            "d7_M": d7_record["M"],
            "d7_rate_M_pow_1_over_d": d7_record["rate_M_pow_1_over_d"],
            "d7_conflicts": d7_record["conflict_count"],
            "catalyst_vertices": structure["catalyst"]["parsed_vertices"],
            "catalyst_conflicts": structure["catalyst"][
                "independence_in_C5_strong_C7_pow3"
            ]["conflict_count"],
            "catalyst_h_counts": structure["catalyst"]["h_counts_actual"],
            "baseR5_fiber_sizes": structure["lean_baseR5"]["base_fiber_sizes"],
            "lift_formula_total": structure["tau_lift"]["formula_total"],
            "lift_set_equality": structure["tau_lift"]["set_equality"],
            "lift_ordered_equality": structure["tau_lift"]["ordered_equality"],
            "all_passed": all_passed,
        },
        "all_passed": all_passed,
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
