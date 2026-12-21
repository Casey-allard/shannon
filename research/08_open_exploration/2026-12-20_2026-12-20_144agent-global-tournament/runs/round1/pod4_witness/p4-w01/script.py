#!/usr/bin/env python3
"""Standalone exact verifier for the d=4 (M=108) and d=5 (M=367) C7 record codes.

Independence in C_7^{boxtimes d}: for every two distinct words u, v there is a
coordinate j with (u_j - v_j) mod 7 in {2,3,4,5}.  Equivalently, a pair conflicts
iff (u_j - v_j) mod 7 is in {0,1,6} for EVERY coordinate j.

All validity checks use exact Python integer arithmetic only.  Two independent
exact counting methods are used for conflicting pairs:
  1. exhaustive direct enumeration over all M*(M-1)/2 unordered row pairs;
  2. big-integer coordinate bitmasks over the unique vertices (suggested recipe).
The script prints a deterministic JSON object to stdout.  It never reads outside
its own directory except for optional read-only provenance checks of repository
source files located by walking up from this directory.
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent

CONFLICT_DIFFS = frozenset((0, 1, 6))
ALLOWED_DIFFS = frozenset((2, 3, 4, 5))

EXPECTED = {
    "d4": {
        "filename": "seed_d4_108.txt",
        "d": 4,
        "expected_M": 108,
        "expected_sha256": "fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20",
        "expected_size_bytes": 864,
        "base7_source_rel": "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL4_d4_sz108.txt",
        "base7_source_sha256": "42af5c953e850d230e31980048527f7f0c91f6204c55c765e63dca6d42eb3f62",
    },
    "d5": {
        "filename": "seed_d5_367.txt",
        "d": 5,
        "expected_M": 367,
        "expected_sha256": "d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0",
        "expected_size_bytes": 3670,
        "base7_source_rel": "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_CAL5_d5_sz367.txt",
        "base7_source_sha256": "03c60a0ff02fdabdd5928ab70ace35641212c69214617411d7fb028e5cbc3bb5",
    },
}

CANONICAL_SEED_REL = "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds"
PREPARE_SEEDS_REL = "research/02_discovery_stages/stage12/plan_a1_cont_md/prepare_seeds.py"
STAGED_DATA_REL = (
    "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/"
    "runs/round1/pod4_witness/data"
)

PRIOR_CLAIMS_READ_ONLY = [
    {
        "source": PREPARE_SEEDS_REL,
        "location": "verify_zero_float() and seed-generation calls (lines ~11-25, ~89-102)",
        "claim": (
            "Generation provenance and prior exact claim: WIT_CAL4_d4_sz108.txt and "
            "WIT_CAL5_d5_sz367.txt are big-endian base-7 encodings decoded to produce "
            "seed_d4_108.txt (d=4, 108 words) and seed_d5_367.txt (d=5, 367 words); "
            "verify_zero_float() asserts arity d, coordinates 0..6, and discrete_edges == 0 "
            "over all unordered pairs by exact integer arithmetic."
        ),
        "relied_upon": False,
    },
    {
        "source": "research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_FI4.md",
        "location": "lines 15, 36, 199",
        "claim": (
            "Prior d=4 claim: seed_d4_108.txt has sha256 "
            "fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20; "
            "all C(108,2)=5778 unordered word pairs were checked, no pair has all "
            "coordinate differences in {0,1,6} mod 7, bad_pairs=0."
        ),
        "relied_upon": False,
    },
    {
        "source": "research/02_discovery_stages/stage21/probes/probe3_shattering_out.json",
        "location": "/records/d4_108/shattering_chain/0 and /records/d5_367/shattering_chain/0",
        "claim": (
            "Prior pair-total record: edges=5778 for d4_108 and edges=67161 for d5_367 "
            "at hop_t=0.  In probe3_shattering_bottleneck.py this field is initialized as "
            "prev_edges = M*(M-1)//2, so it confirms the pair totals, not a conflict audit."
        ),
        "relied_upon": False,
    },
    {
        "source": "research/02_discovery_stages/stage12/board/a1_01.md",
        "location": "lines 16-21 and subsequent structural discussion",
        "claim": (
            "Prior prose treats seed_d4_108 and seed_d5_367 as certified calibration seeds; "
            "reports separate zero-edge snapped witness files warm-started from them."
        ),
        "relied_upon": False,
    },
    {
        "source": "research/05_exact_theta_stages/stage26_theta_c7/dual/cycle3_box_gluing/README.md",
        "location": "lines 29, 45",
        "claim": (
            "Prior prose refers to the archived independent 108-word and 367-word codes "
            "and reports exact coordinate-projection replays reproducing 108 and 367 words."
        ),
        "relied_upon": False,
    },
]


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def parse_seed(path: Path, d: int) -> dict:
    raw = path.read_bytes()
    text = raw.decode("utf-8")
    lines = text.splitlines()
    rows: list[tuple[int, tuple[int, ...]]] = []
    arity_violations: list[dict] = []
    integer_parse_violations: list[dict] = []
    comment_lines = 0
    blank_lines = 0
    data_lines = 0

    for line_no, line in enumerate(lines, 1):
        stripped = line.strip()
        if not stripped:
            blank_lines += 1
            continue
        if stripped.startswith("#"):
            comment_lines += 1
            continue
        data_lines += 1
        tokens = stripped.split()
        if len(tokens) != d:
            arity_violations.append(
                {"line": line_no, "token_count": len(tokens), "expected": d, "text": stripped[:160]}
            )
            continue
        try:
            vals = tuple(int(tok) for tok in tokens)
        except ValueError as exc:
            integer_parse_violations.append(
                {"line": line_no, "text": stripped[:160], "error": str(exc)}
            )
            continue
        rows.append((line_no, vals))

    return {
        "raw": raw,
        "file_sha256": sha256_bytes(raw),
        "file_size_bytes": len(raw),
        "lines_total": len(lines),
        "comment_lines": comment_lines,
        "blank_lines": blank_lines,
        "data_lines": data_lines,
        "rows": rows,
        "arity_violations": arity_violations,
        "integer_parse_violations": integer_parse_violations,
    }


def verify_one(spec: dict) -> dict:
    filename = spec["filename"]
    d = spec["d"]
    expected_M = spec["expected_M"]
    path = HERE / filename
    if not path.is_file():
        return {
            "file": filename,
            "d": d,
            "expected_M": expected_M,
            "pass": False,
            "error": "missing local witness file",
        }

    parsed = parse_seed(path, d)
    rows = parsed["rows"]
    points = [vals for _, vals in rows]
    line_numbers = [line_no for line_no, _ in rows]
    M = len(points)

    # Exact arity and coordinate-range checks.
    coords_total = sum(len(p) for p in points)
    out_of_range_coordinates = 0
    out_of_range_rows = 0
    bad_coord_examples: list[dict] = []
    for idx, p in enumerate(points):
        row_bad = 0
        for j, val in enumerate(p):
            if not (0 <= val <= 6):
                out_of_range_coordinates += 1
                row_bad += 1
                if len(bad_coord_examples) < 10:
                    bad_coord_examples.append(
                        {"row_index": idx, "line": line_numbers[idx], "coord": j, "value": val}
                    )
        if row_bad:
            out_of_range_rows += 1

    # Exact duplicate detection.
    multiplicity: dict[tuple[int, ...], list[int]] = {}
    for idx, p in enumerate(points):
        multiplicity.setdefault(p, []).append(idx)
    unique_points = list(multiplicity.keys())
    unique_count = len(unique_points)
    duplicate_rows = M - unique_count
    duplicate_groups = []
    for p, idxs in multiplicity.items():
        if len(idxs) > 1:
            duplicate_groups.append(
                {"vector": list(p), "row_indices": idxs, "lines": [line_numbers[i] for i in idxs]}
            )

    # Method 1: exhaustive exact unordered-pair enumeration over all parsed rows.
    pairs_checked = M * (M - 1) // 2
    conflicting_pairs = 0
    conflict_examples: list[dict] = []
    for i in range(M):
        pi = points[i]
        for j in range(i + 1, M):
            pj = points[j]
            conflict = True
            for a, b in zip(pi, pj):
                if (a - b) % 7 not in CONFLICT_DIFFS:
                    conflict = False
                    break
            if conflict:
                conflicting_pairs += 1
                if len(conflict_examples) < 10:
                    conflict_examples.append(
                        {
                            "row_indices": [i, j],
                            "lines": [line_numbers[i], line_numbers[j]],
                            "vectors": [list(pi), list(pj)],
                        }
                    )

    # Method 2: coordinate bitmasks over unique vertices (independent exact recipe).
    B: list[list[int]] = [[0] * 7 for _ in range(d)]
    for idx, p in enumerate(unique_points):
        bit = 1 << idx
        for j, val in enumerate(p):
            if 0 <= val <= 6:
                B[j][val] |= bit
    bitmask_conflict_pairs = 0
    bitmask_ok = all(0 <= val <= 6 for p in unique_points for val in p)
    if bitmask_ok:
        for idx, p in enumerate(unique_points):
            mask = (1 << unique_count) - 1
            for j, val in enumerate(p):
                v = val % 7
                mask &= B[j][(v - 1) % 7] | B[j][v] | B[j][(v + 1) % 7]
            # exclude self and count only higher-indexed bits so each unordered pair is counted once
            mask &= ~((1 << (idx + 1)) - 1)
            bitmask_conflict_pairs += mask.bit_count()
    else:
        bitmask_conflict_pairs = None

    # Per-coordinate value histograms (values 0..6).
    histograms = [[0] * 7 for _ in range(d)]
    for p in points:
        for j, val in enumerate(p):
            if 0 <= val <= 6:
                histograms[j][val] += 1
    histogram_totals = [sum(h) for h in histograms]

    # Rate M^(1/d) in IEEE-754 double precision (finite record rate only).
    rate = math.pow(M, 1.0 / d) if M > 0 else 0.0

    checks = {
        "no_malformed_arity_lines": len(parsed["arity_violations"]) == 0,
        "all_tokens_parse_as_integers": len(parsed["integer_parse_violations"]) == 0,
        "all_coordinates_in_0_to_6": out_of_range_coordinates == 0,
        "no_duplicate_rows": duplicate_rows == 0,
        "exact_zero_conflicting_pairs": conflicting_pairs == 0,
        "M_equals_expected": M == expected_M,
        "per_coordinate_histograms_sum_to_M": all(t == M for t in histogram_totals),
        "sha256_matches_expected": parsed["file_sha256"] == spec["expected_sha256"],
        "size_bytes_matches_expected": parsed["file_size_bytes"] == spec["expected_size_bytes"],
    }
    if duplicate_rows == 0 and bitmask_conflict_pairs is not None:
        checks["bitmask_agrees_with_direct_enumeration"] = (
            bitmask_conflict_pairs == conflicting_pairs
        )
    else:
        checks["bitmask_agrees_with_direct_enumeration"] = None

    passed = all(v is True for v in checks.values())

    return {
        "label": filename.rsplit(".", 1)[0],
        "file": filename,
        "d": d,
        "expected_M": expected_M,
        "file_sha256": parsed["file_sha256"],
        "file_size_bytes": parsed["file_size_bytes"],
        "lines_total": parsed["lines_total"],
        "comment_lines": parsed["comment_lines"],
        "blank_lines": parsed["blank_lines"],
        "data_lines": parsed["data_lines"],
        "parsed_rows": M,
        "malformed_arity_lines": len(parsed["arity_violations"]),
        "malformed_arity_examples": parsed["arity_violations"][:10],
        "integer_parse_violations": len(parsed["integer_parse_violations"]),
        "integer_parse_examples": parsed["integer_parse_violations"][:10],
        "arity_expected": d,
        "arity_ok": len(parsed["arity_violations"]) == 0,
        "coordinates_total": coords_total,
        "coordinates_out_of_range": out_of_range_coordinates,
        "out_of_range_rows": out_of_range_rows,
        "out_of_range_examples": bad_coord_examples,
        "M": M,
        "unique_rows": unique_count,
        "duplicate_rows": duplicate_rows,
        "duplicate_excess": duplicate_rows,
        "duplicate_groups": duplicate_groups[:10],
        "pairs_checked": pairs_checked,
        "conflicting_pairs": conflicting_pairs,
        "conflict_examples": conflict_examples,
        "bitmask_unique_vertices": unique_count,
        "bitmask_conflicting_pairs": bitmask_conflict_pairs,
        "bitmask_recipe": "for each unique u: AND_j (B[j][u_j-1] | B[j][u_j] | B[j][u_j+1]); minus self; count once",
        "per_coordinate_histograms_0_to_6": histograms,
        "per_coordinate_histogram_totals": histogram_totals,
        "rate_M_pow_1_over_d": rate,
        "rate_decimal_15": f"{rate:.15f}",
        "rate_note": "IEEE-754 double evaluation of M^(1/d); finite-dimensional record rate only, not an asymptotic bound",
        "expected_M_match": M == expected_M,
        "checks": checks,
        "pass": passed,
    }


def find_repo_root() -> Path | None:
    for anc in [HERE, *HERE.parents]:
        if (anc / CANONICAL_SEED_REL / "seed_d4_108.txt").is_file():
            return anc
    return None


def decode_base7(raw: bytes, d: int) -> tuple[list[tuple[int, ...]], int]:
    vals = [int(x) for x in raw.split()]
    pts: list[tuple[int, ...]] = []
    overflow = 0
    for v in vals:
        t = v
        coords = [0] * d
        for pos in range(d - 1, -1, -1):
            coords[pos] = t % 7
            t //= 7
        if t != 0:
            overflow += 1
        pts.append(tuple(coords))
    return pts, overflow


def provenance_for(spec: dict, local_rows: list[tuple[int, tuple[int, ...]]]) -> dict:
    filename = spec["filename"]
    local_path = HERE / filename
    local_raw = local_path.read_bytes()
    local_vectors = [vals for _, vals in local_rows]
    out = {
        "canonical_repo_relative_seed_path": f"{CANONICAL_SEED_REL}/{filename}",
        "staged_lead_copy_repo_relative_path": f"{STAGED_DATA_REL}/{filename}",
        "local_copy": filename,
        "local_sha256": sha256_bytes(local_raw),
        "sha256_matches_expected_constant": sha256_bytes(local_raw) == spec["expected_sha256"],
        "base7_origin_repo_relative_path": spec["base7_source_rel"],
        "base7_origin_expected_sha256": spec["base7_source_sha256"],
        "prior_verification_claims_read_only": PRIOR_CLAIMS_READ_ONLY,
    }
    root = find_repo_root()
    out["repo_root_detected"] = str(root) if root is not None else None
    if root is None:
        out["repo_checks_available"] = False
        return out
    out["repo_checks_available"] = True

    canonical = root / CANONICAL_SEED_REL / filename
    if canonical.is_file():
        c_raw = canonical.read_bytes()
        out["canonical_seed_exists"] = True
        out["canonical_seed_sha256"] = sha256_bytes(c_raw)
        out["canonical_seed_identical_bytes_to_local"] = c_raw == local_raw
    else:
        out["canonical_seed_exists"] = False

    staged = root / STAGED_DATA_REL / filename
    if staged.is_file():
        s_raw = staged.read_bytes()
        out["staged_data_exists"] = True
        out["staged_data_sha256"] = sha256_bytes(s_raw)
        out["staged_data_identical_bytes_to_local"] = s_raw == local_raw
    else:
        out["staged_data_exists"] = False

    base7_path = root / spec["base7_source_rel"]
    if base7_path.is_file():
        b_raw = base7_path.read_bytes()
        out["base7_origin_exists"] = True
        out["base7_origin_sha256"] = sha256_bytes(b_raw)
        out["base7_origin_sha256_matches_expected"] = (
            sha256_bytes(b_raw) == spec["base7_source_sha256"]
        )
        decoded, overflow = decode_base7(b_raw, spec["d"])
        out["base7_decoded_count"] = len(decoded)
        out["base7_decoding_overflow_count"] = overflow
        out["base7_decode_equals_local_rows_exactly"] = (
            overflow == 0 and decoded == local_vectors
        )
    else:
        out["base7_origin_exists"] = False
    return out


def main() -> None:
    results = {}
    prov = {}
    for key, spec in EXPECTED.items():
        results[key] = verify_one(spec)
        path = HERE / spec["filename"]
        if path.is_file():
            parsed = parse_seed(path, spec["d"])
            prov[key] = provenance_for(spec, parsed["rows"])
        else:
            prov[key] = {"repo_checks_available": False, "error": "missing local witness file"}

    script_path = Path(__file__).resolve()
    script_sha = sha256_bytes(script_path.read_bytes())

    summary = {
        "both_pass": results["d4"].get("pass") is True and results["d5"].get("pass") is True,
        "d4": {
            "M": results["d4"].get("M"),
            "pairs_checked": results["d4"].get("pairs_checked"),
            "conflicting_pairs": results["d4"].get("conflicting_pairs"),
            "rate_M_pow_1_over_d": results["d4"].get("rate_M_pow_1_over_d"),
            "pass": results["d4"].get("pass"),
        },
        "d5": {
            "M": results["d5"].get("M"),
            "pairs_checked": results["d5"].get("pairs_checked"),
            "conflicting_pairs": results["d5"].get("conflicting_pairs"),
            "rate_M_pow_1_over_d": results["d5"].get("rate_M_pow_1_over_d"),
            "pass": results["d5"].get("pass"),
        },
        "claim": (
            "Exact computer-assisted verification that the two explicit coordinate lists "
            "are independent sets (zero conflicting unordered pairs) in C_7^{boxtimes 4} "
            "of size 108 and C_7^{boxtimes 5} of size 367, respectively."
        ),
        "asymptotic_claim": (
            "None. Finite-d records only; no asymptotic upper bound on Theta(C_7) is "
            "claimed or implied."
        ),
    }

    output = {
        "agent": "p4-w01",
        "pod": "pod4_witness",
        "assignment": (
            "exact standalone zero-conflict verification of d=4 record M=108 and "
            "d=5 record M=367"
        ),
        "status": "computer-assisted (exact arithmetic)",
        "arithmetic": (
            "Python arbitrary-precision integers only for parsing, range, duplicate and "
            "conflict checks; conflict condition: all coordinates differ by {0,1,6} mod 7"
        ),
        "conflict_condition": (
            "u and v conflict iff for every coordinate j, (u_j - v_j) mod 7 in {0,1,6}; "
            "a pair is non-conflicting iff some coordinate difference lies in {2,3,4,5}"
        ),
        "script": script_path.name,
        "script_sha256": script_sha,
        "results": results,
        "summary": summary,
        "provenance": prov,
        "limitations": [
            "Finite witness verification only; does not determine alpha(C_7^{boxtimes d}) for any d and gives no asymptotic Theta(C_7) bound.",
            "Rates are IEEE-754 double evaluations of M^(1/d), alongside the exact integer M and d.",
            "Prior repository claims listed in provenance were read only as provenance metadata and were not used in the verification logic.",
        ],
    }
    print(json.dumps(output, indent=2, ensure_ascii=True))


if __name__ == "__main__":
    main()
