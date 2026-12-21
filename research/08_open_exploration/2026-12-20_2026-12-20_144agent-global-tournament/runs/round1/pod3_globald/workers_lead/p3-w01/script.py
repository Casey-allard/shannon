#!/usr/bin/env python3
"""p3-w01: canonical seed provenance and independence audit (finite-level only).

Loads the five canonical Pod-3 record codes directly from their stored files
and checks, for each code:
  * file path, byte size, sha256;
  * declared d, M (expected) vs. actual d, number of parsed points, unique points;
  * every raw coordinate is an integer in 0..6 (no silent mod-7 reduction);
  * exact integer autocorrelation at every shift e in {0,+-1}^d mod 7:
    r(e) = #{(a,b) in I x I : b = a + e}.  Adjacent unordered pairs
    = (sum_e r(e) - M) / 2.  This is exact Python/numpy int64 arithmetic.
  * an independent FFT autocorrelation check: numpy fftn(|fftn(x)|^2) is
    rounded at all 3^d shift cells and compared cell-by-cell against the
    exact integer autocorrelation;
  * Parseval: sum_chi |xhat(chi)|^2 = 7^d * M (finite float check, tolerance
    recorded in the output);
  * M^(1/d) and M / vartheta(C7)^d with vartheta(C7) = 7 cos(pi/7)/(1+cos(pi/7)).

Run (required flags):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py

Prints one JSON object to stdout and exits 0 iff every check passes.
This is a finite-level provenance/numerical audit: it proves no Theta(C7)
upper or lower bound and moves no corridor.
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from itertools import product
from pathlib import Path

import numpy as np

THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_DEFINITION = "7*cos(pi/7)/(1+cos(pi/7))"
PARSEVAL_REL_TOL = 1e-9
FFT_ROUNDING_TOL = 1e-6

_REPO_ROOT = Path(__file__).resolve().parents[8]
_SEED_DIR = _REPO_ROOT / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds"
_CHIRAL = (
    _REPO_ROOT
    / "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json"
)

RECORDS = [
    {
        "name": "M108_d4",
        "kind": "txt",
        "path": _SEED_DIR / "seed_d4_108.txt",
        "rel": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
        "d": 4,
        "M": 108,
    },
    {
        "name": "M367_d5",
        "kind": "txt",
        "path": _SEED_DIR / "seed_d5_367.txt",
        "rel": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
        "d": 5,
        "M": 367,
    },
    {
        "name": "M1109_d6",
        "kind": "txt",
        "path": _SEED_DIR / "seed_d6_1109.txt",
        "rel": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt",
        "d": 6,
        "M": 1109,
    },
    {
        "name": "M3670_d7",
        "kind": "json3670",
        "path": _CHIRAL,
        "rel": "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json",
        "d": 7,
        "M": 3670,
    },
    {
        "name": "M3686_d7",
        "kind": "txt",
        "path": _SEED_DIR / "seed_d7_3686.txt",
        "rel": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
        "d": 7,
        "M": 3686,
    },
]

PRIOR_ART_QUERIES = [
    "(cwd=research) rg -n -i --glob '!08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod*' -e 'seed_d4_108' -e 'seed_d5_367' -e 'seed_d6_1109' -e 'seed_d7_3686' -e 'seed_3670_chiral' -e 'd7_seed_3670' .",
    "(cwd=research) rg -l -i --glob '!08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod*' -e 'd7_seed_3670_chiral|3670.*chiral|chiral.*3670' .",
    "(cwd=research) rg -n --glob '!08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod*' -e 'fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20' -e '6c167dea3c1d0bfebbe01b0074cb7c25dfac0f5344702f63474f36fe9559d806' -e 'a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a' .",
    "(cwd=research) rg -l -i --glob '!08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod*' -e 'd7_seed_3670' -e 'seed_d7_3686' -e '3670' 04_specialized_attacks/stage25_theta_c7/primal",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_txt(path: Path, d: int) -> tuple[list[tuple[int, ...]], dict]:
    pts: list[tuple[int, ...]] = []
    raw_values: list[int] = []
    bad_tokens = 0
    bad_width_lines = 0
    blank_lines = 0
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            toks = line.split()
            if not toks:
                blank_lines += 1
                continue
            if len(toks) != d:
                bad_width_lines += 1
                continue
            try:
                vals = [int(t) for t in toks]
            except ValueError:
                bad_tokens += 1
                continue
            raw_values.extend(vals)
            pts.append(tuple(vals))
    info = {
        "format": "txt (one whitespace-separated integer d-tuple per nonblank line)",
        "blank_lines": blank_lines,
        "bad_width_lines": bad_width_lines,
        "bad_tokens": bad_tokens,
        "file_declares_d": None,
        "file_declares_M": None,
        "header_or_format_notes": "no header; d and expected M taken from canonical filename/assignment",
    }
    return pts, {"info": info, "raw_values": raw_values}


def load_json3670(path: Path, d: int) -> tuple[list[tuple[int, ...]], dict]:
    with open(path, "r", encoding="utf-8") as fh:
        obj = json.load(fh)
    vertices = obj.get("vertices")
    if not isinstance(vertices, list):
        raise ValueError("3670 JSON has no vertices list")
    pts: list[tuple[int, ...]] = []
    raw_values: list[int] = []
    bad_width = 0
    bad_value = 0
    for v in vertices:
        if not isinstance(v, list) or len(v) != d:
            bad_width += 1
            continue
        if any((not isinstance(q, int)) or isinstance(q, bool) for q in v):
            bad_value += 1
            continue
        raw_values.extend(v)
        pts.append(tuple(v))
    info = {
        "format": "json (object with header d, size, min_1d_slice, raw_inv and vertices)",
        "file_declares_d": obj.get("d"),
        "file_declares_M": obj.get("size"),
        "file_declares_min_1d_slice": obj.get("min_1d_slice"),
        "file_declares_raw_inv": obj.get("raw_inv"),
        "vertices_list_length": len(vertices),
        "bad_width_vertices": bad_width,
        "bad_value_vertices": bad_value,
        "header_or_format_notes": "d, size, min_1d_slice, raw_inv read from stored JSON header",
    }
    return pts, {"info": info, "raw_values": raw_values}


def check_record(rec: dict) -> dict:
    path = Path(rec["path"])
    d = int(rec["d"])
    M_expected = int(rec["M"])
    rel = rec["rel"]
    exists = path.is_file()
    if not exists:
        return {
            "name": rec["name"],
            "kind": rec["kind"],
            "file_path_repo_relative": rel,
            "file_path_absolute": str(path),
            "exists": False,
            "all_checks_passed": False,
        }

    digest = sha256_file(path)
    size_bytes = path.stat().st_size
    if rec["kind"] == "txt":
        pts, parsed = load_txt(path, d)
    elif rec["kind"] == "json3670":
        pts, parsed = load_json3670(path, d)
    else:
        raise ValueError(f"unknown kind {rec['kind']!r}")
    info = parsed["info"]
    raw_values = parsed["raw_values"]

    M_actual = len(pts)
    unique_points = len(set(pts))
    duplicate_points = M_actual - unique_points
    coords_valid = 0 <= len(raw_values) and all(
        isinstance(v, int) and not isinstance(v, bool) and 0 <= v <= 6 for v in raw_values
    )
    out_of_range = sum(1 for v in raw_values if not (0 <= v <= 6))
    coord_min = min(raw_values) if raw_values else None
    coord_max = max(raw_values) if raw_values else None
    n = 7 ** d
    w = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    digits = np.array(pts, dtype=np.int64) if pts else np.zeros((0, d), dtype=np.int64)

    # Flat indicator indexed exactly like C-order reshape((7,)*d):
    # idx = p[0]*7^(d-1) + ... + p[d-1].
    ind = np.zeros(n, dtype=np.int8)
    if coords_valid and M_actual > 0:
        flat = digits @ w
        ind[flat] = 1

    # Exact integer autocorrelation at every e in {0,+1,-1}^d mod 7.
    # r(e) = #{(a,b) in I x I : b = a + e mod 7}.
    shift_iter = list(product((0, 1, 6), repeat=d))
    exact_counts: list[int] = []
    nonzero_max = 0
    if coords_valid and M_actual > 0:
        for e in shift_iter:
            e_arr = np.array(e, dtype=np.int64)
            shifted = ((digits + e_arr) % 7) @ w
            c = int(ind[shifted].sum(dtype=np.int64))
            exact_counts.append(c)
            if any(e):
                if c > nonzero_max:
                    nonzero_max = c
    else:
        exact_counts = [0] * len(shift_iter)
    zero_shift_exact = exact_counts[shift_iter.index((0,) * d)] if exact_counts else 0
    directed_sum = int(sum(exact_counts))
    nonzero_directed_sum = directed_sum - zero_shift_exact
    adjacent_unordered = (nonzero_directed_sum) // 2

    # Independent FFT autocorrelation: xhat = fftn(x); r_fft = ifftn(|xhat|^2).
    x = ind.astype(np.float64).reshape((7,) * d)
    xh = np.fft.fftn(x)
    abs2 = np.abs(xh) ** 2
    sum_abs2 = float(abs2.sum())
    expected_parseval = n * M_actual
    parseval_abs_err = abs(sum_abs2 - float(expected_parseval))
    parseval_rel_err = parseval_abs_err / float(expected_parseval) if expected_parseval else float("inf")
    r_fft = np.fft.ifftn(abs2).real
    fft_rounding_residual_max = 0.0
    fft_vs_exact_max_abs_diff = 0
    fft_vs_exact_mismatches = 0
    for e, c_exact in zip(shift_iter, exact_counts):
        val = float(r_fft[e])
        rounded = int(round(val))
        resid = abs(val - rounded)
        if resid > fft_rounding_residual_max:
            fft_rounding_residual_max = resid
        diff = abs(rounded - c_exact)
        if diff > fft_vs_exact_max_abs_diff:
            fft_vs_exact_max_abs_diff = diff
        if diff != 0:
            fft_vs_exact_mismatches += 1
    fft_total_rounded = sum(int(round(float(r_fft[e]))) for e in shift_iter)
    fft_directed_adjacent = fft_total_rounded - int(round(float(r_fft[(0,) * d])))
    fft_adjacent_unordered = fft_directed_adjacent // 2

    # Parseval via inverse-transform trace: sum_e r(e) over all 7^d shifts = M^2.
    # Rounded FFT r over all n cells is compared only in aggregate to the exact M^2.
    r_round_all = np.rint(r_fft)
    r_total_rounded_int = int(r_round_all.sum())
    r_total_diff_from_M2 = r_total_rounded_int - M_actual * M_actual

    theta_pow_d = THETA ** d
    M_root_d = float(M_actual ** (1.0 / d))
    M_over_theta_d = float(M_actual / theta_pow_d)

    checks = {
        "exists": True,
        "d_equals_expected": d == int(rec["d"]),
        "M_equals_expected": M_actual == M_expected,
        "unique_points_equal_M": unique_points == M_actual,
        "no_duplicate_points": duplicate_points == 0,
        "coordinates_all_integers_in_0_to_6": coords_valid,
        "no_bad_tokens_or_widths": (
            info.get("bad_tokens", 0) == 0
            and info.get("bad_width_lines", 0) == 0
            and info.get("bad_width_vertices", 0) == 0
            and info.get("bad_value_vertices", 0) == 0
        ),
        "adjacent_unordered_pairs_equals_zero": adjacent_unordered == 0,
        "adjacent_unordered_pairs_even": (nonzero_directed_sum % 2) == 0,
        "fft_rounding_residual_within_tolerance": fft_rounding_residual_max < FFT_ROUNDING_TOL,
        "fft_matches_exact_integer_all_shift_cells": fft_vs_exact_mismatches == 0,
        "fft_adjacent_pairs_equals_zero": fft_adjacent_unordered == 0,
        "parseval_within_tolerance": parseval_rel_err < PARSEVAL_REL_TOL,
        "fft_autocorrelation_total_equals_M_squared": r_total_diff_from_M2 == 0,
    }

    out = {
        "name": rec["name"],
        "kind": rec["kind"],
        "file_path_repo_relative": rel,
        "file_path_absolute": str(path),
        "exists": True,
        "file_size_bytes": size_bytes,
        "sha256": digest,
        "d": d,
        "expected_d": int(rec["d"]),
        "M": M_actual,
        "expected_M": M_expected,
        "unique_points": unique_points,
        "duplicate_points": duplicate_points,
        "coordinates": {
            "all_in_0_to_6": coords_valid,
            "min": coord_min,
            "max": coord_max,
            "out_of_range_count": out_of_range,
            "total_coordinate_values": len(raw_values),
        },
        "parsing": info,
        "exact_integer_autocorrelation": {
            "modulus": 7,
            "space_size_7_to_d": n,
            "shift_set_size_3_to_d": len(shift_iter),
            "shift_set": "{0,+1,-1}^d mod 7",
            "zero_shift_count": int(zero_shift_exact),
            "nonzero_shift_count_max": int(nonzero_max),
            "directed_adjacent_sum_over_all_3d_shifts": directed_sum,
            "directed_adjacent_sum_over_nonzero_shifts": int(nonzero_directed_sum),
            "adjacent_unordered_pairs": int(adjacent_unordered),
            "independent": adjacent_unordered == 0,
            "arithmetic": "exact int64 shift-counting: sum over a in I of 1_I(a+e)",
        },
        "fft_autocorrelation_check": {
            "shift_cells_checked": len(shift_iter),
            "rounding_tolerance": FFT_ROUNDING_TOL,
            "max_rounding_residual": float(fft_rounding_residual_max),
            "rounded_vs_exact_integer_max_abs_diff": int(fft_vs_exact_max_abs_diff),
            "rounded_vs_exact_integer_mismatches": int(fft_vs_exact_mismatches),
            "fft_adjacent_unordered_pairs": int(fft_adjacent_unordered),
            "fft_all_cells_rounded_sum": int(r_total_rounded_int),
            "expected_M_squared": int(M_actual * M_actual),
            "all_cells_rounded_sum_minus_M_squared": int(r_total_diff_from_M2),
            "arithmetic": "numpy float64 fftn/ifftn, rounded only after residual check",
        },
        "parseval_check": {
            "sum_abs_xhat_squared": sum_abs2,
            "expected_7_to_d_times_M": int(expected_parseval),
            "absolute_error": float(parseval_abs_err),
            "relative_error": float(parseval_rel_err),
            "relative_tolerance": PARSEVAL_REL_TOL,
            "passed": bool(parseval_rel_err < PARSEVAL_REL_TOL),
        },
        "theta_c7_vartheta": THETA,
        "theta_definition": THETA_DEFINITION,
        "M_pow_1_over_d": M_root_d,
        "M_over_theta_pow_d": M_over_theta_d,
        "checks": checks,
        "all_checks_passed": bool(all(checks.values())),
    }
    return out


def main() -> int:
    records_out = []
    for rec in RECORDS:
        try:
            records_out.append(check_record(rec))
        except Exception as exc:  # noqa: BLE001 - emit a complete audit record
            records_out.append(
                {
                    "name": rec["name"],
                    "kind": rec["kind"],
                    "file_path_repo_relative": rec["rel"],
                    "file_path_absolute": str(rec["path"]),
                    "exists": Path(rec["path"]).is_file(),
                    "all_checks_passed": False,
                    "error": f"{type(exc).__name__}: {exc}",
                }
            )
    all_passed = bool(records_out) and all(r.get("all_checks_passed") for r in records_out)
    result = {
        "schema": "pod3-globald-p3-w01-provenance-audit-v1",
        "agent": "p3-w01",
        "pod": "pod3_globald",
        "subteam": "provenance",
        "status": "computer-assisted (exact arithmetic)",
        "claim_label": (
            "Finite-level exact provenance/independence audit of five stored canonical "
            "record codes; no Theta(C7) bound and no corridor movement."
        ),
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "float_precision": "IEEE-754 float64 for FFT/Parseval/root/theta ratios; "
            "adjacency, uniqueness and coordinate-domain checks are exact integers",
        },
        "theta_c7_vartheta": THETA,
        "theta_definition": THETA_DEFINITION,
        "prior_art_queries": PRIOR_ART_QUERIES,
        "records": records_out,
        "summary": {
            "n_records": len(records_out),
            "all_checks_passed": all_passed,
            "all_sha256_recorded": all("sha256" in r for r in records_out),
            "all_adjacent_unordered_pairs_zero": all(
                r.get("exact_integer_autocorrelation", {}).get("adjacent_unordered_pairs") == 0
                for r in records_out
            ),
            "all_coordinates_in_0_to_6": all(
                r.get("coordinates", {}).get("all_in_0_to_6") is True for r in records_out
            ),
            "finite_level_warning": (
                "M^(1/d), M/theta^d and Parseval residuals are finite-level floating-point "
                "evaluations; they are not a Theta(C7) bound and do not move the corridor."
            ),
        },
    }
    print(json.dumps(result, indent=2))
    return 0 if all_passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
