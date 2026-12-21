#!/usr/bin/env python3
"""p3-w01 (Round 2, T-4): corrected benchmark provenance and independence audit.

Finite-level only.  Verifies the SYNC_01 E3 benchmark correction:
  * d=6 canonical record is M=1118, not M=1109;
  * locates and audits all listed M=1118 candidate files (3 txt extracts + 1 JSON);
  * SHA-256 + strict parse + uniqueness + coordinates in 0..6;
  * EXACT zero adjacent unordered pairs in C7^{\\boxtimes d} by two independent
    methods: exact int64 direct autocorrelation over all shifts e in {0,+-1}^d
    mod 7, and a float64 FFT autocorrelation rounded at every one of those 3^d
    shift cells and compared cell-by-cell to the exact integers;
  * Parseval sum_chi |xhat(chi)|^2 = 7^d M;
  * checks SYNC_01 claims: two distinct size-1118 zero-conflict sets,
    intersection 718, union 1518, rate 1118^(1/6) = 3.2216149645731527;
  * re-audits the corrected canonical table at d=4..7:
      (4,108), (5,367), (6,1118), (7,3670), (7,3686),
    records the old d=6 M=1109 as superseded reference;
  * certifies floor(vartheta(C7)^d) for d=1..7 = [3,11,36,121,401,1333,4424]
    with exact rational interval arithmetic (Fraction), not float rounding.

Running this script:
  * prints one JSON object (the full audit) to stdout;
  * writes corrected_benchmark.json next to this script (deterministic).

Run (required flags):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json

This is a finite-level provenance/independence audit.  It proves no Theta(C7)
upper or lower bound and moves no corridor; the record codes are lower-bound
benchmarks only.
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path

import numpy as np

THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_DEFINITION = "7*cos(pi/7)/(1+cos(pi/7))"
PARSEVAL_REL_TOL = 1e-9
FFT_ROUNDING_TOL = 1e-6

CAMPAIGN_REL = "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"


def find_repo_root(start: Path) -> Path:
    for p in [start, *start.parents]:
        if (p / "lakefile.toml").is_file() and (p / "research").is_dir():
            return p
    raise RuntimeError(f"cannot locate repo root from {start}")


REPO_ROOT = find_repo_root(Path(__file__).resolve().parent)
OUT_DIR = Path(__file__).resolve().parent

SEED_DIR_REL = "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds"
STAGE25_REL = "research/04_specialized_attacks/stage25_theta_c7/primal"
POD4_DATA_REL = CAMPAIGN_REL + "/runs/round1/pod4_witness/data"

# ---------------------------------------------------------------------------
# Descriptor tables (all paths repo-relative)
# ---------------------------------------------------------------------------
CANONICAL_RECORDS = [
    {
        "record_id": "d4_M108",
        "d": 4,
        "M": 108,
        "kind": "txt",
        "rel": SEED_DIR_REL + "/seed_d4_108.txt",
    },
    {
        "record_id": "d5_M367",
        "d": 5,
        "M": 367,
        "kind": "txt",
        "rel": SEED_DIR_REL + "/seed_d5_367.txt",
    },
    {
        "record_id": "d6_M1118",
        "d": 6,
        "M": 1118,
        "kind": "txt",
        "rel": POD4_DATA_REL + "/d6_stage25_1118.txt",
        "canonical_choice": (
            "runs/round1/pod4_witness/data/d6_stage25_1118.txt (leading '#' comment "
            "line skipped) is chosen as the canonical corrected d=6 M=1118 coordinate "
            "file because it is cited first in SYNC_01 E3 / MASTER_OBSTRUCTION_MAP_APPEND_01; "
            "its point set is byte-for-byte identical as ordered lists to "
            "d6_stage25_sprint25_1118.txt and to the original stored champion JSON "
            "d6_chiral_1118_champion.json."
        ),
    },
    {
        "record_id": "d7_M3670",
        "d": 7,
        "M": 3670,
        "kind": "json3670",
        "rel": STAGE25_REL + "/d7_seed_3670_chiral.json",
    },
    {
        "record_id": "d7_M3686",
        "d": 7,
        "M": 3686,
        "kind": "txt",
        "rel": SEED_DIR_REL + "/seed_d7_3686.txt",
    },
]

SUPERSEDED_RECORDS = [
    {
        "record_id": "d6_M1109_superseded",
        "d": 6,
        "M": 1109,
        "kind": "txt",
        "rel": SEED_DIR_REL + "/seed_d6_1109.txt",
    }
]

# Four M=1118 candidate files named in the round-2 assignment.
CANDIDATE_1118 = [
    {"name": "d6_stage25_1118.txt", "kind": "txt", "d": 6, "rel": POD4_DATA_REL + "/d6_stage25_1118.txt", "listed": True},
    {"name": "d6_stage25_1118_cycle2.txt", "kind": "txt", "d": 6, "rel": POD4_DATA_REL + "/d6_stage25_1118_cycle2.txt", "listed": True},
    {"name": "d6_stage25_sprint25_1118.txt", "kind": "txt", "d": 6, "rel": POD4_DATA_REL + "/d6_stage25_sprint25_1118.txt", "listed": True},
    {"name": "d6_chiral_1118_champion.json", "kind": "json", "d": 6, "rel": STAGE25_REL + "/d6_chiral_1118_champion.json", "listed": True},
]

# Original source champions referenced by the txt comment lines (extra provenance).
SOURCE_CHAMPIONS = [
    {
        "name": "d6_cycle2_champion.json",
        "kind": "json",
        "d": 6,
        "rel": STAGE25_REL + "/d6_cycle2_champion.json",
        "corresponding_txt": "d6_stage25_1118_cycle2.txt",
    },
    {
        "name": "d6_sprint25_champion.json",
        "kind": "json",
        "d": 6,
        "rel": STAGE25_REL + "/d6_sprint25_champion.json",
        "corresponding_txt": "d6_stage25_sprint25_1118.txt",
    },
]

PRIOR_ART_ROUND2_QUERIES = [
    "(cwd=research) rg -l -i --glob '!08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/**' -e 'd6_chiral_1118_champion' -e 'd6_cycle2_champion' -e 'd6_sprint25_champion' .   # 38 files",
    "(cwd=research) rg -l -i --glob '!08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/**' -e '1118' 04_specialized_attacks/stage25_theta_c7/primal   # 30 files",
    "(cwd=research) rg -l -i --glob '!08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/**' -e 'intersection 718' -e 'union 1518' .   # only MASTER_OBSTRUCTION_MAP_2026-12-20.md",
]


# ---------------------------------------------------------------------------
# Hashing / loading
# ---------------------------------------------------------------------------
def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _scalar_header(obj: dict) -> dict:
    return {
        k: v
        for k, v in obj.items()
        if k not in ("vertices", "best_chiral") and isinstance(v, (int, float, str, bool))
    }


def load_txt(path: Path, d: int):
    pts = []
    raw = []
    comments = []
    blank_lines = 0
    bad_width_lines = 0
    bad_tokens = 0
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                blank_lines += 1
                continue
            if s.startswith("#"):
                comments.append(s)
                continue
            toks = s.split()
            if len(toks) != d:
                bad_width_lines += 1
                continue
            try:
                vals = [int(t) for t in toks]
            except ValueError:
                bad_tokens += 1
                continue
            raw.extend(vals)
            pts.append(tuple(vals))
    info = {
        "format": "txt (optional leading '#' comment lines; otherwise one whitespace-separated integer d-tuple per nonblank line)",
        "comment_lines": comments,
        "comment_line_count": len(comments),
        "blank_lines": blank_lines,
        "bad_width_lines": bad_width_lines,
        "bad_tokens": bad_tokens,
        "file_declares_d": None,
        "file_declares_M": None,
    }
    return pts, raw, info


def load_json(path: Path, d: int):
    with open(path, "r", encoding="utf-8") as fh:
        obj = json.load(fh)
    vertices = obj.get("vertices")
    if not isinstance(vertices, list):
        raise ValueError(f"{path}: no top-level vertices list")
    pts = []
    raw = []
    bad_width = 0
    bad_value = 0
    for v in vertices:
        if not isinstance(v, list) or len(v) != d:
            bad_width += 1
            continue
        if any((not isinstance(q, int)) or isinstance(q, bool) for q in v):
            bad_value += 1
            continue
        raw.extend(v)
        pts.append(tuple(v))
    header = _scalar_header(obj)
    info = {
        "format": "json (object with scalar header d, size, ... and top-level vertices list)",
        "header_scalar_fields": header,
        "file_declares_d": obj.get("d"),
        "file_declares_M": obj.get("size"),
        "vertices_list_length": len(vertices),
        "bad_width_vertices": bad_width,
        "bad_value_vertices": bad_value,
        "has_nested_best_chiral": "best_chiral" in obj,
        "nested_best_chiral_summary": (
            {
                **_scalar_header(obj["best_chiral"]),
                "vertices_length": len(obj["best_chiral"].get("vertices", [])),
            }
            if isinstance(obj.get("best_chiral"), dict)
            else None
        ),
    }
    return pts, raw, info


# ---------------------------------------------------------------------------
# Audit of one coordinate file
# ---------------------------------------------------------------------------
def audit_file(desc: dict, expected: dict | None = None) -> dict:
    path = REPO_ROOT / desc["rel"]
    d = int(desc["d"])
    name = desc.get("name", desc.get("record_id", desc["rel"]))
    out = {
        "name": name,
        "kind": desc.get("kind"),
        "file_path_repo_relative": desc["rel"],
        "file_path_campaign_relative": (
            desc["rel"][len(CAMPAIGN_REL) + 1 :] if desc["rel"].startswith(CAMPAIGN_REL + "/") else None
        ),
        "file_path_absolute": str(path),
        "exists": path.is_file(),
    }
    if not path.is_file():
        out["all_checks_passed"] = False
        return out
    out["file_size_bytes"] = path.stat().st_size
    out["sha256"] = sha256_file(path)
    if desc["kind"] == "txt":
        pts, raw, info = load_txt(path, d)
    else:
        pts, raw, info = load_json(path, d)
    out["parsing"] = info

    M_actual = len(pts)
    unique_points = len(set(pts))
    duplicate_points = M_actual - unique_points
    coords_valid = bool(raw) and all(
        isinstance(v, int) and not isinstance(v, bool) and 0 <= v <= 6 for v in raw
    )
    out_of_range = sum(1 for v in raw if not (0 <= v <= 6))
    n = 7 ** d
    w = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    digits = np.array(pts, dtype=np.int64) if pts else np.zeros((0, d), dtype=np.int64)
    ind = np.zeros(n, dtype=np.int8)
    if coords_valid and M_actual > 0:
        ind[digits @ w] = 1

    # Exact integer autocorrelation over all shifts e in {0,+1,-1}^d mod 7.
    shift_iter = list(product((0, 1, 6), repeat=d))
    exact_counts: list[int] = []
    nonzero_max = 0
    if coords_valid and M_actual > 0:
        for e in shift_iter:
            shifted = ((digits + np.array(e, dtype=np.int64)) % 7) @ w
            c = int(ind[shifted].sum(dtype=np.int64))
            exact_counts.append(c)
            if any(e) and c > nonzero_max:
                nonzero_max = c
    else:
        exact_counts = [0] * len(shift_iter)
    zero_shift_exact = exact_counts[0]  # product((0,1,6), repeat=d) starts with all-zero tuple
    directed_sum = int(sum(exact_counts))
    nonzero_directed_sum = directed_sum - zero_shift_exact
    adjacent_unordered = nonzero_directed_sum // 2

    # Independent float64 FFT autocorrelation.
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
    fft_adjacent_unordered = (fft_total_rounded - int(round(float(r_fft[(0,) * d])))) // 2
    r_total_rounded_int = int(np.rint(r_fft).sum())
    r_total_diff_from_M2 = r_total_rounded_int - M_actual * M_actual

    expected_M = int(expected["M"]) if expected is not None else desc.get("M")
    theta_pow_d = THETA ** d
    M_root_d = float(M_actual ** (1.0 / d))
    M_over_theta_d = float(M_actual / theta_pow_d)

    checks = {
        "exists": True,
        "M_equals_expected": (expected_M is None) or (M_actual == int(expected_M)),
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
        "fft_autocorrelation_all_cells_sum_equals_M_squared": r_total_diff_from_M2 == 0,
    }
    if desc.get("kind") == "json":
        checks["json_header_d_equals_expected_d"] = info.get("file_declares_d") == d
        if expected_M is not None:
            checks["json_header_size_equals_M"] = info.get("file_declares_M") == M_actual

    out.update(
        {
            "d": d,
            "M": M_actual,
            "expected_M": expected_M,
            "unique_points": unique_points,
            "duplicate_points": duplicate_points,
            "ordered_coordinate_list_sha256": hashlib.sha256(
                "\n".join(" ".join(map(str, p)) for p in pts).encode("utf-8")
            ).hexdigest(),
            "sorted_point_set_sha256": hashlib.sha256(
                "\n".join(" ".join(map(str, p)) for p in sorted(set(pts))).encode("utf-8")
            ).hexdigest(),
            "coordinates": {
                "all_in_0_to_6": coords_valid,
                "min": min(raw) if raw else None,
                "max": max(raw) if raw else None,
                "out_of_range_count": out_of_range,
                "total_coordinate_values": len(raw),
            },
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
                "arithmetic": "exact int64 shift-counting: sum_{a in I} 1_I(a+e) for every e in {0,+-1}^d mod 7",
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
                "arithmetic": "numpy float64 fftn/ifftn; rounded only after rounding-residual check",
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
    )
    return out, pts


# ---------------------------------------------------------------------------
# Exact rational certification of floor(theta^d), d=1..7
# ---------------------------------------------------------------------------
def certify_theta_floors() -> dict:
    """Certify floor(theta^d) with exact Fraction interval arithmetic.

    theta = 7 cos(pi/7)/(1+cos(pi/7)).  Let t = 2 cos(pi/7).  Then
      t^3 - t^2 - 2t + 1 = 0,   t = 2 theta/(7 - theta),
    and substituting gives the cubic
      q(theta) = theta^3 + 7 theta^2 - 49 theta + 49 = 0.
    On [3,4]: q'(x)=3x^2+14x-49 >= q'(3)=20 > 0 and q''(x)=6x+14>0,
    so q is strictly increasing; q(a)<0<q(b) for exact rationals
    a=3317667/1000000, b=3317668/1000000 proves theta in (a,b).
    """
    a = Fraction(3317667, 10 ** 6)
    b = Fraction(3317668, 10 ** 6)

    def q(x: Fraction) -> Fraction:
        return x ** 3 + 7 * x ** 2 - 49 * x + 49

    qa, qb = q(a), q(b)
    qp3 = 3 * 3 * 3 - 49 + 14 * 3  # 3*3^2 + 14*3 - 49 = 20
    certified_root = (qa < 0 < qb) and (qp3 > 0)
    ds = list(range(1, 8))
    claimed = [3, 11, 36, 121, 401, 1333, 4424]
    floors = []
    lower = []
    upper = []
    certs = []
    float_vals = []
    for d in ds:
        lo = a ** d
        hi = b ** d
        flo = lo.numerator // lo.denominator
        fhi = hi.numerator // hi.denominator
        ok = flo == fhi
        floors.append(int(flo))
        lower.append(float(lo))
        upper.append(float(hi))
        certs.append(bool(ok))
        float_vals.append(float(THETA ** d))
    return {
        "theta_definition": THETA_DEFINITION,
        "theta_float64": float(THETA),
        "minimal_polynomial": "q(x) = x^3 + 7*x^2 - 49*x + 49",
        "derivation": (
            "t=2*cos(pi/7) satisfies t^3-t^2-2t+1=0; theta=7t/(t+2); substituting "
            "t=2*theta/(7-theta) and clearing (7-theta)^3 gives 7*theta^3+49*theta^2-343*theta+343=0, "
            "i.e. q(theta)=theta^3+7*theta^2-49*theta+49=0."
        ),
        "root_interval_exact_rationals": {
            "lower": str(a),
            "upper": str(b),
            "q_lower_sign": "-1" if qa < 0 else ("0" if qa == 0 else "+1"),
            "q_upper_sign": "-1" if qb < 0 else ("0" if qb == 0 else "+1"),
            "q_lower_float": float(qa),
            "q_upper_float": float(qb),
            "q_prime_at_3_exact": int(qp3),
            "q_double_prime_positive_on_3_4": True,
            "monotonicity_argument": "q'(3)=20>0 and q''(x)=6x+14>0 on [3,4], so q is strictly increasing there",
            "certified": bool(certified_root),
        },
        "d_values": ds,
        "theta_pow_d_float64": float_vals,
        "rational_lower_float64": lower,
        "rational_upper_float64": upper,
        "per_d_certified": certs,
        "floor_theta_pow_d": floors,
        "claimed_E3_list": claimed,
        "matches_claimed_E3_list": floors == claimed,
        "all_floors_certified": all(certs) and bool(certified_root),
        "method": "exact Fraction powers a^d < theta^d < b^d; floor certified when floor(a^d)==floor(b^d)",
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> int:
    # 1. Canonical records d=4..7 (corrected d=6 M=1118) and old 1109 reference.
    canonical = []
    canonical_sets = {}
    for rec in CANONICAL_RECORDS:
        audit, pts = audit_file(rec, expected={"M": rec["M"]})
        audit["record_id"] = rec["record_id"]
        if "canonical_choice" in rec:
            audit["canonical_choice_note"] = rec["canonical_choice"]
        canonical.append(audit)
        canonical_sets[rec["record_id"]] = frozenset(pts)

    superseded = []
    for rec in SUPERSEDED_RECORDS:
        audit, pts = audit_file(rec, expected={"M": rec["M"]})
        audit["record_id"] = rec["record_id"]
        audit["superseded"] = True
        audit["superseded_by"] = "d6_M1118"
        audit["note"] = (
            "Old d=6 canonical reference M=1109 (seed_d6_1109.txt): still a valid zero-conflict "
            "independent set in C7^{\\boxtimes 6}, but superseded as the d=6 record by M=1118 per SYNC_01 E3."
        )
        superseded.append(audit)

    # 2. M=1118 candidate files and source champions.
    candidate_audits = []
    candidate_pts = {}
    for desc in CANDIDATE_1118:
        audit, pts = audit_file(desc, expected={"M": 1118})
        candidate_audits.append(audit)
        candidate_pts[desc["name"]] = frozenset(pts)

    source_audits = []
    source_pts = {}
    for desc in SOURCE_CHAMPIONS:
        audit, pts = audit_file(desc, expected={"M": 1118})
        src_set = frozenset(pts)
        source_pts[desc["name"]] = src_set
        audit["corresponding_txt"] = desc["corresponding_txt"]
        audit["point_set_equals_corresponding_txt"] = (
            src_set == candidate_pts[desc["corresponding_txt"]]
        )
        audit["all_checks_passed"] = bool(
            audit["all_checks_passed"] and audit["point_set_equals_corresponding_txt"]
        )
        source_audits.append(audit)

    # 3. Identify distinct point sets among listed candidate files.
    A_name = "d6_stage25_1118.txt"
    B_name = "d6_stage25_1118_cycle2.txt"
    A_set = candidate_pts[A_name]
    B_set = candidate_pts[B_name]
    assert A_set != B_set, "expected the two listed 1118 codes to be distinct"
    set_id_by_name = {}
    for desc in CANDIDATE_1118:
        nm = desc["name"]
        if candidate_pts[nm] == A_set:
            set_id_by_name[nm] = "A_chiral_1118"
        elif candidate_pts[nm] == B_set:
            set_id_by_name[nm] = "B_cycle2_1118"
        else:
            set_id_by_name[nm] = "other_distinct_1118_set"
    for audit in candidate_audits:
        audit["point_set_id"] = set_id_by_name[audit["name"]]

    distinct_sets = {}
    for nm, s in candidate_pts.items():
        distinct_sets.setdefault(s, []).append(nm)
    A_files = sorted(distinct_sets[A_set])
    B_files = sorted(distinct_sets[B_set])

    def sorted_set_sha(s):
        return hashlib.sha256(
            "\n".join(" ".join(map(str, p)) for p in sorted(s)).encode("utf-8")
        ).hexdigest()

    point_sets = {
        "A_chiral_1118": {
            "size": len(A_set),
            "files_with_this_point_set": A_files,
            "sorted_point_set_sha256": sorted_set_sha(A_set),
            "description": "chiral / sprint25 1118-set: d6_stage25_1118.txt, d6_stage25_sprint25_1118.txt, d6_chiral_1118_champion.json (identical ordered lists); also top-level vertices of d6_sprint25_champion.json",
        },
        "B_cycle2_1118": {
            "size": len(B_set),
            "files_with_this_point_set": B_files,
            "sorted_point_set_sha256": sorted_set_sha(B_set),
            "description": "cycle2 1118-set: d6_stage25_1118_cycle2.txt; also top-level vertices of d6_cycle2_champion.json",
        },
    }

    # Pairwise comparisons among the four listed candidate files.
    listed_names = [x["name"] for x in CANDIDATE_1118]
    pairwise = []
    for i in range(len(listed_names)):
        for j in range(i + 1, len(listed_names)):
            a, b = listed_names[i], listed_names[j]
            sa, sb = candidate_pts[a], candidate_pts[b]
            inter = len(sa & sb)
            union = len(sa | sb)
            pairwise.append(
                {
                    "file_a": a,
                    "file_b": b,
                    "set_a": set_id_by_name[a],
                    "set_b": set_id_by_name[b],
                    "intersection_size": inter,
                    "union_size": union,
                    "equal_point_sets": sa == sb,
                    "only_in_a": len(sa - sb),
                    "only_in_b": len(sb - sa),
                    "jaccard_float64": (inter / union) if union else None,
                }
            )

    AB = next(
        p
        for p in pairwise
        if {p["file_a"], p["file_b"]} == {A_name, B_name}
    )
    inter_AB = AB["intersection_size"]
    union_AB = AB["union_size"]
    rate_1118 = float(1118 ** (1.0 / 6.0))
    stored_rate = None
    for audit in candidate_audits + source_audits:
        hdr = audit.get("parsing", {}).get("header_scalar_fields", {})
        if "rate" in hdr:
            stored_rate = hdr["rate"]
            break
    two_distinct = len(distinct_sets) == 2
    both_independent = all(
        candidate_pts[nm] in (A_set, B_set) for nm in listed_names
    ) and all(
        a["exact_integer_autocorrelation"]["independent"]
        and a["exact_integer_autocorrelation"]["adjacent_unordered_pairs"] == 0
        for a in candidate_audits
    )

    sync_checks = {
        "source": "SYNC_01.md section 3 E3; SYNC_01.json impossibility_theorems[2]; MASTER_OBSTRUCTION_MAP_APPEND_01.md E3",
        "claimed_d6_record_M": 1118,
        "claimed_old_M": 1109,
        "observed_canonical_d6_record_M": 1118,
        "observed_old_M": 1109,
        "d6_corrected_to_1118": 1118 != 1109,
        "claimed_two_distinct_size_1118_zero_conflict_sets": True,
        "observed_distinct_point_sets_among_four_listed_files": len(distinct_sets),
        "observed_two_distinct_point_sets": two_distinct,
        "both_distinct_sets_zero_adjacent_pairs": both_independent,
        "claimed_intersection": 718,
        "observed_intersection_A_vs_B": inter_AB,
        "intersection_matches_718": inter_AB == 718,
        "claimed_union": 1518,
        "observed_union_A_vs_B": union_AB,
        "union_matches_1518": union_AB == 1518,
        "observed_only_in_A": AB["only_in_a"],
        "observed_only_in_B": AB["only_in_b"],
        "claimed_rate": 3.2216149645731527,
        "observed_1118_pow_1_over_6": rate_1118,
        "stored_json_header_rate": stored_rate,
        "rate_matches_claimed": rate_1118 == 3.2216149645731527,
        "stored_rate_matches_observed": stored_rate == rate_1118,
        "note": (
            "Among the four listed M=1118 files there are exactly TWO distinct point sets: "
            "the chiral set (A) is carried identically by d6_stage25_1118.txt, "
            "d6_stage25_sprint25_1118.txt and d6_chiral_1118_champion.json; the cycle2 set (B) "
            "is carried by d6_stage25_1118_cycle2.txt. Source champion JSONs confirm the txt "
            "extractions (cycle2 champion -> B; sprint25 champion -> A). A and B share 718 points, "
            "so |A union B| = 1118 + 1118 - 718 = 1518 and each has 400 points outside the other."
        ),
    }
    sync_checks["all_claims_verified"] = bool(
        sync_checks["observed_canonical_d6_record_M"] == 1118
        and sync_checks["observed_old_M"] == 1109
        and sync_checks["observed_two_distinct_point_sets"]
        and sync_checks["both_distinct_sets_zero_adjacent_pairs"]
        and sync_checks["intersection_matches_718"]
        and sync_checks["union_matches_1518"]
        and sync_checks["rate_matches_claimed"]
        and sync_checks["stored_rate_matches_observed"]
    )

    # 4. Exact rational floor certification.
    floors = certify_theta_floors()
    floor_by_d = dict(zip(floors["d_values"], floors["floor_theta_pow_d"]))

    # 5. Corrected benchmark object (written to corrected_benchmark.json and embedded in stdout).
    canonical_table = []
    for audit in canonical:
        canonical_table.append(
            {
                "record_id": audit["record_id"],
                "d": audit["d"],
                "M": audit["M"],
                "floor_theta_pow_d": floor_by_d[audit["d"]],
                "file_path_repo_relative": audit["file_path_repo_relative"],
                "file_path_campaign_relative": audit["file_path_campaign_relative"],
                "file_path_absolute": audit["file_path_absolute"],
                "sha256": audit["sha256"],
                "file_size_bytes": audit["file_size_bytes"],
                "M_pow_1_over_d": audit["M_pow_1_over_d"],
                "M_over_theta_pow_d": audit["M_over_theta_pow_d"],
                "theta_c7_vartheta": audit["theta_c7_vartheta"],
                "coordinates": audit["coordinates"],
                "unique_points": audit["unique_points"],
                "duplicate_points": audit["duplicate_points"],
                "ordered_coordinate_list_sha256": audit["ordered_coordinate_list_sha256"],
                "sorted_point_set_sha256": audit["sorted_point_set_sha256"],
                "exact_integer_autocorrelation": audit["exact_integer_autocorrelation"],
                "fft_autocorrelation_check": audit["fft_autocorrelation_check"],
                "parseval_check": audit["parseval_check"],
                "checks": audit["checks"],
                "all_checks_passed": audit["all_checks_passed"],
            }
        )
        if audit["record_id"] == "d6_M1118":
            canonical_table[-1]["canonical_choice_note"] = audit.get("canonical_choice_note")
            canonical_table[-1]["equivalent_point_set_files"] = [
                {
                    "name": a["name"],
                    "file_path_repo_relative": a["file_path_repo_relative"],
                    "sha256": a["sha256"],
                    "point_set_id": a["point_set_id"],
                    "ordered_lists_identical_to_canonical_txt": (
                        a["ordered_coordinate_list_sha256"]
                        == next(x for x in candidate_audits if x["name"] == A_name)[
                            "ordered_coordinate_list_sha256"
                        ]
                    ),
                }
                for a in candidate_audits
                if a["name"] != B_name
            ]
            canonical_table[-1]["distinct_alternative_size_1118_code"] = {
                "name": B_name,
                "file_path_repo_relative": next(
                    x["file_path_repo_relative"] for x in candidate_audits if x["name"] == B_name
                ),
                "sha256": next(x["sha256"] for x in candidate_audits if x["name"] == B_name),
                "point_set_id": "B_cycle2_1118",
                "independent": True,
                "adjacent_unordered_pairs": 0,
                "intersection_with_canonical": inter_AB,
                "union_with_canonical": union_AB,
            }

    superseded_table = []
    for audit in superseded:
        superseded_table.append(
            {
                "record_id": audit["record_id"],
                "d": audit["d"],
                "M": audit["M"],
                "status": "superseded_reference",
                "superseded_by": "d6_M1118",
                "floor_theta_pow_d": floor_by_d[audit["d"]],
                "file_path_repo_relative": audit["file_path_repo_relative"],
                "file_path_absolute": audit["file_path_absolute"],
                "sha256": audit["sha256"],
                "file_size_bytes": audit["file_size_bytes"],
                "M_pow_1_over_d": audit["M_pow_1_over_d"],
                "M_over_theta_pow_d": audit["M_over_theta_pow_d"],
                "coordinates": audit["coordinates"],
                "unique_points": audit["unique_points"],
                "duplicate_points": audit["duplicate_points"],
                "exact_integer_autocorrelation": audit["exact_integer_autocorrelation"],
                "fft_autocorrelation_check": audit["fft_autocorrelation_check"],
                "parseval_check": audit["parseval_check"],
                "checks": audit["checks"],
                "all_checks_passed": audit["all_checks_passed"],
                "note": audit["note"],
            }
        )

    corrected_benchmark = {
        "schema": "t4-globald-corrected-benchmark-v1",
        "agent": "p3-w01",
        "pod": "pod3_globald",
        "workstream": "t4_globald",
        "subteam": "provenance",
        "status": "computer-assisted (exact arithmetic)",
        "finite_level_only": True,
        "warning": (
            "Finite-level record-code provenance/independence audit only. These are lower-bound "
            "benchmark codes, NOT Theta(C7) upper bounds; no corridor movement is claimed. "
            "M^(1/d), M/vartheta(C7)^d, FFT residuals and Parseval residuals are floating-point "
            "finite-level quantities; uniqueness, coordinate range, adjacency counts and the "
            "floor interval certificates are exact."
        ),
        "theta_c7_vartheta": float(THETA),
        "theta_definition": THETA_DEFINITION,
        "correction_summary": {
            "old_canonical_table_d_M": [[4, 108], [5, 367], [6, 1109], [7, 3670], [7, 3686]],
            "corrected_canonical_table_d_M": [[4, 108], [5, 367], [6, 1118], [7, 3670], [7, 3686]],
            "change": "d=6 record M=1109 -> M=1118; other four records unchanged. Old M=1109 kept below as superseded reference.",
            "authority": "SYNC_01.md section 3 E3 / SYNC_01.json / MASTER_OBSTRUCTION_MAP_APPEND_01.md",
        },
        "canonical_table": canonical_table,
        "superseded_reference": superseded_table,
        "theta_power_floors": floors,
        "sync_01_claims_check": sync_checks,
        "M1118_files": {
            "listed_candidate_file_audits": candidate_audits,
            "source_champion_file_audits": source_audits,
            "distinct_point_sets_among_listed_files": point_sets,
            "pairwise_comparisons_among_listed_files": pairwise,
        },
    }

    # 6. Write corrected_benchmark.json next to script (deterministic).
    benchmark_path = OUT_DIR / "corrected_benchmark.json"
    benchmark_path.write_text(json.dumps(corrected_benchmark, indent=2) + "\n", encoding="utf-8")

    # 7. Full stdout report.
    all_canonical_ok = all(a["all_checks_passed"] for a in canonical)
    all_superseded_ok = all(a["all_checks_passed"] for a in superseded)
    all_candidates_ok = all(a["all_checks_passed"] for a in candidate_audits)
    all_source_ok = all(a["all_checks_passed"] for a in source_audits)
    all_ok = bool(
        all_canonical_ok
        and all_superseded_ok
        and all_candidates_ok
        and all_source_ok
        and sync_checks["all_claims_verified"]
        and floors["all_floors_certified"]
        and floors["matches_claimed_E3_list"]
    )
    report = {
        "schema": "t4-globald-p3-w01-corrected-benchmark-audit-v1",
        "agent": "p3-w01",
        "pod": "pod3_globald",
        "workstream": "t4_globald",
        "subteam": "provenance",
        "status": "computer-assisted (exact arithmetic)",
        "finite_level_only": True,
        "claim_label": (
            "Finite-level corrected-benchmark provenance and independence audit: canonical d=6 "
            "record is M=1118 (two distinct zero-conflict 1118 codes, intersection 718, union "
            "1518, rate 3.2216149645731527); old M=1109 kept as superseded reference. No "
            "Theta(C7) bound and no corridor movement."
        ),
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "float_precision": "IEEE-754 float64 for FFT/Parseval/root/theta ratios; adjacency, "
            "uniqueness, coordinate-domain checks and floor(theta^d) interval certificates are exact",
        },
        "prior_art_round2_queries": PRIOR_ART_ROUND2_QUERIES,
        "corrected_benchmark": corrected_benchmark,
        "summary": {
            "n_canonical_records": len(canonical),
            "n_superseded_records": len(superseded),
            "n_listed_1118_candidate_files": len(candidate_audits),
            "n_source_champion_files": len(source_audits),
            "all_canonical_checks_passed": all_canonical_ok,
            "all_superseded_checks_passed": all_superseded_ok,
            "all_listed_1118_candidate_checks_passed": all_candidates_ok,
            "all_source_champion_checks_passed": all_source_ok,
            "sync_01_all_claims_verified": sync_checks["all_claims_verified"],
            "theta_power_floors_certified": floors["all_floors_certified"],
            "theta_power_floors_match_E3": floors["matches_claimed_E3_list"],
            "all_checks_passed": all_ok,
            "canonical_d6_M": 1118,
            "superseded_d6_M": 1109,
            "distinct_1118_point_sets": len(distinct_sets),
            "intersection_1118_sets": inter_AB,
            "union_1118_sets": union_AB,
            "rate_1118_pow_1_over_6": rate_1118,
            "floor_theta_pow_d": floors["floor_theta_pow_d"],
            "corrected_benchmark_file": str(benchmark_path),
            "finite_level_warning": (
                "Lower-bound record codes only; not upper bounds; not a Theta(C7) bound; "
                "no corridor movement."
            ),
        },
    }
    print(json.dumps(report, indent=2))
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
