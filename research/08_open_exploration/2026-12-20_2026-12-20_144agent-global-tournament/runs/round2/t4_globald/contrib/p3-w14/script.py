#!/usr/bin/env python3
"""p3-w14 Round-2 T-4 independent zero-shared-code verification.

Own implementation (no teammate imports):
  1. parse/verify the corrected d=6 M=1118 records and the full corrected
     benchmark (d4 M=108, d5 M=367, d6 M=1118 x2, d7 M=3670/M=3686);
  2. exact integer independence audit over all 3^d shifts + float64 FFT
     autocorrelation and Parseval checks;
  3. independent float64 Fourier diagnostics (max non-principal |xhat|/M,
     b=1 mass, L4/L6, entropy, heavy modes F7 rank);
  4. compare with the lead corrected benchmark and teammate outputs;
  5. rerun any T-4 candidate evaluator fresh and rerun the current frozen
     checks/verify_candidate.py (v7) against it, comparing shipped records.

Writes only inside this script's directory: verification.json plus captured
fresh candidate artifacts. Prints the same verification object to stdout.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import subprocess
import sys
import time
from datetime import datetime, timezone
from itertools import product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
REPO = CAMPAIGN.parents[2]
VERIFY = CAMPAIGN / "checks" / "verify_candidate.py"
ENV = dict(os.environ)
ENV["CUDA_VISIBLE_DEVICES"] = ""
ENV["PYTHONDONTWRITEBYTECODE"] = "1"

THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_json(path: Path):
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def get_path(obj, dotted: str):
    cur = obj
    for part in dotted.split("."):
        cur = cur[part]
    return cur


def f7_rank(rows, d: int) -> int:
    mat = [[int(v) % 7 for v in row] for row in rows]
    rank = 0
    col = 0
    while mat and col < d:
        piv = None
        for i in range(rank, len(mat)):
            if mat[i][col] % 7 != 0:
                piv = i
                break
        if piv is None:
            col += 1
            continue
        mat[rank], mat[piv] = mat[piv], mat[rank]
        inv = pow(int(mat[rank][col]) % 7, -1, 7)
        mat[rank] = [(v * inv) % 7 for v in mat[rank]]
        for i in range(len(mat)):
            if i != rank and mat[i][col] % 7 != 0:
                f = int(mat[i][col]) % 7
                mat[i] = [(mat[i][j] - f * mat[rank][j]) % 7 for j in range(d)]
        rank += 1
        col += 1
    return rank


def load_txt(path: Path, d: int):
    raw = path.read_bytes()
    text = raw.decode("utf-8")
    pts = []
    comments = []
    blank_lines = 0
    bad_lines = []
    for lineno, line in enumerate(text.splitlines(), 1):
        s = line.strip()
        if not s:
            blank_lines += 1
            continue
        if s.startswith("#"):
            comments.append(s)
            continue
        toks = s.split()
        if len(toks) != d:
            bad_lines.append({"line": lineno, "reason": f"width {len(toks)} != {d}"})
            continue
        try:
            pts.append(tuple(int(t) for t in toks))
        except ValueError:
            bad_lines.append({"line": lineno, "reason": "non-integer token"})
    meta = {
        "format": "txt (blank lines skipped; lines starting with '#' are comments; one d-tuple per data line)",
        "bytes": len(raw),
        "sha256": sha256_bytes(raw),
        "comment_lines": comments,
        "comment_line_count": len(comments),
        "blank_line_count": blank_lines,
        "bad_lines": bad_lines,
        "data_rows": len(pts),
    }
    return pts, meta


def load_json_vertices(path: Path):
    raw = path.read_bytes()
    obj = json.loads(raw.decode("utf-8"))
    d = int(obj["d"])
    declared_size = int(obj["size"])
    vertices = obj["vertices"]
    pts = []
    for v in vertices:
        if len(v) != d:
            raise ValueError(f"{path}: vertex width {len(v)} != d={d}")
        pts.append(tuple(int(q) for q in v))
    meta = {
        "format": "json (vertices list, d, size)",
        "bytes": len(raw),
        "sha256": sha256_bytes(raw),
        "json_declared_d": d,
        "json_declared_size": declared_size,
        "json_rate": obj.get("rate"),
        "json_top_keys": sorted(obj.keys()),
        "vertex_rows": len(pts),
    }
    return pts, meta


# ---------------------------------------------------------------------------
# Authoritative inputs (repo/campaign paths only; never teammate code)
# ---------------------------------------------------------------------------

RECORD_SPECS = [
    {
        "name": "M108_d4",
        "d": 4,
        "M": 108,
        "kind": "txt",
        "repo_rel": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
        "expected_sha256": "fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20",
        "canonical": True,
    },
    {
        "name": "M367_d5",
        "d": 5,
        "M": 367,
        "kind": "txt",
        "repo_rel": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
        "expected_sha256": "d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0",
        "canonical": True,
    },
    {
        "name": "M1118_d6",
        "d": 6,
        "M": 1118,
        "kind": "txt",
        "campaign_rel": "runs/round1/pod4_witness/data/d6_stage25_1118.txt",
        "expected_sha256": "44dc88356a469f9d3829aad93734e65957ea197ee9f90c79b7a80dadb5d8726a",
        "canonical": True,
    },
    {
        "name": "M1118_d6_cycle2",
        "d": 6,
        "M": 1118,
        "kind": "txt",
        "campaign_rel": "runs/round1/pod4_witness/data/d6_stage25_1118_cycle2.txt",
        "expected_sha256": "e66ea0589dfadf592716546e4eef0456afe2bedc4a800e48ce3e61b84f11d1bb",
        "canonical": False,
    },
    {
        "name": "M1118_d6_sprint25",
        "d": 6,
        "M": 1118,
        "kind": "txt",
        "campaign_rel": "runs/round1/pod4_witness/data/d6_stage25_sprint25_1118.txt",
        "expected_sha256": "24459b31ee222897caffa018c8c7d4a22eb94d932d0aad0bb7e06292a838a0f6",
        "canonical": False,
    },
    {
        "name": "M1118_d6_chiral_json",
        "d": 6,
        "M": 1118,
        "kind": "json",
        "repo_rel": "research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json",
        "expected_sha256": "0bbc6ad02148589e198b0d58ecbaa5912d73daea84aa07d16ff46ed20020d8f8",
        "canonical": False,
    },
    {
        "name": "M3670_d7",
        "d": 7,
        "M": 3670,
        "kind": "json",
        "repo_rel": "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json",
        "expected_sha256": "6c167dea3c1d0bfebbe01b0074cb7c25dfac0f5344702f63474f36fe9559d806",
        "canonical": True,
    },
    {
        "name": "M3686_d7",
        "d": 7,
        "M": 3686,
        "kind": "txt",
        "repo_rel": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
        "expected_sha256": "a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a",
        "canonical": True,
    },
    {
        "name": "M1109_d6_superseded",
        "d": 6,
        "M": 1109,
        "kind": "txt",
        "repo_rel": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt",
        "expected_sha256": "57cf1b4d244de1117ba5e1c46ac1ced2e839175d3ebd29dd2f623a719681e714",
        "canonical": False,
    },
]


def record_path(spec) -> Path:
    if "repo_rel" in spec:
        return REPO / spec["repo_rel"]
    return CAMPAIGN / spec["campaign_rel"]


def rel_to_repo(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(REPO.resolve()))
    except ValueError:
        return str(path.resolve())


def analyze_record(spec) -> tuple[dict, list[tuple[int, ...]]]:
    d = int(spec["d"])
    M_expected = int(spec["M"])
    path = record_path(spec)
    if spec["kind"] == "txt":
        pts, meta = load_txt(path, d)
    else:
        pts, meta = load_json_vertices(path)

    sha = meta["sha256"]
    M = len(pts)
    unique = len(set(pts))
    duplicates = M - unique
    coords_flat = [q for v in pts for q in v]
    out_of_range = sum(1 for q in coords_flat if not (0 <= q <= 6))
    coord_ok = out_of_range == 0

    arr = np.array(pts, dtype=np.int64).reshape(M, d)
    powers = (7 ** np.arange(d, dtype=np.int64))
    codes = (arr * powers).sum(axis=1)
    n = 7 ** d
    member = np.zeros(n, dtype=bool)
    member[codes] = True

    # Exact integer autocorrelation r(e) = sum_a 1_I(a + e mod 7) over all
    # shifts e in {0,+1,-1}^d mod 7.  This is the exact independence audit.
    shifts = list(product((0, 1, 6), repeat=d))
    exact_counts = []
    for e in shifts:
        earr = np.array(e, dtype=np.int64)
        nbr_codes = (((arr + earr) % 7) * powers).sum(axis=1)
        exact_counts.append(int(member[nbr_codes].sum()))
    zero_index = shifts.index((0,) * d)
    total_counts = int(sum(exact_counts))
    zero_count = exact_counts[zero_index]
    nonzero_sum = total_counts - zero_count
    nonzero_counts = [c for i, c in enumerate(exact_counts) if i != zero_index]
    max_nonzero_shift_count = max(nonzero_counts) if nonzero_counts else 0
    adjacent_pairs = (total_counts - M) // 2
    independent_exact = (total_counts == M) and (max_nonzero_shift_count == 0)

    # Indicator and unnormalised DFT.
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    absxh = np.abs(xh)
    a2 = absxh * absxh
    tot2 = float(a2.sum())
    expected_nM = float(n * M)
    parseval_signed = tot2 / expected_nM - 1.0
    parseval_rel = abs(parseval_signed)
    parseval_abs_err = abs(tot2 - expected_nM)
    dc_value = float(absxh[(0,) * d])
    r = np.fft.ifftn(a2).real

    max_round_resid_3d = 0.0
    noninteger_cells = 0
    fft_vs_exact_mismatches = 0
    for e, c_exact in zip(shifts, exact_counts):
        val = float(r[e])
        rv = int(round(val))
        resid = abs(val - rv)
        if resid > max_round_resid_3d:
            max_round_resid_3d = resid
        if resid > 1e-6:
            noninteger_cells += 1
        if rv != c_exact:
            fft_vs_exact_mismatches += 1
    rounded_all = np.rint(r)
    rounded_all_sum = int(rounded_all.sum())
    rounded_all_minus_M2 = rounded_all_sum - M * M
    resid_all = np.abs(r - rounded_all)
    max_round_resid_all = float(resid_all.max())

    # Global non-principal L-infinity Fourier bias.
    flat_abs = np.abs(xh).ravel().copy()
    flat_abs[0] = -1.0
    argmax_flat = int(np.argmax(flat_abs))
    argmax_mode = tuple(int(q) for q in np.unravel_index(argmax_flat, (7,) * d))
    max_bias = float(flat_abs[argmax_flat] / float(M))

    # b(chi) = number of coordinates in {3,4} (= +-3).
    b = np.zeros((7,) * d, dtype=np.int8)
    for axis in range(d):
        shp = [1] * d
        shp[axis] = 7
        coord = np.arange(7, dtype=np.int8).reshape(shp)
        b += ((coord == 3) | (coord == 4)).astype(np.int8)

    a2_nonp = a2.copy()
    a2_nonp[(0,) * d] = 0.0
    np2 = float(a2_nonp.sum())
    p = a2_nonp / np2
    H = float(-(p * np.log(p + 1e-300)).sum())
    spec_entropy_deficit = (math.log(n - 1) - H) / d
    spec_entropy_deficit_total = math.log(n - 1) - H
    heavy = (b == 1) & (absxh / float(M) >= 0.25)
    heavy_modes = sorted(tuple(int(q) for q in row) for row in np.argwhere(heavy))
    heavy_count = len(heavy_modes)
    heavy_rank = f7_rank(heavy_modes, d)
    b1_mass_nonp = float(a2[b == 1].sum() / np2)
    b0_nonp_mass = float((a2[b == 0].sum() - M * M) / np2)
    l4_nonp = float((a2_nonp ** 2).sum() / (M ** 4))
    sixth_nonp = float((a2_nonp ** 3).sum() / (M ** 6))

    # Independent Shearer/Bregman total-correlation diagnostic for the
    # T4-SHEARER-TC-1118 metric: U = X - V with X uniform on I and
    # V uniform on {0,1}^d independent.  q_{U_j}(u) = (n_j(u)+n_j(u+1))/(2M).
    H_U_i = []
    for axis in range(d):
        counts = np.bincount(arr[:, axis], minlength=7).astype(np.float64)
        q = (counts + np.roll(counts, -1)) / (2.0 * float(M))
        H_i = float(-(q * np.log(q + 1e-300)).sum())
        H_U_i.append(H_i)
    H_U_exact = math.log(float(M)) + d * math.log(2.0)
    TC_ours = float(sum(H_U_i) - H_U_exact)
    tau_ours = float(TC_ours / d)

    stats = {
        "M_root": float(M ** (1.0 / d)),
        "M_over_theta_d": float(M / (THETA ** d)),
        "floor_theta_d": int(math.floor(THETA ** d)),
        "parseval_rel": float(parseval_rel),
        "parseval_signed_rel": float(parseval_signed),
        "max_nonprincipal_abs_xhat_over_M": max_bias,
        "argmax_nonprincipal_mode": list(argmax_mode),
        "b1_mass_nonprincipal": b1_mass_nonp,
        "b0_mass_nonprincipal": b0_nonp_mass,
        "l4_nonprincipal": l4_nonp,
        "sixth_nonprincipal": sixth_nonp,
        "spec_entropy_deficit": float(spec_entropy_deficit),
        "spec_entropy_deficit_total": float(spec_entropy_deficit_total),
        "heavy_b1_count": heavy_count,
        "heavy_b1_f7_rank": heavy_rank,
        "heavy_b1_modes": [list(t) for t in heavy_modes],
        "size_entropy_deficit": float(math.log(7.0) - math.log(M) / d),
        "H_nats": H,
        "num_nonprincipal_modes": int(n - 1),
        "num_positive_probability_modes": int((a2_nonp > 0).sum()),
        "shearer_H_U_i": H_U_i,
        "shearer_H_U_log_M_plus_d_log2": float(H_U_exact),
        "shearer_total_correlation": TC_ours,
        "shearer_bregman_tau_tc_per_coord": tau_ours,
    }

    rec = {
        "name": spec["name"],
        "canonical": bool(spec["canonical"]),
        "d": d,
        "M": M,
        "M_expected": M_expected,
        "M_matches_expected": M == M_expected,
        "source_path_repo_relative": rel_to_repo(path),
        "sha256": sha,
        "expected_sha256": spec.get("expected_sha256"),
        "sha256_matches_expected": sha == spec.get("expected_sha256"),
        "parsing": meta,
        "coordinates": {
            "all_integers_in_0_to_6": coord_ok,
            "out_of_range_count": int(out_of_range),
            "min": int(min(coords_flat)) if coords_flat else None,
            "max": int(max(coords_flat)) if coords_flat else None,
            "total_values": len(coords_flat),
        },
        "uniqueness": {
            "rows": M,
            "unique_points": unique,
            "duplicate_points": duplicates,
            "unique_equals_M": unique == M,
        },
        "exact_integer_autocorrelation": {
            "method": "exact int64 base-7 neighbour membership over all 3^d shifts in {0,+1,-1}^d mod 7",
            "shift_cells_checked": len(shifts),
            "zero_shift_count": int(zero_count),
            "nonzero_directed_adjacent_sum": int(nonzero_sum),
            "adjacent_unordered_pairs": int(adjacent_pairs),
            "max_nonzero_shift_count": int(max_nonzero_shift_count),
            "independent": bool(independent_exact),
        },
        "fft_autocorrelation": {
            "method": "float64 fftn/ifftn of indicator; r(e)=ifftn(|xhat|^2).real at all 3^d shifts",
            "shift_cells_checked": len(shifts),
            "max_rounding_residual_over_3d_shifts": max_round_resid_3d,
            "max_rounding_residual_over_all_7d_cells": max_round_resid_all,
            "noninteger_cells_over_3d_shifts": int(noninteger_cells),
            "rounded_vs_exact_integer_mismatches": int(fft_vs_exact_mismatches),
            "rounded_all_cells_sum": int(rounded_all_sum),
            "M_squared": int(M * M),
            "rounded_all_cells_sum_minus_M_squared": int(rounded_all_minus_M2),
            "fft_adjacent_unordered_pairs": int((sum(int(round(float(r[e]))) for e in shifts) - M) // 2),
        },
        "parseval": {
            "sum_abs_xhat_squared": tot2,
            "expected_7d_times_M": expected_nM,
            "signed_relative_error": float(parseval_signed),
            "absolute_relative_error": float(parseval_rel),
            "absolute_error": float(parseval_abs_err),
            "DC_abs_xhat": dc_value,
        },
        "biases": {
            "max_nonprincipal_abs_xhat_over_M": max_bias,
            "argmax_nonprincipal_mode": list(argmax_mode),
        },
        "stats": stats,
    }
    limits = []
    if not rec["sha256_matches_expected"]:
        limits.append("sha256 does not match expected")
    if not rec["M_matches_expected"]:
        limits.append("M does not match expected")
    if not coord_ok:
        limits.append("coordinates outside 0..6")
    if duplicates:
        limits.append("duplicate points")
    if not independent_exact:
        limits.append("not independent")
    if parseval_rel > 1e-6:
        limits.append("parseval relative error too large")
    if noninteger_cells or fft_vs_exact_mismatches:
        limits.append("FFT autocorrelation mismatch")
    rec["all_checks_passed"] = len(limits) == 0
    rec["check_failures"] = limits
    return rec, pts


# ---------------------------------------------------------------------------
# Comparisons with lead + teammate artifacts
# ---------------------------------------------------------------------------

def new_cmp(label: str, ref_path: Path, ref_kind: str):
    return {
        "reference": label,
        "reference_path": rel_to_repo(ref_path),
        "reference_kind": ref_kind,
        "records_compared": [],
        "float_fields_compared": 0,
        "exact_fields_compared": 0,
        "max_abs_float_discrepancy": 0.0,
        "max_abs_float_field": None,
        "max_abs_float_record": None,
        "float_diffs": [],
        "exact_mismatches": [],
    }


def cmp_float(cmp: dict, ours_name: str, field: str, ours: float, theirs: float):
    if theirs is None or not isinstance(theirs, (int, float)) or isinstance(theirs, bool):
        return
    diff = abs(float(ours) - float(theirs))
    cmp["float_fields_compared"] += 1
    entry = {
        "record": ours_name,
        "field": field,
        "ours": float(ours),
        "reference": float(theirs),
        "abs_diff": float(diff),
    }
    cmp["float_diffs"].append(entry)
    if diff > cmp["max_abs_float_discrepancy"]:
        cmp["max_abs_float_discrepancy"] = float(diff)
        cmp["max_abs_float_field"] = field
        cmp["max_abs_float_record"] = ours_name


def cmp_exact(cmp: dict, ours_name: str, field: str, ours, theirs):
    cmp["exact_fields_compared"] += 1
    if ours != theirs:
        cmp["exact_mismatches"].append(
            {"record": ours_name, "field": field, "ours": ours, "reference": theirs}
        )


def compare_lead(records: dict) -> dict:
    path = CAMPAIGN / "runs/round2/pod3_globald/lead_corrected_benchmark.json"
    lead = read_json(path)
    cmp = new_cmp("lead_corrected_benchmark.json", path, "lead benchmark (JSON list)")
    lead_map = {r["name"]: r for r in lead}
    ours_names = ["M108_d4", "M367_d5", "M1118_d6", "M3670_d7", "M3686_d7"]
    exact_fields = [
        "d", "M", "independent", "adjacent_pairs", "floor_theta_d",
        "heavy_b1_count", "heavy_b1_f7_rank",
    ]
    float_fields = [
        "M_root", "M_over_theta_d", "parseval_rel",
        "max_nonprincipal_abs_xhat_over_M", "b1_mass_nonprincipal",
        "l4_nonprincipal", "sixth_nonprincipal", "spec_entropy_deficit",
        "size_entropy_deficit",
    ]
    for name in ours_names:
        rec = records[name]
        ref = lead_map[name]
        cmp["records_compared"].append(name)
        for f in exact_fields:
            ours = rec["exact_integer_autocorrelation"]["independent"] if f == "independent" else (
                rec["exact_integer_autocorrelation"]["adjacent_unordered_pairs"] if f == "adjacent_pairs" else (
                    rec["stats"].get(f, rec.get(f))
                )
            )
            cmp_exact(cmp, name, f, ours, ref.get(f))
        for f in float_fields:
            ours = rec["parseval"]["absolute_relative_error"] if f == "parseval_rel" else rec["stats"][f]
            cmp_float(cmp, name, f, ours, ref.get(f))
    cmp["all_exact_match"] = len(cmp["exact_mismatches"]) == 0
    cmp["all_floats_within_1e-9"] = cmp["max_abs_float_discrepancy"] <= 1e-9
    return cmp


def compare_p3_w01(records: dict) -> dict:
    path = CAMPAIGN / "runs/round2/t4_globald/contrib/p3-w01/corrected_benchmark.json"
    obj = read_json(path)
    rows = {r["record_id"]: r for r in obj["canonical_table"]}
    cmp = new_cmp("p3-w01 corrected_benchmark.json", path, "teammate provenance/independence table")
    mapping = {
        "M108_d4": "d4_M108",
        "M367_d5": "d5_M367",
        "M1118_d6": "d6_M1118",
        "M3670_d7": "d7_M3670",
        "M3686_d7": "d7_M3686",
    }
    for name, rid in mapping.items():
        rec = records[name]
        ref = rows[rid]
        cmp["records_compared"].append(name)
        cmp_exact(cmp, name, "d", rec["d"], ref["d"])
        cmp_exact(cmp, name, "M", rec["M"], ref["M"])
        cmp_exact(cmp, name, "sha256", rec["sha256"], ref["sha256"])
        cmp_exact(cmp, name, "unique_points", rec["uniqueness"]["unique_points"], ref["unique_points"])
        cmp_exact(cmp, name, "duplicate_points", rec["uniqueness"]["duplicate_points"], ref["duplicate_points"])
        cmp_exact(cmp, name, "out_of_range_count", rec["coordinates"]["out_of_range_count"], ref["coordinates"]["out_of_range_count"])
        cmp_exact(cmp, name, "exact_adjacent_unordered_pairs",
                  rec["exact_integer_autocorrelation"]["adjacent_unordered_pairs"],
                  ref["exact_integer_autocorrelation"]["adjacent_unordered_pairs"])
        cmp_exact(cmp, name, "fft_rounded_vs_exact_mismatches",
                  rec["fft_autocorrelation"]["rounded_vs_exact_integer_mismatches"],
                  ref["fft_autocorrelation_check"]["rounded_vs_exact_integer_mismatches"])
        cmp_exact(cmp, name, "parseval_passed", rec["parseval"]["absolute_relative_error"] <= 1e-9,
                  ref["parseval_check"]["passed"])
        cmp_exact(cmp, name, "all_checks_passed", rec["all_checks_passed"], ref["all_checks_passed"])
        cmp_float(cmp, name, "M_pow_1_over_d", rec["stats"]["M_root"], ref["M_pow_1_over_d"])
        cmp_float(cmp, name, "M_over_theta_pow_d", rec["stats"]["M_over_theta_d"], ref["M_over_theta_pow_d"])
        cmp_float(cmp, name, "parseval_relative_error",
                  rec["parseval"]["absolute_relative_error"], ref["parseval_check"]["relative_error"])
        cmp_float(cmp, name, "fft_max_rounding_residual",
                  rec["fft_autocorrelation"]["max_rounding_residual_over_3d_shifts"],
                  ref["fft_autocorrelation_check"]["max_rounding_residual"])
    cmp["all_exact_match"] = len(cmp["exact_mismatches"]) == 0
    cmp["all_floats_within_1e-9"] = cmp["max_abs_float_discrepancy"] <= 1e-9
    return cmp


def compare_p3_w02(records: dict) -> dict:
    path = CAMPAIGN / "runs/round2/t4_globald/contrib/p3-w02/output.json"
    obj = read_json(path)
    rows = {r["name"]: r for r in obj["canonical_records"]}
    cmp = new_cmp("p3-w02 output.json canonical_records", path, "teammate Fourier/Bohr diagnostics")
    names = ["M108_d4", "M367_d5", "M1118_d6", "M3670_d7", "M3686_d7"]
    for name in names:
        rec = records[name]
        ref = rows[name]
        cmp["records_compared"].append(name)
        cmp_exact(cmp, name, "d", rec["d"], ref["d"])
        cmp_exact(cmp, name, "M", rec["M"], ref["M"])
        cmp_exact(cmp, name, "input_sha256", rec["sha256"], ref["input"]["sha256"])
        cmp_exact(cmp, name, "comment_line_count", rec["parsing"].get("comment_line_count", 0), ref["input"].get("comment_line_count"))
        cmp_exact(cmp, name, "argmax_freq", rec["biases"]["argmax_nonprincipal_mode"], ref["max_nonprincipal_freq"])
        cmp_exact(cmp, name, "heavy_b1_count", rec["stats"]["heavy_b1_count"], ref["heavy_b1"]["count"])
        cmp_exact(cmp, name, "heavy_b1_f7_rank", rec["stats"]["heavy_b1_f7_rank"], ref["heavy_b1"]["f7_rank"])
        ref_modes = sorted(tuple(int(q) for q in row) for row in ref["heavy_b1"]["modes"])
        ours_modes = [tuple(row) for row in rec["stats"]["heavy_b1_modes"]]
        cmp_exact(cmp, name, "heavy_b1_modes_sorted", ours_modes, ref_modes)
        cmp_exact(cmp, name, "unique", rec["uniqueness"]["unique_points"], ref["independence_audit"]["unique"])
        cmp_exact(cmp, name, "adjacent_pairs", rec["exact_integer_autocorrelation"]["adjacent_unordered_pairs"], ref["independence_audit"]["adjacent_pairs"])
        cmp_exact(cmp, name, "independent", rec["exact_integer_autocorrelation"]["independent"], ref["independence_audit"]["independent"])
        cmp_float(cmp, name, "max_nonprincipal_abs_xhat_over_M",
                  rec["stats"]["max_nonprincipal_abs_xhat_over_M"], ref["max_nonprincipal_abs_xhat_over_M"])
        cmp_float(cmp, name, "nonprincipal_b1_mass_fraction",
                  rec["stats"]["b1_mass_nonprincipal"], ref["nonprincipal_b1_mass_fraction"])
        cmp_float(cmp, name, "l4_nonprincipal",
                  rec["stats"]["l4_nonprincipal"], ref["l4_additive_energy"]["nonprincipal_sum_abs_xhat4_over_M4_float"])
        cmp_float(cmp, name, "spec_entropy_deficit",
                  rec["stats"]["spec_entropy_deficit"], ref["spectral_entropy"]["spectral_entropy_flatness_deficit_per_coord_nats"])
        cmp_float(cmp, name, "parseval_signed_relative_error",
                  rec["parseval"]["signed_relative_error"], ref["parseval"]["relative_error"])
        # p3-w02 computes this residual over all 7^d inverse-FFT cells, which
        # matches our all-cells value (p3-w01/w20/w23 use only the 3^d shifts).
        cmp_float(cmp, name, "autocorrelation_rounding_max_abs_error_allcells",
                  rec["fft_autocorrelation"]["max_rounding_residual_over_all_7d_cells"],
                  ref["independence_audit"]["autocorrelation_rounding_max_abs_error"])
    cmp["scope_notes"] = [
        "p3-w02 'autocorrelation_rounding_max_abs_error' is the max residual over all 7^d cells; "
        "it matches our '_allcells' residual. p3-w01/p3-w20/p3-w23 report the max over the 3^d "
        "neighbor shifts only, matching our '_3d_shifts' residual. For M3670_d7 the two scopes "
        "legitimately differ: 1.3642420526593924e-12 (3^d shifts) vs 1.8189894035458565e-12 (all cells)."
    ]
    cmp["all_exact_match"] = len(cmp["exact_mismatches"]) == 0
    cmp["all_floats_within_1e-9"] = cmp["max_abs_float_discrepancy"] <= 1e-9
    return cmp


def compare_p3_w20(records: dict) -> dict:
    path = CAMPAIGN / "runs/round2/t4_globald/contrib/p3-w20/output.json"
    obj = read_json(path)
    rows = {r["name"]: r for r in obj["summary_table"]}
    cmp = new_cmp("p3-w20 output.json summary_table", path, "teammate independent audit summary")
    mapping = {
        "M108_d4": "M108_d4",
        "M367_d5": "M367_d5",
        "M1118_d6": "M1118_d6_chiral_stage25",
        "M1118_d6_cycle2": "M1118_d6_cycle2",
        "M1118_d6_sprint25": "M1118_d6_sprint25",
        "M3670_d7": "M3670_d7",
        "M3686_d7": "M3686_d7",
    }
    for name, rid in mapping.items():
        rec = records[name]
        ref = rows[rid]
        cmp["records_compared"].append(name)
        cmp_exact(cmp, name, "d", rec["d"], ref["d"])
        cmp_exact(cmp, name, "M", rec["M"], ref["M"])
        cmp_exact(cmp, name, "sha256", rec["sha256"], ref["sha256"])
        cmp_exact(cmp, name, "comments_handled", rec["parsing"].get("comment_line_count", 0), ref["comments_handled"])
        cmp_exact(cmp, name, "all_coordinates_0_to_6", rec["coordinates"]["all_integers_in_0_to_6"], ref["all_coordinates_0_to_6"])
        cmp_exact(cmp, name, "distinct_points", rec["uniqueness"]["unique_points"], ref["distinct_points"])
        cmp_exact(cmp, name, "duplicate_points", rec["uniqueness"]["duplicate_points"], ref["duplicate_points"])
        cmp_exact(cmp, name, "direct_unordered_adjacent_pairs",
                  rec["exact_integer_autocorrelation"]["adjacent_unordered_pairs"], ref["direct_unordered_adjacent_pairs"])
        cmp_exact(cmp, name, "autocorr_unordered_adjacent_pairs",
                  rec["fft_autocorrelation"]["fft_adjacent_unordered_pairs"], ref["autocorr_unordered_adjacent_pairs"])
        cmp_exact(cmp, name, "max_nonprincipal_freq", rec["biases"]["argmax_nonprincipal_mode"], ref["max_nonprincipal_freq"])
        cmp_float(cmp, name, "max_nonprincipal_abs_xhat_over_M",
                  rec["stats"]["max_nonprincipal_abs_xhat_over_M"], ref["max_nonprincipal_abs_xhat_over_M"])
        cmp_float(cmp, name, "parseval_ratio_sum_over_nM",
                  rec["parseval"]["sum_abs_xhat_squared"] / rec["parseval"]["expected_7d_times_M"],
                  ref["parseval_ratio_sum_over_nM"])
        # p3-w20 reports the all-7^d-cells rounding residual.
        cmp_float(cmp, name, "autocorr_max_abs_rounding_residual_allcells",
                  rec["fft_autocorrelation"]["max_rounding_residual_over_all_7d_cells"],
                  ref["autocorr_max_abs_rounding_residual"])
    cmp["scope_notes"] = [
        "p3-w20 'autocorr_max_abs_rounding_residual' is over all 7^d cells and matches our "
        "'_allcells' residual; the 3^d-neighbor-shift value (p3-w01/p3-w23 scope) is reported "
        "separately in our records. M3670_d7: 1.3642420526593924e-12 (3^d) vs 1.8189894035458565e-12 (all)."
    ]
    cmp["all_exact_match"] = len(cmp["exact_mismatches"]) == 0
    cmp["all_floats_within_1e-9"] = cmp["max_abs_float_discrepancy"] <= 1e-9
    return cmp


# ---------------------------------------------------------------------------
# Candidate audit
# ---------------------------------------------------------------------------

CANDIDATE_DATA_SOURCES = {
    "seed_d4_108.txt": ("repo", "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt", "fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20"),
    "seed_d5_367.txt": ("repo", "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt", "d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0"),
    "d6_stage25_1118.txt": ("campaign", "runs/round1/pod4_witness/data/d6_stage25_1118.txt", "44dc88356a469f9d3829aad93734e65957ea197ee9f90c79b7a80dadb5d8726a"),
    "d6_stage25_1118_cycle2.txt": ("campaign", "runs/round1/pod4_witness/data/d6_stage25_1118_cycle2.txt", "e66ea0589dfadf592716546e4eef0456afe2bedc4a800e48ce3e61b84f11d1bb"),
    "d7_seed_3670_chiral.json": ("repo", "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json", "6c167dea3c1d0bfebbe01b0074cb7c25dfac0f5344702f63474f36fe9559d806"),
    "seed_d7_3686.txt": ("repo", "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt", "a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a"),
}


def snapshot_dir(cdir: Path) -> dict:
    snap = {}
    for p in sorted(cdir.rglob("*")):
        if p.is_file():
            st = p.stat()
            snap[str(p.relative_to(cdir))] = {
                "size": st.st_size,
                "mtime_ns": st.st_mtime_ns,
                "sha256": sha256_file(p),
            }
    return snap


def json_numeric_max_diff(a, b, path=""):
    """Return (max_abs_diff, worst_path, structural_equal)."""
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a.keys()) != set(b.keys()):
            return 0.0, path, False
        worst = (0.0, path, True)
        for k in a:
            d, p, ok = json_numeric_max_diff(a[k], b[k], f"{path}.{k}" if path else str(k))
            if d > worst[0]:
                worst = (d, p, worst[2] and ok)
            elif not ok:
                worst = (worst[0], worst[1], False)
        return worst
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return 0.0, path, False
        worst = (0.0, path, True)
        for i, (x, y) in enumerate(zip(a, b)):
            d, p, ok = json_numeric_max_diff(x, y, f"{path}[{i}]")
            if d > worst[0]:
                worst = (d, p, worst[2] and ok)
            elif not ok:
                worst = (worst[0], worst[1], False)
        return worst
    if isinstance(a, bool) or isinstance(b, bool):
        return (0.0, path, a == b)
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return (abs(float(a) - float(b)), path, abs(float(a) - float(b)) == 0.0)
    return (0.0, path, a == b)


def audit_candidate(cdir: Path, records: dict): 
    cid = cdir.name
    result = {
        "candidate_dir": rel_to_repo(cdir),
        "candidate_id": cid,
        "manifest_exists": (cdir / "manifest.json").is_file(),
    }
    if not result["manifest_exists"]:
        result["error"] = "manifest.json missing"
        result["audit_passed"] = False
        return result
    manifest_path = cdir / "manifest.json"
    manifest = read_json(manifest_path)
    cid = manifest.get("candidate_id", cid)
    result["candidate_id"] = cid
    result["manifest_sha256"] = sha256_file(manifest_path)
    result["species"] = manifest.get("species")
    result["metric_name"] = manifest.get("metric_name")
    result["script"] = manifest.get("script")
    before = snapshot_dir(cdir)
    result["files_before"] = sorted(before.keys())

    eval_path = (cdir / manifest["script"]).resolve()
    t0 = time.monotonic()
    proc = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(eval_path)],
        cwd=str(cdir), env=ENV, capture_output=True, text=True, timeout=60, check=False,
    )
    eval_seconds = round(time.monotonic() - t0, 6)
    fresh_out_path = HERE / f"fresh_{cid}.output.json"
    fresh_out_path.write_text(proc.stdout, encoding="utf-8")
    fresh_parsed = None
    try:
        fresh_parsed = json.loads(proc.stdout)
    except Exception as exc:  # noqa: BLE001
        result["fresh_evaluator_json_error"] = f"{type(exc).__name__}: {exc}"
    result["fresh_evaluator"] = {
        "exit_code": proc.returncode,
        "seconds": eval_seconds,
        "stderr_tail": proc.stderr[-2000:],
        "captured_stdout_path": rel_to_repo(fresh_out_path),
    }
    shipped_output_path = cdir / "output.json"
    shipped_output = read_json(shipped_output_path) if shipped_output_path.is_file() else None
    result["shipped_output_exists"] = shipped_output is not None
    if fresh_parsed is not None and shipped_output is not None:
        exact = fresh_parsed == shipped_output
        d, worst, ok = json_numeric_max_diff(fresh_parsed, shipped_output)
        result["fresh_output_equals_shipped_output_exact_json"] = bool(exact)
        result["fresh_vs_shipped_output_max_numeric_diff"] = float(d)
        result["fresh_vs_shipped_output_worst_path"] = worst
        result["fresh_vs_shipped_output_structural_equal"] = bool(ok)
    else:
        result["fresh_output_equals_shipped_output_exact_json"] = False

    # Run the current frozen gate v7 fresh, writing only into our directory.
    fresh_gate_path = HERE / f"fresh_{cid}.gate_result.json"
    gt0 = time.monotonic()
    gp = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(VERIFY),
         "--manifest", str(manifest_path), "--json-out", str(fresh_gate_path)],
        cwd=str(CAMPAIGN), env=ENV, capture_output=True, text=True, timeout=150, check=False,
    )
    gate_seconds = round(time.monotonic() - gt0, 6)
    fresh_gate = read_json(fresh_gate_path)
    result["fresh_gate"] = {
        "exit_code": gp.returncode,
        "seconds": gate_seconds,
        "gate_version": fresh_gate.get("gate_version"),
        "passed": fresh_gate.get("passed"),
        "failed_checks": fresh_gate.get("failed_checks"),
        "n_checks": len(fresh_gate.get("checks", [])),
        "n_checks_passed": sum(1 for c in fresh_gate.get("checks", []) if c.get("passed")),
        "run_exit_code": fresh_gate.get("run", {}).get("exit_code"),
        "run_runtime_seconds": fresh_gate.get("run", {}).get("runtime_seconds"),
        "run_timeout": fresh_gate.get("run", {}).get("timeout"),
        "stderr_tail": gp.stderr[-2000:],
        "captured_gate_result_path": rel_to_repo(fresh_gate_path),
    }
    if fresh_parsed is not None:
        result["fresh_gate_raw_output_equals_fresh_evaluator_output"] = (
            fresh_gate.get("raw_output") == fresh_parsed
        )

    shipped_gate_path = cdir / "gate_result.json"
    shipped_gate = read_json(shipped_gate_path) if shipped_gate_path.is_file() else None
    result["shipped_gate_exists"] = shipped_gate is not None
    if shipped_gate is not None:
        key_fields = ["gate_version", "passed", "failed_checks", "candidate_id", "species", "claim"]
        field_diffs = {}
        for f in key_fields:
            if shipped_gate.get(f) != fresh_gate.get(f):
                field_diffs[f] = {"shipped": shipped_gate.get(f), "fresh": fresh_gate.get(f)}
        sh_checks = {c["id"]: c for c in shipped_gate.get("checks", [])}
        fr_checks = {c["id"]: c for c in fresh_gate.get("checks", [])}
        check_ids_match = set(sh_checks) == set(fr_checks)
        check_mismatches = []
        volatile_observed_differences = []
        for check_id in sorted(set(sh_checks) | set(fr_checks)):
            if check_id not in sh_checks or check_id not in fr_checks:
                check_mismatches.append({"id": check_id, "reason": "missing in one record"})
                continue
            a, b = sh_checks[check_id], fr_checks[check_id]
            # The observed runtime varies between runs; every other check
            # observed value is deterministic from the evaluator output.
            if check_id == "runtime.within_60_seconds" and a.get("observed") != b.get("observed"):
                volatile_observed_differences.append(
                    {"id": check_id, "shipped": a.get("observed"), "fresh": b.get("observed")}
                )
            observed_differs = (
                a.get("observed") != b.get("observed")
                and check_id != "runtime.within_60_seconds"
            )
            if (
                a.get("passed") != b.get("passed")
                or a.get("required") != b.get("required")
                or observed_differs
            ):
                check_mismatches.append({
                    "id": check_id,
                    "shipped_passed": a.get("passed"),
                    "fresh_passed": b.get("passed"),
                })
        result["shipped_vs_fresh_gate"] = {
            "shipped_captured_path": rel_to_repo(shipped_gate_path),
            "shipped_sha256": sha256_file(shipped_gate_path),
            "key_field_diffs": field_diffs,
            "check_ids_match": check_ids_match,
            "check_value_mismatches": check_mismatches,
            "volatile_observed_differences": volatile_observed_differences,
            "volatile_note": "runtime.within_60_seconds observed elapsed time differs across runs by design; passed/required flags match.",
            "numeric_gate_records_consistent": (
                len(field_diffs) == 0 and check_ids_match and len(check_mismatches) == 0
            ),
        }

    # Independent check of candidate's declared values where the metric is
    # present in our own records (Fourier bias or entropy-clique slack).
    metric_name = manifest.get("metric_name")
    if (
        fresh_parsed is not None
        and manifest.get("species") == "species1"
        and metric_name == "t4_bohr_linf_bias_corrected_1118"
    ):
        cand_records = fresh_parsed.get("records", {})
        mapping = {
            "M108_d4": "M108_d4",
            "M367_d5": "M367_d5",
            "M1118_d6_stage25": "M1118_d6",
            "M1118_d6_cycle2": "M1118_d6_cycle2",
            "M3670_d7": "M3670_d7",
            "M3686_d7": "M3686_d7",
        }
        per_record = []
        max_bias_diff = 0.0
        for cand_name, ours_name in mapping.items():
            if cand_name not in cand_records:
                per_record.append({"candidate_record": cand_name, "present_in_candidate_output": False})
                continue
            cr = cand_records[cand_name]
            ours = records[ours_name]
            diff = abs(float(cr.get("bias", float("nan"))) - ours["biases"]["max_nonprincipal_abs_xhat_over_M"])
            max_bias_diff = max(max_bias_diff, diff)
            per_record.append({
                "candidate_record": cand_name,
                "our_record": ours_name,
                "bias_ours": ours["biases"]["max_nonprincipal_abs_xhat_over_M"],
                "bias_candidate": cr.get("bias"),
                "bias_abs_diff": diff,
                "argmax_mode_match": list(cr.get("argmax_mode", [])) == ours["biases"]["argmax_nonprincipal_mode"],
                "zero_conflict_match": bool(cr.get("zero_conflict")) == ours["exact_integer_autocorrelation"]["independent"],
                "sha256_match": cr.get("sha256") == ours["sha256"],
            })
        # Values per dimension from our own records.
        our_values = {
            "d4": records["M108_d4"]["biases"]["max_nonprincipal_abs_xhat_over_M"],
            "d5": records["M367_d5"]["biases"]["max_nonprincipal_abs_xhat_over_M"],
            "d6": min(records["M1118_d6"]["biases"]["max_nonprincipal_abs_xhat_over_M"],
                      records["M1118_d6_cycle2"]["biases"]["max_nonprincipal_abs_xhat_over_M"]),
            "d7": min(records["M3670_d7"]["biases"]["max_nonprincipal_abs_xhat_over_M"],
                      records["M3686_d7"]["biases"]["max_nonprincipal_abs_xhat_over_M"]),
        }
        cand_values = fresh_parsed.get("values", {})
        value_diffs = {}
        for k in ("d4", "d5", "d6", "d7"):
            if k in cand_values:
                value_diffs[k] = {
                    "ours": our_values[k],
                    "candidate": cand_values[k],
                    "abs_diff": abs(float(cand_values[k]) - our_values[k]),
                }
        result["independent_value_check"] = {
            "applicable": True,
            "metric": "t4_bohr_linf_bias_corrected_1118",
            "per_record": per_record,
            "max_bias_abs_diff": max_bias_diff,
            "our_values_from_our_records": our_values,
            "candidate_values": cand_values,
            "value_diffs": value_diffs,
            "values_match": all(v["abs_diff"] == 0.0 for v in value_diffs.values()) and len(value_diffs) == 4,
        }
    elif (
        fresh_parsed is not None
        and manifest.get("species") == "species1"
        and metric_name == "entropy_clique_slack_per_coordinate"
    ):
        # m_d(I) = log(7/2) - log(M)/d; at fixed d the minimum is attained at
        # the largest corrected record size (d4 108, d5 367, d6 1118, d7 3686).
        sizes_by_d = {4: 108, 5: 367, 6: 1118, 7: 3686}
        our_values = {
            f"d{d}": math.log(7.0 / 2.0) - math.log(M) / float(d)
            for d, M in sizes_by_d.items()
        }
        cand_values = fresh_parsed.get("values", {})
        value_diffs = {}
        for k in ("d4", "d5", "d6", "d7"):
            if k in cand_values:
                diff = abs(float(cand_values[k]) - our_values[k])
                value_diffs[k] = {"ours": our_values[k], "candidate": cand_values[k], "abs_diff": diff}
        per_code = {
            pc["name"]: pc for pc in fresh_parsed.get("per_code", []) if isinstance(pc, dict) and "name" in pc
        }
        per_code_checks = []
        per_code_max_diff = 0.0
        for cand_name, ours_name, d, M in [
            ("M108_d4", "M108_d4", 4, 108),
            ("M367_d5", "M367_d5", 5, 367),
            ("M1118_d6", "M1118_d6", 6, 1118),
            ("M3670_d7", "M3670_d7", 7, 3670),
            ("M3686_d7", "M3686_d7", 7, 3686),
        ]:
            pc = per_code.get(cand_name)
            if pc is None:
                per_code_checks.append({"candidate_code": cand_name, "present": False})
                continue
            ours_m = math.log(7.0 / 2.0) - math.log(M) / float(d)
            ours_delta = math.log(7.0) - math.log(M) / float(d)
            m_diff = abs(float(pc.get("entropy_clique_slack_per_coordinate_m_nats", float("nan"))) - ours_m)
            delta_diff = abs(float(pc.get("entropy_deficit_per_coordinate_delta_nats", float("nan"))) - ours_delta)
            per_code_max_diff = max(per_code_max_diff, m_diff, delta_diff)
            per_code_checks.append({
                "candidate_code": cand_name,
                "m_ours": ours_m,
                "m_candidate": pc.get("entropy_clique_slack_per_coordinate_m_nats"),
                "m_abs_diff": m_diff,
                "delta_ours": ours_delta,
                "delta_candidate": pc.get("entropy_deficit_per_coordinate_delta_nats"),
                "delta_abs_diff": delta_diff,
                "size_entropy_deficit_ours_from_audit": records[ours_name]["stats"]["size_entropy_deficit"],
            })
        result["independent_value_check"] = {
            "applicable": True,
            "metric": metric_name,
            "formula": "m_d = log(7/2) - log(M)/d (nats per coordinate); at d7 the min is at the largest corrected record M=3686",
            "our_values_from_our_records": our_values,
            "candidate_values": cand_values,
            "value_diffs": value_diffs,
            "per_code": per_code_checks,
            "per_code_max_abs_diff": per_code_max_diff,
            "values_match": (
                len(value_diffs) == 4
                and all(v["abs_diff"] <= 1e-15 for v in value_diffs.values())
                and per_code_max_diff <= 1e-15
            ),
        }
    elif (
        fresh_parsed is not None
        and manifest.get("species") == "species1"
        and metric_name == "shearer_bregman_tc_per_coord"
    ):
        # tau_d(I) = TC(U)/d with U = X - V, V uniform on {0,1}^d; computed
        # from our own parsed coordinates in analyze_record.
        code_map = [
            ("M108_d4", "M108_d4"),
            ("M367_d5", "M367_d5"),
            ("M1118_d6", "M1118_d6"),
            ("M3670_d7", "M3670_d7"),
            ("M3686_d7", "M3686_d7"),
        ]
        per_code = {
            pc["name"]: pc for pc in fresh_parsed.get("per_code", []) if isinstance(pc, dict) and "name" in pc
        }
        checks = []
        max_diff = 0.0
        for cand_name, ours_name in code_map:
            pc = per_code.get(cand_name)
            if pc is None:
                checks.append({"candidate_code": cand_name, "present": False})
                continue
            st = records[ours_name]["stats"]
            item = {"candidate_code": cand_name, "our_record": ours_name, "present": True}
            for cand_field, our_val in [
                ("tau_TC_per_coord", st["shearer_bregman_tau_tc_per_coord"]),
                ("total_correlation_TC", st["shearer_total_correlation"]),
                ("sum_H_U_i", float(sum(st["shearer_H_U_i"]))),
                ("H_U_log_M_plus_d_log2", st["shearer_H_U_log_M_plus_d_log2"]),
            ]:
                their_val = pc.get(cand_field)
                if their_val is None:
                    item[cand_field + "_abs_diff"] = None
                    continue
                diff = abs(float(their_val) - float(our_val))
                max_diff = max(max_diff, diff)
                item[cand_field + "_ours"] = float(our_val)
                item[cand_field + "_candidate"] = float(their_val)
                item[cand_field + "_abs_diff"] = float(diff)
            checks.append(item)
        our_values = {
            "d4": records["M108_d4"]["stats"]["shearer_bregman_tau_tc_per_coord"],
            "d5": records["M367_d5"]["stats"]["shearer_bregman_tau_tc_per_coord"],
            "d6": records["M1118_d6"]["stats"]["shearer_bregman_tau_tc_per_coord"],
            "d7": min(
                records["M3670_d7"]["stats"]["shearer_bregman_tau_tc_per_coord"],
                records["M3686_d7"]["stats"]["shearer_bregman_tau_tc_per_coord"],
            ),
        }
        cand_values = fresh_parsed.get("values", {})
        value_diffs = {}
        for k in ("d4", "d5", "d6", "d7"):
            if k in cand_values:
                diff = abs(float(cand_values[k]) - our_values[k])
                max_diff = max(max_diff, diff)
                value_diffs[k] = {"ours": our_values[k], "candidate": cand_values[k], "abs_diff": diff}
        result["independent_value_check"] = {
            "applicable": True,
            "metric": metric_name,
            "formula": "tau_d = TC(U)/d; q_{U_j}(u)=(n_j(u)+n_j(u+1))/(2M); H(U)=log M + d log 2; TC=sum_j H(U_j)-H(U)",
            "our_values_from_our_records": our_values,
            "candidate_values": cand_values,
            "value_diffs": value_diffs,
            "per_code": checks,
            "per_code_max_abs_diff": max_diff,
            "values_match": (
                len(value_diffs) == 4
                and all(v["abs_diff"] <= 1e-12 for v in value_diffs.values())
                and max_diff <= 1e-12
            ),
        }
    elif fresh_parsed is not None:
        result["independent_value_check"] = {
            "applicable": False,
            "metric": metric_name,
            "reason": "metric is not one of the two metrics independently recomputed by this script",
        }

    # Candidate data copy pinning/provenance audit.
    data_dir = cdir / "data"
    if data_dir.is_dir():
        data_audit = []
        for fname, (loc, relpath, expected_sha) in CANDIDATE_DATA_SOURCES.items():
            fp = data_dir / fname
            entry = {"file": fname, "exists": fp.is_file()}
            if fp.is_file():
                data_sha = sha256_file(fp)
                source = (REPO / relpath) if loc == "repo" else (CAMPAIGN / relpath)
                src_sha = sha256_file(source)
                entry.update({
                    "data_sha256": data_sha,
                    "expected_sha256": expected_sha,
                    "source_path_repo_relative": rel_to_repo(source),
                    "source_sha256": src_sha,
                    "sha_matches_expected": data_sha == expected_sha,
                    "sha_matches_source": data_sha == src_sha,
                })
                # Parse both and compare ordered point lists.
                try:
                    if fname.endswith(".json"):
                        dpts, _ = load_json_vertices(fp)
                        spts, _ = load_json_vertices(source)
                    else:
                        # dimension from expected size
                        dim = 4 if "d4" in fname else 5 if "d5" in fname else 6 if "d6" in fname else 7
                        dpts, _ = load_txt(fp, dim)
                        spts, _ = load_txt(source, dim)
                    entry["ordered_points_equal_source"] = dpts == spts
                    entry["ordered_points_set_equal_source"] = set(dpts) == set(spts)
                except Exception as exc:  # noqa: BLE001
                    entry["parse_error"] = f"{type(exc).__name__}: {exc}"
            data_audit.append(entry)
        result["candidate_data_audit"] = data_audit

    after = snapshot_dir(cdir)
    result["files_after"] = sorted(after.keys())
    result["candidate_dir_unchanged_by_fresh_runs"] = before == after
    result["fresh_runs_wrote_nothing_in_candidate_dir"] = (
        set(before.keys()) == set(after.keys())
        and all(before[k] == after[k] for k in before if k in after)
    )

    # Documented audit flags (human-reviewed, explicit, not hidden).
    notes = []
    readme_path = cdir / "README.md"
    readme_text = ""
    if readme_path.is_file():
        readme_text = readme_path.read_text(encoding="utf-8", errors="replace")
    manifest_text = json.dumps(manifest, sort_keys=True)
    combined_text = readme_text + "\n" + manifest_text
    if "v6" in combined_text and str(fresh_gate.get("gate_version", "")).endswith("v7"):
        where = []
        if "v6" in readme_text:
            where.append("README.md")
        if "v6" in manifest_text:
            where.append("manifest.json")
        notes.append(
            "Stale documentation: 'gate v6' still appears in "
            + " and ".join(where)
            + " while shipped gate_result.json and our fresh rerun are gate_version "
            + str(fresh_gate.get("gate_version"))
            + ". Numeric checks and the passed/failed outcome are unaffected."
        )
    disclaimer_patterns = [
        "not a theta", "not a θ", "not a \\u0398", "not an upper bound",
        "not an all-d proof", "no all-d theorem", "numerical only",
        "not proved", "not a proof",
    ]
    result["finite_level_disclaimer_present"] = any(p in combined_text.lower() for p in disclaimer_patterns)
    missing_files = [
        fname for fname in ["manifest.json", "evaluate.py", "output.json", "gate_result.json", "README.md", "submission.json"]
        if not (cdir / fname).is_file()
    ]
    result["missing_expected_candidate_files"] = missing_files
    if missing_files:
        notes.append(
            "Candidate directory was missing expected evidence file(s) at audit time: "
            + ", ".join(missing_files)
            + ". This does not affect the fresh evaluator/gate rerun, which used manifest.json/evaluate.py/output.json/gate_result.json."
        )
    result["documentation_notes"] = notes
    result["overclaim_flags"] = []
    independent_check = result.get("independent_value_check", {})
    independent_ok = (not independent_check.get("applicable", False)) or bool(
        independent_check.get("values_match")
    )
    record_consistency_ok = bool(
        proc.returncode == 0
        and fresh_gate.get("gate_version") == "2026-12-20-v7"
        and result.get("fresh_output_equals_shipped_output_exact_json") is True
        and result.get("shipped_vs_fresh_gate", {}).get("numeric_gate_records_consistent") is True
        and result.get("fresh_gate_raw_output_equals_fresh_evaluator_output") is True
        and independent_ok
        and result.get("candidate_dir_unchanged_by_fresh_runs") is True
    )
    result["record_consistency_passed"] = record_consistency_ok
    result["fresh_gate_passed"] = bool(fresh_gate.get("passed"))
    result["audit_passed"] = record_consistency_ok
    return result


def find_candidates() -> list[Path]:
    root = CAMPAIGN / "runs/round2/t4_globald/contrib"
    out = []
    for p in sorted(root.glob("*/candidates/*")):
        if p.is_dir():
            out.append(p)
    return out


def main() -> int:
    started = time.time()
    records = {}
    pts_by_name = {}
    for spec in RECORD_SPECS:
        rec, pts = analyze_record(spec)
        records[spec["name"]] = rec
        pts_by_name[spec["name"]] = pts

    # Exact set relations for the M=1118 files and old M=1109.
    sets = {name: set(pts_by_name[name]) for name in pts_by_name}
    def rel_pair(a, b):
        inter = len(sets[a] & sets[b])
        union = len(sets[a] | sets[b])
        return {"intersection": inter, "union": union, "only_in_a": len(sets[a] - sets[b]), "only_in_b": len(sets[b] - sets[a])}

    relations = {
        "M1118_stage25_vs_cycle2": rel_pair("M1118_d6", "M1118_d6_cycle2"),
        "M1118_stage25_vs_sprint25_alias": rel_pair("M1118_d6", "M1118_d6_sprint25"),
        "M1118_stage25_vs_chiral_json_source": rel_pair("M1118_d6", "M1118_d6_chiral_json"),
        "M1118_stage25_vs_old_M1109": rel_pair("M1118_d6", "M1109_d6_superseded"),
    }
    relations["ordered_lists_equal"] = {
        "stage25_txt_vs_sprint25_txt": pts_by_name["M1118_d6"] == pts_by_name["M1118_d6_sprint25"],
        "stage25_txt_vs_chiral_json_vertices": pts_by_name["M1118_d6"] == pts_by_name["M1118_d6_chiral_json"],
        "stage25_txt_vs_cycle2_txt": pts_by_name["M1118_d6"] == pts_by_name["M1118_d6_cycle2"],
    }
    relations["sets_equal"] = {
        "stage25_vs_sprint25": sets["M1118_d6"] == sets["M1118_d6_sprint25"],
        "stage25_vs_chiral_json": sets["M1118_d6"] == sets["M1118_d6_chiral_json"],
        "stage25_vs_cycle2": sets["M1118_d6"] == sets["M1118_d6_cycle2"],
    }
    relations["sync_01_e3_checks"] = {
        "two_distinct_M1118_sets_stage25_and_cycle2": (
            relations["M1118_stage25_vs_cycle2"]["intersection"] == 718
            and relations["M1118_stage25_vs_cycle2"]["union"] == 1518
        ),
        "intersection_718": relations["M1118_stage25_vs_cycle2"]["intersection"] == 718,
        "union_1518": relations["M1118_stage25_vs_cycle2"]["union"] == 1518,
        "M1118_stage25_independent": records["M1118_d6"]["exact_integer_autocorrelation"]["independent"],
        "M1118_cycle2_independent": records["M1118_d6_cycle2"]["exact_integer_autocorrelation"]["independent"],
        "old_M1109_intersection_12": relations["M1118_stage25_vs_old_M1109"]["intersection"] == 12,
        "old_M1109_union_2215": relations["M1118_stage25_vs_old_M1109"]["union"] == 2215,
    }

    # Comparisons with lead + teammates.
    comparisons = {
        "lead_corrected_benchmark": compare_lead(records),
        "p3_w01": compare_p3_w01(records),
        "p3_w02": compare_p3_w02(records),
        "p3_w20": compare_p3_w20(records),
    }
    # Add p3-w23 candidate comparison below in candidate audit; cross-check separately.

    candidate_dirs = find_candidates()
    candidate_audits = [audit_candidate(cdir, records) for cdir in candidate_dirs]

    # Overall summary.
    biases = {name: records[name]["biases"]["max_nonprincipal_abs_xhat_over_M"] for name in
              ["M108_d4", "M367_d5", "M1118_d6", "M1118_d6_cycle2", "M1118_d6_sprint25",
               "M3670_d7", "M3686_d7"]}
    canonical_dims = {
        "d4": {"records": ["M108_d4"], "min_bias": biases["M108_d4"]},
        "d5": {"records": ["M367_d5"], "min_bias": biases["M367_d5"]},
        "d6": {"records": ["M1118_d6", "M1118_d6_cycle2"],
               "min_bias": min(biases["M1118_d6"], biases["M1118_d6_cycle2"]),
               "per_record": {"M1118_d6": biases["M1118_d6"], "M1118_d6_cycle2": biases["M1118_d6_cycle2"]}},
        "d7": {"records": ["M3670_d7", "M3686_d7"],
               "min_bias": min(biases["M3670_d7"], biases["M3686_d7"]),
               "per_record": {"M3670_d7": biases["M3670_d7"], "M3686_d7": biases["M3686_d7"]}},
    }
    max_lead_diff = comparisons["lead_corrected_benchmark"]["max_abs_float_discrepancy"]
    max_teammate_diff = max(
        comparisons[k]["max_abs_float_discrepancy"] for k in ("p3_w01", "p3_w02", "p3_w20")
    )
    result = {
        "agent": "p3-w14",
        "pod": "pod3_globald",
        "workstream": "t4_globald",
        "round": 2,
        "tree": "c5f2cc0dd3e255de",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "CUDA_VISIBLE_DEVICES": ENV.get("CUDA_VISIBLE_DEVICES", ""),
            "PYTHONDONTWRITEBYTECODE": ENV.get("PYTHONDONTWRITEBYTECODE", ""),
            "gate_path_repo_relative": rel_to_repo(VERIFY),
            "gate_sha256": sha256_file(VERIFY),
        },
        "finite_level_only": True,
        "warning": "Finite-level benchmark and candidate audit only; no Theta(C7) bound and no all-d theorem is claimed.",
        "records": records,
        "m1118_relations": relations,
        "canonical_corrected_biases": canonical_dims,
        "comparisons": comparisons,
        "candidate_audits": candidate_audits,
        "summary": {
            "canonical_records_all_checks_passed": all(
                records[n]["all_checks_passed"] for n in ["M108_d4", "M367_d5", "M1118_d6", "M3670_d7", "M3686_d7"]
            ),
            "all_records_all_checks_passed": all(r["all_checks_passed"] for r in records.values()),
            "max_abs_float_discrepancy_vs_lead": max_lead_diff,
            "max_abs_float_discrepancy_vs_teammates_p3_w01_w02_w20": max_teammate_diff,
            "all_exact_fields_match_lead_and_teammates": all(
                comparisons[k]["all_exact_match"] for k in comparisons
            ),
            "all_float_discrepancies_within_1e-9": all(
                comparisons[k]["all_floats_within_1e-9"] for k in comparisons
            ),
            "candidate_dirs_found": [rel_to_repo(p) for p in candidate_dirs],
            "candidate_audits_passed": [a.get("audit_passed") for a in candidate_audits],
            "candidate_summary": [
                {
                    "candidate_id": a.get("candidate_id"),
                    "candidate_dir": a.get("candidate_dir"),
                    "manifest_exists": a.get("manifest_exists"),
                    "fresh_gate_passed": a.get("fresh_gate_passed"),
                    "fresh_gate_version": a.get("fresh_gate", {}).get("gate_version") if isinstance(a.get("fresh_gate"), dict) else None,
                    "record_consistency_passed": a.get("record_consistency_passed"),
                    "audit_passed": a.get("audit_passed"),
                    "independent_value_check_applicable": a.get("independent_value_check", {}).get("applicable") if isinstance(a.get("independent_value_check"), dict) else None,
                    "independent_value_check_values_match": a.get("independent_value_check", {}).get("values_match") if isinstance(a.get("independent_value_check"), dict) else None,
                    "documentation_notes": a.get("documentation_notes"),
                }
                for a in candidate_audits
            ],
            "sync_01_e3_all_checks": all(relations["sync_01_e3_checks"].values()),
            "total_runtime_seconds": round(time.time() - started, 3),
        },
    }
    text = json.dumps(result, indent=2, sort_keys=True, allow_nan=False)
    (HERE / "verification.json").write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
