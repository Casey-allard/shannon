#!/usr/bin/env python3
"""p3-w20 Round-2 T-4 independent zero-shared-code adversarial audit.

Covers the T-4 audit assignment:
  (1) Independently parse and verify the corrected d=6 M=1118 record files
      (handling '#' comments) plus the d4=108, d5=367, d7=3670/3686 records
      and the old d6=1109 record: exact coordinates in 0..6, arity, uniqueness,
      Parseval, exact adjacency 0 pairs via a pure-Python direct set/dictionary
      check over all nonzero {0,+-1}^d offsets (all d, including d=7) AND an
      independent FFT autocorrelation integer check over all 7^d offsets.
  (2) Recompute from scratch max_{chi != 0} |xhat(chi)| / M (and associated
      canonical fields) for every record; compare with
      runs/round1/pod3_globald/canonical_stats.json and, when present, with
      the outputs of contrib/p3-w01 and contrib/p3-w02 (generic extraction).
  (3) Audit any gate-v6 candidate under contrib/*/candidates/*: rerun its
      evaluator in a fresh process, verify output.json == stdout and
      gate_result.json == fresh gate-v6 result, check manifest metadata.
  (4) Inventory T-4 contrib proof attempts (files, submission status fields,
      claim lines).  The qualitative gap analysis is written in README.md.
Imports only stdlib + numpy (+ optional scipy for a second FFT implementation).
No imports from any other agent's code, seed_io.py, or candidate evaluators.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import os
import platform
import random
import re
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

AGENT = "p3-w20"
POD = "pod3_globald"
WORKSTREAM = "t4_globald"
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

# Record set for Round 2.  "canonical_name" maps to a name in the Round-1
# canonical_stats.json, which predates the E3 d6 correction (M=1118).
RECORDS = [
    {
        "name": "M108_d4", "role": "unchanged_round1_record", "d": 4, "M": 108, "kind": "txt",
        "rel_path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
        "canonical_name": "M108_d4",
    },
    {
        "name": "M367_d5", "role": "unchanged_round1_record", "d": 5, "M": 367, "kind": "txt",
        "rel_path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
        "canonical_name": "M367_d5",
    },
    {
        "name": "M1109_d6_pre_correction", "role": "old_benchmark_kept_for_canonical_comparison", "d": 6, "M": 1109, "kind": "txt",
        "rel_path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt",
        "canonical_name": "M1109_d6",
    },
    {
        "name": "M1118_d6_chiral_stage25", "role": "corrected_d6_record", "d": 6, "M": 1118, "kind": "txt",
        "rel_path": "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d6_stage25_1118.txt",
        "canonical_name": None,
    },
    {
        "name": "M1118_d6_cycle2", "role": "corrected_d6_record", "d": 6, "M": 1118, "kind": "txt",
        "rel_path": "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d6_stage25_1118_cycle2.txt",
        "canonical_name": None,
    },
    {
        "name": "M1118_d6_sprint25", "role": "corrected_d6_record_extra_alias_check", "d": 6, "M": 1118, "kind": "txt",
        "rel_path": "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d6_stage25_sprint25_1118.txt",
        "canonical_name": None,
    },
    {
        "name": "M3670_d7", "role": "unchanged_round1_record", "d": 7, "M": 3670, "kind": "json",
        "rel_path": "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json",
        "canonical_name": "M3670_d7",
    },
    {
        "name": "M3686_d7", "role": "unchanged_round1_record", "d": 7, "M": 3686, "kind": "txt",
        "rel_path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
        "canonical_name": "M3686_d7",
    },
]

CANONICAL_STATS_REL = (
    "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/"
    "runs/round1/pod3_globald/canonical_stats.json"
)


def find_repo_root(start: Path) -> Path:
    marker = Path("research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt")
    for cand in (start, *start.parents):
        if (cand / marker).is_file():
            return cand
    raise RuntimeError(f"cannot locate repository root from {start}")


HERE = Path(__file__).resolve().parent
REPO = find_repo_root(HERE)
CAMPAIGN = REPO / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
T4 = CAMPAIGN / "runs/round2/t4_globald"
CONTRIB = T4 / "contrib"
OUT_PATH = HERE / "output.json"
GATE_PATH = CAMPAIGN / "checks/verify_candidate.py"


def log(msg: str) -> None:
    print(f"[p3-w20-r2] {msg}", flush=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# (1) Parsing with '#' comment handling, no mod-7 reduction
# ---------------------------------------------------------------------------
def load_record(rec: dict) -> tuple[list[tuple[int, ...]], dict]:
    path = REPO / rec["rel_path"]
    d = int(rec["d"])
    kind = rec["kind"]
    info = {
        "path_repo_relative": rec["rel_path"],
        "path_absolute": str(path),
        "exists": path.is_file(),
        "bytes": path.stat().st_size if path.is_file() else None,
        "sha256": sha256_file(path) if path.is_file() else None,
        "format": kind,
    }
    if not path.is_file():
        raise FileNotFoundError(path)
    pts: list[tuple[int, ...]] = []
    non_integer_tokens = 0
    out_of_range_tokens = 0
    wrong_arity_lines = 0
    min_coord = None
    max_coord = None
    comment_lines = 0
    inline_comment_lines = 0
    raw_entries = 0
    comment_text = []
    if kind == "txt":
        with path.open("r", encoding="utf-8") as fh:
            for line in fh:
                if "#" in line:
                    comment_lines += 1
                    head, tail = line.split("#", 1)
                    if head.strip():
                        inline_comment_lines += 1
                    if len(comment_text) < 8:
                        comment_text.append("#" + tail.strip())
                    line = head
                toks = line.split()
                if not toks:
                    continue
                raw_entries += 1
                if len(toks) != d:
                    wrong_arity_lines += 1
                    continue
                vals = []
                ok = True
                for t in toks:
                    try:
                        v = int(t)
                    except ValueError:
                        non_integer_tokens += 1
                        ok = False
                        break
                    vals.append(v)
                if not ok:
                    continue
                for v in vals:
                    if not (0 <= v <= 6):
                        out_of_range_tokens += 1
                    min_coord = v if min_coord is None else min(min_coord, v)
                    max_coord = v if max_coord is None else max(max_coord, v)
                pts.append(tuple(vals))
        info["comment_prefix"] = "#"
        info["lines_with_hash_comment"] = comment_lines
        info["inline_comment_lines"] = inline_comment_lines
        info["comment_samples"] = comment_text
        info["raw_data_lines"] = raw_entries
    elif kind == "json":
        with path.open("r", encoding="utf-8") as fh:
            obj = json.load(fh)
        info["json_keys"] = sorted(obj.keys()) if isinstance(obj, dict) else None
        info["header_d"] = obj.get("d")
        info["header_size"] = obj.get("size")
        info["header_d_matches"] = int(obj.get("d", -1)) == d
        info["header_size_matches_vertices"] = int(obj.get("size", -1)) == len(obj.get("vertices", []))
        verts = obj.get("vertices", [])
        raw_entries = len(verts)
        for row in verts:
            if not isinstance(row, list) or len(row) != d:
                wrong_arity_lines += 1
                continue
            vals = []
            ok = True
            for t in row:
                if isinstance(t, bool) or not isinstance(t, int):
                    non_integer_tokens += 1
                    ok = False
                    break
                vals.append(t)
            if not ok:
                continue
            for v in vals:
                if not (0 <= v <= 6):
                    out_of_range_tokens += 1
                min_coord = v if min_coord is None else min(min_coord, v)
                max_coord = v if max_coord is None else max(max_coord, v)
            pts.append(tuple(vals))
        info["raw_vertices"] = raw_entries
    else:
        raise ValueError(f"unknown record kind {kind!r}")

    fmt = {
        "raw_entries": raw_entries,
        "parsed_points": len(pts),
        "wrong_arity_entries": wrong_arity_lines,
        "non_integer_tokens": non_integer_tokens,
        "out_of_range_tokens": out_of_range_tokens,
        "min_coordinate": min_coord,
        "max_coordinate": max_coord,
        "all_coordinates_in_0_to_6": out_of_range_tokens == 0 and non_integer_tokens == 0,
        "all_points_arity_d": wrong_arity_lines == 0 and all(len(p) == d for p in pts),
        "M_matches_declared": len(pts) == int(rec["M"]),
    }
    info["format_validation"] = fmt
    return pts, info


# ---------------------------------------------------------------------------
# (2) Direct pure-Python set check and FFT autocorrelation integer check
# ---------------------------------------------------------------------------
def pure_python_direct_independence(pts: list[tuple[int, ...]], d: int) -> dict:
    S = set(pts)
    offsets = [e for e in itertools.product((0, 1, 6), repeat=d) if any(v != 0 for v in e)]
    t0 = time.perf_counter()
    directed = 0
    for p in pts:
        for e in offsets:
            q = tuple((p[i] + e[i]) % 7 for i in range(d))
            if q in S:
                directed += 1
    dt = time.perf_counter() - t0
    return {
        "method": "pure-Python set membership over every nonzero offset in {0,1,6}^d (mod 7)",
        "offsets_tested": len(offsets),
        "directed_adjacent_pairs": directed,
        "unordered_adjacent_pairs": directed // 2,
        "directed_count_even": directed % 2 == 0,
        "independent": directed == 0,
        "seconds": dt,
    }


def fft_autocorrelation_integer_check(xh: np.ndarray, pts: list[tuple[int, ...]], d: int) -> dict:
    M = len(pts)
    shp = (7,) * d
    n = 7 ** d
    t0 = time.perf_counter()
    r = np.fft.ifftn(np.abs(xh) ** 2).real
    r_round = np.rint(r)
    max_resid = float(np.max(np.abs(r - r_round)))
    t_round = time.perf_counter() - t0
    r_int = r_round.astype(np.int64)
    r0 = int(r_int[(0,) * d])
    total = int(r_int.sum())
    min_val = int(r_int.min())
    max_val = int(r_int.max())
    offsets = list(itertools.product((0, 1, 6), repeat=d))
    t1 = time.perf_counter()
    neighborhood_sum = 0
    for e in offsets:
        neighborhood_sum += int(r_int[e])
    t_sum = time.perf_counter() - t1
    directed = neighborhood_sum - M
    return {
        "method": "r(e)=ifftn(|fftn(x)|^2).real, all 7^d entries rounded; sum over e in {0,1,6}^d",
        "n_entries": int(n),
        "max_abs_rounding_residual": max_resid,
        "all_entries_integer_within_1e-6": max_resid < 1e-6,
        "all_entries_nonnegative": min_val >= 0,
        "min_integer_autocorrelation": min_val,
        "max_integer_autocorrelation": max_val,
        "r0_equals_M": r0 == M,
        "sum_all_r_equals_M_squared": total == M * M,
        "sum_over_0_pm1_neighborhood": neighborhood_sum,
        "directed_adjacent_pairs": directed,
        "unordered_adjacent_pairs": directed // 2 if directed >= 0 else None,
        "directed_count_even": directed % 2 == 0,
        "independent": directed == 0,
        "seconds": t_round + t_sum,
    }


def f7_rank(rows: np.ndarray) -> int:
    if rows.size == 0:
        return 0
    A = [[int(x) % 7 for x in row] for row in rows]
    ncols = len(A[0])
    rank = 0
    for col in range(ncols):
        piv = None
        for r in range(rank, len(A)):
            if A[r][col] % 7 != 0:
                piv = r
                break
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = pow(A[rank][col] % 7, -1, 7)
        A[rank] = [(x * inv) % 7 for x in A[rank]]
        for r in range(len(A)):
            if r != rank and A[r][col] % 7 != 0:
                fac = A[r][col] % 7
                A[r] = [(A[r][c] - fac * A[rank][c]) % 7 for c in range(ncols)]
        rank += 1
        if rank == len(A):
            break
    return rank


def explicit_dft(P: np.ndarray, chi: tuple[int, ...]) -> complex:
    dots = (P @ np.asarray(chi, dtype=np.int64)) % 7
    return complex(np.exp(-2j * np.pi * dots / 7.0).sum())


def explicit_dft_crosscheck(P: np.ndarray, xh: np.ndarray, d: int, seed: int) -> dict:
    shp = (7,) * d
    flat = np.abs(xh).ravel()
    n = 7 ** d
    order = np.argsort(flat[1:])[::-1][:8] + 1
    indices = [int(i) for i in order]
    rng = random.Random(seed)
    indices += [rng.randrange(1, n) for _ in range(24)]
    indices = [0] + indices
    max_complex_diff = 0.0
    max_mag_diff = 0.0
    for idx in indices:
        chi = tuple(int(v) for v in np.unravel_index(idx, shp))
        val = explicit_dft(P, chi)
        ref = xh[chi]
        max_complex_diff = max(max_complex_diff, abs(val - complex(ref)))
        max_mag_diff = max(max_mag_diff, abs(abs(val) - abs(ref)))
    argmax_idx = int(np.argmax(flat[1:])) + 1
    argmax_freq = tuple(int(v) for v in np.unravel_index(argmax_idx, shp))
    val_argmax = explicit_dft(P, argmax_freq)
    return {
        "method": "direct complex sums at zero, top-8 nonprincipal and 24 deterministic random modes",
        "frequencies_checked": len(indices),
        "max_abs_complex_difference_vs_numpy_fftn": float(max_complex_diff),
        "max_abs_magnitude_difference_vs_numpy_fftn": float(max_mag_diff),
        "zero_freq_explicit_abs": float(abs(explicit_dft(P, (0,) * d))),
        "argmax_freq": list(argmax_freq),
        "argmax_freq_explicit_abs": float(abs(val_argmax)),
        "argmax_freq_numpy_abs": float(flat[argmax_idx]),
        "argmax_freq_abs_difference": float(abs(abs(val_argmax) - flat[argmax_idx])),
        "all_agree_within_1e-8": bool(max_mag_diff < 1e-8),
    }


def dense_kronecker_dft_check(x: np.ndarray, xh: np.ndarray, d: int) -> dict:
    t0 = time.perf_counter()
    W = np.exp(-2j * np.pi * (np.arange(7)[:, None] * np.arange(7)[None, :]) / 7.0)
    V = W
    for _ in range(d - 1):
        V = np.kron(V, W)
    dense = V @ x.reshape(-1)
    dt = time.perf_counter() - t0
    diff = np.abs(dense - xh.reshape(-1))
    a = np.abs(dense)
    amax_idx = int(np.argmax(a[1:])) + 1
    freq = tuple(int(v) for v in np.unravel_index(amax_idx, (7,) * d))
    return {
        "method": "full dense matrix product (W^{otimes d}) @ vec(x)",
        "matrix_shape": [int(V.shape[0]), int(V.shape[1])],
        "max_abs_complex_difference_vs_numpy_fftn": float(diff.max()),
        "dense_max_nonprincipal_abs_over_M": float(a[amax_idx] / float(x.reshape(-1).sum())),
        "dense_max_nonprincipal_freq": list(freq),
        "seconds": dt,
    }


def analyse_record(rec: dict) -> dict:
    d = int(rec["d"])
    M_declared = int(rec["M"])
    t_rec0 = time.perf_counter()
    log(f"loading {rec['name']} ({rec['role']})")
    pts, file_info = load_record(rec)
    t_load = time.perf_counter() - t_rec0
    M = len(pts)
    n = 7 ** d

    S = set(pts)
    dup = {"distinct_points": len(S), "duplicate_points": M - len(S), "no_duplicates": len(S) == M}

    log(f"direct set independence check {rec['name']} (d={d}, M={M})")
    direct = pure_python_direct_independence(pts, d)

    log(f"building indicator and FFT {rec['name']}")
    t_fft0 = time.perf_counter()
    shp = (7,) * d
    x = np.zeros(shp, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    t_fft = time.perf_counter() - t_fft0
    a = np.abs(xh)
    a2 = a * a
    flat = a.ravel()
    total2 = float(a2.sum())
    parseval_raw_ratio = total2 / float(n * M)
    parseval_rel_err = parseval_raw_ratio - 1.0
    principal_mass = float(a2.ravel()[0] / total2)
    nonprincipal_mass = 1.0 - principal_mass

    amax_all = float(flat.max())
    nonprincipal_slice = flat[1:]
    argmax_np = int(np.argmax(nonprincipal_slice)) + 1
    amax_non = float(flat[argmax_np])
    argmax_freq = tuple(int(v) for v in np.unravel_index(argmax_np, shp))
    tol_count = 1e-9 * M
    n_maximizers = int(np.count_nonzero(np.abs(nonprincipal_slice - amax_non) <= tol_count))
    order = np.argsort(nonprincipal_slice)[::-1][:5] + 1
    top_modes = []
    for idx in order:
        chi = tuple(int(v) for v in np.unravel_index(int(idx), shp))
        top_modes.append({"freq": list(chi), "abs_xhat": float(flat[int(idx)]), "abs_over_M": float(flat[int(idx)] / M)})

    bc = np.zeros(shp, dtype=np.int16)
    outside_one_coord = ((np.arange(7) == 3) | (np.arange(7) == 4)).astype(np.int16)
    for j in range(d):
        shape = [1] * d
        shape[j] = 7
        bc += outside_one_coord.reshape(shape)
    b1_mask = bc == 1
    b0_mask = bc == 0
    b1_total = float(a2[b1_mask].sum() / total2)
    b1_nonprincipal = b1_total / nonprincipal_mass
    b0_nonprincipal = float(a2[b0_mask].sum() / total2) - principal_mass
    heavy_threshold = 0.25
    heavy_mask = b1_mask & (a / float(M) > heavy_threshold)
    heavy_count = int(np.count_nonzero(heavy_mask))
    heavy_rows = np.argwhere(heavy_mask)
    heavy_rank = f7_rank(heavy_rows) if heavy_rows.size else 0
    l4_all = float(np.sum(a2 * a2) / float(M ** 4))
    l4_nonprincipal = float(np.sum(a2.ravel()[1:] ** 2) / float(M ** 4))

    log(f"autocorrelation integer check {rec['name']}")
    autocorr = fft_autocorrelation_integer_check(xh, pts, d)

    log(f"explicit DFT cross-check {rec['name']}")
    P = np.asarray(pts, dtype=np.int64)
    t_exp0 = time.perf_counter()
    explicit = explicit_dft_crosscheck(P, xh, d, seed=20261220 + d + M)
    dense = None
    if d == 4:
        dense = dense_kronecker_dft_check(x, xh, d)
    t_exp = time.perf_counter() - t_exp0
    scipy_check = None
    try:
        from scipy import fft as _scipy_fft  # type: ignore

        t_s0 = time.perf_counter()
        xh_scipy = _scipy_fft.fftn(x, workers=1)
        t_s = time.perf_counter() - t_s0
        a_scipy = np.abs(xh_scipy)
        flat_s = a_scipy.ravel()
        idx_s = int(np.argmax(flat_s[1:])) + 1
        scipy_check = {
            "method": "scipy.fft.fftn(x, workers=1)",
            "scipy_version": __import__("scipy").__version__,
            "max_abs_complex_difference_vs_numpy_fftn": float(np.max(np.abs(xh_scipy - xh))),
            "scipy_max_nonprincipal_abs_over_M": float(flat_s[idx_s] / M),
            "max_nonprincipal_over_M_difference_vs_numpy": float(abs(flat_s[idx_s] / M - amax_non / M)),
            "scipy_max_nonprincipal_freq": [int(v) for v in np.unravel_index(idx_s, shp)],
            "seconds": t_s,
        }
    except Exception as exc:  # noqa: BLE001 - optional second implementation
        scipy_check = {"available": False, "error": f"{type(exc).__name__}: {exc}"}

    recomputed = {
        "name": rec["name"],
        "d": d,
        "M": M,
        "n": n,
        "independent": bool(direct["independent"] and autocorr["independent"] and dup["no_duplicates"]),
        "adjacent_pairs": int(direct["unordered_adjacent_pairs"]),
        "M_root": float(M ** (1.0 / d)),
        "M_over_theta_d": float(M / (THETA ** d)),
        "parseval_check": float(parseval_raw_ratio),
        "principal_mass_fraction": float(principal_mass),
        "nonprincipal_mass_fraction": float(nonprincipal_mass),
        "max_nonprincipal_abs_xhat_over_M": float(amax_non / M),
        "b1_mass_fraction_total": float(b1_total),
        "b1_mass_fraction_nonprincipal": float(b1_nonprincipal),
        "b0_nonprincipal_mass_fraction": float(b0_nonprincipal),
        "b0_nonprincipal_over_nonprincipal_mass_fraction": float(b0_nonprincipal / nonprincipal_mass),
        "b0_total_mass_fraction": float(a2[b0_mask].sum() / total2),
        "l4_energy_over_M4": float(l4_all),
        "additive_energy_random_ratio": float(l4_all),
        "heavy_b1_count": int(heavy_count),
        "heavy_b1_default_threshold": float(heavy_threshold),
        "heavy_b1_f7_rank": int(heavy_rank),
        "max_nonprincipal_freq": [int(v) for v in argmax_freq],
    }

    fourier = {
        "convention": "xhat(chi)=sum_v x(v) exp(-2*pi*i*chi.v/7), numpy fftn unnormalised; chi=0 is flat index 0",
        "M": M, "n": n,
        "principal_abs_xhat": float(flat[0]),
        "principal_abs_xhat_minus_M": float(abs(flat[0] - M)),
        "max_all_abs_xhat": float(amax_all),
        "max_nonprincipal_abs_xhat": float(amax_non),
        "max_nonprincipal_abs_xhat_over_M": float(amax_non / M),
        "max_nonprincipal_freq": [int(v) for v in argmax_freq],
        "n_maximizers_within_1e-9M": int(n_maximizers),
        "sum_xhat_squared": float(total2),
        "expected_n_times_M": float(n * M),
        "parseval_ratio_sum_over_nM": float(parseval_raw_ratio),
        "parseval_relative_error": float(parseval_rel_err),
        "principal_mass_fraction": float(principal_mass),
        "nonprincipal_mass_fraction": float(nonprincipal_mass),
        "l4_energy_all_modes_over_M4": float(l4_all),
        "l4_energy_nonprincipal_over_M4": float(l4_nonprincipal),
        "b1_mass_fraction_total": float(b1_total),
        "b1_mass_fraction_nonprincipal": float(b1_nonprincipal),
        "b0_nonprincipal_mass_fraction": float(b0_nonprincipal),
        "b0_nonprincipal_over_nonprincipal_mass_fraction": float(b0_nonprincipal / nonprincipal_mass),
        "b0_total_mass_fraction": float(a2[b0_mask].sum() / total2),
        "heavy_b1_count_threshold_025": int(heavy_count),
        "heavy_b1_f7_rank": int(heavy_rank),
        "top5_nonprincipal_modes": top_modes,
    }
    runtime = {
        "load_seconds": float(t_load),
        "direct_pure_python_independence_seconds": float(direct["seconds"]),
        "fft_numpy_seconds": float(t_fft),
        "autocorrelation_seconds": float(autocorr["seconds"]),
        "explicit_dft_seconds": float(t_exp),
        "total_record_seconds": float(time.perf_counter() - t_rec0),
    }
    return {
        "name": rec["name"],
        "role": rec["role"],
        "d": d,
        "M_declared": M_declared,
        "source_path_repo_relative": rec["rel_path"],
        "file": file_info,
        "duplicates": dup,
        "direct_independence": direct,
        "fft_autocorrelation": autocorr,
        "fourier": fourier,
        "explicit_dft_crosscheck": explicit,
        "dense_kronecker_dft_check": dense,
        "scipy_crosscheck": scipy_check,
        "recomputed_canonical_fields": recomputed,
        "timings_seconds": runtime,
        "_points_set_for_relation": S,
    }


# ---------------------------------------------------------------------------
# Canonical round-1 comparison
# ---------------------------------------------------------------------------
FLOAT_FIELDS = [
    "M_root", "M_over_theta_d", "parseval_check", "principal_mass_fraction",
    "nonprincipal_mass_fraction", "max_nonprincipal_abs_xhat_over_M",
    "b1_mass_fraction_total", "b1_mass_fraction_nonprincipal",
    "b0_nonprincipal_mass_fraction", "l4_energy_over_M4",
    "additive_energy_random_ratio", "heavy_b1_default_threshold",
]
EXACT_FIELDS = ["name", "d", "M", "n", "independent", "adjacent_pairs", "heavy_b1_count", "heavy_b1_f7_rank", "max_nonprincipal_freq"]


def compare_canonical(records: dict) -> dict:
    path = REPO / CANONICAL_STATS_REL
    out: dict = {
        "path_repo_relative": CANONICAL_STATS_REL,
        "path_absolute": str(path),
        "exists": path.is_file(),
        "note": "Round-1 canonical_stats.json predates the E3 correction: it contains M1109_d6, not the corrected M=1118 records.",
    }
    if not path.is_file():
        out["error"] = "canonical_stats.json not found"
        return out
    with path.open("r", encoding="utf-8") as fh:
        canon_list = json.load(fh)
    canon = {c["name"]: c for c in canon_list}
    out["canonical_record_names"] = sorted(canon.keys())
    out["canonical_d6_name"] = "M1109_d6" if "M1109_d6" in canon else None
    out["canonical_has_corrected_M1118_record"] = any("1118" in n for n in canon)
    out["canonical_d6_is_stale_after_E3"] = bool(
        "M1109_d6" in canon and not any("1118" in n for n in canon)
    )
    per_record = {}
    overall_max = 0.0
    overall_max_where = None
    exact_mismatches = []
    for rec in RECORDS:
        cname = rec.get("canonical_name")
        if not cname:
            per_record[rec["name"]] = {"canonical_entry": None, "status": "no_canonical_entry_for_corrected_d6_record"}
            continue
        mine = records[rec["name"]]["recomputed_canonical_fields"]
        if cname not in canon:
            per_record[rec["name"]] = {"error": f"missing canonical entry {cname}"}
            exact_mismatches.append({"record": rec["name"], "field": "<record>", "issue": "missing canonical entry"})
            continue
        theirs = canon[cname]
        diffs = {}
        field_max = 0.0
        field_max_where = None
        for f in FLOAT_FIELDS:
            if f not in theirs:
                exact_mismatches.append({"record": rec["name"], "field": f, "issue": "missing field in canonical"})
                continue
            diff = abs(float(mine[f]) - float(theirs[f]))
            diffs[f] = diff
            if diff > field_max:
                field_max = diff
                field_max_where = f
            if diff > overall_max:
                overall_max = diff
                overall_max_where = {"record": rec["name"], "canonical_name": cname, "field": f,
                                     "mine": float(mine[f]), "canonical": float(theirs[f])}
        for f in EXACT_FIELDS:
            if f not in theirs:
                exact_mismatches.append({"record": rec["name"], "field": f, "issue": "missing field in canonical"})
                continue
            mine_val = mine[f]
            their_val = theirs[f]
            if f == "name":
                # canonical entry name differs for the mapped old d6 record; do not count as numeric mismatch
                continue
            if mine_val != their_val:
                exact_mismatches.append({"record": rec["name"], "field": f, "mine": mine_val, "canonical": their_val})
        per_record[rec["name"]] = {
            "canonical_entry": cname,
            "canonical_M": theirs.get("M"),
            "float_abs_discrepancies": diffs,
            "float_max_abs_discrepancy": float(field_max),
            "float_max_abs_discrepancy_field": field_max_where,
            "exact_fields_matching": all(
                (f in theirs and (f == "name" or mine[f] == theirs[f])) for f in EXACT_FIELDS
            ),
            "status": "matched",
        }
    out["per_record"] = per_record
    out["float_fields_compared"] = len(FLOAT_FIELDS)
    out["exact_fields_compared"] = len(EXACT_FIELDS)
    out["max_abs_discrepancy_float_fields"] = float(overall_max)
    out["max_abs_discrepancy_detail"] = overall_max_where
    out["exact_mismatches"] = exact_mismatches
    out["all_comparable_fields_match"] = bool(len(exact_mismatches) == 0 and overall_max <= 1e-12)
    return out


# ---------------------------------------------------------------------------
# (2b) Compare with contrib/p3-w01 and p3-w02 outputs (generic extraction)
# ---------------------------------------------------------------------------
TARGET_KEY_TOKENS = (
    "max_nonprincipal_abs_xhat_over_m",
    "max_nonprincipal_abs_xhat",
    "bohr_linf",
    "max_abs_xhat_over_m",
    "max_xhat_over_m",
    "max_nonprincipal_over_m",
)
RECORD_LABEL_KEYS = ("name", "record", "record_name", "code", "code_name", "label", "id", "dataset")


def extract_contrib_agent(agent: str, records: dict) -> dict:
    dpath = CONTRIB / agent
    res: dict = {
        "agent": agent,
        "dir_repo_relative": str(dpath.relative_to(REPO)),
        "present": dpath.is_dir(),
        "files": [],
        "extracted_metric_entries": [],
        "comparisons": [],
        "notes": [],
    }
    if not dpath.is_dir():
        res["notes"].append("contrib directory absent")
        return res
    for p in sorted(dpath.rglob("*")):
        if not p.is_file():
            continue
        res["files"].append({"path": str(p.relative_to(dpath)), "bytes": p.stat().st_size})
    record_names = {r["name"] for r in RECORDS} | {
        records[r["name"]]["recomputed_canonical_fields"]["name"] for r in RECORDS
    }
    # map alternative names/aliases to canonical record names
    aliases = {
        "d4_108": "M108_d4", "M108": "M108_d4", "108": "M108_d4",
        "d5_367": "M367_d5", "M367": "M367_d5", "367": "M367_d5",
        "M1109_d6": "M1109_d6_pre_correction", "M1109": "M1109_d6_pre_correction", "1109": "M1109_d6_pre_correction",
        "M1118_d6": "M1118_d6_chiral_stage25", "M1118": "M1118_d6_chiral_stage25", "1118": "M1118_d6_chiral_stage25",
        "M3670_d7": "M3670_d7", "M3670": "M3670_d7", "3670": "M3670_d7",
        "M3686_d7": "M3686_d7", "M3686": "M3686_d7", "3686": "M3686_d7",
        "d7_3670": "M3670_d7", "d7_3686": "M3686_d7",
    }
    mine_vals = {r["name"]: records[r["name"]]["recomputed_canonical_fields"]["max_nonprincipal_abs_xhat_over_M"] for r in RECORDS}

    def norm_label(s: str) -> str | None:
        s = str(s)
        if s in record_names:
            return s
        if s in aliases:
            return aliases[s]
        for rn in record_names:
            if rn in s:
                return rn
        for a, rn in aliases.items():
            if a == s:
                return rn
        return None

    def walk(node, path, parent_label=None):
        if isinstance(node, dict):
            label = parent_label
            for k in RECORD_LABEL_KEYS:
                if k in node and isinstance(node[k], (str, int)) and not isinstance(node[k], bool):
                    cand = norm_label(str(node[k]))
                    if cand:
                        label = cand
                        break
            for k, v in node.items():
                kl = str(k).lower()
                is_target = any(tok in kl for tok in TARGET_KEY_TOKENS)
                if is_target and isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(float(v)):
                    lab = label
                    if lab is None and isinstance(k, str):
                        lab = norm_label(k)
                    entry = {"json_path": path + [str(k)], "key": str(k), "value": float(v), "label": lab}
                    if lab is not None and "over_M" in k or (lab is not None and "bohr_linf" in kl):
                        mv = mine_vals.get(lab)
                        if mv is not None:
                            entry["mine"] = mv
                            entry["abs_diff"] = abs(float(v) - mv)
                    res["extracted_metric_entries"].append(entry)
                # mapping record-name -> dict/number
                sub_label = norm_label(str(k))
                if sub_label and isinstance(v, (int, float)) and not isinstance(v, bool) and is_target:
                    res["extracted_metric_entries"].append({"json_path": path + [str(k)], "key": str(k), "value": float(v), "label": sub_label})
                walk(v, path + [str(k)], sub_label if sub_label else label)
        elif isinstance(node, list):
            for i, v in enumerate(node):
                walk(v, path + [str(i)], parent_label)

    for p in sorted(dpath.rglob("*.json")):
        if p.name in ("submission.json",):
            continue
        try:
            with p.open("r", encoding="utf-8") as fh:
                obj = json.load(fh)
        except Exception as exc:  # noqa: BLE001
            res["notes"].append(f"skip unreadable JSON {p.name}: {type(exc).__name__}")
            continue
        walk(obj, [str(p.relative_to(dpath))])

    # compare: for each record label that got a scalar numeric target value, compute abs diff
    by_label: dict = {}
    for e in res["extracted_metric_entries"]:
        if e.get("label") is None:
            continue
        by_label.setdefault(e["label"], []).append(e)
    comparisons = []
    for lab, entries in sorted(by_label.items()):
        mv = mine_vals.get(lab)
        vals = sorted({e["value"] for e in entries})
        comp = {"record": lab, "mine": mv, "extracted_values": vals, "json_paths": [e["json_path"] for e in entries]}
        if mv is not None:
            comp["max_abs_diff_vs_my_bohr_linf"] = max(abs(v - mv) for v in vals)
        comparisons.append(comp)
    res["comparisons"] = comparisons
    if not by_label:
        res["notes"].append("no numeric Fourier-bias metric entries extracted (schema not recognised, or outputs absent)")
    return res


# ---------------------------------------------------------------------------
# (2c) Explicit comparisons with p3-w01, p3-w02 and p3-w12 output schemas
# ---------------------------------------------------------------------------
def compare_p3w01_explicit(raw_records: dict) -> dict:
    path = CONTRIB / "p3-w01" / "output.json"
    res: dict = {"path_repo_relative": str(path.relative_to(REPO)), "exists": path.is_file()}
    if not path.is_file():
        res["status"] = "p3-w01 output.json not present at scan time"
        return res
    with path.open("r", encoding="utf-8") as fh:
        o = json.load(fh)
    table = (o.get("corrected_benchmark") or {}).get("canonical_table") or []
    idmap = {
        "d4_M108": "M108_d4", "d5_M367": "M367_d5", "d6_M1118": "M1118_d6_chiral_stage25",
        "d7_M3670": "M3670_d7", "d7_M3686": "M3686_d7",
    }
    per_record = {}
    numeric_max = 0.0
    numeric_where = None
    exact_mismatches = []
    for row in table:
        rid = row.get("record_id")
        name = idmap.get(rid)
        if name is None:
            continue
        mine = raw_records[name]
        fq = mine["fourier"]
        ac = mine["fft_autocorrelation"]
        direct = mine["direct_independence"]
        rc = mine["recomputed_canonical_fields"]
        exact_pairs = {
            "d": (row.get("d"), mine["d"]),
            "M": (row.get("M"), mine["M_declared"]),
            "sha256": (row.get("sha256"), mine["file"]["sha256"]),
            "unique_points": (row.get("unique_points"), mine["duplicates"]["distinct_points"]),
            "duplicate_points": (row.get("duplicate_points"), mine["duplicates"]["duplicate_points"]),
            "exact_integer_adjacent_unordered_pairs": (
                (row.get("exact_integer_autocorrelation") or {}).get("adjacent_unordered_pairs"),
                direct["unordered_adjacent_pairs"],
            ),
            "fft_adjacent_unordered_pairs": (
                (row.get("fft_autocorrelation_check") or {}).get("fft_adjacent_unordered_pairs"),
                ac["unordered_adjacent_pairs"],
            ),
            "all_checks_passed": (row.get("all_checks_passed"), True),
        }
        for k, (theirs, ours) in exact_pairs.items():
            if theirs != ours:
                exact_mismatches.append({"record": name, "field": k, "theirs": theirs, "ours": ours})
        pairs = {
            "M_pow_1_over_d_vs_M_root": (row.get("M_pow_1_over_d"), rc["M_root"]),
            "M_over_theta_pow_d": (row.get("M_over_theta_pow_d"), rc["M_over_theta_d"]),
            "theta_c7_vartheta": (row.get("theta_c7_vartheta"), THETA),
            "parseval_relative_error": (
                (row.get("parseval_check") or {}).get("relative_error"), abs(fq["parseval_relative_error"])
            ),
            "fft_max_rounding_residual": (
                (row.get("fft_autocorrelation_check") or {}).get("max_rounding_residual"),
                ac["max_abs_rounding_residual"],
            ),
        }
        fd = {}
        for k, (theirs, ours) in pairs.items():
            if theirs is None:
                continue
            diff = abs(float(theirs) - float(ours))
            fd[k] = diff
            if diff > numeric_max:
                numeric_max = diff
                numeric_where = {"record": name, "field": k, "theirs": theirs, "ours": ours}
        per_record[name] = {
            "p3_w01_record_id": rid,
            "numeric_abs_discrepancies": fd,
            "numeric_max_abs_discrepancy": max(fd.values()) if fd else 0.0,
        }
    summary = o.get("summary", {})
    res.update({
        "status": "compared",
        "schema": o.get("schema"),
        "records_compared": sorted(per_record.keys()),
        "per_record": per_record,
        "max_abs_discrepancy_numeric_fields": float(numeric_max),
        "max_abs_discrepancy_detail": numeric_where,
        "exact_mismatches": exact_mismatches,
        "all_comparable_fields_match": bool(len(exact_mismatches) == 0 and numeric_max <= 1e-12),
        "summary_relevant": {
            k: summary.get(k) for k in (
                "canonical_d6_M", "superseded_d6_M", "distinct_1118_point_sets",
                "intersection_1118_sets", "union_1118_sets", "all_checks_passed",
                "sync_01_all_claims_verified",
            )
        },
        "note": "p3-w01 is a provenance/independence audit and does not compute Fourier biases; comparison covers sha256, coordinate counts, adjacency, Parseval and autocorrelation residuals.",
    })
    return res


def compare_p3w02_explicit(raw_records: dict) -> dict:
    path = CONTRIB / "p3-w02" / "output.json"
    res: dict = {"path_repo_relative": str(path.relative_to(REPO)), "exists": path.is_file()}
    if not path.is_file():
        res["status"] = "p3-w02 output.json not present at scan time"
        return res
    with path.open("r", encoding="utf-8") as fh:
        o = json.load(fh)
    recs = {}
    for r in list(o.get("canonical_records") or []) + list(o.get("side_records") or []):
        recs[r.get("name")] = r
    mapping = {
        "M108_d4": "M108_d4", "M367_d5": "M367_d5",
        "M1118_d6": "M1118_d6_chiral_stage25",
        "M3670_d7": "M3670_d7", "M3686_d7": "M3686_d7",
        "M1109_d6_old": "M1109_d6_pre_correction",
        "M1118_d6_cycle2": "M1118_d6_cycle2",
    }
    numeric_max = 0.0
    numeric_where = None
    exact_mismatches = []
    per_record = {}
    for theirname, mine_name in mapping.items():
        t = recs.get(theirname)
        if t is None:
            exact_mismatches.append({"record": theirname, "field": "<record>", "issue": "missing from p3-w02 output"})
            continue
        m = raw_records[mine_name]
        fq = m["fourier"]
        rc = m["recomputed_canonical_fields"]
        ac = m["fft_autocorrelation"]
        exact_pairs = {
            "d": (t.get("d"), m["d"]),
            "M": (t.get("M"), m["M_declared"]),
            "n": (t.get("n"), fq["n"]),
            "max_nonprincipal_freq": (t.get("max_nonprincipal_freq"), fq["max_nonprincipal_freq"]),
            "adjacent_pairs": ((t.get("independence_audit") or {}).get("adjacent_pairs"), ac["unordered_adjacent_pairs"]),
            "independent": ((t.get("independence_audit") or {}).get("independent"), True),
            "heavy_b1_count": ((t.get("heavy_b1") or {}).get("count"), rc["heavy_b1_count"]),
            "heavy_b1_f7_rank": ((t.get("heavy_b1") or {}).get("f7_rank"), rc["heavy_b1_f7_rank"]),
        }
        for k, (theirs, ours) in exact_pairs.items():
            if theirs != ours:
                exact_mismatches.append({"record": mine_name, "field": k, "theirs": theirs, "ours": ours})
        pairs = {
            "M_root": (t.get("M_root"), rc["M_root"]),
            "max_nonprincipal_abs_xhat_over_M": (
                t.get("max_nonprincipal_abs_xhat_over_M"), rc["max_nonprincipal_abs_xhat_over_M"]
            ),
            "principal_mass_fraction": (t.get("principal_mass_fraction"), fq["principal_mass_fraction"]),
            "nonprincipal_mass_fraction": (t.get("nonprincipal_mass_fraction"), fq["nonprincipal_mass_fraction"]),
            "b1_nonprincipal_mass_fraction": (
                t.get("nonprincipal_b1_mass_fraction"), fq["b1_mass_fraction_nonprincipal"]
            ),
            "b0_nonprincipal_over_nonprincipal_mass_fraction": (
                t.get("b0_nonprincipal_mass_fraction"), rc["b0_nonprincipal_over_nonprincipal_mass_fraction"]
            ),
            "b0_nonprincipal_mass_fraction_over_total": (
                t.get("b0_nonprincipal_mass_fraction_over_total"), fq["b0_nonprincipal_mass_fraction"]
            ),
            "b0_total_mass_fraction": (t.get("b0_total_mass_fraction"), rc["b0_total_mass_fraction"]),
            "l4_sum_abs_xhat4_over_M4": (
                (t.get("l4_additive_energy") or {}).get("sum_abs_xhat4_over_M4_float"),
                fq["l4_energy_all_modes_over_M4"],
            ),
            "parseval_relative_error": (
                (t.get("parseval") or {}).get("relative_error"), abs(fq["parseval_relative_error"])
            ),
            "autocorrelation_rounding_max_abs_error": (
                (t.get("independence_audit") or {}).get("autocorrelation_rounding_max_abs_error"),
                ac["max_abs_rounding_residual"],
            ),
        }
        fd = {}
        for k, (theirs, ours) in pairs.items():
            if theirs is None:
                continue
            diff = abs(float(theirs) - float(ours))
            fd[k] = diff
            if diff > numeric_max:
                numeric_max = diff
                numeric_where = {"record": mine_name, "field": k, "theirs": theirs, "ours": ours}
        per_record[mine_name] = {
            "p3_w02_name": theirname,
            "numeric_abs_discrepancies": fd,
            "numeric_max_abs_discrepancy": max(fd.values()) if fd else 0.0,
        }
    res.update({
        "status": "compared",
        "records_compared": sorted(per_record.keys()),
        "per_record": per_record,
        "max_abs_discrepancy_numeric_fields": float(numeric_max),
        "max_abs_discrepancy_detail": numeric_where,
        "exact_mismatches": exact_mismatches,
        "all_comparable_fields_match": bool(len(exact_mismatches) == 0 and numeric_max <= 1e-12),
        "d6_set_relations": o.get("d6_set_relations"),
        "finite_only_warning": o.get("finite_only_warning"),
        "note": "p3-w02 canonical_records has 5 corrected codes; side_records adds old M1109 and cycle2. Compared 7 records in total (max_nonprincipal bias, frequencies, masses, L4, heavy counts/rank, Parseval, autocorrelation residual).",
    })
    return res


def compare_p3w12_explicit(raw_records: dict) -> dict:
    path = CONTRIB / "p3-w12" / "output.json"
    res: dict = {"path_repo_relative": str(path.relative_to(REPO)), "exists": path.is_file()}
    if not path.is_file():
        res["status"] = "p3-w12 output.json not present at scan time"
        return res
    try:
        with path.open("r", encoding="utf-8") as fh:
            o = json.load(fh)
    except Exception as exc:  # noqa: BLE001
        res["error"] = f"cannot parse p3-w12 output.json: {type(exc).__name__}: {exc}"
        return res
    entries = {}
    entries.update(o.get("per_code_canonical") or {})
    entries.update(o.get("per_code_sensitivity") or {})
    mapping = {
        "M108_d4": "M108_d4", "M367_d5": "M367_d5", "M1118_d6": "M1118_d6_chiral_stage25",
        "M3670_d7": "M3670_d7", "M3686_d7": "M3686_d7",
        "M1109_d6_round1": "M1109_d6_pre_correction", "M1118_d6_cycle2": "M1118_d6_cycle2",
    }
    numeric_max = 0.0
    numeric_where = None
    exact_mismatches = []
    per_record = {}
    for theirname, mine_name in mapping.items():
        t = entries.get(theirname)
        if t is None:
            exact_mismatches.append({"record": theirname, "field": "<record>", "issue": "missing from p3-w12 output"})
            continue
        m = raw_records[mine_name]
        fq = m["fourier"]
        rc = m["recomputed_canonical_fields"]
        margins = t.get("margins") or {}
        diag = t.get("diagnostics") or {}
        exact_pairs = {
            "d": (t.get("d"), m["d"]), "M": (t.get("M"), m["M_declared"]),
            "sha256": (t.get("sha256"), m["file"]["sha256"]),
        }
        for k, (theirs, ours) in exact_pairs.items():
            if theirs != ours:
                exact_mismatches.append({"record": mine_name, "field": k, "theirs": theirs, "ours": ours})
        pairs = {
            "margins.bohr_linf": (margins.get("bohr_linf"), rc["max_nonprincipal_abs_xhat_over_M"]),
            "margins.l4np": (margins.get("l4np"), fq["l4_energy_nonprincipal_over_M4"]),
            "margins.b0_leakage": (margins.get("b0_leakage"), rc["b0_nonprincipal_over_nonprincipal_mass_fraction"]),
            "diagnostics.max_nonprincipal_abs_xhat_over_M": (
                diag.get("max_nonprincipal_abs_xhat_over_M"), rc["max_nonprincipal_abs_xhat_over_M"]
            ),
            "diagnostics.l4_all_over_M4": (diag.get("l4_all_over_M4"), fq["l4_energy_all_modes_over_M4"]),
            "diagnostics.b1_mass_fraction_nonprincipal": (
                diag.get("b1_mass_fraction_nonprincipal"), fq["b1_mass_fraction_nonprincipal"]
            ),
        }
        fd = {}
        for k, (theirs, ours) in pairs.items():
            if theirs is None:
                continue
            diff = abs(float(theirs) - float(ours))
            fd[k] = diff
            if diff > numeric_max:
                numeric_max = diff
                numeric_where = {"record": mine_name, "field": k, "theirs": theirs, "ours": ours}
        per_record[mine_name] = {
            "p3_w12_name": theirname,
            "numeric_abs_discrepancies": fd,
            "numeric_max_abs_discrepancy": max(fd.values()) if fd else 0.0,
        }
    res.update({
        "status": "compared",
        "records_compared": sorted(per_record.keys()),
        "per_record": per_record,
        "max_abs_discrepancy_numeric_fields": float(numeric_max),
        "max_abs_discrepancy_detail": numeric_where,
        "exact_mismatches": exact_mismatches,
        "all_comparable_fields_match": bool(len(exact_mismatches) == 0 and numeric_max <= 1e-12),
        "status_in_p3w12_output": o.get("status"),
        "theta_bound_claimed_in_p3w12_output": o.get("theta_bound_claimed"),
        "is_candidate_in_p3w12_output": o.get("is_candidate"),
        "e3_pair_check": o.get("e3_pair_check"),
        "note": "Extra cross-check against p3-w12 scaling output (not required by the assignment): bohr_linf, l4np, b0_leakage and diagnostics fields for 7 records.",
    })
    return res


# ---------------------------------------------------------------------------
# (3) Gate-v6 candidate audit
# ---------------------------------------------------------------------------
def check_manifest_metadata(manifest: dict) -> dict:
    checks = {}
    cid = manifest.get("candidate_id")
    checks["candidate_id_nonempty_string"] = bool(isinstance(cid, str) and cid.strip())
    claim = manifest.get("claim")
    checks["claim_len_ge_20"] = bool(isinstance(claim, str) and len(claim.strip()) >= 20)
    definitions = manifest.get("definitions")
    checks["definitions_len_ge_20"] = bool(isinstance(definitions, str) and len(definitions.strip()) >= 20)
    source = manifest.get("source")
    checks["source_pod_agent"] = bool(
        isinstance(source, dict) and isinstance(source.get("pod"), str) and isinstance(source.get("agent"), str)
        and bool(source.get("pod", "").strip()) and bool(source.get("agent", "").strip())
    )
    species = str(manifest.get("species", "")).strip().lower().replace("-", "_").replace(" ", "_")
    checks["species_recognised"] = species in {
        "species1", "species_1", "1", "d_asymptotic_obstruction", "d_asymptotic",
        "species2", "species_2", "2", "multiplicative_functional", "multiplicative",
    }
    novelty = manifest.get("novelty")
    if not isinstance(novelty, dict):
        checks["novelty_object"] = False
    else:
        checks["novelty_object"] = True
        closest = novelty.get("closest_buckets")
        checks["closest_buckets_in_1_to_28"] = bool(
            isinstance(closest, list) and len(closest) > 0
            and all(isinstance(x, int) and not isinstance(x, bool) and 1 <= x <= 28 for x in closest)
        )
        why = novelty.get("why_not_any_closed_bucket")
        checks["why_not_closed_len_ge_40"] = bool(isinstance(why, str) and len(why.strip()) >= 40)
        queries = novelty.get("prior_art_queries")
        checks["prior_art_queries_nonempty"] = bool(
            isinstance(queries, list) and len(queries) > 0
            and all(isinstance(q, str) and q.strip() for q in queries)
        )
    script = manifest.get("script")
    checks["script_field_nonempty_string"] = bool(isinstance(script, str) and script.strip())
    return checks


def deep_diff(a, b, path="", limit=40) -> list:
    """List structural/value differences between two JSON values."""
    diffs = []
    if len(diffs) >= limit:
        return diffs
    if type(a) is not type(b) and not (isinstance(a, (int, float)) and isinstance(b, (int, float))):
        return [{"path": path, "a_type": type(a).__name__, "b_type": type(b).__name__, "a": repr(a)[:120], "b": repr(b)[:120]}]
    if isinstance(a, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a:
                diffs.append({"path": path + "/" + str(k), "issue": "only_in_b", "b": repr(b[k])[:120]})
            elif k not in b:
                diffs.append({"path": path + "/" + str(k), "issue": "only_in_a", "a": repr(a[k])[:120]})
            else:
                diffs.extend(deep_diff(a[k], b[k], path + "/" + str(k), limit - len(diffs)))
            if len(diffs) >= limit:
                break
    elif isinstance(a, list):
        if len(a) != len(b):
            diffs.append({"path": path, "issue": "list_length", "a": len(a), "b": len(b)})
        for i in range(min(len(a), len(b))):
            diffs.extend(deep_diff(a[i], b[i], path + f"[{i}]", limit - len(diffs)))
            if len(diffs) >= limit:
                break
    else:
        if a != b:
            diffs.append({"path": path, "a": a, "b": b})
    return diffs[:limit]


def normalize_gate_for_compare(gate: dict) -> dict:
    """Drop run-dependent gate fields so a stored gate_result can be compared
    with a fresh gate run.

    Volatile top-level keys: evaluated_at_utc, manifest (absolute path), run
    (runtime_seconds/stdout captured from the evaluator process).
    Volatile nested field: checks[id='runtime.within_60_seconds'].observed is
    the measured evaluator wall time and necessarily varies between runs.
    """
    out = {k: v for k, v in gate.items() if k not in ("evaluated_at_utc", "manifest", "run")}
    checks = []
    for c in out.get("checks", []):
        cc = dict(c)
        if cc.get("id") == "runtime.within_60_seconds":
            cc["observed"] = "<runtime-dependent>"
        checks.append(cc)
    out["checks"] = checks
    return out


def run_candidate_audit(cand_dir: Path) -> dict:
    manifest_path = cand_dir / "manifest.json"
    out: dict = {
        "candidate_dir_repo_relative": str(cand_dir.relative_to(REPO)),
        "manifest_path": str(manifest_path),
        "files_present": sorted(p.name for p in cand_dir.iterdir() if p.is_file()) if cand_dir.is_dir() else [],
    }
    try:
        with manifest_path.open("r", encoding="utf-8") as fh:
            manifest = json.load(fh)
    except Exception as exc:  # noqa: BLE001
        out["error"] = f"cannot parse manifest: {type(exc).__name__}: {exc}"
        out["audit_passed"] = False
        return out
    out["candidate_id"] = manifest.get("candidate_id")
    out["species"] = manifest.get("species")
    out["manifest_claim"] = manifest.get("claim")
    out["manifest_metadata_checks"] = check_manifest_metadata(manifest)
    out["manifest_metadata_all_pass"] = all(out["manifest_metadata_checks"].values())
    script_raw = manifest.get("script")
    out["manifest_script_field"] = script_raw
    ok_audit = bool(out["manifest_metadata_all_pass"])
    if not isinstance(script_raw, str) or not script_raw.strip():
        out["error"] = "manifest.script missing"
        out["audit_passed"] = False
        return out
    script = (cand_dir / script_raw).resolve()
    out["evaluator_path"] = str(script)
    out["evaluator_exists"] = script.is_file()
    if not script.is_file():
        out["error"] = "evaluator script missing"
        out["audit_passed"] = False
        return out
    out["evaluator_sha256"] = sha256_file(script)
    out["manifest_sha256"] = sha256_file(manifest_path)

    # fresh evaluator process
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    t0 = time.perf_counter()
    try:
        proc = subprocess.run(
            [sys.executable, "-B", "-W", "error", str(script)],
            cwd=str(script.parent), env=env, capture_output=True, text=True, timeout=60, check=False,
        )
        eval_runtime = time.perf_counter() - t0
        out["fresh_evaluator"] = {
            "exit_code": proc.returncode,
            "runtime_seconds": round(eval_runtime, 6),
            "stderr": proc.stderr[:2000],
            "stdout_bytes": len(proc.stdout),
        }
        fresh_out = None
        try:
            fresh_out = json.loads(proc.stdout)
            out["fresh_evaluator"]["stdout_parses_json"] = True
        except Exception as exc:  # noqa: BLE001
            out["fresh_evaluator"]["stdout_parses_json"] = False
            out["fresh_evaluator"]["json_error"] = f"{type(exc).__name__}: {exc}"
        out["fresh_evaluator"]["exit_zero"] = proc.returncode == 0
        if proc.returncode != 0 or fresh_out is None:
            ok_audit = False
    except subprocess.TimeoutExpired:
        out["fresh_evaluator"] = {"timeout": True, "exit_zero": False}
        fresh_out = None
        ok_audit = False

    # stored output.json comparison
    stored_out_path = cand_dir / "output.json"
    out["stored_output_json_exists"] = stored_out_path.is_file()
    stored_out = None
    if stored_out_path.is_file():
        try:
            with stored_out_path.open("r", encoding="utf-8") as fh:
                stored_out = json.load(fh)
            out["stored_output_json_parses"] = True
        except Exception as exc:  # noqa: BLE001
            out["stored_output_json_parses"] = False
            out["stored_output_json_error"] = f"{type(exc).__name__}: {exc}"
    if stored_out is not None and fresh_out is not None:
        out["output_json_equals_fresh_stdout_semantically"] = bool(stored_out == fresh_out)
        if stored_out != fresh_out:
            out["output_json_vs_stdout_diff"] = deep_diff(stored_out, fresh_out)
            ok_audit = False
        # text equality ignoring whitespace/trailing newline if possible
        try:
            with stored_out_path.open("r", encoding="utf-8") as fh:
                stored_text = fh.read()
            out["output_json_text_equals_stdout_ignoring_trailing_newline"] = bool(
                stored_text.rstrip() == proc.stdout.rstrip()
            )
        except Exception:  # noqa: BLE001
            pass
    else:
        out["output_json_equals_fresh_stdout_semantically"] = False
        ok_audit = False

    # fresh gate v6 run
    fresh_gate_dir = HERE / "candidate_audit"
    fresh_gate_dir.mkdir(parents=True, exist_ok=True)
    safe_cid = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(manifest.get("candidate_id", cand_dir.name)))
    fresh_gate_path = fresh_gate_dir / f"{safe_cid}_fresh_gate_result.json"
    t1 = time.perf_counter()
    try:
        gproc = subprocess.run(
            [sys.executable, "-B", "-W", "error", str(GATE_PATH), "--manifest", str(manifest_path),
             "--json-out", str(fresh_gate_path)],
            cwd=str(CAMPAIGN), env=env, capture_output=True, text=True, timeout=180, check=False,
        )
        out["fresh_gate"] = {
            "exit_code": gproc.returncode,
            "runtime_seconds": round(time.perf_counter() - t1, 6),
            "stderr": gproc.stderr[:2000],
            "json_out_path": str(fresh_gate_path),
        }
        fresh_gate = None
        if fresh_gate_path.is_file():
            with fresh_gate_path.open("r", encoding="utf-8") as fh:
                fresh_gate = json.load(fh)
            out["fresh_gate"]["passed"] = fresh_gate.get("passed")
            out["fresh_gate"]["failed_checks"] = fresh_gate.get("failed_checks")
            out["fresh_gate"]["gate_version"] = fresh_gate.get("gate_version")
            out["fresh_gate"]["checks_total"] = len(fresh_gate.get("checks", []))
            out["fresh_gate"]["checks_passed"] = sum(1 for c in fresh_gate.get("checks", []) if c.get("passed"))
        else:
            out["fresh_gate"]["json_missing"] = True
            ok_audit = False
    except subprocess.TimeoutExpired:
        out["fresh_gate"] = {"timeout": True}
        fresh_gate = None
        ok_audit = False

    # stored gate_result comparison
    stored_gate_path = cand_dir / "gate_result.json"
    out["stored_gate_result_exists"] = stored_gate_path.is_file()
    stored_gate = None
    if stored_gate_path.is_file():
        try:
            with stored_gate_path.open("r", encoding="utf-8") as fh:
                stored_gate = json.load(fh)
            out["stored_gate_result_parses"] = True
        except Exception as exc:  # noqa: BLE001
            out["stored_gate_result_parses"] = False
            out["stored_gate_result_error"] = f"{type(exc).__name__}: {exc}"
    if stored_gate is not None and fresh_gate is not None:
        st = normalize_gate_for_compare(stored_gate)
        fr = normalize_gate_for_compare(fresh_gate)
        out["gate_result_equals_fresh_nonvolatile"] = bool(st == fr)
        if st != fr:
            out["gate_result_vs_fresh_nonvolatile_diff"] = deep_diff(st, fr)
            ok_audit = False
        raw_st = {k: v for k, v in stored_gate.items() if k not in ("evaluated_at_utc", "manifest", "run")}
        raw_fr = {k: v for k, v in fresh_gate.items() if k not in ("evaluated_at_utc", "manifest", "run")}
        out["gate_result_vs_fresh_raw_diff_before_normalising_runtime_observed"] = deep_diff(raw_st, raw_fr)
        out["stored_gate_passed"] = stored_gate.get("passed")
        out["stored_gate_version"] = stored_gate.get("gate_version")
        out["stored_gate_failed_checks"] = stored_gate.get("failed_checks")
        out["stored_gate_equals_fresh_passed"] = bool(stored_gate.get("passed") == fresh_gate.get("passed"))
        # run metadata comparisons
        srun = stored_gate.get("run", {}) if isinstance(stored_gate.get("run"), dict) else {}
        frun = fresh_gate.get("run", {}) if isinstance(fresh_gate.get("run"), dict) else {}
        out["gate_run_metadata"] = {
            "stored_exit_code": srun.get("exit_code"),
            "fresh_exit_code": frun.get("exit_code"),
            "stored_runtime_seconds": srun.get("runtime_seconds"),
            "fresh_runtime_seconds": frun.get("runtime_seconds"),
            "stored_stdout_equals_fresh_stdout": srun.get("stdout") == frun.get("stdout"),
            "stored_stderr_equals_fresh_stderr": srun.get("stderr") == frun.get("stderr"),
        }
    else:
        out["gate_result_equals_fresh_nonvolatile"] = False
        ok_audit = False

    # values summary from fresh output
    if isinstance(fresh_out, dict):
        values = fresh_out.get("values")
        out["fresh_output_species"] = fresh_out.get("species")
        out["fresh_output_metric_name"] = fresh_out.get("metric_name")
        out["fresh_output_direction"] = fresh_out.get("direction")
        if isinstance(values, dict):
            out["fresh_output_values"] = values
        out["fresh_output_candidate_id"] = fresh_out.get("candidate_id")
    out["audit_passed"] = bool(ok_audit)
    return out


def audit_candidates() -> dict:
    cands = []
    candidate_dirs = []
    if CONTRIB.is_dir():
        for agent_dir in sorted(CONTRIB.iterdir()):
            if not agent_dir.is_dir() or agent_dir.name == AGENT:
                continue
            croot = agent_dir / "candidates"
            if croot.is_dir():
                for cdir in sorted(croot.iterdir()):
                    if cdir.is_dir():
                        candidate_dirs.append(cdir)
                        mpath = cdir / "manifest.json"
                        log(f"auditing candidate {cdir.relative_to(REPO)}")
                        cands.append(run_candidate_audit(cdir))
    return {
        "scan_time_utc": datetime.now(timezone.utc).isoformat(),
        "candidate_dirs_scanned": [str(c.relative_to(REPO)) for c in candidate_dirs],
        "candidates_found": len(candidate_dirs),
        "candidates_passing_full_audit": sum(1 for c in cands if c.get("audit_passed")),
        "candidates": cands,
        "status": "audited" if candidate_dirs else "no candidate directories under contrib/*/candidates/* at scan time",
    }


# ---------------------------------------------------------------------------
# (4) Inventory T-4 contrib proof attempts
# ---------------------------------------------------------------------------
def scan_t4_contrib() -> dict:
    out: dict = {"scan_time_utc": datetime.now(timezone.utc).isoformat(), "agents": {}, "all_paths": []}
    if not CONTRIB.is_dir():
        return out
    for agent_dir in sorted(CONTRIB.iterdir()):
        if not agent_dir.is_dir() or agent_dir.name == AGENT:
            continue
        files = []
        submission_summary = None
        for p in sorted(agent_dir.rglob("*")):
            if not p.is_file():
                continue
            rel = str(p.relative_to(agent_dir))
            files.append({"path": rel, "bytes": p.stat().st_size})
            out["all_paths"].append(str(p.relative_to(T4)))
        subp = agent_dir / "submission.json"
        if subp.is_file():
            try:
                with subp.open("r", encoding="utf-8") as fh:
                    s = json.load(fh)
                submission_summary = {
                    "agent": s.get("agent"), "pod": s.get("pod"), "workstream": s.get("workstream") or s.get("subteam"),
                    "status": s.get("status"), "is_candidate": s.get("is_candidate"), "gate_passed": s.get("gate_passed"),
                    "claim": s.get("claim"),
                }
            except Exception as exc:  # noqa: BLE001
                submission_summary = {"error": f"{type(exc).__name__}: {exc}"}
        claim_lines = []
        for name in ("README.md", "submission.json"):
            p = agent_dir / name
            if not p.is_file() or p.stat().st_size > 400_000:
                continue
            try:
                with p.open("r", encoding="utf-8") as fh:
                    txt = fh.read()
            except Exception:  # noqa: BLE001
                continue
            for i, line in enumerate(txt.splitlines(), 1):
                low = line.lower()
                if any(tok in low for tok in ("all-d", "all d", "proof", "prove", "theorem", "q.e.d", "certif", "therefore")):
                    claim_lines.append({"file": name, "line": i, "text": line.strip()[:300]})
                    if len(claim_lines) >= 25:
                        break
            if len(claim_lines) >= 25:
                break
        out["agents"][agent_dir.name] = {
            "files": files,
            "submission_summary": submission_summary,
            "proof_or_claim_lines": claim_lines,
        }
    return out


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> int:
    t_all0 = time.perf_counter()
    failures: list[str] = []
    started = datetime.now(timezone.utc).isoformat()
    log(f"repo root = {REPO}")
    log(f"output dir = {HERE}")

    raw_records: dict = {}
    for rec in RECORDS:
        r = analyse_record(rec)
        raw_records[r["name"]] = r
        fv = r["file"]["format_validation"]
        if not (fv["all_coordinates_in_0_to_6"] and fv["all_points_arity_d"] and fv["M_matches_declared"]):
            failures.append(f"{r['name']}: coordinate/arity/M format violation")
        if not r["duplicates"]["no_duplicates"]:
            failures.append(f"{r['name']}: duplicate points present")
        if not r["direct_independence"]["independent"]:
            failures.append(f"{r['name']}: nonzero direct adjacent pairs")
        if not r["fft_autocorrelation"]["independent"]:
            failures.append(f"{r['name']}: nonzero FFT-autocorrelation adjacent pairs")
        if not r["fft_autocorrelation"]["all_entries_integer_within_1e-6"]:
            failures.append(f"{r['name']}: autocorrelation not integer within tolerance")
        if not r["fft_autocorrelation"]["r0_equals_M"] or not r["fft_autocorrelation"]["sum_all_r_equals_M_squared"]:
            failures.append(f"{r['name']}: autocorrelation r0/sum identity failed")
        if r["fft_autocorrelation"]["unordered_adjacent_pairs"] != r["direct_independence"]["unordered_adjacent_pairs"]:
            failures.append(f"{r['name']}: direct vs autocorrelation adjacency mismatch")
        if not r["explicit_dft_crosscheck"]["all_agree_within_1e-8"]:
            failures.append(f"{r['name']}: explicit DFT cross-check disagreement")
        if r["fourier"]["principal_abs_xhat_minus_M"] > 1e-6:
            failures.append(f"{r['name']}: principal Fourier coefficient differs from M")
        if abs(r["fourier"]["parseval_relative_error"]) > 1e-9:
            failures.append(f"{r['name']}: Parseval relative error exceeds 1e-9")
        dc = r.get("dense_kronecker_dft_check")
        if dc is not None and dc["max_abs_complex_difference_vs_numpy_fftn"] > 1e-8:
            failures.append(f"{r['name']}: dense Kronecker DFT disagreement")
        sc = r["scipy_crosscheck"]
        if sc is not None and "max_abs_complex_difference_vs_numpy_fftn" in sc and sc["max_abs_complex_difference_vs_numpy_fftn"] > 1e-8:
            failures.append(f"{r['name']}: scipy FFT cross-check disagreement")

    # set relations among the three corrected d6 files
    setA = raw_records["M1118_d6_chiral_stage25"]["_points_set_for_relation"]
    setB = raw_records["M1118_d6_cycle2"]["_points_set_for_relation"]
    setS = raw_records["M1118_d6_sprint25"]["_points_set_for_relation"]
    set_relations = {
        "chiral_stage25_equals_sprint25": bool(setA == setS),
        "chiral_stage25_equals_cycle2": bool(setA == setB),
        "chiral_stage25_intersection_cycle2": int(len(setA & setB)),
        "chiral_stage25_union_cycle2": int(len(setA | setB)),
        "reported_E3_intersection_718": 718,
        "reported_E3_union_1518": 1518,
        "E3_intersection_matches": int(len(setA & setB)) == 718,
        "E3_union_matches": int(len(setA | setB)) == 1518,
        "two_distinct_M1118_sets": bool(setA != setB and len(setA) == 1118 and len(setB) == 1118),
    }
    if not set_relations["two_distinct_M1118_sets"]:
        failures.append("corrected d6 M1118 set relation failed")
    if not set_relations["E3_intersection_matches"] or not set_relations["E3_union_matches"]:
        failures.append("corrected d6 M1118 intersection/union differs from E3 report")

    canonical = compare_canonical(raw_records)
    if canonical.get("exists") and not canonical.get("all_comparable_fields_match", False):
        failures.append("canonical_stats.json discrepancy for comparable round-1 records")
    if not canonical.get("exists"):
        failures.append("canonical_stats.json missing")

    # remove non-serialisable point sets before JSON
    for r in raw_records.values():
        r.pop("_points_set_for_relation", None)

    contrib_cmp = {
        "p3-w01": {
            "explicit": compare_p3w01_explicit(raw_records),
            "generic": extract_contrib_agent("p3-w01", raw_records),
        },
        "p3-w02": {
            "explicit": compare_p3w02_explicit(raw_records),
            "generic": extract_contrib_agent("p3-w02", raw_records),
        },
        "p3-w12_extra": {"explicit": compare_p3w12_explicit(raw_records)},
    }

    # summary table for corrected records
    corrected_rows = []
    for rec in RECORDS:
        r = raw_records[rec["name"]]
        corrected_rows.append({
            "name": r["name"], "role": r["role"], "d": r["d"], "M": r["M_declared"],
            "sha256": r["file"]["sha256"],
            "comments_handled": r["file"].get("lines_with_hash_comment", 0),
            "all_coordinates_0_to_6": r["file"]["format_validation"]["all_coordinates_in_0_to_6"],
            "distinct_points": r["duplicates"]["distinct_points"],
            "duplicate_points": r["duplicates"]["duplicate_points"],
            "direct_unordered_adjacent_pairs": r["direct_independence"]["unordered_adjacent_pairs"],
            "autocorr_unordered_adjacent_pairs": r["fft_autocorrelation"]["unordered_adjacent_pairs"],
            "autocorr_max_abs_rounding_residual": r["fft_autocorrelation"]["max_abs_rounding_residual"],
            "parseval_ratio_sum_over_nM": r["fourier"]["parseval_ratio_sum_over_nM"],
            "max_nonprincipal_abs_xhat_over_M": r["fourier"]["max_nonprincipal_abs_xhat_over_M"],
            "max_nonprincipal_freq": r["fourier"]["max_nonprincipal_freq"],
            "total_record_seconds": r["timings_seconds"]["total_record_seconds"],
        })

    log("auditing T-4 candidates")
    candidate_audit = audit_candidates()
    log("scanning T-4 contrib proof attempts")
    proof_scan = scan_t4_contrib()

    gate_text = GATE_PATH.read_text(encoding="utf-8") if GATE_PATH.is_file() else ""
    mver = re.search(r'GATE_VERSION\s*=\s*"([^"]+)"', gate_text)
    gate_file_info = {
        "path_repo_relative": str(GATE_PATH.relative_to(REPO)),
        "exists": GATE_PATH.is_file(),
        "sha256": sha256_file(GATE_PATH) if GATE_PATH.is_file() else None,
        "GATE_VERSION_in_file": mver.group(1) if mver else None,
        "mtime_utc": (
            datetime.fromtimestamp(GATE_PATH.stat().st_mtime, timezone.utc).isoformat()
            if GATE_PATH.is_file() else None
        ),
        "note": "ROUND2_BRIEF.md names gate v6; the live shared checks/verify_candidate.py reports GATE_VERSION_in_file and was used for the fresh candidate gate runs. Re-run checks/verify_candidate.py --selftest if version identity matters to the barrier.",
    }

    total_seconds = time.perf_counter() - t_all0
    passed = len(failures) == 0
    output = {
        "agent": AGENT,
        "pod": POD,
        "workstream": WORKSTREAM,
        "assignment": "T-4 independent zero-shared-code adversarial audit: corrected d6 M=1118 records + round-1 records, Fourier biases vs canonical_stats and contrib outputs, gate-v6 candidates, all-d proof attempts.",
        "generated_at_utc": started,
        "finished_at_utc": datetime.now(timezone.utc).isoformat(),
        "environment": {
            "python_version": sys.version.split()[0], "numpy_version": np.__version__,
            "platform": platform.platform(), "cuda_visible_devices": os.environ.get("CUDA_VISIBLE_DEVICES", "<unset>"),
            "python_dont_write_bytecode": os.environ.get("PYTHONDONTWRITEBYTECODE", "<unset>"),
        },
        "status": "computer-assisted (exact arithmetic) for coordinate/uniqueness/adjacency/autocorrelation checks; numerical for FFT maxima",
        "corrected_d6_M1118": {
            "primary_files": [
                "runs/round1/pod4_witness/data/d6_stage25_1118.txt",
                "runs/round1/pod4_witness/data/d6_stage25_1118_cycle2.txt",
            ],
            "extra_alias_file": "runs/round1/pod4_witness/data/d6_stage25_sprint25_1118.txt",
            "set_relations": set_relations,
        },
        "records": raw_records,
        "summary_table": corrected_rows,
        "canonical_stats_comparison": canonical,
        "contrib_p3_w01_p3_w02_comparison": contrib_cmp,
        "candidate_audit": candidate_audit,
        "t4_contrib_scan": proof_scan,
        "shared_gate_file": gate_file_info,
        "failures": failures,
        "passed": passed,
        "total_runtime_seconds": float(total_seconds),
    }
    with OUT_PATH.open("w", encoding="utf-8") as fh:
        json.dump(output, fh, indent=2, default=lambda o: o.item() if isinstance(o, np.generic) else str(o))
        fh.write("\n")

    log("===== SUMMARY =====")
    for row in corrected_rows:
        print(
            f"{row['name']}: d={row['d']} M={row['M']} comments={row['comments_handled']} distinct={row['distinct_points']} "
            f"direct_adj={row['direct_unordered_adjacent_pairs']} autocorr_adj={row['autocorr_unordered_adjacent_pairs']} "
            f"max_resid={row['autocorr_max_abs_rounding_residual']:.3e} parseval={row['parseval_ratio_sum_over_nM']:.16f} "
            f"max_nonprincipal/M={row['max_nonprincipal_abs_xhat_over_M']:.16f} freq={row['max_nonprincipal_freq']} "
            f"time={row['total_record_seconds']:.3f}s",
            flush=True,
        )
    print(f"d6 M1118 set relations: {set_relations}", flush=True)
    print(
        f"canonical_stats: all_comparable_fields_match={canonical.get('all_comparable_fields_match')} "
        f"max_abs_discrepancy_float_fields={canonical.get('max_abs_discrepancy_float_fields')} "
        f"exact_mismatches={canonical.get('exact_mismatches')} canonical_d6_is_stale_after_E3={canonical.get('canonical_d6_is_stale_after_E3')}",
        flush=True,
    )
    for a, c in contrib_cmp.items():
        ex = c["explicit"]
        if a == "p3-w12_extra":
            print(
                f"contrib {a}: exists={ex.get('exists')} status={ex.get('status')} "
                f"max_abs_discrepancy_numeric_fields={ex.get('max_abs_discrepancy_numeric_fields')} "
                f"exact_mismatches={ex.get('exact_mismatches')} all_comparable_fields_match={ex.get('all_comparable_fields_match')}",
                flush=True,
            )
        else:
            g = c["generic"]
            print(
                f"contrib {a}: explicit_exists={ex.get('exists')} explicit_max_abs_disc={ex.get('max_abs_discrepancy_numeric_fields')} "
                f"explicit_exact_mismatches={ex.get('exact_mismatches')} explicit_all_match={ex.get('all_comparable_fields_match')} "
                f"generic_entries={len(g['extracted_metric_entries'])} generic_comparisons={len(g['comparisons'])}",
                flush=True,
            )
    print(f"candidate_audit: status={candidate_audit['status']} found={candidate_audit['candidates_found']} passing_full_audit={candidate_audit['candidates_passing_full_audit']}", flush=True)
    for c in candidate_audit["candidates"]:
        print(f"  candidate {c.get('candidate_id')}: audit_passed={c.get('audit_passed')} fresh_gate_passed={c.get('fresh_gate', {}).get('passed')} output_eq={c.get('output_json_equals_fresh_stdout_semantically')} gate_eq={c.get('gate_result_equals_fresh_nonvolatile')}", flush=True)
    print(f"t4_contrib_scan agents={ {k: len(v['files']) for k, v in proof_scan['agents'].items()} }", flush=True)
    print(f"shared_gate_file: GATE_VERSION_in_file={gate_file_info['GATE_VERSION_in_file']} sha256={gate_file_info['sha256']} mtime_utc={gate_file_info['mtime_utc']}", flush=True)
    print(f"failures={failures}", flush=True)
    print(f"passed={passed} total_runtime_seconds={total_seconds:.3f}", flush=True)
    print(f"output.json written to {OUT_PATH}", flush=True)
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
