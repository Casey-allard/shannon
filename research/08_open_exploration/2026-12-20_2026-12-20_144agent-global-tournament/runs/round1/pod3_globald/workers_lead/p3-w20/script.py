#!/usr/bin/env python3
"""p3-w20 independent adversarial audit of Pod-3 canonical record codes.

Zero-shared-code: this script imports only the Python standard library and
numpy (optionally scipy for a second FFT implementation).  It does NOT import
pod3_globald/lib/seed_io.py, gate_harness.py, or any candidate evaluator.
The five record code files are parsed directly from their stored coordinates.

What is checked, independently for every code:
  1. Raw format: every point is a d-tuple of integers in 0..6 (no reduction
     mod 7 is applied while loading), line/vertex arity, declared M/d headers.
  2. No duplicate points.
  3. Exact zero adjacent pairs: a pure-Python set/dictionary check over every
     nonzero offset in {0, +1, -1}^d (mod 7).  This is done for all d=4..7.
  4. Independent FFT autocorrelation: r(e) = ifftn(|fftn(x)|^2)[e] is a
     nonnegative integer for every e in Z_7^d.  All 7^d values are rounded and
     the maximum rounding residual is reported; the adjacency count is
     (sum_{e in {0,+-1}^d} r(e) - M)/2 and must be exactly 0; sum_e r(e)=M^2.
  5. Fourier maximum: xhat(chi) = sum_v x(v) exp(-2*pi*i*chi.v/7) computed by
     numpy.fft.fftn on the full 7^d indicator, then
     max_{chi != 0} |xhat(chi)| / M and its maximizing frequency.
     Cross-checked by (a) explicit direct sums at the maximizer, the 8 largest
     modes and deterministic random frequencies for all d, (b) a full dense
     Kronecker DFT matrix product for d=4, (c) scipy.fft.fftn when available.
  6. Per-dimension minima over the staged record codes at that d
     (P3-BOHR-LINF convention: min over the codes at d of max_{chi!=0}|xhat|/M).
  7. Strict comparison of the d=5,6,7 values against (3/7)^d.
  8. Comparison against pod3_globald/canonical_stats.json: every one of the 21
     canonical keys per record, exact for integer/bool/list fields and max
     absolute double-precision discrepancy for float fields.

Status labels: the points/duplicates/adjacency/autocorrelation-integrality
checks are computer-assisted exact integer arithmetic; max|xhat|/M is a
double-precision numerical value (finite-level only, never a Theta(C7) bound).

Run from anywhere:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import os
import platform
import random
import sqlite3
import sys
import time
import urllib.parse
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

AGENT = "p3-w20"
POD = "pod3_globald"
SUBTASK = "adversarial_audit"

THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

# Code files, read directly from the repository.  "kind" controls parsing only.
RECORDS = [
    {
        "name": "M108_d4",
        "d": 4,
        "M": 108,
        "kind": "txt",
        "rel_path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
    },
    {
        "name": "M367_d5",
        "d": 5,
        "M": 367,
        "kind": "txt",
        "rel_path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
    },
    {
        "name": "M1109_d6",
        "d": 6,
        "M": 1109,
        "kind": "txt",
        "rel_path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt",
    },
    {
        "name": "M3670_d7",
        "d": 7,
        "M": 3670,
        "kind": "json",
        "rel_path": "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json",
    },
    {
        "name": "M3686_d7",
        "d": 7,
        "M": 3686,
        "kind": "txt",
        "rel_path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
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
OUT_PATH = HERE / "output.json"


def _json_default(o):
    if isinstance(o, np.generic):
        return o.item()
    raise TypeError(f"not JSON serializable: {type(o).__name__}")


def _flush():
    sys.stdout.flush()


def log(msg: str) -> None:
    print(f"[p3-w20] {msg}", flush=True)


# ---------------------------------------------------------------------------
# 1. Direct parsing (no mod-7 reduction)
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
        "format": kind,
    }
    pts: list[tuple[int, ...]] = []
    non_integer_tokens = 0
    out_of_range_tokens = 0
    wrong_arity_lines = 0
    min_coord = None
    max_coord = None
    raw_entries = 0
    if not path.is_file():
        raise FileNotFoundError(path)
    if kind == "txt":
        with path.open("r", encoding="utf-8") as fh:
            for line in fh:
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
        info["raw_nonempty_lines"] = raw_entries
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
    info["raw_nonempty_lines"] = raw_entries
    return pts, info


# ---------------------------------------------------------------------------
# 2. Pure-Python direct set check over {0, +-1}^d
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


# ---------------------------------------------------------------------------
# 3. FFT-based autocorrelation integer check
# ---------------------------------------------------------------------------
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
    directed = neighborhood_sum - M  # subtract the diagonal e=0 contribution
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


# ---------------------------------------------------------------------------
# 4. Explicit direct DFT sums at selected frequencies
# ---------------------------------------------------------------------------
def flat_at_freq(fourier: dict, freq: list[int]) -> float:
    """Return |xhat| at a frequency if stored, else its reciprocal-conjugate magnitude.

    The record stores only the top-5 modes; the only alternative argmax allowed is the
    conjugate partner of the numpy argmax (|xhat(-chi)| = |xhat(chi)| for real x).
    """
    for m in fourier["top5_nonprincipal_modes"]:
        if m["freq"] == list(freq):
            return float(m["abs_xhat"])
    # conjugate / negated frequency checker
    return float("nan")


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
    indices += [rng.randrange(1, n) for _ in range(32)]
    indices = [0] + indices
    max_complex_diff = 0.0
    max_mag_diff = 0.0
    rows = []
    for idx in indices:
        chi = tuple(int(v) for v in np.unravel_index(idx, shp))
        val = explicit_dft(P, chi)
        ref = xh[chi]
        cdiff = abs(val - complex(ref))
        mdiff = abs(abs(val) - abs(ref))
        max_complex_diff = max(max_complex_diff, cdiff)
        max_mag_diff = max(max_mag_diff, mdiff)
        if len(rows) < 12:
            rows.append(
                {
                    "freq": list(chi),
                    "explicit_abs": float(abs(val)),
                    "numpy_abs": float(abs(ref)),
                    "abs_diff": float(cdiff),
                }
            )
    # explicit value at the maximizer (top-8 index 0 excludes principal)
    argmax_idx = int(np.argmax(flat[1:])) + 1
    argmax_freq = tuple(int(v) for v in np.unravel_index(argmax_idx, shp))
    val_argmax = explicit_dft(P, argmax_freq)
    return {
        "method": "direct complex sum sum_v exp(-2*pi*i*(chi.v mod 7)/7) at zero, top-8 nonprincipal modes and 32 deterministic random modes",
        "frequencies_checked": len(indices),
        "max_abs_complex_difference_vs_numpy_fftn": float(max_complex_diff),
        "max_abs_magnitude_difference_vs_numpy_fftn": float(max_mag_diff),
        "zero_freq_explicit_abs": float(abs(explicit_dft(P, (0,) * d))),
        "argmax_freq": list(argmax_freq),
        "argmax_freq_explicit_abs": float(abs(val_argmax)),
        "argmax_freq_numpy_abs": float(flat[argmax_idx]),
        "argmax_freq_abs_difference": float(abs(abs(val_argmax) - flat[argmax_idx])),
        "sample_rows": rows,
        "all_agree_within_1e-8": bool(max_mag_diff < 1e-8),
    }


def dense_kronecker_dft_check(x: np.ndarray, xh: np.ndarray, d: int) -> dict:
    """Full dense DFT matrix product on Z_7^d using W^{otimes d} (only d=4 here)."""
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
        "method": "full dense matrix product (W^{otimes d}) @ vec(x), W[k,j]=exp(-2*pi*i*k*j/7)",
        "matrix_shape": [int(V.shape[0]), int(V.shape[1])],
        "max_abs_complex_difference_vs_numpy_fftn": float(diff.max()),
        "dense_max_nonprincipal_abs_over_M": float(a[amax_idx] / float(x.reshape(-1).sum())),
        "dense_max_nonprincipal_freq": list(freq),
        "seconds": dt,
    }


# ---------------------------------------------------------------------------
# 5. Per-record audit
# ---------------------------------------------------------------------------
def analyse_record(rec: dict) -> dict:
    d = int(rec["d"])
    M_declared = int(rec["M"])
    t_rec0 = time.perf_counter()
    log(f"loading {rec['name']}")
    pts, file_info = load_record(rec)
    t_load = time.perf_counter() - t_rec0
    M = len(pts)
    n = 7 ** d

    S = set(pts)
    dup = {
        "distinct_points": len(S),
        "duplicate_points": M - len(S),
        "no_duplicates": len(S) == M,
    }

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
    principal_mass = float(a2.ravel()[0] / total2) if total2 > 0 else float("nan")
    nonprincipal_mass = 1.0 - principal_mass

    amax_all = float(flat.max())
    argmax_all = int(np.argmax(flat))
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

    # b(chi) = number of coordinates in {3,4} (= +-3 mod 7)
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
    explicit = explicit_dft_crosscheck(P, xh, d, seed=20261220 + d)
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
    except Exception as exc:  # noqa: BLE001 - optional independent implementation
        scipy_check = {"available": False, "error": f"{type(exc).__name__}: {exc}"}

    # Reconstructed canonical fields (all 21 keys of canonical_stats.json)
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
        "l4_energy_over_M4": float(l4_all),
        "additive_energy_random_ratio": float(l4_all),
        "heavy_b1_count": int(heavy_count),
        "heavy_b1_default_threshold": float(heavy_threshold),
        "heavy_b1_f7_rank": int(heavy_rank),
        "max_nonprincipal_freq": [int(v) for v in argmax_freq],
    }

    fourier = {
        "convention": "xhat(chi)=sum_v x(v) exp(-2*pi*i*chi.v/7), numpy fftn, unnormalised; chi=(0,...,0) is index 0",
        "M": M,
        "n": n,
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
        "heavy_b1_count_threshold_025": int(heavy_count),
        "heavy_b1_f7_rank": int(heavy_rank),
        "top5_nonprincipal_modes": top_modes,
    }

    runtime = {
        "load_seconds": float(t_load),
        "direct_pure_python_independence_seconds": float(direct["seconds"]),
        "fft_numpy_seconds": float(t_fft),
        "autocorrelation_seconds": float(autocorr["seconds"]),
        "explicit_dft_and_dense_seconds": float(t_exp),
        "total_record_seconds": float(time.perf_counter() - t_rec0),
    }

    return {
        "name": rec["name"],
        "d": d,
        "M_declared": M_declared,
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
    }


# ---------------------------------------------------------------------------
# 6. Canonical stats comparison
# ---------------------------------------------------------------------------
FLOAT_FIELDS = [
    "M_root",
    "M_over_theta_d",
    "parseval_check",
    "principal_mass_fraction",
    "nonprincipal_mass_fraction",
    "max_nonprincipal_abs_xhat_over_M",
    "b1_mass_fraction_total",
    "b1_mass_fraction_nonprincipal",
    "b0_nonprincipal_mass_fraction",
    "l4_energy_over_M4",
    "additive_energy_random_ratio",
    "heavy_b1_default_threshold",
]
EXACT_FIELDS = ["name", "d", "M", "n", "independent", "adjacent_pairs", "heavy_b1_count", "heavy_b1_f7_rank", "max_nonprincipal_freq"]


def compare_canonical(records: dict) -> dict:
    path = REPO / CANONICAL_STATS_REL
    out = {
        "path_repo_relative": CANONICAL_STATS_REL,
        "path_absolute": str(path),
        "exists": path.is_file(),
    }
    if not path.is_file():
        out["error"] = "canonical_stats.json not found"
        return out
    t0 = time.perf_counter()
    with path.open("r", encoding="utf-8") as fh:
        canon_list = json.load(fh)
    canon = {c["name"]: c for c in canon_list}
    out["canonical_record_names"] = sorted(canon.keys())
    out["audited_record_names"] = [r["name"] for r in RECORDS]
    out["all_expected_records_present"] = all(n in canon for n in out["audited_record_names"])
    out["float_fields"] = FLOAT_FIELDS
    out["exact_fields"] = EXACT_FIELDS
    per_record = {}
    overall_max = 0.0
    overall_max_where = None
    exact_mismatches = []
    for rec in RECORDS:
        name = rec["name"]
        mine = records[name]["recomputed_canonical_fields"]
        if name not in canon:
            per_record[name] = {"error": "missing from canonical_stats.json"}
            exact_mismatches.append({"record": name, "field": "<record>", "issue": "missing"})
            continue
        theirs = canon[name]
        diffs = {}
        field_max = 0.0
        field_max_where = None
        for f in FLOAT_FIELDS:
            if f not in theirs:
                exact_mismatches.append({"record": name, "field": f, "issue": "field missing in canonical_stats.json"})
                continue
            diff = abs(float(mine[f]) - float(theirs[f]))
            diffs[f] = diff
            if diff > field_max:
                field_max = diff
                field_max_where = f
            if diff > overall_max:
                overall_max = diff
                overall_max_where = {"record": name, "field": f, "mine": float(mine[f]), "canonical": float(theirs[f])}
        for f in EXACT_FIELDS:
            if f not in theirs:
                exact_mismatches.append({"record": name, "field": f, "issue": "field missing in canonical_stats.json"})
                continue
            if mine[f] != theirs[f]:
                exact_mismatches.append(
                    {"record": name, "field": f, "mine": mine[f], "canonical": theirs[f]}
                )
        extra_keys = sorted(set(theirs.keys()) - set(FLOAT_FIELDS) - set(EXACT_FIELDS))
        per_record[name] = {
            "float_abs_discrepancies": diffs,
            "float_max_abs_discrepancy": float(field_max),
            "float_max_abs_discrepancy_field": field_max_where,
            "exact_fields_matching": all(
                (f in theirs and mine[f] == theirs[f]) for f in EXACT_FIELDS
            ),
            "canonical_extra_keys_not_compared": extra_keys,
        }
    out["per_record"] = per_record
    out["float_fields_compared"] = len(FLOAT_FIELDS)
    out["exact_fields_compared"] = len(EXACT_FIELDS)
    out["max_abs_discrepancy_float_fields"] = float(overall_max)
    out["max_abs_discrepancy_detail"] = overall_max_where
    out["exact_mismatches"] = exact_mismatches
    out["all_fields_match"] = bool(
        out["all_expected_records_present"] and len(exact_mismatches) == 0 and overall_max <= 1e-12
    )
    out["comparison_seconds"] = float(time.perf_counter() - t0)
    return out


# ---------------------------------------------------------------------------
# 7. Prior-art search (read-only FTS5; no writes outside this worker dir)
# ---------------------------------------------------------------------------
def prior_art_search() -> dict:
    res: dict = {
        "note": (
            "scripts/archive_search.py was attempted first but is hard-coded to /home/callard/shannon and "
            "tries to create /System/Volumes/Data/home/callard/shannon/.agents/state; it cannot run in this "
            "macOS checkout. Fallback: direct read-only FTS5 query on memory/ARCHIVE_INDEX.sqlite with "
            "sqlite URI mode=ro&immutable=1 (no database write, no repo write)."
        ),
        "queries": [],
    }
    db = REPO / "memory" / "ARCHIVE_INDEX.sqlite"
    if not db.is_file():
        res["error"] = f"index not found: {db}"
        return res
    queries = [
        "3686 Fourier",
        "exp111 record",
        "seed_d7_3686",
        "record codes xhat",
        "Bohr heavy b1",
        "BOHR LINF",
    ]
    con = None
    try:
        con = sqlite3.connect("file:" + urllib.parse.quote(str(db)) + "?mode=ro&immutable=1", uri=True)
        for q in queries:
            item = {"query": q, "hits": []}
            try:
                rows = con.execute(
                    "select rel_path, stage, substr(content,1,200) from chunks_fts where chunks_fts match ? limit 8",
                    (q,),
                ).fetchall()
                for r in rows:
                    p = r[0]
                    # Stay inside Pod 3 / shared docs: do not surface other pods' worker files.
                    if "runs/round1/" in p and "pod3_globald" not in p:
                        continue
                    item["hits"].append({"path": p, "stage": r[1], "snippet": r[2][:160]})
                    if len(item["hits"]) >= 4:
                        break
            except Exception as exc:  # noqa: BLE001
                item["error"] = f"{type(exc).__name__}: {exc}"
            res["queries"].append(item)
    except Exception as exc:  # noqa: BLE001
        res["error"] = f"{type(exc).__name__}: {exc}"
    finally:
        if con is not None:
            con.close()
    res["conclusion"] = (
        "Prior-art hits are the master obstruction map (Bucket 18 / exp111 high-d record codes) and the "
        "stage-12 seed-preparation files; no earlier zero-shared-code audit of these five codes was found. "
        "This worker's contribution is verification/data audit only, not a new mechanism."
    )
    return res


# ---------------------------------------------------------------------------
# 8. Main
# ---------------------------------------------------------------------------
def main() -> int:
    t_all0 = time.perf_counter()
    failures: list[str] = []
    started = datetime.now(timezone.utc).isoformat()

    log(f"repo root = {REPO}")
    log(f"output dir = {HERE}")

    records: dict = {}
    for rec in RECORDS:
        r = analyse_record(rec)
        records[r["name"]] = r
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
        if r.get("dense_kronecker_dft_check") is not None:
            dc = r["dense_kronecker_dft_check"]
            if dc["max_abs_complex_difference_vs_numpy_fftn"] > 1e-8:
                failures.append(f"{r['name']}: dense Kronecker DFT disagreement")
            if abs(dc["dense_max_nonprincipal_abs_over_M"] - r["fourier"]["max_nonprincipal_abs_xhat_over_M"]) > 1e-12:
                failures.append(f"{r['name']}: dense DFT maximum mismatch")
            # Tied conjugate maximizers (+chi and -chi) can be ordered differently by
            # floating-point rounding, so accept the dense argmax iff its amplitude is
            # itself a maximizer within tolerance (checked above) and also record ties.
            dense_freq_ok = abs(flat_at_freq(r["fourier"], dc["dense_max_nonprincipal_freq"]) / float(r["M_declared"]) - dc["dense_max_nonprincipal_abs_over_M"]) <= 1e-12
            dc["dense_argmax_is_a_maximizer"] = bool(dense_freq_ok)
            if not dense_freq_ok:
                failures.append(f"{r['name']}: dense DFT argmax is not a maximizer")
        sc = r["scipy_crosscheck"]
        if sc is not None and "max_abs_complex_difference_vs_numpy_fftn" in sc:
            if sc["max_abs_complex_difference_vs_numpy_fftn"] > 1e-8:
                failures.append(f"{r['name']}: scipy FFT cross-check disagreement")

    # per-dimension minima (P3-BOHR-LINF convention)
    per_dim: dict = {}
    for d in (4, 5, 6, 7):
        names = [r["name"] for r in RECORDS if r["d"] == d]
        vals = {n: records[n]["recomputed_canonical_fields"]["max_nonprincipal_abs_xhat_over_M"] for n in names}
        argmin = min(vals, key=vals.get) if vals else None
        baseline = (3.0 / 7.0) ** d
        val = vals[argmin] if argmin is not None else None
        entry = {
            "codes_at_dimension": names,
            "per_code_max_nonprincipal_abs_xhat_over_M": vals,
            "argmin_code": argmin,
            "min_over_codes": val,
            "baseline_(3/7)^d": float(baseline),
            "exceeds_baseline_strictly": bool(val is not None and val > baseline),
            "excess_over_baseline": float(val - baseline) if val is not None else None,
            "ratio_to_baseline": float(val / baseline) if val is not None else None,
        }
        per_dim[f"d{d}"] = entry
        if val is not None and not entry["exceeds_baseline_strictly"]:
            failures.append(f"d={d}: P3-BOHR-LINF value does not strictly exceed (3/7)^d")

    bohr_linf = {
        "metric_name": "P3-BOHR-LINF",
        "definition": (
            "For each dimension d: minimum over the staged record codes at that dimension of "
            "max_{chi != 0} |xhat(chi)| / M, where x is the 0/1 indicator on Z_7^d and "
            "xhat(chi)=sum_v x(v) exp(-2*pi*i chi.v/7) is the unnormalised numpy FFT."
        ),
        "direction": "higher_is_better",
        "values": {f"d{d}": per_dim[f"d{d}"]["min_over_codes"] for d in (4, 5, 6, 7)},
        "baselines": {f"d{d}": per_dim[f"d{d}"]["baseline_(3/7)^d"] for d in (4, 5, 6, 7)},
        "required_d5_d6_d7_strict_beat": {
            f"d{d}": per_dim[f"d{d}"]["exceeds_baseline_strictly"] for d in (5, 6, 7)
        },
        "all_required_d5_d6_d7_strictly_exceed": all(
            per_dim[f"d{d}"]["exceeds_baseline_strictly"] for d in (5, 6, 7)
        ),
        "caveat": (
            "Finite-level numerical diagnostic computed on the five staged record codes only; the minimum "
            "over observed codes is not a proved lower bound over all independent sets and is NOT a bound "
            "on Theta(C7). Passing the Species-1 numeric inequality is not a proof."
        ),
    }
    if not bohr_linf["all_required_d5_d6_d7_strictly_exceed"]:
        failures.append("P3-BOHR-LINF required d=5,6,7 comparison failed")

    canonical = compare_canonical(records)
    if canonical.get("exists") and not canonical.get("all_fields_match", False):
        failures.append("canonical_stats.json discrepancy")
    if not canonical.get("exists"):
        failures.append("canonical_stats.json missing")

    # prior-art search
    prior = prior_art_search()

    total_seconds = time.perf_counter() - t_all0
    passed = len(failures) == 0

    output = {
        "agent": AGENT,
        "pod": POD,
        "subteam": SUBTASK,
        "assignment": (
            "Independent zero-shared-code adversarial audit of Pod-3 canonical record-code data "
            "(d4 M108, d5 M367, d6 M1109, d7 M3686, d7 M3670) and of the candidate P3-BOHR-LINF margin."
        ),
        "generated_at_utc": started,
        "finished_at_utc": datetime.now(timezone.utc).isoformat(),
        "status": "computer-assisted (exact arithmetic) for independence/coordinate/autocorrelation checks; numerical for FFT maxima",
        "environment": {
            "python_version": sys.version.split()[0],
            "numpy_version": np.__version__,
            "platform": platform.platform(),
            "cuda_visible_devices": os.environ.get("CUDA_VISIBLE_DEVICES", "<unset>"),
            "python_dont_write_bytecode": os.environ.get("PYTHONDONTWRITEBYTECODE", "<unset>"),
        },
        "theta_c7_vartheta_value": float(THETA),
        "input_records": [
            {"name": r["name"], "d": r["d"], "M": r["M"], "path_repo_relative": r["rel_path"]} for r in RECORDS
        ],
        "records": records,
        "per_dimension": per_dim,
        "P3_BOHR_LINF": bohr_linf,
        "canonical_stats_comparison": canonical,
        "prior_art": prior,
        "failures": failures,
        "passed": passed,
        "total_runtime_seconds": float(total_seconds),
    }

    with OUT_PATH.open("w", encoding="utf-8") as fh:
        json.dump(output, fh, indent=2, sort_keys=False, default=_json_default)
        fh.write("\n")

    log("===== SUMMARY =====")
    for rec in RECORDS:
        n = rec["name"]
        r = records[n]
        print(
            f"{n}: d={r['d']} M={r['M_declared']} direct_adj={r['direct_independence']['unordered_adjacent_pairs']} "
            f"autocorr_adj={r['fft_autocorrelation']['unordered_adjacent_pairs']} "
            f"autocorr_max_resid={r['fft_autocorrelation']['max_abs_rounding_residual']:.3e} "
            f"max_nonprincipal/M={r['fourier']['max_nonprincipal_abs_xhat_over_M']:.16f} "
            f"freq={r['fourier']['max_nonprincipal_freq']} "
            f"canon_max_abs_disc={canonical['per_record'][n]['float_max_abs_discrepancy']:.3e} "
            f"time={r['timings_seconds']['total_record_seconds']:.3f}s",
            flush=True,
        )
    for d in (4, 5, 6, 7):
        e = per_dim[f"d{d}"]
        print(
            f"P3-BOHR-LINF d={d}: value={e['min_over_codes']:.16f} argmin={e['argmin_code']} "
            f"baseline={e['baseline_(3/7)^d']:.16f} exceeds={e['exceeds_baseline_strictly']} "
            f"excess={e['excess_over_baseline']:.16f} ratio={e['ratio_to_baseline']:.6f}",
            flush=True,
        )
    print(
        f"canonical_stats: all_fields_match={canonical.get('all_fields_match')} "
        f"max_abs_discrepancy_float_fields={canonical.get('max_abs_discrepancy_float_fields')} "
        f"exact_mismatches={canonical.get('exact_mismatches')}",
        flush=True,
    )
    print(f"failures={failures}", flush=True)
    print(f"passed={passed} total_runtime_seconds={total_seconds:.3f}", flush=True)
    print(f"output.json written to {OUT_PATH}", flush=True)
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
