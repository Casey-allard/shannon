#!/usr/bin/env python3
"""Independent zero-conflict verification of the 7 benchmark records in C_7^{boxtimes d}.

Benchmarks verified:
  d=4: M=108
  d=5: M=367
  d=6: M=1109, M=1118 (plus exact set equality check vs stage25 source JSON)
  d=7: M=3670, M=3686
  d=8: M=12143

Verification methods (100% exact integer arithmetic, zero floats):
  Method 1: Disjoint 2^d-cube packing (I + {0,1}^d mod 7) in uint16 array of size 7^d.
  Method 2: Direct cyclic L_inf pairwise distance check (all-pairs for d<=6;
            exact x_0-slice-partitioned check for d>=7 covering all pairs with d_{C7}(x_0,y_0)<=1).
  Method 3: Exact 3^d-1 neighbor-offset collision check in Z_7^d (reverse stride order vs Method 1),
            plus exact separable closed-neighborhood dilation for maximality / uncovered_count.

Also computes exact Z[rho] algebraic reference constants (vartheta(C_7)^d, floor(vartheta(C_7)^d),
Galois degree-3 irrationality proof check), exact integer-certified 50-digit rates M^(1/d),
exact hole fractions, 1D slice histograms, partial-function-graph flags, same-d overlaps,
and (clearly tagged numerical) Z_7^d FFT spectral summaries matching MASTER_OBSTRUCTION_MAP §6 E2.
"""

from __future__ import annotations

import hashlib
import itertools
import json
import math
import time
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np

getcontext().prec = 80

REPO_ROOT = Path(__file__).resolve().parents[7]

RECORDS: list[dict[str, Any]] = [
    {
        "id": "d4_108",
        "d": 4,
        "expected_M": 108,
        "path": "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json",
        "format": "json",
    },
    {
        "id": "d5_367",
        "d": 5,
        "expected_M": 367,
        "path": "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json",
        "format": "json",
    },
    {
        "id": "d6_1109",
        "d": 6,
        "expected_M": 1109,
        "path": "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt",
        "format": "txt",
    },
    {
        "id": "d6_1118",
        "d": 6,
        "expected_M": 1118,
        "path": "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d6_stage25_1118.txt",
        "format": "txt",
        "cross_check_json": "research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json",
    },
    {
        "id": "d7_3670",
        "d": 7,
        "expected_M": 3670,
        "path": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt",
        "format": "txt",
    },
    {
        "id": "d7_3686",
        "d": 7,
        "expected_M": 3686,
        "path": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt",
        "format": "txt",
    },
    {
        "id": "d8_12143",
        "d": 8,
        "expected_M": 12143,
        "path": "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d8_stage21_12143.txt",
        "format": "txt",
    },
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_vertices(path: Path, fmt: str, d_expected: int) -> tuple[list[tuple[int, ...]], dict[str, Any]]:
    meta: dict[str, Any] = {}
    verts: list[tuple[int, ...]] = []
    if fmt == "json":
        obj = json.loads(path.read_text(encoding="utf-8"))
        for k in ("d", "size", "name", "rate", "pure_function_graph", "min_1d_slice", "raw_inv"):
            if k in obj:
                meta[k] = obj[k]
        raw_verts = obj["vertices"]
        for row in raw_verts:
            if len(row) != d_expected:
                raise ValueError(f"{path}: expected len {d_expected}, got {len(row)}")
            vals = []
            for x in row:
                if type(x) is not int or not (0 <= x <= 6):
                    raise ValueError(f"{path}: invalid coordinate {x!r}")
                vals.append(x)
            verts.append(tuple(vals))
    elif fmt == "txt":
        comments = []
        for lineno, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
            s = line.strip()
            if not s:
                continue
            if s.startswith("#"):
                comments.append(s)
                continue
            parts = s.replace(",", " ").split()
            if len(parts) != d_expected:
                raise ValueError(f"{path}:{lineno}: expected {d_expected} coords, got {len(parts)}: {s!r}")
            vals = []
            for tok in parts:
                if not tok.isdigit():
                    raise ValueError(f"{path}:{lineno}: non-integer token {tok!r}")
                v = int(tok)
                if not (0 <= v <= 6):
                    raise ValueError(f"{path}:{lineno}: out-of-range coord {v}")
                vals.append(v)
            verts.append(tuple(vals))
        if comments:
            meta["header_comments"] = comments
    else:
        raise ValueError(f"Unknown format: {fmt}")
    return verts, meta


# ---------------------------------------------------------------------------
# Exact Z[rho] arithmetic: rho = 2 cos(pi/7), minimal poly x^3 - x^2 - 2x + 1 = 0
# ---------------------------------------------------------------------------

def zrho_mul(a: tuple[int, int, int], b: tuple[int, int, int]) -> tuple[int, int, int]:
    # Reduce modulo x^3 = x^2 + 2x - 1
    c = [0, 0, 0, 0, 0]
    for i in range(3):
        for j in range(3):
            c[i + j] += a[i] * b[j]
    # x^4 = x*(x^2 + 2x - 1) = x^3 + 2x^2 - x = (x^2 + 2x - 1) + 2x^2 - x = 3x^2 + x - 1
    c[0] -= c[4]
    c[1] += c[4]
    c[2] += 3 * c[4]
    # x^3 = x^2 + 2x - 1
    c[0] -= c[3]
    c[1] += 2 * c[3]
    c[2] += c[3]
    return (c[0], c[1], c[2])


def zrho_pow(a: tuple[int, int, int], n: int) -> tuple[int, int, int]:
    res = (1, 0, 0)
    base = a
    e = n
    while e > 0:
        if e & 1:
            res = zrho_mul(res, base)
        base = zrho_mul(base, base)
        e >>= 1
    return res


def certify_rho_interval(scale_exp: int = 70) -> tuple[int, int, int]:
    """Return integers (lo, hi, scale) with lo/scale < rho < hi/scale, hi - lo == 1.

    Uses exact integer sign test on p(x) = x^3 - x^2 - 2x + 1; on [1.8, 1.81],
    p'(x) = 3x^2 - 2x - 2 >= 3*(1.8)^2 - 2*(1.81) - 2 = 4.10 > 0, so p is strictly increasing.
    """
    scale = 10 ** scale_exp
    lo = (18 * scale) // 10
    hi = (181 * scale) // 100

    def p_num(x: int) -> int:
        # p(x/scale) * scale^3
        return x * x * x - x * x * scale - 2 * x * scale * scale + scale * scale * scale

    assert p_num(lo) < 0 < p_num(hi)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if p_num(mid) < 0:
            lo = mid
        else:
            hi = mid
    assert p_num(lo) < 0 < p_num(hi)
    return lo, hi, scale


def zrho_interval(elem: tuple[int, int, int], rho_lo: int, rho_hi: int, scale: int) -> tuple[Fraction, Fraction]:
    """Rigorous exact interval [L, U] containing elem(rho) for rho in [rho_lo/scale, rho_hi/scale]."""
    c0, c1, c2 = elem
    r_lo = Fraction(rho_lo, scale)
    r_hi = Fraction(rho_hi, scale)
    r2_lo = r_lo * r_lo
    r2_hi = r_hi * r_hi
    lo = Fraction(c0)
    hi = Fraction(c0)
    if c1 >= 0:
        lo += c1 * r_lo
        hi += c1 * r_hi
    else:
        lo += c1 * r_hi
        hi += c1 * r_lo
    if c2 >= 0:
        lo += c2 * r2_lo
        hi += c2 * r2_hi
    else:
        lo += c2 * r2_hi
        hi += c2 * r2_lo
    return lo, hi


def certify_vartheta_table(max_d: int = 8) -> dict[str, Any]:
    rho_lo, rho_hi, scale = certify_rho_interval(70)
    # Exact identity: (2 + rho)(rho^2 - 3*rho + 4) = 7 => vartheta(C_7) = 7*rho/(2+rho) = -1 + 6*rho - 2*rho^2
    theta = (-1, 6, -2)
    theta_bar = (5, 2, -2)  # 1 + sec(pi/7) = 1 + 2/rho = 5 + 2*rho - 2*rho^2
    assert zrho_mul((2, 1, 0), (4, -3, 1)) == (7, 0, 0)
    assert zrho_mul((2, 1, 0), theta) == (0, 7, 0)
    assert zrho_mul(theta, theta_bar) == (7, 0, 0)

    # Check exact integer bounds for floor(theta^d)
    powers: dict[str, Any] = {}
    floors: list[int] = []
    for d in range(1, max_d + 1):
        elem = zrho_pow(theta, d)
        lo_f, hi_f = zrho_interval(elem, rho_lo, rho_hi, scale)
        fl_lo = lo_f.numerator // lo_f.denominator
        fl_hi = hi_f.numerator // hi_f.denominator
        assert fl_lo == fl_hi, f"Interval too wide at d={d}"
        floors.append(int(fl_lo))
        # Irreducible cubic check: [Q(rho):Q] = 3 is prime, so c0 + c1*rho + c2*rho^2 in Q iff c1 == c2 == 0
        is_deg3_irrational = (elem[1] != 0 or elem[2] != 0)
        # Approximate float64 value from certified Decimal interval
        dec_mid = (Decimal(lo_f.numerator) / Decimal(lo_f.denominator) + Decimal(hi_f.numerator) / Decimal(hi_f.denominator)) / 2
        powers[str(d)] = {
            "zrho_coeffs": list(elem),
            "floor_exact": int(fl_lo),
            "is_degree3_irrational": is_deg3_irrational,
            "value_50d": format(dec_mid, ".50f"),
            "value_f64": float(dec_mid),
        }

    th_lo, th_hi = zrho_interval(theta, rho_lo, rho_hi, scale)
    thb_lo, thb_hi = zrho_interval(theta_bar, rho_lo, rho_hi, scale)
    th_mid = (Decimal(th_lo.numerator) / Decimal(th_lo.denominator) + Decimal(th_hi.numerator) / Decimal(th_hi.denominator)) / 2
    thb_mid = (Decimal(thb_lo.numerator) / Decimal(thb_lo.denominator) + Decimal(thb_hi.numerator) / Decimal(thb_hi.denominator)) / 2
    return {
        "rho_minimal_poly": "x^3 - x^2 - 2x + 1",
        "vartheta_c7_zrho": list(theta),
        "vartheta_cbar7_zrho": list(theta_bar),
        "exact_product_in_zrho": list(zrho_mul(theta, theta_bar)),
        "vartheta_c7_50d": format(th_mid, ".50f"),
        "vartheta_cbar7_50d": format(thb_mid, ".50f"),
        "floors_d1_to_d8": floors,
        "powers": powers,
    }


def certified_nth_root_str(m: int, d: int, digits: int = 30) -> tuple[str, float, bool]:
    """Integer-certified lower/upper rounding check for M^(1/d)."""
    scale = 10 ** digits
    # Initial guess via Decimal
    approx = int((Decimal(m) ** (Decimal(1) / Decimal(d))) * scale)
    lo = max(0, approx - 5)
    while (lo + 1) ** d <= m * (scale ** d):
        lo += 1
    while lo ** d > m * (scale ** d):
        lo -= 1
    ok = (lo ** d <= m * (scale ** d) < (lo + 1) ** d)
    assert ok
    s = f"{lo // scale}.{lo % scale:0{digits}d}"
    return s, m ** (1.0 / d), ok


# ---------------------------------------------------------------------------
# Three independent exact zero-conflict verification methods
# ---------------------------------------------------------------------------

def verify_method1_cube_packing(arr: np.ndarray, d: int) -> dict[str, Any]:
    """Method 1: Disjoint 2^d-cube packing I + {0,1}^d (mod 7) in uint16 array of size 7^d.

    u, v in Z_7^d satisfy d_{L_inf}(u, v) <= 1  <=>  (u + {0,1}^d) cap (v + {0,1}^d) != empty.
    """
    t0 = time.perf_counter()
    m = arr.shape[0]
    n = 7 ** d
    strides = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int64)
    occ = np.zeros(n, dtype=np.uint16)  # max possible overlap per shift is 1, total <= 2^d <= 256
    # Precompute shifted base coords modulo 7 for each axis: c0=arr, c1=(arr+1)%7
    base_0 = arr.astype(np.int64) * strides[None, :]
    base_1 = ((arr.astype(np.int64) + 1) % 7) * strides[None, :]
    # Accumulate via recursive axis splitting for speed: 2^d leaf updates
    idx_list = [np.zeros(m, dtype=np.int64)]
    for k in range(d):
        c0 = base_0[:, k]
        c1 = base_1[:, k]
        next_list = []
        for idx in idx_list:
            next_list.append(idx + c0)
            next_list.append(idx + c1)
        idx_list = next_list
    for idx in idx_list:
        occ += np.bincount(idx, minlength=n).astype(np.uint16)
    max_occ = int(occ.max())
    sum_occ = int(occ.sum())
    covered = int(np.count_nonzero(occ))
    conflict_cells = int(np.count_nonzero(occ > 1))
    expected_cov = m * (2 ** d)
    passed = (max_occ == 1 and sum_occ == expected_cov and covered == expected_cov and conflict_cells == 0)
    elapsed = time.perf_counter() - t0
    return {
        "passed": passed,
        "max_cube_occupancy": max_occ,
        "sum_cube_occupancy": sum_occ,
        "covered_cells": covered,
        "expected_covered_cells": expected_cov,
        "conflict_cells": conflict_cells,
        "holes": n - covered,
        "elapsed_s": round(elapsed, 4),
    }


def _count_adjacent_cross(a: np.ndarray, b: np.ndarray, same_block: bool, chunk: int = 128) -> int:
    """Count unordered pairs (u in a, v in b) with cyclic L_inf distance <= 1."""
    na = a.shape[0]
    conflicts = 0
    for i in range(0, na, chunk):
        ac = a[i : i + chunk]
        if same_block:
            # Check against b[i:] only, masking j <= i_local
            bc = b[i:]
            diff = np.abs(ac[:, None, :] - bc[None, :, :])
            cdist = np.minimum(diff, 7 - diff)
            adj = np.all(cdist <= 1, axis=2)  # shape (len_ac, len_bc)
            # Zero out lower triangle + diagonal (local_r >= local_c)
            rr = np.arange(ac.shape[0])[:, None]
            cc = np.arange(bc.shape[0])[None, :]
            adj &= (cc > rr)
            conflicts += int(np.count_nonzero(adj))
        else:
            diff = np.abs(ac[:, None, :] - b[None, :, :])
            cdist = np.minimum(diff, 7 - diff)
            adj = np.all(cdist <= 1, axis=2)
            conflicts += int(np.count_nonzero(adj))
    return conflicts


def verify_method2_pairwise_linf(arr: np.ndarray, d: int) -> dict[str, Any]:
    """Method 2: Exact cyclic L_inf pairwise check (independent of base-7 packing).

    For d <= 6: literal all-pairs check over all M(M-1)/2 pairs.
    For d >= 7: exact partition by coordinate 0 into 7 slices; checks every unordered pair
    within each slice and across every adjacent slice pair (c, (c+1)%7). Pairs in slices
    at cyclic distance >= 2 are mathematically guaranteed non-adjacent.
    """
    t0 = time.perf_counter()
    m = arr.shape[0]
    a8 = arr.astype(np.int8)
    conflicts = 0
    if d <= 6:
        mode = "all_pairs"
        pairs_checked = m * (m - 1) // 2
        conflicts = _count_adjacent_cross(a8, a8, same_block=True, chunk=128)
    else:
        mode = "exact_x0_slice_partition"
        slices = [a8[a8[:, 0] == c] for c in range(7)]
        assert sum(s.shape[0] for s in slices) == m
        pairs_checked = 0
        for c in range(7):
            s = slices[c]
            pairs_checked += s.shape[0] * (s.shape[0] - 1) // 2
            conflicts += _count_adjacent_cross(s, s, same_block=True, chunk=128)
            s_next = slices[(c + 1) % 7]
            pairs_checked += s.shape[0] * s_next.shape[0]
            conflicts += _count_adjacent_cross(s, s_next, same_block=False, chunk=128)
    elapsed = time.perf_counter() - t0
    return {
        "passed": (conflicts == 0),
        "mode": mode,
        "pairs_checked": int(pairs_checked),
        "total_unordered_pairs": int(m * (m - 1) // 2),
        "unordered_conflict_pairs": int(conflicts),
        "elapsed_s": round(elapsed, 4),
    }


def verify_method3_neighbor_offsets_and_maximality(arr: np.ndarray, d: int) -> dict[str, Any]:
    """Method 3: Exact 3^d-1 nonzero neighbor offset lookup (reverse stride order vs Method 1),
    plus exact separable d-axis closed-neighborhood dilation for maximality / uncovered_count.
    """
    t0 = time.perf_counter()
    m = arr.shape[0]
    n = 7 ** d
    # Reverse stride order relative to Method 1
    strides = np.array([7 ** k for k in range(d)], dtype=np.int64)
    in_set = np.zeros(n, dtype=np.uint8)
    base_idx = arr.astype(np.int64) @ strides
    in_set[base_idx] = 1
    unique_count = int(in_set.sum())

    # Precompute coordinate contributions for deltas in {-1, 0, +1}
    coords = arr.astype(np.int64)
    contrib = [
        [
            ((coords[:, k] + delta) % 7) * int(strides[k])
            for delta in (-1, 0, 1)
        ]
        for k in range(d)
    ]

    # Exact recursive enumeration of all 3^d offsets; skip all-zero offset
    ordered_conflicts = 0
    offsets_checked = 0

    def rec(axis: int, acc: np.ndarray, all_zero: bool) -> None:
        nonlocal ordered_conflicts, offsets_checked
        if axis == d:
            if not all_zero:
                ordered_conflicts += int(in_set[acc].sum())
                offsets_checked += 1
            return
        for di, delta in enumerate((-1, 0, 1)):
            rec(axis + 1, acc + contrib[axis][di], all_zero and (delta == 0))

    rec(0, np.zeros(m, dtype=np.int64), True)
    assert offsets_checked == 3 ** d - 1

    # Exact separable closed-neighborhood N[I] for maximality
    closed_nbr = in_set.reshape((7,) * d).astype(bool)
    for axis in range(d):
        closed_nbr = closed_nbr | np.roll(closed_nbr, 1, axis=axis) | np.roll(closed_nbr, -1, axis=axis)
    covered_nbr = int(closed_nbr.sum())
    uncovered = n - covered_nbr

    # Double-check reverse vs forward indexing consistency on maximality for d<=5 via brute neighbor marking?
    # Separable dilation is exact since {-1,0,1}^d is a Cartesian product.
    passed = (unique_count == m and ordered_conflicts == 0)
    elapsed = time.perf_counter() - t0
    return {
        "passed": passed,
        "unique_count": unique_count,
        "offsets_checked": offsets_checked,
        "ordered_conflict_hits": int(ordered_conflicts),
        "unordered_conflict_pairs": int(ordered_conflicts // 2),
        "closed_nbr_size": covered_nbr,
        "uncovered_count": int(uncovered),
        "is_maximal": (uncovered == 0),
        "elapsed_s": round(elapsed, 4),
    }


# ---------------------------------------------------------------------------
# Structural & Fourier summaries
# ---------------------------------------------------------------------------

def compute_structural_stats(arr: np.ndarray, d: int) -> dict[str, Any]:
    m = arr.shape[0]
    slice_hists = []
    slice_mins = []
    slice_maxs = []
    slice_ratios = []
    func_graph_axes = []
    for k in range(d):
        counts = np.bincount(arr[:, k], minlength=7).tolist()
        mn, mx = min(counts), max(counts)
        slice_hists.append(counts)
        slice_mins.append(mn)
        slice_maxs.append(mx)
        slice_ratios.append(None if mn == 0 else round(mx / mn, 6))
        # Check if projecting out coordinate k is injective
        cols = [j for j in range(d) if j != k]
        # Pack remaining d-1 coords into base-7 int
        strides = np.array([7 ** (d - 2 - idx) for idx in range(d - 1)], dtype=np.int64)
        proj = arr[:, cols].astype(np.int64) @ strides
        if np.unique(proj).shape[0] == m:
            func_graph_axes.append(k)
    return {
        "1d_slice_histograms": slice_hists,
        "1d_slice_min_global": min(slice_mins),
        "1d_slice_max_global": max(slice_maxs),
        "1d_slice_max_over_min_per_axis": slice_ratios,
        "1d_slice_max_over_min_global": (
            None if min(slice_mins) == 0 else round(max(slice_maxs) / min(slice_mins), 6)
        ),
        "pure_function_graph_axes": func_graph_axes,
        "is_pure_function_graph_any_axis": len(func_graph_axes) > 0,
    }


def compute_fourier_stats_numerical(arr: np.ndarray, d: int) -> dict[str, Any]:
    """Numerical float64 Z_7^d FFT spectral diagnostics (matches MASTER_OBSTRUCTION_MAP §6 E2)."""
    t0 = time.perf_counter()
    m = arr.shape[0]
    n = 7 ** d
    ind = np.zeros((7,) * d, dtype=np.float64)
    ind[tuple(arr[:, k] for k in range(d))] = 1.0
    fhat = np.fft.fftn(ind)
    mag2 = fhat.real * fhat.real + fhat.imag * fhat.imag
    dc_mag2 = float(mag2[(0,) * d])
    total_mag2 = float(mag2.sum())
    expected_total_mag2 = float(n * m)
    parseval_rel_err = abs(total_mag2 - expected_total_mag2) / expected_total_mag2
    non_dc_total = total_mag2 - dc_mag2

    mag2_no_dc = mag2.copy()
    mag2_no_dc[(0,) * d] = 0.0

    # Canonical "bad-coordinate" weight b_34(chi) = #{j : chi_j in {3, 4}}
    # (exact sign flip of 1 + 2*cos(2*pi*r/7) < 0; B_0 = {b_34 == 0} = {0,1,2,5,6}^d)
    grid_34 = np.meshgrid(*([np.isin(np.arange(7, dtype=np.uint8), (3, 4))] * d), indexing="ij")
    wt_34 = np.zeros((7,) * d, dtype=np.uint8)
    for g in grid_34:
        wt_34 += g

    b34_shell_shares = {}
    for b in range(0, d + 1):
        b34_shell_shares[str(b)] = float(mag2_no_dc[wt_34 == b].sum() / non_dc_total)
    b34_1_to_3 = sum(b34_shell_shares[str(b)] for b in range(1, min(3, d) + 1))

    # Ordinary nonzero Hamming weight wt_nz(chi) = #{j : chi_j != 0}
    grid_nz = np.meshgrid(*([np.arange(7, dtype=np.uint8) != 0] * d), indexing="ij")
    wt_nz = np.zeros((7,) * d, dtype=np.uint8)
    for g in grid_nz:
        wt_nz += g
    nz_shell_shares = {}
    for b in range(1, d + 1):
        nz_shell_shares[str(b)] = float(mag2_no_dc[wt_nz == b].sum() / non_dc_total)

    # Heavy b_34 = 1 modes (|xhat|/M >= 0.25) and their F_7 rank (matches §6 E2 convention)
    heavy_b1_34_mask = (wt_34 == 1) & (mag2_no_dc >= ((0.25 * m) ** 2))
    heavy_b1_34_count = int(heavy_b1_34_mask.sum())
    heavy_b1_34_rank = (
        f7_rank(np.argwhere(heavy_b1_34_mask).tolist(), d)
        if 0 < heavy_b1_34_count <= 2000
        else None
    )
    b1_34_max_over_m = float(math.sqrt(float(mag2_no_dc[wt_34 == 1].max())) / m)

    # Max non-DC magnitude / M
    max_non_dc_over_m = float(math.sqrt(float(mag2_no_dc.max())) / m)

    # Single-coordinate 3-coset slab max share of non-principal mass
    slab_max = 0.0
    slab_best = None
    for k in range(d):
        axes = tuple(i for i in range(d) if i != k)
        proj = mag2_no_dc.sum(axis=axes)  # length 7
        for c in range(7):
            val = float((proj[c] + proj[(c + 1) % 7] + proj[(c + 2) % 7]) / non_dc_total)
            if val > slab_max:
                slab_max = val
                slab_best = {"axis": k, "cosets": [c, (c + 1) % 7, (c + 2) % 7]}

    elapsed = time.perf_counter() - t0
    return {
        "kind": "numerical_float64_fft",
        "parseval_rel_err": parseval_rel_err,
        "max_non_dc_abs_over_M": round(max_non_dc_over_m, 6),
        "b34_0_non_dc_share_pct": round(100.0 * b34_shell_shares["0"], 4),
        "b34_1_share_non_dc_pct": round(100.0 * b34_shell_shares["1"], 4),
        "b34_1_to_3_share_non_dc_pct": round(100.0 * b34_1_to_3, 4),
        "b34_shell_shares_non_dc_pct": {k: round(100.0 * v, 4) for k, v in b34_shell_shares.items()},
        "b34_1_max_over_M": round(b1_34_max_over_m, 6),
        "heavy_b34_1_ge_025_count": heavy_b1_34_count,
        "heavy_b34_1_ge_025_f7_rank": heavy_b1_34_rank,
        "nz_hamming_shell_shares_non_dc_pct": {k: round(100.0 * v, 4) for k, v in nz_shell_shares.items()},
        "slab_3coset_max_share_non_dc_pct": round(100.0 * slab_max, 4),
        "slab_3coset_best": slab_best,
        "elapsed_s": round(elapsed, 4),
    }


def f7_rank(rows: list[list[int]], ncols: int) -> int:
    mat = [[x % 7 for x in r] for r in rows]
    rank = 0
    for col in range(ncols):
        piv = None
        for i in range(rank, len(mat)):
            if mat[i][col] != 0:
                piv = i
                break
        if piv is None:
            continue
        mat[rank], mat[piv] = mat[piv], mat[rank]
        inv = pow(mat[rank][col], -1, 7)
        mat[rank] = [(x * inv) % 7 for x in mat[rank]]
        for i in range(len(mat)):
            if i != rank and mat[i][col] != 0:
                factor = mat[i][col]
                mat[i] = [(mat[i][j] - factor * mat[rank][j]) % 7 for j in range(ncols)]
        rank += 1
    return rank


def run_negative_self_tests(d4_arr: np.ndarray, d8_arr: np.ndarray) -> dict[str, Any]:
    """Deliberately inject conflicts to prove all 3 verification methods catch violations."""
    # Test 1: d=4, replace vertex 1 with a wrap-around neighbor of vertex 0
    bad4 = d4_arr.copy()
    bad4[1] = (bad4[0] + np.array([6, 1, 0, 1], dtype=np.int64)) % 7
    m1_bad4 = verify_method1_cube_packing(bad4, 4)
    m2_bad4 = verify_method2_pairwise_linf(bad4, 4)
    m3_bad4 = verify_method3_neighbor_offsets_and_maximality(bad4, 4)

    # Test 2: d=4 duplicate vertex
    dup4 = d4_arr.copy()
    dup4[1] = dup4[0]
    m1_dup4 = verify_method1_cube_packing(dup4, 4)
    m2_dup4 = verify_method2_pairwise_linf(dup4, 4)
    m3_dup4 = verify_method3_neighbor_offsets_and_maximality(dup4, 4)

    # Test 3: d=8 boundary wrap-around conflict between slice x_0=0 and slice x_0=6
    bad8 = d8_arr.copy()
    idx_x0 = int(np.where(bad8[:, 0] == 0)[0][0])
    idx_x6 = int(np.where(bad8[:, 0] == 6)[0][0])
    bad8[idx_x6] = (bad8[idx_x0] + np.array([6, 1, 0, 6, 0, 1, 0, 0], dtype=np.int64)) % 7
    m1_bad8 = verify_method1_cube_packing(bad8, 8)
    m2_bad8 = verify_method2_pairwise_linf(bad8, 8)

    all_caught = (
        (not m1_bad4["passed"])
        and (not m2_bad4["passed"])
        and (not m3_bad4["passed"])
        and (not m1_dup4["passed"])
        and (not m2_dup4["passed"])
        and (not m3_dup4["passed"])
        and (not m1_bad8["passed"])
        and (not m2_bad8["passed"])
    )
    return {
        "all_injected_faults_caught": all_caught,
        "d4_neighbor_injection": {
            "m1_caught": not m1_bad4["passed"],
            "m1_max_occ": m1_bad4["max_cube_occupancy"],
            "m2_caught": not m2_bad4["passed"],
            "m2_conflicts": m2_bad4["unordered_conflict_pairs"],
            "m3_caught": not m3_bad4["passed"],
            "m3_ordered_hits": m3_bad4["ordered_conflict_hits"],
        },
        "d4_duplicate_injection": {
            "m1_caught": not m1_dup4["passed"],
            "m1_max_occ": m1_dup4["max_cube_occupancy"],
            "m2_caught": not m2_dup4["passed"],
            "m2_conflicts": m2_dup4["unordered_conflict_pairs"],
            "m3_caught": not m3_dup4["passed"],
            "m3_unique_count": m3_dup4["unique_count"],
        },
        "d8_wraparound_slice_injection": {
            "m1_caught": not m1_bad8["passed"],
            "m1_max_occ": m1_bad8["max_cube_occupancy"],
            "m2_caught": not m2_bad8["passed"],
            "m2_conflicts": m2_bad8["unordered_conflict_pairs"],
        },
    }


def main() -> None:
    t_start = time.perf_counter()
    theta_table = certify_vartheta_table(max_d=8)

    results: list[dict[str, Any]] = []
    vertex_sets: dict[str, set[tuple[int, ...]]] = {}
    arrays: dict[str, np.ndarray] = {}

    for rec in RECORDS:
        fpath = REPO_ROOT / rec["path"]
        d = rec["d"]
        expected_m = rec["expected_M"]
        sha = sha256_file(fpath)
        fsize = fpath.stat().st_size
        verts, meta = load_vertices(fpath, rec["format"], d)
        vset = set(verts)
        assert len(verts) == expected_m, f"{rec['id']}: len {len(verts)} != {expected_m}"
        assert len(vset) == expected_m, f"{rec['id']}: duplicates found ({len(vset)} unique)"

        # Cross-check source JSON if specified
        cross_check = None
        if "cross_check_json" in rec:
            cpath = REPO_ROOT / rec["cross_check_json"]
            cverts, cmeta = load_vertices(cpath, "json", d)
            cvset = set(cverts)
            cross_check = {
                "path": rec["cross_check_json"],
                "sha256": sha256_file(cpath),
                "size": len(cverts),
                "exact_set_equal": (vset == cvset),
                "intersection": len(vset & cvset),
                "source_meta": cmeta,
            }
            assert cross_check["exact_set_equal"], f"{rec['id']}: mismatch vs {rec['cross_check_json']}"

        arr = np.array(verts, dtype=np.int64)
        vertex_sets[rec["id"]] = vset
        arrays[rec["id"]] = arr

        m1 = verify_method1_cube_packing(arr, d)
        m2 = verify_method2_pairwise_linf(arr, d)
        m3 = verify_method3_neighbor_offsets_and_maximality(arr, d)

        n = 7 ** d
        holes = n - expected_m * (2 ** d)
        hole_frac = Fraction(holes, n)
        cov_frac = Fraction(expected_m * (2 ** d), n)
        density_frac = Fraction(expected_m, n)

        rate_30d, rate_f64, rate_ok = certified_nth_root_str(expected_m, d, digits=30)
        bits_per_dim = math.log2(expected_m) / d
        th_d_f64 = theta_table["powers"][str(d)]["value_f64"]
        th_d_floor = theta_table["powers"][str(d)]["floor_exact"]

        structural = compute_structural_stats(arr, d)
        fourier = compute_fourier_stats_numerical(arr, d)

        all_ok = (m1["passed"] and m2["passed"] and m3["passed"] and rate_ok)
        assert all_ok, f"{rec['id']}: verification failed!"

        entry = {
            "id": rec["id"],
            "d": d,
            "M": expected_m,
            "N_7_pow_d": n,
            "file_path": rec["path"],
            "file_bytes": fsize,
            "sha256": sha,
            "source_meta": meta,
            "cross_check_source": cross_check,
            "unique_vertices": len(vset),
            "all_coords_in_0_6": True,
            "zero_conflict_certified": all_ok,
            "method1_cube_packing": m1,
            "method2_pairwise_linf": m2,
            "method3_neighbor_offsets": m3,
            "exact_fractions": {
                "density_M_over_7d": f"{density_frac.numerator}/{density_frac.denominator}",
                "cube_coverage_M_2d_over_7d": f"{cov_frac.numerator}/{cov_frac.denominator}",
                "holes": holes,
                "hole_fraction": f"{hole_frac.numerator}/{hole_frac.denominator}",
                "hole_fraction_f64": float(hole_frac),
                "cube_coverage_f64": float(cov_frac),
            },
            "rate_and_benchmarks": {
                "rate_M_pow_1_over_d_30d_floor": rate_30d,
                "rate_f64": rate_f64,
                "rate_interval_certified": rate_ok,
                "bits_per_dim_f64": bits_per_dim,
                "vartheta_c7_pow_d_floor_exact": th_d_floor,
                "M_over_vartheta_c7_pow_d_f64": expected_m / th_d_f64,
                "M_over_floor_vartheta_pow_d_f64": expected_m / th_d_floor,
                "gap_to_floor_vartheta_pow_d": th_d_floor - expected_m,
            },
            "structural": structural,
            "fourier_numerical": fourier,
        }
        results.append(entry)
        print(
            f"[PASS] {rec['id']:8s} d={d} M={expected_m:5d} "
            f"rate={rate_f64:.10f} maximal={m3['is_maximal']}(uncov={m3['uncovered_count']}) "
            f"m1={m1['elapsed_s']:.2f}s m2={m2['elapsed_s']:.2f}s m3={m3['elapsed_s']:.2f}s "
            f"max|xhat|/M={fourier['max_non_dc_abs_over_M']:.6f} b34_1={fourier['b34_1_share_non_dc_pct']:.4f}% "
            f"heavy_b1={fourier['heavy_b34_1_ge_025_count']}(rk={fourier['heavy_b34_1_ge_025_f7_rank']}/{d})"
        )

    # Same-dimension overlaps
    overlaps = {
        "d6_1109_vs_1118": {
            "intersection": len(vertex_sets["d6_1109"] & vertex_sets["d6_1118"]),
            "union": len(vertex_sets["d6_1109"] | vertex_sets["d6_1118"]),
            "only_in_1109": len(vertex_sets["d6_1109"] - vertex_sets["d6_1118"]),
            "only_in_1118": len(vertex_sets["d6_1118"] - vertex_sets["d6_1109"]),
        },
        "d7_3670_vs_3686": {
            "intersection": len(vertex_sets["d7_3670"] & vertex_sets["d7_3686"]),
            "union": len(vertex_sets["d7_3670"] | vertex_sets["d7_3686"]),
            "only_in_3670": len(vertex_sets["d7_3670"] - vertex_sets["d7_3686"]),
            "only_in_3686": len(vertex_sets["d7_3686"] - vertex_sets["d7_3670"]),
        },
    }

    # Negative self-tests (mutation checks)
    self_tests = run_negative_self_tests(arrays["d4_108"], arrays["d8_12143"])
    assert self_tests["all_injected_faults_caught"], "Negative self-test failed!"
    print(f"[PASS] negative self-tests: all_injected_faults_caught={self_tests['all_injected_faults_caught']}")

    out = {
        "agent_id": "r2_p6_w19",
        "pod": "pod6_redteam",
        "task": "Independent zero-conflict verification of benchmark records d=4..8 in C_7^{boxtimes d}",
        "python_executable": "/opt/homebrew/opt/python@3.15/bin/python3",
        "total_records_verified": len(results),
        "all_zero_conflict_passed": all(r["zero_conflict_certified"] for r in results),
        "exact_algebraic_references": theta_table,
        "records": results,
        "same_dimension_overlaps": overlaps,
        "negative_self_tests": self_tests,
        "total_elapsed_s": round(time.perf_counter() - t_start, 3),
    }

    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} in {out['total_elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
