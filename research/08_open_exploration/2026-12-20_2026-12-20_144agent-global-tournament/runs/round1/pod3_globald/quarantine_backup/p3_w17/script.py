#!/usr/bin/env python3
"""Exact y = 1_{0,1}^d * x and hole set U = {y = 0} autocorrelation analysis.

Role: p3_w17 (pod3_globald)
Evaluates all five staged record codes for C_7^{boxtimes d}:
  - d=4, M=108 : witness_REPAIRED_d4_108_from107_108v.json
  - d=5, M=367 : witness_W55555_M367v.json
  - d=6, M=1109: witness_wa_d6_func_1109.txt
  - d=7, M=3670: witness_wa_c2_d7_func_from3670.txt
  - d=7, M=3686: witness_wa_c2_d7_from3686.txt

Computes:
  1. Exact integer shift-sum y_exact = 1_{0,1}^d * x and fast numpy FFT y_fft
     (cross-checked for rounding error and exact independence y in {0, 1}).
  2. Exact Phi_d, Psi_d, E_edge (both direct overlap formula and Psi_d - Phi_d),
     y-histogram, covered fraction 2^d M / 7^d, hole density |U|/7^d,
     comparison to (2*theta/7)^d and parity lower bound 7^{d-1}.
  3. Exact 1D-fiber parity defect histogram (every fiber of length 7 must have
     an odd number of holes >= 1).
  4. Exact spatial autocorrelation R_U(h) = |U cap (U - h)| and normalized
     correlation C_U(h) = Cov(1_U(v), 1_U(v+h)) / Var(1_U) via Wiener-Khinchin FFT
     (verified integer and cross-checked with C_y(h)).
  5. Exact Fourier power spectrum |hat{1_U}(chi)|^2 = w(chi) |hat{x}(chi)|^2
     (cross-checked numerically), Parseval breakdown by b(chi) = #{chi_j in +-3},
     B_0 vs B_{>=1} mass, w(chi) > 2^d vs <= 2^d sign-flip split, additive
     energy E_add(U)/|U|^3 and E_add(I)/|I|^3, top modes, F_7 rank of heavy b=1
     modes, and effective support/IPR metrics.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[7]
OUT_DIR = Path(__file__).resolve().parent
OUT_JSON = OUT_DIR / "output.json"

THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C_COV = 2.0 * THETA7 / 7.0  # 0.947904916398313

CODES = [
    {
        "label": "d4_108",
        "d": 4,
        "expected_M": 108,
        "format": "json",
        "relpath": "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json",
    },
    {
        "label": "d5_367",
        "d": 5,
        "expected_M": 367,
        "format": "json",
        "relpath": "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json",
    },
    {
        "label": "d6_1109",
        "d": 6,
        "expected_M": 1109,
        "format": "txt",
        "relpath": "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt",
    },
    {
        "label": "d7_3670",
        "d": 7,
        "expected_M": 3670,
        "format": "txt",
        "relpath": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt",
    },
    {
        "label": "d7_3686",
        "d": 7,
        "expected_M": 3686,
        "format": "txt",
        "relpath": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt",
    },
]

# 1D weights on Z_7 for K = 1_{0,1}: w_1(c) = |1 + exp(-2 pi i c / 7)|^2 = 4 cos^2(pi c / 7)
W1 = np.array([4.0 * math.cos(math.pi * c / 7.0) ** 2 for c in range(7)], dtype=np.float64)
# Lee distance from 0 in Z_7: min(c, 7 - c) in {0, 1, 2, 3}
LEE1 = np.array([min(c, 7 - c) for c in range(7)], dtype=np.int8)
# Is +-3 mod 7 (b-coordinate indicator)
B1 = np.array([1 if c in (3, 4) else 0 for c in range(7)], dtype=np.int8)


def load_vertices(spec: dict[str, Any]) -> np.ndarray:
    path = REPO_ROOT / spec["relpath"]
    if spec["format"] == "json":
        with path.open("r", encoding="utf-8") as fh:
            data = json.load(fh)
        verts = np.asarray(data["vertices"], dtype=np.int64)
    else:
        rows = []
        with path.open("r", encoding="utf-8") as fh:
            for line in fh:
                s = line.strip()
                if not s:
                    continue
                rows.append([int(tok) for tok in s.split()])
        verts = np.asarray(rows, dtype=np.int64)
    assert verts.ndim == 2 and verts.shape[1] == spec["d"], f"Bad shape {verts.shape}"
    assert verts.shape[0] == spec["expected_M"], f"Expected {spec['expected_M']}, got {verts.shape[0]}"
    assert np.all((verts >= 0) & (verts < 7)), "Coordinates out of {0..6}"
    return verts


def gf7_rank(rows: list[tuple[int, ...]], d: int) -> int:
    """Exact rank over GF(7) via Gaussian elimination."""
    if not rows:
        return 0
    mat = [[int(x) % 7 for x in r] for r in rows]
    inv = [0] + [pow(k, -1, 7) for k in range(1, 7)]
    r_idx = 0
    for c in range(d):
        pivot = None
        for r in range(r_idx, len(mat)):
            if mat[r][c] % 7 != 0:
                pivot = r
                break
        if pivot is None:
            continue
        mat[r_idx], mat[pivot] = mat[pivot], mat[r_idx]
        p_inv = inv[mat[r_idx][c] % 7]
        mat[r_idx] = [(val * p_inv) % 7 for val in mat[r_idx]]
        for r in range(len(mat)):
            if r != r_idx and mat[r][c] != 0:
                factor = mat[r][c]
                mat[r] = [(mat[r][k] - factor * mat[r_idx][k]) % 7 for k in range(d)]
        r_idx += 1
        if r_idx == d:
            break
    return r_idx


def exact_convolution_shifts(x_int: np.ndarray, d: int) -> np.ndarray:
    """Exact integer circular convolution y(v) = sum_{s in {0,1}^d} x(v - s mod 7)."""
    y = np.zeros_like(x_int, dtype=np.int64)
    for s in itertools.product((0, 1), repeat=d):
        y += np.roll(x_int, shift=s, axis=tuple(range(d)))
    return y


def exact_edge_term_from_x_rx(R_x: np.ndarray, sum_x: int, d: int) -> float:
    """Directly compute sum_{a ~ b} 2^{-d_H(a,b)} x(a) x(b) / sum(x) from integer autocorrelation R_x."""
    acc = 0.0
    for s in itertools.product((-1, 0, 1), repeat=d):
        if all(c == 0 for c in s):
            continue
        d_h = sum(1 for c in s if c != 0)
        idx = tuple((c % 7) for c in s)
        overlap = int(R_x[idx])
        if overlap:
            acc += (2.0 ** (-d_h)) * overlap
    return acc / float(sum_x)


def build_grid_1d_product(vec1d: np.ndarray, d: int, dtype: Any) -> np.ndarray:
    """Build separable product tensor prod_j vec1d[i_j] on (7,)*d."""
    arr = np.asarray(vec1d, dtype=dtype)
    out = arr
    for _ in range(d - 1):
        out = np.multiply.outer(out, arr)
    return out


def build_grid_1d_sum(vec1d: np.ndarray, d: int, dtype: Any) -> np.ndarray:
    """Build separable sum tensor sum_j vec1d[i_j] on (7,)*d."""
    arr = np.asarray(vec1d, dtype=dtype)
    out = arr
    for _ in range(d - 1):
        out = np.add.outer(out, arr)
    return out


def decode_flat_index(idx: int, d: int) -> list[int]:
    coords = [0] * d
    for j in range(d - 1, -1, -1):
        coords[j] = idx % 7
        idx //= 7
    return coords


def encode_coords(coords: tuple[int, ...] | list[int]) -> int:
    val = 0
    for c in coords:
        val = val * 7 + int(c)
    return val


def energy_concentration(p_vals: np.ndarray, fracs=(0.5, 0.8, 0.9, 0.95, 0.99)) -> dict[str, int]:
    """Minimum number of non-DC modes needed to capture given energy fractions."""
    s = np.sort(p_vals)[::-1]
    csum = np.cumsum(s)
    res = {}
    for f in fracs:
        idx = int(np.searchsorted(csum, f, side="left")) + 1
        res[f"{int(round(f*100))}pct"] = min(idx, int(p_vals.size))
    return res


def analyze_code(spec: dict[str, Any]) -> dict[str, Any]:
    t0 = time.perf_counter()
    d = spec["d"]
    N = 7 ** d
    shape = (7,) * d
    verts = load_vertices(spec)

    # Check uniqueness & build exact indicator x = 1_I
    x_int = np.zeros(shape, dtype=np.int64)
    np.add.at(x_int, tuple(verts.T), 1)
    M_unique = int(np.count_nonzero(x_int))
    M_sum = int(np.sum(x_int))
    x_max = int(np.max(x_int))
    assert M_unique == M_sum == spec["expected_M"] and x_max == 1, (
        f"Duplicate vertex detected in {spec['label']}"
    )

    # 1. Exact clique-cover convolution y = 1_{0,1}^d * x
    #    (a) Exact integer shift-sum
    y_exact = exact_convolution_shifts(x_int, d)
    #    (b) Fast numpy FFT circular convolution
    K = np.zeros(shape, dtype=np.float64)
    for s in itertools.product((0, 1), repeat=d):
        K[s] = 1.0
    x_f = x_int.astype(np.float64)
    x_hat = np.fft.fftn(x_f)
    K_hat = np.fft.fftn(K)
    y_fft = np.fft.ifftn(x_hat * K_hat).real
    y_fft_max_err = float(np.max(np.abs(y_fft - y_exact)))
    assert y_fft_max_err < 1e-10, f"FFT mismatch: {y_fft_max_err}"

    # Histogram of y
    y_vals, y_counts = np.unique(y_exact, return_counts=True)
    y_hist = {str(int(v)): int(c) for v, c in zip(y_vals, y_counts)}
    is_valid_indep = bool(np.all((y_exact == 0) | (y_exact == 1)))

    # 2. Exact Phi_d, Psi_d, E_edge
    #    Self-normalized on P_d(rho_eff) with sum(x) = M
    sum_x = int(np.sum(x_int))
    sum_x2 = int(np.sum(x_int * x_int))
    sum_y = int(np.sum(y_exact))
    sum_y2 = int(np.sum(y_exact * y_exact))
    assert sum_y == (2 ** d) * sum_x

    x_pow_check = x_hat.real ** 2 + x_hat.imag ** 2
    R_x_raw = np.fft.ifftn(x_pow_check).real
    R_x = np.rint(R_x_raw).astype(np.int64)
    assert float(np.max(np.abs(R_x_raw - R_x))) < 1e-8
    assert int(R_x.ravel()[0]) == sum_x

    phi_d = sum_x2 / sum_x
    psi_d = sum_y2 / ((2 ** d) * sum_x)
    e_edge_diff = psi_d - phi_d
    e_edge_direct = exact_edge_term_from_x_rx(R_x, sum_x, d)
    assert abs(e_edge_diff - e_edge_direct) < 1e-14

    # Exact integer hole set U = {y = 0}
    U_int = (y_exact == 0).astype(np.int64)
    U_size = int(np.sum(U_int))
    covered_size = int(N - U_size)
    cov_frac = covered_size / N
    hole_density = U_size / N
    assert U_size == N - (2 ** d) * M_sum if is_valid_indep else True

    # Parity & Lovasz comparison
    parity_lb = 7 ** (d - 1)
    lovasz_cov_frac = C_COV ** d
    lovasz_hole_density = 1.0 - lovasz_cov_frac
    rate = M_sum ** (1.0 / d)

    # 3. 1D-fiber hole count & parity check across all d axes
    fiber_hist_total: dict[str, int] = {}
    fiber_hist_by_axis: list[dict[str, int]] = []
    all_fibers_odd = True
    min_fiber_holes = 8
    for axis in range(d):
        fc = np.sum(U_int, axis=axis)
        if np.any(fc % 2 == 0):
            all_fibers_odd = False
        min_fiber_holes = min(min_fiber_holes, int(np.min(fc)))
        fv, fcnt = np.unique(fc, return_counts=True)
        ax_d = {str(int(v)): int(c) for v, c in zip(fv, fcnt)}
        fiber_hist_by_axis.append(ax_d)
        for k, v in ax_d.items():
            fiber_hist_total[k] = fiber_hist_total.get(k, 0) + v

    # 4. Exact Fourier transform of U and Wiener-Khinchin autocorrelation
    U_f = U_int.astype(np.float64)
    U_hat = np.fft.fftn(U_f)
    U_pow = (U_hat.real ** 2 + U_hat.imag ** 2)
    x_pow = (x_hat.real ** 2 + x_hat.imag ** 2)

    # Check exact identity |U_hat(chi)|^2 = w(chi) |x_hat(chi)|^2 for all chi != 0
    w_grid = build_grid_1d_product(W1, d, np.float64)
    flat_mask_nz = np.ones(N, dtype=bool)
    flat_mask_nz[0] = False

    U_pow_flat = U_pow.ravel()
    x_pow_flat = x_pow.ravel()
    w_flat = w_grid.ravel()
    # Compare normalized by N * U_size
    if is_valid_indep:
        wk_id_err = float(
            np.max(np.abs(U_pow_flat[flat_mask_nz] - w_flat[flat_mask_nz] * x_pow_flat[flat_mask_nz]))
            / (N * U_size)
        )
    else:
        wk_id_err = None

    # Exact Parseval checks
    u_dc = float(U_hat.ravel()[0].real)
    assert abs(u_dc - U_size) < 1e-9
    u_non_dc_total = float(np.sum(U_pow_flat[flat_mask_nz]))
    u_non_dc_expected = float(N * U_size - U_size * U_size)
    u_parseval_err = abs(u_non_dc_total - u_non_dc_expected) / u_non_dc_expected
    assert u_parseval_err < 1e-11, f"U Parseval err: {u_parseval_err}"

    x_non_dc_total = float(np.sum(x_pow_flat[flat_mask_nz]))
    x_non_dc_expected = float(N * M_sum - M_sum * M_sum)
    x_parseval_err = abs(x_non_dc_total - x_non_dc_expected) / x_non_dc_expected
    assert x_parseval_err < 1e-11, f"x Parseval err: {x_parseval_err}"

    # Spatial autocorrelation R_U(h) = sum_v 1_U(v) 1_U(v + h)
    # Note: ifftn(|FFT(U)|^2) gives sum_v U(v) U(v + h) (symmetric for real U)
    R_U_raw = np.fft.ifftn(U_pow).real
    R_U = np.rint(R_U_raw).astype(np.int64)
    R_U_err = float(np.max(np.abs(R_U_raw - R_U)))
    assert R_U_err < 1e-7, f"R_U non-integer residual: {R_U_err}"
    assert int(R_U.ravel()[0]) == U_size
    assert int(np.sum(R_U)) == U_size * U_size

    # Verify R_U(h) == R_U(-h)
    neg_idx = tuple(np.array([(-i) % 7 for i in range(7)]))
    R_U_rev = R_U[np.ix_(*([neg_idx] * d))]
    assert np.array_equal(R_U, R_U_rev), "R_U not even!"

    # Verify Cov(1_U(v), 1_U(v+h)) == Cov(y(v), y(v+h)) when y in {0,1}
    var_U = hole_density * (1.0 - hole_density)
    C_U = (R_U.astype(np.float64) / N - hole_density * hole_density) / var_U
    C_U_flat = C_U.ravel()
    C_U_nz = C_U_flat[flat_mask_nz]
    R_U_nz = R_U.ravel()[flat_mask_nz]
    if is_valid_indep:
        R_y_raw = np.fft.ifftn(np.abs(np.fft.fftn(y_exact.astype(np.float64))) ** 2).real
        R_y = np.rint(R_y_raw).astype(np.int64)
        C_y = (R_y.astype(np.float64) / N - cov_frac * cov_frac) / var_U
        cy_cu_err = float(np.max(np.abs(C_U - C_y)))
        assert cy_cu_err < 1e-11
    else:
        cy_cu_err = None

    # Spatial autocorrelation summary stats (h != 0)
    cu_min_i = int(np.argmin(C_U_nz))
    cu_max_i = int(np.argmax(C_U_nz))
    # Convert index in nz back to full flat index (+1 since only 0 removed)
    spatial_summary = {
        "R_U_0": int(U_size),
        "sum_R_U": int(U_size * U_size),
        "R_U_fft_max_int_err": R_U_err,
        "C_U_vs_C_y_max_err": cy_cu_err,
        "C_U_nonzero_count": int(N - 1),
        "C_U_mean": float(np.mean(C_U_nz)),
        "C_U_expected_mean": float(-1.0 / (N - 1)),
        "C_U_std": float(np.std(C_U_nz)),
        "C_U_min": float(C_U_nz[cu_min_i]),
        "C_U_min_R_U": int(R_U_nz[cu_min_i]),
        "C_U_min_shift": decode_flat_index(cu_min_i + 1, d),
        "C_U_max": float(C_U_nz[cu_max_i]),
        "C_U_max_R_U": int(R_U_nz[cu_max_i]),
        "C_U_max_shift": decode_flat_index(cu_max_i + 1, d),
        "R_U_zero_count_nz": int(np.count_nonzero(R_U_nz == 0)),
        "R_U_full_count_nz": int(np.count_nonzero(R_U_nz == U_size)),
        "C_U_quantiles": {
            q_lbl: float(np.quantile(C_U_nz, q))
            for q_lbl, q in [("p01", 0.01), ("p05", 0.05), ("p25", 0.25), ("p50", 0.50), ("p75", 0.75), ("p95", 0.95), ("p99", 0.99)]
        },
    }

    # Group spatial C_U(h) by:
    #   - orbit type (n1, n2, n3) = counts of Lee distances 1, 2, 3 in h
    #   - Hamming weight wt(h)
    #   - Lee L_inf norm and L_1 norm
    #   - graph edge indicator (L_inf == 1)
    n1_grid = build_grid_1d_sum((LEE1 == 1).astype(np.int8), d, np.int8).ravel()
    n2_grid = build_grid_1d_sum((LEE1 == 2).astype(np.int8), d, np.int8).ravel()
    n3_grid = build_grid_1d_sum((LEE1 == 3).astype(np.int8), d, np.int8).ravel()
    wt_grid = (n1_grid + n2_grid + n3_grid)
    l1_lee_grid = n1_grid + 2 * n2_grid + 3 * n3_grid

    # By Hamming weight
    by_wt = {}
    for w_val in range(1, d + 1):
        m = wt_grid == w_val
        vals = C_U_flat[m]
        rvals = R_U.ravel()[m]
        by_wt[str(w_val)] = {
            "count": int(vals.size),
            "C_U_mean": float(np.mean(vals)),
            "C_U_std": float(np.std(vals)),
            "C_U_min": float(np.min(vals)),
            "C_U_max": float(np.max(vals)),
            "R_U_mean": float(np.mean(rvals)),
        }

    # By graph adjacency (L_inf(h) == 1, i.e., h in {-1,0,1}^d \ {0})
    edge_mask = (n2_grid == 0) & (n3_grid == 0) & (n1_grid >= 1)
    b0_shift_mask = (n3_grid == 0) & (wt_grid >= 1)
    by_region = {
        "C7d_edges_Linf1": {
            "count": int(np.count_nonzero(edge_mask)),
            "C_U_mean": float(np.mean(C_U_flat[edge_mask])),
            "C_U_std": float(np.std(C_U_flat[edge_mask])),
            "C_U_min": float(np.min(C_U_flat[edge_mask])),
            "C_U_max": float(np.max(C_U_flat[edge_mask])),
            "R_U_mean": float(np.mean(R_U.ravel()[edge_mask])),
        },
        "Linf_le_2_nz": {
            "count": int(np.count_nonzero(b0_shift_mask)),
            "C_U_mean": float(np.mean(C_U_flat[b0_shift_mask])),
            "C_U_std": float(np.std(C_U_flat[b0_shift_mask])),
            "C_U_min": float(np.min(C_U_flat[b0_shift_mask])),
            "C_U_max": float(np.max(C_U_flat[b0_shift_mask])),
        },
        "Linf_eq_3": {
            "count": int(np.count_nonzero(n3_grid >= 1)),
            "C_U_mean": float(np.mean(C_U_flat[n3_grid >= 1])),
            "C_U_std": float(np.std(C_U_flat[n3_grid >= 1])),
            "C_U_min": float(np.min(C_U_flat[n3_grid >= 1])),
            "C_U_max": float(np.max(C_U_flat[n3_grid >= 1])),
        },
    }

    # By Lee L1 distance
    by_lee_l1 = {}
    for l_val in range(1, 3 * d + 1):
        m = l1_lee_grid == l_val
        if not np.any(m):
            continue
        vals = C_U_flat[m]
        by_lee_l1[str(l_val)] = {
            "count": int(vals.size),
            "C_U_mean": float(np.mean(vals)),
            "C_U_std": float(np.std(vals)),
            "C_U_min": float(np.min(vals)),
            "C_U_max": float(np.max(vals)),
        }

    # By full D_14^d x S_d orbit type (n1, n2, n3) — keep concise: top/all if small
    orbit_rows = []
    for n3_v in range(d + 1):
        for n2_v in range(d + 1 - n3_v):
            for n1_v in range(d + 1 - n3_v - n2_v):
                if n1_v + n2_v + n3_v == 0:
                    continue
                m = (n1_grid == n1_v) & (n2_grid == n2_v) & (n3_grid == n3_v)
                vals = C_U_flat[m]
                orbit_rows.append({
                    "n1_n2_n3": [n1_v, n2_v, n3_v],
                    "count": int(vals.size),
                    "C_U_mean": float(np.mean(vals)),
                    "C_U_min": float(np.min(vals)),
                    "C_U_max": float(np.max(vals)),
                })

    # Per-axis 1D shifts s * e_j for s in {1, 2, 3}
    axis_1d = []
    for j in range(d):
        row = {"axis": j}
        for s in (1, 2, 3):
            coords = [0] * d
            coords[j] = s
            idx = encode_coords(coords)
            row[f"C_U_s{s}"] = float(C_U_flat[idx])
            row[f"R_U_s{s}"] = int(R_U.ravel()[idx])
        axis_1d.append(row)

    # Top-10 positive and top-10 negative spatial shifts (canonically filtered to avoid h/-h dupes)
    order_desc = np.argsort(C_U_nz)[::-1]
    order_asc = np.argsort(C_U_nz)

    def pick_unique_shifts(order: np.ndarray, k: int = 10) -> list[dict[str, Any]]:
        seen = set()
        out = []
        for pos in order:
            flat_i = int(pos) + 1
            coords = tuple(decode_flat_index(flat_i, d))
            neg = tuple((-c) % 7 for c in coords)
            canon = min(coords, neg)
            if canon in seen:
                continue
            seen.add(canon)
            out.append({
                "shift": list(coords),
                "n1_n2_n3": [int(n1_grid[flat_i]), int(n2_grid[flat_i]), int(n3_grid[flat_i])],
                "R_U": int(R_U.ravel()[flat_i]),
                "C_U": float(C_U_flat[flat_i]),
            })
            if len(out) >= k:
                break
        return out

    top_pos_shifts = pick_unique_shifts(order_desc, 10)
    top_neg_shifts = pick_unique_shifts(order_asc, 10)

    # 5. Fourier autocorrelation / power spectrum of U and x
    p_U_nz = U_pow_flat[flat_mask_nz] / u_non_dc_total
    p_x_nz = x_pow_flat[flat_mask_nz] / x_non_dc_total
    assert abs(float(np.sum(p_U_nz)) - 1.0) < 1e-11
    assert abs(float(np.sum(p_x_nz)) - 1.0) < 1e-11

    b_grid = build_grid_1d_sum(B1, d, np.int8).ravel()
    b_nz = b_grid[flat_mask_nz]
    w_nz = w_flat[flat_mask_nz]

    # Parseval breakdown by b(chi) = #{j : chi_j in +-3}
    by_b = {}
    for bv in range(d + 1):
        m = b_nz == bv
        cnt = int(np.count_nonzero(m))
        p_u_sum = float(np.sum(p_U_nz[m]))
        p_x_sum = float(np.sum(p_x_nz[m]))
        # Expected random share of non-DC modes = cnt / (N - 1)
        rand_share = cnt / (N - 1)
        by_b[str(bv)] = {
            "mode_count": cnt,
            "mode_frac": rand_share,
            "p_U_share": p_u_sum,
            "p_U_ratio_vs_random": p_u_sum / rand_share if cnt else 0.0,
            "p_x_share": p_x_sum,
            "p_x_ratio_vs_random": p_x_sum / rand_share if cnt else 0.0,
            "mean_w_on_modes": float(np.mean(w_nz[m])) if cnt else 0.0,
        }

    # w(chi) > 2^d vs <= 2^d sign-flip split (exp121)
    thresh = float(2 ** d)
    gt_mask = w_nz > thresh
    le_mask = ~gt_mask
    diff_w = w_nz - thresh
    signflip = {
        "threshold_2pow_d": thresh,
        "modes_w_gt_2d": int(np.count_nonzero(gt_mask)),
        "modes_w_gt_2d_frac": float(np.count_nonzero(gt_mask) / (N - 1)),
        "modes_w_gt_2d_in_B_ge1": int(np.count_nonzero(gt_mask & (b_nz >= 1))),
        "p_x_share_w_gt_2d": float(np.sum(p_x_nz[gt_mask])),
        "p_x_share_w_gt_2d_in_B_ge1": float(np.sum(p_x_nz[gt_mask & (b_nz >= 1)])),
        "p_U_share_w_gt_2d": float(np.sum(p_U_nz[gt_mask])),
        "p_U_share_w_gt_2d_in_B_ge1": float(np.sum(p_U_nz[gt_mask & (b_nz >= 1)])),
        "signed_sum_pos_over_N": float(np.sum(diff_w[gt_mask] * x_pow_flat[flat_mask_nz][gt_mask]) / N),
        "signed_sum_neg_over_N": float(np.sum(diff_w[le_mask] * x_pow_flat[flat_mask_nz][le_mask]) / N),
        "signed_sum_total_over_N": float(np.sum(diff_w * x_pow_flat[flat_mask_nz]) / N),
        "signed_sum_expected_over_N": float(-((4 ** d - 2 ** d) * (M_sum ** 2)) / N),
        "B_ge1_signed_sum_pos_over_N": float(
            np.sum(diff_w[gt_mask & (b_nz >= 1)] * x_pow_flat[flat_mask_nz][gt_mask & (b_nz >= 1)]) / N
        ),
        "B_ge1_signed_sum_neg_over_N": float(
            np.sum(diff_w[le_mask & (b_nz >= 1)] * x_pow_flat[flat_mask_nz][le_mask & (b_nz >= 1)]) / N
        ),
    }

    # Exact additive energy E_add(S) = (1/N) sum_chi |hat{1_S}(chi)|^4
    # Random baseline for E_add(S) / |S|^3 is 1/N + (3*(N-|S|)/(N*|S|))? Wait:
    # Exact E[E_add(S)] for uniform random |S|-subset? Use the simple independent p=|S|/N baseline:
    # E_add(rand) / |S|^3 ~ 1/|S|^2 + 2/|S| - 2/N + 1/N  (Wait: exact simple comparison is 1/N * |S|^4 vs |S|^3 -> ratio |S|/N)
    e_add_I = float(np.sum(x_pow_flat * x_pow_flat) / N)
    e_add_U = float(np.sum(U_pow_flat * U_pow_flat) / N)
    # Random independent Bernoulli(p) exact E[sum_{a+b=c+d} X_a X_b X_c X_d] / (N p)^3:
    # a=b=c=d: Np; pair match (3 ways, -3): 3 N^2 p^2; distinct: N^3 p^4.
    # For normalized metric we report both E_add/|S|^3 and the ratio to the Bernoulli baseline (|S|/N + 2/|S| - ...).
    # Actually simplest exact comparison: non-DC L4 ratio sum_{chi!=0} |hat{f}(chi)|^4 / (sum_{chi!=0} |hat{f}(chi)|^2)^2 (IPR of non-DC spectrum)
    ipr_U = float(np.sum(p_U_nz * p_U_nz))
    ipr_x = float(np.sum(p_x_nz * p_x_nz))

    # Top-12 Fourier modes of U (and x), deduplicating chi / -chi
    def pick_top_modes(p_nz_arr: np.ndarray, k: int = 12) -> list[dict[str, Any]]:
        order = np.argsort(p_nz_arr)[::-1]
        seen = set()
        out = []
        for pos in order:
            flat_i = int(pos) + 1
            coords = tuple(decode_flat_index(flat_i, d))
            neg = tuple((-c) % 7 for c in coords)
            canon = min(coords, neg)
            if canon in seen:
                continue
            seen.add(canon)
            out.append({
                "chi": list(coords),
                "b": int(b_grid[flat_i]),
                "w": float(w_flat[flat_i]),
                "p_U": float(p_U_nz[pos]),
                "r_U_vs_flat": float((N - 1) * p_U_nz[pos]),
                "p_x": float(p_x_nz[pos]),
                "r_x_vs_flat": float((N - 1) * p_x_nz[pos]),
                "abs_xhat_over_M": float(math.sqrt(x_pow_flat[flat_i]) / M_sum),
                "abs_Uhat_over_U": float(math.sqrt(U_pow_flat[flat_i]) / U_size),
            })
            if len(out) >= k:
                break
        return out

    top_U_modes = pick_top_modes(p_U_nz, 12)
    top_x_modes = pick_top_modes(p_x_nz, 12)

    # GF(7) rank of top heavy b=1 modes of x (|xhat/M| >= 0.2 and top-2d modes)
    b1_indices = np.nonzero(b_nz == 1)[0]
    b1_order = b1_indices[np.argsort(p_x_nz[b1_indices])[::-1]]
    heavy_b1_020 = [
        tuple(decode_flat_index(int(pos) + 1, d))
        for pos in b1_order
        if math.sqrt(x_pow_flat[int(pos) + 1]) / M_sum >= 0.20
    ]
    heavy_b1_040 = [
        tuple(decode_flat_index(int(pos) + 1, d))
        for pos in b1_order
        if math.sqrt(x_pow_flat[int(pos) + 1]) / M_sum >= 0.40
    ]
    b1_u_order = b1_indices[np.argsort(p_U_nz[b1_indices])[::-1]]
    top_2d_b1_u = [tuple(decode_flat_index(int(pos) + 1, d)) for pos in b1_u_order[: 4 * d]]

    # Max non-DC |xhat|/M and |Uhat|/U
    max_xhat_idx = int(np.argmax(p_x_nz)) + 1
    max_Uhat_idx = int(np.argmax(p_U_nz)) + 1

    # Pure g-Parseval check (exp120): sum_{B_{>=1}} w(chi) |hat{x}|^2 vs N^2 u_d (1 - u_d)
    # Note: for an independent set, sum_{chi!=0} w(chi) |hat{x}|^2 = sum_{chi!=0} |hat{1_U}|^2 = N^2 u_d (1-u_d) = 2^d M |U|.
    # And exp120's B_d = (N / theta^{2d}) Var(g) gives sum_{B_{>=1}} w(chi) |hat{x}|^2 <= N |U| (1 - |U|/N)
    # Wait: let's record exact sum_{B_{>=1}} w(chi) |hat{x}|^2 and sum_{B_0\{0}} w(chi) |hat{x}|^2.
    fourier_summary = {
        "wk_identity_max_rel_err": wk_id_err,
        "U_parseval_rel_err": u_parseval_err,
        "x_parseval_rel_err": x_parseval_err,
        "U_non_dc_power": u_non_dc_total,
        "x_non_dc_power": x_non_dc_total,
        "B0_mass_share_of_x": by_b["0"]["p_x_share"],
        "B0_mass_share_of_U": by_b["0"]["p_U_share"],
        "B0_suppression_ratio_x": by_b["0"]["mode_frac"] / by_b["0"]["p_x_share"] if by_b["0"]["p_x_share"] else None,
        "B1_mass_share_of_x": by_b["1"]["p_x_share"],
        "B1_mass_share_of_U": by_b["1"]["p_U_share"],
        "max_abs_xhat_over_M": float(math.sqrt(x_pow_flat[max_xhat_idx]) / M_sum),
        "max_abs_xhat_chi": decode_flat_index(max_xhat_idx, d),
        "max_abs_Uhat_over_U": float(math.sqrt(U_pow_flat[max_Uhat_idx]) / U_size),
        "max_abs_Uhat_chi": decode_flat_index(max_Uhat_idx, d),
        "max_p_U": float(np.max(p_U_nz)),
        "max_r_U_vs_flat": float((N - 1) * np.max(p_U_nz)),
        "max_p_x": float(np.max(p_x_nz)),
        "max_r_x_vs_flat": float((N - 1) * np.max(p_x_nz)),
        "ipr_U_non_dc": ipr_U,
        "ipr_U_times_Nm1": float((N - 1) * ipr_U),
        "ipr_x_non_dc": ipr_x,
        "ipr_x_times_Nm1": float((N - 1) * ipr_x),
        "eff_modes_U_1_over_ipr": float(1.0 / ipr_U),
        "eff_modes_x_1_over_ipr": float(1.0 / ipr_x),
        "energy_concentration_U": energy_concentration(p_U_nz),
        "energy_concentration_x": energy_concentration(p_x_nz),
        "E_add_I": e_add_I,
        "E_add_I_over_M3": float(e_add_I / (M_sum ** 3)),
        "E_add_I_ratio_vs_M_over_N": float((e_add_I / (M_sum ** 3)) / (M_sum / N)),
        "E_add_U": e_add_U,
        "E_add_U_over_U3": float(e_add_U / (U_size ** 3)),
        "E_add_U_ratio_vs_U_over_N": float((e_add_U / (U_size ** 3)) / (U_size / N)),
        "heavy_b1_x_ge_020_count": len(heavy_b1_020),
        "heavy_b1_x_ge_020_gf7_rank": gf7_rank(heavy_b1_020, d),
        "heavy_b1_x_ge_040_count": len(heavy_b1_040),
        "heavy_b1_x_ge_040_gf7_rank": gf7_rank(heavy_b1_040, d),
        "top_4d_b1_U_gf7_rank": gf7_rank(top_2d_b1_u, d),
        "sum_w_xpow_B_ge1": float(np.sum(w_nz[b_nz >= 1] * x_pow_flat[flat_mask_nz][b_nz >= 1])),
        "sum_w_xpow_B0_nz": float(np.sum(w_nz[b_nz == 0] * x_pow_flat[flat_mask_nz][b_nz == 0])),
        "by_b": by_b,
        "w_vs_2d_signflip": signflip,
        "top_U_modes": top_U_modes,
        "top_x_modes": top_x_modes,
    }

    # Verify sign-flip identity to machine precision
    sf_err = abs(signflip["signed_sum_total_over_N"] - signflip["signed_sum_expected_over_N"]) / abs(
        signflip["signed_sum_expected_over_N"]
    )
    assert sf_err < 1e-11, f"Signflip identity err: {sf_err}"
    signflip["identity_rel_err"] = sf_err

    elapsed = time.perf_counter() - t0
    return {
        "label": spec["label"],
        "d": d,
        "N": N,
        "M": M_sum,
        "source_file": spec["relpath"],
        "elapsed_sec": round(elapsed, 4),
        "rate_M_pow_1_over_d": rate,
        "deficit_below_theta7": THETA7 - rate,
        "validation": {
            "all_coords_in_0_6": True,
            "unique_vertices": M_unique,
            "x_max": x_max,
            "y_fft_max_abs_err_vs_exact_int": y_fft_max_err,
            "is_valid_independent_set": is_valid_indep,
            "sum_y_equals_2d_M": (sum_y == (2 ** d) * M_sum),
        },
        "booleanity": {
            "Phi_d": phi_d,
            "Psi_d": psi_d,
            "E_edge": e_edge_diff,
            "E_edge_direct_check": e_edge_direct,
            "y_histogram": y_hist,
        },
        "hole_set": {
            "covered_count": covered_size,
            "covered_fraction_2dM_over_7d": cov_frac,
            "lovasz_covered_fraction_2theta_over_7_d": lovasz_cov_frac,
            "cov_ratio_vs_lovasz": cov_frac / lovasz_cov_frac,
            "U_size": U_size,
            "hole_density_U_over_7d": hole_density,
            "lovasz_hole_density_1_minus_2theta_over_7_d": lovasz_hole_density,
            "parity_lower_bound_7_pow_dm1": parity_lb,
            "U_over_parity_lb": U_size / parity_lb,
            "all_1d_fibers_odd_holes": all_fibers_odd,
            "min_1d_fiber_holes": min_fiber_holes,
            "fiber_hole_hist_total": dict(sorted(fiber_hist_total.items(), key=lambda kv: int(kv[0]))),
            "fiber_hole_hist_by_axis": fiber_hist_by_axis,
        },
        "spatial_autocorrelation_U": {
            "summary": spatial_summary,
            "by_region": by_region,
            "by_hamming_weight": by_wt,
            "by_lee_l1": by_lee_l1,
            "by_orbit_n1_n2_n3": orbit_rows,
            "per_axis_1d_shifts": axis_1d,
            "top_10_positive_shifts": top_pos_shifts,
            "top_10_negative_shifts": top_neg_shifts,
        },
        "fourier_autocorrelation_U": fourier_summary,
    }


def main() -> None:
    t_start = time.perf_counter()
    results = []
    print(f"Repository root: {REPO_ROOT}")
    print(f"theta(C_7) = {THETA7:.16f}, 2*theta(C_7)/7 = {C_COV:.16f}")
    print()

    for spec in CODES:
        res = analyze_code(spec)
        results.append(res)
        hs = res["hole_set"]
        bl = res["booleanity"]
        sa = res["spatial_autocorrelation_U"]
        fa = res["fourier_autocorrelation_U"]
        sf = fa["w_vs_2d_signflip"]
        print(
            f"[{res['label']}] d={res['d']} N={res['N']} M={res['M']} rate={res['rate_M_pow_1_over_d']:.6f} "
            f"valid={res['validation']['is_valid_independent_set']} fft_err={res['validation']['y_fft_max_abs_err_vs_exact_int']:.2e} "
            f"({res['elapsed_sec']:.3f}s)"
        )
        print(
            f"  Phi={bl['Phi_d']:.6f} Psi={bl['Psi_d']:.6f} E_edge={bl['E_edge']:.6f} y_hist={bl['y_histogram']}"
        )
        print(
            f"  |U|={hs['U_size']} |U|/7^d={hs['hole_density_U_over_7d']:.6f} "
            f"(Lovasz={hs['lovasz_hole_density_1_minus_2theta_over_7_d']:.6f}) "
            f"cov={hs['covered_fraction_2dM_over_7d']:.6f} "
            f"|U|/7^(d-1)={hs['U_over_parity_lb']:.4f} all_fibers_odd={hs['all_1d_fibers_odd_holes']} "
            f"min_fiber={hs['min_1d_fiber_holes']} fiber_hist={hs['fiber_hole_hist_total']}"
        )
        print(
            f"  spatial C_U(h!=0): min={sa['summary']['C_U_min']:.6f} @{sa['summary']['C_U_min_shift']} "
            f"max={sa['summary']['C_U_max']:.6f} @{sa['summary']['C_U_max_shift']} "
            f"std={sa['summary']['C_U_std']:.6f} edge_mean={sa['by_region']['C7d_edges_Linf1']['C_U_mean']:.6f} "
            f"R_U==0:{sa['summary']['R_U_zero_count_nz']} R_U==|U|:{sa['summary']['R_U_full_count_nz']}"
        )
        print(
            f"  Fourier: B0(x)={fa['B0_mass_share_of_x']*100:.3f}% B0(U)={fa['B0_mass_share_of_U']*100:.3f}% "
            f"B1(x)={fa['B1_mass_share_of_x']*100:.3f}% B1(U)={fa['B1_mass_share_of_U']*100:.3f}% "
            f"max|xhat|/M={fa['max_abs_xhat_over_M']:.4f} max|Uhat|/U={fa['max_abs_Uhat_over_U']:.4f}"
        )
        print(
            f"  rank_b1(x>=0.20)={fa['heavy_b1_x_ge_020_gf7_rank']}/{res['d']} (cnt={fa['heavy_b1_x_ge_020_count']}) "
            f"w>2^d: frac={sf['modes_w_gt_2d_frac']*100:.2f}% p_x={sf['p_x_share_w_gt_2d']*100:.2f}% "
            f"p_U={sf['p_U_share_w_gt_2d']*100:.2f}% (in B>=1: p_x={sf['p_x_share_w_gt_2d_in_B_ge1']*100:.4f}%)"
        )
        print(
            f"  E_add(I)/M^3={fa['E_add_I_over_M3']:.6e} ({fa['E_add_I_ratio_vs_M_over_N']:.2f}x M/N) "
            f"E_add(U)/U^3={fa['E_add_U_over_U3']:.6e} ({fa['E_add_U_ratio_vs_U_over_N']:.4f}x U/N) "
            f"eff_U(90%)={fa['energy_concentration_U']['90pct']}/{res['N']-1}"
        )
        print()

    # Cross-dimension scaling summary
    scaling = {
        "d_values": [r["d"] for r in results],
        "M_values": [r["M"] for r in results],
        "labels": [r["label"] for r in results],
        "hole_density": [r["hole_set"]["hole_density_U_over_7d"] for r in results],
        "lovasz_hole_density": [r["hole_set"]["lovasz_hole_density_1_minus_2theta_over_7_d"] for r in results],
        "U_over_parity_lb": [r["hole_set"]["U_over_parity_lb"] for r in results],
        "B0_share_x": [r["fourier_autocorrelation_U"]["B0_mass_share_of_x"] for r in results],
        "B0_share_U": [r["fourier_autocorrelation_U"]["B0_mass_share_of_U"] for r in results],
        "B1_share_x": [r["fourier_autocorrelation_U"]["B1_mass_share_of_x"] for r in results],
        "B1_share_U": [r["fourier_autocorrelation_U"]["B1_mass_share_of_U"] for r in results],
        "spatial_C_U_std": [r["spatial_autocorrelation_U"]["summary"]["C_U_std"] for r in results],
        "spatial_C_U_max": [r["spatial_autocorrelation_U"]["summary"]["C_U_max"] for r in results],
        "spatial_C_U_min": [r["spatial_autocorrelation_U"]["summary"]["C_U_min"] for r in results],
        "edge_mean_C_U": [r["spatial_autocorrelation_U"]["by_region"]["C7d_edges_Linf1"]["C_U_mean"] for r in results],
        "max_abs_xhat_over_M": [r["fourier_autocorrelation_U"]["max_abs_xhat_over_M"] for r in results],
        "max_abs_Uhat_over_U": [r["fourier_autocorrelation_U"]["max_abs_Uhat_over_U"] for r in results],
        "E_add_I_ratio_vs_M_over_N": [r["fourier_autocorrelation_U"]["E_add_I_ratio_vs_M_over_N"] for r in results],
        "E_add_U_ratio_vs_U_over_N": [r["fourier_autocorrelation_U"]["E_add_U_ratio_vs_U_over_N"] for r in results],
        "w_gt_2d_B_ge1_p_x_share": [
            r["fourier_autocorrelation_U"]["w_vs_2d_signflip"]["p_x_share_w_gt_2d_in_B_ge1"] for r in results
        ],
        "w_gt_2d_B_ge1_p_U_share": [
            r["fourier_autocorrelation_U"]["w_vs_2d_signflip"]["p_U_share_w_gt_2d_in_B_ge1"] for r in results
        ],
        "ipr_U_times_Nm1": [r["fourier_autocorrelation_U"]["ipr_U_times_Nm1"] for r in results],
        "ipr_x_times_Nm1": [r["fourier_autocorrelation_U"]["ipr_x_times_Nm1"] for r in results],
    }

    payload = {
        "agent": "p3_w17",
        "pod": "pod3_globald",
        "task": "Exact y = 1_{0,1}^d * x & hole autocorrelation (d=4..7)",
        "constants": {
            "theta_C7": THETA7,
            "two_theta_C7_over_7": C_COV,
            "w1_on_Z7": W1.tolist(),
        },
        "total_elapsed_sec": round(time.perf_counter() - t_start, 4),
        "codes": results,
        "scaling_summary": scaling,
    }

    with OUT_JSON.open("w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
    print(f"Wrote {OUT_JSON} in {payload['total_elapsed_sec']:.3f}s")


if __name__ == "__main__":
    main()
