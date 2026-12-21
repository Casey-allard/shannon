#!/usr/bin/env python3
"""Unified memory-safe (16 GB RAM aware) NumPy FFT & clique-cover verification harness.

Verifies:
  1. Exact integer separable clique-cover convolution y = 1_{0,1}^d * x on Z_7^d
     using a single (1/7)-size slab buffer (zero full-array copies; uint8 for 0-1
     indicators at d=1..7, so d=7 occupies only 804 KiB).
  2. Real-input Hermitian-symmetric NumPy FFT (rfftn) with exact multiplicity
     accounting, Parseval identities for both x and y, separable convolution
     theorem verification, and exact frequency-shell (a, c, b) decomposition
     without materializing extra 7^d kernel arrays.
  3. Brute-force verification against explicit cyclic summation and explicit DFT
     matrix evaluation at d=1, 2, 3 (all 7^d vertices and all 7^d frequencies),
     plus direct pairwise C_7^{box d} conflict verification.
  4. Full execution on all five staged record codes at d=4..7:
       - d=4 (M=108):  witness_REPAIRED_d4_108_from107_108v.json
       - d=5 (M=367):  witness_W55555_M367v.json
       - d=6 (M=1109): witness_wa_d6_func_1109.txt
       - d=7 (M=3670): witness_wa_c2_d7_func_from3670.txt
       - d=7 (M=3686): witness_wa_c2_d7_from3686.txt
  5. Deliberate single-vertex conflict canary (confirms harness detects max(y)>=2
     and nonzero conflict counts) and a generalized Z_5^d sanity check (C_5^1, C_5^2).

Memory & environment:
  - Enforces a configurable RAM ceiling (default 12 GiB inside 16 GiB RAM).
  - Pure NumPy (+ stdlib only), runs under `CUDA_VISIBLE_DEVICES="" python3 -B -W error`.
"""
from __future__ import annotations

import argparse
import json
import math
import platform
import resource
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

# ---------------------------------------------------------------------------
# Constants & staged record paths (read-only inputs)
# ---------------------------------------------------------------------------

REPO_ROOT = Path(__file__).resolve().parents[7]
DEFAULT_RAM_BUDGET_BYTES = 12 * 1024**3  # 12 GiB safe budget inside 16 GiB RAM
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
SQRT5 = math.sqrt(5.0)

STAGED_RECORDS: list[dict[str, Any]] = [
    {
        "label": "d4_M108",
        "d": 4,
        "expected_M": 108,
        "rel_path": "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json",
        "format": "json",
    },
    {
        "label": "d5_M367",
        "d": 5,
        "expected_M": 367,
        "rel_path": "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json",
        "format": "json",
    },
    {
        "label": "d6_M1109",
        "d": 6,
        "expected_M": 1109,
        "rel_path": "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt",
        "format": "txt",
    },
    {
        "label": "d7_M3670",
        "d": 7,
        "expected_M": 3670,
        "rel_path": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt",
        "format": "txt",
    },
    {
        "label": "d7_M3686",
        "d": 7,
        "expected_M": 3686,
        "rel_path": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt",
        "format": "txt",
    },
]

# Reference values from MASTER_OBSTRUCTION_MAP_2026-12-20.md §6 E2 for cross-check
REF_E2: dict[str, dict[str, float | int]] = {
    "d4_M108": {
        "b1_share_pct": 63.4240,
        "b1to3_share_pct": 92.78,
        "max_ratio": 0.684613,
        "heavy_b1_count": 34,
        "heavy_b1_rank": 4,
    },
    "d5_M367": {
        "b1_share_pct": 53.5650,
        "b1to3_share_pct": 91.61,
        "max_ratio": 0.674063,
        "heavy_b1_count": 52,
        "heavy_b1_rank": 5,
    },
    "d6_M1109": {
        "b1_share_pct": 35.3363,
        "b1to3_share_pct": 90.25,
        "max_ratio": 0.679184,
        "heavy_b1_count": 70,
        "heavy_b1_rank": 6,
    },
    "d7_M3670": {
        "b1_share_pct": 20.0494,
        "b1to3_share_pct": 89.73,
        "max_ratio": 0.740581,
        "heavy_b1_count": 72,
        "heavy_b1_rank": 7,
    },
    "d7_M3686": {
        "b1_share_pct": 24.1865,
        "b1to3_share_pct": 89.37,
        "max_ratio": 0.692482,
        "heavy_b1_count": 70,
        "heavy_b1_rank": 7,
    },
}


# ---------------------------------------------------------------------------
# Memory accounting helpers
# ---------------------------------------------------------------------------

def peak_rss_bytes() -> int:
    """Return process peak RSS in bytes (macOS reports bytes; Linux reports KiB)."""
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform == "darwin":
        return int(rss)
    return int(rss) * 1024


def estimate_footprint(n: int, d: int, indicator_dtype: np.dtype = np.dtype(np.uint8)) -> dict[str, int]:
    """Estimate exact peak array memory for the harness on Z_n^d."""
    total_sites = n**d
    last_rfft_len = n // 2 + 1
    rfft_sites = (n ** (d - 1)) * last_rfft_len

    x_bytes = total_sites * indicator_dtype.itemsize
    y_bytes = total_sites * indicator_dtype.itemsize
    slab_bytes = (n ** (d - 1)) * indicator_dtype.itemsize
    float_input_bytes = total_sites * 8  # float64 view for rfftn
    rfft_bytes = rfft_sites * 16  # complex128 half-spectrum
    full_fft_bytes = total_sites * 16  # for comparison only (not allocated in rfftn path)

    # Peak during analysis: x + y + float64(x) + rfftn(x) + one working slab/tmp rfft
    estimated_peak = x_bytes + y_bytes + float_input_bytes + 2 * rfft_bytes + slab_bytes
    return {
        "n": n,
        "d": d,
        "total_sites": total_sites,
        "rfft_sites": rfft_sites,
        "x_bytes": x_bytes,
        "y_bytes": y_bytes,
        "slab_bytes": slab_bytes,
        "float64_bytes": float_input_bytes,
        "rfft_complex128_bytes": rfft_bytes,
        "full_fft_complex128_bytes": full_fft_bytes,
        "estimated_peak_bytes": estimated_peak,
    }


def check_ram_budget(n: int, d: int, budget_bytes: int = DEFAULT_RAM_BUDGET_BYTES) -> dict[str, int]:
    """Raise MemoryError if Z_n^d exceeds the configured RAM ceiling."""
    est = estimate_footprint(n, d)
    if est["estimated_peak_bytes"] > budget_bytes:
        raise MemoryError(
            f"Estimated peak memory {est['estimated_peak_bytes']} B exceeds budget {budget_bytes} B "
            f"for Z_{n}^{d}"
        )
    return est


# ---------------------------------------------------------------------------
# Witness loading & exact pairwise conflict checker
# ---------------------------------------------------------------------------

def load_vertices(path: Path, fmt: str, expected_d: int) -> np.ndarray:
    """Load integer vertex coordinates in Z_7^d as an (M, d) uint8 array."""
    if fmt == "json":
        obj = json.loads(path.read_text(encoding="utf-8"))
        verts = np.asarray(obj["vertices"], dtype=np.int64)
    elif fmt == "txt":
        rows = []
        for line in path.read_text(encoding="utf-8").splitlines():
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            rows.append([int(tok) for tok in s.split()])
        verts = np.asarray(rows, dtype=np.int64)
    else:
        raise ValueError(f"Unsupported format: {fmt}")
    if verts.ndim != 2 or verts.shape[1] != expected_d:
        raise ValueError(f"Expected shape (M, {expected_d}), got {verts.shape}")
    if np.any(verts < 0) or np.any(verts >= 7):
        raise ValueError("Coordinates out of range [0, 6]")
    return verts.astype(np.uint8)


def vertices_to_indicator(verts: np.ndarray, n: int, d: int, dtype: type = np.uint8) -> tuple[np.ndarray, int]:
    """Build indicator tensor x on Z_n^d and count duplicate vertices."""
    x = np.zeros((n,) * d, dtype=dtype)
    idx = tuple(verts[:, j] for j in range(d))
    dup_count = 0
    # Use np.add.at so duplicate vertices are honestly counted rather than silently overwritten
    np.add.at(x, idx, 1)
    dup_count = int(np.sum(np.maximum(x.astype(np.int64) - 1, 0)))
    return x, dup_count


def count_pairwise_conflicts(verts: np.ndarray, n: int = 7) -> int:
    """Exact pairwise conflict count in C_n^{box d} (includes duplicates as conflicts)."""
    m = int(verts.shape[0])
    v = verts.astype(np.int16)
    conflicts = 0
    # Chunked upper-triangular scan to stay tiny in RAM
    chunk = 512
    for i0 in range(0, m, chunk):
        i1 = min(i0 + chunk, m)
        vi = v[i0:i1]  # (bi, d)
        # Same chunk (strict upper triangle)
        diff = np.abs(vi[:, None, :] - vi[None, :, :])
        cyc = np.minimum(diff, n - diff)
        adj = np.all(cyc <= 1, axis=2)
        conflicts += int(np.sum(np.triu(adj, k=1)))
        # Later chunks
        if i1 < m:
            vj = v[i1:]
            diff2 = np.abs(vi[:, None, :] - vj[None, :, :])
            cyc2 = np.minimum(diff2, n - diff2)
            conflicts += int(np.sum(np.all(cyc2 <= 1, axis=2)))
    return conflicts


# ---------------------------------------------------------------------------
# Memory-safe separable clique-cover convolution: y = 1_{0,1}^d * x
# ---------------------------------------------------------------------------

def clique_cover_conv_inplace(arr: np.ndarray) -> np.ndarray:
    """Compute circular convolution y = 1_{0,1}^d * x IN-PLACE with 1/n slab buffer.

    At each axis ax, updates:
        arr[..., i, ...] <- arr[..., i, ...] + arr[..., (i - 1) mod n, ...]
    using only a single (d-1)-dimensional boundary slab copy (no full-array roll copy).
    """
    d = arr.ndim
    for ax in range(d):
        n = arr.shape[ax]
        # Copy only the last slab along axis ax (size = total_sites / n)
        last_idx = [slice(None)] * d
        last_idx[ax] = n - 1
        last_slab = arr[tuple(last_idx)].copy()
        # Sweep backward i = n-1 down to 1 so arr[..., i-1, ...] is unmodified when read
        for i in range(n - 1, 0, -1):
            dst = [slice(None)] * d
            src = [slice(None)] * d
            dst[ax] = i
            src[ax] = i - 1
            arr[tuple(dst)] += arr[tuple(src)]
        # Wrap-around i = 0 receives original last_slab
        dst0 = [slice(None)] * d
        dst0[ax] = 0
        arr[tuple(dst0)] += last_slab
    return arr


def clique_cover_conv_exact(x: np.ndarray) -> np.ndarray:
    """Exact integer y = 1_{0,1}^d * x choosing minimal safe integer dtype."""
    d = x.ndim
    if np.issubdtype(x.dtype, np.unsignedinteger):
        max_possible = int(x.max()) * (2**d) if x.size else 0
        if max_possible <= 255:
            y = x.astype(np.uint8, copy=True)
        elif max_possible <= 65535:
            y = x.astype(np.uint16, copy=True)
        else:
            y = x.astype(np.int64, copy=True)
    elif np.issubdtype(x.dtype, np.integer):
        y = x.astype(np.int64, copy=True)
    else:
        y = np.array(x, dtype=np.float64, copy=True)
    return clique_cover_conv_inplace(y)


# ---------------------------------------------------------------------------
# Brute-force reference implementations (for d=1, 2, 3 verification)
# ---------------------------------------------------------------------------

def brute_force_clique_conv(x: np.ndarray) -> np.ndarray:
    """Direct definition y(v) = sum_{u in {0,1}^d} x((v - u) mod n) over all n^d sites."""
    n = x.shape[0]
    d = x.ndim
    out_dtype = np.int64 if np.issubdtype(x.dtype, np.integer) else np.float64
    y = np.zeros_like(x, dtype=out_dtype)
    for flat_v in range(n**d):
        # Decode base-n coordinates
        v = []
        tmp = flat_v
        for _ in range(d):
            v.append(tmp % n)
            tmp //= n
        v.reverse()
        acc = 0
        for mask in range(1 << d):
            src = tuple((v[j] - ((mask >> j) & 1)) % n for j in range(d))
            acc += x[src]
        y[tuple(v)] = acc
    return y


def brute_force_dft(x: np.ndarray) -> np.ndarray:
    """Exact definition Xhat(chi) = sum_v x(v) exp(-2*pi*i*(chi.v)/n) for all chi."""
    n = x.shape[0]
    d = x.ndim
    # Build (n^d, d) coordinate matrix
    grid = np.indices((n,) * d, dtype=np.int64).reshape(d, -1).T  # (N, d)
    xf = x.reshape(-1).astype(np.float64)
    # Only nonzero entries contribute to the sum (exact and fast)
    nz = np.flatnonzero(xf != 0.0)
    grid_nz = grid[nz]
    x_nz = xf[nz]
    # Compute all N frequencies in chunks to avoid giant N x N matrix allocation
    N = n**d
    out = np.empty(N, dtype=np.complex128)
    twopi_over_n = -2.0 * math.pi / n
    chunk = 64
    for c0 in range(0, N, chunk):
        c1 = min(c0 + chunk, N)
        dots = (grid[c0:c1] @ grid_nz.T) % n  # exact integer dot product mod n
        phases = np.exp(1j * twopi_over_n * dots)
        out[c0:c1] = phases @ x_nz
    return out.reshape((n,) * d)


def fft_clique_conv_float(x: np.ndarray) -> np.ndarray:
    """Float64 convolution y = irfftn(rfftn(x) * rfftn(1_{0,1}^d), s=x.shape)."""
    n = x.shape[0]
    d = x.ndim
    k_1d = np.zeros(n, dtype=np.float64)
    k_1d[0] = 1.0
    k_1d[1] = 1.0
    # Separable 1D FFT factors (no n^d kernel array materialized)
    fk_full = np.fft.fft(k_1d)
    fk_last = np.fft.rfft(k_1d)
    fx = np.fft.rfftn(x.astype(np.float64))
    for ax in range(d):
        fac = fk_last if ax == d - 1 else fk_full
        shp = [1] * d
        shp[ax] = len(fac)
        fx *= fac.reshape(shp)
    return np.fft.irfftn(fx, s=x.shape, axes=tuple(range(d)))


# ---------------------------------------------------------------------------
# GF(7) rank helper (for heavy b=1 modes cross-check)
# ---------------------------------------------------------------------------

def rank_mod_p(mat: np.ndarray, p: int = 7) -> int:
    """Exact rank of an integer matrix over F_p via Gaussian elimination."""
    if mat.size == 0:
        return 0
    a = (mat.astype(np.int64) % p).copy()
    nrows, ncols = a.shape
    r = 0
    for c in range(ncols):
        pivot = None
        for i in range(r, nrows):
            if a[i, c] != 0:
                pivot = i
                break
        if pivot is None:
            continue
        if pivot != r:
            a[[r, pivot]] = a[[pivot, r]]
        inv = pow(int(a[r, c]), -1, p)
        a[r, c:] = (a[r, c:] * inv) % p
        for i in range(r + 1, nrows):
            if a[i, c] != 0:
                factor = int(a[i, c])
                a[i, c:] = (a[i, c:] - factor * a[r, c:]) % p
        r += 1
        if r == nrows:
            break
    return r


# ---------------------------------------------------------------------------
# Core FFT + Parseval + shell analyzer (memory-safe, rfftn-based)
# ---------------------------------------------------------------------------

def analyze_znd_set(
    x: np.ndarray,
    n: int,
    label: str,
    ram_budget_bytes: int = DEFAULT_RAM_BUDGET_BYTES,
    compute_heavy_b1_rank: bool = True,
    heavy_threshold: float = 0.25,
) -> dict[str, Any]:
    """Run exact clique-cover conv + rfftn Parseval + Fourier shell analysis on Z_n^d."""
    d = x.ndim
    assert x.shape == (n,) * d
    est = check_ram_budget(n, d, ram_budget_bytes)
    t0 = time.perf_counter()

    # 1. Exact primal sums
    x_i64_sum = int(np.sum(x, dtype=np.int64))
    x_i64_sq_sum = int(np.sum(x.astype(np.int64) ** 2, dtype=np.int64))
    is_binary = bool(np.all((x == 0) | (x == 1)))
    total_sites = n**d

    # 2. Exact integer separable clique-cover convolution (in-place slab buffer)
    t_conv0 = time.perf_counter()
    y = clique_cover_conv_exact(x)
    t_conv = time.perf_counter() - t_conv0

    y_sum = int(np.sum(y, dtype=np.int64))
    y_sq_sum = int(np.sum(y.astype(np.int64) ** 2, dtype=np.int64))
    y_max = int(y.max())
    y_min = int(y.min())
    y_gt1_count = int(np.sum(y > 1))
    y_eq1_count = int(np.sum(y == 1))
    y_sum_expected = (2**d) * x_i64_sum
    assert y_sum == y_sum_expected, f"y sum mismatch: {y_sum} != {y_sum_expected}"
    is_valid_indep = bool(is_binary and y_max <= 1)

    # 3. rfftn of x (Hermitian-symmetric half-spectrum)
    t_fft0 = time.perf_counter()
    fx = np.fft.rfftn(x.astype(np.float64))
    # Separable kernel factor along each axis: 1 + exp(-2*pi*i*k/n)
    k_full = np.arange(n, dtype=np.float64)
    k_last = np.arange(n // 2 + 1, dtype=np.float64)
    fk_full = 1.0 + np.exp(-2j * math.pi * k_full / n)
    fk_last = 1.0 + np.exp(-2j * math.pi * k_last / n)
    w_full = np.abs(fk_full) ** 2  # = 4 cos^2(pi k / n)
    w_last = np.abs(fk_last) ** 2

    # Hermitian multiplicity along last axis (n odd => k=0 has mult 1, k=1..(n-1)/2 has mult 2)
    mult_last = np.full(n // 2 + 1, 2.0, dtype=np.float64)
    mult_last[0] = 1.0
    if n % 2 == 0:
        mult_last[-1] = 1.0

    # Accumulate power spectrum |fx|^2 * mult_last slice-by-slice along axis 0
    # to avoid allocating extra full-size arrays.
    k_last_len = n // 2 + 1
    parseval_x_lhs = 0.0
    parseval_y_lhs = 0.0
    conv_theorem_max_abs_err = 0.0

    # Also compute rfftn(y) in-place check for convolution theorem
    fy = np.fft.rfftn(y.astype(np.float64))

    # Build 1D weight factor arrays for axes 1..d-1
    if n == 7:
        shell_energies = np.zeros(d + 1, dtype=np.float64)
        b_full_1d = np.array([0, 0, 0, 1, 1, 0, 0], dtype=np.uint8)
        b_last_1d = b_full_1d[:k_last_len]
        # Precompute tail (axes 1..d-1) arrays for slice-wise processing
        tail_shape = (n,) * (d - 2) + (k_last_len,) if d >= 2 else (k_last_len,)
        if d >= 2:
            w_tail = np.ones(tail_shape, dtype=np.float64)
            fk_tail = np.ones(tail_shape, dtype=np.complex128)
            b_tail = np.zeros(tail_shape, dtype=np.uint8)
            for t_ax in range(d - 1):
                orig_ax = t_ax + 1
                is_last = orig_ax == d - 1
                wf = w_last if is_last else w_full
                fkf = fk_last if is_last else fk_full
                bf = b_last_1d if is_last else b_full_1d
                shp = [1] * (d - 1)
                shp[t_ax] = len(wf)
                w_tail *= wf.reshape(shp)
                fk_tail *= fkf.reshape(shp)
                b_tail += bf.reshape(shp)
            w_tail *= mult_last
        else:
            w_tail = None
            fk_tail = None
            b_tail = None
    else:
        shell_energies = None
        if d >= 2:
            tail_shape = (n,) * (d - 2) + (k_last_len,)
            w_tail = np.ones(tail_shape, dtype=np.float64)
            fk_tail = np.ones(tail_shape, dtype=np.complex128)
            for t_ax in range(d - 1):
                orig_ax = t_ax + 1
                is_last = orig_ax == d - 1
                wf = w_last if is_last else w_full
                fkf = fk_last if is_last else fk_full
                shp = [1] * (d - 1)
                shp[t_ax] = len(wf)
                w_tail *= wf.reshape(shp)
                fk_tail *= fkf.reshape(shp)
            w_tail *= mult_last
        else:
            w_tail = None
            fk_tail = None

    dc_val = float(np.real(fx.reshape(-1)[0]))
    dc_err = abs(dc_val - float(x_i64_sum))
    dc_power = abs(fx.reshape(-1)[0]) ** 2

    max_non_dc_mag = 0.0
    max_non_dc_freq: list[int] | None = None
    heavy_b1_vecs: list[list[int]] = []

    # Process slice-by-slice along axis 0 (each slice is 1/n of the rfftn buffer!)
    if d == 1:
        p = (fx.real * fx.real + fx.imag * fx.imag) * mult_last
        parseval_x_lhs = float(np.sum(p))
        parseval_y_lhs = float(np.sum(p * w_last))
        pred_fy = fx * fk_last
        conv_theorem_max_abs_err = float(np.max(np.abs(fy - pred_fy)))
        mags = np.abs(fx)
        if len(mags) > 1:
            j_max = 1 + int(np.argmax(mags[1:]))
            max_non_dc_mag = float(mags[j_max])
            max_non_dc_freq = [j_max]
        if n == 7:
            for b_val in (0, 1):
                shell_energies[b_val] = float(np.sum(p[b_last_1d == b_val]))
            if compute_heavy_b1_rank and x_i64_sum > 0:
                thr = heavy_threshold * x_i64_sum
                for k0 in range(1, k_last_len):
                    if b_last_1d[k0] == 1 and mags[k0] > thr:
                        heavy_b1_vecs.append([k0])
                        heavy_b1_vecs.append([(n - k0) % n])
    else:
        for k0 in range(n):
            sl_fx = fx[k0]
            sl_fy = fy[k0]
            # Power with Hermitian multiplicity on last axis
            p_sl = sl_fx.real * sl_fx.real + sl_fx.imag * sl_fx.imag
            p_sl_m = p_sl * mult_last
            parseval_x_lhs += float(np.sum(p_sl_m))
            parseval_y_lhs += float(np.sum(p_sl * (w_full[k0] * w_tail)))
            # Convolution theorem residual on this slice
            err = float(np.max(np.abs(sl_fy - sl_fx * (fk_full[k0] * fk_tail))))
            if err > conv_theorem_max_abs_err:
                conv_theorem_max_abs_err = err
            # Non-DC maximum magnitude
            if k0 == 0:
                # Zero out DC temporarily using a copy of scalar [0,...,0]
                dc_save = p_sl.flat[0]
                p_sl.flat[0] = -1.0
                flat_arg = int(np.argmax(p_sl))
                sl_max_p = float(p_sl.flat[flat_arg])
                p_sl.flat[0] = dc_save
            else:
                flat_arg = int(np.argmax(p_sl))
                sl_max_p = float(p_sl.flat[flat_arg])
            if sl_max_p >= 0.0:
                sl_max_mag = math.sqrt(sl_max_p)
                if sl_max_mag > max_non_dc_mag:
                    max_non_dc_mag = sl_max_mag
                    max_non_dc_freq = [k0] + [int(c) for c in np.unravel_index(flat_arg, p_sl.shape)]
            # Shell energies (b = count of coords in {3,4}) for n=7
            if n == 7:
                b0 = int(b_full_1d[k0])
                # b_tail takes values in 0..d-1
                for bt in range(d):
                    mask = b_tail == bt
                    if np.any(mask):
                        shell_energies[b0 + bt] += float(np.sum(p_sl_m[mask]))
                # Heavy b=1 modes (|Xhat(chi)| > heavy_threshold * M), expanding Hermitian conjugates
                if compute_heavy_b1_rank and x_i64_sum > 0 and b0 <= 1:
                    bt_need = 1 - b0
                    thr_sq = (heavy_threshold * x_i64_sum) ** 2
                    mask_h = (b_tail == bt_need) & (p_sl > thr_sq)
                    if np.any(mask_h):
                        coords = np.argwhere(mask_h)
                        for row in coords:
                            vec = [k0] + [int(c) for c in row]
                            heavy_b1_vecs.append(vec)
                            if vec[-1] != 0:
                                heavy_b1_vecs.append([(-c) % n for c in vec])

    t_fft = time.perf_counter() - t_fft0

    # Release large complex buffers promptly
    del fx, fy

    # Exact Parseval RHS values
    parseval_x_rhs = float(total_sites) * float(x_i64_sq_sum)
    parseval_y_rhs = float(total_sites) * float(y_sq_sum)
    parseval_x_abs_err = abs(parseval_x_lhs - parseval_x_rhs)
    parseval_x_rel_err = parseval_x_abs_err / max(1.0, parseval_x_rhs)
    parseval_y_abs_err = abs(parseval_y_lhs - parseval_y_rhs)
    parseval_y_rel_err = parseval_y_abs_err / max(1.0, parseval_y_rhs)

    # Exact non-DC Parseval check
    non_dc_power = parseval_x_lhs - dc_power
    non_dc_expected = parseval_x_rhs - float(x_i64_sum) ** 2

    # Reference scaling ratio rho^d / M (note: binary indicator scaled to sum=rho^d
    # exceeds y<=1 whenever M < rho^d; equals sum(y^2)/(2*rho)^d for an exact indep set).
    rho_ref = VARTHETA_C7 if n == 7 else (SQRT5 if n == 5 else None)
    scaled_y_l2_ratio = None
    if rho_ref is not None and x_i64_sum > 0:
        scale = (rho_ref**d) / float(x_i64_sum)
        scaled_y_l2_ratio = (scale**2) * float(y_sq_sum) / ((2.0 * rho_ref) ** d)

    out: dict[str, Any] = {
        "label": label,
        "n": n,
        "d": d,
        "total_sites": total_sites,
        "M_sum_x": x_i64_sum,
        "sum_x_sq": x_i64_sq_sum,
        "is_binary": is_binary,
        "y_sum": y_sum,
        "y_sum_expected_2d_M": y_sum_expected,
        "y_sq_sum": y_sq_sum,
        "y_min": y_min,
        "y_max": y_max,
        "y_eq1_count": y_eq1_count,
        "y_gt1_count": y_gt1_count,
        "clique_cover_valid_indep_set": is_valid_indep,
        "dc_err": dc_err,
        "parseval_x_lhs": parseval_x_lhs,
        "parseval_x_rhs": parseval_x_rhs,
        "parseval_x_abs_err": parseval_x_abs_err,
        "parseval_x_rel_err": parseval_x_rel_err,
        "parseval_y_lhs": parseval_y_lhs,
        "parseval_y_rhs": parseval_y_rhs,
        "parseval_y_abs_err": parseval_y_abs_err,
        "parseval_y_rel_err": parseval_y_rel_err,
        "conv_theorem_max_abs_err": conv_theorem_max_abs_err,
        "non_dc_power": non_dc_power,
        "non_dc_expected": non_dc_expected,
        "max_non_dc_mag": max_non_dc_mag,
        "max_non_dc_ratio": max_non_dc_mag / float(x_i64_sum) if x_i64_sum > 0 else 0.0,
        "max_non_dc_freq_rfft": max_non_dc_freq,
        "rate_M_pow_1_over_d": (float(x_i64_sum) ** (1.0 / d)) if x_i64_sum > 0 else 0.0,
        "footprint_bytes": est,
        "timing_seconds": {
            "clique_cover_conv": round(t_conv, 6),
            "rfftn_and_parseval": round(t_fft, 6),
            "total": round(time.perf_counter() - t0, 6),
        },
    }
    if rho_ref is not None:
        out["rho_ref"] = rho_ref
        out["scaled_y_l2_over_2rho_d"] = scaled_y_l2_ratio
        out["indep_set_y_sq_over_2d_M"] = float(y_sq_sum) / float((2**d) * x_i64_sum) if x_i64_sum > 0 else 0.0
    if n == 7 and shell_energies is not None:
        shell_sum = float(np.sum(shell_energies))
        shell_sum_rel_err = abs(shell_sum - parseval_x_rhs) / max(1.0, parseval_x_rhs)
        non_dc_b0 = float(shell_energies[0] - dc_power)
        non_dc_total = non_dc_expected if non_dc_expected > 0 else 1.0
        b1_energy = float(shell_energies[1]) if d >= 1 else 0.0
        b1to3_energy = float(np.sum(shell_energies[1 : min(4, d + 1)]))
        out["shells_b"] = {
            "energies": [float(v) for v in shell_energies],
            "sum_rel_err": shell_sum_rel_err,
            "non_dc_b0_share_pct": 100.0 * non_dc_b0 / non_dc_total,
            "non_dc_b1_share_pct": 100.0 * b1_energy / non_dc_total,
            "non_dc_b1_to_3_share_pct": 100.0 * b1to3_energy / non_dc_total,
            "b0_total_energy_minus_dc": non_dc_b0,
        }
        if compute_heavy_b1_rank:
            # Deduplicate conjugates safely
            uniq = sorted({tuple(v) for v in heavy_b1_vecs})
            mat = np.asarray(uniq, dtype=np.int64) if uniq else np.zeros((0, d), dtype=np.int64)
            out["heavy_b1_modes"] = {
                "threshold_over_M": heavy_threshold,
                "count": int(len(uniq)),
                "rank_mod_7": rank_mod_p(mat, 7),
            }
    return out


# ---------------------------------------------------------------------------
# Verification suite: brute force at d=1,2,3
# ---------------------------------------------------------------------------

def verify_brute_force_d123(seed: int = 20261220) -> dict[str, Any]:
    """Verify separable clique-cover conv & rfftn DFT against brute force at d=1,2,3."""
    rng = np.random.default_rng(seed)
    n = 7
    results: list[dict[str, Any]] = []
    all_passed = True

    # Known maximum independent sets in C_7^1 (M=3), C_7^2 (M=10), C_7^3 (M=33)
    # Use greedy/exact known constructions for d=1,2,3
    canon_sets: dict[int, np.ndarray] = {
        1: np.array([[0], [2], [4]], dtype=np.uint8),
        # Verified 0-conflict maximum independent set in C_7^{box 2} (alpha = 10)
        2: np.array(
            [[0, 0], [0, 2], [1, 4], [2, 0], [2, 2], [3, 4], [4, 1], [4, 6], [5, 3], [6, 5]],
            dtype=np.uint8,
        ),
    }

    for d in (1, 2, 3):
        # 1. Random signed integer signal (tests general integer arithmetic & wrap-around)
        x_int = rng.integers(-5, 6, size=(n,) * d, dtype=np.int64)
        y_fast = clique_cover_conv_exact(x_int)
        y_brute = brute_force_clique_conv(x_int)
        y_fft = fft_clique_conv_float(x_int)
        int_exact_ok = bool(np.array_equal(y_fast, y_brute))
        fft_conv_max_err = float(np.max(np.abs(y_fft - y_brute)))

        # 2. Random 0-1 indicator (with conflicts) verifying exact DFT + conflict detection
        p = 0.25 if d == 1 else (0.12 if d == 2 else 0.05)
        x_bin = (rng.random((n,) * d) < p).astype(np.uint8)
        y_bin_fast = clique_cover_conv_exact(x_bin)
        y_bin_brute = brute_force_clique_conv(x_bin)
        bin_exact_ok = bool(np.array_equal(y_bin_fast, y_bin_brute))
        verts_bin = np.argwhere(x_bin == 1).astype(np.uint8)
        pw_conflicts = count_pairwise_conflicts(verts_bin, n=n)
        clique_agrees_with_pw = (int(y_bin_fast.max()) <= 1) == (pw_conflicts == 0)

        # 3. Full brute-force DFT comparison (every single frequency chi in Z_7^d)
        dft_brute = brute_force_dft(x_int)
        # Reconstruct full DFT from rfftn output to compare entry-by-entry
        rfft_x = np.fft.rfftn(x_int.astype(np.float64))
        full_from_rfft = np.empty((n,) * d, dtype=np.complex128)
        half = n // 2 + 1
        full_from_rfft[..., :half] = rfft_x
        # Fill conjugate tail k_last in {half .. n-1}: Xhat(k) = conj(Xhat(-k mod n))
        for k_last in range(half, n):
            neg_last = n - k_last
            sl = np.conj(rfft_x[..., neg_last])
            # Negate axes 0..d-2 mod n
            for ax in range(d - 1):
                idx = (np.arange(n) * (-1)) % n
                sl = np.take(sl, idx, axis=ax)
            full_from_rfft[..., k_last] = sl
        dft_max_abs_err = float(np.max(np.abs(full_from_rfft - dft_brute)))
        dft_rel_err = dft_max_abs_err / max(1.0, float(np.max(np.abs(dft_brute))))

        # 4. Run full analyzer on random binary indicator
        an_bin = analyze_znd_set(x_bin, n=n, label=f"rand_bin_d{d}")

        # 5. Also verify a conflict-free independent set at d=1,2 (and a random greedy one at d=3)
        if d in canon_sets:
            verts_ind = canon_sets[d]
            x_ind, dups = vertices_to_indicator(verts_ind, n=n, d=d)
            pw_ind = count_pairwise_conflicts(verts_ind, n=n)
            an_ind = analyze_znd_set(x_ind, n=n, label=f"canon_indep_d{d}")
            ind_ok = (dups == 0) and (pw_ind == 0) and an_ind["clique_cover_valid_indep_set"]
            ind_summary = {
                "M": int(verts_ind.shape[0]),
                "pw_conflicts": pw_ind,
                "clique_valid": an_ind["clique_cover_valid_indep_set"],
                "parseval_x_rel_err": an_ind["parseval_x_rel_err"],
                "parseval_y_rel_err": an_ind["parseval_y_rel_err"],
                "scaled_y_l2_over_2rho_d": an_ind["scaled_y_l2_over_2rho_d"],
            }
        else:
            # Verify an explicit C_7^3 independent set (product of d=1 and d=2, size 3*10=30, zero-conflict)
            verts_1 = canon_sets[1]
            verts_2 = canon_sets[2]
            rows = []
            for a in verts_1:
                for b in verts_2:
                    rows.append([int(a[0]), int(b[0]), int(b[1])])
            verts_ind = np.array(rows, dtype=np.uint8)
            x_ind, dups = vertices_to_indicator(verts_ind, n=n, d=d)
            pw_ind = count_pairwise_conflicts(verts_ind, n=n)
            an_ind = analyze_znd_set(x_ind, n=n, label=f"prod_indep_d{d}_M{len(verts_ind)}")
            ind_ok = (dups == 0) and (pw_ind == 0) and an_ind["clique_cover_valid_indep_set"]
            ind_summary = {
                "M": int(verts_ind.shape[0]),
                "pw_conflicts": pw_ind,
                "clique_valid": an_ind["clique_cover_valid_indep_set"],
                "parseval_x_rel_err": an_ind["parseval_x_rel_err"],
                "parseval_y_rel_err": an_ind["parseval_y_rel_err"],
                "scaled_y_l2_over_2rho_d": an_ind["scaled_y_l2_over_2rho_d"],
            }

        passed = (
            int_exact_ok
            and bin_exact_ok
            and clique_agrees_with_pw
            and fft_conv_max_err < 1e-10
            and dft_rel_err < 1e-12
            and an_bin["parseval_x_rel_err"] < 1e-12
            and an_bin["parseval_y_rel_err"] < 1e-12
            and an_bin["conv_theorem_max_abs_err"] < 1e-10
            and ind_ok
        )
        all_passed = all_passed and passed
        results.append(
            {
                "d": d,
                "total_sites": n**d,
                "passed": passed,
                "int_conv_exact_match_brute": int_exact_ok,
                "bin_conv_exact_match_brute": bin_exact_ok,
                "fft_conv_max_abs_err": fft_conv_max_err,
                "dft_max_abs_err_all_freqs": dft_max_abs_err,
                "dft_rel_err_all_freqs": dft_rel_err,
                "clique_agrees_with_pairwise_conflicts": clique_agrees_with_pw,
                "rand_bin_M": int(verts_bin.shape[0]),
                "rand_bin_pw_conflicts": pw_conflicts,
                "rand_bin_y_max": an_bin["y_max"],
                "rand_bin_parseval_x_rel_err": an_bin["parseval_x_rel_err"],
                "rand_bin_parseval_y_rel_err": an_bin["parseval_y_rel_err"],
                "rand_bin_conv_theorem_max_abs_err": an_bin["conv_theorem_max_abs_err"],
                "indep_set_check": ind_summary,
            }
        )
    return {"all_passed": all_passed, "seed": seed, "dims": results}


# ---------------------------------------------------------------------------
# Canary conflict test & C_5 sanity calibration
# ---------------------------------------------------------------------------

def run_conflict_canary(verts: np.ndarray, d: int, n: int = 7) -> dict[str, Any]:
    """Inject a single adjacent vertex (v0 + e_0 mod n) and confirm harness rejects it."""
    v0 = verts[0].copy()
    v_bad = v0.copy()
    v_bad[0] = (int(v_bad[0]) + 1) % n
    # Make sure v_bad wasn't already in verts
    x, dups = vertices_to_indicator(verts, n=n, d=d)
    already_present = bool(x[tuple(v_bad)] != 0)
    if already_present:
        return {"skipped": True, "reason": "neighbor already present"}
    x[tuple(v_bad)] = 1
    y = clique_cover_conv_exact(x)
    y_max = int(y.max())
    y_gt1 = int(np.sum(y > 1))
    detected = (y_max >= 2) and (y_gt1 >= 1)
    return {
        "injected_vertex": [int(c) for c in v_bad],
        "y_max": y_max,
        "y_gt1_count": y_gt1,
        "detected_conflict": detected,
    }


def run_c5_sanity() -> dict[str, Any]:
    """Quick generalized Z_5^d sanity check on C_5^1 (M=2) and C_5^2 (M=5)."""
    v1 = np.array([[0], [2]], dtype=np.uint8)
    v2 = np.array([[0, 0], [1, 2], [2, 4], [3, 1], [4, 3]], dtype=np.uint8)
    x1, _ = vertices_to_indicator(v1, n=5, d=1)
    x2, _ = vertices_to_indicator(v2, n=5, d=2)
    r1 = analyze_znd_set(x1, n=5, label="C5_d1_M2", compute_heavy_b1_rank=False)
    r2 = analyze_znd_set(x2, n=5, label="C5_d2_M5", compute_heavy_b1_rank=False)
    ok = (
        r1["clique_cover_valid_indep_set"]
        and r2["clique_cover_valid_indep_set"]
        and r1["parseval_x_rel_err"] < 1e-13
        and r2["parseval_x_rel_err"] < 1e-13
        and r1["parseval_y_rel_err"] < 1e-13
        and r2["parseval_y_rel_err"] < 1e-13
        and abs(r2["scaled_y_l2_over_2rho_d"] - 1.0) < 1e-13
    )
    return {"passed": ok, "C5_d1": r1, "C5_d2": r2}


# ---------------------------------------------------------------------------
# Main runner
# ---------------------------------------------------------------------------

def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json-out", type=Path, default=None, help="Optional output JSON path")
    parser.add_argument("--ram-budget-gib", type=float, default=12.0, help="RAM ceiling in GiB (default 12)")
    args = parser.parse_args()

    budget_bytes = int(args.ram_budget_gib * (1024**3))
    t_start = time.perf_counter()

    # 1. Pre-flight memory budget table for d=1..7 on Z_7^d
    memory_table = [estimate_footprint(7, d) for d in range(1, 8)]
    for row in memory_table:
        if row["estimated_peak_bytes"] > budget_bytes:
            raise MemoryError(f"d={row['d']} exceeds budget {budget_bytes} B")

    # 2. Brute-force verification at d=1, 2, 3
    bf_verify = verify_brute_force_d123()

    # 3. C_5 sanity calibration
    c5_sanity = run_c5_sanity()

    # 4. Run on all staged record codes d=4..7
    staged_results: list[dict[str, Any]] = []
    staged_all_ok = True
    for rec in STAGED_RECORDS:
        full_path = REPO_ROOT / rec["rel_path"]
        verts = load_vertices(full_path, rec["format"], rec["d"])
        x, dup_count = vertices_to_indicator(verts, n=7, d=rec["d"], dtype=np.uint8)
        pw_conflicts = count_pairwise_conflicts(verts, n=7)
        an = analyze_znd_set(x, n=7, label=rec["label"], ram_budget_bytes=budget_bytes)
        canary = run_conflict_canary(verts, d=rec["d"], n=7)

        # Informational cross-check against MASTER_OBSTRUCTION_MAP §6 E2
        ref = REF_E2[rec["label"]]
        e2_exact_match = (
            an["heavy_b1_modes"]["count"] == int(ref["heavy_b1_count"])
            and an["heavy_b1_modes"]["rank_mod_7"] == int(ref["heavy_b1_rank"])
            and abs(an["shells_b"]["non_dc_b1_share_pct"] - float(ref["b1_share_pct"])) < 1e-3
            and abs(an["shells_b"]["non_dc_b1_to_3_share_pct"] - float(ref["b1to3_share_pct"])) < 1e-2
            and abs(an["max_non_dc_ratio"] - float(ref["max_ratio"])) < 1e-5
        )
        e2_check = {
            "exact_match_same_witness": e2_exact_match,
            "b1_share_pct_diff": round(an["shells_b"]["non_dc_b1_share_pct"] - float(ref["b1_share_pct"]), 6),
            "b1to3_share_pct_diff": round(an["shells_b"]["non_dc_b1_to_3_share_pct"] - float(ref["b1to3_share_pct"]), 6),
            "max_ratio_diff": round(an["max_non_dc_ratio"] - float(ref["max_ratio"]), 6),
            "heavy_b1_count_match": an["heavy_b1_modes"]["count"] == int(ref["heavy_b1_count"]),
            "heavy_b1_rank_match": an["heavy_b1_modes"]["rank_mod_7"] == int(ref["heavy_b1_rank"]),
        }

        rec_ok = (
            int(verts.shape[0]) == rec["expected_M"]
            and dup_count == 0
            and pw_conflicts == 0
            and an["clique_cover_valid_indep_set"]
            and an["parseval_x_rel_err"] < 1e-12
            and an["parseval_y_rel_err"] < 1e-12
            and an["conv_theorem_max_abs_err"] < 1e-9
            and an["shells_b"]["sum_rel_err"] < 1e-12
            and canary["detected_conflict"]
        )
        staged_all_ok = staged_all_ok and rec_ok

        an["source_rel_path"] = rec["rel_path"]
        an["expected_M"] = rec["expected_M"]
        an["dup_count"] = dup_count
        an["pairwise_conflicts"] = pw_conflicts
        an["conflict_canary"] = canary
        an["ref_e2_crosscheck"] = e2_check
        an["record_passed"] = rec_ok
        staged_results.append(an)

    overall_passed = bool(bf_verify["all_passed"] and c5_sanity["passed"] and staged_all_ok)
    peak_rss = peak_rss_bytes()

    payload: dict[str, Any] = {
        "harness": "p6_w09_unified_fft_clique_cover_d1_to_7",
        "overall_passed": overall_passed,
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "platform": platform.platform(),
            "ram_budget_bytes": budget_bytes,
            "peak_rss_bytes": peak_rss,
            "peak_rss_mib": round(peak_rss / (1024**2), 3),
            "within_ram_budget": peak_rss <= budget_bytes,
            "total_runtime_seconds": round(time.perf_counter() - t_start, 6),
        },
        "memory_estimates_z7d": memory_table,
        "brute_force_verification_d123": bf_verify,
        "c5_sanity": c5_sanity,
        "staged_records_d4_to_d7": staged_results,
    }

    text = json.dumps(payload, indent=2)
    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0 if overall_passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
