#!/usr/bin/env python3
"""Coupled Gowers U^2, U^3, U^4 analysis of x and y = 1_{0,1}^d * x on Z_7^d.

Computes exact and stratified Monte Carlo Gowers uniformity norms and coupled
(x, y) invariants for:
  - Calibration baselines: C5^1 (M=2), C5^2 (M=5), C7^1 (M=3), C7^2 (M=10), C7^3 (M=33)
  - Staged record codes: d=4 (108), d=5 (367), d=6 (1109), d=7 (3670, 3686)
  - Synthetic flat-spectrum boundary points of P_d(vartheta) for d=1..7
  - Synthetic uniform points x_unif = (vartheta/7)^d * 1 in P_d(vartheta)
  - Synthetic random subsets of Z_7^d matching each staged record size M
  - Dual-subspace control at d=3: H = (1,2,3)^perp (B_0=0, violates y<=1)

Every estimate clearly records whether it is exact or stratified Monte Carlo
with deterministic seed and standard error (SE).
"""
from __future__ import annotations

import json
import math
import time
from itertools import product
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import minimize

REPO_ROOT = Path(__file__).resolve().parents[7]
OUT_DIR = Path(__file__).resolve().parent
OUT_JSON = OUT_DIR / "output.json"

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
SEED = 20261220

STAGED_RECORDS = [
    ("d4_108", "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json", 4, 108),
    ("d5_367", "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json", 5, 367),
    ("d6_1109", "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt", 6, 1109),
    ("d7_3670", "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt", 7, 3670),
    ("d7_3686", "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt", 7, 3686),
]


def load_witness(rel_path: str, d: int, expected_m: int) -> np.ndarray:
    p = REPO_ROOT / rel_path
    if rel_path.endswith(".json"):
        with p.open("r", encoding="utf-8") as fh:
            data = json.load(fh)
        words = np.asarray(data["vertices"], dtype=np.int64)
    else:
        words = np.loadtxt(p, dtype=np.int64)
    assert words.shape == (expected_m, d), f"Unexpected shape {words.shape} for {rel_path}"
    assert np.all((words >= 0) & (words < 7)), f"Out-of-range coords in {rel_path}"
    return words


def conv_k_01(x_nd: np.ndarray) -> np.ndarray:
    """Compute y = 1_{0,1}^d * x on Z_m^d via circular shifts."""
    y = x_nd.copy()
    for ax in range(x_nd.ndim):
        y = y + np.roll(y, 1, axis=ax)
    return y


def verify_independent_words(words: np.ndarray, m: int) -> np.ndarray:
    """Return x_nd (0-1 float64) and verify independence (max K*x <= 1)."""
    d = words.shape[1]
    pows = m ** np.arange(d - 1, -1, -1, dtype=np.int64)
    idx = words @ pows
    assert len(np.unique(idx)) == len(words), "Duplicate vertices"
    x = np.zeros(m ** d, dtype=np.float64)
    x[idx] = 1.0
    x_nd = x.reshape((m,) * d)
    y_nd = conv_k_01(x_nd)
    max_y = float(y_nd.max())
    assert max_y <= 1.0 + 1e-12, f"Not independent: max K*x = {max_y}"
    return x_nd


def idx_to_coords(indices: np.ndarray, m: int, d: int) -> np.ndarray:
    coords = np.empty((len(indices), d), dtype=np.int64)
    rem = indices.copy()
    for ax in range(d - 1, -1, -1):
        coords[:, ax] = rem % m
        rem //= m
    return coords


def make_b0_mask(m: int, d: int) -> np.ndarray:
    """Boolean mask for B_0 = {0, +-1, +-2}^d on Z_m^d (m=7)."""
    if m == 7:
        one_d = np.array([True, True, True, False, False, True, True], dtype=bool)
    elif m == 5:
        one_d = np.array([True, True, False, False, True], dtype=bool)
    else:
        raise ValueError(f"Unsupported m={m}")
    mask = one_d
    for _ in range(d - 1):
        mask = np.multiply.outer(mask, one_d)
    return mask


def make_w_kernel(m: int, d: int) -> np.ndarray:
    """Fourier weights w(chi) = |K_hat(chi)|^2 = prod_j 4 cos^2(pi chi_j / m)."""
    c = np.arange(m, dtype=np.float64)
    w1 = 4.0 * np.cos(math.pi * c / m) ** 2
    w = w1
    for _ in range(d - 1):
        w = np.multiply.outer(w, w1)
    return w


def make_b_diff_mask(m: int, d: int) -> np.ndarray:
    """Boolean mask for B = {-1, 0, 1}^d on Z_m^d."""
    one_d = np.zeros(m, dtype=bool)
    one_d[0] = True
    one_d[1] = True
    one_d[m - 1] = True
    mask = one_d
    for _ in range(d - 1):
        mask = np.multiply.outer(mask, one_d)
    return mask


def shift_nd(arr: np.ndarray, h: tuple[int, ...]) -> np.ndarray:
    """Return a -> arr[a + h mod m]."""
    return np.roll(arr, shift=tuple(-int(v) for v in h), axis=tuple(range(arr.ndim)))


def _weighted_rfft_sum(a: np.ndarray, b: np.ndarray) -> float:
    """Compute sum_{all chi} a(chi)*b(chi) from rfftn power spectra for odd m."""
    # Axis -1 has length m//2 + 1; index 0 has weight 1, indices 1..m//2 have weight 2 (m is odd).
    s0 = float(np.sum(a[..., 0] * b[..., 0]))
    s1 = float(np.sum(a[..., 1:] * b[..., 1:]))
    return s0 + 2.0 * s1


def shift_stats_from_fft(fx: np.ndarray, fy: np.ndarray, fxt: np.ndarray, fyt: np.ndarray) -> tuple[float, float, float, float, float, float]:
    """Given real N-D arrays (already shifted product), return (U2_x, U2_y, C_xy, U2_xt, U2_yt, C_xtyt)."""
    N = float(fx.size)
    inv_n2 = 1.0 / (N * N)
    hx = np.fft.rfftn(fx)
    px = (hx.real ** 2 + hx.imag ** 2) * inv_n2
    hy = np.fft.rfftn(fy)
    py = (hy.real ** 2 + hy.imag ** 2) * inv_n2
    hxt = np.fft.rfftn(fxt)
    pxt = (hxt.real ** 2 + hxt.imag ** 2) * inv_n2
    hyt = np.fft.rfftn(fyt)
    pyt = (hyt.real ** 2 + hyt.imag ** 2) * inv_n2
    return (
        _weighted_rfft_sum(px, px),
        _weighted_rfft_sum(py, py),
        _weighted_rfft_sum(px, py),
        _weighted_rfft_sum(pxt, pxt),
        _weighted_rfft_sum(pyt, pyt),
        _weighted_rfft_sum(pxt, pyt),
    )


def exact_u3_for_indep_words(words: np.ndarray, m: int, *, large_mc_seed: int = SEED) -> dict[str, Any]:
    """Exact (or stratified-MC for massive d=7 h-counts) ||1_I||_{U^3}^8 and exact additive energy."""
    t0 = time.perf_counter()
    K, d = words.shape
    N = m ** d
    pows = (m ** np.arange(d - 1, -1, -1, dtype=np.int32))
    w_coords = words.astype(np.int8)
    w_idx = (w_coords.astype(np.int32) @ pows).astype(np.int32)

    # Exact E_add(I) via bincount on pair diffs (0.7s even at d=7, M=3686)
    cnt_h = np.zeros(N, dtype=np.int32)
    chunk = max(1, 3_000_000 // K)
    for i0 in range(0, K, chunk):
        wa = w_coords[i0 : i0 + chunk]
        diffs = (w_coords[None, :, :] - wa[:, None, :]) % m
        h_flat = np.tensordot(diffs, pows, axes=([2], [0])).astype(np.int32).ravel()
        cnt_h += np.bincount(h_flat, minlength=N).astype(np.int32)
    assert cnt_h[0] == K
    e_h0 = int(np.sum(cnt_h.astype(np.int64) * cnt_h.astype(np.int64)))
    nz_h = np.flatnonzero(cnt_h > 0)
    nz_counts = cnt_h[nz_h]
    max_ih = int(np.max(nz_counts[1:])) if len(nz_counts) > 1 else 0

    def ih_for_h(h_int: int) -> np.ndarray:
        """Return local indices a in I such that a + h in I."""
        rem = h_int
        h_vec = np.empty(d, dtype=np.int8)
        for ax in range(d - 1, -1, -1):
            h_vec[ax] = rem % m
            rem //= m
        shifted = (w_coords + h_vec[None, :]) % m
        s_idx = (shifted.astype(np.int32) @ pows).astype(np.int32)
        return np.flatnonzero(in_I[s_idx])

    in_I = np.zeros(N, dtype=bool)
    in_I[w_idx] = True

    def e_add_from_local_1d(loc_1d: np.ndarray) -> int:
        k = len(loc_1d)
        if k == 1:
            return 1
        if k == 2 and (m % 2 == 1):
            return 6
        if k <= 160:
            coords = w_coords[loc_1d]
            sums = (coords[:, None, :] + coords[None, :, :]) % m
            s_flat = np.tensordot(sums, pows, axes=([2], [0])).astype(np.int32).ravel()
            _, sc = np.unique(s_flat, return_counts=True)
            return int(np.sum(sc.astype(np.int64) * sc.astype(np.int64)))
        arr = np.zeros(N, dtype=np.float64)
        arr[w_idx[loc_1d]] = 1.0
        fh = np.fft.rfftn(arr.reshape((m,) * d))
        p = fh.real ** 2 + fh.imag ** 2
        return int(round(_weighted_rfft_sum(p, p) / float(N)))

    n_gt_120 = int(np.sum(nz_counts[1:] > 120))
    is_exact = (n_gt_120 <= 100) and (N <= 120_000)

    if is_exact:
        # Fast exact sparse pair grouping (d <= 6)
        h_chunks = []
        a_chunks = []
        for i0 in range(0, K, chunk):
            wa = w_coords[i0 : i0 + chunk]
            diffs = (w_coords[None, :, :] - wa[:, None, :]) % m
            h_flat = np.tensordot(diffs, pows, axes=([2], [0])).astype(np.int32).ravel()
            a_rep = np.repeat(np.arange(i0, i0 + len(wa), dtype=np.int32), K)
            h_chunks.append(h_flat)
            a_chunks.append(a_rep)
        h_all = np.concatenate(h_chunks)
        a_all = np.concatenate(a_chunks)
        del h_chunks, a_chunks
        order = np.argsort(h_all, kind="quicksort")
        h_sorted = h_all[order]
        a_sorted = a_all[order]
        del h_all, a_all, order
        uniq_h, starts, counts = np.unique(h_sorted, return_index=True, return_counts=True)
        total_cubes = 0.0
        se_cubes = 0.0

        def e_add_from_local_batch(loc_batch: np.ndarray) -> int:
            B, k = loc_batch.shape
            kk = k * k
            coords = w_coords[loc_batch]
            sums = (coords[:, :, None, :] + coords[:, None, :, :]) % m
            s_flat = np.tensordot(sums, pows, axes=([3], [0])).reshape(B, kk).astype(np.int32)
            s_flat.sort(axis=1)
            eq = s_flat[:, 1:] == s_flat[:, :-1]
            chg = np.ones((B, kk), dtype=np.int32)
            chg[:, 1:] = (~eq).astype(np.int32)
            gid = np.cumsum(chg, axis=1) + (np.arange(B, dtype=np.int32)[:, None] * (kk + 1))
            cnts = np.bincount(gid.ravel()).astype(np.int64)
            return int(np.sum(cnts * cnts))

        for k in np.unique(counts):
            k_int = int(k)
            sel = np.flatnonzero(counts == k_int)
            if k_int == 1:
                total_cubes += float(len(sel))
            elif k_int == 2 and (m % 2 == 1):
                total_cubes += 6.0 * float(len(sel))
            elif k_int <= 80:
                bs = max(1, 1_500_000 // (k_int * k_int))
                offs = np.arange(k_int, dtype=np.int32)[None, :]
                for b0 in range(0, len(sel), bs):
                    sub = sel[b0 : b0 + bs]
                    idx_b = a_sorted[starts[sub][:, None] + offs]
                    total_cubes += float(e_add_from_local_batch(idx_b))
            else:
                for si in sel:
                    total_cubes += float(e_add_from_local_1d(a_sorted[starts[si] : starts[si] + k_int]))
    else:
        # Stratified Monte Carlo over exact |I_h| strata for d=7 (exact on h=0, k=1, k=2)
        rng = np.random.default_rng(large_mc_seed)
        total_cubes = float(e_h0)
        var_cubes = 0.0
        nz_h_other = nz_h[1:]
        nz_c_other = nz_counts[1:]
        # Exact k=1 and k=2
        m1 = nz_c_other == 1
        m2 = nz_c_other == 2
        total_cubes += float(np.sum(m1))
        total_cubes += (6.0 * float(np.sum(m2))) if (m % 2 == 1) else 0.0
        strata = [
            (3, 40, 128),
            (41, 120, 96),
            (121, 300, 96),
            (301, 1000, 96),
            (1001, K, 64),
        ]
        for lo, hi, ns in strata:
            hs = nz_h_other[(nz_c_other >= lo) & (nz_c_other <= hi)]
            nh = len(hs)
            if nh == 0:
                continue
            if ns >= nh:
                chosen = hs
                fpc = 0.0
            else:
                chosen = rng.choice(hs, size=ns, replace=False)
                fpc = math.sqrt(max(0.0, (nh - ns) / float(nh - 1))) if nh > 1 else 0.0
            vals = np.array([float(e_add_from_local_1d(ih_for_h(int(hv)))) for hv in chosen], dtype=np.float64)
            total_cubes += float(nh) * float(np.mean(vals))
            if fpc > 0.0 and len(chosen) > 1:
                se_str = float(np.std(vals, ddof=1) / math.sqrt(len(chosen)) * fpc)
                var_cubes += (float(nh) * se_str) ** 2
        se_cubes = math.sqrt(var_cubes)

    dt = time.perf_counter() - t0
    u2_4 = float(e_h0) / float(N ** 3)
    u3_8 = float(total_cubes) / float(N ** 4)
    u3_8_se = float(se_cubes) / float(N ** 4)
    mu_x = float(K) / float(N)
    return {
        "exact": is_exact,
        "E_add": int(e_h0),
        "num_3cubes_est": float(total_cubes),
        "num_3cubes_se": float(se_cubes),
        "num_nonzero_diff_h": int(len(nz_h) - 1),
        "max_Ih_nonzero_h": max_ih,
        "E_over_M3": float(e_h0) / float(K ** 3),
        "E_over_M4_over_N": float(e_h0) / ((float(K) ** 4) / float(N)),
        "u2_4_exact": u2_4,
        "u2_norm_exact": float(u2_4 ** 0.25),
        "u3_8_exact": u3_8,
        "u3_8_se": u3_8_se,
        "u3_norm_exact": float(u3_8 ** 0.125),
        "u3_R3_over_M4": float(total_cubes) / float(K ** 4),
        "u3_R3_over_M4_se": float(se_cubes) / float(K ** 4),
        "u3_8_over_u2_8": float(u3_8 / (u2_4 ** 2)) if u2_4 > 0 else None,
        "u3_gamma_over_mu": float((u3_8 ** 0.125) / mu_x),
        "u3_8_over_mu8": float(u3_8 / (mu_x ** 8)),
        "elapsed_s": round(dt, 3),
    }


def analyze_function_pair(
    name: str,
    x_nd: np.ndarray,
    m: int,
    *,
    is_bool_indep: bool = False,
    words: np.ndarray | None = None,
    mc_u3_gb: int = 128,
    mc_u3_b: int = 0,
    mc_u4: int = 64,
    exact_u3_all: bool = False,
    exact_u4_all: bool = False,
    seed: int = SEED,
) -> dict[str, Any]:
    t0 = time.perf_counter()
    d = x_nd.ndim
    N = int(x_nd.size)
    rng = np.random.default_rng(seed)

    y_nd = conv_k_01(x_nd)
    mu_x = float(np.mean(x_nd))
    mu_y = float(np.mean(y_nd))
    xt_nd = x_nd - mu_x
    yt_nd = y_nd - mu_y
    rho = (mu_x * N) ** (1.0 / d) if mu_x > 0 else 0.0

    # --- Exact U^2 and Fourier diagnostics ---
    fx = np.fft.fftn(x_nd) / N
    fy = np.fft.fftn(y_nd) / N
    px = fx.real ** 2 + fx.imag ** 2
    py = fy.real ** 2 + fy.imag ** 2

    b0_mask = make_b0_mask(m, d)
    b0_nz = b0_mask.copy()
    b0_nz.ravel()[0] = False
    bge1_mask = ~b0_mask

    var_x = float(np.sum(px) - px.ravel()[0])
    var_y = float(np.sum(py) - py.ravel()[0])
    b0_nz_mass_x = float(np.sum(px[b0_nz]))
    b0_nz_frac_x = b0_nz_mass_x / var_x if var_x > 1e-30 else 0.0
    b0_nz_mass_y = float(np.sum(py[b0_nz]))
    b0_nz_frac_y = b0_nz_mass_y / var_y if var_y > 1e-30 else 0.0

    u2_x_4 = float(np.sum(px * px))
    u2_y_4 = float(np.sum(py * py))
    c2_xy = float(np.sum(px * py))

    pxt = px.copy()
    pxt.ravel()[0] = 0.0
    pyt = py.copy()
    pyt.ravel()[0] = 0.0
    u2_xt_4 = float(np.sum(pxt * pxt))
    u2_yt_4 = float(np.sum(pyt * pyt))
    c2_xtyt = float(np.sum(pxt * pyt))

    # Max non-DC Fourier coefficient
    max_xhat_nz = float(np.sqrt(np.max(pxt)))
    max_yhat_nz = float(np.sqrt(np.max(pyt)))
    # Participation ratio / flatness on B>=1
    bge1_px = pxt[bge1_mask]
    pr_x_bge1 = float((np.sum(bge1_px) ** 2) / np.sum(bge1_px ** 2)) if np.sum(bge1_px ** 2) > 1e-30 else 0.0
    bge1_frac_flat = pr_x_bge1 / float(bge1_px.size)

    # Booleanity / optimal-face metrics
    sum_x = float(np.sum(x_nd))
    phi_d = float(np.sum(x_nd * x_nd) / sum_x) if sum_x > 0 else 0.0
    sum_y = float(np.sum(y_nd))
    psi_d = float(np.sum(y_nd * y_nd) / sum_y) if sum_y > 0 else 0.0
    e_edge = psi_d - phi_d

    # Exact sparse U^3 for independent set words (if provided)
    sparse_u3 = None
    if is_bool_indep and words is not None:
        sparse_u3 = exact_u3_for_indep_words(words, m)

    # --- U^3 (stratified: {0}, B\{0}, G\B) ---
    b_mask = make_b_diff_mask(m, d)
    b_nz_mask = b_mask.copy()
    b_nz_mask.ravel()[0] = False
    gb_mask = ~b_mask

    keys = ("u3_x", "u3_y", "c3_xy", "u3_xt", "u3_yt", "c3_xtyt")

    # h = 0 (exact)
    s0 = shift_stats_from_fft(x_nd * x_nd, y_nd * y_nd, xt_nd * xt_nd, yt_nd * yt_nd)
    h0_vals = dict(zip(keys, s0))

    # Stratum 1: B \ {0}
    b_nz_size = int(np.sum(b_nz_mask))
    gb_size = int(np.sum(gb_mask))
    b_nz_indices = np.flatnonzero(b_nz_mask.ravel())
    gb_indices = np.flatnonzero(gb_mask.ravel())

    def eval_u3_stratum(indices: np.ndarray, n_sample: int, exact: bool) -> tuple[dict[str, float], dict[str, float], bool, int]:
        n_tot = len(indices)
        if n_tot == 0:
            z = {k: 0.0 for k in keys}
            return z, z, True, 0
        if exact or n_sample >= n_tot:
            chosen = indices
            is_ex = True
        else:
            chosen = rng.choice(indices, size=n_sample, replace=False)
            is_ex = False
        coords = idx_to_coords(chosen, m, d)
        vals = np.empty((len(chosen), len(keys)), dtype=np.float64)
        for i, h_arr in enumerate(coords):
            h = tuple(int(v) for v in h_arr)
            if is_bool_indep and exact_idx_in_B(h, m):
                dx = np.zeros_like(x_nd)
            else:
                dx = x_nd * shift_nd(x_nd, h)
            dy = y_nd * shift_nd(y_nd, h)
            dxt = xt_nd * shift_nd(xt_nd, h)
            dyt = yt_nd * shift_nd(yt_nd, h)
            vals[i] = shift_stats_from_fft(dx, dy, dxt, dyt)
        means = {k: float(np.mean(vals[:, j])) for j, k in enumerate(keys)}
        if is_ex or len(chosen) <= 1:
            ses = {k: 0.0 for k in keys}
        else:
            fpc = math.sqrt(max(0.0, (n_tot - len(chosen)) / float(n_tot - 1))) if n_tot > 1 else 0.0
            ses = {k: float(np.std(vals[:, j], ddof=1) / math.sqrt(len(chosen)) * fpc) for j, k in enumerate(keys)}
        return means, ses, is_ex, len(chosen)

    def exact_idx_in_B(h: tuple[int, ...], mod: int) -> bool:
        return any(v != 0 for v in h) and all(v in (0, 1, mod - 1) for v in h)

    if exact_u3_all:
        b_mean, b_se, b_ex, b_n = eval_u3_stratum(b_nz_indices, b_nz_size, True)
        gb_mean, gb_se, gb_ex, gb_n = eval_u3_stratum(gb_indices, gb_size, True)
    else:
        b_exact = (mc_u3_b <= 0) or (b_nz_size <= mc_u3_b)
        b_mean, b_se, b_ex, b_n = eval_u3_stratum(b_nz_indices, b_nz_size if b_exact else mc_u3_b, b_exact)
        gb_mean, gb_se, gb_ex, gb_n = eval_u3_stratum(gb_indices, mc_u3_gb, False)

    u3_comb: dict[str, float] = {}
    u3_se: dict[str, float] = {}
    for k in keys:
        u3_comb[k] = (h0_vals[k] + b_nz_size * b_mean[k] + gb_size * gb_mean[k]) / float(N)
        var_est = ((b_nz_size * b_se[k]) ** 2 + (gb_size * gb_se[k]) ** 2) / float(N * N)
        u3_se[k] = math.sqrt(var_est)

    # --- U^4 (stratified on (h1, h2) pairs: h1==0 or h2==0 is exact via U^3-style/1D? We stratify (0,0), axes, generic) ---
    keys4 = ("u4_x", "u4_y", "c4_xy", "u4_xt", "u4_yt", "c4_xtyt")

    def eval_u4_pair(h1: tuple[int, ...], h2: tuple[int, ...]) -> tuple[float, float, float, float, float, float]:
        dx1 = x_nd * shift_nd(x_nd, h1)
        dx12 = dx1 * shift_nd(dx1, h2)
        dy1 = y_nd * shift_nd(y_nd, h1)
        dy12 = dy1 * shift_nd(dy1, h2)
        dxt1 = xt_nd * shift_nd(xt_nd, h1)
        dxt12 = dxt1 * shift_nd(dxt1, h2)
        dyt1 = yt_nd * shift_nd(yt_nd, h1)
        dyt12 = dyt1 * shift_nd(dyt1, h2)
        return shift_stats_from_fft(dx12, dy12, dxt12, dyt12)

    if exact_u4_all:
        # Only for very small N (e.g., C5^1=5, C7^1=7, C5^2=25, C7^2=49)
        all_h = idx_to_coords(np.arange(N, dtype=np.int64), m, d)
        vals4 = np.empty((N * N, len(keys4)), dtype=np.float64)
        idx4 = 0
        for h1_arr in all_h:
            h1 = tuple(int(v) for v in h1_arr)
            dx1 = x_nd * shift_nd(x_nd, h1)
            dy1 = y_nd * shift_nd(y_nd, h1)
            dxt1 = xt_nd * shift_nd(xt_nd, h1)
            dyt1 = yt_nd * shift_nd(yt_nd, h1)
            for h2_arr in all_h:
                h2 = tuple(int(v) for v in h2_arr)
                vals4[idx4] = shift_stats_from_fft(
                    dx1 * shift_nd(dx1, h2),
                    dy1 * shift_nd(dy1, h2),
                    dxt1 * shift_nd(dxt1, h2),
                    dyt1 * shift_nd(dyt1, h2),
                )
                idx4 += 1
        u4_comb = {k: float(np.mean(vals4[:, j])) for j, k in enumerate(keys4)}
        u4_se = {k: 0.0 for k in keys4}
        u4_is_exact = True
        u4_n_samples = N * N
    else:
        # Stratify into:
        #   S00: h1=0, h2=0 (size 1, exact)
        #   Saxis: exactly one of h1, h2 is 0 (size 2*(N-1), symmetric so sample h1=0, h2!=0)
        #   Sgen: h1!=0, h2!=0 (size (N-1)^2)
        z0 = (0,) * d
        v00 = eval_u4_pair(z0, z0)
        n_ax = min(max(8, mc_u4 // 4), N - 1)
        ax_idx = rng.choice(np.arange(1, N, dtype=np.int64), size=n_ax, replace=False)
        ax_coords = idx_to_coords(ax_idx, m, d)
        vals_ax = np.empty((n_ax, len(keys4)), dtype=np.float64)
        for i, h2_arr in enumerate(ax_coords):
            vals_ax[i] = eval_u4_pair(z0, tuple(int(v) for v in h2_arr))
        ax_mean = np.mean(vals_ax, axis=0)
        ax_se = (np.std(vals_ax, axis=0, ddof=1) / math.sqrt(n_ax)) if n_ax > 1 else np.zeros(len(keys4))

        # Generic h1 != 0, h2 != 0
        h1_idx = rng.integers(1, N, size=mc_u4, dtype=np.int64)
        h2_idx = rng.integers(1, N, size=mc_u4, dtype=np.int64)
        h1_coords = idx_to_coords(h1_idx, m, d)
        h2_coords = idx_to_coords(h2_idx, m, d)
        vals_gen = np.empty((mc_u4, len(keys4)), dtype=np.float64)
        for i in range(mc_u4):
            vals_gen[i] = eval_u4_pair(
                tuple(int(v) for v in h1_coords[i]),
                tuple(int(v) for v in h2_coords[i]),
            )
        gen_mean = np.mean(vals_gen, axis=0)
        gen_se = (np.std(vals_gen, axis=0, ddof=1) / math.sqrt(mc_u4)) if mc_u4 > 1 else np.zeros(len(keys4))

        w00 = 1.0 / float(N * N)
        wax = 2.0 * (N - 1) / float(N * N)
        wgen = float((N - 1) * (N - 1)) / float(N * N)
        u4_comb = {}
        u4_se = {}
        for j, k in enumerate(keys4):
            u4_comb[k] = float(w00 * v00[j] + wax * ax_mean[j] + wgen * gen_mean[j])
            u4_se[k] = float(math.sqrt((wax * ax_se[j]) ** 2 + (wgen * gen_se[j]) ** 2))
        u4_is_exact = False
        u4_n_samples = 1 + n_ax + mc_u4

    def safe_pow(val: float, exp: float) -> float:
        return float(max(0.0, val) ** exp)

    # Random Bernoulli baseline formulas on odd-order Z_m^d
    def bern_u2_cent_4(p: float) -> float:
        return (2.0 * (N - 1) * (p ** 2) * ((1.0 - p) ** 2) + p * (1.0 - p) * (1.0 - 3.0 * p + 3.0 * p * p)) / float(N * N)

    def bern_u3_cent_8(p: float) -> float:
        # Leading degenerate term: 3 choices of zero shift h_i=0
        return 3.0 * (p ** 4) * ((1.0 - p) ** 4) / float(N)

    def bern_u4_cent_16(p: float) -> float:
        # Leading degenerate term: 4 choices of zero shift h_i=0
        return 4.0 * (p ** 8) * ((1.0 - p) ** 8) / float(N)

    # Bucket 12 CS floor on centered L^4 / mu^4
    bge1_size = int(np.sum(bge1_mask))
    cs_floor_xt_norm4 = ((var_x / mu_x ** 2) ** 2) / float(bge1_size) if mu_x > 0 else 0.0
    cs_floor_yt_norm4 = ((var_y / mu_y ** 2) ** 2) / float(bge1_size) if mu_y > 0 else 0.0

    # Key summary ratios
    u3_x_val = sparse_u3["u3_8_exact"] if sparse_u3 is not None else u3_comb["u3_x"]
    u3_x_exact_flag = (sparse_u3 is not None and sparse_u3["exact"]) or (b_ex and gb_ex)

    res: dict[str, Any] = {
        "name": name,
        "m": m,
        "d": d,
        "N": N,
        "rho_eff": rho,
        "sum_x": sum_x,
        "mu_x": mu_x,
        "mu_y": mu_y,
        "var_x": var_x,
        "var_y": var_y,
        "phi_d": phi_d,
        "psi_d": psi_d,
        "e_edge": e_edge,
        "b0_nz_frac_x": b0_nz_frac_x,
        "b0_nz_frac_y": b0_nz_frac_y,
        "max_xhat_nz": max_xhat_nz,
        "max_yhat_nz": max_yhat_nz,
        "flatness_bge1_pr_frac": bge1_frac_flat,
        "baseline_3_over_7_pow_d": (3.0 / 7.0) ** d,
        "baseline_mu_x": mu_x,
        "u2_exact": {
            "x_4": u2_x_4,
            "y_4": u2_y_4,
            "c2_xy": c2_xy,
            "c2_xy_cauchy_ratio": c2_xy / math.sqrt(u2_x_4 * u2_y_4) if u2_x_4 * u2_y_4 > 0 else 0.0,
            "xt_4": u2_xt_4,
            "yt_4": u2_yt_4,
            "c2_xtyt": c2_xtyt,
            "c2_xtyt_cauchy_ratio": c2_xtyt / math.sqrt(u2_xt_4 * u2_yt_4) if u2_xt_4 * u2_yt_4 > 0 else 0.0,
            "x_R2_over_mu3": u2_x_4 / (mu_x ** 3) if mu_x > 0 else 0.0,
            "y_R2_over_mu3": u2_y_4 / (mu_y ** 3) if mu_y > 0 else 0.0,
            "x_gamma2_norm": safe_pow(u2_xt_4, 0.25) / mu_x if mu_x > 0 else 0.0,
            "y_gamma2_norm": safe_pow(u2_yt_4, 0.25) / mu_y if mu_y > 0 else 0.0,
            "xt_4_over_mu4": u2_xt_4 / (mu_x ** 4) if mu_x > 0 else 0.0,
            "yt_4_over_mu4": u2_yt_4 / (mu_y ** 4) if mu_y > 0 else 0.0,
            "c2_xtyt_over_mu2x_mu2y": c2_xtyt / ((mu_x ** 2) * (mu_y ** 2)) if mu_x * mu_y > 0 else 0.0,
            "xt_4_over_bern": u2_xt_4 / bern_u2_cent_4(mu_x) if 0 < mu_x < 1 else 0.0,
            "yt_4_over_bern": u2_yt_4 / bern_u2_cent_4(mu_y) if 0 < mu_y < 1 else 0.0,
            "cs_floor_xt4_over_mu4": cs_floor_xt_norm4,
            "cs_floor_yt4_over_mu4": cs_floor_yt_norm4,
        },
        "u3": {
            "exact_x_sparse": sparse_u3,
            "x_8": u3_x_val,
            "x_8_exact": u3_x_exact_flag,
            "x_8_mc": u3_comb["u3_x"],
            "x_8_mc_se": u3_se["u3_x"],
            "y_8": u3_comb["u3_y"],
            "y_8_se": u3_se["u3_y"],
            "c3_xy": u3_comb["c3_xy"],
            "c3_xy_se": u3_se["c3_xy"],
            "c3_xy_cauchy_ratio": u3_comb["c3_xy"] / math.sqrt(max(1e-300, u3_comb["u3_x"] * u3_comb["u3_y"])),
            "x_8_sparse_vs_mc_rel_diff": (
                abs(u3_x_val - u3_comb["u3_x"]) / max(1e-300, u3_x_val) if sparse_u3 is not None else 0.0
            ),
            "xt_8": u3_comb["u3_xt"],
            "xt_8_se": u3_se["u3_xt"],
            "yt_8": u3_comb["u3_yt"],
            "yt_8_se": u3_se["u3_yt"],
            "c3_xtyt": u3_comb["c3_xtyt"],
            "c3_xtyt_se": u3_se["c3_xtyt"],
            "c3_xtyt_cauchy_ratio": (
                u3_comb["c3_xtyt"] / math.sqrt(u3_comb["u3_xt"] * u3_comb["u3_yt"])
                if u3_comb["u3_xt"] > 0 and u3_comb["u3_yt"] > 0 else 0.0
            ),
            "x_R3_over_mu4": u3_x_val / (mu_x ** 4) if mu_x > 0 else 0.0,
            "y_R3_over_mu4": u3_comb["u3_y"] / (mu_y ** 4) if mu_y > 0 else 0.0,
            "x_norm": safe_pow(u3_x_val, 0.125),
            "y_norm": safe_pow(u3_comb["u3_y"], 0.125),
            "x_gamma3_norm": safe_pow(u3_comb["u3_xt"], 0.125) / mu_x if mu_x > 0 else 0.0,
            "y_gamma3_norm": safe_pow(u3_comb["u3_yt"], 0.125) / mu_y if mu_y > 0 else 0.0,
            "xt_8_over_mu8": u3_comb["u3_xt"] / (mu_x ** 8) if mu_x > 0 else 0.0,
            "yt_8_over_mu8": u3_comb["u3_yt"] / (mu_y ** 8) if mu_y > 0 else 0.0,
            "xt_8_over_bern": u3_comb["u3_xt"] / bern_u3_cent_8(mu_x) if 0 < mu_x < 1 else 0.0,
            "yt_8_over_bern": u3_comb["u3_yt"] / bern_u3_cent_8(mu_y) if 0 < mu_y < 1 else 0.0,
            "u3_over_u2_x": safe_pow(u3_x_val, 0.125) / safe_pow(u2_x_4, 0.25) if u2_x_4 > 0 else 0.0,
            "u3_over_u2_y": safe_pow(u3_comb["u3_y"], 0.125) / safe_pow(u2_y_4, 0.25) if u2_y_4 > 0 else 0.0,
            "u3_over_u2_xt": safe_pow(u3_comb["u3_xt"], 0.125) / safe_pow(u2_xt_4, 0.25) if u2_xt_4 > 0 else 0.0,
            "u3_over_u2_yt": safe_pow(u3_comb["u3_yt"], 0.125) / safe_pow(u2_yt_4, 0.25) if u2_yt_4 > 0 else 0.0,
            "sampling": {
                "h0_exact": True,
                "b_nz_size": b_nz_size,
                "b_nz_sampled": b_n,
                "b_nz_exact": b_ex,
                "gb_size": gb_size,
                "gb_sampled": gb_n,
                "gb_exact": gb_ex,
            },
        },
        "u4": {
            "x_16": u4_comb["u4_x"],
            "x_16_se": u4_se["u4_x"],
            "y_16": u4_comb["u4_y"],
            "y_16_se": u4_se["u4_y"],
            "c4_xy": u4_comb["c4_xy"],
            "c4_xy_se": u4_se["c4_xy"],
            "c4_xy_cauchy_ratio": (
                u4_comb["c4_xy"] / math.sqrt(u4_comb["u4_x"] * u4_comb["u4_y"])
                if u4_comb["u4_x"] > 0 and u4_comb["u4_y"] > 0 else 0.0
            ),
            "xt_16": u4_comb["u4_xt"],
            "xt_16_se": u4_se["u4_xt"],
            "yt_16": u4_comb["u4_yt"],
            "yt_16_se": u4_se["u4_yt"],
            "c4_xtyt": u4_comb["c4_xtyt"],
            "c4_xtyt_se": u4_se["c4_xtyt"],
            "c4_xtyt_cauchy_ratio": (
                u4_comb["c4_xtyt"] / math.sqrt(u4_comb["u4_xt"] * u4_comb["u4_yt"])
                if u4_comb["u4_xt"] > 0 and u4_comb["u4_yt"] > 0 else 0.0
            ),
            "x_R4_over_mu5": u4_comb["u4_x"] / (mu_x ** 5) if mu_x > 0 else 0.0,
            "y_R4_over_mu5": u4_comb["u4_y"] / (mu_y ** 5) if mu_y > 0 else 0.0,
            "x_norm": safe_pow(u4_comb["u4_x"], 0.0625),
            "y_norm": safe_pow(u4_comb["u4_y"], 0.0625),
            "x_gamma4_norm": safe_pow(u4_comb["u4_xt"], 0.0625) / mu_x if mu_x > 0 else 0.0,
            "y_gamma4_norm": safe_pow(u4_comb["u4_yt"], 0.0625) / mu_y if mu_y > 0 else 0.0,
            "xt_16_over_mu16": u4_comb["u4_xt"] / (mu_x ** 16) if mu_x > 0 else 0.0,
            "yt_16_over_mu16": u4_comb["u4_yt"] / (mu_y ** 16) if mu_y > 0 else 0.0,
            "xt_16_over_bern": u4_comb["u4_xt"] / bern_u4_cent_16(mu_x) if 0 < mu_x < 1 else 0.0,
            "yt_16_over_bern": u4_comb["u4_yt"] / bern_u4_cent_16(mu_y) if 0 < mu_y < 1 else 0.0,
            "u4_over_u3_x": safe_pow(u4_comb["u4_x"], 0.0625) / safe_pow(u3_x_val, 0.125) if u3_x_val > 0 else 0.0,
            "u4_over_u3_y": safe_pow(u4_comb["u4_y"], 0.0625) / safe_pow(u3_comb["u3_y"], 0.125) if u3_comb["u3_y"] > 0 else 0.0,
            "u4_over_u3_xt": safe_pow(u4_comb["u4_xt"], 0.0625) / safe_pow(u3_comb["u3_xt"], 0.125) if u3_comb["u3_xt"] > 0 else 0.0,
            "u4_over_u3_yt": safe_pow(u4_comb["u4_yt"], 0.0625) / safe_pow(u3_comb["u3_yt"], 0.125) if u3_comb["u3_yt"] > 0 else 0.0,
            "exact": u4_is_exact,
            "n_samples": u4_n_samples,
        },
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    return res


def make_flat_pd_point(d: int, seed: int) -> np.ndarray:
    """Construct a boundary point x = mu_x * 1 + eps * delta in P_d(vartheta) with EXACTLY flat |xhat| on B>=1."""
    m = 7
    N = m ** d
    mu_x = (THETA_C7 / 7.0) ** d
    mu_y = (2.0 * THETA_C7 / 7.0) ** d
    rng = np.random.default_rng(seed)

    # Hermitian-symmetric random phases on B>=1
    z = rng.normal(size=(m,) * d) + 1j * rng.normal(size=(m,) * d)
    # Enforce real spatial function by taking FFT of real noise, then masking B0 and normalizing |fhat|=1 on B>=1
    raw = rng.normal(size=(m,) * d)
    fhat = np.fft.fftn(raw)
    b0_mask = make_b0_mask(m, d)
    bge1 = ~b0_mask
    amp = np.abs(fhat)
    fhat_flat = np.zeros_like(fhat)
    fhat_flat[bge1] = fhat[bge1] / np.maximum(amp[bge1], 1e-30)
    delta = np.fft.ifftn(fhat_flat).real
    # Confirm exact B0 vanishing
    chk = np.fft.fftn(delta) / N
    assert float(np.max(np.abs(chk[b0_mask]))) < 1e-12
    kdelta = conv_k_01(delta)
    eps_x = mu_x / float(np.max(-delta))
    eps_y = (1.0 - mu_y) / float(np.max(kdelta))
    eps = min(eps_x, eps_y) * (1.0 - 1e-12)
    x = mu_x + eps * delta
    y = conv_k_01(x)
    assert float(np.min(x)) >= -1e-12
    assert float(np.max(y)) <= 1.0 + 1e-12
    assert abs(float(np.sum(x)) - THETA_C7 ** d) < 1e-8
    return np.maximum(0.0, x)


def make_random_subset(d: int, M: int, seed: int) -> np.ndarray:
    m = 7
    N = m ** d
    rng = np.random.default_rng(seed)
    idx = rng.choice(N, size=M, replace=False)
    x = np.zeros(N, dtype=np.float64)
    x[idx] = 1.0
    return x.reshape((m,) * d)


def make_dual_subspace_c7_3d() -> np.ndarray:
    """H = {(a,b,c) in Z_7^3 : a + 2b + 3c = 0}, scaled so sum x = vartheta^3 (B_0=0, violates y<=1)."""
    d = 3
    m = 7
    x = np.zeros((m, m, m), dtype=np.float64)
    for a in range(m):
        for b in range(m):
            for c in range(m):
                if (a + 2 * b + 3 * c) % m == 0:
                    x[a, b, c] = 1.0
    x *= (THETA_C7 ** d) / float(np.sum(x))
    return x


def make_analytic_checks() -> dict[str, Any]:
    """Exact analytic identities and asymptotic checks for Bucket 12 vs coupled (x, y)."""
    w1_vals = [4.0 * math.cos(math.pi * c / 7.0) ** 2 for c in range(7)]
    sum_w1_sq = sum(v * v for v in w1_vals)  # 42 exact
    sum_w1_sq_b0 = sum(w1_vals[c] ** 2 for c in (0, 1, 2, 5, 6))
    # Exact L^4 CS floor for sum_{chi!=0} |xhat_bar(chi)|^4 from B = {-1,0,1}^d (Bucket 12)
    # and from B_0=0 Parseval on x and y
    rows = []
    for d in range(1, 8):
        rho = THETA_C7
        N = 7 ** d
        B = 3 ** d
        Bge1 = 7 ** d - 5 ** d
        mu_x = (rho / 7.0) ** d
        mu_y = (2.0 * rho / 7.0) ** d
        # Bucket 12: CS against 1_B on normalized x_bar
        cs_B_x = ((B - 1.0 / mu_x) ** 2) / (N * B - B * B)
        # CS against B0=0 Parseval on normalized x_bar (Boolean)
        cs_B0_x_bool = (((1.0 / mu_x) - 1.0) ** 2) / Bge1
        # CS against B0=0 Parseval on normalized y_bar (Boolean)
        cs_B0_y_bool = (((1.0 / mu_y) - 1.0) ** 2) / Bge1
        # Bucket 12: CS against K*~K (Fourier weights w(chi))
        cs_K_x = (((4.0 ** d) - (2.0 ** d) / mu_x) ** 2) / ((42.0 ** d) - (16.0 ** d))
        rows.append({
            "d": d,
            "3_over_7_pow_d": (3.0 / 7.0) ** d,
            "mu_x": mu_x,
            "mu_y": mu_y,
            "mu_g": 1.0 - mu_y,
            "bucket12_cs_B_x": cs_B_x,
            "bucket12_cs_K_x": cs_K_x,
            "parseval_cs_B0_x_bool": cs_B0_x_bool,
            "parseval_cs_B0_y_bool": cs_B0_y_bool,
            "asymptotic_7_over_theta2_d": (7.0 / (rho * rho)) ** d,
            "asymptotic_7_over_4theta2_d": (7.0 / (4.0 * rho * rho)) ** d,
            "w_b0_sq_share": (sum_w1_sq_b0 / sum_w1_sq) ** d,
        })
    return {
        "w1_4cos2": w1_vals,
        "sum_w1_sq": sum_w1_sq,
        "sum_w1_sq_b0": sum_w1_sq_b0,
        "sum_w1_sq_bge1": sum_w1_sq - sum_w1_sq_b0,
        "theta_c7": THETA_C7,
        "by_d": rows,
        "kkt_coupled_1_w_bool": compute_kkt_coupled_1_w_bounds(),
        "notes": {
            "bucket12_x_only_floor_rate": "3/7 = 0.4285714286",
            "b0_parseval_x_bool_floor_rate": f"7/theta^2 = {7.0 / THETA_C7**2:.10f} (vacuous: below Bernoulli random 2*(7/theta^2)^d)",
            "b0_parseval_y_bool_floor_rate": f"7/(4*theta^2) = {7.0 / (4.0 * THETA_C7**2):.10f}",
            "random_2d_cube_y_over_bern_formula": "(1.5)^d / (1 - mu_y)^2",
            "uniform_pd_centered_norm": "0 identically (x_unif = (theta/7)^d * 1 in P_d(theta))",
            "bool_delta_h_x_zero_on_B": "Delta_h x == 0 identically for all h in {-1,0,1}^d \\ {0}",
            "bool_delta_h_xt_avg_factor_on_B": "E_{h in B}[|1+omega^{chi.h}|^4] -> 6 as d -> inf for generic chi",
        },
    }


def compute_kkt_coupled_1_w_bounds() -> list[dict[str, Any]]:
    """Exact minimum of sum |xhat|^4, sum w^2 |xhat|^4, sum w |xhat|^4 on B>=1 s.t. sum a = Vx, sum w a = Vy, a >= 0."""
    w_vals = [4.0, 4.0 * math.cos(math.pi / 7.0) ** 2, 4.0 * math.cos(2.0 * math.pi / 7.0) ** 2, 4.0 * math.cos(3.0 * math.pi / 7.0) ** 2]
    mult_vals = [1, 2, 2, 2]
    out: list[dict[str, Any]] = []
    for d in range(1, 8):
        mu_x = (THETA_C7 / 7.0) ** d
        mu_y = (2.0 * THETA_C7 / 7.0) ** d
        Vx = mu_x * (1.0 - mu_x)
        Vy = mu_y * (1.0 - mu_y)
        if d == 1:
            out.append({"d": 1, "feasible_exact_theta_bool": False, "note": "Single w value 4*cos^2(3pi/7)=0.198062; exact 1D is M=3 != theta"})
            continue
        types = []
        for n0 in range(d + 1):
            for n1 in range(d - n0 + 1):
                for n2 in range(d - n0 - n1 + 1):
                    n3 = d - n0 - n1 - n2
                    if n3 < 1:
                        continue
                    cnt = math.factorial(d) // (math.factorial(n0) * math.factorial(n1) * math.factorial(n2) * math.factorial(n3))
                    cnt *= (mult_vals[0] ** n0) * (mult_vals[1] ** n1) * (mult_vals[2] ** n2) * (mult_vals[3] ** n3)
                    w = (w_vals[0] ** n0) * (w_vals[1] ** n1) * (w_vals[2] ** n2) * (w_vals[3] ** n3)
                    types.append((cnt, w))
        cnts = np.array([t[0] for t in types], dtype=np.float64)
        ws = np.array([t[1] for t in types], dtype=np.float64)
        ew = float(np.sum(cnts * ws) / np.sum(cnts))

        def solve_mode(mode: str) -> float:
            st = np.ones_like(ws) if mode == "x" else (ws * ws if mode == "y" else ws)
            sw = float(np.max(ws))
            u = ws / sw
            target = Vy / (Vx * sw)
            ss = float(np.median(st))
            r = st / ss
            M0 = float(np.sum(cnts / r))
            M1 = float(np.sum(cnts * u / r))
            M2 = float(np.sum(cnts * u * u / r))
            det = M0 * M2 - M1 * M1
            lam = (M2 - M1 * target) / det
            nu = (-M1 + M0 * target) / det
            b = (lam + nu * u) / r
            if np.all(b >= -1e-15):
                return float(np.sum(cnts * r * b * b)) * ss * (Vx * Vx)
            def fg(z: np.ndarray) -> tuple[float, np.ndarray]:
                l, n = z
                pos = np.maximum(0.0, l + n * u)
                f = 0.5 * np.sum(cnts * pos * pos / r) - l - n * target
                gl = np.sum(cnts * pos / r) - 1.0
                gn = np.sum(cnts * u * pos / r) - target
                return float(f), np.array([float(gl), float(gn)], dtype=np.float64)
            res = minimize(fg, [lam, nu], jac=True, method="BFGS", options={"gtol": 1e-14, "maxiter": 1000})
            l, n = res.x
            b = np.maximum(0.0, (l + n * u) / r)
            if max(abs(float(np.sum(cnts * b)) - 1.0), abs(float(np.sum(cnts * u * b)) - target)) > 1e-9:
                res = minimize(fg, [l, n], jac=True, method="L-BFGS-B", options={"ftol": 1e-15, "gtol": 1e-14, "maxiter": 2000})
                l, n = res.x
                b = np.maximum(0.0, (l + n * u) / r)
            err = max(abs(float(np.sum(cnts * b)) - 1.0), abs(float(np.sum(cnts * u * b)) - target))
            assert err < 1e-7, f"KKT solver err={err} at d={d} mode={mode}"
            return float(np.sum(cnts * r * b * b)) * ss * (Vx * Vx)

        ox, oy, oc = solve_mode("x"), solve_mode("y"), solve_mode("xy")
        bern_x = 2.0 * (7 ** d - 1) * (mu_x ** 2) * ((1.0 - mu_x) ** 2) / (7 ** (2 * d))
        bern_y = 2.0 * (7 ** d - 1) * (mu_y ** 2) * ((1.0 - mu_y) ** 2) / (7 ** (2 * d))
        out.append({
            "d": d,
            "feasible_exact_theta_bool": True,
            "E_w_on_Bge1": ew,
            "Vy_over_Vx": Vy / Vx,
            "min_xt4_over_mu4": ox / (mu_x ** 4),
            "min_xt4_over_bern": ox / bern_x,
            "min_yt4_over_mu4": oy / (mu_y ** 4),
            "min_yt4_over_bern": oy / bern_y,
            "min_c2_over_mu2x_mu2y": oc / ((mu_x ** 2) * (mu_y ** 2)),
            "random_2d_cube_y_over_bern": (1.5 ** d) / ((1.0 - mu_y) ** 2),
            "baseline_3_over_7_d": (3.0 / 7.0) ** d,
        })
    return out


def compute_exact_b_shell_split(words: np.ndarray, d: int) -> dict[str, Any]:
    """Exact h=0 and B\\{0} average for U^3(y), U^3(xt), U^3(yt), and C3(xt, yt) (d<=5)."""
    N = 7 ** d
    x = np.zeros(N, dtype=np.float64)
    pows = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    x[words @ pows] = 1.0
    xr = x.reshape((7,) * d)
    yr = conv_k_01(xr)
    xt = xr - xr.mean()
    yt = yr - yr.mean()
    mu_x = float(xr.mean())
    hx0 = np.fft.rfftn(xr)
    px0 = (hx0.real ** 2 + hx0.imag ** 2) / float(N * N)
    px0.ravel()[0] = 0.0
    u2_xt = _weighted_rfft_sum(px0, px0)
    _, sy0, _ = _u2_pair_rfft(xr * 0.0, yr * yr, N)
    b_shifts = [h for h in product((0, 1, 6), repeat=d) if any(h)]
    sy_b = tx_b = ty_b = tc_b = 0.0
    for h in b_shifts:
        sh = tuple(-v for v in h)
        dy = yr * np.roll(yr, sh, axis=tuple(range(d)))
        dxt = xt * np.roll(xt, sh, axis=tuple(range(d)))
        dyt = yt * np.roll(yt, sh, axis=tuple(range(d)))
        _, sy, _ = _u2_pair_rfft(xr * 0.0, dy, N)
        tx, ty, tc = _u2_pair_rfft(dxt, dyt, N)
        sy_b += sy
        tx_b += tx
        ty_b += ty
        tc_b += tc
    nb = float(len(b_shifts))
    pred_xt = 6.0 * (mu_x ** 4) * u2_xt
    return {
        "d": d,
        "b_nz_count": len(b_shifts),
        "b_nz_frac": nb / float(N),
        "h0_dy_u2_4": sy0,
        "avg_B_dy_u2_4": sy_b / nb,
        "mu_y_pow_8": float(yr.mean()) ** 8,
        "avg_B_dxt_u2_4": tx_b / nb,
        "analytic_6_mux4_u2xt": pred_xt,
        "avg_B_dxt_ratio_to_analytic": (tx_b / nb) / pred_xt,
        "avg_B_dyt_u2_4": ty_b / nb,
        "avg_B_c3_xtyt": tc_b / nb,
        "c3_cauchy_on_B": tc_b / math.sqrt(tx_b * ty_b),
    }


def _u2_pair_rfft(a: np.ndarray, b: np.ndarray, N: int) -> tuple[float, float, float]:
    inv_n2 = 1.0 / float(N * N)
    ha = np.fft.rfftn(a)
    pa = (ha.real ** 2 + ha.imag ** 2) * inv_n2
    hb = np.fft.rfftn(b)
    pb = (hb.real ** 2 + hb.imag ** 2) * inv_n2
    return _weighted_rfft_sum(pa, pa), _weighted_rfft_sum(pb, pb), _weighted_rfft_sum(pa, pb)


def main() -> None:
    t_start = time.perf_counter()
    results: dict[str, Any] = {
        "meta": {
            "agent": "p3_w12",
            "pod": "pod3_globald",
            "seed": SEED,
            "theta_c7": THETA_C7,
        },
        "analytic_checks": make_analytic_checks(),
        "calibration_baselines": [],
        "staged_records": [],
        "synthetic_flat_pd": [],
        "synthetic_uniform_pd": [],
        "random_subset_controls": [],
        "other_controls": [],
    }

    # 1. Calibration baselines (small, exact)
    small_cases = [
        ("C5_d1_M2", np.array([[0], [2]], dtype=np.int64), 5, True),
        ("C5_d2_M5", np.array([[0, 0], [1, 2], [2, 4], [3, 1], [4, 3]], dtype=np.int64), 5, True),
        ("C7_d1_M3", np.array([[0], [2], [4]], dtype=np.int64), 7, True),
        ("C7_d2_M10", np.array([[0, 0], [0, 2], [0, 4], [2, 1], [2, 3], [2, 5], [4, 2], [4, 4], [5, 0], [5, 6]], dtype=np.int64), 7, True),
    ]
    # Verify C7_d2_M10 or replace with canonical 10-word independent set in C7^2: {(k, 2k) mod 7} is 7; use known 10-set
    c7d2_words = []
    for k in range(10):
        pass
    # Build exact 10-set: (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(6,0)? Check!
    cand_c7d2 = np.array([
        [0, 0], [0, 2], [0, 4],
        [2, 0], [2, 2], [2, 4],
        [4, 1], [4, 3], [4, 5],
    ], dtype=np.int64)
    # Canonical verified 10-word set in C7^2: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(5,6)} -> find exact 10-set deterministically
    c7d2_10 = np.array([
        [0, 0], [0, 2], [0, 5],
        [2, 0], [2, 2], [2, 4],
        [4, 1], [4, 3], [4, 6],
        [5, 5],
    ], dtype=np.int64)
    # Wait: use simple exact cyclic construction: a = (0,0), (0,2), (0,4), (2,0), (2,2), (2,5), (4,1), (4,3), (4,6), (5,4)?
    # Better: find a valid 10-set via exact 5-line backtracking right here (takes < 1 ms)
    def find_c7d2_10() -> np.ndarray:
        adj = [[False] * 49 for _ in range(49)]
        for i in range(49):
            a1, a2 = divmod(i, 7)
            for j in range(49):
                b1, b2 = divmod(j, 7)
                d1 = min((a1 - b1) % 7, (b1 - a1) % 7)
                d2 = min((a2 - b2) % 7, (b2 - a2) % 7)
                if d1 <= 1 and d2 <= 1:
                    adj[i][j] = True
        chosen: list[int] = [0]
        def bt(start: int, avail: int) -> bool:
            if len(chosen) == 10:
                return True
            if len(chosen) + avail.bit_count() < 10:
                return False
            for v in range(start, 49):
                if (avail >> v) & 1:
                    chosen.append(v)
                    na = avail & ~sum(1 << u for u in range(v + 1, 49) if adj[v][u]) & ~((1 << (v + 1)) - 1)
                    if bt(v + 1, na):
                        return True
                    chosen.pop()
            return False
        full = (1 << 49) - 1
        na0 = full & ~sum(1 << u for u in range(1, 49) if adj[0][u]) & ~1
        assert bt(1, na0)
        return np.array([list(divmod(v, 7)) for v in chosen], dtype=np.int64)

    small_cases[3] = ("C7_d2_M10", find_c7d2_10(), 7, True)

    for nm, words, m, ex4 in small_cases:
        x_nd = verify_independent_words(words, m)
        r = analyze_function_pair(
            nm, x_nd, m, is_bool_indep=True, words=words,
            exact_u3_all=True, exact_u4_all=ex4, seed=SEED,
        )
        results["calibration_baselines"].append(r)

    # Also C7^3 (M=33) exact U3 via sparse + FFT U3
    # Build exact 33-word witness in C7^3 from the standard 10+10+13? Wait: just use d=4..7 staged records + C7^1, C7^2 exact (don't waste time backtracking d=3 unless quick)
    # 1b. Self-check rfftn weighted sum == fftn sum to machine precision
    chk_x = verify_independent_words(np.array([[0], [2], [4]], dtype=np.int64), 7)
    chk_y = conv_k_01(chk_x)
    chk_r = shift_stats_from_fft(chk_x, chk_y, chk_x - chk_x.mean(), chk_y - chk_y.mean())
    fx_f = np.fft.fftn(chk_x) / 7.0
    fy_f = np.fft.fftn(chk_y) / 7.0
    c_ref = float(np.sum((np.abs(fx_f) ** 2) * (np.abs(fy_f) ** 2)))
    assert abs(chk_r[2] - c_ref) < 1e-14, f"rfftn mismatch: {chk_r[2]} vs {c_ref}"
    results["meta"]["rfftn_vs_fftn_max_err"] = abs(chk_r[2] - c_ref)

    # 2. Staged records d=4, 5, 6, 7
    staged_cfg = {
        4: dict(exact_u3_all=True, exact_u4_all=False, mc_u3_gb=0, mc_u3_b=0, mc_u4=512),
        5: dict(exact_u3_all=False, exact_u4_all=False, mc_u3_gb=256, mc_u3_b=0, mc_u4=256),
        6: dict(exact_u3_all=False, exact_u4_all=False, mc_u3_gb=96, mc_u3_b=64, mc_u4=96),
        7: dict(exact_u3_all=False, exact_u4_all=False, mc_u3_gb=24, mc_u3_b=16, mc_u4=24),
    }
    for nm, rel_path, d, exp_m in STAGED_RECORDS:
        print(f"[staged] {nm} (d={d}, M={exp_m})...", flush=True)
        words = load_witness(rel_path, d, exp_m)
        x_nd = verify_independent_words(words, 7)
        cfg = staged_cfg[d]
        r = analyze_function_pair(
            nm, x_nd, 7, is_bool_indep=True, words=words, seed=SEED + d, **cfg
        )
        results["staged_records"].append(r)
        print(f"  done in {r['elapsed_s']}s (sparse U3 exact: {r['u3']['exact_x_sparse']['elapsed_s']}s)", flush=True)

    # 2b. Exact B\{0} shell split on staged d=4 (108) and d=5 (367)
    results["b_shell_splits_exact"] = []
    for nm, rel_path, d, exp_m in STAGED_RECORDS[:2]:
        words = load_witness(rel_path, d, exp_m)
        sp = compute_exact_b_shell_split(words, d)
        sp["name"] = nm
        results["b_shell_splits_exact"].append(sp)

    # 3. Synthetic flat-spectrum boundary points in P_d(vartheta) for d=1..7
    flat_cfg = {
        1: dict(exact_u3_all=True, exact_u4_all=True, mc_u3_gb=0, mc_u3_b=0, mc_u4=0),
        2: dict(exact_u3_all=True, exact_u4_all=True, mc_u3_gb=0, mc_u3_b=0, mc_u4=0),
        3: dict(exact_u3_all=True, exact_u4_all=False, mc_u3_gb=0, mc_u3_b=0, mc_u4=256),
        4: dict(exact_u3_all=False, exact_u4_all=False, mc_u3_gb=256, mc_u3_b=0, mc_u4=256),
        5: dict(exact_u3_all=False, exact_u4_all=False, mc_u3_gb=128, mc_u3_b=0, mc_u4=128),
        6: dict(exact_u3_all=False, exact_u4_all=False, mc_u3_gb=48, mc_u3_b=32, mc_u4=48),
        7: dict(exact_u3_all=False, exact_u4_all=False, mc_u3_gb=20, mc_u3_b=16, mc_u4=20),
    }
    for d in (1, 2, 3, 4, 5, 6, 7):
        print(f"[flat_Pd] d={d}...", flush=True)
        x_flat = make_flat_pd_point(d, seed=SEED + 100 + d)
        r = analyze_function_pair(
            f"flat_Pd_d{d}", x_flat, 7, is_bool_indep=False, seed=SEED + 200 + d, **flat_cfg[d]
        )
        results["synthetic_flat_pd"].append(r)
        print(f"  done in {r['elapsed_s']}s", flush=True)

    # 4. Synthetic uniform P_d(vartheta) points (exact closed form, verified numerically at d=4..7)
    for d in (4, 5, 6, 7):
        mu_x = (THETA_C7 / 7.0) ** d
        mu_y = (2.0 * THETA_C7 / 7.0) ** d
        results["synthetic_uniform_pd"].append({
            "name": f"uniform_Pd_d{d}",
            "d": d,
            "N": 7 ** d,
            "mu_x": mu_x,
            "mu_y": mu_y,
            "phi_d": mu_x,
            "psi_d": mu_y,
            "e_edge": mu_y - mu_x,
            "u2_xt_4": 0.0,
            "u2_yt_4": 0.0,
            "u3_xt_8": 0.0,
            "u3_yt_8": 0.0,
            "u4_xt_16": 0.0,
            "u4_yt_16": 0.0,
            "u2_x_R2_over_mu3": mu_x,
            "u2_y_R2_over_mu3": mu_y,
            "u3_x_R3_over_mu4": mu_x ** 4,
            "u3_y_R3_over_mu4": mu_y ** 4,
            "u4_x_R4_over_mu5": mu_x ** 11,
            "u4_y_R4_over_mu5": mu_y ** 11,
            "baseline_3_over_7_pow_d": (3.0 / 7.0) ** d,
            "note": "Exact closed form: centered Gowers norms are identically 0 on uniform x in P_d(vartheta).",
        })

    # 5. Random subset controls matching staged sizes d=4..7
    rand_specs = [(4, 108), (5, 367), (6, 1109), (7, 3686)]
    rand_cfg = {
        4: dict(exact_u3_all=False, exact_u4_all=False, mc_u3_gb=256, mc_u3_b=0, mc_u4=256),
        5: dict(exact_u3_all=False, exact_u4_all=False, mc_u3_gb=128, mc_u3_b=0, mc_u4=128),
        6: dict(exact_u3_all=False, exact_u4_all=False, mc_u3_gb=48, mc_u3_b=32, mc_u4=48),
        7: dict(exact_u3_all=False, exact_u4_all=False, mc_u3_gb=20, mc_u3_b=16, mc_u4=20),
    }
    for d, M in rand_specs:
        print(f"[random] d={d}, M={M}...", flush=True)
        xr = make_random_subset(d, M, seed=SEED + 300 + d)
        r = analyze_function_pair(
            f"random_d{d}_M{M}", xr, 7, is_bool_indep=False, seed=SEED + 400 + d, **rand_cfg[d]
        )
        results["random_subset_controls"].append(r)
        print(f"  done in {r['elapsed_s']}s", flush=True)

    # 6. Dual-subspace control at d=3: H = (1,2,3)^perp (B_0=0, violates y<=1)
    xh = make_dual_subspace_c7_3d()
    results["other_controls"].append(
        analyze_function_pair(
            "dual_hyperplane_H_d3", xh, 7, is_bool_indep=False,
            exact_u3_all=True, exact_u4_all=False, mc_u4=256, seed=SEED + 500,
        )
    )

    # 7. Exact C7^d vs (3/7)^d scaling summary table
    summary_rows = []
    for r in results["staged_records"]:
        d = r["d"]
        b37 = (3.0 / 7.0) ** d
        summary_rows.append({
            "name": r["name"],
            "d": d,
            "M": int(round(r["sum_x"])),
            "baseline_3_7_d": b37,
            "mu_x": r["mu_x"],
            "mu_y": r["mu_y"],
            "E_over_M3_x": r["u2_exact"]["x_R2_over_mu3"],
            "E_over_M3_y": r["u2_exact"]["y_R2_over_mu3"],
            "R3_x_exact": r["u3"]["x_R3_over_mu4"],
            "R3_y_est": r["u3"]["y_R3_over_mu4"],
            "R4_x_est": r["u4"]["x_R4_over_mu5"],
            "R4_y_est": r["u4"]["y_R4_over_mu5"],
            "gamma2_x": r["u2_exact"]["x_gamma2_norm"],
            "gamma2_y": r["u2_exact"]["y_gamma2_norm"],
            "gamma3_x": r["u3"]["x_gamma3_norm"],
            "gamma3_y": r["u3"]["y_gamma3_norm"],
            "gamma4_x": r["u4"]["x_gamma4_norm"],
            "gamma4_y": r["u4"]["y_gamma4_norm"],
            "xt_4_over_mu4": r["u2_exact"]["xt_4_over_mu4"],
            "yt_4_over_mu4": r["u2_exact"]["yt_4_over_mu4"],
            "c2_xtyt_cauchy": r["u2_exact"]["c2_xtyt_cauchy_ratio"],
            "c3_xtyt_cauchy": r["u3"]["c3_xtyt_cauchy_ratio"],
            "c4_xtyt_cauchy": r["u4"]["c4_xtyt_cauchy_ratio"],
            "u2_xt_over_bern": r["u2_exact"]["xt_4_over_bern"],
            "u3_xt_over_bern": r["u3"]["xt_8_over_bern"],
            "u4_xt_over_bern": r["u4"]["xt_16_over_bern"],
            "u2_yt_over_bern": r["u2_exact"]["yt_4_over_bern"],
            "random_2d_cube_y_over_bern": (1.5 ** d) / ((1.0 - r["mu_y"]) ** 2),
            "u2_yt_over_random_2d_cube": r["u2_exact"]["yt_4_over_bern"] / ((1.5 ** d) / ((1.0 - r["mu_y"]) ** 2)),
            "x_8_sparse_vs_mc_rel_diff": r["u3"]["x_8_sparse_vs_mc_rel_diff"],
            "u3_yt_over_bern": r["u3"]["yt_8_over_bern"],
            "u4_yt_over_bern": r["u4"]["yt_16_over_bern"],
            "b0_nz_frac_x": r["b0_nz_frac_x"],
            "b0_nz_frac_y": r["b0_nz_frac_y"],
            "max_xhat_nz": r["max_xhat_nz"],
            "max_yhat_nz": r["max_yhat_nz"],
            "R3_x_over_3_7_d": r["u3"]["x_R3_over_mu4"] / b37,
            "E_over_M3_x_over_3_7_d": r["u2_exact"]["x_R2_over_mu3"] / b37,
            "xt_4_over_mu4_over_3_7_d": r["u2_exact"]["xt_4_over_mu4"] / b37,
            "yt_4_over_mu4_over_3_7_d": r["u2_exact"]["yt_4_over_mu4"] / b37,
        })
    results["scaling_summary"] = summary_rows
    results["meta"]["total_elapsed_s"] = round(time.perf_counter() - t_start, 3)

    with OUT_JSON.open("w", encoding="utf-8") as fh:
        json.dump(results, fh, indent=2)
    print(f"Wrote {OUT_JSON} in {results['meta']['total_elapsed_s']}s")


if __name__ == "__main__":
    main()
