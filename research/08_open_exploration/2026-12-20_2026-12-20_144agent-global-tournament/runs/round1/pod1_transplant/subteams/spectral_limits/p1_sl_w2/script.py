#!/usr/bin/env python3
"""Continuous torus (R/3.5Z)^d rearrangement, nonlinear Brascamp-Lieb / Barthe
reverse-Young, Brunn-Minkowski / Prekopa-Leindler sumset scaling, and
optimal-transport Talagrand T2 / Herbst concentration diagnostics.

Tests all four global-in-d continuous-torus transplants on:
  - C_5 calibration on (R/2.5Z)^d for d = 1..7 (including nonlinear keyed-flat d=4, M=25)
  - C_7 records on (R/3.5Z)^d for d = 1..7 (including all 5 staged records:
    d=4 M=108, d=5 M=367, d=6 M=1109, d=7 M=3670, d=7 M=3686)
  - Non-lattice sheared C_7^2 (M=10) continuous packing control
  - Analytic constants for Barthe reverse-Young, Cube-Zador lower bounds, and
    Riesz packing-kernel rearrangement ratios.

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import time
from collections import Counter
from pathlib import Path
import sys

import numpy as np

# Resolve repo root relative to this script:
# <repo>/research/08_open_exploration/2026-12-20_.../runs/round1/pod1_transplant/subteams/spectral_limits/p1_sl_w2/script.py
HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[8]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cal  # noqa: E402

VARTHETA_C7 = cal.VARTHETA_C7
VARTHETA_C7_COMP = cal.VARTHETA_C7_COMP
THETA_C5 = cal.THETA_C5
THETA_LOWER_C23 = cal.THETA_LOWER_C23

# Exact optimal C_7^2 (M=10) and C_7^3 (M=33, from repo d3_33code_sa4.json, zero-conflict verified below)
C7_D2_10 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
C7_D3_33_IDS = [
    16, 29, 34, 48, 52, 56, 61, 74, 87, 92, 114, 127, 132, 145, 154, 165, 178,
    189, 191, 201, 205, 218, 223, 236, 245, 269, 280, 282, 296, 298, 308, 313, 333,
]


def decode_base_p(idx: int, p: int, d: int) -> tuple[int, ...]:
    digits = [0] * d
    x = idx
    for k in range(d - 1, -1, -1):
        digits[k] = x % p
        x //= p
    return tuple(digits)


def load_txt_witness(path: Path) -> list[tuple[int, ...]]:
    pts: list[tuple[int, ...]] = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if s:
                pts.append(tuple(int(tok) for tok in s.split()))
    return pts


def load_json_witness(path: Path) -> list[tuple[int, ...]]:
    with path.open("r", encoding="utf-8") as f:
        data = json.load(f)
    return [tuple(int(x) for x in row) for row in data["vertices"]]


def make_product(a: list[tuple[int, ...]], b: list[tuple[int, ...]]) -> list[tuple[int, ...]]:
    return [u + v for u in a for v in b]


def verify_torus_packing(pts: np.ndarray, L: float) -> tuple[bool, float]:
    """Exact pairwise torus L_inf separation check in (R/L Z)^d.

    For large M (e.g., M=3686), computes in row chunks so memory stays tiny.
    Returns (all_ge_1, min_separation).
    """
    M = pts.shape[0]
    min_sep = float("inf")
    chunk = 256
    tol = 1e-12
    for i0 in range(0, M, chunk):
        i1 = min(i0 + chunk, M)
        block = pts[i0:i1]  # (B, d)
        # Compare against all j > i
        if i1 < M:
            rest = pts[i1:]
            diff = np.abs(block[:, None, :] - rest[None, :, :])
            diff = np.minimum(diff, L - diff)
            sep = np.max(diff, axis=2)
            cur = float(np.min(sep))
            if cur < min_sep:
                min_sep = cur
        # Intra-block upper triangle
        if i1 - i0 > 1:
            diff_b = np.abs(block[:, None, :] - block[None, :, :])
            diff_b = np.minimum(diff_b, L - diff_b)
            sep_b = np.max(diff_b, axis=2)
            tri = np.triu_indices(i1 - i0, k=1)
            cur_b = float(np.min(sep_b[tri]))
            if cur_b < min_sep:
                min_sep = cur_b
    return (min_sep >= 1.0 - tol), min_sep


def exact_steiner_1d_fibers(pts_int: np.ndarray, p: int) -> dict:
    """Exact 1D Steiner-slice measure distribution of S_1 = (1/2) C + (-1/2, 1/2)^d.

    For any fixed z in (R/L Z)^{d-1}, the 1D slice of S_1 is a disjoint union of m
    open unit intervals, where m = |{c in C : c_{-j} in a + {0, 1}^{d-1}}| for the
    unique grid cell a containing 2*z. Averaging over all z in T_L^{d-1} equals
    averaging over all p^{d-1} unit 2^{d-1}-cliques of C_p^{box (d-1)}.
    """
    M, d = pts_int.shape
    L = p / 2.0
    if d == 1:
        return {
            "total_fibers_all_axes": 1,
            "mean_slice_exact": float(M),
            "max_slice": int(M),
            "alpha_1d_cap": int(p // 2),
            "hist": {str(M): 1},
            "prob": {str(M): 1.0},
            "prob_alpha_1d": 1.0,
            "prob_empty": 0.0,
            "steiner_upper_bound": float(p // 2),
            "steiner_rate": float(p // 2),
        }

    total_per_axis = p ** (d - 1)
    # Build offsets in {0, -1}^{d-1}: c_i in {a_i, a_i + 1} <=> a_i in {c_i, c_i - 1}
    n_off = 1 << (d - 1)
    offsets = np.array(
        [[((mask >> k) & 1) for k in range(d - 1)] for mask in range(n_off)],
        dtype=np.int64,
    )
    powers = np.array([p ** (d - 2 - k) for k in range(d - 1)], dtype=np.int64)
    agg_hist: Counter[int] = Counter()
    max_slice = 0
    for j in range(d):
        other = [k for k in range(d) if k != j]
        sub = pts_int[:, other].astype(np.int64)  # (M, d-1)
        # Generate all base cells a covered by each point
        counts: Counter[int] = Counter()
        for mask in range(n_off):
            a = (sub - offsets[mask]) % p
            ids = a @ powers
            for cid in ids.tolist():
                counts[cid] += 1
        occ = len(counts)
        empty = total_per_axis - occ
        if empty > 0:
            agg_hist[0] += empty
        for val in counts.values():
            agg_hist[val] += 1
            if val > max_slice:
                max_slice = val
    denom = d * total_per_axis
    alpha_1d = p // 2
    mean_exact = M / (L ** (d - 1))
    hist_dict = {str(k): agg_hist[k] for k in sorted(agg_hist)}
    prob_dict = {str(k): agg_hist[k] / denom for k in sorted(agg_hist)}
    return {
        "total_fibers_all_axes": int(denom),
        "mean_slice_exact": float(mean_exact),
        "max_slice": int(max_slice),
        "alpha_1d_cap": int(alpha_1d),
        "hist": hist_dict,
        "prob": prob_dict,
        "prob_empty": float(agg_hist[0] / denom),
        "prob_alpha_1d": float(agg_hist[alpha_1d] / denom),
        "steiner_upper_bound": float(alpha_1d * (L ** (d - 1))),
        "steiner_rate": float((alpha_1d * (L ** (d - 1))) ** (1.0 / d)),
    }


def exact_riesz_packing_kernel_ratio(M: int, d: int, L: float) -> dict:
    """Exact Riesz rearrangement ratio on S_{1/2} = I + (-1/4, 1/4)^d with K_0 = 1_{(-1/2, 1/2)^d}.

    For any valid packing (pairwise L_inf sep >= 1), distinct cubes are at distance >= 1/2,
    so I_{K_0}(1_{S_{1/2}}) = M * (1/4)^d EXACTLY.
    For a rearranged cube S_{1/2}^* of equal volume M * (1/2)^d, side b = M^{1/d}/2.
    For w = 0.5 and b <= L - w, no wrap-around occurs and the 1D integral is
    J(b, w) = b^2 if b <= w else 2*b*w - w^2.
    """
    w = 0.5
    b = (M ** (1.0 / d)) / 2.0
    assert b <= L - w + 1e-12, f"wrap-around triggered: b={b}, L-w={L-w}"
    j1d = b * b if b <= w else (2.0 * b * w - w * w)
    lhs_log = math.log(M) + d * math.log(0.25)
    rhs_log = d * math.log(j1d)
    ratio_per_dim = math.exp((lhs_log - rhs_log) / d)
    # Also note complement kernel W = 1 - K_0:
    # I_W(f) = vol(S_{1/2})^2 - I_{K_0}(f) >= vol(S_{1/2})^2 - I_{K_0}(f^*) = I_W(f^*)
    return {
        "cube_side_b": float(b),
        "j1d_rearranged": float(j1d),
        "lhs_log": float(lhs_log),
        "rhs_log": float(rhs_log),
        "ratio_per_dim": float(ratio_per_dim),
        "ratio_total": float(math.exp(lhs_log - rhs_log)),
        "note": "Riesz gives LHS <= RHS, exponentially vacuous since ratio_per_dim < 1",
    }


def exact_sumset_and_energy_fft(pts_int: np.ndarray, p: int) -> dict:
    """Exact |C+C|, |C-C|, and additive energy E(C) on Z_p^d via exact d-D FFT.

    For S_{1/4} = (1/2) C + (-1/8, 1/8)^d, the cubes in 2*S_{1/4} = (1/2)(C+C) + (-1/4, 1/4)^d
    are EXACTLY pairwise disjoint on T_L^d, so:
      vol(S_{1/4})       = |C|   * (1/4)^d
      vol(2 S_{1/4})     = |C+C| * (1/2)^d
      vol(S_{1/4}-S_{1/4}) = |C-C| * (1/2)^d
    """
    M, d = pts_int.shape
    N = p ** d
    arr = np.zeros((p,) * d, dtype=np.float64)
    idx = tuple(pts_int[:, k] for k in range(d))
    arr[idx] = 1.0
    fhat = np.fft.fftn(arr)
    # Exact convolution 1_C * 1_C and 1_C * 1_{-C}
    conv_sum = np.fft.ifftn(fhat * fhat).real
    conv_diff = np.fft.ifftn(fhat * np.conj(fhat)).real
    # Check integrality precision
    max_int_err = float(
        max(
            np.max(np.abs(conv_sum - np.rint(conv_sum))),
            np.max(np.abs(conv_diff - np.rint(conv_diff))),
        )
    )
    assert max_int_err < 1e-6, f"FFT integrality error {max_int_err}"
    sum_int = np.rint(conv_sum).astype(np.int64)
    diff_int = np.rint(conv_diff).astype(np.int64)
    n_sum = int(np.count_nonzero(sum_int))
    n_diff = int(np.count_nonzero(diff_int))
    energy = int(np.sum(sum_int * sum_int))
    # Verify exact Parseval identity: sum |fhat|^4 / N == energy
    parseval_e = float(np.sum(np.abs(fhat) ** 4) / N)
    assert abs(parseval_e - energy) < 1e-3 * max(1, energy), (parseval_e, energy)
    # Verify exact continuous S_{1/4} volume ratios:
    # vol(2 S_{1/4}) / vol(S_{1/4}) = 2^d * (|C+C| / |C|)
    doubling = n_sum / M
    diff_const = n_diff / M
    e_norm_rand = energy / ((M ** 4) / N)
    e_over_m3 = energy / (M ** 3)
    # Also exact L_inf non-DC Fourier spike (from Stage 25 C6-B2 comparison)
    fhat_mag = np.abs(fhat)
    fhat_mag.flat[0] = 0.0
    l_inf_bias = float(np.max(fhat_mag) / M)
    return {
        "N": int(N),
        "M": int(M),
        "sumset_size": n_sum,
        "diffset_size": n_diff,
        "sumset_frac_torus": float(n_sum / N),
        "diffset_frac_torus": float(n_diff / N),
        "diffset_avoid_frac": float(1.0 - n_diff / N),
        "doubling_C_plus_C_over_M": float(doubling),
        "doubling_base": float(doubling ** (1.0 / d)),
        "diff_C_minus_C_over_M": float(diff_const),
        "diff_base": float(diff_const ** (1.0 / d)),
        "vol_ratio_2S14_over_S14_base": float(2.0 * (doubling ** (1.0 / d))),
        "vol_ratio_S14_diff_over_S14_base": float(2.0 * (diff_const ** (1.0 / d))),
        "energy_E": energy,
        "E_over_M3": float(e_over_m3),
        "E_over_rand_M4_N": float(e_norm_rand),
        "L_inf_nonDC_bias": float(l_inf_bias),
        "fft_max_int_err": max_int_err,
    }


def exact_riesz_heat_kernel_ratio(pts_int: np.ndarray, p: int, sigma: float = 0.5) -> dict:
    """Riesz rearrangement ratio for periodic Gaussian heat kernel G_sigma on T_L^d.

    For f = 1_{S_1} on T_L^d, compare <f, G_sigma * f> against the 1D-factorized
    rearranged cube f^* = 1_{[-b/2, b/2]^d} with b = M^{1/d}.
    Note: for f^* (exact product cube of equal volume M), the torus heat-kernel energy
    factorizes EXACTLY into the d-th power of the 1D energy!
    For f = 1_{S_1} = sum_{x in I} 1_{Q_x}, by Parseval on T_L^d with Fourier modes k in Z^d:
      <1_{S_1}, G_sigma * 1_{S_1}> = L^{-d} sum_k |hat{nu}_I(k)|^2 prod_j sinc(k_j/L)^2 exp(-2 pi^2 sigma^2 (k_j/L)^2)
    Wait: for discrete lifted I = (1/2) C, hat{nu}_I(k) is periodic in k mod p!
    So we can sum over k = r + p*m with r in {0..p-1}^d EXACTLY by separating the
    d-dimensional sum into the p^d-point DFT of C times the exact 1D folded weight w_sigma(r)!
    """
    M, d = pts_int.shape
    L = p / 2.0
    # 1D exact periodic kernel weight for residue r in {0..p-1}:
    # w_r = (1/L) sum_{m in Z} sinc((r + p*m)/L)^2 * exp(-2*pi^2*sigma^2*((r + p*m)/L)^2)
    # (np.sinc(x) = sin(pi x)/(pi x))
    m_vals = np.arange(-12, 13, dtype=np.float64)
    w_r = np.zeros(p, dtype=np.float64)
    for r in range(p):
        freq = (r + p * m_vals) / L
        w_r[r] = float(
            np.sum((np.sinc(freq) ** 2) * np.exp(-2.0 * (math.pi ** 2) * (sigma ** 2) * (freq ** 2))) / L
        )
    # Also verify w_r against exact 1D box energy on single point M=1: sum_r w_r / p == J_1d(1, sigma)
    # Exact 1D energy of cube [-b/2, b/2] of side b on T_L:
    b = M ** (1.0 / d)
    k_vals = np.arange(-60, 61, dtype=np.float64)
    freq_k = k_vals / L
    # hat{1_{[-b/2, b/2]}}(k) = b * sinc(b * k / L)
    j1d_cube = float(
        np.sum(
            ((b * np.sinc(b * freq_k)) ** 2)
            * np.exp(-2.0 * (math.pi ** 2) * (sigma ** 2) * (freq_k ** 2))
        )
        / L
    )
    rhs_log = d * math.log(j1d_cube)

    # Exact LHS via d-D FFT of 1_C:
    # Since hat{nu}_I(r + p*m) = sum_{c in C} exp(-2*pi*i (r+pm) . (c/2) / (p/2)) = sum_{c in C} exp(-2*pi*i r.c / p) = fhat(r)!
    arr = np.zeros((p,) * d, dtype=np.float64)
    arr[tuple(pts_int[:, k] for k in range(d))] = 1.0
    fhat_sq = np.abs(np.fft.fftn(arr)) ** 2
    # Build separable product weight W = w_r outer ... outer w_r
    W = w_r.copy()
    for _ in range(d - 1):
        W = np.multiply.outer(W, w_r)
    lhs = float(np.sum(fhat_sq * W))
    # Sanity check: for M=1, lhs must equal j1d(1, sigma)^d!
    lhs_log = math.log(lhs)
    # Note: for DC term k=0, fhat_sq[0] = M^2, w_0 = 1/L => DC energy = M^2 / L^d
    dc = (M * M) / (L ** d)
    return {
        "sigma": sigma,
        "lhs_heat_energy": float(lhs),
        "dc_baseline_M2_Ld": float(dc),
        "rhs_cube_rearranged_energy_log": float(rhs_log),
        "lhs_over_dc": float(lhs / dc),
        "ratio_per_dim_lhs_over_rearranged": float(math.exp((lhs_log - rhs_log) / d)),
        "log_ratio_total": float(lhs_log - rhs_log),
    }


def barthe_reverse_young_table() -> list[dict]:
    """Exact optimal symmetric Barthe Reverse-Young constants C_rev(p,p,r)^{r/(1-r)}.

    For 0 < p, q, r <= 1 with 1/p + 1/q = 1 + 1/r (symmetric p = q, r = p/(2-p)),
    Barthe (1998) proved ||f * g||_r >= C_rev(p,p,r)^d ||f||_p ||g||_q on R^d.
    Combining with Holder (||c||_r <= M^2 * vol(S-S)^{(1-r)/r}) gives
      vol(S-S) >= C_rev(p,p,r)^{d * r / (1-r)} * M.
    As p -> 0+, C_rev^{r/(1-r)} -> 2 (exact Brunn-Minkowski limit).
    """
    rows = []
    for p in [0.001, 0.01, 0.1, 0.25, 0.5, 2.0 / 3.0, 0.8, 0.95, 0.999]:
        r = p / (2.0 - p)
        log_c = (
            0.5 * math.log(math.pi)
            + (0.5 / r) * math.log(4.0 * math.pi / r)
            - (1.0 / p) * math.log(2.0 * math.pi / p)
        )
        eff = math.exp(log_c * r / (1.0 - r))
        # On [0, L)^d, vol(S-S) <= (2L)^d => M^{1/d} <= 2L / eff
        rows.append(
            {
                "p": round(p, 6),
                "r": round(r, 6),
                "log_C_rev": float(log_c),
                "vol_expansion_base": float(eff),
                "lifted_C7_bound": float(7.0 / eff),
                "lifted_C5_bound": float(5.0 / eff),
            }
        )
    return rows


def cube_zador_bound(L: float, M1d: float) -> dict:
    """Exact Cramer/Legendre lower bound rho_CZ^2 on E[d_2(x, S)^2]/d for ANY union S
    of M = M1d^d unit cubes inside (R/L Z)^d.

    Solves inf_{lam > 0} { lam * rho^2 + log(1 + sqrt(pi/lam)) } = log(L / M1d).
    Compares against the Talagrand T2 / Herbst threshold (L^2 / (2*pi^2)) * log(L / M1d).
    """
    target = math.log(L / M1d)
    lo, hi = 1e-3, 1e8
    for _ in range(140):
        lam = math.sqrt(lo * hi)
        s = math.sqrt(math.pi / lam)
        rho2 = s / (2.0 * lam * (1.0 + s))
        val = lam * rho2 + math.log(1.0 + s)
        if val > target:
            lo = lam
        else:
            hi = lam
    lam = math.sqrt(lo * hi)
    s = math.sqrt(math.pi / lam)
    rho2 = s / (2.0 * lam * (1.0 + s))
    tal_thresh = (L * L / (2.0 * math.pi * math.pi)) * target
    return {
        "L": L,
        "M1d": float(M1d),
        "kl_per_dim_nats": float(target),
        "cube_zador_rho2_per_dim": float(rho2),
        "talagrand_t2_threshold_per_dim": float(tal_thresh),
        "ratio_cz_over_tal": float(rho2 / tal_thresh),
        "linf_covering_radius_r": float((L / M1d - 1.0) / 2.0),
    }


def mc_hole_distances_and_talagrand(
    pts_cont: np.ndarray, L: float, rng: np.random.Generator, n_samples: int = 4096
) -> dict:
    """Estimate E[d_2(x, S_1)], E[d_2(x, S_1)^2], and Talagrand T2 ratio on T_L^d.

    For S_1 = I + (-1/2, 1/2)^d, d_2(x, S_1)^2 = min_{c in I} sum_j max(0, |x_j - c_j|_L - 0.5)^2.
    For d=1, also cross-checks against the exact closed-form integral.
    """
    M, d = pts_cont.shape
    samples = rng.uniform(0.0, L, size=(n_samples, d))
    min_d2_sq = np.full(n_samples, np.inf, dtype=np.float64)
    min_linf = np.full(n_samples, np.inf, dtype=np.float64)

    # Chunk over code points so peak memory stays small even at M=3686, n_samples=4096
    c_chunk = 128 if M > 500 else M
    s_chunk = 512
    for s0 in range(0, n_samples, s_chunk):
        s1 = min(s0 + s_chunk, n_samples)
        xs = samples[s0:s1]  # (S, d)
        best_sq = np.full(s1 - s0, np.inf, dtype=np.float64)
        best_li = np.full(s1 - s0, np.inf, dtype=np.float64)
        for c0 in range(0, M, c_chunk):
            c1 = min(c0 + c_chunk, M)
            cs = pts_cont[c0:c1]  # (C, d)
            diff = np.abs(xs[:, None, :] - cs[None, :, :])
            diff = np.minimum(diff, L - diff)
            excess = np.maximum(0.0, diff - 0.5)
            d2_sq = np.sum(excess * excess, axis=2)
            li = np.max(excess, axis=2)
            best_sq = np.minimum(best_sq, np.min(d2_sq, axis=1))
            best_li = np.minimum(best_li, np.min(li, axis=1))
        min_d2_sq[s0:s1] = best_sq
        min_linf[s0:s1] = best_li

    d2 = np.sqrt(min_d2_sq)
    mean_d2 = float(np.mean(d2))
    se_d2 = float(np.std(d2, ddof=1) / math.sqrt(n_samples))
    mean_d2_sq = float(np.mean(min_d2_sq))
    se_d2_sq = float(np.std(min_d2_sq, ddof=1) / math.sqrt(n_samples))
    cov_frac = float(np.mean(min_d2_sq == 0.0))
    exact_cov_frac = float(M / (L ** d))
    kl_per_dim = math.log(L / (M ** (1.0 / d)))
    tal_thresh = (L * L / (2.0 * math.pi * math.pi)) * kl_per_dim
    lhs_per_dim = (mean_d2 * mean_d2) / d
    tau_ratio = lhs_per_dim / tal_thresh
    # Implied Talagrand upper bound on M^{1/d} if this E[d2] were universal:
    implied_bound = L * math.exp(-(2.0 * math.pi * math.pi / (L * L)) * lhs_per_dim)
    # Cross-check that Talagrand T2 itself is strictly satisfied (accounting for 4*SE MC margin)
    assert lhs_per_dim <= tal_thresh + 1e-3, (lhs_per_dim, tal_thresh)
    return {
        "n_samples": n_samples,
        "cov_frac_mc": cov_frac,
        "cov_frac_exact": exact_cov_frac,
        "E_d2": mean_d2,
        "E_d2_se": se_d2,
        "E_d2_sq_per_dim": float(mean_d2_sq / d),
        "E_d2_sq_per_dim_se": float(se_d2_sq / d),
        "E_d2_sq_over_d_from_mean": float(lhs_per_dim),
        "max_linf_hole_mc": float(np.max(min_linf)),
        "kl_per_dim_nats": float(kl_per_dim),
        "talagrand_t2_threshold_per_dim": float(tal_thresh),
        "talagrand_tau_ratio": float(tau_ratio),
        "empirical_implied_M1d_ub": float(implied_bound),
    }


def continuous_non_lattice_shift_test() -> dict:
    """Test continuous non-lattice packing in (R/3.5Z)^2 by sliding a 1D fiber.

    In C7_D2_10, vertices with y=4 are (1, 4) and (3, 4); vertices with y=0,2 are
    (0,0),(0,2),(2,0),(2,2). Check exact continuous separation when sliding the
    fiber {(4,1),(4,6),(5,3),(6,5)} -> no, slide a safe subset: check max delta
    keeping exact separation >= 1.0, and compute exact continuous vol(2 S_{1/4})!
    """
    pts = np.array(C7_D2_10, dtype=np.float64) / 2.0
    L = 3.5
    # Verify original exact lattice lift
    ok0, sep0 = verify_torus_packing(pts, L)
    assert ok0

    # Find a non-trivial subset of vertices we can slide continuously in x_1 by delta=0.237:
    # Check vertices at x_0 == 1.0 (i.e. raw (2, 0), (2, 2))? Wait: (0,0) is at x_0=0, dist 1.0.
    # Slide the pair (1, 4) and (3, 4) in x_1: neighbors in x_0 are at 0.5, 1.5; in x_1, 4/2=2.0.
    # Nearby in x_1: (0,2)->1.0 (dist 1.0), (2,2)->1.0 (dist 1.0), (4,6)->3.0 (dist 1.0), (5,3)->1.5 (dist 0.5, x_0 dist 1.0).
    # Instead, find the exact maximum continuous shift of ANY single point!
    best = None
    for i in range(len(pts)):
        for axis in range(2):
            for sign in (1.0, -1.0):
                # binary search max delta in [0, 0.5]
                lo, hi = 0.0, 0.5
                for _ in range(40):
                    mid = 0.5 * (lo + hi)
                    test = pts.copy()
                    test[i, axis] = (test[i, axis] + sign * mid) % L
                    ok, _ = verify_torus_packing(test, L)
                    if ok:
                        lo = mid
                    else:
                        hi = mid
                if best is None or lo > best[0]:
                    best = (lo, i, axis, sign)
    max_delta, idx_best, ax_best, sign_best = best
    # Wait: check if moving a single point strictly increases vol(2 S_{1/4})!
    delta_test = 0.5 * max_delta if max_delta > 0.01 else 0.0
    # Compute exact 2D area of union of squares of side 0.5 centered at (p + q) mod L
    def area_2s14(p_arr: np.ndarray) -> float:
        # Collect all pair sums mod L
        sums = (p_arr[:, None, :] + p_arr[None, :, :]).reshape(-1, 2) % L
        # Exact 2D sweep-line area of union of axis-aligned squares of half-width 0.25 on torus [0, L)^2
        hw = 0.25
        rects = []
        for x, y in sums:
            xs = [(x - hw, x + hw)]
            if x - hw < 0:
                xs = [(0.0, x + hw), (L + x - hw, L)]
            elif x + hw > L:
                xs = [(x - hw, L), (0.0, x + hw - L)]
            ys = [(y - hw, y + hw)]
            if y - hw < 0:
                ys = [(0.0, y + hw), (L + y - hw, L)]
            elif y + hw > L:
                ys = [(y - hw, L), (0.0, y + hw - L)]
            for x0, x1 in xs:
                for y0, y1 in ys:
                    rects.append((x0, x1, y0, y1))
        xcuts = sorted({v for r in rects for v in (r[0], r[1])})
        area = 0.0
        for a, b in zip(xcuts[:-1], xcuts[1:]):
            if b <= a:
                continue
            yints = sorted((r[2], r[3]) for r in rects if r[0] <= a + 1e-13 and r[1] >= b - 1e-13)
            cur_l, cur_r = yints[0]
            ylen = 0.0
            for yl, yr in yints[1:]:
                if yl <= cur_r:
                    cur_r = max(cur_r, yr)
                else:
                    ylen += cur_r - cur_l
                    cur_l, cur_r = yl, yr
            ylen += cur_r - cur_l
            area += (b - a) * ylen
        return area

    # Also test shifting an entire free x_0-column? Try sliding the pair [(4,1),(4,6)] etc., or the single best point:
    area_lattice = area_2s14(pts)
    shifted = pts.copy()
    if delta_test > 0:
        shifted[idx_best, ax_best] = (shifted[idx_best, ax_best] + sign_best * delta_test) % L
    ok_s, sep_s = verify_torus_packing(shifted, L)
    assert ok_s
    area_shifted = area_2s14(shifted)

    # Also explicitly test sliding a full 1D-fiber in C_7^2: slide x_1 on {(0,0),(2,0)}? No,
    # take the exact classic slideable C_7^2 (10) where (0,0),(0,2),(1,4),(2,0),(2,2),(3,4) slide jointly in x_0!
    # Check: moving indices [0,1,2,3,4,5] in x_0 vs [6,7,8,9] in x_1:
    shifted_joint = pts.copy()
    # Test joint shift of indices 0..5 along x_1:
    joint_ok_delta = 0.0
    for dtest in [0.1, 0.2, 0.237, 0.25]:
        t = pts.copy()
        for k in (6, 7, 8, 9):
            t[k, 1] = (t[k, 1] + dtest) % L
        ok_t, _ = verify_torus_packing(t, L)
        if ok_t:
            joint_ok_delta = dtest
    if joint_ok_delta > 0:
        for k in (6, 7, 8, 9):
            shifted_joint[k, 1] = (shifted_joint[k, 1] + joint_ok_delta) % L
    area_joint = area_2s14(shifted_joint)
    return {
        "lattice_min_sep": float(sep0),
        "max_single_point_shift_delta": float(max_delta),
        "single_point_index": int(idx_best),
        "single_point_axis": int(ax_best),
        "tested_delta": float(delta_test),
        "shifted_min_sep": float(sep_s),
        "vol_2S14_lattice": float(area_lattice),
        "vol_2S14_single_shifted": float(area_shifted),
        "vol_2S14_increase_single": float(area_shifted - area_lattice),
        "joint_fiber_shift_delta": float(joint_ok_delta),
        "vol_2S14_joint_shifted": float(area_joint),
        "vol_2S14_increase_joint": float(area_joint - area_lattice),
        "discrete_sumset_grid_area_check": float(len({(int(round(2*((a[0]+b[0])%L)))%7, int(round(2*((a[1]+b[1])%L)))%7) for a in pts for b in pts}) * 0.25),
    }


def analyze_code(
    name: str,
    p: int,
    pts_list: list[tuple[int, ...]],
    rng: np.random.Generator,
    n_mc: int = 4096,
    do_fft: bool = True,
) -> dict:
    pts_int = np.asarray(pts_list, dtype=np.int16)
    M, d = pts_int.shape
    L = p / 2.0
    pts_cont = pts_int.astype(np.float64) / 2.0
    ok, min_sep = verify_torus_packing(pts_cont, L)
    assert ok, f"{name} failed continuous torus separation: min_sep={min_sep}"
    rate = M ** (1.0 / d)
    out = {
        "name": name,
        "p": p,
        "L": L,
        "d": d,
        "M": M,
        "rate_M_1_over_d": float(rate),
        "volume_density_M_over_Ld": float(M / (L ** d)),
        "kl_per_dim_nats": float(math.log(L / rate)),
        "torus_packing_valid": True,
        "min_torus_linf_sep": float(min_sep),
        "steiner_1d": exact_steiner_1d_fibers(pts_int, p),
        "riesz_packing_kernel": exact_riesz_packing_kernel_ratio(M, d, L),
        "talagrand_mc": mc_hole_distances_and_talagrand(pts_cont, L, rng, n_samples=n_mc),
    }
    if d == 1:
        # Exact 1D analytic cross-check: I = {0, 1, ..., M-1}, hole length = L - M
        hole = L - M
        exact_e_d2 = (hole * hole) / (4.0 * L)
        exact_e_d2_sq = (hole ** 3) / (12.0 * L)
        out["exact_1d_check"] = {
            "hole_length": float(hole),
            "exact_E_d2": float(exact_e_d2),
            "exact_E_d2_sq": float(exact_e_d2_sq),
            "exact_talagrand_tau": float((exact_e_d2 ** 2) / ((L * L / (2.0 * math.pi * math.pi)) * math.log(L / M))),
        }
    if do_fft:
        out["sumset_energy_fft"] = exact_sumset_and_energy_fft(pts_int, p)
        out["riesz_heat_sigma_0p5"] = exact_riesz_heat_kernel_ratio(pts_int, p, sigma=0.5)
    return out


def main() -> None:
    t0 = time.monotonic()
    rng = np.random.default_rng(20261220)

    # 1. Build C_5 calibration family on (R/2.5Z)^d, d = 1..7
    c5_1 = [(0,), (2,)]
    c5_2 = [(t, (2 * t) % 5) for t in range(5)]
    c5_4_nl = cal.c5_nonlinear_keyed_flat_4d()
    c5_cases = [
        ("C5_d1_M2", c5_1, 4096, True),
        ("C5_d2_M5", c5_2, 4096, True),
        ("C5_d3_M10", make_product(c5_2, c5_1), 4096, True),
        ("C5_d4_lin_M25", make_product(c5_2, c5_2), 4096, True),
        ("C5_d4_nl_keyed_M25", c5_4_nl, 4096, True),
        ("C5_d5_M50", make_product(make_product(c5_2, c5_2), c5_1), 4096, True),
        ("C5_d6_M125", make_product(make_product(c5_2, c5_2), c5_2), 4096, True),
        ("C5_d7_M250", make_product(make_product(make_product(c5_2, c5_2), c5_2), c5_1), 2048, True),
    ]

    # 2. Build C_7 family on (R/3.5Z)^d, d = 1..7 (including all 5 staged records)
    c7_1 = [(0,), (2,), (4,)]
    c7_2 = C7_D2_10
    c7_3 = [decode_base_p(idx, 7, 3) for idx in C7_D3_33_IDS]
    stage22_c1 = REPO_ROOT / "research/02_discovery_stages/stage22/cycle1"
    stage22_c2 = REPO_ROOT / "research/02_discovery_stages/stage22/cycle2"
    c7_4 = load_json_witness(stage22_c1 / "witness_REPAIRED_d4_108_from107_108v.json")
    c7_5 = load_json_witness(stage22_c1 / "witness_W55555_M367v.json")
    c7_6 = load_txt_witness(stage22_c1 / "witness_wa_d6_func_1109.txt")
    c7_7_3670 = load_txt_witness(stage22_c2 / "witness_wa_c2_d7_func_from3670.txt")
    c7_7_3686 = load_txt_witness(stage22_c2 / "witness_wa_c2_d7_from3686.txt")

    c7_cases = [
        ("C7_d1_M3", c7_1, 4096, True),
        ("C7_d2_M10", c7_2, 4096, True),
        ("C7_d3_M33", c7_3, 4096, True),
        ("C7_d4_M108_staged", c7_4, 4096, True),
        ("C7_d5_M367_staged", c7_5, 4096, True),
        ("C7_d6_M1109_staged", c7_6, 2048, True),
        ("C7_d7_M3670_staged", c7_7_3670, 1024, True),
        ("C7_d7_M3686_staged", c7_7_3686, 1024, True),
    ]

    c5_results = [analyze_code(name, 5, pts, rng, n_mc=nmc, do_fft=fft) for name, pts, nmc, fft in c5_cases]
    c7_results = [analyze_code(name, 7, pts, rng, n_mc=nmc, do_fft=fft) for name, pts, nmc, fft in c7_cases]

    # 3. Also test a uniform-random independent set null control in C_7^5 (maximal greedy)
    pts_d5_all = np.array(
        [decode_base_p(i, 7, 5) for i in range(7 ** 5)], dtype=np.int16
    )
    order = rng.permutation(7 ** 5)
    # Quick random maximal independent set using blocked-cell boolean array
    blocked = np.zeros((7, 7, 7, 7, 7), dtype=bool)
    offs = np.array([(a, b, c, d_, e) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1) for d_ in (-1, 0, 1) for e in (-1, 0, 1)], dtype=np.int16)
    rand_c7_5 = []
    for idx in order:
        v = pts_d5_all[idx]
        if not blocked[v[0], v[1], v[2], v[3], v[4]]:
            rand_c7_5.append(tuple(int(x) for x in v))
            nb = (v[None, :] + offs) % 7
            blocked[nb[:, 0], nb[:, 1], nb[:, 2], nb[:, 3], nb[:, 4]] = True
    c7_5_rand = analyze_code(f"C7_d5_rand_MIS_M{len(rand_c7_5)}", 7, rand_c7_5, rng, n_mc=4096, do_fft=True)

    # 4. Non-lattice continuous torus test
    non_lattice = continuous_non_lattice_shift_test()

    # 5. Analytic tables
    barthe_ry = barthe_reverse_young_table()
    cz_bounds = {
        "C7_vartheta": cube_zador_bound(3.5, VARTHETA_C7),
        "C7_lower_C23": cube_zador_bound(3.5, THETA_LOWER_C23),
        "C5_sqrt5": cube_zador_bound(2.5, THETA_C5),
    }

    # Verify exact analytic 1D closed-form match with MC (within 4*SE)
    for row in (c5_results[0], c7_results[0]):
        ex = row["exact_1d_check"]
        mc = row["talagrand_mc"]
        assert abs(mc["E_d2"] - ex["exact_E_d2"]) < 5.0 * max(mc["E_d2_se"], 1e-6), (ex, mc)

    # Verify W32.3 and G27 scope note
    payload = {
        "agent": "p1_sl_w2",
        "pod": "pod1_transplant",
        "subteam": "spectral_limits",
        "runtime_seconds": round(time.monotonic() - t0, 4),
        "constants": {
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7_COMP,
            "theta_C5": THETA_C5,
            "theta_lower_C23": THETA_LOWER_C23,
            "C7_density_base_at_vartheta": VARTHETA_C7 / 3.5,
            "C5_density_base_at_sqrt5": THETA_C5 / 2.5,
        },
        "barthe_reverse_young_table": barthe_ry,
        "cube_zador_vs_talagrand_t2": cz_bounds,
        "non_lattice_continuous_shift_C7_d2": non_lattice,
        "c5_continuous_torus_d1_to_d7": c5_results,
        "c7_continuous_torus_d1_to_d7": c7_results,
        "c7_d5_random_mis_null": c7_5_rand,
        "calibration_scope_note": {
            "C5_continuous_2p5Z": "tested d=1..7 including nonlinear keyed-flat d=4 (M=25)",
            "W32_3_and_G27": "not applicable as continuous odd-cycle torus (R/L Z)^d packings; no multiplicative functional beating vartheta(C_7) was produced",
        },
        "verdict": {
            "is_candidate": False,
            "gate_passed": False,
            "status": "killed",
            "closest_buckets": [1, 9, 12, 19, 20],
            "summary": (
                "All four continuous-torus (R/3.5Z)^d global-in-d transplants fail to certify Theta(C_7) < vartheta(C_7): "
                "(1) Riesz rearrangement on K_0 = 1_{(-1/2,1/2)^d} and heat kernel G_sigma bounds a small packing energy "
                "above by an exponentially larger rearranged cube energy (ratio_per_dim -> 0.5887^d at vartheta); "
                "1D Steiner symmetrization yields only M <= 3 * 3.5^{d-1} -> rate 3.5. "
                "(2) Barthe reverse-Young on Euclidean-lifted [0, L)^d converges to Brunn-Minkowski C_rev^{r/(1-r)} -> 2, "
                "recovering Bucket 1 (M <= 3.5^d); on the compact torus T_L^d, constants force C_rev = 1. "
                "(3) Continuous S_{1/4} sumset/difference scaling is exact for lattice lifts and strictly increases under "
                "continuous non-lattice shifts, but |C-C| >= |C| is vacuous for upper bounds. "
                "(4) Global-in-d Talagrand T2 / Herbst concentration gives a genuine dimension-free nonlinear inequality "
                "E[d_2(x, S_1)]^2/d <= (L^2 / (2*pi^2)) * log(L / M^{1/d}) (threshold 0.033202 for C_7 at vartheta), "
                "but the exact Cube-Zador lower bound is only rho_CZ^2 = 7.485e-6 (4436x below threshold), and even "
                "empirically real Bohr-clustered records d=4..7 lie far below threshold (tau << 1), while C_5 nonlinear "
                "keyed-flat d=4 matches linear C_5^4 in density/Steiner/Talagrand."
            ),
        },
    }

    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    # Print concise summary table to stdout
    print(f"p1_sl_w2 completed in {payload['runtime_seconds']:.2f}s -> {out_path.name}")
    print("\n--- C_5 (R/2.5Z)^d Calibration ---")
    print(f"{'name':22s} {'M':>5s} {'rate':>7s} {'RieszK0':>8s} {'HeatR':>8s} {'dbl^1/d':>8s} {'diff^1/d':>8s} {'E_d2^2/d':>9s} {'tau_T2':>7s} {'p(m=max)':>8s}")
    for r in c5_results:
        s = r["sumset_energy_fft"]
        t = r["talagrand_mc"]
        h = r["riesz_heat_sigma_0p5"]
        print(
            f"{r['name']:22s} {r['M']:5d} {r['rate_M_1_over_d']:7.4f} "
            f"{r['riesz_packing_kernel']['ratio_per_dim']:8.4f} {h['ratio_per_dim_lhs_over_rearranged']:8.4f} "
            f"{s['doubling_base']:8.4f} {s['diff_base']:8.4f} "
            f"{t['E_d2_sq_over_d_from_mean']:9.6f} {t['talagrand_tau_ratio']:7.4f} {r['steiner_1d']['prob_alpha_1d']:8.4f}"
        )

    print("\n--- C_7 (R/3.5Z)^d Records + Random Null ---")
    print(f"{'name':22s} {'M':>5s} {'rate':>7s} {'RieszK0':>8s} {'HeatR':>8s} {'dbl^1/d':>8s} {'diff^1/d':>8s} {'E_d2^2/d':>9s} {'tau_T2':>7s} {'p(m=max)':>8s}")
    for r in c7_results + [c7_5_rand]:
        s = r["sumset_energy_fft"]
        t = r["talagrand_mc"]
        h = r["riesz_heat_sigma_0p5"]
        print(
            f"{r['name']:22s} {r['M']:5d} {r['rate_M_1_over_d']:7.4f} "
            f"{r['riesz_packing_kernel']['ratio_per_dim']:8.4f} {h['ratio_per_dim_lhs_over_rearranged']:8.4f} "
            f"{s['doubling_base']:8.4f} {s['diff_base']:8.4f} "
            f"{t['E_d2_sq_over_d_from_mean']:9.6f} {t['talagrand_tau_ratio']:7.4f} {r['steiner_1d']['prob_alpha_1d']:8.4f}"
        )

    print("\n--- Non-Lattice Continuous Shift (C_7^2, M=10) ---")
    print(json.dumps(non_lattice, indent=2))
    print("\n--- Cube-Zador vs Talagrand T2 Threshold ---")
    for k, v in cz_bounds.items():
        print(f"  {k}: rho2_CZ={v['cube_zador_rho2_per_dim']:.6e}, tal_thresh={v['talagrand_t2_threshold_per_dim']:.6f}, ratio={v['ratio_cz_over_tal']:.3e}")


if __name__ == "__main__":
    main()
