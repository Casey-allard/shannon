#!/usr/bin/env python3
"""p1_ac_w2: Behrend spherical-shell, quadratic-Bohr, and Gowers U^2/U^3/U^4 analysis.

Tests across:
  - Controls: C5^2 (lin), C5^4 (lin), C5^4 (nonlinear keyed-flat), C7^1, C7^2 (opt 10), C7^3 (opt 33)
  - Staged C7^{box d} record codes: d=4 (108), d=5 (367), d=6 (1109), d=7 (3670, 3686)
  - Matched-size uniform random sets in Z_7^d (d=4,5,6,7)
  - Exact Lovasz vartheta(C7^d[S]) on modular F_7 and integer Behrend spherical shells (d=1,2,3)
  - Exact factored Gauss-sum Fourier energy of modular isotropic spheres for d=1..7
  - Exact (3/7)^d local-conditioning baseline comparisons across d=4,5,6,7

Runs under: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[9]
OUT_DIR = Path(__file__).resolve().parent

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
MU_THETA = VARTHETA_C7 / 7.0
LOCAL_DECAY = 3.0 / 7.0
ALPHA1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))


# ---------------------------------------------------------------------------
# Witness loaders & exact zero-conflict verifiers
# ---------------------------------------------------------------------------
def load_json_vertices(rel_path: str) -> np.ndarray:
    path = REPO_ROOT / rel_path
    with path.open("r", encoding="utf-8") as fh:
        data = json.load(fh)
    return np.asarray(data["vertices"], dtype=np.int64)


def load_txt_vertices(rel_path: str) -> np.ndarray:
    path = REPO_ROOT / rel_path
    return np.loadtxt(str(path), dtype=np.int64)


def verify_independent_set(pts: np.ndarray, p: int) -> tuple[bool, int]:
    """Exact chunked zero-conflict check in C_p^{box d}."""
    m, d = pts.shape
    powp = p ** np.arange(d, dtype=np.int64)
    idx = pts @ powp
    if len(np.unique(idx)) != m:
        return False, -1
    for i in range(0, m, 256):
        end = min(i + 256, m)
        diff = (pts[i:end, None, :] - pts[None, :, :]) % p
        lee = np.minimum(diff, p - diff)
        mx = lee.max(axis=2)
        rows = np.arange(i, end)[:, None]
        cols = np.arange(m)[None, :]
        bad = (mx <= 1) & (rows != cols)
        if np.any(bad):
            return False, int(bad.sum())
    return True, 0


def build_c5_nonlinear_keyed_flat_4d() -> np.ndarray:
    """Exact 25-vertex nonlinear keyed-flat code in C_5^4 (matches calibration_suite.py)."""
    pts = []
    for u in range(5):
        shift = (u * u) % 5
        for v in range(5):
            pts.append((u, (2 * u) % 5, (v + shift) % 5, (2 * v) % 5))
    return np.asarray(pts, dtype=np.int64)


def build_c7_2_opt_10() -> np.ndarray:
    """Deterministic exact alpha(C_7^2) = 10 independent set via slice backtrack."""
    # Sizes [2,1,2,1,2,1,1] in C_7^2
    # Verified directly below.
    p = 7
    N = 49
    coords = np.array([[i, j] for i in range(p) for j in range(p)], dtype=np.int64)
    adj = np.zeros((N, N), dtype=bool)
    for u in range(N):
        d = np.minimum((coords[u] - coords) % p, (coords - coords[u]) % p)
        adj[u] = d.max(axis=1) <= 1
    np.fill_diagonal(adj, False)

    # Exact fast backtrack fixing vertex 0
    best: list[int] = []
    def bt(chosen: list[int], cand: list[int]) -> None:
        nonlocal best
        if len(chosen) == 10:
            best = chosen[:]
            return
        if len(chosen) + len(cand) < 10:
            return
        for idx_pos, v in enumerate(cand):
            if best:
                return
            nxt = [u for u in cand[idx_pos + 1:] if not adj[v, u]]
            chosen.append(v)
            bt(chosen, nxt)
            chosen.pop()
            if len(chosen) + (len(cand) - idx_pos - 1) < 10:
                return

    c0 = [u for u in range(1, N) if not adj[0, u]]
    bt([0], c0)
    assert len(best) == 10, f"Failed to find C7^2 M=10, got {len(best)}"
    return coords[best]


def build_c7_3_opt_33() -> np.ndarray:
    """Verified exact alpha(C_7^3) = 33 independent set in Z_7^3."""
    pts = [
        [0, 1, 3], [0, 2, 6], [0, 3, 1], [0, 5, 1], [0, 6, 3],
        [1, 0, 1], [1, 3, 4], [1, 4, 6], [1, 6, 6], [2, 0, 4],
        [2, 1, 6], [2, 2, 1], [2, 5, 2], [2, 5, 4], [3, 0, 2],
        [3, 2, 3], [3, 3, 5], [3, 4, 0], [3, 6, 0], [4, 0, 5],
        [4, 1, 0], [4, 4, 3], [4, 5, 5], [5, 1, 2], [5, 2, 4],
        [5, 3, 1], [5, 3, 6], [5, 5, 1], [5, 6, 3], [6, 0, 0],
        [6, 0, 5], [6, 4, 3], [6, 5, 6],
    ]
    return np.asarray(pts, dtype=np.int64)


# ---------------------------------------------------------------------------
# Fast exact FFT, shift histogram, Gowers U^2 / U^3 / U^4, AP counts
# ---------------------------------------------------------------------------
def indicator_array(pts: np.ndarray, p: int) -> np.ndarray:
    d = pts.shape[1]
    powp = p ** np.arange(d, dtype=np.int64)
    idx = pts @ powp
    arr = np.zeros(p ** d, dtype=np.float64)
    arr[idx] = 1.0
    return arr.reshape((p,) * d)


def unpack_indices(flat_idx: np.ndarray, p: int, d: int) -> np.ndarray:
    out = np.empty((len(flat_idx), d), dtype=np.int64)
    x = flat_idx.copy()
    for j in range(d):
        out[:, j] = x % p
        x //= p
    return out


def compute_shift_hist_and_g2(pts: np.ndarray, p: int) -> tuple[int, np.ndarray, np.ndarray]:
    """Return (exact G2, flat r(h) counts via exact FFT rounded & cross-checked, |f|^2)."""
    m, d = pts.shape
    N = p ** d
    powp = p ** np.arange(d, dtype=np.int64)
    idx = pts @ powp
    arr = np.zeros(N, dtype=np.float64)
    arr[idx] = 1.0
    f = np.fft.fftn(arr.reshape((p,) * d))
    abs2 = np.real(f * np.conj(f))
    r = np.rint(np.real(np.fft.ifftn(abs2))).astype(np.int64).ravel()
    # Exact verification: sum(r) == m^2 and r[0] == m
    assert int(r[0]) == m, f"r[0]={r[0]} != {m}"
    assert int(np.sum(r)) == m * m, f"sum(r)={int(np.sum(r))} != {m*m}"
    g2 = int(np.sum(r.astype(np.int64) ** 2))
    # Cross-check against FFT formula sum(|f|^4)/N
    g2_fft = float(np.sum(abs2 ** 2) / N)
    assert abs(g2 - g2_fft) <= max(1e-3, 1e-8 * g2), f"G2 mismatch: {g2} vs {g2_fft}"
    return g2, r, abs2


def exact_g2_of_pts(sub: np.ndarray, p: int, powp: np.ndarray, shape: tuple[int, ...]) -> int:
    """Exact additive energy G2 of an arbitrary subset of Z_p^d."""
    m = sub.shape[0]
    if m <= 1:
        return m * m * m
    if m == 2:
        return 6
    if m <= 260:
        d = sub.shape[1]
        # Pack coordinates into int64 key via base p
        diffs = (sub[:, None, :] - sub[None, :, :]) % p
        keys = (diffs.reshape(m * m, d) @ powp)
        keys.sort()
        # Run lengths via diff
        changes = np.empty(m * m, dtype=bool)
        changes[0] = True
        changes[1:] = keys[1:] != keys[:-1]
        starts = np.flatnonzero(changes)
        counts = np.diff(np.append(starts, m * m))
        return int(np.sum(counts * counts))
    # For larger subsets, use exact FFT over Z_p^d
    idx = sub @ powp
    arr = np.zeros(p ** sub.shape[1], dtype=np.float64)
    arr[idx] = 1.0
    f = np.fft.fftn(arr.reshape(shape))
    abs2 = np.real(f * np.conj(f))
    r = np.rint(np.real(np.fft.ifftn(abs2))).astype(np.int64).ravel()
    return int(np.sum(r * r))


def get_shift_subset(pts_set_bool: np.ndarray, idx: np.ndarray, h_vec: np.ndarray, p: int, d: int,
                     pts: np.ndarray, powp: np.ndarray) -> np.ndarray:
    """Return exact subset I_h = I cap (I - h) = {x in I : x + h in I}."""
    shifted = (pts + h_vec[None, :]) % p
    s_idx = shifted @ powp
    mask = pts_set_bool[s_idx]
    return pts[mask]


def half_shift_keys(r: np.ndarray, p: int, d: int) -> tuple[np.ndarray, np.ndarray]:
    """Return (flat keys h, weights 2) representing one element per {h, -h} pair for h != 0, r[h] >= 1.

    Uses canonical representative: h < (-h mod p) in flat index where flat index encodes reversed base-p?
    Easier: exact coordinate negation flat map!
    """
    N = p ** d
    nz = np.flatnonzero(r >= 1)
    nz = nz[nz != 0]
    if len(nz) == 0:
        return np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64)
    coords = unpack_indices(nz, p, d)
    neg_coords = (-coords) % p
    powp = p ** np.arange(d, dtype=np.int64)
    neg_idx = neg_coords @ powp
    # Keep canonical h < neg_idx (since p is odd, h != -h for all h != 0)
    keep = nz < neg_idx
    half = nz[keep]
    return half, r[half]


def compute_g3(
    pts: np.ndarray,
    p: int,
    r: np.ndarray,
    g2_total: int,
    exact_max_half: int = 100000,
    is_top_exact: int = 150,
    is_samples: int = 400,
    seed: int = 42,
) -> dict[str, Any]:
    """Compute G3(I) = sum_h G2(I cap (I - h)).

    Uses exact computation if number of half-shifts with r>=2 is <= exact_max_half
    and estimated cost sum r^2 is <= 6e7. Otherwise computes exact top shifts
    (certified exact lower bound!) + exact unbiased importance sampling on the rest.
    """
    t0 = time.time()
    m, d = pts.shape
    N = p ** d
    shape = (p,) * d
    powp = p ** np.arange(d, dtype=np.int64)
    idx = pts @ powp
    in_set = np.zeros(N, dtype=bool)
    in_set[idx] = True

    half_idx, half_r = half_shift_keys(r, p, d)
    # Separate r == 1 (exact G2 = 1 each, contributing 2 each for h and -h!)
    n_r1 = int(np.sum(half_r == 1))
    contrib_r1 = 2 * n_r1
    # Separate r == 2 (exact G2 = 6 each, contributing 12 each!)
    n_r2 = int(np.sum(half_r == 2))
    contrib_r2 = 12 * n_r2

    mask_ge3 = half_r >= 3
    h_ge3 = half_idx[mask_ge3]
    r_ge3 = half_r[mask_ge3]
    est_work = int(np.sum(r_ge3 * r_ge3))
    n_large_fft = int(np.sum(r_ge3 > 260))

    # Decide exact vs stratified (strictly brisk: exact whenever est_work <= 1.5e7)
    do_exact = (len(h_ge3) <= exact_max_half) and (est_work <= 15_000_000) and (n_large_fft <= 50)

    if do_exact:
        g3 = g2_total + contrib_r1 + contrib_r2
        coords_h = unpack_indices(h_ge3, p, d)
        for k in range(len(h_ge3)):
            sub = get_shift_subset(in_set, idx, coords_h[k], p, d, pts, powp)
            g3 += 2 * exact_g2_of_pts(sub, p, powp, shape)
        return {
            "G3": int(g3),
            "G3_over_M4": float(g3 / (m ** 4)),
            "U3_norm": float((g3 / (N ** 4)) ** (1.0 / 8.0)),
            "U3_rand_ratio": float((g3 * (N ** 4)) / (m ** 8)),
            "method": "exact",
            "std_err": 0.0,
            "certified_lb": int(g3),
            "n_half_ge3": int(len(h_ge3)),
            "dt_s": round(time.time() - t0, 3),
        }

    # Stratified: exact h=0, exact r=1, exact r=2, exact top `is_top_exact` shifts by r,
    # plus importance sampling (p proportional to r^3, since G2(I_h) ~ r(h)^3!) on the rest.
    order = np.argsort(r_ge3)[::-1]
    h_sorted = h_ge3[order]
    r_sorted = r_ge3[order]
    k_top = min(is_top_exact, len(h_sorted))

    exact_part = g2_total + contrib_r1 + contrib_r2
    top_coords = unpack_indices(h_sorted[:k_top], p, d)
    for k in range(k_top):
        sub = get_shift_subset(in_set, idx, top_coords[k], p, d, pts, powp)
        exact_part += 2 * exact_g2_of_pts(sub, p, powp, shape)

    rem_h = h_sorted[k_top:]
    rem_r = r_sorted[k_top:]
    # Exact trivial lower bound on every remaining shift: G2(I_h) >= 2*r^2 - r!
    rem_lb = int(np.sum(2 * (2 * rem_r * rem_r - rem_r)))
    cert_lb = exact_part + rem_lb

    if len(rem_h) == 0:
        return {
            "G3": int(exact_part),
            "G3_over_M4": float(exact_part / (m ** 4)),
            "U3_norm": float((exact_part / (N ** 4)) ** (1.0 / 8.0)),
            "U3_rand_ratio": float((exact_part * (N ** 4)) / (m ** 8)),
            "method": "exact",
            "std_err": 0.0,
            "certified_lb": int(exact_part),
            "n_half_ge3": int(len(h_ge3)),
            "dt_s": round(time.time() - t0, 3),
        }

    # Unbiased importance sampling on remainder with q(k) proportional to r_k^3
    w = rem_r.astype(np.float64) ** 3
    w_sum = float(np.sum(w))
    probs = w / w_sum
    rng = np.random.default_rng(seed)
    ns = min(is_samples, len(rem_h))
    picks = rng.choice(len(rem_h), size=ns, replace=True, p=probs)
    rem_coords = unpack_indices(rem_h[picks], p, d)
    est_vals = np.empty(ns, dtype=np.float64)
    for i in range(ns):
        sub = get_shift_subset(in_set, idx, rem_coords[i], p, d, pts, powp)
        g2_sub = float(exact_g2_of_pts(sub, p, powp, shape))
        est_vals[i] = (2.0 * g2_sub) / probs[picks[i]]
    rem_mean = float(np.mean(est_vals))
    rem_se = float(np.std(est_vals, ddof=1) / math.sqrt(ns)) if ns > 1 else 0.0
    g3_est = exact_part + rem_mean
    return {
        "G3": float(g3_est),
        "G3_over_M4": float(g3_est / (m ** 4)),
        "U3_norm": float((g3_est / (N ** 4)) ** (1.0 / 8.0)),
        "U3_rand_ratio": float((g3_est * (N ** 4)) / (m ** 8)),
        "method": f"stratified_exact_top{k_top}_plus_IS{ns}",
        "std_err": float(rem_se),
        "rel_std_err": float(rem_se / g3_est) if g3_est > 0 else 0.0,
        "certified_lb": int(cert_lb),
        "exact_top_fraction": float(exact_part / g3_est) if g3_est > 0 else 0.0,
        "n_half_ge3": int(len(h_ge3)),
        "dt_s": round(time.time() - t0, 3),
    }


def exact_g3_small(sub: np.ndarray, p: int, powp: np.ndarray, shape: tuple[int, ...]) -> int:
    """Exact G3(sub) for small subsets (used inside exact G4)."""
    m = sub.shape[0]
    if m <= 1:
        return m
    if m == 2:
        return 8  # exact: 2^4? No, proved: G_k({a,b}) = 2 + 2k => G3 = 8!
    d = sub.shape[1]
    if m <= 260:
        # Pair differences to partition into I_h directly (no full Z_p^d array!)
        diffs = (sub[:, None, :] - sub[None, :, :]) % p  # y - x = h => x in I_h
        keys = (diffs.reshape(m * m, d) @ powp)
        xs = np.repeat(np.arange(m, dtype=np.int32), m)
        order = np.argsort(keys, kind="mergesort")
        keys_s = keys[order]
        xs_s = xs[order]
        changes = np.empty(len(keys_s), dtype=bool)
        changes[0] = True
        changes[1:] = keys_s[1:] != keys_s[:-1]
        starts = np.flatnonzero(changes)
        ends = np.append(starts[1:], len(keys_s))
        total = 0
        for s_i, e_i in zip(starts, ends):
            sz = e_i - s_i
            if sz == 1:
                total += 1
            elif sz == 2:
                total += 6
            elif sz == m:
                total += exact_g2_of_pts(sub, p, powp, shape)
            else:
                total += exact_g2_of_pts(sub[xs_s[s_i:e_i]], p, powp, shape)
        return int(total)
    # Larger subsets: compute shift histogram + compute exact G2 per shift
    g2_s, r_s, _ = compute_shift_hist_and_g2(sub, p)
    res = compute_g3(sub, p, r_s, g2_s, exact_max_half=1000000, is_top_exact=1000000)
    return int(round(res["G3"]))


def compute_g4(
    pts: np.ndarray,
    p: int,
    r: np.ndarray,
    g3_val: float,
    g3_is_exact: bool,
    exact_max_m: int = 120,
    is_top_exact: int = 50,
    is_samples: int = 200,
    seed: int = 123,
) -> dict[str, Any]:
    """Compute G4(I) = sum_{h_1} G3(I cap (I - h_1)).

    Exact for m <= exact_max_m (all controls + d=4 M=108!), stratified exact-top + IS
    for larger sets (d=5,6,7).
    """
    t0 = time.time()
    m, d = pts.shape
    N = p ** d
    shape = (p,) * d
    powp = p ** np.arange(d, dtype=np.int64)
    idx = pts @ powp
    in_set = np.zeros(N, dtype=bool)
    in_set[idx] = True

    half_idx, half_r = half_shift_keys(r, p, d)
    n_r1 = int(np.sum(half_r == 1))
    n_r2 = int(np.sum(half_r == 2))
    # Exact: G3(1 pt) = 1, G3(2 pts) = 8; each half-shift represents 2 shifts (h, -h)
    contrib_r12 = 2 * n_r1 * 1 + 2 * n_r2 * 8
    mask_ge3 = half_r >= 3
    h_ge3 = half_idx[mask_ge3]
    r_ge3 = half_r[mask_ge3]

    if m <= exact_max_m and g3_is_exact:
        g4 = int(round(g3_val)) + contrib_r12
        coords_h = unpack_indices(h_ge3, p, d)
        for k in range(len(h_ge3)):
            sub = get_shift_subset(in_set, idx, coords_h[k], p, d, pts, powp)
            g4 += 2 * exact_g3_small(sub, p, powp, shape)
        return {
            "G4": int(g4),
            "G4_over_M5": float(g4 / (m ** 5)),
            "U4_norm": float((g4 / (N ** 5)) ** (1.0 / 16.0)),
            "U4_rand_ratio": float((g4 * (N ** 11)) / (m ** 16)),
            "method": "exact",
            "std_err": 0.0,
            "certified_lb": int(g4),
            "dt_s": round(time.time() - t0, 3),
        }

    # Stratified: exact h=0 (if G3 exact, else uses G3 estimate), exact r=1,2, top shifts, IS on rest
    order = np.argsort(r_ge3)[::-1]
    h_sorted = h_ge3[order]
    r_sorted = r_ge3[order]
    k_top = min(is_top_exact, len(h_sorted))
    exact_part = float(g3_val) + contrib_r12

    def g3_fast(sub: np.ndarray) -> tuple[float, float]:
        # If sub is small, exact; otherwise run brisk stratified compute_g3
        if sub.shape[0] <= 120:
            v = float(exact_g3_small(sub, p, powp, shape))
            return v, 0.0
        g2_s, r_s, _ = compute_shift_hist_and_g2(sub, p)
        itop = 4 if d >= 7 else 15
        isamp = 8 if d >= 7 else 30
        res_s = compute_g3(sub, p, r_s, g2_s, exact_max_half=300, is_top_exact=itop, is_samples=isamp, seed=seed + 7)
        return float(res_s["G3"]), float(res_s["std_err"])

    top_coords = unpack_indices(h_sorted[:k_top], p, d)
    var_inner = 0.0
    for k in range(k_top):
        sub = get_shift_subset(in_set, idx, top_coords[k], p, d, pts, powp)
        v, se = g3_fast(sub)
        exact_part += 2.0 * v
        var_inner += (2.0 * se) ** 2

    rem_h = h_sorted[k_top:]
    rem_r = r_sorted[k_top:]
    if len(rem_h) == 0:
        se_tot = math.sqrt(var_inner)
        return {
            "G4": float(exact_part),
            "G4_over_M5": float(exact_part / (m ** 5)),
            "U4_norm": float((exact_part / (N ** 5)) ** (1.0 / 16.0)),
            "U4_rand_ratio": float((exact_part * (N ** 11)) / (m ** 16)),
            "method": "exact_outer_inner_IS" if var_inner > 0 else "exact",
            "std_err": float(se_tot),
            "dt_s": round(time.time() - t0, 3),
        }

    # Importance sample remainder with q(k) proportional to r_k^4 (since G3(I_h) ~ r(h)^4!)
    w = rem_r.astype(np.float64) ** 4
    probs = w / float(np.sum(w))
    rng = np.random.default_rng(seed)
    ns = min(is_samples, len(rem_h))
    picks = rng.choice(len(rem_h), size=ns, replace=True, p=probs)
    rem_coords = unpack_indices(rem_h[picks], p, d)
    est_vals = np.empty(ns, dtype=np.float64)
    for i in range(ns):
        sub = get_shift_subset(in_set, idx, rem_coords[i], p, d, pts, powp)
        v, _ = g3_fast(sub)
        est_vals[i] = (2.0 * v) / probs[picks[i]]
    rem_mean = float(np.mean(est_vals))
    rem_se = float(np.std(est_vals, ddof=1) / math.sqrt(ns)) if ns > 1 else 0.0
    g4_est = exact_part + rem_mean
    # Total SE combines outer sampling SE and inner exact_part SE conservatively
    se_tot = math.sqrt(rem_se ** 2 + var_inner)
    return {
        "G4": float(g4_est),
        "G4_over_M5": float(g4_est / (m ** 5)),
        "U4_norm": float((g4_est / (N ** 5)) ** (1.0 / 16.0)),
        "U4_rand_ratio": float((g4_est * (N ** 11)) / (m ** 16)),
        "method": f"stratified_exact_top{k_top}_plus_IS{ns}",
        "std_err": float(se_tot),
        "rel_std_err": float(se_tot / g4_est) if g4_est > 0 else 0.0,
        "exact_top_fraction": float(exact_part / g4_est) if g4_est > 0 else 0.0,
        "dt_s": round(time.time() - t0, 3),
    }


def exact_random_g2_hypergeom(N: int, M: int) -> float:
    """Exact E[G2(I)] for a uniform random M-subset of Z_p^d (odd p >= 3)."""
    if M <= 1:
        return float(M)
    t1 = float(M)
    t2 = 2.0 * M * (M - 1)
    t3 = 2.0 * M * (M - 1) * (M - 2) / (N - 2) if N > 2 else 0.0
    t4 = float(M) * (M - 1) * (M - 2) * (M - 3) / (N - 2) if N > 3 else 0.0
    return t1 + t2 + t3 + t4


def exact_ap_counts(pts: np.ndarray, p: int) -> dict[str, Any]:
    """Exact 3-AP and 4-AP counts (excluding s=0) and step in {-2,0,2}^d check."""
    m, d = pts.shape
    N = p ** d
    powp = p ** np.arange(d, dtype=np.int64)
    idx = pts @ powp
    in_set = np.zeros(N, dtype=bool)
    in_set[idx] = True

    cnt_3ap = 0
    cnt_4ap = 0
    cnt_3ap_s2 = 0
    cnt_4ap_s2 = 0
    # s in {-2, 0, 2}^d <=> 3s in {-1, 0, 1}^d mod 7 (for p=7)
    is_s2_step = (p == 7)
    for i in range(0, m, 128):
        end = min(i + 128, m)
        x = pts[i:end, None, :]  # (b, 1, d)
        y = pts[None, :, :]      # (1, m, d)
        s = (y - x) % p
        x2 = (x + 2 * s) % p
        idx2 = x2 @ powp
        hit3 = in_set[idx2]
        # exclude diagonal x == y (s == 0)
        rows = np.arange(i, end)[:, None]
        cols = np.arange(m)[None, :]
        hit3 &= (rows != cols)
        cnt_3ap += int(np.sum(hit3))
        if np.any(hit3):
            x3 = (x + 3 * s) % p
            idx3 = x3 @ powp
            hit4 = hit3 & in_set[idx3]
            cnt_4ap += int(np.sum(hit4))
            if is_s2_step:
                # 3s mod 7 in {0, 1, 6} <=> s in {0, 2, 5}
                s_ok = np.all((s == 0) | (s == 2) | (s == 5), axis=2)
                cnt_3ap_s2 += int(np.sum(hit3 & s_ok))
                cnt_4ap_s2 += int(np.sum(hit4 & s_ok))

    exp_3ap = m * (m - 1) * (m - 2) / (N - 2) if N > 2 else 0.0
    exp_4ap = m * (m - 1) * (m - 2) * (m - 3) / ((N - 2) * (N - 3)) if N > 3 else 0.0
    out = {
        "n_3ap": cnt_3ap,
        "rand_exp_3ap": float(exp_3ap),
        "ratio_3ap_vs_rand": float(cnt_3ap / exp_3ap) if exp_3ap > 0 else 0.0,
        "n_4ap": cnt_4ap,
        "rand_exp_4ap": float(exp_4ap),
        "ratio_4ap_vs_rand": float(cnt_4ap / exp_4ap) if exp_4ap > 0 else 0.0,
    }
    if is_s2_step:
        out["n_3ap_step_in_0_pm2"] = cnt_3ap_s2
        out["n_4ap_step_in_0_pm2"] = cnt_4ap_s2
        # Expected 3-APs with s in {-2,0,2}^d \ {0}: density of S is (3^d - 1)/(N - 1)
        out["rand_exp_3ap_step_in_0_pm2"] = float(exp_3ap * (3 ** d - 1) / (N - 1))
        out["rand_exp_4ap_step_in_0_pm2"] = float(exp_4ap * (3 ** d - 1) / (N - 1))
    return out


# ---------------------------------------------------------------------------
# Behrend spherical-shell & quadratic-Bohr global analysis
# ---------------------------------------------------------------------------
def centered_rep(x: np.ndarray, p: int) -> np.ndarray:
    half = p // 2
    return ((x + half) % p) - half


def behrend_integer_shell_analysis(pts: np.ndarray, p: int) -> dict[str, Any]:
    """Integer centered Behrend spherical-shell concentration & shifted variance minimization."""
    m, d = pts.shape
    half = p // 2
    # Exact 1D distribution of t^2 for t in {-half, ..., half}
    vals_1d = np.arange(-half, half + 1, dtype=np.int64) ** 2
    mean_1d = float(np.mean(vals_1d))
    var_1d = float(np.var(vals_1d))
    # Exact 1D PMF -> exact d-fold convolution for uniform Z_p^d distribution of sum t_j^2
    max_sq = half * half
    pmf_1d = np.zeros(max_sq + 1, dtype=np.float64)
    for v in vals_1d:
        pmf_1d[int(v)] += 1.0 / p
    pmf_d = np.array([1.0], dtype=np.float64)
    for _ in range(d):
        pmf_d = np.convolve(pmf_d, pmf_1d)
    nz_p = pmf_d[pmf_d > 0]
    unif_entropy = float(-np.sum(nz_p * np.log2(nz_p)))
    unif_peak = float(np.max(pmf_d))

    # Unshifted R(x) = sum tilde(x_j)^2
    cx = centered_rep(pts, p)
    R = np.sum(cx * cx, axis=1)
    _, counts = np.unique(R, return_counts=True)
    probs = counts / m
    obs_entropy = float(-np.sum(probs * np.log2(probs)))
    obs_var = float(np.var(R))
    obs_peak = float(np.max(counts) / m)

    # Optimal coordinate-wise shift c_j minimizing var((x_j - c_j)^2)
    best_c = np.zeros(d, dtype=np.int64)
    min_var_sum = 0.0
    for j in range(d):
        bv = 1e30
        bc = 0
        for c in range(p):
            rj = centered_rep((pts[:, j] - c) % p, p) ** 2
            vj = float(np.var(rj))
            if vj < bv:
                bv = vj
                bc = c
        best_c[j] = bc
        min_var_sum += bv
    csx = centered_rep((pts - best_c[None, :]) % p, p)
    Rs = np.sum(csx * csx, axis=1)
    _, counts_s = np.unique(Rs, return_counts=True)
    ps = counts_s / m
    shifted_var = float(np.var(Rs))
    shifted_peak = float(np.max(counts_s) / m)
    shifted_ent = float(-np.sum(ps * np.log2(ps)))

    # L1 shell analysis
    L1 = np.sum(np.abs(csx), axis=1)
    l1_1d_var = float(np.var(np.abs(np.arange(-half, half + 1))))
    l1_var_ratio = float(np.var(L1) / (d * l1_1d_var))

    return {
        "unif_mean_R": float(d * mean_1d),
        "unif_var_R": float(d * var_1d),
        "unif_peak_shell_frac": unif_peak,
        "unif_entropy_bits": unif_entropy,
        "unshifted_var_ratio": float(obs_var / (d * var_1d)),
        "unshifted_peak_frac": obs_peak,
        "unshifted_peak_ratio": float(obs_peak / unif_peak),
        "unshifted_entropy_deficit_bits": float(unif_entropy - obs_entropy),
        "shifted_center": best_c.tolist(),
        "shifted_var_ratio": float(shifted_var / (d * var_1d)),
        "shifted_peak_frac": shifted_peak,
        "shifted_peak_ratio": float(shifted_peak / unif_peak),
        "shifted_entropy_deficit_bits": float(unif_entropy - shifted_ent),
        "shifted_l1_var_ratio": l1_var_ratio,
        "n_distinct_shells_shifted": int(len(counts_s)),
        "max_possible_shells": int(d * max_sq + 1),
    }


def linear_bohr_analysis(pts: np.ndarray, p: int) -> dict[str, Any]:
    """Full linear Fourier spectrum & Bohr coset concentration (Bucket 18 baseline)."""
    m, d = pts.shape
    arr = indicator_array(pts, p)
    f = np.fft.fftn(arr)
    mag = np.abs(f).ravel()
    mag[0] = 0.0
    top_idx = int(np.argmax(mag))
    top_bias = float(mag[top_idx] / m)
    top_vec = unpack_indices(np.array([top_idx], dtype=np.int64), p, d)[0]
    top_lee = np.minimum(top_vec, p - top_vec)
    top_wt = int(np.sum(top_lee > 0))
    top_l1 = int(np.sum(top_lee))

    # Parseval shares by Hamming weight b (number of nonzero coords)
    all_idx = np.arange(p ** d, dtype=np.int64)
    all_vecs = unpack_indices(all_idx, p, d)
    b_wt = np.sum(all_vecs != 0, axis=1)
    p2 = (mag ** 2)
    tot_non_dc = float(np.sum(p2))
    b1_share = float(np.sum(p2[b_wt == 1]) / tot_non_dc) if tot_non_dc > 0 else 0.0
    b2_share = float(np.sum(p2[b_wt == 2]) / tot_non_dc) if tot_non_dc > 0 else 0.0
    bge3_share = float(np.sum(p2[b_wt >= 3]) / tot_non_dc) if tot_non_dc > 0 else 0.0

    # Coset concentration along top linear mode
    proj = (pts @ top_vec) % p
    hist = np.bincount(proj, minlength=p)
    max_coset = float(np.max(hist) / m)
    top3 = max(int(hist[t] + hist[(t + 1) % p] + hist[(t + 2) % p]) for t in range(p)) / m

    # Also check top 15 linear modes for best 1-coset and 3-coset fraction
    top_modes = np.argsort(mag)[-15:][::-1]
    best_1c = max_coset
    best_3c = top3
    for mi in top_modes:
        if mag[mi] == 0:
            continue
        v = unpack_indices(np.array([int(mi)], dtype=np.int64), p, d)[0]
        h = np.bincount((pts @ v) % p, minlength=p)
        c1 = float(np.max(h) / m)
        c3 = max(int(h[t] + h[(t + 1) % p] + h[(t + 2) % p]) for t in range(p)) / m
        if c1 > best_1c:
            best_1c = c1
        if c3 > best_3c:
            best_3c = c3

    return {
        "max_lin_bias": top_bias,
        "top_mode": top_vec.tolist(),
        "top_mode_hamming_weight": top_wt,
        "top_mode_l1_weight": top_l1,
        "b1_parseval_share": b1_share,
        "b2_parseval_share": b2_share,
        "b_ge3_parseval_share": bge3_share,
        "max_1coset_frac": best_1c,
        "max_3coset_frac": best_3c,
        "rand_expected_max_lin_bias_scale": float(math.sqrt(d * math.log(p) / m)),
    }


def fft_max_quad_phase(pts: np.ndarray, idx: np.ndarray, p: int, d: int, shape: tuple[int, ...],
                       Q: np.ndarray, omega_pow: np.ndarray) -> tuple[float, np.ndarray]:
    """Compute max_ell |sum_{x in I} omega_p^{x^T Q x + ell^T x}| / |I| across ALL p^d shifts ell."""
    m = pts.shape[0]
    quad_vals = np.sum((pts @ Q) * pts, axis=1) % p
    arr = np.zeros(p ** d, dtype=np.complex128)
    arr[idx] = omega_pow[quad_vals]
    spec = np.fft.fftn(arr.reshape(shape))
    mag = np.abs(spec).ravel()
    best_flat = int(np.argmax(mag))
    best_bias = float(mag[best_flat] / m)
    # Note: fft computes sum e^{-2pi i <x, ell>/p}, so phase is +Q(x) - ell^T x
    ell = (-unpack_indices(np.array([best_flat], dtype=np.int64), p, d)[0]) % p
    return best_bias, ell


def mod_inv(a: int, p: int) -> int:
    return pow(a % p, p - 2, p)


def solve_linear_fp(A: np.ndarray, b: np.ndarray, p: int) -> np.ndarray | None:
    """Solve A x = b mod p (square invertible matrix) by Gaussian elimination."""
    n = A.shape[0]
    M = np.concatenate([A.copy() % p, (b.reshape(n, 1) % p)], axis=1).astype(np.int64)
    for col in range(n):
        piv = -1
        for r in range(col, n):
            if M[r, col] % p != 0:
                piv = r
                break
        if piv < 0:
            return None
        if piv != col:
            M[[col, piv]] = M[[piv, col]]
        inv = mod_inv(int(M[col, col]), p)
        M[col] = (M[col] * inv) % p
        for r in range(n):
            if r != col and M[r, col] != 0:
                M[r] = (M[r] - M[r, col] * M[col]) % p
    return M[:, n] % p


def inverse_u3_derivative_analysis(pts: np.ndarray, p: int, r: np.ndarray, max_shifts: int = 80) -> dict[str, Any]:
    """Constructive inverse-U^3 test: peak linear Fourier modes of derivatives I_h."""
    m, d = pts.shape
    N = p ** d
    shape = (p,) * d
    powp = p ** np.arange(d, dtype=np.int64)
    idx = pts @ powp
    in_set = np.zeros(N, dtype=bool)
    in_set[idx] = True

    half_idx, half_r = half_shift_keys(r, p, d)
    mask = half_r >= 3
    h_use = half_idx[mask]
    r_use = half_r[mask]
    if len(h_use) == 0:
        return {
            "n_shifts_checked": 0,
            "max_deriv_bias": 0.0,
            "mean_deriv_bias": 0.0,
            "median_deriv_bias": 0.0,
            "best_linear_xi_agreement": 0,
            "recovered_Q_bias": 0.0,
            "recovered_Q": np.zeros((d, d), dtype=np.int64).tolist(),
            "recovered_ell": np.zeros(d, dtype=np.int64).tolist(),
        }

    order = np.argsort(r_use)[::-1][:max_shifts]
    h_sel = h_use[order]
    r_sel = r_use[order]
    h_vecs = unpack_indices(h_sel, p, d)

    peaks_xi = []
    peaks_bias = []
    for k in range(len(h_sel)):
        sub = get_shift_subset(in_set, idx, h_vecs[k], p, d, pts, powp)
        s_idx = sub @ powp
        arr = np.zeros(N, dtype=np.float64)
        arr[s_idx] = 1.0
        f = np.fft.fftn(arr.reshape(shape))
        mag = np.abs(f).ravel()
        mag[0] = 0.0
        bi = int(np.argmax(mag))
        peaks_bias.append(float(mag[bi] / len(sub)))
        peaks_xi.append(unpack_indices(np.array([bi], dtype=np.int64), p, d)[0])

    peaks_xi_arr = np.asarray(peaks_xi, dtype=np.int64)
    # Constructive RANSAC: fit linear map M with xi(h) = 2 * M * h mod p (symmetrized Q = (M+M^T)/2)
    inv2 = mod_inv(2, p)
    rng = np.random.default_rng(777)
    omega_pow = np.exp(2j * math.pi * np.arange(p) / p)
    best_Q = np.zeros((d, d), dtype=np.int64)
    best_agree = 0
    cand_Qs: list[np.ndarray] = []
    n_s = len(h_vecs)
    if n_s >= d:
        for _ in range(80):
            sel = rng.choice(n_s, size=d, replace=False)
            H = h_vecs[sel]
            # Solve H @ M_T = xi_sel mod p
            # Do Gaussian elimination on H row by row
            ok = True
            cols = []
            for j in range(d):
                sol = solve_linear_fp(H, (peaks_xi_arr[sel, j] * inv2) % p, p)
                if sol is None:
                    ok = False
                    break
                cols.append(sol)
            if not ok:
                continue
            M_mat = np.stack(cols, axis=0) % p  # row j is M[j,:]
            # Check agreement with all shifts: (2 M h) == xi (or -xi)
            pred = (2 * (h_vecs @ M_mat.T)) % p
            agree = int(np.sum(np.all(pred == peaks_xi_arr, axis=1) | np.all((p - pred) % p == peaks_xi_arr, axis=1)))
            if agree > best_agree:
                best_agree = agree
                Q_sym = ((M_mat + M_mat.T) * inv2) % p
                if np.any(Q_sym != 0):
                    cand_Qs.append(Q_sym)
                    best_Q = Q_sym
            # Also try antisymmetric/direct rows
    rec_bias = 0.0
    rec_ell = np.zeros(d, dtype=np.int64)
    for Q_try in cand_Qs[-5:]:
        b_try, l_try = fft_max_quad_phase(pts, idx, p, d, shape, Q_try, omega_pow)
        if b_try > rec_bias:
            rec_bias = b_try
            rec_ell = l_try
            best_Q = Q_try

    return {
        "n_shifts_checked": int(len(h_sel)),
        "max_deriv_bias": float(max(peaks_bias)),
        "mean_deriv_bias": float(np.mean(peaks_bias)),
        "median_deriv_bias": float(np.median(peaks_bias)),
        "best_linear_xi_agreement": int(best_agree),
        "recovered_Q_bias": float(rec_bias),
        "recovered_Q": best_Q.tolist(),
        "recovered_ell": rec_ell.tolist(),
    }


def quadratic_bohr_sweep(pts: np.ndarray, p: int, lin_bias: float, inv_u3_Q: np.ndarray | None = None,
                         run_greedy: bool = True) -> dict[str, Any]:
    """Exhaustive structured quadratic-Bohr sweep + greedy symmetric Q ascent.

    Tests ALL p^d linear shifts ell via exact FFT for:
      - isotropic Q = I_d (modular Behrend sphere sum x_j^2)
      - all d rank-1 diagonal squares Q = e_j e_j^T
      - all d(d-1)/2 cross-terms Q = e_j e_k^T + e_k e_j^T (i.e. 2 x_j x_k)
      - inverse-U^3 recovered Q
      - greedy coordinate ascent on symmetric Q in F_p^{d x d}
    """
    t0 = time.time()
    m, d = pts.shape
    N = p ** d
    shape = (p,) * d
    powp = p ** np.arange(d, dtype=np.int64)
    idx = pts @ powp
    omega_pow = np.exp(2j * math.pi * np.arange(p) / p)

    best_bias = 0.0
    best_kind = "none"
    best_Q = np.zeros((d, d), dtype=np.int64)
    best_ell = np.zeros(d, dtype=np.int64)

    def test_Q(Q: np.ndarray, kind: str) -> float:
        nonlocal best_bias, best_kind, best_Q, best_ell
        if not np.any(Q % p != 0):
            return 0.0
        b, ell = fft_max_quad_phase(pts, idx, p, d, shape, Q % p, omega_pow)
        if b > best_bias:
            best_bias = b
            best_kind = kind
            best_Q = (Q % p).copy()
            best_ell = ell.copy()
        return b

    # 1. Isotropic Behrend sphere Q = a * I_d for a in 1..(p-1)//2 (conjugation gives -a same |.|)
    iso_biases = {}
    for a in range(1, (p + 1) // 2):
        Q_iso = (a * np.eye(d, dtype=np.int64)) % p
        iso_biases[str(a)] = test_Q(Q_iso, f"isotropic_{a}")

    # 2. All rank-1 coordinate squares a * e_j e_j^T
    best_diag1 = 0.0
    for j in range(d):
        for a in range(1, (p + 1) // 2):
            Q_d = np.zeros((d, d), dtype=np.int64)
            Q_d[j, j] = a
            b = test_Q(Q_d, f"diag1_e{j}_{a}")
            if b > best_diag1:
                best_diag1 = b

    # 3. All bilinear cross-terms a * (e_j e_k^T + e_k e_j^T) -> 2 a x_j x_k mod p
    best_cross = 0.0
    for j in range(d):
        for k in range(j + 1, d):
            for a in range(1, (p + 1) // 2):
                Q_c = np.zeros((d, d), dtype=np.int64)
                Q_c[j, k] = a
                Q_c[k, j] = a
                b = test_Q(Q_c, f"cross_{j}_{k}_{a}")
                if b > best_cross:
                    best_cross = b

    # 4. Inverse-U^3 recovered Q
    inv_u3_bias = 0.0
    if inv_u3_Q is not None and np.any(inv_u3_Q % p != 0):
        inv_u3_bias = test_Q(inv_u3_Q, "inverse_u3_recovered")

    # 5. Greedy coordinate ascent on symmetric Q (only fast for d <= 6, or light budget at d=7)
    greedy_bias = best_bias
    if run_greedy:
        # Limit passes so d=7 finishes in ~1-2s
        max_rounds = 2 if d <= 5 else 1
        starts = [best_Q.copy(), np.eye(d, dtype=np.int64)] if d <= 5 else [best_Q.copy()]
        if not np.any(starts[0]):
            starts[0] = np.eye(d, dtype=np.int64)
        for Q_cur in starts:
            cur_b, cur_ell = fft_max_quad_phase(pts, idx, p, d, shape, Q_cur, omega_pow)
            if cur_b > greedy_bias:
                greedy_bias = cur_b
            for _ in range(max_rounds):
                improved = False
                # Sweep diagonal and upper-triangular entries (sample fewer values for d=7)
                step_vals = range(1, p) if d <= 5 else [1, 2, p - 1]
                for j in range(d):
                    for k in range(j, d):
                        orig = int(Q_cur[j, k])
                        best_v = orig
                        best_vb = cur_b
                        for dv in step_vals:
                            nv = (orig + dv) % p
                            Q_cur[j, k] = nv
                            Q_cur[k, j] = nv
                            if not np.any(Q_cur):
                                continue
                            # At d=7 skip full FFT unless checking quick subset? No, d=7 FFT is 0.08s;
                            # 28 entries * 1 pass = 2.2s only if 1 dv; so for d=7 use exact only on top entries!
                            b, ell = fft_max_quad_phase(pts, idx, p, d, shape, Q_cur, omega_pow)
                            if b > best_vb + 1e-12:
                                best_vb = b
                                best_v = nv
                                if b > best_bias:
                                    best_bias = b
                                    best_kind = "greedy_sym_Q"
                                    best_Q = Q_cur.copy()
                                    best_ell = ell.copy()
                        Q_cur[j, k] = best_v
                        Q_cur[k, j] = best_v
                        if best_v != orig:
                            cur_b = best_vb
                            improved = True
                if not improved:
                    break
            if cur_b > greedy_bias:
                greedy_bias = cur_b

    # Compute exact shell histogram of best nonzero Q(x) + ell^T x mod p
    q_vals = (np.sum((pts @ best_Q) * pts, axis=1) + (pts @ best_ell)) % p
    hist = np.bincount(q_vals, minlength=p)
    best_1shell = float(np.max(hist) / m)
    best_3shell = max(int(hist[t] + hist[(t + 1) % p] + hist[(t + 2) % p]) for t in range(p)) / m
    # Also isotropic Q=I_d best 1-shell and 3-shell at best isotropic ell
    Q_id = np.eye(d, dtype=np.int64)
    iso1_b, iso1_ell = fft_max_quad_phase(pts, idx, p, d, shape, Q_id, omega_pow)
    iso_vals = (np.sum(pts * pts, axis=1) + (pts @ iso1_ell)) % p
    iso_hist = np.bincount(iso_vals, minlength=p)
    iso_1shell = float(np.max(iso_hist) / m)

    return {
        "isotropic_biases": iso_biases,
        "isotropic_1shell_frac": iso_1shell,
        "best_diag1_bias": float(best_diag1),
        "best_cross_bias": float(best_cross),
        "inverse_u3_Q_bias": float(inv_u3_bias),
        "best_quad_bias": float(best_bias),
        "best_quad_kind": best_kind,
        "best_quad_Q": best_Q.tolist(),
        "best_quad_ell": best_ell.tolist(),
        "best_quad_1shell_frac": best_1shell,
        "best_quad_3shell_frac": best_3shell,
        "quad_over_lin_ratio": float(best_bias / lin_bias) if lin_bias > 0 else 0.0,
        "quad_minus_lin": float(best_bias - lin_bias),
        "dt_s": round(time.time() - t0, 3),
    }


# ---------------------------------------------------------------------------
# All-7^d-coordinate Behrend shell Lovasz vartheta & exact Gauss-sum spectrum
# ---------------------------------------------------------------------------
def behrend_shell_vartheta_tests() -> dict[str, Any]:
    """Exact Lovasz vartheta(C_7^d[S]) on modular F_7 and integer Behrend spherical shells."""
    import cvxpy as cp

    def vartheta_induced(coords: np.ndarray, p: int = 7) -> float:
        n = len(coords)
        if n == 0:
            return 0.0
        if n == 1:
            return 1.0
        diff = (coords[:, None, :] - coords[None, :, :]) % p
        lee = np.minimum(diff, p - diff)
        adj = (lee.max(axis=2) <= 1)
        np.fill_diagonal(adj, False)
        edges = np.argwhere(np.triu(adj, k=1))
        if len(edges) == 0:
            return float(n)
        X = cp.Variable((n, n), symmetric=True)
        cons = [X >> 0, cp.trace(X) == 1, X[edges[:, 0], edges[:, 1]] == 0]
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        prob.solve(solver="CLARABEL")
        return float(prob.value)

    results: dict[str, Any] = {}
    for d in (1, 2, 3):
        p = 7
        N = p ** d
        all_coords = unpack_indices(np.arange(N, dtype=np.int64), p, d)
        theta_d = VARTHETA_C7 ** d

        # 1. Modular F_7 isotropic spheres S_t = {x : sum x_j^2 == t mod 7}
        mod_r = np.sum(all_coords * all_coords, axis=1) % p
        mod_res = {}
        for t in range(p):
            sub = all_coords[mod_r == t]
            if d <= 2:
                vt = vartheta_induced(sub, p)
                mod_res[str(t)] = {
                    "size": int(len(sub)),
                    "vartheta": round(vt, 8),
                    "ratio_to_theta_d": round(vt / theta_d, 8),
                    "ratio_to_size": round(vt / len(sub), 8) if len(sub) > 0 else 0.0,
                }
            else:
                mod_res[str(t)] = {"size": int(len(sub))}
        # 2. Integer centered Behrend spheres S_R = {x : sum tilde(x_j)^2 == R}
        cx = centered_rep(all_coords, p)
        int_r = np.sum(cx * cx, axis=1)
        vals = sorted(np.unique(int_r).tolist())
        int_res = {}
        max_int_vt = 0.0
        for R_val in vals:
            sub = all_coords[int_r == R_val]
            if d <= 2 or len(sub) <= 50:
                vt = vartheta_induced(sub, p)
                if vt > max_int_vt:
                    max_int_vt = vt
                int_res[str(R_val)] = {
                    "size": int(len(sub)),
                    "vartheta": round(vt, 8),
                    "ratio_to_theta_d": round(vt / theta_d, 8),
                }
            else:
                int_res[str(R_val)] = {"size": int(len(sub)), "skipped_large_sdp": True}

        entry: dict[str, Any] = {
            "theta_d": round(theta_d, 8),
            "mod_F7_spheres": mod_res,
            "int_behrend_spheres": int_res,
        }
        if d <= 2:
            max_mod = max(v["vartheta"] for v in mod_res.values())
            sum_mod = sum(v["vartheta"] for v in mod_res.values())
            entry["max_mod_vartheta_ratio"] = round(max_mod / theta_d, 8)
            entry["sum_mod_vartheta_over_theta_d"] = round(sum_mod / theta_d, 8)
            entry["max_int_vartheta_ratio"] = round(max_int_vt / theta_d, 8)
        results[f"d{d}"] = entry
    return results


def exact_factored_gauss_sum_spectrum() -> dict[str, Any]:
    """Exact analytic Fourier transform & Lovasz-active energy of modular isotropic spheres S_t for d=1..7."""
    p = 7
    omega = np.exp(2j * math.pi * np.arange(p) / p)
    # 1D Gauss sum G(a, xi) = sum_{x=0}^{6} omega^{a x^2 - xi x}
    G = np.zeros((p, p), dtype=np.complex128)
    xs = np.arange(p)
    for a in range(p):
        for xi in range(p):
            G[a, xi] = np.sum(omega[(a * xs * xs - xi * xs) % p])
    # Exact 1D Lovasz umbrella Fourier transform: Khat(xi) = 1 + 2*alpha1*cos(2*pi*xi/7)
    Khat_1d = 1.0 + 2.0 * ALPHA1_C7 * np.cos(2.0 * math.pi * xs / p)
    Khat_1d[np.abs(Khat_1d) < 1e-12] = 0.0

    # For S_t = {x in F_7^d : sum x_j^2 = t mod 7}:
    #   1_{S_t}(x) = (1/7) sum_{a=0}^6 omega^{a(sum x_j^2 - t)}
    #   hat(1_{S_t})(xi) = (1/7) sum_{a=0}^6 omega^{-at} prod_{j=1}^d G(a, xi_j)
    # Exact factored sums over xi in F_7^d (by expanding |hat|^2 = (1/49) sum_{a,b} omega^{(b-a)t} prod_j G(a,xi_j) conj(G(b,xi_j))):
    #   sum_xi Khat^d(xi) |hat(1_{S_t})(xi)|^2 = (1/49) sum_{a,b} omega^{(b-a)t} (sum_{xi_1} Khat_1d(xi_1) G(a,xi_1) conj(G(b,xi_1)))^d !
    M_K = np.zeros((p, p), dtype=np.complex128)
    M_1 = np.zeros((p, p), dtype=np.complex128)
    for a in range(p):
        for b in range(p):
            M_K[a, b] = np.sum(Khat_1d * G[a] * np.conj(G[b]))
            M_1[a, b] = np.sum(G[a] * np.conj(G[b]))

    out = {}
    for d in range(1, 8):
        sizes = {}
        theta_gauss_ratios = {}
        for t in range(p):
            # Exact size |S_t| = (1/7) sum_a omega^{-at} G(a,0)^d
            sz = float(np.real(np.sum(omega[(-np.arange(p) * t) % p] * (G[:, 0] ** d)) / p))
            # Exact Lovasz kernel quadratic form: E_K(S_t) = (1/7^d) sum_xi Khat^d(xi) |hat(1_{S_t})(xi)|^2
            Ek = 0.0
            for a in range(p):
                for b in range(p):
                    Ek += omega[((b - a) * t) % p] * (M_K[a, b] ** d)
            Ek = float(np.real(Ek) / (49.0 * (p ** d)))
            # Recall: for any independent set I subset S_t, sum_{x,y in I} K_L(x-y) = |I|,
            # so E_K(S_t) / |S_t|^2 measures average inverse theta-like density.
            # Exact Cauchy-Schwarz bound from Khat >= 0 gives alpha(S_t) <= |S_t|^2 / E_K(S_t) ONLY if flat;
            # compute |S_t|^2 / (E_K(S_t) * vartheta^d) — compare directly to 1!
            cs_val = (sz * sz) / Ek if Ek > 0 else 0.0
            sizes[str(t)] = int(round(sz))
            theta_gauss_ratios[str(t)] = round(cs_val / (VARTHETA_C7 ** d), 8)
        out[f"d{d}"] = {
            "sizes": sizes,
            "max_size_over_7d": round(max(sizes.values()) / (p ** d), 8),
            "size_deviation_from_1_7": round(max(abs(v / (p ** d) - 1.0 / 7.0) for v in sizes.values()), 10),
            "gauss_sum_cancellation_ratio": round(abs(G[1, 0]) ** d / (p ** d), 10),
            "flat_K_ratio_to_theta_d": theta_gauss_ratios,
        }
    return out


def analyze_witness(name: str, pts: np.ndarray, p: int, is_indep_expected: bool,
                    g3_is_exact_max_half: int, g4_exact_max_m: int,
                    g4_top: int, g4_samples: int, run_greedy_quad: bool) -> dict[str, Any]:
    m, d = pts.shape
    N = p ** d
    mu = m / N
    if is_indep_expected:
        ok, bad = verify_independent_set(pts, p)
        assert ok, f"{name} failed independence check! bad={bad}"
    else:
        ok, bad = verify_independent_set(pts, p)

    g2, r, _ = compute_shift_hist_and_g2(pts, p)
    g2_rand_exact = exact_random_g2_hypergeom(N, m)
    g3_info = compute_g3(pts, p, r, g2, exact_max_half=g3_is_exact_max_half,
                         is_top_exact=20 if d >= 7 else 60, is_samples=40 if d >= 7 else 150, seed=42 + d)
    g4_info = compute_g4(pts, p, r, g3_info["G3"], g3_info["method"] == "exact",
                         exact_max_m=g4_exact_max_m, is_top_exact=g4_top,
                         is_samples=g4_samples, seed=123 + d)
    aps = exact_ap_counts(pts, p)
    lin = linear_bohr_analysis(pts, p)
    beh = behrend_integer_shell_analysis(pts, p)
    inv_u3 = inverse_u3_derivative_analysis(pts, p, r, max_shifts=60 if d <= 6 else 40)
    rec_Q = np.asarray(inv_u3["recovered_Q"], dtype=np.int64)
    quad = quadratic_bohr_sweep(pts, p, lin["max_lin_bias"], inv_u3_Q=rec_Q, run_greedy=run_greedy_quad)

    return {
        "name": name,
        "p": p,
        "d": d,
        "N": N,
        "M": m,
        "density_mu": float(mu),
        "is_independent_set": ok,
        "max_r_nonzero": int(np.max(r[1:])),
        "max_r_nonzero_frac": float(np.max(r[1:]) / m),
        "U2": {
            "G2": g2,
            "G2_over_M3": float(g2 / (m ** 3)),
            "U2_norm": float((g2 / (N ** 3)) ** 0.25),
            "U2_rand_exact_hypergeom": float(g2_rand_exact),
            "G2_ratio_vs_exact_rand": float(g2 / g2_rand_exact),
        },
        "U3": g3_info,
        "U4": g4_info,
        "APs": aps,
        "linear_bohr": lin,
        "behrend_integer_shell": beh,
        "inverse_u3": inv_u3,
        "quadratic_bohr": quad,
        "baselines": {
            "local_decay_3_7_pow_d": float(LOCAL_DECAY ** d),
            "density_theta_over_7_pow_d": float(MU_THETA ** d),
            "rand_U3_G3_over_M4_leading": float(mu ** 4),
            "rand_U4_G4_over_M5_leading": float(mu ** 11),
        },
    }


def main() -> int:
    t_start = time.time()
    print("[p1_ac_w2] Building & verifying controls and staged record codes...", flush=True)

    c5_2_lin = np.array([[t, (2 * t) % 5] for t in range(5)], dtype=np.int64)
    c5_4_lin = np.array([[u, (2 * u) % 5, v, (2 * v) % 5] for u in range(5) for v in range(5)], dtype=np.int64)
    c5_4_nl = build_c5_nonlinear_keyed_flat_4d()
    c7_1 = np.array([[0], [2], [4]], dtype=np.int64)
    c7_2 = build_c7_2_opt_10()
    c7_3 = build_c7_3_opt_33()

    d4_108 = load_json_vertices("research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json")
    d5_367 = load_json_vertices("research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json")
    d6_1109 = load_txt_vertices("research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt")
    d7_3670 = load_txt_vertices("research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt")
    d7_3686 = load_txt_vertices("research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt")

    # Matched-size random baselines in Z_7^d
    rng = np.random.default_rng(20261220)
    rand_sets = {}
    for d, m in [(4, 108), (5, 367), (6, 1109), (7, 3686)]:
        flat = rng.choice(7 ** d, size=m, replace=False)
        rand_sets[d] = unpack_indices(flat, 7, d)

    specs = [
        ("C5_2_lin", c5_2_lin, 5, True, 100000, 200, 50, 0, True),
        ("C5_4_lin", c5_4_lin, 5, True, 100000, 200, 50, 0, True),
        ("C5_4_nl_keyed_flat", c5_4_nl, 5, True, 100000, 200, 50, 0, True),
        ("C7_1_opt3", c7_1, 7, True, 100000, 200, 50, 0, True),
        ("C7_2_opt10", c7_2, 7, True, 100000, 200, 50, 0, True),
        ("C7_3_opt33", c7_3, 7, True, 100000, 200, 50, 0, True),
        ("C7_4_rec108", d4_108, 7, True, 100000, 120, 40, 0, True),
        ("C7_5_rec367", d5_367, 7, True, 100000, 120, 15, 40, True),
        ("C7_6_rec1109", d6_1109, 7, True, 100000, 120, 10, 30, False),
        ("C7_7_rec3670", d7_3670, 7, True, 100000, 120, 4, 10, False),
        ("C7_7_rec3686", d7_3686, 7, True, 100000, 120, 4, 10, False),
        ("RAND_7_4_108", rand_sets[4], 7, False, 100000, 120, 30, 0, True),
        ("RAND_7_5_367", rand_sets[5], 7, False, 100000, 120, 10, 30, False),
        ("RAND_7_6_1109", rand_sets[6], 7, False, 100000, 120, 6, 15, False),
        ("RAND_7_7_3686", rand_sets[7], 7, False, 100000, 120, 4, 8, False),
    ]

    results = []
    for sp in specs:
        t0 = time.time()
        res = analyze_witness(*sp)
        results.append(res)
        print(
            f"  {res['name']:20s} M={res['M']:4d} | "
            f"U2/M3={res['U2']['G2_over_M3']:.5f} ({res['U2']['G2_ratio_vs_exact_rand']:5.2f}xR) | "
            f"U3/M4={res['U3']['G3_over_M4']:.5f} [{res['U3']['method'][:6]}] | "
            f"U4/M5={res['U4']['G4_over_M5']:.5f} [{res['U4']['method'][:6]}] | "
            f"lin={res['linear_bohr']['max_lin_bias']:.4f} quad={res['quadratic_bohr']['best_quad_bias']:.4f} ({res['quadratic_bohr']['quad_over_lin_ratio']:.2f}x,{res['quadratic_bohr']['best_quad_kind']}) | "
            f"q1sh={res['quadratic_bohr']['best_quad_1shell_frac']:.3f} q3sh={res['quadratic_bohr']['best_quad_3shell_frac']:.3f} | "
            f"beh_pkR={res['behrend_integer_shell']['shifted_peak_ratio']:.2f} | "
            f"dt={time.time()-t0:.2f}s",
            flush=True,
        )

    print("[p1_ac_w2] Running exact Behrend shell vartheta SDPs (d=1,2,3)...", flush=True)
    shell_sdp = behrend_shell_vartheta_tests()
    print("[p1_ac_w2] Computing exact factored Gauss-sum spectrum (d=1..7)...", flush=True)
    gauss_spec = exact_factored_gauss_sum_spectrum()

    # Decay-rate summary across d=4,5,6,7 record codes (best record at d=7 = 3686, and also 3670)
    by_name = {r["name"]: r for r in results}
    rec_seq = [
        by_name["C7_4_rec108"],
        by_name["C7_5_rec367"],
        by_name["C7_6_rec1109"],
        by_name["C7_7_rec3686"],
    ]
    def log_slope_base(ds: list[int], ys: list[float]) -> float:
        xs = np.array(ds, dtype=np.float64)
        lny = np.log(np.maximum(np.array(ys, dtype=np.float64), 1e-300))
        slope = float(np.polyfit(xs, lny, 1)[0])
        return float(math.exp(slope))

    ds = [4, 5, 6, 7]
    decay_summary = {
        "dims": ds,
        "local_decay_3_7": LOCAL_DECAY,
        "theta_over_7_density": MU_THETA,
        "U2_G2_over_M3": [r["U2"]["G2_over_M3"] for r in rec_seq],
        "U2_G2_over_M3_base": log_slope_base(ds, [r["U2"]["G2_over_M3"] for r in rec_seq]),
        "U2_ratio_vs_rand": [r["U2"]["G2_ratio_vs_exact_rand"] for r in rec_seq],
        "U3_G3_over_M4": [r["U3"]["G3_over_M4"] for r in rec_seq],
        "U3_G3_over_M4_base": log_slope_base(ds, [r["U3"]["G3_over_M4"] for r in rec_seq]),
        "U3_rand_ratio": [r["U3"]["U3_rand_ratio"] for r in rec_seq],
        "U4_G4_over_M5": [r["U4"]["G4_over_M5"] for r in rec_seq],
        "U4_G4_over_M5_base": log_slope_base(ds, [r["U4"]["G4_over_M5"] for r in rec_seq]),
        "U4_rand_ratio": [r["U4"]["U4_rand_ratio"] for r in rec_seq],
        "max_lin_bias": [r["linear_bohr"]["max_lin_bias"] for r in rec_seq],
        "max_lin_bias_base": log_slope_base(ds, [r["linear_bohr"]["max_lin_bias"] for r in rec_seq]),
        "max_quad_bias": [r["quadratic_bohr"]["best_quad_bias"] for r in rec_seq],
        "max_quad_bias_base": log_slope_base(ds, [r["quadratic_bohr"]["best_quad_bias"] for r in rec_seq]),
        "quad_minus_lin": [r["quadratic_bohr"]["quad_minus_lin"] for r in rec_seq],
        "quad_over_lin_ratio": [r["quadratic_bohr"]["quad_over_lin_ratio"] for r in rec_seq],
        "behrend_shifted_var_drop": [1.0 - r["behrend_integer_shell"]["shifted_var_ratio"] for r in rec_seq],
        "behrend_shifted_peak_ratio": [r["behrend_integer_shell"]["shifted_peak_ratio"] for r in rec_seq],
        "deriv_max_bias": [r["inverse_u3"]["max_deriv_bias"] for r in rec_seq],
        "note_honest_distinction": (
            "All record-code measurements above are EMPIRICAL diagnostics on the 5 staged finite records "
            "(108, 367, 1109, 3670, 3686). Neither Gowers U^3/U^4 nor quadratic-Bohr nor Behrend-shell "
            "restrictions yield a CERTIFIED all-7^d-coordinate bound beating (3/7)^d at d=5,6,7 against "
            "arbitrary independent sets (or flat-spectrum pseudo-moments)."
        ),
    }

    output = {
        "agent": "p1_ac_w2",
        "pod": "pod1_transplant",
        "subteam": "additive_combinatorics",
        "runtime_seconds": round(time.time() - t_start, 3),
        "witness_results": results,
        "decay_summary_d4_to_d7": decay_summary,
        "behrend_shell_vartheta_sdps": shell_sdp,
        "exact_factored_gauss_sum_spectrum": gauss_spec,
    }
    out_path = OUT_DIR / "output.json"
    with out_path.open("w", encoding="utf-8") as fh:
        json.dump(output, fh, indent=2)
    print(f"[p1_ac_w2] Wrote {out_path} in {time.time()-t_start:.2f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
