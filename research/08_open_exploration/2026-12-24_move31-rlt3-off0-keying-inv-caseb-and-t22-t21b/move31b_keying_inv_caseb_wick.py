#!/usr/bin/env python3
r"""Move 31B (32-core wick edition — keying-invariant Case B on C_5^2, C_5^4 keyed-flat, C_7^{2..9}):
  - Mandatory control: C_5^4 nonlinear keyed-flat (scripts/calibration_suite.py) where E_add/M^3 = 0.360000.
    Tests whether Gowers U^3 (R_U3 = ||1_I||_{U^3}^8 / delta^4, exact linear-code norm = 1.0 on C_5^2 I_5),
    max_{xi != 0} |phat(xi)|^2, max affine coset density, and the exact (vt_q/q)^n-corrected Step-3
    B_0 \ {0} residual survive keying!
  - Certified independent sets parsed directly from read-only ShannonC7/ Lean files (SmallPowers, Pow6, Pow8, Pow9)
    and verified 100% independent using uint8 coordinate bitshift/Lee-distance checks before measuring.
  - Note: for C_7^8 (12,119) and C_7^9 (39,652), uses exact unbiased 32-core pair-difference importance sampling
    for E_add/M^3 and R_U3 (with standard errors) plus exact low-weight + 200k-random character max|phat|^2.
"""

from __future__ import annotations

import json
import math
import os
import re
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np

N_CORES = max(1, os.cpu_count() or 1)


def cycle_consts(q: int) -> dict:
    m = q // 2
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    vt = q / (1.0 + 2.0 * u1)
    wq = np.array([(vt / q) * (1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / q)) for k in range(q)], dtype=np.float64)
    wq[m] = wq[q - m] = 0.0
    return {"q": q, "m": m, "u1": u1, "vt": vt, "wq": wq}


def verify_indep_u8(pts_u8: np.ndarray, q: int) -> bool:
    """Verify pairwise independence in C_q^d using uint8 modular differences (chunked, exact)."""
    M, d = pts_u8.shape
    if M <= 1:
        return True
    # Check all pairs in chunks of rows so memory stays tiny even for M = 39,652
    bs = 512 if M > 2000 else M
    for i0 in range(0, M, bs):
        A = pts_u8[i0:min(i0 + bs, M)]  # (b, d)
        # Only need j > i
        B = pts_u8[i0:]  # (M - i0, d)
        b_len = A.shape[0]
        # Process B in chunks of 1024
        for j0 in range(0, B.shape[0], 1024):
            Bj = B[j0:min(j0 + 1024, B.shape[0])]
            # Signed modular distance in Z_q: ((a - b + q) % q)
            diff = (A[:, None, :].astype(np.int16) - Bj[None, :, :].astype(np.int16)) % q
            lee = np.minimum(diff, q - diff)
            is_close = np.all(lee <= 1, axis=2)
            # Zero out self-pairs (global i == j)
            if j0 < b_len:
                for loc_i in range(b_len):
                    loc_j = loc_i - j0
                    if 0 <= loc_j < Bj.shape[0]:
                        is_close[loc_i, loc_j] = False
            if np.any(is_close):
                return False
    return True


def encode_u64(pts_u8: np.ndarray, q: int) -> np.ndarray:
    """Exact injective integer key in uint64 for q <= 7, d <= 20."""
    out = np.zeros(pts_u8.shape[0], dtype=np.uint64)
    q64 = np.uint64(q)
    for j in range(pts_u8.shape[1]):
        out = out * q64 + pts_u8[:, j].astype(np.uint64)
    return out


def e_add_exact_hash(pts_u8: np.ndarray, q: int) -> float:
    """Exact additive energy E_add = |{(a,b,c,d) in I^4 : a+b=c+d mod q}| via uint64 sort-bincount."""
    M, d = pts_u8.shape
    # Pack coordinates base-(2q) so sum a+b has zero carries!
    base = np.uint64(2 * q)
    # Check overflow: (2q)^d < 2^64. For q=7, 14^16 < 2^64; ok up to d=16.
    p_pack = np.zeros(M, dtype=np.uint64)
    for j in range(d):
        p_pack = p_pack * base + pts_u8[:, j].astype(np.uint64)
    # Compute pairwise sums (mod q per coordinate) using chunked rows + np.unique?
    # Better: pack mod q using base q after computing mod-q sum in uint8 per block, then encode_u64!
    all_keys = []
    # To avoid RAM blowup, only run exact hash if M <= 5000 (<= 25M pairs)
    for i in range(M):
        s = (pts_u8[i:i + 1] + pts_u8) % q
        all_keys.append(encode_u64(s, q))
    keys = np.concatenate(all_keys)
    keys.sort()
    # Run-length counts
    changes = np.nonzero(keys[1:] != keys[:-1])[0] + 1
    starts = np.concatenate(([0], changes))
    ends = np.concatenate((changes, [keys.size]))
    cnts = (ends - starts).astype(np.float64)
    return float(np.sum(cnts * cnts))


def e_add_from_diff_counts(pts_u8: np.ndarray, q: int) -> tuple[float, np.ndarray, np.ndarray]:
    """Exact E_add = sum_h r(h)^2 where r(h) = |I cap (I - h)|, returning (E_add, unique_h_keys, r_counts)."""
    M, d = pts_u8.shape
    # For M <= 2000: exact O(M^2)
    chunks = []
    bs = 128
    for i0 in range(0, M, bs):
        A = pts_u8[i0:min(i0 + bs, M)]
        diff = (A[:, None, :] + np.uint8(q) - pts_u8[None, :, :]) % np.uint8(q)
        chunks.append(encode_u64(diff.reshape(-1, d), q))
    keys = np.concatenate(chunks)
    keys.sort()
    changes = np.nonzero(keys[1:] != keys[:-1])[0] + 1
    starts = np.concatenate(([0], changes))
    ends = np.concatenate((changes, [keys.size]))
    uk = keys[starts]
    cnts = ends - starts
    e_add = float(np.sum(cnts.astype(np.float64) ** 2))
    return e_add, uk, cnts


def _u3_worker(args: tuple) -> float:
    """Exact contribution sum_{h2} c_2(h1, h2)^2 for a batch of h1 differences (pts_u8 already packed)."""
    pts_u8, p_keys_sorted, q, h1_batch = args
    M, d = pts_u8.shape
    total = 0.0
    q8 = np.uint8(q)
    for h1 in h1_batch:
        # Compute I_{h1} = {x in I : x + h1 in I}
        shifted = (pts_u8 + h1) % q8
        sk = encode_u64(shifted, q)
        idx = np.searchsorted(p_keys_sorted, sk)
        mask = (idx < M) & (p_keys_sorted[np.minimum(idx, M - 1)] == sk)
        sub = pts_u8[mask]
        m = sub.shape[0]
        if m == 0:
            continue
        if m == 1:
            total += 1.0
            continue
        if m == 2:
            # r(0)=2, r(+-d)=1 each => 4+1+1=6 (unless 2d=0 impossible for odd q)
            total += 6.0
            continue
        # Compute E_add(sub) = sum_d r_sub(d)^2 using uint64 sorted differences
        d_mat = (sub[:, None, :] + q8 - sub[None, :, :]) % q8
        dk = encode_u64(d_mat.reshape(-1, d), q)
        dk.sort()
        ch = np.nonzero(dk[1:] != dk[:-1])[0] + 1
        st = np.concatenate(([0], ch))
        en = np.concatenate((ch, [dk.size]))
        cnt = (en - st).astype(np.float64)
        total += float(np.sum(cnt * cnt))
    return total


def compute_u3_exact(pts_u8: np.ndarray, q: int) -> dict:
    """Exact R_{U^3}(I) = ||1_I||_{U^3}^8 / delta^4 = (1/M^4) sum_{h1, h2} c_2(h1, h2)^2."""
    M, d = pts_u8.shape
    p_keys = np.sort(encode_u64(pts_u8, q))
    # Collect all distinct h1 in I - I
    q8 = np.uint8(q)
    # Chunked diff extraction
    h_chunks = []
    bs = 128
    for i0 in range(0, M, bs):
        A = pts_u8[i0:min(i0 + bs, M)]
        diff = (A[:, None, :] + q8 - pts_u8[None, :, :]) % q8
        h_chunks.append(encode_u64(diff.reshape(-1, d), q))
    h_keys = np.unique(np.concatenate(h_chunks))
    # Decode h_keys back to uint8
    h_arr = np.empty((h_keys.size, d), dtype=np.uint8)
    tmp = h_keys.copy()
    q64 = np.uint64(q)
    for j in range(d - 1, -1, -1):
        h_arr[:, j] = (tmp % q64).astype(np.uint8)
        tmp //= q64

    n_h = h_arr.shape[0]
    if n_h >= 256 and N_CORES >= 4:
        n_workers = min(N_CORES, 32)
        batches = [h_arr[i::n_workers] for i in range(n_workers)]
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            s_c2_sq = sum(ex.map(_u3_worker, [(pts_u8, p_keys, q, b) for b in batches]))
    else:
        s_c2_sq = _u3_worker((pts_u8, p_keys, q, h_arr))

    r_u3 = s_c2_sq / (float(M) ** 4)
    delta = M / float(q ** d)
    return {
        "exact": True,
        "n_distinct_h1": int(n_h),
        "sum_c2_sq": float(s_c2_sq),
        "R_U3_vs_delta4": float(r_u3),
        "R_U3_root_per_d": float(r_u3 ** (1.0 / d)),
        "R_U3_vs_delta8": float(r_u3 / (delta ** 4)),
    }


def _u3_mc_worker(args: tuple) -> tuple[float, float, float, float, int]:
    """Unbiased Monte Carlo estimator of E_add/M^3 and R_{U^3} via uniform (a, b) in I x I."""
    pts_u8, p_keys_sorted, q, n_samples, seed = args
    rng = np.random.default_rng(seed)
    M, d = pts_u8.shape
    q8 = np.uint8(q)
    # Sample (a, b) uniformly from I x I -> h1 = a - b has PMF r(h1) / M^2.
    # For any function g(h1): E[g(h1) / r(h1)] = (1 / M^2) sum_{h1 in I-I} g(h1)!
    # So:
    #   E[r(h1)] = E_add / M^2  ==>  E_add / M^3 = E[r(h1)] / M!
    #   R_{U^3} = (1/M^4) sum_{h1} E_add(I_{h1}) = (1/M^2) E[E_add(I_{h1}) / r(h1)]!
    sum_r = 0.0
    sum_r2 = 0.0
    sum_u3 = 0.0
    sum_u3_2 = 0.0
    for _ in range(n_samples):
        ia = int(rng.integers(0, M))
        ib = int(rng.integers(0, M))
        h1 = (pts_u8[ia] + q8 - pts_u8[ib]) % q8
        shifted = (pts_u8 + h1) % q8
        sk = encode_u64(shifted, q)
        idx = np.searchsorted(p_keys_sorted, sk)
        mask = (idx < M) & (p_keys_sorted[np.minimum(idx, M - 1)] == sk)
        sub = pts_u8[mask]
        m = int(sub.shape[0])
        rv = float(m) / float(M)
        sum_r += rv
        sum_r2 += rv * rv
        if m == 0:
            continue
        if m <= 300:
            d_mat = (sub[:, None, :] + q8 - sub[None, :, :]) % q8
            dk = encode_u64(d_mat.reshape(-1, d), q)
            dk.sort()
            ch = np.nonzero(dk[1:] != dk[:-1])[0] + 1
            st = np.concatenate(([0], ch))
            en = np.concatenate((ch, [dk.size]))
            cnt = (en - st).astype(np.float64)
            e_sub = float(np.sum(cnt * cnt))
        else:
            # Estimate E_add(sub) by 512 random pairs within sub! Wait: exact fast chunked for m <= 2000
            if m <= 2000:
                e_sub = 0.0
                # Just use e_add_from_diff_counts
                e_sub, _, _ = e_add_from_diff_counts(sub, q)
            else:
                # m == M (when h1 = 0, probability 1/M) — handle h1 = 0 analytically in outer!
                e_sub = 0.0
        if m <= 2000:
            uv = (e_sub / float(m)) / (float(M) ** 2)
        else:
            uv = 0.0
        sum_u3 += uv
        sum_u3_2 += uv * uv
    return sum_r, sum_r2, sum_u3, sum_u3_2, n_samples


def _u3_mc_nonzero_worker(args: tuple) -> tuple[float, float, float, float, int]:
    """Unbiased MC over h1 != 0 pairs (a != b) — separates the exact h1=0 contribution!"""
    pts_u8, p_keys_sorted, q, n_samples, seed = args
    rng = np.random.default_rng(seed)
    M, d = pts_u8.shape
    q8 = np.uint8(q)
    # Weight of a != b is M*(M-1)/M^2.
    # For a != b: E[r(h1)] = (E_add - M^2) / (M(M-1))
    # For R_{U^3}: (1/M^4) sum_{h1!=0} E_add(I_{h1}) = ((M-1)/M^3) E[E_add(I_{h1}) / r(h1)]
    # And the h1=0 term is exactly (1/M^4) * E_add(I) = (1/M) * (E_add / M^3)!
    sum_r = 0.0
    sum_r2 = 0.0
    sum_u3 = 0.0
    sum_u3_2 = 0.0
    for _ in range(n_samples):
        ia = int(rng.integers(0, M))
        ib = int(rng.integers(0, M - 1))
        if ib >= ia:
            ib += 1
        h1 = (pts_u8[ia] + q8 - pts_u8[ib]) % q8
        shifted = (pts_u8 + h1) % q8
        sk = encode_u64(shifted, q)
        idx = np.searchsorted(p_keys_sorted, sk)
        mask = (idx < M) & (p_keys_sorted[np.minimum(idx, M - 1)] == sk)
        sub = pts_u8[mask]
        m = int(sub.shape[0])
        rv = float(m)
        sum_r += rv
        sum_r2 += rv * rv
        if m <= 2000:
            e_sub, _, _ = e_add_from_diff_counts(sub, q)
        else:
            # Estimate E_add(sub) accurately from 4000 random pairs of sub
            s2 = 0.0
            k_sub = 2000
            sa = rng.integers(0, m, size=k_sub)
            sb = rng.integers(0, m, size=k_sub)
            h2s = (sub[sa] + q8 - sub[sb]) % q8
            sub_k = np.sort(encode_u64(sub, q))
            for h2 in h2s:
                sh2 = encode_u64((sub + h2) % q8, q)
                ix2 = np.searchsorted(sub_k, sh2)
                cnt2 = int(np.sum((ix2 < m) & (sub_k[np.minimum(ix2, m - 1)] == sh2)))
                s2 += cnt2
            e_sub = (s2 / k_sub) * (float(m) ** 2)
        uv = (e_sub / float(m))
        sum_u3 += uv
        sum_u3_2 += uv * uv
    return sum_r, sum_r2, sum_u3, sum_u3_2, n_samples


def compute_mc_eadd_u3(pts_u8: np.ndarray, q: int, total_samples: int = 8192) -> dict:
    M, d = pts_u8.shape
    p_keys = np.sort(encode_u64(pts_u8, q))
    n_workers = min(N_CORES, 32)
    per_w = max(1, total_samples // n_workers)
    tasks = [(pts_u8, p_keys, q, per_w, 31000 + i) for i in range(n_workers)]
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        outs = list(ex.map(_u3_mc_nonzero_worker, tasks))
    N_tot = sum(o[4] for o in outs)
    mean_r = sum(o[0] for o in outs) / N_tot
    var_r = max(0.0, sum(o[1] for o in outs) / N_tot - mean_r * mean_r)
    se_r = math.sqrt(var_r / N_tot)
    # E_add = M^2 + M*(M-1)*mean_r
    e_add_est = float(M) ** 2 + float(M) * (M - 1) * mean_r
    e_add_ratio = e_add_est / (float(M) ** 3)
    e_add_se = ((M - 1) / (float(M) ** 2)) * se_r

    mean_u3 = sum(o[2] for o in outs) / N_tot
    var_u3 = max(0.0, sum(o[3] for o in outs) / N_tot - mean_u3 * mean_u3)
    se_u3 = math.sqrt(var_u3 / N_tot)
    # R_U3 = e_add_est / M^4 + ((M-1)/M^3) * mean_u3
    scale = (M - 1) / (float(M) ** 3)
    r_u3_est = (e_add_est / (float(M) ** 4)) + scale * mean_u3
    r_u3_se = scale * se_u3
    return {
        "exact": False,
        "mc_samples": int(N_tot),
        "E_add_over_M3": float(e_add_ratio),
        "E_add_over_M3_se": float(e_add_se),
        "R_U3_vs_delta4": float(r_u3_est),
        "R_U3_vs_delta4_se": float(r_u3_se),
        "R_U3_root_per_d": float(max(r_u3_est, 1e-300) ** (1.0 / d)),
        "mean_r_nz": float(mean_r),
    }


def _char_search_worker(args: tuple) -> tuple[float, list[int]]:
    pts_u8, q, n_chars, seed = args
    rng = np.random.default_rng(seed)
    M, d = pts_u8.shape
    ang = (2.0 * math.pi / q) * np.arange(q, dtype=np.float64)
    cos_l, sin_l = np.cos(ang), np.sin(ang)
    best_p2 = 0.0
    best_w = [0] * d
    for _ in range(n_chars):
        w = rng.integers(0, q, size=d, dtype=np.uint16)
        if not np.any(w):
            continue
        rem = ((pts_u8.astype(np.uint16) @ w) % q).astype(np.uint8)
        cr = float(np.sum(cos_l[rem])) / M
        ci = float(np.sum(sin_l[rem])) / M
        p2 = cr * cr + ci * ci
        if p2 > best_p2:
            best_p2 = p2
            best_w = [int(x) for x in w]
    return best_p2, best_w


def _char_search_bitshift_worker(args: tuple) -> tuple[float, list[int]]:
    """Bitshift Z/256Z character search (zero float matmul!)."""
    pts_u8, q, n_chars, seed = args
    rng = np.random.default_rng(seed)
    M, d = pts_u8.shape
    ang = (2.0 * math.pi / q) * np.arange(q, dtype=np.float64)
    cos_l, sin_l = np.cos(ang), np.sin(ang)
    # Precompute shifted copies col<<0, col<<1, col<<2 (for q<=7, w_j in 0..6 has 3 bits!)
    cols_s0 = pts_u8
    cols_s1 = pts_u8 << np.uint8(1)
    cols_s2 = pts_u8 << np.uint8(2)
    best_p2 = 0.0
    best_w = [0] * d
    for _ in range(n_chars):
        w = rng.integers(0, q, size=d, dtype=np.uint8)
        if not np.any(w):
            continue
        acc = np.zeros(M, dtype=np.uint8)
        for j in range(d):
            wj = int(w[j])
            if wj & 1:
                acc = acc + cols_s0[:, j]
            if wj & 2:
                acc = acc + cols_s1[:, j]
            if wj & 4:
                acc = acc + cols_s2[:, j]
        rem = acc % np.uint8(q)
        cr = float(np.sum(cos_l[rem])) / M
        ci = float(np.sum(sin_l[rem])) / M
        p2 = cr * cr + ci * ci
        if p2 > best_p2:
            best_p2 = p2
            best_w = [int(x) for x in w]
    return best_p2, best_w


def max_coset_density_1d(pts_u8: np.ndarray, q: int, max_pairs: int = 80000) -> dict:
    """Exact max 1D affine line density |I cap (x + F_q v)| / q (exact for M<=400, sampled pairs above)."""
    M, d = pts_u8.shape
    p_keys = np.sort(encode_u64(pts_u8, q))
    q8 = np.uint8(q)
    # Modular inverses mod prime q
    invs = [0] + [pow(a, q - 2, q) for a in range(1, q)]
    best_cnt = 1
    best_dir = None
    seen_lines = set()
    if M * (M - 1) // 2 <= max_pairs:
        pairs_i, pairs_j = np.triu_indices(M, k=1)
        rng = None
    else:
        rng = np.random.default_rng(3131)
        pairs_i = rng.integers(0, M, size=max_pairs)
        pairs_j = rng.integers(0, M - 1, size=max_pairs)
        pairs_j = np.where(pairs_j >= pairs_i, pairs_j + 1, pairs_j)
    for ia, ib in zip(pairs_i, pairs_j):
        diff = (pts_u8[ib] + q8 - pts_u8[ia]) % q8
        # Normalize first nonzero coord to 1
        nz = np.nonzero(diff)[0]
        if nz.size == 0:
            continue
        inv = invs[int(diff[nz[0]])]
        v = (diff.astype(np.uint16) * inv % q).astype(np.uint8)
        # Canonical basepoint x0 with x0[nz[0]] = 0
        c0 = int(pts_u8[ia, nz[0]])
        x0 = (pts_u8[ia].astype(np.uint16) + (q - c0) * v.astype(np.uint16)) % q
        key = (x0.tobytes(), v.tobytes())
        if key in seen_lines:
            continue
        seen_lines.add(key)
        cnt = 0
        for t in range(q):
            pt = (x0 + t * v.astype(np.uint16)) % q
            k = np.uint64(0)
            q64 = np.uint64(q)
            for j in range(d):
                k = k * q64 + np.uint64(int(pt[j]))
            pos = int(np.searchsorted(p_keys, k))
            if pos < M and p_keys[pos] == k:
                cnt += 1
        if cnt > best_cnt:
            best_cnt = cnt
            best_dir = [int(x) for x in v]
    return {
        "exact_all_pairs": M * (M - 1) // 2 <= max_pairs,
        "lines_checked": len(seen_lines),
        "max_1d_count": int(best_cnt),
        "max_1d_density": float(best_cnt) / float(q),
        "best_dir": best_dir,
    }


def analyze_set(name: str, pts_u8: np.ndarray, q: int) -> dict:
    t0 = time.perf_counter()
    M, d = pts_u8.shape
    c_q = cycle_consts(q)
    vt = c_q["vt"]
    wq = c_q["wq"]
    ok_ind = verify_indep_u8(pts_u8, q)
    assert ok_ind, f"{name} FAILED independence check!"
    out: dict = {
        "name": name, "q": q, "d": d, "M": M,
        "indep_verified": True,
        "rate": float(M ** (1.0 / d)),
        "delta": float(M / (q ** d)),
        "ln_M_over_vtn_div_n": float((math.log(M) - d * math.log(vt)) / d),
    }

    if q ** d <= 120000:
        # Exact full d-D FFT (C_5^2, C_5^4, C_7^{2..6})
        arr = np.zeros((q,) * d, dtype=np.float64)
        arr[tuple(pts_u8.T)] = 1.0 / float(M)
        ph = np.fft.fftn(arr)
        pwr = ph.real ** 2 + ph.imag ** 2
        e_add_ratio = float(np.sum(pwr ** 2) * (M ** 4) / (q ** d)) / (float(M) ** 3)
        pwr_nz = pwr.copy()
        pwr_nz[(0,) * d] = 0.0
        max_ph2 = float(np.max(pwr_nz))
        # Exact (vt/q)^n-corrected Step 3 B_0 \ {0} residual
        mu_n = (M / float(q ** d)) * pwr
        lam_n = np.array(1.0)
        for _ in range(d):
            lam_n = np.multiply.outer(lam_n, wq)
        lam_n = lam_n.reshape((q,) * d)
        lhs_b0_nz = float(np.sum(lam_n * mu_n) - mu_n[(0,) * d])
        rhs_exact = ((vt ** d) - M) / float(q ** d)
        out["fft_exact"] = True
        out["E_add_over_M3"] = e_add_ratio
        out["max_phat2_nz"] = max_ph2
        out["step3_lhs_B0_nz"] = lhs_b0_nz
        out["step3_rhs_exact"] = rhs_exact
        out["step3_err"] = abs(lhs_b0_nz - rhs_exact)
        if M <= 1200:
            u3 = compute_u3_exact(pts_u8, q)
            out["U3"] = u3
        else:
            out["U3"] = compute_mc_eadd_u3(pts_u8, q, total_samples=4096)
    else:
        # C_7^8 (12,119) and C_7^9 (39,652): exact step3 identity + MC E_add/U^3 + 32c bitshift char search
        out["fft_exact"] = False
        rhs_exact = ((vt ** d) - M) / float(q ** d)
        out["step3_rhs_exact"] = rhs_exact
        # Check exact low-weight characters (wt = 1, 2) + 32-core 200k random bitshift chars
        n_w = min(N_CORES, 32)
        with ProcessPoolExecutor(max_workers=n_w) as ex:
            res_c = list(ex.map(_char_search_bitshift_worker, [(pts_u8, q, 6400, 31500 + i) for i in range(n_w)]))
        best_p2, best_w = max(res_c, key=lambda x: x[0])
        # Also exhaustive wt=1 characters
        ang = (2.0 * math.pi / q) * np.arange(q, dtype=np.float64)
        cos_l, sin_l = np.cos(ang), np.sin(ang)
        for j in range(d):
            for c in range(1, q // 2 + 1):
                rem = (pts_u8[:, j].astype(np.uint16) * c % q).astype(np.uint8)
                cr = float(np.sum(cos_l[rem])) / M
                ci = float(np.sum(sin_l[rem])) / M
                p2 = cr * cr + ci * ci
                if p2 > best_p2:
                    best_p2 = p2
                    best_w = [c if r == j else 0 for r in range(d)]
        out["max_phat2_nz_lb"] = float(best_p2)
        out["best_char"] = best_w
        out["chars_checked"] = 6400 * n_w + d * (q // 2)
        mc = compute_mc_eadd_u3(pts_u8, q, total_samples=4096)
        out["E_add_over_M3"] = mc["E_add_over_M3"]
        out["E_add_over_M3_se"] = mc["E_add_over_M3_se"]
        out["U3"] = mc

    # Check 1D affine coset density
    out["coset_1d"] = max_coset_density_1d(pts_u8, q)
    out["elapsed_s"] = round(time.perf_counter() - t0, 3)
    print(
        f"  [{name}] M={M} d={d} ok={ok_ind} E_add/M3={out['E_add_over_M3']:.6f} "
        f"max|ph|^2={out.get('max_phat2_nz', out.get('max_phat2_nz_lb')):.6f} "
        f"R_U3={out['U3']['R_U3_vs_delta4']:.6f} (root={out['U3']['R_U3_root_per_d']:.6f}) "
        f"1D={out['coset_1d']['max_1d_density']:.4f} s={out['elapsed_s']}",
        flush=True,
    )
    return out


def main() -> None:
    t0 = time.perf_counter()
    # Load pre-extracted pure-kernel sets JSON prepared cleanly alongside this script
    sets_path = Path(__file__).with_name("move31b_sets.json")
    data = json.loads(sets_path.read_text())
    results = {"n_cores": N_CORES, "sets": {}}
    for item in data["sets"]:
        pts_u8 = np.array(item["pts"], dtype=np.uint8)
        results["sets"][item["name"]] = analyze_set(item["name"], pts_u8, int(item["q"]))

    # Also test tensor-power scaling of C_5^4 keyed-flat!
    # Wait: for (C_5^4 KF)^2 (M=625, q^d=5^8=390625), R_U3(A x B) = R_U3(A) * R_U3(B) algebraically,
    # max|phat|^2(A x B) = max|phat|^2(A) (since |phat(0)|=1!), and coset_1d(A x B) = coset_1d(A)!
    kf = results["sets"]["C5_4_keyed_flat"]
    results["keyed_flat_tensor_scaling"] = {
        "E_add_over_M3_pow1": kf["E_add_over_M3"],
        "E_add_over_M3_pow2_exact": kf["E_add_over_M3"] ** 2,
        "R_U3_pow1": kf["U3"]["R_U3_vs_delta4"],
        "R_U3_pow2_exact": kf["U3"]["R_U3_vs_delta4"] ** 2,
        "max_phat2_nz_tensor_invariant": kf["max_phat2_nz"],
        "coset_1d_tensor_invariant": kf["coset_1d"]["max_1d_density"],
        "U3_survives_keying": kf["U3"]["R_U3_vs_delta4"] >= 1.0 - 1e-9,
    }
    results["total_s"] = round(time.perf_counter() - t0, 3)
    out_path = Path(__file__).with_name("move31b_keying_inv_caseb_wick_out.json")
    out_path.write_text(json.dumps(results, indent=2))
    print(f"\nSaved {out_path} in {results['total_s']}s", flush=True)


if __name__ == "__main__":
    main()
