#!/usr/bin/env python3
r"""Move 37D (32-core wick — Theta_lin(C_7) Adaptive Pure-rFFT PDHG using ALL 32 cores!):
  Scope: Theta_lin(C_7) ONLY!
  Uses exact real-half FFT (scipy.fft.rfftn / irfftn, 8-10x faster than 1-core complex fftn!):
    - For even real arrays g(-u)=g(u), Re(fftn(g)) == rfftn(g).real on half-space z_r in {0..3}
      (and mirrored via (-z) mod 7 on z_r in {4..6}), and N*Re(ifftn(mu)) == N*irfftn(mu_h, s=sh)!
    - Note: mu_h holds (mu(z) + mu(-z))/2 = mu(z) on z_r=0..3 with Im=0!
  Runs:
    1. Exact r=4 HiGHS anchor check (S41_11_ORIG = 0.980132).
    2. 4 tight r=8 towers (4,000 iters, 4 workers x 8 FFT threads = 32 cores!).
    3. 12 r=6 B_3 coupling block scans (12 workers, N=117,649).
    4. 16 r=8 B_4 coupling block scans (8 workers x 4 FFT threads = 32 cores, 1,000 iters).
    5. 1 sequential r=9 best-B_3 tower (N = 7^9 = 40,353,607, workers=32!).
"""
from __future__ import annotations

import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np
from scipy.fft import irfftn, rfftn

HERE = Path(__file__).resolve().parent
N_CORES = max(1, os.cpu_count() or 1)

BETA0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR_7 = 1.0 + 2.0 * BETA0_7
TH_7 = 7.0 / VBAR_7
F0_7 = (TH_7 ** 2) / 7.0
U1_7 = (1.0 + 2.0 * BETA0_7 * math.cos(2.0 * math.pi / 7.0)) / VBAR_7
U2_7 = (1.0 + 2.0 * BETA0_7 * math.cos(4.0 * math.pi / 7.0)) / VBAR_7
W7 = np.array([1.0, U1_7, U2_7, 0.0, 0.0, U2_7, U1_7], dtype=np.float64)

R2_MIN = np.array([[1, 3], [2, 2]], dtype=np.int64)
BSTAR_2 = np.array([[1, 0], [5, 0]], dtype=np.int64)
R3_MIN = np.array([[1, 0, 6], [3, 1, 5], [3, 2, 1]], dtype=np.int64)
S41_11_ORIG = np.array([[1, 1, 5, 2], [6, 2, 2, 5], [5, 2, 5, 2], [1, 6, 4, 1]], dtype=np.int64)


def toeplitz_bt(A: np.ndarray, B: np.ndarray, m: int) -> np.ndarray:
    k = A.shape[0]
    out = np.zeros((m * k, m * k), dtype=np.int64)
    for i in range(m):
        out[i * k:(i + 1) * k, i * k:(i + 1) * k] = A % 7
        if i + 1 < m:
            out[i * k:(i + 1) * k, (i + 1) * k:(i + 2) * k] = B % 7
    return out


def build_masks_rfft(M: np.ndarray, fft_workers: int = 1) -> tuple[np.ndarray, np.ndarray, int, int, np.ndarray]:
    """Build full core_mask (N,) and half-space z_mask_h (7^(r-1) * 4,) + half-space weights."""
    r = M.shape[0]
    N = 7 ** r
    sh = (7,) * r
    P = np.hstack([np.eye(r, dtype=np.int64), M % 7]).astype(np.uint8)
    W = np.empty(N, dtype=np.float64)
    chunk = 2_000_000
    for s in range(0, N, chunk):
        e = min(N, s + chunk)
        idx = np.arange(s, e, dtype=np.int64)
        coords = np.empty((e - s, r), dtype=np.uint8)
        rem = idx
        for j in range(r - 1, -1, -1):
            coords[:, j] = (rem % 7).astype(np.uint8)
            rem //= 7
        V = ((coords.astype(np.uint16) @ P.astype(np.uint16)) % 7).astype(np.uint8)
        W[s:e] = np.prod(W7[V], axis=1)

    core_mask = np.zeros(N, dtype=bool)
    core_mask[1:] = W[1:] > 1e-14
    n_core = int(np.sum(core_mask))

    # W is real and even (W7[k] == W7[7-k]), so f0 = N * Re(ifftn(W)) == N * irfftn(W[..., :4], s=sh)!
    Wh = W.reshape(sh)[..., :4]
    f0 = irfftn(Wh, s=sh, workers=fft_workers).ravel() * float(N)
    # Wait: f0 is full shape (N,)! We want half-space z_mask_h on last coord {0,1,2,3}!
    # Actually f0 is ALSO even (f0(-z) = f0(z)), and W_h is indexed on rfftn output shape (7,...,7,4)!
    f0_h = f0.reshape(sh)[..., :4].copy()
    del W, f0
    z_mask_h = f0_h < 1e-9
    z_mask_h[(0,) * r] = False
    # Exact multiplicity weight on rfftn half-space: 1 for z_{r-1} == 0, 2 for z_{r-1} in {1, 2, 3}!
    wt_h = np.empty(f0_h.shape, dtype=np.float64)
    wt_h[..., 0] = 1.0
    wt_h[..., 1:] = 2.0
    del f0_h
    n_Z_full = int(np.sum(wt_h[z_mask_h]))
    return core_mask, z_mask_h.ravel(), n_core, n_Z_full, wt_h.ravel()


def solve_rtdir_rfft_pdhg(name: str, M: np.ndarray, max_iters: int = 4000,
                          fft_workers: int = 8, check_every: int = 200,
                          verbose: bool = False) -> dict:
    """Exact adaptive Chambolle-Pock PDHG using real-half FFT (rfftn/irfftn)!
    Primal: min_{g >= 0 on core} sum_u g(u)  s.t.  -Re(rfftn(g))[z] >= 1 on z_mask_h
    Dual:   max_{mu_w >= 0 on z_mask_h} sum_z wt_h(z)*mu_w(z)
            s.t. -N * irfftn(mu_w, s=sh)[u] <= 1 on core!
    CHECK EXACT ADJOINT:
      For even real g (g(u)=g(-u)) and even real mu (mu(z)=mu(-z)):
      sum_{z in full} mu(z) * Re(fftn(g))[z] = sum_{z in half} wt_h(z) * mu(z) * Re(rfftn(g))[z]
                                              = sum_{u in full} g(u) * (N * irfftn(mu_half, s=sh))[u]!
      So let mu_h represent mu(z) (UNWEIGHTED on half-space), and objective = sum(wt_h * mu_h)!
      With inner product <mu_h, v_h>_{wt_h} = sum wt_h * mu_h * v_h,
      the exact unweighted gradient of the dual step is: mu_h += sigma * (1 + Re(rfftn(g_bar)))!
      And the exact unweighted adjoint is: A^T(mu_h) = N * irfftn(mu_h, s=sh)!
      WAIT: check sign & factor of 2 in irfftn(mu_h)!
        scipy.fft.irfftn(F, s=sh) ALREADY reconstructs the conjugate half (z_r = 4,5,6) from z_r = 1,2,3!
        So N * irfftn(mu_h, s=sh)[u] == sum_{z in full} mu(z) cos(2pi u.z / 7) EXACTLY (with wt_h absorbed)!
      Verify: for mu_h = 1 everywhere, irfftn(mu_h, s=sh)[0] == 1.0, so N * irfftn[0] == N == sum wt_h!
      EXACT!
    """
    t0 = time.perf_counter()
    r = M.shape[0]
    N = 7 ** r
    sqrtN = math.sqrt(float(N))
    sh = (7,) * r
    sh_h = (7,) * (r - 1) + (4,)
    Nh = int(np.prod(sh_h))
    F0r = F0_7 ** r

    core_mask, z_mask_h, n_core, n_Z_full, wt_h = build_masks_rfft(M, fft_workers=fft_workers)

    # Check exact symmetric scaling: using unweighted dual var mu_h and primal g,
    # <wt_h * mu_h, rfftn(g).real> = <g, N * irfftn(mu_h)> -> dual step scales by 1/wt_h?
    # Better: work in standard unweighted l2 variables y = sqrt(wt_h) * mu_h!
    # Then A_s(g) = -sqrt(wt_h) * rfftn(g).real, and A_s^T(y) = -N * irfftn(y / sqrt(wt_h), s=sh)!
    # ||A_s||_2 = sqrt(N) EXACT!
    sw = np.sqrt(wt_h)
    inv_sw = 1.0 / sw

    alpha = max(0.05, min(20.0, math.sqrt(float(n_Z_full) / max(1.0, float(n_core)))))
    tau = 0.9 * alpha / sqrtN
    sigma = 0.9 / (alpha * sqrtN)

    g = np.zeros(N, dtype=np.float64)
    g[core_mask] = (F0r - 1.0) / n_core
    g_bar = g.copy()
    y = np.zeros(Nh, dtype=np.float64)
    y[z_mask_h] = sw[z_mask_h] * (F0r - 1.0) / n_Z_full

    best_lb = 0.0
    best_ub = 1e99
    best_it_lb = 0
    best_it_ub = 0

    for it in range(1, max_iters + 1):
        # Forward: Ag_h = rfftn(g_bar).real on half-space
        Ag_h = rfftn(g_bar.reshape(sh), workers=fft_workers).real.ravel()
        y_prev = y
        y = np.zeros(Nh, dtype=np.float64)
        # Dual objective is <sw, y> s.t. A_s(g) = -sw * Ag_h >= sw -> y += sigma * sw * (1 + Ag_h)!
        y[z_mask_h] = np.maximum(0.0, y_prev[z_mask_h] + sigma * sw[z_mask_h] * (1.0 + Ag_h[z_mask_h]))
        # Adjoint: At_mu = N * irfftn(y / sw, s=sh)
        mu_h = (y * inv_sw).reshape(sh_h)
        At_mu = irfftn(mu_h, s=sh, workers=fft_workers).ravel() * float(N)
        g_prev = g
        g = np.zeros(N, dtype=np.float64)
        g[core_mask] = np.maximum(0.0, g_prev[core_mask] - tau * (1.0 + At_mu[core_mask]))
        g_bar = 2.0 * g - g_prev

        if it % 50 == 0:
            rp = float(np.linalg.norm(g[core_mask] - g_prev[core_mask])) / max(tau, 1e-18)
            rd = float(np.linalg.norm(y[z_mask_h] - y_prev[z_mask_h])) / max(sigma, 1e-18)
            if rp > 0.0 and rd > 0.0:
                ratio = rp / rd
                if ratio > 1.5:
                    alpha = min(50.0, alpha * 1.25)
                elif ratio < 1.0 / 1.5:
                    alpha = max(0.02, alpha / 1.25)
                tau = 0.9 * alpha / sqrtN
                sigma = 0.9 / (alpha * sqrtN)

        if it % check_every == 0 or it == max_iters:
            # Rigorous primal UB_rig: scale g >= 0 by 1 / min_{z in z_mask_h} (-rfftn(g).real)[z]
            Ag_g = rfftn(g.reshape(sh), workers=fft_workers).real.ravel()
            min_neg = float(np.min(-Ag_g[z_mask_h]))
            if min_neg > 1e-12:
                ub = float(np.sum(g[core_mask])) / min_neg
                if ub < best_ub:
                    best_ub = ub
                    best_it_ub = it
            # Rigorous dual LB_rig: scale mu_h >= 0 by 1 / max_{u in core} (-At_mu)[u]
            max_neg = float(np.max(-At_mu[core_mask]))
            if max_neg > 1e-12:
                lb = float(np.sum(sw[z_mask_h] * y[z_mask_h])) / max_neg
                if lb > best_lb:
                    best_lb = lb
                    best_it_lb = it
            if verbose:
                rlb = ((1.0 + best_lb) / F0r) ** (1.0 / r)
                rub = ((1.0 + best_ub) / F0r) ** (1.0 / r)
                print(f"    [{name}] it={it:4d}/{max_iters} LB={rlb:.6f} UB={rub:.6f} gap={best_ub-best_lb:.4f} a={alpha:.2f} t={time.perf_counter()-t0:.1f}s", flush=True)
            if best_ub - best_lb < 1e-5 and best_lb > 0:
                break

    rt_lb = ((1.0 + best_lb) / F0r) ** (1.0 / r)
    rt_ub = ((1.0 + best_ub) / F0r) ** (1.0 / r)
    assert best_lb <= best_ub + 1e-8, f"Bad bracket {best_lb} > {best_ub}"
    return {
        "name": name, "method": "adaptive_rFFT_PDHG", "r": r, "N": N,
        "n_core": n_core, "n_Z_nz": n_Z_full,
        "iters_run": it,
        "opt_lb": best_lb, "opt_ub": best_ub,
        "duality_gap": best_ub - best_lb,
        "rt_Dir_star_lb": rt_lb, "rt_Dir_star_ub": rt_ub,
        "best_it_lb": best_it_lb, "best_it_ub": best_it_ub,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def _worker(args: tuple) -> dict:
    name, M, iters, fw, chk = args
    return solve_rtdir_rfft_pdhg(name, M, max_iters=iters, fft_workers=fw, check_every=chk, verbose=False)


def main() -> None:
    t0 = time.perf_counter()

    # 1. Exact r=4 anchor check (must bracket exact HiGHS value 0.980132!)
    r4_ref = solve_rtdir_rfft_pdhg("S41_11_ORIG_r4", S41_11_ORIG, max_iters=2000, fft_workers=4, check_every=200, verbose=False)
    print(f"[r=4 anchor] S41_11_ORIG: [{r4_ref['rt_Dir_star_lb']:.6f}, {r4_ref['rt_Dir_star_ub']:.6f}] (gap={r4_ref['duality_gap']:.2e}, {r4_ref['elapsed_s']}s)", flush=True)
    assert r4_ref["rt_Dir_star_lb"] - 1e-5 <= 0.980132 <= r4_ref["rt_Dir_star_ub"] + 1e-5

    # 2. 12 r=6 B_3 coupling scans (12 workers, fw=1, N=117,649 — takes ~5s!)
    b3_cands = {
        "B3_diag1": np.eye(3, dtype=np.int64),
        "B3_diag_123": np.diag([1, 2, 3]).astype(np.int64),
        "B3_anti1": np.fliplr(np.eye(3, dtype=np.int64)),
        "B3_shift1": np.roll(np.eye(3, dtype=np.int64), 1, axis=1),
        "B3_shift2": np.roll(np.eye(3, dtype=np.int64), 2, axis=1),
        "B3_dense_a": np.array([[1, 2, 3], [2, 3, 4], [3, 4, 5]], dtype=np.int64),
        "B3_dense_b": np.array([[1, 0, 1], [1, 1, 0], [0, 1, 1]], dtype=np.int64),
        "B3_dense_c": np.array([[1, 5, 2], [3, 1, 6], [4, 2, 1]], dtype=np.int64),
        "B3_rank1": np.ones((3, 3), dtype=np.int64),
        "B3_sparse_1": np.array([[1, 0, 0], [0, 0, 0], [0, 0, 0]], dtype=np.int64),
        "B3_sparse_2": np.array([[1, 0, 0], [0, 1, 0], [0, 0, 0]], dtype=np.int64),
        "B3_r3min": R3_MIN.copy(),
    }
    r6_jobs = [(f"T2_R3MIN_{k}_r6", toeplitz_bt(R3_MIN, B, 2), 1800, 1, 150) for k, B in b3_cands.items()]
    with ProcessPoolExecutor(max_workers=min(N_CORES, len(r6_jobs))) as ex:
        r6_scan = list(ex.map(_worker, r6_jobs))
    r6_scan.sort(key=lambda r: -r["rt_Dir_star_lb"])
    print("r=6 B_3 coupling scan:", flush=True)
    for r in r6_scan:
        print(f"  {r['name']}: [{r['rt_Dir_star_lb']:.6f}, {r['rt_Dir_star_ub']:.6f}] gap={r['duality_gap']:.4f}", flush=True)

    # 3. ALL 20 r=8 jobs (4 tight x 2,500 iters + 16 B_4 scan x 1,000 iters) in ONE 20-worker fw=1 batch!
    b4_dense = np.array([[1, 2, 3, 4], [2, 3, 4, 5], [3, 4, 5, 6], [4, 5, 6, 1]], dtype=np.int64)
    b4_diag = np.diag([1, 1, 1, 1]).astype(np.int64)
    b4_cands = {
        "diag_1111": np.eye(4, dtype=np.int64),
        "diag_1234": np.diag([1, 2, 3, 4]).astype(np.int64),
        "diag_1000": np.diag([1, 0, 0, 0]).astype(np.int64),
        "diag_1100": np.diag([1, 1, 0, 0]).astype(np.int64),
        "diag_1110": np.diag([1, 1, 1, 0]).astype(np.int64),
        "diag_2222": 2 * np.eye(4, dtype=np.int64),
        "anti_1111": np.fliplr(np.eye(4, dtype=np.int64)),
        "shift1": np.roll(np.eye(4, dtype=np.int64), 1, axis=1),
        "shift2": np.roll(np.eye(4, dtype=np.int64), 2, axis=1),
        "shift3": np.roll(np.eye(4, dtype=np.int64), 3, axis=1),
        "b4_s41": S41_11_ORIG.copy(),
        "b4_rank1": np.ones((4, 4), dtype=np.int64),
        "b4_toe1": np.array([[1, 1, 0, 0], [0, 1, 1, 0], [0, 0, 1, 1], [1, 0, 0, 1]], dtype=np.int64),
        "b4_bstar_blk": np.block([[BSTAR_2, np.zeros((2, 2), dtype=np.int64)], [np.zeros((2, 2), dtype=np.int64), BSTAR_2]]),
        "b4_upper": np.array([[1, 1, 0, 0], [0, 1, 0, 0], [0, 0, 1, 1], [0, 0, 0, 1]], dtype=np.int64),
        "b4_sparse_pair": np.array([[1, 0, 0, 1], [0, 1, 1, 0], [0, 1, 1, 0], [1, 0, 0, 1]], dtype=np.int64),
    }
    all_r8_jobs = [
        ("S41_11_ORIG_x2_r8", toeplitz_bt(S41_11_ORIG, np.zeros((4, 4), dtype=np.int64), 2), 2500, 1, 250),
        ("T4_R2MIN_Bstar_r8", toeplitz_bt(R2_MIN, BSTAR_2, 4), 2500, 1, 250),
        ("T2_S41_B4_dense_r8", toeplitz_bt(S41_11_ORIG, b4_dense, 2), 2500, 1, 250),
        ("T2_S41_B4_diag_r8", toeplitz_bt(S41_11_ORIG, b4_diag, 2), 2500, 1, 250),
    ] + [(f"T2_S41_{k}_r8", toeplitz_bt(S41_11_ORIG, B, 2), 1000, 1, 200) for k, B in b4_cands.items()]
    print("Running ALL 20 r=8 towers (4 tight x 2500 + 16 B4 x 1000, 20 workers fw=1, rFFT)...", flush=True)
    with ProcessPoolExecutor(max_workers=20) as ex:
        all_r8 = list(ex.map(_worker, all_r8_jobs))
    r8_tight = all_r8[:4]
    b4_scan = all_r8[4:]
    for r in r8_tight:
        print(f"  [r=8 tight] {r['name']}: [{r['rt_Dir_star_lb']:.6f}, {r['rt_Dir_star_ub']:.6f}] gap={r['duality_gap']:.4f} ({r['elapsed_s']}s)", flush=True)
    b4_scan.sort(key=lambda r: -r["rt_Dir_star_lb"])
    for r in b4_scan[:8]:
        print(f"  [B4 top] {r['name']}: [{r['rt_Dir_star_lb']:.6f}, {r['rt_Dir_star_ub']:.6f}] gap={r['duality_gap']:.4f}", flush=True)

    # 4. SINGLE SEQUENTIAL r=9 (N = 7^9 = 40,353,607) using rfftn workers=16!
    best_b3_key = r6_scan[0]["name"].replace("T2_R3MIN_", "").replace("_r6", "")
    best_B3 = b3_cands[best_b3_key]
    print(f"Launching SEQUENTIAL r=9 tower T3_R3MIN_{best_b3_key}_r9 (N={7**9:,}, workers=16, rFFT)...", flush=True)
    r9_res = solve_rtdir_rfft_pdhg(
        f"T3_R3MIN_{best_b3_key}_r9", toeplitz_bt(R3_MIN, best_B3, 3),
        max_iters=250, fft_workers=16, check_every=50, verbose=True,
    )
    print(f"  [r=9 FINAL] {r9_res['name']}: [{r9_res['rt_Dir_star_lb']:.6f}, {r9_res['rt_Dir_star_ub']:.6f}] gap={r9_res['duality_gap']:.4f} ({r9_res['elapsed_s']}s)", flush=True)

    out = {
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "r4_anchor": r4_ref,
        "r8_tight": r8_tight,
        "r6_b3_scan": r6_scan,
        "r8_b4_scan": b4_scan,
        "r9_best_b3": r9_res,
    }
    (HERE / "move37d_bt_r8_tight_and_r9_fft_pdhg_wick_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 37D complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
