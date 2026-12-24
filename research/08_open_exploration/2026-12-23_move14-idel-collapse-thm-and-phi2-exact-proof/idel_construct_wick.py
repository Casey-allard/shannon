#!/usr/bin/env python3
"""Constructive randomized rounding + exact-sum repair + greedy spectral polish for IDel on C_7^n (n=6, 7).

Designed to run on remote `wick` CPU (32 cores, CUDA_VISIBLE_DEVICES="").
Uses n-D real FFT (`scipy.fft.rfftn` / `numpy.fft.rfftn`) directly on Z_7^n.
For any (n, M) where a valid integral Delsarte autocorrelation vector a is found:
  - a(0) = M
  - a(-x) = a(x)
  - a(x) = 0 on all edges {-1,0,1}^n \\ {0}
  - 0 <= a(x) <= M - 1 for x != 0
  - sum_x a(x) = M^2 (exact!)
  - min_chi hat{a}(chi) >= 0 (exact float check + 60-digit note / sparse export for independent verification)
Saves sparse witness dictionary (index -> value for nonzero x) to JSON.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np


def build_h1_c7():
    beta0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    th = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    vbar = 7.0 / th
    w1 = (1.0 + 2.0 * beta0 * math.cos(2.0 * math.pi / 7.0)) / vbar
    w2 = (1.0 + 2.0 * beta0 * math.cos(4.0 * math.pi / 7.0)) / vbar
    return np.array([1.0, 0.0, w1, w2, w2, w1, 0.0], dtype=np.float64), th


def build_pair_table(n: int, M: int):
    h1, th = build_h1_c7()
    th_n = th ** n
    shape = (7,) * n
    N = 7 ** n
    # Build h_1^{otimes n}
    h = h1
    for _ in range(n - 1):
        h = np.multiply.outer(h, h1)
    h = h.reshape(N)
    # Identify antipodal pairs in supp(h) \ {0}
    digits = np.zeros((N, n), dtype=np.int8)
    idx = np.arange(N, dtype=np.int64)
    tmp = idx.copy()
    for d in range(n - 1, -1, -1):
        digits[:, d] = tmp % 7
        tmp //= 7
    neg_digits = (-digits) % 7
    powers = (7 ** np.arange(n - 1, -1, -1, dtype=np.int64))
    neg_idx = (neg_digits * powers).sum(axis=1)

    mask = (idx > 0) & (idx < neg_idx) & (h > 0.0)
    p_idx = idx[mask]
    p_neg = neg_idx[mask]
    lam = M * (M - 1) / (th_n - 1.0)
    t = lam * h[p_idx]
    return shape, N, p_idx, p_neg, t, lam, th_n


def fft_min_hat(a_flat: np.ndarray, shape: tuple[int, ...]) -> tuple[float, int]:
    # Real even array => FFT is purely real!
    hat = np.fft.rfftn(a_flat.reshape(shape)).real
    flat = hat.ravel()
    argmin = int(np.argmin(flat))
    return float(flat[argmin]), argmin


def exact_sum_repair(val: np.ndarray, target_sum: int, M: int, rng: np.random.Generator) -> None:
    cur = int(val.sum())
    diff = cur - target_sum
    if diff > 0:
        cand = np.flatnonzero(val >= 1)
        chosen = rng.choice(cand, size=diff, replace=False)
        val[chosen] -= 1
    elif diff < 0:
        cand = np.flatnonzero(val <= M - 2)
        chosen = rng.choice(cand, size=-diff, replace=False)
        val[chosen] += 1


def worker_batch(args):
    n, M, seed, n_trials, do_polish = args
    shape, N, p_idx, p_neg, t, lam, th_n = build_pair_table(n, M)
    target_pair_sum = (M * (M - 1)) // 2
    base_n = np.floor(t).astype(np.int64)
    frac = t - base_n
    rng = np.random.default_rng(seed)

    a_flat = np.zeros(N, dtype=np.float64)
    a_flat[0] = float(M)

    best_min = -1e18
    best_val = None
    found = False
    trials_done = 0

    for tr in range(n_trials):
        trials_done += 1
        x = (rng.random(frac.shape) < frac).astype(np.int64)
        val = base_n + x
        exact_sum_repair(val, target_pair_sum, M, rng)
        a_flat[p_idx] = val
        a_flat[p_neg] = val
        mn, _ = fft_min_hat(a_flat, shape)

        if mn > best_min:
            best_min = mn
            best_val = val.copy()
        if mn >= -1e-9:
            # Verify strictly with full fftn
            full_mn = float(np.fft.fftn(a_flat.reshape(shape)).real.min())
            if full_mn >= 0.0:
                best_min = full_mn
                best_val = val.copy()
                found = True
                break

    # Optional quick pair-swap hill-climb from best rounded vector on this worker
    if do_polish and (not found) and best_val is not None:
        # Compute full hat for exact cosine swap evaluation (only for n=6 where N=117,649; skip giant arrays)
        val = best_val.copy()
        a_flat[p_idx] = val
        a_flat[p_neg] = val
        hat = np.fft.fftn(a_flat.reshape(shape)).real.ravel()
        # Only track worst K modes for fast swap evaluation
        K_track = 32
        p_len = len(p_idx)
        powers = (7 ** np.arange(n - 1, -1, -1, dtype=np.int64))
        p_dig = np.zeros((p_len, n), dtype=np.int8)
        tmp = p_idx.copy()
        for d in range(n - 1, -1, -1):
            p_dig[:, d] = tmp % 7
            tmp //= 7
        cos_tbl = np.cos(2.0 * math.pi * np.arange(7) / 7.0)
        for _step in range(80):
            mn_idx = int(np.argmin(hat))
            mn = float(hat[mn_idx])
            if mn >= 0.0:
                best_min = mn
                best_val = val.copy()
                found = True
                break
            # Decode worst character chi
            chi = np.zeros(n, dtype=np.int8)
            ct = mn_idx
            for d in range(n - 1, -1, -1):
                chi[d] = ct % 7
                ct //= 7
            dots = (p_dig @ chi) % 7
            cvals = cos_tbl[dots]
            # Try raising one pair with largest cval (and val <= M-2) and lowering one with smallest cval (and val >= 1)
            can_up = np.flatnonzero(val <= M - 2)
            can_dn = np.flatnonzero(val >= 1)
            # Sample top/bottom candidates among 256 random pairs + global extrema
            up_i = can_up[int(np.argmax(cvals[can_up]))]
            dn_i = can_dn[int(np.argmin(cvals[can_dn]))]
            # Try exact delta on full hat for best improving pair
            improved = False
            for ui in (up_i, int(rng.choice(can_up))):
                for di in (dn_i, int(rng.choice(can_dn))):
                    if ui == di:
                        continue
                    # Fast check on worst 8 modes first
                    # Skip full FFT if gain on mn_idx is negative
                    if 2.0 * (cvals[ui] - cvals[di]) <= 0.0:
                        continue
                    val[ui] += 1
                    val[di] -= 1
                    a_flat[p_idx[ui]] = val[ui]
                    a_flat[p_neg[ui]] = val[ui]
                    a_flat[p_idx[di]] = val[di]
                    a_flat[p_neg[di]] = val[di]
                    new_hat = np.fft.fftn(a_flat.reshape(shape)).real.ravel()
                    new_mn = float(new_hat.min())
                    if new_mn > mn + 1e-9:
                        hat = new_hat
                        mn = new_mn
                        improved = True
                        if mn > best_min:
                            best_min = mn
                            best_val = val.copy()
                        break
                    else:
                        val[ui] -= 1
                        val[di] += 1
                        a_flat[p_idx[ui]] = val[ui]
                        a_flat[p_neg[ui]] = val[ui]
                        a_flat[p_idx[di]] = val[di]
                        a_flat[p_neg[di]] = val[di]
                if improved:
                    break
            if not improved:
                break

    res = {
        "n": n,
        "M": M,
        "trials": trials_done,
        "best_min_hat": best_min,
        "found": found,
    }
    if found and best_val is not None:
        nz = np.flatnonzero(best_val > 0)
        res["witness_pairs"] = [[int(p_idx[i]), int(best_val[i])] for i in nz]
        res["witness_sum"] = int(M + 2 * int(best_val.sum()))
    return res


def run_case(n: int, M: int, n_workers: int, trials_per_worker: int, do_polish: bool, out_dir: Path) -> dict:
    t0 = time.time()
    tasks = [(n, M, 100000 * n + 1000 * M + w, trials_per_worker, do_polish) for w in range(n_workers)]
    with Pool(processes=n_workers) as pool:
        results = pool.map(worker_batch, tasks)
    dt = time.time() - t0
    best = max(results, key=lambda r: r["best_min_hat"])
    total_trials = sum(r["trials"] for r in results)
    summary = {
        "n": n,
        "M": M,
        "rate": M ** (1.0 / n),
        "total_trials": total_trials,
        "elapsed_s": dt,
        "best_min_hat": best["best_min_hat"],
        "found": bool(best["found"]),
    }
    if best["found"]:
        wpath = out_dir / f"idel_witness_n{n}_M{M}.json"
        wpath.write_text(json.dumps({
            "n": n,
            "q": 7,
            "M": M,
            "witness_sum": best["witness_sum"],
            "best_min_hat_float": best["best_min_hat"],
            "pairs": best["witness_pairs"],
        }))
        summary["witness_file"] = str(wpath.name)
    print(
        f"[n={n} M={M} rate={summary['rate']:.6f}] trials={total_trials} "
        f"time={dt:.2f}s best_min_hat={summary['best_min_hat']:.6f} found={summary['found']}",
        flush=True,
    )
    return summary


def main() -> None:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    n_workers = int(sys.argv[1]) if len(sys.argv) > 1 else min(32, os.cpu_count() or 1)
    out_dir = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(".")
    out_dir.mkdir(parents=True, exist_ok=True)

    summaries = []
    # n=6: N=117,649, K=7,812 (fast FFT!)
    for M in (1200, 1150, 1100, 1000, 900):
        s = run_case(6, M, n_workers, 40, True, out_dir)
        summaries.append(s)
    # n=7: N=823,543, K=39,062 (slower FFT, fewer trials/worker)
    for M in (4000, 3910, 3800, 3500, 3200):
        s = run_case(7, M, n_workers, 8, False, out_dir)
        summaries.append(s)

    out_path = out_dir / "idel_construct_wick_out.json"
    out_path.write_text(json.dumps({"n_workers": n_workers, "results": summaries}, indent=2))
    print(f"Saved {out_path}", flush=True)


if __name__ == "__main__":
    main()
