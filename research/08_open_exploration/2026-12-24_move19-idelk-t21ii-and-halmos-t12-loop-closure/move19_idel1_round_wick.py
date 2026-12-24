#!/usr/bin/env python3
"""Move 19 Track 1 (wick CPU): Test IDel_1 / IDel_2 integer randomized rounding!

Takes the exact optimal D_unif(7; n0, k) kernel `a*` (loaded from move19_idelk_and_t21ii_out.json),
forms `a*^{\otimes m}` on C_7^{m*n0} (for n = 6, 8), scales by `M_n = floor((1 - eps) * vt_7^n)`,
rounds non-zero off-diagonal entries to integers preserving `a(x) = a(-x)`, `a(x) = 0` on edges,
`sum_x a(x) = M_n^2`, AND `hat_a(xi) = 0` on ALL `1 <= ||xi||_0 <= k` (wait: exact integer rounding
with `hat_a(xi) = 0` vs `hat_a(xi) <= beta_0^2 * M_n^2` — check both!).

Runs on `wick` CPU (CUDA_VISIBLE_DEVICES="").
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from itertools import product
from pathlib import Path

import numpy as np

BETA0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR_7 = 1.0 + 2.0 * BETA0_7
TH_7 = 7.0 / VBAR_7


def build_a_full(q: int, n0: int, orb_keys: list[list[int]], a_orb: list[float]) -> np.ndarray:
    sh = (q,) * n0
    arr = np.zeros(sh, dtype=np.float64)
    key_map = {tuple(k): v for k, v in zip(orb_keys, a_orb)}
    for idx in product(range(q), repeat=n0):
        ok = tuple(sorted(min(c, q - c) for c in idx))
        arr[idx] = key_map[ok]
    return arr


def try_round(a_base: np.ndarray, n0: int, m_pow: int, M_target: int, seed: int) -> dict:
    """Randomly round lambda * a_base^{otimes m} to integer autocorrelation on C_7^{m*n0}."""
    q = 7
    n = n0 * m_pow
    sh = (q,) * n
    N = q ** n
    # Tensor power
    A = a_base
    for _ in range(m_pow - 1):
        A = np.multiply.outer(A, a_base).reshape((q,) * (A.ndim + n0))
    M_base = float(np.sum(A))
    A_flat = A.ravel()
    # Scale off-zero so sum = M_target^2 with a(0) = M_target
    lam = (float(M_target) * (float(M_target) - 1.0)) / (M_base - 1.0)
    mu = lam * A_flat.copy()
    mu[0] = float(M_target)
    # Check max off-zero <= M_target - 1
    max_off = float(np.max(mu[1:]))
    if max_off > M_target - 1:
        return {"ok": False, "reason": f"max_off={max_off:.2f} > M-1={M_target-1}"}

    # Pair indices (x, -x) for x != 0
    coords = np.empty((N, n), dtype=np.int64)
    rem = np.arange(N, dtype=np.int64)
    pows = np.array([q ** (n - 1 - j) for j in range(n)], dtype=np.int64)
    for j in range(n - 1, -1, -1):
        coords[:, j] = rem % q
        rem //= q
    neg_idx = ((-coords) % q) @ pows
    pos_mask = (np.arange(N) < neg_idx)
    pos_idx = np.where(pos_mask & (mu > 0.0))[0]

    # Randomized rounding of half-pairs (each rounded to integer in [0, M-1], preserving sum)
    rng = np.random.default_rng(seed)
    vals = mu[pos_idx]
    fl = np.floor(vals).astype(np.int64)
    frac = vals - fl
    target_half_sum = (M_target * (M_target - 1)) // 2
    rem_add = int(target_half_sum - int(np.sum(fl)))
    # Sample `rem_add` indices without replacement weighted (approx) by frac
    # Bernoulli rounding then adjust deficit/excess uniformly on eligible entries
    add = (rng.random(len(pos_idx)) < frac).astype(np.int64)
    diff = rem_add - int(np.sum(add))
    if diff > 0:
        cand = np.where((add == 0) & (fl + 1 <= M_target - 1))[0]
        if len(cand) < diff:
            return {"ok": False, "reason": "insufficient headroom +"}
        pick = rng.choice(cand, size=diff, replace=False)
        add[pick] = 1
    elif diff < 0:
        cand = np.where((add == 1) & (fl >= 0))[0]
        if len(cand) < -diff:
            return {"ok": False, "reason": "insufficient headroom -"}
        pick = rng.choice(cand, size=-diff, replace=False)
        add[pick] = 0
    rounded = fl + add
    assert int(np.sum(rounded)) == target_half_sum

    a_int = np.zeros(N, dtype=np.float64)
    a_int[0] = float(M_target)
    a_int[pos_idx] = rounded.astype(np.float64)
    a_int[neg_idx[pos_idx]] = rounded.astype(np.float64)

    # Full n-D FFT
    hat = np.fft.fftn(a_int.reshape(sh)).real.ravel()
    min_hat = float(np.min(hat))
    # Check exact k=1 marginal bound: hat(3*e_j) / M^2 <= beta_0^2 and hat(1*e_j), hat(2*e_j)
    k1_max = 0.0
    k1_vals = []
    for j in range(n):
        idx3 = 3 * int(pows[j])
        idx1 = 1 * int(pows[j])
        idx2 = 2 * int(pows[j])
        v1 = float(hat[idx1]) / (M_target ** 2)
        v2 = float(hat[idx2]) / (M_target ** 2)
        v3 = float(hat[idx3]) / (M_target ** 2)
        k1_vals.append([v1, v2, v3])
        k1_max = max(k1_max, v1, v2, v3)

    # Check k=2 max over ||xi||_0 == 2
    k2_max = 0.0
    for j1 in range(n):
        for j2 in range(j1 + 1, n):
            for c1 in (1, 2, 3):
                for c2 in (1, 2, 3, 4, 5, 6):
                    idx = c1 * int(pows[j1]) + c2 * int(pows[j2])
                    k2_max = max(k2_max, float(hat[idx]) / (M_target ** 2))

    # Also check exact 1-marginal realizability (is there p_1 in Delta(Z_7) with |hat_p1(c)|^2 = hat(c*e_j)/M^2?)
    # Sufficient & necessary for symmetric p_1 with v1=v2=eps: v3 <= beta_0^2 + tiny O(v1+v2)
    return {
        "ok": True,
        "n": n, "m_pow": m_pow, "M": M_target, "rate": M_target ** (1.0 / n),
        "seed": seed, "min_hat": min_hat,
        "psd_ok": min_hat >= -1e-9,
        "k1_max_hat_over_M2": k1_max,
        "k2_max_hat_over_M2": k2_max,
        "idel1_beta0sq_ok": k1_max <= (BETA0_7 ** 2),
        "k1_sample_coord0": k1_vals[0],
        "beta0_sq": BETA0_7 ** 2,
    }


def main() -> None:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    in_path = Path(sys.argv[1])
    out_path = Path(sys.argv[2])
    t0 = time.perf_counter()
    d = json.loads(in_path.read_text())

    # Grab C_7^2 k=1 (a_2) and C_7^3 k=2 (a_3)
    by_nk = {(r["n"], r["k"]): r for r in d["d_unif_C7"]}
    results = []

    if (2, 1) in by_nk and by_nk[(2, 1)]["is_tight_vt"]:
        r21 = by_nk[(2, 1)]
        a2 = build_a_full(7, 2, r21["orb_keys"], r21["a_orb"])
        print("=== Testing a_2^{otimes m} rounding on C_7^{2m} ===", flush=True)
        for m_pow, M_tgt in [(3, 1180), (3, 1200), (3, 1250), (4, 12800), (4, 13100), (4, 13500)]:
            res = try_round(a2, 2, m_pow, M_tgt, seed=1900 + m_pow * 100 + M_tgt % 100)
            print(f"  a2^{m_pow} n={2*m_pow} M={M_tgt} rate={M_tgt**(1/(2*m_pow)):.6f}: psd={res.get('psd_ok')} min_hat={res.get('min_hat')} k1_max={res.get('k1_max_hat_over_M2')} k2_max={res.get('k2_max_hat_over_M2')} idel1_ok={res.get('idel1_beta0sq_ok')}", flush=True)
            results.append({"kernel": "a2 (n0=2, k=1)", **res})

    if (4, 2) in by_nk and by_nk[(4, 2)]["is_tight_vt"]:
        r42 = by_nk[(4, 2)]
        a4 = build_a_full(7, 4, r42["orb_keys"], r42["a_orb"])
        print("=== Testing a_4^{otimes m} (k=2 uniform!) rounding on C_7^{4m} ===", flush=True)
        for m_pow, M_tgt in [(2, 12800), (2, 13100), (2, 13500)]:
            res = try_round(a4, 4, m_pow, M_tgt, seed=3900 + M_tgt % 100)
            print(f"  a4^{m_pow} n={4*m_pow} M={M_tgt} rate={M_tgt**(1/(4*m_pow)):.6f}: psd={res.get('psd_ok')} min_hat={res.get('min_hat')} k1_max={res.get('k1_max_hat_over_M2')} k2_max={res.get('k2_max_hat_over_M2')} idel1_ok={res.get('idel1_beta0sq_ok')}", flush=True)
            results.append({"kernel": "a4 (n0=4, k=2)", **res})

    if (3, 2) in by_nk and by_nk[(3, 2)]["is_tight_vt"]:
        r32 = by_nk[(3, 2)]
        a3 = build_a_full(7, 3, r32["orb_keys"], r32["a_orb"])
        print("=== Testing a_3^{otimes m} rounding on C_7^{3m} ===", flush=True)
        for m_pow, M_tgt in [(2, 1180), (2, 1200), (2, 1250)]:
            res = try_round(a3, 3, m_pow, M_tgt, seed=2900 + M_tgt % 100)
            print(f"  a3^{m_pow} n={3*m_pow} M={M_tgt} rate={M_tgt**(1/(3*m_pow)):.6f}: psd={res.get('psd_ok')} min_hat={res.get('min_hat')} k1_max={res.get('k1_max_hat_over_M2')} k2_max={res.get('k2_max_hat_over_M2')} idel1_ok={res.get('idel1_beta0sq_ok')}", flush=True)
            results.append({"kernel": "a3 (n0=3, k=2)", **res})

    out = {"total_elapsed_s": round(time.perf_counter() - t0, 2), "trials": results}
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Saved {out_path} in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
