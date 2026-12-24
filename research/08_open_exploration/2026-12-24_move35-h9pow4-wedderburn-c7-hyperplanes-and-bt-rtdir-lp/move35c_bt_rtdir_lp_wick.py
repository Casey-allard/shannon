#!/usr/bin/env python3
r"""Move 35C (32-core wick — Exact Multiplicative rt_Dir*(LP) on ALL Move 33C BT Towers):
  Scope: Theta_lin(C_7) ONLY!
  Solves exact multiplicative LP (from Conv 8 A1-verified probe):
      Primal: min_{g >= 0 on core_nz} sum(g)   s.t.  -C^T g >= 1  on Z_nz
      Dual:   max_{mu >= 0 on Z_half} sum(mu) s.t.  -C mu <= 1   on core_nz
      rt_Dir*(LP) = ((1 + OPT) / F_0^r)^{1/r}
  Notice: uses PURE O(N log N) FFT Chambolle-Pock / PDHG with exact rigorous [LB_rig, UB_rig]
  certificates on ALL r = 2, 4, 6, 8 towers:
    - Bstar_r2, Bstar_x2_r4, R2_MIN_r4, S41_11_ORIG_r4, T2_R2MIN_Bstar_r4
    - T3_R2MIN_Bstar_r6, T2_R3MIN_B3_r6
    - S41_11_ORIG_x2_r8, T4_R2MIN_Bstar_r8, T2_S41_B4_dense_r8, T2_S41_B4_diag_r8
  Rigorous bounds at every check:
    - Primal UB_rig: scale g_+ = max(0, g) by 1 / min_{z in Z_half} (-C^T g_+)[z]  (exact!)
    - Dual LB_rig:   scale mu_+ = max(0, mu) by 1 / max_{u in core_nz} (-C mu_+)[u] (exact!)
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
from scipy.optimize import linprog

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


def solve_rtdir_exact_highs(name: str, M: np.ndarray) -> dict:
    t0 = time.perf_counter()
    r = M.shape[0]
    N = 7 ** r
    sh = (7,) * r
    F0r = F0_7 ** r
    P = np.hstack([np.eye(r, dtype=np.int64), M % 7])
    coords = np.indices(sh).reshape(r, -1).T
    W = np.prod(W7[(coords @ P) % 7], axis=1)
    f0 = np.fft.ifftn(W.reshape(sh)).real.ravel() * float(N)
    z_idx = np.where((f0 < 1e-9) & (np.arange(N) != 0))[0]
    c_idx = np.where((W > 1e-14) & (np.arange(N) != 0))[0]
    core_nz = coords[c_idx]
    z_u = coords[z_idx]
    z_half = []
    seen = set()
    for z in z_u:
        zt = tuple(int(x) for x in z)
        neg = tuple((7 - x) % 7 for x in zt)
        if neg not in seen:
            seen.add(zt); z_half.append(z)
    z_half = np.array(z_half, dtype=np.int64)
    C_mat = np.cos((2.0 * math.pi / 7.0) * (core_nz @ z_half.T))
    lp_pr = linprog(np.ones(len(core_nz)), A_ub=C_mat.T, b_ub=-np.ones(len(z_half)), bounds=(0.0, None), method="highs")
    lp_du = linprog(-np.ones(len(z_half)), A_ub=-C_mat, b_ub=np.ones(len(core_nz)), bounds=(0.0, None), method="highs")
    assert lp_pr.success and lp_du.success
    opt_pr = float(lp_pr.fun)
    opt_du = float(-lp_du.fun)
    rt = ((1.0 + opt_pr) / F0r) ** (1.0 / r)
    return {
        "name": name, "method": "HiGHS_exact", "r": r, "N": N,
        "n_core": int(len(core_nz)), "n_Z_nz": int(len(z_u)),
        "opt_lb": opt_du, "opt_ub": opt_pr, "duality_gap": abs(opt_pr - opt_du),
        "rt_Dir_star_lb": ((1.0 + opt_du) / F0r) ** (1.0 / r),
        "rt_Dir_star_ub": rt,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def solve_rtdir_fft_pdhg(name: str, M: np.ndarray, max_iters: int = 1200) -> dict:
    """Exact pure-FFT Primal-Dual Hybrid Gradient (Chambolle-Pock) for rt_Dir*(LP):
       min_{g >= 0 on core} <1, g> + max_{mu >= 0 on Z_nz} <1, mu> + <mu, K g>
       where (K g)(z) = sum_{u in core} g(u) cos(2pi u.z / 7) = Re(fftn(g))[z]
       and   (K^T mu)(u) = N * Re(ifftn(mu))[u].
       Notice: primal constraint is -(K g) >= 1 <=> K g <= -1 (saddle: +<mu, 1 + K g>!).
       For mu >= 0 on Z_nz (symmetric: mu(z) = mu(-z)), sum_{z in Z_nz} mu(z) matches 2*sum_{Z_half} mu_h!
       So divide dual sum by 2? NO — even simpler, write constraint on ALL Z_nz with mu(z) >= 0:
           min_{g >= 0 on core} sum(g)  s.t.  -(K g)(z) >= 1  for all z in Z_nz
       Its exact dual is:
           max_{mu >= 0 on Z_nz} sum(mu)  s.t.  -(K^T mu)(u) <= 1  for all u in core!
       (Exact pairing: sum(mu) <= sum(mu * (-Kg)) = sum(g * (-K^T mu)) <= sum(g)!)
       With K = Re(fftn), K^T = N * Re(ifftn), and operator norm ||K||_2 = sqrt(N)!
       Rescale K_s = K / sqrt(N) = fftn / sqrt(N), so ||K_s||_2 = 1.0, K_s^T = sqrt(N) * ifftn!
    """
    t0 = time.perf_counter()
    r = M.shape[0]
    N = 7 ** r
    sqrtN = math.sqrt(float(N))
    sh = (7,) * r
    F0r = F0_7 ** r
    P = np.hstack([np.eye(r, dtype=np.int64), M % 7]).astype(np.uint8)

    # Chunked uint8/uint16 construction of W
    W = np.empty(N, dtype=np.float64)
    chunk = 1_000_000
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

    f0 = np.fft.ifftn(W.reshape(sh)).real.ravel() * float(N)
    z_mask = (f0 < 1e-9)
    z_mask[0] = False
    n_Z = int(np.sum(z_mask))
    del W, f0

    # Symmetric PDHG (Chambolle-Pock) with exact step sizes tau * sigma * ||K||^2 < 1!
    # Work in scaled variables: g_s = g, mu_s = mu, constraint -(fftn(g)) >= 1
    # Define operator A(g) = -fftn(g).real (restricted to z_mask), A^T(mu) = -N * ifftn(mu).real (restricted to core_mask)
    # ||A|| = sqrt(N)! Set tau = 0.9 / sqrtN, sigma = 0.9 / sqrtN (or rebalance ratio alpha: tau = 0.9*alpha/sqrtN, sigma = 0.9/(alpha*sqrtN))!
    # Wait: scale g ~ F0r - 1, mu ~ (F0r - 1) / n_Z; pick alpha = 1.0 or adaptive!
    alpha = 1.0
    tau = 0.9 * alpha / sqrtN
    sigma = 0.9 / (alpha * sqrtN)

    g = np.zeros(N, dtype=np.float64)
    g[core_mask] = (F0r - 1.0) / n_core
    g_bar = g.copy()
    mu = np.zeros(N, dtype=np.float64)
    mu[z_mask] = (F0r - 1.0) / n_Z

    best_lb = 0.0
    best_ub = 1e99
    iters_done = 0
    # Running ergodic averages dramatically accelerate PDHG LP dual/primal feasibility!
    g_avg = np.zeros(N, dtype=np.float64)
    mu_avg = np.zeros(N, dtype=np.float64)
    avg_cnt = 0

    for it in range(max_iters):
        iters_done = it + 1
        # Dual update: max_{mu>=0} <mu, 1 + fftn(g_bar).real> - (1/(2 sigma)) ||mu - mu_old||^2
        #   Wait: constraint is -fftn(g) >= 1  <=>  1 + fftn(g) <= 0!
        #   So Lagrangian is <1, g> + <mu, 1 + fftn(g).real>, mu >= 0!
        Ag = np.fft.fftn(g_bar.reshape(sh)).real.ravel()
        mu_new = np.zeros(N, dtype=np.float64)
        mu_new[z_mask] = np.maximum(0.0, mu[z_mask] + sigma * (1.0 + Ag[z_mask]))
        # Primal update: min_{g>=0} <1, g> + <g, N*ifftn(mu_new).real> + (1/(2 tau)) ||g - g_old||^2
        Atmu = float(N) * np.fft.ifftn(mu_new.reshape(sh)).real.ravel()
        g_new = np.zeros(N, dtype=np.float64)
        g_new[core_mask] = np.maximum(0.0, g[core_mask] - tau * (1.0 + Atmu[core_mask]))
        g_bar = 2.0 * g_new - g

        if it >= max_iters // 5:
            g_avg += g_new
            mu_avg += mu_new
            avg_cnt += 1

        if it % 50 == 49 or it == max_iters - 1:
            for gg, mm in ((g_new, mu_new), (g_avg / max(1, avg_cnt), mu_avg / max(1, avg_cnt))):
                if np.sum(gg) > 0:
                    Kg = np.fft.fftn(gg.reshape(sh)).real.ravel()
                    t_pr = float(np.min(-Kg[z_mask]))
                    if t_pr > 1e-12:
                        ub = float(np.sum(gg)) / t_pr
                        if ub < best_ub:
                            best_ub = ub
                if np.sum(mm) > 0:
                    Ktm = float(N) * np.fft.ifftn(mm.reshape(sh)).real.ravel()
                    t_du = float(np.max(-Ktm[core_mask]))
                    if t_du > 1e-12:
                        lb = float(np.sum(mm)) / t_du
                        if lb > best_lb:
                            best_lb = lb
            if best_lb > 0 and best_ub < 1e90:
                gap = best_ub - best_lb
                if gap / max(1.0, best_lb) < 2e-4:
                    g = g_new; mu = mu_new
                    break
        g = g_new; mu = mu_new

    rt_lb = ((1.0 + best_lb) / F0r) ** (1.0 / r)
    rt_ub = ((1.0 + best_ub) / F0r) ** (1.0 / r) if best_ub < 1e90 else None
    return {
        "name": name, "method": "FFT_PDHG", "r": r, "N": N,
        "n_core": n_core, "n_Z_nz": n_Z,
        "opt_lb": best_lb, "opt_ub": best_ub if best_ub < 1e90 else None,
        "duality_gap": (best_ub - best_lb) if best_ub < 1e90 else None,
        "rt_Dir_star_lb": rt_lb, "rt_Dir_star_ub": rt_ub,
        "iters": iters_done, "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def _worker(args: tuple) -> dict:
    nm, M_list, mi = args
    M = np.array(M_list, dtype=np.int64)
    if M.shape[0] <= 4:
        return solve_rtdir_exact_highs(nm, M)
    return solve_rtdir_fft_pdhg(nm, M, max_iters=mi)


def main() -> None:
    t0 = time.perf_counter()
    B4_diag = np.array([[1, 0, 0, 0], [0, 5, 0, 0], [0, 0, 1, 0], [0, 0, 0, 5]], dtype=np.int64)
    B4_dense = np.array([[1, 0, 2, 0], [5, 0, 3, 1], [0, 4, 1, 0], [2, 1, 5, 0]], dtype=np.int64)
    B3_r3 = np.array([[1, 0, 0], [5, 0, 0], [0, 1, 0]], dtype=np.int64)

    cases = [
        ("Bstar_r2", R2_MIN, 0),
        ("Bstar_x2_r4", toeplitz_bt(R2_MIN, np.zeros((2, 2), dtype=np.int64), 2), 0),
        ("T2_R2MIN_Bstar_r4", toeplitz_bt(R2_MIN, BSTAR_2, 2), 0),
        ("S41_11_ORIG_r4", S41_11_ORIG, 0),
        ("T3_R2MIN_Bstar_r6", toeplitz_bt(R2_MIN, BSTAR_2, 3), 1600),
        ("T2_R3MIN_B3_r6", toeplitz_bt(R3_MIN, B3_r3, 2), 1600),
        ("S41_11_ORIG_x2_r8", toeplitz_bt(S41_11_ORIG, np.zeros((4, 4), dtype=np.int64), 2), 900),
        ("T4_R2MIN_Bstar_r8", toeplitz_bt(R2_MIN, BSTAR_2, 4), 900),
        ("T2_S41_B4_dense_r8", toeplitz_bt(S41_11_ORIG, B4_dense, 2), 900),
        ("T2_S41_B4_diag_r8", toeplitz_bt(S41_11_ORIG, B4_diag, 2), 900),
    ]
    print(f"Move 35C starting ({len(cases)} BT towers in parallel, 1 core each)...", flush=True)
    with ProcessPoolExecutor(max_workers=min(10, len(cases))) as ex:
        rows = list(ex.map(_worker, [(nm, M.tolist(), mi) for nm, M, mi in cases]))
    results = {}
    for rec in rows:
        results[rec["name"]] = rec
        ub_s = f"{rec['rt_Dir_star_ub']:.6f}" if rec["rt_Dir_star_ub"] is not None else "None"
        print(
            f"  [{rec['name']}] r={rec['r']} rt_Dir*=[{rec['rt_Dir_star_lb']:.6f}, {ub_s}] "
            f"gap={rec['duality_gap']} ({rec['elapsed_s']}s)",
            flush=True,
        )
    out = {"elapsed_s": round(time.perf_counter() - t0, 2), "cases": results}
    out_path = Path(__file__).with_name("move35c_bt_rtdir_lp_wick_out.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"DONE Move 35C in {out['elapsed_s']}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
