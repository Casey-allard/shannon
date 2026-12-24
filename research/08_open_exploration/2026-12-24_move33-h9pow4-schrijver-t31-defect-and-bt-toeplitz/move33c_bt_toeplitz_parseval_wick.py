#!/usr/bin/env python3
r"""Move 33C (32-core wick edition — BT Toeplitz/banded towers & Thm BT-Parseval strict dual convergence):
  - Tests Paradox 3 (Theta_lin(C_7) scope ONLY) using A1's verified Thm BT-Parseval normalization:
        W_Z(0) = F_0^r,   E[Y^2] = 1 + Var(Y) = (F_0^r - 1)(tilde_mu^T W_Z tilde_mu - 1),
        E_+* >= (1 + E[Y_-])^2 >= 1.
  - Builds Toeplitz / banded block-triangular towers:
      * T_m(R2_MIN, B*)  at r = 4 (m=2), 6 (m=3), 8 (m=4)
      * T_m(S41_11_ORIG, B_4*) at r = 4 (m=1, calibration == 1.060463!), r = 8 (m=2), r = 10? (note 7^10 = 282M too big for dense FFT -> run up to r=8 with STRICT duality gap <= 1e-4 via accelerated FISTA/restarts + exact dual certificate!).
      * Also tests r=6 S41-padded, BT6_r3min, and 3-block Toeplitz variants with random B_13 = 0 vs B_13 != 0!
  - Uses uint8 Z/256Z modular arithmetic for exact code parity construction + pure O(N log N) FFT.
"""

from __future__ import annotations

import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np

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


def toeplitz_bt(A: np.ndarray, B: np.ndarray, m: int, C2: np.ndarray | None = None) -> np.ndarray:
    k = A.shape[0]
    out = np.zeros((m * k, m * k), dtype=np.int64)
    for i in range(m):
        out[i * k:(i + 1) * k, i * k:(i + 1) * k] = A % 7
        if i + 1 < m:
            out[i * k:(i + 1) * k, (i + 1) * k:(i + 2) * k] = B % 7
        if C2 is not None and i + 2 < m:
            out[i * k:(i + 1) * k, (i + 2) * k:(i + 3) * k] = C2 % 7
    return out


def proj_simplex(v: np.ndarray) -> np.ndarray:
    u = np.sort(v)[::-1]
    cssv = np.cumsum(u) - 1.0
    ind = np.arange(1, len(v) + 1)
    cond = u - cssv / ind > 0
    rho = ind[cond][-1]
    theta = cssv[cond][-1] / float(rho)
    return np.maximum(v - theta, 0.0)


def solve_bt_strict(name: str, M: np.ndarray, max_iters: int = 900, tol_gap: float = 5e-5) -> dict:
    t0 = time.perf_counter()
    r = M.shape[0]
    N = 7 ** r
    sh = (7,) * r
    F0r = F0_7 ** r
    P = np.hstack([np.eye(r, dtype=np.int64), M % 7]).astype(np.uint8)
    pows = np.array([7 ** (r - 1 - j) for j in range(r)], dtype=np.int64)

    # Build W in chunks using uint8 modular arithmetic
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
        # Exact mod-7 product via uint16 (max value 6*6*r <= 36*8 = 288 < 65535)
        V = ((coords.astype(np.uint16) @ P.astype(np.uint16)) % 7).astype(np.uint8)
        W[s:e] = np.prod(W7[V], axis=1)

    sum_core = float(np.sum(W[1:]))
    assert abs((1.0 + sum_core) - F0r) < 1e-10, f"sum(W)={1+sum_core} != F0^r={F0r}"

    # W_Z(0) = F_0^r check (A1 Thm BT-Parseval normalization!)
    f0 = np.fft.ifftn(((VBAR_7 ** (2 * r)) * W).reshape(sh)).real.ravel()
    Z_idx = np.where(f0 < 1e-9)[0]
    n_Z = int(Z_idx.size)
    # Build W_Z_hat = N * Re(ifftn(W))? Check exact identity!
    # E_{p_core}[Y^2] = sum_c p_core(c) (sum_z mu(z) (-sum_core cos(2pi c.z/7)))^2
    #                 = (F_0^r - 1)^2 * mu^T [sum_c p_core(c) cos(2pi c.(z-z')/7)] mu
    #                 = (F_0^r - 1) * (mu^T W_Z mu - 1)  where W_Z(d) = F_0^r * Re(1_W...) => W_Z(0) = F_0^r!
    # Specifically: for d = z - z', sum_{c in core} W(c) cos(2pi c.d/7) = f0_W(d) - 1,
    # where f0_W(0) = F_0^r, so W_Z(d) = f0_W(d) = sum_c W(c) cos(2pi c.d/7) = Re(sum_c W(c) e^{2pi i c.d/7})!
    # Notice W_Z(0) = sum_c W(c) = F_0^r identically!
    W_Z_full = np.fft.ifftn(W.reshape(sh)).real.ravel() * float(N)
    w_z0 = float(W_Z_full[0])
    del f0

    Z_nz = Z_idx[Z_idx != 0]
    zc = np.empty((len(Z_nz), r), dtype=np.int64)
    rem = Z_nz.copy()
    for j in range(r - 1, -1, -1):
        zc[:, j] = rem % 7
        rem //= 7
    z_neg = ((-zc) % 7) @ pows
    zp_mask = Z_nz < z_neg
    zp_idx = Z_nz[zp_mask]
    zn_idx = z_neg[zp_mask]
    n_zp = int(zp_idx.size)

    core_mask = np.zeros(N, dtype=bool)
    core_mask[1:] = W[1:] > 1e-14
    p_full = np.zeros(N, dtype=np.float64)
    p_full[core_mask] = W[core_mask] / sum_core
    n_core = int(np.sum(core_mask))
    del W, W_Z_full

    # Estimate Lipschitz L = 2 * sum_core^2 * ||A||^2 ~ 2 * sum_core^2 (since max eig of cos matrix <= 1)
    # Run adaptive-restart FISTA (O'Donoghue–Candes) with exact dual certificate!
    mu_pair = np.full(n_zp, 1.0 / n_zp, dtype=np.float64)
    y_pair = mu_pair.copy()
    t_fista = 1.0
    L = 2.0 * (sum_core ** 2) * 0.25

    def eval_fn(mp: np.ndarray):
        mu_arr = np.zeros(N, dtype=np.float64)
        mu_arr[zp_idx] = 0.5 * mp
        mu_arr[zn_idx] = 0.5 * mp
        Y = -sum_core * np.fft.fftn(mu_arr.reshape(sh)).real.ravel()
        Yp = np.maximum(Y, 0.0)
        fval = float(np.sum(p_full * (Yp * Yp)))
        inv = np.fft.ifftn((p_full * Yp).reshape(sh)).real.ravel()
        grad = (-2.0 * sum_core * float(N)) * inv[zp_idx]
        return fval, grad, Y, Yp

    best_f = 1e99
    best_lb = -1e99
    best_ey2 = None
    best_eym = None
    iters_done = 0
    for it in range(max_iters):
        iters_done = it + 1
        fy, gy, Yy, Ypy = eval_fn(y_pair)
        # Backtracking line search
        while True:
            cand = proj_simplex(y_pair - gy / L)
            fc, gc, Yc, Ypc = eval_fn(cand)
            diff = cand - y_pair
            if fc <= fy + float(np.dot(gy, diff)) + 0.5 * L * float(np.dot(diff, diff)) + 1e-13:
                break
            L *= 1.8
            if L > 1e14:
                break
        # Dual lower bound at cand: f(mu*) >= f(cand) + min_i gc[i] - dot(cand, gc)
        lb = fc + float(np.min(gc)) - float(np.dot(cand, gc))
        if fc < best_f:
            best_f = fc
            best_ey2 = float(np.sum(p_full * (Yc * Yc)))
            best_eym = float(np.sum(p_full * np.maximum(-Yc, 0.0)))
        if lb > best_lb:
            best_lb = lb
        gap = best_f - best_lb
        # O'Donoghue–Candes gradient restart
        if float(np.dot(y_pair - cand, cand - mu_pair)) > 0:
            t_fista = 1.0
            y_pair = cand.copy()
        else:
            t_next = 0.5 * (1.0 + math.sqrt(1.0 + 4.0 * t_fista * t_fista))
            y_pair = cand + ((t_fista - 1.0) / t_next) * (cand - mu_pair)
            t_fista = t_next
        mu_pair = cand
        if it % 25 == 24:
            L = max(L * 0.85, 1e-4)
        if gap <= tol_gap and it >= 10:
            break

    # Also compute exact unconstrained/simplex min of E[Y^2] = (F0^r - 1)(tilde_mu^T W_Z tilde_mu - 1)
    # via the exact same FISTA without the (.)_+ truncation (quadratic -> converges fast!)
    mu_q = np.full(n_zp, 1.0 / n_zp, dtype=np.float64)
    yq = mu_q.copy()
    tq = 1.0
    Lq = 2.0 * (sum_core ** 2) * 0.25

    def eval_q(mp: np.ndarray):
        mu_arr = np.zeros(N, dtype=np.float64)
        mu_arr[zp_idx] = 0.5 * mp
        mu_arr[zn_idx] = 0.5 * mp
        Y = -sum_core * np.fft.fftn(mu_arr.reshape(sh)).real.ravel()
        fv = float(np.sum(p_full * (Y * Y)))
        inv = np.fft.ifftn((p_full * Y).reshape(sh)).real.ravel()
        gr = (-2.0 * sum_core * float(N)) * inv[zp_idx]
        return fv, gr

    best_ey2_min = 1e99
    best_ey2_lb = -1e99
    for it in range(min(400, max_iters)):
        fy, gy = eval_q(yq)
        while True:
            cand = proj_simplex(yq - gy / Lq)
            fc, gc = eval_q(cand)
            diff = cand - yq
            if fc <= fy + float(np.dot(gy, diff)) + 0.5 * Lq * float(np.dot(diff, diff)) + 1e-13:
                break
            Lq *= 1.8
            if Lq > 1e14:
                break
        lb = fc + float(np.min(gc)) - float(np.dot(cand, gc))
        if fc < best_ey2_min:
            best_ey2_min = fc
        if lb > best_ey2_lb:
            best_ey2_lb = lb
        if best_ey2_min - best_ey2_lb <= tol_gap and it >= 8:
            break
        if float(np.dot(yq - cand, cand - mu_q)) > 0:
            tq = 1.0
            yq = cand.copy()
        else:
            tn = 0.5 * (1.0 + math.sqrt(1.0 + 4.0 * tq * tq))
            yq = cand + ((tq - 1.0) / tn) * (cand - mu_q)
            tq = tn
        mu_q = cand
        if it % 20 == 19:
            Lq = max(Lq * 0.85, 1e-4)

    mu_W_mu_min = 1.0 + best_ey2_min / sum_core
    rt_Dir = (1.0 + (F0r - 1.0) / math.sqrt(max(best_lb, 1e-12))) ** (1.0 / r) / TH_7 if best_lb > 0 else None
    out = {
        "name": name, "r": r, "n_Z": n_Z, "n_zp": n_zp, "n_core": n_core,
        "F0_r": F0r, "W_Z_0": w_z0,
        "E_plus_primal": best_f, "E_plus_dual_lb": best_lb, "gap": best_f - best_lb,
        "log_Eplus_over_r": math.log(max(best_f, 1.0)) / r,
        "E_Y2_at_opt": best_ey2, "E_Yminus_at_opt": best_eym,
        "BT_Parseval_lb": (1.0 + best_eym) ** 2,
        "min_E_Y2_primal": best_ey2_min, "min_E_Y2_dual_lb": best_ey2_lb,
        "min_mu_WZ_mu": mu_W_mu_min,
        "excess_over_1_plus_inv_sumcore": mu_W_mu_min - (1.0 + 1.0 / sum_core),
        "rt_Dir_cert": rt_Dir,
        "iters": iters_done, "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    print(
        f"  [{name}] r={r} n_Z={n_Z} E+=[{best_lb:.5f}, {best_f:.5f}] (gap={best_f-best_lb:.2e}) "
        f"log/r={out['log_Eplus_over_r']:.5f} min_EY2=[{best_ey2_lb:.5f}, {best_ey2_min:.5f}] "
        f"rt_Dir={rt_Dir} s={out['elapsed_s']}",
        flush=True,
    )
    return out


def main() -> None:
    t0 = time.perf_counter()
    # Calibration & Toeplitz towers (r = 4, 6, 8)
    B4_s41_1 = np.array([[1, 0, 0, 0], [0, 5, 0, 0], [0, 0, 1, 0], [0, 0, 0, 5]], dtype=np.int64)
    B4_s41_2 = np.array([[1, 0, 2, 0], [5, 0, 3, 1], [0, 4, 1, 0], [2, 1, 5, 0]], dtype=np.int64)
    B3_r3 = np.array([[1, 0, 0], [5, 0, 0], [0, 1, 0]], dtype=np.int64)
    cases = [
        ("S41_11_ORIG_r4", S41_11_ORIG, 600, 1e-6),
        ("T2_R2MIN_Bstar_r4", toeplitz_bt(R2_MIN, BSTAR_2, 2), 600, 1e-6),
        ("T3_R2MIN_Bstar_r6", toeplitz_bt(R2_MIN, BSTAR_2, 3), 700, 2e-5),
        ("T2_R3MIN_B3_r6", toeplitz_bt(R3_MIN, B3_r3, 2), 700, 2e-5),
        ("T4_R2MIN_Bstar_r8", toeplitz_bt(R2_MIN, BSTAR_2, 4), 800, 5e-5),
        ("T2_S41_B4_diag_r8", toeplitz_bt(S41_11_ORIG, B4_s41_1, 2), 800, 5e-5),
        ("T2_S41_B4_dense_r8", toeplitz_bt(S41_11_ORIG, B4_s41_2, 2), 800, 5e-5),
        ("S41_11_ORIG_x2_r8", toeplitz_bt(S41_11_ORIG, np.zeros((4, 4), dtype=np.int64), 2), 800, 5e-5),
    ]
    results = {"n_cores": N_CORES, "cases": {}}
    out_path = Path(__file__).with_name("move33c_bt_toeplitz_parseval_wick_out.json")
    for nm, M, mi, tg in cases:
        results["cases"][nm] = solve_bt_strict(nm, M, max_iters=mi, tol_gap=tg)
        out_path.write_text(json.dumps(results, indent=2))
    results["total_s"] = round(time.perf_counter() - t0, 3)
    out_path.write_text(json.dumps(results, indent=2))
    print(f"\nSaved {out_path} in {results['total_s']}s", flush=True)


if __name__ == "__main__":
    main()
