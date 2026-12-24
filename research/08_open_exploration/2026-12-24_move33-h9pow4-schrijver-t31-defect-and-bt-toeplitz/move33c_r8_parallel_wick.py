#!/usr/bin/env python3
"""Move 33C parallel finisher: runs remaining r=8 BT Toeplitz towers in parallel (1 core/FFT worker each)
and computes EXACT Move 24A rt_CS_primal, rt_CS_cert, and rt_Dir_cert for all cases!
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

from move33c_bt_toeplitz_parseval_wick import (
    F0_7, R2_MIN, BSTAR_2, R3_MIN, S41_11_ORIG, VBAR_7, W7, proj_simplex, toeplitz_bt,
)


def solve_bt_exact_metrics(name: str, M: np.ndarray, max_iters: int = 800, tol_gap: float = 5e-5) -> dict:
    t0 = time.perf_counter()
    r = M.shape[0]
    N = 7 ** r
    sh = (7,) * r
    F0r = F0_7 ** r
    P = np.hstack([np.eye(r, dtype=np.int64), M % 7]).astype(np.uint8)
    pows = np.array([7 ** (r - 1 - j) for j in range(r)], dtype=np.int64)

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

    sum_core = float(np.sum(W[1:]))
    assert abs((1.0 + sum_core) - F0r) < 1e-10
    f0 = np.fft.ifftn(((VBAR_7 ** (2 * r)) * W).reshape(sh)).real.ravel()
    Z_idx = np.where(f0 < 1e-9)[0]
    n_Z = int(Z_idx.size)
    W_Z_0 = float(np.sum(W))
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
    del W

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

    mu_pair = np.full(n_zp, 1.0 / n_zp, dtype=np.float64)
    y_pair = mu_pair.copy()
    t_fista = 1.0
    L = 2.0 * (sum_core ** 2) * 0.25
    best_f = 1e99
    best_lb = -1e99
    best_ey2 = None
    best_eym = None
    best_rt_cs_cert = None
    best_rt_dir_cert = None
    iters_done = 0
    for it in range(max_iters):
        iters_done = it + 1
        fy, gy, _, _ = eval_fn(y_pair)
        while True:
            cand = proj_simplex(y_pair - gy / L)
            fc, gc, Yc, Ypc = eval_fn(cand)
            diff = cand - y_pair
            if fc <= fy + float(np.dot(gy, diff)) + 0.5 * L * float(np.dot(diff, diff)) + 1e-13:
                break
            L *= 1.8
            if L > 1e14:
                break
        lb = fc + float(np.min(gc)) - float(np.dot(cand, gc))
        if fc < best_f:
            best_f = fc
            best_ey2 = float(np.sum(p_full * (Yc * Yc)))
            best_eym = float(np.sum(p_full * np.maximum(-Yc, 0.0)))
            h_raw = Ypc / math.sqrt(max(fc, 1e-30))
            hq = (float(N) * np.fft.ifftn((p_full * h_raw).reshape(sh)).real.ravel())[zp_idx]
            t_min = float(np.min(-hq))
            if t_min > 1e-12:
                eh = float(np.sum(p_full * h_raw))
                best_rt_cs_cert = ((1.0 + 1.0 / t_min) / F0r) ** (1.0 / r)
                best_rt_dir_cert = ((1.0 + eh / t_min) / F0r) ** (1.0 / r)
        if lb > best_lb:
            best_lb = lb
        gap = best_f - best_lb
        if float(np.dot(y_pair - cand, cand - mu_pair)) > 0:
            t_fista = 1.0
            y_pair = cand.copy()
        else:
            tn = 0.5 * (1.0 + math.sqrt(1.0 + 4.0 * t_fista * t_fista))
            y_pair = cand + ((t_fista - 1.0) / tn) * (cand - mu_pair)
            t_fista = tn
        mu_pair = cand
        if it % 40 == 39:
            L = max(L * 0.92, 1e-4)
        if (it + 1) % 50 == 0:
            print(f"    [{name}] it={it+1}/{max_iters} E+=[{best_lb:.5f}, {best_f:.5f}] gap={gap:.2e} rt_Dir={best_rt_dir_cert}", flush=True)
        if gap <= tol_gap and it >= 10:
            break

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

    best_ey2_min, best_ey2_lb = 1e99, -1e99
    for it in range(min(150, max_iters)):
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
        if it % 40 == 39:
            Lq = max(Lq * 0.92, 1e-4)

    rt_cs_primal = ((1.0 + sum_core / math.sqrt(max(best_f, 1e-30))) / F0r) ** (1.0 / r)
    mu_W_mu_min = 1.0 + best_ey2_min / sum_core
    return {
        "name": name, "r": r, "n_Z": n_Z, "n_zp": n_zp, "n_core": n_core,
        "F0_r": F0r, "W_Z_0": W_Z_0,
        "E_plus_primal": best_f, "E_plus_dual_lb": best_lb, "gap": best_f - best_lb,
        "log_Eplus_over_r": math.log(max(best_f, 1.0)) / r,
        "E_Y2_at_opt": best_ey2, "E_Yminus_at_opt": best_eym,
        "BT_Parseval_lb": (1.0 + best_eym) ** 2,
        "min_E_Y2_primal": best_ey2_min, "min_E_Y2_dual_lb": best_ey2_lb,
        "min_mu_WZ_mu": mu_W_mu_min,
        "excess_over_1_plus_inv_sumcore": mu_W_mu_min - (1.0 + 1.0 / sum_core),
        "rt_CS_primal": rt_cs_primal,
        "rt_CS_cert": best_rt_cs_cert,
        "rt_Dir_cert": best_rt_dir_cert,
        "iters": iters_done, "elapsed_s": round(time.perf_counter() - t0, 3),
    }


def _worker(args: tuple[str, list, int, float]) -> tuple[str, dict]:
    nm, M_list, mi, tg = args
    return nm, solve_bt_exact_metrics(nm, np.array(M_list, dtype=np.int64), max_iters=mi, tol_gap=tg)


def main() -> None:
    t0 = time.perf_counter()
    B4_s41_1 = np.array([[1, 0, 0, 0], [0, 5, 0, 0], [0, 0, 1, 0], [0, 0, 0, 5]], dtype=np.int64)
    B4_s41_2 = np.array([[1, 0, 2, 0], [5, 0, 3, 1], [0, 4, 1, 0], [2, 1, 5, 0]], dtype=np.int64)
    B3_r3 = np.array([[1, 0, 0], [5, 0, 0], [0, 1, 0]], dtype=np.int64)
    all_cases = [
        ("S41_11_ORIG_r4", S41_11_ORIG, 600, 1e-6),
        ("T2_R2MIN_Bstar_r4", toeplitz_bt(R2_MIN, BSTAR_2, 2), 600, 1e-6),
        ("T3_R2MIN_Bstar_r6", toeplitz_bt(R2_MIN, BSTAR_2, 3), 700, 2e-5),
        ("T2_R3MIN_B3_r6", toeplitz_bt(R3_MIN, B3_r3, 2), 700, 2e-5),
        ("T4_R2MIN_Bstar_r8", toeplitz_bt(R2_MIN, BSTAR_2, 4), 450, 1e-4),
        ("T2_S41_B4_diag_r8", toeplitz_bt(S41_11_ORIG, B4_s41_1, 2), 450, 1e-4),
        ("T2_S41_B4_dense_r8", toeplitz_bt(S41_11_ORIG, B4_s41_2, 2), 450, 1e-4),
        ("S41_11_ORIG_x2_r8", toeplitz_bt(S41_11_ORIG, np.zeros((4, 4), dtype=np.int64), 2), 450, 1e-4),
    ]
    out_path = Path(__file__).with_name("move33c_bt_toeplitz_parseval_wick_out.json")
    results = json.loads(out_path.read_text()) if out_path.exists() else {"cases": {}}
    # Recompute r=4,6 cleanly (only ~70s total) or keep finished r=8 and only fill missing/wrong rt_Dir_cert!
    todo = [
        (nm, M.tolist(), mi, tg) for nm, M, mi, tg in all_cases
        if nm not in results["cases"] or "rt_CS_primal" not in results["cases"][nm]
    ]
    print(f"Launching {len(todo)} parallel BT workers (1 core each): {[t[0] for t in todo]}", flush=True)
    with ProcessPoolExecutor(max_workers=min(8, max(1, len(todo)))) as pool:
        for nm, rec in pool.map(_worker, todo):
            print(
                f"  DONE [{nm}] r={rec['r']} n_Z={rec['n_Z']} E+=[{rec['E_plus_dual_lb']:.5f}, {rec['E_plus_primal']:.5f}] "
                f"(gap={rec['gap']:.2e}) log/r={rec['log_Eplus_over_r']:.5f} "
                f"rt_CS_p={rec['rt_CS_primal']:.5f} rt_Dir={rec['rt_Dir_cert']} s={rec['elapsed_s']}",
                flush=True,
            )
            results["cases"][nm] = rec
            out_path.write_text(json.dumps(results, indent=2))
    results["total_s"] = round(time.perf_counter() - t0, 3)
    out_path.write_text(json.dumps(results, indent=2))
    print(f"\nSaved {out_path} in {results['total_s']}s", flush=True)


if __name__ == "__main__":
    main()
