#!/usr/bin/env python3
"""Move 24A (Route B, Theta_lin scope ONLY):
  Sub-exp 1: Exhaustive BT4 census over ALL 7^4 = 2,401 off-diagonal 2x2 blocks B
             for [[R2_MIN, B], [0, R2_MIN]] and [[M_H5, B], [0, M_H5]], plus
             R1/R2/R3 regional anatomy of h* on BT4_r2min_best.
  Sub-exp 2: Nested / iterated block-triangular towers at r=6 (3-block R2_MIN towers
             with B_{12}=B_{23}=B*, plus 24 BT6_r3min samples) and r=8 (parallelized:
             2 nested [[BT4*, C], [0, BT4*]], 2 4-block R2_MIN towers, S41_11_ORIG x2,
             and 2 [[S41_11_ORIG, C], [0, S41_11_ORIG]]).
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np

BETA0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR_7 = 1.0 + 2.0 * BETA0_7
TH_7 = 7.0 / VBAR_7
F0_7 = (TH_7 ** 2) / 7.0
U1_7 = (1.0 + 2.0 * BETA0_7 * math.cos(2.0 * math.pi / 7.0)) / VBAR_7
U2_7 = (1.0 + 2.0 * BETA0_7 * math.cos(4.0 * math.pi / 7.0)) / VBAR_7
W7 = np.array([1.0, U1_7, U2_7, 0.0, 0.0, U2_7, U1_7], dtype=np.float64)

M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
R2_MIN = np.array([[1, 3], [2, 2]], dtype=np.int64)
R3_MIN = np.array([[1, 0, 6], [3, 1, 5], [3, 2, 1]], dtype=np.int64)
S41_11_ORIG = np.array([[1, 1, 5, 2], [6, 2, 2, 5], [5, 2, 5, 2], [1, 6, 4, 1]], dtype=np.int64)
S41_11_EDM = np.array([[2, 3, 6, 3], [1, 4, 2, 4], [0, 2, 6, 6], [6, 6, 1, 6]], dtype=np.int64)


def block_diag(mats: list[np.ndarray]) -> np.ndarray:
    tot = sum(m.shape[0] for m in mats)
    out = np.zeros((tot, tot), dtype=np.int64)
    off = 0
    for m in mats:
        k = m.shape[0]
        out[off:off + k, off:off + k] = m % 7
        off += k
    return out


def block_tri(A: np.ndarray, B: np.ndarray, C: np.ndarray) -> np.ndarray:
    r1, r2 = A.shape[0], C.shape[0]
    out = np.zeros((r1 + r2, r1 + r2), dtype=np.int64)
    out[:r1, :r1] = A % 7
    out[:r1, r1:] = B % 7
    out[r1:, r1:] = C % 7
    return out


def ternary_nz_canon(r: int) -> np.ndarray:
    vecs = []
    for v in product((-1, 0, 1), repeat=r):
        if not any(v):
            continue
        if next(x for x in v if x != 0) == 1:
            vecs.append(v)
    return np.array(vecs, dtype=np.int16)


def is_edge_free(M: np.ndarray, T_nz: np.ndarray) -> bool:
    Mb = (T_nz @ M.T) % 7
    return bool(np.all(np.max(np.minimum(Mb, 7 - Mb), axis=1) >= 2))


def proj_simplex(v: np.ndarray) -> np.ndarray:
    u = np.sort(v)[::-1]
    cssv = np.cumsum(u) - 1.0
    ind = np.arange(1, len(v) + 1)
    cond = u - cssv / ind > 0
    rho = ind[cond][-1]
    theta = cssv[cond][-1] / float(rho)
    return np.maximum(v - theta, 0.0)


def solve_full_posl2(name: str, M: np.ndarray, max_iters: int = 260,
                     try_clarabel: bool = True, return_arrays: bool = False) -> dict | tuple:
    t0 = time.perf_counter()
    r = M.shape[0]
    N = 7 ** r
    sh = (7,) * r
    F0r = F0_7 ** r
    P = np.hstack([np.eye(r, dtype=np.int64), M % 7])
    pows = np.array([7 ** (r - 1 - j) for j in range(r)], dtype=np.int64)

    W = np.empty(N, dtype=np.float64)
    chunk = 1_000_000
    for s in range(0, N, chunk):
        e = min(N, s + chunk)
        idx = np.arange(s, e, dtype=np.int64)
        coords = np.empty((e - s, r), dtype=np.int64)
        rem = idx
        for j in range(r - 1, -1, -1):
            coords[:, j] = rem % 7
            rem //= 7
        V = (coords @ P) % 7
        W[s:e] = np.prod(W7[V], axis=1)

    sum_core = float(np.sum(W[1:]))
    f0 = np.fft.ifftn(((VBAR_7 ** (2 * r)) * W).reshape(sh)).real.ravel()
    Z_idx = np.where(f0 < 1e-9)[0]
    del f0
    n_Z = int(len(Z_idx))
    if n_Z == 0:
        return {"name": name, "r": r, "M": M.tolist(), "n_Z": 0, "skipped": True}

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
    n_zp = len(zp_idx)

    core_mask = np.zeros(N, dtype=bool)
    core_mask[1:] = (W[1:] > 1e-14)
    p_full = np.zeros(N, dtype=np.float64)
    p_full[core_mask] = W[core_mask] / sum_core
    n_core = int(np.sum(core_mask))
    del W

    def obj_and_grad(mu_pair: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
        mu_arr = np.zeros(N, dtype=np.float64)
        mu_arr[zp_idx] = 0.5 * mu_pair
        mu_arr[zn_idx] = 0.5 * mu_pair
        Y = -sum_core * np.fft.fftn(mu_arr.reshape(sh)).real.ravel()
        Yp = np.maximum(Y, 0.0)
        f_val = float(np.sum(p_full * (Yp * Yp)))
        inv = np.fft.ifftn((p_full * Yp).reshape(sh)).real.ravel()
        grad = (-2.0 * sum_core * float(N)) * inv[zp_idx]
        return f_val, grad, Y

    solver_used = "FISTA_FFT"
    mu_best = None
    if try_clarabel and r <= 4 and n_zp <= 400:
        try:
            import cvxpy as cp
            c_idx = np.where(core_mask)[0]
            cc = np.empty((len(c_idx), r), dtype=np.int64)
            rem = c_idx.copy()
            for j in range(r - 1, -1, -1):
                cc[:, j] = rem % 7
                rem //= 7
            c_neg = ((-cc) % 7) @ pows
            cp_mask = c_idx < c_neg
            cp_idx = c_idx[cp_mask]
            pc = 2.0 * p_full[cp_idx]
            dots = (cc[cp_mask] @ zc[zp_mask].T) % 7
            C_mat = -sum_core * np.cos((2.0 * math.pi / 7.0) * dots)
            mu_v = cp.Variable(n_zp, nonneg=True)
            t_v = cp.Variable(len(cp_idx), nonneg=True)
            prob = cp.Problem(
                cp.Minimize(cp.sum(cp.multiply(pc, cp.square(t_v)))),
                [cp.sum(mu_v) == 1.0, t_v >= C_mat @ mu_v],
            )
            prob.solve(solver=cp.CLARABEL)
            if prob.status in ("optimal", "optimal_inaccurate"):
                mu_best = np.maximum(mu_v.value, 0.0)
                mu_best /= float(np.sum(mu_best))
                solver_used = "CLARABEL"
        except Exception:
            mu_best = None

    if mu_best is None:
        mu = np.full(n_zp, 1.0 / n_zp, dtype=np.float64)
        z = mu.copy()
        t = 1.0
        L = 0.5 * (sum_core ** 2)
        f_best = 1e30
        mu_best = mu.copy()
        for _ in range(max_iters):
            fz, gz, _ = obj_and_grad(z)
            while True:
                mu_n = proj_simplex(z - gz / L)
                fn, _, _ = obj_and_grad(mu_n)
                diff = mu_n - z
                if fn <= fz + float(np.dot(gz, diff)) + 0.5 * L * float(np.dot(diff, diff)) + 1e-12:
                    break
                L *= 2.0
                if L > 1e14:
                    break
            if fn < f_best:
                f_best = fn
                mu_best = mu_n.copy()
            if float(np.dot(gz, mu_n - mu)) > 0.0:
                t_n = 1.0
                z = mu_n.copy()
            else:
                t_n = 0.5 * (1.0 + math.sqrt(1.0 + 4.0 * t * t))
                z = mu_n + ((t - 1.0) / t_n) * (mu_n - mu)
            mu = mu_n
            t = t_n
            L = max(1e-6, L * 0.9)

    E_pos2, _, Y_star = obj_and_grad(mu_best)
    Yp = np.maximum(Y_star, 0.0)
    Yn = np.maximum(-Y_star, 0.0)
    E_Y2 = float(np.sum(p_full * (Y_star * Y_star)))
    E_neg = float(np.sum(p_full * Yn))
    pr_pos = float(np.sum(p_full[Y_star > 0.0]))
    cs_floor = ((1.0 + E_neg) ** 2) / pr_pos if pr_pos > 0 else None

    h_raw = Yp / math.sqrt(E_pos2)
    hq = (float(N) * np.fft.ifftn((p_full * h_raw).reshape(sh)).real.ravel())[zp_idx]
    t_min = float(np.min(-hq))
    if t_min > 1e-12:
        rt_CS_cert = ((1.0 + 1.0 / t_min) / F0r) ** (1.0 / r)
        eh = float(np.sum(p_full * h_raw))
        rt_Dir_cert = ((1.0 + eh / t_min) / F0r) ** (1.0 / r)
    else:
        rt_CS_cert = None
        rt_Dir_cert = None

    rt_CS_primal = ((1.0 + sum_core / math.sqrt(E_pos2)) / F0r) ** (1.0 / r)
    out = {
        "name": name, "r": r, "N": N, "F0_r": F0r, "M": M.tolist(),
        "solver": solver_used, "n_Z": n_Z, "n_zp": int(n_zp), "n_core": n_core,
        "n_Z_over_F0r": n_Z / F0r,
        "E_pos2": E_pos2, "log_Epos2_over_r": math.log(E_pos2) / r,
        "E_Y2": E_Y2, "pos_share": E_pos2 / E_Y2, "E_neg": E_neg, "pr_pos": pr_pos,
        "cs_floor": cs_floor,
        "rt_CS_primal": rt_CS_primal, "rt_CS_cert": rt_CS_cert, "rt_Dir_cert": rt_Dir_cert,
        "t_min_dual": t_min,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    if return_arrays:
        return out, p_full, core_mask, h_raw, Y_star
    return out


def _solve_worker(args: tuple) -> dict:
    name, M, max_iters, try_clarabel = args
    return solve_full_posl2(name, M, max_iters=max_iters, try_clarabel=try_clarabel)


def analyze_bt4_hstar(name: str, M: np.ndarray) -> dict:
    res, p, core_mask, h, _ = solve_full_posl2(name, M, max_iters=300, try_clarabel=True, return_arrays=True)
    N1 = 49
    N2 = 49
    p2d = p.reshape(N1, N2)
    h2d = h.reshape(N1, N2)
    cm2 = core_mask.reshape(N1, N2)
    regions = {}
    for rname, msk in [
        ("R1_only", cm2 & (np.arange(N1)[:, None] > 0) & (np.arange(N2)[None, :] == 0)),
        ("R2_only", cm2 & (np.arange(N1)[:, None] == 0) & (np.arange(N2)[None, :] > 0)),
        ("R3_both", cm2 & (np.arange(N1)[:, None] > 0) & (np.arange(N2)[None, :] > 0)),
    ]:
        pm = p2d[msk]
        hm = h2d[msk]
        mass = float(np.sum(pm))
        regions[rname] = {
            "count": int(np.sum(msk)),
            "p_mass": mass,
            "E_h_contrib": float(np.sum(pm * hm)),
            "E_h2_share": float(np.sum(pm * hm * hm)),
            "pr_h_pos_cond": float(np.sum(pm[hm > 1e-12]) / mass) if mass > 0 else 0.0,
        }
    return {"name": name, "E_pos2": res["E_pos2"], "log_Epos2_over_r": res["log_Epos2_over_r"], "n_Z": res["n_Z"], "regions": regions}


def run_bt4_census(label: str, A: np.ndarray, T4: np.ndarray, pool: ProcessPoolExecutor) -> tuple[dict, dict]:
    t0 = time.perf_counter()
    tasks = []
    for b00, b01, b10, b11 in product(range(7), repeat=4):
        B = np.array([[b00, b01], [b10, b11]], dtype=np.int64)
        M = block_tri(A, B, A)
        if is_edge_free(M, T4):
            tasks.append((f"{label}_B_{b00}{b01}{b10}{b11}", M, 300, True))
    results = list(pool.map(_solve_worker, tasks, chunksize=8))
    valid = [r for r in results if not r.get("skipped", False)]
    valid.sort(key=lambda r: r["E_pos2"])
    es = np.array([r["E_pos2"] for r in valid], dtype=np.float64)
    rds = np.array([r["rt_Dir_cert"] for r in valid if r["rt_Dir_cert"] is not None], dtype=np.float64)
    summary = {
        "label": label,
        "total_B_checked": 2401,
        "n_ef": len(tasks),
        "n_Z_pos": len(valid),
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "E_pos2_stats": {
            "min": float(np.min(es)), "p5": float(np.percentile(es, 5)),
            "median": float(np.median(es)), "max": float(np.max(es)),
        },
        "rt_Dir_stats": {
            "min": float(np.min(rds)), "p5": float(np.percentile(rds, 5)),
            "median": float(np.median(rds)), "max": float(np.max(rds)),
        },
        "worst_5": valid[:5],
        "best_3": valid[-3:][::-1],
    }
    w0 = valid[0]
    print(f"  [BT4 {label}] n_ef={len(tasks)} n_Z>0={len(valid)} E+*: min={es.min():.5f} p5={np.percentile(es,5):.5f} med={np.median(es):.5f} max={es.max():.5f} | worst={w0['name']} rt_Dir={w0['rt_Dir_cert']:.5f} ({summary['elapsed_s']}s)", flush=True)
    return summary, w0


def main() -> None:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("move24a_routeb_bt_towers_wick_out.json")
    t0 = time.perf_counter()

    T4 = ternary_nz_canon(4)
    T6 = ternary_nz_canon(6)
    T8 = ternary_nz_canon(8)
    rng = np.random.default_rng(2401)

    with ProcessPoolExecutor(max_workers=14) as pool:
        print("=== Sub-exp 1: Exhaustive BT4 Census (all 2,401 2x2 B blocks) ===", flush=True)
        bt4_r2_sum, bt4_r2_best = run_bt4_census("BT4_r2min", R2_MIN, T4, pool)
        bt4_h5_sum, bt4_h5_best = run_bt4_census("BT4_MH5", M_H5, T4, pool)

        M_bt4_r2_best = np.array(bt4_r2_best["M"], dtype=np.int64)
        B_star = M_bt4_r2_best[:2, 2:].copy()
        print(f"  B_star (worst R2_MIN coupling): {B_star.tolist()}", flush=True)
        anat_bt4 = analyze_bt4_hstar("BT4_r2min_best_anat", M_bt4_r2_best)
        print(f"  BT4_r2min_best anatomy: R1_E2={anat_bt4['regions']['R1_only']['E_h2_share']:.4f} R2_E2={anat_bt4['regions']['R2_only']['E_h2_share']:.4f} R3_E2={anat_bt4['regions']['R3_both']['E_h2_share']:.4f}", flush=True)

        # Sub-exp 2A: r=6 3-block towers with R2_MIN on diag and B_star on superdiag
        print("\n=== Sub-exp 2A: r=6 3-Block R2_MIN Towers (B12=B23=B*) ===", flush=True)
        t6_tasks = []
        M0_6 = np.zeros((6, 6), dtype=np.int64)
        M0_6[0:2, 0:2] = R2_MIN; M0_6[2:4, 2:4] = R2_MIN; M0_6[4:6, 4:6] = R2_MIN
        M0_6[0:2, 2:4] = B_star; M0_6[2:4, 4:6] = B_star
        if is_edge_free(M0_6, T6):
            t6_tasks.append(("T6_3blk_Bstar_B13_0", M0_6.copy(), 260, False))
        added = 0
        for _ in range(50000):
            B13 = rng.integers(0, 7, size=(2, 2), dtype=np.int64)
            if not np.any(B13):
                continue
            Mc = M0_6.copy()
            Mc[0:2, 4:6] = B13
            if is_edge_free(Mc, T6):
                t6_tasks.append((f"T6_3blk_Bstar_rand_{added}", Mc, 260, False))
                added += 1
                if added >= 10:
                    break
        t6_towers = list(pool.map(_solve_worker, t6_tasks))
        t6_towers.sort(key=lambda r: r["E_pos2"])
        for r in t6_towers[:5]:
            print(f"  [{r['name']:24s}] n_Z={r['n_Z']:5d} E+*={r['E_pos2']:.5f} log/r={r['log_Epos2_over_r']:.4f} rt_Dir={r['rt_Dir_cert']:.5f} ({r['elapsed_s']}s)", flush=True)

        # Sub-exp 2B: r=6 BT6_r3min (24 edge-free: 12 sparse + 12 dense)
        print("\n=== Sub-exp 2B: r=6 BT6_r3min Search (12 sparse + 12 dense) ===", flush=True)
        bt6_tasks = []
        sp_cnt = 0
        for _ in range(50000):
            B = np.zeros((3, 3), dtype=np.int64)
            knz = int(rng.integers(1, 5))
            pos = rng.choice(9, size=knz, replace=False)
            B.ravel()[pos] = rng.integers(1, 7, size=knz)
            Mc = block_tri(R3_MIN, B, R3_MIN)
            if is_edge_free(Mc, T6):
                bt6_tasks.append((f"BT6_r3min_sp_{sp_cnt}", Mc, 260, False))
                sp_cnt += 1
                if sp_cnt >= 12:
                    break
        dn_cnt = 0
        for _ in range(50000):
            B = rng.integers(0, 7, size=(3, 3), dtype=np.int64)
            if not np.any(B):
                continue
            Mc = block_tri(R3_MIN, B, R3_MIN)
            if is_edge_free(Mc, T6):
                bt6_tasks.append((f"BT6_r3min_dn_{dn_cnt}", Mc, 260, False))
                dn_cnt += 1
                if dn_cnt >= 12:
                    break
        bt6_res = list(pool.map(_solve_worker, bt6_tasks))
        bt6_res.sort(key=lambda r: r["E_pos2"])
        es6 = np.array([r["E_pos2"] for r in bt6_res], dtype=np.float64)
        print(f"  [BT6_r3min] n={len(bt6_res)} E+*: min={es6.min():.5f} med={np.median(es6):.5f} max={es6.max():.5f} | worst={bt6_res[0]['name']} rt_Dir={bt6_res[0]['rt_Dir_cert']:.5f}", flush=True)

        # Sub-exp 2C: r=8 nested block-triangular towers + S41_11_ORIG baseline
        print("\n=== Sub-exp 2C: r=8 Nested Towers & S41_11_ORIG Baseline ===", flush=True)
        s41_base = solve_full_posl2("S41_11_ORIG_r4", S41_11_ORIG, max_iters=300, try_clarabel=True)
        print(f"  [S41_11_ORIG_r4] n_Z={s41_base['n_Z']} E+*={s41_base['E_pos2']:.5f} log/r={s41_base['log_Epos2_over_r']:.4f} rt_Dir={s41_base['rt_Dir_cert']:.5f}", flush=True)

        t8_tasks = [("S41_11_ORIG_x2", block_diag([S41_11_ORIG, S41_11_ORIG]), 150, False)]
        # 2 nested [[BT4*, C], [0, BT4*]]
        cnt = 0
        for _ in range(100000):
            C = rng.integers(0, 7, size=(4, 4), dtype=np.int64)
            if not np.any(C):
                continue
            Mc = block_tri(M_bt4_r2_best, C, M_bt4_r2_best)
            if is_edge_free(Mc, T8):
                t8_tasks.append((f"BT8_nested_BT4star_{cnt}", Mc, 150, False))
                cnt += 1
                if cnt >= 2:
                    break
        # 2 4-block upper-triangular towers with R2_MIN on diag and B_star on superdiag
        M0_8 = np.zeros((8, 8), dtype=np.int64)
        for bi in range(4):
            M0_8[2 * bi:2 * bi + 2, 2 * bi:2 * bi + 2] = R2_MIN
        for bi in range(3):
            M0_8[2 * bi:2 * bi + 2, 2 * bi + 2:2 * bi + 4] = B_star
        cnt = 0
        if is_edge_free(M0_8, T8):
            t8_tasks.append(("T8_4blk_Bstar_zero", M0_8.copy(), 150, False))
            cnt += 1
        for _ in range(100000):
            if cnt >= 2:
                break
            Mc = M0_8.copy()
            Mc[0:2, 4:6] = rng.integers(0, 7, size=(2, 2), dtype=np.int64)
            Mc[2:4, 6:8] = rng.integers(0, 7, size=(2, 2), dtype=np.int64)
            Mc[0:2, 6:8] = rng.integers(0, 7, size=(2, 2), dtype=np.int64)
            if is_edge_free(Mc, T8):
                t8_tasks.append((f"T8_4blk_Bstar_rand_{cnt}", Mc, 150, False))
                cnt += 1
        # 2 [[S41_11_ORIG, C], [0, S41_11_ORIG]]
        cnt = 0
        for _ in range(100000):
            C = rng.integers(0, 7, size=(4, 4), dtype=np.int64)
            if not np.any(C):
                continue
            Mc = block_tri(S41_11_ORIG, C, S41_11_ORIG)
            if is_edge_free(Mc, T8):
                t8_tasks.append((f"BT8_S41_ORIG_{cnt}", Mc, 150, False))
                cnt += 1
                if cnt >= 2:
                    break
        print(f"  Launching {len(t8_tasks)} r=8 instances in parallel...", flush=True)
        t8_res = list(pool.map(_solve_worker, t8_tasks))
        for r in t8_res:
            print(f"  [{r['name']:24s}] n_Z={r['n_Z']:7d} E+*={r['E_pos2']:.5f} log/r={r['log_Epos2_over_r']:.4f} rt_Dir={r['rt_Dir_cert']:.5f} ({r['elapsed_s']}s)", flush=True)

    out = {
        "total_elapsed_s": round(time.perf_counter() - t0, 2),
        "subexp1_bt4_r2min": bt4_r2_sum,
        "subexp1_bt4_mh5": bt4_h5_sum,
        "subexp1_bt4_r2min_best_anatomy": anat_bt4,
        "subexp2a_t6_3blk_bstar": t6_towers,
        "subexp2b_bt6_r3min": {
            "n_solved": len(bt6_res),
            "E_pos2_stats": {"min": float(es6.min()), "median": float(np.median(es6)), "max": float(es6.max())},
            "worst_3": bt6_res[:3],
            "all_summary": [
                {"name": r["name"], "n_Z": r["n_Z"], "E_pos2": r["E_pos2"], "log_Epos2_over_r": r["log_Epos2_over_r"], "rt_Dir_cert": r["rt_Dir_cert"]}
                for r in bt6_res
            ],
        },
        "subexp2c_s41_orig_r4": s41_base,
        "subexp2c_r8_towers": t8_res,
    }
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} ({out_path.stat().st_size / 1024:.1f} KB) in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
