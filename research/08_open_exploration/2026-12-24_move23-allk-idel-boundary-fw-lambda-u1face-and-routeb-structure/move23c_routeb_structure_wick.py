#!/usr/bin/env python3
"""Move 23C (Route B, Theta_lin scope ONLY):
  Sub-exp 1: Direct-sum / block-diagonal scaling (M_H5, r2_min, r3_min, mixed).
  Sub-exp 2: Block-triangular adversary [[A, B], [0, A]] at r=4 (6 mats) and r=6 (4 mats).
  Sub-exp 3: Adversarial high-|Z| / min-E_+* hunt at r=4 (3000 sampled -> top 10 + min Z)
             and r=5 (1500 sampled -> top 8 + 2 sparse negacyclic).
  Sub-exp 4: Full h*(xi) regional anatomy on M_H5+M_H5, r2_min+r2_min, and th_219 Edm (r=6).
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
F0_7 = TH_7 ** 2 / 7.0
U1_7 = (1.0 + 2.0 * BETA0_7 * math.cos(2.0 * math.pi / 7.0)) / VBAR_7
U2_7 = (1.0 + 2.0 * BETA0_7 * math.cos(4.0 * math.pi / 7.0)) / VBAR_7
W7 = np.array([1.0, U1_7, U2_7, 0.0, 0.0, U2_7, U1_7], dtype=np.float64)

M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
R2_MIN = np.array([[1, 3], [2, 2]], dtype=np.int64)
R3_MIN = np.array([[1, 0, 6], [3, 1, 5], [3, 2, 1]], dtype=np.int64)
TH_219_EDM = np.array([
    [4, 5, 4, 1, 1, 0],
    [4, 6, 0, 0, 1, 0],
    [6, 3, 5, 6, 2, 0],
    [3, 5, 6, 2, 1, 0],
    [6, 6, 4, 2, 0, 6],
    [6, 5, 5, 0, 6, 4],
], dtype=np.int64)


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


def make_negacyclic(row: list[int]) -> np.ndarray:
    r = len(row)
    return np.array([[row[j - s] if j >= s else (-row[j - s + r]) % 7 for j in range(r)] for s in range(r)], dtype=np.int64)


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


def count_Z(M: np.ndarray) -> int:
    r = M.shape[0]
    N = 7 ** r
    sh = (7,) * r
    P = np.hstack([np.eye(r, dtype=np.int64), M % 7])
    idx = np.arange(N, dtype=np.int64)
    coords = np.empty((N, r), dtype=np.int64)
    rem = idx
    for j in range(r - 1, -1, -1):
        coords[:, j] = rem % 7
        rem //= 7
    V = (coords @ P) % 7
    W = np.prod(W7[V], axis=1)
    f0 = np.fft.ifftn(((VBAR_7 ** (2 * r)) * W).reshape(sh)).real.ravel()
    return int(np.sum(f0 < 1e-9))


def proj_simplex(v: np.ndarray) -> np.ndarray:
    u = np.sort(v)[::-1]
    cssv = np.cumsum(u) - 1.0
    ind = np.arange(1, len(v) + 1)
    cond = u - cssv / ind > 0
    rho = ind[cond][-1]
    theta = cssv[cond][-1] / float(rho)
    return np.maximum(v - theta, 0.0)


def solve_full_posl2(name: str, M: np.ndarray, max_iters: int = 260,
                     return_arrays: bool = False, try_clarabel: bool = False) -> dict:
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
    clarabel_val = None
    if try_clarabel and r <= 4 and n_zp <= 400:
        try:
            import cvxpy as cp
            c_idx = np.where(core_mask)[0]
            cc = np.empty((len(c_idx), r), dtype=np.int64)
            rem = c_idx.copy()
            for j in range(r - 1, -1, -1):
                cc[:, j] = rem % 7
                rem //= 7
            # Half pairs of core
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
                clarabel_val = float(prob.value)
                mu_best = np.maximum(mu_v.value, 0.0)
                mu_best /= float(np.sum(mu_best))
                solver_used = "CLARABEL"
        except Exception as e:
            print(f"    [WARN clarabel fallback {name}: {e}]", flush=True)
            clarabel_val = None

    if clarabel_val is None:
        mu = np.full(n_zp, 1.0 / n_zp, dtype=np.float64)
        z = mu.copy()
        t = 1.0
        L = 0.5 * (sum_core ** 2)
        f_best = 1e30
        mu_best = mu.copy()
        for it in range(max_iters):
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
    print(f"  [{name:26s}] r={r} {solver_used:9s} n_Z={n_Z:5d} E+*={E_pos2:.5f} log/r={out['log_Epos2_over_r']:.4f} rt_Dir={rt_Dir_cert:.5f} ({out['elapsed_s']}s)", flush=True)
    if return_arrays:
        return out, p_full, core_mask, h_raw, Y_star
    return out


def analyze_direct_sum_hstar(name: str, M1: np.ndarray, M2: np.ndarray) -> dict:
    _, p1, _, h1, _ = solve_full_posl2(f"{name}_b1", M1, return_arrays=True, try_clarabel=True)
    _, p2, _, h2, _ = solve_full_posl2(f"{name}_b2", M2, return_arrays=True, try_clarabel=True)
    M_ds = block_diag([M1, M2])
    r1, r2 = M1.shape[0], M2.shape[0]
    N1, N2 = 7 ** r1, 7 ** r2
    res, p, core_mask, h, Y = solve_full_posl2(name, M_ds, return_arrays=True, try_clarabel=True)
    p2d = p.reshape(N1, N2)
    h2d = h.reshape(N1, N2)
    cm2 = core_mask.reshape(N1, N2)
    # Regions: R1=(xi1!=0, xi2==0), R2=(xi1==0, xi2!=0), R3=(xi1!=0, xi2!=0)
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
    # Correlation on R3 with h1(xi1)*h2(xi2) and h1(xi1)+h2(xi2)
    i1, i2 = np.where(cm2 & (np.arange(N1)[:, None] > 0) & (np.arange(N2)[None, :] > 0))
    pm = p2d[i1, i2]
    hm = h2d[i1, i2]
    prod_h = h1[i1] * h2[i2]
    sum_h = h1[i1] + h2[i2]

    def wcorr(x: np.ndarray, y: np.ndarray, w: np.ndarray) -> float:
        wn = w / np.sum(w)
        mx = float(np.sum(wn * x))
        my = float(np.sum(wn * y))
        vx = float(np.sum(wn * (x - mx) ** 2))
        vy = float(np.sum(wn * (y - my) ** 2))
        return float(np.sum(wn * (x - mx) * (y - my)) / math.sqrt(vx * vy)) if vx > 1e-18 and vy > 1e-18 else 0.0

    return {
        "name": name,
        "E_pos2_ds": res["E_pos2"],
        "regions": regions,
        "R3_wcorr_h1_times_h2": wcorr(hm, prod_h, pm),
        "R3_wcorr_h1_plus_h2": wcorr(hm, sum_h, pm),
    }


def analyze_th219_hstar() -> dict:
    res, p, core_mask, h, Y = solve_full_posl2("th_219_Edm_anat", TH_219_EDM, max_iters=300, return_arrays=True)
    r = 6
    N = 7 ** r
    P = np.hstack([np.eye(r, dtype=np.int64), TH_219_EDM % 7])
    c_idx = np.where(core_mask)[0]
    coords = np.empty((len(c_idx), r), dtype=np.int64)
    rem = c_idx.copy()
    for j in range(r - 1, -1, -1):
        coords[:, j] = rem % 7
        rem //= 7
    V = (coords @ P) % 7
    lee = np.minimum(V, 7 - V)
    w1 = np.sum(lee == 1, axis=1)
    w2 = np.sum(lee == 2, axis=1)
    pc = p[c_idx]
    hc = h[c_idx]
    # Type-mean projection of h* onto (w1, w2)
    types: dict[tuple[int, int], list[int]] = {}
    for k, (a, b) in enumerate(zip(w1.tolist(), w2.tolist())):
        types.setdefault((a, b), []).append(k)
    h_mean_proj = np.zeros_like(hc)
    type_stats = []
    for (a, b), idxs in sorted(types.items()):
        pi = pc[idxs]
        hi = hc[idxs]
        pm = float(np.sum(pi))
        hm = float(np.sum(pi * hi) / pm) if pm > 0 else 0.0
        h_mean_proj[idxs] = hm
        type_stats.append({
            "w1": a, "w2": b, "count": len(idxs), "p_mass": pm, "h_mean": hm,
            "h_var_within": float(np.sum(pi * (hi - hm) ** 2) / pm) if pm > 0 else 0.0,
            "pr_zero": float(np.sum(pi[hi <= 1e-12]) / pm) if pm > 0 else 0.0,
        })
    Eh = float(np.sum(pc * hc))
    Eh2 = float(np.sum(pc * hc * hc))
    Eh_proj2 = float(np.sum(pc * h_mean_proj * h_mean_proj))
    var_tot = Eh2 - Eh * Eh
    var_between = Eh_proj2 - Eh * Eh
    var_within = float(np.sum(pc * (hc - h_mean_proj) ** 2))
    # Linear parity correlation with sum_j (P^T xi)_j mod 7 indicators (and lee sum)
    lee_sum = np.sum(lee, axis=1).astype(np.float64)
    def wcorr(x: np.ndarray, y: np.ndarray, w: np.ndarray) -> float:
        mx = float(np.sum(w * x)); my = float(np.sum(w * y))
        vx = float(np.sum(w * (x - mx) ** 2)); vy = float(np.sum(w * (y - my) ** 2))
        return float(np.sum(w * (x - mx) * (y - my)) / math.sqrt(vx * vy)) if vx > 1e-18 and vy > 1e-18 else 0.0

    # Check correlation with mod-7 coordinate parity features cos(2pi sum(V)/7) & sum(V)%2
    v_sum = np.sum(V, axis=1)
    return {
        "E_pos2": res["E_pos2"], "n_Z": res["n_Z"], "n_core": res["n_core"],
        "n_types": len(types),
        "E_h": Eh, "E_h2": Eh2, "E_h_proj2_over_Eh2": Eh_proj2 / Eh2,
        "var_tot": var_tot, "var_between": var_between, "var_within": var_within,
        "R2_core_type_variance": var_between / var_tot if var_tot > 0 else 0.0,
        "pr_h_zero": float(np.sum(pc[hc <= 1e-12])),
        "wcorr_h_w1": wcorr(hc, w1.astype(float), pc),
        "wcorr_h_w2": wcorr(hc, w2.astype(float), pc),
        "wcorr_h_lee_sum": wcorr(hc, lee_sum, pc),
        "wcorr_h_cos_vsum": wcorr(hc, np.cos(2.0 * math.pi * v_sum / 7.0), pc),
        "wcorr_h_vsum_mod2": wcorr(hc, (v_sum % 2).astype(float), pc),
        "top_10_types_by_mass": sorted(type_stats, key=lambda x: -x["p_mass"])[:10],
    }


def main() -> None:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("move23c_routeb_structure_wick_out.json")
    t0 = time.perf_counter()

    # Sub-exp 1: Direct sums
    print("=== Sub-exp 1: Direct-Sum / Block-Diagonal Scaling ===", flush=True)
    ds_cases = [
        ("M_H5_x1", M_H5, 250, True),
        ("M_H5_x2", block_diag([M_H5, M_H5]), 250, True),
        ("M_H5_x3", block_diag([M_H5, M_H5, M_H5]), 250, False),
        ("M_H5_x4", block_diag([M_H5, M_H5, M_H5, M_H5]), 140, False),
        ("r2min_x1", R2_MIN, 250, True),
        ("r2min_x2", block_diag([R2_MIN, R2_MIN]), 250, True),
        ("r2min_x3", block_diag([R2_MIN, R2_MIN, R2_MIN]), 250, False),
        ("r2min_x4", block_diag([R2_MIN, R2_MIN, R2_MIN, R2_MIN]), 140, False),
        ("M_H5_plus_r2min", block_diag([M_H5, R2_MIN]), 250, True),
        ("r3min_x1", R3_MIN, 250, True),
        ("r3min_x2", block_diag([R3_MIN, R3_MIN]), 260, False),
    ]
    ds_res = {}
    for nm, M, iters, tc in ds_cases:
        ds_res[nm] = solve_full_posl2(nm, M, max_iters=iters, try_clarabel=tc)

    # Compute multiplicativity ratios
    mult_ratios = {
        "M_H5_x2 / x1^2": ds_res["M_H5_x2"]["E_pos2"] / (ds_res["M_H5_x1"]["E_pos2"] ** 2),
        "M_H5_x3 / x1^3": ds_res["M_H5_x3"]["E_pos2"] / (ds_res["M_H5_x1"]["E_pos2"] ** 3),
        "M_H5_x4 / x1^4": ds_res["M_H5_x4"]["E_pos2"] / (ds_res["M_H5_x1"]["E_pos2"] ** 4),
        "r2min_x2 / x1^2": ds_res["r2min_x2"]["E_pos2"] / (ds_res["r2min_x1"]["E_pos2"] ** 2),
        "r2min_x3 / x1^3": ds_res["r2min_x3"]["E_pos2"] / (ds_res["r2min_x1"]["E_pos2"] ** 3),
        "r2min_x4 / x1^4": ds_res["r2min_x4"]["E_pos2"] / (ds_res["r2min_x1"]["E_pos2"] ** 4),
        "mixed / (H5*r2)": ds_res["M_H5_plus_r2min"]["E_pos2"] / (ds_res["M_H5_x1"]["E_pos2"] * ds_res["r2min_x1"]["E_pos2"]),
        "r3min_x2 / x1^2": ds_res["r3min_x2"]["E_pos2"] / (ds_res["r3min_x1"]["E_pos2"] ** 2),
    }
    print("  Multiplicativity ratios:", {k: round(v, 5) for k, v in mult_ratios.items()}, flush=True)

    # Sub-exp 2: Block-triangular adversary [[A, B], [0, A]]
    print("\n=== Sub-exp 2: Block-Triangular Adversary ===", flush=True)
    rng = np.random.default_rng(2302)
    T4 = ternary_nz_canon(4)
    T6 = ternary_nz_canon(6)
    bt_res = []
    found4 = 0
    for att in range(20000):
        B = rng.integers(0, 7, size=(2, 2), dtype=np.int64)
        if not np.any(B):
            continue
        M = block_tri(R2_MIN, B, R2_MIN)
        if is_edge_free(M, T4):
            bt_res.append(solve_full_posl2(f"BT4_r2min_{found4}", M, max_iters=250, try_clarabel=True))
            found4 += 1
            if found4 >= 6:
                break
    found6 = 0
    for att in range(50000):
        B = rng.integers(0, 7, size=(3, 3), dtype=np.int64)
        if not np.any(B):
            continue
        M = block_tri(R3_MIN, B, R3_MIN)
        if is_edge_free(M, T6):
            bt_res.append(solve_full_posl2(f"BT6_r3min_{found6}", M, max_iters=260, try_clarabel=False))
            found6 += 1
            if found6 >= 4:
                break

    # Sub-exp 3: High-|Z| / min-E_+* hunt at r=4 (3000) and r=5 (1500)
    print("\n=== Sub-exp 3: Adversarial High-|Z| Hunt (r=4, r=5) ===", flush=True)
    rng3 = np.random.default_rng(2303)
    cands4 = []
    for att in range(200000):
        if len(cands4) >= 3000:
            break
        if att % 5 == 0:
            # Sparse-seeded
            M = np.zeros((4, 4), dtype=np.int64)
            k_nz = int(rng3.integers(5, 13))
            pos = rng3.choice(16, size=k_nz, replace=False)
            M.ravel()[pos] = rng3.integers(1, 7, size=k_nz)
        else:
            M = rng3.integers(0, 7, size=(4, 4), dtype=np.int64)
        if is_edge_free(M, T4):
            cands4.append((count_Z(M), M))
    nz_pos4 = [(nz, M) for nz, M in cands4 if nz > 0]
    nz_pos4.sort(key=lambda x: -x[0])
    print(f"  r=4 sampled={len(cands4)} with_Z>0={len(nz_pos4)} max_nZ={nz_pos4[0][0]} min_nZ={nz_pos4[-1][0]}", flush=True)
    hunt4 = [solve_full_posl2(f"H4_maxZ_{i}", nz_pos4[i][1], max_iters=260, try_clarabel=True) for i in range(min(10, len(nz_pos4)))]
    hunt4.append(solve_full_posl2("H4_minZ_pos", nz_pos4[-1][1], max_iters=260, try_clarabel=True))

    T5 = ternary_nz_canon(5)
    cands5 = []
    neg5 = []
    for att in range(100000):
        if len(cands5) >= 1500:
            break
        if att % 4 == 0:
            row = [0] * 5
            row[0] = 3
            k_nz = int(rng3.integers(2, 5))
            pos = rng3.choice(range(1, 5), size=k_nz, replace=False)
            for p in pos:
                row[int(p)] = int(rng3.integers(1, 7))
            M = make_negacyclic(row)
            if is_edge_free(M, T5):
                nz = count_Z(M)
                cands5.append((nz, M))
                if len(neg5) < 4 and nz > 0:
                    neg5.append((nz, M))
        else:
            M = rng3.integers(0, 7, size=(5, 5), dtype=np.int64)
            if is_edge_free(M, T5):
                cands5.append((count_Z(M), M))
    nz_pos5 = [(nz, M) for nz, M in cands5 if nz > 0]
    nz_pos5.sort(key=lambda x: -x[0])
    print(f"  r=5 sampled={len(cands5)} with_Z>0={len(nz_pos5)} max_nZ={nz_pos5[0][0]} min_nZ={nz_pos5[-1][0]}", flush=True)
    hunt5 = [solve_full_posl2(f"H5_maxZ_{i}", nz_pos5[i][1], max_iters=260, try_clarabel=False) for i in range(min(8, len(nz_pos5)))]
    for i, (_, M) in enumerate(neg5[:2]):
        hunt5.append(solve_full_posl2(f"H5_neg_{i}", M, max_iters=260, try_clarabel=False))

    # Sub-exp 4: Full h*(xi) anatomy
    print("\n=== Sub-exp 4: Full h*(xi) Regional Anatomy ===", flush=True)
    anat_h5 = analyze_direct_sum_hstar("M_H5_x2_anat", M_H5, M_H5)
    anat_r2 = analyze_direct_sum_hstar("r2min_x2_anat", R2_MIN, R2_MIN)
    anat_th219 = analyze_th219_hstar()
    print(f"  th_219 Edm: R2_core_type={anat_th219['R2_core_type_variance']:.4f} E_h_proj2/Eh2={anat_th219['E_h_proj2_over_Eh2']:.4f} pr_h0={anat_th219['pr_h_zero']:.4f}", flush=True)

    out = {
        "total_elapsed_s": round(time.perf_counter() - t0, 2),
        "subexp1_direct_sums": list(ds_res.values()),
        "subexp1_mult_ratios": mult_ratios,
        "subexp2_block_triangular": bt_res,
        "subexp3_hunt_r4_stats": {"sampled": len(cands4), "n_Z_pos": len(nz_pos4), "max_nZ": nz_pos4[0][0], "min_nZ_pos": nz_pos4[-1][0]},
        "subexp3_hunt_r4": hunt4,
        "subexp3_hunt_r5_stats": {"sampled": len(cands5), "n_Z_pos": len(nz_pos5), "max_nZ": nz_pos5[0][0], "min_nZ_pos": nz_pos5[-1][0]},
        "subexp3_hunt_r5": hunt5,
        "subexp4_anatomy": {
            "M_H5_x2": anat_h5,
            "r2min_x2": anat_r2,
            "th_219_Edm": anat_th219,
        },
    }
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} ({out_path.stat().st_size / 1024:.1f} KB) in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
