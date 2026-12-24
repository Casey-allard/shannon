#!/usr/bin/env python3
"""Move 21B (Route B, Theta_lin scope ONLY): Full E_+*(S) scaling across diverse r=7, r=8,
and r=9 (Y9_neg, N = 40,353,607) edge-free cuts on wick CPU (CUDA_VISIBLE_DEVICES="").

Computes TRUE full E_+*(S) = min_{mu in P_sym(Z)} E_p[(Y_mu)_+^2] via FISTA + unconditional
dual certificate h* = (Y_mu*)_+ / sqrt(E_+*), recording log(E+*)/r, n_Z, n_Z/F_0^r, rt_CS_cert,
and rt_Dir_cert (NOT core_type_L2, retired after Convocation 6 A1!).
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


def make_negacyclic(row: list[int]) -> np.ndarray:
    r = len(row)
    return np.array([[row[j - s] if j >= s else (-row[j - s + r]) % 7 for j in range(r)] for s in range(r)], dtype=np.int64)


def make_circulant(row: list[int]) -> np.ndarray:
    r = len(row)
    return np.array([[row[(j - s) % r] for j in range(r)] for s in range(r)], dtype=np.int64)


def is_edge_free(M: np.ndarray, T_nz: np.ndarray) -> bool:
    Mb = (T_nz @ M.T) % 7
    return bool(np.all(np.max(np.minimum(Mb, 7 - Mb), axis=1) >= 2))


def ternary_nz_canon(r: int) -> np.ndarray:
    # Half the nonzero ternary vectors (first nonzero +1): exact by sign symmetry!
    vecs = []
    for v in product((-1, 0, 1), repeat=r):
        if not any(v):
            continue
        first = next(x for x in v if x != 0)
        if first == 1:
            vecs.append(v)
    return np.array(vecs, dtype=np.int16)


def proj_simplex(v: np.ndarray) -> np.ndarray:
    u = np.sort(v)[::-1]
    cssv = np.cumsum(u) - 1.0
    ind = np.arange(1, len(v) + 1)
    cond = u - cssv / ind > 0
    rho = ind[cond][-1]
    theta = cssv[cond][-1] / float(rho)
    return np.maximum(v - theta, 0.0)


def solve_full_posl2(name: str, M: np.ndarray, max_iters: int = 250) -> dict:
    t0 = time.perf_counter()
    r = M.shape[0]
    N = 7 ** r
    sh = (7,) * r
    F0r = F0_7 ** r
    P = np.hstack([np.eye(r, dtype=np.int64), M % 7])
    pows = np.array([7 ** (r - 1 - j) for j in range(r)], dtype=np.int64)

    # Chunked W(xi) computation
    W = np.empty(N, dtype=np.float64)
    chunk = 1_000_000 if r <= 8 else 2_000_000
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
        del W
        return {"name": name, "r": r, "M": M.tolist(), "n_Z": 0, "skipped": True}

    # Build symmetric pair indices for Z (Z_nz)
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
    del W, core_mask

    # Operators via FFT:
    # hat_mu(xi) = sum_{z in Z} mu_full(z) cos(2pi <z, xi>/7) = Re(fftn(mu_full)[xi])
    # hat_q(z) = sum_{xi in Core} p_full(xi) g(xi) cos(2pi <z, xi>/7) = N * Re(ifftn(p_full * g)[z])
    def obj_and_grad(mu_pair: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
        mu_arr = np.zeros(N, dtype=np.float64)
        mu_arr[zp_idx] = 0.5 * mu_pair
        mu_arr[zn_idx] = 0.5 * mu_pair
        Y = -sum_core * np.fft.fftn(mu_arr.reshape(sh)).real.ravel()
        Yp = np.maximum(Y, 0.0)
        pYp2 = p_full * (Yp * Yp)
        f_val = float(np.sum(pYp2))
        pYp = p_full * Yp
        inv = np.fft.ifftn(pYp.reshape(sh)).real.ravel()
        # Factor 2 for symmetric half-pairs: grad_{mu_pair[k]} = -2 * sum_core * N * inv[zp_idx[k]]
        grad = (-2.0 * sum_core * float(N)) * inv[zp_idx]
        return f_val, grad, Y

    # FISTA with adaptive restart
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
            f_best = fn; mu_best = mu_n.copy()
        if float(np.dot(gz, mu_n - mu)) > 0.0:
            t_n = 1.0; z = mu_n.copy()
        else:
            t_n = 0.5 * (1.0 + math.sqrt(1.0 + 4.0 * t * t))
            z = mu_n + ((t - 1.0) / t_n) * (mu_n - mu)
        mu = mu_n; t = t_n; L = max(1e-6, L * 0.9)
        if it >= 30 and it % 20 == 0:
            print(f"    [{name}] it={it} E_+*={f_best:.6f} ({time.perf_counter()-t0:.1f}s)", flush=True)

    E_pos2, _, Y_star = obj_and_grad(mu_best)
    Yp = np.maximum(Y_star, 0.0)
    Yn = np.maximum(-Y_star, 0.0)
    E_Y2 = float(np.sum(p_full * (Y_star * Y_star)))
    E_neg = float(np.sum(p_full * Yn))
    pr_pos = float(np.sum(p_full[Y_star > 0.0]))
    cs_floor = ((1.0 + E_neg) ** 2) / pr_pos if pr_pos > 0 else None

    # Unconditional dual certificate: h* = Yp / sqrt(E_pos2)
    h_raw = Yp / math.sqrt(E_pos2)
    hq = (float(N) * np.fft.ifftn((p_full * h_raw).reshape(sh)).real.ravel())[zp_idx]
    t_min = float(np.min(-hq))
    if t_min > 1e-12:
        thp_CS_cert = 1.0 + 1.0 / t_min
        rt_CS_cert = (thp_CS_cert / F0r) ** (1.0 / r)
        # Direct certificate: min_{tau} E_p[phi(1 - tau * h_raw)]? Simply E_p[max(0, 1 - h_raw/t_min)^2]
        # Wait: Thm 16-2 Dir cert uses 1 + (F0^r-1) * inf_{tau} (1 - tau*t_min)_+^2? No, simply:
        # for q* = p * h_raw / E_p[h_raw], vartheta' <= 1 + 1 / min_z(-hat{q*})!
        eh = float(np.sum(p_full * h_raw))
        thp_Dir_cert = 1.0 + eh / t_min
        rt_Dir_cert = (thp_Dir_cert / F0r) ** (1.0 / r)
    else:
        rt_CS_cert = None
        rt_Dir_cert = None

    rt_CS_primal = ((1.0 + sum_core / math.sqrt(E_pos2)) / F0r) ** (1.0 / r)
    out = {
        "name": name, "r": r, "N": N, "F0_r": F0r, "M": M.tolist(),
        "n_Z": n_Z, "n_zp": int(n_zp), "n_Z_over_F0r": n_Z / F0r,
        "E_pos2": E_pos2, "log_Epos2_over_r": math.log(E_pos2) / r,
        "E_Y2": E_Y2, "pos_share": E_pos2 / E_Y2, "E_neg": E_neg, "pr_pos": pr_pos,
        "cs_floor": cs_floor,
        "rt_CS_primal": rt_CS_primal,
        "rt_CS_cert": rt_CS_cert,
        "rt_Dir_cert": rt_Dir_cert,
        "t_min_dual": t_min,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    print(f"  DONE [{name}] n_Z={n_Z} n_Z/F0r={n_Z/F0r:.2f} E+*={E_pos2:.5f} log/r={math.log(E_pos2)/r:.4f} rt_CS={rt_CS_cert} rt_Dir={rt_Dir_cert} ({out['elapsed_s']}s)", flush=True)
    del p_full, Y_star, Yp, Yn, h_raw
    return out


def find_sparse_ef(r: int, kind: str, seed: int, count: int) -> list[tuple[str, np.ndarray]]:
    T = ternary_nz_canon(r)
    rng = np.random.default_rng(seed)
    found = []
    if kind == "negacyclic":
        # Search sparse first rows with 1 entry = 3, 2-3 entries = 6/1
        for k_nz in range(3, r):
            for _ in range(5000):
                row = [0] * r
                row[0] = 3
                pos = rng.choice(range(1, r), size=k_nz, replace=False)
                for p in pos:
                    row[int(p)] = int(rng.choice([1, 2, 3, 4, 5, 6]))
                M = make_negacyclic(row)
                if is_edge_free(M, T):
                    found.append((f"Y{r}_neg_{row}", M))
                    if len(found) >= count:
                        return found
    else:
        # Random dense edge-free matrix (non-negacyclic, non-circulant!)
        for attempt in range(50000):
            M = rng.integers(0, 7, size=(r, r), dtype=np.int64)
            if is_edge_free(M, T):
                found.append((f"R{r}_rand_{attempt}", M))
                if len(found) >= count:
                    return found
    return found


def main() -> None:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("move21b_routeb_r7to9_wick_out.json")
    t0 = time.perf_counter()

    instances: list[tuple[str, np.ndarray, int]] = []
    # r = 7: 1 negacyclic + 2 random dense non-negacyclic
    for nm, M in find_sparse_ef(7, "negacyclic", 2107, 1):
        instances.append((nm, M, 200))
    for nm, M in find_sparse_ef(7, "random", 2117, 2):
        instances.append((nm, M, 200))

    # r = 8: Move 16 Y8_neg + 1 second negacyclic + 1 random dense (non-negacyclic)
    y8_ref = [3, 6, 6, 0, 6, 0, 0, 0]
    T8 = ternary_nz_canon(8)
    if is_edge_free(make_negacyclic(y8_ref), T8):
        instances.append(("Y8_neg_ref", make_negacyclic(y8_ref), 140))
    else:
        for nm, M in find_sparse_ef(8, "negacyclic", 2108, 1):
            instances.append((nm, M, 140))
    for nm, M in find_sparse_ef(8, "random", 2118, 2):
        instances.append((nm, M, 140))

    # r = 9: 1 sparse negacyclic Y9_neg (N=40.35M)
    for nm, M in find_sparse_ef(9, "negacyclic", 2109, 1):
        instances.append((nm, M, 80))

    print(f"Found {len(instances)} edge-free instances ({time.perf_counter()-t0:.2f}s)", flush=True)
    results = []
    for nm, M, iters in instances:
        res = solve_full_posl2(nm, M, max_iters=iters)
        results.append(res)

    out = {"total_elapsed_s": round(time.perf_counter() - t0, 2), "instances": results}
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Saved {out_path} ({out_path.stat().st_size / 1024:.1f} KB) in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
