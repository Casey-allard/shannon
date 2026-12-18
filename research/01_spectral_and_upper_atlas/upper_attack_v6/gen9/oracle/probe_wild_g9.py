#!/usr/bin/env python3
"""
Gen 9 Phase B — Probes W9-P1, W9-P2, W9-P3 for `@theorist-wild` (#118):
  - W9-P1: Sparse Lanczos + FFT-matvec scaling of Cor W17.1b non-Cayley partial-deletion
           robustness (Weyl_UB & Opt_mu_UB) to r = 4 (N = 2,401, beta = 1/2, 1/3) and
           r = 5 (N = 16,807, beta = 2/5) across eta in {0.00, 0.05, 0.10, 0.20, 0.30}.
  - W9-P2: (a) Sweep (alpha_max, eps_0) via independent 4D interval B&B (target_H = 1.7477)
               to maximize certified product eps_0 * A(alpha_max).
           (b) Exact Krawtchouk LP (= Thm W17.1 non-Cayley primal) for deleting the exact
               l_1-padded triangle Q_delta(0.2925) at delta in {0.03, 0.05, 0.08} up to r = 24!
  - W9-P3: (a) Cor W17.1c l_2-capped Krawtchouk primal LP (|x_n| <= C / sqrt(v(n)) on D_S)
               pushed to r = 4, 6, 8, 9, 10, 12 on 2D M_1-boxes (pad = 0.08, 0.10) across
               C in {0.5, 1.0, 2.0} — testing whether UB_cap decays exponentially while sd = O(r)!
           (b) Sparse partial-box deletion stress test (rho in {0.05, 0.10, 0.25, 0.50} inside
               pad=0.12 box) at r = 3 (343v) & r = 4 (2401v) evaluating balanced W_bal Lanczos UB!
"""
from __future__ import annotations

import gc
import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.fft import fftn as sp_fftn, ifftn as sp_ifftn
from scipy.optimize import linprog

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen8/oracle")
import probe_wild_g8 as pw8
import probe_gen8_phase_d as pd8

PI = math.pi
TH = 2.0 * PI / 7.0
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
TH7C = 7.0 / TH7
M0_E, M2_E, M3_E = float(pw8.M1_ENTRIES[0]), 2.0 * float(pw8.M1_ENTRIES[2]), 2.0 * float(pw8.M1_ENTRIES[3])


# =============================================================================
# Fast Exact 3-Class {0, +-1, +-2, +-3}^r Krawtchouk Matrix Builder (up to r=12!)
# =============================================================================

_K3_CACHE: Dict[int, Tuple[List[Tuple[int, int, int, int]], np.ndarray, np.ndarray]] = {}


def build_full_3class_krawtchouk(r: int) -> Tuple[List[Tuple[int, int, int, int]], np.ndarray, np.ndarray]:
    """
    Exact (S_r wr {+-1}) 3-class Krawtchouk matrix K_mat[freq, shift] for all binom(r+3, 3) orbits.
    Uses vectorized 3D polynomial Pascal tree: takes < 0.35s even at r = 12 (455x455) with 1e-15 precision!
    """
    if r in _K3_CACHE:
        return _K3_CACHE[r]
    orbs = []
    for k0 in range(r, -1, -1):
        for k1 in range(r - k0 + 1):
            for k2 in range(r - k0 - k1 + 1):
                orbs.append((k0, k1, k2, r - k0 - k1 - k2))
    fact = [math.factorial(i) for i in range(r + 1)]
    orb_sz = np.array([
        float(fact[r] // (fact[k0] * fact[k1] * fact[k2] * fact[k3])) * float(1 << (k1 + k2 + k3))
        for (k0, k1, k2, k3) in orbs
    ], dtype=np.float64)
    c_tab = np.array([
        [1.0, 2.0 * math.cos(w * TH), 2.0 * math.cos(2 * w * TH), 2.0 * math.cos(3 * w * TH)]
        for w in range(4)
    ], dtype=np.float64)

    def _mul1(poly: np.ndarray, w: int, d: int) -> np.ndarray:
        c0, c1, c2, c3 = c_tab[w]
        out = np.zeros_like(poly)
        sl = slice(0, d + 1)
        sub = poly[sl, sl, sl]
        out[sl, sl, sl] = c0 * sub
        out[1:d + 2, sl, sl] += c1 * sub
        out[sl, 1:d + 2, sl] += c2 * sub
        out[sl, sl, 1:d + 2] += c3 * sub
        return out

    def _mulb(polys: np.ndarray, w: int, d: int) -> np.ndarray:
        c0, c1, c2, c3 = c_tab[w]
        out = np.zeros_like(polys)
        sl = slice(0, d + 1)
        sub = polys[:, sl, sl, sl]
        out[:, sl, sl, sl] = c0 * sub
        out[:, 1:d + 2, sl, sl] += c1 * sub
        out[:, sl, 1:d + 2, sl] += c2 * sub
        out[:, sl, sl, 1:d + 2] += c3 * sub
        return out

    P0 = [np.zeros((r + 1, r + 1, r + 1), dtype=np.float64) for _ in range(r + 1)]
    P0[0][0, 0, 0] = 1.0
    for m0 in range(1, r + 1):
        P0[m0] = _mul1(P0[m0 - 1], 0, m0 - 1)

    idx_k1 = np.array([o[1] for o in orbs], dtype=np.int64)
    idx_k2 = np.array([o[2] for o in orbs], dtype=np.int64)
    idx_k3 = np.array([o[3] for o in orbs], dtype=np.int64)
    K_mat = np.zeros((len(orbs), len(orbs)), dtype=np.float64)
    ri = 0
    for m0 in range(r, -1, -1):
        p1 = P0[m0]
        for m1 in range(r - m0 + 1):
            if m1 > 0:
                p1 = _mul1(p1, 1, m0 + m1 - 1)
            rem = r - m0 - m1
            cur = p1[None, :, :, :].copy()
            dc = m0 + m1
            for step in range(1, rem + 1):
                nxt = np.empty((step + 1, r + 1, r + 1, r + 1), dtype=np.float64)
                nxt[0] = _mul1(cur[0], 3, dc)
                nxt[1:] = _mulb(cur, 2, dc)
                cur = nxt
                dc += 1
            K_mat[ri:ri + rem + 1, :] = cur[:, idx_k1, idx_k2, idx_k3]
            ri += rem + 1
    assert ri == len(orbs)
    assert float(np.max(np.abs(K_mat[0] - orb_sz) / orb_sz)) < 1e-13
    _K3_CACHE[r] = (orbs, orb_sz, K_mat)
    return _K3_CACHE[r]


def solve_3class_primal(
    r: int,
    del_mask_orb: np.ndarray,
    l2_cap_C: float | None = None,
) -> Dict[str, Any]:
    """
    Solve Thm W17.1 (l2_cap_C=None) or Cor W17.1c (|x_n| <= C / sqrt(v(n)) on D_S) exact 3-class primal LP!
    Variables z_n = v(n) * x_n for n in {n1 >= 1} union D_S!
    """
    orbs, orb_sz, K_mat = build_full_3class_krawtchouk(r)
    n_orbs = len(orbs)
    is_n1_ge1 = np.array([o[1] >= 1 for o in orbs], dtype=bool)
    free_mask = is_n1_ge1 | del_mask_orb
    free_mask[0] = False
    free_idx = np.where(free_mask)[0]

    K_sub = K_mat[:, free_idx] / orb_sz[None, free_idx]
    bnds = []
    for oi in free_idx:
        if (l2_cap_C is not None) and del_mask_orb[oi]:
            lim = l2_cap_C * math.sqrt(float(orb_sz[oi]))
            bnds.append((-lim, lim))
        else:
            bnds.append((None, None))
    res = linprog(-np.ones(len(free_idx)), A_ub=-K_sub[1:], b_ub=np.ones(n_orbs - 1), bounds=bnds, method="highs")
    assert res.success, f"3-class primal LP failed r={r}: {res.message}"
    lam0 = 1.0 - float(res.fun)
    ub = (TH7C ** r) / lam0

    x_orb = np.zeros(n_orbs, dtype=np.float64)
    x_orb[0] = 1.0
    for pos, oi in enumerate(free_idx):
        x_orb[oi] = float(res.x[pos]) / orb_sz[oi]

    del_idx = np.where(del_mask_orb)[0]
    var_D = float(np.sum(orb_sz[del_idx] * (x_orb[del_idx] ** 2))) if len(del_idx) else 0.0
    max_xD = float(np.max(np.abs(x_orb[del_idx]))) if len(del_idx) else 0.0
    return {
        "r": r, "lam0": lam0, "UB": ub, "x_orb": x_orb,
        "orbs": orbs, "orb_sz": orb_sz, "sd_D": math.sqrt(var_D), "max_xD": max_xD,
    }


def build_fft_eigs_from_orbs(r: int, orbs: List[Tuple[int, int, int, int]], x_orb: np.ndarray) -> np.ndarray:
    """Build exact r-D FFT eigenvalues of the Gamma_r-invariant circulant defined by x_orb."""
    omap = {o: float(v) for o, v in zip(orbs, x_orb)}
    arr = np.zeros((7,) * r, dtype=np.float64)
    for x in itertools.product(range(7), repeat=r):
        cls = [min(c, 7 - c) for c in x]
        arr[x] = omap[(cls.count(0), cls.count(1), cls.count(2), cls.count(3))]
    return np.real(sp_fftn(arr))


def sample_sparse_X_ret(
    r: int,
    del_shifts_half: List[Tuple[Tuple[int, ...], float]],
    eta: float,
    rng: np.random.Generator,
) -> sp.csr_matrix:
    """
    Build symmetric sparse CSR matrix X_ret of size 7^r x 7^r by independently retaining each
    undirected edge {u, u + s} (for s in half-space of D_S with weight w_s = x_orb[type(s)])
    with probability eta! Vectorized per shift -> < 0.05s at r=4, < 0.3s at r=5!
    """
    N = 7 ** r
    if eta <= 0.0 or not del_shifts_half:
        return sp.csr_matrix((N, N), dtype=np.float64)
    pows = np.array([7 ** (r - 1 - i) for i in range(r)], dtype=np.int64)
    all_pts = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int16)
    rows_l, cols_l, vals_l = [], [], []
    for (s_tup, w_val) in del_shifts_half:
        if abs(w_val) < 1e-14:
            continue
        # Sample random mask of vertices u retaining undirected edge {u, u + s}!
        # Since s in half-space (s != -s because 7 is odd!), {u, u+s} are ALL DISTINCT undirected edges!
        keep_u = np.where(rng.random(N) < eta)[0]
        if len(keep_u) == 0:
            continue
        s_arr = np.array(s_tup, dtype=np.int16)
        v_idx = ((all_pts[keep_u] + s_arr[None, :]) % 7).astype(np.int64) @ pows
        w_vec = np.full(len(keep_u), w_val, dtype=np.float64)
        rows_l.append(keep_u.astype(np.int32)); cols_l.append(v_idx.astype(np.int32)); vals_l.append(w_vec)
        rows_l.append(v_idx.astype(np.int32)); cols_l.append(keep_u.astype(np.int32)); vals_l.append(w_vec)
    if not rows_l:
        return sp.csr_matrix((N, N), dtype=np.float64)
    return sp.csr_matrix((np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))), shape=(N, N))


def eval_cor_w17_1b_lanczos(
    r: int,
    ev_mix: np.ndarray,
    ev_D: np.ndarray,
    lam0: float,
    X_ret: sp.csr_matrix,
    gamma_grid: List[float],
) -> Dict[str, float]:
    """Compute exact Weyl_UB and (gamma, mu)-optimized Cor W17.1b UB via sparse Lanczos + FFT matvec."""
    N = 7 ** r
    shape_r = (7,) * r
    ub_mix = (TH7C ** r) / lam0

    # 1. Weyl bound: lam_max(X_ret)
    if X_ret.nnz == 0:
        return {"weyl_ub": round(ub_mix, 5), "opt_ub": round(ub_mix, 5), "best_gamma": 0.0, "lam_max_ret": 0.0}
    lam_max_ret = max(0.0, float(spla.eigsh(X_ret, k=1, which="LA", tol=1e-4, ncv=28, maxiter=500, return_eigenvectors=False)[0]))
    weyl_ub = (1.0 + lam_max_ret) * ub_mix

    # 2. Exact J-subtracted dual Opt_mu_UB over (gamma, mu)!
    best_ub = weyl_ub
    best_gamma = 0.0
    v0_init = np.cos(np.arange(N, dtype=np.float64) * 1.61803398875)
    for gamma in gamma_grid:
        ev_w = ev_mix + gamma * ev_D
        for frac in [0.65, 0.80, 0.92, 0.98]:
            mu = frac * lam0
            def mv(v: np.ndarray) -> np.ndarray:
                w_v = np.real(sp_ifftn(sp_fftn(v.reshape(shape_r)) * ev_w)).ravel()
                w_v = w_v - (1.0 + gamma) * (X_ret @ v)
                return w_v - (mu / float(N)) * float(np.sum(v))
            try:
                lmin = float(spla.eigsh(
                    spla.LinearOperator((N, N), matvec=mv, dtype=np.float64),
                    k=1, which="SA", v0=v0_init, ncv=32, maxiter=400, tol=1e-4, return_eigenvectors=False
                )[0])
            except spla.ArpackNoConvergence as exc:
                if len(exc.eigenvalues) > 0:
                    lmin = float(np.min(exc.eigenvalues)) - 1e-3
                else:
                    continue
            alpha = max(0.0, -lmin)
            ub = (1.0 + alpha) * (TH7C ** r) / mu
            if ub < best_ub:
                best_ub = ub
                best_gamma = gamma
    return {"weyl_ub": round(weyl_ub, 5), "opt_ub": round(best_ub, 5), "best_gamma": round(best_gamma, 4), "lam_max_ret": round(lam_max_ret, 5)}


# =============================================================================
# Probe W9-P1: Cor W17.1b Scaling to r = 4, 5
# =============================================================================

def run_w9_p1() -> List[Dict[str, Any]]:
    print("=== Probe W9-P1: Sparse Lanczos Cor W17.1b Partial-Deletion Scaling (r = 4, 5) ===")
    t0 = time.perf_counter()
    rng = np.random.default_rng(202691)
    configs = [
        (4, 1, 2, "beta=1/2"),
        (4, 1, 3, "beta=1/3"),
        (5, 2, 5, "beta=2/5"),
    ]
    out = []
    for (r, p, q, bstr) in configs:
        tc = time.perf_counter()
        orbs, _, _ = build_full_3class_krawtchouk(r)
        k_max = (p * r) // q
        del_mask = np.array([(o[1] == 0 and o[3] > k_max) for o in orbs], dtype=bool)
        sol = solve_3class_primal(r, del_mask, l2_cap_C=None)
        ev_mix = build_fft_eigs_from_orbs(r, orbs, sol["x_orb"])
        x_D_orb = np.where(del_mask, sol["x_orb"], 0.0)
        ev_D = build_fft_eigs_from_orbs(r, orbs, x_D_orb)
        omap_D = {o: float(v) for o, v in zip(orbs, x_D_orb)}

        # Enumerate half-space deleted shifts (first nonzero coord in {1,2,3})
        del_shifts_half = []
        for s in itertools.product((0, 2, 3, 4, 5), repeat=r):
            nz = [c for c in s if c != 0]
            if not nz or nz[0] > 3:
                continue
            cls = [min(c, 7 - c) for c in s]
            n3 = cls.count(3)
            if n3 > k_max:
                w = omap_D[(cls.count(0), 0, cls.count(2), n3)]
                if abs(w) > 1e-14:
                    del_shifts_half.append((s, w))

        eta_rows = []
        parts = []
        for eta in [0.00, 0.05, 0.10, 0.20, 0.30]:
            X_ret = sample_sparse_X_ret(r, del_shifts_half, eta, rng)
            g_grid = [0.0] if eta == 0.0 else [0.0, eta / (1.0 - eta)]
            res_e = eval_cor_w17_1b_lanczos(r, ev_mix, ev_D, sol["lam0"], X_ret, g_grid)
            res_e["eta"] = eta
            eta_rows.append(res_e)
            parts.append(f"eta={eta:.2f}:W={res_e['weyl_ub']:.3f}/Opt={res_e['opt_ub']:.3f}")
        rec = {"r": r, "N": 7 ** r, "beta": bstr, "UB_mix_eta0": round(sol["UB"], 5), "etas": eta_rows, "elapsed_s": round(time.perf_counter() - tc, 2)}
        out.append(rec)
        print(f"  [r={r} N={7**r:5d} {bstr} UB0={sol['UB']:.4f}] " + " | ".join(parts) + f" ({rec['elapsed_s']:.2f}s)")
    return out


# =============================================================================
# Probe W9-P2: Max eps_0 * A(alpha_max) & Padded-Triangle LP up to r = 24
# =============================================================================

def triangle_vertices_and_area(alpha_max: float) -> Tuple[np.ndarray, float]:
    """
    Exact vertices V0, V1, V2 of Q(alpha_max) = {(p2, p3) : mu1 >= -a, mu2 <= a, mu3 <= a}:
      mu_k(p2, p3) = 1 + (cos(4pi k/7)-1)*p2 + (cos(6pi k/7)-1)*p3
    """
    A_lines = np.array([
        [math.cos(2 * k * TH) - 1.0, math.cos(3 * k * TH) - 1.0]
        for k in (1, 2, 3)
    ], dtype=np.float64)
    rhs = np.array([-alpha_max - 1.0, alpha_max - 1.0, alpha_max - 1.0], dtype=np.float64)
    verts = []
    for (i, j) in [(0, 1), (1, 2), (2, 0)]:
        p23 = np.linalg.solve(A_lines[[i, j]], rhs[[i, j]])
        verts.append(np.array([1.0 - p23[0] - p23[1], p23[0], p23[1]], dtype=np.float64))
    V = np.array(verts, dtype=np.float64)  # (3, 3)
    # 2D area in (p2, p3) coordinates!
    d1 = V[1, 1:] - V[0, 1:]
    d2 = V[2, 1:] - V[0, 1:]
    area = 0.5 * abs(float(d1[0] * d2[1] - d1[1] * d2[0]))
    return V, area


def l1_dist_to_triangle(p: np.ndarray, V: np.ndarray, alpha_max: float) -> float:
    """Exact l_1 distance from p=(p0,p2,p3) to closed triangle Q(alpha_max) with vertices V (3x3)."""
    eigs = [p[0] + p[1] * math.cos(2 * k * TH) + p[2] * math.cos(3 * k * TH) for k in (1, 2, 3)]
    if max(abs(e) for e in eigs) <= alpha_max + 1e-12:
        return 0.0
    # Min l_1 distance along the 3 boundary segments V[i] + t*(V[j]-V[i]), t in [0,1]!
    best = 10.0
    for (i, j) in [(0, 1), (1, 2), (2, 0)]:
        a = V[i]; d = V[j] - V[i]
        ts = [0.0, 1.0]
        for c in range(3):
            if abs(d[c]) > 1e-14:
                t_bp = (p[c] - a[c]) / d[c]
                if 0.0 < t_bp < 1.0:
                    ts.append(float(t_bp))
        for t in ts:
            q = a + t * d
            dist = float(np.sum(np.abs(p - q)))
            if dist < best:
                best = dist
    return best


def run_w9_p2() -> Dict[str, Any]:
    print("\n=== Probe W9-P2: Max Certified eps_0*A(alpha_max) & Padded-Triangle LP up to r=24 ===")
    t0 = time.perf_counter()

    # Sanity check triangle areas against Thm W17.2!
    V_2925, A_2925 = triangle_vertices_and_area(0.2925)
    _, A_2950 = triangle_vertices_and_area(0.2950)
    assert abs(A_2925 - 1.380729e-4) < 1e-9 and abs(A_2950 - 2.695981e-4) < 1e-9

    # (a) Sweep alpha_max and binary-search max eps_0 passing 4D B&B at target_H = 1.7477!
    sweep_rows = []
    best_prod = 0.0
    best_row = None
    for amax in [0.2895, 0.2905, 0.2915, 0.2920, 0.2925, 0.2930, 0.2935, 0.2940, 0.2950]:
        _, area = triangle_vertices_and_area(amax)
        # Binary search eps_0 in [0.0, 0.0020] to 1e-5 resolution
        lo, hi = 0.0, 0.0020
        ok_lo, _ = pd8.independent_4d_bnb(amax, 0.0, 1.7477)
        if not ok_lo:
            eps_max = 0.0
        else:
            for _ in range(9):
                mid = 0.5 * (lo + hi)
                ok_m, _ = pd8.independent_4d_bnb(amax, mid, 1.7477)
                if ok_m:
                    lo = mid
                else:
                    hi = mid
            eps_max = lo
        prod = eps_max * area
        rec = {"alpha_max": amax, "area": round(area, 10), "eps0_max": round(eps_max, 6), "eps0_x_area": float(f"{prod:.6e}")}
        sweep_rows.append(rec)
        if prod > best_prod:
            best_prod = prod; best_row = rec
    print(f"  [4D B&B Triangle Sweep (target_H=1.7477)] PEAK eps0*A = {best_prod:.4e} at alpha={best_row['alpha_max']} (eps0={best_row['eps0_max']:.5f}, A={best_row['area']:.3e})!")
    print("    sweep: " + " | ".join(f"a={r['alpha_max']:.4f}:e0={r['eps0_max']:.5f},e0A={r['eps0_x_area']:.2e}" for r in sweep_rows))

    # (b) Exact Krawtchouk LP (= Thm W17.1 non-Cayley primal) for padded triangle Q_delta(0.2925) up to r=24!
    pad_table = {}
    for delta in [0.03, 0.05, 0.08]:
        pts_d = []
        parts = []
        for r in [8, 12, 16, 20, 24]:
            _, so, sz, sm1, K = pw8.build_c7c_krawtchouk(r)
            in_pad = np.array([
                l1_dist_to_triangle(np.array([n0 / r, n2 / r, n3 / r]), V_2925, 0.2925) <= delta + 1e-12
                for (n0, n2, n3) in so
            ], dtype=bool)
            keep = ~in_pad
            if r >= 20:
                idx_k = np.where(keep)[0]
                g_k = np.array([(pw8.G2_STAR ** so[i][1]) * (pw8.G3_STAR ** so[i][2]) for i in idx_k], dtype=np.float64)
                th_r = TH7 ** r
                c_obj = -(sz[idx_k] * g_k) / th_r
                A_ub = -(K[1:, idx_k] * g_k[None, :])
                rs = np.maximum(1.0, np.max(np.abs(A_ub), axis=1))
                res2 = linprog(c_obj, A_ub=A_ub / rs[:, None], b_ub=np.ones(A_ub.shape[0]) / rs, bounds=(-1e4, 1e4), method="highs-ipm")
                assert res2.success, f"Padded Q LP failed r={r}: {res2.message}"
                rat = (1.0 / th_r) - float(res2.fun)
            else:
                rat = pw8.solve_cayley_dual_ratio(K, so, sz, keep, r)
            eps_m1 = float(np.sum(sm1[in_pad]))
            pts_d.append({"r": r, "n_del_orbs": int(np.sum(in_pad)), "ratio": round(rat, 5), "eps_M1": round(eps_m1, 4)})
            parts.append(f"r={r:2d}:{rat:.4f}(d={int(np.sum(in_pad)):2d},M1={eps_m1:.2f})")
        # Fit decay base from r=12..24
        base_fit = (pts_d[-1]["ratio"] / pts_d[1]["ratio"]) ** (1.0 / 12.0) if pts_d[1]["ratio"] > 0 else 1.0
        pad_table[f"{delta:.2f}"] = {"points": pts_d, "decay_base_12_24": round(base_fit, 4)}
        print(f"  [Padded Q_{delta:.2f}(0.2925) LP] " + " | ".join(parts) + f" | base(12->24)~{base_fit:.4f}^r")

    return {"sweep": sweep_rows, "peak": best_row, "padded_Q_LP": pad_table, "elapsed_s": round(time.perf_counter() - t0, 2)}


# =============================================================================
# Probe W9-P3: Cor W17.1c l_2-Capped Primal to r=12 & Sparse Partial-Box Test
# =============================================================================

def run_w9_p3() -> Dict[str, Any]:
    print("\n=== Probe W9-P3: Cor W17.1c l_2-Capped Primal (r=4..12) & Sparse Partial-Box Test ===")
    t0 = time.perf_counter()

    # (a) l_2-capped primal LP on 2D M_1-box (pad=0.08, 0.10) across r=4,6,8,9,10,12 and C in {0.5, 1.0, 2.0}!
    cap_rows = []
    for pad in [0.08, 0.10]:
        for r in [4, 6, 8, 9, 10, 12]:
            tc = time.perf_counter()
            orbs, _, _ = build_full_3class_krawtchouk(r)
            del_mask = np.array([
                (o[1] == 0 and (o[2] + o[3] > 0) and abs(o[2] / r - M2_E) <= pad and abs(o[3] / r - M3_E) <= pad)
                for o in orbs
            ], dtype=bool)
            if not np.any(del_mask):
                continue
            sol_un = solve_3class_primal(r, del_mask, l2_cap_C=None)
            row = {"pad": pad, "r": r, "n_del_orbs": int(np.sum(del_mask)), "UB_uncap": round(sol_un["UB"], 5), "sd_uncap": round(sol_un["sd_D"], 3), "caps": {}}
            parts = [f"uncap={sol_un['UB']:.4f}(sd={sol_un['sd_D']:.2f})"]
            for C in [0.5, 1.0, 2.0]:
                sc = solve_3class_primal(r, del_mask, l2_cap_C=C)
                row["caps"][str(C)] = {"UB": round(sc["UB"], 5), "sd": round(sc["sd_D"], 4), "max_xD": float(f"{sc['max_xD']:.2e}")}
                parts.append(f"C={C}:{sc['UB']:.4f}(sd={sc['sd_D']:.2f})")
            row["elapsed_s"] = round(time.perf_counter() - tc, 2)
            cap_rows.append(row)
            print(f"  [pad={pad:.2f} r={r:2d} (|D|={row['n_del_orbs']:2d})] " + " | ".join(parts) + f" ({row['elapsed_s']:.2f}s)")

    # (b) Sparse partial-box deletion stress test (rho in {0.05, 0.10, 0.25, 0.50} inside pad=0.12 box) at r=3, 4!
    rng = np.random.default_rng(202693)
    sparse_rows = []
    for r in [3, 4]:
        orbs, _, _ = build_full_3class_krawtchouk(r)
        pad = 0.18 if r == 3 else 0.12
        del_mask = np.array([
            (o[1] == 0 and (o[2] + o[3] > 0) and abs(o[2] / r - M2_E) <= pad and abs(o[3] / r - M3_E) <= pad)
            for o in orbs
        ], dtype=bool)
        assert np.any(del_mask), f"Empty del_mask at r={r}, pad={pad}"
        sc = solve_3class_primal(r, del_mask, l2_cap_C=1.0)
        ev_cap = build_fft_eigs_from_orbs(r, orbs, sc["x_orb"])
        x_D_orb = np.where(del_mask, sc["x_orb"], 0.0)
        ev_D = build_fft_eigs_from_orbs(r, orbs, x_D_orb)
        omap_D = {o: float(v) for o, v in zip(orbs, x_D_orb)}
        del_shifts_half = []
        for s in itertools.product((0, 2, 3, 4, 5), repeat=r):
            nz = [c for c in s if c != 0]
            if not nz or nz[0] > 3:
                continue
            cls = [min(c, 7 - c) for c in s]
            w = omap_D[(cls.count(0), 0, cls.count(2), cls.count(3))]
            if abs(w) > 1e-14:
                del_shifts_half.append((s, w))

        parts = []
        r_entries = []
        N = 7 ** r; shape_r = (7,) * r
        for rho in [0.05, 0.10, 0.25, 0.50]:
            eta = 1.0 - rho
            X_ret = sample_sparse_X_ret(r, del_shifts_half, eta, rng)
            # Balanced zero-mean perturbation Delta_bal = -(1/rho)*(X_ret - eta*X_D)!
            def mv_dbal(v: np.ndarray) -> np.ndarray:
                xd_v = np.real(sp_ifftn(sp_fftn(v.reshape(shape_r)) * ev_D)).ravel()
                xr_v = X_ret @ v if X_ret.nnz > 0 else np.zeros_like(v)
                return -(1.0 / rho) * (xr_v - eta * xd_v)
            op_norm = float(spla.eigsh(spla.LinearOperator((N, N), matvec=mv_dbal, dtype=np.float64), k=1, which="LM", tol=1e-5, return_eigenvectors=False)[0])
            op_norm = abs(op_norm)
            bal_weyl = (1.0 + op_norm) * sc["UB"]
            res_opt = eval_cor_w17_1b_lanczos(r, ev_cap, ev_D, sc["lam0"], X_ret, [eta / rho])
            r_entries.append({"rho": rho, "op_norm_Dbal": round(op_norm, 4), "bal_Weyl_UB": round(bal_weyl, 4), "bal_Opt_UB": res_opt["opt_ub"]})
            parts.append(f"rho={rho:.2f}:||D||={op_norm:.2f},Opt={res_opt['opt_ub']:.3f}")
        sparse_rows.append({"r": r, "pad": pad, "UB_cap_rho1": round(sc["UB"], 5), "sd": round(sc["sd_D"], 4), "rhos": r_entries})
        print(f"  [Sparse Box r={r} pad={pad} UB_cap(rho=1)={sc['UB']:.4f} sd={sc['sd_D']:.3f}] " + " | ".join(parts))

    return {"cap_scaling": cap_rows, "sparse_box": sparse_rows, "elapsed_s": round(time.perf_counter() - t0, 2)}


def main() -> None:
    t0 = time.perf_counter()
    p1 = run_w9_p1()
    p2 = run_w9_p2()
    p3 = run_w9_p3()
    out = {"elapsed_s": round(time.perf_counter() - t0, 2), "W9_P1": p1, "W9_P2": p2, "W9_P3": p3}
    out_path = Path(__file__).with_name("probe_wild_g9_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved all W9-P1/P2/P3 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
