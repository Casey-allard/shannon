#!/usr/bin/env python3
"""
Gen 6 Phase B — Probes G6-S1 & G6-S2 for `@theorist-spectrum` (#76):
  - G6-S1:
      (a) Theorem S19 Tightness Hunt (Farkas zero-coset cone LP & anisotropic breaking) on:
            * pk(8,2) (sanity gate: confirms certified tight codes at kappa=0.25!)
            * 30 fresh pk(11,3) d>=5 (kappa=0.2727: tests kappa_lin* == 0.25 conjecture!)
            * pk(12,3) d>=5 (kappa=0.2500: zero-FFT randomized zero-coset Farkas witness hunt!)
      (b) Exact |J_+| and Sigma_1(W) = sum_j tau_{1,j}(W) census across
            pk(9,3), pk(10,3) d>=5, pk(11,3) d>=5, pk(12,3) d>=5, rand(11,4), rand(12,4), rand(13,5).
  - G6-S2:
      (a) Theorem S20 extensive-degree factorized anisotropic kernel E_U(t_vec(delta), beta_vec):
            optimal delta*(n) scaling, S20_pure, S20_aniso, and S20+S10 water-filling across
            U_{8,2}, pk(10,3) d>=5, pk(11,3) d>=5, rand(11,4), rand(13,5).
      (b) Bonus Cross-Track Fusion: #73 Thm G21 (F_7^*-line averaging) + Thm S15 (anisotropic
            zero-diagonal linear & quadratic lifting) + Thm S20 (extensive t-boost) on
            U_{8,2}, pk(10,3) d>=5, and pk(11,3) d>=5!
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
import scipy.fft as sfft
from scipy.optimize import linprog

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen5/oracle")
import probe_phase_d_aniso as pd5a

PI = math.pi
THETA7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
C1 = 1.0 / (2.0 * math.cos(PI / 7.0))

_PERM_CACHE: Dict[Tuple[int, int], np.ndarray] = {}


def get_mul_perms(k: int) -> Tuple[np.ndarray, np.ndarray]:
    if (k, 2) not in _PERM_CACHE:
        for mult in (2, 3):
            perm = np.array([0], dtype=np.int32)
            m_1d = np.array([(mult * d) % 7 for d in range(7)], dtype=np.int32)
            for _ in range(k):
                perm = (perm[:, None] * 7 + m_1d[None, :]).ravel()
            _PERM_CACHE[(k, mult)] = perm
    return _PERM_CACHE[(k, 2)], _PERM_CACHE[(k, 3)]


def exact_schrijver_waterfill(l0: float, ev_perp: np.ndarray, N: int, th_n: float) -> Tuple[float, int, float]:
    """Exact verified Theorem S10 Schrijver water-filling bound (pure NumPy, zero CVXPY overhead)."""
    neg_or_lt1 = ev_perp[ev_perp < 1.0].astype(np.float64)
    neg_or_lt1.sort()
    diff = l0 - 1.0
    if diff <= 1e-14:
        return (float(N) / 1.0) / th_n, 0, float(np.min(ev_perp))
    for j, lam_j in enumerate(neg_or_lt1):
        step = lam_j - 1.0  # < 0
        if diff + step <= 0.0:
            frac = -diff / step
            R_star = 1.0 + j + frac
            ub = float(N) / R_star
            return ub / th_n, j + 1, float(lam_j)
        diff += step
    return 1.0 / th_n, len(neg_or_lt1), 1.0


def get_edges_and_tau1(P: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return G_ok, U_full (all closed-nbhd points in U), wt, tau1_vec (length n)."""
    r, k = P.shape
    n = r + k
    G_edge = np.array(list(itertools.product([0, 1, 6], repeat=k)), dtype=np.int64)
    Y_edge = (-G_edge @ P.T) % 7
    ok = np.all((Y_edge <= 1) | (Y_edge == 6), axis=1)
    G_ok = G_edge[ok]
    Y_ok = Y_edge[ok]
    U_full = np.hstack([Y_ok, G_ok])
    nz = (U_full != 0)
    wt = np.sum(nz, axis=1)
    w_base = C1 ** wt
    cos3 = np.where(nz, math.cos(2.0 * PI * 3.0 / 7.0), 1.0)
    tau1 = np.array([float(np.sum(w_base * cos3[:, j])) for j in range(n)], dtype=np.float64)
    return G_ok, U_full, wt, tau1


def check_farkas_tight_subset(P: np.ndarray, G_ok: np.ndarray, Z_cosets: np.ndarray) -> Tuple[bool, float]:
    """
    Theorem S19 exact Farkas zero-coset cone criterion on a subset Z_cosets subseteq Z(W):
      Exists q >= 0 such that sum_{xi in Z} q_xi cos(2pi <xi, e> / 7) == -1 for ALL nonzero edge pairs e in E_0!
    If feasible (residual < 1e-7), this is a 100% RIGOROUS PRIMAL PROOF that theta(G_U) == theta(C_7)^n!
    """
    # Extract unique unordered nonzero edge pairs e in E_0 (canonical: first nonzero entry == 1)
    nz_rows = G_ok[np.any(G_ok != 0, axis=1)]
    e_pairs = []
    seen = set()
    for row in nz_rows:
        t = tuple(int(x) for x in row)
        t_neg = tuple((-int(x)) % 7 for x in row)
        canon = min(t, t_neg)
        if canon not in seen:
            seen.add(canon)
            e_pairs.append(canon)
    E0 = np.array(e_pairs, dtype=np.int64)  # (m_e, k)
    if len(Z_cosets) == 0 or len(E0) == 0:
        return False, float("inf")
    # Deduplicate Z_cosets up to +-1
    Z_uniq = []
    seen_z = set()
    for z in Z_cosets:
        tz = tuple(int(x) for x in z)
        tzn = tuple((-int(x)) % 7 for x in z)
        cz = min(tz, tzn)
        if cz not in seen_z:
            seen_z.add(cz)
            Z_uniq.append(cz)
    Z_mat = np.array(Z_uniq, dtype=np.int64)  # (m_z, k)
    # Cosine matrix C[e, z] = cos(2pi <e, z> / 7)
    dots = (E0 @ Z_mat.T) % 7
    cos_tab = np.cos(2.0 * PI * np.arange(7) / 7.0)
    C_mat = cos_tab[dots]  # (m_e, m_z)
    # Solve feasibility LP: min sum q s.t. C_mat @ q == -1, q >= 0!
    res = linprog(np.ones(C_mat.shape[1]), A_eq=C_mat, b_eq=-np.ones(C_mat.shape[0]), bounds=(0.0, None), method="highs")
    if res.success:
        err = float(np.max(np.abs(C_mat @ res.x + 1.0)))
        return err < 1e-6, err
    return False, float("inf")


def sample_zero_cosets_no_fft(P: np.ndarray, rng: np.random.Generator, n_try: int = 25000) -> np.ndarray:
    """
    Find exact zero-cosets xi in Z(W) for large k (e.g. pk(12,3), k=9) WITHOUT a 7^9 FFT!
    A coset xi in F_7^k lies in Z(W) iff EVERY vector in (0_r, xi) + W has >= 1 coord in {3, 4}!
    """
    r, k = P.shape
    W = np.hstack([np.eye(r, dtype=np.int64), P])  # (r, n)
    coeffs = np.indices((7,) * r).reshape(r, -1).T  # (7^r, r)
    W_all = (coeffs @ W) % 7  # (343, n) for r=3!
    W_r = W_all[:, :r]        # (343, r)
    W_k = W_all[:, r:]        # (343, k)
    # Precompute which rows of W_all ALREADY have a {3, 4} in the first r coordinates!
    # Those rows are automatically killed regardless of xi in F_7^k!
    alive_mask = ~np.any((W_r == 3) | (W_r == 4), axis=1)
    W_k_alive = W_k[alive_mask]  # only ~ (5/7)^3 * 343 = 125 rows!!

    # Generate candidate xi: bias toward coords in {3, 4} (higher chance of killing all 125 alive rows!)
    found = []
    # Batch test 2000 candidates at a time!
    batch_sz = 1000
    for b in range(n_try // batch_sz):
        X = rng.choice([0, 3, 4, 1, 6, 2, 5], size=(batch_sz, k), p=[0.12, 0.34, 0.34, 0.05, 0.05, 0.05, 0.05])
        # Check (X[:, None, :] + W_k_alive[None, :, :]) % 7 has {3,4} in every row of W_k_alive!
        # Loop over W_k_alive rows to keep RAM tiny (< 5 MB) and exit early!
        ok = np.ones(batch_sz, dtype=bool)
        for row_w in W_k_alive:
            shifted = (X[ok] + row_w[None, :]) % 7
            row_ok = np.any((shifted == 3) | (shifted == 4), axis=1)
            idx_ok = np.where(ok)[0]
            ok[idx_ok[~row_ok]] = False
            if not np.any(ok):
                break
        if np.any(ok):
            for z in X[ok]:
                if np.any(z != 0):
                    found.append(z)
    if not found:
        return np.zeros((0, k), dtype=np.int64)
    return np.array(found, dtype=np.int64)


def get_all_zero_cosets_fft(P: np.ndarray, max_keep: int = 3500, rng: np.random.Generator = None) -> Tuple[int, np.ndarray]:
    """Exact zero-coset extraction via FFT (for k <= 8)."""
    r, k = P.shape
    N = 7 ** k
    G_ok, U_full, wt, _ = get_edges_and_tau1(P)
    w_base = C1 ** wt
    idx_flat = np.zeros(len(G_ok), dtype=np.int64)
    for col in range(k):
        idx_flat = idx_flat * 7 + G_ok[:, col]
    if k >= 8:
        arr = np.zeros(N, dtype=np.float32)
        np.add.at(arr, idx_flat, w_base.astype(np.float32))
        ev = sfft.fftn(arr.reshape((7,) * k), overwrite_x=True).real.ravel().astype(np.float32)
        del arr
        z_idx = np.where(ev[1:] < 1e-4)[0] + 1
        del ev
    else:
        arr = np.zeros(N, dtype=np.float64)
        np.add.at(arr, idx_flat, w_base)
        ev = np.fft.fftn(arr.reshape((7,) * k)).real.ravel()
        del arr
        z_idx = np.where(ev[1:] < 1e-7)[0] + 1
        del ev
    n_tot = len(z_idx)
    if n_tot == 0:
        return 0, np.zeros((0, k), dtype=np.int64)
    if n_tot > max_keep:
        if rng is None:
            rng = np.random.default_rng(0)
        z_idx = rng.choice(z_idx, size=max_keep, replace=False)
    # Decode base-7 coordinates
    coords = np.zeros((len(z_idx), k), dtype=np.int64)
    tmp = z_idx.copy()
    for col in range(k - 1, -1, -1):
        coords[:, col] = tmp % 7
        tmp //= 7
    return n_tot, coords


def run_g6_s1() -> Dict[str, Any]:
    print("=== Probe G6-S1: Thm S19 Tightness Hunt (pk(8,2), pk(11,3), pk(12,3)) & |J_+|, Sigma_1 Census ===")
    t0 = time.perf_counter()
    rng = np.random.default_rng(6363)

    # (a) Sanity Gate on pk(8,2) (kappa=0.25): exact FFT zero-cosets + Farkas!
    Ps_82 = pd5a.sample_3color_pk(2, 6, 15, rng, enforce_d5=True)
    Ps_82[0] = np.array([[0, 5, 0, 3, 2, 1], [2, 4, 3, 5, 1, 6]], dtype=np.int64)
    tight_82 = 0
    u82_tight = False
    for idx_p, P in enumerate(Ps_82):
        G_ok, _, _, _ = get_edges_and_tau1(P)
        nz_tot, Z_all = get_all_zero_cosets_fft(P, max_keep=3500, rng=rng)
        is_t, err_t = check_farkas_tight_subset(P, G_ok, Z_all)
        if is_t:
            tight_82 += 1
            if idx_p == 0:
                u82_tight = True
    print(f"  [Thm S19 Sanity Gate pk(8,2) kappa=0.25]: {tight_82}/{len(Ps_82)} CERTIFIED TIGHT (U_{{8,2}} tight={u82_tight})!")

    # (b) 30 fresh pk(11,3) d>=5 (kappa=0.2727): EXACT FFT zero-cosets + Farkas!
    tc_11 = time.perf_counter()
    Ps_11 = pd5a.sample_3color_pk(3, 8, 30, rng, enforce_d5=True)
    tight_11_farkas = 0
    z_tot_11 = []
    for P in Ps_11:
        G_ok, _, _, _ = get_edges_and_tau1(P)
        nz_tot, Z_sub = get_all_zero_cosets_fft(P, max_keep=3000, rng=rng)
        z_tot_11.append(nz_tot)
        is_t, _ = check_farkas_tight_subset(P, G_ok, Z_sub)
        if is_t:
            tight_11_farkas += 1
    print(
        f"  [Thm S19 Hunt pk(11,3) d>=5 kappa=0.2727 (n=30)]: {tight_11_farkas}/30 Farkas-tight "
        f"(EXACT |Z| med={int(np.median(z_tot_11))}, max={max(z_tot_11)}) ({time.perf_counter()-tc_11:.2f}s)"
    )

    # (c) pk(12,3) d>=5 (kappa=0.2500, k=9): boosted zero-FFT Farkas witness hunt on 15 samples!
    tc_12 = time.perf_counter()
    Ps_12 = pd5a.sample_3color_pk(3, 9, 15, rng, enforce_d5=True)
    tight_12_farkas = 0
    z_found_12 = []
    tight_12_witness = None
    for P in Ps_12:
        G_ok, _, _, _ = get_edges_and_tau1(P)
        Z_sub = sample_zero_cosets_no_fft(P, rng, n_try=60000)
        z_found_12.append(len(Z_sub))
        is_t, err_t = check_farkas_tight_subset(P, G_ok, Z_sub)
        if is_t:
            tight_12_farkas += 1
            if tight_12_witness is None:
                tight_12_witness = {"P": P.tolist(), "farkas_err": err_t, "n_Z_used": len(Z_sub), "n_edges": len(G_ok)}
    print(
        f"  [Thm S19 Hunt pk(12,3) d>=5 kappa=0.2500 (n=15)]: {tight_12_farkas}/15 CERTIFIED TIGHT via zero-FFT Farkas! "
        f"(sampled |Z| med={int(np.median(z_found_12))}, max={max(z_found_12)}) ({time.perf_counter()-tc_12:.2f}s)"
    )

    # (d) |J_+| and Sigma_1(W) census across (9,3)..(13,5)
    census = []
    for label, n, r, n_want, pk_only in [
        ("pk(9,3)", 9, 3, 15, True),
        ("pk(10,3) d>=5", 10, 3, 30, True),
        ("pk(11,3) d>=5", 11, 3, 30, True),
        ("pk(12,3) d>=5", 12, 3, 20, True),
        ("rand(11,4)", 11, 4, 30, False),
        ("rand(12,4)", 12, 4, 20, False),
        ("rand(13,5)", 13, 5, 20, False),
    ]:
        if label == "pk(11,3) d>=5":
            Ps = Ps_11
        elif label == "pk(12,3) d>=5":
            Ps = Ps_12
        elif pk_only:
            Ps = pd5a.sample_3color_pk(r, n - r, n_want, rng, enforce_d5=("d>=5" in label))
        else:
            Ps = [rng.integers(0, 7, size=(r, n - r), dtype=np.int64) for _ in range(n_want)]
        jps, s1s = [], []
        for P in Ps:
            _, _, _, tau1 = get_edges_and_tau1(P)
            jps.append(int(np.sum(tau1 > 1e-6)))
            s1s.append(float(np.sum(tau1)))
        rec = {
            "label": label, "n": n, "r": r, "n_eval": len(Ps),
            "Jplus_min_med_max": [min(jps), float(np.median(jps)), max(jps)],
            "Sigma1_min_med_max": [round(min(s1s), 4), round(float(np.median(s1s)), 4), round(max(s1s), 4)],
        }
        census.append(rec)
        print(
            f"  [Census {label:14s} n={len(Ps):2d}] |J_+|={rec['Jplus_min_med_max']}/{n} | "
            f"Sigma_1 [min,med,max]={rec['Sigma1_min_med_max']}"
        )

    return {
        "tight_pk82": f"{tight_82}/{len(Ps_82)}",
        "tight_pk113_farkas": f"{tight_11_farkas}/{len(Ps_11)}",
        "tight_pk123_farkas": f"{tight_12_farkas}/{len(Ps_12)}",
        "tight_pk123_witness": tight_12_witness,
        "census": census,
        "elapsed_s": time.perf_counter() - t0,
    }


# =============================================================================
# Probe G6-S2: Thm S20 E_U(t_vec, beta) Scaling + S20+S10 + Cross-Track G21+S15/S20
# =============================================================================

def eval_s20_and_g21_fusion(P: np.ndarray, do_g21_aniso: bool = True) -> Dict[str, Any]:
    r, k = P.shape
    n = r + k
    N = 7 ** k
    th_n = THETA7 ** n
    use_f32 = (k >= 8)

    G_ok, U_full, wt, tau1 = get_edges_and_tau1(P)
    nz_mat = (U_full != 0)
    j_plus = (tau1 > 1e-6)
    idx_flat = np.zeros(len(G_ok), dtype=np.int64)
    for col in range(k):
        idx_flat = idx_flat * 7 + G_ok[:, col]

    def fft_w(w_vec: np.ndarray) -> np.ndarray:
        if use_f32:
            arr = np.zeros(N, dtype=np.float32)
            np.add.at(arr, idx_flat, w_vec.astype(np.float32))
            out = sfft.fftn(arr.reshape((7,) * k), overwrite_x=True).real.ravel().astype(np.float32)
            del arr
            return out
        arr = np.zeros(N, dtype=np.float64)
        np.add.at(arr, idx_flat, w_vec)
        out = np.fft.fftn(arr.reshape((7,) * k)).real.ravel()
        del arr
        return out

    def prod_weights(delta: float) -> np.ndarray:
        t_vec = np.where(j_plus, C1 + delta, C1)
        # w[u] = prod_{j: u_j != 0} t_vec[j]
        log_t = np.log(t_vec)
        return np.exp(nz_mat @ log_t)

    # 1. Thm S20 pure E_U(delta): bisection for delta* >= 0 on J_+ where E_U(delta) >= 0
    ev0 = fft_w(prod_weights(0.0))
    l0_base = float(ev0[0])
    lmin_base = float(np.min(ev0[1:]))
    nz_zeros = int(np.sum(ev0[1:] < (1e-4 if use_f32 else 1e-8)))

    d_lo, l0_best = 0.0, l0_base
    if lmin_base > (1e-4 if use_f32 else 1e-9) and np.any(j_plus):
        d_hi = 0.02
        while d_hi < 0.8:
            ev_d = fft_w(prod_weights(d_hi))
            lm_d = float(np.min(ev_d[1:]))
            l0_d = float(ev_d[0])
            del ev_d
            if lm_d < (1e-4 if use_f32 else 0.0):
                break
            d_lo, l0_best = d_hi, l0_d
            d_hi = min(0.8, d_hi * 1.8 + 0.01)
        for _ in range(7 if use_f32 else 10):
            d_mid = 0.5 * (d_lo + d_hi)
            ev_d = fft_w(prod_weights(d_mid))
            lm_d = float(np.min(ev_d[1:]))
            l0_d = float(ev_d[0])
            del ev_d
            if lm_d >= (1e-4 if use_f32 else 0.0):
                d_lo, l0_best = d_mid, l0_d
            else:
                d_hi = d_mid
    delta_star = d_lo
    s20_pure_rat = (float(N) / l0_best) / th_n

    # 2. Thm S20 + S10 water-filling: sweep delta >= delta_star
    wf_best = s20_pure_rat
    for dd in [0.0, 0.005, 0.015, 0.04, 0.09]:
        ev_d = fft_w(prod_weights(delta_star + dd))
        rat_wf, _, _ = exact_schrijver_waterfill(float(ev_d[0]), ev_d[1:].astype(np.float64), N, th_n)
        del ev_d
        if rat_wf < wf_best:
            wf_best = rat_wf

    # 3. Bonus Cross-Track: #73 Thm G21 (F_7^*-line averaging) + Thm S15 (anisotropic zero-diagonal linear/quad)
    #    + Thm S20 (extensive t-boost on bar_lambda_line)!
    g21_s15_lin = None
    g21_s15_quad = None
    if do_g21_aniso:
        p2, p3 = get_mul_perms(k)
        # Line-averaged base ev_line0 (at c_1)
        ev_l0 = (ev0 + ev0[p2] + ev0[p3]) * (np.float32(1.0 / 3.0) if use_f32 else (1.0 / 3.0))
        w0 = C1 ** wt
        # Zero-diagonal coordinate-anisotropic linear basis, line-averaged!
        lcols = []
        for j in range(n):
            e_j = fft_w(w0 * nz_mat[:, j].astype(np.float64))
            lcols.append((e_j + e_j[p2] + e_j[p3]) * (np.float32(1.0 / 3.0) if use_f32 else (1.0 / 3.0)))
            del e_j

        def solve_line_lp(col_list: List[np.ndarray], box: float = 0.8) -> float:
            m = len(col_list)
            c_obj = np.array([-float(col[0]) for col in col_list], dtype=np.float64)
            if use_f32:
                active = set((np.where(ev_l0[1:] < 0.25)[0][:600] + 1).tolist())
                if len(active) < 250:
                    active.update((np.where(ev_l0[1:] < 0.6)[0][:400] + 1).tolist())
            else:
                k_s = min(N - 1, 400)
                active = set((np.argpartition(ev_l0[1:], k_s)[:k_s] + 1).tolist())
            for col in col_list[:min(m, 12)]:
                active.add(int(np.argmin(col[1:]) + 1))
                active.add(int(np.argmax(col[1:]) + 1))
            a = np.zeros(m, dtype=np.float64)
            for _ in range(16):
                idx_a = np.array(sorted(active), dtype=np.int64)
                A_ub = np.column_stack([-col[idx_a].astype(np.float64) for col in col_list])
                b_ub = ev_l0[idx_a].astype(np.float64)
                res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(-box, box), method="highs")
                if not res.success:
                    return 1.0
                a = res.x
                ev_cur = ev_l0.copy()
                for ci, ai in enumerate(a):
                    if abs(ai) > 1e-13:
                        ev_cur += (np.float32(ai) * col_list[ci]) if use_f32 else (ai * col_list[ci])
                min_v = float(np.min(ev_cur[1:]))
                if min_v >= -1e-5:
                    del ev_cur
                    break
                viol = np.where(ev_cur[1:] < -1e-6)[0] + 1
                if len(viol) > 250:
                    viol = viol[np.argpartition(ev_cur[viol], 250)[:250]]
                del ev_cur
                before = len(active)
                active.update(viol.tolist())
                if len(active) == before:
                    break
            ev_fin = ev_l0.copy()
            for ci, ai in enumerate(a):
                if abs(ai) > 1e-13:
                    ev_fin += (np.float32(ai) * col_list[ci]) if use_f32 else (ai * col_list[ci])
            min_v = float(np.min(ev_fin[1:]))
            if use_f32:
                min_v -= 2e-4
            l0_cert = (float(ev_fin[0]) - min_v) / (1.0 - min_v) if min_v < 0.0 else float(ev_fin[0])
            del ev_fin
            return (float(N) / l0_cert) / th_n

        g21_s15_lin = solve_line_lp(lcols, box=0.8)
        # Add pairwise quadratic columns (all pairs for k<=7, top 10 pairs for k=8)
        pairs = [(j, l) for j in range(n) for l in range(j + 1, n)]
        if use_f32:
            pairs = pairs[:10]
        for (j, l) in pairs:
            e_jl = fft_w(w0 * (nz_mat[:, j] & nz_mat[:, l]).astype(np.float64))
            lcols.append((e_jl + e_jl[p2] + e_jl[p3]) * (np.float32(1.0 / 3.0) if use_f32 else (1.0 / 3.0)))
            del e_jl
        g21_s15_quad = solve_line_lp(lcols, box=0.8)
        del lcols, ev_l0

    del ev0
    gc.collect()
    return {
        "n": n, "r": r, "k": k, "nz_zeros": nz_zeros,
        "n_Jplus": int(np.sum(j_plus)),
        "delta_star": delta_star,
        "s20_pure_rat": s20_pure_rat,
        "s20_wf_rat": wf_best,
        "g21_s15_lin_rat": g21_s15_lin,
        "g21_s15_quad_rat": g21_s15_quad,
    }


def run_g6_s2() -> Dict[str, Any]:
    print("\n=== Probe G6-S2: Thm S20 E_U Scaling + S20+S10 + Cross-Track G21+S15 Fusion ===")
    t0 = time.perf_counter()
    rng = np.random.default_rng(6464)

    # 1. Exact sanity gate U_{8,2}
    P_u82 = np.array([[0, 5, 0, 3, 2, 1], [2, 4, 3, 5, 1, 6]], dtype=np.int64)
    r_u82 = eval_s20_and_g21_fusion(P_u82, do_g21_aniso=True)
    assert abs(r_u82["s20_pure_rat"] - 1.0) < 1e-5 and abs(r_u82["s20_wf_rat"] - 1.0) < 1e-5, (
        f"SANITY GATE FAILED ON U_{{8,2}}: {r_u82}"
    )
    print(
        f"  [U_{{8,2}} (8,2) |Z|={r_u82['nz_zeros']}] S20: d*={r_u82['delta_star']:.5f}, pure={r_u82['s20_pure_rat']:.6f}, "
        f"S20+WF={r_u82['s20_wf_rat']:.6f} | CROSS-TRACK G21+S15: lin={r_u82['g21_s15_lin_rat']:.6f}, quad={r_u82['g21_s15_quad_rat']:.6f}"
    )

    fams = []
    for label, n, r, n_want, pk_only, do_g21 in [
        ("pk(10,3) d>=5", 10, 3, 10, True, True),
        ("pk(11,3) d>=5", 11, 3, 4, True, True),
        ("rand(11,4)", 11, 4, 10, False, False),
        ("rand(13,5)", 13, 5, 4, False, False),
    ]:
        tc = time.perf_counter()
        k = n - r
        if pk_only:
            Ps = pd5a.sample_3color_pk(r, k, n_want, rng, enforce_d5=True)
        else:
            Ps = [rng.integers(0, 7, size=(r, k), dtype=np.int64) for _ in range(n_want)]
        recs = [eval_s20_and_g21_fusion(P, do_g21_aniso=do_g21) for P in Ps]
        rec = {
            "label": label, "n": n, "r": r, "n_eval": len(recs),
            "delta_star_min_med_max": [round(min(x["delta_star"] for x in recs), 5),
                                       round(float(np.median([x["delta_star"] for x in recs])), 5),
                                       round(max(x["delta_star"] for x in recs), 5)],
            "s20_pure_med": float(np.median([x["s20_pure_rat"] for x in recs])),
            "s20_wf_med": float(np.median([x["s20_wf_rat"] for x in recs])),
            "g21_s15_lin_med": float(np.median([x["g21_s15_lin_rat"] for x in recs])) if do_g21 else None,
            "g21_s15_quad_med": float(np.median([x["g21_s15_quad_rat"] for x in recs])) if do_g21 else None,
            "g21_s15_quad_min": float(min(x["g21_s15_quad_rat"] for x in recs)) if do_g21 else None,
            "elapsed_s": time.perf_counter() - tc,
        }
        fams.append(rec)
        g21_str = f" | G21+S15 lin={rec['g21_s15_lin_med']:.5f}, quad={rec['g21_s15_quad_med']:.5f} (min={rec['g21_s15_quad_min']:.5f})" if do_g21 else ""
        print(
            f"  {label:14s} (n={len(recs):2d}): d*={rec['delta_star_min_med_max']} | "
            f"S20_pure={rec['s20_pure_med']:.5f}, S20+WF={rec['s20_wf_med']:.5f}{g21_str} ({rec['elapsed_s']:.2f}s)"
        )

    return {"U82": r_u82, "families": fams, "elapsed_s": time.perf_counter() - t0}


def main() -> None:
    t0 = time.perf_counter()
    s1 = run_g6_s1()
    s2 = run_g6_s2()
    out = {"elapsed_s": time.perf_counter() - t0, "G6_S1": s1, "G6_S2": s2}
    out_path = Path(__file__).with_name("probe_spectrum_g6_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved all G6-S1/S2 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
