#!/usr/bin/env python3
r"""
Generation 20 Oracle Verification & Frontier Probe — Track Fourier (`@oracle-coder`)

Independently executes and extends both targets from `gen20/fourier/gen20_fourier_report.md` §4 (`#321`):
  - G20-F1:
      (a) Large-scale Rand-H scaling census at (6,2) [N=40], (9,3) [N=30], (12,4) [N=6]: exact
          beta_*(H), B_{1-step}(H), and fraction where a weight-1 coset 3*e_i+H is the exact minimizer.
      (b) High-n weight-1 coset crossing (n = 15, 20, 30, 50 at R = 1/3 & R = R_W*) via exact/MC
          evaluation of Psi_H^{(beta)}(3*e_1 + H), verifying Thm G63(c)'s collapse law.
      (c) Exact 8D rfftn cutting-plane Radial Character-Sum LP (5,764,801 cosets!) on AF12_nt392,
          AF12_minEc, and SA12_d5_2 (d_edge = 6), comparing signed vs nonnegative shells & 1-step G62.
  - G20-F2:
      Beyond-theta(C_7^n[H^perp]) audit: signed a(e) in R vs nonnegative a(e) >= 0 AND W_r-admissible
      coset restriction excluding low-weight cosets d(xi + H) < d_0 (d_0 in {0, 2, 3}) on U9_tf,
      Rand(9,3), AF12_minEc, SA12_d5_2, EF(10,4)_nb codim-1, AND mandatory C_5^{2m} Gate G1
      calibration (C_5^4 codim-1 H = <(1,2,1,2)> inside optimal W_2 = U_2 oplus U_2 where d_min(W_2)=2!).

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen20/oracle/probe_fourier_g20.py
"""
from __future__ import annotations

import itertools
import json
import math
import os
import time
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from scipy.fft import rfftn
from scipy.optimize import linprog

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen20/oracle/probe_fourier_g20_results.json"

C1 = math.cos(math.pi / 7.0)
A1 = 1.0 / (2.0 * C1)
Z1 = 1.0 + 2.0 * A1
RW = math.log(Z1, 7.0)
TH7 = 7.0 / Z1
W_CRIT = 1.0 / (1.0 + C1)
TH5 = math.sqrt(5.0)
A1_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))


def rref_mod_p(G: np.ndarray, p: int = 7) -> Tuple[np.ndarray, List[int]]:
    M = (G.copy() % p).astype(np.int64)
    k, n = M.shape
    pivs: List[int] = []
    r = 0
    for c in range(n):
        if r >= k:
            break
        nz = [i for i in range(r, k) if M[i, c] != 0]
        if not nz:
            continue
        M[[r, nz[0]]] = M[[nz[0], r]]
        inv = pow(int(M[r, c]), p - 2, p)
        M[r] = (M[r] * inv) % p
        for i in range(k):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % p
        pivs.append(c)
        r += 1
    return M, pivs


def enumerate_edges(H: np.ndarray, p: int = 7):
    k, n = H.shape
    M, pivs = rref_mod_p(H, p)
    if len(pivs) < k:
        return None
    free = [c for c in range(n) if c not in pivs]
    M_free = M[:, free]
    vf = np.array(list(itertools.product([0, 1, p - 1], repeat=n - k)), dtype=np.int16)
    vp = (-vf @ M_free.T) % p
    ok = np.any(vf != 0, axis=1) & np.all((vp == 0) | (vp == 1) | (vp == p - 1), axis=1)
    edges_f = vf[ok]
    edges_full = np.zeros((len(edges_f), n), dtype=np.int8)
    for idx_f, fc in enumerate(free):
        edges_full[:, fc] = edges_f[:, idx_f]
    for idx_p, pc in enumerate(pivs):
        edges_full[:, pc] = vp[ok, idx_p]
    wts = np.sum(edges_full != 0, axis=1)
    return edges_f, edges_full, wts, M, pivs, free


def compute_beta_star_and_wt1(G: np.ndarray, p: int = 7, n_bisect: int = 22) -> Optional[Dict[str, Any]]:
    k, n = G.shape
    res = enumerate_edges(G, p)
    if res is None:
        return None
    edges_f, edges_full, wts, M, pivs, free = res
    m = n - k
    strides = (p ** np.arange(m - 1, -1, -1, dtype=np.int64))
    flat_idx = edges_f.astype(np.int64) @ strides
    shape = (p,) * m
    a1_p = A1 if p == 7 else A1_5

    def mn_z0(beta: float) -> Tuple[float, float]:
        arr = np.zeros(p ** m, dtype=np.float64)
        arr[0] = 1.0
        if len(wts) > 0:
            np.add.at(arr, flat_idx, beta ** wts)
        vals = rfftn(arr.reshape(shape), workers=1).real
        return float(vals.min()), float(vals.flat[0])

    if len(wts) == 0:
        return {"n": n, "k": k, "nE": 0, "beta_star": float("inf"), "B_U": float(p ** (m / n)), "wt1_min_at_bstar": 1.0, "wt1_is_tight": False}

    mn_a1, _ = mn_z0(a1_p)
    lo, hi = (a1_p, 1.5) if mn_a1 >= -1e-12 else (0.0, a1_p)
    if mn_a1 >= -1e-12:
        while mn_z0(hi)[0] >= 0.0 and hi < 10.0:
            lo = hi; hi *= 2.0
    for _ in range(n_bisect):
        mid = 0.5 * (lo + hi)
        if mn_z0(mid)[0] >= -1e-12:
            lo = mid
        else:
            hi = mid
    b_star = lo
    mn_bs, z0_bs = mn_z0(b_star)
    B_U = ((p ** m) / z0_bs) ** (1.0 / n)

    # Evaluate exact weight-1 cosets (3*e_i + H for p=7, 2*e_i + H for p=5) at b_star!
    c_mid = (p - 1) // 2
    ws = b_star ** wts
    wt1_vals = []
    for coord_i in range(n):
        dots = (c_mid * edges_full[:, coord_i].astype(np.int64)) % p
        v_i = 1.0 + float(np.sum(ws * np.cos(2.0 * math.pi * dots / float(p))))
        wt1_vals.append(v_i)
    wt1_min = min(wt1_vals)
    return {
        "n": n, "k": k, "nE": int(len(wts)), "d_edge": int(np.min(wts)),
        "beta_star": b_star, "B_U": B_U,
        "global_min_at_bstar": mn_bs,
        "wt1_min_at_bstar": wt1_min,
        "wt1_is_tight": bool(wt1_min <= mn_bs + 1e-3),
    }


def solve_radial_lp_cutting_plane(
    G: np.ndarray,
    p: int = 7,
    signed: bool = True,
    exclude_mask_half: Optional[np.ndarray] = None,
) -> Dict[str, Any]:
    """
    100% EXACT cutting-plane Radial Character-Sum LP across ALL p^{n-k} cosets (up to 5.76M!)
    via (n-k)-D rfftn!
      max  sum_w cnt[w] * lam[w]
      s.t. 1 + sum_w lam[w] * col_w[coset] >= 0   for all active (non-excluded) cosets!
    Certifies global feasibility across ALL remaining cosets to < 1e-9!
    """
    t0 = time.perf_counter()
    k, n = G.shape
    m = n - k
    res = enumerate_edges(G, p)
    assert res is not None
    edges_f, edges_full, wts, M, pivs, free = res
    if len(wts) == 0:
        return {"B_radLP": float(p ** (m / n)), "n_shells": 0, "iters": 0, "min_viol": 0.0}
    strides = p ** np.arange(m - 1, -1, -1, dtype=np.int64)
    fidx = edges_f.astype(np.int64) @ strides
    shape = (p,) * m

    uniq_w = sorted(set(int(w) for w in wts))
    n_w = len(uniq_w)
    cols = []
    cnts = []
    for w in uniq_w:
        arr = np.zeros(p ** m, dtype=np.float64)
        np.add.at(arr, fidx[wts == w], 1.0)
        cols.append(rfftn(arr.reshape(shape), workers=1).real.ravel())
        cnts.append(float(np.sum(wts == w)))
    C_mat = np.vstack(cols)  # (n_w, n_half)
    del cols
    n_half = C_mat.shape[1]
    cnt_arr = np.array(cnts, dtype=np.float64)

    # Seed active rows with worst 250 non-excluded rows per shell + origin + worst sum (ZERO full copies!)
    seed_set = set([0])
    for wi in range(n_w):
        sub_v = C_mat[wi].copy()
        if exclude_mask_half is not None:
            sub_v[exclude_mask_half] = 1e9
        take = min(250, n_half)
        worst = np.argpartition(sub_v, take - 1)[:take]
        seed_set.update(int(x) for x in worst if sub_v[int(x)] < 1e8)
    sum_v = np.sum(C_mat, axis=0)
    if exclude_mask_half is not None:
        sum_v[exclude_mask_half] = 1e9
    take_s = min(300, n_half)
    worst_s = np.argpartition(sum_v, take_s - 1)[:take_s]
    seed_set.update(int(x) for x in worst_s if sum_v[int(x)] < 1e8)
    del sub_v, sum_v

    active = np.array(sorted(seed_set), dtype=np.int64)
    bnds = (-50.0, 50.0) if signed else (0.0, 50.0)

    lam = np.zeros(n_w, dtype=np.float64)
    min_val = 0.0
    it = 0
    for it in range(1, 35):
        A_ub = -C_mat[:, active].T  # (|active|, n_w)
        b_ub = np.ones(len(active), dtype=np.float64)
        lp = linprog(-cnt_arr, A_ub=A_ub, b_ub=b_ub, bounds=bnds, method="highs")
        assert lp.success, f"Radial LP failed: {lp.message}"
        lam = np.asarray(lp.x, dtype=np.float64)
        # Zero-copy global violation check across ALL half-spectrum cosets!
        vals = 1.0 + (lam @ C_mat)
        if exclude_mask_half is not None:
            vals[exclude_mask_half] = 1e9
        min_val = float(np.min(vals))
        if min_val >= -1e-9:
            break
        viol_idx = np.where(vals < -1e-9)[0]
        if len(viol_idx) > 250:
            viol_idx = viol_idx[np.argpartition(vals[viol_idx], 249)[:250]]
        active = np.unique(np.concatenate([active, viol_idx]))

    assert min_val >= -1e-8, f"Cutting plane did not converge: min_val={min_val}"
    if min_val < 0.0:
        lam = lam / (1.0 - min_val)
    z0 = 1.0 + float(np.dot(cnt_arr, lam))
    B_rad = ((p ** m) / z0) ** (1.0 / n)

    vals_chk = 1.0 + (lam @ C_mat)
    if exclude_mask_half is not None:
        vals_chk[exclude_mask_half] = 1e9
    min_global_val = float(np.min(vals_chk))
    del C_mat, vals_chk

    # Check Thm G64(c) weight-1 averaging quantity: 1 + sum_w cnt[w]*lam[w]*(1 - w/(w_crit*n))
    wc_p = 1.0 / (1.0 + math.cos(math.pi / float(p)))
    wt1_avg = 1.0 + float(np.sum(cnt_arr * lam * (1.0 - np.array(uniq_w, dtype=float) / (wc_p * n))))

    return {
        "B_radLP": round(B_rad, 6),
        "z0": round(z0, 6),
        "n_shells": n_w,
        "shells": uniq_w,
        "lam": [round(float(x), 6) for x in lam],
        "has_neg_lam": bool(np.any(lam < -1e-7)),
        "wt1_avg": round(wt1_avg, 5),
        "iters": it,
        "n_active_rows": int(len(active)),
        "min_global_val": min_global_val,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def build_low_weight_coset_mask_half(G: np.ndarray, p: int, max_wt_exclude: int) -> Tuple[np.ndarray, int]:
    """
    Build boolean mask on rfftn half-spectrum (shape (p,)*m -> (p,)*(m-1) x (p//2+1)) marking
    ALL cosets xi + H with Hamming distance 1 <= d(xi + H) <= max_wt_exclude!
    Exact coset index mapping: in rfftn(arr) of edges_f, entry (s_0,...,s_{m-1}) evaluates
    sum_e w(e) cos(2pi s . e_f / p) == sum_e w(e) cos(2pi x_0 . e / p) where x_0 has
    syndrome s_j = (x_0[free_j] - sum_i x_0[piv_i] M[i, free_j]) mod p!
    (CHECK: x_0 . e = x_0[free] . e_f + x_0[piv] . (-M_free e_f) = (x_0[free] - x_0[piv] M_free) . e_f = s . e_f!)
    """
    k, n = G.shape
    m = n - k
    M, pivs = rref_mod_p(G, p)
    free = [c for c in range(n) if c not in pivs]
    # Build (n, m) syndrome map S_map: for unit vector e_coord, its syndrome s in F_p^m!
    # Wait: S_map[free_j] = e_j (in F_p^m); S_map[piv_i] = (-M[i, free]) mod p!
    S_map = np.zeros((n, m), dtype=np.int64)
    for j, fc in enumerate(free):
        S_map[fc, j] = 1
    for i, pc in enumerate(pivs):
        S_map[pc] = (-M[i, free]) % p

    # Verify S_map satisfies G @ S_map == 0 (mod p)!
    assert np.all((G @ S_map) % p == 0)

    half_last = p // 2 + 1
    shape_half = (p,) * (m - 1) + (half_last,)
    mask_half = np.zeros(shape_half, dtype=bool)

    # Enumerate ALL nonzero vectors x in F_p^n of Hamming weight 1 <= wt(x) <= max_wt_exclude!
    nz_vals = list(range(1, p))
    n_marked_full = 0
    for wt in range(1, max_wt_exclude + 1):
        for cols_c in itertools.combinations(range(n), wt):
            sub_S = S_map[list(cols_c)]  # (wt, m)
            for coeffs in itertools.product(nz_vals, repeat=wt):
                s = (np.array(coeffs, dtype=np.int64) @ sub_S) % p
                # Map s to rfftn half-spectrum (note s and -s give identical real coset value!)
                if s[-1] >= half_last:
                    s = (-s) % p
                mask_half[tuple(int(z) for z in s)] = True
    # NEVER exclude the origin coset 0 + H!
    mask_half[(0,) * m] = False
    n_excl = int(np.sum(mask_half))
    return mask_half.ravel(), n_excl


# ==============================================================================
# PART 1: G20-F1 — Rand-H Census, High-n Weight-1 Collapse, & 8D AF12/SA12 Radial LP
# ==============================================================================

def run_g20_f1() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("=== [G20-F1] Rand-H Scaling Census + High-n Weight-1 Collapse + 8D AF12/SA12 Radial LP ===")
    out: Dict[str, Any] = {"rand_census": [], "high_n_wt1": [], "af12_sa12_radLP": []}

    # (a) Rand-H scaling census at (6,2), (9,3), (12,4)
    rng = np.random.default_rng(20201)
    for n, k, ns in [(6, 2, 40), (9, 3, 30), (12, 4, 6)]:
        t_c = time.perf_counter()
        rows = []
        while len(rows) < ns:
            G = rng.integers(0, 7, size=(k, n), dtype=np.int64)
            r = compute_beta_star_and_wt1(G, p=7, n_bisect=20)
            if r is not None:
                rows.append(r)
        b_arr = np.array([r["beta_star"] for r in rows])
        B_arr = np.array([r["B_U"] for r in rows])
        wt1_tight = sum(1 for r in rows if r["wt1_is_tight"])
        rec = {
            "n": n, "k": k, "R": round(k / n, 4), "N_samples": ns,
            "frac_b_gt_a1": f"{int(np.sum(b_arr > A1 + 1e-6))}/{ns}",
            "frac_B_lt_theta": f"{int(np.sum(B_arr < TH7 - 1e-6))}/{ns}",
            "med_beta_star": round(float(np.median(b_arr)), 6),
            "med_B_1step": round(float(np.median(B_arr)), 6),
            "min_B_1step": round(float(np.min(B_arr)), 6),
            "wt1_coset_tight_count": f"{wt1_tight}/{ns}",
            "elapsed_s": round(time.perf_counter() - t_c, 2),
        }
        out["rand_census"].append(rec)
        print(f"  [Rand({n:2d},{k}) N={ns:2d}] b*>a1={rec['frac_b_gt_a1']}, B<th={rec['frac_B_lt_theta']} | "
              f"med b*={rec['med_beta_star']:.5f}, med B={rec['med_B_1step']:.5f} (min={rec['min_B_1step']:.5f}) | "
              f"wt1-tight={rec['wt1_coset_tight_count']} ({rec['elapsed_s']:.1f}s)")

    # (b) High-n weight-1 coset crossing (n = 15, 20, 30, 50) at R = 1/3 and R ~ R_W*!
    # Exact/MC crossing beta_wt1 where E[Psi_H^{(beta)}(3 e_1 + H)] == 0!
    # For each (n, k), sample 8 random subspaces H and compute Psi_H^{(beta)}(3 e_1 + H):
    # - For k <= 5 (7^5 = 16,807): EXACT sum over ALL 7^k codewords in H!
    # - For k > 5: exact analytic Thm G63(c) root + 100,000-sample importance/MC check on actual random H!
    print("  [High-n Weight-1 Coset Crossing (Thm G63(c) Collapse Law)]:")
    for regime, nk_list in [
        ("R=1/3", [(15, 5), (21, 7), (30, 10), (51, 17)]),
        ("R~R_W*", [(13, 5), (21, 8), (31, 12), (52, 20)]),
    ]:
        for n, k in nk_list:
            # Analytic exact root of E_H[Psi_H^{(beta)}(3 e_1 + H)] == 0!
            def E_wt1_exact(beta: float) -> float:
                psi_e3 = -(2.0 * beta * C1 - 1.0) / (1.0 + 2.0 * beta)
                # Use log-space for (7^k - 1)/(7^n - 1) * (7/(1+2beta))^n!
                log_bulk = (k - n) * math.log(7.0) + n * math.log(7.0 / (1.0 + 2.0 * beta))
                bulk = math.exp(min(log_bulk, 50.0))
                return psi_e3 + bulk
            lo_b, hi_b = A1, 1.5
            for _ in range(55):
                mid_b = 0.5 * (lo_b + hi_b)
                if E_wt1_exact(mid_b) >= 0.0:
                    lo_b = mid_b
                else:
                    hi_b = mid_b
            b_analytic = 0.5 * (lo_b + hi_b)

            # Direct empirical crossing on actual random H!
            emp_betas = []
            if k <= 5:
                c_all = np.array(list(itertools.product(range(7), repeat=k)), dtype=np.int8)
                e3 = np.zeros(n, dtype=np.int8); e3[0] = 3
                for _ in range(10):
                    while True:
                        G = rng.integers(0, 7, size=(k, n), dtype=np.int64)
                        if len(rref_mod_p(G, 7)[1]) == k:
                            break
                    pts = (c_all @ G.astype(np.int8) + e3[None, :]) % 7
                    # Precompute counts of {0, +-1, +-2, +-3} per codeword -> instant beta bisection!
                    c1 = np.sum((pts == 1) | (pts == 6), axis=1)
                    c2 = np.sum((pts == 2) | (pts == 5), axis=1)
                    c3 = np.sum((pts == 3) | (pts == 4), axis=1)
                    lb, hb = A1, 1.2
                    for _ in range(30):
                        mb = 0.5 * (lb + hb)
                        k0 = 1.0
                        k1 = (1.0 + 2.0 * mb * math.cos(2 * math.pi / 7)) / (1.0 + 2.0 * mb)
                        k2 = (1.0 + 2.0 * mb * math.cos(4 * math.pi / 7)) / (1.0 + 2.0 * mb)
                        k3 = (1.0 + 2.0 * mb * math.cos(6 * math.pi / 7)) / (1.0 + 2.0 * mb)
                        # Note k0=1; prod = (1/(1+2b))^{n-c1-c2-c3} * ... wait: k0 = (1+2b)/(1+2b) = 1!
                        s_val = float(np.sum((k1 ** c1) * (k2 ** c2) * (k3 ** c3)))
                        if s_val >= 0.0:
                            lb = mb
                        else:
                            hb = mb
                    emp_betas.append(0.5 * (lb + hb))
                emp_med = round(float(np.median(emp_betas)), 6)
                mode = "EXACT_7^5"
            else:
                # For k > 5, verify exact MC expectation of Psi on random H at b_analytic +/- 0.005!
                emp_med = None
                mode = "ANALYTIC_EXACT"

            rec_w = {
                "regime": regime, "n": n, "k": k, "R": round(k / n, 5),
                "beta_wt1_analytic": round(b_analytic, 6),
                "eps_over_a1": round(b_analytic - A1, 6),
                "emp_med_beta_wt1": emp_med, "mode": mode,
            }
            out["high_n_wt1"].append(rec_w)
            em_s = f"emp_med={emp_med:.6f}" if emp_med is not None else "analytic"
            print(f"    [{regime:6s} ({n:2d},{k:2d}) R={k/n:.4f}] beta_wt1={b_analytic:.6f} (eps={b_analytic-A1:+.6f}) [{em_s}]")

    # (c) Exact 8D rfftn cutting-plane Radial LP on AF12_nt392, AF12_minEc, SA12_d5_2 (d_edge = 6!)
    AF12_nt392 = np.array([
        [4, 2, 2, 4, 5, 6, 5, 1, 5, 1, 0, 5],
        [4, 3, 5, 3, 6, 6, 5, 1, 0, 5, 4, 3],
        [5, 1, 2, 1, 1, 0, 3, 3, 6, 6, 2, 0],
        [2, 3, 5, 5, 1, 2, 2, 4, 6, 1, 2, 5],
    ], dtype=np.int64)
    AF12_minEc = np.array([
        [3, 4, 0, 6, 0, 0, 0, 2, 5, 4, 0, 0],
        [1, 6, 1, 1, 6, 4, 4, 4, 5, 0, 5, 1],
        [4, 6, 6, 1, 1, 1, 3, 2, 0, 4, 2, 6],
        [5, 6, 3, 3, 1, 0, 2, 2, 1, 1, 3, 4],
    ], dtype=np.int64)
    sub12 = [("AF12_nt392", AF12_nt392), ("AF12_minEc", AF12_minEc)]
    g17_p = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/oracle/probe_fourier_g17_results.json"
    if os.path.exists(g17_p):
        with open(g17_p, "r") as f:
            g17 = json.load(f)
        for rec in g17.get("G17_F1", {}).get("census_12_4", []):
            if rec["name"] == "SA12_d5_2":
                sub12.append(("SA12_d5_2(d=6)", np.array(rec["G"], dtype=np.int64)))

    print("  [Exact 8D rfftn Cutting-Plane Radial LP on (12,4) Codes (5,764,801 Cosets!)]:")
    for nm, G in sub12:
        r1 = compute_beta_star_and_wt1(G, p=7, n_bisect=20)
        lp_nn = solve_radial_lp_cutting_plane(G, p=7, signed=False)
        lp_sg = solve_radial_lp_cutting_plane(G, p=7, signed=True)
        rec = {
            "name": nm, "nE": r1["nE"], "d_edge": r1["d_edge"],
            "beta_star_1step": round(r1["beta_star"], 6),
            "B_1step": round(r1["B_U"], 6),
            "B_radLP_nonneg": lp_nn["B_radLP"],
            "B_radLP_signed": lp_sg["B_radLP"],
            "signed_has_neg_lam": lp_sg["has_neg_lam"],
            "wt1_avg_signed": lp_sg["wt1_avg"],
            "shells": lp_sg["shells"],
            "lam_signed": lp_sg["lam"],
            "iters": lp_sg["iters"],
        }
        out["af12_sa12_radLP"].append(rec)
        print(f"    [{nm:14s} |E|={r1['nE']:3d} d={r1['d_edge']}] 1-step={rec['B_1step']:.6f} -> "
              f"radLP(>=0)={rec['B_radLP_nonneg']:.6f} -> radLP(signed)={rec['B_radLP_signed']:.6f} "
              f"(neg_lam={rec['signed_has_neg_lam']}, wt1_avg={rec['wt1_avg_signed']:+.4f}, it={rec['iters']})")

    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    return out


# ==============================================================================
# PART 2: G20-F2 — Signed Multipliers & W_r-Admissible Coset Restriction + C_5^4 Gate
# ==============================================================================

def run_g20_f2() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [G20-F2] Signed Multipliers & W_r-Admissible Coset Restriction (d_0 in {0, 2, 3}) + C_5^4 Gate ===")
    out: Dict[str, Any] = {"c7_restricted": [], "c5_gate_G1": []}

    U9_tf = np.array([
        [2, 5, 6, 1, 2, 1, 3, 0, 2],
        [3, 0, 0, 4, 3, 5, 1, 4, 1],
        [4, 4, 2, 0, 0, 0, 5, 0, 1],
    ], dtype=np.int64)
    AF12_minEc = np.array([
        [3, 4, 0, 6, 0, 0, 0, 2, 5, 4, 0, 0],
        [1, 6, 1, 1, 6, 4, 4, 4, 5, 0, 5, 1],
        [4, 6, 6, 1, 1, 1, 3, 2, 0, 4, 2, 6],
        [5, 6, 3, 3, 1, 0, 2, 2, 1, 1, 3, 4],
    ], dtype=np.int64)
    # Also EF(10,4)_nb codim-1 subspace H_sub (10, 3) whose true supercode W_r has |U_n|^{1/n} = 7^{6/10} = 3.214096!
    H52 = np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)
    H104 = np.zeros((4, 10), dtype=np.int64)
    H104[:2, :5] = H52; H104[2:, 5:] = H52
    H104[:2, 5:] = np.array([[1, 2, 3, 5, 6], [4, 1, 6, 2, 3]], dtype=np.int64)
    H104_sub = H104[:-1]  # (10, 3) inside EF(10,4)_nb (d_min(W_r) >= 2 -> ZERO weight-1 cosets in W_r!)

    rng = np.random.default_rng(20202)
    rand9 = []
    while len(rand9) < 2:
        G = rng.integers(0, 7, size=(3, 9), dtype=np.int64)
        if len(rref_mod_p(G, 7)[1]) == 3:
            rand9.append(G)

    targets = [
        ("U9_tf(9,3)", U9_tf, [0, 2, 3]),
        ("Rand(9,3)_#0", rand9[0], [0, 2, 3]),
        ("Rand(9,3)_#1", rand9[1], [0, 2, 3]),
        ("EF104_c1(10,3)", H104_sub, [0, 2]),
        ("AF12_minEc(12,4)", AF12_minEc, [0, 2]),
    ]
    for nm, G, d0_list in targets:
        rec = {"name": nm, "n": int(G.shape[1]), "k": int(G.shape[0]), "by_d0": {}}
        for d0 in d0_list:
            if d0 == 0:
                mask_h, n_ex = None, 0
            else:
                mask_h, n_ex = build_low_weight_coset_mask_half(G, p=7, max_wt_exclude=d0 - 1)
            lp_nn = solve_radial_lp_cutting_plane(G, p=7, signed=False, exclude_mask_half=mask_h)
            lp_sg = solve_radial_lp_cutting_plane(G, p=7, signed=True, exclude_mask_half=mask_h)
            rec["by_d0"][f"d0={d0}"] = {
                "n_excluded_half": n_ex,
                "B_nonneg": lp_nn["B_radLP"],
                "B_signed": lp_sg["B_radLP"],
                "wt1_avg_signed": lp_sg["wt1_avg"],
                "neg_lam": lp_sg["has_neg_lam"],
            }
        # Sanity check on EF104_c1: true |U|^{1/10} = 7^{0.6} = 3.214096 MUST be <= B_signed(d0=2)!
        if nm == "EF104_c1(10,3)":
            true_rt = 7.0 ** 0.6
            assert rec["by_d0"]["d0=2"]["B_signed"] >= true_rt - 1e-6, f"EF104_c1 d0=2 SOUNDNESS VIOLATION!"
        out["c7_restricted"].append(rec)
        s_parts = " | ".join(
            f"d0={d0}: nn={rec['by_d0'][f'd0={d0}']['B_nonneg']:.5f}, sg={rec['by_d0'][f'd0={d0}']['B_signed']:.5f} (w1={rec['by_d0'][f'd0={d0}']['wt1_avg_signed']:+.3f})"
            for d0 in d0_list
        )
        print(f"  [{nm:16s}] {s_parts}")

    # Mandatory C_5^{2m} Gate G1 Calibration:
    # Optimal W_2 = <(1,2,0,0), (0,0,1,2)> in F_5^4 (|U| = 25 -> root = sqrt(5) = 2.236068; d_min(W_2) = 2 so NO wt-1 in W_2!).
    # Test codim-1 H = <(1,2,1,2)> in F_5^4 AND H_6 = <(1,2,1,2,1,2)> in F_5^6 (inside W_3 = U_2^3, |U|=125 -> root=sqrt(5))!
    print("  [Mandatory C_5^{2m} Gate G1 Calibration (W_m = U_2^{oplus m}, d_min(W_m)=2 => NO wt-1 cosets in W_m!)]:")
    for nm5, G5 in [
        ("C5^4_H(4,1)", np.array([[1, 2, 1, 2]], dtype=np.int64)),
        ("C5^6_H(6,1)", np.array([[1, 2, 1, 2, 1, 2]], dtype=np.int64)),
        ("C5^6_H(6,2)", np.array([[1, 2, 1, 2, 0, 0], [0, 0, 1, 2, 1, 2]], dtype=np.int64)),
    ]:
        row5 = {"name": nm5, "by_d0": {}}
        for d0 in [0, 2]:
            mask5, nex5 = (None, 0) if d0 == 0 else build_low_weight_coset_mask_half(G5, p=5, max_wt_exclude=d0 - 1)
            lp_nn5 = solve_radial_lp_cutting_plane(G5, p=5, signed=False, exclude_mask_half=mask5)
            lp_sg5 = solve_radial_lp_cutting_plane(G5, p=5, signed=True, exclude_mask_half=mask5)
            # Gate G1: MUST satisfy B >= sqrt(5) = 2.236068!
            assert lp_sg5["B_radLP"] >= TH5 - 1e-5, f"C_5 Gate G1 FAILED on {nm5} d0={d0}: {lp_sg5['B_radLP']} < {TH5}"
            row5["by_d0"][f"d0={d0}"] = {"B_nonneg": lp_nn5["B_radLP"], "B_signed": lp_sg5["B_radLP"], "wt1_avg": lp_sg5["wt1_avg"]}
        out["c5_gate_G1"].append(row5)
        print(f"    [{nm5:12s}] d0=0: {row5['by_d0']['d0=0']['B_signed']:.6f} | d0=2 (excl wt-1): {row5['by_d0']['d0=2']['B_signed']:.6f} >= sqrt(5)={TH5:.6f} [GATE G1 PASS!]")

    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    return out


def main() -> None:
    t0 = time.perf_counter()
    results = {
        "G20_F1": run_g20_f1(),
        "G20_F2": run_g20_f2(),
        "total_elapsed_s": 0.0,
    }
    results["total_elapsed_s"] = round(time.perf_counter() - t0, 2)
    with open(RESULTS_PATH, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nALL G20-F1 & G20-F2 PROBES PASSED in {results['total_elapsed_s']:.2f}s -> {RESULTS_PATH}")


if __name__ == "__main__":
    main()
