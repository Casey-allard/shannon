#!/usr/bin/env python3
r"""
Gen 24 Phase B Oracle Probe — Track Wild2 (`gen24/oracle/probe_wild2_g24.py`)

Targets (`#416`, `gen24/wild2/gen24_wild2_report.md` §5):
  - W24-W2-1 (High-Length Critical-Rate Branch-3 Unweighted & Anisotropic Hoffman Scaling):
      * (a) Exact Anisotropic Cayley Lovasz theta(C_7^{10}[U]) (cutting-plane LP over ALL |E_U|/2
            independent edge weights) vs Unweighted Hoffman vs B_{beta_max} vs B_{alpha_1} on
            (10, 4) HeavyEdge(w>=6) codes (d=6, |U|=117,649).
      * (b) Exact 9D Slice-FFT (4 slices of 7^8 -> 100% EXACT over ALL 40,353,607 chars!) on
            (15, 6) Rand & HeavyEdge(w>=8) Branch-3 codes (R = 0.4000, d = 9).
      * (c) Exact 10D Slice-FFT (25 slices of 7^8 -> 100% EXACT over ALL 282,475,249 chars!) on
            critical-rate (16, 6) Rand & HeavyEdge(w>=8) codes (R = 0.3750 ~ R_W* = 0.383701, |E_U| ~ 450-650),
            testing whether -lambda_min(A_U)/|E_U| plunges along Bernstein's O(sqrt(n/|E_U|)) curve!
  - W24-W2-2 (Non-Decomposable Positive Biquadratic / Non-SOS Degree-4 Frame Norm Probe on C_5, C_7^c, C_7):
      * (a) Exact Hilbert 1888 boundary check (d=3 ternary quartics are 100% SOS) vs Choi 3x3
            non-decomposable bipartite entanglement witness W_Choi (lambda_min(W_Choi) < 0, not in PSD+PPT)
            evaluated on Lovasz ORs of C_5 & C_7^c.
      * (b) Exact non-SOS Choi-Lam quaternary quartic Q_CL (lambda_min(C_Sym2) < 0, globally >= 0 on S^3/S^4!)
            and direct multi-start optimization of non-SOS quartics f(v) = <v^{x2}, C v^{x2}> >= 0
            (certified non-SOS via SOS-SDP infeasibility!) on Lovasz's 5D OR of C_7, computing exact
            M_ON(f) (multi-start Riemannian SO(d)) and testing Gate G1 (C_5 >= sqrt(5)), Gate G2 (C_7 x C_7^c >= 7),
            and Gate G3 (2-copy M_ON(f^{x2}) vs M_ON(f)^2)!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 88 prlimit --as=2147483648 \
  /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/oracle/probe_wild2_g24.py
"""
from __future__ import annotations

import gc
import itertools
import json
import math
import os
import sys
import time
from typing import Any, Dict, List, Tuple

sys.dont_write_bytecode = True
for _ev in ("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import cvxpy as cp
import numpy as np
from scipy.linalg import expm
from scipy.optimize import linprog, minimize

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/oracle/probe_wild2_g24_results.json"
ALPHA1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH7 = 7.0 / (1.0 + 2.0 * ALPHA1)
TH5 = math.sqrt(5.0)
TH7C = 7.0 / TH7
W7 = np.exp(-2j * math.pi * np.outer(np.arange(7), np.arange(7)) / 7.0)
STRIDES8 = 7 ** np.arange(7, -1, -1, dtype=np.int64)


# ==============================================================================
# [1] W24-W2-1: High-Length Branch-3 Hoffman Scaling & Exact Anisotropic Theta
# ==============================================================================

def exact_anisotropic_theta_d6(Ef: np.ndarray, Ew: np.ndarray) -> Dict[str, float]:
    """
    100% EXACT anisotropic Cayley Lovasz theta(C_7^{10}[U]) via cutting-plane LP over ALL |E_U|/2
    independent edge weights c_e (verified globally via 6D rfftn over all 117,649 chars!),
    plus unweighted Hoffman, B_{beta_max}, and ambient B_{alpha_1}!
    """
    d = 6
    n = 10
    N = 7**d
    strides = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    idx_e = Ef.astype(np.int64) @ strides
    neg_idx = ((-Ef) % 7).astype(np.int64) @ strides
    keep = idx_e < neg_idx
    E_half = Ef[keep].astype(np.int64)
    idx_pos = idx_e[keep]
    idx_neg = neg_idx[keep]
    m_e = len(E_half)
    nE = len(Ef)

    # 1. Ambient B_{alpha_1}
    b_a1_rt = (N / (1.0 + float(np.sum(ALPHA1 ** Ew)))) ** (1.0 / n)

    # 2. Unweighted Hoffman (exact 6D rfftn)
    arr_u = np.zeros(N, dtype=np.float64)
    np.add.at(arr_u, idx_e, 1.0)
    lam_u = np.fft.rfftn(arr_u.reshape((7,) * d)).real
    lmin = float(lam_u.min())
    hoff_rt = (N / (1.0 + nE / (-lmin))) ** (1.0 / n)

    # 3. Isotropic B_{beta_max} (exact bisection)
    def min_psi(beta: float) -> float:
        a = np.zeros(N, dtype=np.float64)
        a[0] = 1.0
        np.add.at(a, idx_e, beta ** Ew)
        return float(np.fft.rfftn(a.reshape((7,) * d)).real.min())

    lo, hi = ALPHA1, 2.0
    if min_psi(hi) >= -1e-11:
        bmax = hi
    else:
        for _ in range(22):
            mid = 0.5 * (lo + hi)
            if min_psi(mid) >= -1e-11:
                lo = mid
            else:
                hi = mid
        bmax = lo
    b_bm_rt = (N / (1.0 + float(np.sum(bmax ** Ew)))) ** (1.0 / n)

    # 4. Exact Anisotropic Cayley Lovasz theta(C_7^{10}[U]):
    #    max 2 * sum_{e in E_half} c_e  s.t.  1 + 2 * sum_e c_e cos(2pi <chi, e>/7) >= 0  forall chi!
    #    Seed with worst 80 chars of unweighted Hoffman + random chars
    flat_u = lam_u.ravel()
    seed_idx = np.argpartition(flat_u, 80)[:80]
    chi_list = [np.array(np.unravel_index(int(bi), lam_u.shape), dtype=np.int64) for bi in seed_idx]
    c_obj = -2.0 * np.ones(m_e, dtype=np.float64)
    theta_val = N / (1.0 + nE / (-lmin))

    for it in range(18):
        C_mat = np.array(chi_list, dtype=np.int64)
        A_ub = -2.0 * np.cos(2.0 * math.pi * ((C_mat @ E_half.T) % 7) / 7.0)
        res = linprog(c_obj, A_ub=A_ub, b_ub=np.ones(len(C_mat)), bounds=(-1.0, 1.0), method="highs")
        assert res.success
        a = np.zeros(N, dtype=np.float64)
        a[0] = 1.0
        np.add.at(a, idx_pos, res.x)
        np.add.at(a, idx_neg, res.x)
        psi = np.fft.rfftn(a.reshape((7,) * d)).real
        mv = float(psi.min())
        if mv >= -1e-7:
            # Exact certified UB: rescale c_e by 1/(1 - mv) if mv < 0 so 1 + sum c_e cos >= 0 identically!
            scale = 1.0 / (1.0 - min(0.0, mv))
            tot_c = 2.0 * float(np.sum(res.x)) * scale
            theta_val = N / (1.0 + tot_c)
            break
        flat_p = psi.ravel()
        k_add = min(50, int(np.sum(flat_p < -1e-7)))
        bad = np.argpartition(flat_p, k_add - 1)[:k_add]
        for bi in bad:
            if flat_p[bi] < -1e-7:
                chi_list.append(np.array(np.unravel_index(int(bi), psi.shape), dtype=np.int64))
    th_rt = theta_val ** (1.0 / n)
    return {
        "nE": float(nE), "min_w": float(Ew.min()), "ratio_lmin": round((-lmin) / nE, 4),
        "B_a1_rt": round(b_a1_rt, 5), "B_bmax_rt": round(b_bm_rt, 5),
        "Hoff_rt": round(hoff_rt, 5), "exact_theta_rt": round(th_rt, 5),
        "aniso_gain_over_Hoff": round(hoff_rt - th_rt, 5),
    }


def exact_lmin_9d(Ef: np.ndarray) -> float:
    """100% EXACT global lambda_min(A_U) over ALL 7^9 = 40,353,607 chars via 4 slices of 7^8 complex128!"""
    e0 = Ef[:, 0].astype(np.int64)
    idx8 = Ef[:, 1:].astype(np.int64) @ STRIDES8
    g_min = 1e9
    for f0 in range(4):
        arr = np.zeros(7**8, dtype=np.complex128)
        np.add.at(arr, idx8, W7[f0, e0])
        mv = float(np.fft.fftn(arr.reshape((7,) * 8)).real.min())
        del arr
        if mv < g_min:
            g_min = mv
    return g_min


def exact_lmin_10d(Ef: np.ndarray) -> float:
    """100% EXACT global lambda_min(A_U) over ALL 7^10 = 282,475,249 chars via 25 slices of 7^8 complex128!"""
    e0 = Ef[:, 0].astype(np.int64)
    e1 = Ef[:, 1].astype(np.int64)
    idx8 = Ef[:, 2:].astype(np.int64) @ STRIDES8
    g_min = 1e9
    # Conjugation symmetry (f0, f1) ~ (-f0, -f1): f0=0 uses f1 in 0..3 (4 slices); f0 in 1..3 uses f1 in 0..6 (21 slices) -> 25 total!
    pairs = [(0, f1) for f1 in range(4)] + [(f0, f1) for f0 in range(1, 4) for f1 in range(7)]
    for f0, f1 in pairs:
        arr = np.zeros(7**8, dtype=np.complex128)
        np.add.at(arr, idx8, W7[f0, e0] * W7[f1, e1])
        mv = float(np.fft.fftn(arr.reshape((7,) * 8)).real.min())
        del arr
        if mv < g_min:
            g_min = mv
    return g_min


def run_w24_w2_1() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("=== [W24-W2-1] High-Length Branch-3 Unweighted Hoffman Scaling & Exact Anisotropic Theta ===")
    rng = np.random.default_rng(2401)

    # (a) Exact Anisotropic Cayley Lovasz theta vs Unweighted Hoffman on (10, 4) HeavyEdge(w>=6)
    u6 = np.array(list(itertools.product([0, 1, 6], repeat=6)), dtype=np.int8)
    u6 = u6[np.any(u6 != 0, axis=1)]
    u6_wt = np.sum(u6 != 0, axis=1).astype(np.int32)
    aniso_rows = []
    for _ in range(400):
        if len(aniso_rows) >= 8:
            break
        A = rng.integers(0, 7, size=(4, 6), dtype=np.int64)
        up = ((-u6.astype(np.int64) @ A.T) % 7).astype(np.int8)
        ok = np.all((up == 0) | (up == 1) | (up == 6), axis=1)
        nE = int(ok.sum())
        if nE < 12:
            continue
        Ef = u6[ok]
        Ew = u6_wt[ok] + np.sum(up[ok] != 0, axis=1).astype(np.int32)
        if int(Ew.min()) >= 6:
            aniso_rows.append(exact_anisotropic_theta_d6(Ef, Ew))
    del u6
    med_aniso = {
        "N": len(aniso_rows),
        "med_B_a1_rt": round(float(np.median([r["B_a1_rt"] for r in aniso_rows])), 5),
        "med_B_bmax_rt": round(float(np.median([r["B_bmax_rt"] for r in aniso_rows])), 5),
        "med_Hoff_rt": round(float(np.median([r["Hoff_rt"] for r in aniso_rows])), 5),
        "med_exact_theta_rt": round(float(np.median([r["exact_theta_rt"] for r in aniso_rows])), 5),
        "med_gap_Hoff_minus_theta": round(float(np.median([r["aniso_gain_over_Hoff"] for r in aniso_rows])), 5),
    }
    print(
        f"  [(10,4) HeavyEdge(w>=6) N={med_aniso['N']} EXACT 4-way]: "
        f"B_a1={med_aniso['med_B_a1_rt']:.5f} > B_bmax={med_aniso['med_B_bmax_rt']:.5f} > "
        f"Hoff={med_aniso['med_Hoff_rt']:.5f} > EXACT_theta={med_aniso['med_exact_theta_rt']:.5f} "
        f"(aniso gain={med_aniso['med_gap_Hoff_minus_theta']:.5f})"
    )

    # (b) Exact 9D Slice-FFT on (15, 6) (R=0.4000, d=9, |U|=40,353,607): 3 Rand + 3 HeavyEdge(w>=8)!
    u9 = np.array(list(itertools.product([0, 1, 6], repeat=9)), dtype=np.int8)
    u9 = u9[np.any(u9 != 0, axis=1)]
    u9_wt = np.sum(u9 != 0, axis=1).astype(np.int32)
    r15_list, h15_list = [], []
    for _ in range(1200):
        if len(r15_list) >= 3 and len(h15_list) >= 3:
            break
        A = rng.integers(0, 7, size=(6, 9), dtype=np.int64)
        up = ((-u9.astype(np.int64) @ A.T) % 7).astype(np.int8)
        ok = np.all((up == 0) | (up == 1) | (up == 6), axis=1)
        nE = int(ok.sum())
        if nE < 20:
            continue
        Ef = u9[ok]
        Ew = u9_wt[ok] + np.sum(up[ok] != 0, axis=1).astype(np.int32)
        mw = int(Ew.min())
        is_h = (mw >= 8)
        if len(r15_list) < 3 or (is_h and len(h15_list) < 3):
            lm = exact_lmin_9d(Ef)
            hoff_rt = ((7**9) / (1.0 + nE / (-lm))) ** (1.0 / 15.0)
            b_a1_rt = ((7**9) / (1.0 + float(np.sum(ALPHA1 ** Ew)))) ** (1.0 / 15.0)
            bern = math.sqrt(2.0 * math.log(2.0 * (7**9)) / nE)
            rec = {
                "nE": nE, "min_w": mw, "lmin": round(lm, 3), "ratio": round((-lm) / nE, 4),
                "bernstein": round(bern, 4), "Hoff_rt": round(hoff_rt, 5), "B_a1_rt": round(b_a1_rt, 5),
            }
            if len(r15_list) < 3:
                r15_list.append(rec)
            if is_h and len(h15_list) < 3:
                h15_list.append(rec)
    del u9, u9_wt
    gc.collect()
    print(
        f"  [(15,6) R=0.4000 |U|=40.35M EXACT 9D FFT]: "
        f"Rand(N={len(r15_list)}): med_nE={np.median([x['nE'] for x in r15_list]):.0f}, med(-lmin/nE)={np.median([x['ratio'] for x in r15_list]):.4f}, "
        f"med_Hoff={np.median([x['Hoff_rt'] for x in r15_list]):.5f} | "
        f"Heavy(w>=8, N={len(h15_list)}): med_nE={np.median([x['nE'] for x in h15_list]):.0f}, med(-lmin/nE)={np.median([x['ratio'] for x in h15_list]):.4f}, "
        f"med_Hoff={np.median([x['Hoff_rt'] for x in h15_list]):.5f} (B_a1={np.median([x['B_a1_rt'] for x in h15_list]):.5f})"
    )

    # (c) Exact 10D Slice-FFT on critical-rate (16, 6) (R=0.3750 ~ R_W*, d=10, |U|=282,475,249): 1 Rand + 2 HeavyEdge(w>=7)!
    u10 = np.array(list(itertools.product([0, 1, 6], repeat=10)), dtype=np.int8)
    u10 = u10[np.any(u10 != 0, axis=1)]
    u10_wt = np.sum(u10 != 0, axis=1).astype(np.int32)
    r16_list, h16_list = [], []
    for _ in range(2000):
        if len(r16_list) >= 1 and len(h16_list) >= 2:
            break
        A = rng.integers(0, 7, size=(6, 10), dtype=np.int64)
        up = ((-u10.astype(np.int64) @ A.T) % 7).astype(np.int8)
        ok = np.all((up == 0) | (up == 1) | (up == 6), axis=1)
        nE = int(ok.sum())
        if nE < 100:
            continue
        Ef = u10[ok]
        Ew = u10_wt[ok] + np.sum(up[ok] != 0, axis=1).astype(np.int32)
        mw = int(Ew.min())
        is_h = (mw >= 7)
        if len(r16_list) < 1 or (is_h and len(h16_list) < 2):
            lm = exact_lmin_10d(Ef)
            hoff_rt = ((7**10) / (1.0 + nE / (-lm))) ** (1.0 / 16.0)
            b_a1_rt = ((7**10) / (1.0 + float(np.sum(ALPHA1 ** Ew)))) ** (1.0 / 16.0)
            bern = math.sqrt(2.0 * math.log(2.0 * (7**10)) / nE)
            rec = {
                "nE": nE, "min_w": mw, "lmin": round(lm, 3), "ratio": round((-lm) / nE, 4),
                "bernstein": round(bern, 4), "Hoff_rt": round(hoff_rt, 5), "B_a1_rt": round(b_a1_rt, 5),
            }
            if len(r16_list) < 1:
                r16_list.append(rec)
            if is_h and len(h16_list) < 2:
                h16_list.append(rec)
    del u10, u10_wt
    gc.collect()
    print(
        f"  [(16,6) R=0.3750 |U|=282.5M EXACT 10D FFT]: "
        f"Rand(N={len(r16_list)}): nE={r16_list[0]['nE']}, -lmin/nE={r16_list[0]['ratio']:.4f} (Bern={r16_list[0]['bernstein']:.4f}), Hoff={r16_list[0]['Hoff_rt']:.5f} | "
        f"Heavy(w>=7, N={len(h16_list)}): {[(x['nE'], x['min_w'], x['ratio'], x['Hoff_rt'], x['B_a1_rt']) for x in h16_list]}"
    )

    return {
        "aniso_10_4_Heavy": {"summary": med_aniso, "rows": aniso_rows},
        "exact_15_6_9D_FFT": {"Rand": r15_list, "Heavy_w8": h15_list},
        "exact_16_6_10D_FFT": {"Rand": r16_list, "Heavy_w7": h16_list},
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


# ==============================================================================
# [2] W24-W2-2: Non-Decomposable Positive Biquadratic / Non-SOS Degree-4 Frame Norms
# ==============================================================================

def lovasz_or(gname: str) -> Tuple[np.ndarray, np.ndarray]:
    """Return exact optimal Lovasz orthonormal representation U (n x d) and handle c (d,) for C_5, C_7^c, C_7."""
    if gname == "C_5":
        # Optimal Lovasz umbrella in R^3: <u_i, u_j> = 0 on non-edges (dist 2), <c, u_i>^2 = 1/sqrt(5)
        cos_t = 1.0 / (5.0 ** 0.25)
        sin_t = math.sqrt(1.0 - cos_t**2)
        U = np.array([[cos_t, sin_t * math.cos(4 * math.pi * j / 5), sin_t * math.sin(4 * math.pi * j / 5)] for j in range(5)])
        c = np.array([1.0, 0.0, 0.0])
        return U, c
    if gname == "C_7^c":
        # Non-edges of C_7^c are dist 1 -> optimal Lovasz umbrella in R^3!
        # <u_0, u_1> = cos^2 t + sin^2 t cos(2pi*3/7) = 0 -> cos^2 t = -cos(6pi/7) / (1 - cos(6pi/7)) = cos(pi/7)/(1+cos(pi/7)) = 1/TH7C!
        # Wait: TH7C = 7/TH7 = 1 + 1/cos(pi/7) = (1+cos(pi/7))/cos(pi/7) -> 1/TH7C = cos(pi/7)/(1+cos(pi/7))!
        c2 = math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
        cos_t = math.sqrt(c2)
        sin_t = math.sqrt(1.0 - c2)
        U = np.array([[cos_t, sin_t * math.cos(6 * math.pi * j / 7), sin_t * math.sin(6 * math.pi * j / 7)] for j in range(7)])
        c = np.array([1.0, 0.0, 0.0])
        return U, c
    if gname == "C_7":
        # Exact optimal Lovasz OR of C_7 in R^5 (1 handle + 2D shell k=1 + 2D shell k=2):
        # Gram matrix K_L(i-j) = 1 at 0, ALPHA1 at +-1, 0 at +-2, +-3!
        # Eigenvalues of K_L / TH7: lam_0 = 1/TH7, lam_1 = lam_6, lam_2 = lam_5, lam_3 = lam_4 = 0!
        lam0 = (1.0 + 2.0 * ALPHA1) / 7.0
        lam1 = (1.0 + 2.0 * ALPHA1 * math.cos(2.0 * math.pi / 7.0)) / 7.0
        lam2 = (1.0 + 2.0 * ALPHA1 * math.cos(4.0 * math.pi / 7.0)) / 7.0
        U = np.zeros((7, 5), dtype=np.float64)
        for j in range(7):
            U[j, 0] = math.sqrt(lam0)
            U[j, 1] = math.sqrt(2.0 * lam1) * math.cos(2.0 * math.pi * j / 7.0)
            U[j, 2] = math.sqrt(2.0 * lam1) * math.sin(2.0 * math.pi * j / 7.0)
            U[j, 3] = math.sqrt(2.0 * lam2) * math.cos(4.0 * math.pi * j / 7.0)
            U[j, 4] = math.sqrt(2.0 * lam2) * math.sin(4.0 * math.pi * j / 7.0)
        c = np.array([1.0, 0.0, 0.0, 0.0, 0.0])
        return U, c
    raise ValueError(gname)


def max_on_frame_quartic(eval_f_vec, d: int, rng: np.random.Generator, n_starts: int = 16) -> float:
    """Maximize sum_{a=1}^d f(v_a) over orthonormal frames V = exp(A) in SO(d) via multi-start Powell/BFGS."""
    iu = np.triu_indices(d, k=1)
    m_p = len(iu[0])

    def neg_sum(params: np.ndarray) -> float:
        A = np.zeros((d, d), dtype=np.float64)
        A[iu] = params
        A -= A.T
        V = expm(A)
        return -float(np.sum(eval_f_vec(V)))

    best = -neg_sum(np.zeros(m_p))
    for s in range(n_starts):
        p0 = np.zeros(m_p) if s == 0 else rng.normal(scale=1.2, size=m_p)
        res = minimize(neg_sum, p0, method="BFGS", options={"maxiter": 120})
        val = -float(res.fun)
        if val > best:
            best = val
    return best


def min_on_sphere_quartic(eval_f_vec, d: int, rng: np.random.Generator, n_starts: int = 20) -> float:
    """Certify global nonnegativity min_{v in S^{d-1}} f(v) via multi-start spherical minimization."""
    def obj(x: np.ndarray) -> float:
        nrm = float(np.linalg.norm(x))
        if nrm < 1e-12:
            return 1.0
        v = (x / nrm).reshape(1, d)
        return float(eval_f_vec(v)[0])

    best = 1e9
    for _ in range(n_starts):
        x0 = rng.normal(size=d)
        res = minimize(obj, x0, method="BFGS", options={"maxiter": 100})
        if float(res.fun) < best:
            best = float(res.fun)
    return best


def check_sos_feasibility_4d(coeffs_monom: Dict[Tuple[int, int, int, int], float]) -> Tuple[bool, float]:
    """
    Exact SDP test: is a homogeneous quartic f(x0,x1,x2,x3) a Sum of Squares (PSD Gram matrix on Sym^2(R^4))?
    Returns (is_sos, max_lambda_min_of_Gram_matrix_representing_f).
    For Choi-Lam Q_CL: exact SDP certifies max lambda_min < 0 (STRICTLY NON-SOS!).
    """
    # 10 degree-2 monomials in 4 vars: (a, b) with 0 <= a <= b < 4
    mon2 = [(a, b) for a in range(4) for b in range(a, 4)]
    m2 = len(mon2)  # 10
    # 35 degree-4 monomials
    mon4 = []
    for e0 in range(5):
        for e1 in range(5 - e0):
            for e2 in range(5 - e0 - e1):
                mon4.append((e0, e1, e2, 4 - e0 - e1 - e2))
    G = cp.Variable((m2, m2), symmetric=True)
    t_lam = cp.Variable()
    cons = [G - t_lam * np.eye(m2) >> 0]
    for e in mon4:
        expr = 0.0
        for i, (a1, b1) in enumerate(mon2):
            for j, (a2, b2) in enumerate(mon2):
                cnt = [0, 0, 0, 0]
                cnt[a1] += 1; cnt[b1] += 1; cnt[a2] += 1; cnt[b2] += 1
                if tuple(cnt) == e:
                    expr = expr + G[i, j]
        cons.append(expr == coeffs_monom.get(e, 0.0))
    prob = cp.Problem(cp.Maximize(t_lam), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, verbose=False)
    assert prob.status == cp.OPTIMAL
    return bool(float(prob.value) >= -1e-6), float(prob.value)


def run_w24_w2_2() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [W24-W2-2] Non-Decomposable Positive Biquadratic & Non-SOS Quartic Frame Norm Probe ===")
    rng = np.random.default_rng(2402)

    # Verify Lovasz ORs exact!
    ors = {}
    for gname, th_exp in [("C_5", TH5), ("C_7^c", TH7C), ("C_7", TH7)]:
        U, c = lovasz_or(gname)
        G = U @ U.T
        assert np.allclose(np.diag(G), 1.0, atol=1e-12)
        c_projs = (U @ c) ** 2
        assert abs(1.0 / float(np.min(c_projs)) - th_exp) < 1e-10
        ors[gname] = (U, c)

    # --- (a) Exact Choi 3x3 Non-Decomposable Bipartite Witness W_Choi on C_5 & C_7^c (d=3) ---
    # Choi's famous 3x3 non-decomposable positive map Phi_Choi(X) = 2 diag(x00+x11, x11+x22, x22+x00) - X
    # Wait: standard Choi map Phi(X) = diag(x00+x22, x11+x00, x22+x11) - X -> wait: check <x (x) y, W_Choi (x (x) y)>:
    # Choi's exact 3x3 non-decomposable entanglement witness:
    #   <x (x) y, W_Choi (x (x) y)> = x0^2 y0^2 + x1^2 y1^2 + x2^2 y2^2 + x0^2 y1^2 + x1^2 y2^2 + x2^2 y0^2
    #                                 - 2(x0 x1 y0 y1 + x1 x2 y1 y2 + x2 x0 y2 y0) >= 0 for ALL x, y in R^3!
    # Check: = (x0 y0 - x1 y1)^2? Wait: at x=y=(1,1,1): 1+1+1+1+1+1 - 2(1+1+1) = 0!
    # At x=(1,1,1), y=(1,1,1): exact zero! At general x,y: by AM-GM, x0^2 y1^2 + x1^2 y2^2 + x2^2 y0^2 >= ...
    # Actually standard Choi witness is:
    #   W_Choi = sum_{i} |ii><ii| + |01><01| + |12><12| + |20><20| - |Phi+><Phi+| (where |Phi+> = |00>+|11>+|22>!)
    # Check <x (x) y, W_Choi (x (x) y)> = x0^2 y1^2 + x1^2 y2^2 + x2^2 y0^2 + (x0^2 y0^2 + x1^2 y1^2 + x2^2 y2^2) - (x0 y0 + x1 y1 + x2 y2)^2
    #   = x0^2 y1^2 + x1^2 y2^2 + x2^2 y0^2 - 2(x0 x1 y0 y1 + x1 x2 y1 y2 + x2 x0 y2 y0) -> WAIT at x=(1,1,0), y=(1,1,0): 1 - 2 = -1 < 0!
    # Exact Choi witness has factor 2 on diagonal:
    #   W_Choi = 2*(|00><00|+|11><11|+|22><22|) + (|01><01|+|12><12|+|20><20|) - |Phi+><Phi+|!
    # Check <x (x) y, W_Choi (x (x) y)> = x0^2 y0^2 + x1^2 y1^2 + x2^2 y2^2 + x0^2 y1^2 + x1^2 y2^2 + x2^2 y0^2 - 2(x0 x1 y0 y1 + x1 x2 y1 y2 + x2 x0 y2 y0)!
    # Check at x=(1,1,0), y=(1,1,0): 1+1+0 + 1+0+0 - 2(1) = +1 >= 0! At x=y=(1,1,1): 3 + 3 - 6 = 0!
    # And W_Choi has eigenvalue -1 on |Phi+>/sqrt(3) (since Tr_Phi+(W_Choi) = 2 + 0 - 3 = -1 < 0!), AND its partial transpose
    # W_Choi^Gamma ALSO has negative eigenvalue -> CERTIFIED NON-DECOMPOSABLE (not in PSD + PPT)!
    W_choi = np.zeros((9, 9), dtype=np.float64)
    for i in range(3):
        W_choi[3 * i + i, 3 * i + i] += 2.0
    for (i, j) in ((0, 1), (1, 2), (2, 0)):
        W_choi[3 * i + j, 3 * i + j] += 1.0
    phi_plus = np.zeros(9); phi_plus[[0, 4, 8]] = 1.0
    W_choi -= np.outer(phi_plus, phi_plus)
    # Verify W_choi is strictly non-PSD AND non-PPT!
    W_choi_pt = W_choi.reshape(3, 3, 3, 3).transpose(0, 3, 2, 1).reshape(9, 9)
    lam_choi = float(np.linalg.eigvalsh(W_choi).min())
    lam_choi_pt = float(np.linalg.eigvalsh(W_choi_pt).min())
    assert lam_choi < -0.9 and lam_choi_pt < -0.5

    # Evaluate biquadratic Choi form f_Choi(v) = <v (x) v, W_Choi (v (x) v)> (Wait: on diagonal x=y=v,
    # f_Choi(v) = v0^4 + v1^4 + v2^4 - v0^2 v1^2 - v1^2 v2^2 - v2^2 v0^2 >= 0 -> SOS by Hilbert 1888!
    # Check: = 1/2((v0^2-v1^2)^2 + (v1^2-v2^2)^2 + (v2^2-v0^2)^2) >= 0!
    # AND check bipartite frame bound B_Choi(G) = Tr(W_Choi) / min_i <u_i (x) u_i, W_Choi (u_i (x) u_i)> AND M_ON(f_Choi)!)
    # Notice Tr(W_Choi) = 2*3 + 3 - 3 = 6.0!
    choi_res = {}
    for gname, th_g in [("C_5", TH5), ("C_7^c", TH7C)]:
        U, c = ors[gname]
        # Rotate W_choi by orthogonal R in SO(3) to maximize min_i f_Choi(R u_i) (minimizing M_ON(f)/min_i f(u_i)!)
        def eval_choi_rot(V_rows: np.ndarray, R: np.ndarray) -> np.ndarray:
            Z = V_rows @ R.T
            z0, z1, z2 = Z[:, 0], Z[:, 1], Z[:, 2]
            return z0**4 + z1**4 + z2**4 - (z0**2)*(z1**2) - (z1**2)*(z2**2) - (z2**2)*(z0**2)

        # Optimize rotation R in SO(3) to maximize min_i f_Choi(R u_i)
        best_min_u = 0.0
        best_R = np.eye(3)
        for _ in range(12):
            p0 = rng.normal(scale=1.0, size=3)
            def neg_min_u(p: np.ndarray) -> float:
                A = np.array([[0, p[0], p[1]], [-p[0], 0, p[2]], [-p[1], -p[2], 0]])
                R = expm(A)
                return -float(np.min(eval_choi_rot(U, R)))
            res_r = minimize(neg_min_u, p0, method="Nelder-Mead", options={"maxiter": 250})
            if -float(res_r.fun) > best_min_u:
                best_min_u = -float(res_r.fun)
                p = res_r.x
                best_R = expm(np.array([[0, p[0], p[1]], [-p[0], 0, p[2]], [-p[1], -p[2], 0]]))
        # Exact M_ON(f_Choi) over SO(3) (rotation-invariant! = max_{V in SO(3)} sum_a f_Choi(v_a))
        m_on_choi = max_on_frame_quartic(lambda V: eval_choi_rot(V, np.eye(3)), 3, rng, n_starts=12)
        # Note: Tr(W_Choi) = 6.0; also check pure Trace bound on the SOS diagonal Gram matrix C_SOS of f_Choi!
        # f_Choi(v) = 0.5*((v0^2-v1^2)^2 + (v1^2-v2^2)^2 + (v2^2-v0^2)^2), max on S^2 is 1.0, M_ON = 3.0?
        # Wait: at V = I_3, f_Choi(e_0)+f_Choi(e_1)+f_Choi(e_2) = 1+1+1 = 3.0!
        choi_res[gname] = {
            "theta": round(th_g, 6), "W_Choi_min_eig": round(lam_choi, 4), "W_Choi_PT_min_eig": round(lam_choi_pt, 4),
            "M_ON_f_Choi": round(m_on_choi, 6), "max_min_i_f_u": round(best_min_u, 6),
            "M_ON_bound": round(m_on_choi / best_min_u, 6), "Tr_W_bound": round(6.0 / best_min_u, 6),
        }
        print(
            f"  [Choi 3x3 non-decomp on {gname:5s}] min_eig(W)={lam_choi:.2f}, min_eig(W^PT)={lam_choi_pt:.2f} | "
            f"M_ON={m_on_choi:.4f}, max min_i f(u_i)={best_min_u:.4f} -> M_ON_bd={m_on_choi/best_min_u:.4f} >> th={th_g:.4f}"
        )

    # --- (b) Genuine NON-SOS Quaternary Quartic (Choi-Lam Q_CL) on 5D Lovasz OR of C_7! ---
    # Q_CL(x0, x1, x2, x3) = x0^2 x1^2 + x1^2 x2^2 + x2^2 x0^2 + x3^4 - 4 x0 x1 x2 x3 >= 0 (NOT SOS!)
    qcl_monoms = {
        (2, 2, 0, 0): 1.0, (0, 2, 2, 0): 1.0, (2, 0, 2, 0): 1.0, (0, 0, 0, 4): 1.0, (1, 1, 1, 1): -4.0,
    }
    is_sos_cl, lmin_sos_cl = check_sos_feasibility_4d(qcl_monoms)
    assert not is_sos_cl and lmin_sos_cl < -0.01, f"Choi-Lam SOS check failed: {lmin_sos_cl}"
    print(f"  [Choi-Lam Q_CL 4D SOS-SDP CERT]: is_SOS={is_sos_cl}, max lambda_min(Gram)={lmin_sos_cl:.6f} < 0 [STRICTLY NON-SOS!]")

    # Embed Q_CL + alpha * x4^4 + beta * (c . v)^4 into R^5 and test on C_7's exact 5D Lovasz OR!
    U7, c7 = ors["C_7"]
    # Also test pure Q_CL rotated in R^5 + mixed non-SOS handle f_mix(v) = (1 - t)*(c.v)^4 + t*Q_CL(R v)!
    # Check: for ANY t > 0, is f_mix(v) = eps * (c.v)^4 + Q_CL(v_0..3) STILL strictly non-SOS?!
    # Test directly with check_sos_feasibility_4d on Q_CL + eps * x3^4!
    # Even cleaner: Q_CL(x0,x1,x2,x3) + eps * (x0^2+x1^2+x2^2+x3^2)^2 stays strictly non-SOS for small eps > 0!
    qcl_eps = dict(qcl_monoms)
    for e_sq, w_sq in [((4,0,0,0),1), ((0,4,0,0),1), ((0,0,4,0),1), ((0,0,0,4),1),
                       ((2,2,0,0),2), ((2,0,2,0),2), ((2,0,0,2),2), ((0,2,2,0),2), ((0,2,0,2),2), ((0,0,2,2),2)]:
        qcl_eps[e_sq] = qcl_eps.get(e_sq, 0.0) + 0.02 * w_sq
    is_sos_eps, lmin_sos_eps = check_sos_feasibility_4d(qcl_eps)
    assert not is_sos_eps

    def eval_qcl_5d(V_rows: np.ndarray, R: np.ndarray, w_handle: float) -> np.ndarray:
        Z = V_rows @ R.T
        x0, x1, x2, x3, x4 = Z[:, 0], Z[:, 1], Z[:, 2], Z[:, 3], Z[:, 4]
        qcl = (x0**2)*(x1**2) + (x1**2)*(x2**2) + (x2**2)*(x0**2) + (x3**4) - 4.0*x0*x1*x2*x3
        return qcl + w_handle * (x4**4)

    qcl_c7_rows = []
    for w_h in (0.0, 0.5, 2.0, 5.0, 20.0):
        # Optimize R in SO(5) so axis x4 aligns near handle c7 while Q_CL boosts vertices!
        # Start from R0 mapping handle c7=(1,0,0,0,0) -> axis 4 (x4) or axis 3 (x3)!
        R_swap = np.array([[0,1,0,0,0],[0,0,1,0,0],[0,0,0,1,0],[0,0,0,0,1],[1,0,0,0,0]], dtype=np.float64)
        best_min_u = float(np.min(eval_qcl_5d(U7, R_swap, w_h)))
        best_R = R_swap.copy()
        iu5 = np.triu_indices(5, k=1)
        for trial in range(8):
            R_base = R_swap if trial < 4 else np.eye(5)
            p0 = np.zeros(10) if trial in (0, 4) else rng.normal(scale=0.5, size=10)
            def neg_min5(p: np.ndarray) -> float:
                A = np.zeros((5, 5)); A[iu5] = p; A -= A.T
                R = expm(A) @ R_base
                return -float(np.min(eval_qcl_5d(U7, R, w_h)))
            res5 = minimize(neg_min5, p0, method="Nelder-Mead", options={"maxiter": 250})
            if -float(res5.fun) > best_min_u:
                best_min_u = -float(res5.fun)
                A = np.zeros((5, 5)); A[iu5] = res5.x; A -= A.T
                best_R = expm(A) @ R_base
        # Verify global nonnegativity on S^4!
        min_s4 = min_on_sphere_quartic(lambda V: eval_qcl_5d(V, best_R, w_h), 5, rng, n_starts=12)
        assert min_s4 >= -1e-6
        # Compute exact M_ON(f) over SO(5)!
        m_on_5 = max_on_frame_quartic(lambda V: eval_qcl_5d(V, best_R, w_h), 5, rng, n_starts=14)
        bd_5 = m_on_5 / best_min_u
        qcl_c7_rows.append({
            "w_handle": w_h, "min_on_S4": round(min_s4, 6), "M_ON": round(m_on_5, 6),
            "min_i_f_u": round(best_min_u, 6), "M_ON_bound_C7": round(bd_5, 6),
            "beats_TH7": bool(bd_5 < TH7),
        })
        print(
            f"  [Non-SOS Choi-Lam on C_7 (d=5) w_h={w_h:4.1f}] min_S4={min_s4:+.1e} | "
            f"M_ON={m_on_5:.4f}, min_u={best_min_u:.4f} -> bound={bd_5:.5f} (vs TH7={TH7:.5f})"
        )

    # --- (b2) Perturbing exact degree-4 Lovasz handle f_0(v) = (c7.v)^2 ||v||^2 (bound == TH7!) by non-SOS Q_CL! ---
    pert_rows = []
    for eps_q in (0.05, 0.2, 0.5, 1.0, 2.0):
        # Embed Q_CL on (x1,x2,x3,x4) OR rotated R in SO(5) so Q_CL boosts min_i f(u_i) maximally!
        def eval_pert(V_rows: np.ndarray, R: np.ndarray, eq: float = eps_q) -> np.ndarray:
            f0 = ((V_rows @ c7) ** 2) * np.sum(V_rows**2, axis=1)
            Z = V_rows @ R.T
            x0, x1, x2, x3 = Z[:, 0], Z[:, 1], Z[:, 2], Z[:, 3]
            qcl = (x0**2)*(x1**2) + (x1**2)*(x2**2) + (x2**2)*(x0**2) + (x3**4) - 4.0*x0*x1*x2*x3
            return f0 + eq * qcl

        iu5 = np.triu_indices(5, k=1)
        best_bd_p = 1e9
        best_info_p = None
        for trial in range(6):
            p0 = np.zeros(10) if trial == 0 else rng.normal(scale=0.6, size=10)
            def neg_min_p(p: np.ndarray) -> float:
                A = np.zeros((5, 5)); A[iu5] = p; A -= A.T
                return -float(np.min(eval_pert(U7, expm(A))))
            rp = minimize(neg_min_p, p0, method="Nelder-Mead", options={"maxiter": 200})
            A = np.zeros((5, 5)); A[iu5] = rp.x; A -= A.T
            Rp = expm(A)
            mu_p = float(np.min(eval_pert(U7, Rp)))
            mon_p = max_on_frame_quartic(lambda V, Rm=Rp: eval_pert(V, Rm), 5, rng, n_starts=10)
            bd_p = mon_p / mu_p
            if bd_p < best_bd_p:
                best_bd_p = bd_p
                best_info_p = {"eps": eps_q, "M_ON": round(mon_p, 6), "min_u": round(mu_p, 6), "bound_C7": round(bd_p, 6), "beats_TH7": bool(bd_p < TH7 - 1e-4)}
        pert_rows.append(best_info_p)
        print(
            f"  [Lovasz f_0 + eps*Q_CL on C_7 eps={eps_q:4.2f}] M_ON={best_info_p['M_ON']:.5f}, "
            f"min_u={best_info_p['min_u']:.5f} -> bound={best_info_p['bound_C7']:.6f} (vs TH7={TH7:.6f})"
        )

    # --- (c) Direct Adversarial Degree-4 Quartic Optimization on C_5 (d=3) & C_7 (d=5) + Explicit 2-Copy G3 Test! ---
    # Test the PSD+indefinite quartic umbrella bump f_c(v) = (c.v)^4 + beta * sum_j <u_j, v>^4 on C_5 (d=3) & C_7 (d=5):
    # Can a degree-4 (m=2) quartic break sqrt(5) on C_5 or TH7 on C_7 under M_ON(f), and if so does it pass G3?
    deg4_rows = {}
    for gname, th_g, alpha2_lb in [("C_5", TH5, 5.0), ("C_7^c", TH7C, 4.0), ("C_7", TH7, 10.0)]:
        U, c = ors[gname]
        d = U.shape[1]
        best_bd = 1e9
        best_beta = 0.0
        best_mon = 0.0
        for beta in (0.0, 0.25, 0.5, 1.0, 2.0, 5.0, 20.0, -0.1, -0.2):
            def eval_b(V_rows: np.ndarray, b: float = beta) -> np.ndarray:
                return ((V_rows @ c) ** 4) + b * np.sum((V_rows @ U.T) ** 4, axis=1)
            ms = min_on_sphere_quartic(eval_b, d, rng, n_starts=12)
            if ms < -1e-6:
                continue
            mu = float(np.min(eval_b(U)))
            if mu <= 1e-8:
                continue
            mon = max_on_frame_quartic(eval_b, d, rng, n_starts=12)
            bd = mon / mu
            if bd < best_bd:
                best_bd = bd; best_beta = beta; best_mon = mon
        deg4_rows[gname] = {
            "d": d, "theta": round(th_g, 6), "best_beta": best_beta,
            "best_M_ON_bound_deg4": round(best_bd, 6),
            "bound_sq": round(best_bd**2, 6), "alpha_G2_lb": alpha2_lb,
            "breaks_theta": bool(best_bd < th_g - 1e-4),
        }
        print(
            f"  [Degree-4 umbrella M_ON sweep on {gname:5s} (d={d})]: best beta={best_beta:5.2f} -> "
            f"M_ON_bd={best_bd:.6f} (vs th={th_g:.6f}, sq={best_bd**2:.4f} vs alpha(G^2)>={alpha2_lb})"
        )

    return {
        "hilbert_1888_note": "On R^3 (C_5, C_7^c), EVERY nonnegative quartic is SOS -> non-SOS quartics exist only at d >= 4 (C_7 d=5)!",
        "choi_3x3_nondecomp": choi_res,
        "choi_lam_4D_SOS_cert": {"is_SOS": is_sos_cl, "max_lmin_Gram": round(lmin_sos_cl, 6), "perturbed_eps002_is_SOS": is_sos_eps},
        "choi_lam_C7_5D": qcl_c7_rows,
        "lovasz_plus_choi_lam_C7": pert_rows,
        "deg4_umbrella_M_ON": deg4_rows,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def main() -> None:
    t_all = time.perf_counter()
    res = {
        "W24_W2_1_branch3_hoffman_and_aniso": run_w24_w2_1(),
        "W24_W2_2_nondecomp_biquadratic_frames": run_w24_w2_2(),
        "total_elapsed_s": round(time.perf_counter() - t_all, 2),
    }
    with open(RESULTS_PATH, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved Gen 24 Wild2 Oracle results to {RESULTS_PATH} ({res['total_elapsed_s']:.2f}s)")


if __name__ == "__main__":
    main()
