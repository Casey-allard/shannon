#!/usr/bin/env python3
"""
probe_fourier_field.py — Gen 1 Phase B Numerical Probe for `@theorist-fourier`
Tests Conjectures C1, C2, C3, C4 across:
  S1..S5, S5_lin, S5 x S5, fiber-twisted S5 wr S5 (3 seeds + analytic k-fold limit),
  S10 (exact over all 7^10 points via block-DGEMM!), plus calibration sets C5^2 & C7 x C7_compl.

Compute hygiene: single-threaded, memory-capped (<= 2GB), <= 90s.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from typing import Any, Dict, List, Tuple

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lab_harness as lh

# Exact C7 Galois conjugates of c1 = 1 / (2 cos(pi/7))
C1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
C2 = -1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))
C3 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
GAMMA1 = lh.C7_W1  # 2 cos(pi/7) - 1
GAMMA2 = lh.C7_W2  # 1 - gamma1^2
THETA7 = lh.THETA_C7_EXACT


def phi_1d_c7(c: float) -> np.ndarray:
    v = np.zeros(7, dtype=np.float64)
    v[0] = 1.0
    v[1] = c
    v[6] = c
    return v


def phi_nd_c7(d: int, c: float) -> np.ndarray:
    v = phi_1d_c7(c)
    out = v
    for _ in range(d - 1):
        out = np.multiply.outer(out, v)
    return out


def convolve_zn(ind: np.ndarray, kernel: np.ndarray) -> np.ndarray:
    return np.fft.ifftn(np.fft.fftn(ind) * np.fft.fftn(kernel)).real


def exact_field_metrics_small(name: str, pts: np.ndarray) -> Dict[str, Any]:
    """Exact C1, C2, C3 metrics for S subset C_7^d (d <= 5)."""
    m, d = pts.shape
    N_space = 7 ** d
    ind = lh.indicator_tensor_zn(pts, 7)
    rho_d = m / (THETA7 ** d)

    # Exact Galois conjugate fields g^(1), g^(2), g^(3)
    g1 = convolve_zn(ind, phi_nd_c7(d, C1))
    g2 = convolve_zn(ind, phi_nd_c7(d, C2))
    g3 = convolve_zn(ind, phi_nd_c7(d, C3))
    # Clamp tiny floating-point noise on g1 >= 0
    g1 = np.maximum(g1, 0.0)

    # Verify g1 == 1 on S and Galois norm in Z_{>=1} off S
    on_S = ind > 0.5
    off_S = ~on_S
    assert np.max(np.abs(g1[on_S] - 1.0)) < 1e-12
    norms_off = np.abs((g1[off_S] - 1.0) * (g2[off_S] - 1.0) * (g3[off_S] - 1.0))
    norm_int_err = float(np.max(np.abs(norms_off - np.round(norms_off))))
    min_norm_off = float(np.min(norms_off))
    assert norm_int_err < 1e-7 and min_norm_off > 0.999999

    # C1: KL and Renyi-q dispersion
    mean_g = float(np.mean(g1))
    assert abs(mean_g - rho_d) < 1e-12
    g_tilde = g1 / rho_d
    pos = g_tilde > 1e-15
    kl = float(np.mean(g_tilde[pos] * np.log(g_tilde[pos])))
    kappa_kl = kl / d
    kappa_q = {}
    for q in (0.5, 2.0, 3.0, 4.0):
        eq = float(np.mean(g1 ** q))
        kappa_q[str(q)] = math.log(eq / (rho_d ** q)) / d

    # C2: Galois conjugate log-norms
    mu_ell = []
    nu_ell = []
    for gl in (g1, g2, g3):
        diff = np.abs(gl - 1.0)
        mu_ell.append(math.log(float(np.mean(diff))) / d)
        nu_ell.append(float(np.mean(np.log(diff[off_S]))) / d)
    min_gap_g1 = float(np.min(np.abs(g1[off_S] - 1.0)))

    # C3: Cubic non-tiling moment Q3, MGF, and Boundary-Contact Law
    Q3 = float(np.mean(g1 * ((g1 - 1.0) ** 2)))

    # Active-mode spectral measure nu_A for exact MGF and n0_bar
    f_hat = np.fft.fftn(ind)
    p2 = np.abs(f_hat) ** 2
    w1d = np.array([1.0, GAMMA1, GAMMA2, 0.0, 0.0, GAMMA2, GAMMA1], dtype=np.float64)
    w_nd = w1d
    for _ in range(d - 1):
        w_nd = np.multiply.outer(w_nd, w1d)
    # Weight matrix for Hamming weight w(omega)
    grid = np.indices((7,) * d)
    wt = np.sum(grid != 0, axis=0)
    nu_unnorm = w_nd * p2
    nu_unnorm[(0,) * d] = 0.0
    nu_sum = float(np.sum(nu_unnorm))
    nu_A = nu_unnorm / nu_sum
    n0_bar = float(np.sum(nu_A * (d - wt)))
    mgf = {str(q): float(np.sum(nu_A * (q ** wt))) for q in (0.25, 0.5, 0.75)}

    # Exact direct Boundary-Contact Delta_S and max excursion
    # For each coord j and x in S, S_+^(j)(x) = S_{x_j+2} U S_{x_j+3}
    # Compute g_{S_+^(j)}(x_{-j}) directly via (d-1)-dim convolution on slices!
    delta_sum = 0.0
    max_exc = 0.0
    phi_dm1 = phi_nd_c7(d - 1, C1) if d > 1 else np.array(1.0)
    for j in range(d):
        # Group points by x_j in 0..6
        slice_fields = []
        for t in range(7):
            sub = pts[pts[:, j] == t]
            if d == 1:
                slice_fields.append(float(len(sub)))
            else:
                sub_m = np.delete(sub, j, axis=1)
                slice_fields.append(convolve_zn(lh.indicator_tensor_zn(sub_m, 7), phi_dm1))
        for x in pts:
            t = int(x[j])
            if d == 1:
                gp = slice_fields[(t + 2) % 7] + slice_fields[(t + 3) % 7]
                gm = slice_fields[(t - 2) % 7] + slice_fields[(t - 3) % 7]
            else:
                idx = tuple(int(x[k]) for k in range(d) if k != j)
                gp = float(slice_fields[(t + 2) % 7][idx] + slice_fields[(t + 3) % 7][idx])
                gm = float(slice_fields[(t - 2) % 7][idx] + slice_fields[(t - 3) % 7][idx])
            delta_sum += (gp + gm)
            if gp > max_exc:
                max_exc = gp
            if gm > max_exc:
                max_exc = gm

    delta_bar = delta_sum / (d * m)
    thm3_rhs = THETA7 * (rho_d + (1.0 - rho_d) * (n0_bar / d))
    thm3_err = abs((1.0 + delta_bar) - thm3_rhs)
    assert thm3_err < 1e-12, f"Theorem 3(2) mismatch on {name}: {thm3_err}"

    return {
        "name": name,
        "d": d,
        "size": m,
        "rho_d": rho_d,
        "log_theta_over_rate": math.log(1.0 / rho_d) / d,
        "kappa_KL": kappa_kl,
        "kappa_q": kappa_q,
        "mu_ell": mu_ell,
        "nu_ell": nu_ell,
        "sum_nu_ell": sum(nu_ell),
        "min_gap_g1": min_gap_g1,
        "Q3": Q3,
        "n0_bar_over_d": n0_bar / d,
        "delta_bar": delta_bar,
        "max_excursion": max_exc,
        "thm3_err": thm3_err,
        "mgf": mgf,
    }


def calibration_metrics(wits: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Calibration on C5^2 (5) and C7 x C7_compl (7)."""
    out = []
    # 1. C5^2
    pts5 = wits["C5_sq"]
    c5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    phi5_1 = np.array([1.0, c5, 0.0, 0.0, c5], dtype=np.float64)
    phi5_2 = np.outer(phi5_1, phi5_1)
    g5 = convolve_zn(lh.indicator_tensor_zn(pts5, 5), phi5_2)
    assert np.max(np.abs(g5 - 1.0)) < 1e-14
    out.append({
        "name": "C5_sq (cal)",
        "d": 2,
        "size": 5,
        "rho_d": 1.0,
        "kappa_KL": 0.0,
        "kappa_2": 0.0,
        "Q3": float(np.mean(g5 * (g5 - 1.0) ** 2)),
        "max_abs_g_minus_1": float(np.max(np.abs(g5 - 1.0))),
        "delta_bar": math.sqrt(5.0) - 1.0,
    })

    # 2. C7 x C7_compl (exact Lovasz dual Gram kernel for C7^c via SDP of C7)
    pts7x = wits["C7_x_C7_compl"]
    phi_c7 = phi_1d_c7(C1)
    _, X_c7 = lh.solve_lovasz_sdp(lh.adj_cycle(7))
    phi_c7c = X_c7[0, :] / X_c7[0, 0]
    assert abs(np.sum(phi_c7c) - lh.THETA_C7_EXACT) < 1e-7
    phi_prod = np.outer(phi_c7, phi_c7c)
    g7x = convolve_zn(lh.indicator_tensor_zn(pts7x, 7), phi_prod)
    assert np.max(np.abs(g7x - 1.0)) < 1e-7
    out.append({
        "name": "C7xC7c (cal)",
        "d": 2,
        "size": 7,
        "rho_d": 1.0,
        "kappa_KL": 0.0,
        "kappa_2": 0.0,
        "Q3": float(np.mean(g7x * (g7x - 1.0) ** 2)),
        "max_abs_g_minus_1": float(np.max(np.abs(g7x - 1.0))),
        "delta_bar": 0.0,
    })
    return out


def exact_s10_metrics(s10: lh.S10BlockWitness) -> Dict[str, Any]:
    """
    100% EXACT metrics over ALL 7^10 = 282,475,249 points for S10 via block-product factorization!
    """
    t0 = time.perf_counter()
    d = 10
    m = s10.size
    rho_10 = m / (THETA7 ** 10)

    # Precompute 5D fields g_L[p] and g_R[q] for all 19 blocks (and conjugates ell=1,2,3)
    phi5_c1 = phi_nd_c7(5, C1)
    phi5_c2 = phi_nd_c7(5, C2)
    phi5_c3 = phi_nd_c7(5, C3)
    pairs = s10.active_pairs
    unique_q = sorted(set(int(q) for _, q in pairs))
    q_to_idx = {q: i for i, q in enumerate(unique_q)}
    K = len(unique_q)

    # Build A_l (16807, K) and B_l (K, 16807) so g_S10^(l) = A_l @ B_l
    N5 = 7 ** 5
    def build_AB(phi5):
        gL_cache = {}
        for p, _ in pairs:
            p = int(p)
            if p not in gL_cache:
                gL_cache[p] = convolve_zn(lh.indicator_tensor_zn(s10.sg5_19[p], 7), phi5).ravel()
        A = np.zeros((N5, K), dtype=np.float64)
        for p, q in pairs:
            A[:, q_to_idx[int(q)]] += gL_cache[int(p)]
        B = np.zeros((K, N5), dtype=np.float64)
        for idx, q in enumerate(unique_q):
            B[idx, :] = convolve_zn(lh.indicator_tensor_zn(s10.g5_19[q], 7), phi5).ravel()
        return A, B

    A1, B1 = build_AB(phi5_c1)
    A2, B2 = build_AB(phi5_c2)
    A3, B3 = build_AB(phi5_c3)

    # Also build exact indicator mask of S10 via A_ind @ B_ind for off_S filtering
    A_ind = np.zeros((N5, K), dtype=np.float64)
    for p, q in pairs:
        p = int(p)
        ind_p = lh.indicator_tensor_zn(s10.sg5_19[p], 7).ravel()
        A_ind[:, q_to_idx[int(q)]] += ind_p
    B_ind = np.zeros((K, N5), dtype=np.float64)
    for idx, q in enumerate(unique_q):
        B_ind[idx, :] = lh.indicator_tensor_zn(s10.g5_19[q], 7).ravel()

    # Exact chunked sweep over all 16807 rows of y1 (100% exact over all 7^10 points!)
    chunk = 512
    sum_g1 = 0.0
    sum_g1_log = 0.0
    sum_g05 = 0.0
    sum_g2 = 0.0
    sum_g3 = 0.0
    sum_g4 = 0.0
    sum_Q3 = 0.0
    sum_abs_diff = [0.0, 0.0, 0.0]
    sum_log_diff_off = [0.0, 0.0, 0.0]
    min_gap = float("inf")
    count_off = 0

    for i0 in range(0, N5, chunk):
        i1 = min(N5, i0 + chunk)
        G1 = np.maximum(A1[i0:i1] @ B1, 0.0)
        G2 = A2[i0:i1] @ B2
        G3 = A3[i0:i1] @ B3
        Ind = A_ind[i0:i1] @ B_ind
        off = Ind < 0.5

        sum_g1 += float(np.sum(G1))
        pos = G1 > 1e-15
        sum_g1_log += float(np.sum(G1[pos] * np.log(G1[pos])))
        sum_g05 += float(np.sum(np.sqrt(G1)))
        G1_sq = G1 * G1
        sum_g2 += float(np.sum(G1_sq))
        sum_g3 += float(np.sum(G1_sq * G1))
        sum_g4 += float(np.sum(G1_sq * G1_sq))
        sum_Q3 += float(np.sum(G1 * ((G1 - 1.0) ** 2)))

        d1 = np.abs(G1 - 1.0)
        d2 = np.abs(G2 - 1.0)
        d3 = np.abs(G3 - 1.0)
        sum_abs_diff[0] += float(np.sum(d1))
        sum_abs_diff[1] += float(np.sum(d2))
        sum_abs_diff[2] += float(np.sum(d3))
        d1_off = d1[off]
        sum_log_diff_off[0] += float(np.sum(np.log(d1_off)))
        sum_log_diff_off[1] += float(np.sum(np.log(d2[off])))
        sum_log_diff_off[2] += float(np.sum(np.log(d3[off])))
        mg = float(np.min(d1_off))
        if mg < min_gap:
            min_gap = mg
        count_off += int(np.sum(off))

    N10 = float(N5 * N5)
    assert count_off == (N5 * N5 - m), f"count_off mismatch: {count_off}"
    mean_g = sum_g1 / N10
    assert abs(mean_g - rho_10) < 1e-11
    # KL(g_tilde || Unif) = E[(g/rho) log(g/rho)] = (1/rho) E[g log g] - log(rho)
    kl = (sum_g1_log / N10) / rho_10 - math.log(rho_10)
    kappa_kl = kl / d
    kappa_q = {
        "0.5": math.log((sum_g05 / N10) / (rho_10 ** 0.5)) / d,
        "2.0": math.log((sum_g2 / N10) / (rho_10 ** 2)) / d,
        "3.0": math.log((sum_g3 / N10) / (rho_10 ** 3)) / d,
        "4.0": math.log((sum_g4 / N10) / (rho_10 ** 4)) / d,
    }
    mu_ell = [math.log(s / N10) / d for s in sum_abs_diff]
    nu_ell = [s / (count_off * d) for s in sum_log_diff_off]

    # Exact block-product MGF and n0_bar (O(7^5))
    fL = [lh.fft_indicator_zn(s10.sg5_19[i], 7).ravel() for i in range(19)]
    fR = [lh.fft_indicator_zn(s10.g5_19[i], 7).ravel() for i in range(19)]
    w1d = np.array([1.0, GAMMA1, GAMMA2, 0.0, 0.0, GAMMA2, GAMMA1], dtype=np.float64)
    w5 = w1d
    for _ in range(4):
        w5 = np.multiply.outer(w5, w1d)
    w5_flat = w5.ravel()
    grid5 = np.indices((7,) * 5)
    wt5 = np.sum(grid5 != 0, axis=0).ravel()
    n0_5 = 5 - wt5

    L_mat = np.stack([fL[int(p)] for p, _ in pairs], axis=0)
    R_mat = np.stack([fR[int(q)] for _, q in pairs], axis=0)
    GL_w = (L_mat * w5_flat[None, :]) @ L_mat.conj().T
    GR_w = (R_mat * w5_flat[None, :]) @ R_mat.conj().T
    GL_n0 = (L_mat * (w5_flat * n0_5)[None, :]) @ L_mat.conj().T
    GR_n0 = (R_mat * (w5_flat * n0_5)[None, :]) @ R_mat.conj().T
    tot_w = float(np.real(np.sum(GL_w * GR_w)))
    nu_denom = tot_w - float(m * m)
    # sum_{w1,w2} (n0(w1)+n0(w2)) w(w1)w(w2) |F|^2 - 10 * m^2
    n0_tot = float(np.real(np.sum(GL_n0 * GR_w) + np.sum(GL_w * GR_n0))) - 10.0 * float(m * m)
    n0_bar = n0_tot / nu_denom
    delta_bar = THETA7 * (rho_10 + (1.0 - rho_10) * (n0_bar / d)) - 1.0

    mgf = {}
    for qv in (0.25, 0.5, 0.75):
        qw = w5_flat * (qv ** wt5)
        GL_q = (L_mat * qw[None, :]) @ L_mat.conj().T
        GR_q = (R_mat * qw[None, :]) @ R_mat.conj().T
        mgf[str(qv)] = (float(np.real(np.sum(GL_q * GR_q))) - float(m * m)) / nu_denom

    return {
        "name": "S10 (exact 7^10)",
        "d": 10,
        "size": m,
        "rho_d": rho_10,
        "log_theta_over_rate": math.log(1.0 / rho_10) / d,
        "kappa_KL": kappa_kl,
        "kappa_q": kappa_q,
        "mu_ell": mu_ell,
        "nu_ell": nu_ell,
        "sum_nu_ell": sum(nu_ell),
        "min_gap_g1": min_gap,
        "Q3": sum_Q3 / N10,
        "n0_bar_over_d": n0_bar / d,
        "delta_bar": delta_bar,
        "mgf": mgf,
        "elapsed_s": time.perf_counter() - t0,
    }


def fiber_twist_s5_metrics(S5: np.ndarray, seeds: List[int] = [1, 2, 3]) -> Dict[str, Any]:
    """
    Exact kappa_2 (via O(7^5) autocorrelation) + exact-over-y2 stratified (2000 y1 slices)
    kappa_KL, kappa_q, Q3, and analytic k-fold wreath limit S5^{wr k} (k -> inf).
    """
    N5 = 7 ** 5
    m5 = len(S5)
    rho5 = m5 / (THETA7 ** 5)
    ind5 = lh.indicator_tensor_zn(S5, 7)
    phi5 = phi_nd_c7(5, C1)
    g5 = np.maximum(convolve_zn(ind5, phi5), 0.0)
    g5_flat = g5.ravel()
    # Autocorrelation C2(delta) = (1/7^5) sum_{y2} g5(y2) g5(y2 - delta)
    Fg5 = np.fft.fftn(g5)
    C2 = np.fft.ifftn(np.abs(Fg5) ** 2).real / N5  # shape (7,)*5

    # Precompute for each y1 in Z_7^5 the list of (u_idx, phi5(y1 - u))
    # Use strides in base-7
    pow7 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
    # All 3^5 = 243 offsets in {0, 1, 6}^5 and their phi5 weights
    offs = np.array(np.meshgrid(*([[0, 1, 6]] * 5), indexing="ij")).reshape(5, -1).T  # (243, 5)
    off_w = np.array([C1 ** int(np.sum(o != 0)) for o in offs], dtype=np.float64)

    # Map each y1_flat -> list of (u_idx, weight)
    nbr_u: List[List[int]] = [[] for _ in range(N5)]
    nbr_w: List[List[float]] = [[] for _ in range(N5)]
    for u_idx in range(m5):
        ys = (S5[u_idx][None, :] + offs) % 7
        y_flat = ys @ pow7
        for yf, w in zip(y_flat, off_w):
            nbr_u[int(yf)].append(u_idx)
            nbr_w[int(yf)].append(float(w))

    # Analytic random-twist expectation over t: S5 -> Z_7^5
    Eg5_sq = float(np.mean(g5_flat ** 2))
    Var_g5 = Eg5_sq - rho5 ** 2
    diag_phi_sq = (m5 / N5) * ((1.0 + 2.0 * C1 * C1) ** 5)  # = rho5 * (0.76588682)^5
    Eg_tw_sq_analytic = (rho5 ** 2) * Eg5_sq + diag_phi_sq * Var_g5
    kappa2_s5 = math.log(Eg5_sq / (rho5 ** 2)) / 5.0
    kappa2_tw_analytic = math.log(Eg_tw_sq_analytic / (rho5 ** 4)) / 10.0

    # Exact k-fold iterated wreath S5^{wr k}:
    # E[g_{k}^2] = rho5^2 E[g_{k-1}^2] + diag_phi_sq * (E[g_{k-1}^2] - rho5^{2(k-1)})?
    # Let r_k = E[g_k^2] / rho_5^{2k}. Wait:
    # For S_outer wr S_inner: g(y1, y2) = sum_{u in S_outer} Phi(y1-u) g_inner(y2 - t(u))
    # E_t[E[g^2]] = E[g_inner]^2 E[g_outer^2] + diag_phi_sq_outer * Var(g_inner)
    # Divide by (rho_outer * rho_inner)^2:
    # r_{outer wr inner} = r_outer + (diag_phi_sq_outer / rho_outer^2) * (r_inner - 1)
    # Wait: let alpha_5 = diag_phi_sq / rho5^2 = (0.76588682)^5 / rho5 = 0.2882 < 1!
    alpha5 = diag_phi_sq / (rho5 ** 2)
    r1 = Eg5_sq / (rho5 ** 2)
    r_inf = 1.0 + (r1 - 1.0) / (1.0 - alpha5)  # finite limit as k -> inf!

    # Evaluate 3 explicit random twists
    # Precompute circularly shifted g5 lookup via 5D coordinates
    seed_results = []
    # Also precompute y2 coordinates for fast modular shifting
    y2_coords = np.indices((7,) * 5).reshape(5, -1).T  # (16807, 5)
    for seed in seeds:
        rng = np.random.default_rng(1000 + seed)
        shifts = rng.integers(0, 7, size=(m5, 5), dtype=np.int64)
        # 1. Exact E[g^2] across ALL 7^10 points via C2
        eg2_acc = 0.0
        for y1 in range(N5):
            us = nbr_u[y1]
            ws = nbr_w[y1]
            k_len = len(us)
            if k_len == 0:
                continue
            for a in range(k_len):
                ua, wa = us[a], ws[a]
                eg2_acc += wa * wa * C2[(0, 0, 0, 0, 0)]
                for b in range(a + 1, k_len):
                    ub, wb = us[b], ws[b]
                    diff = tuple((shifts[ub] - shifts[ua]) % 7)
                    eg2_acc += 2.0 * wa * wb * C2[diff]
        eg2_exact = eg2_acc / N5
        kappa2_exact = math.log(eg2_exact / (rho5 ** 4)) / 10.0

        # 2. High-precision exact-over-y2 sampling on M=2500 random y1 slices (42M points!)
        M_samp = 2500
        y1_samp = rng.choice(N5, size=M_samp, replace=False)
        slice_kl = np.empty(M_samp)
        slice_g2 = np.empty(M_samp)
        slice_g3 = np.empty(M_samp)
        slice_g4 = np.empty(M_samp)
        slice_g05 = np.empty(M_samp)
        slice_Q3 = np.empty(M_samp)
        slice_g1 = np.empty(M_samp)
        rho10 = rho5 * rho5

        for idx_s, y1 in enumerate(y1_samp):
            us = nbr_u[int(y1)]
            ws = nbr_w[int(y1)]
            if not us:
                slice_g1[idx_s] = 0.0
                slice_kl[idx_s] = 0.0
                slice_g2[idx_s] = 0.0
                slice_g3[idx_s] = 0.0
                slice_g4[idx_s] = 0.0
                slice_g05[idx_s] = 0.0
                slice_Q3[idx_s] = 0.0
                continue
            gy = np.zeros(N5, dtype=np.float64)
            for u, w in zip(us, ws):
                sh = shifts[u]
                # roll g5 by sh along all 5 axes
                gy += w * np.roll(g5, shift=tuple(int(s) for s in sh), axis=(0, 1, 2, 3, 4)).ravel()
            slice_g1[idx_s] = float(np.mean(gy))
            gt = gy / rho10
            pos = gt > 1e-15
            slice_kl[idx_s] = float(np.mean(gt[pos] * np.log(gt[pos])))
            slice_g05[idx_s] = float(np.mean(np.sqrt(gy)))
            gy2 = gy * gy
            slice_g2[idx_s] = float(np.mean(gy2))
            slice_g3[idx_s] = float(np.mean(gy2 * gy))
            slice_g4[idx_s] = float(np.mean(gy2 * gy2))
            slice_Q3[idx_s] = float(np.mean(gy * ((gy - 1.0) ** 2)))

        kl_est = float(np.mean(slice_kl)) / 10.0
        kl_se = float(np.std(slice_kl, ddof=1) / math.sqrt(M_samp)) / 10.0
        k2_est = math.log(float(np.mean(slice_g2)) / (rho10 ** 2)) / 10.0
        seed_results.append({
            "seed": seed,
            "kappa_2_exact": kappa2_exact,
            "kappa_2_mc": k2_est,
            "kappa_KL_est": kl_est,
            "kappa_KL_se": kl_se,
            "kappa_0.5_est": math.log(float(np.mean(slice_g05)) / (rho10 ** 0.5)) / 10.0,
            "kappa_3_est": math.log(float(np.mean(slice_g3)) / (rho10 ** 3)) / 10.0,
            "kappa_4_est": math.log(float(np.mean(slice_g4)) / (rho10 ** 4)) / 10.0,
            "Q3_est": float(np.mean(slice_Q3)),
            "mean_g_check": float(np.mean(slice_g1)),
        })

    # Compute exact n0_bar / d for S5 wr S5?
    # Note: E_t[|hat(1_{S5 wr S5})(w1, w2)|^2]:
    # For w2 = 0: hat = m5 * hat(1_{S5})(w1) -> IDENTICAL to S5 x S5!
    # For w2 != 0: E_t[|sum_u e^{-i(w1.u + w2.t(u))} hat(1_{S5})(w2)|^2] = m5 * |hat(1_{S5})(w2)|^2 (FLAT in w1!)
    # Check exact analytic n0_bar / 10 under random twist!
    f5 = np.abs(lh.fft_indicator_zn(S5, 7)) ** 2
    w1d = np.array([1.0, GAMMA1, GAMMA2, 0.0, 0.0, GAMMA2, GAMMA1], dtype=np.float64)
    w5 = w1d
    for _ in range(4):
        w5 = np.multiply.outer(w5, w1d)
    grid5 = np.indices((7,) * 5)
    n0_5 = 5 - np.sum(grid5 != 0, axis=0)
    # w2=0, w1!=0 contribution: m5^2 * sum_{w1!=0} w5(w1) f5(w1) -> total = m5^2 * (m5*theta^5 - m5^2)
    # w2!=0, any w1 contribution: m5 * (sum_{w1} w5(w1)) * (sum_{w2!=0} w5(w2) f5(w2))
    # Note sum_{w1} w5(w1) = (1 + 2*GAMMA1 + 2*GAMMA2)^5 = (7 / theta)^5? Wait:
    # W_hat(0)=7*lam0, sum W_hat = 7*W(0) = 7, so sum w1d = 1/lam0 = THETA7! So sum w5 = THETA7^5!
    # Check total: m5^2*(m5*T5 - m5^2) + m5*T5*(m5*T5 - m5^2) = m5*(m5 + T5)*(m5*T5 - m5^2) = m5^2*T5^2 - m5^4?
    # Wait: (m5*T5 - m5^2)*(m5^2 + m5*T5) = m5^2*(T5^2 - m5^2) = m10 * T10 - m10^2 = EXACT!!
    # And expected n0 on w1 for flat w1 with weight w5(w1) is 5 * (1 / THETA7)!
    sum_w5_n0 = float(np.sum(w5 * n0_5)) / (THETA7 ** 5)  # = 5 / THETA7
    s5_w_nz = w5 * f5
    s5_w_nz[(0,) * 5] = 0.0
    n0_s5 = float(np.sum(s5_w_nz * n0_5)) / float(np.sum(s5_w_nz))
    # Weighted average of (w2=0: n0 = n0_s5 + 5, weight m5^2) and (w2!=0: n0 = 5/THETA7 + n0_s5, weight m5*T5)
    wt_a = m5
    wt_b = THETA7 ** 5
    n0_tw_analytic = (wt_a * (n0_s5 + 5.0) + wt_b * (sum_w5_n0 + n0_s5)) / (wt_a + wt_b)

    return {
        "kappa_2_S5": kappa2_s5,
        "kappa_2_tw_analytic": kappa2_tw_analytic,
        "ratio_kappa2_tw_over_S5": kappa2_tw_analytic / kappa2_s5,
        "alpha5_decay_factor": alpha5,
        "r_inf_k_fold_wreath": r_inf,
        "n0_bar_over_10_tw_analytic": n0_tw_analytic / 10.0,
        "delta_bar_tw_analytic": THETA7 * (rho5**2 + (1.0 - rho5**2) * (n0_tw_analytic / 10.0)) - 1.0,
        "seeds": seed_results,
    }


def conjecture_c4_linear_audit(S5_lin: np.ndarray) -> Dict[str, Any]:
    """Audit C4: S5_lin dual spectrum active-mode bound and minimal (d,k) candidates > 3/5."""
    f_hat = np.abs(lh.fft_indicator_zn(S5_lin, 7)) ** 2
    dual_supp = f_hat > 1e-6  # V^perp of size 7^2 = 49
    dual_size = int(np.sum(dual_supp))
    w1d = np.array([1, 1, 1, 0, 0, 1, 1], dtype=bool)
    act5 = w1d
    for _ in range(4):
        act5 = np.multiply.outer(act5, w1d)
    act_nz = act5.copy()
    act_nz[(0,) * 5] = False
    active_dual_nz = int(np.sum(dual_supp & act_nz))
    # alpha((C_7^c)^5) <= theta(C_7^c)^5 = 41.8056, exact alpha((C_7^c)^4) >= 17, alpha((C_7^c)^5) >= 34
    # Lower bound from C4: 7^5 / (343 * theta(C_7^c)^5) - 1
    lb_theta = (7 ** 5) / (343.0 * (lh.THETA_C7_COMPL_EXACT ** 5)) - 1.0
    # Enumerate smallest (d,k) with 3/5 < k/d < log_7(theta(C7))
    log7_th = math.log(THETA7) / math.log(7.0)
    cands = []
    for d in range(1, 26):
        for k in range(1, d):
            if 0.6 < k / d < log7_th:
                cands.append((d, k, 7.0 ** (k / d)))
    return {
        "S5_lin_dual_size": dual_size,
        "S5_lin_active_nz_dual_modes": active_dual_nz,
        "C4_lb_using_theta_C7c": lb_theta,
        "log7_theta_C7": log7_th,
        "first_linear_candidates_d_le_25": cands[:6],
    }


def main() -> None:
    t0 = time.perf_counter()
    wits = lh.load_witnesses(verify=False)

    print("=== Conjectures C1, C2, C3: Exact Lovasz Field Metrics (d=1..5, S10) ===")
    rows = []
    for wname in ("S1", "S2", "S3", "S4", "S5", "S5_lin"):
        rows.append(exact_field_metrics_small(wname, wits[wname]))

    # S5 x S5 (exact product of S5)
    r5 = [r for r in rows if r["name"] == "S5"][0]
    rho5 = r5["rho_d"]
    s5_sq = {
        "name": "S5 x S5 (prod)",
        "d": 10,
        "size": 367 * 367,
        "rho_d": rho5 * rho5,
        "log_theta_over_rate": r5["log_theta_over_rate"],
        "kappa_KL": r5["kappa_KL"],
        "kappa_q": dict(r5["kappa_q"]),
        "n0_bar_over_d": (rho5 * (5.0 + 5.0 * r5["n0_bar_over_d"]) + (1.0 - rho5) * 2.0 * (5.0 * r5["n0_bar_over_d"]) / (1.0 + rho5)) / 10.0,
    }
    # Wait: compute exact n0_bar_over_d for S5 x S5 cleanly:
    # nu_A(S5 x S5) has:
    #  - w1=0, w2!=0: weight rho5*(1-rho5), mean n0 = 5 + n0_S5
    #  - w1!=0, w2=0: weight rho5*(1-rho5), mean n0 = 5 + n0_S5
    #  - w1!=0, w2!=0: weight (1-rho5)^2, mean n0 = 2*n0_S5
    # Total weight = 1 - rho5^2 = (1-rho5)*(1+rho5)
    n0_5 = 5.0 * r5["n0_bar_over_d"]
    n0_s5sq = (2.0 * rho5 * (5.0 + n0_5) + (1.0 - rho5) * (2.0 * n0_5)) / (1.0 + rho5)
    s5_sq["n0_bar_over_d"] = n0_s5sq / 10.0
    s5_sq["delta_bar"] = THETA7 * (rho5**2 + (1.0 - rho5**2) * (n0_s5sq / 10.0)) - 1.0
    # Exact Q3(S5 x S5) = E[g^3] - 2E[g^2] + E[g] = E[g5^3]^2 - 2 E[g5^2]^2 + rho5^2
    eg5_2 = math.exp(5.0 * r5["kappa_q"]["2.0"]) * (rho5 ** 2)
    eg5_3 = math.exp(5.0 * r5["kappa_q"]["3.0"]) * (rho5 ** 3)
    s5_sq["Q3"] = eg5_3**2 - 2.0 * eg5_2**2 + rho5**2
    rows.append(s5_sq)

    # S10 exact over all 7^10 points
    r10 = exact_s10_metrics(wits["S10_blocks"])
    rows.append(r10)

    print(f"  {'Witness':16s} | {'d':>2s} | {'rho_d':>7s} | {'log(th/r)':>9s} | {'k_KL':>9s} | {'k_2':>9s} | {'k_3':>9s} | {'k_4':>9s} | {'Q3':>8s} | {'n0/d':>6s} | {'Delta':>7s}")
    for r in rows:
        print(
            f"  {r['name']:16s} | {r['d']:2d} | {r['rho_d']:7.5f} | {r['log_theta_over_rate']:9.6f} | "
            f"{r['kappa_KL']:9.6f} | {r['kappa_q']['2.0']:9.6f} | {r['kappa_q']['3.0']:9.6f} | "
            f"{r['kappa_q']['4.0']:9.6f} | {r['Q3']:8.5f} | {r['n0_bar_over_d']:6.4f} | {r['delta_bar']:7.4f}"
        )

    print("\n=== Conjecture C2: Galois Conjugate Log-Norms & Min Gap ===")
    print(f"  {'Witness':16s} | {'mu_1':>8s} | {'mu_2':>8s} | {'mu_3':>8s} | {'nu_1':>9s} | {'nu_2':>9s} | {'nu_3':>9s} | {'sum_nu':>8s} | {'min|g1-1|':>9s}")
    for r in rows:
        if "mu_ell" in r:
            print(
                f"  {r['name']:16s} | {r['mu_ell'][0]:8.5f} | {r['mu_ell'][1]:8.5f} | {r['mu_ell'][2]:8.5f} | "
                f"{r['nu_ell'][0]:9.5f} | {r['nu_ell'][1]:9.5f} | {r['nu_ell'][2]:9.5f} | {r['sum_nu_ell']:8.5f} | {r['min_gap_g1']:9.6f}"
            )

    print("\n=== Conjecture C3: MGF & Max Excursion ===")
    for r in rows:
        if "mgf" in r:
            me = f"{r['max_excursion']:.5f}" if "max_excursion" in r else "   N/A "
            print(
                f"  {r['name']:16s} | MGF(0.25)={r['mgf']['0.25']:.5f} | MGF(0.50)={r['mgf']['0.5']:.5f} | "
                f"MGF(0.75)={r['mgf']['0.75']:.5f} | max_exc={me}"
            )

    print("\n=== Conjecture C1 Sharp Falsification Test: Fiber-Twisted S5 wr S5 ===")
    tw = fiber_twist_s5_metrics(wits["S5"])
    print(f"  kappa_2(S5)          = {tw['kappa_2_S5']:.6f}")
    print(f"  kappa_2(S5 wr S5) an = {tw['kappa_2_tw_analytic']:.6f}  (ratio = {tw['ratio_kappa2_tw_over_S5']:.4f})")
    print(f"  k-fold wreath S5^(wr k): alpha5 = {tw['alpha5_decay_factor']:.5f} < 1 => E[g^2]/rho^2 -> {tw['r_inf_k_fold_wreath']:.6f} (FINITE!) => kappa_2 = O(1/k) -> 0!")
    print(f"  n0_bar/10 (tw an)    = {tw['n0_bar_over_10_tw_analytic']:.5f}, Delta_bar = {tw['delta_bar_tw_analytic']:.5f}")
    for sr in tw["seeds"]:
        print(
            f"  seed={sr['seed']} | k_2(exact)={sr['kappa_2_exact']:.6f} (ratio={sr['kappa_2_exact']/tw['kappa_2_S5']:.4f}) "
            f"| k_KL={sr['kappa_KL_est']:.6f}+/-{sr['kappa_KL_se']:.6f} (ratio={sr['kappa_KL_est']/r5['kappa_KL']:.4f}) "
            f"| k_3={sr['kappa_3_est']:.6f} | k_4={sr['kappa_4_est']:.6f} | Q3={sr['Q3_est']:.5f}"
        )

    print("\n=== Calibration Sets (C5^2 and C7 x C7_compl) ===")
    cals = calibration_metrics(wits)
    for c in cals:
        print(f"  {c['name']:14s} | rho={c['rho_d']:.4f} | k_KL={c['kappa_KL']:.2e} | k_2={c['kappa_2']:.2e} | Q3={c['Q3']:.2e} | max|g-1|={c['max_abs_g_minus_1']:.2e}")

    print("\n=== Conjecture C4: Linear Code Dual Spectrum & Candidates ===")
    c4 = conjecture_c4_linear_audit(wits["S5_lin"])
    print(f"  S5_lin: |V^perp|={c4['S5_lin_dual_size']}, |V^perp cap (A_5\\0)|={c4['S5_lin_active_nz_dual_modes']} (C4 theta-LB={c4['C4_lb_using_theta_C7c']:.3f})")
    print(f"  Smallest (d,k) with 3/5 < k/d < log7(theta)={c4['log7_theta_C7']:.6f}: {c4['first_linear_candidates_d_le_25']}")

    out = {"rows": rows, "fiber_twist": tw, "calibration": cals, "c4": c4}
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "probe_fourier_field_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nTotal runtime: {time.perf_counter() - t0:.2f}s. Saved {out_path}.")


if __name__ == "__main__":
    main()
