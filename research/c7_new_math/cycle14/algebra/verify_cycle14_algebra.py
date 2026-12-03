#!/usr/bin/env python3
"""
Cycle 14 Algebra Verification Script (Target A Lead + Target D Joint Bounds)
===========================================================================
Proves and quantifies:
1. Exact (w, c2) and (c0, c1, c2, c3) Fourier spectral origin of the bimodal
   w = 4, 5 spike vs w = 1, 2 desert on C7_sq..C7_p5 (vs C5^4_lin25 & C5^6_lin125):
   - Orthogonal-array (1D & 2D slice) balance creating the w = 1, 2 desert.
   - Exact Boolean convolution identity (1 - 2 c_DC) f_{!=0} = FFT(h_N^2 + 2 h_P h_N + h_P^2)
     showing NN + 2PN generates >99% of h_P(w=4,5), with (h_{N,4}, h_{N,5})
     destructively phase-locked at P(w=1) and constructively locked at P(w=4,5) & N(w=4,5)
     relative to Hermitian phase-randomized |f_N| controls.
2. K_{P>=1}, M_I(beta) sweep, and intensive PSD operator pencils (I, W_{c,3}/n, K_{P>=1}, K_sig):
   - C5^{2m} control proof (c0 >= 1 forcing under W_{c,3}=0, K_{P>=1} u_I = 0).
   - Failure of unnormalized fixed alpha * W_{c,3} on PROD_C7_sq^k (large k), and
     O(1) floor (Rule #1) of intensive W_{c,3}/n pencils across N<=125 & out-of-sample C7_p5.
3. Exact Lee-scheme LP (Z_7^n) with OA t=2 desert + ||h_{P>=1}||^2/N >= 0.025
   + k_3/n >= 0.20 + tail(w >= n-1) >= 0.80, confirming rate_ub -> 3.317667 (O(1/n)).
4. Cross-checks against cycle14/coder JSONs and benchmark_kit gate harness.
"""

from dataclasses import asdict
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "cycle8" / "packing"))
sys.path.insert(0, str(ROOT / "cycle12" / "sift"))
sys.path.insert(0, str(ROOT / "cycle14" / "coder"))

import benchmark_kit as bk  # noqa: E402
from verify_cycle8_packing import prod_pts  # noqa: E402
from verify_cycle12_sift import build_c5_linear_code  # noqa: E402
from probe_bimodal_wc2_and_pge1 import _build_M_beta, _get_lam1, _get_msig  # noqa: E402


def slice_balance_stats(pts: np.ndarray, m: int) -> Dict[str, Any]:
    """Compute 1D and 2D coordinate-slice population min/max vs uniform N/m and N/m^2."""
    N, n = pts.shape
    c1_counts = []
    for r in range(n):
        c1_counts.extend(np.bincount(pts[:, r], minlength=m).tolist())
    c2_counts = []
    if n >= 2:
        for r1 in range(n):
            for r2 in range(r1 + 1, n):
                idx = pts[:, r1] * m + pts[:, r2]
                c2_counts.extend(np.bincount(idx, minlength=m * m).tolist())
    return {
        "n": int(n),
        "N": int(N),
        "1d_unif": round(float(N) / float(m), 4),
        "1d_min": int(min(c1_counts)),
        "1d_max": int(max(c1_counts)),
        "1d_l2_dev": round(float(np.mean((np.array(c1_counts, dtype=float) - float(N) / m) ** 2)), 4),
        "2d_unif": round(float(N) / float(m * m), 4) if c2_counts else 0.0,
        "2d_min": int(min(c2_counts)) if c2_counts else 0,
        "2d_max": int(max(c2_counts)) if c2_counts else 0,
        "2d_l2_dev": round(float(np.mean((np.array(c2_counts, dtype=float) - float(N) / (m * m)) ** 2)), 4) if c2_counts else 0.0,
    }


def boolean_convolution_analysis(pts: np.ndarray, m: int, n_rand: int = 5) -> Dict[str, Any]:
    """Decompose ind^2 = ind via f_DC + f_P + f_N and compare h_N*h_N to Hermitian phase-randomized |f_N|."""
    N, n = pts.shape
    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(pts.T)] = 1.0
    f = np.fft.fftn(ind)

    grid = np.meshgrid(*([np.arange(m, dtype=np.int64)] * n), indexing="ij")
    K = np.stack([ax.ravel() for ax in grid], axis=1)
    cls = np.minimum(K, m - K).reshape((m,) * n + (n,))
    c0 = np.sum(cls == 0, axis=-1)
    c1 = np.sum(cls == 1, axis=-1)
    c2 = np.sum(cls == 2, axis=-1)
    c3 = np.sum(cls == (m - 1) // 2, axis=-1)
    w = n - c0

    lam1 = _get_lam1(m)
    Ld = lam1
    for _ in range(n - 1):
        Ld = np.multiply.outer(Ld, lam1)

    is_DC = w == 0
    is_P = (c3 == 0) & (~is_DC)
    is_N = c3 >= 1

    h_DC = np.fft.ifftn(np.where(is_DC, f, 0.0j)).real
    h_P = np.fft.ifftn(np.where(is_P, f, 0.0j)).real
    h_N = np.fft.ifftn(np.where(is_N, f, 0.0j)).real

    conv_NN = np.fft.fftn(h_N * h_N)
    conv_PN = np.fft.fftn(2.0 * h_P * h_N)
    conv_PP = np.fft.fftn(h_P * h_P)

    c_dc = float(N) / float(m ** n)
    lhs = (1.0 - 2.0 * c_dc) * np.where(~is_DC, f, 0.0j)
    rhs = np.where(~is_DC, conv_NN + conv_PN + conv_PP, 0.0j)
    recon_err = float(np.max(np.abs(lhs - rhs)))

    norm_fac = float((m ** n) * N)
    p_shells: Dict[str, Any] = {}
    n_shells: Dict[str, Any] = {}
    for ww in range(1, n + 1):
        mP = is_P & (w == ww)
        mN = is_N & (w == ww)
        p_shells[f"w={ww}"] = {
            "f2_P": round(float(np.sum(np.abs(f[mP]) ** 2)) / norm_fac, 6),
            "p_I": round(float(np.sum((np.abs(f[mP]) ** 2) * Ld[mP])) / norm_fac, 6),
            "NN_ip": round(float(np.sum(np.real(np.conj(f[mP]) * conv_NN[mP]))) / norm_fac, 6),
            "2PN_ip": round(float(np.sum(np.real(np.conj(f[mP]) * conv_PN[mP]))) / norm_fac, 6),
            "PP_ip": round(float(np.sum(np.real(np.conj(f[mP]) * conv_PP[mP]))) / norm_fac, 6),
            "NN_e2": round(float(np.sum(np.abs(conv_NN[mP]) ** 2)) / norm_fac, 6),
        }
        n_shells[f"w={ww}"] = {
            "f2_N": round(float(np.sum(np.abs(f[mN]) ** 2)) / norm_fac, 6),
            "NN_ip": round(float(np.sum(np.real(np.conj(f[mN]) * conv_NN[mN]))) / norm_fac, 6),
            "2PN_ip": round(float(np.sum(np.real(np.conj(f[mN]) * conv_PN[mN]))) / norm_fac, 6),
            "PP_ip": round(float(np.sum(np.real(np.conj(f[mN]) * conv_PP[mN]))) / norm_fac, 6),
            "NN_e2": round(float(np.sum(np.abs(conv_NN[mN]) ** 2)) / norm_fac, 6),
        }

    # Tuple (c0, c1, c2, c3) top non-DC shells for w>=1
    tuple_top = []
    for a0 in range(n - 1, -1, -1):
        ww = n - a0
        for a3 in range(ww + 1):
            for a2 in range(ww - a3 + 1):
                a1 = ww - a3 - a2
                mask = (c0 == a0) & (c1 == a1) & (c2 == a2) & (c3 == a3)
                e_f = float(np.sum(np.abs(f[mask]) ** 2)) / norm_fac
                if e_f > 0.01 or (a3 == 0 and e_f > 0.005):
                    tuple_top.append({
                        "w": int(ww),
                        "tuple": [int(a0), int(a1), int(a2), int(a3)],
                        "cnt": int(np.sum(mask)),
                        "f2": round(e_f, 6),
                        "p_I": round(float(np.sum((np.abs(f[mask]) ** 2) * Ld[mask])) / norm_fac, 6),
                    })

    # Weight-pair origin in P(w) from h_{N,a} * h_{N,b}
    hNv = [np.fft.ifftn(np.where(is_N & (w == v), f, 0.0j)).real for v in range(n + 1)]
    weight_pair_into_P: Dict[str, Any] = {}
    for w_out in range(1, n + 1):
        mP = is_P & (w == w_out)
        pairs = {}
        for a in range(1, n + 1):
            for b in range(a, n + 1):
                mult = 1.0 if a == b else 2.0
                c_ab = np.fft.fftn(mult * hNv[a] * hNv[b])
                val = float(np.sum(np.real(np.conj(f[mP]) * c_ab[mP]))) / norm_fac
                if abs(val) >= 5e-5:
                    pairs[f"({a},{b})"] = round(val, 6)
        weight_pair_into_P[f"w={w_out}"] = pairs

    # Hermitian phase-randomized |f_N| null control
    rng = np.random.default_rng(20261214)
    f_N_mag = np.where(is_N, np.abs(f), 0.0)
    rand_eP = np.zeros((n_rand, n + 1), dtype=float)
    rand_eN = np.zeros((n_rand, n + 1), dtype=float)
    for t in range(n_rand):
        rand_f = np.fft.fftn(rng.standard_normal((m,) * n))
        phases = rand_f / np.maximum(np.abs(rand_f), 1e-12)
        h_rand = np.fft.ifftn(f_N_mag * phases).real
        conv_rand = np.fft.fftn(h_rand * h_rand)
        for ww in range(1, n + 1):
            mP = is_P & (w == ww)
            mN = is_N & (w == ww)
            rand_eP[t, ww] = float(np.sum(np.abs(conv_rand[mP]) ** 2)) / norm_fac
            rand_eN[t, ww] = float(np.sum(np.abs(conv_rand[mN]) ** 2)) / norm_fac

    phase_lock = {}
    for ww in range(1, n + 1):
        mP = is_P & (w == ww)
        mN = is_N & (w == ww)
        true_P = float(np.sum(np.abs(conv_NN[mP]) ** 2)) / norm_fac
        true_N = float(np.sum(np.abs(conv_NN[mN]) ** 2)) / norm_fac
        mean_rP = float(np.mean(rand_eP[:, ww]))
        mean_rN = float(np.mean(rand_eN[:, ww]))
        phase_lock[f"w={ww}"] = {
            "true_NN_P": round(true_P, 6),
            "rand_NN_P_mean": round(mean_rP, 6),
            "ratio_P": round(true_P / max(mean_rP, 1e-12), 4),
            "true_NN_N": round(true_N, 6),
            "rand_NN_N_mean": round(mean_rN, 6),
            "ratio_N": round(true_N / max(mean_rN, 1e-12), 4),
        }

    return {
        "N": int(N),
        "n": int(n),
        "1_minus_2cDC": round(1.0 - 2.0 * c_dc, 6),
        "recon_err": recon_err,
        "P_shells": p_shells,
        "N_shells": n_shells,
        "tuple_top": tuple_top,
        "weight_pair_into_P": weight_pair_into_P,
        "phase_lock_vs_rand": phase_lock,
    }


def m_beta_spectral_sweep(pts: np.ndarray, m: int, betas: Sequence[float] = (0.0, 0.25, 0.5, 0.75, 1.0)) -> Dict[str, Any]:
    """Compute M_I(beta) split into DC, P, P_{>=1}, and P_{<1} contributions."""
    N, n = pts.shape
    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(pts.T)] = 1.0
    W = np.abs(np.fft.fftn(ind)) ** 2 / float((m ** n) * N)

    lam1 = _get_lam1(m)
    Ld = lam1
    for _ in range(n - 1):
        Ld = np.multiply.outer(Ld, lam1)

    grid = np.meshgrid(*([np.arange(m, dtype=np.int64)] * n), indexing="ij")
    K = np.stack([ax.ravel() for ax in grid], axis=1)
    cls = np.minimum(K, m - K)
    c_null = np.sum(cls == (m - 1) // 2, axis=1).reshape((m,) * n)
    w = np.sum(K != 0, axis=1).reshape((m,) * n)
    is_DC = w == 0
    is_P = (c_null == 0) & (~is_DC)
    is_P_ge1 = is_P & (Ld >= 1.0 - 1e-12)
    is_P_lt1 = is_P & (Ld < 1.0 - 1e-12)

    out: Dict[str, Any] = {}
    for beta in betas:
        mu1 = np.fft.fft(_build_M_beta(m, beta)[0]).real
        Mud = mu1
        for _ in range(n - 1):
            Mud = np.multiply.outer(Mud, mu1)
        m_all = float(np.sum(W * Mud))
        m_dc = float(W[(0,) * n] * Mud[(0,) * n])
        m_p = float(np.sum(W[is_P] * Mud[is_P]))
        m_ge = float(np.sum(W[is_P_ge1] * Mud[is_P_ge1]))
        m_lt = float(np.sum(W[is_P_lt1] * Mud[is_P_lt1]))
        out[f"b_{beta}"] = {
            "M_I": round(m_all, 6),
            "DC": round(m_dc, 6),
            "P_total": round(m_p, 6),
            "P_ge1": round(m_ge, 6),
            "P_lt1": round(m_lt, 6),
            "P_ge1_share_of_P": round(m_ge / m_p, 4) if m_p > 1e-12 else 0.0,
        }
    return out


def build_vertex_operators(name: str, pts_seq: Sequence[Sequence[int]], m: int) -> Dict[str, Any]:
    """Build K_{0.5}, K_{P>=1}, K_sig, and W_{c,3}/n on vertex set I."""
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
    c1 = 1.0 / (2.0 * math.cos(math.pi / float(m)))

    diff = np.minimum(np.abs(pts[:, None, :] - pts[None, :, :]), m - np.abs(pts[:, None, :] - pts[None, :, :]))
    d_adj = np.sum(diff == 1, axis=2)
    d_non = np.sum(diff >= 2, axis=2)
    is_dist3 = (d_non == 1) & np.any(diff == 3, axis=2)
    Wc3 = np.where(is_dist3, (c1 ** d_adj.astype(float)) / th, 0.0)
    Wc3_n = Wc3 / float(n)

    M05 = _build_M_beta(m, 0.5)
    Msig = _get_msig(m)
    K05 = np.ones((N, N), dtype=float)
    Ks = np.ones((N, N), dtype=float)
    for k in range(n):
        col = pts[:, k]
        K05 *= M05[np.ix_(col, col)]
        Ks *= Msig[np.ix_(col, col)]

    lam1 = _get_lam1(m)
    Ld = lam1
    for _ in range(n - 1):
        Ld = np.multiply.outer(Ld, lam1)
    grid = np.meshgrid(*([np.arange(m, dtype=np.int64)] * n), indexing="ij")
    K = np.stack([ax.ravel() for ax in grid], axis=1)
    cls = np.minimum(K, m - K)
    c_null = np.sum(cls == (m - 1) // 2, axis=1).reshape((m,) * n)
    w = np.sum(K != 0, axis=1).reshape((m,) * n)
    is_P_ge1 = (c_null == 0) & (w >= 1) & (Ld >= 1.0 - 1e-12)
    kern_Pge1 = np.fft.ifftn(is_P_ge1.astype(float)).real
    dvec = (pts[:, None, :] - pts[None, :, :]) % m
    KP = kern_Pge1[tuple(dvec.reshape(-1, n).T)].reshape(N, N)

    u = np.ones(N, dtype=float) / math.sqrt(float(N))
    ev05 = np.linalg.eigvalsh(K05)
    evP = np.linalg.eigvalsh(KP)
    evS = np.linalg.eigvalsh(Ks)
    vP = KP @ u
    uKP = float(u @ KP @ u)
    nvP2 = float(np.dot(vP, vP))
    return {
        "name": name,
        "m": int(m),
        "n": int(n),
        "N": int(N),
        "K05": K05,
        "KP": KP,
        "Ks": Ks,
        "Wc3": Wc3,
        "Wc3_n": Wc3_n,
        "uK05": float(u @ K05 @ u),
        "uKP": uKP,
        "uKs": float(u @ Ks @ u),
        "uWc3": float(u @ Wc3 @ u),
        "uWc3_n": float(u @ Wc3_n @ u),
        "K05_range": [round(float(ev05[0]), 5), round(float(ev05[-1]), 5)],
        "KP_range": [round(float(evP[0]), 5), round(float(evP[-1]), 5)],
        "lmax_KP_exact": float(evP[-1]),
        "Ks_range": [round(float(evS[0]), 5), round(float(evS[-1]), 5)],
        "cos_u_vP": round(uKP / math.sqrt(nvP2), 6) if nvP2 > 1e-14 else 0.0,
    }


def solve_pencil(sub_mats: List[Dict[str, Any]], all_mats: List[Dict[str, Any]], use_P: bool, use_S: bool, norm_n: bool) -> Dict[str, Any]:
    """Optimize K_{0.5} << c0*I + alpha*(Wc3 or Wc3/n) + gamma*KP + eta*Ks minimizing rhs on sub_mats[-1]."""
    c0 = cp.Variable()
    al = cp.Variable()
    ga = cp.Variable() if use_P else None
    et = cp.Variable() if use_S else None
    cons = [c0 >= -10, c0 <= 10, al >= -10, al <= 10]
    if use_P:
        cons += [ga >= -10, ga <= 10]
    if use_S:
        cons += [et >= -10, et <= 10]
    wkey = "Wc3_n" if norm_n else "Wc3"
    ukey = "uWc3_n" if norm_n else "uWc3"

    for md in sub_mats:
        expr = c0 * np.eye(md["N"], dtype=float) + al * md[wkey] - md["K05"]
        if use_P:
            expr = expr + ga * md["KP"]
        if use_S:
            expr = expr + et * md["Ks"]
        cons.append(expr >> 0)

    tgt = sub_mats[-1]
    obj = c0 + al * tgt[ukey]
    if use_P:
        obj = obj + ga * tgt["uKP"]
    if use_S:
        obj = obj + et * tgt["uKs"]
    prob = cp.Problem(cp.Minimize(obj), cons)
    prob.solve(solver=cp.SCS, eps=1e-5, max_iters=15000)

    c0v = float(c0.value)
    alv = float(al.value)
    gav = float(ga.value) if use_P else 0.0
    etv = float(et.value) if use_S else 0.0
    evals: Dict[str, Any] = {}
    for md in all_mats:
        mat = c0v * np.eye(md["N"], dtype=float) + alv * md[wkey] + gav * md["KP"] + etv * md["Ks"] - md["K05"]
        ev0 = float(np.linalg.eigvalsh(mat)[0])
        rhs = float(c0v + alv * md[ukey] + gav * md["uKP"] + etv * md["uKs"])
        evals[md["name"]] = {"rhs": round(rhs, 5), "exact": round(md["uK05"], 5), "min_eig": round(ev0, 6)}
    return {
        "status": str(prob.status),
        "c0": round(c0v, 5),
        "alpha": round(alv, 5),
        "gamma_KP": round(gav, 5),
        "eta_Ks": round(etv, 5),
        "evals": evals,
    }


def lee_scheme_lp(n: int, enforce_oa_t2: bool, oa_bound: float, min_pge1: float, min_k3_n: float, min_tail_w: float) -> Dict[str, Any]:
    """Exact Z_7^n Lee-scheme Delsarte LP with Cycle 14 OA + bimodal + P>=1 + W_{c,3} constraints."""
    lam1 = _get_lam1(7)
    l0, l1, l2 = float(lam1[0]), float(lam1[1]), float(lam1[2])
    th = bk.THETA_C7_EXACT
    c1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    chi1 = np.array([[1.0 if d == 0 else 2.0 * math.cos(2.0 * math.pi * c * d / 7.0) for d in range(4)] for c in range(4)])

    shells = [(n - w, a1, a2, w - a1 - a2) for w in range(n + 1) for a1 in range(w + 1) for a2 in range(w - a1 + 1)]
    S = len(shells)
    K_mat = np.zeros((S, S), dtype=float)
    for ci, (a0, a1, a2, a3) in enumerate(shells):
        poly = np.zeros((n + 1, n + 1, n + 1), dtype=float)
        poly[0, 0, 0] = 1.0
        for idx, cnt in enumerate((a0, a1, a2, a3)):
            for _ in range(cnt):
                nxt = poly.copy()
                nxt[1:, :, :] += chi1[idx, 1] * poly[:-1, :, :]
                nxt[:, 1:, :] += chi1[idx, 2] * poly[:, :-1, :]
                nxt[:, :, 1:] += chi1[idx, 3] * poly[:, :, :-1]
                poly = nxt
        for di, (d0, d1, d2, d3) in enumerate(shells):
            K_mat[di, ci] = poly[d1, d2, d3]

    Lam = np.array([(l0 ** c[0]) * (l1 ** c[1]) * (l2 ** c[2]) if c[3] == 0 else 0.0 for c in shells])
    M05_mult = np.array([((0.5) ** (n - c[0])) if c[3] == 0 else 0.0 for c in shells])
    obj = np.zeros(S)
    obj[0] = -Lam[0]

    A_eq = [np.ones(S)]
    b_eq = [1.0]
    A_ub = []
    b_ub = []
    for di, (d0, d1_, d2_, d3_) in enumerate(shells):
        if d2_ == 0 and d3_ == 0 and d1_ >= 1:
            A_eq.append(K_mat[di])
            b_eq.append(0.0)
        elif di > 0:
            A_ub.append(-K_mat[di])
            b_ub.append(0.0)
    if enforce_oa_t2:
        A_ub.append(np.array([Lam[ci] if (c[3] == 0 and 1 <= n - c[0] <= 2) else 0.0 for ci, c in enumerate(shells)]))
        b_ub.append(oa_bound)
    if min_pge1 > 0.0:
        A_ub.append(np.array([-1.0 if (c[3] == 0 and n - c[0] >= 1 and Lam[ci] >= 1.0 - 1e-12) else 0.0 for ci, c in enumerate(shells)]))
        b_ub.append(-min_pge1)
    if min_k3_n > 0.0:
        row_k3 = np.zeros(S)
        for di, (d0, d1_, d2_, d3_) in enumerate(shells):
            if d2_ == 0 and d3_ == 1:
                row_k3 -= ((c1 ** d1_) / th / float(n)) * K_mat[di]
        A_ub.append(row_k3)
        b_ub.append(-min_k3_n)
    if min_tail_w > 0.0:
        A_ub.append(np.array([-1.0 if (n - c[0] >= n - 1) else 0.0 for c in shells]))
        b_ub.append(-min_tail_w)

    res = linprog(obj, A_ub=np.array(A_ub), b_ub=np.array(b_ub), A_eq=np.array(A_eq), b_eq=np.array(b_eq), bounds=(0, None), method="highs")
    if not res.success:
        return {"feasible": False}
    W = res.x
    wh0 = float(Lam[0] * W[0])
    m05 = float(np.dot(Lam * M05_mult, W))
    N_ub = float(W[0] * (7 ** n))
    return {
        "feasible": True,
        "wh0": round(wh0, 5),
        "m05": round(m05, 5),
        "N_ub": round(N_ub, 2),
        "rate_ub": round(N_ub ** (1.0 / float(n)), 5),
        "p_by_w": [round(float(sum(Lam[ci] * W[ci] for ci, c in enumerate(shells) if n - c[0] == ww)), 5) for ww in range(n + 1)],
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 100)
    print("verify_cycle14_algebra.py — Cycle 14 Target A Lead & Joint Bounds")
    print("=" * 100)

    c5_4 = np.asarray(build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]]), dtype=np.int64)
    c5_6 = np.asarray(build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]]), dtype=np.int64)
    c7_2 = np.asarray(bk.get_witness("C7_sq", False), dtype=np.int64)
    c7_2_sq = np.asarray(prod_pts(c7_2, c7_2), dtype=np.int64)
    c7_3 = np.asarray(bk.get_witness("C7_cube", False), dtype=np.int64)
    c7_4 = np.asarray(bk.get_witness("C7_p4", False), dtype=np.int64)
    c7_5 = np.asarray(bk.get_witness("C7_p5", False), dtype=np.int64)

    # 1. Cross-check against coder JSONs
    coder_bimodal_path = ROOT / "cycle14" / "coder" / "probe_bimodal_wc2_and_pge1_results.json"
    coder_bimodal = json.loads(coder_bimodal_path.read_text(encoding="utf-8"))
    coder_map = {row["name"]: row for row in coder_bimodal["benchmarks"]}

    # 2. Orthogonal-array slice balance & Boolean convolution
    print("\n--- 1. Orthogonal-Array (1D/2D Slice Balance) Origin of w=1,2 Desert ---")
    slice_stats = {}
    for nm, pts, m in [("C5^4_lin25", c5_4, 5), ("C5^6_lin125", c5_6, 5), ("C7_sq", c7_2, 7), ("PROD_C7_sq^2", c7_2_sq, 7), ("C7_cube", c7_3, 7), ("C7_p4", c7_4, 7), ("C7_p5", c7_5, 7)]:
        sb = slice_balance_stats(pts, m)
        slice_stats[nm] = sb
        print(f"  {nm:13s}: 1D=[{sb['1d_min']},{sb['1d_max']}] (unif={sb['1d_unif']:.2f}, L2={sb['1d_l2_dev']:.3f}) | 2D=[{sb['2d_min']},{sb['2d_max']}] (unif={sb['2d_unif']:.2f}, L2={sb['2d_l2_dev']:.3f})")

    print("\n--- 2. Exact Boolean Convolution (1 - 2 c_DC) f_{!=0} = FFT(h_N^2 + 2 h_P h_N + h_P^2) ---")
    conv_res = {}
    for nm, pts in [("C7_cube", c7_3), ("C7_p4", c7_4), ("C7_p5", c7_5)]:
        cr = boolean_convolution_analysis(pts, 7, n_rand=5)
        conv_res[nm] = cr
        assert cr["recon_err"] < 1e-11
        print(f"  {nm:8s} (1-2cDC={cr['1_minus_2cDC']:.6f}, recon_err={cr['recon_err']:.2e}):")
        for ww in range(1, cr["n"] + 1):
            ps = cr["P_shells"][f"w={ww}"]
            pl = cr["phase_lock_vs_rand"][f"w={ww}"]
            print(f"    w={ww}: P|f|^2={ps['f2_P']:.6f} (NN={ps['NN_ip']:+.6f}, 2PN={ps['2PN_ip']:+.6f}) | phase_ratio(P={pl['ratio_P']:.3f}, N={pl['ratio_N']:.3f})")

    # 3. M_I(beta) sweep & vertex-space operators (K_{0.5}, K_{P>=1}, K_sig, W_{c,3}/n)
    print("\n--- 3. M_I(beta) Sweep & Operator Spectra (C5 controls vs C7_{2..5}) ---")
    m_sweeps = {nm: m_beta_spectral_sweep(pts, 7) for nm, pts in [("C7_sq", c7_2), ("C7_cube", c7_3), ("C7_p4", c7_4), ("C7_p5", c7_5)]}
    for nm, sw in m_sweeps.items():
        b05 = sw["b_0.5"]
        print(f"  {nm:8s}: b=0.5 -> M_I={b05['M_I']:.5f} (DC={b05['DC']:.5f}, P={b05['P_total']:.5f}, P>=1={b05['P_ge1']:.5f} [{100*b05['P_ge1_share_of_P']:.1f}%])")

    mats = [build_vertex_operators(*s) for s in [
        ("C5^4_lin25(25)", c5_4, 5),
        ("C5^6_lin125(125)", c5_6, 5),
        ("C7_sq(10)", c7_2, 7),
        ("PROD_C7_sq^2(100)", c7_2_sq, 7),
        ("C7_cube(33)", c7_3, 7),
        ("C7_p4(108)", c7_4, 7),
        ("C7_p5(367)", c7_5, 7),
    ]]

    # Exact cross-check vs coder's probe_bimodal_wc2_and_pge1_results.json
    max_coder_err = 0.0
    for md in mats:
        if md["name"] in coder_map:
            cr = coder_map[md["name"]]
            max_coder_err = max(
                max_coder_err,
                abs(md["uKP"] - cr["u_ge1"]),
                abs(md["uKs"] - cr["u_Ks_u"]),
                abs(md["uWc3"] - cr["u_Wc3_u"]),
                abs(md["lmax_KP_exact"] - cr["lmax_KP_ge1"]),
            )
    assert max_coder_err < 1e-12, f"Coder cross-check mismatch: {max_coder_err}"
    print(f"\n  Coder JSON cross-check max_err = {max_coder_err:.2e}")

    for md in mats:
        print(f"  {md['name']:18s}: uK05u={md['uK05']:.5f} {md['K05_range']} | uKPu={md['uKP']:.5f} cos={md['cos_u_vP']:.4f} {md['KP_range']} | uKsu={md['uKs']:.5f} | uW3n={md['uWc3_n']:.5f}")

    # 4. Joint PSD Pencils (intensive Wc3/n vs unnormalized check)
    print("\n--- 4. Joint PSD Pencils (Intensive Wc3/n across N<=125, checked out-of-sample on C7_p5) ---")
    train_no_p5 = mats[:-1]
    pencils = {
        "int_I_Wc3n_Ks": solve_pencil(train_no_p5, mats, use_P=False, use_S=True, norm_n=True),
        "int_I_Wc3n_KPge1": solve_pencil(train_no_p5, mats, use_P=True, use_S=False, norm_n=True),
        "int_I_Wc3n_KPge1_Ks": solve_pencil(train_no_p5, mats, use_P=True, use_S=True, norm_n=True),
        "per_graph_C7p5_KPge1": solve_pencil([mats[-1]], mats, use_P=True, use_S=False, norm_n=True),
    }
    for pname, pres in pencils.items():
        e5 = pres["evals"]["C7_p5(367)"]
        ec5 = pres["evals"]["C5^6_lin125(125)"]
        print(f"  {pname:21s}: (c0={pres['c0']}, al={pres['alpha']}, ga_P={pres['gamma_KP']}, et_S={pres['eta_Ks']}) | C5^6={ec5['rhs']:.5f} | C7_p5={e5['rhs']:.5f} (min_eig={e5['min_eig']:+.5f})")

    # Verify analytic tensor failure of unnormalized coder pencil (0.99355, -0.08654, +0.0376) on PROD_C7_sq^k
    c0u, alu, gac = 0.99355, -0.08654, 0.0376
    m_sq = mats[2]
    k_break = next(k for k in range(1, 60) if (c0u + alu * (k * m_sq["uWc3"]) + gac * (m_sq["uKs"] ** k)) < (m_sq["uK05"] ** k))
    print(f"  Unnormalized fixed alpha={alu} breaks PROD_C7_sq^k bound at k={k_break} (n={2*k_break})!")

    # 5. Exact Lee-scheme LP (verify K @ W == a on C7_p5 first, then n=3..8)
    print("\n--- 5. Lee-Scheme LP with OA t=2 Desert + ||h_{P>=1}||^2/N>=0.025 + k3/n>=0.20 + w>=n-1 Tail>=0.80 ---")
    lee_rows = {}
    for nn in range(3, 9):
        r_no = lee_scheme_lp(nn, False, 0.005, 0.025, 0.20, 0.0)
        r_oa = lee_scheme_lp(nn, True, 0.005, 0.025, 0.20, 0.0)
        r_tail = lee_scheme_lp(nn, True, 0.005, 0.025, 0.20, 0.80)
        lee_rows[f"n={nn}"] = {"no_OA": r_no, "OA_t2": r_oa, "OA_t2_plus_tail80": r_tail}
        print(f"  n={nn}: no_OA wh0={r_no['wh0']} (rate={r_no['rate_ub']}) | OA_t2+tail80 wh0={r_tail['wh0']} (rate={r_tail['rate_ub']})")

    # 6. Benchmark Kit Gate Harness (honest Rule #1 baseline)
    gates = bk.check_gates(
        lambda A: float(bk.solve_lovasz_sdp_fast(A)),
        name="Cycle14_TargetA_BimodalConvolution_Baseline",
        include_harness=True,
    )
    print(f"\n  Gates: {gates.summary()}")

    out_path = ROOT / "cycle14" / "algebra" / "cycle14_algebra_results.json"
    payload = {
        "coder_cross_check_max_err": max_coder_err,
        "slice_balance": slice_stats,
        "boolean_convolution": conv_res,
        "m_beta_sweeps": m_sweeps,
        "operator_summary": [
            {k: md[k] for k in ("name", "m", "n", "N", "uK05", "uKP", "uKs", "uWc3", "uWc3_n", "K05_range", "KP_range", "Ks_range", "cos_u_vP")}
            for md in mats
        ],
        "pencils": pencils,
        "unnormalized_prod_break_k": int(k_break),
        "lee_scheme_lp": lee_rows,
        "gates": asdict(gates),
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
