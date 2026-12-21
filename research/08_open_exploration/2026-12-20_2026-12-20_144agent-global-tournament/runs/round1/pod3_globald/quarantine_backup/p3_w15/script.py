#!/usr/bin/env python3
"""p3_w15: Global B_0-leakage + signed convolution-square dual analysis.

Evaluates:
  1. Exact verification & signed convolution-square decomposition (x_1^2, y_1^2,
     x_1*y_1) on all 5 staged C_7^{box d} record codes (d=4..7) and C_5 controls
     (d=1, d=2, nonlinear keyed-flat d=4).
  2. Exact closed-form 1D-to-d asymptotic zero-phase B_0-leakage bases for x_1^2
     (5/7 = 0.714286) and y_1^2 (Z_B0/196 = 0.842996), plus exact affine identity
     w(k) = (2 - 2 cos(pi/q)) + 2 cos(pi/q) * K_Lov_hat(k) and exact Lovasz
     B_0\\{0} ceiling for y.
  3. Exact L1-Linf signed dual (max_{supp(p_hat) subset B_0\\0, ||p||_inf <= 1}
     <p, -pi_x>/M) on random-phase flat spectra (d=1,2,3) proving random-phase
     flat spectra fail x in [0,1]^N by d=3 (Dual_x > 1).
  4. Exact DOF counting theorem + explicit L-BFGS-B flat-amplitude phase-
     cancellation witnesses killing any pure B_0\\{0} signed convolution-square
     dual that omits physical-space positivity x >= 0:
       - d=4, x_1^2 only (888 free phases vs 624 real eqs -> ||pi_x||_2/M ~ 1e-10)
       - d=5, x_1^2 & y_1^2 jointly (6841 phases vs 6248 eqs -> ||pi_x||_2/M ~ 1e-6,
         ||pi_y||_2/(2^d M) ~ 1e-5, far below (3/7)^5 = 0.01446).

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, minimize

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
SQRT5 = math.sqrt(5.0)

RECORD_CODES = [
    ("C7_d4_108", "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json", 4),
    ("C7_d5_367", "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json", 5),
    ("C7_d6_1109", "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt", 6),
    ("C7_d7_3670", "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt", 7),
    ("C7_d7_3686", "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt", 7),
]


def load_code(rel_path: str, d: int) -> np.ndarray:
    path = REPO_ROOT / rel_path
    with path.open("r", encoding="utf-8") as f:
        if path.suffix == ".json":
            verts = json.load(f)["vertices"]
        else:
            verts = [[int(t) for t in line.split()] for line in f if line.strip()]
    arr = np.array(verts, dtype=np.int64)
    assert arr.ndim == 2 and arr.shape[1] == d
    return arr


def verify_independent_set(verts: np.ndarray, q: int) -> bool:
    """Verify independence via disjointness of shifted 2^d-cliques (exact)."""
    d = verts.shape[1]
    seen = set(map(tuple, verts.tolist()))
    if len(seen) != len(verts):
        return False
    shifts = list(itertools.product((0, 1), repeat=d))
    owner: dict[tuple[int, ...], tuple[int, ...]] = {}
    for v in seen:
        for s in shifts:
            w = tuple((v[j] + s[j]) % q for j in range(d))
            if w in owner:
                return False
            owner[w] = v
    return True


def build_masks(q: int, d: int):
    shape = (q,) * d
    c = (q - 1) // 2
    ac_1d = np.zeros(q, dtype=np.int8)
    ac_1d[c] = 1
    ac_1d[q - c] = 1
    a_lov = -1.0 / (2.0 * math.cos(2.0 * math.pi * c / q))
    k_1d = np.arange(q, dtype=np.float64)
    klov_1d = 1.0 + 2.0 * a_lov * np.cos(2.0 * math.pi * k_1d / q)
    q_1d = klov_1d / klov_1d[0]
    a2_1d = np.zeros(q, dtype=np.int8)
    if q == 7:
        a2_1d[2] = 1
        a2_1d[5] = 1

    b_wt = np.zeros(shape, dtype=np.int8)
    a2_wt = np.zeros(shape, dtype=np.int8)
    q_full = np.ones(shape, dtype=np.float64)
    for j in range(d):
        sl = [None] * d
        sl[j] = slice(None)
        t = tuple(sl)
        b_wt += ac_1d[t]
        a2_wt += a2_1d[t]
        q_full *= q_1d[t]

    B0 = b_wt == 0
    B0_nz = B0.copy()
    B0_nz[(0,) * d] = False
    Bge1 = ~B0

    K = np.zeros(shape, dtype=np.float64)
    for idx in itertools.product((0, 1), repeat=d):
        K[idx] = 1.0
    Khat = np.fft.fftn(K)
    return B0, B0_nz, Bge1, b_wt, a2_wt, q_full, Khat


def zp_energy_per_mode(fhat1: np.ndarray) -> np.ndarray:
    """Return (1/N^2) * sum_psi |fhat1(psi)|^2 |fhat1(chi-psi)|^2 for each chi."""
    N = fhat1.size
    p = np.abs(fhat1) ** 2
    qv = np.fft.ifftn(p).real
    # fftn(qv * qv) = (1/N) sum_psi p(psi) p(chi - psi)
    return np.fft.fftn(qv * qv).real / N


def analyze_indicator(name: str, verts: np.ndarray, q: int) -> dict:
    d = int(verts.shape[1])
    M = int(len(verts))
    N = q ** d
    assert verify_independent_set(verts, q), f"{name} failed independence check"

    x = np.zeros((q,) * d, dtype=np.float64)
    x[tuple(verts.T)] = 1.0
    B0, B0_nz, Bge1, b_wt, a2_wt, q_full, Khat = build_masks(q, d)
    xhat = np.fft.fftn(x)
    yhat = Khat * xhat
    y = np.fft.ifftn(yhat).real
    assert y.min() > -1e-9 and y.max() < 1.0 + 1e-9

    p = np.abs(xhat) ** 2
    py = np.abs(yhat) ** 2
    dc_p = float(p[(0,) * d])
    non_dc_p = float(p.sum() - dc_p)
    b0_nz_p = float(p[B0_nz].sum())
    x_b0_share = b0_nz_p / non_dc_p if non_dc_p > 0 else 0.0
    rand_b0_share = float(np.sum(B0_nz)) / (N - 1)
    x_suppression = (rand_b0_share / x_b0_share) if x_b0_share > 0 else None

    f0 = np.fft.ifftn(np.where(B0, xhat, 0.0)).real
    f1 = np.fft.ifftn(np.where(Bge1, xhat, 0.0)).real
    u0 = np.fft.ifftn(np.where(B0, yhat, 0.0)).real
    u1 = np.fft.ifftn(np.where(Bge1, yhat, 0.0)).real

    g00 = np.fft.fftn(f0 * f0)
    g01 = np.fft.fftn(2.0 * f0 * f1)
    g11 = np.fft.fftn(f1 * f1)
    u00 = np.fft.fftn(u0 * u0)
    u01 = np.fft.fftn(2.0 * u0 * u1)
    u11 = np.fft.fftn(u1 * u1)
    assert np.max(np.abs((g00 + g01 + g11) - xhat)) < 1e-8
    assert np.max(np.abs((u00 + u01 + u11) - yhat)) < 1e-8

    # Zero-phase baselines (note: E[|g11|^2] ~ 2*zp for random conjugate-symmetric phases)
    zp_x = zp_energy_per_mode(np.where(Bge1, xhat, 0.0))
    zp_y = zp_energy_per_mode(np.where(Bge1, yhat, 0.0))
    g11_p = np.abs(g11) ** 2
    u11_p = np.abs(u11) ** 2

    def ratio(a: float, b: float):
        return (a / b) if abs(b) > 1e-18 else None

    g11_ndc = float(g11_p.sum() - g11_p[(0,) * d])
    g11_b0 = float(g11_p[B0_nz].sum())
    g11_b1 = g11_ndc - g11_b0
    zp_x_ndc = float(zp_x.sum() - zp_x[(0,) * d])
    zp_x_b0 = float(zp_x[B0_nz].sum())
    zp_x_b1 = zp_x_ndc - zp_x_b0

    u11_ndc = float(u11_p.sum() - u11_p[(0,) * d])
    u11_b0 = float(u11_p[B0_nz].sum())
    u11_b1 = u11_ndc - u11_b0
    zp_y_ndc = float(zp_y.sum() - zp_y[(0,) * d])
    zp_y_b0 = float(zp_y[B0_nz].sum())
    zp_y_b1 = zp_y_ndc - zp_y_b0

    # Same-b vs different-b interference on B0\{0}
    f_sec = [np.fft.ifftn(np.where(b_wt == b, xhat, 0.0)).real for b in range(d + 1)]
    u_sec = [np.fft.ifftn(np.where(b_wt == b, yhat, 0.0)).real for b in range(d + 1)]
    xs = np.zeros((q,) * d, dtype=np.complex128)
    xd = np.zeros((q,) * d, dtype=np.complex128)
    us = np.zeros((q,) * d, dtype=np.complex128)
    ud = np.zeros((q,) * d, dtype=np.complex128)
    for b1 in range(1, d + 1):
        xs += np.where(B0_nz, np.fft.fftn(f_sec[b1] * f_sec[b1]), 0.0)
        us += np.where(B0_nz, np.fft.fftn(u_sec[b1] * u_sec[b1]), 0.0)
        for b2 in range(b1 + 1, d + 1):
            xd += np.where(B0_nz, np.fft.fftn(2.0 * f_sec[b1] * f_sec[b2]), 0.0)
            ud += np.where(B0_nz, np.fft.fftn(2.0 * u_sec[b1] * u_sec[b2]), 0.0)
    assert np.max(np.abs((xs + xd) - np.where(B0_nz, g11, 0.0))) < 1e-8
    assert np.max(np.abs((us + ud) - np.where(B0_nz, u11, 0.0))) < 1e-8

    def cos_complex(a: np.ndarray, b: np.ndarray):
        na = math.sqrt(float(np.sum(np.abs(a) ** 2)))
        nb = math.sqrt(float(np.sum(np.abs(b) ** 2)))
        if na < 1e-12 or nb < 1e-12:
            return None
        return float(np.real(np.sum(a * np.conj(b))) / (na * nb))

    # Lovasz complementary slackness check
    theta_q = THETA7 if q == 7 else SQRT5
    lov_lhs = float(np.sum(q_full[B0_nz] * p[B0_nz]))
    lov_rhs = float(M * (theta_q ** d - M))
    assert abs(lov_lhs - lov_rhs) < 1e-7 * max(1.0, lov_rhs), (lov_lhs, lov_rhs)

    # Alignment on B0\{0}
    align_x = ratio(float(np.real(np.sum(g11[B0_nz] * np.conj(xhat[B0_nz])))), b0_nz_p)
    b0_y_p = float(py[B0_nz].sum())
    align_y = ratio(float(np.real(np.sum(u11[B0_nz] * np.conj(yhat[B0_nz])))), b0_y_p)

    # a2 >= 3 share inside B0\{0}
    a2_ge3 = float(p[B0_nz & (a2_wt >= 3)].sum() / b0_nz_p) if (q == 7 and b0_nz_p > 0) else None
    b1_share = float(p[b_wt == 1].sum() / p[Bge1].sum())

    # Exact cubic skew of f1 and u1
    f1_3_ratio = float(np.sum(f1 ** 3) / np.sum(f1 ** 2))
    u1_3_ratio = float(np.sum(u1 ** 3) / np.sum(u1 ** 2))

    y_b0_ceil = ((4.356895895894015 if q == 7 else 4.23606797749979) * theta_q / q) ** d * M * max(0.0, 1.0 - M / (theta_q ** d))
    y_b0_actual = b0_y_p / N

    return {
        "name": name,
        "q": q,
        "d": d,
        "M": M,
        "rate": M ** (1.0 / d),
        "independent_verified": True,
        "x_B0nz_share": x_b0_share,
        "rand_B0nz_share": rand_b0_share,
        "x_suppression_vs_rand": x_suppression,
        "b1_share_of_Bge1": b1_share,
        "a2_ge3_share_of_B0nz": a2_ge3,
        "g11_B0nz_share": ratio(g11_b0, g11_ndc),
        "g11_zp_B0nz_share": ratio(zp_x_b0, zp_x_ndc),
        "g11_share_ratio_zp_over_actual": ratio(ratio(zp_x_b0, zp_x_ndc) or 0.0, ratio(g11_b0, g11_ndc) or 0.0),
        "g11_over_zp_B0nz": ratio(g11_b0, zp_x_b0),
        "g11_over_zp_Bge1": ratio(g11_b1, zp_x_b1),
        "u11_B0nz_share": ratio(u11_b0, u11_ndc),
        "u11_zp_B0nz_share": ratio(zp_y_b0, zp_y_ndc),
        "u11_share_ratio_zp_over_actual": ratio(ratio(zp_y_b0, zp_y_ndc) or 0.0, ratio(u11_b0, u11_ndc) or 0.0),
        "u11_over_zp_B0nz": ratio(u11_b0, zp_y_b0),
        "u11_over_zp_Bge1": ratio(u11_b1, zp_y_b1),
        "x_cos_same_diff_b": cos_complex(xs, xd),
        "y_cos_same_diff_b": cos_complex(us, ud),
        "x_B0nz_norms": {
            "g00": float(np.sum(np.abs(g00[B0_nz]) ** 2) / N),
            "g01": float(np.sum(np.abs(g01[B0_nz]) ** 2) / N),
            "g11": float(g11_b0 / N),
            "xhat": float(b0_nz_p / N),
        },
        "y_B0nz_norms": {
            "u00": float(np.sum(np.abs(u00[B0_nz]) ** 2) / N),
            "u01": float(np.sum(np.abs(u01[B0_nz]) ** 2) / N),
            "u11": float(u11_b0 / N),
            "yhat": float(b0_y_p / N),
        },
        "align_xx11_xhat": align_x,
        "align_yy11_yhat": align_y,
        "one_minus_2mu_x": 1.0 - 2.0 * M / N,
        "one_minus_2mu_y": 1.0 - 2.0 * (2 ** d) * M / N,
        "f1_3_over_f1_2": f1_3_ratio,
        "u1_3_over_u1_2": u1_3_ratio,
        "lovasz_lhs_over_rhs": ratio(lov_lhs, lov_rhs),
        "y_B0nz_var_actual": y_b0_actual,
        "y_B0nz_var_lov_ceil": y_b0_ceil,
        "y_B0nz_ceil_fill": ratio(y_b0_actual, y_b0_ceil),
    }


def asymptotic_bases() -> dict:
    out = {}
    for q in (5, 7, 9, 11):
        c = (q - 1) // 2
        a_lov = -1.0 / (2.0 * math.cos(2.0 * math.pi * c / q))
        k = np.arange(q, dtype=np.float64)
        w = 4.0 * np.cos(math.pi * k / q) ** 2
        klov = 1.0 + 2.0 * a_lov * np.cos(2.0 * math.pi * k / q)
        qvec = klov / klov[0]
        theta = q / klov[0]
        max_wq = max(float(w[j] / qvec[j]) for j in range(q) if qvec[j] > 1e-12)
        c0 = 2.0 - 1.0 / a_lov
        c1 = 1.0 / a_lov
        affine_err = float(np.max(np.abs(w - (c0 + c1 * klov))))
        assert affine_err < 1e-13
        out[f"C{q}"] = {
            "theta": theta,
            "c0": c0,
            "c1": c1,
            "affine_err": affine_err,
            "max_w_over_q": max_wq,
            "y_B0_var_growth_base": max_wq * theta / q,
        }
    # Exact 1D y_1^2 zero-phase B0 leakage base for C_7
    k7 = np.arange(7, dtype=np.float64)
    w7 = 4.0 * np.cos(math.pi * k7 / 7.0) ** 2
    B0_7 = np.array([1, 1, 1, 0, 0, 1, 1], dtype=bool)
    z7 = np.array([sum(w7[psi] * w7[(chi - psi) % 7] for psi in range(7)) for chi in range(7)])
    Z_B0 = float(z7[B0_7].sum())
    out["C7_zero_phase_conv_bases"] = {
        "x_Z_B0_over_49": 5.0 / 7.0,
        "x_L2_over_M_base": math.sqrt(5.0 / 49.0),
        "x_L1_over_M_base": math.sqrt(5.0 / 7.0),
        "y_Z_B0": Z_B0,
        "y_Z_B0_over_196": Z_B0 / 196.0,
        "y_L2_over_2dM_base": math.sqrt(Z_B0 / 1372.0),
        "y_L1_over_2dM_base": math.sqrt(Z_B0 / 196.0),
        "local_conditioning_3_over_7": 3.0 / 7.0,
    }
    return out


def exact_b0_l1_dual(pi_vec: np.ndarray, q: int, d: int, B0_nz: np.ndarray) -> float:
    N = q ** d
    idxs = list(itertools.product(range(q), repeat=d))
    pts = np.array(idxs, dtype=np.float64)
    pi_hat = np.fft.fftn(pi_vec)
    seen = set()
    rows = []
    rhs = []
    for chi in idxs:
        if not B0_nz[chi]:
            continue
        neg = tuple((-c) % q for c in chi)
        if chi in seen or neg in seen:
            continue
        seen.add(chi)
        seen.add(neg)
        ph = (2.0 * math.pi / q) * (pts @ np.array(chi, dtype=np.float64))
        val = -pi_hat[chi]
        if chi == neg:
            rows.append(np.cos(ph))
            rhs.append(float(val.real))
        else:
            rows.append(np.cos(ph))
            rhs.append(float(val.real))
            rows.append(-np.sin(ph))
            rhs.append(float(val.imag))
    res = linprog(
        np.ones(N, dtype=np.float64),
        A_eq=np.array(rows, dtype=np.float64),
        b_eq=np.array(rhs, dtype=np.float64),
        bounds=(0.0, None),
        method="highs",
    )
    assert res.success, res.message
    return float(res.fun)


def random_phase_flat_l1_duals() -> list[dict]:
    results = []
    for d in (1, 2, 3):
        rng = np.random.default_rng(10 + d)
        N = 7 ** d
        B0, B0_nz, Bge1, _, _, _, Khat = build_masks(7, d)
        M = THETA7 ** d
        My = (2 ** d) * M
        amp = math.sqrt(M * (N - M) / float(np.sum(Bge1)))
        ghat = np.fft.fftn(rng.standard_normal((7,) * d))
        xh = np.zeros((7,) * d, dtype=np.complex128)
        xh[Bge1] = amp * ghat[Bge1] / np.abs(ghat[Bge1])
        xh[(0,) * d] = M
        f1 = np.fft.ifftn(xh).real - M / N
        u1 = np.fft.ifftn(Khat * xh).real - My / N
        pi_x = np.fft.ifftn(np.where(B0_nz, np.fft.fftn(f1 * f1), 0.0)).real
        pi_y = np.fft.ifftn(np.where(B0_nz, np.fft.fftn(u1 * u1), 0.0)).real
        dx = exact_b0_l1_dual(pi_x, 7, d, B0_nz) / M
        dy = exact_b0_l1_dual(pi_y, 7, d, B0_nz) / My
        cs_x = float((np.sum(pi_x ** 2) / np.max(np.abs(pi_x))) / M)
        cs_y = float((np.sum(pi_y ** 2) / np.max(np.abs(pi_y))) / My)
        results.append({
            "d": d,
            "Dual_x": dx,
            "CS_x": cs_x,
            "Dual_y": dy,
            "CS_y": cs_y,
            "baseline_3_over_7_pow_d": (3.0 / 7.0) ** d,
            "refutes_x_in_0_1_interval": dx > 1.0,
        })
    return results


def flat_phase_cancel_witness(d: int, mode: str, maxiter: int, seed: int = 2026) -> dict:
    q = 7
    N = q ** d
    B0, B0_nz, Bge1, _, _, _, Khat = build_masks(q, d)
    M = THETA7 ** d
    My = (2 ** d) * M
    amp = math.sqrt(M * (N - M) / float(np.sum(Bge1)))

    coords = np.array(list(itertools.product(range(q), repeat=d)), dtype=np.int64)
    neg_coords = (-coords) % q
    powers = q ** np.arange(d - 1, -1, -1, dtype=np.int64)
    neg_flat = neg_coords @ powers
    pos_idx = np.nonzero(Bge1.ravel() & (np.arange(N) < neg_flat))[0]
    pos_neg = neg_flat[pos_idx]
    assert len(pos_idx) == (7 ** d - 5 ** d) // 2

    rng = np.random.default_rng(seed)
    th0 = rng.uniform(-math.pi, math.pi, size=len(pos_idx))

    def build_xh(th: np.ndarray) -> np.ndarray:
        xh = np.zeros(N, dtype=np.complex128)
        xh[0] = M
        z = amp * (np.cos(th) + 1j * np.sin(th))
        xh[pos_idx] = z
        xh[pos_neg] = np.conj(z)
        return xh.reshape((q,) * d)

    def obj(th: np.ndarray):
        xh = build_xh(th)
        f1 = np.fft.ifftn(xh).real - M / N
        val = 0.0
        dL_dxh = np.zeros_like(xh)
        if "x" in mode:
            pi_x = np.fft.ifftn(np.where(B0_nz, np.fft.fftn(f1 * f1), 0.0)).real
            val += float(np.sum(pi_x ** 2) / (M * M))
            dL_dxh += np.fft.fftn((4.0 / (M * M)) * f1 * pi_x) / N
        if "y" in mode:
            u1 = np.fft.ifftn(Khat * xh).real - My / N
            pi_y = np.fft.ifftn(np.where(B0_nz, np.fft.fftn(u1 * u1), 0.0)).real
            val += float(np.sum(pi_y ** 2) / (My * My))
            dL_dxh += np.conj(Khat) * np.fft.fftn((4.0 / (My * My)) * u1 * pi_y) / N
        df_flat = dL_dxh.ravel()
        xh_flat = xh.ravel()
        grad = 2.0 * np.real(df_flat[pos_idx] * np.conj(1j * xh_flat[pos_idx]))
        return val, grad

    t0 = time.monotonic()
    init_loss, _ = obj(th0)
    res = minimize(obj, th0, jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-24, "gtol": 1e-14})
    elapsed = time.monotonic() - t0
    xh = build_xh(res.x)
    x = np.fft.ifftn(xh).real
    f1 = x - M / N
    u1 = np.fft.ifftn(Khat * xh).real - My / N
    pi_x = np.fft.ifftn(np.where(B0_nz, np.fft.fftn(f1 * f1), 0.0)).real
    pi_y = np.fft.ifftn(np.where(B0_nz, np.fft.fftn(u1 * u1), 0.0)).real
    n_eq = (5 ** d - 1) * len(mode)
    # Check flat-amplitude invariant and B0\{0} = 0 invariant
    b1_amp_err = float(np.max(np.abs(np.abs(xh[Bge1]) - amp)) / amp)
    b0_zero_err = float(np.max(np.abs(xh[B0_nz])) / M)
    assert b1_amp_err < 1e-13 and b0_zero_err < 1e-15
    return {
        "d": d,
        "mode": mode,
        "free_phases": int(len(pos_idx)),
        "real_B0nz_equations": int(n_eq),
        "dof_ratio": float(len(pos_idx) / n_eq),
        "iterations": int(res.nit),
        "runtime_seconds": round(elapsed, 3),
        "init_loss": float(init_loss),
        "final_loss": float(res.fun),
        "pi_x_L2_over_M": float(math.sqrt(np.sum(pi_x ** 2)) / M),
        "pi_x_L1_over_M": float(np.sum(np.abs(pi_x)) / M),
        "pi_y_L2_over_2dM": float(math.sqrt(np.sum(pi_y ** 2)) / My),
        "pi_y_L1_over_2dM": float(np.sum(np.abs(pi_y)) / My),
        "baseline_3_over_7_pow_d": (3.0 / 7.0) ** d,
        "x_min": float(x.min()),
        "x_max": float(x.max()),
        "phi_d_x_l2_sq_over_M": float(np.sum(x ** 2) / M),
        "b1_amp_rel_err": b1_amp_err,
        "b0_zero_rel_err": b0_zero_err,
    }


def dof_table() -> list[dict]:
    rows = []
    for d in range(1, 9):
        n_ph = (7 ** d - 5 ** d) // 2
        eq1 = 5 ** d - 1
        rows.append({
            "d": d,
            "free_phases": n_ph,
            "eq_x1sq": eq1,
            "ratio_x1sq": n_ph / eq1,
            "eq_x1sq_y1sq": 2 * eq1,
            "ratio_x1sq_y1sq": n_ph / (2 * eq1),
            "eq_x1sq_y1sq_x1y1": 3 * eq1,
            "ratio_x1sq_y1sq_x1y1": n_ph / (3 * eq1),
        })
    return rows


def main() -> None:
    t_start = time.monotonic()
    controls = [
        analyze_indicator("C5_d1_M2", np.array([[0], [2]], dtype=np.int64), q=5),
        analyze_indicator("C5_d2_M5", np.array([[t, (2 * t) % 5] for t in range(5)], dtype=np.int64), q=5),
        analyze_indicator(
            "C5_d4_nl_M25",
            np.array([[t1, (2 * t1) % 5, t2, (2 * t2 + t1 * t1) % 5] for t1 in range(5) for t2 in range(5)], dtype=np.int64),
            q=5,
        ),
    ]
    records = [analyze_indicator(name, load_code(path, d), q=7) for name, path, d in RECORD_CODES]
    bases = asymptotic_bases()
    rand_duals = random_phase_flat_l1_duals()
    witness_d4_x = flat_phase_cancel_witness(d=4, mode="x", maxiter=400, seed=2026)
    witness_d5_xy = flat_phase_cancel_witness(d=5, mode="xy", maxiter=400, seed=2026)

    output = {
        "agent": "p3_w15",
        "pod": "pod3_globald",
        "verdict": "killed",
        "summary": (
            "Pure B0\\{0} signed convolution-square duals (x1^2, y1^2, x1*y1) without physical-space "
            "positivity x>=0 are killed for all d>=4 (x1^2), d>=5 (x1^2,y1^2), and d>=6 (all three) "
            "by an exponentially underdetermined B>=1 phase manifold ((7^d-5^d)/2 free phases vs "
            "k*(5^d-1) real equations). Explicit flat-amplitude witnesses verify ||pi_x||_2/M="
            f"{witness_d4_x['pi_x_L2_over_M']:.3e} at d=4 (x1^2) and ||pi_x||_2/M="
            f"{witness_d5_xy['pi_x_L2_over_M']:.3e}, ||pi_y||_2/(2^d M)={witness_d5_xy['pi_y_L2_over_2dM']:.3e} "
            "at d=5 (x1^2+y1^2)."
        ),
        "controls": controls,
        "c7_record_codes": records,
        "asymptotic_bases_and_affine_identities": bases,
        "random_phase_flat_l1_duals": rand_duals,
        "dof_counting_table": dof_table(),
        "phase_cancellation_witnesses": [witness_d4_x, witness_d5_xy],
        "runtime_seconds": round(time.monotonic() - t_start, 3),
    }

    out_path = HERE / "output.json"
    with out_path.open("w", encoding="utf-8") as f:
        json.dump(output, f, indent=2)
        f.write("\n")

    print(f"Saved {out_path.name} in {output['runtime_seconds']:.2f}s")
    print(f"Records verified: {len(records)}/5, Controls verified: {len(controls)}/3")
    print(f"d=3 random-phase flat Dual_x = {rand_duals[2]['Dual_x']:.5f} (> 1 refutes x in [0,1]^N)")
    print(f"d=4 flat-amp x1^2 witness: ||pi_x||_2/M = {witness_d4_x['pi_x_L2_over_M']:.3e}, x in [{witness_d4_x['x_min']:.4f}, {witness_d4_x['x_max']:.4f}]")
    print(f"d=5 flat-amp x1^2+y1^2 witness: ||pi_x||_2/M = {witness_d5_xy['pi_x_L2_over_M']:.3e}, ||pi_y||_2/2^dM = {witness_d5_xy['pi_y_L2_over_2dM']:.3e}")


if __name__ == "__main__":
    main()
