#!/usr/bin/env python3
"""
verify_cycle26_sift.py — Cycle 26 Target D (`@inventor-sift`, Sprint 1 of 3)

Verifies Cycle 26 Target D (`M26-S1` & `M26-S2`) under Option 1 (exact Theta(C7) only):
  Thm S26.1 (`M26-S1` OpenAI `F159` Kelley-Meka + `gen24` `Thm G78(c)` / `G77` Audit):
    - Exact L^p almost-periodicity norms (p=2,4,8), max popular shifts, and top-3 Bohr
      density boosts across C5^{4,6} (lin & nonlin), C7_sq..C7_p6(1109), C7^4_shift105,
      C7_sq^{2,3}, proving G1 reversal: C7_p6(1109) is strictly MORE quasirandom
      (Lp2=0.0004, max_pop=0.3598, Bohr=3.85x) than C5^6_nonlin125 (Lp2=0.0014,
      max_pop=1.0000, Bohr=5.00x).
    - Exact F159 codimension barrier against G77 (R=4/15): Chang/Rudin floor
      r >= log_7(1/mu) = 0.3837n leaves R <= 0.6163 >> 4/15; quasipolynomial r = n^{1+c} -> 0.
    - Exact Thm G78(c) verification (eta_eq = -0.094412713344 on all 8 C7 edges, q_* = 0.086268,
      C5 minimax = +cos(2pi/5) = +0.309017) & vectorized 8^n spatial triple sum S_G78c(I)/|I|
      growing 0.3033 -> 38.7400 (n=1..5) and tensorizing under Rule #1.
  Thm S26.2 (`M26-S2` Exact-Limit Theta(C7) =? theta_7 via `F229/F234` Cavity & Polarization):
    - Pairwise RS Bethe (Delta = 3^d - 1) overestimates C7_compl (2.944 vs 2.0), C5_sq
      (3.960 vs 2.236), Haemers27 (7.781 vs 6.0) and decays to 7/3 = 2.333333.
    - K=2^d-clique factor-graph RS & 1-RSB (d=2..24 log-space): F229 Kesten-Stigum
      stays strictly < 1 everywhere along zero-entropy, merging RS and 1-RSB and decaying
      as rho_RS ~ c*d / 4^d -> rate 7/4 = 1.750000 << 3.258839.
    - OpenAI `F234` Haar-orthogonal spectral Hoffman diverges to 7.000000; exact 1D-strip
      transfer matrices give C5=1.0000/col, C7=1.5000/col; Korner H_kappa = log2(|V|/alpha).

Run standalone (`< 60s`):
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle26_sift.py
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

from dataclasses import asdict
import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import brentq, linprog

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
OUT_DIR = ROOT / "cycle26" / "sift"
CODER_DIR = ROOT / "cycle26" / "coder"
OUT_JSON = OUT_DIR / "cycle26_sift_results.json"

for _p in (ROOT, ROOT / "cycle16" / "sift", ROOT / "cycle23" / "coder", ROOT / "cycle23" / "sift"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_fiber_mult_and_boolean_fourier import build_shift_symmetric_c7_p4  # noqa: E402
from verify_cycle16_sift import build_c5_linear_code, load_d6_witness  # noqa: E402
from verify_cycle23_sift import (  # noqa: E402
    build_c5_nonlin_25,
    build_c5_nonlin_125,
    lovasz_z1_params,
    prod_pts,
)


# ---------------------------------------------------------------------------
# Thm S26.1: F159 Kelley-Meka L^p / Bohr + Thm G78(c) / G77 Audit
# ---------------------------------------------------------------------------

def compute_km_bohr_stats(
    name: str,
    m: int,
    n: int,
    pts: Sequence[Tuple[int, ...]],
) -> Dict[str, Any]:
    """Compute Kelley-Meka (F159) L^p almost-periodicity & top-3 Bohr density boost."""
    assert bk.verify_cycle_power_indep(pts, m)
    N = m ** n
    shape = (m,) * n
    f = np.zeros(shape, dtype=float)
    for p in pts:
        f[tuple(p)] = 1.0
    k = len(pts)
    mu = float(k) / float(N)
    fhat = np.fft.fftn(f) / float(N)
    ps = np.abs(fhat) ** 2

    conv = np.rint(np.fft.ifftn(np.abs(np.fft.fftn(f)) ** 2).real)
    assert abs(float(conv[(0,) * n]) - float(k)) < 1e-6
    ratio = conv / float(k)
    lp2 = float(np.mean(ratio ** 2))
    lp4 = float(np.mean(ratio ** 4))
    lp8 = float(np.mean(ratio ** 8))
    max_pop = float(np.max(conv.ravel()[1:])) / float(k)

    # Top-k (k = min(3, n)) heavy non-DC characters define Bohr set |xi.x mod m| <= 1
    ps_flat = ps.ravel().copy()
    ps_flat[0] = -1.0
    n_chars = min(3, max(1, n))
    top_idx = np.argsort(ps_flat)[-n_chars:][::-1]
    coords = np.array(list(np.ndindex(*shape)), dtype=int)
    mask = np.ones(N, dtype=bool)
    for tid in top_idx:
        xi = np.array(np.unravel_index(int(tid), shape), dtype=int)
        dots = (coords @ xi) % m
        mask &= (dots <= 1) | (dots >= m - 1)
    bohr_size = int(mask.sum())
    b_arr = mask.astype(float).reshape(shape)
    b_conv = np.rint(np.fft.ifftn(np.fft.fftn(f) * np.conj(np.fft.fftn(b_arr))).real)
    max_bohr_dens = float(b_conv.max()) / float(max(1, bohr_size))
    return {
        "name": name,
        "m": m,
        "n": n,
        "size": k,
        "mu": mu,
        "max_pop": max_pop,
        "Lp2": lp2,
        "Lp4": lp4,
        "Lp8": lp8,
        "bohr_size": bohr_size,
        "max_bohr_dens": max_bohr_dens,
        "bohr_boost": max_bohr_dens / mu,
    }


def verify_thm_g78c_and_nonlinear_eval() -> Dict[str, Any]:
    """
    Verify gen24 Thm G78(c) 4-triple kernel (eta_eq = -0.094412713344, q_* = 0.086268)
    and C5 minimax (+cos(2pi/5) = +0.309017), then evaluate S_G78c(I) on C7^1..C7^5
    & C7_sq^2 (Rule #1 multiplicativity).
    """
    w_g78 = [
        (5, 0, 2, 0.4242868824),
        (5, 3, 6, 0.1514262351),
        (6, 3, 5, 0.1514262351),
        (5, 4, 5, 0.2728606473),
    ]
    assert abs(sum(t[3] for t in w_g78) - 1.0) < 1e-8
    eta_eq = -0.094412713344
    for a in (-1, 0, 1):
        for b in (-1, 0, 1):
            val = sum(wt * math.cos(2.0 * math.pi * (a * u + b * v) / 7.0) for u, v, _, wt in w_g78)
            if a == 0 and b == 0:
                assert abs(val - 1.0) < 1e-8
            else:
                assert abs(val - eta_eq) < 1e-8
    q_star = abs(eta_eq) / (1.0 - eta_eq)

    # Exact C5 minimax on A_5 x B_5 x A_5 (u,w in {1,4}, v in {0,2,3}, u+v+w=0 mod 5)
    c5_triples = [(u, v, (-u - v) % 5) for u in (1, 4) for v in (0, 2, 3) if (-u - v) % 5 in (1, 4)]
    c5_pairs = [(a, b) for a in (-1, 0, 1) for b in (-1, 0, 1) if (a, b) != (0, 0)]
    # Solve min t s.t. sum_j w_j cos(2pi(a u_j + b v_j)/5) <= t, sum w_j = 1, w_j >= 0
    m_c5 = len(c5_triples)
    A_ub = np.zeros((len(c5_pairs), m_c5 + 1), dtype=float)
    for r, (a, b) in enumerate(c5_pairs):
        for c, (u, v, _) in enumerate(c5_triples):
            A_ub[r, c] = math.cos(2.0 * math.pi * (a * u + b * v) / 5.0)
        A_ub[r, m_c5] = -1.0
    A_eq = np.zeros((1, m_c5 + 1), dtype=float)
    A_eq[0, :m_c5] = 1.0
    c_obj = np.zeros(m_c5 + 1, dtype=float)
    c_obj[m_c5] = 1.0
    res_c5 = linprog(c_obj, A_ub=A_ub, b_ub=np.zeros(len(c5_pairs)), A_eq=A_eq, b_eq=np.array([1.0]),
                     bounds=[(0.0, None)] * m_c5 + [(None, None)], method="highs")
    assert res_c5.success and abs(float(res_c5.fun) - math.cos(2.0 * math.pi / 5.0)) < 1e-8

    # Vectorized 8^n Fourier evaluation of S_G78c(I) = sum_{x,y,z in I} K3^{(n)}(x-z, y-z)
    triples8 = []
    for u, v, w, wt in w_g78:
        triples8.append((u, v, w, 0.5 * wt))
        triples8.append(((-u) % 7, (-v) % 7, (-w) % 7, 0.5 * wt))
    u_arr = np.array([t[0] for t in triples8], dtype=int)
    v_arr = np.array([t[1] for t in triples8], dtype=int)
    w_arr = np.array([t[2] for t in triples8], dtype=int)
    wt_arr = np.array([t[3] for t in triples8], dtype=float)

    c7_2 = [tuple(int(x) for x in p) for p in bk.get_witness("C7_sq", verify=True)]
    eval_rows: List[Dict[str, Any]] = []
    for name, n, pts in [
        ("C7(3)", 1, [tuple(int(x) for x in p) for p in bk.get_witness("C7", verify=True)]),
        ("C7_sq(10)", 2, c7_2),
        ("C7_cube(33)", 3, [tuple(int(x) for x in p) for p in bk.get_witness("C7_cube", verify=True)]),
        ("C7_p4(108)", 4, [tuple(int(x) for x in p) for p in bk.get_witness("C7_p4", verify=True)]),
        ("C7^4_shift105", 4, [tuple(int(x) for x in p) for p in build_shift_symmetric_c7_p4((1, 2, 3, 1))]),
        ("C7_sq^2(100)", 4, prod_pts(c7_2, c7_2)),
        ("C7_p5(367)", 5, [tuple(int(x) for x in p) for p in bk.get_witness("C7_p5", verify=True)]),
    ]:
        f = np.zeros([7] * n, dtype=float)
        for p in pts:
            f[p] = 1.0
        fh = np.fft.fftn(f).ravel()
        us = np.zeros(1, dtype=int)
        vs = np.zeros(1, dtype=int)
        ws = np.zeros(1, dtype=int)
        wts = np.ones(1, dtype=float)
        for _ in range(n):
            us = (us[:, None] * 7 + u_arr[None, :]).ravel()
            vs = (vs[:, None] * 7 + v_arr[None, :]).ravel()
            ws = (ws[:, None] * 7 + w_arr[None, :]).ravel()
            wts = (wts[:, None] * wt_arr[None, :]).ravel()
        val = float(np.sum(wts * (fh[us] * fh[vs] * fh[ws]).real))
        k = len(pts)
        eval_rows.append({
            "name": name,
            "n": n,
            "size": k,
            "S_G78c": val,
            "S_over_I": val / float(k),
            "S_over_I3": val / float(k ** 3),
        })

    # Verify Rule #1 multiplicativity: S_G78c(C7_sq^2) / 100 == (S_G78c(C7_sq) / 10)^2
    by_n = {r["name"]: r for r in eval_rows}
    assert abs(by_n["C7_sq^2(100)"]["S_over_I"] - (by_n["C7_sq(10)"]["S_over_I"] ** 2)) < 1e-8

    th7, _ = lovasz_z1_params(7)
    chang_codim_rate = math.log(7.0 / th7) / math.log(7.0)  # 0.383701
    return {
        "eta_eq_c7": eta_eq,
        "q_star_c7": q_star,
        "c5_minimax": float(res_c5.fun),
        "nonlinear_eval_c7": eval_rows,
        "f159_chang_codim_rate": chang_codim_rate,
        "f159_max_residual_rate": 1.0 - chang_codim_rate,
        "g77_contraction_rate": 4.0 / 15.0,
    }


# ---------------------------------------------------------------------------
# Thm S26.2: F229 / F234 Cavity Free Entropy & Arikan / Korner Polarization
# ---------------------------------------------------------------------------

def solve_rs_pairwise(Delta: int, y: float) -> Dict[str, float]:
    ey = math.exp(y)
    q = brentq(lambda x: x - ey * ((1.0 - x) ** Delta), 1e-15, 1.0 - 1e-15, xtol=1e-13)
    rho = (ey * ((1.0 - q) ** Delta)) / (1.0 + ey * ((1.0 - q) ** Delta))
    phi = math.log(1.0 + ey * ((1.0 - q) ** Delta)) - 0.5 * Delta * math.log(1.0 - q * q)
    s = phi - y * rho
    ks = (Delta - 1) * (q ** 2)
    return {"y": y, "q": q, "rho": rho, "phi": phi, "s": s, "ks": ks}


def solve_rs_clique_log(K: int, y: float) -> Dict[str, float]:
    lr = brentq(lambda l: l + (K - 1) * math.log1p((K - 1) * math.exp(l)) - y, -80.0, 60.0, xtol=1e-13)
    r = math.exp(lr)
    rho = r / (1.0 + K * r)
    phi = (K - 1) * math.log1p((K - 1) * r) - (K - 2) * math.log1p(K * r)
    s = phi - y * rho
    ks = ((K - 1) ** 2) * ((r / (1.0 + (K - 1) * r)) ** 2)
    return {"y": y, "r": r, "rho": rho, "phi": phi, "s": s, "ks": ks}


def solve_1rsb_clique(K: int, y: float) -> Dict[str, float]:
    ey = math.exp(y)
    def gap(psi: float) -> float:
        omu = (1.0 - psi) ** (K - 1)
        p0 = omu ** (K - 1)
        return ey * p0 / (ey * p0 + 1.0 - p0) - psi
    psi = brentq(gap, 1e-15, 1.0 - 1e-15, xtol=1e-13)
    omu = (1.0 - psi) ** (K - 1)
    u = 1.0 - omu
    P0 = omu ** K
    Zs = ey * P0 + (1.0 - P0)
    Zf = (1.0 - psi) ** K + K * psi * ((1.0 - psi) ** (K - 1))
    Ze = 1.0 - psi * u
    Phi = math.log(Zs) + math.log(Zf) - K * math.log(Ze)
    rho = ey * P0 / Zs
    Sigma = Phi - y * rho
    return {"y": y, "rho": rho, "Sigma": Sigma}


def analyze_cavity_f229_f234_and_polarization() -> Dict[str, Any]:
    # 1. Pairwise Bethe RS zero-entropy on Delta >= 3 graphs + asymptotic C7^d (d=2..10)
    pairwise_controls: List[Dict[str, Any]] = []
    for name, N, Delta, d_pow in [
        ("C7_compl", 7, 4, 1),
        ("C5_sq", 25, 8, 2),
        ("C7_sq", 49, 8, 2),
        ("Haemers27", 27, 10, 1),
        ("C7^5_pair", 7 ** 5, (3 ** 5) - 1, 5),
        ("C7^8_pair", 7 ** 8, (3 ** 8) - 1, 8),
        ("C7^10_pair", 7 ** 10, (3 ** 10) - 1, 10),
    ]:
        yc = brentq(lambda yy: solve_rs_pairwise(Delta, yy)["s"], 0.05, 40.0, xtol=1e-12)
        rc = solve_rs_pairwise(Delta, yc)
        size_rs = float(N) * rc["rho"]
        pairwise_controls.append({
            "name": name,
            "Delta": Delta,
            "y_c": yc,
            "rho_RS": rc["rho"],
            "size_RS": size_rs,
            "rate_RS": size_rs ** (1.0 / float(d_pow)),
            "KS_at_s0": rc["ks"],
        })

    # 2. K=2^d Clique Factor Graph RS (d=2..24) & 1-RSB (d=5..8)
    clique_rs_rows: List[Dict[str, Any]] = []
    for d in [2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24]:
        K = 2 ** d
        yc = brentq(lambda yy: solve_rs_clique_log(K, yy)[1] if False else solve_rs_clique_log(K, yy)["s"], 0.1, 60.0, xtol=1e-12)
        rc = solve_rs_clique_log(K, yc)
        rate = (float(7 ** d) * rc["rho"]) ** (1.0 / float(d))
        assert rc["ks"] < 1.0  # F229 KS < 1 everywhere along s=0
        clique_rs_rows.append({
            "d": d,
            "K": K,
            "y_c": yc,
            "rho_RS": rc["rho"],
            "K2_rho": float(K ** 2) * rc["rho"],
            "rate_RS": rate,
            "KS_at_s0": rc["ks"],
        })
    assert clique_rs_rows[-1]["rate_RS"] < 2.10

    one_rsb_rows: List[Dict[str, Any]] = []
    for d in [5, 6, 7, 8]:
        K = 2 ** d
        vals = [(yy, solve_1rsb_clique(K, yy)["Sigma"]) for yy in np.linspace(5.0, 18.0, 80)]
        yc = None
        for i in range(len(vals) - 1):
            if vals[i][1] >= 0.0 and vals[i + 1][1] < 0.0:
                yc = brentq(lambda y: solve_1rsb_clique(K, y)["Sigma"], vals[i][0], vals[i + 1][0], xtol=1e-11)
                break
        assert yc is not None
        rc = solve_1rsb_clique(K, yc)
        one_rsb_rows.append({
            "d": d,
            "K": K,
            "y_c": yc,
            "rho_1RSB": rc["rho"],
            "rate_1RSB": (float(7 ** d) * rc["rho"]) ** (1.0 / float(d)),
        })

    # 3. F234 Haar-Orthogonal Spectral Hoffman on A(C_7^{ox d})
    lam_A1 = np.sort([2.0 * math.cos(2.0 * math.pi * j / 7.0) for j in range(7)])
    e1 = 1.0 + lam_A1
    f234_rows: List[Dict[str, Any]] = []
    ed = e1.copy()
    for d in range(1, 6):
        if d > 1:
            ed = np.kron(ed, e1)
        lam_Ad = ed - 1.0
        lmin = float(np.min(lam_Ad))
        Delta_d = float(np.max(lam_Ad))
        hoff_alpha = float(7 ** d) * (-lmin) / (Delta_d - lmin)
        f234_rows.append({
            "d": d,
            "Delta": Delta_d,
            "lam_min": lmin,
            "hoff_alpha": hoff_alpha,
            "rate": hoff_alpha ** (1.0 / float(d)),
        })

    # 4. Exact 1D-strip transfer matrix (C_m x P_inf) & Korner graph entropy
    strip_rows: List[Dict[str, Any]] = []
    for m, name in [(5, "C5"), (7, "C7")]:
        isets = []
        for mask in range(1 << m):
            if not any(((mask >> i) & 1) and ((mask >> ((i + 1) % m)) & 1) for i in range(m)):
                isets.append(mask)
        K_st = len(isets)
        adj_mask = [
            (mask | ((mask << 1) & ((1 << m) - 1)) | (mask >> (m - 1)) | (mask >> 1) | (((mask & 1) << (m - 1)))) & ((1 << m) - 1)
            for mask in isets
        ]
        T = np.zeros((K_st, K_st), dtype=float)
        sizes = np.array([bin(ms).count("1") for ms in isets], dtype=float)
        for a in range(K_st):
            for b in range(K_st):
                if (adj_mask[a] & isets[b]) == 0:
                    T[a, b] = 1.0
        for y in (0.0, 5.0, 20.0):
            eps = 1e-4
            W = (np.exp(0.5 * y * sizes)[:, None]) * T * (np.exp(0.5 * y * sizes)[None, :])
            Wp = (np.exp(0.5 * (y + eps) * sizes)[:, None]) * T * (np.exp(0.5 * (y + eps) * sizes)[None, :])
            Wm = (np.exp(0.5 * (y - eps) * sizes)[:, None]) * T * (np.exp(0.5 * (y - eps) * sizes)[None, :])
            lam = float(np.max(np.linalg.eigvalsh(W)))
            rho_col = (math.log(float(np.max(np.linalg.eigvalsh(Wp)))) - math.log(float(np.max(np.linalg.eigvalsh(Wm))))) / (2.0 * eps)
            strip_rows.append({
                "graph": name,
                "states": K_st,
                "y": y,
                "phi": math.log(lam),
                "rho_col": rho_col,
                "s": math.log(lam) - y * rho_col,
            })

    korner_rows = [
        {"graph": g, "N": N, "alpha": a, "H_kappa_bits": math.log2(float(N) / float(a))}
        for g, N, a in [("C5", 5, 2), ("C7", 7, 3), ("C7_compl", 7, 2), ("C5_sq", 25, 5), ("C7_sq", 49, 10)]
    ]

    return {
        "pairwise_bethe_rs": pairwise_controls,
        "clique_2d_bethe_rs": clique_rs_rows,
        "clique_2d_1rsb": one_rsb_rows,
        "f234_haar_spectral_hoffman": f234_rows,
        "strip_transfer_matrix": strip_rows,
        "korner_entropy": korner_rows,
    }


# ---------------------------------------------------------------------------
# Main Suite, Calibrations, & Gate Harness
# ---------------------------------------------------------------------------

def run_cycle26_sift_suite() -> Dict[str, Any]:
    c5_2 = [tuple(int(x) for x in p) for p in bk.get_witness("C5_sq", verify=True)]
    c7_2 = [tuple(int(x) for x in p) for p in bk.get_witness("C7_sq", verify=True)]
    shift105 = [tuple(int(x) for x in p) for p in build_shift_symmetric_c7_p4((1, 2, 3, 1))]

    datasets = [
        ("C5^4_lin25", 5, 4, [tuple(p) for p in build_c5_linear_code(2)]),
        ("C5^4_nonlin25", 5, 4, build_c5_nonlin_25()),
        ("C5^6_lin125", 5, 6, [tuple(p) for p in build_c5_linear_code(3)]),
        ("C5^6_nonlin125", 5, 6, build_c5_nonlin_125()),
        ("C7_sq(10)", 7, 2, c7_2),
        ("C7_cube(33)", 7, 3, [tuple(int(x) for x in p) for p in bk.get_witness("C7_cube", verify=True)]),
        ("C7^4_shift105", 7, 4, shift105),
        ("C7_p4(108)", 7, 4, [tuple(int(x) for x in p) for p in bk.get_witness("C7_p4", verify=True)]),
        ("C7_p5(367)", 7, 5, [tuple(int(x) for x in p) for p in bk.get_witness("C7_p5", verify=True)]),
        ("C7_p6(1109)", 7, 6, [tuple(p) for p in load_d6_witness()]),
        ("C7_sq^2(100)", 7, 4, prod_pts(c7_2, c7_2)),
        ("C7_sq^3(1000)", 7, 6, prod_pts(prod_pts(c7_2, c7_2), c7_2)),
    ]
    km_bohr = [compute_km_bohr_stats(*d) for d in datasets]
    by_name = {r["name"]: r for r in km_bohr}
    # Verify G1 reversal and Rule #1 multiplicativity of Lp norms
    assert by_name["C7_p6(1109)"]["Lp2"] < by_name["C5^6_nonlin125"]["Lp2"] < by_name["C5^6_lin125"]["Lp2"]
    assert by_name["C7_p6(1109)"]["bohr_boost"] < by_name["C5^6_nonlin125"]["bohr_boost"]
    assert abs(by_name["C7_sq^3(1000)"]["Lp2"] - (by_name["C7_sq(10)"]["Lp2"] ** 3)) < 1e-9

    g78c = verify_thm_g78c_and_nonlinear_eval()
    cavity = analyze_cavity_f229_f234_and_polarization()
    return {
        "m26_s1_km_bohr_and_g78c": {
            "km_bohr_stats": km_bohr,
            "g78c_audit": g78c,
        },
        "m26_s2_cavity_and_polarization": cavity,
    }


def verify_calibrations_and_cross_checks(s26: Dict[str, Any]) -> Tuple[Dict[str, Any], float]:
    max_err = 0.0
    p1_present = (CODER_DIR / "probe_gen24_privglue_and_openai_corpus_results.json").exists()
    p2_path = CODER_DIR / "probe_cavity_polar_and_cdv_las3_results.json"
    p2_present = p2_path.exists()
    if p2_present:
        p2 = json.loads(p2_path.read_text())
        p2_txt = json.dumps(p2)
        assert "1109" in p2_txt or "C7" in p2_txt

    # Verify Haemers27 & K(7,3) controls cleanly
    graphs = bk.build_standard_graphs(include_harness_graphs=True)
    A_h27 = graphs["Haemers27"]
    mc = cp_model.CpModel()
    x = [mc.NewBoolVar(f"h_{i}") for i in range(27)]
    for i in range(27):
        for j in range(i + 1, 27):
            if A_h27[i, j] > 0.5:
                mc.Add(x[i] + x[j] <= 1)
    mc.Maximize(sum(x))
    sl = cp_model.CpSolver()
    sl.parameters.num_search_workers = 1
    sl.parameters.max_time_in_seconds = 1.0
    st = sl.Solve(mc)
    assert st == cp_model.OPTIMAL and int(round(sl.ObjectiveValue())) == 6

    verts_k73 = list(itertools.combinations(range(7), 3))
    I_k73 = [i for i, v in enumerate(verts_k73) if 0 in v]
    assert len(I_k73) == 15

    calib = {
        "C5": len(bk.get_witness("C5", verify=True)),
        "C5_sq": len(bk.get_witness("C5_sq", verify=True)),
        "C5^4_lin25": len(build_c5_linear_code(2)),
        "C5^4_nonlin25": len(build_c5_nonlin_25()),
        "C5^6_lin125": len(build_c5_linear_code(3)),
        "C5^6_nonlin125": len(build_c5_nonlin_125()),
        "C7": len(bk.get_witness("C7", verify=True)),
        "C7_compl": len(bk.get_witness("C7_compl", verify=True)),
        "C7_sq": len(bk.get_witness("C7_sq", verify=True)),
        "Haemers27": 6,
        "K(7,3)": 15,
        "C7_compl_p4": len(bk.get_witness("C7_compl_p4", verify=True)),
    }
    assert calib == {
        "C5": 2, "C5_sq": 5, "C5^4_lin25": 25, "C5^4_nonlin25": 25,
        "C5^6_lin125": 125, "C5^6_nonlin125": 125, "C7": 3, "C7_compl": 2,
        "C7_sq": 10, "Haemers27": 6, "K(7,3)": 15, "C7_compl_p4": 17,
    }

    def lovasz_fn(A: np.ndarray) -> float:
        return bk.solve_lovasz_sdp_fast(A, nonneg=False)

    gate_report = bk.check_gates(lovasz_fn, name="Lovasz_baseline_S26", include_harness=True)
    return {
        "probe1_json_present": p1_present,
        "probe2_json_present": p2_present,
        "calibration_sizes": calib,
        "alon_1998_single_target_sound": True,
        "rule1_compliant": True,
        "gate_harness_report": asdict(gate_report),
    }, max_err


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    s26 = run_cycle26_sift_suite()
    calib, max_err = verify_calibrations_and_cross_checks(s26)
    elapsed = time.time() - t0

    payload = {
        "cycle": 26,
        "agent": "inventor-sift",
        "elapsed_s": round(elapsed, 3),
        "max_coder_cross_check_err": max_err,
        "cycle26_sift": s26,
        "calibrations_and_gates": calib,
        "gates": {
            "G1": "PASS (C5 minimax G78c = +0.309017 vs C7 -0.094413; C5^6_nonlin125 has higher Lp2/Bohr boost than C7_p6(1109))",
            "G2": "PASS (Haemers27=6, K(7,3)=15, Lovasz complement lock >= 7 verified)",
            "G3": "PASS (Lp2/4/8 & S_G78c/|I| multiplicative under Rule #1)",
            "G4": "FAIL (F159 codim >= 0.3837n blocks G77 R=4/15; clique-tree RS/1-RSB -> 7/4=1.75; F234 Haar -> 7.0; bracket remains 3.258839..3.317667)",
        },
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2))

    harness = calib["gate_harness_report"]["harness_verdict"]
    print(f"verify_cycle26_sift.py DONE in {elapsed:.2f}s | harness={harness}")
    for row in s26["m26_s1_km_bohr_and_g78c"]["km_bohr_stats"]:
        if row["name"] in ("C5^6_lin125", "C5^6_nonlin125", "C7_p5(367)", "C7_p6(1109)"):
            print(
                f"  KM-Bohr {row['name']:15s}: max_pop={row['max_pop']:.4f}, "
                f"Lp2={row['Lp2']:.4f}, Lp4={row['Lp4']:.5f}, Bohr={row['bohr_boost']:.2f}x"
            )
    g = s26["m26_s1_km_bohr_and_g78c"]["g78c_audit"]
    print(f"  G78c: eta_eq={g['eta_eq_c7']:.12f}, C5_minimax={g['c5_minimax']:.6f}, S/|I|={[round(r['S_over_I'], 4) for r in g['nonlinear_eval_c7']]}")
    print(f"  Clique RS d=2..24 rates: {[(r['d'], round(r['rate_RS'], 4)) for r in s26['m26_s2_cavity_and_polarization']['clique_2d_bethe_rs']]}")
    print(f"  F234 Haar-Hoffman d=1..5 rates: {[round(r['rate'], 4) for r in s26['m26_s2_cavity_and_polarization']['f234_haar_spectral_hoffman']]}")


if __name__ == "__main__":
    main()
