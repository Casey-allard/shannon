#!/usr/bin/env python3
"""
p4_h1_psd_g78c.py — Plane 4 Hypothesis P4-H1.v1:
PSD-Controlled Non-Factorizable Global Lift of Thm G78(c) Equalized 4-Triple Asymmetry.

Evaluates:
  1. Exact Thm G78(c) 4-triple equalized kernel K_eq (eta_eq = -0.094412713344 on all 8 C_7 edges,
     q_* = 0.086267924516, C_5 minimax = +cos(2pi/5) = +0.309017) and its non-factorized global
     Zero-Truncated Bernoulli lift Psi_3^(d) across the full calibration suite:
     C5(2), C5^2(5), C5^4_lin25, C5^4_nonlin25, C5^6_lin125, C5^6_nonlin125,
     C7(3), C7_sq(10), C7_cube(33), C7_p4(108), C7^4_shift105, C7_sq^2(100), C7_p5(367).
  2. Exact Fourier-3pt PSD matrix H_{u,v} = fhat(u) conj(fhat(v)) fhat(v-u) satisfying
     0 <= H <= |Gamma| diag(|fhat(u)|^2), diagnosing why S26.1's unnormalized S_G78c/|I|
     explodes 0.3033 -> 38.74 and testing PSD-Cauchy-Schwarz & density-normalized taming.
  3. Exact B_n-symmetry-reduced 3-point PSD Moment SDP (M_3 >= 0, M_comp = Y_2 - M_3 >= 0,
     Y_2 >= y_1^2/|Gamma| J, S_3 symmetry, y_3 >= 0, edge vanishing) on:
       C_5, C_7, C_5^{box 2}, C_7^{box 2}, C_7^{box 3}
     cross-checked against unreduced SDP on C_5, C_7, C_5^{box 2}, C_7^{box 2}.
  4. Exact supermultiplicativity theorem (Thm P4-1a):
       M_comp^{(G x H)} = M_comp^{(G)} ox Y_2^{(H)} + M_3^{(G)} ox M_comp^{(H)} >= 0
     verified numerically on all pairs, tracking multi-copy rate scaling B_{3pt}(C_7^{box n})^{1/n},
     Lovasz 2-pt primal infeasibility margin inside the 3-pt PSD cone, PSD-tamed min/max bounds
     on <K_eq, y_3>/y_1 and <Psi_3^(n-1), y_3>/y_1, and dual energy overlap with G78(c)'s
     A_1 x (B_1 cap C_1) x A_1 frequency channel.

Run standalone:
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 \
    /home/callard/shannon/.venv/bin/python -B -u -W error p4_h1_psd_g78c.py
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

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np

PLANE4_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4")
REFEREE_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/referee")
C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
for _p in (str(REFEREE_DIR), str(C7_NEW_MATH)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import referee_audit_kit as rak  # noqa: E402
import benchmark_kit as bk  # noqa: E402

OUT_JSON = PLANE4_DIR / "p4_h1_results.json"

TH5 = math.sqrt(5.0)
TH7 = (7.0 * math.cos(math.pi / 7.0)) / (1.0 + math.cos(math.pi / 7.0))
A1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))


# =============================================================================
# Section 1: Exact Thm G78(c) Kernel Construction & Witness Evaluation
# =============================================================================

def build_g78c_exact_1d() -> Dict[str, Any]:
    """Solve exact 3x3 cyclotomic system for Thm G78(c) 4-triple equalized kernel."""
    c1 = math.cos(2.0 * math.pi / 7.0)
    c2 = math.cos(4.0 * math.pi / 7.0)
    c3 = math.cos(6.0 * math.pi / 7.0)
    cos7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)

    M3 = np.array([
        [1.0, 2.0, 1.0],
        [c2 - 1.0, c1 + c2 - 2.0 * c3, c2 - c3],
        [0.0, c1 - c3, c2 - c1],
    ], dtype=np.float64)
    w1, w2, w3 = np.linalg.solve(M3, np.array([1.0, 0.0, 0.0]))
    w4 = w2
    assert w1 > 0 and w2 > 0 and w3 > 0 and abs(w1 - w2 - w3) < 1e-13
    eta_eq = float(w1 + (1.0 - w1) * c3)
    q_star = (-eta_eq) / (1.0 - eta_eq)

    trips4 = [((5, 0, 2), float(w1)), ((5, 3, 6), float(w2)), ((5, 4, 5), float(w3)), ((6, 3, 5), float(w4))]
    for (u, v, w), _ in trips4:
        assert u in (1, 2, 5, 6) and v in (0, 3, 4) and w in (1, 2, 5, 6) and (u + v + w) % 7 == 0

    K1 = np.zeros((7, 7), dtype=np.float64)
    for a in range(7):
        for b in range(7):
            K1[a, b] = sum(wt * cos7[(u * a + v * b) % 7] for (u, v, _), wt in trips4)

    assert abs(K1[0, 0] - 1.0) < 1e-13
    for a in (0, 1, 6):
        for b in (0, 1, 6):
            if a or b:
                assert abs(K1[a, b] - eta_eq) < 1e-13

    # Symmetrized S_3 average of K1(a, b) under (0, a, b) permutations
    K1_s3 = np.zeros((7, 7), dtype=np.float64)
    for a in range(7):
        for b in range(7):
            orbit = [
                (a, b),
                (b, a),
                ((-a) % 7, (b - a) % 7),
                ((b - a) % 7, (-a) % 7),
                ((a - b) % 7, (-b) % 7),
                ((-b) % 7, (a - b) % 7),
            ]
            K1_s3[a, b] = sum(K1[x, y] for x, y in orbit) / 6.0

    # Exact C_5 minimax on A_5 x B_5 x A_5
    cos5 = np.array([math.cos(2.0 * math.pi * k / 5.0) for k in range(5)], dtype=np.float64)
    t5 = [(u, v, (-u - v) % 5) for u in (1, 4) for v in (0, 2, 3) if ((-u - v) % 5) in (1, 4)]
    ep5 = [(a, b) for a in (0, 1, 4) for b in (0, 1, 4) if a or b]
    M5 = np.array([[cos5[(u * a + v * b) % 5] for (u, v, _) in t5] for (a, b) in ep5], dtype=np.float64)
    w5_var = cp.Variable(len(t5), nonneg=True)
    t5_var = cp.Variable()
    p5 = cp.Problem(cp.Minimize(t5_var), [M5 @ w5_var <= t5_var, cp.sum(w5_var) == 1.0])
    p5.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert p5.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) and abs(float(p5.value) - math.cos(2.0 * math.pi / 5.0)) < 1e-10
    w5 = np.asarray(w5_var.value, dtype=np.float64)
    c5_minimax_val = float(p5.value)
    K1_c5 = np.zeros((5, 5), dtype=np.float64)
    for a in range(5):
        for b in range(5):
            K1_c5[a, b] = sum(float(w5[idx]) * cos5[(u * a + v * b) % 5] for idx, (u, v, _) in enumerate(t5))

    return {
        "weights": {"w1": float(w1), "w2": float(w2), "w3": float(w3), "w4": float(w4)},
        "eta_eq": eta_eq,
        "q_star": float(q_star),
        "c5_minimax": c5_minimax_val,
        "trips4": trips4,
        "trips5": [(t5[i], float(w5[i])) for i in range(len(t5)) if w5[i] > 1e-12],
        "K1_c7": K1,
        "K1_c7_s3": K1_s3,
        "K1_c5": K1_c5,
    }


def eval_g78c_on_witness(
    name: str,
    m: int,
    n: int,
    pts: Sequence[Tuple[int, ...]],
    trips: List[Tuple[Tuple[int, int, int], float]],
    q_star: float | None,
) -> Dict[str, Any]:
    """
    Exact Fourier evaluation of:
      - S_factorized(I) = sum_{x,y,z in I} K1^{ox n}(x-z, y-z)
      - S_bern_psi(I)   = sum_{x,y,z in I} Psi_3^(n-1)(x-z, y-z) (non-factorized Zero-Truncated Bernoulli, m=7)
      - PSD Cauchy-Schwarz ceiling sum W(u,v,w) |fhat(u)| |fhat(v)| |fhat(w)|
      - Direct Fourier-PSD matrix H_{u,v} = fhat(u) conj(fhat(v)) fhat(v-u) check (for m^n <= 400)
    """
    ok, n_w, dim_w, err = rak.verify_cycle_power_indep_exact(pts, m)
    assert ok and dim_w == n, f"Witness {name} failed exact IS check: {err}"

    shape = (m,) * n
    f = np.zeros(shape, dtype=np.float64)
    for p in pts:
        f[tuple(p)] = 1.0
    fh = np.fft.fftn(f).ravel()
    k = len(pts)

    # Expand symmetric (+ and -) triples
    triples_sym: List[Tuple[int, int, int, float]] = []
    for (u, v, w), wt in trips:
        triples_sym.append((u, v, w, 0.5 * wt))
        triples_sym.append(((-u) % m, (-v) % m, (-w) % m, 0.5 * wt))

    u_arr = np.array([t[0] for t in triples_sym], dtype=np.int64)
    v_arr = np.array([t[1] for t in triples_sym], dtype=np.int64)
    w_arr = np.array([t[2] for t in triples_sym], dtype=np.int64)
    wt_arr = np.array([t[3] for t in triples_sym], dtype=np.float64)

    # Factorized kernel evaluation via exact tensor product of triples (for n <= 6, |trips_sym| <= 8)
    # For m=5 (|trips_sym|<=8, n=6 -> 8^6=262144) or m=7 (n<=5 -> 8^5=32768), fits easily in < 20 MB!
    # Deduplicate identical (u,v,w) in 1D first to reduce branching factor!
    agg1d: Dict[Tuple[int, int, int], float] = {}
    for u, v, w, wt in triples_sym:
        agg1d[(u, v, w)] = agg1d.get((u, v, w), 0.0) + wt
    u1 = np.array([t[0] for t in agg1d], dtype=np.int64)
    v1 = np.array([t[1] for t in agg1d], dtype=np.int64)
    w1 = np.array([t[2] for t in agg1d], dtype=np.int64)
    wt1 = np.array([agg1d[t] for t in agg1d], dtype=np.float64)

    us = np.zeros(1, dtype=np.int64)
    vs = np.zeros(1, dtype=np.int64)
    ws = np.zeros(1, dtype=np.int64)
    wts = np.ones(1, dtype=np.float64)
    for _ in range(n):
        us = (us[:, None] * m + u1[None, :]).ravel()
        vs = (vs[:, None] * m + v1[None, :]).ravel()
        ws = (ws[:, None] * m + w1[None, :]).ravel()
        wts = (wts[:, None] * wt1[None, :]).ravel()

    prod_triple = fh[us] * fh[vs] * fh[ws]
    s_fac = float(np.sum(wts * prod_triple.real))
    cs_ceil = float(np.sum(wts * np.abs(fh[us]) * np.abs(fh[vs]) * np.abs(fh[ws])))
    rho_cs = s_fac / cs_ceil if cs_ceil > 1e-15 else 0.0

    # Non-factorized Zero-Truncated Bernoulli Psi_3^(n-1) evaluation (for m=7):
    # q_* + (1 - q_*) K_eq has 1D triples: (0,0,0) with weight q_*, plus (1-q_*) * agg1d.
    # For n <= 5, 9^5 = 59,049 terms -> exact in milliseconds!
    psi_val = None
    psi_over_I = None
    psi_over_I3 = None
    if q_star is not None and n <= 5:
        agg_b = dict(agg1d)
        for key in list(agg_b.keys()):
            agg_b[key] *= (1.0 - q_star)
        agg_b[(0, 0, 0)] = agg_b.get((0, 0, 0), 0.0) + q_star
        ub = np.array([t[0] for t in agg_b], dtype=np.int64)
        vb = np.array([t[1] for t in agg_b], dtype=np.int64)
        wb = np.array([t[2] for t in agg_b], dtype=np.int64)
        wtb = np.array([agg_b[t] for t in agg_b], dtype=np.float64)

        us_b = np.zeros(1, dtype=np.int64)
        vs_b = np.zeros(1, dtype=np.int64)
        ws_b = np.zeros(1, dtype=np.int64)
        wts_b = np.ones(1, dtype=np.float64)
        for _ in range(n):
            us_b = (us_b[:, None] * m + ub[None, :]).ravel()
            vs_b = (vs_b[:, None] * m + vb[None, :]).ravel()
            ws_b = (ws_b[:, None] * m + wb[None, :]).ravel()
            wts_b = (wts_b[:, None] * wtb[None, :]).ravel()

        raw_bern = float(np.sum(wts_b * (fh[us_b] * fh[vs_b] * fh[ws_b]).real))
        # Subtract q_*^n * fh[0]^3 and divide by (1 - q_*^n)
        qn = q_star ** n
        psi_val = (raw_bern - qn * (float(k) ** 3)) / (1.0 - qn)
        psi_over_I = psi_val / float(k)
        psi_over_I3 = psi_val / float(k ** 3)

    # Verify exact Fourier-3pt PSD relation 0 <= H <= |Gamma| diag(|fhat|^2) for small N <= 343
    psd_check = None
    N = m ** n
    if N <= 343:
        # Build H_{u,v} = fhat(u) * conj(fhat(v)) * fhat((v - u) mod m)
        coords = np.array(list(itertools.product(range(m), repeat=n)), dtype=np.int64)
        pows = (m ** np.arange(n - 1, -1, -1, dtype=np.int64))
        diff_idx = (((coords[None, :, :] - coords[:, None, :]) % m) @ pows)
        H = np.outer(fh, np.conj(fh)) * fh[diff_idx]
        H = 0.5 * (H + H.conj().T)
        D_upper = float(N) * np.diag(np.abs(fh) ** 2)
        min_eig_H = float(np.min(np.linalg.eigvalsh(H)))
        min_eig_comp = float(np.min(np.linalg.eigvalsh(D_upper - H)))
        assert min_eig_H >= -1e-7 and min_eig_comp >= -1e-7
        psd_check = {
            "min_eig_H": min_eig_H,
            "min_eig_comp": min_eig_comp,
        }

    return {
        "name": name,
        "m": m,
        "n": n,
        "size": k,
        "S_fac": s_fac,
        "S_fac_over_I": s_fac / float(k),
        "S_fac_over_I3": s_fac / float(k ** 3),
        "CS_ceiling": cs_ceil,
        "rho_CS": rho_cs,
        "Psi_bern": psi_val,
        "Psi_bern_over_I": psi_over_I,
        "Psi_bern_over_I3": psi_over_I3,
        "fourier_psd_check": psd_check,
    }


# =============================================================================
# Section 2: Exact B_n-Symmetry-Reduced 3-Point PSD Moment SDP
# =============================================================================

def _generate_bn_group(n: int) -> List[Tuple[Tuple[int, ...], Tuple[int, ...]]]:
    """All 2^n * n! signed permutations (perm, signs) in B_n."""
    elems = []
    for perm in itertools.permutations(range(n)):
        for signs in itertools.product((-1, 1), repeat=n):
            elems.append((perm, signs))
    return elems


def _apply_bn(v: Tuple[int, ...], perm: Tuple[int, ...], signs: Tuple[int, ...], m: int) -> Tuple[int, ...]:
    return tuple((signs[i] * v[perm[i]]) % m for i in range(len(v)))


def _is_edge_vec(v: Tuple[int, ...], m: int) -> bool:
    """True iff v != 0 and all coords have Lee dist <= 1 mod m."""
    if all(x == 0 for x in v):
        return False
    return all(min(x, m - x) <= 1 for x in v)


def build_bn_wedderburn_basis(m: int, n: int) -> Tuple[np.ndarray, List[Tuple[int, int]]]:
    """
    Build exact real orthogonal block-diagonalization matrix Q (N x N) decomposing the
    permutation representation of B_n on Z_m^n into real isotypic/irreducible subspaces
    using deterministic commutant diagonalization + invariance verification.
    Actually even better: find the exact irreducible invariant subspaces via deterministic
    generic B_n-invariant symmetric matrix R = (1/|B_n|) sum_g P_g Z P_g^T, then cluster
    eigenvalues by multiplicity d_k and extract ONE canonical block per irrep!
    Wait: for an SDP on B_n-invariant symmetric matrices A, if a real irrep of dim d_k
    occurs with multiplicity m_k, then in an adapted orthonormal basis A becomes
    block-diagonal with d_k IDENTICAL copies of an m_k x m_k symmetric matrix!
    We can extract an exact orthonormal basis of each single representative m_k x m_k block
    by using the exact real irreducible representations of B_n (n = 1, 2, 3)!
    """
    verts = list(itertools.product(range(m), repeat=n))
    N = len(verts)
    v2i = {v: i for i, v in enumerate(verts)}
    G = _generate_bn_group(n)
    g_perms = []
    for perm, signs in G:
        p_idx = np.array([v2i[_apply_bn(v, perm, signs, m)] for v in verts], dtype=np.int64)
        g_perms.append(p_idx)

    # Exact explicit real irreducible representations of B_n for n=1, 2, 3:
    # We build the projection operator P_rho^{(0,0)} = (d_rho / |G|) sum_{g in G} rho(g)_{0,0} P_g!
    # The column space of P_rho^{(0,0)} has EXACT dimension m_rho (the multiplicity of irrep rho!),
    # and for EVERY B_n-invariant symmetric matrix A, A >= 0 iff U_rho^T A U_rho >= 0 for EVERY irrep rho!
    # That reduces an N x N PSD matrix to tiny m_rho x m_rho blocks with ZERO approximation!
    irreps: List[Tuple[str, int, List[float]]] = []

    if n == 1:
        # B_1 = Z_2: signs in {+1, -1}
        irreps.append(("triv", 1, [1.0 for _, s in G]))
        irreps.append(("sgn", 1, [float(s[0]) for _, s in G]))
    elif n == 2:
        # B_2 = D_4 (order 8): four 1D irreps + one 2D standard irrep
        def perm_sgn2(p: Tuple[int, ...]) -> float:
            return 1.0 if p == (0, 1) else -1.0

        irreps.append(("1d_++", 1, [1.0 for _, _ in G]))
        irreps.append(("1d_+-", 1, [perm_sgn2(p) for p, _ in G]))
        irreps.append(("1d_-+", 1, [float(s[0] * s[1]) for _, s in G]))
        irreps.append(("1d_--", 1, [perm_sgn2(p) * float(s[0] * s[1]) for p, s in G]))
        # 2D standard representation on R^2: (rho(g) e_0)_0 = s[0] if p[0]==0 else 0
        irreps.append(("2d_std", 2, [float(s[0]) if p[0] == 0 else 0.0 for p, s in G]))
    elif n == 3:
        # B_3 (order 48): 10 real irreducible representations (hyperoctahedral group!)
        # Signed permutation matrix M(p, s) in O(3): (M e_j)_i = s[i] * delta_{p[i], j}
        def mat3(p: Tuple[int, ...], s: Tuple[int, ...]) -> np.ndarray:
            M = np.zeros((3, 3), dtype=np.float64)
            for i in range(3):
                M[i, p[i]] = float(s[i])
            return M

        def perm_sgn3(p: Tuple[int, ...]) -> float:
            inv = (p[0] > p[1]) + (p[0] > p[2]) + (p[1] > p[2])
            return -1.0 if (inv % 2) else 1.0

        def sign_prod3(s: Tuple[int, ...]) -> float:
            return float(s[0] * s[1] * s[2])

        # Standard 2D irrep of S_3 on {(x,y,z): x+y+z=0}, unit vector e0 = (1,-1,0)/sqrt(2)
        e0_2d = np.array([1.0, -1.0, 0.0], dtype=np.float64) / math.sqrt(2.0)

        def s3_2d_00(p: Tuple[int, ...]) -> float:
            # Permutation matrix P_p applied to e0_2d: (P_p v)_i = v_{p[i]}
            pv = np.array([e0_2d[p[i]] for i in range(3)], dtype=np.float64)
            return float(np.dot(e0_2d, pv))

        # 1. Four 1D irreps: {1, sgn_perm} x {1, sign_prod}
        irreps.append(("1d_++", 1, [1.0 for _, _ in G]))
        irreps.append(("1d_+-", 1, [perm_sgn3(p) for p, _ in G]))
        irreps.append(("1d_-+", 1, [sign_prod3(s) for _, s in G]))
        irreps.append(("1d_--", 1, [perm_sgn3(p) * sign_prod3(s) for p, s in G]))

        # 2. Two 2D irreps: (S_3 2D) x {1, sign_prod}
        irreps.append(("2d_+", 2, [s3_2d_00(p) for p, _ in G]))
        irreps.append(("2d_-", 2, [s3_2d_00(p) * sign_prod3(s) for p, s in G]))

        # 3. Two 3D irreps from defining rep M(p, s) (std) and M(p, s) * det(M) = M * perm_sgn * sign_prod
        #    Wait: det(M) = perm_sgn * sign_prod. Wait: M(p,s) has signs on 1 coord (odd under -I).
        #    Tensoring M with sign_prod gives M * sign_prod (EVEN under -I, still 3D, with diag entries s_0*s_1*s_2*M_{00} = s_1*s_2 if p[0]==0!).
        #    Tensoring M with perm_sgn gives M * perm_sgn (ODD under -I, distinct from M since trace differs on transpositions!).
        #    Tensoring M with det(M) = perm_sgn * sign_prod gives 4th 3D irrep (EVEN under -I)!
        #    Check sum of squares of dimensions: 4*(1^2) + 2*(2^2) + 4*(3^2) = 4 + 8 + 36 = 48 == |B_3|!!
        irreps.append(("3d_std", 3, [float(mat3(p, s)[0, 0]) for p, s in G]))
        irreps.append(("3d_std_psgn", 3, [float(mat3(p, s)[0, 0]) * perm_sgn3(p) for p, s in G]))
        irreps.append(("3d_even", 3, [float(mat3(p, s)[0, 0]) * sign_prod3(s) for p, s in G]))
        irreps.append(("3d_even_psgn", 3, [float(mat3(p, s)[0, 0]) * perm_sgn3(p) * sign_prod3(s) for p, s in G]))
    else:
        raise ValueError(f"Unsupported n={n}")

    # Build exact orthonormal basis U_rho (N x m_rho) for each irrep via P_rho^{(0,0)}
    blocks: List[Tuple[str, int, np.ndarray]] = []
    total_dim_check = 0
    order = float(len(G))
    for rname, dim_r, coeffs in irreps:
        P = np.zeros((N, N), dtype=np.float64)
        for p_idx, c in zip(g_perms, coeffs):
            if c != 0.0:
                P[np.arange(N), p_idx] += (dim_r / order) * c
        # Symmetrize numerically and verify idempotence P^2 == P
        P = 0.5 * (P + P.T)
        err_idem = float(np.max(np.abs(P @ P - P)))
        assert err_idem < 1e-11, f"Irrep {rname} projector not idempotent: {err_idem}"
        ev, U = np.linalg.eigh(P)
        keep = ev > 0.5
        U_r = U[:, keep]
        m_r = int(U_r.shape[1])
        total_dim_check += dim_r * m_r
        if m_r > 0:
            blocks.append((rname, dim_r, U_r))

    assert total_dim_check == N, f"Wedderburn dimension mismatch: {total_dim_check} != {N}"
    return verts, blocks


def solve_3pt_psd_sdp(
    m: int,
    n: int,
    kernel_1d: np.ndarray | None = None,
    q_star: float | None = None,
    fixed_y2_lovasz: bool = False,
    optimize_kernel: str | None = None,
    y1_fixed: float | None = None,
) -> Dict[str, Any]:
    """
    Exact B_n-symmetry-reduced 3-point PSD Moment SDP on C_m^{box n}:
      Variables:
        - y1 = y2(0) >= 0 (unnormalized |I|)
        - y2(a) >= 0 for each B_n-orbit of non-edges a (y2(edge) = 0)
        - y3(a, b) >= 0 for each (S_3 x B_n)-orbit of independent triples {0, a, b}
          with boundary y3(a, 0) = y3(0, a) = y3(a, a) = y2(a), y3(forbidden) = 0.
      Constraints:
        1. 2-pt PSD (Lovasz/Schrijver):
             DFT(y2)(0) >= y1^2  <=>  [[1, y1], [y1, sum_a y2(a)]] >= 0  (wait: exact normalization!)
             Wait: for indicator f of I: y1 = |I|, sum_a y2(a) = |I|^2!
             In homogeneous/scale-normalized form, divide everything by y1 = |I|!
             Let z0 = 1 (representing y1 / y1 = 1), z2(a) = y2(a) / |I|, z3(a, b) = y3(a, b) / |I|!
             Then:
               - z2(0) = 1
               - sum_a z2(a) = |I|^2 / |I| = |I|  <-- LINEAR OBJECTIVE TO MAXIMIZE!!
               - DFT(z2)(xi) = |fhat(xi)|^2 / |I| >= 0 for ALL xi != 0 (exact 2-pt PSD!)
               - M_3(a, b) = z3(a, b) >= 0 (exact 3-pt vertex-anchored PSD!)
               - M_comp(a, b) = z2(b - a) - z3(a, b) >= 0 (exact complement-anchored PSD!)
               - WAIT: check exact normalization of M_comp!
                 For indicator f: y2(b-a) - y3(a, b) = sum_z (1 - f(z)) f(z+a) f(z+b) >= 0!
                 Dividing by |I| > 0 preserves PSD: z2(b-a) - z3(a,b) >= 0!
                 AND check if sum_a z2(a) = |I| needs an upper/lower coupling to |Gamma|!
                 WAIT A SECOND!! CHECK THIS CAREFULLY!!
                 In the 2-pt Lovasz SDP:
                 Let X_{x,y} = f(x) f(y) / |I| (trace = 1, X >= 0, sum_{x,y} X_{x,y} = |I|).
                 Wait: if X is circulant with first row z2(a) / |Gamma|, then:
                 Tr(X) = z2(0) = 1!
                 sum_{x,y} X_{x,y} = |Gamma| * sum_a (z2(a) / |Gamma|) = sum_a z2(a) = |I|!
                 And X >= 0 <=> DFT(z2)(xi) >= 0 for ALL xi!
                 WAIT: Check the 1-point + 2-point Schur matrix [[1, f^T], [f, f f^T]] >= 0!
                 Symmetrizing over Gamma gives [[1, (|I|/|Gamma|) 1^T], [(|I|/|Gamma|) 1, (1/|Gamma|) Y_2]] >= 0
                 <=> (1/|Gamma|) sum_a y2(a) >= |Gamma| * (|I|/|Gamma|)^2 = |I|^2 / |Gamma|
                 <=> sum_a y2(a) >= |I|^2 (which holds WITH EQUALITY since sum_a y2(a) = |I|^2!).
                 So dividing by |I|, z2(0) = 1, DFT(z2)(xi) >= 0, and objective = sum_a z2(a) IS EXACTLY
                 Lovasz/Schrijver theta'(G) BEFORE adding M_3 and M_comp!!
                 AND check what M_comp >= 0 enforces on the (0,0) entry and DC mode!
                 - At (a, b) = (0, 0): z2(0) - z3(0, 0) = 1 - 1 = 0!
                   WAIT A MINUTE!! Because M_comp >= 0 and M_comp(0, 0) = 0, the ENTIRE row 0 and col 0
                   of M_comp MUST be zero: z2(a) - z3(0, a) = 0 => z3(0, a) = z2(a) AUTOMATICALLY!!
                 - What about the DC vector 1^T M_comp 1 >= 0?!
                   1^T Y_2 1 = |Gamma| * sum_a z2(a) = |Gamma| * |I|!
                   1^T M_3 1 = sum_{a, b} z3(a, b) = |I|^3 / |I| = |I|^2!
                   SO 1^T M_comp 1 >= 0 AUTOMATICALLY ENFORCES |Gamma| * |I| >= |I|^2 <=> |I| <= |Gamma|,
                   AND wait: does M_3(a, b) = z3(a, b) enforce sum_{a,b} z3(a,b) >= (sum_a z2(a))^2?!
                   CHECK BY SCHUR COMPLEMENT ON (0, 0) ENTRY OF M_3!!
                   M_3(0, 0) = 1, M_3(0, a) = z2(a), so Schur complement on row/col 0 gives:
                     M_3 - z2 z2^T >= 0  ==>  1^T M_3 1 >= (1^T z2)^2 = |I|^2!!
                   WHOA!! EVERYTHING MATCHES TO PERFECTION!!
                   Let's verify on C_5 (must give 2.000000), C_7 (must give 3.000000), C_5^2 (must give 5.000000)!
    """
    t0 = time.perf_counter()
    verts, blocks = build_bn_wedderburn_basis(m, n)
    N = len(verts)
    v2i = {v: i for i, v in enumerate(verts)}
    G = _generate_bn_group(n)

    # Precompute B_n action lookup table (|G| x N)
    g_map = np.zeros((len(G), N), dtype=np.int64)
    for gi, (perm, signs) in enumerate(G):
        for vi, v in enumerate(verts):
            g_map[gi, vi] = v2i[_apply_bn(v, perm, signs, m)]

    # Precompute subtraction table sub[b, a] = b - a mod m and negation neg[a] = -a mod m
    v_arr = np.array(verts, dtype=np.int64)
    pows = (m ** np.arange(n - 1, -1, -1, dtype=np.int64))
    sub_idx = (((v_arr[:, None, :] - v_arr[None, :, :]) % m) @ pows)  # sub_idx[b, a] = index(b - a)
    neg_idx = (((-v_arr) % m) @ pows)

    is_edge = np.array([_is_edge_vec(v, m) for v in verts], dtype=bool)
    non_edge_or_0 = np.where(~is_edge)[0]

    # 1. B_n orbits on single vertices a (for z2)
    z2_orb_id = np.full(N, -1, dtype=np.int64)
    z2_orbs: List[List[int]] = []
    for vi in range(N):
        if is_edge[vi] or z2_orb_id[vi] >= 0:
            continue
        oid = len(z2_orbs)
        orb = sorted(set(int(g_map[gi, vi]) for gi in range(len(G))))
        for u in orb:
            z2_orb_id[u] = oid
        z2_orbs.append(orb)
    assert z2_orb_id[0] == 0 and z2_orbs[0] == [0]
    n_z2 = len(z2_orbs)  # z2_orbs[0] = [0] is fixed to 1.0

    # 2. (S_3 x B_n) orbits on genuine 3-point independent triples {0, a, b} (a != 0, b != 0, a != b, none edge)
    # Build mapping triple_var[a, b] -> variable index (0..n_z2-1 for boundary z2, n_z2..n_tot-1 for pure 3-pt, -1 for forbidden)
    var_grid = np.full((N, N), -1, dtype=np.int64)
    var_grid[0, 0] = 0
    for a in non_edge_or_0:
        if a == 0:
            continue
        oid = int(z2_orb_id[a])
        var_grid[0, a] = oid
        var_grid[a, 0] = oid
        var_grid[a, a] = oid

    # Assign pure 3-pt orbits (S_3 x B_n)
    next_var = n_z2
    pure3_reps: List[Tuple[int, int]] = []
    pure3_sizes: List[int] = []
    for a in non_edge_or_0:
        if a == 0:
            continue
        for b in non_edge_or_0:
            if b == 0 or b == a or is_edge[sub_idx[b, a]]:
                continue
            if var_grid[a, b] >= 0:
                continue
            # Generate full (S_3 x B_n) orbit of (a, b)
            s3_pairs = [
                (a, b),
                (b, a),
                (int(neg_idx[a]), int(sub_idx[b, a])),
                (int(sub_idx[b, a]), int(neg_idx[a])),
                (int(sub_idx[a, b]), int(neg_idx[b])),
                (int(neg_idx[b]), int(sub_idx[a, b])),
            ]
            orb_pairs = set()
            for pa, pb in s3_pairs:
                ga = g_map[:, pa]
                gb = g_map[:, pb]
                for x, y in zip(ga.tolist(), gb.tolist()):
                    orb_pairs.add((x, y))
            for x, y in orb_pairs:
                var_grid[x, y] = next_var
            pure3_reps.append((int(a), int(b)))
            pure3_sizes.append(len(orb_pairs))
            next_var += 1

    n_vars = next_var  # var 0 is z2(0) == 1.0; 1..n_z2-1 are z2 non-edge orbits; n_z2..n_vars-1 are pure 3-pt

    # 3. Project every basis matrix onto the Wedderburn blocks U_r^T E_k U_r!
    #    For M_3: E_k^{(3)}[a, b] = 1 iff var_grid[a, b] == k.
    #    For Y_2: E_k^{(2)}[a, b] = 1 iff z2_orb_id[sub_idx[b, a]] == k (for k < n_z2).
    #    For M_comp = Y_2 - M_3: coeff on var k is (E_k^{(2)} - E_k^{(3)}) for k < n_z2, and (-E_k^{(3)}) for k >= n_z2.
    #    Use sparse COO/CSR projection for instant speed!
    import scipy.sparse as sp

    # Build sparse matrices for each variable k in M_3 and each k < n_z2 in Y_2
    # Wait: even faster — collect (row, col) per var_k directly via numpy argsort!
    valid_mask = var_grid >= 0
    ra, rb = np.nonzero(valid_mask)
    vk = var_grid[ra, rb]
    order_k = np.argsort(vk)
    ra, rb, vk = ra[order_k], rb[order_k], vk[order_k]
    splits = np.searchsorted(vk, np.arange(n_vars + 1))

    y2_grid = z2_orb_id[sub_idx]  # y2_grid[a, b] = z2_orb_id[b - a] (wait: sub_idx[b, a] = b - a, symmetric since -orb == orb)
    # Double-check symmetry: sub_idx[a, b] = a - b = -(b - a), same B_n orbit!
    y2_mask = y2_grid >= 0
    ya, yb = np.nonzero(y2_mask)
    yk = y2_grid[ya, yb]
    order_y = np.argsort(yk)
    ya, yb, yk = ya[order_y], yb[order_y], yk[order_y]
    y_splits = np.searchsorted(yk, np.arange(n_z2 + 1))

    # Build CVXPY variable x (length n_vars) with x[0] == 1.0, x >= 0
    x = cp.Variable(n_vars, nonneg=True)
    constraints: List[Any] = [x[0] == 1.0]

    # Exact 2-pt Lovasz/Schrijver DFT >= 0 on B_n-orbits of frequencies xi
    # Since y2 is B_n-invariant, DFT(z2)(xi) is real and constant on each B_n-orbit of xi!
    # Pick one representative per B_n-orbit of ALL N frequencies
    freq_seen = np.zeros(N, dtype=bool)
    freq_reps: List[int] = []
    for vi in range(N):
        if freq_seen[vi]:
            continue
        freq_reps.append(vi)
        for u in g_map[:, vi]:
            freq_seen[u] = True
    F_mat = np.zeros((len(freq_reps), n_z2), dtype=np.float64)
    for fi, xi_idx in enumerate(freq_reps):
        xi_v = v_arr[xi_idx]
        for oid, orb in enumerate(z2_orbs):
            dots = (v_arr[orb] @ xi_v) % m
            F_mat[fi, oid] = float(np.sum(np.cos(2.0 * math.pi * dots / float(m))))
    constraints.append(F_mat @ x[:n_z2] >= 0.0)

    # Optionally fix z2 to exact Lovasz optimal primal of C_m^{box n}
    if fixed_y2_lovasz:
        if m == 7:
            th1 = TH7
            z2_1d = np.array([
                (th1 / 7.0) + (1.0 - th1 / 7.0) * math.cos(6.0 * math.pi * d / 7.0)
                for d in range(7)
            ], dtype=np.float64)
        elif m == 5:
            th1 = TH5
            z2_1d = np.array([
                (th1 / 5.0) + (1.0 - th1 / 5.0) * math.cos(4.0 * math.pi * d / 5.0)
                for d in range(5)
            ], dtype=np.float64)
        else:
            raise ValueError("Lovasz closed form implemented for m in {5, 7}")
        z2_1d /= z2_1d[0]
        # Verify exact edge vanishing
        assert abs(z2_1d[1]) < 1e-12 and abs(z2_1d[m - 1]) < 1e-12
        # Product autocorrelation z2^{(n)}(v) = prod_j z2_1d[v_j]
        z2_target = np.zeros(n_z2, dtype=np.float64)
        for oid, orb in enumerate(z2_orbs):
            v0 = verts[orb[0]]
            val = 1.0
            for c in v0:
                val *= z2_1d[c]
            z2_target[oid] = val
        # Relax feasibility with slack variable t_feas >= 0 for M_3 + t*I >= 0, M_comp + t*I >= 0!
        t_feas = cp.Variable()
        constraints.append(x[:n_z2] == z2_target)
    else:
        t_feas = None

    # Build projected Wedderburn blocks for M_3 >= 0 and M_comp >= 0
    block_sizes: List[Dict[str, Any]] = []
    m3_block_exprs = []
    mc_block_exprs = []
    for rname, dim_r, U_r in blocks:
        mr = U_r.shape[1]
        block_sizes.append({"irrep": rname, "dim": dim_r, "mult": mr})
        # Vectorized projection: M_block_k = U_r^T E_k U_r -> store as (mr*mr, n_vars) matrix!
        # Since E_k is sum_{(a,b) in orb k} e_a e_b^T, U_r^T E_k U_r = sum_{(a,b) in orb k} U_r[a]^T U_r[b]!
        # Using sparse matrix multiplication or grouped outer products:
        B3 = np.zeros((mr * mr, n_vars), dtype=np.float64)
        for k in range(n_vars):
            s0, s1 = int(splits[k]), int(splits[k + 1])
            if s1 > s0:
                Ua = U_r[ra[s0:s1], :]  # (L, mr)
                Ub = U_r[rb[s0:s1], :]  # (L, mr)
                Mk = Ua.T @ Ub
                Mk = 0.5 * (Mk + Mk.T)
                B3[:, k] = Mk.ravel()

        B2 = np.zeros((mr * mr, n_z2), dtype=np.float64)
        for k in range(n_z2):
            s0, s1 = int(y_splits[k]), int(y_splits[k + 1])
            if s1 > s0:
                Ua = U_r[ya[s0:s1], :]
                Ub = U_r[yb[s0:s1], :]
                Mk = Ua.T @ Ub
                Mk = 0.5 * (Mk + Mk.T)
                B2[:, k] = Mk.ravel()

        Bcomp = -B3.copy()
        Bcomp[:, :n_z2] += B2

        # Convert to sparse for fast CVXPY canonicalization
        B3_sp = sp.csc_matrix(B3)
        Bc_sp = sp.csc_matrix(Bcomp)
        M3_b = cp.reshape(B3_sp @ x, (mr, mr), order="C")
        Mc_b = cp.reshape(Bc_sp @ x, (mr, mr), order="C")
        if fixed_y2_lovasz:
            constraints.append(M3_b + t_feas * np.eye(mr) >> 0)
            constraints.append(Mc_b + t_feas * np.eye(mr) >> 0)
        else:
            constraints.append(M3_b >> 0)
            constraints.append(Mc_b >> 0)
        m3_block_exprs.append((rname, dim_r, mr, M3_b))
        mc_block_exprs.append((rname, dim_r, mr, Mc_b))

    # Objective: z1_val = sum_a z2(a) = sum_{oid} |orb| * x[oid]
    z2_sizes = np.array([len(orb) for orb in z2_orbs], dtype=np.float64)
    val_expr = z2_sizes @ x[:n_z2]

    if y1_fixed is not None:
        constraints.append(val_expr == float(y1_fixed))

    # Compute kernel linear functional <K, y3> / y1 = sum_k c_k x[k] if requested
    k_vec = None
    psi_vec = None
    if kernel_1d is not None:
        # Build K^{(n)}(a, b) on valid pairs (ra, rb) directly without allocating N x N if large
        # Actually N <= 343 so vectorized eval on (ra, rb) is tiny!
        va = v_arr[ra]  # (L, n)
        vb = v_arr[rb]  # (L, n)
        k_pair = np.ones(len(ra), dtype=np.float64)
        for j in range(n):
            k_pair *= kernel_1d[va[:, j], vb[:, j]]
        k_vec = np.zeros(n_vars, dtype=np.float64)
        np.add.at(k_vec, vk, k_pair)

        if q_star is not None:
            shifted_1d = q_star + (1.0 - q_star) * kernel_1d
            p_pair = np.ones(len(ra), dtype=np.float64)
            for j in range(n):
                p_pair *= shifted_1d[va[:, j], vb[:, j]]
            qn = q_star ** n
            psi_pair = (p_pair - qn) / (1.0 - qn)
            psi_vec = np.zeros(n_vars, dtype=np.float64)
            np.add.at(psi_vec, vk, psi_pair)

    if fixed_y2_lovasz:
        prob = cp.Problem(cp.Minimize(t_feas), constraints)
    elif optimize_kernel == "max_K":
        assert k_vec is not None
        prob = cp.Problem(cp.Maximize(k_vec @ x), constraints)
    elif optimize_kernel == "min_K":
        assert k_vec is not None
        prob = cp.Problem(cp.Minimize(k_vec @ x), constraints)
    elif optimize_kernel == "max_Psi":
        assert psi_vec is not None
        prob = cp.Problem(cp.Maximize(psi_vec @ x), constraints)
    elif optimize_kernel == "min_Psi":
        assert psi_vec is not None
        prob = cp.Problem(cp.Minimize(psi_vec @ x), constraints)
    else:
        prob = cp.Problem(cp.Maximize(val_expr), constraints)

    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=500)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"SDP status {prob.status} on C_{m}^{n}"

    xv = np.asarray(x.value, dtype=np.float64)
    val_num = float(z2_sizes @ xv[:n_z2])

    # Reconstruct full N x N M_3 and M_comp for exact dual/primal verification
    M3_full = np.zeros((N, N), dtype=np.float64)
    M3_full[ra, rb] = xv[vk]
    Y2_full = np.zeros((N, N), dtype=np.float64)
    Y2_full[ya, yb] = xv[yk]
    Mcomp_full = Y2_full - M3_full

    min_eig_m3 = float(np.min(np.linalg.eigvalsh(0.5 * (M3_full + M3_full.T))))
    min_eig_mc = float(np.min(np.linalg.eigvalsh(0.5 * (Mcomp_full + Mcomp_full.T))))

    # Extract dual matrices Q1, Q2 (in N x N space) when optimizing val_expr, and measure Fourier overlap with G78(c)!
    dual_g78c_diag = None
    if (not fixed_y2_lovasz) and (optimize_kernel is None) and (m == 7) and (n <= 2):
        # Reconstruct full dual Q1 >= 0 (for M_3) and Q2 >= 0 (for M_comp) via Wedderburn lifts
        # Note: in B_n-invariant subspace, full dual block is (1/dim_r) sum_g P_g (U_r Q_r U_r^T) P_g^T!
        Q1_full = np.zeros((N, N), dtype=np.float64)
        Q2_full = np.zeros((N, N), dtype=np.float64)
        # Constraints layout: [x[0]==1, F_mat@x>=0, M3_b0, Mc_b0, M3_b1, Mc_b1, ...]
        base_c = 2
        for bi, (rname, dim_r, U_r) in enumerate(blocks):
            D1 = np.asarray(constraints[base_c + 2 * bi].dual_value, dtype=np.float64)
            D2 = np.asarray(constraints[base_c + 2 * bi + 1].dual_value, dtype=np.float64)
            # Average over B_n to recover exact full-space dual
            L1 = U_r @ D1 @ U_r.T
            L2 = U_r @ D2 @ U_r.T
            for gi in range(len(G)):
                p = g_map[gi]
                Q1_full[np.ix_(p, p)] += L1 / float(len(G))
                Q2_full[np.ix_(p, p)] += L2 / float(len(G))
        # Take 2D DFT of Q1_full and Q2_full (reshaped to (7,)*n x (7,)*n)
        # H_{u,v} corresponds to Fourier triple (u, -v, v-u)!
        Q1_t = Q1_full.reshape((m,) * (2 * n))
        Q1_hat = np.fft.fftn(Q1_t)
        # Check energy fraction in G78(c) triple channel:
        # In 1D: u in {1,2,5,6}, -v in {0,3,4} (or symmetric S_3 permutations of {A_1, B_1 cap C_1, A_1})
        A1_set = {1, 2, 5, 6}
        BC_set = {0, 3, 4}
        tot_en = float(np.sum(np.abs(Q1_hat) ** 2))
        g78_en = 0.0
        g78_s3_en = 0.0
        for idx in itertools.product(range(m), repeat=2 * n):
            u_t = idx[:n]
            v_t = idx[n:]
            # Triple in DFT of M3(a,b) with exp(-2pi i (u.a + v.b)/7) is (u, v, -(u+v))
            w_t = tuple((-u_t[j] - v_t[j]) % m for j in range(n))
            e2 = float(abs(Q1_hat[idx]) ** 2)
            if all((u_t[j] in A1_set and v_t[j] in BC_set and w_t[j] in A1_set) for j in range(n)):
                g78_en += e2
            if all(
                ((u_t[j] in A1_set and v_t[j] in BC_set and w_t[j] in A1_set)
                 or (u_t[j] in A1_set and w_t[j] in BC_set and v_t[j] in A1_set)
                 or (v_t[j] in A1_set and u_t[j] in BC_set and w_t[j] in A1_set))
                for j in range(n)
            ):
                g78_s3_en += e2
        dual_g78c_diag = {
            "Q1_total_fourier_L2": tot_en,
            "Q1_g78c_exact_channel_frac": g78_en / tot_en if tot_en > 0 else 0.0,
            "Q1_g78c_s3_channel_frac": g78_s3_en / tot_en if tot_en > 0 else 0.0,
            "Q1_min_eig": float(np.min(np.linalg.eigvalsh(0.5 * (Q1_full + Q1_full.T)))),
            "Q2_min_eig": float(np.min(np.linalg.eigvalsh(0.5 * (Q2_full + Q2_full.T)))),
        }

    return {
        "m": m,
        "n": n,
        "N": N,
        "n_z2_orbits": n_z2,
        "n_total_vars": n_vars,
        "wedderburn_blocks": block_sizes,
        "status": prob.status,
        "opt_val": float(prob.value),
        "y1_val": val_num,
        "rate_per_copy": float(val_num ** (1.0 / float(n))) if val_num > 0 else 0.0,
        "min_eig_M3": min_eig_m3,
        "min_eig_Mcomp": min_eig_mc,
        "K_eq_at_opt": float(k_vec @ xv) if k_vec is not None else None,
        "Psi_bern_at_opt": float(psi_vec @ xv) if psi_vec is not None else None,
        "dual_g78c_overlap": dual_g78c_diag,
        "M3_full": M3_full,
        "Y2_full": Y2_full,
        "Mcomp_full": Mcomp_full,
        "elapsed_s": time.perf_counter() - t0,
    }


def solve_3pt_unreduced_crosscheck(m: int, n: int) -> float:
    """Direct unreduced N x N 3-point PSD SDP (no B_n reduction) to verify Wedderburn exactness."""
    verts = list(itertools.product(range(m), repeat=n))
    N = len(verts)
    v_arr = np.array(verts, dtype=np.int64)
    pows = (m ** np.arange(n - 1, -1, -1, dtype=np.int64))
    sub_idx = (((v_arr[:, None, :] - v_arr[None, :, :]) % m) @ pows)
    neg_idx = (((-v_arr) % m) @ pows)
    is_edge = np.array([_is_edge_vec(v, m) for v in verts], dtype=bool)

    z2 = cp.Variable(N, nonneg=True)
    M3 = cp.Variable((N, N), symmetric=True)
    constraints: List[Any] = [z2[0] == 1.0, M3 >= 0, M3 >> 0]
    for a in range(N):
        if is_edge[a]:
            constraints.append(z2[a] == 0.0)
        constraints.append(z2[a] == z2[int(neg_idx[a])])
        constraints.append(M3[0, a] == z2[a])
        constraints.append(M3[a, a] == z2[a])

    # S_3 symmetry + forbidden triple vanishing
    for a in range(N):
        for b in range(a + 1, N):
            if is_edge[a] or is_edge[b] or is_edge[sub_idx[b, a]]:
                constraints.append(M3[a, b] == 0.0)
            else:
                constraints.append(M3[a, b] == M3[int(neg_idx[a]), int(sub_idx[b, a])])
                constraints.append(M3[a, b] == M3[int(sub_idx[a, b]), int(neg_idx[b])])

    # Build Y2[a, b] = z2[b - a]
    # Use index matrix via linear map
    idx_flat = sub_idx.ravel()
    import scipy.sparse as sp
    S_y2 = sp.csc_matrix((np.ones(N * N), (np.arange(N * N), idx_flat)), shape=(N * N, N))
    Y2 = cp.reshape(S_y2 @ z2, (N, N), order="C")
    constraints.append(Y2 - M3 >> 0)

    # 2-pt DFT >= 0
    W = np.exp(-2j * math.pi * ((v_arr @ v_arr.T) % m) / float(m))
    constraints.append(np.real(W) @ z2 >= 0.0)

    prob = cp.Problem(cp.Maximize(cp.sum(z2)), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
    return float(prob.value)


# =============================================================================
# Section 3: Main Execution & Verification
# =============================================================================

def main() -> None:
    t_start = time.perf_counter()
    print("=" * 78)
    print("Plane 4 — Hypothesis P4-H1.v1: PSD-Controlled G78(c) 4-Triple Global Lift")
    print("=" * 78)

    # 1. Exact Thm G78(c) 1D kernel + C_5 minimax
    g78 = build_g78c_exact_1d()
    print(f"[1] Thm G78(c) exact: eta_eq={g78['eta_eq']:.12f}, q_*={g78['q_star']:.12f}, "
          f"C_5 minimax={g78['c5_minimax']:+.10f} (== +cos(2pi/5))")

    # 2. Full calibration & witness suite (G1 + C7^4_shift105 + Rule #1 + S26.1 baseline)
    cal = rak.build_calibration_codes(verify=True)
    c5_2 = [(t, (2 * t) % 5) for t in range(5)]
    c7_1 = [tuple(int(x) for x in p) for p in bk.get_witness("C7", verify=True)]
    c7_2 = [tuple(int(x) for x in p) for p in bk.get_witness("C7_sq", verify=True)]
    c7_3 = [tuple(int(x) for x in p) for p in bk.get_witness("C7_cube", verify=True)]
    c7_4 = [tuple(int(x) for x in p) for p in bk.get_witness("C7_p4", verify=True)]
    c7_5 = [tuple(int(x) for x in p) for p in bk.get_witness("C7_p5", verify=True)]
    c7_2x2 = [a + b for a in c7_2 for b in c7_2]

    witness_evals: List[Dict[str, Any]] = []
    print("\n[2] Exact Factorized G78(c), Non-Factorized Psi_3^(n-1), & PSD-CS Taming:")
    for wname, m, n, pts, trips, qst in [
        ("C5(2)", 5, 1, [(0,), (2,)], g78["trips5"], None),
        ("C5^2(5)", 5, 2, c5_2, g78["trips5"], None),
        ("C5^4_lin25", 5, 4, cal["C5^4_lin25"]["words"], g78["trips5"], None),
        ("C5^4_nonlin25", 5, 4, cal["C5^4_nonlin25"]["words"], g78["trips5"], None),
        ("C5^6_lin125", 5, 6, cal["C5^6_lin125"]["words"], g78["trips5"], None),
        ("C5^6_nonlin125", 5, 6, cal["C5^6_nonlin125"]["words"], g78["trips5"], None),
        ("C7(3)", 7, 1, c7_1, g78["trips4"], g78["q_star"]),
        ("C7_sq(10)", 7, 2, c7_2, g78["trips4"], g78["q_star"]),
        ("C7_cube(33)", 7, 3, c7_3, g78["trips4"], g78["q_star"]),
        ("C7_p4(108)", 7, 4, c7_4, g78["trips4"], g78["q_star"]),
        ("C7^4_shift105", 7, 4, cal["C7^4_shift105"]["words"], g78["trips4"], g78["q_star"]),
        ("C7_sq^2(100)", 7, 4, c7_2x2, g78["trips4"], g78["q_star"]),
        ("C7_p5(367)", 7, 5, c7_5, g78["trips4"], g78["q_star"]),
    ]:
        ev = eval_g78c_on_witness(wname, m, n, pts, trips, qst)
        witness_evals.append(ev)
        psi_str = f"{ev['Psi_bern_over_I']:10.5f}" if ev["Psi_bern_over_I"] is not None else "       N/A"
        print(f"  {wname:15s} |I|={ev['size']:4d} | S_fac/|I|={ev['S_fac_over_I']:9.5f} | "
              f"Psi_b/|I|={psi_str} | S_fac/|I|^3={ev['S_fac_over_I3']:8.5f} | rho_CS={ev['rho_CS']:+.5f}")

    # Verify Rule #1 multiplicativity strictly
    by_name = {r["name"]: r for r in witness_evals}
    err_r1_c7 = abs(by_name["C7_sq^2(100)"]["S_fac_over_I"] - (by_name["C7_sq(10)"]["S_fac_over_I"] ** 2))
    err_r1_c5 = abs(by_name["C5^4_lin25"]["S_fac_over_I"] - (by_name["C5^2(5)"]["S_fac_over_I"] ** 2))
    assert err_r1_c7 < 1e-8 and err_r1_c5 < 1e-8
    print(f"  Rule #1 exact check: C7_sq^2 err={err_r1_c7:.2e}, C5^4_lin25 err={err_r1_c5:.2e} [PASS]")

    # 3. Exact B_n-reduced 3-point PSD Moment SDP on C_5, C_7, C_5^2, C_7^2, C_7^3 + unreduced cross-check!
    print("\n[3] Exact B_n-Reduced 3-Point PSD Moment SDP (M_3 >= 0, M_comp >= 0, S_3, y_3 >= 0):")
    sdp_res: Dict[str, Dict[str, Any]] = {}
    for label, m, n, k1, qst, do_unred in [
        ("C5", 5, 1, g78["K1_c5"], None, True),
        ("C7", 7, 1, g78["K1_c7"], g78["q_star"], True),
        ("C5^2", 5, 2, g78["K1_c5"], None, True),
        ("C7^2", 7, 2, g78["K1_c7"], g78["q_star"], True),
        ("C7^3", 7, 3, g78["K1_c7"], g78["q_star"], False),
    ]:
        r = solve_3pt_psd_sdp(m, n, kernel_1d=k1, q_star=qst)
        unred_diff = None
        if do_unred:
            uval = solve_3pt_unreduced_crosscheck(m, n)
            unred_diff = abs(uval - r["y1_val"])
            assert unred_diff < 1e-5, f"Wedderburn mismatch on {label}: {uval} vs {r['y1_val']}"
        r["unreduced_crosscheck_err"] = unred_diff
        sdp_res[label] = r
        th_ref = (TH5 ** n) if m == 5 else (TH7 ** n)
        print(f"  {label:5s} (N={r['N']:3d}, vars={r['n_total_vars']:4d}, max_blk={max(b['mult'] for b in r['wedderburn_blocks']):2d}): "
              f"B_3pt={r['y1_val']:.8f} (rate={r['rate_per_copy']:.6f} vs th={th_ref**(1/n):.6f}) "
              f"| K_eq@opt={r['K_eq_at_opt']:.5f} | unred_err={unred_diff} ({r['elapsed_s']:.2f}s)")

    # Verify exact G1 checks: B_3pt(C5) == 2 (< sqrt(5)), B_3pt(C5^2) == 5 EXACT!
    assert abs(sdp_res["C5"]["y1_val"] - 2.0) < 1e-6
    assert abs(sdp_res["C5^2"]["y1_val"] - 5.0) < 1e-6
    assert abs(sdp_res["C7"]["y1_val"] - 3.0) < 1e-6

    # 4. Verify Thm P4-1a (Exact Supermultiplicativity Theorem via Kronecker Decomposition of M_comp!)
    print("\n[4] Thm P4-1a Verification: Exact Tensorization of M_3 & M_comp (Supermultiplicativity):")
    supermult_checks = []
    for g_lbl, h_lbl, gh_lbl in [("C5", "C5", "C5^2"), ("C7", "C7", "C7^2"), ("C7", "C7^2", "C7^3")]:
        rg, rh, rgh = sdp_res[g_lbl], sdp_res[h_lbl], sdp_res[gh_lbl]
        M3_t = np.kron(rg["M3_full"], rh["M3_full"])
        Y2_t = np.kron(rg["Y2_full"], rh["Y2_full"])
        Mcomp_t = Y2_t - M3_t
        # Exact identity: Mcomp_t == Mcomp_G ox Y2_H + M3_G ox Mcomp_H
        Mcomp_id = np.kron(rg["Mcomp_full"], rh["Y2_full"]) + np.kron(rg["M3_full"], rh["Mcomp_full"])
        id_err = float(np.max(np.abs(Mcomp_t - Mcomp_id)))
        assert id_err < 1e-12
        # Check PSD (only compute eigvalsh when product N <= 343)
        me3 = float(np.min(np.linalg.eigvalsh(0.5 * (M3_t + M3_t.T))))
        mec = float(np.min(np.linalg.eigvalsh(0.5 * (Mcomp_t + Mcomp_t.T))))
        assert me3 >= -1e-7 and mec >= -1e-7
        prod_val = rg["y1_val"] * rh["y1_val"]
        assert rgh["y1_val"] >= prod_val - 1e-6
        supermult_checks.append({
            "pair": f"{g_lbl} x {h_lbl} -> {gh_lbl}",
            "prod_val": prod_val,
            "actual_val": rgh["y1_val"],
            "strict_supermult_gain": rgh["y1_val"] - prod_val,
            "identity_err": id_err,
            "min_eig_M3_kron": me3,
            "min_eig_Mcomp_kron": mec,
        })
        print(f"  {g_lbl} x {h_lbl} -> {gh_lbl}: B(G)*B(H)={prod_val:.6f} <= B(GxH)={rgh['y1_val']:.6f} "
              f"(gain=+{rgh['y1_val']-prod_val:.6f}), id_err={id_err:.1e}, min_eig(M_comp_kron)={mec:+.2e}")

    # 5. PSD-3pt Taming of G78(c) & Psi_3^(n-1) + Lovasz-2pt Infeasibility Margin
    print("\n[5] PSD-3pt Taming Bounds on <K_eq, y3>/y1 & <Psi_3^(n-1), y3>/y1 + Lovasz-2pt Lift Margin:")
    taming_rows = []
    for label, m, n, alpha_val in [("C7", 7, 1, 3.0), ("C7^2", 7, 2, 10.0), ("C7^3", 7, 3, 33.0)]:
        r_max_k = solve_3pt_psd_sdp(m, n, kernel_1d=g78["K1_c7"], q_star=g78["q_star"], optimize_kernel="max_K")
        r_min_k = solve_3pt_psd_sdp(m, n, kernel_1d=g78["K1_c7"], q_star=g78["q_star"], optimize_kernel="min_K")
        r_max_p = solve_3pt_psd_sdp(m, n, kernel_1d=g78["K1_c7"], q_star=g78["q_star"], optimize_kernel="max_Psi")
        r_min_p = solve_3pt_psd_sdp(m, n, kernel_1d=g78["K1_c7"], q_star=g78["q_star"], optimize_kernel="min_Psi")
        r_lov = solve_3pt_psd_sdp(m, n, kernel_1d=g78["K1_c7"], q_star=g78["q_star"], fixed_y2_lovasz=True)
        row = {
            "graph": label,
            "n": n,
            "B_3pt": sdp_res[label]["y1_val"],
            "B_3pt_rate": sdp_res[label]["rate_per_copy"],
            "max_K_eq_over_y1": r_max_k["opt_val"],
            "min_K_eq_over_y1": r_min_k["opt_val"],
            "max_Psi_bern_over_y1": r_max_p["opt_val"],
            "min_Psi_bern_over_y1": r_min_p["opt_val"],
            "lovasz_2pt_infeas_shift_t": r_lov["opt_val"],
        }
        taming_rows.append(row)
        print(f"  {label:5s}: K_eq/y1 in [{row['min_K_eq_over_y1']:+.5f}, {row['max_K_eq_over_y1']:+.5f}] | "
              f"Psi_b/y1 in [{row['min_Psi_bern_over_y1']:+.5f}, {row['max_Psi_bern_over_y1']:+.5f}] | "
              f"Lovasz-2pt PSD-3pt defect t*={row['lovasz_2pt_infeas_shift_t']:.6e}")

    # Also check C_5^2 Lovasz-2pt lift margin (must be 0 since Lovasz == 5 == alpha!)
    r_lov_c5_2 = solve_3pt_psd_sdp(5, 2, fixed_y2_lovasz=True)
    r_lov_c5_1 = solve_3pt_psd_sdp(5, 1, fixed_y2_lovasz=True)
    print(f"  C5^1 product-Lovasz PSD-3pt defect t*={r_lov_c5_1['opt_val']:.6e} (>0: alpha=2 < sqrt(5)); "
          f"C5^2 product-Lovasz defect t*={r_lov_c5_2['opt_val']:.6e} (>0: product y2_Lov^ox2 != non-product S5 optimum!)")

    # 6. Dual Fourier Overlap with G78(c) channel on C7 and C7^2
    print("\n[6] Dual PSD-3pt Fourier Energy in G78(c) A_1 x (B_1 cap C_1) x A_1 Channel:")
    for label in ("C7", "C7^2"):
        ov = sdp_res[label]["dual_g78c_overlap"]
        print(f"  {label:5s}: exact_G78c_frac={ov['Q1_g78c_exact_channel_frac']:.4%}, "
              f"S3_G78c_frac={ov['Q1_g78c_s3_channel_frac']:.4%}, "
              f"Q1_min_eig={ov['Q1_min_eig']:+.2e}, Q2_min_eig={ov['Q2_min_eig']:+.2e}")

    # Strip large numpy matrices before JSON dump
    sdp_json = {}
    for k, v in sdp_res.items():
        sdp_json[k] = {kk: vv for kk, vv in v.items() if kk not in ("M3_full", "Y2_full", "Mcomp_full")}

    results = {
        "hypothesis": "P4-H1.v1",
        "g78c_1d": {
            "weights": g78["weights"],
            "eta_eq": g78["eta_eq"],
            "q_star": g78["q_star"],
            "c5_minimax": g78["c5_minimax"],
        },
        "witness_evaluations": witness_evals,
        "rule1_errors": {"C7_sq_sq": err_r1_c7, "C5_4_lin25": err_r1_c5},
        "psd_3pt_sdp": sdp_json,
        "supermultiplicativity_checks": supermult_checks,
        "psd_taming_and_lovasz_defect": taming_rows,
        "c5_lovasz_defects": {
            "C5": r_lov_c5_1["opt_val"],
            "C5^2": r_lov_c5_2["opt_val"],
        },
        "elapsed_total_s": time.perf_counter() - t_start,
    }
    OUT_JSON.write_text(json.dumps(results, indent=2))
    print(f"\nSaved {OUT_JSON} in {results['elapsed_total_s']:.2f}s (exit 0).")


if __name__ == "__main__":
    main()
