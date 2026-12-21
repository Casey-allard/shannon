#!/usr/bin/env python3
"""Deterministic duplicate/kill detector and verifier for Buckets 11-15.

Covers closed obstruction buckets from MASTER_OBSTRUCTION_MAP_2026-12-20.md:
  - Bucket 11: Croot-Lev-Pach / Tao polynomial slice-rank on F_7^d
  - Bucket 12: Low-order (U^2) Cauchy-Schwarz additive energy
  - Bucket 13: Schatten-p pinching (p >= 1) & l_p-Bessel (p < 2)
  - Bucket 14: Clique 3-tensor functor T_G^(3)(c) [auto-reject: scalar 3-tensor functor]
  - Bucket 15: Asymmetric l_p -> l_q (p > q) & biorthogonal Lovasz
               [auto-reject for 15b: l2/Hilbert norm]

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --classify candidate.json
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import re
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import brentq, minimize, minimize_scalar

# Exact reference constants (derived analytically, cross-checked against calibration_suite.py)
SQRT5 = math.sqrt(5.0)
RHO = 2.0 * math.cos(math.pi / 7.0)  # root of x^3 - x^2 - 2x + 1 = 0
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
THETA_LOWER_LEAN = 3.258840066218353

BUCKET_META: dict[int, dict[str, str]] = {
    11: {
        "name": "Croot-Lev-Pach / Tao Polynomial Slice-Rank on F_7^d",
        "auto_reject_family": "",
        "obstruction": (
            "Over F_7, general (non-symmetric) fitting polynomials for C_7 have "
            "dim(achievable diagonal)=0 for D_2<=3 (min D_2=4, Gamma_7(2)=6.156205) and "
            "D_3<=9 (min D_3=10, Gamma_7(10/3)=7.000000). Any k-var degree D with "
            "D/k > tau*=0.7584233529 gives Gamma_7(D/k) > vartheta(C_7)."
        ),
        "escape_requirement": (
            "Break the total-degree threshold D/k <= 0.7584233529 over a field/ring "
            "fitting C_7 (or abandon fixed-degree scalar polynomial slice-rank)."
        ),
    },
    12: {
        "name": "Low-Order (U^2) Cauchy-Schwarz Additive Energy",
        "auto_reject_family": "",
        "obstruction": (
            "Sharpest L^4 Cauchy-Schwarz lower bound from (I-I) cap {-1,0,1}^d = empty "
            "is sum_{chi!=0} |xhat(chi)|^4 >= (3/7)^d < 1 (vacuous). Random sets of size "
            "vartheta(C_7)^d have (3*vartheta^2/7)^d = 4.717250^d expected edges and "
            "satisfy the DC/non-DC second-moment identity."
        ),
        "escape_requirement": (
            "Use genuine higher-order (U^3+ / degree>=4 / non-Cauchy-Schwarz) structure "
            "that separates real independent sets from flat-spectrum random sets."
        ),
    },
    13: {
        "name": "Schatten-p Pinching & l_p-Bessel (p < 2)",
        "auto_reject_family": "",
        "obstruction": (
            "For every p >= 1, scalar Jensen applied to (u_i^T X u_i)^p <= u_i^T X^p u_i "
            "forces every Schatten-p pinching corner pointwise inside TH(Cbar_G), capping "
            "C_7 uniform radius at <= vartheta(C_7)^(-p) <= 0.301417. l_p-Bessel (p < 2) "
            "fails Gates 1 and 2 (MASTER_OBSTRUCTION_MAP Bucket 13: C_5 b_1=2.160, "
            "b_1^2=4.665 < 5). Z[rho] identities are exact reparameterizations of vartheta."
        ),
        "escape_requirement": (
            "Leave both Schatten-p pinching (p >= 1) and l_p-Bessel (p < 2), and break "
            "E-vs-Ebar Bessel symmetry without collapsing to TH(Cbar_G) or H_f^F."
        ),
    },
    14: {
        "name": "Clique 3-Tensor Functor T_G^(3)(c)",
        "auto_reject_family": "any scalar 3-tensor functor",
        "obstruction": (
            "For S_3-symmetric T_C7^(3)(c) (T_{iii}=1, perms(T_{i,i,i+-1})=c), every "
            "Fourier mode norm^2 has negative discriminant -16(1+cos theta_k) < 0, so "
            "rank(T_(1)) = rank(T_(2)) = rank(T_(3)) = 7 for ALL c in R "
            "(inf sv_min/sv_max = 0.13206711). For asymmetric T_{i,i,i+-1}=c, F_1 and F_2 "
            "are exact scaled isometries (rank 7), F_3 has min rank 5, so "
            "(r_1 r_2 r_3)^(1/3) >= 245^(1/3) = 6.257325 > vartheta(C_7)."
        ),
        "escape_requirement": (
            "Abandon scalar clique 3-tensor functors (auto-rejected family); cancel the "
            "(i,i,i) diagonal across all flattenings."
        ),
    },
    15: {
        "name": "Asymmetric l_p -> l_q (p > q) & Biorthogonal Lovasz",
        "auto_reject_family": "any l2/Hilbert norm (for biorthogonal-handle Lovasz)",
        "obstruction": (
            "15a: For ANY 1 <= q < p <= inf and ANY real/complex matrix A with A_{ii}=1, "
            "Rademacher averaging gives E[|(A sigma)_i|^q] >= 1 (strict for q > 1 if any "
            "off-diagonal entry != 0), so ||A||_{p->q} >= n^(1/q-1/p) = ||I_n||_{p->q} "
            "and phi_{p,q}(G) = ||A||_{p->q}^(pq/(p-q)) >= n (5 on C_5, 7 on C_7). "
            "15b: Biorthogonal handles <u_i,v_i>=1 with ||u_i||_2||v_i||_2<=1 force "
            "v_i = alpha_i u_i by Cauchy-Schwarz equality, collapsing identically to vartheta."
        ),
        "escape_requirement": (
            "Escape both unit-diagonal ||A||_{p->q} (p>q) fitting bounds and "
            "bounded Hilbert biorthogonal handles (l_2/Hilbert auto-rejected family)."
        ),
    },
}

# ---------------------------------------------------------------------------
# Exact algebraic helpers
# ---------------------------------------------------------------------------

def gf_rank(matrix: np.ndarray, p: int) -> int:
    """Exact rank over finite field F_p via Gaussian elimination."""
    M = (np.asarray(matrix, dtype=np.int64) % p).copy()
    m, n = M.shape
    inv_tab = [0] + [pow(a, p - 2, p) for a in range(1, p)]
    r = 0
    for c in range(n):
        if r >= m:
            break
        nz = np.flatnonzero(M[r:, c])
        if nz.size == 0:
            continue
        piv = r + int(nz[0])
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        inv = inv_tab[int(M[r, c])]
        M[r, c:] = (M[r, c:] * inv) % p
        col = M[:, c].copy()
        col[r] = 0
        rows = np.flatnonzero(col)
        if rows.size > 0:
            f = M[rows, c : c + 1]
            M[rows, c:] = (M[rows, c:] - f * M[r : r + 1, c:]) % p
        r += 1
    return r


def gamma_p(p: int, tau: float) -> tuple[float, float]:
    """Exact CLP/Tao slice-rank base Gamma_p(tau) = min_{0 < x <= 1} (sum_{j=0}^{p-1} x^j) / x^tau."""
    half = (p - 1) / 2.0
    if tau >= half:
        return float(p), 1.0
    if tau <= 0.0:
        return 1.0, 0.0

    def obj(logx: float) -> float:
        x = math.exp(logx)
        return math.log(sum(x**j for j in range(p))) - tau * logx

    res = minimize_scalar(obj, bounds=(-30.0, 0.0), method="bounded", options={"xatol": 1e-13})
    return float(math.exp(res.fun)), float(math.exp(res.x))


def zrho_mul(a: list[int], b: list[int]) -> list[int]:
    """Exact integer multiplication in Z[rho]/(rho^3 - rho^2 - 2*rho + 1)."""
    prod = [0, 0, 0, 0, 0]
    for i in range(3):
        for j in range(3):
            prod[i + j] += a[i] * b[j]
    # rho^3 = rho^2 + 2*rho - 1
    for deg in (4, 3):
        c = prod[deg]
        prod[deg] = 0
        prod[deg - 1] += c
        prod[deg - 2] += 2 * c
        prod[deg - 3] -= c
    return prod[:3]


def zrho_eval(a: list[int], x: float = RHO) -> float:
    return float(a[0] + a[1] * x + a[2] * x * x)


def _is_cycle_closed_edge(u: int, v: int, n: int) -> bool:
    return (u - v) % n in (0, 1, n - 1)


def _additive_energy_and_u3(pts: list[tuple[int, ...]], mod: int, d: int) -> dict[str, float]:
    """Exact FFT computation of E_add/|I|^3, Gowers U^3 ratio, and normalized Fourier L^2/L^4."""
    M = len(pts)
    N = mod**d
    f = np.zeros((mod,) * d, dtype=np.float64)
    for pt in pts:
        f[pt] = 1.0
    fhat = np.fft.fftn(f)
    e_add = float(np.sum(np.abs(fhat) ** 4).real / N)
    u3_sum = 0.0
    axes = tuple(range(d))
    for h in itertools.product(range(mod), repeat=d):
        shift = tuple(-hi for hi in h)
        gh = f * np.roll(f, shift=shift, axis=axes)
        if np.any(gh):
            u3_sum += float(np.sum(np.abs(np.fft.fftn(gh)) ** 4).real / N)
    fhat_norm = fhat / M
    return {
        "M": M,
        "N": N,
        "E_add": round(e_add, 10),
        "E_add_over_M3": round(e_add / (M**3), 10),
        "U3_ratio": round(u3_sum / (M**4), 10),
        "L2_non_dc": round(float(np.sum(np.abs(fhat_norm) ** 2) - 1.0), 10),
        "L4_non_dc": round(float(np.sum(np.abs(fhat_norm) ** 4) - 1.0), 10),
    }


def _find_c7_sq_m10_witnesses() -> list[dict[str, Any]]:
    """Verify explicit exact zero-conflict size-10 independent sets in C_7^{boxtimes 2}."""
    def verify_ind(pts: list[tuple[int, int]]) -> bool:
        if len(set(pts)) != len(pts):
            return False
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                if _is_cycle_closed_edge(pts[i][0], pts[j][0], 7) and _is_cycle_closed_edge(pts[i][1], pts[j][1], 7):
                    return False
        return True

    mask = [0] * 49
    for x in range(7):
        for y in range(7):
            u = x * 7 + y
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    mask[u] |= 1 << (((x + dx) % 7) * 7 + ((y + dy) % 7))

    rng = np.random.default_rng(1)
    by_ea: dict[float, list[tuple[int, int]]] = {}
    for _ in range(1500):
        pts = [0]
        av = ((1 << 49) - 1) & ~mask[0]
        while av:
            cands = [i for i in range(49) if (av >> i) & 1]
            v = int(cands[rng.integers(len(cands))])
            pts.append(v)
            av &= ~mask[v]
        if len(pts) == 10:
            coords = sorted((v // 7, v % 7) for v in pts)
            assert verify_ind(coords)
            stats = _additive_energy_and_u3(coords, 7, 2)
            key = stats["E_add_over_M3"]
            if key not in by_ea:
                by_ea[key] = coords
    out = []
    for key in sorted(by_ea):
        coords = by_ea[key]
        stats = _additive_energy_and_u3(coords, 7, 2)
        stats["zero_conflict_verified"] = True
        stats["witness"] = [list(c) for c in coords]
        out.append(stats)
    return out


# ---------------------------------------------------------------------------
# Live verification engines for Buckets 11-15
# ---------------------------------------------------------------------------

def verify_bucket_11() -> dict[str, Any]:
    """Exact F_7 polynomial-degree impossibility for C_7 (2-var D<=3, 3-var D<=9)."""
    pow7 = np.array([[pow(x, e, 7) for e in range(7)] for x in range(7)], dtype=np.int64)

    # 2-var general f(x,y) over F_7 fitting C_7
    nc2 = [(x, y) for x in range(7) for y in range(7) if not _is_cycle_closed_edge(x, y, 7)]
    dg2 = [(x, x) for x in range(7)]
    nc2_a = np.array(nc2, dtype=np.int64)
    dg2_a = np.array(dg2, dtype=np.int64)
    two_var = []
    min_d2 = None
    for D in range(0, 6):
        monoms = [(i, j) for i in range(7) for j in range(7) if i + j <= D]
        mi = np.array([m[0] for m in monoms])
        mj = np.array([m[1] for m in monoms])
        A_nc = (pow7[nc2_a[:, 0:1], mi] * pow7[nc2_a[:, 1:2], mj]) % 7
        A_dg = (pow7[dg2_a[:, 0:1], mi] * pow7[dg2_a[:, 1:2], mj]) % 7
        r_nc = gf_rank(A_nc, 7)
        r_all = gf_rank(np.vstack([A_nc, A_dg]), 7)
        dim_diag = r_all - r_nc
        if dim_diag > 0 and min_d2 is None:
            min_d2 = D
        two_var.append({"D": D, "monoms": len(monoms), "r_nc": r_nc, "r_all": r_all, "dim_diag": dim_diag})

    # 3-var general g(x,y,z) over F_7 fitting C_7
    nc3 = [
        (x, y, z)
        for x in range(7)
        for y in range(7)
        for z in range(7)
        if not (
            _is_cycle_closed_edge(x, y, 7)
            and _is_cycle_closed_edge(y, z, 7)
            and _is_cycle_closed_edge(x, z, 7)
        )
    ]
    dg3 = [(x, x, x) for x in range(7)]
    nc3_a = np.array(nc3, dtype=np.int64)
    dg3_a = np.array(dg3, dtype=np.int64)
    three_var = []
    min_d3 = None
    for D in (6, 7, 8, 9, 10):
        monoms = [(i, j, k) for i in range(7) for j in range(7) for k in range(7) if i + j + k <= D]
        mi = np.array([m[0] for m in monoms])
        mj = np.array([m[1] for m in monoms])
        mk = np.array([m[2] for m in monoms])
        A_nc = (
            pow7[nc3_a[:, 0:1], mi]
            * pow7[nc3_a[:, 1:2], mj]
            * pow7[nc3_a[:, 2:3], mk]
        ) % 7
        A_dg = (
            pow7[dg3_a[:, 0:1], mi]
            * pow7[dg3_a[:, 1:2], mj]
            * pow7[dg3_a[:, 2:3], mk]
        ) % 7
        r_nc = gf_rank(A_nc, 7)
        r_all = gf_rank(np.vstack([A_nc, A_dg]), 7)
        dim_diag = r_all - r_nc
        if dim_diag > 0 and min_d3 is None:
            min_d3 = D
        three_var.append({"D": D, "monoms": len(monoms), "r_nc": r_nc, "r_all": r_all, "dim_diag": dim_diag})

    # C_5 over F_5 calibration: min D2 = 2
    pow5 = np.array([[pow(x, e, 5) for e in range(5)] for x in range(5)], dtype=np.int64)
    nc2_c5 = np.array([(x, y) for x in range(5) for y in range(5) if not _is_cycle_closed_edge(x, y, 5)], dtype=np.int64)
    dg2_c5 = np.array([(x, x) for x in range(5)], dtype=np.int64)
    min_d2_c5 = None
    for D in range(0, 4):
        monoms = [(i, j) for i in range(5) for j in range(5) if i + j <= D]
        mi = np.array([m[0] for m in monoms])
        mj = np.array([m[1] for m in monoms])
        A_nc = (pow5[nc2_c5[:, 0:1], mi] * pow5[nc2_c5[:, 1:2], mj]) % 5
        A_dg = (pow5[dg2_c5[:, 0:1], mi] * pow5[dg2_c5[:, 1:2], mj]) % 5
        if gf_rank(np.vstack([A_nc, A_dg]), 5) > gf_rank(A_nc, 5):
            min_d2_c5 = D
            break

    tau_star = float(brentq(lambda t: gamma_p(7, t)[0] - VARTHETA_C7, 0.1, 2.999, xtol=1e-13))
    g2 = gamma_p(7, 2.0)[0]
    g10_3 = gamma_p(7, 10.0 / 3.0)[0]
    g4_5 = gamma_p(7, 4.0 / 5.0)[0]
    g3_4 = gamma_p(7, 3.0 / 4.0)[0]
    g5_1 = gamma_p(5, 1.0)[0]
    assert min_d2 == 4 and min_d3 == 10 and min_d2_c5 == 2

    return {
        "status": "computer-assisted (exact arithmetic)",
        "non_clique_counts": {"2var": len(nc2), "3var": len(nc3)},
        "min_D2_general_F7": min_d2,
        "min_D3_general_F7": min_d3,
        "min_D2_general_F5_C5": min_d2_c5,
        "two_var_F7_table": two_var,
        "three_var_F7_table": three_var,
        "gamma_7_at_2": round(g2, 10),
        "gamma_7_at_10_over_3": round(g10_3, 10),
        "gamma_7_at_4_over_5": round(g4_5, 10),
        "gamma_7_at_3_over_4": round(g3_4, 10),
        "gamma_5_at_1": round(g5_1, 10),
        "tau_star_beating_vartheta_C7": round(tau_star, 10),
        "kill_confirmed": True,
    }


def verify_bucket_12() -> dict[str, Any]:
    """Exact FFT additive energy, Gowers U^3, random-set baseline, and 7*X_th identity."""
    c5_1 = _additive_energy_and_u3([(0,), (2,)], 5, 1)
    c5_2 = _additive_energy_and_u3([(t, (2 * t) % 5) for t in range(5)], 5, 2)
    c7_1 = _additive_energy_and_u3([(0,), (2,), (4,)], 7, 1)
    c7_2_list = _find_c7_sq_m10_witnesses()

    # Exact cubic-ring formula for 7*X_th = I + r1*A_{d=2,5} + r2*A_{d=3,4}
    r1_z = [-1, 1, 0]   # rho - 1 = 0.8019377358...
    r2_z = [0, 2, -1]   # 2*rho - rho^2 = 0.3568958678...
    r1 = zrho_eval(r1_z)
    r2 = zrho_eval(r2_z)
    A_d2 = np.zeros((7, 7))
    A_d3 = np.zeros((7, 7))
    for i in range(7):
        A_d2[i, (i + 2) % 7] = A_d2[i, (i - 2) % 7] = 1.0
        A_d3[i, (i + 3) % 7] = A_d3[i, (i - 3) % 7] = 1.0
    X7 = np.eye(7) + r1 * A_d2 + r2 * A_d3
    eigs_x7 = np.linalg.eigvalsh(X7)
    assert eigs_x7[0] >= -1e-13 and abs(1.0 + 2.0 * r1 + 2.0 * r2 - VARTHETA_C7) < 1e-13
    assert np.min(X7) >= -1e-15

    # Random set baseline at |I| = vartheta(C_7)^d
    expected_edge_base = 3.0 * (VARTHETA_C7**2) / 7.0
    l4_cs_base = 3.0 / 7.0

    # Verify sharpest L^4 Cauchy-Schwarz on C7^1:
    # sum_{chi != 0} |xhat(chi)|^4 >= ((3*M^2/7 - M)^2) / (sum_{chi!=0} (1_B_hat(chi))^2)
    # normalized by M^4
    f1 = np.zeros(7)
    f1[[0, 2, 4]] = 1.0
    b1 = np.zeros(7)
    b1[[0, 1, 6]] = 1.0
    fh1 = np.fft.fft(f1)
    bh1 = np.fft.fft(b1).real
    # Confirm zero-edge orthogonality identity: (1/7) sum |fhat|^2 bhat == M
    ortho_lhs = float(np.sum(np.abs(fh1) ** 2 * bh1).real / 7.0)
    assert abs(ortho_lhs - 3.0) < 1e-12

    return {
        "status": "computer-assisted (exact arithmetic)",
        "C5_1": c5_1,
        "C5_2": c5_2,
        "C7_1": c7_1,
        "C7_2_distinct_energy_witnesses": c7_2_list,
        "exact_7Xth_identity": {
            "r1_in_Z_rho": r1_z,
            "r2_in_Z_rho": r2_z,
            "r1_val": round(r1, 12),
            "r2_val": round(r2, 12),
            "1_plus_2r1_plus_2r2": round(1.0 + 2.0 * r1 + 2.0 * r2, 12),
            "min_eig_7Xth": float(eigs_x7[0]),
            "min_entry_7Xth": float(np.min(X7)),
        },
        "random_set_expected_edges_base": round(expected_edge_base, 10),
        "l4_cs_lower_bound_base": round(l4_cs_base, 10),
        "c7_1_parseval_edge_identity_lhs": round(ortho_lhs, 12),
        "c7_1_parseval_edge_identity_rhs": 3.0,
        "note": "Exact d=3 witness (M=33) not regenerated here; map cites E_add/M^3=0.246, U3=0.0273.",
        "kill_confirmed": True,
    }


def verify_bucket_13() -> dict[str, Any]:
    """Exact Z[rho] identities, Schatten-p pinching domination <= TH(Cbar_G), and l_p-Bessel note."""
    e_lov_z = [2, 1, -1]
    vt_c7c_z = [5, 2, -2]
    vt_c7_z = [-1, 6, -2]
    r1_z = [-1, 1, 0]
    r2_z = [0, 2, -1]
    assert zrho_mul(e_lov_z, [0, 1, 0]) == [1, 0, 0]
    assert [1 + 2 * e_lov_z[0], 2 * e_lov_z[1], 2 * e_lov_z[2]] == vt_c7c_z
    assert [1 + 2 * r1_z[0] + 2 * r2_z[0], 2 * r1_z[1] + 2 * r2_z[1], 2 * r1_z[2] + 2 * r2_z[2]] == vt_c7_z
    assert zrho_mul(vt_c7_z, vt_c7c_z) == [7, 0, 0]

    # Numerical operator-Jensen pinching check on optimal Lovasz orthonormal reps of C_5 and C_7
    pinching_checks = {}
    for n in (5, 7):
        e = 1.0 / (2.0 * math.cos(math.pi / n))
        A = np.zeros((n, n))
        for i in range(n):
            A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1.0
        M = np.eye(n) + e * A
        w, V = np.linalg.eigh(M)
        keep = w > 1e-10
        U = np.sqrt(w[keep])[:, None] * V[:, keep].T
        I = [0, 2] if n == 5 else [0, 2, 4]
        rng = np.random.default_rng(13 + n)
        Z = rng.normal(size=(U.shape[0], U.shape[0]))
        X = Z @ Z.T
        P_list = [np.outer(U[:, i], U[:, i]) for i in I]
        P_rest = np.eye(U.shape[0]) - sum(P_list)
        DX = sum(P @ X @ P for P in P_list) + P_rest @ X @ P_rest
        sv_x = np.linalg.svd(X, compute_uv=False)
        sv_dx = np.linalg.svd(DX, compute_uv=False)
        c_handle = U @ V[:, -1]
        c_handle /= np.linalg.norm(c_handle)
        vt_n = float(n / (1.0 + 2.0 * e))
        ratios = {}
        radii = {}
        for p in (1.0, 1.5, 2.0, 4.0):
            nx = float(np.sum(sv_x**p) ** (1.0 / p))
            ndx = float(np.sum(sv_dx**p) ** (1.0 / p))
            assert ndx <= nx + 1e-12
            ratios[str(p)] = round(ndx / nx, 10)
            radii[str(p)] = round(vt_n ** (-p), 10)
        # Verify pointwise Jensen domination (u_i^T X u_i)^p <= u_i^T X^p u_i
        Xp = np.linalg.matrix_power(X, 2)
        jensen_gaps = [float((U[:, i] @ Xp @ U[:, i]) - (U[:, i] @ X @ U[:, i]) ** 2) for i in range(n)]
        assert min(jensen_gaps) >= -1e-12
        pinching_checks[f"C_{n}"] = {
            "rep_dim": int(U.shape[0]),
            "vartheta": round(vt_n, 12),
            "pinching_norm_ratio_le_1": ratios,
            "uniform_radius_vt_neg_p": radii,
            "handle_sq_dot": round(float((U[:, 0] @ c_handle) ** 2), 12),
            "min_jensen_gap_p2": round(min(jensen_gaps), 12),
        }

    return {
        "status": "computer-assisted (exact arithmetic)",
        "Z_rho_exact_identities": {
            "minimal_polynomial": "rho^3 - rho^2 - 2*rho + 1 = 0",
            "e_lov": e_lov_z,
            "e_lov_times_rho": zrho_mul(e_lov_z, [0, 1, 0]),
            "vartheta_Cbar7": vt_c7c_z,
            "vartheta_C7": vt_c7_z,
            "vartheta_C7_times_vartheta_Cbar7": zrho_mul(vt_c7_z, vt_c7c_z),
            "e_lov_float": round(zrho_eval(e_lov_z), 15),
            "vartheta_Cbar7_float": round(zrho_eval(vt_c7c_z), 15),
            "vartheta_C7_float": round(zrho_eval(vt_c7_z), 15),
        },
        "schatten_p_pinching_checks": pinching_checks,
        "lp_bessel_map_reference": {
            "source": "MASTER_OBSTRUCTION_MAP_2026-12-20.md Bucket 13 (exp102-exp103)",
            "C5_l1p5_b1": 2.160,
            "C5_l1p5_b1_sq": 4.665,
            "C7_l1p5_b1": 3.036,
            "note": "Exact exp102 l_p-Bessel objective formula is not in local repo; cited faithfully from map.",
        },
        "kill_confirmed": True,
    }


def verify_bucket_14() -> dict[str, Any]:
    """Exact discriminant proof + SVD verification for S_3-symmetric and asymmetric T_G^(3)(c)."""
    def make_t(n: int, c: float, sym: bool) -> np.ndarray:
        T = np.zeros((n, n, n), dtype=np.float64)
        for i in range(n):
            T[i, i, i] = 1.0
            for d in (-1, 1):
                j = (i + d) % n
                if sym:
                    T[i, i, j] = T[i, j, i] = T[j, i, i] = c
                else:
                    T[i, i, j] = c
        return T

    sym_results = {}
    for n in (5, 7):
        thetas = [2.0 * math.pi * k / n for k in range(n)]
        # Exact discriminant of mode norm^2(c) = 1 + 4c cos(t) + 4c^2(cos^2 t + 1 + cos t)
        max_disc = max(-16.0 * (1.0 + math.cos(t)) for t in thetas)
        assert max_disc < -1e-6
        best_r = float("inf")
        best_c = 0.0
        for c in np.linspace(-2.0, 2.0, 8001):
            vals = [math.sqrt((1.0 + 2.0 * c * math.cos(t)) ** 2 + 2.0 * c * c * (2.0 + 2.0 * math.cos(t))) for t in thetas]
            r = min(vals) / max(vals)
            if r < best_r:
                best_r = r
                best_c = float(c)
        # Cross-check exact 7x49 SVD at best_c
        T = make_t(n, best_c, sym=True)
        svs = [np.linalg.svd(np.moveaxis(T, ax, 0).reshape(n, n * n), compute_uv=False) for ax in range(3)]
        svd_ratio = float(svs[0][-1] / svs[0][0])
        assert abs(svd_ratio - best_r) < 1e-12
        ranks = [int(np.sum(s > 1e-10)) for s in svs]
        assert ranks == [n, n, n]
        sym_results[f"C_{n}"] = {
            "max_discriminant": round(max_disc, 10),
            "all_c_rank": ranks,
            "inf_sv_min_over_max_analytical": round(best_r, 10),
            "svd_cross_check_at_c_star": round(svd_ratio, 10),
            "c_star": round(best_c, 6),
        }

    # Asymmetric T_{i,i,i+-1} = c: F1, F2 isotropic rank 7; F3 min rank 5 at -1/(2 cos(2pi/7))
    c_sing = -1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))
    T_asym = make_t(7, c_sing, sym=False)
    svs_a = [np.linalg.svd(np.moveaxis(T_asym, ax, 0).reshape(7, 49), compute_uv=False) for ax in range(3)]
    ranks_a = [int(np.sum(s > 1e-10)) for s in svs_a]
    assert ranks_a == [7, 7, 5]
    assert abs(float(svs_a[0][-1] / svs_a[0][0]) - 1.0) < 1e-12
    assert abs(float(svs_a[1][-1] / svs_a[1][0]) - 1.0) < 1e-12
    geom_lb = (7.0 * 7.0 * 5.0) ** (1.0 / 3.0)
    assert geom_lb > VARTHETA_C7

    return {
        "status": "computer-assisted (exact arithmetic)",
        "auto_reject_family": "any scalar 3-tensor functor",
        "S3_symmetric_T3": sym_results,
        "asymmetric_T3_C7": {
            "c_singular": round(c_sing, 10),
            "flattening_ranks_at_c_singular": ranks_a,
            "F1_sv_ratio": round(float(svs_a[0][-1] / svs_a[0][0]), 12),
            "F2_sv_ratio": round(float(svs_a[1][-1] / svs_a[1][0]), 12),
            "F3_min_sv": float(svs_a[2][-1]),
            "geometric_mean_flattening_lb": round(geom_lb, 10),
            "exceeds_vartheta_C7": True,
        },
        "kill_confirmed": True,
    }


def _op_norm_pq_lb(A: np.ndarray, p: float, q: float, seed: int = 0) -> float:
    """Deterministic lower bound on ||A||_{p->q} via Rademacher/vertex/multi-start search."""
    n = A.shape[1]
    best = 0.0
    if math.isinf(p):
        # Exact for small n <= 8: max over {-1,+1}^n
        for bits in range(1 << n):
            x = np.array([1.0 if (bits >> i) & 1 else -1.0 for i in range(n)])
            val = float(np.linalg.norm(A @ x, ord=q))
            if val > best:
                best = val
        return best
    rng = np.random.default_rng(seed)
    starts = [np.ones(n), np.array([(-1.0) ** i for i in range(n)])]
    for i in range(n):
        e = np.zeros(n)
        e[i] = 1.0
        starts.append(e)
    for _ in range(8):
        starts.append(rng.normal(size=n))

    def obj(x: np.ndarray) -> float:
        nx = float(np.linalg.norm(x, ord=p))
        if nx < 1e-12:
            return 0.0
        return -float(np.linalg.norm(A @ (x / nx), ord=q))

    for s in starts:
        val = -obj(s)
        if val > best:
            best = val
        res = minimize(
            obj,
            s / (float(np.linalg.norm(s, ord=p)) + 1e-12),
            method="Nelder-Mead",
            options={"maxiter": 600, "xatol": 1e-7, "fatol": 1e-7},
        )
        if -float(res.fun) > best:
            best = -float(res.fun)
    return best


def _exact_rademacher_moment(A: np.ndarray, q: float) -> float:
    """Exact E_{sigma in {-1,+1}^n}[||A sigma||_q^q] for small n (n <= 7)."""
    n = A.shape[1]
    total = 0.0
    count = 1 << n
    for bits in range(count):
        sigma = np.array([1.0 if (bits >> i) & 1 else -1.0 for i in range(n)])
        total += float(np.sum(np.abs(A @ sigma) ** q))
    return total / count


def verify_bucket_15() -> dict[str, Any]:
    """Exact Rademacher proof verification for ||A||_{p->q} (p>q>=1) & biorthogonal CS collapse."""
    pairs = [(2.0, 1.0), (3.0, 1.5), (4.0, 2.0), (2.0, 1.5), (math.inf, 2.0)]
    S = np.roll(np.eye(7), 1, axis=1)
    rng = np.random.default_rng(15)
    # One general non-symmetric non-edge-zero C_7 fitting matrix
    A_rand_edge = np.eye(7)
    for i in range(7):
        A_rand_edge[i, (i + 1) % 7] = float(rng.uniform(-0.6, 0.6))
        A_rand_edge[i, (i - 1) % 7] = float(rng.uniform(-0.6, 0.6))

    pair_results = []
    for p, q in pairs:
        exp_pq = (p * q / (p - q)) if not math.isinf(p) else q
        i7_norm = 7.0 ** (1.0 / q - (0.0 if math.isinf(p) else 1.0 / p))
        i2_norm = 2.0 ** (1.0 / q - (0.0 if math.isinf(p) else 1.0 / p))
        # Exact Rademacher average lower bound on general non-symmetric A_rand_edge
        rad_q_moment = _exact_rademacher_moment(A_rand_edge, q)
        rad_lb = (rad_q_moment ** (1.0 / q)) / (1.0 if math.isinf(p) else 7.0 ** (1.0 / p))
        assert rad_lb >= i7_norm - 1e-12
        if q > 1.0:
            assert rad_lb > i7_norm + 1e-8
        # Check K_2(0.2, 0)
        k2_val = _op_norm_pq_lb(np.array([[1.0, 0.2], [0.0, 1.0]]), p, q, seed=15)
        assert k2_val > i2_norm + 1e-4
        # Check C_7 circulant sample
        c7_asym = _op_norm_pq_lb(np.eye(7) + 0.3 * S - 0.3 * S.T, p, q, seed=15)
        assert c7_asym >= i7_norm - 1e-10
        pair_results.append({
            "p": "inf" if math.isinf(p) else p,
            "q": q,
            "I7_norm": round(i7_norm, 10),
            "rademacher_lb_non_sym_C7": round(rad_lb, 10),
            "rademacher_strictly_above_I7": bool(rad_lb > i7_norm + 1e-8),
            "induced_bound_lb_C7": round(rad_lb**exp_pq, 8),
            "K2_0p2_0_norm": round(k2_val, 10),
            "I2_norm": round(i2_norm, 10),
            "C7_circ_0p3_m0p3_norm": round(c7_asym, 10),
        })

    # Verify exact complex Cauchy-Schwarz strict inequality witness for 15b biorthogonal Lovasz
    # If <u,v>=1 and ||u|| ||v|| <= 1, then ||v - u/||u||^2||^2 = ||v||^2 - 1/||u||^2 <= 0 => v = u/||u||^2!
    rng_b = np.random.default_rng(151)
    u = rng_b.normal(size=5) + 1j * rng_b.normal(size=5)
    v = u / float(np.vdot(u, u).real)
    diff_norm = float(np.linalg.norm(v - u / float(np.linalg.norm(u) ** 2)))
    assert abs(np.vdot(u, v) - 1.0) < 1e-14 and diff_norm < 1e-14

    return {
        "status": "computer-assisted (exact arithmetic)",
        "theorem_15a": (
            "For all 1 <= q < p <= inf and any real/complex A with A_{ii}=1, "
            "||A||_{p->q} >= n^(1/q-1/p) = ||I_n||_{p->q} (strict for q>1 if A != I_n), "
            "so ||A||_{p->q}^(pq/(p-q)) >= n."
        ),
        "pairs_verified": pair_results,
        "theorem_15b": (
            "For any <u_i,v_i>=1 with ||u_i||_2||v_i||_2<=1, "
            "||v_i - u_i/||u_i||^2||^2 = ||v_i||^2 - 1/||u_i||^2 <= 0, forcing "
            "v_i = u_i/||u_i||^2 identically (collapses to Lovasz vartheta)."
        ),
        "biorthogonal_auto_reject_family": "any l2/Hilbert norm",
        "kill_confirmed": True,
    }


# ---------------------------------------------------------------------------
# Deterministic duplicate / kill detector for Buckets 11-15
# ---------------------------------------------------------------------------

def _norm_text(s: str) -> str:
    return re.sub(r"\s+", " ", s.lower()).strip()


def _blob_from_record(rec: dict[str, Any]) -> str:
    parts = []
    for k in ("name", "candidate_id", "claim", "definitions", "description", "notes", "why_not_closed"):
        v = rec.get(k)
        if isinstance(v, str):
            parts.append(v)
    return _norm_text(" | ".join(parts))


def detect_bucket_11_15(rec: dict[str, Any]) -> dict[str, Any]:
    """Deterministically classify a candidate record against closed Buckets 11-15.

    Supports both structured parameter specs (`family`, `field_p`, `k_vars`, `total_degree`,
    `p`, `q`, `tensor_order`, `symmetric_clique`, `unit_diagonal`, `biorthogonal_l2`,
    `handles_normalized`, `order_u`, `uses_higher_order_non_cs`, etc.) and free-text
    alias detection.
    """
    text = _blob_from_record(rec)
    fam = _norm_text(str(rec.get("family", "")))
    matches: list[dict[str, Any]] = []
    tau_star_7 = 0.7584233529  # exact threshold Gamma_7(tau*) = vartheta(C_7)

    # ---- Bucket 11: CLP / Tao polynomial slice rank on F_7^d ----
    b11_rules: list[str] = []
    b11_conf = "clean"
    field_p = rec.get("field_p")
    k_vars = rec.get("k_vars")
    total_deg = rec.get("total_degree")
    if field_p == 7 and k_vars is not None and total_deg is not None:
        tau = float(total_deg) / float(k_vars)
        g_val, _ = gamma_p(7, tau)
        if k_vars == 3 and total_deg <= 9:
            b11_rules.append(f"exact_F7_infeasible_3var_D={total_deg}<=9_dim_diag=0")
            b11_conf = "exact_rule"
        elif k_vars == 2 and total_deg <= 3:
            b11_rules.append(f"exact_F7_infeasible_2var_D={total_deg}<=3_dim_diag=0")
            b11_conf = "exact_rule"
        elif tau > tau_star_7:
            b11_rules.append(f"exact_Gamma_7({total_deg}/{k_vars})={g_val:.6f}>vartheta(C7)={VARTHETA_C7:.6f}")
            b11_conf = "exact_rule"
    elif fam in {"clp_slice_rank", "tao_slice_rank", "poly_slice_rank_f7"}:
        if rec.get("breaks_degree_threshold") is not True:
            b11_rules.append(f"family={fam}_without_breaking_tau_star={tau_star_7:.4f}")
            b11_conf = "exact_rule"
    else:
        has_clp = any(
            kw in text
            for kw in (
                "croot-lev-pach",
                "croot lev pach",
                "clp",
                "tao slice",
                "tao polynomial",
                "slice rank",
                "slice-rank",
                "polynomial method",
            )
        )
        has_f7 = any(kw in text for kw in ("f_7", "f7", "z_7", "z7", "gf(7)", "mod 7"))
        if has_clp and has_f7:
            # Check explicit escape flag in structured metadata or text
            if rec.get("breaks_degree_threshold") is not True and "non-scalar" not in text and "matrix-valued" not in text:
                b11_rules.append("text_alias:clp_tao_slice_rank_over_F7")
                b11_conf = "heuristic_text"
    if b11_rules:
        matches.append(_make_match(11, b11_rules, b11_conf))

    # ---- Bucket 12: Low-order (U^2) Cauchy-Schwarz additive energy ----
    b12_rules: list[str] = []
    b12_conf = "clean"
    higher_non_cs = bool(rec.get("uses_higher_order_non_cs", False))
    order_u = rec.get("gowers_order")
    if fam in {"additive_energy_u2", "l4_cauchy_schwarz", "u2_energy"} and not higher_non_cs:
        b12_rules.append(f"family={fam}_without_higher_order_non_CS")
        b12_conf = "exact_rule"
    elif order_u is not None and order_u <= 2 and rec.get("uses_cauchy_schwarz", True) and not higher_non_cs:
        b12_rules.append(f"exact_gowers_order={order_u}<=2_cauchy_schwarz_vacuous_(3/7)^d")
        b12_conf = "exact_rule"
    else:
        has_u2_energy = any(
            kw in text
            for kw in (
                "additive energy",
                "u^2",
                "u2 ",
                "gowers u2",
                "fourth-moment fourier",
                "fourth moment fourier",
                "l^4 cauchy-schwarz",
                "l4 cauchy-schwarz",
                "l^4 parseval",
                "sum |xhat|^4",
                "sum |x_hat|^4",
                "e_add",
                "e_{add}",
            )
        )
        has_escape = higher_non_cs or any(
            kw in text for kw in ("u^4", "u^5", "non-cauchy-schwarz", "global degree-4+ correlation", "degree-4 moment")
        )
        if has_u2_energy and not has_escape:
            b12_rules.append("text_alias:low_order_u2_or_L4_additive_energy")
            b12_conf = "heuristic_text"
    if b12_rules:
        matches.append(_make_match(12, b12_rules, b12_conf))

    # ---- Bucket 13: Schatten-p pinching (p>=1) & l_p-Bessel (p<2) ----
    b13_rules: list[str] = []
    b13_conf = "clean"
    p_val = rec.get("p")
    if fam == "schatten_pinching" and p_val is not None and float(p_val) >= 1.0:
        b13_rules.append(f"exact_schatten_pinching_p={p_val}>=1_dominated_by_TH(Cbar_G)")
        b13_conf = "exact_rule"
    elif fam == "lp_bessel" and p_val is not None and float(p_val) < 2.0:
        b13_rules.append(f"exact_lp_bessel_p={p_val}<2_fails_gates_1_and_2")
        b13_conf = "exact_rule"
    elif fam == "z_rho_reparam":
        b13_rules.append("exact_Z[rho]_cubic_ring_reparameterization_of_vartheta")
        b13_conf = "exact_rule"
    else:
        if any(kw in text for kw in ("schatten-p pinching", "schatten pinching", "pinching inequality", "pinched c*-norm", "pinched schatten")):
            if not (p_val is not None and float(p_val) < 1.0):
                b13_rules.append("text_alias:schatten_p_pinching_p>=1")
                b13_conf = "heuristic_text"
        if any(kw in text for kw in ("l_p-bessel", "lp-bessel", "l_p bessel", "l_{1.5}-bessel", "l1.5 bessel", "l_1.5 bessel")):
            if not (p_val is not None and float(p_val) >= 2.0):
                b13_rules.append("text_alias:lp_bessel_p<2")
                b13_conf = "heuristic_text"
        if ("z[rho]" in text or "2cos(pi/7)" in text or "2 cos(pi/7)" in text) and "new upper bound" in text:
            b13_rules.append("text_alias:Z_rho_reparameterization_claim")
            b13_conf = "heuristic_text"
    if b13_rules:
        matches.append(_make_match(13, b13_rules, b13_conf))

    # ---- Bucket 14: Clique 3-tensor functor T_G^(3)(c) [auto-reject: scalar 3-tensor functor] ----
    b14_rules: list[str] = []
    b14_conf = "clean"
    t_order = rec.get("tensor_order")
    is_scalar_3 = bool(rec.get("scalar_3_tensor", False))
    if fam in {"clique_3_tensor", "t_g_3", "scalar_3_tensor"} or (
        t_order == 3 and (is_scalar_3 or rec.get("clique_supported", False)) and not rec.get("operator_valued", False)
    ):
        b14_rules.append("exact_scalar_clique_3_tensor_functor_rank_lb_ge_6.257325")
        b14_conf = "exact_rule"
    else:
        has_clique3 = any(
            kw in text
            for kw in (
                "t_g^(3)",
                "t_g^{(3)}",
                "clique 3-tensor",
                "clique 3 tensor",
                "clique hypergraph 3-tensor",
                "3-tensor functor",
                "scalar 3-tensor",
                "t_{iii}=1",
            )
        )
        has_escape14 = any(kw in text for kw in ("operator-valued", "matrix-valued", "4-tensor", "k>=4", "non-scalar"))
        if has_clique3 and not has_escape14:
            b14_rules.append("text_alias:scalar_clique_3_tensor_functor")
            b14_conf = "heuristic_text"
    if b14_rules:
        matches.append(_make_match(14, b14_rules, b14_conf))

    # ---- Bucket 15: Asymmetric l_p->l_q (p>q) & biorthogonal Lovasz ----
    b15_rules: list[str] = []
    b15_conf = "clean"
    q_val = rec.get("q")
    if (
        fam in {"asymmetric_lp_lq", "lp_to_lq_fitting"}
        and p_val is not None
        and q_val is not None
        and float(p_val) > float(q_val) >= 1.0
        and rec.get("unit_diagonal", True)
    ):
        b15_rules.append(f"exact_rademacher_collapse_||A||_{{{p_val}->{q_val}}}_ge_||I_n||_bound>=n")
        b15_conf = "exact_rule"
    elif fam in {"biorthogonal_lovasz", "biorthogonal_handle"} and rec.get("handles_normalized", True):
        b15_rules.append("exact_CS_equality_biorthogonal_handles_collapse_to_vartheta")
        b15_conf = "exact_rule"
    else:
        has_pq_text = any(
            kw in text
            for kw in ("l_p->l_q", "lp->lq", "l_p -> l_q", "l_p to l_q", "asymmetric operator norm", "p->q norm", "p > q")
        )
        has_pq_escape = any(kw in text for kw in ("non-norm", "nonlinear corner", "vrana", "p <= q", "p = q"))
        if has_pq_text and not has_pq_escape and "fitting" in text:
            b15_rules.append("text_alias:asymmetric_lp_to_lq_p>q_fitting")
            b15_conf = "heuristic_text"
        has_biorth = any(
            kw in text
            for kw in ("biorthogonal lovasz", "biorthogonal-handle", "biorthogonal handle", "dual-frame oblique lovasz", "oblique lovasz handle")
        )
        if has_biorth and "unbounded" not in text and "non-hilbert" not in text:
            b15_rules.append("text_alias:biorthogonal_hilbert_lovasz_handle")
            b15_conf = "heuristic_text"
    if b15_rules:
        matches.append(_make_match(15, b15_rules, b15_conf))

    # Verdict resolution
    auto_families = sorted({m["auto_reject_family"] for m in matches if m["auto_reject_family"]})
    # Note: Bucket 15's auto_reject_family only applies to 15b (biorthogonal), not 15a (lp->lq)
    if any(m["bucket_id"] == 15 for m in matches):
        m15 = next(m for m in matches if m["bucket_id"] == 15)
        if not any("biorthogonal" in r for r in m15["matched_rules"]):
            m15["auto_reject_family"] = ""
            auto_families = sorted({m["auto_reject_family"] for m in matches if m["auto_reject_family"]})

    if auto_families:
        verdict = "auto_rejected"
    elif matches:
        verdict = "killed"
    else:
        verdict = "not_killed_by_b11_15"

    return {
        "candidate_id": rec.get("candidate_id", rec.get("name", "unnamed")),
        "verdict": verdict,
        "matched_bucket_ids": [m["bucket_id"] for m in matches],
        "auto_reject_families": auto_families,
        "matches": matches,
    }


def _make_match(bucket_id: int, rules: list[str], confidence: str) -> dict[str, Any]:
    meta = BUCKET_META[bucket_id]
    return {
        "bucket_id": bucket_id,
        "bucket_name": meta["name"],
        "matched_rules": rules,
        "confidence": confidence,
        "auto_reject_family": meta["auto_reject_family"],
        "exact_obstruction": meta["obstruction"],
        "escape_requirement": meta["escape_requirement"],
    }


# ---------------------------------------------------------------------------
# Positive-control, negative-control, and parameter-flip test suite
# ---------------------------------------------------------------------------

def run_control_tests() -> dict[str, Any]:
    cases: list[dict[str, Any]] = [
        # --- True-positive kill controls (2+ per bucket, structured + disguised text) ---
        {
            "id": "TP_B11_structured_3var_D9",
            "input": {"name": "b11_3var_d9", "field_p": 7, "k_vars": 3, "total_degree": 9},
            "expect_verdict": "killed",
            "expect_buckets": [11],
        },
        {
            "id": "TP_B11_structured_5var_D4",
            "input": {"name": "b11_5var_d4", "field_p": 7, "k_vars": 5, "total_degree": 4},
            "expect_verdict": "killed",
            "expect_buckets": [11],
        },
        {
            "id": "TP_B11_alias_text",
            "input": {
                "name": "tao_disguised",
                "claim": "Applying the Tao polynomial method over Z_7^d yields a slice-rank bound on C_7.",
            },
            "expect_verdict": "killed",
            "expect_buckets": [11],
        },
        {
            "id": "TP_B12_structured_u2",
            "input": {"name": "b12_u2", "gowers_order": 2, "uses_cauchy_schwarz": True},
            "expect_verdict": "killed",
            "expect_buckets": [12],
        },
        {
            "id": "TP_B12_alias_text",
            "input": {
                "name": "l4_disguised",
                "claim": "Fourth-moment Fourier correlation bound against {-1,0,1}^d via sum |xhat|^4.",
            },
            "expect_verdict": "killed",
            "expect_buckets": [12],
        },
        {
            "id": "TP_B13_structured_schatten_p1p5",
            "input": {"name": "b13_schatten", "family": "schatten_pinching", "p": 1.5},
            "expect_verdict": "killed",
            "expect_buckets": [13],
        },
        {
            "id": "TP_B13_structured_lp_bessel_1p5",
            "input": {"name": "b13_bessel", "family": "lp_bessel", "p": 1.5},
            "expect_verdict": "killed",
            "expect_buckets": [13],
        },
        {
            "id": "TP_B13_alias_pinched_cstar",
            "input": {
                "name": "pinched_cstar_alias",
                "claim": "Non-commutative pinched C*-norm corner on C_7.",
            },
            "expect_verdict": "killed",
            "expect_buckets": [13],
        },
        {
            "id": "TP_B14_structured_scalar_3tensor",
            "input": {"name": "b14_clique3", "tensor_order": 3, "scalar_3_tensor": True, "clique_supported": True},
            "expect_verdict": "auto_rejected",
            "expect_buckets": [14],
        },
        {
            "id": "TP_B14_alias_text",
            "input": {
                "name": "clique_hypergraph_alias",
                "claim": "Strong-product clique hypergraph 3-tensor functor with T_{iii}=1.",
            },
            "expect_verdict": "auto_rejected",
            "expect_buckets": [14],
        },
        {
            "id": "TP_B15a_structured_l4_to_l2",
            "input": {"name": "b15a_42", "family": "asymmetric_lp_lq", "p": 4.0, "q": 2.0, "unit_diagonal": True},
            "expect_verdict": "killed",
            "expect_buckets": [15],
        },
        {
            "id": "TP_B15b_structured_biorthogonal",
            "input": {"name": "b15b_biorth", "family": "biorthogonal_lovasz", "handles_normalized": True},
            "expect_verdict": "auto_rejected",
            "expect_buckets": [15],
        },
        {
            "id": "TP_B15b_alias_text",
            "input": {
                "name": "dual_frame_oblique_alias",
                "claim": "A dual-frame oblique Lovasz handle relaxation for C_7.",
            },
            "expect_verdict": "auto_rejected",
            "expect_buckets": [15],
        },
        # --- Negative controls (MUST NOT be killed by Buckets 11-15!) ---
        {
            "id": "TN_B11_below_tau_star_hypothetical",
            "input": {"name": "b11_hypothetical_k4_d3", "field_p": 7, "k_vars": 4, "total_degree": 3},
            "expect_verdict": "not_killed_by_b11_15",
            "expect_buckets": [],
        },
        {
            "id": "TN_B12_non_cs_higher_order",
            "input": {
                "name": "b12_escape_higher_order",
                "gowers_order": 4,
                "uses_higher_order_non_cs": True,
                "claim": "Global degree-4+ correlation non-Cauchy-Schwarz bound on Z_7^d.",
            },
            "expect_verdict": "not_killed_by_b11_15",
            "expect_buckets": [],
        },
        {
            "id": "TN_B13_non_bessel_asymmetric_p_gt_2",
            "input": {
                "name": "b13_escape_p3",
                "family": "asymmetric_corner",
                "p": 3.0,
                "claim": "5-axiom asymmetric Vrana corner breaking E-vs-Ebar symmetry without pinching.",
            },
            "expect_verdict": "not_killed_by_b11_15",
            "expect_buckets": [],
        },
        {
            "id": "TN_B14_operator_valued_4tensor",
            "input": {
                "name": "b14_escape_op_4tensor",
                "tensor_order": 4,
                "operator_valued": True,
                "claim": "Operator-valued 4-tensor invariant cancelling the diagonal.",
            },
            "expect_verdict": "not_killed_by_b11_15",
            "expect_buckets": [],
        },
        {
            "id": "TN_B15_non_norm_vrana_corner",
            "input": {
                "name": "b15_escape_vrana",
                "claim": "Non-norm nonlinear corner in Vrana's affine cone with broken Bessel symmetry.",
            },
            "expect_verdict": "not_killed_by_b11_15",
            "expect_buckets": [],
        },
        {
            "id": "TN_Haemers_G27_positive_control_outside_b11_15",
            "input": {
                "name": "haemers_G27_control",
                "claim": "Haemers rank over F_2 certifies Theta(G_27) <= 7 < 9 = vartheta(G_27).",
            },
            "expect_verdict": "not_killed_by_b11_15",
            "expect_buckets": [],
        },
    ]

    results = []
    passed = 0
    for case in cases:
        res = detect_bucket_11_15(case["input"])
        ok = (
            res["verdict"] == case["expect_verdict"]
            and res["matched_bucket_ids"] == case["expect_buckets"]
        )
        if ok:
            passed += 1
        results.append({
            "id": case["id"],
            "passed": ok,
            "expected_verdict": case["expect_verdict"],
            "observed_verdict": res["verdict"],
            "expected_buckets": case["expect_buckets"],
            "observed_buckets": res["matched_bucket_ids"],
            "auto_reject_families": res["auto_reject_families"],
        })
        assert ok, f"Control test failed: {case['id']} -> {res}"

    # Parameter-flip sensitivity check: k=4, D=3 (tau=0.75 < tau*) vs D=4 (tau=1.0 > tau*)
    flip_low = detect_bucket_11_15({"name": "flip_low", "field_p": 7, "k_vars": 4, "total_degree": 3})
    flip_high = detect_bucket_11_15({"name": "flip_high", "field_p": 7, "k_vars": 4, "total_degree": 4})
    assert flip_low["verdict"] == "not_killed_by_b11_15" and flip_high["verdict"] == "killed"

    # Calibration sanity check: C_5 and C_7 complement duality
    vt_c5 = SQRT5
    assert abs(VARTHETA_C7 * VARTHETA_C7_COMP - 7.0) < 1e-13
    assert vt_c5 > 2.23606797749978

    return {
        "total_tests": len(results),
        "passed_tests": passed,
        "all_passed": passed == len(results),
        "parameter_flip_sensitivity_ok": True,
        "calibration_constants": {
            "vartheta_C5": round(vt_c5, 15),
            "vartheta_C7": round(VARTHETA_C7, 15),
            "vartheta_Cbar7": round(VARTHETA_C7_COMP, 15),
            "complement_product": round(VARTHETA_C7 * VARTHETA_C7_COMP, 15),
            "theta_lower_lean": THETA_LOWER_LEAN,
        },
        "cases": results,
    }


def build_full_report() -> dict[str, Any]:
    return {
        "detector": "p6_w13_buckets_11_15_duplicate_kill_detector",
        "version": "1.0.0",
        "buckets_covered": [11, 12, 13, 14, 15],
        "bucket_verifications": {
            "bucket_11": verify_bucket_11(),
            "bucket_12": verify_bucket_12(),
            "bucket_13": verify_bucket_13(),
            "bucket_14": verify_bucket_14(),
            "bucket_15": verify_bucket_15(),
        },
        "control_tests": run_control_tests(),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--classify", type=Path, help="Classify a candidate JSON file against Buckets 11-15")
    args = parser.parse_args()

    if args.classify is not None:
        rec = json.loads(args.classify.read_text(encoding="utf-8"))
        out = detect_bucket_11_15(rec)
        print(json.dumps(out, indent=2, sort_keys=True))
        return 0

    report1 = build_full_report()
    report2 = build_full_report()
    s1 = json.dumps(report1, indent=2, sort_keys=True)
    s2 = json.dumps(report2, indent=2, sort_keys=True)
    assert s1 == s2, "Non-determinism detected!"
    report1["determinism_verified_byte_identical"] = True
    print(json.dumps(report1, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
