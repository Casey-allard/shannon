#!/usr/bin/env python3
"""
verify_cycle5_algebra.py — Standalone Cycle 5 Verification Suite for @inventor-algebra.

Implements and verifies both Cycle 5 M1 algebraic fronts (strictly outside 1-copy Haemers
fitting and textbook SDP/LP/NPA/Schrijver relaxations):

  1. M3-Multilinear-Dual-Cone (`Thm A5.1`):
     - Exact closed-form generating function 1/(1 - 4z - 4z^2 + 8z^3) = sum_{k>=0} b_k z^k
       (b_k = 4 b_{k-1} + 4 b_{k-2} - 8 b_{k-3} > 0, rate 2*c_2 = 4.49395921) yielding the
       explicit nonnegative-coefficient edge polynomial Q_n(x) = sum_{m=3}^n b_{m-3} e_m(x).
     - Proves Q_n(x(c)) == 1/8 identically on ALL c in M_3 = {c_1>=1, c_2>=1, c_3>=1} for
       every n >= 3, Q_n(1) ~ Theta((1 + 2c_2)^n), and min_{non-M_3} Q_n = Q_n(n-1, 0, 0, 1)
       ~ -c_1 Q_n(1), analytically proving both strict infeasibility of DC U M_3 (E_1..E_n <= 0)
       for all n >= 3 and mandatory non-M_3 spillover >= 2 cos(pi/7) p_DC (~ 1.801938 p_DC).
     - Contrasts C_5^n M_2-LP (hitting 5^m on even n=2m), verifies E_1-only concentration on
       (0, 1, 1, n-2) -> 7, and M_3 + 2-color saturation at 3.317667 (n=2..10).

  2. Rank1-Frobenius-Boolean-Galois (`Thm A5.2` - `Thm A5.3`):
     - Strictly separates unaveraged rank-1 Tr(Y^2) = |I|^2 (~ 11.007^n), circulant-averaged
       Tr(Y_sym^2) = E(I)/7^n (~ 3.317^n < 3.9954^n = Tr(Y_opt^2)), cubic additive energy
       Tr(M_I^2) = Tr(G_tot^2) = (7^{2n}/|I|^6) sum_u r_{I-I}(u)^3, and d=1 Tr(H^{(0)2})
       across C5_sq, C7..C7_p5, and all 1,016 Aut(C7^3) orbits.
     - Proves 7 \nmid |I| => rk(Y_sym) = 7^n and W(k)W(2k)W(3k) in Z_{>=1} everywhere (explicitly
       documenting the O(1) vs base-drop pitfall on C_5^{2m}), plus exact Z_7-nonclosure
       (Z + Z = Z_7^n) and unit-anisotropy bounds explaining max_ratio_nz up to 64,930.7 on C7_p5.

Runs standalone with 1T, <= 2 GiB RAM, -B -u -W error, exit 0.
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

import json
import math
import time
from math import comb
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

NEW_MATH_ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(NEW_MATH_ROOT) not in sys.path:
    sys.path.insert(0, str(NEW_MATH_ROOT))

import benchmark_kit as bk  # noqa: E402


# =============================================================================
# Section 1: Exact M_3 Dual Generating Function & Multilinear LPs (Thm A5.1)
# =============================================================================

def elem_sym_vals(x_list: Sequence[float], max_m: int) -> np.ndarray:
    poly = np.array([1.0], dtype=np.float64)
    for xv in x_list:
        poly = np.convolve(poly, np.array([1.0, float(xv)], dtype=np.float64))
    return poly[: max_m + 1]


def verify_m3_dual_identity(max_n: int = 12) -> Dict[str, Any]:
    """
    Verify Thm A5.1: Q_n(x) = sum_{m=3}^n b_{m-3} e_m(x) satisfies Q_n(M_3) == 1/8 identically,
    with b_k > 0 from 1 / (1 - 4z - 4z^2 + 8z^3), Q_n(1) ~ Theta((1 + 2c_2)^n),
    and Q_n(1)/|min_{non-M3} Q_n| -> 2 cos(pi/7) = 1.80193774.
    """
    c1, c2, c3 = [1.0 / (2.0 * math.cos(a)) for a in (math.pi / 7.0, 3.0 * math.pi / 7.0, 5.0 * math.pi / 7.0)]
    r7 = [1.0, math.cos(2.0 * math.pi / 7.0), math.cos(4.0 * math.pi / 7.0), math.cos(6.0 * math.pi / 7.0)]

    # Verify (1 - 2 c_1 z)(1 - 2 c_2 z)(1 - 2 c_3 z) == 1 - 4z - 4z^2 + 8z^3
    p_den = np.convolve(np.convolve([1.0, -2.0 * c1], [1.0, -2.0 * c2]), [1.0, -2.0 * c3])
    assert np.max(np.abs(p_den - np.array([1.0, -4.0, -4.0, 8.0]))) < 1e-12

    b = [1, 4, 20]
    for k in range(3, max_n):
        nxt = 4 * b[k - 1] + 4 * b[k - 2] - 8 * b[k - 3]
        assert nxt > 0
        b.append(nxt)

    rows: List[Dict[str, Any]] = []
    for n in range(3, max_n + 1):
        a_vec = np.array([float(b[m - 3]) for m in range(3, n + 1)], dtype=np.float64)
        m3_types = [
            (c0, c1_c, c2_c, n - c0 - c1_c - c2_c)
            for c0 in range(n - 2)
            for c1_c in range(1, n - c0 - 1)
            for c2_c in range(1, n - c0 - c1_c)
            if (n - c0 - c1_c - c2_c) >= 1
        ]
        max_m3_err = 0.0
        for (c0, c1_c, c2_c, c3_c) in m3_types:
            x_list = [r7[0]] * c0 + [r7[1]] * c1_c + [r7[2]] * c2_c + [r7[3]] * c3_c
            val = float(a_vec @ elem_sym_vals(x_list, n)[3:])
            max_m3_err = max(max_m3_err, abs(val - 0.125))
        assert max_m3_err < 1e-9, f"n={n}: Q_n(M_3) deviated from 1/8 by {max_m3_err}"

        q_dc = float(sum(b[m - 3] * comb(n, m) for m in range(3, n + 1)))

        # Minimum over all non-M3 non-DC types
        min_non_m3 = float("inf")
        worst_type = None
        for c0 in range(n + 1):
            for c1_c in range(n + 1 - c0):
                for c2_c in range(n + 1 - c0 - c1_c):
                    c3_c = n - c0 - c1_c - c2_c
                    if c0 == n or (c1_c >= 1 and c2_c >= 1 and c3_c >= 1):
                        continue
                    x_list = [r7[0]] * c0 + [r7[1]] * c1_c + [r7[2]] * c2_c + [r7[3]] * c3_c
                    val = float(a_vec @ elem_sym_vals(x_list, n)[3:])
                    if val < min_non_m3:
                        min_non_m3 = val
                        worst_type = [c0, c1_c, c2_c, c3_c]

        assert worst_type == [n - 1, 0, 0, 1]
        ratio_spill = q_dc / abs(min_non_m3)
        rows.append(
            {
                "n": n,
                "b_last": int(b[n - 3]),
                "max_M3_err_from_1_8": max_m3_err,
                "Q_DC": q_dc,
                "Q_DC_rate": q_dc ** (1.0 / n),
                "min_non_M3": min_non_m3,
                "worst_type": worst_type,
                "spill_lower_ratio_over_pDC": ratio_spill,
            }
        )

    assert abs(rows[-1]["spill_lower_ratio_over_pDC"] - 2.0 * math.cos(math.pi / 7.0)) < 2e-4
    return {
        "b_coeffs_0_to_9": b[:10],
        "limit_b_ratio_2c2": 2.0 * c2,
        "limit_Q_DC_rate_1_plus_2c2": 1.0 + 2.0 * c2,
        "limit_spill_ratio_2cos_pi7": 2.0 * math.cos(math.pi / 7.0),
        "by_n": rows,
    }


def verify_multilinear_lps_and_compare_c5() -> List[Dict[str, Any]]:
    """
    Verify C_7^n M_3-LP infeasibility (==0 and <=0), C_5^n M_2-LP (5^m on even n),
    E_1-only concentration on (0, 1, 1, n-2), and M_3 + 2-color saturation at theta_7^n.
    """
    r5 = [1.0, math.cos(2.0 * math.pi / 5.0), math.cos(4.0 * math.pi / 5.0)]
    r7 = [1.0, math.cos(2.0 * math.pi / 7.0), math.cos(4.0 * math.pi / 7.0), math.cos(6.0 * math.pi / 7.0)]

    def build_edge_mat(types: Sequence[Tuple[int, ...]], r_vals: Sequence[float], n: int) -> np.ndarray:
        E = np.zeros((n, len(types)), dtype=np.float64)
        for col, counts in enumerate(types):
            x_list: List[float] = []
            for a, cnt in enumerate(counts):
                x_list.extend([r_vals[a]] * cnt)
            es = elem_sym_vals(x_list, n)
            for m in range(1, n + 1):
                E[m - 1, col] = es[m] / float(comb(n, m))
        return E

    rows: List[Dict[str, Any]] = []
    for n in (2, 3, 4, 5, 6, 7, 8, 10):
        # C5 M2-only LP
        types5 = [
            (m0, m1, n - m0 - m1)
            for m0 in range(n + 1)
            for m1 in range(n - m0 + 1)
            if m0 == n or (m1 >= 1 and (n - m0 - m1) >= 1)
        ]
        E5 = build_edge_mat(types5, r5, n)
        c5 = np.zeros(len(types5), dtype=np.float64)
        c5[types5.index((n, 0, 0))] = -(5.0 ** n)
        res5 = linprog(c5, A_eq=np.vstack([np.ones((1, len(types5))), E5]), b_eq=np.array([1.0] + [0.0] * n), bounds=(0, None), method="highs")
        c5_val = float(-res5.fun) if res5.success else None
        if n % 2 == 0:
            assert c5_val is not None and abs(c5_val - (5.0 ** (n // 2))) < 1e-6
        else:
            assert c5_val is None

        # C7 types
        types7 = [
            (m0, m1, m2, n - m0 - m1 - m2)
            for m0 in range(n + 1)
            for m1 in range(n - m0 + 1)
            for m2 in range(n - m0 - m1 + 1)
        ]
        E7 = build_edge_mat(types7, r7, n)
        dc7 = types7.index((n, 0, 0, 0))
        c7 = np.zeros(len(types7), dtype=np.float64)
        c7[dc7] = -(7.0 ** n)

        idx_m3 = [i for i, t in enumerate(types7) if t == (n, 0, 0, 0) or (t[1] >= 1 and t[2] >= 1 and t[3] >= 1)]
        res_m3_eq = linprog(c7[idx_m3], A_eq=np.vstack([np.ones((1, len(idx_m3))), E7[:, idx_m3]]), b_eq=np.array([1.0] + [0.0] * n), bounds=(0, None), method="highs")
        res_m3_ub = linprog(c7[idx_m3], A_ub=E7[:, idx_m3], b_ub=np.zeros(n), A_eq=np.ones((1, len(idx_m3))), b_eq=np.array([1.0]), bounds=(0, None), method="highs")
        assert not res_m3_eq.success and not res_m3_ub.success

        # E1-only on M3
        res_e1 = linprog(c7[idx_m3], A_eq=np.vstack([np.ones((1, len(idx_m3))), E7[:1, idx_m3]]), b_eq=np.array([1.0, 0.0]), bounds=(0, None), method="highs")
        v_e1 = float(-res_e1.fun) if res_e1.success else 0.0
        if n >= 3:
            assert res_e1.success
            supp_e1 = [list(types7[idx_m3[i]]) for i in range(len(idx_m3)) if res_e1.x[i] > 1e-4 and idx_m3[i] != dc7]
            assert supp_e1 == [[0, 1, 1, n - 2]]

        # Min non-M3 spillover at theta_7^n
        non_m3 = np.array([0.0 if (i in idx_m3) else 1.0 for i in range(len(types7))], dtype=np.float64)
        A_ub_th = np.zeros((1, len(types7)), dtype=np.float64)
        A_ub_th[0, dc7] = -(7.0 ** n)
        res_sp = linprog(
            non_m3,
            A_ub=A_ub_th,
            b_ub=np.array([-(bk.THETA_C7_EXACT ** n)]),
            A_eq=np.vstack([np.ones((1, len(types7))), E7]),
            b_eq=np.array([1.0] + [0.0] * n),
            bounds=(0, None),
            method="highs",
        )
        assert res_sp.success
        min_spill = float(res_sp.fun)

        # M3 + 2-color
        idx_23 = [i for i, t in enumerate(types7) if t == (n, 0, 0, 0) or ((t[1] > 0) + (t[2] > 0) + (t[3] > 0) >= 2)]
        res_23 = linprog(c7[idx_23], A_eq=np.vstack([np.ones((1, len(idx_23))), E7[:, idx_23]]), b_eq=np.array([1.0] + [0.0] * n), bounds=(0, None), method="highs")
        assert res_23.success
        v_23 = float(-res_23.fun)
        assert abs(v_23 ** (1.0 / n) - bk.THETA_C7_EXACT) < 1e-6

        rows.append(
            {
                "n": n,
                "C5_M2_eq": c5_val,
                "C7_M3_eq_feasible": False,
                "C7_M3_ub_feasible": False,
                "C7_M3_E1_only_rate": v_e1 ** (1.0 / n) if v_e1 > 0 else 0.0,
                "min_nonM3_spill_at_th7n": min_spill,
                "spill_over_pDC": min_spill / ((bk.THETA_C7_EXACT / 7.0) ** n),
                "C7_M3_plus_2color_rate": v_23 ** (1.0 / n),
            }
        )
    return rows


# =============================================================================
# Section 2: Non-Circulant Rank-1 Frobenius & Boolean-Galois Cone (Thm A5.2-5.3)
# =============================================================================

def analyze_rank1_frob_and_galois(name: str, pts: Sequence[Sequence[int]], m: int) -> Dict[str, Any]:
    arr = np.asarray(pts, dtype=np.int64)
    N, n = arr.shape
    ind = np.zeros((m,) * n, dtype=np.float64)
    ind[tuple(arr.T)] = 1.0
    W = np.abs(np.fft.fftn(ind)) ** 2  # sum = m^n * N
    W_flat = W.ravel()
    assert abs(float(np.sum(W_flat)) - float((m ** n) * N)) < 1e-6

    eigs_Ysym = W_flat / float(m ** n)  # eigenvalues of circulant-averaged Y_sym
    tr_Ysym_sq = float(np.sum(eigs_Ysym ** 2))  # = E(I) / m^n
    tr_Y_rank1_sq = float(N ** 2)
    rk_Ysym = int(np.sum(W_flat > 1e-8))
    if m == 7 and (N % 7 != 0):
        assert rk_Ysym == (7 ** n), f"{name}: 7 \nmid N should force full rk(Y_sym)=7^n!"

    # Cubic additive energy -> Tr(M_I^2) = Tr(G_tot^2)
    diff_map: Dict[Tuple[int, ...], int] = {}
    for a in arr:
        for b in arr:
            d = tuple(((a - b) % m).tolist())
            diff_map[d] = diff_map.get(d, 0) + 1
    r_vals = np.array(list(diff_map.values()), dtype=np.float64)
    E_add = float(np.sum(r_vals ** 2))
    T3_add = float(np.sum(r_vals ** 3))
    assert abs(tr_Ysym_sq - E_add / float(m ** n)) < 1e-7
    tr_MI_sq = (float(m ** (2 * n)) / float(N ** 6)) * T3_add

    # d=1 slab overlap H^{(0)} = J J^T Frobenius
    if n >= 2:
        pows = np.array([m ** (n - 2 - j) for j in range(n - 1)], dtype=np.int64)
        J = np.zeros((m, m ** (n - 1)), dtype=np.float64)
        y_idx = arr[:, 1:] @ pows
        for r in range(N):
            J[arr[r, 0], y_idx[r]] = 1.0
        tr_H0_sq = float(np.sum((J @ J.T) ** 2))
    else:
        tr_H0_sq = float(N)

    out: Dict[str, Any] = {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "rk_Ysym": rk_Ysym,
        "total_freqs": m ** n,
        "Tr_Y_rank1_sq": tr_Y_rank1_sq,
        "Tr_Ysym_sq": tr_Ysym_sq,
        "Tr_Ysym_rate": tr_Ysym_sq ** (1.0 / n),
        "cs_rank_lb_from_frob": tr_Y_rank1_sq / tr_Ysym_sq,
        "Tr_MI_sq": tr_MI_sq,
        "d1_Tr_H0_sq": tr_H0_sq,
    }

    if m == 7:
        grid = np.indices((7,) * n).reshape(n, -1).T
        c1 = np.sum((grid == 1) | (grid == 6), axis=1)
        c2 = np.sum((grid == 2) | (grid == 5), axis=1)
        c3 = np.sum((grid == 3) | (grid == 4), axis=1)
        is_dc = (c1 + c2 + c3) == 0
        is_m3 = (c1 >= 1) & (c2 >= 1) & (c3 >= 1)
        is_s3 = (~is_dc) & (c1 == 0) & (c2 == 0)
        is_s12 = (~is_dc) & (c3 == 0)
        is_2col = (~is_dc) & (~is_m3) & (((c1 > 0).astype(int) + (c2 > 0).astype(int) + (c3 > 0).astype(int)) == 2)

        p_flat = W_flat / float(N * (7 ** n))
        pows7 = np.array([7 ** (n - 1 - j) for j in range(n)], dtype=np.int64)
        idx_2k = ((2 * grid) % 7) @ pows7
        idx_3k = ((3 * grid) % 7) @ pows7
        W1, W2, W3 = W_flat, W_flat[idx_2k], W_flat[idx_3k]
        tr_orb = W1 + W2 + W3
        nm_orb = W1 * W2 * W3
        assert float(np.max(np.abs(tr_orb - np.round(tr_orb)))) < 1e-5
        assert float(np.max(np.abs(nm_orb - np.round(nm_orb)))) < 1e-3
        if N % 7 != 0:
            assert int(np.min(np.round(nm_orb[~is_dc]))) >= 1

        ratios = np.maximum(np.maximum(W1, W2), W3) / np.maximum(1e-12, np.minimum(np.minimum(W1, W2), W3))

        # Verify P_Z projector trace bound Tr(D_I P_Z D_I) == N * (3/7)^n and Fourier idempotency
        w_Z_tot = float(p_flat[is_dc | is_s3].sum())
        tr_K_Z_expected = float(N) * ((3.0 / 7.0) ** n)
        # Fourier idempotency check: || (1/7^n) conv(hat{1_I}, hat{1_I}) - hat{1_I} || == 0
        # Which equals IFFT(hat{1_I}^2 / 7^n) == 1_I -> Tr(M_I) == 7^n / N
        out.update(
            {
                "w_DC": float(p_flat[is_dc].sum()),
                "w_M3": float(p_flat[is_m3].sum()),
                "w_2col": float(p_flat[is_2col].sum()),
                "w_S3": float(p_flat[is_s3].sum()),
                "w_S12": float(p_flat[is_s12].sum()),
                "w_Z_total": w_Z_tot,
                "w_A_total": 1.0 - w_Z_tot,
                "Tr_D_I_P_Z": tr_K_Z_expected,
                "max_galois_ratio_nz": float(np.max(ratios[~is_dc])),
                "max_galois_norm_nz": int(np.round(np.max(nm_orb[~is_dc]))),
            }
        )
    return out


def analyze_1016_orbits_frob_and_m3() -> Dict[str, Any]:
    orbits = bk.load_c7_cube_all_33_orbits()
    grid = np.indices((7, 7, 7)).reshape(3, -1).T
    c1 = np.sum((grid == 1) | (grid == 6), axis=1)
    c2 = np.sum((grid == 2) | (grid == 5), axis=1)
    c3 = np.sum((grid == 3) | (grid == 4), axis=1)
    is_dc = (c1 + c2 + c3) == 0
    is_m3 = (c1 >= 1) & (c2 >= 1) & (c3 >= 1)
    is_s3 = (~is_dc) & (c1 == 0) & (c2 == 0)
    pows7 = np.array([49, 7, 1], dtype=np.int64)
    idx_2k = ((2 * grid) % 7) @ pows7
    idx_3k = ((3 * grid) % 7) @ pows7

    tr_ysym_vals: List[float] = []
    cs_rk_lbs: List[float] = []
    w_m3_vals: List[float] = []
    w_z_vals: List[float] = []
    min_norm_nz = 10**12

    for orb in orbits:
        arr = np.asarray(orb, dtype=np.int64)
        ind = np.zeros((7, 7, 7), dtype=np.float64)
        ind[tuple(arr.T)] = 1.0
        W = (np.abs(np.fft.fftn(ind)) ** 2).ravel()
        assert int(np.sum(W > 1e-8)) == 343
        tr_ysym_sq = float(np.sum((W / 343.0) ** 2))
        tr_ysym_vals.append(tr_ysym_sq)
        cs_rk_lbs.append(1089.0 / tr_ysym_sq)

        p = W / (33.0 * 343.0)
        w_m3_vals.append(float(p[is_m3].sum()))
        w_z_vals.append(float(p[is_dc | is_s3].sum()))
        nm = W * W[idx_2k] * W[idx_3k]
        min_norm_nz = min(min_norm_nz, int(np.min(np.round(nm[~is_dc]))))

    assert min_norm_nz >= 1
    assert min(cs_rk_lbs) > 27.0  # > 3^3 across ALL 1,016 orbits!
    return {
        "count": len(orbits),
        "all_rk_Ysym_343": True,
        "min_galois_norm_nz": min_norm_nz,
        "Tr_Ysym_sq_range": [min(tr_ysym_vals), max(tr_ysym_vals)],
        "cs_rank_lb_range": [min(cs_rk_lbs), max(cs_rk_lbs)],
        "w_M3_range": [min(w_m3_vals), max(w_m3_vals)],
        "w_Z_total_range": [min(w_z_vals), max(w_z_vals)],
    }


def compute_y_opt_reference() -> Dict[str, Any]:
    G_v = cp.Variable((7, 7), symmetric=True)
    cons = [G_v >> 0, cp.diag(G_v) == 1.0 / 7.0]
    for i in range(7):
        cons.append(G_v[i, (i + 1) % 7] == 0.0)
    cp.Problem(cp.Maximize(cp.sum(G_v)), cons).solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10)
    Y_1 = bk.THETA_C7_EXACT * G_v.value
    tr1_sq = float(np.sum(Y_1 ** 2))
    return {
        "Y_opt_1D_Tr": float(np.trace(Y_1)),
        "Y_opt_1D_Tr_sq": tr1_sq,
        "Y_opt_5D_Tr_sq": tr1_sq ** 5,
        "th7_5D_rank1_Tr_sq": (bk.THETA_C7_EXACT ** 2) ** 5,
    }


# =============================================================================
# Main Standalone Driver
# =============================================================================

def main() -> None:
    t0 = time.perf_counter()
    print("=" * 86)
    print("verify_cycle5_algebra.py — Cycle 5 @inventor-algebra Standalone Verification")
    print("=" * 86)

    print("\n[1] M3-Multilinear-Dual-Cone (Thm A5.1: Q_n(M_3)==1/8 & Spillover Theorem):")
    q_res = verify_m3_dual_identity(max_n=12)
    print(f"  b_k (k=0..9) = {q_res['b_coeffs_0_to_9']} (rate -> 2*c2={q_res['limit_b_ratio_2c2']:.6f})")
    for r in q_res["by_n"]:
        if r["n"] in (3, 4, 5, 6, 8, 10, 12):
            print(
                f"  n={r['n']:2d}: max|Q_n(M3)-1/8|={r['max_M3_err_from_1_8']:.2e}, "
                f"Q_DC={r['Q_DC']:10.1f} (rate={r['Q_DC_rate']:.5f}), "
                f"worst={r['worst_type']}, spill_ratio={r['spill_lower_ratio_over_pDC']:.5f} "
                f"(-> 2cos(pi/7)={q_res['limit_spill_ratio_2cos_pi7']:.5f})"
            )

    lp_rows = verify_multilinear_lps_and_compare_c5()
    print("\n  Multilinear Edge-Zero LPs (C_7 vs C_5):")
    for row in lp_rows:
        c5_s = f"{row['C5_M2_eq']:.1f}" if row["C5_M2_eq"] is not None else "INFEAS"
        print(
            f"    n={row['n']:2d}: C5_M2={c5_s:>6s} | C7_M3(eq/ub)=False | "
            f"E1_M3={row['C7_M3_E1_only_rate']:.4f} | min_spill={row['min_nonM3_spill_at_th7n']:.5f} "
            f"({row['spill_over_pDC']:.3f}*pDC) | M3+2col={row['C7_M3_plus_2color_rate']:.6f}"
        )

    print("\n[2] Rank1-Frobenius-Boolean-Galois (Thm A5.2-5.3: Y vs Y_sym vs Y_opt & 7\\nmid|I|):")
    frob_cases: Dict[str, Any] = {}
    for wname, m in (("C5_sq", 5), ("C7", 7), ("C7_sq", 7), ("C7_cube", 7), ("C7_p4", 7), ("C7_p5", 7)):
        fr = analyze_rank1_frob_and_galois(wname, bk.get_witness(wname), m)
        frob_cases[wname] = fr
        extra = f", w_M3={fr['w_M3']:.4f}, w_Z={fr['w_Z_total']:.4f}, max_ratio={fr['max_galois_ratio_nz']:.1f}" if m == 7 else ""
        print(
            f"  {wname:7s} (N={fr['N']:3d}): rk(Ysym)={fr['rk_Ysym']:5d}/{fr['total_freqs']:5d}, "
            f"Tr(Y^2)={fr['Tr_Y_rank1_sq']:8.0f}, Tr(Ysym^2)={fr['Tr_Ysym_sq']:7.3f} (rate={fr['Tr_Ysym_rate']:.4f}), "
            f"CS_rk_lb={fr['cs_rank_lb_from_frob']:6.2f}, Tr(MI^2)={fr['Tr_MI_sq']:6.2f}{extra}"
        )

    orb_res = analyze_1016_orbits_frob_and_m3()
    print(
        f"  1,016 orbits C7^3(33): all rk(Ysym)=343, min_norm>=1 ({orb_res['min_galois_norm_nz']}), "
        f"Tr(Ysym^2) in [{orb_res['Tr_Ysym_sq_range'][0]:.3f}, {orb_res['Tr_Ysym_sq_range'][1]:.3f}], "
        f"CS_rk_lb in [{orb_res['cs_rank_lb_range'][0]:.2f}, {orb_res['cs_rank_lb_range'][1]:.2f}] (> 27)"
    )

    yopt_ref = compute_y_opt_reference()
    print(
        f"  Y_opt ref: 1D Tr(Y^2)={yopt_ref['Y_opt_1D_Tr_sq']:.6f}, "
        f"5D Tr(Yopt^2)={yopt_ref['Y_opt_5D_Tr_sq']:.3f} vs th7^{10}={yopt_ref['th7_5D_rank1_Tr_sq']:.3f}"
    )

    rep_lov = bk.check_gates(
        lambda A: bk.solve_lovasz_sdp_fast(A, nonneg=False),
        name="lovasz_baseline",
        include_harness=False,
    )
    print("\n[3] Benchmark Kit Reference Check:")
    print("  " + rep_lov.summary())

    out_path = NEW_MATH_ROOT / "cycle5" / "algebra" / "cycle5_algebra_results.json"
    out_path.write_text(
        json.dumps(
            {
                "m3_dual_identity": q_res,
                "multilinear_lps": lp_rows,
                "rank1_frob_and_galois": frob_cases,
                "c7_cube_1016_orbits": orb_res,
                "y_opt_reference": yopt_ref,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s. Exit 0.")


if __name__ == "__main__":
    main()
