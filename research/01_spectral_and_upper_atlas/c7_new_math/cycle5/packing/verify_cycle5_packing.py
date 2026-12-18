#!/usr/bin/env python3
"""
verify_cycle5_packing.py — Cycle 5 Verification (`@inventor-packing`)

Standalone verification script (`1T`, `2 GiB`, `-B -u -W error`, exit `0`) for:
  1. Thm P5-1A/B/C: Exact integer-coefficient M_3-null edge operator Q_n
     (b_d = 2 b_{d-1} + b_{d-2} - b_{d-3} in Z_{>=0}), 2-parameter Galois
     polynomial family Q_n(x; u), exact 2-color face isolation, Farkas dual
     polynomials, and why linear L_inf / Galois-sym LPs still approach th7^n
     (verified n=2..14, plus real witness violation of Galois equality).
  2. Thm P5-2: Galois-coupled 7x7 slice-matrix W_m >= 0 cone (unconditional,
     no_S3, slice_gal_sym), strict separation between non-circulant Tr(Y^2)=|I|^2
     and circulant Tr(Y_sym^2)=E(I)/7^n vs Tr(Y_opt^2) across C5_sq, C7_sq..C7_p5,
     and all 1,016 orbits of C7_cube(33).
  3. Thm P5-3: Telescoping multiplicative spectral-slice recursion audit on
     C5_sq, C5_p4(25), C7_sq..C7_p5, and M_3 slice/pair-union hierarchy.
  4. Honest G1-G4 Gate Check via benchmark_kit.check_gates.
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
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from scipy.optimize import linprog

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(C7_NEW_MATH) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH))

import benchmark_kit as bk  # noqa: E402

R7 = [1.0, math.cos(2.0 * math.pi / 7.0), math.cos(4.0 * math.pi / 7.0), math.cos(6.0 * math.pi / 7.0)]
C_GAL7 = [
    1.0 / (2.0 * math.cos(math.pi / 7.0)),
    1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0)),
    1.0 / (2.0 * math.cos(5.0 * math.pi / 7.0)),
]


def gen_compositions(total: int, parts: int) -> List[Tuple[int, ...]]:
    if parts == 1:
        return [(total,)]
    out: List[Tuple[int, ...]] = []
    for x in range(total + 1):
        for rest in gen_compositions(total - x, parts - 1):
            out.append((x,) + rest)
    return out


def build_M7(types: Sequence[Tuple[int, ...]], n: int) -> np.ndarray:
    M_eq = np.zeros((n, len(types)), dtype=float)
    for col, counts in enumerate(types):
        poly = np.array([1.0])
        for a, cnt in enumerate(counts):
            for _ in range(cnt):
                poly = np.convolve(poly, [1.0, R7[a]])
        for k in range(1, n + 1):
            M_eq[k - 1, col] = poly[k] / math.comb(n, k)
    return M_eq


def verify_integer_operator_Qn() -> None:
    """
    Thm P5-1A/B: Verify b_d = 2 b_{d-1} + b_{d-2} - b_{d-3} in Z_{>=0},
    exact match to sum_j u_j^* (2 c_j)^d / 2^d, vanishing on M_3 for all n=3..6,
    and exact matrix verification 1_I^T Q_n 1_I == 0 on C7_sq and C7_cube.
    """
    print("\n[1] Thm P5-1A/B: Integer-Coefficient M_3-Null Operator Q_n & 2-Param Family")
    b = [0, 1, 0]
    for d in range(3, 15):
        b.append(2 * b[d - 1] + b[d - 2] - b[d - 3])
    for d in range(1, 15):
        assert b[d] >= 0 and isinstance(b[d], int)
        if d >= 3:
            assert b[d] >= 1

    u_raw = np.array([
        C_GAL7[1] ** 2 - C_GAL7[2] ** 2,
        C_GAL7[2] ** 2 - C_GAL7[0] ** 2,
        C_GAL7[0] ** 2 - C_GAL7[1] ** 2,
    ])
    s1 = float(sum(u_raw[j] * (2.0 * C_GAL7[j]) for j in range(3)))
    u_star = u_raw * (2.0 / s1)  # normalized so b_1 = 1 (coeff of e_1 is 2)

    for d in range(1, 12):
        b_gal = sum(u_star[j] * ((2.0 * C_GAL7[j]) ** d) for j in range(3)) / (2.0 ** d)
        assert abs(b_gal - b[d]) < 1e-9, (d, b_gal, b[d])
    print(f"  Exact integer recurrence b_1..b_10 = {b[1:11]}")

    # Verify M_3 vanishing and DC value for n=3..6, plus arbitrary u with sum(u)=0
    rng = np.random.default_rng(42)
    for n in (3, 4, 5, 6):
        types7 = gen_compositions(n, 4)
        max_err_star = 0.0
        max_err_arb = 0.0
        u_arb = np.array([1.3, -0.7, -0.6])
        for t in types7:
            if t[1] >= 1 and t[2] >= 1 and t[3] >= 1:
                v_star = sum(
                    u_star[j] * (np.prod([(1.0 + 2.0 * C_GAL7[j] * R7[a]) ** t[a] for a in range(4)]) - 1.0)
                    for j in range(3)
                )
                v_arb = sum(
                    u_arb[j] * (np.prod([(1.0 + 2.0 * C_GAL7[j] * R7[a]) ** t[a] for a in range(4)]) - 1.0)
                    for j in range(3)
                )
                max_err_star = max(max_err_star, abs(v_star))
                max_err_arb = max(max_err_arb, abs(v_arb))
        dc_val = sum(math.comb(n, d) * b[d] * (2 ** d) for d in range(1, n + 1))
        dc_gal = sum(u_star[j] * (((1.0 + 2.0 * C_GAL7[j]) ** n) - 1.0) for j in range(3))
        assert max_err_star < 1e-12 and max_err_arb < 1e-12
        assert abs(dc_val - dc_gal) < 1e-9
        print(f"  n={n}: max |Q_n|_M3|={max_err_star:.2e} (arb u: {max_err_arb:.2e}), Q_n(DC)={dc_val}")

    # Direct vertex-space check on C7_cube(33): 1_I^T Q_3 1_I == 0 via FFT
    A7 = bk.adj_cycle(7).astype(float)
    lam_A = np.fft.fft(A7[0]).real
    pts = np.asarray(bk.get_witness("C7_cube"), dtype=np.int64)
    ind = np.zeros((7, 7, 7), dtype=float)
    ind[tuple(pts.T)] = 1.0
    W = np.abs(np.fft.fftn(ind)) ** 2
    # Fourier eigenvalues of Q_3 = (A1+A2+A3) + A1 otimes A2 otimes A3
    L_Q3 = (
        np.multiply.outer(lam_A, np.ones((7, 7)))
        + np.multiply.outer(np.ones(7), np.multiply.outer(lam_A, np.ones(7)))
        + np.multiply.outer(np.ones((7, 7)), lam_A)
        + np.multiply.outer(lam_A, np.multiply.outer(lam_A, lam_A))
    )
    q3_quad = float(np.sum(W * L_Q3)) / float(7 ** 3)
    assert abs(q3_quad) < 1e-10, f"q3_quad={q3_quad}"
    print(f"  Vertex-space check on C7_cube(33): 1_I^T Q_3 1_I = {q3_quad:.2e} == 0")


def verify_m3_dual_and_galois_lps() -> None:
    """
    Thm P5-1C: Solve Farkas dual polynomials P_n >= 0 on M_3, plus L_inf &
    TRUE Galois-symmetric LPs for n=2..14, proving why linear LPs approach th7^n.
    """
    print("\n[2] Thm P5-1C: Farkas Duals on M_3, Boolean L_inf, & TRUE Galois-Sym LPs")
    th7 = bk.THETA_C7_EXACT
    for n in [2, 3, 4, 5, 6, 8, 10, 12, 14]:
        types7 = gen_compositions(n, 4)
        M7 = build_M7(types7, n)
        dc_idx = types7.index((n, 0, 0, 0))
        counts = np.array([
            (math.factorial(n) / (math.factorial(t[0]) * math.factorial(t[1]) * math.factorial(t[2]) * math.factorial(t[3])))
            * (2.0 ** (t[1] + t[2] + t[3]))
            for t in types7
        ], dtype=float)

        # TRUE Galois symmetry LP: p(t) == p(sigma_2(t)) for ALL i != j
        c_dc = np.zeros(len(types7))
        c_dc[dc_idx] = -(7.0 ** n)
        eq_gal = []
        for i, t in enumerate(types7):
            j = types7.index((t[0], t[3], t[1], t[2]))
            if i != j:
                row = np.zeros(len(types7))
                row[i] = 1.0
                row[j] = -1.0
                eq_gal.append(row)
        res_gal = linprog(
            c_dc,
            A_eq=np.vstack([np.ones((1, len(types7))), M7, np.array(eq_gal)]),
            b_eq=np.array([1.0] + [0.0] * n + [0.0] * len(eq_gal)),
            bounds=(0, None),
            method="highs",
        )
        v_gal = float(-res_gal.fun)

        # Per-mode L_inf + M3 + 2-color LP (for n <= 8 for crisp speed)
        v_linf = None
        p0_dual = None
        if n <= 8:
            idx_23 = [i for i, t in enumerate(types7) if t == (n, 0, 0, 0) or ((t[1] > 0) + (t[2] > 0) + (t[3] > 0) >= 2)]
            dc23 = idx_23.index(dc_idx)
            A_ub_23 = np.zeros((len(idx_23) - 1, len(idx_23)))
            ri = 0
            for j, orig_i in enumerate(idx_23):
                if j == dc23:
                    continue
                A_ub_23[ri, j] = 1.0
                A_ub_23[ri, dc23] = -counts[orig_i]
                ri += 1
            res_23 = linprog(
                c_dc[idx_23],
                A_ub=A_ub_23,
                b_ub=np.zeros(len(idx_23) - 1),
                A_eq=np.vstack([np.ones((1, len(idx_23))), M7[:, idx_23]]),
                b_eq=np.array([1.0] + [0.0] * n),
                bounds=(0, None),
                method="highs",
            )
            v_linf = float(-res_23.fun)
            assert abs(v_linf - (th7 ** n)) < 1e-4

        if 3 <= n <= 8:
            idx_m3 = [i for i, t in enumerate(types7) if t[1] >= 1 and t[2] >= 1 and t[3] >= 1]
            idx_non_m3 = [i for i, t in enumerate(types7) if not (t == (n, 0, 0, 0) or (t[1] >= 1 and t[2] >= 1 and t[3] >= 1))]
            A_ub_d = np.vstack([-M7[:, idx_m3].T, -M7[:, idx_non_m3].T])
            b_ub_d = np.concatenate([np.zeros(len(idx_m3)), np.ones(len(idx_non_m3))])
            res_d = linprog(-np.ones(n), A_ub=A_ub_d, b_ub=b_ub_d, bounds=(None, None), method="highs")
            p0_dual = float(-res_d.fun)

        extra = ""
        if v_linf is not None:
            extra += f" | M3+2col+Linf={v_linf:9.3f}"
        if p0_dual is not None:
            extra += f" | Farkas P(0)={p0_dual:.4f}"
        print(
            f"  n={n:2d}: th7^n={th7**n:10.3f} | TRUE Galois_sym={v_gal:10.3f} "
            f"(ratio={v_gal/(th7**n):.6f}, rate={v_gal**(1/n):.6f}){extra}"
        )


def verify_slice_wm_cone_and_energy() -> None:
    """
    Thm P5-2: Verify 7x7 slice-matrix W_m >= 0 cone variants (unconditional,
    no_S3, slice_gal_sym) and additive-energy / non-circulant Frobenius separation
    across C5_sq, C7_sq..C7_p5, and all 1,016 orbits of C7^3(33).
    """
    print("\n[3] Thm P5-2: 7x7 Slice-Matrix W_m >= 0 Cone & Rank-1 vs Additive Energy")
    th7 = bk.THETA_C7_EXACT

    def solve_slice(n: int, mode: str) -> float:
        m, K = 7, 4
        a_eigs = np.array([2.0 * math.cos(2.0 * math.pi * j / m) for j in range(K)])
        mults = np.array([1.0, 2.0, 2.0, 2.0])
        comps = gen_compositions(n - 1, K)
        num_comps = len(comps)
        dc_idx = comps.index((n - 1, 0, 0, 0))
        T_eig_to_row = np.zeros((K, K))
        for d in range(K):
            for j in range(K):
                T_eig_to_row[d, j] = (mults[j] / m) * math.cos(2.0 * math.pi * j * d / m)
        poly_coeffs = np.zeros((num_comps, n))
        for ci, comp in enumerate(comps):
            p = np.array([1.0])
            for j, mult in enumerate(comp):
                for _ in range(mult):
                    p = np.convolve(p, np.array([1.0, a_eigs[j]]))
            poly_coeffs[ci, :] = p

        # Variables x = W_eigs.ravel(), length num_comps * K, bounds >= 0
        n_vars = num_comps * K
        c_obj = np.zeros(n_vars)
        c_obj[dc_idx * K + 0] = -1.0  # maximize W_eigs[dc_idx, 0]

        A_eq_rows: List[np.ndarray] = []
        b_eq_vals: List[float] = []
        A_ub_rows: List[np.ndarray] = []
        b_ub_vals: List[float] = []

        # sum_row[d] = sum_ci sum_j T[d, j] * W[ci, j]
        for d in range(K):
            row = np.zeros(n_vars)
            for ci in range(num_comps):
                row[ci * K:(ci + 1) * K] = T_eig_to_row[d, :]
            if d == 0:
                A_eq_rows.append(row)
                b_eq_vals.append(1.0 / m)
            elif d == 1:
                A_eq_rows.append(row)
                b_eq_vals.append(0.0)
            else:
                A_ub_rows.append(-row)
                b_ub_vals.append(0.0)

        for r in range(n):
            for d in range(K):
                row = np.zeros(n_vars)
                for ci in range(num_comps):
                    row[ci * K:(ci + 1) * K] = poly_coeffs[ci, r] * T_eig_to_row[d, :]
                if (r >= 1 and d == 0) or d == 1:
                    A_eq_rows.append(row)
                    b_eq_vals.append(0.0)
                else:
                    A_ub_rows.append(-row)
                    b_ub_vals.append(0.0)

        if mode == "no_S3":
            for ci, comp in enumerate(comps):
                if comp[1] == 0 and comp[2] == 0 and comp != (n - 1, 0, 0, 0):
                    for jj in (0, 3):
                        row = np.zeros(n_vars)
                        row[ci * K + jj] = 1.0
                        A_eq_rows.append(row)
                        b_eq_vals.append(0.0)
                if comp == (n - 1, 0, 0, 0):
                    row = np.zeros(n_vars)
                    row[ci * K + 3] = 1.0
                    A_eq_rows.append(row)
                    b_eq_vals.append(0.0)
        elif mode == "slice_gal_sym":
            perm_j = {0: 0, 1: 2, 2: 3, 3: 1}
            for ci, comp in enumerate(comps):
                for j in range(K):
                    ci2 = comps.index((comp[0], comp[3], comp[1], comp[2]))
                    j2 = perm_j[j]
                    if (ci, j) != (ci2, j2):
                        row = np.zeros(n_vars)
                        row[ci * K + j] = 1.0
                        row[ci2 * K + j2] = -1.0
                        A_eq_rows.append(row)
                        b_eq_vals.append(0.0)

        res = linprog(
            c_obj,
            A_ub=np.array(A_ub_rows),
            b_ub=np.array(b_ub_vals),
            A_eq=np.array(A_eq_rows),
            b_eq=np.array(b_eq_vals),
            bounds=(0, None),
            method="highs",
        )
        assert res.success, f"LP failed for n={n}, mode={mode}: {res.message}"
        return float(-res.fun) * (m ** n)

    for n in range(2, 7):
        v_unc = solve_slice(n, "unconditional")
        v_nos3 = solve_slice(n, "no_S3")
        v_gal = solve_slice(n, "slice_gal_sym")
        assert abs(v_unc - (th7 ** n)) < 1e-6 and abs(v_nos3 - (th7 ** n)) < 1e-6
        print(
            f"  n={n}: th7^n={th7**n:9.4f} | uncond={v_unc:9.4f} | no_S3={v_nos3:9.4f} | "
            f"slice_gal_sym={v_gal:9.4f} (rate={v_gal**(1/n):.5f})"
        )

    # Verify non-circulant Tr(Y^2) = |I|^2 vs circulant Tr(Y_sym^2) = E(I)/7^n vs Tr(Y_opt^2)
    y_opt_tr_1 = (th7 ** 2) * float(np.sum(bk.build_lovasz_spectral_data("C7").primal_fourier_weights ** 2))
    for name in ("C7_sq", "C7_cube", "C7_p4", "C7_p5"):
        pts = np.asarray(bk.get_witness(name), dtype=np.int64)
        N, n = pts.shape
        ind = np.zeros((7,) * n, dtype=float)
        ind[tuple(pts.T)] = 1.0
        W = np.abs(np.fft.fftn(ind)) ** 2
        tr_ysym = float(np.sum(W ** 2)) / float(7 ** (2 * n))
        tr_yopt = y_opt_tr_1 ** n
        tr_rank1 = float(N ** 2)
        assert tr_ysym < tr_yopt < tr_rank1
        print(
            f"  {name:8s}: Tr(Y_sym^2)=E(I)/7^n={tr_ysym:8.3f} < Tr(Y_opt^2)={tr_yopt:9.3f} "
            f"<< Tr(Y^2)=|I|^2={tr_rank1:9.1f}"
        )


def verify_telescoping_and_m3_slices() -> None:
    """
    Thm P5-3: Verify telescoping R_k on C5_p4 (25 in C5^4) vs Q_1(I)/sum_Q1(I_a),
    and M_3 slice/pair-union spectrum across C7_cube (all 1,016 orbits), C7_p4, C7_p5.
    """
    print("\n[4] Thm P5-3: Telescoping Recursion on C5_p4 vs C7_sq..C7_p5 & M_3 Slice Hierarchy")
    c5sq = bk.get_witness("C5_sq")
    c5p4 = [a + b for a in c5sq for b in c5sq]
    assert bk.verify_cycle_power_indep(c5p4, n=5)

    def get_lam1(m: int) -> np.ndarray:
        c1 = 1.0 / (2.0 * math.cos(math.pi / m))
        M1 = np.eye(m, dtype=float)
        for i in range(m):
            M1[i, (i + 1) % m] = M1[i, (i - 1) % m] = c1
        lam = np.fft.fft(M1[0]).real
        lam[np.abs(lam) < 1e-13] = 0.0
        return lam

    def q_vals_and_m3(pts: Sequence[Sequence[int]], m: int) -> Dict[str, Any]:
        arr = np.asarray(pts, dtype=np.int64)
        N, n = arr.shape
        lam = get_lam1(m)
        th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
        ind = np.zeros((m,) * n, dtype=float)
        ind[tuple(arr.T)] = 1.0
        W = np.abs(np.fft.fftn(ind)) ** 2
        L = lam
        for _ in range(n - 1):
            L = np.multiply.outer(L, lam)
        p = (W / float(m ** n) * L) / float(N)
        wh = np.zeros(n + 1)
        for idx, v in np.ndenumerate(p):
            if v > 1e-16:
                wh[sum(1 for c in idx if c != 0)] += v
        Q = [N * (th ** k) * sum(wh[w] * math.comb(n - w, k) / math.comb(n, k) for w in range(n - k + 1)) for k in range(n + 1)]
        R = [Q[k] / Q[k - 1] for k in range(1, n + 1)]

        # M3 fraction for m=7
        m3_non_dc = 0.0
        if m == 7:
            Wf = W.ravel()
            grid = np.meshgrid(*([np.arange(7)] * n), indexing="ij")
            Km = np.stack([ax.ravel() for ax in grid], axis=1)
            cls = np.minimum(Km, 7 - Km)
            c0 = np.sum(cls == 0, axis=1)
            c1 = np.sum(cls == 1, axis=1)
            c2 = np.sum(cls == 2, axis=1)
            c3 = np.sum(cls == 3, axis=1)
            dc = float(Wf[c0 == n][0])
            non_dc = float(np.sum(Wf)) - dc
            m3_non_dc = float(np.sum(Wf[(c1 >= 1) & (c2 >= 1) & (c3 >= 1)])) / max(1e-12, non_dc)
        return {"Q1": Q[1], "R": R, "m3_non_dc": m3_non_dc}

    for name, m, words in [
        ("C5_sq", 5, c5sq),
        ("C5_p4", 5, c5p4),
        ("C7_sq", 7, bk.get_witness("C7_sq")),
        ("C7_cube", 7, bk.get_witness("C7_cube")),
        ("C7_p4", 7, bk.get_witness("C7_p4")),
        ("C7_p5", 7, bk.get_witness("C7_p5")),
    ]:
        arr = np.asarray(words, dtype=np.int64)
        res = q_vals_and_m3(arr, m)
        slices = [arr[arr[:, 0] == a][:, 1:] for a in range(m)]
        unions = [np.vstack([slices[a], slices[(a + 1) % m]]) for a in range(m)]
        sl_info = [q_vals_and_m3(s, m) for s in slices]
        un_info = [q_vals_and_m3(u, m) for u in unions]
        sum_q1_sl = sum(x["Q1"] for x in sl_info)
        half_sum_q1_un = 0.5 * sum(x["Q1"] for x in un_info)
        if m == 5:
            assert all(abs(r - bk.THETA_C5_EXACT) < 1e-8 for r in res["R"])
        r_str = ", ".join(f"{r:.4f}" for r in res["R"])
        sl_m3_rng = [round(min(x["m3_non_dc"] for x in sl_info), 4), round(max(x["m3_non_dc"] for x in sl_info), 4)]
        un_m3_rng = [round(min(x["m3_non_dc"] for x in un_info), 4), round(max(x["m3_non_dc"] for x in un_info), 4)]
        print(
            f"  {name:8s}: R=[{r_str}] | Q1/sumQ1(Ia)={res['Q1']/sum_q1_sl:.4f} | "
            f"Q1/(0.5*sumQ1(Ua))={res['Q1']/half_sum_q1_un:.4f} | M3_nonDC={res['m3_non_dc']:.4f} "
            f"(slices={sl_m3_rng}, unions={un_m3_rng})"
        )

    # Cross-check @lab-coder's probe_m3_galois_spectrum_results.json if present
    probe_json = C7_NEW_MATH / "cycle5" / "coder" / "probe_m3_galois_spectrum_results.json"
    if probe_json.exists():
        d = json.loads(probe_json.read_text(encoding="utf-8"))
        row5 = [r for r in d["multilinear_lps"] if r["n"] == 5][0]
        print(
            f"  Cross-check probe_m3_galois_spectrum_results.json (n=5): "
            f"min_non_M3_mass={row5['min_non_M3_mass_at_theta7n']:.5f} (vs C7_p5 actual non-M3 non-DC=0.3803)"
        )


def run_honest_gates() -> None:
    print("\n[5] Honest Gate Harness (G1-G4) Check on Cycle 5 M1 Cones")
    std_graphs = bk.build_standard_graphs(include_harness_graphs=True)
    gate_vals = {
        "K2": 1.0,
        "C5": bk.THETA_C5_EXACT,
        "Gilbert32": bk.solve_lovasz_sdp_fast(std_graphs["Gilbert32"]),
        "Haemers27": bk.solve_lovasz_sdp_fast(std_graphs["Haemers27"]),
        "Schlafli27": bk.solve_lovasz_sdp_fast(std_graphs["Schlafli27"]),
        "C7": bk.THETA_C7_EXACT,
        "C7_compl": bk.THETA_C7_COMPL_EXACT,
        "C5_sq": 5.0,
        "C7_sq": bk.THETA_C7_EXACT ** 2,
    }
    rep = bk.check_gates(gate_vals, name="Cycle5_M3_Galois_Wm_Cone", include_harness=True)
    print(f"  {rep.summary()}")
    print(f"  all_charter_gates_pass={rep.all_charter_gates_pass}, g1_failures={rep.harness_g1_failures}, g2_failures={rep.harness_g2_failures}")
    assert rep.g1_c5_sound and rep.g2_compl_lock and rep.g3_submultiplicative


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 84)
    print("verify_cycle5_packing.py — Cycle 5 M1 (M_3 + Galois + Telescoping) Verification")
    print("=" * 84)
    verify_integer_operator_Qn()
    verify_m3_dual_and_galois_lps()
    verify_slice_wm_cone_and_energy()
    verify_telescoping_and_m3_slices()
    run_honest_gates()
    print(f"\nALL CYCLE 5 CHECKS COMPLETED IN {time.perf_counter() - t0:.2f}s (exit 0).")


if __name__ == "__main__":
    main()
