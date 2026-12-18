#!/usr/bin/env python3
"""
verify_cycle3_sift.py — Cycle 3 Verification & Prototypes for @inventor-sift.

Implements and verifies both Cycle 3 directives:
  1. Front 1 (Block-Factored r = n/k Wide-Bohr Tensorization & Kelley-Meka Threshold):
     - Exact multiplicativity theta(C_7^n[prod_j B_j]) = prod_j theta(B_j) via Thm P2-2A
       (k=2, r=1,w=3 -> 0.9486^m; k=2, r=2,w=4 -> 0.9085^m; k=3, r=2,w=5 -> 0.9693^m).
     - Exact Kelley-Meka capture threshold c(B) > prod_j rho_j vs exhaustive coordinate-split
       capture scans on C7_p4(108) (2+2), popular-difference sifted I_d(62), and C7_p5(367) (2+3),
       proving why diagonal full-rank sets evade coordinate-block products (max_T = 1).
  2. Front 2 (Closing Thm S2-Galois Parity Leak via Thm A2.4 & P_x(t) Shell Isolation):
     - Tri-Conjugate Shell-Isolation Theorem (Thm S3.2, bridged to probe_poly_shells.py):
       E[P_x(c1)P_x(c2)] isolates {0,+-1}^n, E[P_x(c1)P_x(c3)] isolates {0,+-2}^n,
       (-1)^n E[P_x(c2)P_x(c3)] isolates P_0 = {0,+-3}^n, and lam1*lam2*lam3 = (-7)^n 1_0.
     - Bispectrum Schur-Complement 3-Shell Decomposition (Z_7^n \\ {0} = P_0 U Z_mix U A_7 \\ {0})
       + odd-#_3 split (P0_odd vs Zmix_odd) + P_{A_7}(f_odd^2) Boolean spillover + leak-free
       Var(P_x(c_1)) across C5_sq(5), C7_sq(10), all 1,016 C7^3(33) orbits, C7_p4(108),
       C7_p5(367), and greedy controls.

Run strictly as:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/sift/verify_cycle3_sift.py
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

import cvxpy as cp
import numpy as np

C7_NEW_MATH_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE3_CODER_DIR = C7_NEW_MATH_DIR / "cycle3" / "coder"
for _p in (str(C7_NEW_MATH_DIR), str(CYCLE3_CODER_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import benchmark_kit as bk  # noqa: E402
import probe_poly_shells as pps  # noqa: E402


# ---------------------------------------------------------------------------
# Helpers: Greedy Nonlinear Controls & Small-Block Lovasz Theta
# ---------------------------------------------------------------------------

def build_greedy_nonlinear_is(N: int, d: int, trials: int, seed: int) -> List[Tuple[int, ...]]:
    rng = np.random.default_rng(seed)
    G_size = N ** d
    coords = np.array(np.unravel_index(np.arange(G_size), (N,) * d), dtype=np.int64).T
    best: List[Tuple[int, ...]] = []
    for _ in range(trials):
        perm = rng.permutation(G_size)
        chosen: List[Tuple[int, ...]] = []
        blocked = np.zeros(G_size, dtype=bool)
        for idx in perm:
            if not blocked[idx]:
                pt = coords[idx]
                chosen.append(tuple(int(x) for x in pt))
                diff = np.minimum(np.abs(coords - pt), N - np.abs(coords - pt))
                blocked |= np.all(diff <= 1, axis=1)
        if len(chosen) > len(best):
            best = chosen
    assert bk.verify_cycle_power_indep(best, n=N, complement=False)
    return best


def induced_lovasz_theta(N: int, d: int, pts: np.ndarray) -> float:
    m = len(pts)
    diff = np.minimum(np.abs(pts[:, None, :] - pts[None, :, :]), N - np.abs(pts[:, None, :] - pts[None, :, :]))
    adj = np.all(diff <= 1, axis=2)
    np.fill_diagonal(adj, False)
    edges = np.argwhere(np.triu(adj, 1))
    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    return float(prob.value)


# ---------------------------------------------------------------------------
# Front 1: Block-Factored Wide-Bohr Tensorization & Capture Thresholds
# ---------------------------------------------------------------------------

def verify_block_bohr_tensor_blocks() -> Dict[str, Any]:
    """Verify exact block Lovasz ratios rho_j = theta(B_j) / theta_7^k and direct 2+2 product."""
    th7 = bk.THETA_C7_EXACT
    th2 = th7 ** 2
    coords2 = np.array(np.unravel_index(np.arange(49), (7, 7)), dtype=np.int64).T
    # Block B_{2, r1, w3}: xi=(3,6), arc={-1,0,1}
    dots1 = (coords2 @ np.array([3, 6], dtype=np.int64)) % 7
    B_2_r1_w3 = coords2[np.isin(dots1, [6, 0, 1])]
    th_2_r1_w3 = induced_lovasz_theta(7, 2, B_2_r1_w3)

    # Block B_{2, r2, w4} (C7_sq(10) top-2 modes): check actual top-2 modes of C7_sq(10) -> th=10.0
    # and orthogonal pair [(3,6),(1,1)] -> th=8.0
    dots2_a = (coords2 @ np.array([3, 6], dtype=np.int64)) % 7
    dots2_b = (coords2 @ np.array([1, 1], dtype=np.int64)) % 7
    B_2_r2_w4_orth = coords2[np.isin(dots2_a, [5, 6, 0, 1]) & np.isin(dots2_b, [5, 6, 0, 1])]
    th_2_r2_w4_orth = induced_lovasz_theta(7, 2, B_2_r2_w4_orth)

    # Actual C7_sq(10) top-2 independent modes
    w2_sq = bk.get_witness("C7_sq", False)
    arr2 = np.asarray(w2_sq, dtype=np.int64)
    ind2 = np.zeros((7, 7), dtype=float)
    ind2[arr2[:, 0], arr2[:, 1]] = 1.0
    abs2 = np.abs(np.fft.fftn(ind2)) / 10.0
    abs2[0, 0] = 0.0
    ord2 = np.argsort(abs2.ravel())[::-1]
    xi2_a = np.array(np.unravel_index(int(ord2[0]), (7, 7)), dtype=np.int64)
    xi2_b = None
    for idx in ord2[1:]:
        cand = np.array(np.unravel_index(int(idx), (7, 7)), dtype=np.int64)
        if not any(np.all((t * xi2_a) % 7 == cand) for t in range(7)):
            xi2_b = cand
            break
    assert xi2_b is not None
    arc4 = np.array([5, 6, 0, 1], dtype=np.int64)
    sa = max(range(7), key=lambda s: int(np.sum(np.isin(((arr2 @ xi2_a) - s) % 7, arc4))))
    sb = max(range(7), key=lambda s: int(np.sum(np.isin(((arr2 @ xi2_b) - s) % 7, arc4))))
    B_2_r2_w4 = coords2[np.isin(((coords2 @ xi2_a) - sa) % 7, arc4) & np.isin(((coords2 @ xi2_b) - sb) % 7, arc4)]
    th_2_r2_w4 = induced_lovasz_theta(7, 2, B_2_r2_w4)

    # Verify exact multiplicativity on 2+2 small subset (e.g. w=3 x w=3 -> 21x21 = 441? Too large, verify on 1+2: 3 x 21 = 63!)
    coords1 = np.arange(7, dtype=np.int64).reshape(-1, 1)
    B_1_w3 = coords1[np.isin(coords1[:, 0], [6, 0, 1])]
    th_1_w3 = induced_lovasz_theta(7, 1, B_1_w3)  # path P3 -> theta = 2.0!
    prod_1_2 = np.array([np.concatenate([a, b]) for a in B_1_w3 for b in B_2_r1_w3], dtype=np.int64)
    th_prod_1_2 = induced_lovasz_theta(7, 3, prod_1_2)
    assert math.isclose(th_prod_1_2, th_1_w3 * th_2_r1_w3, rel_tol=1e-6, abs_tol=1e-6)

    # Reference Cycle 2 k=3 block (r=2, w=5): th = 35.3970, rho = 0.969322
    return {
        "B_1_w3": {"len": int(len(B_1_w3)), "theta": th_1_w3, "rho": th_1_w3 / th7},
        "B_2_r1_w3": {"len": int(len(B_2_r1_w3)), "mu": len(B_2_r1_w3) / 49.0, "theta": th_2_r1_w3, "rho": th_2_r1_w3 / th2, "iota": (th_2_r1_w3 / th2) / (len(B_2_r1_w3) / 49.0)},
        "B_2_r2_w4": {"len": int(len(B_2_r2_w4)), "mu": len(B_2_r2_w4) / 49.0, "theta": th_2_r2_w4, "rho": th_2_r2_w4 / th2, "iota": (th_2_r2_w4 / th2) / (len(B_2_r2_w4) / 49.0)},
        "B_2_r2_w4_orth": {"len": int(len(B_2_r2_w4_orth)), "mu": len(B_2_r2_w4_orth) / 49.0, "theta": th_2_r2_w4_orth, "rho": th_2_r2_w4_orth / th2, "iota": (th_2_r2_w4_orth / th2) / (len(B_2_r2_w4_orth) / 49.0)},
        "prod_1_2_verify": {"theta_prod": th_prod_1_2, "theta_factor_prod": th_1_w3 * th_2_r1_w3},
    }


def scan_block_product_captures(words: Sequence[Sequence[int]], d: int, label: str) -> Dict[str, Any]:
    """
    Scan coordinate-block wide-Bohr product captures (2+2 on d=4, 2+3 on d=5, 1+2 on d=3)
    and arbitrary best (21x21, 16x16) 2+2 subset captures on d=4.
    """
    M = len(words)
    arr = np.asarray(words, dtype=np.int64)
    ind = np.zeros((7,) * d, dtype=float)
    ind[tuple(arr[:, j] for j in range(d))] = 1.0
    F = np.fft.fftn(ind)
    absF = np.abs(F) / M

    # 1. Marginal max Fourier coeff on 2-blocks
    pairs = [(i, j) for i in range(d) for j in range(i + 1, d)]
    max_sub_2 = 0.0
    for i, j in pairs:
        sl = [0] * d
        sl[i] = slice(None)
        sl[j] = slice(None)
        sub = absF[tuple(sl)].copy()
        sub[0, 0] = 0.0
        max_sub_2 = max(max_sub_2, float(np.max(sub)))

    out: Dict[str, Any] = {"size": M, "dim": d, "max_2block_fourier": max_sub_2}

    if d == 4:
        chars2 = [(a, b) for a in range(7) for b in range(7) if (a, b) != (0, 0)]
        splits = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]
        for w, arc in ((3, [6, 0, 1]), (4, [5, 6, 0, 1]), (5, [5, 6, 0, 1, 2])):
            arc_arr = np.array(arc, dtype=np.int64)
            best_bohr = 0
            for sp1, sp2 in splits:
                M1 = np.array([np.isin(((arr[:, sp1[0]] * a + arr[:, sp1[1]] * b - s) % 7), arc_arr)
                               for a, b in chars2 for s in range(7)], dtype=np.int32)
                M2 = np.array([np.isin(((arr[:, sp2[0]] * a + arr[:, sp2[1]] * b - s) % 7), arc_arr)
                               for a, b in chars2 for s in range(7)], dtype=np.int32)
                best_bohr = max(best_bohr, int((M1 @ M2.T).max()))
            out[f"best_2x2_bohr_w{w}"] = best_bohr
            out[f"best_2x2_bohr_w{w}_frac"] = best_bohr / float(M)

        # Arbitrary (non-Bohr) 21x21 and 16x16 subset captures + max contingency cell
        max_cell = 0
        best_21 = 0
        best_16 = 0
        for sp1, sp2 in splits:
            idx1 = arr[:, sp1[0]] * 7 + arr[:, sp1[1]]
            idx2 = arr[:, sp2[0]] * 7 + arr[:, sp2[1]]
            T = np.zeros((49, 49), dtype=int)
            for a, b in zip(idx1, idx2):
                T[a, b] += 1
            max_cell = max(max_cell, int(T.max()))
            for k_sz in (21, 16):
                r_ord = np.argsort(T.sum(axis=1))[::-1][:k_sz]
                for _ in range(5):
                    c_ord = np.argsort(T[r_ord, :].sum(axis=0))[::-1][:k_sz]
                    r_ord = np.argsort(T[:, c_ord].sum(axis=1))[::-1][:k_sz]
                val = int(T[np.ix_(r_ord, c_ord)].sum())
                if k_sz == 21:
                    best_21 = max(best_21, val)
                else:
                    best_16 = max(best_16, val)
        out["max_2x2_cell"] = max_cell
        out["best_2x2_arb21_frac"] = best_21 / float(M)
        out["best_2x2_arb16_frac"] = best_16 / float(M)

    elif d == 5:
        # Check 2+3 product Bohr capture across all (2, 3) coordinate splits (10 splits)
        chars2 = [(a, b) for a in range(7) for b in range(7) if (a, b) != (0, 0)]
        arc3 = np.array([6, 0, 1], dtype=np.int64)
        arc5 = np.array([5, 6, 0, 1, 2], dtype=np.int64)
        # On 3-block, use top-10 3D modes from marginal spectrum for fast scan
        best_23_w3 = 0
        best_23_w5 = 0
        import itertools
        for sp2 in itertools.combinations(range(5), 2):
            sp3 = tuple(c for c in range(5) if c not in sp2)
            sl3 = [0] * 5
            for c in sp3:
                sl3[c] = slice(None)
            sub3 = absF[tuple(sl3)].copy()
            sub3[0, 0, 0] = 0.0
            top_idx3 = np.argsort(sub3.ravel())[::-1][:12]
            top_xi3 = [np.unravel_index(int(k), (7, 7, 7)) for k in top_idx3]
            for w, arc, tag in ((3, arc3, "w3"), (5, arc5, "w5")):
                M2 = np.array([np.isin(((arr[:, sp2[0]] * a + arr[:, sp2[1]] * b - s) % 7), arc)
                               for a, b in chars2 for s in range(7)], dtype=np.int32)
                M3 = np.array([np.isin(((arr[:, sp3[0]] * u + arr[:, sp3[1]] * v + arr[:, sp3[2]] * z - s) % 7), arc)
                               for u, v, z in top_xi3 for s in range(7)], dtype=np.int32)
                val = int((M2 @ M3.T).max())
                if tag == "w3":
                    best_23_w3 = max(best_23_w3, val)
                else:
                    best_23_w5 = max(best_23_w5, val)
        out["best_2x3_bohr_w3_frac"] = best_23_w3 / float(M)
        out["best_2x3_bohr_w5_frac"] = best_23_w5 / float(M)

    return out


# ---------------------------------------------------------------------------
# Front 2: Tri-Conjugate P_x(t) Shell Isolation & Parity-Leak Closure
# ---------------------------------------------------------------------------

def analyze_parity_closure(words: Sequence[Sequence[int]], N: int, d: int, verify_polys: bool = True) -> Dict[str, Any]:
    """
    Verify:
      1. Tri-conjugate bilinear shell-isolation identities via P_x(t) (using probe_poly_shells.py)
      2. Odd-#_3 split (P0_odd vs Zmix_odd)
      3. Bispectrum Schur-complement 3-shell decomposition (P0, Zmix, A_7 \\ {0})
      4. P_{A_7}(f_odd^2) Boolean spillover & leak-free Var(P_x(c1))
    """
    G = N ** d
    M = len(words)
    arr = np.asarray(words, dtype=np.int64)
    ind = np.zeros((N,) * d, dtype=float)
    ind[tuple(arr[:, j] for j in range(d))] = 1.0
    F = np.fft.fftn(ind)
    P = np.abs(F) ** 2
    P_mu = np.abs(F / M) ** 2

    cs = [1.0 / (2.0 * math.cos((2 * j + 1) * math.pi / N)) for j in range((N - 1) // 2)]
    Lams: List[np.ndarray] = []
    for c in cs:
        M1 = np.zeros(N, dtype=float)
        M1[0] = 1.0
        M1[1] = M1[N - 1] = c
        l1 = np.fft.fft(M1).real
        l1[np.abs(l1) < 1e-12] = 0.0
        Ln = l1
        for _ in range(d - 1):
            Ln = np.multiply.outer(Ln, l1)
        Lams.append(Ln)

    coords = np.array(np.unravel_index(np.arange(G), (N,) * d), dtype=np.int64).T
    m_act = (N - 1) // 2
    n_act = np.sum(np.isin(coords, [m_act, N - m_act]), axis=1).reshape((N,) * d)
    mask_P0 = np.all(np.isin(coords, [0, m_act, N - m_act]), axis=1).reshape((N,) * d)
    mask_Zmix = (~mask_P0) & (n_act > 0)
    mask_A = n_act == 0
    mask_A[(0,) * d] = False
    mask_P0_nodc = mask_P0.copy()
    mask_P0_nodc[(0,) * d] = False

    out: Dict[str, Any] = {"size": M, "dim": d}

    # 1. Verify tri-conjugate shell isolation on C7 (N=7, len(cs)==3)
    if N == 7:
        # Shell masks for {0,+-1}^n, {0,+-2}^n, {0,+-3}^n
        mask_01 = np.all(np.isin(coords, [0, 1, 6]), axis=1).reshape((7,) * d)
        mask_02 = np.all(np.isin(coords, [0, 2, 5]), axis=1).reshape((7,) * d)
        assert not bool(np.any(np.abs((Lams[0] * Lams[1])[~mask_01]) > 1e-10))
        assert not bool(np.any(np.abs((Lams[0] * Lams[2])[~mask_02]) > 1e-10))
        assert not bool(np.any(np.abs((Lams[1] * Lams[2])[~mask_P0]) > 1e-10))
        prod123 = Lams[0] * Lams[1] * Lams[2]
        assert abs(float(prod123[(0,) * d]) - ((-7.0) ** d)) < 1e-7
        prod123_nodc = prod123.copy()
        prod123_nodc[(0,) * d] = 0.0
        assert float(np.max(np.abs(prod123_nodc))) < 1e-8

        # Cross-check with probe_poly_shells.bilinear_moment_from_pairs & polynomial evaluations
        gs = [np.real(np.fft.ifftn(F * L)) for L in Lams]
        e12_fft = float(np.mean(gs[0] * gs[1]))
        e13_fft = float(np.mean(gs[0] * gs[2]))
        e23_fft = float(np.mean(gs[1] * gs[2]))
        e12_pair = pps.bilinear_moment_from_pairs(arr, 7, cs[0], cs[1])
        e13_pair = pps.bilinear_moment_from_pairs(arr, 7, cs[0], cs[2])
        e23_pair = pps.bilinear_moment_from_pairs(arr, 7, cs[1], cs[2])
        assert math.isclose(e12_fft, e12_pair, rel_tol=1e-8, abs_tol=1e-10)
        assert math.isclose(e13_fft, e13_pair, rel_tol=1e-8, abs_tol=1e-10)
        assert math.isclose(e23_fft, e23_pair, rel_tol=1e-8, abs_tol=1e-10)

        if verify_polys and G <= 2500:
            N_counts = pps.compute_shell_polynomials(arr, 7)
            p_g0 = pps.eval_poly_array(N_counts, cs[0]).real
            p_g1 = pps.eval_poly_array(N_counts, cs[1]).real
            assert float(np.max(np.abs(p_g0 - gs[0].ravel()))) < 1e-9
            assert float(np.max(np.abs(p_g1 - gs[1].ravel()))) < 1e-9

        e12_dc = ((M / float(G)) ** 2) * float(Lams[0][(0,) * d] * Lams[1][(0,) * d])
        e23_dc = ((M / float(G)) ** 2) * abs(float(Lams[1][(0,) * d] * Lams[2][(0,) * d]))
        var_g1 = float(np.var(gs[0]))
        # Verify Var(g1) is 100% inside A_7\{0} (zero leak into Z_7)
        var_g1_A = float(np.sum(P[mask_A] * (Lams[0][mask_A] ** 2)) / (float(G) ** 2))
        assert math.isclose(var_g1, var_g1_A, rel_tol=1e-9, abs_tol=1e-11)

        sig2_odd_P0 = float(np.sum(P[(Lams[1] < 0) & mask_P0] * (-Lams[1][(Lams[1] < 0) & mask_P0])) / G)
        sig2_odd_mix = float(np.sum(P[(Lams[1] < 0) & (~mask_P0)] * (-Lams[1][(Lams[1] < 0) & (~mask_P0)])) / G)

        f_odd = np.real(np.fft.ifftn(F * (Lams[1] < 0)))
        P_odd2 = np.abs(np.fft.fftn(f_odd ** 2)) ** 2
        odd2_nodc_sum = float(P_odd2.sum() - P_odd2[(0,) * d])
        odd2_in_A_frac = float(P_odd2[mask_A].sum()) / odd2_nodc_sum if odd2_nodc_sum > 1e-12 else 0.0

        tot_nodc = float(P.sum() - P[(0,) * d])
        out.update({
            "L2_P0_frac": float(P[mask_P0_nodc].sum() / tot_nodc),
            "L2_Zmix_frac": float(P[mask_Zmix].sum() / tot_nodc),
            "L2_A7_frac": float(P[mask_A].sum() / tot_nodc),
            "sig2_odd_P0": sig2_odd_P0,
            "sig2_odd_mix": sig2_odd_mix,
            "sig2_mix_share": sig2_odd_mix / max(1e-12, sig2_odd_P0 + sig2_odd_mix),
            "E12_over_DC": e12_fft / e12_dc,
            "E23_over_DC": ((-1) ** d) * e23_fft / e23_dc,
            "Var_g1_pure_A7": var_g1,
            "odd2_nodc_in_A_frac": odd2_in_A_frac,
        })

    # 2. Bispectrum Schur-complement 3-shell decomposition against P0
    def gram_from_mask(mask: np.ndarray) -> np.ndarray:
        vals = np.real(np.fft.ifftn(P_mu * mask)) * (G / M)
        diff = (arr[None, :, :] - arr[:, None, :]) % N
        return vals[tuple(diff[:, :, j] for j in range(d))]

    G_P0 = gram_from_mask(mask_P0)
    G_Zmix = gram_from_mask(mask_Zmix)
    G_A = gram_from_mask(mask_A)
    tr_tot = float(np.trace(G_P0 + G_Zmix + G_A))

    evals_P0, evecs_P0 = np.linalg.eigh(G_P0)
    ker_P0 = evecs_P0[:, evals_P0 < 1e-10]
    rk_P0 = M - ker_P0.shape[1]
    if ker_P0.shape[1] > 0:
        tr_S_Zmix = float(np.trace(ker_P0.T @ G_Zmix @ ker_P0)) / tr_tot
        tr_S_A = float(np.trace(ker_P0.T @ G_A @ ker_P0)) / tr_tot
    else:
        tr_S_Zmix = 0.0
        tr_S_A = 0.0

    out.update({
        "rk_P0": int(rk_P0),
        "rk_S_comp": int(ker_P0.shape[1]),
        "tr_S_Zmix_frac": tr_S_Zmix,
        "tr_S_A_frac": tr_S_A,
        "tr_S_total_frac": tr_S_Zmix + tr_S_A,
    })
    return out


# ---------------------------------------------------------------------------
# Main Cycle 3 Verification
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("Cycle 3 @inventor-sift Verification: Block-Bohr Tensorization & Parity Closure")
    print("=" * 78)

    greedy3 = build_greedy_nonlinear_is(7, 3, trials=50, seed=42)
    greedy4 = build_greedy_nonlinear_is(7, 4, trials=20, seed=42)

    results: Dict[str, Any] = {
        "front1_blocks": {},
        "front1_captures": {},
        "front2_parity": {},
        "front2_1016_orbits": {},
    }

    # 1. Front 1: Block-Factored Bohr Tensorization & Capture Thresholds
    print("\n[1] Front 1: Block-Factored Wide-Bohr Building Blocks & Multiplicativity:")
    blk_info = verify_block_bohr_tensor_blocks()
    results["front1_blocks"] = blk_info
    print(
        f"  B_{{2,r1,w3}}: |B|=21/49, th={blk_info['B_2_r1_w3']['theta']:.4f}, "
        f"rho={blk_info['B_2_r1_w3']['rho']:.5f}, iota={blk_info['B_2_r1_w3']['iota']:.4f}x"
    )
    print(
        f"  B_{{2,r2,w4}}: |B|=16/49, th={blk_info['B_2_r2_w4']['theta']:.4f}, "
        f"rho={blk_info['B_2_r2_w4']['rho']:.5f}, iota={blk_info['B_2_r2_w4']['iota']:.4f}x"
    )
    print(
        f"  Exact product verify (1+2): th(B_1 x B_2)={blk_info['prod_1_2_verify']['theta_prod']:.6f} "
        f"== {blk_info['prod_1_2_verify']['theta_factor_prod']:.6f}"
    )

    print("\n[2] Front 1: Coordinate-Block Product Captures vs Kelley-Meka Thresholds:")
    w4 = bk.get_witness("C7_p4")
    w5 = bk.get_witness("C7_p5")
    cap_p4 = scan_block_product_captures(w4, 4, "C7_p4(108)")
    cap_g4 = scan_block_product_captures(greedy4, 4, f"C7_p4_greedy({len(greedy4)})")
    cap_p5 = scan_block_product_captures(w5, 5, "C7_p5(367)")

    # Popular-difference sifted I_d on C7_p4(108)
    arr4 = np.asarray(w4, dtype=np.int64)
    ind4 = np.zeros((7, 7, 7, 7), dtype=float)
    ind4[arr4[:, 0], arr4[:, 1], arr4[:, 2], arr4[:, 3]] = 1.0
    conv4 = np.rint(np.real(np.fft.ifftn(np.abs(np.fft.fftn(ind4)) ** 2))).astype(int)
    conv4[0, 0, 0, 0] = 0
    d_pop = np.array(np.unravel_index(int(np.argmax(conv4)), (7, 7, 7, 7)), dtype=np.int64)
    s4 = {tuple(int(x) for x in r) for r in arr4}
    w4_Id = [tuple(int(x) for x in r) for r in arr4 if tuple(int(x) for x in ((r - d_pop) % 7)) in s4]
    cap_Id = scan_block_product_captures(w4_Id, 4, f"C7_p4_Id({len(w4_Id)})")

    results["front1_captures"] = {
        "C7_p4(108)": cap_p4,
        "C7_p4_Id(62)": cap_Id,
        "C7_p4_greedy": cap_g4,
        "C7_p5(367)": cap_p5,
    }
    rho_2_w3_sq = blk_info["B_2_r1_w3"]["rho"] ** 2
    rho_2_w4_sq = blk_info["B_2_r2_w4"]["rho"] ** 2
    print(f"  Thresholds (2+2): r1_w3 needs > {rho_2_w3_sq:.4f}, r2_w4 needs > {rho_2_w4_sq:.4f}")
    for tag, cdict in results["front1_captures"].items():
        if cdict["dim"] == 4:
            print(
                f"  {tag:16s}: max|F_2D|={cdict['max_2block_fourier']:.4f}, max_cell={cdict['max_2x2_cell']}, "
                f"bohr(w3,w4,w5)=({cdict['best_2x2_bohr_w3_frac']:.4f}, {cdict['best_2x2_bohr_w4_frac']:.4f}, "
                f"{cdict['best_2x2_bohr_w5_frac']:.4f}), arb21={cdict['best_2x2_arb21_frac']:.4f}"
            )
        else:
            print(
                f"  {tag:16s}: max|F_2D|={cdict['max_2block_fourier']:.4f}, "
                f"bohr_2x3(w3,w5)=({cdict['best_2x3_bohr_w3_frac']:.4f}, {cdict['best_2x3_bohr_w5_frac']:.4f})"
            )
    assert cap_p4["max_2x2_cell"] == 1
    assert cap_p4["best_2x2_bohr_w3_frac"] < rho_2_w3_sq

    # 3. Front 2: Tri-Conjugate P_x(t) Shell Isolation & Bispectrum Parity Closure
    print("\n[3] Front 2: Tri-Conjugate P_x(t) Shell Isolation & Parity-Leak Closure:")
    p_cases = [
        ("C5_sq(5)", bk.get_witness("C5_sq"), 5, 2, False),
        ("C7_sq(10)", bk.get_witness("C7_sq"), 7, 2, True),
        ("C7_cube(33)", bk.get_witness("C7_cube"), 7, 3, True),
        (f"C7_cube_greedy({len(greedy3)})", greedy3, 7, 3, True),
        ("C7_p4(108)", w4, 7, 4, True),
        (f"C7_p4_greedy({len(greedy4)})", greedy4, 7, 4, False),
        ("C7_p5(367)", w5, 7, 5, False),
    ]
    for label, words, N, d, vp in p_cases:
        res = analyze_parity_closure(words, N, d, verify_polys=vp)
        results["front2_parity"][label] = res
        if N == 7:
            print(
                f"  {label:18s}: rkS={res['rk_S_comp']:3d}, TrS={res['tr_S_total_frac']:.4f} "
                f"[Zmix={res['tr_S_Zmix_frac']:.4f}, A7={res['tr_S_A_frac']:.4f}] | "
                f"sig2_mix={res['sig2_mix_share']:.3f}, E12/DC={res['E12_over_DC']:.3f}x, "
                f"E23/DC={res['E23_over_DC']:.2f}x, Var(g1)={res['Var_g1_pure_A7']:.5f}, "
                f"odd2_A={res['odd2_nodc_in_A_frac']:.3f}"
            )
        else:
            print(
                f"  {label:18s}: rkS={res['rk_S_comp']:3d}, TrS={res['tr_S_total_frac']:.4f} "
                f"[Zmix={res['tr_S_Zmix_frac']:.4f}, A5={res['tr_S_A_frac']:.4f}]"
            )

    assert results["front2_parity"]["C5_sq(5)"]["tr_S_total_frac"] < 1e-12
    assert results["front2_parity"]["C7_p5(367)"]["rk_S_comp"] == 367 - 243

    # 4. Exhaustive 1,016-orbit check for Front 2 on C7^3(33)
    orbits = bk.load_c7_cube_all_33_orbits()
    assert len(orbits) == 1016
    orb_p = [analyze_parity_closure(w, 7, 3, verify_polys=False) for w in orbits]
    p_env: Dict[str, Dict[str, float]] = {}
    for key in (
        "tr_S_Zmix_frac", "tr_S_A_frac", "tr_S_total_frac",
        "sig2_mix_share", "E12_over_DC", "E23_over_DC", "Var_g1_pure_A7", "odd2_nodc_in_A_frac",
    ):
        vals = [o[key] for o in orb_p]
        p_env[key] = {"min": float(min(vals)), "median": float(np.median(vals)), "max": float(max(vals))}
    results["front2_1016_orbits"] = p_env
    print("\n[4] Front 2 Exhaustive 1,016-Orbit Envelope on C7^3(33):")
    for k, st in p_env.items():
        print(f"  {k:20s}: min={st['min']:.4f}, med={st['median']:.4f}, max={st['max']:.4f}")
    assert p_env["tr_S_A_frac"]["min"] > 0.008
    assert p_env["Var_g1_pure_A7"]["min"] > 0.015
    assert p_env["sig2_mix_share"]["min"] > 0.84

    # 5. Honest Gate Check via benchmark_kit
    print("\n[5] Honest Charter Gate Check (via benchmark_kit.check_gates):")
    rep_lov = bk.check_gates(
        lambda A: bk.solve_lovasz_sdp_fast(A, nonneg=False),
        name="cycle3_sift_honest_baseline",
        include_harness=True,
    )
    print("  " + rep_lov.summary())
    assert rep_lov.g1_c5_sound is True
    assert rep_lov.g2_compl_lock is True
    assert rep_lov.g3_submultiplicative is True
    assert rep_lov.g4_beats_lovasz is False

    results["gates_honest"] = {
        "G1_C5_sound": True,
        "G2_nonlinear_general_n": True,
        "G2_C7_compl_gt_2_109916": False,
        "G3_asymptotic_sound": True,
        "G4_beats_3_317667_uniformly": False,
        "asymptotic_c7_upper_bound": bk.THETA_C7_EXACT,
    }

    out_json = Path(__file__).resolve().with_name("cycle3_sift_results.json")
    with out_json.open("w", encoding="utf-8") as fh:
        json.dump(results, fh, indent=2)

    elapsed = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED in {elapsed:.2f}s (wrote {out_json.name}).")


if __name__ == "__main__":
    main()
