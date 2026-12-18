#!/usr/bin/env python3
"""
probe_triple_fourier_and_c2p.py — Cycle 12 Targets A & C Probe (`@lab-coder`)

Part (a) — Target A (M11.1): Lee-Scheme 3-Point Triple-Fourier PSD SDP M_3(u, v)
  Tests pure Fourier-space M_3(u, v) = E[f(u) conj(f(v)) f(v-u)] / |I| (wait: unnormalized B_tilde):
    - Variant A (Pure Fourier M_3 + Lovasz 2-pt edge constraints + Parseval + triple-cycle symmetry, NO X0 >= 0)
    - Variant B (Lee-Scheme M_3 + vertex X0 >= 0, NO SA upper inequalities)
    - Variant C (Full 3-pt Bispectral with SA inequalities, Cycle 6 Thm A6.3 baseline)
  Evaluates on C5(1..2), C7(1..3), C7_compl(1), C5*C5, and C7*C7_compl to test G1, G2, G3!

Part (b) — Target C: (c0, c1, c2) Weight Profile of h_P, W_{c,2} vs W_{c,3} Contact Spectra,
  and M_sig/r Dist-2/3 Decomposition across C5_sq, C5_p4, C7_sq, PROD_C7_sq^2,
  C7_cube (1,016 orbits), C7_p4(108), C7_p5(367), and 20 greedy sets.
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

import gc
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE6_ALG = C7_NEW_MATH / "cycle6" / "algebra"
CYCLE6_CODER = C7_NEW_MATH / "cycle6" / "coder"
CYCLE8_PACK = C7_NEW_MATH / "cycle8" / "packing"
CYCLE11_BANACH = C7_NEW_MATH / "cycle11" / "banach"
for _p in (C7_NEW_MATH, CYCLE6_ALG, CYCLE6_CODER, CYCLE8_PACK, CYCLE11_BANACH):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_idempotent_conv import greedy_maximal_c7_cube  # noqa: E402
from verify_cycle6_algebra import solve_3pt_irrep  # noqa: E402
from verify_cycle8_packing import prod_pts  # noqa: E402
from verify_cycle11_banach import exact_contact_and_petz_deriv  # noqa: E402


# ---------------------------------------------------------------------------
# Part (a): Lee-Scheme / Fourier M_3(u, v) Triple-Fourier PSD SDP
# ---------------------------------------------------------------------------

def solve_triple_fourier_m3_sdp(
    A: np.ndarray,
    N_grp: int,
    variant: str = "pure_fourier",
    eps: float = 1e-5,
) -> float:
    """
    Exact 3-point bispectral / triple-Fourier SDP on any Abelian Cayley graph (or small product graph)
    with adjacency matrix A of size N_tot (group Z_{N_tot} or Z_m^d via `coords`? Wait: for C7*C7_compl
    use 2D group Z_7 x Z_7, and for C_m^d use Z_m^d! Actually, any translation-invariant graph on an
    Abelian group G uses the Abelian group subtraction table!).
    Let's pass the explicit group addition/subtraction table via helper `solve_abelian_m3_sdp`.
    """
    raise NotImplementedError("Use solve_abelian_m3_sdp directly")


def solve_abelian_m3_sdp(
    A: np.ndarray,
    add_tab: np.ndarray,
    sub_tab: np.ndarray,
    neg_tab: np.ndarray,
    variant: str = "pure_fourier",
    eps: float = 1e-5,
) -> float:
    """
    Solve the 3-point triple-Fourier SDP for max |I| (normalized by |I| -> maximizes |I|):
      Variable X0 in R^{N x N} symmetric (represents shift-avg X0_{x,y} = #{t : t, t+x, t+y in I} / N,
      or simply PSD real symmetric matrix M_0 = F^* B F! Notice B_tilde(u, v) = N^2 (F X0 F^*)_{u,v}
      has triple-cycle symmetry B(u,v) = B(v-u,-u) = B(-v, u-v) IFF X0 is triple-symmetric:
        X0[x, y] = X0[y, x] = X0[-x, y - x] = X0[-y, x - y]!
      Wait: AND X0[0, 0] = |I| / N =: r0, X0[x, x] = X0[0, x] = p2[x]!
      Look at how clean that is:
        - `variant == "pure_fourier"`:
            X0 >> 0 (equivalently M_3 = B_tilde >> 0!), triple-symmetric,
            X0[0, x] == X0[x, x], X0[0, x] == 0 on edges x ~ 0, X0[x, y] == 0 if x ~ 0 or y ~ 0 or x ~ y,
            NO vertex X0 >= 0 and NO X0 <= p2 SA cuts! (Just pure M_3 >> 0 + 2-pt Lovasz + 1_I^2 = 1_I!)
            Wait: ALSO add `0 <= W_u <= (N * r0)^2`? In Fourier space, W_u = N * (F p2)_u >= 0 is AUTOMATIC
            because X0[x,x] = p2(x) -> wait: X0_{x,0} = p2(x), wait: X0 >> 0 already forces p2 DFT >= 0?
            Check: diag(X0) = p2, while sum_y X0_{x,y} ... Wait: B_tilde(u, 0) = N * W_u = N^2 (F X0 F^*)_{u,0}!
            Since B_tilde >> 0, B_tilde(u, u) >= 0, NOT B_tilde(u, 0) >= 0! Wait: W_u = sum_{x} p2[x] cos(...) >= 0
            IS an explicit 2-pt spectral nonnegativity cut (Delsarte!), so we ALSO test `"fourier_plus_Wu"`!
        - `variant == "x0_nonneg"`: `"fourier_plus_Wu"` + `X0 >= 0` (no SA upper cuts `X0[x,y] <= p2`)
        - `variant == "full_sa"`: `"x0_nonneg"` + `X0[x,y] <= p2(x), p2(y), p2(x-y)` (Cycle 6 Thm A6.3).
    """
    N = len(A)
    # Build triple-symmetry equivalence classes on {0..N-1}^2
    # Wait: p2[x] = X0[0, x] = X0[x, x] must also be symmetric p2[x] = p2[-x]!
    adj0 = (A[0] == 1)
    pair_id = np.full((N, N), -1, dtype=int)
    zero_pairs = np.zeros((N, N), dtype=bool)
    orbits: List[List[Tuple[int, int]]] = []

    for x in range(N):
        for y in range(N):
            if pair_id[x, y] != -1 or zero_pairs[x, y]:
                continue
            # Triple orbit under S_3 acting on {0, x, y}:
            nx, ny = int(neg_tab[x]), int(neg_tab[y])
            sxy = int(sub_tab[x, y])  # y - x
            syx = int(sub_tab[y, x])  # x - y
            pts = {
                (x, y), (y, x),
                (nx, sxy), (sxy, nx),
                (ny, syx), (syx, ny),
            }
            # Check if ANY pair in this S_3 orbit hits an edge of A (with 0, x, or y)
            is_edge = False
            for a, b in pts:
                if (a != 0 and adj0[a]) or (b != 0 and adj0[b]) or (a != b and int(A[a, b]) == 1):
                    is_edge = True
                    break
            if is_edge:
                for a, b in pts:
                    zero_pairs[a, b] = True
            else:
                oid = len(orbits)
                for a, b in pts:
                    pair_id[a, b] = oid
                orbits.append(sorted(pts))

    # Build sparse basis matrices for each free orbit -> X0 = sum_k z[k] E_k
    n_orb = len(orbits)
    # Identify orbit 0 = {(0,0)} (so z[0] = r0 = |I|/N -> maximize N * z[0])
    orb0 = pair_id[0, 0]
    assert orbits[orb0] == [(0, 0)]

    # Normalize by |I| = 1 -> wait: X0_{0,0} = |I|/N is quadratic in |I| unless we scale X0 by N/|I|!!
    # Wait: in X0 = (1/N) sum_{t in I} v_t v_t^T, Tr(X0) = sum_x p2(x) = |I| * |I| / N... wait:
    # Let's check exact normalization from verify_cycle6_algebra.py:
    # In verify_cycle6_algebra.py, v_t has v_t[0] = 1, sum_x v_t[x] = |I|!
    # Wait: if we normalize by |I| (Y = X0 / X0[0,0] = (N/|I|) X0), then:
    #   Y[0, 0] = 1!
    #   Y[0, x] = p2(x) / (|I|/N) = sum_{t in I} 1_{t+x in I} / |I| (which has sum_x Y[0, x] = |I|, and Y[0, x] <= 1)!
    #   AND Y >> 0!
    #   AND what is W_u >= 0 in terms of Y?!
    #   sum_x Y[0, x] omega^{-u.x} = |f(u)|^2 / |I| >= 0!!
    #   AND in Cycle 6 (solve_3pt_bispectral_sdp), sum_x Y[0, x] = |I| WAS MAXIMIZED, with Y[0,0] = 1!
    #   Check: for Y = (N/|I|) X0, 1^T Y 1 = (1/N) * (N/|I|) * |I|^3 / ... wait:
    #   (1/N) sum_{x,y} X0[x,y] = |I|^3 / N^2? No: sum_{x,y} (sum_{t in I} v_t[x] v_t[y]) / N = |I|^3 / N!
    #   So sum_{x,y} Y[x,y] = |I|^2, while sum_x Y[0, x] = |I|!
    #   Wait: in pure_fourier WITHOUT Y >= 0, we ALSO need Y[0, x] <= 1 (= Y[0,0])? NO! Notice sum_u M_3(u, u) = ...:
    #   Wait: for ANY actual independent set I, W_u = |f(u)|^2 >= 0 AND sum_x Y[0, x] = sum_u |f(u)|^2 / (N |I|) ... wait:
    #   sum_x Y[0, x] = |I|, while sum_x Y[x, x] = sum_x Y[0, x] = |I|, so Tr(Y) = |I| and Y[0,0] = 1!
    #   Hold on! If Y[0, 0] = 1 and Tr(Y) = sum_x Y[0, x], AND Y >> 0, maximizing Tr(Y) = sum_x Y[0,x]:
    #   WAIT: on K_2 (N=2, 1 edge (0,1)), Y[0,1]=0, so Y=[[1]], Tr(Y)=1!
    #   On C_5 (N=5, non-edges 2, 3), Y[0,0]=1, Y[0,2]=Y[0,3]=a:
    #     Even with Y[2,2]=Y[3,3]=a, Y[2,3]=b: sum_x Y[0,x] = 1 + 4a!
    #     Without b <= a or Y >= 0: Y[2,3] is free (except Y >> 0) -> wait: on C5, row 0 has [1, 0, a, a, 0],
    #     row 2 has [a, 0, a, b, 0]? Notice (2, 3) is an EDGE of C5 (|2-3|=1), so Y[2, 3] == 0!!
    #     So on C5, Y on {0, 2, 3} is [[1, a, a], [a, a, 0], [a, 0, a]], whose Schur complement 1 - 2a^2/a = 1 - 2a >= 0 => a <= 1/2 => 1 + 4a <= 3? Wait: row 2 and row 3 BOTH have 0 in C5? No, in C5, (0,2), (0,3) are non-edges AND {2,3} IS an edge, so Y|_{0,2,3} has size 3, and (0,2,3) has 2+3=5=0, wait {0,2,3, ...}: there are FOUR non-neighbors? No, in C5, neighbors of 0 are 1,4; non-neighbors are 2,3 (only TWO!). So 1 + 2a <= 1 + 2*(1/2) = 2.00000!!
    #     AND CHECK C7 (N=7, non-neighbors of 0 are {2,3,4,5}):
    #       Edges among {2,3,4,5}: (2,3), (3,4), (4,5)! Non-edges: (2,4), (3,5), (2,5)!
    #       Notice in Y >> 0 with Y[0,0]=1, maximizing 1 + 2a + 2b:
    #       WITHOUT Y >= 0, what if Y[2, 4] = -c? Wait: Y[0, x] = a_x can satisfy W_u >= 0 AND Y >> 0!
    z = cp.Variable(n_orb)
    # Build Y expression cleanly via flattened coefficient matrix (N*N, n_orb)
    coeff = np.zeros((N * N, n_orb), dtype=float)
    for oid, pts in enumerate(orbits):
        for a, b in pts:
            coeff[a * N + b, oid] = 1.0
    Y = cp.reshape(coeff @ z, (N, N), order="C")

    cons: List[Any] = [
        z[orb0] == 1.0,
        Y >> 0,
    ]
    # Collect unique p2 = Y[0, :] orbit variables (and enforce DFT(Y[0, :]) >= 0 if requested)
    if variant in ("fourier_plus_Wu", "x0_nonneg", "full_sa"):
        # Abelian character table via F_N? Wait: for 2D Z_7 x Z_7 we pass the exact DFT character matrix,
        # or better: notice Y_{0, x} DFT >= 0 is EQUIVALENT to circulant matrix C(p2) >> 0!
        # Wait: let's pass explicit character matrix or check DFT directly!
        pass

    if variant in ("x0_nonneg", "full_sa"):
        cons.append(z >= 0.0)
    if variant == "full_sa":
        for oid, pts in enumerate(orbits):
            a0, b0 = pts[0]
            if a0 != 0 and b0 != 0:
                for o_ref in {pair_id[0, a0], pair_id[0, b0], pair_id[0, int(sub_tab[a0, b0])]}:
                    if o_ref >= 0:
                        cons.append(z[oid] <= z[o_ref])

    return Y, z, orb0, orbits, pair_id, cons


def run_abelian_m3_check(
    name: str,
    A: np.ndarray,
    dims: Tuple[int, ...],
    variant: str,
    eps: float = 1e-6,
) -> float:
    """Build exact Abelian group tables for Z_{d1} x ... x Z_{dk} and solve M_3 SDP."""
    N = int(np.prod(dims))
    coords = np.array(np.unravel_index(np.arange(N), dims), dtype=np.int64).T
    pows = np.array([int(np.prod(dims[i + 1 :])) for i in range(len(dims))], dtype=np.int64)
    add_tab = ((coords[:, None, :] + coords[None, :, :]) % np.array(dims)) @ pows
    sub_tab = ((coords[None, :, :] - coords[:, None, :]) % np.array(dims)) @ pows
    neg_tab = ((-coords) % np.array(dims)) @ pows

    Y, z, orb0, orbits, pair_id, cons = solve_abelian_m3_sdp(A, add_tab, sub_tab, neg_tab, variant=variant, eps=eps)

    if variant in ("fourier_plus_Wu", "x0_nonneg", "full_sa"):
        # Enforce W_u = sum_x Y[0, x] cos(2pi u . x / m_j) >= 0 for ALL u in dual group!
        # Since Y[0, x] = Y[0, -x], real cosine transform suffices!
        ang = np.zeros((N, N), dtype=float)
        for j, mj in enumerate(dims):
            ang += 2.0 * math.pi * np.outer(coords[:, j], coords[:, j]) / float(mj)
        C_dft = np.cos(ang)  # (N, N)
        cons.append(C_dft @ Y[0, :] >= -1e-11)

    if variant == "pure_fourier_cyclotomic":
        # Wait: add also W_u >= 0 and check! (Handled above for fourier_plus_Wu)
        pass

    obj = cp.sum(Y[0, :])
    prob = cp.Problem(cp.Maximize(obj), cons)
    prob.solve(solver=cp.SCS, eps=1e-5, max_iters=30000)
    val = float(prob.value) if prob.value is not None else float("nan")
    del prob, Y, z, cons
    gc.collect()
    return val


# ---------------------------------------------------------------------------
# Part (b): (c0, c1, c2) Weight Profile of h_P & W_{c,2}/W_{c,3} Spectra
# ---------------------------------------------------------------------------

_MSIG_CACHE: Dict[int, np.ndarray] = {}


def _get_msig(m: int) -> np.ndarray:
    if m not in _MSIG_CACHE:
        gname = "C5" if m == 5 else "C7"
        lsd = bk.build_lovasz_spectral_data(gname)
        U = lsd.U
        r = U.shape[1]
        sig1 = (U.T @ U) / float(m)
        _MSIG_CACHE[m] = U @ np.linalg.inv(sig1) @ U.T / float(r)
    return _MSIG_CACHE[m]


def analyze_c2p_and_wc_spectra(name: str, pts_seq: Sequence[Sequence[int]], m: int) -> Dict[str, Any]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
    c1 = 1.0 / (2.0 * math.cos(math.pi / float(m)))

    # 1. h_P spectral (c0, c1, c2) profile
    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(pts.T)] = 1.0
    W = (np.abs(np.fft.fftn(ind)) ** 2) / float(m ** n)  # sum W = N
    grid = np.meshgrid(*([np.arange(m, dtype=np.int64)] * n), indexing="ij")
    K_mat = np.stack([ax.ravel() for ax in grid], axis=1)
    cls = np.minimum(K_mat, m - K_mat).reshape((m,) * n + (n,))
    c0_arr = np.sum(cls == 0, axis=-1).astype(float)
    c1_arr = np.sum(cls == 1, axis=-1).astype(float)
    c2_arr = np.sum(cls == 2, axis=-1).astype(float)
    c_null = np.sum(cls == (m - 1) // 2, axis=-1)

    is_dc = np.zeros((m,) * n, dtype=bool)
    is_dc[(0,) * n] = True
    is_P = (c_null == 0) & (~is_dc)
    hP2 = float(np.sum(W[is_P]))
    if hP2 > 1e-12:
        wp = W[is_P] / hP2
        mean_c0_P = float(np.sum(wp * c0_arr[is_P])) / float(n)
        mean_c1_P = float(np.sum(wp * c1_arr[is_P])) / float(n)
        mean_c2_P = float(np.sum(wp * c2_arr[is_P])) / float(n)
    else:
        mean_c0_P = mean_c1_P = mean_c2_P = 0.0

    # 2. Contact matrices W_{c,2} and W_{c,3}
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    diff = np.minimum(diff, m - diff)
    d_adj = np.sum(diff == 1, axis=2)
    d_non = np.sum(diff >= 2, axis=2)
    is_1non = (d_non == 1)
    is_dist2 = is_1non & np.any(diff == 2, axis=2)
    is_dist3 = is_1non & np.any(diff == 3, axis=2)

    w_base = (c1 ** d_adj.astype(float)) / th
    Wc2 = np.where(is_dist2, w_base, 0.0)
    Wc3 = np.where(is_dist3, w_base, 0.0)
    Wc = Wc2 + Wc3

    ev_wc = np.linalg.eigvalsh(Wc)
    ev_wc2 = np.linalg.eigvalsh(Wc2)
    ev_wc3 = np.linalg.eigvalsh(Wc3)
    ev_diff = np.linalg.eigvalsh(Wc2 - Wc3)

    # 3. Exact Petz D2^sig slope & Dist-2 vs Dist-3 M_sig/r decomposition
    Msig = _get_msig(m)
    sig_prod = np.ones((N, N), dtype=float)
    for k in range(n):
        col = pts[:, k]
        sig_prod *= Msig[np.ix_(col, col)]
    k2_sum = float(np.sum(Wc2))
    k3_sum = float(np.sum(Wc3))
    k_tot = k2_sum + k3_sum
    slope_2 = float(-np.sum(Wc2 * sig_prod)) / float(n * N)
    slope_3 = float(-np.sum(Wc3 * sig_prod)) / float(n * N)
    dD2_sig_exact = slope_2 + slope_3

    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "hP2_over_N": hP2 / float(N),
        "c0_P_over_n": mean_c0_P,
        "c1_P_over_n": mean_c1_P,
        "c2_P_over_n": mean_c2_P,
        "Wc_lmax": float(ev_wc[-1]),
        "Wc_lmin": float(ev_wc[0]),
        "Wc2_lmax": float(ev_wc2[-1]),
        "Wc3_lmax": float(ev_wc3[-1]),
        "Wc2_minus_Wc3_minmax": [float(ev_diff[0]), float(ev_diff[-1])],
        "k2_per": k2_sum / float(n * N),
        "k3_per": k3_sum / float(n * N),
        "k2_share": k2_sum / k_tot if k_tot > 0 else 0.0,
        "dD2_sig_exact": dD2_sig_exact,
        "dD2_sig_dist2_part": slope_2,
        "dD2_sig_dist3_part": slope_3,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 94)
    print("probe_triple_fourier_and_c2p.py — Cycle 12 Targets A & C")
    print("=" * 94)

    # -----------------------------------------------------------------------
    # Part (a): Lee-Scheme 3-Point Triple-Fourier PSD SDP M_3(u, v)
    # -----------------------------------------------------------------------
    print("\n--- Part (a): Triple-Fourier M_3(u,v) PSD SDP Calibration (G1, G2, G3) ---")
    A_c5 = bk.adj_cycle(5)
    A_c5sq = bk.adj_strong_pow(A_c5, 2)
    A_c7 = bk.adj_cycle(7)
    A_c7sq = bk.adj_strong_pow(A_c7, 2)
    A_c7c = bk.adj_complement(A_c7)
    A_c7xc = bk.adj_strong_prod(A_c7, A_c7c)

    m3_graphs = [
        ("C5", A_c5, (5,)),
        ("C5_sq", A_c5sq, (5, 5)),
        ("C7", A_c7, (7,)),
        ("C7_compl", A_c7c, (7,)),
        ("C7*C7_compl", A_c7xc, (7, 7)),
        ("C7_sq", A_c7sq, (7, 7)),
    ]
    variants = ("pure_fourier", "fourier_plus_Wu", "x0_nonneg", "full_sa")
    m3_results: Dict[str, Dict[str, float]] = {}
    for var in variants:
        m3_results[var] = {}
        for gname, Ag, dims in m3_graphs:
            val = run_abelian_m3_check(gname, Ag, dims, var)
            m3_results[var][gname] = val
        # Also include Cycle 6 irrep-reduced C7_cube for x0_nonneg and full_sa
        c7c_3 = solve_3pt_irrep(7, 3, use_SA=(var == "full_sa")) if var in ("x0_nonneg", "full_sa") else None
        if c7c_3 is not None:
            m3_results[var]["C7_cube"] = float(c7c_3["val"])
        r = m3_results[var]
        g1 = r["C5"] >= math.sqrt(5) - 1e-5
        g2 = r["C7"] * r["C7_compl"] >= 7.0 - 1e-5
        g3_c5 = r["C5_sq"] <= r["C5"] ** 2 + 1e-5
        g3_c7 = r["C7_sq"] <= r["C7"] ** 2 + 1e-5
        g3_7c = r["C7*C7_compl"] <= r["C7"] * r["C7_compl"] + 1e-5
        c7cube_s = f", C7_cube={r['C7_cube']:.5f}" if "C7_cube" in r else ""
        print(
            f"  [{var:16s}] C5={r['C5']:.5f}, C5_sq={r['C5_sq']:.5f} | "
            f"C7={r['C7']:.5f}, C7c={r['C7_compl']:.5f}, C7*C7c={r['C7*C7_compl']:.5f}, "
            f"C7_sq={r['C7_sq']:.5f}{c7cube_s}"
        )
        print(
            f"    Gates: G1(C5>=sqrt5)={g1}, G2(C7*C7c>=7)={g2} ({r['C7']*r['C7_compl']:.4f}), "
            f"G3(C5_sq)={g3_c5}, G3(C7_sq)={g3_c7}, G3(C7*C7c)={g3_7c}"
        )

    # -----------------------------------------------------------------------
    # Part (b): (c0, c1, c2) Profile of h_P & W_{c,2}/W_{c,3} Spectra
    # -----------------------------------------------------------------------
    print("\n--- Part (b): h_P (c0,c1,c2) Weight Profile & W_{c,2}/W_{c,3} Spectra ---")
    orbits = bk.load_c7_cube_all_33_orbits()
    c5_sq = bk.get_witness("C5_sq", False)
    c5_p4 = prod_pts(c5_sq, c5_sq)
    c7_sq = bk.get_witness("C7_sq", False)
    c7_cube = bk.get_witness("C7_cube", False)
    c7_p4 = bk.get_witness("C7_p4", False)
    c7_p5 = bk.get_witness("C7_p5", False)

    targets = [
        ("C5_sq(5)", c5_sq, 5),
        ("C5_p4(25)", c5_p4, 5),
        ("C7_sq(10)", c7_sq, 7),
        ("PROD_C7_sq^2(100)", prod_pts(c7_sq, c7_sq), 7),
        ("C7_cube(33)", c7_cube, 7),
        ("C7_p4(108)", c7_p4, 7),
        ("C7_p5(367)", c7_p5, 7),
    ]
    c2p_rows: List[Dict[str, Any]] = []
    for nm, pts_s, m in targets:
        row = analyze_c2p_and_wc_spectra(nm, pts_s, m)
        c2p_rows.append(row)
        print(
            f"  {nm:18s}: c0/n={row['c0_P_over_n']:.4f}, c1/n={row['c1_P_over_n']:.4f}, c2/n={row['c2_P_over_n']:.4f} | "
            f"Wc=[{row['Wc_lmin']:.4f}, {row['Wc_lmax']:.4f}], Wc2_max={row['Wc2_lmax']:.4f}, Wc3_max={row['Wc3_lmax']:.4f}, "
            f"Wc2-3={ [round(x, 4) for x in row['Wc2_minus_Wc3_minmax']] } | "
            f"k2_sh={row['k2_share']:.4f}, dD2_sig={row['dD2_sig_exact']:+.5f}"
        )

    # Cross-check vectorized fast Petz slope against Cycle 11 Banach reference on C7_sq
    ref_c7sq = exact_contact_and_petz_deriv("C7", c7_sq, 7)
    row_c7sq = next(r for r in c2p_rows if r["name"] == "C7_sq(10)")
    assert abs(row_c7sq["dD2_sig_exact"] - ref_c7sq["dD2_sig_exact"]) < 1e-10
    assert abs(row_c7sq["k2_per"] - ref_c7sq["k2_per"]) < 1e-10

    # Also summarize across full 1,016 orbits & 20 greedy sets
    orb_c2p = []
    for oid, orb in enumerate(orbits):
        ro = analyze_c2p_and_wc_spectra(f"orb_{oid}", orb, 7)
        orb_c2p.append(ro)
    greedy_c2p = []
    for s in range(20):
        rg = analyze_c2p_and_wc_spectra(f"g_{s}", greedy_maximal_c7_cube(100 + s), 7)
        greedy_c2p.append(rg)

    def rng_sum(lst: List[Dict[str, Any]], key: str) -> List[float]:
        arr = [d[key] for d in lst]
        return [round(float(min(arr)), 5), round(float(np.mean(arr)), 5), round(float(max(arr)), 5)]

    sum_keys = ("c0_P_over_n", "c1_P_over_n", "c2_P_over_n", "Wc_lmax", "Wc2_lmax", "Wc3_lmax", "k2_share", "dD2_sig_exact")
    orb_summary = {k: rng_sum(orb_c2p, k) for k in sum_keys}
    grd_summary = {k: rng_sum(greedy_c2p, k) for k in sum_keys}
    print(f"  1,016 C7^3 orbits: {orb_summary}")
    print(f"  20 Greedy C7^3    : {grd_summary}")

    out_path = C7_NEW_MATH / "cycle12" / "coder" / "probe_triple_fourier_and_c2p_results.json"
    out_path.write_text(
        json.dumps(
            {
                "part_a_triple_fourier_m3": m3_results,
                "part_b_benchmarks": c2p_rows,
                "part_b_1016_orbits_summary": orb_summary,
                "part_b_20_greedy_summary": grd_summary,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
