#!/usr/bin/env python3
"""
probe_bohr_dichotomy_qn.py — Cycle 6 Probe #2 (`@lab-coder` -> `@inventor-sift`, `@inventor-packing`, `@gate-critic`)

Part (a): Restrict vertex-space Q_n >= 0 (b_1..b_5 = [1, 0, 1, 1, 3]) directly to
  K-box unions U (C7_cube Orbits #91, #205, #709, #928 and C7_p4 K=3,w=4):
    - Baseline Union-SDP theta(U)
    - Schrijver Union-SDP theta'(U) (Y >= 0 added)
    - Q_n|_U-only SDP (single linear constraint <Q_n|_U, Y> == 0 replacing individual edge zeros)
    - Q_n|_U-perturbed dual Hoffman min_{c1, c2} lambda_max(J_U + c1 A_U + c2 Q_n|_U)

Part (b): Heavy-Character vs Flat-Spectrum Dichotomy across:
  - ALL 1,016 Aut(C7^3) orbits of C7_cube(33)
  - 20 random greedy maximal sets in C7_cube
  - C7_p4(108) and C7_p5(367)
  Tabulates max_{k!=0} W(k)/|I|^2, K=2 w=5 union capture, E_{conv->P}(I)/|I|,
  ||h_N||_4^4/|I|, and K=2 Union-SDP thU on extremal heavy/flat/hard orbits + greedy sets.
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
import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE5_CODER = C7_NEW_MATH / "cycle5" / "coder"
CYCLE6_CODER = C7_NEW_MATH / "cycle6" / "coder"
for _p in (C7_NEW_MATH, CYCLE5_CODER, CYCLE6_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_idempotent_conv import (  # noqa: E402
    analyze_idempotence,
    build_Qn_vertex_matrix,
    greedy_maximal_c7_cube,
)
from probe_kbox_and_mcone import top_independent_characters  # noqa: E402


def gf_det_3(M: np.ndarray, p: int = 7) -> int:
    d = (
        int(M[0, 0]) * (int(M[1, 1]) * int(M[2, 2]) - int(M[1, 2]) * int(M[2, 1]))
        - int(M[0, 1]) * (int(M[1, 0]) * int(M[2, 2]) - int(M[1, 2]) * int(M[2, 0]))
        + int(M[0, 2]) * (int(M[1, 0]) * int(M[2, 1]) - int(M[1, 1]) * int(M[2, 0]))
    )
    return d % p


def induced_adj(pts_U: np.ndarray, m: int = 7) -> np.ndarray:
    diff = np.abs(pts_U[:, None, :] - pts_U[None, :, :])
    diff = np.minimum(diff, m - diff)
    A = np.all(diff <= 1, axis=2).astype(np.int8)
    np.fill_diagonal(A, 0)
    return A


def induced_Qn(pts_U: np.ndarray, m: int = 7) -> np.ndarray:
    """Compute Q_n|_U directly from coordinate distances without allocating 7^n x 7^n!"""
    n = pts_U.shape[1]
    b = [0, 1, 0]
    while len(b) <= n:
        b.append(2 * b[-1] + b[-2] - b[-3])
    diff = np.abs(pts_U[:, None, :] - pts_U[None, :, :])
    diff = np.minimum(diff, m - diff)
    # Two vertices are edge-adjacent in C_m^n iff all coords <= 1 and Hamming weight k >= 1
    close = np.all(diff <= 1, axis=2)
    wt = np.sum(diff == 1, axis=2)
    # Wait: in build_Qn_vertex_matrix, Q_n = sum_{S != empty} b_{|S|} otimes_{i in S} A_i (I on [n]\S)
    # So for pair (u, v) with diff_i in {0, 1}: A_i has 1 iff diff_i == 1, I has 1 iff diff_i == 0!
    # Therefore ONLY S = supp(u - v) contributes, with coefficient b[wt(u-v)]!
    # Double check: yes! A_i(u_i, v_i) = 1 iff |u_i - v_i| == 1, and I(u_i, v_i) = 1 iff u_i == v_i!
    Q_U = np.zeros((len(pts_U), len(pts_U)), dtype=np.float64)
    for k in range(1, n + 1):
        if b[k] != 0:
            Q_U[close & (wt == k)] = float(b[k])
    return Q_U


def theta_scs(A: np.ndarray, nonneg: bool = False, eps: float = 1e-4, max_iters: int = 30000) -> float:
    m = len(A)
    edges = np.argwhere(np.triu(A, 1))
    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    if nonneg:
        cons.append(X >= 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.SCS, eps=eps, max_iters=max_iters)
    val = float(prob.value)
    del prob, X, cons
    gc.collect()
    return val


def qn_only_sdp_scs(Q_U: np.ndarray, eps: float = 1e-4, max_iters: int = 20000) -> float:
    m = len(Q_U)
    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1, cp.sum(cp.multiply(Q_U, X)) == 0]
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.SCS, eps=eps, max_iters=max_iters)
    val = float(prob.value)
    del prob, X, cons
    gc.collect()
    return val


def qn_hoffman_dual(A_U: np.ndarray, Q_U: np.ndarray) -> Tuple[float, float]:
    """Compare 1-param min_c lam_max(J + c Q_U) vs 2-param min_{c1, c2} lam_max(J + c1 A_U + c2 Q_U)."""
    m = len(A_U)
    J = np.ones((m, m), dtype=float)
    A_f = A_U.astype(float)

    def obj1(c: np.ndarray) -> float:
        return float(np.max(np.linalg.eigvalsh(J + c[0] * Q_U)))

    def obj2(c: np.ndarray) -> float:
        return float(np.max(np.linalg.eigvalsh(J + c[0] * A_f + c[1] * Q_U)))

    r1 = minimize(obj1, [-0.5], method="Nelder-Mead", options={"maxiter": 120})
    r2 = minimize(obj2, [-1.8, 0.0], method="Nelder-Mead", options={"maxiter": 180})
    return float(r1.fun), float(r2.fun)


def build_k2_distinct_union_3d(pts: np.ndarray) -> Tuple[int, np.ndarray]:
    """
    Build K=2 w=5 union U in Z_7^3:
      Box 1 uses top 3 independent Fourier characters A1;
      If Box 1 + same-A1 Box 2 < N, switch Box 2 to a distinct GL_3(F_7) matrix A2!
    Returns (captured_count, ptsU).
    """
    N = len(pts)
    coords3 = np.array(np.unravel_index(np.arange(343), (7, 7, 7)), dtype=np.int64).T
    arc5 = np.array([5, 6, 0, 1, 2], dtype=np.int64)
    A1 = np.array(top_independent_characters(pts, 7, 3), dtype=np.int64)
    yw1 = (pts @ A1.T) % 7
    yc1 = (coords3 @ A1.T) % 7

    # Find best Box 1 shift
    best_s1 = (0, 0, 0)
    best_h1 = -1
    for s0 in range(7):
        m0 = np.isin((yw1[:, 0] - s0) % 7, arc5)
        if int(m0.sum()) <= best_h1:
            continue
        for s1 in range(7):
            m01 = m0 & np.isin((yw1[:, 1] - s1) % 7, arc5)
            if int(m01.sum()) <= best_h1:
                continue
            for s2 in range(7):
                h = int((m01 & np.isin((yw1[:, 2] - s2) % 7, arc5)).sum())
                if h > best_h1:
                    best_h1 = h
                    best_s1 = (s0, s1, s2)
    cov1 = (
        np.isin((yw1[:, 0] - best_s1[0]) % 7, arc5)
        & np.isin((yw1[:, 1] - best_s1[1]) % 7, arc5)
        & np.isin((yw1[:, 2] - best_s1[2]) % 7, arc5)
    )
    g1 = (
        np.isin((yc1[:, 0] - best_s1[0]) % 7, arc5)
        & np.isin((yc1[:, 1] - best_s1[1]) % 7, arc5)
        & np.isin((yc1[:, 2] - best_s1[2]) % 7, arc5)
    )
    if best_h1 == N:
        return N, coords3[g1]

    # Try same-A1 Box 2 first
    rem_pts = yw1[~cov1]
    best_s2 = (0, 0, 0)
    best_h2 = -1
    for s0 in range(7):
        m0 = np.isin((rem_pts[:, 0] - s0) % 7, arc5)
        if int(m0.sum()) <= best_h2:
            continue
        for s1 in range(7):
            m01 = m0 & np.isin((rem_pts[:, 1] - s1) % 7, arc5)
            if int(m01.sum()) <= best_h2:
                continue
            for s2 in range(7):
                h = int((m01 & np.isin((rem_pts[:, 2] - s2) % 7, arc5)).sum())
                if h > best_h2:
                    best_h2 = h
                    best_s2 = (s0, s1, s2)
    if best_h1 + best_h2 == N:
        g2 = (
            np.isin((yc1[:, 0] - best_s2[0]) % 7, arc5)
            & np.isin((yc1[:, 1] - best_s2[1]) % 7, arc5)
            & np.isin((yc1[:, 2] - best_s2[2]) % 7, arc5)
        )
        return N, coords3[g1 | g2]

    # Distinct GL_3(F_7) Box 2 covering all remaining points
    dirs3: List[Tuple[int, int, int]] = []
    seen = set()
    for x, y, z in itertools.product(range(7), repeat=3):
        if x == 0 and y == 0 and z == 0:
            continue
        nz = next(v for v in (x, y, z) if v != 0)
        inv = pow(nz, -1, 7)
        key = ((x * inv) % 7, (y * inv) % 7, (z * inv) % 7)
        if key not in seen:
            seen.add(key)
            dirs3.append(key)
    D3 = np.array(dirs3, dtype=np.int64)
    rem_ao = pts[~cov1]
    dots = (rem_ao @ D3.T) % 7
    full_mask = (1 << len(rem_ao)) - 1
    rem_cands: List[Tuple[int, int]] = []
    for j in range(len(dirs3)):
        col = dots[:, j]
        for s in range(7):
            m = np.isin((col - s) % 7, arc5)
            mask = sum((1 << k) for k in range(len(rem_ao)) if m[k])
            if mask == full_mask:
                rem_cands.append((j, s))
    for a1, a2, a3 in itertools.combinations(rem_cands, 3):
        if a1[0] == a2[0] or a1[0] == a3[0] or a2[0] == a3[0]:
            continue
        M = np.array([dirs3[a1[0]], dirs3[a2[0]], dirs3[a3[0]]], dtype=np.int64)
        if gf_det_3(M) != 0:
            yc2 = (coords3 @ M.T) % 7
            g2 = (
                np.isin((yc2[:, 0] - a1[1]) % 7, arc5)
                & np.isin((yc2[:, 1] - a2[1]) % 7, arc5)
                & np.isin((yc2[:, 2] - a3[1]) % 7, arc5)
            )
            return N, coords3[g1 | g2]

    # Fallback: same-A1 Box 2 best partial cover
    g2 = (
        np.isin((yc1[:, 0] - best_s2[0]) % 7, arc5)
        & np.isin((yc1[:, 1] - best_s2[1]) % 7, arc5)
        & np.isin((yc1[:, 2] - best_s2[2]) % 7, arc5)
    )
    return best_h1 + best_h2, coords3[g1 | g2]


def max_nonzero_fourier_ratio(pts: Sequence[Sequence[int]], m: int = 7) -> float:
    arr = np.asarray(pts, dtype=np.int64)
    N, n = arr.shape
    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(arr.T)] = 1.0
    W = np.abs(np.fft.fftn(ind)) ** 2
    W[(0,) * n] = -1.0
    return float(np.max(W)) / float(N ** 2)


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 88)
    print("probe_bohr_dichotomy_qn.py — Vertex-Space Q_n|_U & Heavy-vs-Flat Dichotomy")
    print("=" * 88)

    # Verify induced_Qn matches build_Qn_vertex_matrix on full Z_7^3
    coords3 = np.array(np.unravel_index(np.arange(343), (7, 7, 7)), dtype=np.int64).T
    assert np.allclose(induced_Qn(coords3, 7), build_Qn_vertex_matrix(7, 3), atol=1e-12)

    orbits = bk.load_c7_cube_all_33_orbits()

    # Part (a): Restrict Q_n >= 0 to K=2 union U on Orbit #91, #205, #709, #928 + C7_p4 K=3 w=4
    print("\n--- Part (a): Restricting Vertex-Space Q_n >= 0 to K-Box Unions U ---")
    part_a: List[Dict[str, Any]] = []
    for oid in (91, 205, 709, 928):
        pts = np.asarray(orbits[oid], dtype=np.int64)
        cap, ptsU = build_k2_distinct_union_3d(pts)
        A_U = induced_adj(ptsU, 7)
        Q_U = induced_Qn(ptsU, 7)
        thU = theta_scs(A_U, nonneg=False, eps=1e-4)
        thpU = theta_scs(A_U, nonneg=True, eps=1e-4)
        qn_only = qn_only_sdp_scs(Q_U, eps=1e-4)
        h1, h2 = qn_hoffman_dual(A_U, Q_U)
        row = {
            "label": f"C7_cube_orb#{oid}",
            "cap": cap, "U_size": len(ptsU),
            "theta_U": thU, "theta_prime_U": thpU,
            "Qn_only_SDP": qn_only,
            "hoff_Q_only": h1, "hoff_A_plus_Q": h2,
        }
        part_a.append(row)
        print(
            f"  [orb#{oid:3d}] |U|={len(ptsU)}, cap={cap}/33 | th(U)={thU:.4f}, th'(U)={thpU:.4f} | "
            f"Qn_only_SDP={qn_only:.4f} | dual_Hoff(Q)={h1:.4f}, dual_Hoff(A+Q)={h2:.4f}"
        )

    # C7_p4(108) K=3, w=4 union U
    pts4 = np.asarray(bk.get_witness("C7_p4", False), dtype=np.int64)
    A4 = np.array(top_independent_characters(pts4, 7, 4), dtype=np.int64)
    c4_grid = np.array(np.unravel_index(np.arange(2401), (7, 7, 7, 7)), dtype=np.int64).T
    yw4 = (pts4 @ A4.T) % 7
    yc4 = (c4_grid @ A4.T) % 7
    arc4 = np.array([6, 0, 1, 2], dtype=np.int64)
    shifts4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int64)
    cov4 = np.all(np.isin((yw4[None, :, :] - shifts4[:, None, :]) % 7, arc4), axis=2)
    unc4 = np.ones(108, dtype=bool)
    ug4 = np.zeros(2401, dtype=bool)
    for _ in range(3):
        bi = int(np.argmax(cov4[:, unc4].sum(axis=1)))
        s = shifts4[bi]
        unc4 &= ~cov4[bi]
        ug4 |= np.all(np.isin((yc4 - s[None, :]) % 7, arc4), axis=1)
    ptsU4 = c4_grid[ug4]
    A_U4 = induced_adj(ptsU4, 7)
    Q_U4 = induced_Qn(ptsU4, 7)
    thU4 = theta_scs(A_U4, nonneg=False, eps=1e-4, max_iters=15000)
    h1_4, h2_4 = qn_hoffman_dual(A_U4, Q_U4)
    row4 = {
        "label": "C7_p4_K3_w4",
        "cap": 108 - int(unc4.sum()), "U_size": len(ptsU4),
        "theta_U": thU4, "hoff_Q_only": h1_4, "hoff_A_plus_Q": h2_4,
    }
    part_a.append(row4)
    print(
        f"  [C7_p4 K3] |U|={len(ptsU4)}, cap={row4['cap']}/108 | "
        f"th(U)={thU4:.4f} | dual_Hoff(Q)={h1_4:.4f}, dual_Hoff(A+Q)={h2_4:.4f}"
    )

    # Part (b): Heavy-Character vs Flat-Spectrum Dichotomy
    print("\n--- Part (b): Heavy-Character vs Flat-Spectrum Dichotomy ---")
    orb_records: List[Dict[str, Any]] = []
    for oid, orb in enumerate(orbits):
        hnr = max_nonzero_fourier_ratio(orb, 7)
        id_res = analyze_idempotence(orb, 7, f"orb_{oid}")
        orb_records.append({
            "oid": oid,
            "N": 33,
            "max_W_over_N2": hnr,
            "E_conv_to_P_over_N": id_res["E_conv_to_P_over_N"],
            "hN_l4_over_N": id_res["hN_l4_over_N"],
            "idemp_defect_over_N": id_res["idemp_defect_over_N"],
        })
    orb_sorted = sorted(orb_records, key=lambda d: d["max_W_over_N2"])
    greedy_sets = [greedy_maximal_c7_cube(200 + s) for s in range(20)]
    greedy_records: List[Dict[str, Any]] = []
    for gid, g in enumerate(greedy_sets):
        hnr = max_nonzero_fourier_ratio(g, 7)
        id_res = analyze_idempotence(g, 7, f"greedy_{gid}")
        greedy_records.append({
            "gid": gid,
            "N": len(g),
            "max_W_over_N2": hnr,
            "E_conv_to_P_over_N": id_res["E_conv_to_P_over_N"],
            "hN_l4_over_N": id_res["hN_l4_over_N"],
            "idemp_defect_over_N": id_res["idemp_defect_over_N"],
        })
    greedy_sorted = sorted(greedy_records, key=lambda d: d["max_W_over_N2"])

    # Correlations across 1,016 orbits
    w_arr = np.array([d["max_W_over_N2"] for d in orb_records])
    ec_arr = np.array([d["E_conv_to_P_over_N"] for d in orb_records])
    l4_arr = np.array([d["hN_l4_over_N"] for d in orb_records])
    print(
        f"  [1,016 C7^3(33) orbits] max_W/N^2 in [{w_arr.min():.4f}, {w_arr.max():.4f}] (med={np.median(w_arr):.4f}) | "
        f"corr(max_W/N^2, E_conv/N)={np.corrcoef(w_arr, ec_arr)[0,1]:+.4f} | "
        f"corr(max_W/N^2, |hN|4^4/N)={np.corrcoef(w_arr, l4_arr)[0,1]:+.4f}"
    )
    gw_arr = np.array([d["max_W_over_N2"] for d in greedy_records])
    gec_arr = np.array([d["E_conv_to_P_over_N"] for d in greedy_records])
    gl4_arr = np.array([d["hN_l4_over_N"] for d in greedy_records])
    print(
        f"  [20 greedy C7^3 (N={min(d['N'] for d in greedy_records)}..{max(d['N'] for d in greedy_records)})] "
        f"max_W/N^2 in [{gw_arr.min():.4f}, {gw_arr.max():.4f}] | "
        f"E_conv/N in [{gec_arr.min():.2f}, {gec_arr.max():.2f}] | "
        f"|hN|4^4/N in [{gl4_arr.min():.4f}, {gl4_arr.max():.4f}]"
    )

    # Evaluate K=2 Union-SDP on flattest-2, heaviest-2 orbits + flattest-2, heaviest-2 greedy
    sample_table: List[Dict[str, Any]] = []
    print("\n  Selected Dichotomy Table (Flat vs Heavy Orbits, Greedy Sets, C7_p4, C7_p5):")
    for tag, pts, rec in (
        [(f"orb_flat#{r['oid']}", orbits[r["oid"]], r) for r in orb_sorted[:2]]
        + [(f"orb_heavy#{r['oid']}", orbits[r["oid"]], r) for r in orb_sorted[-2:]]
        + [(f"greedy_flat#{r['gid']}", greedy_sets[r["gid"]], r) for r in greedy_sorted[:2]]
        + [(f"greedy_heavy#{r['gid']}", greedy_sets[r["gid"]], r) for r in greedy_sorted[-2:]]
    ):
        cap, ptsU = build_k2_distinct_union_3d(np.asarray(pts, dtype=np.int64))
        thU = theta_scs(induced_adj(ptsU, 7), nonneg=False, eps=1e-4)
        entry = {
            "tag": tag,
            "N": rec["N"],
            "max_W_over_N2": rec["max_W_over_N2"],
            "K2_cap": cap,
            "U_size": len(ptsU),
            "theta_U": thU,
            "E_conv_to_P_over_N": rec["E_conv_to_P_over_N"],
            "hN_l4_over_N": rec["hN_l4_over_N"],
        }
        sample_table.append(entry)
        print(
            f"    {tag:16s} N={rec['N']:2d}: max_W/N^2={rec['max_W_over_N2']:.4f}, "
            f"K2_cap={cap}/{rec['N']} (|U|={len(ptsU)}, thU={thU:.4f}), "
            f"E_conv/N={rec['E_conv_to_P_over_N']:.3f}, |hN|4^4/N={rec['hN_l4_over_N']:.4f}"
        )

    for cname in ("C7_p4", "C7_p5"):
        pts = bk.get_witness(cname)
        hnr = max_nonzero_fourier_ratio(pts, 7)
        id_res = analyze_idempotence(pts, 7, cname)
        entry = {
            "tag": cname,
            "N": len(pts),
            "max_W_over_N2": hnr,
            "E_conv_to_P_over_N": id_res["E_conv_to_P_over_N"],
            "hN_l4_over_N": id_res["hN_l4_over_N"],
        }
        sample_table.append(entry)
        print(
            f"    {cname:16s} N={len(pts):3d}: max_W/N^2={hnr:.4f}, "
            f"E_conv/N={id_res['E_conv_to_P_over_N']:.3f}, |hN|4^4/N={id_res['hN_l4_over_N']:.4f}"
        )

    out_path = CYCLE6_CODER / "probe_bohr_dichotomy_qn_results.json"
    out_path.write_text(
        json.dumps(
            {
                "part_a_qn_on_unions": part_a,
                "part_b_orbits_1016_stats": {
                    "max_W_over_N2_range": [float(w_arr.min()), float(np.median(w_arr)), float(w_arr.max())],
                    "corr_maxW_vs_Econv": float(np.corrcoef(w_arr, ec_arr)[0, 1]),
                    "corr_maxW_vs_hNl4": float(np.corrcoef(w_arr, l4_arr)[0, 1]),
                },
                "part_b_greedy_20_stats": {
                    "N_range": [int(min(d["N"] for d in greedy_records)), int(max(d["N"] for d in greedy_records))],
                    "max_W_over_N2_range": [float(gw_arr.min()), float(np.median(gw_arr)), float(gw_arr.max())],
                    "E_conv_over_N_range": [float(gec_arr.min()), float(np.median(gec_arr)), float(gec_arr.max())],
                    "hN_l4_over_N_range": [float(gl4_arr.min()), float(np.median(gl4_arr)), float(gl4_arr.max())],
                },
                "dichotomy_sample_table": sample_table,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
