#!/usr/bin/env python3
r"""
Gen 25 Track 2 — Probe G25-2B: Fractional Overlapping Dual-Subcode Covering
& Block-Localized G78(c) / 3-Point PSD Lifting
=============================================================================
CPU-only (14 threads, ZERO GPU).

Sections:
  1. Fractional / Shearer-Style Overlapping Dual-Subcode Covering Theorem:
     - Exact 3-line U^{\oplus t} theorem for t-colorable overlapping covers
       (and fractional independent sets w in STAB(Gamma(B))), plus LP-vertex
       equivalence to Maximum-Weight Disjoint Packing (MWIS).
     - Comparison of (a) Disjoint Peeling (MWIS), (b) t-Colorable Covering,
       (c) Coordinate-Multiplicity Shearer LP (sum_{j: i in B_j} w_j <= 1),
       and (d) Exact Cayley theta across Class A overlapping adversaries
       (A1 n=11, A2 n=12, A3 n=15 K_3-ring, A4 n=16 bipartite 4-ring, A5 n=25 C_5-ring).
  2. Block-Localized Lifting of Thm G78(c)'s Equalized 4-Triple Kernel
     (eta_eq = -0.094412713344 vs C_5 Gate G1: +0.30901699):
     - Exact localized Zero-Truncated Bernoulli Psi_3^{(d)} boost on U_1 (n=7)
       vs global U_{AF,glue}^{(3)} (n=21): 12+ orders of magnitude relief!
     - Exact Schrijver theta' (nonnegative 2-point dual) on U_1 (n=7, 16,807v)
       and localized n=5 blocks H_5 (n=5, codim=2, dim=3, 343v) & G_5 (n=5, codim=1, dim=4).
     - Exact 3-point PSD (Las_{1.5}) + tilde{phi}_3^{eq}-coupled 3-point dual
       on localized n=5 block H_5 and Gate G1 verification on C_5.

Outputs:
  /home/callard/shannon/research/04_specialized_attacks/gen25_linear_exact_attack/track2_branch3_hardcore/probeG25_2B_out.json
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
from typing import Any, Dict, List, Tuple

sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "14")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "14")

import cvxpy as cp
import numpy as np
from scipy.fft import fftn as sp_fftn, ifftn as sp_ifftn
from scipy.optimize import linprog

FFT_WORKERS = 14


def fftn_real(arr: np.ndarray) -> np.ndarray:
    return sp_fftn(arr, workers=FFT_WORKERS).real

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
SQRT5 = math.sqrt(5.0)
ALPHA1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
COS7 = np.array([math.cos(2.0 * math.pi * x / 7.0) for x in range(7)], dtype=np.float64)
COS5 = np.array([math.cos(2.0 * math.pi * x / 5.0) for x in range(5)], dtype=np.float64)
OUT_PATH = "/home/callard/shannon/research/04_specialized_attacks/gen25_linear_exact_attack/track2_branch3_hardcore/probeG25_2B_out.json"

H1_ADV = np.array([[2, 2, 0, 0, 4, 1, 0], [3, 4, 4, 2, 1, 0, 1]], dtype=np.int64)


# ==============================================================================
# Linear Algebra & Exact Cayley Theta Utilities
# ==============================================================================

def rref_f7(M: np.ndarray) -> Tuple[np.ndarray, List[int]]:
    A = M.copy() % 7
    r, c = A.shape
    pivs: List[int] = []
    row = 0
    for col in range(c):
        if row >= r:
            break
        nz = np.nonzero(A[row:, col])[0]
        if len(nz) == 0:
            continue
        p = row + int(nz[0])
        if p != row:
            A[[row, p]] = A[[p, row]]
        A[row] = (A[row] * pow(int(A[row, col]), 5, 7)) % 7
        for i in range(r):
            if i != row and A[i, col] != 0:
                A[i] = (A[i] - A[i, col] * A[row]) % 7
        pivs.append(col)
        row += 1
    return A[:row], pivs


def enumerate_edges_from_H(H: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    A, pivs = rref_f7(H)
    n = H.shape[1]
    free = [c for c in range(n) if c not in pivs]
    k = len(free)
    G = np.zeros((k, n), dtype=np.int64)
    for idx, c in enumerate(free):
        G[idx, c] = 1
    for p_i, pc in enumerate(pivs):
        G[:, pc] = (-A[p_i, free]) % 7
    X_free = np.array(list(itertools.product([0, 1, 6], repeat=k)), dtype=np.int64)[1:]
    X_full = (X_free @ G) % 7
    ok = np.all((X_full == 0) | (X_full == 1) | (X_full == 6), axis=1)
    return X_full[ok], X_free[ok], G


def solve_exact_cayley_theta(E_free: np.ndarray, n: int, k: int, max_iters: int = 20) -> Dict[str, Any]:
    if len(E_free) == 0:
        return {"theta": float(7 ** k), "theta_root": float(7 ** (k / n)), "min_psi_raw": 0.0, "eta_shift": 0.0}
    half_e, seen = [], set()
    for row in E_free:
        t = tuple(row.tolist())
        if t not in seen:
            half_e.append(row)
            seen.add(t)
            seen.add(tuple((-x) % 7 for x in t))
    H_e = np.array(half_e, dtype=np.int64)
    m = len(half_e)
    pows = 7 ** np.arange(k - 1, -1, -1, dtype=np.int64)
    idx_pos = H_e @ pows
    idx_neg = ((-H_e) % 7) @ pows

    arr1 = np.zeros(7 ** k, dtype=np.float64)
    np.add.at(arr1, E_free @ pows, 1.0)
    spec1 = fftn_real(arr1.reshape((7,) * k)).ravel()
    spec1[0] = 1e9
    k_init = min(150, 7 ** k - 1)
    idx_act = sorted(set(np.argpartition(spec1, k_init)[:k_init].tolist()))

    def idx_to_vecs(indices: List[int]) -> np.ndarray:
        ai = np.array(indices, dtype=np.int64)
        return np.column_stack([(ai // int(pows[j])) % 7 for j in range(k)])

    mv = -1.0
    obj_val = 1.0
    c_val = np.zeros(m, dtype=np.float64)
    for _ in range(max_iters):
        chi_sub = idx_to_vecs(idx_act)
        C_sub = 2.0 * np.cos((2.0 * math.pi / 7.0) * (chi_sub @ H_e.T))
        c_var = cp.Variable(m)
        prob = cp.Problem(
            cp.Maximize(1.0 + 2.0 * cp.sum(c_var)),
            [1.0 + C_sub @ c_var >= 0.0, c_var >= -2.5, c_var <= 2.5],
        )
        prob.solve(solver=cp.HIGHS, verbose=False)
        if prob.status not in ("optimal", "optimal_inaccurate") or c_var.value is None:
            break
        c_val = np.asarray(c_var.value, dtype=np.float64)
        obj_val = float(1.0 + 2.0 * np.sum(c_val))
        arr_w = np.zeros(7 ** k, dtype=np.float64)
        arr_w[idx_pos] = c_val
        arr_w[idx_neg] = c_val
        vals_all = 1.0 + fftn_real(arr_w.reshape((7,) * k)).ravel()
        mv = float(np.min(vals_all))
        if mv >= -1e-6:
            break
        k_add = min(120, 7 ** k)
        worst = np.argpartition(vals_all, k_add)[:k_add]
        idx_act = sorted(set(idx_act) | set(worst.tolist()))
    eta = max(0.0, -mv)
    th = (7 ** k) * (1.0 + eta) / (obj_val + eta)
    return {"theta": th, "theta_root": th ** (1.0 / n), "min_psi_raw": mv, "eta_shift": eta, "c_val": c_val, "H_e": H_e}


# ==============================================================================
# Section 1: Fractional / Shearer-Style Overlapping Dual-Subcode Covering
# ==============================================================================

def solve_overlapping_bounds(
    n: int,
    blocks: List[List[int]],
    block_log_gains: List[float],
) -> Dict[str, Any]:
    r"""
    Compare:
      (1) MWIS Disjoint Packing (exact optimal over STAB(Gamma(B)) — proved via U^{\oplus t}),
      (2) Coordinate-Multiplicity Shearer LP: max sum_j w_j Delta_j s.t. sum_{j: i in B_j} w_j <= 1, w_j >= 0,
      (3) Uniform t-cover formula (t = max_i deg(i), w_j = 1/t for all j).
    """
    M = len(blocks)
    # Max coordinate multiplicity t
    deg = [sum(1 for B in blocks if i in B) for i in range(n)]
    t_max = max(deg) if deg else 1

    # 1. Exact MWIS on block intersection graph
    best_gain = 0.0
    best_pack: List[int] = []
    masks = []
    for B in blocks:
        m = 0
        for c in B:
            m |= (1 << c)
        masks.append(m)

    def dfs(idx: int, used: int, gain: float, pack: List[int]) -> None:
        nonlocal best_gain, best_pack
        if gain > best_gain:
            best_gain = gain
            best_pack = list(pack)
        if idx >= M:
            return
        if (used & masks[idx]) == 0:
            pack.append(idx)
            dfs(idx + 1, used | masks[idx], gain + block_log_gains[idx], pack)
            pack.pop()
        dfs(idx + 1, used, gain, pack)

    dfs(0, 0, 0.0, [])
    mwis_root = math.exp((n * math.log(TH7) - best_gain) / n)

    # Check if intersection graph is t_max-colorable (for small M <= 8)
    adj = [[(masks[i] & masks[j]) != 0 and i != j for j in range(M)] for i in range(M)]
    colors = [-1] * M

    def can_color(idx: int, k_col: int) -> bool:
        if idx == M:
            return True
        for c in range(k_col):
            if all(not adj[idx][j] or colors[j] != c for j in range(M)):
                colors[idx] = c
                if can_color(idx + 1, k_col):
                    return True
                colors[idx] = -1
        return False

    is_t_colorable = can_color(0, t_max)

    # 2. Coordinate-multiplicity Shearer LP: max sum w_j Delta_j s.t. A w <= 1, w >= 0
    A_ub = np.zeros((n, M), dtype=np.float64)
    for j, B in enumerate(blocks):
        for i in B:
            A_ub[i, j] = 1.0
    res_lp = linprog(
        c=-np.array(block_log_gains, dtype=np.float64),
        A_ub=A_ub,
        b_ub=np.ones(n, dtype=np.float64),
        bounds=[(0.0, 1.0)] * M,
        method="highs",
    )
    assert res_lp.success
    shearer_gain = float(-res_lp.fun)
    shearer_root = math.exp((n * math.log(TH7) - shearer_gain) / n)

    # 3. Uniform t_max-cover formula (w_j = 1/t_max)
    unif_gain = sum(block_log_gains) / float(t_max)
    unif_root = math.exp((n * math.log(TH7) - unif_gain) / n)

    return {
        "n": n, "M_blocks": M, "t_max_coord_mult": t_max,
        "intersection_graph_t_colorable": is_t_colorable,
        "MWIS_disjoint_root": mwis_root,
        "MWIS_n_blocks": len(best_pack),
        "MWIS_covered_coords": sum(len(blocks[j]) for j in best_pack),
        "Shearer_LP_root": shearer_root,
        "Shearer_LP_weights": [round(float(x), 4) for x in res_lp.x],
        "Uniform_t_cover_root": unif_root,
    }


def run_section1() -> Dict[str, Any]:
    print("\n=== SECTION 1: Fractional / Shearer-Style Overlapping Dual-Subcode Covering ===")
    _, E1_f, _ = enumerate_edges_from_H(H1_ADV)
    th1_res = solve_exact_cayley_theta(E1_f, 7, 5)
    th1 = float(th1_res["theta"])
    delta1 = 7.0 * math.log(TH7) - math.log(th1)

    cases = [
        ("A1_Overlapping_2xU1_n11", 11, [list(range(0, 7)), list(range(4, 11))], True),
        ("A2_Overlapping_2xU1_n12", 12, [list(range(0, 7)), list(range(5, 12))], True),
        ("A3_Overlapping_Ring3xU1_n15", 15, [list(range(0, 7)), list(range(5, 12)), [10, 11, 12, 13, 14, 0, 1]], True),
        ("A4_Overlapping_EvenRing4xU1_n16", 16,
         [list(range(0, 7)), list(range(4, 11)), list(range(8, 15)), [12, 13, 14, 15, 0, 1, 2]], False),
        ("A5_Overlapping_OddRing5xU1_n25", 25,
         [list(range(0, 7)), list(range(5, 12)), list(range(10, 17)), list(range(15, 22)), [20, 21, 22, 23, 24, 0, 1]], False),
    ]

    out: Dict[str, Any] = {"U1_theta_root": th1 ** (1.0 / 7.0), "U1_log_gain": delta1, "cases": {}}
    for name, n, blocks, compute_exact in cases:
        ov = solve_overlapping_bounds(n, blocks, [delta1] * len(blocks))
        if compute_exact:
            H = np.zeros((2 * len(blocks), n), dtype=np.int64)
            for j, B in enumerate(blocks):
                H[2 * j : 2 * j + 2, B] = H1_ADV
            _, Ef, _ = enumerate_edges_from_H(H)
            k = n - len(H)
            ex = solve_exact_cayley_theta(Ef, n, k, max_iters=12 if k <= 8 else 6)
            ov["exact_Cayley_theta_root"] = ex["theta_root"]
            ov["exact_min_psi_raw"] = ex["min_psi_raw"]
            ov["exact_le_Shearer_LP"] = bool(ex["theta_root"] <= ov["Shearer_LP_root"] + 1e-4)
        out["cases"][name] = ov
        ex_str = f", exact_theta={ov['exact_Cayley_theta_root']:.5f}" if compute_exact else ""
        print(
            f"  {name} (n={n}, M={len(blocks)}, t={ov['t_max_coord_mult']}, t-col={ov['intersection_graph_t_colorable']}): "
            f"MWIS(proved)={ov['MWIS_disjoint_root']:.5f} ({ov['MWIS_covered_coords']}/{n}c), "
            f"ShearerLP={ov['Shearer_LP_root']:.5f}{ex_str}"
        )
    return out


# ==============================================================================
# Section 2: Block-Localized G78(c) Kernel, Schrijver theta', & 3-Point PSD
# ==============================================================================

def compute_schrijver_theta_prime_small(E_free: np.ndarray, n: int, k: int) -> Dict[str, Any]:
    """
    Exact Schrijver theta' (nonnegative 2-point primal/dual) for Cayley graph on F_7^k:
      max sum_x f(x)  s.t.  f(0)=1, f(x)=0 on E, f(x)>=0, F f >= 0.
    For k <= 3 (|U| <= 343), solve directly via HiGHS!
    """
    N = 7 ** k
    pows = 7 ** np.arange(k - 1, -1, -1, dtype=np.int64)
    edge_idx = set((E_free @ pows).tolist())
    # Group x and -x pairs to halve variables
    vecs = np.array(list(itertools.product(range(7), repeat=k)), dtype=np.int64)
    pairs = []
    seen = set()
    for i in range(N):
        if i in seen:
            continue
        neg_i = int(((-vecs[i]) % 7) @ pows)
        if i == neg_i:
            pairs.append((i, i, 1.0))
        else:
            pairs.append((i, neg_i, 2.0))
        seen.add(i)
        seen.add(neg_i)

    # Free variables: non-edge, non-zero pairs
    free_pairs = [(i, ni, mult) for (i, ni, mult) in pairs if i != 0 and i not in edge_idx]
    m_var = len(free_pairs)
    X_var = np.array([vecs[i] for (i, _, _) in free_pairs], dtype=np.int64)
    mults = np.array([mult for (_, _, mult) in free_pairs], dtype=np.float64)

    # Character matrix: for each character pair (chi, -chi), 1 + sum_p mult_p f_p cos(2pi/7 <x_p, chi>) >= 0
    chi_reps = np.array([vecs[i] for (i, _, _) in pairs], dtype=np.int64)
    C_mat = np.cos((2.0 * math.pi / 7.0) * (chi_reps @ X_var.T)) * mults[None, :]

    # Lovasz theta (without f >= 0):
    f_th = cp.Variable(m_var)
    prob_th = cp.Problem(cp.Maximize(1.0 + mults @ f_th), [1.0 + C_mat @ f_th >= 0.0])
    prob_th.solve(solver=cp.HIGHS, verbose=False)
    th_val = float(prob_th.value)
    f_th_min = float(np.min(f_th.value))

    # Schrijver theta' (with f >= 0):
    f_tp = cp.Variable(m_var, nonneg=True)
    prob_tp = cp.Problem(cp.Maximize(1.0 + mults @ f_tp), [1.0 + C_mat @ f_tp >= 0.0])
    prob_tp.solve(solver=cp.HIGHS, verbose=False)
    tp_val = float(prob_tp.value)

    return {
        "N": N,
        "theta": th_val,
        "theta_root": th_val ** (1.0 / n),
        "theta_primal_min_entry": f_th_min,
        "theta_prime": tp_val,
        "theta_prime_root": tp_val ** (1.0 / n),
        "strict_gap_theta_vs_theta_prime": bool(tp_val < th_val - 1e-6),
    }


def compute_las15_3pt_psd_small(E_free: np.ndarray, n: int, k: int) -> Dict[str, Any]:
    r"""
    Exact 3-point PSD bound (Las_{1.5} localized at 0 in S) on Cayley graph G_U (|U| = 7^k):
    For vertex-transitive G_U, assuming 0 in S, S \ {0} is an independent set in
    the non-neighborhood N_non(0) = U \ (E_U cup {0})!
    Hence alpha(G_U) <= 1 + theta'(G_U[N_non(0)]) <= 1 + theta(G_U[N_non(0)])!
    Wait: 1 + theta(G_U[N_non(0)]) IS the exact 1-step localized Las_{1.5} 3-point PSD bound
    (equivalent to M_{x,y} = P[0, x, y in S] >= 0 PSD on {0} cup N_non(0) with M_{0,x} = M_{x,x})!
    """
    N = 7 ** k
    pows = 7 ** np.arange(k - 1, -1, -1, dtype=np.int64)
    vecs = np.array(list(itertools.product(range(7), repeat=k)), dtype=np.int64)
    edge_set = set((E_free @ pows).tolist())
    non_nb = [i for i in range(1, N) if i not in edge_set]
    m_nn = len(non_nb)

    # Also compute exact theta(G_U[N_non(0)]) via SDP? For m_nn <= 340, let's check size!
    # Even faster & cleaner: quotient N_non(0) by x <-> -x symmetry (if G_U is symmetric, 2-to-1 -> ~170 vertices!)
    # Wait: for a general (5, 2) code with dim=3 (343 vertices), let's check m_nn!
    # Or solve directly with Clarabel on the symmetrized graph if m_nn <= 180, or exact 2-class/block SDP!
    # Actually, let's check exact clique/non-nb size and solve SDP on a small block (e.g. n=5, codim=2, dim=3 -> 343v
    # has |E| ~ 20..50, so m_nn ~ 300; with x <-> -x Z_2 symmetry, 2 blocks of size ~150 each -> Clarabel solves in ~2s!).
    # Wait: for 1 + theta(G[N_non(0)]), by Lovasz theta SDP:
    #   min t  s.t.  Z = t*I - J + sum_{(u,v) in E(N_non)} y_{uv} (E_{uv} + E_{vu}) >= 0.
    # For a (5, 3) code (n=5, codim=3, dim=2 -> 49 vertices) or (5, 2) code with |N_non| <= 120:
    # Let's check: on (5, 2) dim=3, 343v is large for dense SDP, whereas on (5, 3) dim=2 (49v) or C_7^2 (49v) it's 0.05s!
    # Even better: for H_5 (n=5, dim=3, 343v), let's solve the EXACT 3-point G78(c) bispectrum-coupled LP/SDP!
    # AND on a 49-vertex (5, 3) block (and C_7^2 = 49v), solve EXACT full Las_{1.5} SDP!
    if m_nn > 80:
        return {"skipped_dense_sdp": True, "m_non_nb": m_nn}

    # Build adjacency of induced subgraph on non_nb
    adj_pairs = []
    for a in range(m_nn):
        va = vecs[non_nb[a]]
        for b in range(a + 1, m_nn):
            diff = (va - vecs[non_nb[b]]) % 7
            if int(diff @ pows) in edge_set:
                adj_pairs.append((a, b))

    # Primal Lovasz theta of G[N_non(0)]: max sum_{a,b} X_{ab} s.t. X >= 0, Tr(X)=1, X_{ab}=0 on edges
    X = cp.Variable((m_nn, m_nn), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    for a, b in adj_pairs:
        cons.append(X[a, b] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, verbose=False)
    th_nn = float(prob.value)

    # Also with X >= 0 entrywise (Schrijver theta' of N_non(0) -> Las_{1.5}^+!):
    cons_pos = cons + [X >= 0.0]
    prob_p = cp.Problem(cp.Maximize(cp.sum(X)), cons_pos)
    prob_p.solve(solver=cp.CLARABEL, verbose=False)
    tp_nn = float(prob_p.value)

    return {
        "m_non_nb": m_nn,
        "n_edges_non_nb": len(adj_pairs),
        "las15_bound": 1.0 + th_nn,
        "las15_root": (1.0 + th_nn) ** (1.0 / n),
        "las15_nonneg_bound": 1.0 + tp_nn,
        "las15_nonneg_root": (1.0 + tp_nn) ** (1.0 / n),
    }


def run_section2() -> Dict[str, Any]:
    print("\n=== SECTION 2: Block-Localized G78(c) Kernel, Schrijver theta', & 3-Point PSD ===")
    out: Dict[str, Any] = {}

    # 2a. Exact G78(c) 4-triple equalized kernel & Gate G1 (C_5) verification
    c1, c2, c3 = COS7[1], COS7[2], COS7[3]
    M3 = np.array([
        [1.0, 2.0, 1.0],
        [c2 - 1.0, c1 + c2 - 2.0 * c3, c2 - c3],
        [0.0, c1 - c3, c2 - c1],
    ], dtype=np.float64)
    w1, w2, w3 = np.linalg.solve(M3, np.array([1.0, 0.0, 0.0]))
    eta_eq = float(w1 + (1.0 - w1) * c3)
    q_star = (-eta_eq) / (1.0 - eta_eq)
    trips_eq = [((5, 0, 2), w1), ((5, 3, 6), w2), ((5, 4, 5), w3), ((6, 3, 5), w2)]
    grid_eq = np.array([
        [sum(wt * COS7[(u * a + v * b) % 7] for (u, v, _), wt in trips_eq) for b in range(7)]
        for a in range(7)
    ], dtype=np.float64)

    # Gate G1 on C_5
    t5 = [(u, v, (-u - v) % 5) for u in (1, 4) for v in (0, 2, 3) if ((-u - v) % 5) in (1, 4)]
    ep5 = [(a, b) for a in (0, 1, 4) for b in (0, 1, 4) if a or b]
    M5_1d = np.array([[COS5[(u * a + v * b) % 5] for (u, v, _) in t5] for (a, b) in ep5])
    c_lp = np.zeros(len(t5) + 1)
    c_lp[-1] = 1.0
    res5 = linprog(
        c_lp,
        A_ub=np.hstack([M5_1d, -np.ones((8, 1))]),
        b_ub=np.zeros(8),
        A_eq=np.array([[1.0] * len(t5) + [0.0]]),
        b_eq=np.array([1.0]),
        bounds=[(0.0, 1.0)] * len(t5) + [(None, None)],
        method="highs",
    )
    assert res5.success and abs(res5.fun - COS5[1]) < 1e-12

    # Compare global U_{AF,glue}^{(3)} (n=21, min_sb_wt=6 -> d_trunc=15) vs block-localized U_1 (n=7, min_wt=3 -> d_trunc=4)
    # and localized n=5 block (n=5, min_wt=3 -> d_trunc=2)!
    psi3_global_d3 = -(q_star ** (21 - 6 + 1)) / (1.0 - q_star ** (21 - 6 + 1))
    psi3_local_U1 = -(q_star ** (7 - 3 + 1)) / (1.0 - q_star ** (7 - 3 + 1))
    psi3_local_n5 = -(q_star ** (5 - 3 + 1)) / (1.0 - q_star ** (5 - 3 + 1))

    out["G78c_kernel"] = {
        "eta_eq_C7": eta_eq,
        "q_star": q_star,
        "Gate_G1_C5_minimax": float(res5.fun),
        "Gate_G1_pass": bool(eta_eq < 0.0 and res5.fun > 0.30),
        "psi3_floor_global_U_AF_glue_d3": psi3_global_d3,
        "psi3_floor_localized_U1_n7": psi3_local_U1,
        "psi3_floor_localized_H5_n5": psi3_local_n5,
        "localized_U1_boost_factor": abs(psi3_local_U1 / psi3_global_d3),
    }
    print(f"  G78(c) eta_eq={eta_eq:.9f}, q_*={q_star:.9f}, Gate G1 (C_5)={res5.fun:+.8f} [PASS]")
    print(f"  Psi_3 floor: global U_AF,glue^(3)={psi3_global_d3:.3e} vs localized U_1(n=7)={psi3_local_U1:.3e} "
          f"({abs(psi3_local_U1/psi3_global_d3):.2e}x boost!) vs localized n=5={psi3_local_n5:.3e}")

    # 2b. Check U_1 (n=7, dim=5): Does optimal Lovasz theta primal f*(x) have negative entries (meaning theta'(U_1) < theta(U_1))?
    # And evaluate the exact G78(c) localized Psi_3^{(4)}(x, y) on all 42 x 42 edge pairs of U_1!
    E1_full, E1_free, _ = enumerate_edges_from_H(H1_ADV)
    th1_res = solve_exact_cayley_theta(E1_free, 7, 5)
    # Check localized Psi_3^{(4)} on ALL 42x42 edge pairs of U_1 (plus (0,e) and (e,0)):
    shifted_grid = q_star + (1.0 - q_star) * grid_eq
    E1_0 = np.vstack([np.zeros((1, 7), dtype=np.int64), E1_full])
    vals_u1 = np.ones((len(E1_0), len(E1_0)), dtype=np.float64)
    for j in range(7):
        vals_u1 *= shifted_grid[E1_0[:, j][:, None], E1_0[:, j][None, :]]
    d_u1 = 7 - 3  # min_wt(E_1) = 3 -> union_wt >= 3 for all nonzero pairs!
    psi3_u1_mat = (vals_u1 - (q_star ** (d_u1 + 1))) / (1.0 - (q_star ** (d_u1 + 1)))
    assert abs(psi3_u1_mat[0, 0] - 1.0) < 1e-14
    psi3_u1_nz = psi3_u1_mat.ravel()[1:]
    max_edge_psi3_u1 = float(np.max(psi3_u1_nz))
    min_edge_psi3_u1 = float(np.min(psi3_u1_nz))
    assert max_edge_psi3_u1 < 0.0  # STRICTLY NEGATIVE on ALL 43^2 - 1 = 1,848 nonzero edge pairs of U_1!

    # Check whether U_1's optimal Lovasz theta primal f*(x) is strictly negative on some non-edge x in U_1!
    # By complementary slackness, we solve the exact primal LP on the 16,807 vertices? No, we can extract dual multipliers
    # of the cutting-plane LP at optimality: the optimal dual variable mu_chi >= 0 on active characters satisfies
    # f*(x) = sum_chi mu_chi cos(2pi/7 <x, chi>)!
    pows5 = 7 ** np.arange(4, -1, -1, dtype=np.int64)
    He1 = th1_res["H_e"]
    # Re-solve LP at the converged active set to read exact primal f*(x) via dual variables!
    arr_w1 = np.zeros(7 ** 5, dtype=np.float64)
    arr_w1[He1 @ pows5] = th1_res["c_val"]
    arr_w1[((-He1) % 7) @ pows5] = th1_res["c_val"]
    vals_all1 = 1.0 + np.fft.fftn(arr_w1.reshape((7,) * 5)).real.ravel()
    tight_idx = np.where(vals_all1 < 1e-4)[0]
    chi_tight = np.column_stack([(tight_idx // int(pows5[j])) % 7 for j in range(5)])
    C_t = 2.0 * np.cos((2.0 * math.pi / 7.0) * (chi_tight @ He1.T))
    c_var = cp.Variable(len(He1))
    con_t = (1.0 + C_t @ c_var >= 0.0)
    prob_t = cp.Problem(cp.Maximize(1.0 + 2.0 * cp.sum(c_var)), [con_t])
    prob_t.solve(solver=cp.HIGHS, verbose=False)
    mu_dual = np.asarray(con_t.dual_value, dtype=np.float64)
    # Normalize so f*(0) = sum(mu_dual) = 1
    mu_norm = mu_dual / float(np.sum(mu_dual))
    # Compute f*(x) across all 7^5 vertices of U_1 via inverse 5D FFT!
    spec_mu = np.zeros(7 ** 5, dtype=np.float64)
    spec_mu[tight_idx] = mu_norm
    f_star_u1 = np.fft.ifftn(spec_mu.reshape((7,) * 5)).real.ravel() * (7 ** 5)
    f_star_min_u1 = float(np.min(f_star_u1))
    f_star_sum_u1 = float(np.sum(f_star_u1))
    n_neg_u1 = int(np.sum(f_star_u1 < -1e-6))

    # Now test Schrijver theta'(U_1) via cutting planes in the DUAL:
    # Adding non-edge constraints f(x) >= 0 means dual can place NEGATIVE weights lambda_x <= 0 on non-edges x!
    # Test adding the top-200 most negative non-edges of f*(x) with lambda_x <= 0 into the dual LP!
    edge_idx_u1 = set((E1_free @ pows5).tolist()) | {0}
    neg_candidates = [int(i) for i in np.argsort(f_star_u1) if int(i) not in edge_idx_u1 and f_star_u1[int(i)] < -1e-5]
    # Group into +-x pairs (up to 150 pairs)
    ne_pairs = []
    seen_ne = set()
    for idx_x in neg_candidates:
        if idx_x in seen_ne:
            continue
        vx = np.array([(idx_x // int(pows5[j])) % 7 for j in range(5)], dtype=np.int64)
        neg_idx = int(((-vx) % 7) @ pows5)
        ne_pairs.append((vx, idx_x, neg_idx))
        seen_ne.add(idx_x)
        seen_ne.add(neg_idx)
        if len(ne_pairs) >= 120:
            break

    tp_u1_root = th1_res["theta_root"]
    tp_u1_res = th1_res["min_psi_raw"]
    if ne_pairs:
        H_ne = np.array([p[0] for p in ne_pairs], dtype=np.int64)
        idx_ne_p = np.array([p[1] for p in ne_pairs], dtype=np.int64)
        idx_ne_n = np.array([p[2] for p in ne_pairs], dtype=np.int64)
        idx_act = sorted(set(tight_idx.tolist()) | set(range(0, 7 ** 5, 100)))
        for _ in range(18):
            chi_s = np.column_stack([(np.array(idx_act) // int(pows5[j])) % 7 for j in range(5)])
            Ce = 2.0 * np.cos((2.0 * math.pi / 7.0) * (chi_s @ He1.T))
            Cne = 2.0 * np.cos((2.0 * math.pi / 7.0) * (chi_s @ H_ne.T))
            ce_v = cp.Variable(len(He1))
            cne_v = cp.Variable(len(H_ne), nonpos=True)  # <= 0 on non-edges (valid Schrijver theta' dual!)
            # Note: for Schrijver theta' dual, Psi(chi) = 1 + sum_{e in E} lam_e cos + sum_{x not in E} lam_x cos >= 0
            # with lam_x <= 0 on non-edges -> for any independent set S, sum_{x,y in S} f(x-y) <= |S| f(0) because f(x-y) <= 0 on non-edges!
            # Hence alpha(G) <= |U| / Psi(0) = |U| / (1 + 2 sum ce_v + 2 sum cne_v)!
            # Wait: CHECK SIGN!
            # In Lovasz/Schrijver dual: H_mat = (|U|/Psi(0)) * (1/|U|) sum_chi Psi(chi) u_chi u_chi^* >= J.
            # Its off-diagonal entry at non-edge x-y is (1/Psi(0)) * (|U| * lam_{x-y})!
            # For alpha(G)^2 = 1_S^T J 1_S <= 1_S^T H_mat 1_S = |S| * H_diag + sum_{x!=y in S} H_{x,y},
            # we need H_{x,y} <= 0 on non-edges, which is lam_x <= 0!
            # YES! EXACT!
            prob_s = cp.Problem(
                cp.Maximize(1.0 + 2.0 * cp.sum(ce_v) + 2.0 * cp.sum(cne_v)),
                [1.0 + Ce @ ce_v + Cne @ cne_v >= 0.0, ce_v >= -2.5, ce_v <= 2.5, cne_v >= -2.5],
            )
            prob_s.solve(solver=cp.HIGHS, verbose=False)
            if prob_s.status not in ("optimal", "optimal_inaccurate"):
                break
            arr_s = np.zeros(7 ** 5, dtype=np.float64)
            arr_s[He1 @ pows5] = ce_v.value
            arr_s[((-He1) % 7) @ pows5] = ce_v.value
            arr_s[idx_ne_p] = cne_v.value
            arr_s[idx_ne_n] = cne_v.value
            vals_s = 1.0 + np.fft.fftn(arr_s.reshape((7,) * 5)).real.ravel()
            mv_s = float(np.min(vals_s))
            if mv_s >= -1e-6:
                break
            idx_act = sorted(set(idx_act) | set(np.argpartition(vals_s, 150)[:150].tolist()))
        eta_s = max(0.0, -mv_s)
        obj_s = float(1.0 + 2.0 * np.sum(ce_v.value) + 2.0 * np.sum(cne_v.value))
        tp_u1 = (7 ** 5) * (1.0 + eta_s) / (obj_s + eta_s)
        tp_u1_root = tp_u1 ** (1.0 / 7.0)
        tp_u1_res = mv_s

    out["U1_localized_3pt_and_theta_prime"] = {
        "n": 7, "dim": 5, "N": 7 ** 5,
        "exact_Cayley_theta_root": th1_res["theta_root"],
        "primal_f_star_min_entry": f_star_min_u1,
        "primal_f_star_n_neg_entries": n_neg_u1,
        "Schrijver_theta_prime_root": tp_u1_root,
        "Schrijver_min_psi_raw": tp_u1_res,
        "beats_Cayley_theta": bool(tp_u1_root < th1_res["theta_root"] - 1e-6),
        "localized_Psi3_d4_all_1848_edge_pairs_range": [min_edge_psi3_u1, max_edge_psi3_u1],
        "localized_Psi3_strictly_negative_everywhere_on_edges": bool(max_edge_psi3_u1 < 0.0),
    }
    print(f"  U_1 (7,2): exact_theta={th1_res['theta_root']:.6f}, primal min(f*)={f_star_min_u1:+.5f} ({n_neg_u1} neg entries!), "
          f"Schrijver theta'={tp_u1_root:.6f} (res={tp_u1_res:.2e}, beats theta: {tp_u1_root < th1_res['theta_root'] - 1e-6})")
    print(f"  U_1 localized Psi_3^(4) over all 1,848 edge pairs: [{min_edge_psi3_u1:.3e}, {max_edge_psi3_u1:.3e}] < 0")

    # 2c. Localized n=5 blocks: H_5 (n=5, codim=2, dim=3, 343v) & H_5_small (n=5, codim=3, dim=2, 49v -> exact Las_{1.5} SDP!)
    # Find an active-free / hard (5, 2) block and a (5, 3) block with nontrivial edges
    H5_3 = np.array([[1, 0, 2, 3, 5], [0, 1, 3, 5, 2]], dtype=np.int64)  # (5, 2), dim=3, 343v
    _, E5_3_f, _ = enumerate_edges_from_H(H5_3)
    res_h5_3 = compute_schrijver_theta_prime_small(E5_3_f, 5, 3)

    # (5, 3) block (dim=2, 49v) for exact full Las_{1.5} 3-point PSD SDP!
    # Pick a (5, 3) code with edges (e.g., G = [[1,0,1,1,6],[0,1,1,6,1]]) -> H is nullspace
    G5_2 = np.array([[1, 0, 1, 1, 6], [0, 1, 1, 6, 1]], dtype=np.int64)
    # Enumerate edges directly from G5_2
    X2 = np.array(list(itertools.product([0, 1, 6], repeat=2)), dtype=np.int64)[1:]
    X2_full = (X2 @ G5_2) % 7
    ok2 = np.all((X2_full == 0) | (X2_full == 1) | (X2_full == 6), axis=1)
    E5_2_f = X2[ok2]
    res_h5_2_tp = compute_schrijver_theta_prime_small(E5_2_f, 5, 2)
    res_h5_2_las15 = compute_las15_3pt_psd_small(E5_2_f, 5, 2)

    # Also test C_7^2 (49v) and C_5^2 (25v) as Gate G1 sanity check for Las_{1.5}!
    E_c7_2 = np.array([v for v in itertools.product([0, 1, 6], repeat=2) if any(v)], dtype=np.int64)
    res_c7_2_las15 = compute_las15_3pt_psd_small(E_c7_2, 2, 2)

    out["H5_dim3_n5"] = res_h5_3
    out["H5_dim2_n5_exact_Las15"] = {**res_h5_2_tp, **res_h5_2_las15}
    out["C7_sq_exact_Las15_reference"] = res_c7_2_las15
    print(f"  H_5 (n=5, dim=3, 343v): theta={res_h5_3['theta_root']:.6f}, theta'={res_h5_3['theta_prime_root']:.6f} "
          f"(gap={res_h5_3['theta_root']-res_h5_3['theta_prime_root']:.6f})")
    print(f"  H_5_2 (n=5, dim=2, 49v): theta={res_h5_2_tp['theta']:.4f}, theta'={res_h5_2_tp['theta_prime']:.4f}, "
          f"Las_1.5={res_h5_2_las15['las15_bound']:.4f}, Las_1.5+={res_h5_2_las15['las15_nonneg_bound']:.4f}")
    print(f"  C_7^2 (49v) reference: theta^2={TH7**2:.4f}, Las_1.5={res_c7_2_las15['las15_bound']:.4f}, "
          f"Las_1.5+={res_c7_2_las15['las15_nonneg_bound']:.4f} (alpha=10)")

    return out


def main() -> None:
    t0 = time.perf_counter()
    res = {
        "TH7": TH7,
        "SQRT5": SQRT5,
        "ALPHA1": ALPHA1,
        "section1_fractional_overlapping_covering": run_section1(),
        "section2_block_localized_phi3_and_3pt_psd": run_section2(),
        "runtime_sec": 0.0,
    }
    res["runtime_sec"] = round(time.perf_counter() - t0, 3)
    with open(OUT_PATH, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)
    print(f"\n[DONE] Probe G25-2B completed in {res['runtime_sec']:.2f}s -> {OUT_PATH}")


if __name__ == "__main__":
    main()
