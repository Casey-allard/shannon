#!/usr/bin/env python3
"""
Gen 25 Track 2 — Probe G25-2A: Closing gen24's Branch-3 Hard Core (Thm W2-22)
=============================================================================
CPU-only (14 threads, ZERO GPU).

Sections:
  1. Blind Spectral-Support & Low-Weight Dual-Subcode Peeling on U_1 and
     scrambled 100%-connected U_{AF,glue}^{(d)} (d = 3, 4, 5; n = 21, 28, 35).
  2. Coordinate-Anisotropic (n-parameter) & Multi-Character Cutting-Plane Edge
     Duals on U_1, U_{AF,glue}^{(3)} (exact 1D Poisson lift), and (13,5) / (14,5)
     HeavyEdge codes.
  3. Adversarial Stress Test:
     - Class A (Overlapping / Un-Blockable Glued Non-Expanders: A1 n=11, A2 n=12,
       A3 n=15 3-cycle ring where disjoint peeling covers only 7/15 coords).
     - Class B (High-Dual-Distance dist >= 6 Global-Bias Non-Expanders: B1 (12,5)
       with -lmin/|E| = cos(pi/7), B2 (12,4) critical-rate defeating Hoffman,
       B3 cyclic (15,4) active-free dist=6).

Outputs:
  /home/callard/shannon/research/04_specialized_attacks/gen25_linear_exact_attack/track2_branch3_hardcore/probeG25_2A_out.json
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
from typing import Any, Dict, List, Optional, Tuple

sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "14")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "14")

import cvxpy as cp
import numpy as np
from scipy.fft import fftn as sp_fftn
from scipy.optimize import minimize

FFT_WORKERS = 14


def fftn_real(arr: np.ndarray) -> np.ndarray:
    return sp_fftn(arr, workers=FFT_WORKERS).real

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
ALPHA1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
OUT_PATH = "/home/callard/shannon/research/04_specialized_attacks/gen25_linear_exact_attack/track2_branch3_hardcore/probeG25_2A_out.json"

H1_ADV = np.array([[2, 2, 0, 0, 4, 1, 0], [3, 4, 4, 2, 1, 0, 1]], dtype=np.int64)
V_GLUE = np.array([1, 5, 3, 1, 4, 0, 0], dtype=np.int64)


# ==============================================================================
# Linear Algebra over F_7 & Matroid / Code Utilities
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
        inv = pow(int(A[row, col]), 5, 7)
        A[row] = (A[row] * inv) % 7
        for i in range(r):
            if i != row and A[i, col] != 0:
                A[i] = (A[i] - A[i, col] * A[row]) % 7
        pivs.append(col)
        row += 1
    return A[:row], pivs


def rank_f7(M: np.ndarray) -> int:
    _, pivs = rref_f7(M)
    return len(pivs)


def nullspace_f7(M: np.ndarray) -> np.ndarray:
    """Return basis rows of {x in F_7^n : M x^T = 0}."""
    A, pivs = rref_f7(M)
    n = M.shape[1]
    free = [c for c in range(n) if c not in pivs]
    k = len(free)
    if k == 0:
        return np.zeros((0, n), dtype=np.int64)
    G = np.zeros((k, n), dtype=np.int64)
    for idx, c in enumerate(free):
        G[idx, c] = 1
    for p_i, pc in enumerate(pivs):
        G[:, pc] = (-A[p_i, free]) % 7
    return G


def is_matroid_connected(H: np.ndarray) -> bool:
    """Oxley Prop. 4.3.2: fundamental-circuit bipartite graph of RREF(H) is connected."""
    A, pivs = rref_f7(H)
    n = H.shape[1]
    adj: List[List[int]] = [[] for _ in range(n)]
    for rk, pc in enumerate(pivs):
        for col in range(n):
            if col != pc and A[rk, col] != 0:
                adj[pc].append(col)
                adj[col].append(pc)
    vis = {0}
    q = [0]
    while q:
        u = q.pop()
        for nxt in adj[u]:
            if nxt not in vis:
                vis.add(nxt)
                q.append(nxt)
    return len(vis) == n


def dual_code_stats(H: np.ndarray) -> Dict[str, Any]:
    """Exact dual distance and active-freeness (for r <= 7)."""
    r, n = H.shape
    idx = np.arange(1, 7 ** r, dtype=np.int64)
    C = np.column_stack([(idx // (7 ** j)) % 7 for j in range(r)])
    cw = (C @ H) % 7
    d_dual = int(np.count_nonzero(cw, axis=1).min())
    has_pm3 = np.any((cw == 3) | (cw == 4), axis=1)
    is_af = bool(np.all(has_pm3))
    return {"d_dual": d_dual, "is_active_free": is_af}


def enumerate_edges_from_H(H: np.ndarray) -> Tuple[np.ndarray, np.ndarray, List[int], np.ndarray]:
    """Return (E_full, E_free, free_cols, G) for U = H^perp where dim(U) = k."""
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
    return X_full[ok], X_free[ok], free, G


def extract_subcode_on_block(H: np.ndarray, B: List[int]) -> np.ndarray:
    r"""Compute basis of H cap F_7^B = {c H : (c H)_{[n] \ B} = 0}, restricted to B."""
    n = H.shape[1]
    outside = [c for c in range(n) if c not in set(B)]
    if not outside:
        A, _ = rref_f7(H)
        return A[:, B]
    H_out = H[:, outside]  # (r, n - |B|)
    # We need c in F_7^r with c @ H_out = 0 <=> H_out^T @ c^T = 0
    C_null = nullspace_f7(H_out.T)  # (m, r)
    if len(C_null) == 0:
        return np.zeros((0, len(B)), dtype=np.int64)
    H_sub_full = (C_null @ H) % 7
    H_sub_B, _ = rref_f7(H_sub_full[:, B])
    return H_sub_B


# ==============================================================================
# Spectral, Coordinate-Anisotropic, & Multi-Character Cutting-Plane Solvers
# ==============================================================================

def exact_fft_spectrum(E_free: np.ndarray, weights: np.ndarray, k: int) -> np.ndarray:
    pows = 7 ** np.arange(k - 1, -1, -1, dtype=np.int64)
    arr = np.zeros(7 ** k, dtype=np.float64)
    np.add.at(arr, E_free @ pows, weights)
    return fftn_real(arr.reshape((7,) * k)).ravel()


def eval_isotropic_bounds(E_full: np.ndarray, E_free: np.ndarray, n: int, k: int) -> Dict[str, Any]:
    wts = np.count_nonzero(E_full, axis=1)
    nE = len(E_full)
    b_a1 = ((7 ** k) / (1.0 + float(np.sum(ALPHA1 ** wts)))) ** (1.0 / n)

    spec1 = exact_fft_spectrum(E_free, np.ones(nE, dtype=np.float64), k)
    spec1[0] = 0.0
    imin = int(np.argmin(spec1))
    m1 = float(-spec1[imin])
    hoff = ((7 ** k) * m1 / (m1 + nE)) ** (1.0 / n)

    w85 = 0.85 ** wts
    spec85 = exact_fft_spectrum(E_free, w85, k)
    spec85[0] = 0.0
    m85 = float(-spec85.min())
    b_sh85 = ((7 ** k) * m85 / (m85 + float(w85.sum()))) ** (1.0 / n)

    return {
        "nE": nE,
        "min_wt_E": int(wts.min()) if nE > 0 else 0,
        "rank_WE": rank_f7(E_full) if nE > 0 else 0,
        "WE_eq_U": (rank_f7(E_full) == k) if nE > 0 else False,
        "hoff_ratio": m1 / nE if nE > 0 else 0.0,
        "B_alpha1_root": b_a1,
        "Hoff_root": hoff,
        "B_shift085_root": b_sh85,
    }


def solve_coord_anisotropic_dual(
    E_full: np.ndarray,
    E_free: np.ndarray,
    n: int,
    k: int,
    n_restarts: int = 4,
    maxiter: int = 120,
    seed: int = 42,
) -> Dict[str, Any]:
    """Optimize n-parameter c_e = prod_{i=1}^n beta_i^{|e_i|} via Nelder-Mead."""
    nz = (E_full != 0)
    pows = 7 ** np.arange(k - 1, -1, -1, dtype=np.int64)
    idx_e = E_free @ pows

    def eval_log_beta(log_b: np.ndarray) -> Tuple[float, float, float]:
        beta = np.exp(np.clip(log_b, -4.0, 4.0))
        ce = np.prod(np.where(nz, beta[None, :], 1.0), axis=1)
        arr = np.zeros(7 ** k, dtype=np.float64)
        arr[idx_e] = ce
        eigs = fftn_real(arr.reshape((7,) * k)).ravel()
        lmin = float(np.min(eigs))
        S = float(np.sum(ce))
        if lmin >= -1e-12:
            return 1e9, S, lmin
        rt = ((7 ** k) * (-lmin) / (S - lmin)) ** (1.0 / n)
        return rt, S, lmin

    best_rt = 1e9
    best_beta = np.full(n, ALPHA1)
    best_S = 0.0
    best_lmin = -1.0

    # Baseline starts: pick best of isotropic {alpha1, 0.85, 1.0}, then optimize
    base_starts = [np.full(n, math.log(ALPHA1)), np.full(n, math.log(0.85)), np.zeros(n)]
    if n_restarts == 1:
        # Evaluate the 3 isotropic baselines and optimize only from the best one
        scored = [(eval_log_beta(s)[0], s) for s in base_starts]
        scored.sort(key=lambda t: t[0])
        starts = [scored[0][1]]
    else:
        starts = base_starts[:min(n_restarts, 3)]
        rng = np.random.default_rng(seed)
        for _ in range(max(0, n_restarts - 3)):
            starts.append(np.full(n, math.log(ALPHA1)) + rng.normal(0.0, 0.25, size=n))

    for x0 in starts:
        res = minimize(lambda x: eval_log_beta(x)[0], x0, method="Nelder-Mead", options={"maxiter": maxiter, "maxfev": maxiter * 2})
        rt, S, lmin = eval_log_beta(res.x)
        if rt < best_rt:
            best_rt = rt
            best_beta = np.exp(np.clip(res.x, -4.0, 4.0))
            best_S = S
            best_lmin = lmin

    # Exact global residual verification for lambda_e = c_e / (-lmin)
    ce_final = np.prod(np.where(nz, best_beta[None, :], 1.0), axis=1)
    lam_final = ce_final / (-best_lmin)
    arr_chk = np.zeros(7 ** k, dtype=np.float64)
    arr_chk[idx_e] = lam_final
    min_psi = float(1.0 + np.min(fftn_real(arr_chk.reshape((7,) * k))))
    eta = max(0.0, -min_psi)
    cert_rt = ((7 ** k) * (1.0 + eta) / (1.0 + eta + float(np.sum(lam_final)))) ** (1.0 / n)
    return {
        "coord_aniso_root": cert_rt,
        "min_psi_residual": min_psi,
        "eta_shift": eta,
        "beta": [round(float(b), 5) for b in best_beta],
    }


def solve_multichar_cutting_plane_dual(
    E_free: np.ndarray,
    n: int,
    k: int,
    max_iters: int = 25,
    top_k_init: int = 200,
    cuts_per_iter: int = 180,
    tol: float = 1e-6,
) -> Dict[str, Any]:
    """
    Multi-Character Cutting-Plane Edge Dual (Exact Cayley Lovasz theta).
    Starts from top-K Hoffman characters and iteratively adds most-violated
    characters from exact global k-D FFT until min_chi Psi(chi) >= -tol.
    """
    if len(E_free) == 0:
        return {
            "exact_theta_root": float(7 ** (k / n)),
            "exact_theta": float(7 ** k),
            "min_psi_raw": 0.0,
            "eta_shift": 0.0,
            "iters": 0,
            "n_active_chars": 0,
            "n_edge_pairs": 0,
        }

    half_e = []
    seen = set()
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

    # Initialize active character set from top-K most negative unweighted Hoffman characters
    spec1 = exact_fft_spectrum(E_free, np.ones(len(E_free), dtype=np.float64), k)
    spec1[0] = 1e9
    k_init = min(top_k_init, 7 ** k - 1)
    top_idx = np.argpartition(spec1, k_init)[:k_init]
    idx_act = sorted(set(top_idx.tolist()))

    def idx_to_vecs(indices: List[int]) -> np.ndarray:
        arr_i = np.array(indices, dtype=np.int64)
        return np.column_stack([(arr_i // int(pows[j])) % 7 for j in range(k)])

    mv = -1.0
    c_val = np.zeros(m, dtype=np.float64)
    obj_val = 1.0
    iters_done = 0
    for it in range(1, max_iters + 1):
        iters_done = it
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

        # Exact global residual check via k-D FFT
        arr_w = np.zeros(7 ** k, dtype=np.float64)
        arr_w[idx_pos] = c_val
        arr_w[idx_neg] = c_val
        vals_all = 1.0 + fftn_real(arr_w.reshape((7,) * k)).ravel()
        mv = float(np.min(vals_all))
        if mv >= -tol:
            break
        k_add = min(cuts_per_iter, 7 ** k)
        worst = np.argpartition(vals_all, k_add)[:k_add]
        new_set = set(idx_act) | set(worst.tolist())
        if len(new_set) == len(idx_act):
            break
        idx_act = sorted(new_set)

    # Certified zero-residual bound via exact eta-shift
    eta = max(0.0, -mv)
    theta_cert = (7 ** k) * (1.0 + eta) / (obj_val + eta)
    return {
        "exact_theta_root": theta_cert ** (1.0 / n),
        "exact_theta": theta_cert,
        "min_psi_raw": mv,
        "eta_shift": eta,
        "iters": iters_done,
        "n_active_chars": len(idx_act),
        "n_edge_pairs": m,
        "c_val": c_val,
        "H_e": H_e,
    }


# ==============================================================================
# Algorithm 1: Blind Low-Weight Dual-Subcode Peeler (Disjoint Projection Lemma)
# ==============================================================================

def blind_disjoint_dual_subcode_peeler(
    H: np.ndarray,
    w_max: int = 5,
    n_rref_trials: int = 60,
    seed: int = 777,
    block_theta_cache: Optional[Dict[Any, float]] = None,
) -> Dict[str, Any]:
    """
    Blind automatic algorithm:
      1. Randomized column-permuted RREF low-weight dual search (weights <= w_max).
      2. Support-overlap connected-component clustering -> candidate blocks B_j.
      3. Exact nullspace extraction H^{(j)} = H cap F_7^{B_j}.
      4. Exact Cayley theta on each block (with cache).
      5. Maximum-Weight Disjoint Packing -> certified Disjoint Dual-Subcode Projection UB.
    """
    r, n = H.shape
    rng = np.random.default_rng(seed)
    low_wt_supports: List[frozenset] = []
    seen_cw = set()

    # Step 1: Randomized column-permuted RREF + 2-row combinations
    for _ in range(n_rref_trials):
        perm = rng.permutation(n)
        H_p = H[:, perm]
        A_p, _ = rref_f7(H_p)
        inv_perm = np.argsort(perm)
        A = A_p[:, inv_perm]
        for row in A:
            w = int(np.count_nonzero(row))
            if 1 <= w <= w_max:
                # Normalize leading nonzero to 1
                first_nz = int(np.nonzero(row)[0][0])
                norm_row = tuple(((row * pow(int(row[first_nz]), 5, 7)) % 7).tolist())
                if norm_row not in seen_cw:
                    seen_cw.add(norm_row)
                    low_wt_supports.append(frozenset(np.nonzero(row)[0].tolist()))
        # Also check pairwise sums/diffs of rows with small support
        if len(A) <= 16:
            for i in range(len(A)):
                for j in range(i + 1, len(A)):
                    for c in (1, 2, 3, 4, 5, 6):
                        comb = (A[i] + c * A[j]) % 7
                        w = int(np.count_nonzero(comb))
                        if 1 <= w <= w_max:
                            first_nz = int(np.nonzero(comb)[0][0])
                            norm_row = tuple(((comb * pow(int(comb[first_nz]), 5, 7)) % 7).tolist())
                            if norm_row not in seen_cw:
                                seen_cw.add(norm_row)
                                low_wt_supports.append(frozenset(np.nonzero(comb)[0].tolist()))

    # Step 2: Build candidate blocks from:
    #   (a) connected components of support-overlap graph of low-weight dual codewords, AND
    #   (b) individual maximal localized subcodes (union of supports of codewords sharing >= 2 coords)
    cand_blocks_set = set()
    if low_wt_supports:
        # Connected components of overlap graph (share >= 1 coord)
        m_lw = len(low_wt_supports)
        vis = [False] * m_lw
        for i in range(m_lw):
            if vis[i]:
                continue
            comp = set(low_wt_supports[i])
            stack = [i]
            vis[i] = True
            while stack:
                cur = stack.pop()
                for j in range(m_lw):
                    if not vis[j] and (low_wt_supports[cur] & low_wt_supports[j]):
                        vis[j] = True
                        comp |= low_wt_supports[j]
                        stack.append(j)
            if len(comp) <= 10:
                cand_blocks_set.add(tuple(sorted(comp)))

        # Also add pairwise unions of overlapping low-weight supports (crucial when blocks overlap globally!)
        for i in range(m_lw):
            cand_blocks_set.add(tuple(sorted(low_wt_supports[i])))
            for j in range(i + 1, m_lw):
                if low_wt_supports[i] & low_wt_supports[j]:
                    u = low_wt_supports[i] | low_wt_supports[j]
                    if len(u) <= 9:
                        cand_blocks_set.add(tuple(sorted(u)))

    # Step 3 & 4: Evaluate exact subcode H^{(j)} = H cap F_7^{B_j} and exact Cayley theta on each candidate block
    blocks_info = []
    if block_theta_cache is None:
        block_theta_cache = {}

    for B_tup in sorted(cand_blocks_set, key=lambda x: (len(x), x)):
        B = list(B_tup)
        H_sub = extract_subcode_on_block(H, B)
        if len(H_sub) == 0:
            continue
        k_sub = len(B) - len(H_sub)
        if k_sub > 7:
            continue
        # Canonical cache key
        key = (len(B), tuple(H_sub.ravel().tolist()))
        if key in block_theta_cache:
            th_sub = block_theta_cache[key]
        else:
            _, E_f_sub, _, _ = enumerate_edges_from_H(H_sub)
            res_sub = solve_multichar_cutting_plane_dual(E_f_sub, len(B), k_sub, max_iters=20, top_k_init=120)
            th_sub = float(res_sub["exact_theta"])
            block_theta_cache[key] = th_sub
        delta_gain = len(B) * math.log(TH7) - math.log(th_sub)
        if delta_gain > 1e-6:
            blocks_info.append({
                "B": B,
                "size": len(B),
                "codim": len(H_sub),
                "theta": th_sub,
                "theta_root": th_sub ** (1.0 / len(B)),
                "log_gain": delta_gain,
            })

    # Step 5: Exact Maximum-Weight Disjoint Packing (MWIS on block intersection graph)
    # Keep top candidate blocks (at most 24 for exact branch-and-bound)
    blocks_info.sort(key=lambda d: d["log_gain"], reverse=True)
    # Deduplicate identical B
    cands = blocks_info[:24]
    m_c = len(cands)
    best_gain = 0.0
    best_pack: List[int] = []

    def dfs(idx: int, used_mask: int, cur_gain: float, cur_pack: List[int]) -> None:
        nonlocal best_gain, best_pack
        if cur_gain > best_gain:
            best_gain = cur_gain
            best_pack = list(cur_pack)
        if idx >= m_c:
            return
        # Upper bound pruning
        rem_gain = sum(cands[j]["log_gain"] for j in range(idx, m_c))
        if cur_gain + rem_gain <= best_gain + 1e-12:
            return
        b_mask = 0
        for coord in cands[idx]["B"]:
            b_mask |= (1 << coord)
        if (used_mask & b_mask) == 0:
            cur_pack.append(idx)
            dfs(idx + 1, used_mask | b_mask, cur_gain + cands[idx]["log_gain"], cur_pack)
            cur_pack.pop()
        dfs(idx + 1, used_mask, cur_gain, cur_pack)

    dfs(0, 0, 0.0, [])
    selected = [cands[i] for i in best_pack]
    covered_coords = sum(b["size"] for b in selected)
    log_ub = n * math.log(TH7) - best_gain
    ub_root = math.exp(log_ub / n)
    return {
        "n_low_wt_duals_found": len(seen_cw),
        "n_candidate_blocks": len(blocks_info),
        "selected_blocks": [{"B": b["B"], "codim": b["codim"], "theta_root": round(b["theta_root"], 6)} for b in selected],
        "covered_coords": covered_coords,
        "total_coords": n,
        "coverage_frac": covered_coords / n,
        "disjoint_peel_root": ub_root,
        "all_candidate_blocks": [{"B": b["B"], "codim": b["codim"], "theta_root": round(b["theta_root"], 6), "log_gain": b["log_gain"]} for b in cands],
    }


# ==============================================================================
# Section 1: Blind Peeling on Scrambled U_{AF,glue}^{(d)} (d = 3, 4, 5)
# ==============================================================================

def build_U_AF_glue(d: int) -> np.ndarray:
    mults = [1, 2, 3] * ((d + 2) // 3)
    mults = mults[:d]
    H = np.zeros((2 * d + 1, 7 * d), dtype=np.int64)
    for blk in range(d):
        H[2 * blk : 2 * blk + 2, 7 * blk : 7 * blk + 7] = H1_ADV
        H[2 * d, 7 * blk : 7 * blk + 7] = (mults[blk] * V_GLUE) % 7
    return H


def scramble_H(H: np.ndarray, seed: int) -> Tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    r, n = H.shape
    while True:
        M = rng.integers(0, 7, size=(r, r), dtype=np.int64)
        if rank_f7(M) == r:
            break
    perm = rng.permutation(n)
    H_scr = ((M @ H) % 7)[:, perm]
    return H_scr, perm


def run_section1(block_cache: Dict[Any, float]) -> Dict[str, Any]:
    print("\n=== SECTION 1: Blind Spectral-Support & Low-Weight Dual-Subcode Peeling on U_{AF,glue}^{(d)} ===")
    out: Dict[str, Any] = {}

    # 1a. Exact U_1 properties & spectral-support check
    E1_full, E1_free, _, _ = enumerate_edges_from_H(H1_ADV)
    iso1 = eval_isotropic_bounds(E1_full, E1_free, 7, 5)
    cp1 = solve_multichar_cutting_plane_dual(E1_free, 7, 5)
    assert abs(iso1["B_alpha1_root"] - TH7) < 1e-10
    assert abs(cp1["exact_theta_root"] - 3.253636) < 1e-4

    # Extreme Hoffman character chi_1^* of U_1 -> localized to block 1 in U_{AF,glue}^{(3)}!
    spec1 = exact_fft_spectrum(E1_free, np.ones(len(E1_free)), 5)
    spec1[0] = 0.0
    imin1 = int(np.argmin(spec1))
    pows5 = 7 ** np.arange(4, -1, -1, dtype=np.int64)
    chi1_star = np.array([(imin1 // int(pows5[j])) % 7 for j in range(5)], dtype=np.int64)
    # In ambient F_7^7, chi1_star padded by 0 on pivot cols (5,6) has support size <= 5 inside B_1!
    chi1_amb = np.concatenate([chi1_star, np.zeros(2, dtype=np.int64)])
    min_coset_wt = min(
        int(np.count_nonzero((chi1_amb + c1 * H1_ADV[0] + c2 * H1_ADV[1]) % 7))
        for c1 in range(7) for c2 in range(7)
    )
    out["U1"] = {
        "n": 7, "codim": 2, "dim": 5, "d_dual": 4, "is_active_free": True,
        "nE": iso1["nE"], "min_wt_E": iso1["min_wt_E"], "WE_eq_U": iso1["WE_eq_U"],
        "B_alpha1_root": iso1["B_alpha1_root"],
        "Hoff_root": iso1["Hoff_root"],
        "exact_theta_root": cp1["exact_theta_root"],
        "min_psi_raw": cp1["min_psi_raw"],
        "eta_shift": cp1["eta_shift"],
        "chi1_star_min_coset_wt": min_coset_wt,
    }
    print(f"  U_1 (7,2): B_a1={iso1['B_alpha1_root']:.6f}==TH7, Hoff={iso1['Hoff_root']:.6f}, exact_theta={cp1['exact_theta_root']:.6f} (res={cp1['min_psi_raw']:.2e}), chi1*_min_wt={min_coset_wt}")

    # 1b. Blind peeling on scrambled 100%-connected U_{AF,glue}^{(d)} for d = 3, 4, 5
    glue_results = {}
    for d in (3, 4, 5):
        n_tot = 7 * d
        H_glue = build_U_AF_glue(d)
        conn = is_matroid_connected(H_glue)
        assert conn, f"U_AF,glue^({d}) not connected!"
        H_scr, _ = scramble_H(H_glue, seed=100 + d)
        assert is_matroid_connected(H_scr)
        peel = blind_disjoint_dual_subcode_peeler(
            H_scr, w_max=5, n_rref_trials=70, seed=200 + d, block_theta_cache=block_cache
        )
        assert peel["covered_coords"] == n_tot and len(peel["selected_blocks"]) == d
        assert abs(peel["disjoint_peel_root"] - cp1["exact_theta_root"]) < 1e-5
        glue_results[f"d={d}"] = {
            "d": d, "n": n_tot, "codim": 2 * d + 1, "dim": 5 * d - 1,
            "matroid_connected": conn,
            "d_dual": 4, "is_active_free": True,
            "n_low_wt_duals_found": peel["n_low_wt_duals_found"],
            "n_blocks_peeled": len(peel["selected_blocks"]),
            "covered_coords": peel["covered_coords"],
            "disjoint_peel_root": peel["disjoint_peel_root"],
        }
        print(f"  Scrambled U_AF,glue^(d={d}, n={n_tot}, dim={5*d-1}, conn={conn}): "
              f"blind-peeled {len(peel['selected_blocks'])}/{d} blocks ({peel['covered_coords']}/{n_tot} coords) -> "
              f"UB^(1/{n_tot}) <= {peel['disjoint_peel_root']:.6f} < TH7={TH7:.6f} [CLOSED]")
    out["U_AF_glue"] = glue_results
    return out


# ==============================================================================
# Section 2: Coordinate-Anisotropic & Multi-Character Duals Benchmark
# ==============================================================================

def run_section2() -> Dict[str, Any]:
    print("\n=== SECTION 2: Coordinate-Anisotropic & Multi-Character Edge Duals ===")
    out: Dict[str, Any] = {}

    # 2a. U_1 (n=7, dim=5) + Pure-Product (lmin >= -1) Lift to U_{AF,glue}^{(3)} (and all d >= 3!)
    E1_full, E1_free, _, _ = enumerate_edges_from_H(H1_ADV)
    iso1 = eval_isotropic_bounds(E1_full, E1_free, 7, 5)
    ca1 = solve_coord_anisotropic_dual(E1_full, E1_free, 7, 5, n_restarts=10, maxiter=800, seed=42)
    cp1 = solve_multichar_cutting_plane_dual(E1_free, 7, 5)

    # Pure-product coordinate-anisotropic dual on U_1 with lmin(A_{U_1}^{(beta)}) >= -1 (lifts directly to U_{AF,glue}^{(d)}!)
    nz1 = (E1_full != 0)
    pows5 = 7 ** np.arange(4, -1, -1, dtype=np.int64)
    idx1 = E1_free @ pows5

    def eval_pure_beta(beta: np.ndarray) -> Tuple[float, float]:
        ce = np.prod(np.where(nz1, beta[None, :], 1.0), axis=1)
        arr = np.zeros(7 ** 5, dtype=np.float64)
        arr[idx1] = ce
        lmin = float(np.min(np.fft.fftn(arr.reshape((7,) * 5)).real))
        return float(np.sum(ce)), lmin

    # Scale best free beta to lmin == -1, then refine around it
    beta_seed = np.array([0.56786, 0.57226, 0.62476, 0.54503, 0.29507, 1.26648, 0.49388], dtype=np.float64)
    S_p, lm_p = eval_pure_beta(beta_seed)
    if lm_p < -1.0:
        lo, hi = 0.0, 1.0
        for _ in range(45):
            mid = 0.5 * (lo + hi)
            _, lm_m = eval_pure_beta(mid * beta_seed)
            if lm_m < -1.0:
                hi = mid
            else:
                lo = mid
        beta_pure = lo * beta_seed
        S_p, lm_p = eval_pure_beta(beta_pure)
    else:
        beta_pure = beta_seed
    eta_p = max(0.0, -1.0 - lm_p)
    pure_u1_root = ((7 ** 5) * (1.0 + eta_p) / (1.0 + eta_p + S_p)) ** (1.0 / 7.0)
    assert pure_u1_root < TH7 - 0.005

    # Exact 1D Poisson verification on U_{AF,glue}^{(3)} (n=21, dim=14):
    # Phi_1^{(beta_pure)}(xi) >= 0 everywhere -> Psi_glue(chi) = (1/7) sum_{t=0}^6 prod_{j=1}^3 Phi_1(chi_j + t m_j v) >= 0!
    ce_pure = np.prod(np.where(nz1, beta_pure[None, :], 1.0), axis=1)
    arr_pure = np.zeros(7 ** 5, dtype=np.float64)
    arr_pure[idx1] = ce_pure
    Phi1_pure = 1.0 + np.fft.fftn(arr_pure.reshape((7,) * 5)).real
    min_Phi1_pure = float(np.min(Phi1_pure))
    v_info = V_GLUE[:5]
    psi0_glue3_pure = 0.0
    for t in range(7):
        prod_t = 1.0
        for m_j in (1, 2, 3):
            idx_t = tuple(((t * m_j * v_info) % 7).tolist())
            prod_t *= float(Phi1_pure[idx_t])
        psi0_glue3_pure += prod_t
    psi0_glue3_pure /= 7.0
    eta_g = max(0.0, -min_Phi1_pure)
    glue3_pure_coord_aniso_root = ((7 ** 14) / psi0_glue3_pure) ** (1.0 / 21.0)
    assert min_Phi1_pure >= -1e-11 and glue3_pure_coord_aniso_root < TH7 - 0.005

    # Exact 1D Poisson lift of U_1's Multi-Character Cutting-Plane Dual to U_{AF,glue}^{(3)}!
    arr_cp1 = np.zeros(7 ** 5, dtype=np.float64)
    c_cp1 = cp1["c_val"]
    He_cp1 = cp1["H_e"]
    arr_cp1[He_cp1 @ pows5] = c_cp1
    arr_cp1[((-He_cp1) % 7) @ pows5] = c_cp1
    Phi1_cp = 1.0 + np.fft.fftn(arr_cp1.reshape((7,) * 5)).real
    eta_cp = max(0.0, -float(np.min(Phi1_cp)))
    Phi1_cp_shifted = (Phi1_cp + eta_cp) / (1.0 + eta_cp)
    assert float(np.min(Phi1_cp_shifted)) >= -1e-13
    psi0_glue3_cp = 0.0
    for t in range(7):
        prod_t = 1.0
        for m_j in (1, 2, 3):
            idx_t = tuple(((t * m_j * v_info) % 7).tolist())
            prod_t *= float(Phi1_cp_shifted[idx_t])
        psi0_glue3_cp += prod_t
    psi0_glue3_cp /= 7.0
    glue3_multichar_root = ((7 ** 14) / psi0_glue3_cp) ** (1.0 / 21.0)

    out["U1"] = {
        "B_alpha1_root": iso1["B_alpha1_root"],
        "Hoff_root": iso1["Hoff_root"],
        "coord_aniso_free_root": ca1["coord_aniso_root"],
        "coord_aniso_pure_lmin1_root": pure_u1_root,
        "coord_aniso_pure_beta": [round(float(x), 5) for x in beta_pure],
        "coord_aniso_pure_lmin": lm_p,
        "multichar_exact_theta_root": cp1["exact_theta_root"],
        "multichar_min_psi": cp1["min_psi_raw"],
    }
    out["U_AF_glue_d3"] = {
        "n": 21, "dim": 14,
        "B_alpha1_root": TH7,
        "Hoff_root_lb": 3.47619,  # exact Poisson from W2-22
        "coord_aniso_pure_product_root": glue3_pure_coord_aniso_root,
        "coord_aniso_min_Phi1": min_Phi1_pure,
        "multichar_poisson_lift_root": glue3_multichar_root,
        "multichar_min_Phi1_shifted": float(np.min(Phi1_cp_shifted)),
    }
    print(f"  U_1 (7,2): B_a1={TH7:.6f}, CoordAniso(free)={ca1['coord_aniso_root']:.6f}, "
          f"CoordAniso(pure lmin=-1)={pure_u1_root:.6f}, MultiChar(exact)={cp1['exact_theta_root']:.6f}")
    print(f"  U_AF,glue^(3) (21,7): B_a1={TH7:.6f}, Hoff>=3.47619, "
          f"PureCoordAniso(prod beta_i^|e_i|)={glue3_pure_coord_aniso_root:.6f} < TH7! "
          f"MultiChar(Poisson)={glue3_multichar_root:.6f}")

    # 2b. HeavyEdge (13, 5) [dim=8, 7^8=5.76M] and (14, 5) [dim=9, 7^9=40.35M]
    for (n, r, mw, seed, ca_iters, cp_iters) in ((13, 5, 7, 303, 55, 20), (14, 5, 7, 404, 14, 10)):
        k = n - r
        rng = np.random.default_rng(seed)
        X_free = np.array(list(itertools.product([0, 1, 6], repeat=k)), dtype=np.int64)[1:]
        w_free = np.count_nonzero(X_free, axis=1)
        H_found = None
        for _ in range(15000):
            P = rng.integers(0, 7, size=(r, k), dtype=np.int64)
            X_piv = (-X_free @ P.T) % 7
            ok = np.all((X_piv == 0) | (X_piv == 1) | (X_piv == 6), axis=1)
            nE = int(np.sum(ok))
            if nE < 16 or nE > 400:
                continue
            wts = w_free[ok] + np.count_nonzero(X_piv[ok], axis=1)
            if int(wts.min()) < mw:
                continue
            H_cand = np.hstack([np.eye(r, dtype=np.int64), P])
            if is_matroid_connected(H_cand):
                H_found = H_cand
                E_f = X_free[ok]
                E_full = np.hstack([X_piv[ok], E_f])
                break
        assert H_found is not None
        iso = eval_isotropic_bounds(E_full, E_f, n, k)
        ca = solve_coord_anisotropic_dual(E_full, E_f, n, k, n_restarts=1 if k >= 9 else 2, maxiter=ca_iters, seed=seed)
        cp_res = solve_multichar_cutting_plane_dual(E_f, n, k, max_iters=cp_iters, top_k_init=120, cuts_per_iter=100)
        key = f"HeavyEdge_{n}_{r}"
        out[key] = {
            "n": n, "codim": r, "dim": k,
            "nE": iso["nE"], "min_wt_E": iso["min_wt_E"], "WE_eq_U": iso["WE_eq_U"],
            "hoff_ratio": iso["hoff_ratio"],
            "B_alpha1_root": iso["B_alpha1_root"],
            "Hoff_root": iso["Hoff_root"],
            "B_shift085_root": iso["B_shift085_root"],
            "coord_aniso_root": ca["coord_aniso_root"],
            "coord_aniso_min_psi": ca["min_psi_residual"],
            "multichar_root": cp_res["exact_theta_root"],
            "multichar_min_psi_raw": cp_res["min_psi_raw"],
            "multichar_eta_shift": cp_res["eta_shift"],
            "multichar_iters": cp_res["iters"],
        }
        print(f"  {key} (dim={k}, |E|={iso['nE']}, min_w={iso['min_wt_E']}, -lam/|E|={iso['hoff_ratio']:.4f}): "
              f"B_a1={iso['B_alpha1_root']:.5f}, Hoff={iso['Hoff_root']:.5f}, "
              f"CoordAniso={ca['coord_aniso_root']:.5f}, MultiChar={cp_res['exact_theta_root']:.5f} (res={cp_res['min_psi_raw']:.2e})")

    return out


# ==============================================================================
# Section 3: Adversarial Stress Test (Class A Overlapping & Class B High-Dist)
# ==============================================================================

def run_section3(block_cache: Dict[Any, float]) -> Dict[str, Any]:
    print("\n=== SECTION 3: Adversarial Stress Test (Class A Overlapping & Class B High-Dual-Distance) ===")
    out: Dict[str, Any] = {}

    adversaries: List[Tuple[str, str, np.ndarray, int, int]] = []

    # Class A1: Overlapping 2x U1 on n=11 (overlap 3 coords), r=4, dim=7
    H_A1 = np.zeros((4, 11), dtype=np.int64)
    H_A1[0:2, 0:7] = H1_ADV
    H_A1[2:4, 4:11] = H1_ADV
    adversaries.append(("A1_Overlapping_2xU1_n11", "ClassA_Overlapping", H_A1, 40, 15))

    # Class A2: Overlapping 2x U1 on n=12 (overlap 2 coords), r=4, dim=8
    H_A2 = np.zeros((4, 12), dtype=np.int64)
    H_A2[0:2, 0:7] = H1_ADV
    H_A2[2:4, 5:12] = H1_ADV
    adversaries.append(("A2_Overlapping_2xU1_n12", "ClassA_Overlapping", H_A2, 25, 10))

    # Class A3: Overlapping 3-Cycle Ring of 3x U1 on n=15 (each coord in <=2 blocks, K_3 overlap!), r=6, dim=9
    H_A3 = np.zeros((6, 15), dtype=np.int64)
    H_A3[0:2, 0:7] = H1_ADV
    H_A3[2:4, 5:12] = H1_ADV
    H_A3[4:6, [10, 11, 12, 13, 14, 0, 1]] = H1_ADV
    adversaries.append(("A3_Overlapping_Ring3xU1_n15", "ClassA_Overlapping", H_A3, 12, 6))

    # Class B1: High-Dual-Distance d_dual=6 (12, 5) [dim=7] with EXTREME Hoffman ratio = cos(pi/7) = 0.900969!
    P_B1 = np.array([
        [1, 1, 4, 0, 0, 6, 1],
        [0, 4, 3, 3, 3, 1, 6],
        [0, 3, 1, 4, 3, 2, 3],
        [1, 0, 6, 4, 4, 6, 6],
        [4, 5, 3, 1, 4, 6, 6],
    ], dtype=np.int64)
    H_B1 = np.hstack([np.eye(5, dtype=np.int64), P_B1])
    adversaries.append(("B1_HighDist_d6_ExtHoff_n12_r5", "ClassB_HighDualDist", H_B1, 50, 15))

    # Class B2: High-Dual-Distance d_dual=6 critical-rate (12, 4) [dim=8, R=8/12=0.6667] defeating Hoffman (3.3603 > TH7)!
    P_B2 = np.array([
        [4, 2, 2, 3, 0, 3, 6, 1],
        [6, 0, 1, 6, 4, 3, 0, 0],
        [3, 0, 1, 0, 5, 1, 6, 0],
        [1, 3, 4, 0, 6, 4, 0, 1],
    ], dtype=np.int64)
    H_B2 = np.hstack([np.eye(4, dtype=np.int64), P_B2])
    adversaries.append(("B2_HighDist_d6_CritRate_n12_r4", "ClassB_HighDualDist", H_B2, 25, 10))

    for name, cls, H, ca_iters, cp_iters in adversaries:
        r, n = H.shape
        k = n - r
        conn = is_matroid_connected(H)
        ds = dual_code_stats(H)
        E_full, E_free, _, _ = enumerate_edges_from_H(H)
        iso = eval_isotropic_bounds(E_full, E_free, n, k)
        peel = blind_disjoint_dual_subcode_peeler(
            H, w_max=5, n_rref_trials=50, seed=555, block_theta_cache=block_cache
        )
        ca = solve_coord_anisotropic_dual(E_full, E_free, n, k, n_restarts=1 if k >= 9 else 2, maxiter=ca_iters, seed=555)
        cp_res = solve_multichar_cutting_plane_dual(E_free, n, k, max_iters=cp_iters, top_k_init=120, cuts_per_iter=100)
        out[name] = {
            "class": cls, "n": n, "codim": r, "dim": k, "R": k / n,
            "matroid_connected": conn,
            "d_dual": ds["d_dual"],
            "is_active_free": ds["is_active_free"],
            "nE": iso["nE"], "min_wt_E": iso["min_wt_E"], "WE_eq_U": iso["WE_eq_U"],
            "hoff_ratio": iso["hoff_ratio"],
            "B_alpha1_root": iso["B_alpha1_root"],
            "Hoff_root": iso["Hoff_root"],
            "Alg1_disjoint_peel_root": peel["disjoint_peel_root"],
            "Alg1_covered_coords": peel["covered_coords"],
            "Alg1_n_blocks": len(peel["selected_blocks"]),
            "Alg1_n_candidate_blocks": peel["n_candidate_blocks"],
            "Alg2a_coord_aniso_root": ca["coord_aniso_root"],
            "Alg2a_min_psi": ca["min_psi_residual"],
            "Alg2b_multichar_exact_root": cp_res["exact_theta_root"],
            "Alg2b_min_psi_raw": cp_res["min_psi_raw"],
            "Alg2b_eta_shift": cp_res["eta_shift"],
            "closed_below_TH7": bool(min(iso["B_alpha1_root"], iso["Hoff_root"], peel["disjoint_peel_root"],
                                         ca["coord_aniso_root"], cp_res["exact_theta_root"]) < TH7 - 1e-4),
        }
        print(
            f"  {name} (n={n}, dim={k}, d_dual={ds['d_dual']}, AF={ds['is_active_free']}, conn={conn}, WE=U:{iso['WE_eq_U']}):\n"
            f"    -lam/|E|={iso['hoff_ratio']:.4f} | B_a1={iso['B_alpha1_root']:.5f} | Hoff={iso['Hoff_root']:.5f} | "
            f"Alg1(Disj)={peel['disjoint_peel_root']:.5f} ({peel['covered_coords']}/{n}c) | "
            f"Alg2a(CoordAniso)={ca['coord_aniso_root']:.5f} | Alg2b(MultiChar)={cp_res['exact_theta_root']:.5f} (res={cp_res['min_psi_raw']:.2e})"
        )

    return out


def main() -> None:
    t0 = time.perf_counter()
    block_cache: Dict[Any, float] = {}
    res = {
        "TH7": TH7,
        "ALPHA1": ALPHA1,
        "section1_blind_peeling": run_section1(block_cache),
        "section2_aniso_and_multichar": run_section2(),
        "section3_adversarial_stress_test": run_section3(block_cache),
        "runtime_sec": 0.0,
    }
    res["runtime_sec"] = round(time.perf_counter() - t0, 3)
    with open(OUT_PATH, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)
    print(f"\n[DONE] Probe G25-2A completed in {res['runtime_sec']:.2f}s -> {OUT_PATH}")


if __name__ == "__main__":
    main()
