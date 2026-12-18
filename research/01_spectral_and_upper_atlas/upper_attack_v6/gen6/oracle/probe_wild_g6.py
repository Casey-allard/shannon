#!/usr/bin/env python3
"""
Gen 6 Phase B — Probes W6-P1, W6-P2, W6-P3 for `@theorist-wild` (#80):
  - W6-P1: Irregular unbalanced Thm W14.1(1) AM-GM & exact UB scaling at r=3, 4 for BOTH
           sparse (C_7^c)^r and dense (C_7^r)^c blowups (sparse CSR + Lanczos), plus
           real nonlinear S5 (r=2) and greedy maximal independent set S6 in C_7^6 (r=2, 3).
  - W6-P2: Mixing-vs-Clustering transition across eta in {0, 0.002, 0.01, 0.05, 0.10, 0.25, 0.50}
           on 2-covers (q=2, d=1) AND 2-cluster q=4 (d=1, mixing-within-cluster Regime III model!)
           at r=2 (exact Lovasz SDP via SCS) and r=3 (scalar W14.1(2) vs MATRIX COMPENSATOR Z_r x Gamma,
           with full-matrix PSD & zero-on-E(H) audit at r=2!).
  - W6-P3: 2-coordinate C_7^2 pair-entropy max (1/2) H(p) over p in Delta_48 under M_1 EML constraints
           at eps in {0, 0.002, 0.005, 0.01, 0.02, 0.05} vs 1D H_max and critical 1.747829 bits!
"""
from __future__ import annotations

import gc
import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import minimize

PI = math.pi
THETA7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
C1_LOV = 1.0 / (2.0 * math.cos(PI / 7.0))
ALPHA_M1 = 1.0 / (1.0 + 4.0 * math.cos(2.0 * PI / 7.0))  # 0.2862082642


# =============================================================================
# Helper: Base adjacency & Lovasz Z_r for C_7^r
# =============================================================================

def build_base_pairs(r: int, dense: bool = False) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Return all ordered pairs (t, t') of Z_7^r that are edges of base graph:
      - dense=False: (C_7^c)^r -> every coord |diff| in {0, 2, 3} (at least one >= 2, no +-1!)
      - dense=True:  (C_7^r)^c -> at least one coord |diff| in {2, 3} (||diff||_inf >= 2!)
    Returns (src_offsets, dst_offsets, diff_vecs) only for t < t'.
    """
    pts = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int64)
    n7 = len(pts)
    # Find valid nonzero offsets s in Z_7^r
    d_abs = np.minimum(pts, 7 - pts)
    if dense:
        valid = np.any(d_abs >= 2, axis=1)
    else:
        valid = np.all(d_abs != 1, axis=1) & np.any(d_abs >= 2, axis=1)
    offs = pts[valid]
    d_offs = d_abs[valid]
    return pts, offs, d_offs


def build_M_lov_1d() -> np.ndarray:
    M = np.zeros((7, 7), dtype=np.float64)
    for i in range(7):
        M[i, i] = 1.0
        M[i, (i + 1) % 7] = C1_LOV
        M[i, (i - 1) % 7] = C1_LOV
    return M


def build_Z_r(r: int) -> np.ndarray:
    M1 = build_M_lov_1d()
    Mr = M1
    for _ in range(r - 1):
        Mr = np.kron(Mr, M1)
    n7 = 7 ** r
    return (THETA7 ** r) * Mr - np.ones((n7, n7), dtype=np.float64)


# =============================================================================
# Probe W6-P1: Irregular Unbalanced Thm W14.1(1) at r=3, 4 (Sparse & Dense) + Real S5/S6
# =============================================================================

def eval_w14_1_irregular_blowup(
    r: int,
    q_lo: int,
    q_hi: int,
    p_lo: float,
    p_hi: float,
    dense: bool,
    rng: np.random.Generator,
) -> Dict[str, Any]:
    """
    Generate an irregular unbalanced blowup H -> (C_7^c)^r (dense=False) or (C_7^r)^c (dense=True)
    and compute EXACT Thm W14.1(1) AM-GM bound (line 48 of gen6/wild/gen6_proposal.md) via sparse CSR + Lanczos!
    """
    tc = time.perf_counter()
    n7 = 7 ** r
    c_vec = (1.0, 1.0, 1.0) if dense else (0.8815, 0.616, 0.403)
    c_tab = np.array([1.0, c_vec[0], c_vec[1], c_vec[2]], dtype=np.float64)
    S_c = 1.0 + 2.0 * (c_vec[0] + c_vec[1] + c_vec[2])

    q = rng.integers(q_lo, q_hi + 1, size=n7, dtype=np.int64)
    N = int(np.sum(q))
    q_bar = float(N) / float(n7)
    offsets_v = np.concatenate([[0], np.cumsum(q)])

    pts, offs, d_offs = build_base_pairs(r, dense=dense)
    # Precompute weights w_s = prod c_tab[|s_j|]
    w_offs = np.prod(c_tab[d_offs], axis=1)
    # Index map from tuple to int
    pows = 7 ** np.arange(r - 1, -1, -1, dtype=np.int64)
    # Chunked CSR construction to keep Python list memory tiny even at r=4!
    A_chunks = []
    D_chunks = []
    rows_A, cols_A, data_A = [], [], []
    rows_D, cols_D, data_D = [], [], []

    def flush_chunks():
        if rows_A:
            rA = np.concatenate(rows_A); cA = np.concatenate(cols_A); dA = np.concatenate(data_A)
            A_chunks.append(sp.csr_matrix((dA, (rA, cA)), shape=(N, N), dtype=np.float32))
            rows_A.clear(); cols_A.clear(); data_A.clear()
        if rows_D:
            rD = np.concatenate(rows_D); cD = np.concatenate(cols_D); dD = np.concatenate(data_D)
            D_chunks.append(sp.csr_matrix((dD, (rD, cD)), shape=(n7, N), dtype=np.float32))
            rows_D.clear(); cols_D.clear(); data_D.clear()

    for t in range(n7):
        qt = int(q[t])
        ot = int(offsets_v[t])
        pt_t = pts[t]
        t_nbrs = ((pt_t[None, :] + offs) % 7) @ pows
        mask_gt = t_nbrs > t
        nbr_list = t_nbrs[mask_gt]
        w_list = w_offs[mask_gt]
        for tp, w_val in zip(nbr_list, w_list):
            tp = int(tp)
            qtp = int(q[tp])
            otp = int(offsets_v[tp])
            p_blk = float(rng.uniform(p_lo, p_hi))
            B = (rng.random((qt, qtp)) < p_blk).astype(np.int8)
            e_cnt = int(np.sum(B))
            if e_cnt == qt * qtp:
                B[0, 0] = 0
                e_cnt -= 1
            p_emp = float(e_cnt) / float(qt * qtp)
            bar_p = 1.0 - p_emp
            w_eff = np.float32(float(w_val) / bar_p)
            ii, jj = np.nonzero(B)
            if len(ii) > 0:
                ii32 = (ot + ii).astype(np.int32)
                jj32 = (otp + jj).astype(np.int32)
                wv = np.full(len(ii), w_eff, dtype=np.float32)
                rows_A.append(ii32); cols_A.append(jj32); data_A.append(wv)
                rows_A.append(jj32); cols_A.append(ii32); data_A.append(wv)
            d_to_tp = (np.sum(B, axis=0) / float(qt) - p_emp).astype(np.float32)
            d_to_t = (np.sum(B, axis=1) / float(qtp) - p_emp).astype(np.float32)
            fac = np.float32(float(w_eff) / math.sqrt(q_bar))
            rows_D.append(np.full(qtp, t, dtype=np.int32))
            cols_D.append(np.arange(otp, otp + qtp, dtype=np.int32))
            data_D.append(fac * d_to_tp)
            rows_D.append(np.full(qt, tp, dtype=np.int32))
            cols_D.append(np.arange(ot, ot + qt, dtype=np.int32))
            data_D.append(fac * d_to_t)
        if (t + 1) % 64 == 0:
            flush_chunks()
    flush_chunks()
    A_wt = sum(A_chunks)
    Delta = sum(D_chunks)
    del A_chunks, D_chunks
    gc.collect()

    slice_id = np.repeat(np.arange(n7, dtype=np.int64), q)
    inv_q = 1.0 / q.astype(np.float64)

    def proj_perp(v: np.ndarray) -> np.ndarray:
        means = np.bincount(slice_id, weights=v, minlength=n7) * inv_q
        return v - means[slice_id]

    def matvec_mix(v: np.ndarray) -> np.ndarray:
        vp = proj_perp(v)
        return proj_perp(A_wt @ vp) / q_bar

    op_mix = spla.LinearOperator((N, N), matvec=matvec_mix, dtype=np.float64)
    lmax_mix = max(0.0, float(spla.eigsh(op_mix, k=1, which="LA", tol=1e-4, maxiter=200, return_eigenvectors=False)[0]))

    def matvec_dTd(v: np.ndarray) -> np.ndarray:
        return Delta.T @ (Delta @ v)

    op_d = spla.LinearOperator((N, N), matvec=matvec_dTd, dtype=np.float64)
    smax_d2 = float(spla.eigsh(op_d, k=1, which="LA", tol=1e-4, maxiter=200, return_eigenvectors=False)[0])
    norm_delta = math.sqrt(max(0.0, smax_d2))

    # Exact eigenvalues of circulant M_0 = M_1(c)^{otimes r} on Z_7^r
    ev1 = np.array([1.0 + 2.0 * sum(c_vec[j - 1] * math.cos(2.0 * PI * j * w / 7.0) for j in range(1, 4)) for w in range(7)])
    ev_r = ev1
    for _ in range(r - 1):
        ev_r = np.multiply.outer(ev_r, ev1)
    q_arr = q.reshape((7,) * r).astype(np.float64)
    q_hat = np.abs(np.fft.fftn(q_arr)) ** 2
    qMq = float(np.sum(ev_r * q_hat)) / float(n7)
    q2_sum = float(np.sum(q * q))

    deg_perp_fac = float(N - n7) / float(n7)
    beta0_star = math.sqrt(deg_perp_fac) * norm_delta
    base_fac = ((7.0 / THETA7) / S_c) ** r
    ub_amgm = base_fac * (1.0 + 2.0 * beta0_star + deg_perp_fac * lmax_mix)

    # EXACT Schur-complement UB via FFT inversion of (M_0 + beta_0 I_T)^{-1}!
    best_exact = ub_amgm
    best_b0 = beta0_star
    for b0 in [0.5 * beta0_star, beta0_star, 2.0]:
        if b0 <= 1e-6:
            continue
        inv_ev = 1.0 / (ev_r + b0)
        def matvec_schur_plus_mix(v: np.ndarray) -> np.ndarray:
            vp = proj_perp(v)
            dv = (Delta @ vp).reshape((7,) * r)
            inv_dv = np.fft.ifftn(np.fft.fftn(dv) * inv_ev).real.ravel()
            return proj_perp((Delta.T @ inv_dv) + (A_wt @ vp) / q_bar)
        op_ex = spla.LinearOperator((N, N), matvec=matvec_schur_plus_mix, dtype=np.float64)
        alpha_ex = max(0.0, float(spla.eigsh(op_ex, k=1, which="LA", tol=1e-4, maxiter=150, return_eigenvectors=False)[0]))
        tr_A = n7 * (1.0 + b0) + alpha_ex * (N - n7)
        num_q = (qMq + b0 * q2_sum) / q_bar
        ub_ex = (float(N) / (THETA7 ** r)) * (tr_A / num_q)
        if ub_ex < best_exact:
            best_exact, best_b0 = ub_ex, b0

    del A_wt, Delta
    gc.collect()
    return {
        "r": r, "mode": "dense" if dense else "sparse", "q_range": [q_lo, q_hi], "p_range": [p_lo, p_hi],
        "N": N, "q_bar": round(q_bar, 3), "norm_Delta": norm_delta, "lmax_mix": lmax_mix,
        "beta0_star": beta0_star, "UB_AMGM": ub_amgm, "UB_exact": best_exact, "best_b0": round(best_b0, 3),
        "elapsed_s": time.perf_counter() - tc,
    }


def eval_w14_1_real_set(name: str, S: np.ndarray, r: int) -> Dict[str, Any]:
    """Evaluate dense W14.1(1) (c=(1,1,1)) on real nonlinear independent set S subset C_7^{k+r}."""
    tc = time.perf_counter()
    N, d = S.shape
    k = d - r
    n7 = 7 ** r
    U_k = S[:, :k]
    Y_r = S[:, k:]
    pows = 7 ** np.arange(r - 1, -1, -1, dtype=np.int64)
    slice_id = Y_r @ pows  # length N in 0..n7-1
    q = np.bincount(slice_id, minlength=n7)
    T_idx = np.where(q > 0)[0]
    nT = len(T_idx)
    q_bar = float(N) / float(n7)

    # Edges of twin-clique lift H_S: u_k ~ u_k' in C_7^k (closed neighbor, distinct points in S)
    diff_k = np.minimum(np.abs(U_k[:, None, :] - U_k[None, :, :]), 7 - np.abs(U_k[:, None, :] - U_k[None, :, :]))
    A_H = np.all(diff_k <= 1, axis=2) & (~np.eye(N, dtype=bool))

    # Build A_wt and Delta on active slices T (with dense c=(1,1,1), w_s == 1.0, dropping complete blocks!)
    A_wt = np.zeros((N, N), dtype=np.float64)
    Delta = np.zeros((nT, N), dtype=np.float64)
    M0 = np.ones((nT, nT), dtype=np.float64)
    t_to_pos = {int(t): i for i, t in enumerate(T_idx)}
    by_slice = [np.where(slice_id == t)[0] for t in T_idx]
    n_drop = 0
    for i in range(nT):
        idx_i = by_slice[i]
        qi = len(idx_i)
        ti = T_idx[i]
        yi = np.array([(ti // int(pows[m])) % 7 for m in range(r)])
        for j in range(i + 1, nT):
            idx_j = by_slice[j]
            qj = len(idx_j)
            tj = T_idx[j]
            yj = np.array([(tj // int(pows[m])) % 7 for m in range(r)])
            d_r = np.minimum(np.abs(yi - yj), 7 - np.abs(yi - yj))
            if np.all(d_r <= 1):
                continue
            B = A_H[np.ix_(idx_i, idx_j)].astype(np.float64)
            p_ij = float(np.mean(B))
            bar_p = 1.0 - p_ij
            if bar_p <= 1e-9:
                M0[i, j] = M0[j, i] = 0.0
                n_drop += 1
                continue
            w_eff = 1.0 / bar_p
            A_wt[np.ix_(idx_i, idx_j)] = w_eff * B
            A_wt[np.ix_(idx_j, idx_i)] = w_eff * B.T
            Delta[i, idx_j] = (w_eff / math.sqrt(q_bar)) * (np.mean(B, axis=0) - p_ij)
            Delta[j, idx_i] = (w_eff / math.sqrt(q_bar)) * (np.mean(B, axis=1) - p_ij)

    # Project onto V_perp
    P_perp = np.eye(N)
    for idx_i in by_slice:
        qi = len(idx_i)
        P_perp[np.ix_(idx_i, idx_i)] -= 1.0 / qi
    mix_mat = (P_perp @ A_wt @ P_perp) / q_bar
    lmax_mix = max(0.0, float(np.linalg.eigvalsh(mix_mat)[-1]))
    norm_delta = float(np.linalg.norm(Delta, 2))

    # Exact W14.1(1) bound optimizing beta0 over grid
    ev_M0 = np.linalg.eigvalsh(M0)
    neg_shift = max(0.0, -float(ev_M0[0]))
    qT = q[T_idx].astype(np.float64)
    best_ub = float("inf")
    for b0 in [0.1, 0.3, 0.7, 1.5, 3.0, 6.0]:
        beff = b0 + neg_shift
        M_lift = M0 + beff * np.eye(nT)
        schur = Delta.T @ np.linalg.solve(M_lift, Delta)
        tot_mat = P_perp @ (schur + mix_mat) @ P_perp
        alpha_s = max(0.0, float(np.linalg.eigvalsh(tot_mat)[-1]))
        num_q = float(qT @ M_lift @ qT) / q_bar
        tr_A = n7 * (1.0 + beff) + alpha_s * (N - nT)
        th_lb = num_q / tr_A
        ub = (float(N) / (th_lb * (THETA7 ** r)))
        if ub < best_ub:
            best_ub = ub

    return {
        "name": name, "d": d, "r": r, "N": N, "T_cov": f"{nT}/{n7}", "n_drop": n_drop,
        "norm_Delta": norm_delta, "lmax_mix": lmax_mix, "W14_1_UB": best_ub,
        "elapsed_s": time.perf_counter() - tc,
    }


def run_w6_p1() -> Dict[str, Any]:
    print("=== Probe W6-P1: Irregular Unbalanced Thm W14.1(1) at r=3, 4 (Sparse & Dense) + Real S5/S6 ===")
    rng = np.random.default_rng(6565)
    blowups = []
    configs = [
        (3, 3, 7, 0.25, 0.45, False),
        (3, 6, 10, 0.25, 0.45, False),
        (4, 2, 4, 0.25, 0.45, False),
        (3, 6, 10, 0.15, 0.30, True),
        (4, 2, 3, 0.15, 0.30, True),
    ]
    for cfg in configs:
        rec = eval_w14_1_irregular_blowup(*cfg, rng=rng)
        blowups.append(rec)
        print(
            f"  [r={rec['r']} {rec['mode']:6s} q={rec['q_range']} N={rec['N']:4d}] "
            f"||Delta||={rec['norm_Delta']:.3f}, mix={rec['lmax_mix']:.3f}, b0*={rec['beta0_star']:.3f} | "
            f"UB_AMGM={rec['UB_AMGM']:.5f}, UB_exact={rec['UB_exact']:.5f} ({rec['elapsed_s']:.2f}s)"
        )

    # Real S5 (r=2) and interleaved S3 x S3 in C_7^6 (r=2, 3) — lazy-import lab_harness AFTER r=4 blowups!
    sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
    import lab_harness as lh
    wits = lh.load_witnesses(verify=False)
    real_rows = [eval_w14_1_real_set("S5", wits["S5"], r=2)]
    # Fast randomized greedy maximal independent set in C_7^6 (taking S5 x {0,2,4} seeded + greedy fill -> ~1100 pts!)
    # Actually C_7^6 has 117,649 vertices; S5 x {0, 2, 4} ALREADY gives 3 * 367 = 1,101 independent points in C_7^6!
    # Even better: take random coordinate-permuted S3 x S3 (33 * 33 = 1,089 pts) -> genuinely 6D with nontrivial r=2, 3!
    S3 = wits["S3"]
    S6_prod = np.array([np.concatenate([a, b]) for a in S3 for b in S3], dtype=np.int64)
    # Shuffle coordinates so r=2, 3 cuts across BOTH S3 factors!
    S6_mix = S6_prod[:, [0, 3, 1, 4, 2, 5]]
    real_rows.append(eval_w14_1_real_set("S3xS3_interleaved", S6_mix, r=2))
    real_rows.append(eval_w14_1_real_set("S3xS3_interleaved", S6_mix, r=3))
    for rr in real_rows:
        print(
            f"  [Real {rr['name']:17s} r={rr['r']} N={rr['N']:4d} T={rr['T_cov']}] "
            f"drop={rr['n_drop']:3d}, ||Delta||={rr['norm_Delta']:.3f}, mix={rr['lmax_mix']:.3f} | "
            f"W14.1 UB={rr['W14_1_UB']:.5f} ({rr['elapsed_s']:.2f}s)"
        )
    return {"blowups": blowups, "real_sets": real_rows}


# =============================================================================
# Probe W6-P2: 2-Cover & 2-Cluster q=4 (Scalar W14.1(2) vs Matrix Z_r x Gamma!)
# =============================================================================

def run_w6_p2() -> Dict[str, Any]:
    import cvxpy as cp
    print("\n=== Probe W6-P2: 2-Cover (q=2) & 2-Cluster (q=4) Transition + Matrix Compensator Z_r x Gamma ===")
    rng = np.random.default_rng(6666)
    etas = [0.0, 0.002, 0.01, 0.05, 0.10, 0.25, 0.50]

    # Helper to build base adjacency A_base of (C_7^c)^r
    def get_A_base(r: int) -> np.ndarray:
        pts, offs, _ = build_base_pairs(r, dense=False)
        n7 = 7 ** r
        pows = 7 ** np.arange(r - 1, -1, -1, dtype=np.int64)
        A = np.zeros((n7, n7), dtype=np.int8)
        for t in range(n7):
            nbrs = ((pts[t][None, :] + offs) % 7) @ pows
            A[t, nbrs] = 1
        return A

    # 1. 2-covers (q=2, d=1) at r=2 (exact SDP + W14.1(2)) and r=3 (W14.1(2) zero-SDP!)
    res_q2 = []
    for r in [2, 3]:
        A_base = get_A_base(r)
        n7 = 7 ** r
        th_r = THETA7 ** r
        u_pairs = np.argwhere(np.triu(A_base, 1) == 1)
        for eta in etas:
            # Build 2-cover: each base edge is I_2 (1-eta) or swap X_2 (eta)
            # On V_perp (dim n7, v_perp = (1,-1)/sqrt(2)), A_H|_{V_perp} = signed adjacency S_mat (entries +1 or -1)!
            swaps = (rng.random(len(u_pairs)) < eta)
            signs = np.where(swaps, -1.0, 1.0)
            S_mat = np.zeros((n7, n7), dtype=np.float64)
            S_mat[u_pairs[:, 0], u_pairs[:, 1]] = signs
            S_mat[u_pairs[:, 1], u_pairs[:, 0]] = signs
            mu = 1.0 - 2.0 * eta
            res_mat = S_mat - mu * A_base.astype(np.float64)
            alpha_res = max(0.0, float(np.linalg.eigvalsh(res_mat)[-1]))
            ub_w14 = (1.0 + mu * (th_r - 1.0) + alpha_res) / th_r

            sdp_rat = None
            if r == 2:
                # Exact Lovasz SDP on N = 98 via SCS
                N = 2 * n7
                A_H = np.zeros((N, N), dtype=np.int8)
                for (u, v), sw in zip(u_pairs, swaps):
                    B = np.array([[0, 1], [1, 0]], dtype=np.int8) if sw else np.eye(2, dtype=np.int8)
                    A_H[2 * u:2 * u + 2, 2 * v:2 * v + 2] = B
                    A_H[2 * v:2 * v + 2, 2 * u:2 * u + 2] = B.T
                ed = np.argwhere(np.triu(A_H, 1) == 1)
                X = cp.Variable((N, N), symmetric=True)
                prob = cp.Problem(cp.Maximize(cp.sum(X)), [X >> 0, cp.trace(X) == 1, X[ed[:, 0], ed[:, 1]] == 0])
                prob.solve(solver=cp.SCS, eps=1e-5, max_iters=3000)
                sdp_rat = float(N) / (float(prob.value) * th_r)
            res_q2.append({"r": r, "eta": eta, "mu": mu, "alpha_res": alpha_res, "W14_1_2_UB": ub_w14, "exact_SDP_rat": sdp_rat})
            if r == 2:
                print(f"  [q=2 r=2 eta={eta:5.3f}] exact_SDP_rat={sdp_rat:.5f} | W14.1(2) UB={ub_w14:.5f} (alpha_res={alpha_res:.3f})")
            else:
                print(f"  [q=2 r=3 eta={eta:5.3f}] W14.1(2) UB={ub_w14:.5f} (mu={mu:.3f}, alpha_res={alpha_res:.3f})")

    # 2. 2-Cluster q=4 (d=1, MIXING-WITHIN-CLUSTER Regime III model!):
    #    Two clusters {0,1} and {2,3}. On each base edge:
    #      - prob 1-eta: stay in clusters, independent random 2x2 perm (I or X) in each cluster!
    #      - prob eta:   cross between clusters, independent random 2x2 perm (0->{2,3}, 2->{0,1})!
    #    Compare:
    #      (i)  Scalar W14.1(2): mu * Z_r x P_perp  (mu = (1-2*eta)/3 on ALL 3 modes of P_perp!)
    #      (ii) MATRIX COMPENSATOR: Z_r x Gamma where Gamma = ((1-2*eta)/3) * v_1 v_1^T (rank-1 on inter-cluster mode ONLY!)
    #           Full-matrix PSD & zero-on-E(H) audit at r=2!
    #    Derivation of Matrix Compensator A_comp(Gamma):
    #      Let Gamma >= 0 be symmetric on V_perp_1 (3x3 in fiber basis, zero on 1_q).
    #      Set A_comp = J_{7^r} x P_0 + Z_r x Gamma + (alpha_res I_{V_perp} + A_base x Gamma - (1/(q-d)) A_H|_{V_perp}).
    #      CHECK ON E(H) (where (Z_r)_{t,t'} = -1 and (A_base)_{t,t'} = +1):
    #        Z_r x Gamma + A_base x Gamma == (-1 + 1) Gamma == 0 IDENTICALLY on EVERY base edge!!
    #        So on E(H), A_comp == P_0 - (1/(q-d)) B|_{V_perp} = (1/(q-d))(J_q - B) == 0 on E(H)!!
    #      CHECK PSD: Z_r >= 0 and Gamma >= 0 => Z_r x Gamma >= 0!
    #        And alpha_res := max(0, lmax((1/(q-d)) A_H|_{V_perp} - A_base x Gamma)) => remaining term >= 0!
    #      CHECK TRACE: Tr(A_comp) = 7^r * (1 + Tr(Gamma)*(th_r - 1) + (q - 1) * alpha_res)!
    #      CHECK BOUND: 4*7^r / (th(H) * th_r) <= (1 + Tr(Gamma)*(th_r - 1) + 3 * alpha_res) / th_r!!
    res_q4 = []
    # Orthonormal basis of V_perp_1 in R^4:
    #   v1 = (1, 1, -1, -1)/2 (inter-cluster), v2 = (1, -1, 0, 0)/sqrt(2), v3 = (0, 0, 1, -1)/sqrt(2)
    U_p1 = np.array([
        [0.5, 0.5, -0.5, -0.5],
        [1.0 / math.sqrt(2), -1.0 / math.sqrt(2), 0.0, 0.0],
        [0.0, 0.0, 1.0 / math.sqrt(2), -1.0 / math.sqrt(2)],
    ], dtype=np.float64).T  # 4 x 3
    P0_1 = np.ones((4, 4), dtype=np.float64) / 4.0
    Pp_1 = np.eye(4) - P0_1
    v1 = U_p1[:, 0:1]
    Gamma_unit = v1 @ v1.T  # rank-1 inter-cluster projector (Tr == 1!)

    for r in [2, 3]:
        A_base = get_A_base(r)
        n7 = 7 ** r
        th_r = THETA7 ** r
        Z_r = build_Z_r(r) if r == 2 else None
        u_pairs = np.argwhere(np.triu(A_base, 1) == 1)
        for eta in [0.0, 0.05, 0.25, 0.50]:
            # Build 4x4 permutation blocks B on each base edge (u, v)
            # Represent A_H|_{V_perp} directly in the 3*n7 orthonormal basis (kron(I_{n7}, U_p1))!
            # For each edge (u, v), B_3 = U_p1.T @ B @ U_p1 (3x3)!
            rows_p, cols_p, data_p = [], [], []
            B_list = []
            for (u, v) in u_pairs:
                cross = (rng.random() < eta)
                p1 = int(rng.integers(0, 2))
                p2 = int(rng.integers(0, 2))
                B = np.zeros((4, 4), dtype=np.float64)
                if not cross:
                    B[0, p1] = B[1, 1 - p1] = 1.0
                    B[2, 2 + p2] = B[3, 2 + (1 - p2)] = 1.0
                else:
                    B[0, 2 + p1] = B[1, 2 + (1 - p1)] = 1.0
                    B[2, p2] = B[3, 1 - p2] = 1.0
                if r == 2:
                    B_list.append((int(u), int(v), B))
                B3 = U_p1.T @ B @ U_p1  # 3x3
                for a in range(3):
                    for b in range(3):
                        if abs(B3[a, b]) > 1e-12:
                            rows_p.append(3 * u + a); cols_p.append(3 * v + b); data_p.append(B3[a, b])
                            rows_p.append(3 * v + b); cols_p.append(3 * u + a); data_p.append(B3[a, b])
            A_pp = sp.csr_matrix((data_p, (rows_p, cols_p)), shape=(3 * n7, 3 * n7), dtype=np.float64) / 3.0  # 1/(q-d) = 1/3!

            # (i) Scalar W14.1(2): mu = (1 - 2*eta) / 3 on ALL 3 modes (I_3)
            mu_s = (1.0 - 2.0 * eta) / 3.0
            A_base_sp = sp.csr_matrix(A_base, dtype=np.float64)
            M_scal = A_pp - mu_s * sp.kron(A_base_sp, sp.eye(3), format="csr")
            alpha_scal = max(0.0, float(spla.eigsh(M_scal, k=1, which="LA", tol=1e-11, return_eigenvectors=False)[0]))
            ub_scal = (1.0 + 3.0 * mu_s * (th_r - 1.0) + 3.0 * alpha_scal) / th_r

            # (ii) MATRIX COMPENSATOR Z_r x Gamma: Gamma = mu_s * e_1 e_1^T (Tr(Gamma) = mu_s, 3x smaller trace!!)
            E11 = sp.csr_matrix(([1.0], ([0], [0])), shape=(3, 3))
            M_mat = A_pp - mu_s * sp.kron(A_base_sp, E11, format="csr")
            alpha_mat = max(0.0, float(spla.eigsh(M_mat, k=1, which="LA", tol=1e-11, return_eigenvectors=False)[0]))
            ub_mat = (1.0 + mu_s * (th_r - 1.0) + 3.0 * alpha_mat) / th_r

            # Full N x N matrix audit at r=2 (verify min_eig >= -1e-12 AND max|A_comp|_{E(H)} == 0.0!)
            audit_min_eig, audit_edge_err = None, None
            if r == 2:
                N = 4 * n7
                A_H_full = np.zeros((N, N), dtype=np.float64)
                for u, v, B in B_list:
                    A_H_full[4 * u:4 * u + 4, 4 * v:4 * v + 4] = B
                    A_H_full[4 * v:4 * v + 4, 4 * u:4 * u + 4] = B.T
                P_p_full = np.kron(np.eye(n7), Pp_1)
                Gamma_4 = mu_s * Gamma_unit
                A_comp = (
                    np.kron(np.ones((n7, n7)), P0_1)
                    + np.kron(Z_r, Gamma_4)
                    + alpha_mat * P_p_full
                    + np.kron(A_base.astype(np.float64), Gamma_4)
                    - (P_p_full @ A_H_full @ P_p_full) / 3.0
                )
                audit_edge_err = float(np.max(np.abs(A_comp[A_H_full > 0.5])))
                audit_min_eig = float(np.linalg.eigvalsh(A_comp)[0])
                assert audit_edge_err < 1e-12 and audit_min_eig >= -1e-10, f"Audit failed: {audit_edge_err}, {audit_min_eig}"

            rec = {
                "r": r, "eta": eta, "mu_s": mu_s,
                "UB_scalar_W14_1_2": ub_scal, "UB_matrix_Gamma": ub_mat,
                "alpha_scal": alpha_scal, "alpha_mat": alpha_mat,
                "audit_min_eig": audit_min_eig, "audit_edge_err": audit_edge_err,
            }
            res_q4.append(rec)
            aud_s = f" [AUDIT: lmin={audit_min_eig:+.1e}, |A|_E={audit_edge_err:.1e}]" if r == 2 else ""
            print(
                f"  [2-cluster q=4 r={r} eta={eta:4.2f}] Scalar UB={ub_scal:.5f} -> "
                f"MATRIX Z_r x Gamma UB={ub_mat:.5f}{aud_s}"
            )
    return {"q2_covers": res_q2, "q4_two_cluster": res_q4}


# =============================================================================
# Probe W6-P3: 2-Coordinate C_7^2 Pair-Entropy Check for Boosting eps_crit
# =============================================================================

def run_w6_p3() -> Dict[str, Any]:
    print("\n=== Probe W6-P3: 2-Coordinate C_7^2 Pair-Entropy EML Check vs 1D H_max (crit = 1.747829 bits) ===")
    t0 = time.perf_counter()
    # Non-adjacent color subset pairs (I, B_I) in C_7^2 (49 vertices):
    # Include:
    #   (a) All 1D marginal pairs on coord 1 and coord 2 (matching 1D W14.2: {c} vs 4 non-adj, {c,c+1} vs 3 non-adj)
    #   (b) Genuine 2D pairs:
    #       - Single vertex {v} vs its 40 non-neighbors in C_7^2 (49 pairs)
    #       - 2x2 squares {c1,c1+1}x{c2,c2+1} vs their 33 non-neighbors (49 pairs)
    #       - 1x2 dominoes {c1}x{c2,c2+1} vs their 37 non-neighbors (49 pairs)
    pts = [(i, j) for i in range(7) for j in range(7)]
    adj = np.zeros((49, 49), dtype=bool)
    for a, (i1, j1) in enumerate(pts):
        for b, (i2, j2) in enumerate(pts):
            d1 = min(abs(i1 - i2), 7 - abs(i1 - i2))
            d2 = min(abs(j1 - j2), 7 - abs(j1 - j2))
            if d1 <= 1 and d2 <= 1:
                adj[a, b] = True

    pairs_I_B: List[Tuple[np.ndarray, np.ndarray]] = []
    # 1D marginals (coord 0 and coord 1)
    for coord in (0, 1):
        for c in range(7):
            I1 = np.array([idx for idx, p in enumerate(pts) if p[coord] == c], dtype=np.int64)
            B1 = np.where(~np.any(adj[I1], axis=0))[0]
            pairs_I_B.append((I1, B1))
            I2 = np.array([idx for idx, p in enumerate(pts) if p[coord] in (c, (c + 1) % 7)], dtype=np.int64)
            B2 = np.where(~np.any(adj[I2], axis=0))[0]
            pairs_I_B.append((I2, B2))
    # Genuine 2D pairs: singletons (49) and 2x2 squares (49)
    for a in range(49):
        I = np.array([a], dtype=np.int64)
        B = np.where(~adj[a])[0]
        pairs_I_B.append((I, B))
    for i in range(7):
        for j in range(7):
            I = np.array([((i + di) % 7) * 7 + ((j + dj) % 7) for di in (0, 1) for dj in (0, 1)], dtype=np.int64)
            B = np.where(~np.any(adj[I], axis=0))[0]
            pairs_I_B.append((I, B))

    # Build sparse indicator matrices M_I, M_B (n_cons x 49) for fast vectorized constraint eval!
    n_cons = len(pairs_I_B)
    M_I = np.zeros((n_cons, 49), dtype=np.float64)
    M_B = np.zeros((n_cons, 49), dtype=np.float64)
    for k_c, (I, B) in enumerate(pairs_I_B):
        M_I[k_c, I] = 1.0
        M_B[k_c, B] = 1.0

    # Also compute 1D H_max(eps) using identical SLSQP for exact apples-to-apples comparison!
    M1_I, M1_B = [], []
    for c in range(7):
        rI = np.zeros(7); rI[c] = 1.0
        rB = np.array([1.0 if min(abs(x - c), 7 - abs(x - c)) >= 2 else 0.0 for x in range(7)])
        M1_I.append(rI); M1_B.append(rB)
        rI2 = np.zeros(7); rI2[c] = 1.0; rI2[(c + 1) % 7] = 1.0
        rB2 = np.array([1.0 if min(abs(x - c), 7 - abs(x - c)) >= 2 and min(abs(x - (c + 1) % 7), 7 - abs(x - (c + 1) % 7)) >= 2 else 0.0 for x in range(7)])
        M1_I.append(rI2); M1_B.append(rB2)
    M1_I = np.array(M1_I); M1_B = np.array(M1_B)

    def solve_eml_entropy(MI: np.ndarray, MB: np.ndarray, eps: float, dim: int, n_starts: int = 3) -> Tuple[float, float]:
        rng_opt = np.random.default_rng(100 + dim)
        best_H = 0.0
        best_viol = 0.0
        for st in range(n_starts):
            if st == 0:
                # Start concentrated on {0,1}^d
                p0 = np.full(dim, 0.002)
                if dim == 7:
                    p0[[0, 1]] = 0.45; p0[[2, 6]] = 0.045
                else:
                    for i in (0, 1):
                        for j in (0, 1):
                            p0[i * 7 + j] = 0.22
                p0 /= np.sum(p0)
            else:
                p0 = rng_opt.dirichlet(np.ones(dim))

            def obj(p):
                pc = np.clip(p, 1e-15, 1.0)
                return float(np.sum(pc * np.log2(pc)))  # minimize -H(p)

            def cons_eml(p):
                a = np.clip(MI @ p, 0.0, 1.0)
                b = np.clip(MB @ p, 0.0, 1.0)
                rhs = ALPHA_M1 * np.sqrt(np.maximum(0.0, a * (1.0 - a) * b * (1.0 - b))) + 0.5 * eps
                return rhs - a * b  # >= 0

            res = minimize(
                obj, p0, method="SLSQP",
                bounds=[(0.0, 1.0)] * dim,
                constraints=[
                    {"type": "eq", "fun": lambda p: float(np.sum(p)) - 1.0},
                    {"type": "ineq", "fun": cons_eml},
                ],
                options={"maxiter": 250, "ftol": 1e-8},
            )
            if res.success:
                p_opt = np.clip(res.x, 0.0, 1.0)
                p_opt /= np.sum(p_opt)
                viol = max(0.0, float(-np.min(cons_eml(p_opt))))
                if viol < 1e-5:
                    H_val = -obj(p_opt)
                    if H_val > best_H:
                        best_H, best_viol = H_val, viol
        return best_H, best_viol

    crit_H = math.log2(7.0) / 1.606194  # 1.747829 bits
    rows = []
    for eps in [0.0, 0.002, 0.005, 0.01, 0.02, 0.05]:
        H1, v1 = solve_eml_entropy(M1_I, M1_B, eps, 7, n_starts=4)
        H2, v2 = solve_eml_entropy(M_I, M_B, eps, 49, n_starts=3)
        half_H2 = 0.5 * H2
        rec = {
            "eps": eps, "H1_max": H1, "half_H2_max": half_H2,
            "improvement_2D": H1 - half_H2,
            "ratio_1D": math.log2(7.0) / H1 if H1 > 0 else 0.0,
            "ratio_2D": math.log2(7.0) / half_H2 if half_H2 > 0 else 0.0,
            "beats_crit_1D": H1 < crit_H, "beats_crit_2D": half_H2 < crit_H,
        }
        rows.append(rec)
        print(
            f"  eps={eps:5.3f}: 1D H_max={H1:.6f} (m/r>={rec['ratio_1D']:.5f}) | "
            f"2D (1/2)H2={half_H2:.6f} (m/r>={rec['ratio_2D']:.5f}) | "
            f"gain={rec['improvement_2D']:+.6f} bits | beats_crit(2D)={rec['beats_crit_2D']}"
        )
    return {"crit_H_bits": crit_H, "rows": rows, "elapsed_s": time.perf_counter() - t0}


def main() -> None:
    t0 = time.perf_counter()
    p1 = run_w6_p1()
    p2 = run_w6_p2()
    p3 = run_w6_p3()
    out = {"elapsed_s": time.perf_counter() - t0, "W6_P1": p1, "W6_P2": p2, "W6_P3": p3}
    out_path = Path(__file__).with_name("probe_wild_g6_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved all W6-P1/P2/P3 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
