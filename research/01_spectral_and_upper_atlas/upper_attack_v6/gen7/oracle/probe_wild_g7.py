#!/usr/bin/env python3
"""
Gen 7 Phase B — Probes W7-P1, W7-P2, W7-P3 for `@theorist-wild` (#90):
  - W7-P1: W15.1/Cor W15.1b vs W15.2 vs W14.4 handover on perturbed balanced clusters
           H = 2 * ((C_7^c)^r x bar(K_2)) (q=4, d=2, m=2) across intra-cluster deletion fraction
           eps in {0.0, 0.01, 0.05, 0.15, 0.25} at r=2 (incl. exact SCS SDP!) and r=3!
  - W7-P2: (a) Push Thm W15.2 (q=1 spanning subgraphs H' subset (C_7^c)^r) to r = 4, 5 (N = 16,807!)
               at eps in {0.01, 0.02, 0.05} via exact FFT circulant + sparse missing-edge matvec!
           (b) Exact SCS SDP at r = 2 (N = 49) on partially-deleted coordinate arc cuts
               (keeping fraction eta in {0.0, 0.05, 0.10, 0.25, 0.50, 1.0} of crossing edges
               between {0,1,2} x Z_7 and {3,4,5,6} x Z_7) to calibrate Phase D weak-cut theorem!
  - W7-P3: Compare Thm W15.2 (UB_glob, UB_opt, ZERO dropped blocks!) vs Thm W14.1(1) on:
             * Real nonlinear sets: S5 (r=2), S3 x S3 interleaved (r=2, 3)
             * Irregular r=3 blowups (q in [3,6]) with 0%, 20%, and 50% forced-complete blocks!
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

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen6/oracle")
import probe_wild_g6 as pw6

PI = math.pi
THETA7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
C_OPT = (0.8815, 0.616, 0.403)
S_OPT = 1.0 + 2.0 * sum(C_OPT)  # 4.801


def circulant_1d_eigs(c_vec: Tuple[float, float, float]) -> np.ndarray:
    return np.array([1.0 + 2.0 * sum(c_vec[j - 1] * math.cos(2.0 * PI * j * w / 7.0) for j in range(1, 4)) for w in range(7)])


def build_base_eigs_r(r: int, c_vec: Tuple[float, float, float], dense: bool = False) -> Tuple[np.ndarray, np.ndarray]:
    r"""
    Return exact r-D FFT eigenvalues of:
      - M_1(c)^{otimes r} (all offsets including 0 and +-1)
      - A_base^{(c)} (ONLY base-edge offsets: {0,+-2,+-3}^r \ {0} for sparse, or ||s||_inf>=2 for dense!)
    """
    ev1_full = circulant_1d_eigs(c_vec)
    ev_full = ev1_full
    for _ in range(r - 1):
        ev_full = np.multiply.outer(ev_full, ev1_full)

    if not dense:
        # Sparse (C_7^c)^r: offsets in {0, +-2, +-3}^r \ {0}
        ev1_sp = circulant_1d_eigs((0.0, c_vec[1], c_vec[2]))
        ev_sp = ev1_sp
        for _ in range(r - 1):
            ev_sp = np.multiply.outer(ev_sp, ev1_sp)
        ev_base = ev_sp - 1.0  # subtract s = 0 term!
    else:
        # Dense (C_7^r)^c: all offsets EXCEPT {0, +-1}^r
        ev1_nb = circulant_1d_eigs((c_vec[0], 0.0, 0.0))
        ev_nb = ev1_nb
        for _ in range(r - 1):
            ev_nb = np.multiply.outer(ev_nb, ev1_nb)
        ev_base = ev_full - ev_nb
    return ev_full, ev_base


# =============================================================================
# Probe W7-P2(a): Thm W15.2 at r = 4, 5 (N = 16,807!) for eps in {0.01, 0.02, 0.05}
# =============================================================================

def eval_w15_2_spanning_r(r: int, eps: float, rng: np.random.Generator) -> Dict[str, Any]:
    """
    Exact ZERO-SDP Thm W15.2 on random eps-deleted spanning subgraph H' subset (C_7^c)^r (q=1)!
    Uses A_diff = eps_emp * A_base^{(c2,c3)} - A_missing^{(c2,c3)}:
      - A_base^{(c2,c3)} @ v via exact r-D FFT (ZERO memory!)
      - A_missing^{(c2,c3)} stored as compact float32 CSR (only eps-fraction of edges!)
    """
    tc = time.perf_counter()
    n7 = 7 ** r
    ev_full, ev_base = build_base_eigs_r(r, C_OPT, dense=False)
    # Build sparse list of base offsets s in {0, 2, 3, 4, 5}^r \ {0} with half-space symmetry (s < -s mod 7)
    pts_off = np.array(list(itertools.product([0, 2, 3, 4, 5], repeat=r)), dtype=np.int64)
    pts_off = pts_off[np.any(pts_off != 0, axis=1)]
    pows = 7 ** np.arange(r - 1, -1, -1, dtype=np.int64)
    # Keep canonical half of offsets (idx(s) < idx(-s mod 7)) so each unordered edge {x, x+s} is visited ONCE!
    s_idx = pts_off @ pows
    neg_idx = ((-pts_off) % 7) @ pows
    half_mask = s_idx < neg_idx
    half_offs = pts_off[half_mask]
    c_tab = np.array([1.0, C_OPT[0], C_OPT[1], C_OPT[2]], dtype=np.float64)
    d_abs = np.minimum(half_offs, 7 - half_offs)
    w_half = np.prod(c_tab[d_abs], axis=1)  # weight for each half-offset!

    # Sample missing edges via exact Binomial(n7, eps) per half-offset (O(eps * n_edges) time & memory!!)!
    # Note: for a fixed offset s, the n7 edges {(x, x+s)} are all DISTINCT!
    tot_base_w = 2.0 * float(n7) * float(np.sum(w_half))
    miss_w_sum = 0.0
    rows_m, cols_m, data_m = [], [], []
    # Precompute base-7 coordinates of 0..n7-1
    all_pts = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int16)
    for oi, (off, wv) in enumerate(zip(half_offs, w_half)):
        k_del = int(rng.binomial(n7, eps))
        if k_del == 0:
            continue
        u_sel = rng.choice(n7, size=k_del, replace=False).astype(np.int32)
        v_pts = (all_pts[u_sel] + off.astype(np.int16)) % 7
        v_sel = (v_pts.astype(np.int64) @ pows).astype(np.int32)
        w32 = np.full(k_del, np.float32(wv), dtype=np.float32)
        rows_m.append(u_sel); cols_m.append(v_sel); data_m.append(w32)
        rows_m.append(v_sel); cols_m.append(u_sel); data_m.append(w32)
        miss_w_sum += 2.0 * float(k_del) * float(wv)

    bar_p_w = miss_w_sum / tot_base_w  # exact empirical weighted missing-edge fraction!
    A_miss = sp.csr_matrix(
        (np.concatenate(data_m), (np.concatenate(rows_m), np.concatenate(cols_m))),
        shape=(n7, n7), dtype=np.float32,
    )
    del rows_m, cols_m, data_m, all_pts
    gc.collect()

    shape_r = (7,) * r

    # 1. Exact alpha_glob = max(0, (1/bar_p_w) * lmax(A_diff)) where A_diff = bar_p_w * A_base - A_miss!
    def mv_diff(v: np.ndarray) -> np.ndarray:
        av_base = np.fft.ifftn(np.fft.fftn(v.reshape(shape_r)) * ev_base).real.ravel()
        return bar_p_w * av_base - (A_miss @ v)

    op_diff = spla.LinearOperator((n7, n7), matvec=mv_diff, dtype=np.float64)
    lmax_diff = max(0.0, float(spla.eigsh(op_diff, k=1, which="LA", tol=1e-4, maxiter=200, return_eigenvectors=False)[0]))
    alpha_glob = lmax_diff / bar_p_w

    # 2. Exact alpha_opt = max(0, lmax((1/bar_p_w)*A_diff - J_slice)) where J_slice == M_1(c)^{otimes r} for q=1!
    def mv_opt(v: np.ndarray) -> np.ndarray:
        vf = np.fft.fftn(v.reshape(shape_r))
        av = np.fft.ifftn(vf * (ev_base - ev_full)).real.ravel()
        return av - (A_miss @ v) / bar_p_w

    op_opt = spla.LinearOperator((n7, n7), matvec=mv_opt, dtype=np.float64)
    alpha_opt = max(0.0, float(spla.eigsh(op_opt, k=1, which="LA", tol=1e-4, maxiter=200, return_eigenvectors=False)[0]))

    # Exact Thm W15.2 bounds (eq. 57-59 of gen7_proposal.md, q_t == 1, q_bar == 1):
    #   theta(H') >= (S(c)^r + alpha) / (1 + alpha) => ratio UB = (7^r / theta(C_7)^r) * (1 + alpha) / (S(c)^r + alpha)
    Sr = S_OPT ** r
    th_r = THETA7 ** r
    ub_glob = (float(n7) / th_r) * (1.0 + alpha_glob) / (Sr + alpha_glob)
    ub_opt = (float(n7) / th_r) * (1.0 + alpha_opt) / (Sr + alpha_opt)

    del A_miss
    gc.collect()
    return {
        "r": r, "N": n7, "eps_target": eps, "eps_w_emp": round(bar_p_w, 6),
        "lmax_diff": lmax_diff, "alpha_glob": alpha_glob, "alpha_opt": alpha_opt,
        "UB_glob": ub_glob, "UB_opt": ub_opt, "elapsed_s": time.perf_counter() - tc,
    }


# =============================================================================
# Probe W7-P1: Handover W15.1/W15.1b vs W15.2 vs W14.4 on Perturbed 2*((C_7^c)^r x bar(K_2))
# =============================================================================

def run_w7_p1() -> List[Dict[str, Any]]:
    import cvxpy as cp
    print("=== Probe W7-P1: W15.1b vs W15.2 vs W14.4 Handover on Perturbed 2*((C_7^c)^r x bar(K_2)) ===")
    rng = np.random.default_rng(7272)
    out = []
    # For H = 2 * H_1 where H_1 is a perturbed (C_7^c)^r x bar(K_2) (q=2, each base edge has 2x2 complete K_{2,2}
    # with independent deletion prob eps!):
    #   - Cor W15.1b: a base edge (t, t') stays in G_tw (full K_{2,2} intact) iff ALL 4 edges survive (prob (1-eps)^4),
    #     so missing Lovasz weight tilde_eps_Lov ~ 1 - (1-eps)^4!
    #     Exact Cor W15.1b embedding LB: k >= (theta(C_7)^{-r} + sqrt(tilde_eps_Lov))^{-1}!
    #   - Thm W15.2 on single cluster H_1 (q=2, since theta(2*H_1) = 2*theta(H_1) gives identical ratio!):
    #     bar_p_w ~ eps!
    #   - Thm W14.4 on full 2*H_1 (q=4, m=2, d_avg=2*(1-eps)): rank-1 Gamma on inter-cluster mode has
    #     Tr(Gamma) = 2*(1-eps) / (4 - 2*(1-eps)) = (1-eps) / (1+eps) < 1 for ALL eps > 0!!
    #   - Exact SCS SDP on H_1 (N = 2 * 49 = 98) at r = 2!
    M_lov_1 = pw6.build_M_lov_1d()
    for r in [2, 3]:
        n7 = 7 ** r
        th_r = THETA7 ** r
        ev_full, ev_base = build_base_eigs_r(r, C_OPT, dense=False)
        pts, offs, d_offs = pw6.build_base_pairs(r, dense=False)
        pows = 7 ** np.arange(r - 1, -1, -1, dtype=np.int64)
        c_tab = np.array([1.0, C_OPT[0], C_OPT[1], C_OPT[2]], dtype=np.float64)
        w_offs = np.prod(c_tab[d_offs], axis=1)
        A_base = np.zeros((n7, n7), dtype=np.int8)
        for t in range(n7):
            nbrs = ((pts[t][None, :] + offs) % 7) @ pows
            A_base[t, nbrs] = 1
        u_pairs = np.argwhere(np.triu(A_base, 1) == 1)
        # Weight w_e for each unordered base edge (u, v)
        d_uv = np.minimum(np.abs(pts[u_pairs[:, 0]] - pts[u_pairs[:, 1]]), 7 - np.abs(pts[u_pairs[:, 0]] - pts[u_pairs[:, 1]]))
        w_edges = np.prod(c_tab[d_uv], axis=1)
        tot_w = 2.0 * 4.0 * float(np.sum(w_edges))  # 4 entries per 2x2 block, both directions

        # Exact M_r^* edge weights for Cor W15.1b (all base edges have equal weight in M_r^*? Check M_r^* = (th_r M_Lov^r - J)?
        # In Cor W15.1b, M_r^* is nonnegative Lovasz dual on (C_7^c)^r: M_r^* = (1 / (7/th_7)^r) * ...
        # Wait: on (C_7^c)^r, missing Lovasz fraction tilde_eps_Lov = fraction of base edges missing K_{2,2} (for uniform deletions,
        # E[tilde_eps_Lov] == 1 - (1-eps)^4 identically!)
        for eps in [0.0, 0.01, 0.05, 0.15, 0.25]:
            # Sample 2x2 blocks for H_1 (q=2, N_1 = 2*n7)
            N1 = 2 * n7
            rows_m, cols_m, data_m = [], [], []
            miss_w = 0.0
            n_tw_intact = 0
            ed_H1 = []
            for (u, v), wv in zip(u_pairs, w_edges):
                B = (rng.random((2, 2)) >= eps).astype(np.int8)
                if int(np.sum(B)) == 4:
                    n_tw_intact += 1
                if r == 2:
                    for a in range(2):
                        for b in range(2):
                            if B[a, b] == 1:
                                ed_H1.append((2 * int(u) + a, 2 * int(v) + b))
                for a in range(2):
                    for b in range(2):
                        if B[a, b] == 0:
                            rows_m.append(2 * int(u) + a); cols_m.append(2 * int(v) + b); data_m.append(wv)
                            rows_m.append(2 * int(v) + b); cols_m.append(2 * int(u) + a); data_m.append(wv)
                            miss_w += 2.0 * wv

            eps_tw = 1.0 - float(n_tw_intact) / float(len(u_pairs))
            k_lb_w15_1b = 1.0 / ((1.0 / th_r) + math.sqrt(max(0.0, eps_tw)))
            bar_p_w = miss_w / tot_w

            # W15.2 on single cluster H_1 (q=2, q_bar=2):
            if bar_p_w < 1e-12:
                ub_w15_glob = 1.0
                ub_w15_opt = 1.0
            else:
                A_miss = sp.csr_matrix((data_m, (rows_m, cols_m)), shape=(N1, N1), dtype=np.float64)
                shape_r = (7,) * r
                # A_base^{blow} @ v: sum within each 2-slice -> base FFT -> broadcast back!
                def apply_circ_blow(v: np.ndarray, ev_k: np.ndarray) -> np.ndarray:
                    V = v.reshape(n7, 2)
                    s = np.sum(V, axis=1)
                    out_s = np.fft.ifftn(np.fft.fftn(s.reshape(shape_r)) * ev_k).real.ravel()
                    return np.repeat(out_s, 2)

                def mv_diff(v: np.ndarray) -> np.ndarray:
                    return bar_p_w * apply_circ_blow(v, ev_base) - (A_miss @ v)

                lmax_d = max(0.0, float(spla.eigsh(spla.LinearOperator((N1, N1), matvec=mv_diff), k=1, which="LA", tol=1e-4, return_eigenvectors=False)[0]))
                a_glob = lmax_d / (2.0 * bar_p_w)

                def mv_opt(v: np.ndarray) -> np.ndarray:
                    return (apply_circ_blow(v, ev_base - ev_full) - (A_miss @ v) / bar_p_w) / 2.0

                a_opt = max(0.0, float(spla.eigsh(spla.LinearOperator((N1, N1), matvec=mv_opt), k=1, which="LA", tol=1e-4, return_eigenvectors=False)[0]))
                Sr = S_OPT ** r
                ub_w15_glob = (float(N1) / th_r) * (n7 + N1 * a_glob) / (N1 * Sr + N1 * a_glob)
                ub_w15_opt = (float(N1) / th_r) * (n7 + N1 * a_opt) / (N1 * Sr + N1 * a_opt)

            # W14.4 analytic Tr(Gamma) limit on 2 * H_1 (q=4, m=2, d_eff = 2*(1-eps)):
            tr_gam_asymp = (1.0 - eps) / (1.0 + eps)

            # Exact SCS SDP on H_1 (N1 = 98) at r = 2
            sdp_rat = None
            if r == 2:
                ed = np.array(ed_H1, dtype=np.int64)
                X = cp.Variable((N1, N1), symmetric=True)
                prob = cp.Problem(cp.Maximize(cp.sum(X)), [X >> 0, cp.trace(X) == 1, X[ed[:, 0], ed[:, 1]] == 0])
                prob.solve(solver=cp.SCS, eps=1e-5, max_iters=3000)
                sdp_rat = float(N1) / (float(prob.value) * th_r)

            rec = {
                "r": r, "eps": eps, "eps_tw": round(eps_tw, 5), "k_lb_W15_1b": round(k_lb_w15_1b, 3),
                "crit_1_606r": round(1.606194 * r, 3), "W15_1b_forbids": k_lb_w15_1b > 1.606194 * r,
                "W15_2_UB_glob": ub_w15_glob, "W15_2_UB_opt": ub_w15_opt,
                "W14_4_TrGamma_lim": round(tr_gam_asymp, 4), "exact_SDP_r2": sdp_rat,
            }
            out.append(rec)
            sdp_s = f" | SDP={sdp_rat:.5f}" if sdp_rat is not None else ""
            print(
                f"  [r={r} eps={eps:4.2f}] W15.1b: eps_tw={eps_tw:.4f} -> k>={k_lb_w15_1b:5.2f} (crit={1.6062*r:.2f}, kill={rec['W15_1b_forbids']}) | "
                f"W15.2: glob={ub_w15_glob:.4f}, opt={ub_w15_opt:.4f} | W14.4 lim={tr_gam_asymp:.4f}{sdp_s}"
            )
    return out


# =============================================================================
# Probe W7-P2(b): Exact SCS SDP on Partially-Deleted Coordinate Arc Cuts (r = 2, N = 49)
# =============================================================================

def run_w7_p2_weak_cut() -> List[Dict[str, Any]]:
    import cvxpy as cp
    print("\n=== Probe W7-P2(b): Exact SCS SDP on Partially-Deleted Coordinate Arc Cut (r=2, N=49) ===")
    rng = np.random.default_rng(7373)
    r = 2
    n7 = 49
    th2 = THETA7 ** 2
    pts, offs, _ = pw6.build_base_pairs(r, dense=False)
    pows = np.array([7, 1], dtype=np.int64)
    A_base = np.zeros((n7, n7), dtype=np.int8)
    for t in range(n7):
        nbrs = ((pts[t][None, :] + offs) % 7) @ pows
        A_base[t, nbrs] = 1
    # Coordinate-0 arc cut: S = {x0 in {0,1,2}} x Z_7 (size 21), S_bar = {3,4,5,6} x Z_7 (size 28)
    in_S = (pts[:, 0] <= 2)
    u_pairs = np.argwhere(np.triu(A_base, 1) == 1)
    is_cross = (in_S[u_pairs[:, 0]] != in_S[u_pairs[:, 1]])
    out = []
    for eta in [0.0, 0.05, 0.10, 0.25, 0.50, 1.0]:
        # Keep ALL intra-side edges; keep each cross-cut edge independently with probability eta!
        keep = (~is_cross) | (rng.random(len(u_pairs)) < eta)
        ed = u_pairs[keep]
        X = cp.Variable((n7, n7), symmetric=True)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), [X >> 0, cp.trace(X) == 1, X[ed[:, 0], ed[:, 1]] == 0])
        prob.solve(solver=cp.SCS, eps=1e-6, max_iters=4000)
        th_H = float(prob.value)
        rat = float(n7) / (th_H * th2)
        # Check exact cut-edge density
        eta_emp = float(np.sum(keep & is_cross)) / float(np.sum(is_cross))
        rec = {"eta": eta, "eta_emp": round(eta_emp, 4), "theta_H": th_H, "ratio": rat}
        out.append(rec)
        print(f"  [Arc-cut r=2 eta={eta:4.2f} (emp={eta_emp:.3f})] theta(H')={th_H:.5f} | ratio={rat:.6f} (W15.3 eta=0 UB=0.5906)")
    return out


# =============================================================================
# Probe W7-P3: Thm W15.2 vs W14.1(1) on Real S5, S3xS3, & Irregular Blowups w/ Complete Blocks
# =============================================================================

def eval_w15_2_general_graph(
    A_H: np.ndarray,
    slice_id: np.ndarray,
    r: int,
    dense: bool = True,
) -> Dict[str, Any]:
    """Exact Thm W15.2 (UB_glob, UB_opt, ZERO dropped blocks!) on any N-vertex graph H -> (C_7^r)^c or (C_7^c)^r."""
    N = A_H.shape[0]
    n7 = 7 ** r
    q_bar = float(N) / float(n7)
    q = np.bincount(slice_id, minlength=n7).astype(np.float64)
    c_vec = (1.0, 1.0, 1.0) if dense else C_OPT
    c_tab = np.array([1.0, c_vec[0], c_vec[1], c_vec[2]], dtype=np.float64)
    pts = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int64)
    diff_t = np.minimum(np.abs(pts[:, None, :] - pts[None, :, :]), 7 - np.abs(pts[:, None, :] - pts[None, :, :]))
    W_full = np.prod(c_tab[diff_t], axis=2)  # n7 x n7
    if dense:
        is_base = np.any(diff_t >= 2, axis=2)
    else:
        is_base = np.all(diff_t != 1, axis=2) & np.any(diff_t >= 2, axis=2)
    W_base = np.where(is_base, W_full, 0.0)

    # Expand W_full and W_base to N x N via slice_id
    J_slice = W_full[np.ix_(slice_id, slice_id)]
    A_base_blow = W_base[np.ix_(slice_id, slice_id)]
    A_H_wt = A_H * A_base_blow
    tot_base = float(np.sum(A_base_blow))
    tot_H = float(np.sum(A_H_wt))
    bar_p_w = 1.0 - (tot_H / tot_base)
    A_diff = A_H_wt - (1.0 - bar_p_w) * A_base_blow

    lmax_diff = max(0.0, float(np.linalg.eigvalsh(A_diff)[-1]))
    alpha_glob = lmax_diff / (q_bar * bar_p_w)
    M_opt = (A_diff / (q_bar * bar_p_w)) - (J_slice / q_bar)
    alpha_opt = max(0.0, float(np.linalg.eigvalsh(M_opt)[-1]))

    qMq = float(q @ W_full @ q) / q_bar
    th_r = THETA7 ** r
    th_lb_glob = (qMq + N * alpha_glob) / (n7 + N * alpha_glob)
    th_lb_opt = (qMq + N * alpha_opt) / (n7 + N * alpha_opt)
    return {
        "bar_p_w": round(bar_p_w, 5), "alpha_glob": alpha_glob, "alpha_opt": alpha_opt,
        "UB_glob": float(N) / (th_lb_glob * th_r), "UB_opt": float(N) / (th_lb_opt * th_r),
    }


def run_w7_p3() -> Dict[str, Any]:
    print("\n=== Probe W7-P3: Thm W15.2 vs W14.1(1) on Real S5, S3xS3 & Irregular Blowups w/ Complete Blocks ===")
    sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
    import lab_harness as lh
    wits = lh.load_witnesses(verify=False)

    # 1. Real S5 (r=2) and S3 x S3 interleaved (r=2, 3)
    real_out = []
    S3 = wits["S3"]
    S6_mix = np.array([np.concatenate([a, b]) for a in S3 for b in S3], dtype=np.int64)[:, [0, 3, 1, 4, 2, 5]]
    for name, S, r in [("S5", wits["S5"], 2), ("S3xS3_inter", S6_mix, 2), ("S3xS3_inter", S6_mix, 3)]:
        tc = time.perf_counter()
        N, d = S.shape
        k = d - r
        U_k, Y_r = S[:, :k], S[:, k:]
        pows = 7 ** np.arange(r - 1, -1, -1, dtype=np.int64)
        slice_id = Y_r @ pows
        diff_k = np.minimum(np.abs(U_k[:, None, :] - U_k[None, :, :]), 7 - np.abs(U_k[:, None, :] - U_k[None, :, :]))
        A_H = (np.all(diff_k <= 1, axis=2) & (~np.eye(N, dtype=bool))).astype(np.float64)
        res = eval_w15_2_general_graph(A_H, slice_id, r, dense=True)
        res["name"] = name; res["r"] = r; res["N"] = N; res["elapsed_s"] = time.perf_counter() - tc
        real_out.append(res)
        print(
            f"  [Real {name:11s} r={r} N={N:4d}] bar_p_w={res['bar_p_w']:.4f} | "
            f"W15.2 UB_glob={res['UB_glob']:.5f}, UB_opt={res['UB_opt']:.5f} ({res['elapsed_s']:.2f}s)"
        )

    # 2. Irregular r=3 sparse blowups (q in [3,6]) with 0%, 20%, and 50% FORCED-COMPLETE blocks!
    rng = np.random.default_rng(7474)
    r = 3
    n7 = 343
    pts, offs, d_offs = pw6.build_base_pairs(r, dense=False)
    pows = 7 ** np.arange(r - 1, -1, -1, dtype=np.int64)
    c_tab = np.array([1.0, C_OPT[0], C_OPT[1], C_OPT[2]], dtype=np.float64)
    w_offs = np.prod(c_tab[d_offs], axis=1)
    ev_full, ev_base = build_base_eigs_r(r, C_OPT, dense=False)
    comp_out = []
    for f_comp in [0.0, 0.20, 0.50]:
        tc = time.perf_counter()
        q = rng.integers(3, 7, size=n7, dtype=np.int64)
        N = int(np.sum(q))
        q_bar = float(N) / float(n7)
        off_v = np.concatenate([[0], np.cumsum(q)])
        slice_id = np.repeat(np.arange(n7, dtype=np.int64), q)
        rows_a, cols_a, data_a = [], [], []
        tot_base_w, tot_H_w = 0.0, 0.0
        for t in range(n7):
            qt, ot = int(q[t]), int(off_v[t])
            nbrs = ((pts[t][None, :] + offs) % 7) @ pows
            m_gt = nbrs > t
            for tp, wv in zip(nbrs[m_gt], w_offs[m_gt]):
                tp = int(tp); qtp = int(q[tp]); otp = int(off_v[tp])
                tot_base_w += 2.0 * qt * qtp * float(wv)
                if rng.random() < f_comp:
                    B = np.ones((qt, qtp), dtype=np.int8)
                else:
                    B = (rng.random((qt, qtp)) < float(rng.uniform(0.25, 0.45))).astype(np.int8)
                ii, jj = np.nonzero(B)
                if len(ii) > 0:
                    tot_H_w += 2.0 * len(ii) * float(wv)
                    rows_a.append(ot + ii); cols_a.append(otp + jj); data_a.append(np.full(len(ii), float(wv)))
                    rows_a.append(otp + jj); cols_a.append(ot + ii); data_a.append(np.full(len(ii), float(wv)))
        bar_p_w = 1.0 - tot_H_w / tot_base_w
        A_H_wt = sp.csr_matrix((np.concatenate(data_a), (np.concatenate(rows_a), np.concatenate(cols_a))), shape=(N, N))

        def apply_circ_irr(v: np.ndarray, ev_k: np.ndarray) -> np.ndarray:
            s = np.bincount(slice_id, weights=v, minlength=n7)
            out_s = np.fft.ifftn(np.fft.fftn(s.reshape((7, 7, 7))) * ev_k).real.ravel()
            return out_s[slice_id]

        def mv_d(v: np.ndarray) -> np.ndarray:
            return (A_H_wt @ v) - (1.0 - bar_p_w) * apply_circ_irr(v, ev_base)

        lmax_d = max(0.0, float(spla.eigsh(spla.LinearOperator((N, N), matvec=mv_d), k=1, which="LA", tol=1e-4, return_eigenvectors=False)[0]))
        a_glob = lmax_d / (q_bar * bar_p_w)

        def mv_o(v: np.ndarray) -> np.ndarray:
            return ((A_H_wt @ v) - (1.0 - bar_p_w) * apply_circ_irr(v, ev_base)) / (q_bar * bar_p_w) - apply_circ_irr(v, ev_full) / q_bar

        a_opt = max(0.0, float(spla.eigsh(spla.LinearOperator((N, N), matvec=mv_o), k=1, which="LA", tol=1e-4, return_eigenvectors=False)[0]))
        q_hat = np.abs(np.fft.fftn(q.reshape((7, 7, 7)).astype(np.float64))) ** 2
        qMq = float(np.sum(ev_full * q_hat)) / float(n7) / q_bar
        th3 = THETA7 ** 3
        ub_glob = (float(N) / th3) * (n7 + N * a_glob) / (qMq + N * a_glob)
        ub_opt = (float(N) / th3) * (n7 + N * a_opt) / (qMq + N * a_opt)
        rec = {"f_complete": f_comp, "N": N, "bar_p_w": round(bar_p_w, 4), "UB_glob": ub_glob, "UB_opt": ub_opt, "elapsed_s": time.perf_counter() - tc}
        comp_out.append(rec)
        print(
            f"  [Irreg r=3 q=[3,6] complete={100*f_comp:4.0f}% N={N}] bar_p_w={bar_p_w:.4f} | "
            f"W15.2 UB_glob={ub_glob:.5f}, UB_opt={ub_opt:.5f} ({rec['elapsed_s']:.2f}s)"
        )
    return {"real_sets": real_out, "complete_block_blowups": comp_out}


def main() -> None:
    t0 = time.perf_counter()
    # Run r=4,5 spanning W7-P2(a) FIRST before importing cvxpy/ortools so RAM stays tiny!
    print("=== Probe W7-P2(a): Thm W15.2 (q=1 Spanning Subgraphs) at r = 4, 5 (N = 16,807!) ===")
    rng = np.random.default_rng(7575)
    p2a = []
    for r, eps_list in [(4, [0.02, 0.05, 0.10]), (5, [0.01, 0.02, 0.05])]:
        for eps in eps_list:
            rec = eval_w15_2_spanning_r(r, eps, rng)
            p2a.append(rec)
            print(
                f"  [r={r} N={rec['N']:5d} eps={eps:4.2f} (emp={rec['eps_w_emp']:.4f})] "
                f"UB_glob={rec['UB_glob']:.5f}, UB_opt={rec['UB_opt']:.5f} "
                f"{'<-- < 1.0 ZERO SDP!' if rec['UB_opt'] < 1.0 else ''} ({rec['elapsed_s']:.2f}s)"
            )
    p1 = run_w7_p1()
    p2b = run_w7_p2_weak_cut()
    p3 = run_w7_p3()
    out = {"elapsed_s": time.perf_counter() - t0, "W7_P2a_spanning": p2a, "W7_P1": p1, "W7_P2b_weak_cut": p2b, "W7_P3": p3}
    out_path = Path(__file__).with_name("probe_wild_g7_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved all W7-P1/P2/P3 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
