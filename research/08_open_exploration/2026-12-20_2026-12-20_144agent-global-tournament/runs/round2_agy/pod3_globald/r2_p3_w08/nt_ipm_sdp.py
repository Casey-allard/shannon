#!/usr/bin/env python3
"""High-precision Nesterov-Todd Mehrotra Predictor-Corrector Interior-Point Solver
(pure NumPy/SciPy + BLAS3 Accelerate dsyrk/Cholesky) for block-diagonal SDPs of the form:

    min   c^T x
    s.t.  A_lin x + s_lin = b_lin,          s_lin >= 0
          A_j x   + svec(S_j) = b_j,        S_j in S_+^{m_j}   (j = 1..K)

Uses the exact column-major upper-triangular sqrt(2)-scaled svec convention
matching Clarabel.rs, enabling zero-conversion cross-checks against CLARABEL
and independent eigenvalue/residual certification.
"""
from __future__ import annotations

import math
import time
from typing import Any

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp


def _pack_cm(M: np.ndarray, tri_r: np.ndarray, tri_c: np.ndarray, cm_idx: np.ndarray, cm_scale: np.ndarray) -> np.ndarray:
    out = np.empty(len(cm_idx), dtype=float)
    out[cm_idx] = M[tri_r, tri_c] * cm_scale
    return out


def _unvec_cm(v: np.ndarray, m: int) -> np.ndarray:
    M = np.zeros((m, m), dtype=float)
    inv_s2 = 1.0 / math.sqrt(2.0)
    pos = 0
    for c in range(m):
        if c > 0:
            val = v[pos:pos + c] * inv_s2
            M[:c, c] = val
            M[c, :c] = val
            pos += c
        M[c, c] = v[pos]
        pos += 1
    return M


def _max_step_psd(M_tilde: np.ndarray, dM_tilde: np.ndarray, sig_inv_sqrt: np.ndarray) -> float:
    """Largest alpha in (0, 1] such that diag(sig) + alpha * dM_tilde >= 0.
    Equivalently: I + alpha * (sig^{-1/2} dM_tilde sig^{-1/2}) >= 0.
    """
    S = (sig_inv_sqrt[:, None] * dM_tilde) * sig_inv_sqrt[None, :]
    S = 0.5 * (S + S.T)
    min_ev = float(np.min(la.eigvalsh(S)))
    if min_ev >= 0.0:
        return 1.0
    return min(1.0, -1.0 / min_ev)


def solve_nt_ipm(
    c: np.ndarray,
    A_lin: sp.csc_matrix | None,
    b_lin: np.ndarray | None,
    blocks: list[dict[str, Any]],
    *,
    tol: float = 1e-8,
    max_iter: int = 80,
    verbose: bool = True,
    step_frac: float = 0.99,
    checkpoint_path: str | None = None,
) -> dict[str, Any]:
    """Solve min c^T x s.t. A_lin x + s_l = b_l (s_l>=0), A_j x + s_j = b_j (S_j>=0).

    Each block dict must have: size, n_svec, const_svec (= b_j), sr, sc, sv (representing
    B_j such that A_j = -B_j, i.e. S_j = const_svec + B_j x >= 0).
    """
    t_start = time.perf_counter()
    n = len(c)
    m_lin = 0 if A_lin is None else A_lin.shape[0]
    has_lin = m_lin > 0
    if has_lin:
        A_lin_csr = A_lin.tocsr()
        A_lin_csc = A_lin.tocsc()
    else:
        A_lin_csr = None
        A_lin_csc = None
        b_lin = np.empty(0, dtype=float)

    SQRT2 = math.sqrt(2.0)
    INV_SQRT2 = 1.0 / SQRT2

    # Precompute per-block geometry and variable-sparse groupings for fast G^{-1} B_t G^{-T}!
    blk_meta = []
    tot_svec = 0
    tot_m_psd = 0
    for blk in blocks:
        m = int(blk["size"])
        ns = int(blk["n_svec"])
        tri_r, tri_c = np.triu_indices(m)
        cm_idx = ((tri_c * (tri_c + 1)) // 2 + tri_r).astype(np.int32)
        cm_scale = np.where(tri_r == tri_c, 1.0, SQRT2)
        inv_cm_scale = np.where(tri_r == tri_c, 1.0, INV_SQRT2)
        # Map each svec index to (row, col)
        sv_r = np.empty(ns, dtype=np.int32)
        sv_c = np.empty(ns, dtype=np.int32)
        sv_r[cm_idx] = tri_r
        sv_c[cm_idx] = tri_c
        # Build symmetric sparse triples (r, c, val) for B_j (unscaled!)
        sr = blk["sr"]
        sc = blk["sc"]
        sv = blk["sv"]
        br = sv_r[sr]
        bc = sv_c[sr]
        diag_mask = br == bc
        bval = np.where(diag_mask, sv, sv * INV_SQRT2)
        # Also store A_j = -B_j as CSR for fast residuals / matvecs
        A_j = sp.csr_matrix((-sv, (sr, sc)), shape=(ns, n))
        # Build symmetric matrix entries for each variable t?
        # Even faster: sort by (sc, sr) and pack symmetric triples for vectorized G^{-1} B_t G^{-T}!
        order = np.argsort(sc, kind="stable")
        sc_s = sc[order]
        br_s = br[order]
        bc_s = bc[order]
        bv_s = bval[order]
        active_cols, col_starts, col_counts = np.unique(sc_s, return_index=True, return_counts=True)
        # Store CSR-like arrays for symmetric B_j in (col -> entries)
        blk_meta.append({
            "name": blk["name"],
            "m": m,
            "ns": ns,
            "offset": tot_svec,
            "b": blk["const_svec"].astype(float),
            "A": A_j,
            "A_T": A_j.T.tocsr(),
            "tri_r": tri_r,
            "tri_c": tri_c,
            "cm_idx": cm_idx,
            "cm_scale": cm_scale,
            # For fast congruence: store symmetric (r, c, v) grouped by variable t!
            "sc_s": sc_s,
            "br_s": br_s,
            "bc_s": bc_s,
            "bv_s": bv_s,
            "active_cols": active_cols,
            "col_starts": col_starts,
            "col_counts": col_counts,
            # Full upper-tri mapping for svec pack/unpack
            "sv_r": sv_r,
            "sv_c": sv_c,
            "is_offdiag": (sv_r != sv_c),
        })
        tot_svec += ns
        tot_m_psd += m

    nu = m_lin + tot_m_psd
    # Preallocate the single big scaled matrix C_all (m_lin + tot_svec, n) for ONE BLAS3 dsyrk!
    C_all = np.zeros((m_lin + tot_svec, n), dtype=float)
    # Wait: linear part can be done via sparse A_tilde.T @ A_tilde directly so C_all only holds PSD!
    C_psd = np.zeros((tot_svec, n), dtype=float)

    # Precompute fast congruence helper:
    # We want to compute C_j[svec_pos, t] = -svec(G_inv @ B_{j,t} @ G_inv.T)
    # Note: for a symmetric matrix B_{j,t} with entries (r_k, c_k, v_k) (only r_k <= c_k):
    #   (G_inv @ B @ G_inv.T)_{p, q} = sum_k v_k * (g_p[r_k] g_q[c_k] + (1 if r_k!=c_k else 0) g_p[c_k] g_q[r_k])
    # Wait: write that as a BLAS2/BLAS3 operation per block!
    # Let Gi = G_inv (shape m x m). Then for ALL active cols simultaneously:
    # If we collect for a chunk of cols, OR loop over active_cols (only ~3000 cols, avg 12 nnz!):
    # Wait: better to write it as ONE matrix multiply for all nonzero rows of Gi!
    # For each entry (t, r, c, v):
    #   Let F = Gi[:, r] * v (if r==c) else ...
    # Actually: for a fixed block j, compute for each col t:
    #   Let B_t have unique active rows U. Slice Gi_U = Gi[:, U] (m x u).
    #   Compute M_t = Gi_U @ (B_t_dense_UU @ Gi_U.T) — u is tiny (avg 4..10)!
    # Even simpler and 100% vectorized: group B_{j} by (row r) instead of (col t)!
    # Since B_{j,t} is symmetric: sum_t (B_t @ Gi.T) — no, we can just pre-index symmetric triples per block
    # and run a tiny loop over active cols with zero python dicts!
    for bm in blk_meta:
        # Build symmetric (r, c, v) with r <= c already stored; duplicate off-diagonals for matrix multiply!
        # Wait: even faster if we store CSR-grouped list of (r_sub, c_sub, v_sub) per active col,
        # OR simply use unique row/col indices!
        m = bm["m"]
        ac = bm["active_cols"]
        cs = bm["col_starts"]
        cc = bm["col_counts"]
        br_s = bm["br_s"]
        bc_s = bm["bc_s"]
        bv_s = bm["bv_s"]
        # Store compact tuple list for super-fast C-speed access? Test numpy loop first!
        # Better: precompute sparse matrix K_j mapping flat entry index -> (t, ...)?
        # For m <= 60 and len(ac) <= 3161, loop over ac computing W = (G_r @ B_small) @ G_r.T takes ~0.01s!
        col_data = []
        # Also build a single matrix of shape (m, m) for each? No, use dense tiny arrays!
        for idx_a in range(len(ac)):
            t = int(ac[idx_a])
            s0 = int(cs[idx_a])
            s1 = s0 + int(cc[idx_a])
            rs = br_s[s0:s1]
            cs_i = bc_s[s0:s1]
            vs = bv_s[s0:s1]
            # Wait: check if a block is ALL entries of t!
            u_idx = np.unique(np.concatenate([rs, cs_i]))
            if len(u_idx) == 1:
                col_data.append((t, u_idx, np.array([[float(np.sum(vs))]])))
            else:
                # map rs, cs_i to local 0..len(u_idx)-1
                lr = np.searchsorted(u_idx, rs)
                lc = np.searchsorted(u_idx, cs_i)
                M_loc = np.zeros((len(u_idx), len(u_idx)), dtype=float)
                np.add.at(M_loc, (lr, lc), vs)
                off = lr != lc
                if np.any(off):
                    np.add.at(M_loc, (lc[off], lr[off]), vs[off])
                col_data.append((t, u_idx, M_loc))
        bm["col_data"] = col_data

    # Initialize primal-dual point strictly inside cones:
    # x = 0, s_l = 1, y_l = 1, S_j = I, Y_j = I (standard infeasible start)
    x = np.zeros(n, dtype=float)
    s_l = np.ones(m_lin, dtype=float)
    y_l = np.ones(m_lin, dtype=float)
    S_list = [np.eye(bm["m"], dtype=float) for bm in blk_meta]
    Y_list = [np.eye(bm["m"], dtype=float) for bm in blk_meta]

    norm_b = math.sqrt(float(np.sum(b_lin * b_lin)) + sum(float(np.sum(bm["b"] * bm["b"])) for bm in blk_meta))
    norm_b = max(1.0, norm_b)
    norm_c = max(1.0, float(la.norm(c)))

    if verbose:
        print(
            f"[NT-IPM] n={n}, m_lin={m_lin}, psd_blks={len(blk_meta)} "
            f"(max={max(bm['m'] for bm in blk_meta)}, sum_svec={tot_svec}), tol={tol:.1e}"
        )
        print("  iter |     pobj      |     dobj      |   rel_gap  |  rel_pres  |  rel_dres  |    mu     |  alpha_p/d | time(s)")

    # Helper to compute residuals
    def compute_residuals():
        rp_l = (A_lin_csr @ x + s_l - b_lin) if has_lin else np.empty(0, dtype=float)
        rd = c.copy()
        if has_lin:
            rd += A_lin_csc.T @ y_l
        rp_s = []
        p_norm2 = float(np.sum(rp_l * rp_l))
        for j, bm in enumerate(blk_meta):
            sv_S = _pack_cm(S_list[j], bm["tri_r"], bm["tri_c"], bm["cm_idx"], bm["cm_scale"])
            sv_Y = _pack_cm(Y_list[j], bm["tri_r"], bm["tri_c"], bm["cm_idx"], bm["cm_scale"])
            rp_j = bm["A"] @ x + sv_S - bm["b"]
            rp_s.append(rp_j)
            p_norm2 += float(np.sum(rp_j * rp_j))
            rd += bm["A_T"] @ sv_Y
        p_obj = float(c @ x)
        d_obj = -float(b_lin @ y_l) if has_lin else 0.0
        for j, bm in enumerate(blk_meta):
            sv_Y = _pack_cm(Y_list[j], bm["tri_r"], bm["tri_c"], bm["cm_idx"], bm["cm_scale"])
            d_obj -= float(bm["b"] @ sv_Y)
        gap = abs(p_obj - d_obj)
        rel_gap = gap / max(1.0, abs(p_obj), abs(d_obj))
        rel_p = math.sqrt(p_norm2) / norm_b
        rel_d = float(la.norm(rd)) / norm_c
        return rp_l, rp_s, rd, p_obj, d_obj, gap, rel_gap, rel_p, rel_d

    # Main NT loop
    status = "MaxIterations"
    final_metrics: dict[str, Any] = {}
    it_done = 0

    for it in range(1, max_iter + 1):
        it_done = it
        t_it = time.perf_counter()
        rp_l, rp_s, rd, p_obj, d_obj, gap, rel_gap, rel_p, rel_d = compute_residuals()
        mu_sum = float(np.sum(s_l * y_l)) if has_lin else 0.0
        for j in range(len(blk_meta)):
            mu_sum += float(np.sum(S_list[j] * Y_list[j]))
        mu = mu_sum / nu

        if verbose:
            print(
                f"  {it:4d} | {p_obj:13.6f} | {d_obj:13.6f} | {rel_gap:10.2e} | "
                f"{rel_p:10.2e} | {rel_d:10.2e} | {mu:9.2e} |",
                end="",
                flush=True,
            )

        if max(rel_gap, rel_p, rel_d) <= tol:
            if verbose:
                print(f" CONVERGED | {time.perf_counter()-t_start:6.2f}s")
            status = "Solved"
            break

        # 1. Compute NT scaling matrices G_j, G_j^{-1}, G_j^T, G_j^{-T}, and Sigma_j for every block
        nt_data = []
        C_psd.fill(0.0)
        for j, bm in enumerate(blk_meta):
            m = bm["m"]
            S = 0.5 * (S_list[j] + S_list[j].T)
            Y = 0.5 * (Y_list[j] + Y_list[j].T)
            Ls = la.cholesky(S, lower=True, check_finite=False)
            Ly = la.cholesky(Y, lower=True, check_finite=False)
            # SVD of Ly^T @ Ls = U diag(sig) Vt
            U, sig, Vt = la.svd(Ly.T @ Ls, full_matrices=True, check_finite=False)
            sig = np.maximum(sig, 1e-16)
            inv_sqrt_sig = 1.0 / np.sqrt(sig)
            sqrt_sig = np.sqrt(sig)
            # G = Ls @ Vt.T @ diag(sig^{-1/2})
            # G_inv = diag(sig^{-1/2}) @ U.T @ Ly.T
            # Verify: G_inv @ S @ G_inv.T = diag(sig) and G.T @ Y @ G = diag(sig)!
            G = (Ls @ Vt.T) * inv_sqrt_sig[None, :]
            G_inv = (U.T @ Ly.T) * inv_sqrt_sig[:, None]
            # Wait: check G_inv @ G == I!
            # G_inv @ G = sig^{-1/2} U^T (Ly^T Ls) V sig^{-1/2} = sig^{-1/2} sig sig^{-1/2} = I! EXACT!
            G_T = G.T
            G_inv_T = G_inv.T

            # Transform primal residual rp_j -> rp_tilde = svec(G_inv @ unvec(rp_j) @ G_inv.T)
            Rp_mat = _unvec_cm(rp_s[j], m)
            Rp_tilde_mat = G_inv @ Rp_mat @ G_inv_T
            Rp_tilde_mat = 0.5 * (Rp_tilde_mat + Rp_tilde_mat.T)

            # Fill C_psd[off:off+ns, :] with A_tilde = -svec(G_inv @ B_{j,t} @ G_inv.T)
            off = bm["offset"]
            ns = bm["ns"]
            tr = bm["tri_r"]
            tc = bm["tri_c"]
            ci = bm["cm_idx"]
            cs = bm["cm_scale"]
            # Fast batch congruence for all active columns of this block!
            block_view = C_psd[off:off + ns, :]
            # Actually for each col_data entry (t, u_idx, M_loc):
            # W = -G_inv[:, u_idx] @ (M_loc @ G_inv[:, u_idx].T)
            # pack W into block_view[:, t]
            for t, u_idx, M_loc in bm["col_data"]:
                Gu = G_inv[:, u_idx]
                W = -(Gu @ M_loc) @ Gu.T
                block_view[ci, t] = W[tr, tc] * cs

            nt_data.append((G, G_T, G_inv, G_inv_T, sig, sqrt_sig, inv_sqrt_sig, Rp_tilde_mat))

        # 2. Assemble exact SPD Schur complement H = A_tilde_lin^T A_tilde_lin + C_psd^T C_psd
        # Apple Accelerate C_psd.T @ C_psd is 2x-2.6x faster than scipy.linalg.blas.dsyrk!
        H = C_psd.T @ C_psd
        if has_lin:
            inv_d = np.sqrt(y_l / s_l)
            d_l = 1.0 / inv_d
            A_l_tilde = sp.diags(inv_d, format="csr") @ A_lin_csr
            H_lin = (A_l_tilde.T @ A_l_tilde).toarray()
            H += H_lin
            s_l_tilde = np.sqrt(s_l * y_l)  # == y_l_tilde
            rp_l_tilde = rp_l * inv_d
        else:
            d_l = np.empty(0, dtype=float)
            inv_d = np.empty(0, dtype=float)
            A_l_tilde = None
            s_l_tilde = np.empty(0, dtype=float)
            rp_l_tilde = np.empty(0, dtype=float)

        # Tiny diagonal regularization for numerical safety near optimality
        diag_reg = max(1e-14, 1e-13 * float(np.max(np.diag(H))))
        H[np.diag_indices(n)] += diag_reg
        try:
            L_H, low_H = la.cho_factor(H, lower=True, check_finite=False, overwrite_a=True)
        except la.LinAlgError:
            H = C_psd.T @ C_psd
            if has_lin:
                H += H_lin
            H[np.diag_indices(n)] += 1e-10 * float(np.max(np.diag(H)))
            L_H, low_H = la.cho_factor(H, lower=True, check_finite=False, overwrite_a=True)

        # Helper to solve one RHS given (rhs_l, list of rhs_j_mat)
        def solve_dir(rhs_l_vec, rhs_j_mats):
            # rhs_x = -rd - A_l_tilde^T (rhs_l + rp_l_tilde) - sum_j A_j_tilde^T (rhs_j + rp_j_tilde)
            rhs_x = -rd.copy()
            if has_lin:
                rhs_x -= A_l_tilde.T @ (rhs_l_vec + rp_l_tilde)
            rhs_psd_flat = np.empty(tot_svec, dtype=float)
            for j, bm in enumerate(blk_meta):
                off, ns = bm["offset"], bm["ns"]
                M_tot = rhs_j_mats[j] + nt_data[j][7]
                rhs_psd_flat[off:off + ns] = _pack_cm(M_tot, bm["tri_r"], bm["tri_c"], bm["cm_idx"], bm["cm_scale"])
            rhs_x -= C_psd.T @ rhs_psd_flat
            dx = la.cho_solve((L_H, low_H), rhs_x, check_finite=False)
            # Recover slacks and duals in NT-scaled space:
            if has_lin:
                ds_l_t = -(rp_l_tilde + A_l_tilde @ dx)
                dy_l_t = rhs_l_vec - ds_l_t
            else:
                ds_l_t = np.empty(0, dtype=float)
                dy_l_t = np.empty(0, dtype=float)
            Ax_t = C_psd @ dx
            ds_j_t = []
            dy_j_t = []
            for j, bm in enumerate(blk_meta):
                off, ns = bm["offset"], bm["ns"]
                ds_vec = -(Ax_t[off:off + ns])
                ds_mat = _unvec_cm(ds_vec, bm["m"]) - nt_data[j][7]
                ds_mat = 0.5 * (ds_mat + ds_mat.T)
                dy_mat = rhs_j_mats[j] - ds_mat
                dy_mat = 0.5 * (dy_mat + dy_mat.T)
                ds_j_t.append(ds_mat)
                dy_j_t.append(dy_mat)
            return dx, ds_l_t, dy_l_t, ds_j_t, dy_j_t

        # 3. Predictor (affine-scaling) step
        rhs_l_aff = -s_l_tilde if has_lin else np.empty(0, dtype=float)
        rhs_j_aff = [np.diag(-nt_data[j][4]) for j in range(len(blk_meta))]
        dx_a, ds_l_a, dy_l_a, ds_j_a, dy_j_a = solve_dir(rhs_l_aff, rhs_j_aff)

        # Max affine step length
        ap_a = 1.0
        ad_a = 1.0
        if has_lin:
            neg_p = ds_l_a < 0.0
            if np.any(neg_p):
                ap_a = min(ap_a, float(np.min(-s_l_tilde[neg_p] / ds_l_a[neg_p])))
            neg_d = dy_l_a < 0.0
            if np.any(neg_d):
                ad_a = min(ad_a, float(np.min(-s_l_tilde[neg_d] / dy_l_a[neg_d])))
        for j in range(len(blk_meta)):
            inv_sq = nt_data[j][6]
            ap_a = min(ap_a, _max_step_psd(None, ds_j_a[j], inv_sq))
            ad_a = min(ad_a, _max_step_psd(None, dy_j_a[j], inv_sq))

        # Affine mu
        mu_aff_sum = 0.0
        if has_lin:
            mu_aff_sum += float(np.sum((s_l_tilde + ap_a * ds_l_a) * (s_l_tilde + ad_a * dy_l_a)))
        for j in range(len(blk_meta)):
            sig = nt_data[j][4]
            Sp_a = np.diag(sig) + ap_a * ds_j_a[j]
            Yd_a = np.diag(sig) + ad_a * dy_j_a[j]
            mu_aff_sum += float(np.sum(Sp_a * Yd_a))
        mu_aff = max(0.0, mu_aff_sum / nu)
        sigma_c = (mu_aff / max(mu, 1e-30)) ** 3
        sigma_c = min(0.9, max(1e-5, sigma_c))
        # Use full Mehrotra predictor-corrector (classic HKM/NT)
        corr_w = 1.0

        # 4. Corrector (combined Mehrotra) step
        if has_lin:
            rhs_l_c = -s_l_tilde + (sigma_c * mu - corr_w * ds_l_a * dy_l_a) / np.maximum(s_l_tilde, 1e-30)
        else:
            rhs_l_c = np.empty(0, dtype=float)
        rhs_j_c = []
        for j in range(len(blk_meta)):
            sig = nt_data[j][4]
            R = -corr_w * (ds_j_a[j] @ dy_j_a[j] + dy_j_a[j] @ ds_j_a[j])
            R[np.diag_indices(len(sig))] += 2.0 * (sigma_c * mu - sig * sig)
            denom = sig[:, None] + sig[None, :]
            rhs_m = R / denom
            rhs_m = 0.5 * (rhs_m + rhs_m.T)
            rhs_j_c.append(rhs_m)

        dx, ds_l_t, dy_l_t, ds_j_t, dy_j_t = solve_dir(rhs_l_c, rhs_j_c)

        # Max combined step length (common step keeps r_p, r_d, mu in exact balance!)
        ap = 1.0
        ad = 1.0
        if has_lin:
            neg_p = ds_l_t < 0.0
            if np.any(neg_p):
                ap = min(ap, float(np.min(-s_l_tilde[neg_p] / ds_l_t[neg_p])))
            neg_d = dy_l_t < 0.0
            if np.any(neg_d):
                ad = min(ad, float(np.min(-s_l_tilde[neg_d] / dy_l_t[neg_d])))
        for j in range(len(blk_meta)):
            inv_sq = nt_data[j][6]
            ap = min(ap, _max_step_psd(None, ds_j_t[j], inv_sq))
            ad = min(ad, _max_step_psd(None, dy_j_t[j], inv_sq))
        # Separate steps clamped within 2.5x keeps convergence fast AND balanced!
        ap = min(1.0, step_frac * ap)
        ad = min(1.0, step_frac * ad)
        if ap > 2.5 * ad:
            ap = 2.5 * ad
        elif ad > 2.5 * ap:
            ad = 2.5 * ap

        # Update iterates (map back from NT-scaled space to original space!)
        # Backtrack slightly if numerical roundoff makes any S_j or Y_j barely non-PD
        if has_lin:
            while ap > 1e-12 and np.min(s_l + ap * (d_l * ds_l_t)) <= 0.0:
                ap *= 0.8
            while ad > 1e-12 and np.min(y_l + ad * (dy_l_t * inv_d)) <= 0.0:
                ad *= 0.8

        dS_list = [G_i @ ds_j_t[j] @ G_i.T for j, (G_i, _, _, _, _, _, _, _) in enumerate(nt_data)]
        dY_list = [GiT_i @ dy_j_t[j] @ Gi_i for j, (_, _, Gi_i, GiT_i, _, _, _, _) in enumerate(nt_data)]

        def _all_pd(mats, dmats, alpha):
            for M, dM in zip(mats, dmats):
                T = 0.5 * ((M + alpha * dM) + (M + alpha * dM).T)
                try:
                    la.cholesky(T, lower=True, check_finite=False)
                except la.LinAlgError:
                    return False
            return True

        while ap > 1e-12 and not _all_pd(S_list, dS_list, ap):
            ap *= 0.8
        while ad > 1e-12 and not _all_pd(Y_list, dY_list, ad):
            ad *= 0.8

        x = x + ap * dx
        if has_lin:
            s_l = s_l + ap * (d_l * ds_l_t)
            y_l = y_l + ad * (dy_l_t * inv_d)
        for j in range(len(blk_meta)):
            S_list[j] = 0.5 * ((S_list[j] + ap * dS_list[j]) + (S_list[j] + ap * dS_list[j]).T)
            Y_list[j] = 0.5 * ((Y_list[j] + ad * dY_list[j]) + (Y_list[j] + ad * dY_list[j]).T)

        if verbose:
            print(f" {ap:.2f}/{ad:.2f} | {time.perf_counter()-t_it:5.2f}s", flush=True)
        if checkpoint_path and (it % 10 == 0):
            import pickle
            with open(checkpoint_path, "wb") as _cf:
                pickle.dump({"it": it, "x": x, "s_l": s_l, "y_l": y_l, "pobj": p_obj, "dobj": d_obj}, _cf)

    # Final independent verification
    rp_l, rp_s, rd, p_obj, d_obj, gap, rel_gap, rel_p, rel_d = compute_residuals()
    min_p_lin = float(np.min(s_l)) if has_lin else 0.0
    min_d_lin = float(np.min(y_l)) if has_lin else 0.0
    min_p_eig = float("inf")
    min_d_eig = float("inf")
    worst_p = ""
    worst_d = ""
    for j, bm in enumerate(blk_meta):
        ep = float(np.min(la.eigvalsh(0.5 * (S_list[j] + S_list[j].T))))
        ed = float(np.min(la.eigvalsh(0.5 * (Y_list[j] + Y_list[j].T))))
        if ep < min_p_eig:
            min_p_eig = ep
            worst_p = bm["name"]
        if ed < min_d_eig:
            min_d_eig = ed
            worst_d = bm["name"]
    max_p_res = max(
        float(np.max(np.abs(rp_l))) if has_lin else 0.0,
        max(float(np.max(np.abs(r))) for r in rp_s) if rp_s else 0.0,
    )
    max_d_res = float(np.max(np.abs(rd)))

    # Dual upper bound on -c^T x (if maximizing -c^T x):
    return {
        "status": status,
        "iterations": it_done,
        "solve_seconds": round(time.perf_counter() - t_start, 4),
        "pobj": p_obj,
        "dobj": d_obj,
        "x": x,
        "s_l": s_l,
        "y_l": y_l,
        "S_list": S_list,
        "Y_list": Y_list,
        "receipt": {
            "solver": "NT-IPM-BLAS3",
            "status": "optimal" if status == "Solved" else status.lower(),
            "min_dual_eig": min(min_d_eig, min_d_lin),
            "min_dual_psd_eig": min_d_eig,
            "min_dual_lin": min_d_lin,
            "worst_dual_block": worst_d,
            "min_primal_eig": min(min_p_eig, min_p_lin),
            "min_primal_psd_eig": min_p_eig,
            "min_primal_lin": min_p_lin,
            "worst_primal_block": worst_p,
            "max_primal_residual": max_p_res,
            "max_dual_residual": max_d_res,
            "max_eq_residual": max(max_p_res, max_d_res),
            "rel_primal_residual": rel_p,
            "rel_dual_residual": rel_d,
            "duality_gap": gap,
            "rel_duality_gap": rel_gap,
        },
    }


def _build_lin_constraints(dat: Any, *, add_box: bool = True, add_3pt_rlt: bool = True, add_clique_2pt: bool = False, add_clique_cc: bool = False):
    import terwilliger_bd as tb
    nZ, n2, n3 = dat.nZ_indep, dat.n2_S0p, dat.n3_indep
    lin_r, lin_c, lin_v, lin_b = [], [], [], []
    def add_le(terms, rhs):
        r = len(lin_b)
        for col, val in terms:
            if val != 0.0:
                lin_r.append(r); lin_c.append(col); lin_v.append(val)
        lin_b.append(rhs)
    for t in range(nZ):
        add_le([(t, -1.0)], 0.0)
    if add_box:
        for i in range(1, n2):
            add_le([(i, 1.0), (0, -1.0)], 0.0)
            add_le([(0, 2.0), (i, -1.0)], 1.0)
    if add_3pt_rlt:
        for k3 in range(n3):
            t = n2 + k3
            iu, iv, iuv = dat.orb3_edges[k3]
            for ei in sorted({iu, iv, iuv}):
                add_le([(t, 1.0), (ei, -1.0)], 0.0)
            comb = {0: 3.0, t: 1.0}
            for ei in (iu, iv, iuv):
                comb[ei] = comb.get(ei, 0.0) - 1.0
            add_le(list(comb.items()), 1.0)
    if add_clique_2pt or add_clique_cc:
        crows, _ = tb.build_clique_rows_2pt(dat)
        L = 2 ** dat.d
        if add_clique_2pt:
            for r in crows:
                nz = np.flatnonzero(r)
                add_le([(0, -1.0)] + [(int(i), float(r[i])) for i in nz], 0.0)
                add_le([(0, float(L + 1))] + [(int(i), -float(r[i])) for i in nz], 1.0)
        if add_clique_cc:
            import itertools
            q, d = dat.q, dat.d
            Q = list(itertools.product((0, 1), repeat=d))
            seen_cc = set()
            for w in itertools.product(range(q), repeat=d):
                r = np.zeros(n2, dtype=float)
                for u in Q:
                    for v in Q:
                        diff = tuple((w[j] + v[j] - u[j]) % q for j in range(d))
                        co = tb._canon_2pt(diff, q)
                        ai = dat.orb2_all_idx[co]
                        si = dat.orb2_all_to_S0p.get(ai, -1)
                        if si >= 0:
                            r[si] += 1.0
                key = tuple(int(z) for z in r)
                if key not in seen_cc:
                    seen_cc.add(key)
                    nz = np.flatnonzero(r)
                    add_le([(0, float(2 * L))] + [(int(i), -float(r[i])) for i in nz], 1.0)
    A_lin = sp.csc_matrix((lin_v, (lin_r, lin_c)), shape=(len(lin_b), nZ))
    b_lin = np.array(lin_b, dtype=float)
    return A_lin, b_lin


if __name__ == "__main__":
    import sys
    sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
    import terwilliger_bd as tb
    print("=== NT-IPM-BLAS3 Cross-Check vs Clarabel on C_5^1, C_5^2, C_7^1, C_7^2, C_7^3 ===")
    for q, d, ref in ((5, 1, 2.0), (5, 2, 5.0), (7, 1, 3.0), (7, 2, 10.25928290), (7, 3, 35.12730702)):
        dat = tb.build_terwilliger_bd(q, d, verbose=False)
        A_lin, b_lin = _build_lin_constraints(dat)
        c = np.zeros(dat.nZ_indep); c[0] = -float(dat.N)
        res = solve_nt_ipm(c, A_lin, b_lin, dat.blocks, tol=1e-9, verbose=(d == 3))
        rc = res["receipt"]
        print(
            f"  C_{q}^{d}: theta3 = {-res['pobj']:.8f} (ub {-res['dobj']:.8f}, ref {ref:.8f}, diff {abs(-res['pobj']-ref):.2e}) | "
            f"{res['status']} it={res['iterations']} t={res['solve_seconds']:.2f}s "
            f"d_eig={rc['min_dual_eig']:.2e} p_eig={rc['min_primal_eig']:.2e} res={rc['max_eq_residual']:.2e} gap={rc['rel_duality_gap']:.2e}"
        )
