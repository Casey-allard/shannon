#!/usr/bin/env python3
"""
probe_sparse_bohr_and_chain.py — Cycle 7 Worlds 2 & 3 Probe (`@lab-coder`)

Part (a) — World 3: Sparse-Weight Bohr-Set Covering & Single-Character theta(C7^n[B(xi, w)])
  1. Hamming-weight distribution (wt = 1..n) of heavy 2col(c2=0) characters across
     C7_sq(10), C7_cube(all 1,016 orbits), C7_p4(108), C7_p5(367).
  2. Sparse-weight (wt <= 2, <= 3, <= 4) K=1,2,3 1-D Bohr band covering & K=2,3 box covering.
  3. Exact single-character Lovasz theta(C7^n[B(xi, w)]) (w=3,4,5) for wt=1..n characters
     on C7_sq (n=2), C7_cube (n=3), and ker(xi)-reduced C7_p4 (n=4), vs dense (w/7)*th7^n.

Part (b) — World 2: Recursive m x m Lovasz Slice Gram Matrix G^{(k)}_{a,b} Across Depths k=1..n
  Computes G^{(k)}_{a,b}(p) = <1_{I_{p,a}}, M_1^{ox(n-k)} 1_{I_{p,b}}> across k=1..n
  on C5_sq(5), C5_p4(25) (controls) and C7_sq(10), C7_cube(33 + Orbits #91, #205), C7_p4(108), C7_p5(367).
  Tracks off-diagonal ratios (d=1, d=2, d=3) vs Lovasz M_1, rank, sum(G)/Tr(G), and per-step slack.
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

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE6_CODER = C7_NEW_MATH / "cycle6" / "coder"
for _p in (C7_NEW_MATH, CYCLE6_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_bohr_dichotomy_qn import induced_adj, theta_scs  # noqa: E402
from probe_idempotent_conv import build_c5_p4_25  # noqa: E402


# ---------------------------------------------------------------------------
# Part (a): World 3 — Sparse-Weight Bohr Characters & Exact theta(B(xi, w))
# ---------------------------------------------------------------------------

def classify_z7_modes(n: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return coords (7^n, n), wt, c1, c2, c3, and boolean mask is_2col_c2_0."""
    coords = np.array(np.unravel_index(np.arange(7 ** n), (7,) * n), dtype=np.int64).T
    d = np.minimum(coords, 7 - coords)
    c1 = np.sum(d == 1, axis=1)
    c2 = np.sum(d == 2, axis=1)
    c3 = np.sum(d == 3, axis=1)
    wt = c1 + c2 + c3
    is_2col_c2_0 = (c2 == 0) & (c1 >= 1) & (c3 >= 1)
    return coords, wt, c1, c2, c3, is_2col_c2_0


def spectrum_by_weight(pts_batch: np.ndarray, n: int) -> Dict[str, Any]:
    """
    pts_batch: shape (B, |I|, n) or (|I|, n). Computes W(xi)/|I|^2 stratified by wt and 2col(c2=0).
    """
    single = pts_batch.ndim == 2
    if single:
        pts_batch = pts_batch[None, :, :]
    B, N, _ = pts_batch.shape
    coords, wt, c1, c2, c3, is_2col = classify_z7_modes(n)

    ind = np.zeros((B,) + (7,) * n, dtype=np.float64)
    b_idx = np.repeat(np.arange(B)[:, None], N, axis=1)
    idx_tuple = (b_idx,) + tuple(pts_batch[:, :, j] for j in range(n))
    ind[idx_tuple] = 1.0

    axes = tuple(range(1, n + 1))
    W = (np.abs(np.fft.fftn(ind, axes=axes)) ** 2).reshape(B, -1) / float(N * N)
    W[:, 0] = -1.0  # exclude DC

    # Top overall mode
    top_all_idx = np.argmax(W, axis=1)
    top_all_val = W[np.arange(B), top_all_idx]
    top_all_wt = wt[top_all_idx]

    # Top 2col(c2=0) mode
    W_2col = np.where(is_2col[None, :], W, -1.0)
    top_2c_idx = np.argmax(W_2col, axis=1)
    top_2c_val = W[np.arange(B), top_2c_idx]
    top_2c_wt = wt[top_2c_idx]

    by_wt: Dict[str, Any] = {}
    for w in range(1, n + 1):
        mask_w = (wt == w)
        mask_w2c = is_2col & mask_w
        row_w: Dict[str, Any] = {
            "count_all": int(mask_w.sum()),
            "count_2col": int(mask_w2c.sum()),
            "max_all_mean": float(np.max(W[:, mask_w], axis=1).mean()) if mask_w.any() else 0.0,
            "max_all_min": float(np.max(W[:, mask_w], axis=1).min()) if mask_w.any() else 0.0,
            "max_all_max": float(np.max(W[:, mask_w], axis=1).max()) if mask_w.any() else 0.0,
        }
        if mask_w2c.any():
            vals = np.max(W[:, mask_w2c], axis=1)
            row_w.update({
                "max_2col_mean": float(vals.mean()),
                "max_2col_min": float(vals.min()),
                "max_2col_max": float(vals.max()),
            })
        by_wt[str(w)] = row_w

    wt_hist_top_2col = {str(w): int(np.sum(top_2c_wt == w)) for w in range(2, n + 1)}
    return {
        "B": B,
        "N": N,
        "top_all_val_mean": float(top_all_val.mean()),
        "top_all_wt_hist": {str(w): int(np.sum(top_all_wt == w)) for w in range(1, n + 1)},
        "top_2col_val_mean": float(top_2c_val.mean()),
        "top_2col_val_min": float(top_2c_val.min()),
        "top_2col_val_max": float(top_2c_val.max()),
        "top_2col_wt_hist": wt_hist_top_2col,
        "by_wt": by_wt,
    }


def _canonical_projective_reps(vecs: np.ndarray) -> np.ndarray:
    """Keep one representative per +/- scalar multiple mod 7 (for undirected Bohr bands)."""
    reps: List[np.ndarray] = []
    seen = set()
    for v in vecs:
        nz = np.flatnonzero(v)
        if len(nz) == 0:
            continue
        first = int(v[nz[0]])
        inv = pow(first, 5, 7)  # F_7^{-1}
        vn = tuple(int((int(x) * inv) % 7) for x in v)
        if vn not in seen:
            seen.add(vn)
            reps.append(np.array(vn, dtype=np.int64))
    return np.array(reps, dtype=np.int64) if reps else np.zeros((0, vecs.shape[1]), dtype=np.int64)


def greedy_1d_band_cover(
    pts_batch: np.ndarray,
    n: int,
    w: int,
    wt_max: int,
    k_max: int = 3,
    only_2col: bool = False,
) -> Dict[str, Any]:
    """
    Greedy K-union of 1-D Bohr bands B(xi, s; w) = {x : (xi.x - s) mod 7 in {0..w-1}}
    for characters xi with 1 <= wt(xi) <= wt_max.
    Returns min/mean/max capture fractions across batch for K=1..k_max.
    """
    if pts_batch.ndim == 2:
        pts_batch = pts_batch[None, :, :]
    B, N, _ = pts_batch.shape
    coords, wt, _, _, _, is_2col = classify_z7_modes(n)
    mask = (wt >= 1) & (wt <= wt_max)
    if only_2col:
        mask &= is_2col
    reps = _canonical_projective_reps(coords[mask])
    if len(reps) == 0:
        return {"n_chars": 0, "captures": {}}

    # Precompute residue (B, N, M) in 0..6
    res = np.einsum("bni,mi->bnm", pts_batch, reps) % 7  # (B, N, M)
    arc = np.arange(w, dtype=np.int64)
    # Build bands mask (7*M, B, N): wait keep memory small -> loop over B!
    caps = np.zeros((B, k_max), dtype=np.int64)
    for b in range(B):
        rb = res[b]  # (N, M)
        # Build (7*M, N) boolean membership matrix
        bands = []
        for s in range(7):
            bands.append(np.isin((rb - s) % 7, arc).T)  # (M, N)
        mat = np.vstack(bands)  # (7*M, N)
        unc = np.ones(N, dtype=bool)
        got = 0
        for k in range(k_max):
            if got == N:
                caps[b, k:] = N
                break
            counts = mat[:, unc].sum(axis=1)
            best_i = int(np.argmax(counts))
            unc &= ~mat[best_i]
            got = N - int(unc.sum())
            caps[b, k] = got

    out: Dict[str, Any] = {"n_chars": int(len(reps)), "K": {}}
    for k in range(k_max):
        frac = caps[:, k].astype(float) / float(N)
        out["K"][str(k + 1)] = {
            "min_count": int(caps[:, k].min()),
            "mean_count": float(caps[:, k].mean()),
            "max_count": int(caps[:, k].max()),
            "min_frac": float(frac.min()),
            "mean_frac": float(frac.mean()),
            "max_frac": float(frac.max()),
            "perfect_count": int(np.sum(caps[:, k] == N)),
        }
    return out


def theta_band_ker_reduced_dual(n: int, xi: Sequence[int], w: int, eps: float = 1e-5) -> float:
    """
    Exact Lovasz theta(C_7^n[B(xi, w)]) via H = ker(xi) Fourier block-diagonalization of dual SDP:
      min t  s.t.  t I_w - (|H| J_w + hat{Z}(0)) >> 0,   t I_w - hat{Z}(eta) >> 0 (eta != 0)
    where Z_{(r,h),(r',h')} = z_{r,r',Delta} on valid edge steps Delta in {-1,0,1}^n \\ {0}.
    Works cleanly up to n=4 (|B| <= 1715, 343 blocks of size w x w)!
    """
    xi_arr = np.array(xi, dtype=np.int64) % 7
    nz = np.flatnonzero(xi_arr)
    assert len(nz) > 0, "xi must be nonzero"
    p = int(nz[0])  # pivot coordinate
    other_cols = [j for j in range(n) if j != p]

    H_size = 7 ** (n - 1)
    etas = np.array(np.unravel_index(np.arange(H_size), (7,) * (n - 1)), dtype=np.int64).T  # (H_size, n-1)
    omega = np.exp(-2j * np.pi / 7.0)

    # Enumerate unordered edge pairs {+Delta, -Delta} in {-1, 0, 1}^n \ {0}
    edge_pairs: List[Tuple[int, np.ndarray]] = []  # (dr in 0..6, d_h in Z_7^{n-1})
    all_steps = [np.array(t, dtype=np.int64) for t in itertools.product((-1, 0, 1), repeat=n) if any(t)]
    seen_step = set()
    for delta in all_steps:
        dt = tuple(int(x) for x in delta)
        neg_dt = tuple(int(-x) for x in delta)
        if dt in seen_step or neg_dt in seen_step:
            continue
        seen_step.add(dt)
        dr = int(np.dot(xi_arr, delta) % 7)
        dh = (delta[other_cols] % 7) if other_cols else np.zeros(0, dtype=np.int64)
        edge_pairs.append((dr, dh))

    # Build variable index list for symmetric pairs (r, r', dr, dh) inside r,r' in 0..w-1
    var_specs: List[Tuple[int, int, np.ndarray]] = []
    for dr, dh in edge_pairs:
        for r1 in range(w):
            for r2 in range(w):
                if (r1 - r2) % 7 == dr:
                    # Symmetric pair: (r1, r2) with +dh, and (r2, r1) with -dh (distinct unless r1==r2 and dh==0, impossible)
                    var_specs.append((r1, r2, dh))

    num_vars = len(var_specs)
    z = cp.Variable(num_vars)
    t = cp.Variable()

    # Precompute Fourier phases for each variable across all eta in H_hat: shape (num_vars, H_size)
    if H_size == 1:
        phases = np.ones((num_vars, 1), dtype=np.complex128)
    else:
        dh_mat = np.array([vs[2] for vs in var_specs], dtype=np.int64)  # (num_vars, n-1)
        dots = (dh_mat @ etas.T) % 7  # (num_vars, H_size)
        phases = omega ** dots

    # Notice: eta and -eta are conjugate, and Z_hat(eta) is Hermitian.
    # Pair up +/-eta (or exploit Hermitian -> real 2w x 2w block) and include all unique orbits!
    # Actually deduplicating +/-eta cuts the number of PSD blocks almost in half (1 + (7^{n-1}-1)/2)!
    eta_list: List[int] = [0]
    seen_eta = {tuple([0] * (n - 1))}
    for idx in range(1, H_size):
        et = tuple(int(x) for x in etas[idx])
        neg_et = tuple(int((-x) % 7) for x in etas[idx])
        if et in seen_eta or neg_et in seen_eta:
            continue
        seen_eta.add(et)
        eta_list.append(idx)

    cons = []
    J_w = np.ones((w, w), dtype=np.float64)
    I_w = np.eye(w, dtype=np.float64)
    for idx in eta_list:
        # Build real and imag w x w coefficient matrices for each variable
        # Since M_hat(eta)_{r1, r2} accumulates z_v * phase(v) on (r1,r2) and z_v * conj(phase(v)) on (r2,r1)
        re_mats = np.zeros((num_vars, w, w), dtype=np.float64)
        im_mats = np.zeros((num_vars, w, w), dtype=np.float64)
        for v_idx, (r1, r2, _) in enumerate(var_specs):
            ph = phases[v_idx, idx]
            re_mats[v_idx, r1, r2] += ph.real
            re_mats[v_idx, r2, r1] += ph.real
            im_mats[v_idx, r1, r2] += ph.imag
            im_mats[v_idx, r2, r1] -= ph.imag

        # Build Hermitian matrix M_hat via 2w x 2w real symmetric embedding: [[R, I], [-I, R]]
        if num_vars > 0:
            R_expr = cp.reshape(z @ re_mats.reshape(num_vars, w * w), (w, w), order="C")
            I_expr = cp.reshape(z @ im_mats.reshape(num_vars, w * w), (w, w), order="C")
        else:
            R_expr = np.zeros((w, w))
            I_expr = np.zeros((w, w))
        if idx == 0:
            R_expr = R_expr + float(H_size) * J_w
            # Im at eta=0 is identically 0! So just w x w real symmetric block!
            cons.append(t * I_w - R_expr >> 0)
        else:
            blk = cp.bmat([[t * I_w - R_expr, I_expr], [-I_expr, t * I_w - R_expr]])
            cons.append(blk >> 0)

    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.SCS, eps=eps, max_iters=30000)
    val = float(prob.value)
    del prob, cons, z, t
    gc.collect()
    return val


def top_sparse_indep_chars(pts: np.ndarray, n: int, wt_max: int) -> np.ndarray:
    """Pick n F_7-linearly independent characters with 1 <= wt(xi) <= wt_max maximizing W(xi)."""
    N = len(pts)
    ind = np.zeros((7,) * n, dtype=np.float64)
    ind[tuple(pts.T)] = 1.0
    W = (np.abs(np.fft.fftn(ind)) ** 2).ravel()
    coords, wt, _, _, _, _ = classify_z7_modes(n)
    cand_idx = np.flatnonzero((wt >= 1) & (wt <= wt_max))
    order = cand_idx[np.argsort(-W[cand_idx])]

    basis: List[np.ndarray] = []
    # Gaussian elimination mod 7 incrementally
    pivots: List[Tuple[int, np.ndarray]] = []
    for idx in order:
        v = coords[idx].copy()
        w_vec = v.copy()
        for pc, prow in pivots:
            if w_vec[pc] != 0:
                w_vec = (w_vec - int(w_vec[pc]) * prow) % 7
        nz = np.flatnonzero(w_vec)
        if len(nz) > 0:
            pc = int(nz[0])
            inv = pow(int(w_vec[pc]), 5, 7)
            pivots.append((pc, (w_vec * inv) % 7))
            basis.append(v)
            if len(basis) == n:
                break
    return np.array(basis, dtype=np.int64)


def sparse_k_box_cover(pts: np.ndarray, n: int, w: int, wt_max: int, k_max: int = 3) -> Dict[str, Any]:
    """Adaptive K-box GL_n(F_7) covering where each box chooses A_k from wt <= wt_max characters."""
    N = len(pts)
    arc = np.arange(w, dtype=np.int64)
    shifts = np.array(np.unravel_index(np.arange(7 ** n), (7,) * n), dtype=np.int64).T  # (7^n, n)
    unc = np.ones(N, dtype=bool)
    caps: List[int] = []
    wts_used: List[List[int]] = []
    for k in range(k_max):
        if not unc.any():
            caps.append(N)
            wts_used.append([])
            continue
        rem = pts[unc]
        Ak = top_sparse_indep_chars(rem, n, wt_max)
        wts_used.append([int(np.sum(row != 0)) for row in Ak])
        yw = (rem @ Ak.T) % 7  # (|rem|, n)
        # Match counts across all 7^n shifts
        cov = np.all(np.isin((yw[None, :, :] - shifts[:, None, :]) % 7, arc), axis=2)  # (7^n, |rem|)
        counts = cov.sum(axis=1)
        best_s = int(np.argmax(counts))
        rem_idx = np.flatnonzero(unc)
        unc[rem_idx[cov[best_s]]] = False
        caps.append(N - int(unc.sum()))
    return {
        "N": N,
        "wt_max": wt_max,
        "w": w,
        "caps": caps,
        "fracs": [float(c) / float(N) for c in caps],
        "wts_used": wts_used,
    }


def direct_band_pts(n: int, xi: Sequence[int], w: int) -> np.ndarray:
    coords = np.array(np.unravel_index(np.arange(7 ** n), (7,) * n), dtype=np.int64).T
    xi_arr = np.array(xi, dtype=np.int64) % 7
    r = (coords @ xi_arr) % 7
    return coords[r < w]


# ---------------------------------------------------------------------------
# Part (b): World 2 — Recursive m x m Lovasz Slice Gram Matrix G^{(k)}_{a,b}
# ---------------------------------------------------------------------------

def lovasz_M1(m: int) -> np.ndarray:
    """Normalized Lovasz primal matrix M_1 = m * X^* (diagonal=1, sum/m = theta(C_m))."""
    spec = bk.build_lovasz_spectral_data("C5" if m == 5 else "C7")
    return float(m) * spec.gram_primal_sdp


def slice_gram_matrix(
    pts: np.ndarray,
    prefix: Tuple[int, ...],
    M1: np.ndarray,
) -> np.ndarray:
    """
    Compute exact m x m Gram matrix G^{(k)}_{a,b}(prefix) = <1_{I_{prefix,a}}, M_1^{ox(n-k)} 1_{I_{prefix,b}}>
    where k = len(prefix) + 1.
    """
    m = M1.shape[0]
    n = pts.shape[1]
    k = len(prefix) + 1

    if len(prefix) > 0:
        mask = np.all(pts[:, : k - 1] == np.array(prefix, dtype=np.int64), axis=1)
        sub = pts[mask]
    else:
        sub = pts

    G = np.zeros((m, m), dtype=np.float64)
    if len(sub) == 0:
        return G

    digits = sub[:, k - 1]
    rest = sub[:, k:]  # shape (L, n-k)

    # Pairwise kernel matrix K_{i,j} = prod_{t} M1[rest[i,t], rest[j,t]]
    L = len(sub)
    K = np.ones((L, L), dtype=np.float64)
    for t in range(n - k):
        col = rest[:, t]
        K *= M1[col[:, None], col[None, :]]

    for a in range(m):
        idx_a = (digits == a)
        if not idx_a.any():
            continue
        for b in range(a, m):
            idx_b = (digits == b)
            if not idx_b.any():
                continue
            val = float(np.sum(K[np.ix_(idx_a, idx_b)]))
            G[a, b] = val
            G[b, a] = val
    return G


def analyze_gram_chain(
    name: str,
    pts_seq: Sequence[Tuple[int, ...]],
    m: int,
) -> Dict[str, Any]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    M1 = lovasz_M1(m)
    th_m = float(np.sum(M1) / m)

    # Also compute full root tensor energy <1_I, M1^{ox n} 1_I>
    K_full = np.ones((N, N), dtype=np.float64)
    for t in range(n):
        col = pts[:, t]
        K_full *= M1[col[:, None], col[None, :]]
    total_M_energy = float(np.sum(K_full))

    depth_summaries: List[Dict[str, Any]] = []
    root_matrix: List[List[float]] = []

    for k in range(1, n + 1):
        # Collect unique nonempty prefixes of length k-1
        if k == 1:
            prefixes: List[Tuple[int, ...]] = [()]
        else:
            uniq = np.unique(pts[:, : k - 1], axis=0)
            prefixes = [tuple(int(x) for x in row) for row in uniq]

        ranks: List[int] = []
        sum_over_tr: List[float] = []
        m1_over_tr: List[float] = []
        lam_over_tr: List[float] = []
        tr_slack_vs_parent: List[float] = []
        parent_card: List[int] = []
        dist_ratios_diag: Dict[int, List[float]] = {d: [] for d in range(1, m // 2 + 1)}
        dist_ratios_cos: Dict[int, List[float]] = {d: [] for d in range(1, m // 2 + 1)}

        for p in prefixes:
            G = slice_gram_matrix(pts, p, M1)
            if k == 1:
                root_matrix = [[float(round(x, 6)) for x in row] for row in G]
            tr = float(np.trace(G))
            if tr <= 1e-12:
                continue
            evals = np.linalg.eigvalsh(0.5 * (G + G.T))
            rnk = int(np.sum(evals > 1e-8 * max(1.0, evals[-1])))
            ranks.append(rnk)
            sum_over_tr.append(float(np.sum(G) / tr))
            m1_over_tr.append(float(np.sum(M1 * G) / tr))
            lam_over_tr.append(float(evals[-1] / tr))

            # Count |I_p|
            if k == 1:
                ip_len = N
            else:
                ip_len = int(np.sum(np.all(pts[:, : k - 1] == np.array(p, dtype=np.int64), axis=1)))
            parent_card.append(ip_len)
            tr_slack_vs_parent.append(tr / float(ip_len * (th_m ** (n - k))))

            # Off-diagonal distance ratios G[a, a+d]/G[a,a] (when G[a,a]>0) and normalized G[a,b]/sqrt(G[a,a]G[b,b])
            for a in range(m):
                if G[a, a] <= 1e-12:
                    continue
                for d in range(1, m // 2 + 1):
                    for b in ((a + d) % m, (a - d) % m) if 2 * d < m else ((a + d) % m,):
                        dist_ratios_diag[d].append(float(G[a, b] / G[a, a]))
                        if G[b, b] > 1e-12:
                            dist_ratios_cos[d].append(float(G[a, b] / math.sqrt(G[a, a] * G[b, b])))

        d_stats: Dict[str, Any] = {}
        for d in range(1, m // 2 + 1):
            arr_diag = np.array(dist_ratios_diag[d], dtype=float)
            arr_cos = np.array(dist_ratios_cos[d], dtype=float)
            d_stats[f"d{d}"] = {
                "lovasz_M1": float(M1[0, d]),
                "diag_norm_mean": float(arr_diag.mean()) if len(arr_diag) else None,
                "diag_norm_max": float(arr_diag.max()) if len(arr_diag) else None,
                "cos_norm_mean": float(arr_cos.mean()) if len(arr_cos) else None,
                "cos_norm_max": float(arr_cos.max()) if len(arr_cos) else None,
                "n_pairs": int(len(arr_diag)),
            }

        depth_summaries.append({
            "k": k,
            "n_prefixes": len(prefixes),
            "rank_mean": float(np.mean(ranks)),
            "rank_max": int(np.max(ranks)),
            "sum_over_tr_mean": float(np.mean(sum_over_tr)),
            "sum_over_tr_max": float(np.max(sum_over_tr)),
            "sum_over_tr_min": float(np.min(sum_over_tr)),
            "M1_dot_G_over_tr_mean": float(np.mean(m1_over_tr)),
            "lam_max_over_tr_mean": float(np.mean(lam_over_tr)),
            "tr_over_Ip_th_rem_mean": float(np.mean(tr_slack_vs_parent)),
            "tr_over_Ip_th_rem_max": float(np.max(tr_slack_vs_parent)),
            "dist_ratios": d_stats,
        })

    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "theta_m": th_m,
        "M1_ratios": [float(M1[0, d]) for d in range(1, m // 2 + 1)],
        "total_M_energy_over_N": total_M_energy / float(N),
        "root_G1": root_matrix,
        "depths": depth_summaries,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 92)
    print("probe_sparse_bohr_and_chain.py — Worlds 3 & 2: Sparse Bohr Covering + Slice Gram Chain")
    print("=" * 92)

    # -----------------------------------------------------------------------
    # Part (a): World 3 — Sparse-Weight Bohr Covering & Single-Char theta
    # -----------------------------------------------------------------------
    print("\n--- Part (a.1): Hamming-Weight Breakdown of Heavy 2col(c2=0) Characters ---")
    orbits = bk.load_c7_cube_all_33_orbits()
    pts_c7_sq = np.asarray(bk.get_witness("C7_sq", False), dtype=np.int64)
    pts_c7_cube = np.asarray(orbits, dtype=np.int64)  # (1016, 33, 3)
    pts_c7_p4 = np.asarray(bk.get_witness("C7_p4", False), dtype=np.int64)
    pts_c7_p5 = np.asarray(bk.get_witness("C7_p5", False), dtype=np.int64)

    spec_summary: Dict[str, Any] = {}
    for label, arr, n in (
        ("C7_sq(10)", pts_c7_sq, 2),
        ("C7_cube(1016x33)", pts_c7_cube, 3),
        ("C7_p4(108)", pts_c7_p4, 4),
        ("C7_p5(367)", pts_c7_p5, 5),
    ):
        sp = spectrum_by_weight(arr, n)
        spec_summary[label] = sp
        wt_str = ", ".join(
            f"wt={w}:2col={sp['by_wt'][str(w)].get('max_2col_mean', 0.0):.4f}(max={sp['by_wt'][str(w)].get('max_2col_max', 0.0):.4f})"
            if "max_2col_mean" in sp["by_wt"][str(w)]
            else f"wt={w}:all={sp['by_wt'][str(w)]['max_all_mean']:.4f}"
            for w in range(1, n + 1)
        )
        print(
            f"  {label:18s}: top_2col={sp['top_2col_val_mean']:.5f} "
            f"(min={sp['top_2col_val_min']:.5f}, max={sp['top_2col_val_max']:.5f}), "
            f"top_wt_hist={sp['top_2col_wt_hist']}"
        )
        print(f"    by_wt: {wt_str}")

    print("\n--- Part (a.2): Sparse-Weight (wt <= w_cap) K=1,2,3 1-D Bohr Band Covering ---")
    cover_summary: Dict[str, Any] = {}
    for label, arr, n, caps_list in (
        ("C7_sq(10)", pts_c7_sq, 2, (2,)),
        ("C7_cube(1016x33)", pts_c7_cube, 3, (2, 3)),
        ("C7_p4(108)", pts_c7_p4, 4, (2, 3, 4)),
        ("C7_p5(367)", pts_c7_p5, 5, (2, 3, 4)),
    ):
        cover_summary[label] = {}
        for w in (4, 5):
            for wt_cap in caps_list:
                res_all = greedy_1d_band_cover(arr, n, w=w, wt_max=wt_cap, k_max=3, only_2col=False)
                res_2c = greedy_1d_band_cover(arr, n, w=w, wt_max=wt_cap, k_max=3, only_2col=True)
                key = f"w{w}_wt<={wt_cap}"
                cover_summary[label][key] = {"all": res_all, "2col": res_2c}
                k_all = res_all["K"]
                k_2c = res_2c["K"]
                print(
                    f"  {label:18s} {key:9s} | ALL(chars={res_all['n_chars']:3d}) "
                    f"K1={k_all['1']['min_frac']:.3f}/{k_all['1']['mean_frac']:.3f} "
                    f"K2={k_all['2']['min_frac']:.3f}/{k_all['2']['mean_frac']:.3f} "
                    f"K3={k_all['3']['min_frac']:.3f}/{k_all['3']['mean_frac']:.3f} | "
                    f"2col K2={k_2c['2']['min_frac']:.3f}, K3={k_2c['3']['min_frac']:.3f}"
                )

    print("\n--- Part (a.2b): Sparse-Weight (wt <= w_cap) K=1,2,3 Rank-n Box Covering ---")
    box_cover_summary: Dict[str, Any] = {}
    box_targets = [
        ("C7_sq(10)", pts_c7_sq, 2, 5, (2,)),
        ("C7_cube_orb0(33)", np.asarray(orbits[0], dtype=np.int64), 3, 5, (2, 3)),
        ("C7_cube_orb91(33)", np.asarray(orbits[91], dtype=np.int64), 3, 5, (2, 3)),
        ("C7_cube_orb205(33)", np.asarray(orbits[205], dtype=np.int64), 3, 5, (2, 3)),
        ("C7_p4(108)", pts_c7_p4, 4, 4, (2, 3, 4)),
        ("C7_p4(108)", pts_c7_p4, 4, 5, (2, 3, 4)),
        ("C7_p5(367)", pts_c7_p5, 5, 5, (2, 3, 4, 5)),
    ]
    for label, pts_arr, n, w_box, wt_caps in box_targets:
        for wt_cap in wt_caps:
            res_box = sparse_k_box_cover(pts_arr, n=n, w=w_box, wt_max=wt_cap, k_max=3)
            key = f"{label}_w{w_box}_wt<={wt_cap}"
            box_cover_summary[key] = res_box
            fr = res_box["fracs"]
            print(
                f"  {key:28s}: K1={fr[0]:.3f}, K2={fr[1]:.3f}, K3={fr[2]:.3f} "
                f"(caps={res_box['caps']}/{res_box['N']}, wts={res_box['wts_used']})"
            )

    print("\n--- Part (a.3): Exact Single-Character theta(C7^n[B(xi, w)]) vs Dense (w/7)*th7^n ---")
    th7 = bk.THETA_C7_EXACT
    band_theta_results: List[Dict[str, Any]] = []
    # Calibration & n=2, 3, 4 characters:
    # Include wt=1 baseline (exact check: ceil(w/2) * th7^{n-1}) and wt=2,3,4 2col(c2=0) chars!
    test_chars = [
        (2, (1, 0), "wt1(1,0)"),
        (2, (1, 3), "wt2_2col(1,3)"),
        (2, (1, 1), "wt2_1col(1,1)"),
        (3, (1, 0, 0), "wt1(1,0,0)"),
        (3, (1, 3, 0), "wt2_2col(1,3,0)"),
        (3, (1, 1, 3), "wt3_2col(1,1,3)"),
        (4, (1, 0, 0, 0), "wt1(1,0,0,0)"),
        (4, (1, 3, 0, 0), "wt2_2col(1,3,0,0)"),
        (4, (1, 1, 3, 0), "wt3_2col(1,1,3,0)"),
        (4, (1, 1, 3, 3), "wt4_2col(1,1,3,3)"),
        (4, (1, 1, 1, 3), "wt4_2col(1,1,1,3)"),
    ]
    for n, xi, cname in test_chars:
        dense_base_3 = (3.0 / 7.0) * (th7 ** n)
        for w in (3, 4, 5):
            th_ker = theta_band_ker_reduced_dual(n, xi, w, eps=1e-5)
            th_direct = None
            if n <= 3:
                pts_b = direct_band_pts(n, xi, w)
                th_direct = theta_scs(induced_adj(pts_b, 7), nonneg=False, eps=1e-5, max_iters=30000)
                assert abs(th_ker - th_direct) < 2e-3, f"Mismatch on n={n} {cname} w={w}: {th_ker} vs {th_direct}"
            dense_val = (float(w) / 7.0) * (th7 ** n)
            wt1_exact = float((w + 1) // 2) * (th7 ** (n - 1))
            if sum(1 for x in xi if x != 0) == 1:
                assert abs(th_ker - wt1_exact) < 5e-3, f"wt1 analytical check failed: {th_ker} vs {wt1_exact}"
            row_b = {
                "n": n,
                "xi": list(xi),
                "label": cname,
                "w": w,
                "B_size": w * (7 ** (n - 1)),
                "theta_ker_dual": th_ker,
                "theta_direct_scs": th_direct,
                "dense_w7_th7n": dense_val,
                "ratio_vs_dense": th_ker / dense_val,
                "ratio_vs_th7n": th_ker / (th7 ** n),
            }
            band_theta_results.append(row_b)
            dir_s = f"{th_direct:.5f}" if th_direct is not None else "n/a"
            print(
                f"  n={n} {cname:20s} w={w} (|B|={row_b['B_size']:4d}): "
                f"th_ker={th_ker:.5f} (dir={dir_s}) | dense={dense_val:.5f} | "
                f"th/dense={row_b['ratio_vs_dense']:.4f} | th/th7^n={row_b['ratio_vs_th7n']:.4f}"
            )

    # -----------------------------------------------------------------------
    # Part (b): World 2 — Recursive m x m Lovasz Slice Gram Matrix Chain
    # -----------------------------------------------------------------------
    print("\n--- Part (b): Recursive m x m Lovasz Slice Gram Matrix G^{(k)} Across Depths ---")
    gram_results: Dict[str, Any] = {}
    targets = [
        ("C5_sq(5)", bk.get_witness("C5_sq", False), 5),
        ("C5_p4(25)", build_c5_p4_25(), 5),
        ("C7_sq(10)", bk.get_witness("C7_sq", False), 7),
        ("C7_cube(33)", bk.get_witness("C7_cube", False), 7),
        ("C7_cube_orb91(33)", orbits[91], 7),
        ("C7_cube_orb205(33)", orbits[205], 7),
        ("C7_p4(108)", bk.get_witness("C7_p4", False), 7),
        ("C7_p5(367)", bk.get_witness("C7_p5", False), 7),
    ]
    for gname, wpts, m in targets:
        res_g = analyze_gram_chain(gname, wpts, m)
        gram_results[gname] = res_g
        print(
            f"  [{gname}] (m={m}, n={res_g['n']}, |I|={res_g['N']}, "
            f"<1_I, M1^oxn 1_I>/|I| = {res_g['total_M_energy_over_N']:.4f}, M1_ratios={[round(x, 4) for x in res_g['M1_ratios']]})"
        )
        for dep in res_g["depths"]:
            dr = dep["dist_ratios"]
            d_str = " ".join(
                f"d{d}={dr[f'd{d}']['diag_norm_mean']:.4f}(cos={dr[f'd{d}']['cos_norm_mean']:.4f})"
                if dr[f"d{d}"]["cos_norm_mean"] is not None
                else (
                    f"d{d}={dr[f'd{d}']['diag_norm_mean']:.4f}(cos=None)"
                    if dr[f"d{d}"]["diag_norm_mean"] is not None
                    else f"d{d}=None"
                )
                for d in range(1, m // 2 + 1)
            )
            print(
                f"    k={dep['k']} (pfs={dep['n_prefixes']:3d}): rnk={dep['rank_mean']:.2f}/{dep['rank_max']} | "
                f"sum/Tr={dep['sum_over_tr_mean']:.4f}(max={dep['sum_over_tr_max']:.4f}) vs {res_g['theta_m']:.4f} | "
                f"Tr/(|Ip|th^{res_g['n']-dep['k']})={dep['tr_over_Ip_th_rem_mean']:.4f} | {d_str}"
            )

    out_path = C7_NEW_MATH / "cycle7" / "coder" / "probe_sparse_bohr_and_chain_results.json"
    out_path.write_text(
        json.dumps(
            {
                "part_a_spectrum_by_weight": spec_summary,
                "part_a_sparse_band_cover": cover_summary,
                "part_a_sparse_box_cover": box_cover_summary,
                "part_a_single_char_theta": band_theta_results,
                "part_b_gram_chain": gram_results,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
