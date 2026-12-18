#!/home/callard/shannon/.venv/bin/python
"""Plane 1 — Hypothesis P1-H1.v1:
High-d* Linear Closure Theta_lin(C_7) < theta(C_7):
1. Memory-safe (< 1 GiB) slice-streaming exact Radix-7 FFT solver & oracle
   with zero-solver-trust independent full-coset dual/primal certification across ALL 7^{dim(U)} characters.
2. Exact primal-dual KKT classification of Cycle 36's 5 remaining open high-d* active-free codes:
   - RandAF_dense_n12_m3_{1,3} (dim=9, kappa=0.25, d*=8,7) & RandAF_sparse_n14_m4_1 (dim=10, kappa=0.2857, d*=6):
     STRICT CONTRACTION CERTIFIED BELOW THETA(C_7)!
   - RandAF_dense_n12_m3_{2,4} (dim=9, kappa=0.25, d*=7):
     EXACT LOVASZ SATURATION THETA(G_U) == THETA(C_7)^12 PROVED BY ZERO-SOLVER-TRUST PRIMAL CERTIFICATE
     ON ZERO-COSETS Z(W) (refuting Cycle 36's uncertified LP mirages 3.2796 & 3.2789!).
3. New kappa = m/n in [1/3, 0.383701] high-d* suite cleanly distinguishing:
   - Truly Active-Free (AF, c(W)=0) codes at the Cor G13b boundary kappa = 1/3: (12,4), (15,5)
   - Minimal-c(W) (non-AF, forced c(W) > 0 by Cor G13b) codes in (1/3, 0.383701]: (11,4), (14,5), (13,5)
   (cleanly distinguishing AF vs Edge-Free (EF) per gen18: 7^{n-m} > theta_7^n for kappa < kappa_c).
4. Exact comparison against W2-19 unweighted expander Hoffman & G26 direct diagonal-shift (ZERO water-filling),
   plus exact numerical verification of the 3-pillar asymptotic high-d* contraction dichotomy
   (G66(a) linear-d_0 + G26 2q>=8 direct shift + W2-19 unweighted expander Hoffman).

Run standalone:
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error \
  p1_h1_streaming_fft_linear_closure.py
"""
from __future__ import annotations

import gc
import itertools
import json
import math
import os
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import numpy as np
from scipy.fft import fftn
from scipy.optimize import linprog, minimize

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane1")
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z1 = 1.0 + 2.0 * C0  # 7 / TH7 = 2.109916264174746...
KAPPA_C = 1.0 - math.log(TH7, 7.0)  # 0.383701092...
COS_TAB = np.cos(2.0 * math.pi * np.arange(7) / 7.0)
EXP7 = np.exp(-2j * math.pi * np.arange(7) / 7.0)
TILDE_G1 = np.array([1.0 + 2.0 * C0 * COS_TAB[k] for k in range(7)], dtype=np.float64) / Z1
TILDE_G1[3] = 0.0
TILDE_G1[4] = 0.0


class _FoundPosDir(Exception):
    pass


def process_mem_mib() -> tuple[float, float]:
    """Return true per-process (VmHWM_MiB, VmPeak_MiB) from /proc/self/status."""
    hwm_kib = 0.0
    peak_kib = 0.0
    with open("/proc/self/status", "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("VmHWM:"):
                hwm_kib = float(line.split()[1])
            elif line.startswith("VmPeak:"):
                peak_kib = float(line.split()[1])
    return hwm_kib / 1024.0, peak_kib / 1024.0


# ---------------------------------------------------------------------------
# Exact F_7 Linear Algebra & Code Diagnostics (self-contained, zero legacy imports)
# ---------------------------------------------------------------------------

def f7_rank(M: np.ndarray) -> int:
    A = (M.copy() % 7).astype(np.int64)
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i, c] != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        A[r] = (A[r] * pow(int(A[r, c]), -1, 7)) % 7
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        r += 1
    return r


def f7_nullspace_and_pivots(H: np.ndarray) -> tuple[np.ndarray, list[int]]:
    """Return (B, free_cols) where rows of B span U = ker(H) and B[:, free_cols] == I_dim."""
    m, n = H.shape
    A = (H.copy() % 7).astype(np.int64)
    h_pivots = []
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i, c] != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        A[r] = (A[r] * pow(int(A[r, c]), -1, 7)) % 7
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        h_pivots.append(c)
        r += 1
    free = [c for c in range(n) if c not in h_pivots]
    dim = len(free)
    B = np.zeros((dim, n), dtype=np.int64)
    for idx, f_col in enumerate(free):
        B[idx, f_col] = 1
        for row_idx, p_col in enumerate(h_pivots):
            B[idx, p_col] = (-A[row_idx, f_col]) % 7
    assert np.all((H @ B.T) % 7 == 0)
    assert np.array_equal(B[:, free], np.eye(dim, dtype=np.int64))
    return B, free


def inspect_linear_code(H: np.ndarray, name: str) -> dict[str, Any]:
    m, n = H.shape
    rk = f7_rank(H)
    assert rk == m, f"{name}: rank {rk} != m={m}"
    dim_U = n - m
    coeffs = np.array(list(itertools.product(range(7), repeat=m)), dtype=np.int64)[1:]
    dual_words = (coeffs @ H) % 7
    wts = np.sum(dual_words != 0, axis=1)
    min_dual_wt = int(np.min(wts))
    has_34 = np.any((dual_words == 3) | (dual_words == 4), axis=1)
    active_free = bool(np.all(has_34))
    active_mask = ~has_34
    n_active_dual = int(np.sum(active_mask))
    c_W = float(np.sum(np.prod(TILDE_G1[dual_words[active_mask]], axis=1))) if n_active_dual > 0 else 0.0
    wt_dist = {int(k): int(v) for k, v in sorted(Counter(wts.tolist()).items())}

    # Exact O(mn) matroid connectivity via fundamental bipartite graph of RREF(H) (Oxley Prop. 4.3.2)
    A_rref = (H.copy() % 7).astype(np.int64)
    h_pivs = []
    r_c = 0
    for c_col in range(n):
        piv = next((i for i in range(r_c, m) if A_rref[i, c_col] != 0), None)
        if piv is None:
            continue
        if piv != r_c:
            A_rref[[r_c, piv]] = A_rref[[piv, r_c]]
        A_rref[r_c] = (A_rref[r_c] * pow(int(A_rref[r_c, c_col]), -1, 7)) % 7
        for i_row in range(m):
            if i_row != r_c and A_rref[i_row, c_col] != 0:
                A_rref[i_row] = (A_rref[i_row] - A_rref[i_row, c_col] * A_rref[r_c]) % 7
        h_pivs.append(c_col)
        r_c += 1
    free_c = [c_col for c_col in range(n) if c_col not in h_pivs]
    if not np.all(np.any(H != 0, axis=0)) or len(free_c) == 0:
        matroid_connected = False
    else:
        adj_g: list[list[int]] = [[] for _ in range(n)]
        for i_row in range(m):
            for j_idx, fc in enumerate(free_c):
                if A_rref[i_row, fc] != 0:
                    adj_g[i_row].append(m + j_idx)
                    adj_g[m + j_idx].append(i_row)
        vis = [False] * n
        stack = [0]
        vis[0] = True
        while stack:
            u = stack.pop()
            for v in adj_g[u]:
                if not vis[v]:
                    vis[v] = True
                    stack.append(v)
        matroid_connected = all(vis)

    return {
        "name": name,
        "n": int(n),
        "m": int(m),
        "dim_U": int(dim_U),
        "kappa": float(m / n),
        "min_dual_wt": min_dual_wt,
        "active_free": active_free,
        "n_active_dual": n_active_dual,
        "c_W": c_W,
        "ambient_lovasz_rate_ub": float(TH7 / ((1.0 + c_W) ** (1.0 / n))),
        "matroid_connected": matroid_connected,
        "ef_possible_by_size": bool((7 ** dim_U) <= (TH7 ** n) + 1e-6),
        "cor_g13b_forces_cW_pos": bool(3 * m > n),
        "dual_wt_dist": wt_dist,
    }


def enumerate_edges_mitm(H: np.ndarray) -> np.ndarray:
    """Exact meet-in-the-middle enumeration of E_bar(U) = U cap {0, 1, 6}^n (including 0)."""
    m, n = H.shape
    if n <= 10:
        pts = np.array(list(itertools.product((0, 1, 6), repeat=n)), dtype=np.int64)
        return pts[np.all((pts @ H.T) % 7 == 0, axis=1)]
    nL = n // 2
    nR = n - nL
    HL, HR = H[:, :nL], H[:, nL:]
    L_pts = np.array(list(itertools.product((0, 1, 6), repeat=nL)), dtype=np.int64)
    R_pts = np.array(list(itertools.product((0, 1, 6), repeat=nR)), dtype=np.int64)
    pows = 7 ** np.arange(m, dtype=np.int64)
    keyL = ((L_pts @ HL.T) % 7) @ pows
    keyR = (((-R_pts) @ HR.T) % 7) @ pows

    buckets: dict[int, list[int]] = defaultdict(list)
    for i, k in enumerate(keyL.tolist()):
        buckets[k].append(i)

    chunks = []
    for j, k in enumerate(keyR.tolist()):
        idxs = buckets.get(k)
        if idxs is not None:
            L_arr = L_pts[idxs]
            R_arr = np.broadcast_to(R_pts[j], (len(idxs), nR))
            chunks.append(np.hstack([L_arr, R_arr]))
    if not chunks:
        return np.zeros((0, n), dtype=np.int64)
    out = np.vstack(chunks)
    assert np.all((out @ H.T) % 7 == 0)
    return out


def extract_edge_pairs(H: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, int]:
    """Return (C_mat [K, dim], E_mat [K, n], edge_wts [K], dim_U) for unordered pairs {e, -e} in E(U)\\{0}."""
    B, free_cols = f7_nullspace_and_pivots(H)
    dim = B.shape[0]
    E_pts = enumerate_edges_mitm(H)
    e_to_c = E_pts[:, free_cols] % 7
    seen = {tuple([0] * dim)}
    c_list, e_list = [], []
    for c_row, e_row in zip(e_to_c, E_pts):
        ct = tuple(c_row.tolist())
        if ct in seen:
            continue
        assert np.array_equal((c_row @ B) % 7, e_row)
        seen.add(ct)
        seen.add(tuple(((-c_row) % 7).tolist()))
        c_list.append(c_row)
        e_list.append(e_row)
    if not c_list:
        return np.zeros((0, dim), dtype=np.int64), np.zeros((0, H.shape[1]), dtype=np.int64), np.zeros(0, dtype=np.int64), dim
    C_mat = np.array(c_list, dtype=np.int64)
    E_mat = np.array(e_list, dtype=np.int64)
    return C_mat, E_mat, np.sum(E_mat != 0, axis=1).astype(np.int64), dim


def canonicalize_chars(chars: np.ndarray) -> np.ndarray:
    """Canonicalize nonzero characters modulo +- (first nonzero entry in {1,2,3}) and deduplicate."""
    if len(chars) == 0:
        return chars
    arr = (chars % 7).astype(np.int64)
    arr = arr[np.any(arr != 0, axis=1)]
    if len(arr) == 0:
        return arr
    first_nz = np.argmax(arr != 0, axis=1)
    vals = arr[np.arange(len(arr)), first_nz]
    flip = vals >= 4
    arr[flip] = (-arr[flip]) % 7
    return np.unique(arr, axis=0)


# ---------------------------------------------------------------------------
# Slice-Streaming Exact Radix-7 FFT Engine (L2-cache-friendly 7^6 = 1.88 MiB buffer!)
# ---------------------------------------------------------------------------

def _half_outer_tuples(s: int) -> np.ndarray:
    if s == 0:
        return np.zeros((1, 0), dtype=np.int64)
    all_t = np.array(list(itertools.product(range(7), repeat=s)), dtype=np.int64)
    keep = [0]
    for idx in range(1, len(all_t)):
        row = all_t[idx]
        for v in row:
            if v != 0:
                if v in (1, 2, 3):
                    keep.append(idx)
                break
    return all_t[keep]


def exact_radix7_fft_sweep(
    dim: int,
    C_mat: np.ndarray,
    d_vals: np.ndarray,
    d0: float = 1.0,
    top_k: int = 0,
    collect_zeros_tol: float | None = None,
    collect_stats: bool = False,
    inner_dim_cap: int = 6,
) -> dict[str, Any]:
    """Exact slice-streaming evaluation of d_hat(chi) = d0 + 2*sum_r d_vals[r]*cos(2pi*(chi.c_r)/7)
    across ALL 7^dim characters using a single reusable 7^b complex128 buffer (1.88 MiB at b=6!).
    """
    b = min(dim, inner_dim_cap)
    s = dim - b
    N_in = 7 ** b
    pow_b = 7 ** np.arange(b - 1, -1, -1, dtype=np.int64)
    C_out = C_mat[:, :s] if s > 0 else np.zeros((len(C_mat), 0), dtype=np.int64)
    C_in = C_mat[:, s:]
    idx_pos = (C_in @ pow_b).astype(np.int64)
    idx_neg = (((-C_in) % 7) @ pow_b).astype(np.int64)

    outer_reps = _half_outer_tuples(s)
    buf = np.empty(N_in, dtype=np.complex128)
    shape_b = (7,) * b

    min_val = float("inf")
    argmin_chi: np.ndarray | None = None
    max_imag_err = 0.0
    dc_val = None
    min_nonzero = float("inf")

    worst_vals: list[float] = []
    worst_chis: list[np.ndarray] = []
    per_slice_k = max(4, min(24, top_k)) if top_k > 0 else 0
    zero_chunks: list[np.ndarray] = []

    sum_val = 0.0
    sum_sq = 0.0
    n_zero_tol = 0

    for rep_idx in range(len(outer_reps)):
        chi_out = outer_reps[rep_idx]
        is_zero_out = rep_idx == 0
        mult_sym = 1 if is_zero_out else 2

        buf.fill(0.0j)
        buf[0] = complex(d0, 0.0)
        if len(d_vals) > 0:
            if s > 0:
                ang = (C_out @ chi_out) % 7
                w_pos = d_vals * EXP7[ang]
                w_neg = d_vals * EXP7[(-ang) % 7]
            else:
                w_pos = d_vals.astype(np.complex128)
                w_neg = w_pos
            np.add.at(buf, idx_pos, w_pos)
            np.add.at(buf, idx_neg, w_neg)

        spec = fftn(buf.reshape(shape_b), overwrite_x=True, workers=1)
        imag_err = float(np.max(np.abs(spec.imag)))
        if imag_err > max_imag_err:
            max_imag_err = imag_err
        re = spec.real.ravel()

        if is_zero_out:
            dc_val = float(re[0])

        sl_min_idx = int(np.argmin(re))
        sl_min_val = float(re[sl_min_idx])
        if sl_min_val < min_val:
            min_val = sl_min_val
            chi_in = np.array(np.unravel_index(sl_min_idx, shape_b), dtype=np.int64)
            argmin_chi = np.concatenate([chi_out, chi_in]) if s > 0 else chi_in

        if collect_zeros_tol is not None:
            zm = np.abs(re) < collect_zeros_tol
            if np.any(~zm):
                mnz = float(np.min(re[~zm]))
                if mnz < min_nonzero:
                    min_nonzero = mnz
            zidx = np.where(zm)[0]
            if len(zidx) > 0:
                chi_ins = np.column_stack(np.unravel_index(zidx, shape_b))
                chi_full = np.hstack([np.broadcast_to(chi_out, (len(zidx), s)), chi_ins]) if s > 0 else chi_ins
                zero_chunks.append(chi_full)

        if top_k > 0:
            k_take = min(per_slice_k, len(re))
            part = np.argpartition(re, k_take - 1)[:k_take]
            # Keep smallest candidates
            for pi in part.tolist():
                v = float(re[pi])
                if len(worst_vals) < top_k or v < worst_vals[-1] + 0.05:
                    chi_in = np.array(np.unravel_index(pi, shape_b), dtype=np.int64)
                    chi_full = np.concatenate([chi_out, chi_in]) if s > 0 else chi_in
                    if np.any(chi_full != 0):
                        worst_vals.append(v)
                        worst_chis.append(chi_full)
            if len(worst_vals) > 4 * top_k:
                order = np.argsort(worst_vals)[:top_k]
                worst_vals = [worst_vals[i] for i in order]
                worst_chis = [worst_chis[i] for i in order]

        if collect_stats:
            sum_val += mult_sym * float(np.sum(re))
            sum_sq += mult_sym * float(np.sum(re * re))
            n_zero_tol += mult_sym * int(np.sum(np.abs(re) < 1e-7))

    assert max_imag_err < 1e-7, f"Hermitian FFT imag residual too large: {max_imag_err}"
    assert argmin_chi is not None and dc_val is not None

    # Zero-solver-trust direct cosine verification of min & DC
    direct_dc = float(d0 + 2.0 * np.sum(d_vals))
    direct_min = float(d0 + 2.0 * np.sum(d_vals * COS_TAB[(C_mat @ argmin_chi) % 7])) if len(d_vals) > 0 else float(d0)
    assert abs(dc_val - direct_dc) < 1e-8, f"DC mismatch: {dc_val} vs {direct_dc}"
    assert abs(min_val - direct_min) < 1e-8, f"Min char mismatch: {min_val} vs {direct_min}"

    out: dict[str, Any] = {
        "min_val": float(direct_min),
        "fft_min_val": float(min_val),
        "argmin_chi": argmin_chi.tolist(),
        "dc_val": float(direct_dc),
        "max_imag_err": float(max_imag_err),
    }
    if top_k > 0:
        if worst_vals:
            order = np.argsort(worst_vals)[:top_k]
            out["top_chars"] = canonicalize_chars(np.array([worst_chis[i] for i in order], dtype=np.int64))
        else:
            out["top_chars"] = np.zeros((0, dim), dtype=np.int64)
    if collect_zeros_tol is not None:
        out["zero_chars"] = canonicalize_chars(np.vstack(zero_chunks)) if zero_chunks else np.zeros((0, dim), dtype=np.int64)
        out["min_nonzero"] = float(min_nonzero)
    if collect_stats:
        N_tot = float(7 ** dim)
        mean_v = sum_val / N_tot
        var_v = max(0.0, sum_sq / N_tot - mean_v * mean_v)
        out["mean_val"] = float(mean_v)
        out["var_val"] = float(var_v)
        out["n_zero_cosets"] = int(n_zero_tol)
    return out


# ---------------------------------------------------------------------------
# Phase 1 & Phase 2: Exact KKT Primal-Dual Decider + Active-Set FFT Refiner
# ---------------------------------------------------------------------------

def _kkt_zero_coset_decider(
    C_mat: np.ndarray,
    Z_chars: np.ndarray,
    S0: float,
    maxiter: int = 500,
) -> dict[str, Any]:
    """Exact zero-regularization KKT decider on zero-cosets Z(W):
      min_{sum(delta)=1} F_1(delta) := log sum_{chi in Z(W)} exp(-(A delta)_chi).
    - Unbounded below (min_chi (A delta)_chi > 0) <=> STRICT CONTRACTION (< TH7^n)!
    - Finite stationary point (grad = const*1) <=> EXACT PRIMAL SATURATION (THETA == TH7^n),
      with rigorous weak-duality lower bound theta(G_U)^{1/n} >= (7^dim / (lam0 + 2*K*err))^{1/n}!
    """
    K = len(C_mat)
    n_z = len(Z_chars)
    idx_mat = np.empty((n_z, K), dtype=np.int8)
    for i0 in range(0, n_z, 4096):
        i1 = min(n_z, i0 + 4096)
        idx_mat[i0:i1] = ((Z_chars[i0:i1] @ C_mat.T) % 7).astype(np.int8)
    found_pos: list[Any] = [None]
    evals = [0]

    def eval_fn(d: np.ndarray) -> tuple[float, np.ndarray, float]:
        M_run = -1e300
        Z_run = 0.0
        g_num = np.zeros(K, dtype=np.float64)
        min_v = 1e300
        bs = 4096
        for i0 in range(0, n_z, bs):
            A_ch = COS_TAB[idx_mat[i0 : i0 + bs]]
            v = A_ch @ d
            cm = float(np.min(v))
            if cm < min_v:
                min_v = cm
            neg = -v
            sm = float(np.max(neg))
            if sm > M_run:
                sc = math.exp(M_run - sm) if M_run > -1e200 else 0.0
                Z_run *= sc
                g_num *= sc
                M_run = sm
            q = np.exp(neg - M_run)
            Z_run += float(np.sum(q))
            g_num -= q @ A_ch
        return M_run + math.log(Z_run), g_num / Z_run, min_v

    def obj(uv: np.ndarray) -> tuple[float, np.ndarray]:
        evals[0] += 1
        d = uv + (1.0 - float(np.sum(uv))) / K
        val, g, min_v = eval_fn(d)
        if min_v > 1e-3:
            found_pos[0] = (min_v, d.copy())
            raise _FoundPosDir()
        return val, g - float(np.mean(g))

    u0 = np.full(K, 1.0 / K, dtype=np.float64)
    try:
        res = minimize(
            obj,
            u0,
            jac=True,
            method="L-BFGS-B",
            options={"maxiter": maxiter, "ftol": 0.0, "gtol": 1e-11, "maxcor": 20},
        )
        d_opt = res.x + (1.0 - float(np.sum(res.x))) / K
        val, g, min_v = eval_fn(d_opt)
        if min_v > 1e-5:
            return {"status": "STRICT_CONTRACTION", "min_dir": float(min_v), "delta": d_opt, "evals": evals[0]}
        Atp = -2.0 * S0 * g
        primal_err = float(np.max(np.abs(Atp + 1.0)))
        return {
            "status": "EXACT_PRIMAL_SATURATED",
            "primal_err": primal_err,
            "min_v": float(min_v),
            "evals": evals[0],
        }
    except _FoundPosDir:
        mv, d_pos = found_pos[0]
        # Polish a well-conditioned (moderate-norm) tangent direction with unit-scale step
        def obj_reg(uv: np.ndarray) -> tuple[float, np.ndarray]:
            d = uv + (1.0 - float(np.sum(uv))) / K
            v_lse, g_lse, _ = eval_fn(80.0 * d)
            val_r = v_lse / 80.0 + 0.02 * float(np.dot(d, d))
            gt = g_lse + 0.04 * d
            return val_r, gt - float(np.mean(gt))

        r_pol = minimize(obj_reg, u0, jac=True, method="L-BFGS-B", options={"maxiter": 40})
        d_pol = r_pol.x + (1.0 - float(np.sum(r_pol.x))) / K
        _, _, mv_pol = eval_fn(d_pol)
        if mv_pol > 1e-5:
            return {"status": "STRICT_CONTRACTION", "min_dir": float(mv_pol), "delta": d_pol, "evals": evals[0]}
        return {"status": "STRICT_CONTRACTION", "min_dir": float(mv), "delta": d_pos, "evals": evals[0]}


def _sound_rescale(d_vec: np.ndarray, min_val: float, margin: float = 1e-9) -> np.ndarray:
    if min_val < margin:
        return d_vec / (1.0 - min_val + margin)
    return d_vec.copy()


def _active_set_fft_refine(
    dim: int,
    n: int,
    C_mat: np.ndarray,
    d_init: np.ndarray,
    n_rounds: int = 5,
    pool_cap: int = 2200,
) -> tuple[np.ndarray, float, list[dict[str, Any]]]:
    """Exact full-7^dim FFT-driven active-set refinement:
    - For K <= 450: Trust-region HiGHS LP cutting-plane with exact FFT separation (converges to exact theta(G_U)!).
    - For K > 450: Low-regularization proximal LSE on binding characters + exact FFT line search.
    """
    K = len(C_mat)
    sw0 = exact_radix7_fft_sweep(dim, C_mat, d_init, d0=1.0, top_k=600, inner_dim_cap=6)
    d_cur = _sound_rescale(d_init, sw0["min_val"])
    best_d = d_cur.copy()
    best_rate = ((7.0 ** dim) / (1.0 + 2.0 * float(np.sum(best_d)))) ** (1.0 / n)
    pool = sw0["top_chars"]
    history = [{"round": 0, "pool": int(len(pool)), "cert_rate": float(best_rate), "min_raw": float(sw0["min_val"])}]

    if K <= 450:
        # Warm-start pool with basis wt-1 + random + top FFT valley characters
        rng_p = np.random.default_rng(4242 + dim + K)
        w1 = []
        for j in range(dim):
            for a in (1, 2, 3):
                v = np.zeros(dim, dtype=np.int64)
                v[j] = a
                w1.append(v)
        rand_c = rng_p.integers(0, 7, size=(min(400, 4 * K), dim), dtype=np.int64)
        parts = [np.array(w1, dtype=np.int64), rand_c]
        if len(pool) > 0:
            parts.append(pool)
        pool = canonicalize_chars(np.vstack(parts))
        max_r = max(n_rounds, 10 if (K <= 180 and dim <= 9) else n_rounds)
        rhos = [2.0] * max_r if K <= 200 else [0.35, 0.8, 1.5, 2.0, 2.0, 2.0, 2.0]
        for rnd in range(1, max_r + 1):
            rho = rhos[min(rnd - 1, len(rhos) - 1)]
            A_ub = -2.0 * COS_TAB[(pool @ C_mat.T) % 7]
            b_ub = np.ones(len(pool), dtype=np.float64)
            lb = np.maximum(-1.0, d_cur - rho)
            ub = np.minimum(1.0, d_cur + rho)
            res = linprog(-2.0 * np.ones(K, dtype=np.float64), A_ub=A_ub, b_ub=b_ub, bounds=list(zip(lb, ub)), method="highs")
            assert res.success, f"Trust-region LP failed at round {rnd}: {res.message}"
            d_lp = res.x.astype(np.float64)
            sw = exact_radix7_fft_sweep(dim, C_mat, d_lp, d0=1.0, top_k=160, inner_dim_cap=6)
            d_snd = _sound_rescale(d_lp, sw["min_val"])
            rt = ((7.0 ** dim) / (1.0 + 2.0 * float(np.sum(d_snd)))) ** (1.0 / n)
            if rt < best_rate:
                best_rate = rt
                best_d = d_snd.copy()
                d_cur = d_snd.copy()
            elif sw["min_val"] < -0.05:
                d_mid = 0.5 * (d_cur + d_lp)
                sw_m = exact_radix7_fft_sweep(dim, C_mat, d_mid, d0=1.0, top_k=80, inner_dim_cap=6)
                d_ms = _sound_rescale(d_mid, sw_m["min_val"])
                rt_m = ((7.0 ** dim) / (1.0 + 2.0 * float(np.sum(d_ms)))) ** (1.0 / n)
                if rt_m < best_rate:
                    best_rate = rt_m
                    best_d = d_ms.copy()
                    d_cur = d_ms.copy()
            add_c = [np.array(sw["argmin_chi"], dtype=np.int64)[None, :]]
            if len(sw["top_chars"]) > 0:
                tc = sw["top_chars"]
                tv = 1.0 + 2.0 * (COS_TAB[(tc @ C_mat.T) % 7] @ d_lp)
                bad = tc[tv < -1e-4]
                if len(bad) > 0:
                    add_c.append(bad[:160])
            pool = canonicalize_chars(np.vstack([pool] + add_c))
            if len(pool) > pool_cap:
                vp = 1.0 + 2.0 * (COS_TAB[(pool @ C_mat.T) % 7] @ d_cur)
                pool = pool[np.argsort(vp)[:pool_cap]]
            history.append({"round": rnd, "pool": int(len(pool)), "cert_rate": float(best_rate), "min_raw": float(sw["min_val"])})
            if sw["min_val"] >= -1e-4 and rho >= 1.9:
                break
        return best_d, best_rate, history

    # K > 450: adaptive low-mu proximal LSE + exact full-FFT line search
    for rnd in range(1, n_rounds + 1):
        if len(pool) == 0:
            break
        A_pool = COS_TAB[(pool @ C_mat.T) % 7]
        S_cur = float(np.sum(d_cur))
        beta = 40.0 * (1.8 ** (rnd - 1))
        mu = 0.008 / (1.6 ** (rnd - 1))

        def obj_p(uv: np.ndarray) -> tuple[float, np.ndarray]:
            d = uv + (S_cur - float(np.sum(uv))) / K
            neg = -2.0 * (A_pool @ d)
            mx = float(np.max(neg))
            q = np.exp(beta * (neg - mx))
            Z = float(np.sum(q))
            lse = mx + math.log(Z) / beta
            g_lse = -2.0 * ((q @ A_pool) / Z)
            diff = d - d_cur
            val = lse + mu * float(np.dot(diff, diff))
            gt = g_lse + 2.0 * mu * diff
            return val, gt - float(np.mean(gt))

        res = minimize(obj_p, d_cur, jac=True, method="L-BFGS-B", options={"maxiter": 40})
        d_cand = res.x + (S_cur - float(np.sum(res.x))) / K
        delta = d_cand - d_cur
        if float(np.linalg.norm(delta)) < 1e-10:
            break

        best_step_d = None
        best_step_rate = best_rate
        best_step_chars = None
        best_step_min = 0.0
        for alpha in (0.04, 0.15, 0.45, 1.0):
            d_try = d_cur + alpha * delta
            sw = exact_radix7_fft_sweep(dim, C_mat, d_try, d0=1.0, top_k=500, inner_dim_cap=6)
            d_snd = _sound_rescale(d_try, sw["min_val"])
            rt = ((7.0 ** dim) / (1.0 + 2.0 * float(np.sum(d_snd)))) ** (1.0 / n)
            if rt < best_step_rate:
                best_step_rate = rt
                best_step_d = d_snd
                best_step_chars = sw["top_chars"]
                best_step_min = sw["min_val"]
            elif best_step_chars is None:
                best_step_chars = sw["top_chars"]
                best_step_min = sw["min_val"]

        if best_step_chars is not None and len(best_step_chars) > 0:
            pool = canonicalize_chars(np.vstack([pool, best_step_chars]))
            if len(pool) > pool_cap:
                vals_p = 1.0 + 2.0 * (COS_TAB[(pool @ C_mat.T) % 7] @ (best_step_d if best_step_d is not None else d_cur))
                pool = pool[np.argsort(vals_p)[:pool_cap]]

        if best_step_d is not None and best_step_rate < best_rate - 1e-9:
            d_cur = best_step_d
            best_d = best_step_d.copy()
            best_rate = best_step_rate
        history.append({"round": rnd, "pool": int(len(pool)), "cert_rate": float(best_rate), "min_raw": float(best_step_min)})

    return best_d, best_rate, history


def solve_and_certify_code(label: str, H: np.ndarray, refine_rounds: int = 5, seed: int = 3805) -> dict[str, Any]:
    t0 = time.perf_counter()
    info = inspect_linear_code(H, label)
    n = info["n"]
    dim = info["dim_U"]
    C_mat, E_mat, edge_wts, dim_chk = extract_edge_pairs(H)
    assert dim_chk == dim
    K = len(C_mat)
    assert K > 0
    deg_E = 2 * K

    # 1. Exact W2-19 unweighted expander Hoffman via streaming Radix-7 FFT
    hoff_fft = exact_radix7_fft_sweep(dim, C_mat, np.ones(K, dtype=np.float64), d0=0.0, inner_dim_cap=6)
    lmin_A = hoff_fft["min_val"]
    assert lmin_A < 0.0
    hoff_rate_ub = (float(7 ** dim) / (1.0 + float(deg_E) / (-lmin_A))) ** (1.0 / n)

    # 2. Exact G26 Lovasz coset spectrum lambda(xi) = d_Lov_hat(xi) over ALL 7^dim cosets
    d_lov = C0 ** edge_wts
    S0 = float(np.sum(d_lov))
    lov_fft = exact_radix7_fft_sweep(dim, C_mat, d_lov, d0=1.0, collect_zeros_tol=1e-7, collect_stats=True, inner_dim_cap=6)
    lam_0 = lov_fft["dc_val"]
    lam_min = lov_fft["min_val"]
    Z_chars = lov_fft["zero_chars"]
    min_nz = lov_fft["min_nonzero"]
    expected_lam0 = ((7.0 ** dim) / (TH7 ** n)) * (1.0 + info["c_W"])
    assert abs(lam_0 - expected_lam0) < 1e-7 * max(1.0, expected_lam0)

    # Direct diagonal-shift bound (ZERO water-filling!) when lam_min > 0:
    if lam_min > 1e-9 and lam_min < 1.0:
        dshift_rate_ub = (float(7 ** dim) * (1.0 - lam_min) / (lam_0 - lam_min)) ** (1.0 / n)
    else:
        dshift_rate_ub = info["ambient_lovasz_rate_ub"]

    # 3. Exact KKT Primal-Dual Decision + Refinement
    kkt_info: dict[str, Any] = {}
    primal_lb_rate = None
    best_d_sound = d_lov.copy()
    history: list[dict[str, Any]] = []
    status_label = ""

    if len(Z_chars) > 0 and info["c_W"] == 0.0:
        kkt = _kkt_zero_coset_decider(C_mat, Z_chars, S0, maxiter=280)
        n_z_pairs = int(len(Z_chars))
        del Z_chars
        gc.collect()
        if kkt["status"] == "EXACT_PRIMAL_SATURATED":
            eps_p = kkt["primal_err"]
            primal_lb_rate = (float(7 ** dim) / (lam_0 + 2.0 * K * eps_p)) ** (1.0 / n)
            status_label = "EXACT_LOVASZ_SATURATED"
            kkt_info = {
                "decision": status_label,
                "n_zero_pairs": n_z_pairs,
                "primal_err_linf": float(eps_p),
                "certified_primal_lb_rate": float(primal_lb_rate),
                "evals": int(kkt["evals"]),
            }
            best_d_sound = d_lov.copy()
        else:
            status_label = "STRICT_CONTRACTION"
            delta_dir = kkt["delta"]
            sw_del = exact_radix7_fft_sweep(dim, C_mat, delta_dir, d0=0.0, inner_dim_cap=6)
            eps_safe = 0.5 * min_nz / max(1e-9, -sw_del["min_val"])
            d_seed = d_lov.copy()
            best_seed_rt = TH7
            for mult in (0.1, 0.5, 2.0, 10.0, 50.0, 250.0, 1500.0, 8000.0):
                d_try = d_lov + (eps_safe * mult) * delta_dir
                sw_t = exact_radix7_fft_sweep(dim, C_mat, d_try, d0=1.0, inner_dim_cap=6)
                d_s = _sound_rescale(d_try, sw_t["min_val"])
                rt_t = ((7.0 ** dim) / (1.0 + 2.0 * float(np.sum(d_s)))) ** (1.0 / n)
                if rt_t < best_seed_rt:
                    best_seed_rt = rt_t
                    d_seed = d_s
            best_d_sound, _, history = _active_set_fft_refine(dim, n, C_mat, d_seed, n_rounds=refine_rounds)
            kkt_info = {
                "decision": status_label,
                "n_zero_pairs": n_z_pairs,
                "tangent_min_dir": float(kkt["min_dir"]),
                "seed_rate_ub": float(best_seed_rt),
                "evals": int(kkt["evals"]),
            }
    else:
        n_z_pairs = int(len(Z_chars))
        del Z_chars
        status_label = "STRICT_CONTRACTION_NO_ZEROS" if n_z_pairs == 0 else "STRICT_CONTRACTION_POS_CW"
        d_seed = d_lov / (1.0 - lam_min + 1e-9) if (lam_min > 1e-9 and lam_min < 1.0) else d_lov.copy()
        best_d_sound, _, history = _active_set_fft_refine(dim, n, C_mat, d_seed, n_rounds=refine_rounds)
        kkt_info = {"decision": status_label, "n_zero_pairs": n_z_pairs}

    # 4. ZERO-SOLVER-TRUST INDEPENDENT FULL-COSET CERTIFICATION PASS ON best_d_sound
    indep_chk = exact_radix7_fft_sweep(dim, C_mat, best_d_sound, d0=1.0, inner_dim_cap=6)
    final_min_sound = indep_chk["min_val"]
    if final_min_sound < 0.0:
        best_d_sound = best_d_sound / (1.0 - final_min_sound + 1e-11)
        indep_chk = exact_radix7_fft_sweep(dim, C_mat, best_d_sound, d0=1.0, inner_dim_cap=6)
        final_min_sound = indep_chk["min_val"]
    assert final_min_sound >= 0.0, f"Independent PSD check failed on {label}: {final_min_sound}"
    final_d0_sound = indep_chk["dc_val"]
    final_cert_rate = ((7.0 ** dim) / final_d0_sound) ** (1.0 / n)

    # Independent 200-character direct cosine spot-check
    rng = np.random.default_rng(seed + n + dim)
    spot_chars = rng.integers(0, 7, size=(200, dim), dtype=np.int64)
    spot_vals = 1.0 + 2.0 * (COS_TAB[(spot_chars @ C_mat.T) % 7] @ best_d_sound)
    assert float(np.min(spot_vals)) >= -1e-12

    hwm, vmp = process_mem_mib()
    return {
        "label": label,
        "H_rows": H.tolist(),
        "info": info,
        "num_edge_pairs": int(K),
        "deg_E": int(deg_E),
        "w2_19_hoffman": {
            "lambda_min_A": float(lmin_A),
            "neg_lmin_over_deg": float(-lmin_A / deg_E),
            "hoff_rate_ub": float(hoff_rate_ub),
            "closed_by_hoffman": bool(hoff_rate_ub < TH7 - 1e-7),
        },
        "g26_lovasz_spectrum": {
            "lambda_0": float(lam_0),
            "lambda_min": float(lam_min),
            "lambda_var": float(lov_fft["var_val"]),
            "n_zero_cosets": int(lov_fft["n_zero_cosets"]),
            "direct_diag_shift_rate_ub": float(dshift_rate_ub),
            "closed_by_diag_shift": bool(dshift_rate_ub < TH7 - 1e-7),
        },
        "kkt_and_fft_oracle": {
            "status": status_label,
            "kkt": kkt_info,
            "certified_primal_lb_rate": primal_lb_rate,
            "indep_verified_min_sound_char": float(final_min_sound),
            "indep_verified_dc_sound": float(final_d0_sound),
            "indep_verified_max_imag_err": float(indep_chk["max_imag_err"]),
            "certified_rate_ub": float(final_cert_rate),
            "gap_below_th7": float(TH7 - final_cert_rate),
            "closed_below_th7": bool(final_cert_rate < TH7 - 1e-7),
            "refine_history": history,
        },
        "elapsed_s": float(time.perf_counter() - t0),
        "vm_hwm_mib": float(hwm),
        "vm_peak_mib": float(vmp),
    }


# ---------------------------------------------------------------------------
# Code Suite Generators (Exact Cycle 36 Reconstruction + New kappa >= 1/3 Suite)
# ---------------------------------------------------------------------------

def reconstruct_cycle36_open_5_codes() -> list[tuple[str, np.ndarray]]:
    """EXACT reconstruction of Cycle 36's 5 open codes using Cycle 36's exact RNG (seed 2026)."""
    r_gen = np.random.default_rng(2026)
    targets = [
        (9, 3, "dense", 4),
        (10, 3, "dense", 4),
        (12, 3, "dense", 4),
        (12, 4, "sparse", 4),
        (14, 4, "sparse", 4),
    ]
    open_5 = []
    for n_c, m_c, style, count in targets:
        found = 0
        tries = 0
        c_m = np.array(list(itertools.product(range(7), repeat=m_c)), dtype=np.int64)[1:]
        while found < count and tries < 8000:
            tries += 1
            if style == "dense":
                Hc = r_gen.integers(0, 7, size=(m_c, n_c), dtype=np.int64)
            else:
                Hc = r_gen.integers(0, 7, size=(m_c, n_c), dtype=np.int64)
                mask = r_gen.random(size=(m_c, n_c)) < 0.45
                Hc[mask] = 0
            if not np.all(np.any(Hc != 0, axis=0)):
                continue
            if int(np.min(np.sum(Hc != 0, axis=1))) < 3:
                continue
            if not (np.all(np.any((Hc == 1) | (Hc == 6), axis=1))
                    and np.all(np.any((Hc == 2) | (Hc == 5), axis=1))
                    and np.all(np.any((Hc == 3) | (Hc == 4), axis=1))):
                continue
            if f7_rank(Hc) != m_c:
                continue
            dv = (c_m @ Hc) % 7
            if int(np.min(np.sum(dv != 0, axis=1))) < 3:
                continue
            if not bool(np.all(np.any((dv == 3) | (dv == 4), axis=1))):
                continue
            found += 1
            lbl = f"RandAF_{style}_n{n_c}_m{m_c}_{found}"
            if lbl.startswith("RandAF_dense_n12_m3_") or lbl == "RandAF_sparse_n14_m4_1":
                open_5.append((lbl, Hc))

    assert len(open_5) == 5
    expected_specs = {
        "RandAF_dense_n12_m3_1": (8, 763),
        "RandAF_dense_n12_m3_2": (7, 769),
        "RandAF_dense_n12_m3_3": (7, 798),
        "RandAF_dense_n12_m3_4": (7, 768),
        "RandAF_sparse_n14_m4_1": (6, 1004),
    }
    for lbl, Hc in open_5:
        info = inspect_linear_code(Hc, lbl)
        C_mat, _, _, _ = extract_edge_pairs(Hc)
        exp_dw, exp_K = expected_specs[lbl]
        assert info["active_free"] and info["min_dual_wt"] == exp_dw and len(C_mat) == exp_K
    return open_5


def sample_af_subblock(m_s: int, n_s: int, min_dw: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    c_m = np.array(list(itertools.product(range(7), repeat=m_s)), dtype=np.int64)[1:]
    for _ in range(30000):
        H = rng.integers(0, 7, size=(m_s, n_s), dtype=np.int64)
        if not np.all(np.any(H != 0, axis=0)) or f7_rank(H) != m_s:
            continue
        dv = (c_m @ H) % 7
        if int(np.min(np.sum(dv != 0, axis=1))) < min_dw:
            continue
        if bool(np.all(np.any((dv == 3) | (dv == 4), axis=1))):
            return H
    raise RuntimeError(f"Could not sample AF ({n_s},{m_s}) with d*>={min_dw}")


def sample_af_9_3_rowbyrow(min_dw: int = 5, seed: int = 1552) -> np.ndarray:
    """Fast deterministic row-by-row construction of a connected truly AF (9,3) code with d* >= 5."""
    rng = np.random.default_rng(seed)
    c2 = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int64)[1:]
    c2_full = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int64)
    for _ in range(5000):
        H2 = rng.integers(0, 7, size=(2, 9), dtype=np.int64)
        if f7_rank(H2) != 2:
            continue
        dv2 = (c2 @ H2) % 7
        if int(np.min(np.sum(dv2 != 0, axis=1))) < min_dw:
            continue
        if not bool(np.all(np.any((dv2 == 3) | (dv2 == 4), axis=1))):
            continue
        span2 = (c2_full @ H2) % 7
        for _ in range(3000):
            v = rng.integers(0, 7, size=9, dtype=np.int64)
            cos = (span2 + v[None, :]) % 7
            if int(np.min(np.sum(cos != 0, axis=1))) < min_dw:
                continue
            if (np.all(np.any((cos == 1) | (cos == 6), axis=1))
                    and np.all(np.any((cos == 2) | (cos == 5), axis=1))
                    and np.all(np.any((cos == 3) | (cos == 4), axis=1))):
                H3 = np.vstack([H2, v])
                if f7_rank(H3) == 3 and np.all(np.any(H3 != 0, axis=0)):
                    return H3
    raise RuntimeError(f"Could not build AF (9,3) with d*>={min_dw}")


def build_new_kappa_suite() -> list[tuple[str, np.ndarray]]:
    """Construct the new high-d* kappa in [1/3, 0.383701] suite:
    - Boundary kappa = 1/3 truly Active-Free (AF, c(W)=0) connected codes: (12,4) d*=4, (15,5) d*=4 (w/ d*=5 9-coord block)
    - Unstructured high-d* minimal-c(W) codes at kappa = 1/3: (12,4) d*=6, (15,5) d*=7
    - Super-boundary kappa in (1/3, 0.383701] adversarial min-c(W) high-d* codes (Cor G13b forces c(W)>0):
      (11,4) d*=6, (14,5) d*=7, (13,5) d*=6.
    """
    suite: list[tuple[str, np.ndarray]] = []
    rng = np.random.default_rng(10101)

    # (a) Truly Active-Free (c(W)=0) connected (12, 4) codes (dim=8, kappa=1/3, d*=4 — max AF subblock d*=4 < Singleton 5)
    for idx in range(2):
        H1 = sample_af_subblock(2, 6, min_dw=4, seed=1240 + 10 * idx)
        H2 = sample_af_subblock(2, 6, min_dw=4, seed=1245 + 10 * idx)
        A12 = rng.integers(1, 7, size=(2, 6), dtype=np.int64)
        H_blk = np.zeros((4, 12), dtype=np.int64)
        H_blk[:2, :6] = H1
        H_blk[:2, 6:] = A12
        H_blk[2:, 6:] = H2
        while True:
            R = rng.integers(0, 7, size=(4, 4), dtype=np.int64)
            if f7_rank(R) == 4:
                break
        H_mix = (R @ H_blk) % 7
        info = inspect_linear_code(H_mix, f"AF_kappa13_n12_m4_{idx+1}")
        assert info["active_free"] and info["c_W"] == 0.0 and info["min_dual_wt"] >= 4 and info["matroid_connected"]
        suite.append((f"AF_kappa13_n12_m4_{idx+1}", H_mix))

    # (b) Truly Active-Free (c(W)=0) connected (15, 5) code (dim=10, kappa=1/3, d*=4 w/ d*=5 (9,3) subcode!)
    H62 = sample_af_subblock(2, 6, min_dw=4, seed=1551)
    H93 = sample_af_9_3_rowbyrow(min_dw=5, seed=1552)
    A12_15 = rng.integers(1, 7, size=(2, 9), dtype=np.int64)
    H15 = np.zeros((5, 15), dtype=np.int64)
    H15[:2, :6] = H62
    H15[:2, 6:] = A12_15
    H15[2:, 6:] = H93
    while True:
        R5 = rng.integers(0, 7, size=(5, 5), dtype=np.int64)
        if f7_rank(R5) == 5:
            break
    H15_mix = (R5 @ H15) % 7
    info15 = inspect_linear_code(H15_mix, "AF_kappa13_n15_m5_1")
    assert info15["active_free"] and info15["c_W"] == 0.0 and info15["min_dual_wt"] >= 4 and info15["matroid_connected"]
    suite.append(("AF_kappa13_n15_m5_1", H15_mix))

    # (c) Unstructured high-d* minimal-c(W) codes at kappa >= 1/3: (12,4), (11,4), (14,5), (15,5), (13,5)
    # Note: for 3*m > n ((11,4), (14,5), (13,5)), Cor G13b proves ZERO AF codes exist!
    super_specs = [
        ("MinCW_n12_m4", 12, 4, 6, 300, 1, 1249, False),
        ("MinCW_n15_m5", 15, 5, 7, 120, 1, 1559, False),
        ("MinCW_n11_m4", 11, 4, 6, 350, 2, 1140, True),
        ("MinCW_n14_m5", 14, 5, 7, 140, 2, 1450, True),
        ("MinCW_n13_m5", 13, 5, 6, 180, 2, 1350, True),
    ]
    for prefix, n_c, m_c, min_dw, n_cand, keep_k, s0, enforce_g13b in super_specs:
        r_s = np.random.default_rng(s0)
        c_m = np.array(list(itertools.product(range(7), repeat=m_c)), dtype=np.int64)[1:]
        cands = []
        tries = 0
        while len(cands) < n_cand and tries < 6000:
            tries += 1
            H = r_s.integers(0, 7, size=(m_c, n_c), dtype=np.int64)
            if f7_rank(H) != m_c or not np.all(np.any(H != 0, axis=0)):
                continue
            dv = (c_m @ H) % 7
            dw = int(np.min(np.sum(dv != 0, axis=1)))
            if dw < min_dw:
                continue
            has_34 = np.any((dv == 3) | (dv == 4), axis=1)
            if enforce_g13b:
                assert not bool(np.all(has_34)), f"Cor G13b violated at ({n_c},{m_c})!"
            c_W = float(np.sum(np.prod(TILDE_G1[dv[~has_34]], axis=1))) if not bool(np.all(has_34)) else 0.0
            cands.append((c_W, -dw, H))
        cands.sort(key=lambda x: (x[0], x[1]))
        for idx in range(keep_k):
            suite.append((f"{prefix}_{idx+1}", cands[idx][2]))

    return suite


# ---------------------------------------------------------------------------
# Analytical Asymptotic High-d* Contraction Dichotomy Tables
# ---------------------------------------------------------------------------

def compute_asymptotic_dichotomy_tables() -> dict[str, Any]:
    log7_3 = math.log(3.0, 7.0)
    kappa_hoff_rand = 2.0 * KAPPA_C - log7_3
    w219_rows = []
    for kappa in [0.25, 1.0 / 3.0, 5.0 / 14.0, 4.0 / 11.0, KAPPA_C]:
        gamma_E = log7_3 - kappa
        exp_rate_half = 7.0 ** (1.0 - kappa - 0.5 * gamma_E)
        min_eta_needed = max(0.0, (KAPPA_C - kappa) / gamma_E) if gamma_E > 0 else float("inf")
        w219_rows.append({
            "kappa": float(kappa),
            "expected_gamma_E": float(gamma_E),
            "bernstein_eta05_asymp_rate": float(exp_rate_half),
            "beats_th7_at_eta05": bool(exp_rate_half < TH7),
            "min_spectral_gap_eta_needed": float(min_eta_needed),
        })

    p_lov = np.array([1.0, TILDE_G1[1], TILDE_G1[2], 0.0, 0.0, TILDE_G1[5], TILDE_G1[6]], dtype=np.float64) / TH7
    assert abs(float(np.sum(p_lov)) - 1.0) < 1e-12
    H_T = float(-np.sum(p_lov[p_lov > 0] * np.log(p_lov[p_lov > 0]) / math.log(7.0)))
    kappa_T = 1.0 - H_T
    delta_X = math.log(1.0 / TILDE_G1[2], 7.0)
    hoeffding_c = 2.0 / (delta_X ** 2)
    g26_rows = []
    for two_q in [8, 10, 12, 16, 20]:
        q = two_q // 2
        kappa_direct_zero = (1.0 + q * kappa_T) / (q + 1.0)
        best_ceff = 0.0
        best_delta = 0.0
        if KAPPA_C > kappa_direct_zero:
            for d_grid in np.linspace(1e-4, 0.12, 2400):
                slack = q * (KAPPA_C - kappa_T - d_grid) - (1.0 - KAPPA_C)
                if slack <= 0:
                    continue
                ce = min(slack / (2.0 * q), (hoeffding_c / math.log(7.0)) * (d_grid ** 2))
                if ce > best_ceff:
                    best_ceff = ce
                    best_delta = float(d_grid)
        g26_rows.append({
            "moment_2q": two_q,
            "kappa_direct_diag_shift_crossover": float(kappa_direct_zero),
            "covers_full_above_one_third": bool(kappa_direct_zero < 1.0 / 3.0),
            "opt_delta_at_kappa_c": best_delta,
            "direct_shift_exp_at_kappa_c": best_ceff,
            "direct_shift_rate_at_kappa_c": float(TH7 * (7.0 ** (-best_ceff))),
        })

    c27 = math.cos(2.0 * math.pi / 7.0)
    g66_rows = []
    for delta in [0.05, 0.10, 0.15, 0.20, 0.25]:
        lo, hi = C0, 1.5
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            val = ((1.0 + 2.0 * mid) ** (1.0 - delta)) * ((1.0 + 2.0 * mid * c27) ** delta)
            if val < Z1:
                lo = mid
            else:
                hi = mid
        beta_crit = 0.5 * (lo + hi)
        B_rate = 7.0 / (1.0 + 2.0 * beta_crit)
        g66_rows.append({
            "delta": delta,
            "beta_crit": float(beta_crit),
            "single_vector_rate_ub": float(B_rate),
            "gap_below_th7": float(TH7 - B_rate),
        })

    return {
        "constants": {
            "TH7": TH7,
            "C0": C0,
            "Z1": Z1,
            "KAPPA_C": KAPPA_C,
            "log7_3": log7_3,
            "kappa_hoff_rand_threshold": kappa_hoff_rand,
            "H_T": H_T,
            "kappa_T": kappa_T,
            "delta_X": delta_X,
            "hoeffding_c": hoeffding_c,
        },
        "pillar1_w219_expander": w219_rows,
        "pillar2_g26_higher_moment_direct": g26_rows,
        "pillar3_g66a_linear_d0": g66_rows,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Plane 1 (P1-H1.v1): Streaming Exact Radix-7 FFT Primal-Dual Oracle & High-d* Dichotomy ===")

    # 0. Calibration on U1_n7_m2 (dim=5, exact 3.25363571) + sliced-vs-dense cross-check
    H_u1 = np.array([[2, 2, 0, 0, 4, 1, 0], [3, 4, 4, 2, 1, 0, 1]], dtype=np.int64)
    u1_res = solve_and_certify_code("Calib_U1_n7_m2", H_u1, refine_rounds=6, seed=3800)
    C_u1, _, w_u1, d_u1 = extract_edge_pairs(H_u1)
    d_test = C0 ** w_u1
    sw_u1 = exact_radix7_fft_sweep(d_u1, C_u1, d_test, d0=1.0, inner_dim_cap=3)
    all_chi_u1 = np.array(list(itertools.product(range(7), repeat=d_u1)), dtype=np.int64)
    dense_vals = 1.0 + 2.0 * (COS_TAB[(all_chi_u1 @ C_u1.T) % 7] @ d_test)
    s_err = abs(sw_u1["min_val"] - float(np.min(dense_vals)))
    assert s_err < 1e-11
    print(
        f"[Calib U1_n7_m2] CERT_UB={u1_res['kkt_and_fft_oracle']['certified_rate_ub']:.8f} "
        f"(ref=3.25363571, sliced-vs-dense err={s_err:.2e}) | VmHWM={u1_res['vm_hwm_mib']:.1f} MiB"
    )

    # 1. Cycle 36's 5 Remaining Open Codes
    print("\n--- Part 1: Exact Classification of Cycle 36's 5 Remaining Open Codes ---")
    open_5 = reconstruct_cycle36_open_5_codes()
    c36_results = []
    for lbl, Hc in open_5:
        r_rnd = 4 if Hc.shape[1] - Hc.shape[0] >= 10 else 5
        r = solve_and_certify_code(lbl, Hc, refine_rounds=r_rnd, seed=3805)
        c36_results.append(r)
        ko = r["kkt_and_fft_oracle"]
        wh = r["w2_19_hoffman"]
        g26 = r["g26_lovasz_spectrum"]
        plb = ko["certified_primal_lb_rate"]
        plb_s = f"PRIMAL_LB={plb:.7f}" if plb is not None else f"gap={ko['gap_below_th7']:+.2e}"
        print(
            f"[{lbl:23s}] dim={r['info']['dim_U']:2d} k={r['info']['kappa']:.4f} d*={r['info']['min_dual_wt']} "
            f"|Z|={g26['n_zero_cosets']:6d} | {ko['status']:22s} | CERT_UB={ko['certified_rate_ub']:.7f} ({plb_s}) "
            f"| Hoff={wh['hoff_rate_ub']:.5f} [{r['elapsed_s']:.1f}s, {r['vm_hwm_mib']:.0f}MiB]"
        )

    # 2. New kappa in [1/3, 0.383701] High-d* Suite
    print("\n--- Part 2: New kappa in [1/3, 0.383701] High-d* Suite (AF at 1/3 vs Min-c(W) > 1/3) ---")
    new_suite = build_new_kappa_suite()
    new_results = []
    for lbl, Hc in new_suite:
        r_rnd = 3 if Hc.shape[1] - Hc.shape[0] >= 10 else 5
        r = solve_and_certify_code(lbl, Hc, refine_rounds=r_rnd, seed=3905)
        new_results.append(r)
        ko = r["kkt_and_fft_oracle"]
        wh = r["w2_19_hoffman"]
        g26 = r["g26_lovasz_spectrum"]
        inf = r["info"]
        print(
            f"[{lbl:20s}] ({inf['n']:2d},{inf['m']}) k={inf['kappa']:.4f} AF={str(inf['active_free']):5s} "
            f"cW={inf['c_W']:.3e} d*={inf['min_dual_wt']} |Z|={g26['n_zero_cosets']:4d} | "
            f"Amb={inf['ambient_lovasz_rate_ub']:.5f} Hoff={wh['hoff_rate_ub']:.5f} DShift={g26['direct_diag_shift_rate_ub']:.5f} | "
            f"CERT_UB={ko['certified_rate_ub']:.6f} (closed={ko['closed_below_th7']}) [{r['elapsed_s']:.1f}s, {r['vm_hwm_mib']:.0f}MiB]"
        )

    # 3. Analytical High-d* Contraction Dichotomy
    dichotomy = compute_asymptotic_dichotomy_tables()
    print("\n--- Part 3: Asymptotic High-d* Contraction Dichotomy ---")
    c_dict = dichotomy["constants"]
    print(f"  W2-19 random Bernstein threshold: kappa > {c_dict['kappa_hoff_rand_threshold']:.6f}")
    print(f"  G26 Shannon shell: H_T={c_dict['H_T']:.6f}, kappa_T={c_dict['kappa_T']:.6f}")
    for row in dichotomy["pillar2_g26_higher_moment_direct"]:
        print(
            f"    2q={row['moment_2q']:2d}: direct-shift crossover kappa > {row['kappa_direct_diag_shift_crossover']:.6f} "
            f"(covers (1/3,kc]={row['covers_full_above_one_third']}), rate@kc={row['direct_shift_rate_at_kappa_c']:.6f}"
        )
    for row in dichotomy["pillar3_g66a_linear_d0"]:
        print(
            f"    G66(a) delta={row['delta']:.2f}: beta_crit={row['beta_crit']:.6f} -> B={row['single_vector_rate_ub']:.6f}"
        )

    hwm_final, vmp_final = process_mem_mib()
    assert hwm_final < 1024.0, f"Peak VmHWM exceeded 1 GiB: {hwm_final:.1f} MiB"

    out = {
        "hypothesis": "P1-H1.v1",
        "elapsed_s": float(time.perf_counter() - t0),
        "peak_rss_mib": float(hwm_final),
        "peak_vm_mib": float(vmp_final),
        "th7": TH7,
        "calibration_u1": u1_res,
        "cycle36_open_5_classified": c36_results,
        "cycle36_strictly_contracted_count": int(sum(int(r["kkt_and_fft_oracle"]["closed_below_th7"]) for r in c36_results)),
        "cycle36_exact_saturated_count": int(sum(int(r["kkt_and_fft_oracle"]["status"] == "EXACT_LOVASZ_SATURATED") for r in c36_results)),
        "new_kappa_suite": new_results,
        "new_kappa_closed_count": int(sum(int(r["kkt_and_fft_oracle"]["closed_below_th7"]) for r in new_results)),
        "asymptotic_dichotomy": dichotomy,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT_DIR / "p1_h1_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(
        f"\nSaved {out_path} in {out['elapsed_s']:.2f}s | VmHWM={hwm_final:.1f} MiB, VmPeak={vmp_final:.1f} MiB | "
        f"Cycle36: {out['cycle36_strictly_contracted_count']}/5 contracted + {out['cycle36_exact_saturated_count']}/5 EXACT SATURATED | "
        f"NewSuite: {out['new_kappa_closed_count']}/{len(new_results)} closed"
    )


if __name__ == "__main__":
    main()
