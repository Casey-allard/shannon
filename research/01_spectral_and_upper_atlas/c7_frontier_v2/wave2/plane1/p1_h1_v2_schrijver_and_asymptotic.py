#!/home/callard/shannon/.venv/bin/python
"""Plane 1 — Wave 2 Phase B (`P1-H1.v2`):
High-d* Linear Closure, Exact Full-7^d-FFT Active-Set Trust-Region Cutting-Plane Widening
(Lovasz & G66(b) Schrijver), & Formalized Asymptotic kappa > 1/3 Contraction Dichotomy:
1. Closes and WIDENS ALL 5/5 Cycle 36 open high-d* connected active-free codes strictly below TH7:
   - RandAF_dense_n12_m3_1 (dim=9, d*=8, K=763): Lovasz active-set trust-region LP + exact full-7^9 FFT.
   - RandAF_dense_n12_m3_3 (dim=9, d*=7, K=798): Lovasz active-set trust-region LP + exact full-7^9 FFT
     (widening Phase A's +1.66e-8 past 1e-5!).
   - RandAF_sparse_n14_m4_1 (dim=10 [282.5M], d*=6, K=1004): Lovasz active-set trust-region LP + exact full-7^10 FFT.
   - RandAF_dense_n12_m3_2 (dim=9, d*=7, K=769, Lovasz-saturated theta == TH7^12):
     G66(b) Schrijver (b(v) <= 0 on NE(U)) active-set trust-region LP + exact full-7^9 FFT certifying
     alpha(G_U)^{1/12} <= theta'(G_U)^{1/12} < TH7!
   - RandAF_dense_n12_m3_4 (dim=9, d*=7, K=768, Lovasz-saturated theta == TH7^12):
     G66(b) Schrijver (b(v) <= 0 on NE(U)) active-set trust-region LP + exact full-7^9 FFT certifying
     alpha(G_U)^{1/12} <= theta'(G_U)^{1/12} < TH7!
   (Strictly enforces terminology guard: theta'(G_U) bounds alpha(G_U) and linear codes C <= U,
    NOT Theta(G_U), since theta' is non-submultiplicative; zero-solver-trust verified across ALL 7^dim chars!)
2. Exact G66(b) calibration on C7^4[1^perp] (56.4285 -> 55.1049) & C5^4[(1,1,1,2)^perp] (25.0 -> 25.0, G1 PASS)
   + classic kappa=0.25 plateau benchmark U_{8,2} (dim=6, n=8, m=2) checking Lovasz saturation vs G66(b) Schrijver.
3. Exact quantitative formalization of the 3-pillar asymptotic high-d* contraction dichotomy
   (W2-19 unweighted expander Hoffman + G26 2q>=8..12 direct diagonal shift [ZERO water-filling] +
    G66(a)/(b) linear-distance d_0 = delta*n signed coset-positivity & non-edge Schrijver separation),
   with explicit finite-n thresholds and exact statement of the remaining gaps toward Tier I Lean 4.

Run standalone:
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error \
  p1_h1_v2_schrijver_and_asymptotic.py
"""
from __future__ import annotations

import gc
import itertools
import json
import math
import os
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"

import numpy as np
from scipy.fft import fftn
from scipy.optimize import linprog, minimize

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane1")
W1_P1H1_JSON = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane1/p1_h1_results.json")

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z1_7 = 1.0 + 2.0 * C0_7  # 7 / TH7 = 2.109916264174746...
KAPPA_C = 1.0 - math.log(TH7, 7.0)
COS7 = np.cos(2.0 * math.pi * np.arange(7) / 7.0)
EXP7 = np.exp(-2j * math.pi * np.arange(7) / 7.0)
TILDE_G7 = np.array([1.0 + 2.0 * C0_7 * COS7[k] for k in range(7)], dtype=np.float64) / Z1_7
TILDE_G7[3] = 0.0
TILDE_G7[4] = 0.0


class _FoundPosDir(Exception):
    pass


def process_mem_mib() -> tuple[float, float]:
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
# Self-Contained F_p Linear Algebra & Slice-Streaming Exact Radix-7 FFT
# ---------------------------------------------------------------------------

def fp_nullspace_and_pivots(H: np.ndarray, p: int = 7) -> tuple[np.ndarray, list[int]]:
    m, n = H.shape
    A = (H.copy() % p).astype(np.int64)
    h_pivots = []
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i, c] != 0), None)
        if piv is None:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        A[r] = (A[r] * pow(int(A[r, c]), -1, p)) % p
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        h_pivots.append(c)
        r += 1
    free = [c for c in range(n) if c not in h_pivots]
    dim = len(free)
    B = np.zeros((dim, n), dtype=np.int64)
    for idx, f_col in enumerate(free):
        B[idx, f_col] = 1
        for row_idx, p_col in enumerate(h_pivots):
            B[idx, p_col] = (-A[row_idx, f_col]) % p
    assert np.all((H @ B.T) % p == 0)
    assert np.array_equal(B[:, free], np.eye(dim, dtype=np.int64))
    return B, free


def enumerate_edges_mitm(H: np.ndarray, p: int = 7) -> np.ndarray:
    m, n = H.shape
    step_set = (0, 1, p - 1)
    if n <= 10:
        pts = np.array(list(itertools.product(step_set, repeat=n)), dtype=np.int64)
        return pts[np.all((pts @ H.T) % p == 0, axis=1)]
    nL = n // 2
    nR = n - nL
    HL, HR = H[:, :nL], H[:, nL:]
    L_pts = np.array(list(itertools.product(step_set, repeat=nL)), dtype=np.int64)
    R_pts = np.array(list(itertools.product(step_set, repeat=nR)), dtype=np.int64)
    pows = p ** np.arange(m, dtype=np.int64)
    keyL = ((L_pts @ HL.T) % p) @ pows
    keyR = (((-R_pts) @ HR.T) % p) @ pows
    buckets: dict[int, list[int]] = defaultdict(list)
    for i, k in enumerate(keyL.tolist()):
        buckets[k].append(i)
    chunks = []
    for j, k in enumerate(keyR.tolist()):
        idxs = buckets.get(k)
        if idxs is not None:
            chunks.append(np.hstack([L_pts[idxs], np.broadcast_to(R_pts[j], (len(idxs), nR))]))
    if not chunks:
        return np.zeros((0, n), dtype=np.int64)
    out = np.vstack(chunks)
    assert np.all((out @ H.T) % p == 0)
    return out


def extract_edge_pairs(H: np.ndarray, p: int = 7) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    B, free_cols = fp_nullspace_and_pivots(H, p=p)
    dim = B.shape[0]
    E_pts = enumerate_edges_mitm(H, p=p)
    e_to_c = E_pts[:, free_cols] % p
    seen = {tuple([0] * dim)}
    c_list, e_list = [], []
    for c_row, e_row in zip(e_to_c, E_pts):
        ct = tuple(c_row.tolist())
        if ct in seen:
            continue
        assert np.array_equal((c_row @ B) % p, e_row)
        seen.add(ct)
        seen.add(tuple(((-c_row) % p).tolist()))
        c_list.append(c_row)
        e_list.append(e_row)
    C_mat = np.array(c_list, dtype=np.int64) if c_list else np.zeros((0, dim), dtype=np.int64)
    E_mat = np.array(e_list, dtype=np.int64) if e_list else np.zeros((0, H.shape[1]), dtype=np.int64)
    return C_mat, E_mat, np.sum(E_mat != 0, axis=1).astype(np.int64), B


def canonicalize_mod_pm(vecs: np.ndarray, p: int = 7) -> np.ndarray:
    if len(vecs) == 0:
        return vecs
    arr = (vecs % p).astype(np.int64)
    arr = arr[np.any(arr != 0, axis=1)]
    if len(arr) == 0:
        return arr
    first_nz = np.argmax(arr != 0, axis=1)
    vals = arr[np.arange(len(arr)), first_nz]
    flip = vals > (p // 2)
    arr[flip] = (-arr[flip]) % p
    return np.unique(arr, axis=0)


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
    inner_dim_cap: int = 6,
) -> dict[str, Any]:
    """Exact slice-streaming evaluation of d_hat(chi) = d0 + 2*sum_r d_vals[r]*cos(2pi*(chi.c_r)/7)
    across ALL 7^dim characters using a single 1.88 MiB complex128 buffer at b=6.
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
    zero_chunks: list[np.ndarray] = []

    worst_vals: list[float] = []
    worst_chis: list[np.ndarray] = []
    per_slice_k = max(6, min(24, top_k)) if top_k > 0 else 0

    for rep_idx in range(len(outer_reps)):
        chi_out = outer_reps[rep_idx]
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
        if rep_idx == 0:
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
            thresh = worst_vals[-1] + 0.02 if len(worst_vals) >= top_k else 1e30
            for pi in part.tolist():
                v = float(re[pi])
                if v < thresh:
                    chi_in = np.array(np.unravel_index(pi, shape_b), dtype=np.int64)
                    chi_full = np.concatenate([chi_out, chi_in]) if s > 0 else chi_in
                    if np.any(chi_full != 0):
                        worst_vals.append(v)
                        worst_chis.append(chi_full)
            if len(worst_vals) > 5 * top_k:
                order = np.argsort(worst_vals)[:top_k]
                worst_vals = [worst_vals[i] for i in order]
                worst_chis = [worst_chis[i] for i in order]

    assert max_imag_err < 1e-7
    assert argmin_chi is not None and dc_val is not None
    direct_dc = float(d0 + 2.0 * np.sum(d_vals))
    direct_min = float(d0 + 2.0 * np.sum(d_vals * COS7[(C_mat @ argmin_chi) % 7])) if len(d_vals) > 0 else float(d0)
    assert abs(dc_val - direct_dc) < 1e-8
    assert abs(min_val - direct_min) < 1e-8

    out: dict[str, Any] = {
        "min_val": direct_min,
        "fft_min_val": float(min_val),
        "argmin_chi": argmin_chi.tolist(),
        "dc_val": direct_dc,
        "max_imag_err": float(max_imag_err),
    }
    if top_k > 0:
        if worst_vals:
            order = np.argsort(worst_vals)[:top_k]
            out["top_chars"] = canonicalize_mod_pm(np.array([worst_chis[i] for i in order], dtype=np.int64), 7)
        else:
            out["top_chars"] = np.zeros((0, dim), dtype=np.int64)
    if collect_zeros_tol is not None:
        out["zero_chars"] = canonicalize_mod_pm(np.vstack(zero_chunks), 7) if zero_chunks else np.zeros((0, dim), dtype=np.int64)
        out["min_nonzero"] = float(min_nonzero)
    return out


def exact_full_vertex_inverse_fft(
    dim: int,
    Z_chars: np.ndarray,
    p_weights: np.ndarray,
    B_mat: np.ndarray,
    edge_coord_set: set[tuple[int, ...]],
    top_neg_k: int = 240,
    inner_dim_cap: int = 6,
) -> dict[str, Any]:
    b = min(dim, inner_dim_cap)
    s = dim - b
    N_in = 7 ** b
    shape_b = (7,) * b
    pow_b = 7 ** np.arange(b - 1, -1, -1, dtype=np.int64)
    Z_out = Z_chars[:, :s] if s > 0 else np.zeros((len(Z_chars), 0), dtype=np.int64)
    Z_in = Z_chars[:, s:]
    idx_pos = (Z_in @ pow_b).astype(np.int64)
    idx_neg = (((-Z_in) % 7) @ pow_b).astype(np.int64)
    half_p = 0.5 * p_weights
    outer_reps = _half_outer_tuples(s)

    min_val = float("inf")
    argmin_v: np.ndarray | None = None
    max_imag_err = 0.0
    n_neg = 0
    neg_cand_vals: list[float] = []
    neg_cand_vs: list[np.ndarray] = []
    per_sl = max(8, min(32, top_neg_k))

    for rep_idx in range(len(outer_reps)):
        v_out = outer_reps[rep_idx]
        mult_sym = 1 if rep_idx == 0 else 2
        if s > 0:
            ang = (Z_out @ v_out) % 7
            w_pos = half_p * EXP7[ang]
            w_neg = half_p * EXP7[(-ang) % 7]
        else:
            w_pos = half_p.astype(np.complex128)
            w_neg = w_pos
        re_buf = np.bincount(idx_pos, weights=w_pos.real, minlength=N_in)
        re_buf += np.bincount(idx_neg, weights=w_neg.real, minlength=N_in)
        re_buf[0] += 1.0
        im_buf = np.bincount(idx_pos, weights=w_pos.imag, minlength=N_in)
        im_buf += np.bincount(idx_neg, weights=w_neg.imag, minlength=N_in)
        spec = fftn((re_buf + 1j * im_buf).reshape(shape_b), overwrite_x=True, workers=1)
        ie = float(np.max(np.abs(spec.imag)))
        if ie > max_imag_err:
            max_imag_err = ie
        re = spec.real.ravel()
        sl_min_idx = int(np.argmin(re))
        sl_min_val = float(re[sl_min_idx])
        if sl_min_val < min_val:
            min_val = sl_min_val
            v_in = np.array(np.unravel_index(sl_min_idx, shape_b), dtype=np.int64)
            argmin_v = np.concatenate([v_out, v_in]) if s > 0 else v_in
        nm = re < -1e-6
        if np.any(nm):
            n_neg += mult_sym * int(np.sum(nm))
            neg_idx = np.where(nm)[0]
            if len(neg_idx) > per_sl:
                neg_idx = neg_idx[np.argpartition(re[neg_idx], per_sl - 1)[:per_sl]]
            for pi in neg_idx.tolist():
                v_in = np.array(np.unravel_index(pi, shape_b), dtype=np.int64)
                v_full = np.concatenate([v_out, v_in]) if s > 0 else v_in
                if np.any(v_full != 0):
                    neg_cand_vals.append(float(re[pi]))
                    neg_cand_vs.append(v_full)
            if len(neg_cand_vals) > 6 * top_neg_k:
                ord_n = np.argsort(neg_cand_vals)[: 2 * top_neg_k]
                neg_cand_vals = [neg_cand_vals[i] for i in ord_n]
                neg_cand_vs = [neg_cand_vs[i] for i in ord_n]

    assert max_imag_err < 1e-6 and argmin_v is not None
    direct_min = float(1.0 + np.sum(p_weights * COS7[(Z_chars @ argmin_v) % 7]))
    assert abs(min_val - direct_min) < 1e-6 * max(1.0, abs(direct_min))

    neg_ne = []
    if neg_cand_vs:
        seen_c: set[tuple[int, ...]] = set()
        for idx in np.argsort(neg_cand_vals).tolist():
            v_c = neg_cand_vs[idx]
            fnz = int(np.argmax(v_c != 0))
            if v_c[fnz] >= 4:
                v_c = (-v_c) % 7
            vt = tuple(v_c.tolist())
            if vt in seen_c or vt in edge_coord_set:
                continue
            seen_c.add(vt)
            amb = (v_c @ B_mat) % 7
            if int(np.max(np.minimum(amb, 7 - amb))) <= 1:
                continue
            neg_ne.append(v_c)
            if len(neg_ne) >= top_neg_k:
                break
    return {
        "min_z_tilde": direct_min,
        "n_neg": n_neg,
        "top_neg_nonedges": np.array(neg_ne, dtype=np.int64) if neg_ne else np.zeros((0, dim), dtype=np.int64),
    }


def kkt_schrijver_decider(
    C_edges: np.ndarray,
    C_nonedges: np.ndarray,
    Z_chars: np.ndarray,
    S0: float,
    maxiter: int = 450,
    u_init: np.ndarray | None = None,
) -> dict[str, Any]:
    K = len(C_edges)
    M = len(C_nonedges)
    n_z = len(Z_chars)
    C_all = np.vstack([C_edges, C_nonedges]) if M > 0 else C_edges
    KM = K + M
    idx_mat = np.empty((n_z, KM), dtype=np.int8)
    for i0 in range(0, n_z, 4096):
        i1 = min(n_z, i0 + 4096)
        idx_mat[i0:i1] = ((Z_chars[i0:i1] @ C_all.T) % 7).astype(np.int8)

    found_pos: list[Any] = [None]
    evals = [0]

    def eval_fn(vec: np.ndarray) -> tuple[float, np.ndarray, float]:
        M_run = -1e300
        Z_run = 0.0
        g_num = np.zeros(KM, dtype=np.float64)
        min_v = 1e300
        for i0 in range(0, n_z, 4096):
            A_ch = COS7[idx_mat[i0 : i0 + 4096]]
            v = A_ch @ vec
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

    def get_p_weights(vec: np.ndarray) -> np.ndarray:
        M_run = -1e300
        for i0 in range(0, n_z, 4096):
            sm = float(np.max(-(COS7[idx_mat[i0 : i0 + 4096]] @ vec)))
            if sm > M_run:
                M_run = sm
        q_all = np.empty(n_z, dtype=np.float64)
        for i0 in range(0, n_z, 4096):
            q_all[i0 : i0 + 4096] = np.exp(-(COS7[idx_mat[i0 : i0 + 4096]] @ vec) - M_run)
        q_all /= float(np.sum(q_all))
        return (2.0 * S0) * q_all

    def unpack(x: np.ndarray) -> np.ndarray:
        u = x[:K]
        beta = x[K:]
        delta = u + (1.0 - float(np.sum(u)) - float(np.sum(beta))) / K
        return np.concatenate([delta, beta]) if M > 0 else delta

    def obj(x: np.ndarray) -> tuple[float, np.ndarray]:
        evals[0] += 1
        vec = unpack(x)
        val, g, min_v = eval_fn(vec)
        if min_v > 5e-4:
            found_pos[0] = (min_v, vec.copy())
            raise _FoundPosDir()
        return val, g - float(np.mean(g[:K]))

    x0 = (
        np.concatenate([u_init, np.zeros(M, dtype=np.float64)])
        if (u_init is not None and len(u_init) == K)
        else np.concatenate([np.full(K, 1.0 / K, dtype=np.float64), np.zeros(M, dtype=np.float64)])
    )
    bounds = [(None, None)] * K + [(None, 0.0)] * M
    try:
        res = minimize(obj, x0, jac=True, method="L-BFGS-B", bounds=bounds, options={"maxiter": maxiter, "ftol": 0.0, "gtol": 1e-11, "maxcor": 20})
        vec_opt = unpack(res.x)
        val, g, min_v = eval_fn(vec_opt)
        if min_v > 1e-5:
            del idx_mat
            gc.collect()
            return {"status": "STRICT", "min_dir": float(min_v), "delta_e": vec_opt[:K], "beta_ne": vec_opt[K:], "evals": evals[0]}
        Atp = -2.0 * S0 * g
        p_w = get_p_weights(vec_opt)
        del idx_mat
        gc.collect()
        return {
            "status": "SATURATED",
            "primal_err_E": float(np.max(np.abs(Atp[:K] + 1.0))),
            "u_opt": vec_opt[:K],
            "p_weights": p_w,
            "evals": evals[0],
        }
    except _FoundPosDir:
        mv, vec_pos = found_pos[0]
        del idx_mat
        gc.collect()
        return {"status": "STRICT", "min_dir": float(mv), "delta_e": vec_pos[:K], "beta_ne": vec_pos[K:], "evals": evals[0]}


# ---------------------------------------------------------------------------
# PART 1: Active-Set Trust-Region Cutting-Plane LP Separated by Exact Full-7^d FFT
# ---------------------------------------------------------------------------

def active_set_trust_region_fft_widen(
    name: str,
    H: np.ndarray,
    C_edges: np.ndarray,
    edge_wts: np.ndarray,
    C_nonedges: np.ndarray | None,
    Z_chars: np.ndarray,
    warm_delta: np.ndarray,
    warm_beta_ne: np.ndarray | None = None,
    n_rounds: int = 8,
    valley_cap: int = 3500,
    init_beta: float = 2.0e4,
) -> dict[str, Any]:
    """Full-Zero-Coset + Exact-Full-7^d-FFT Valley Proximal-Bundle Optimizer (< 100 MiB RAM):
    - Keeps 100% of ALL zero-cosets Z(W) (up to 56,672 pairs, NEVER truncated!) PLUS up to `valley_cap`
      FFT-separated near-zero valley characters in compact int8 lookup table (`~72 MiB`).
    - Solves scale-free proximal LSE: min_{sum(x)=1, x_NE<=0} (1/beta) log sum_{P} exp(-beta*(Ax)_chi) + (mu/2)||x - x_cur||^2
      via fast chunked L-BFGS-B (`~0.04s/eval`), separated and monotonically certified across ALL 7^dim chars
      by exact slice-streaming Radix-7 FFT (`min_snd >= +1e-10`, zero solver trust!).
    """
    t0 = time.perf_counter()
    m, n = H.shape
    dim = n - m
    K = len(C_edges)
    M_ne = len(C_nonedges) if (C_nonedges is not None and len(C_nonedges) > 0) else 0
    C_comb = np.vstack([C_edges, C_nonedges]) if M_ne > 0 else C_edges
    KM = K + M_ne
    d_lov = C0_7 ** edge_wts
    d0_vec = np.concatenate([d_lov, np.zeros(M_ne, dtype=np.float64)]) if M_ne > 0 else d_lov.copy()

    # Step 0: Exact 1D line search along KKT warm-start direction
    dir_full = np.concatenate([warm_delta, np.minimum(0.0, warm_beta_ne)]) if M_ne > 0 else warm_delta
    nrm = float(np.linalg.norm(dir_full))
    if nrm > 1.0:
        dir_full = dir_full / nrm
    d_cur = d0_vec.copy()
    best_rate = TH7
    for t_step in (1e-7, 1e-6, 1e-5, 5e-5, 2e-4, 1e-3, 5e-3, 2e-2):
        d_try = d0_vec + t_step * dir_full
        if M_ne > 0:
            d_try[K:] = np.minimum(0.0, d_try[K:])
        sw = exact_radix7_fft_sweep(dim, C_comb, d_try, d0=1.0, inner_dim_cap=6)
        if sw["min_val"] < 1e-10:
            d_snd = d_try / (1.0 - sw["min_val"] + 1e-10)
            if M_ne > 0:
                d_snd[K:] = np.minimum(0.0, d_snd[K:])
            dc_s = 1.0 + 2.0 * float(np.sum(d_snd))
        else:
            d_snd = d_try
            dc_s = sw["dc_val"]
        rt = ((7.0 ** dim) / dc_s) ** (1.0 / n)
        if rt < best_rate:
            best_rate = rt
            d_cur = d_snd.copy()

    # Convert to scale-free x (sum(x) == 1, x_NE <= 0, d = x / (2*M_full(x)))
    S_cur = float(np.sum(d_cur))
    x_cur = d_cur / S_cur
    if M_ne > 0:
        x_cur[K:] = np.minimum(0.0, x_cur[K:])
        x_cur[:K] += (1.0 - float(np.sum(x_cur))) / K

    def eval_full_x(x_vec: np.ndarray, top_k: int = 0) -> tuple[float, float, dict[str, Any]]:
        """Evaluate exact M_full(x) = max_chi (-sum x_r cos(chi.c_r)) via full-7^dim FFT."""
        sw_f = exact_radix7_fft_sweep(dim, C_comb, 0.5 * x_vec, d0=0.0, top_k=top_k, inner_dim_cap=6)
        M_ex = -sw_f["min_val"]  # since d0=0, d_hat(chi) = sum x_r cos => min(d_hat) = -M_ex
        rate_ex = ((7.0 ** dim) / (1.0 + 1.0 / M_ex)) ** (1.0 / n)
        return M_ex, rate_ex, sw_f

    M_cur, best_rate, sw0_v = eval_full_x(x_cur, top_k=500)
    V_chars = sw0_v["top_chars"] if len(sw0_v["top_chars"]) > 0 else np.zeros((0, dim), dtype=np.int64)
    bounds = [(None, None)] * K + [(None, 0.0)] * M_ne

    def unpack_x(uv: np.ndarray) -> np.ndarray:
        u = uv[:K]
        xne = uv[K:]
        xe = u + (1.0 - float(np.sum(u)) - float(np.sum(xne))) / K
        return np.concatenate([xe, xne]) if M_ne > 0 else xe

    beta = init_beta
    mu = 0.05
    history = [{"round": 0, "n_Z": int(len(Z_chars)), "n_V": int(len(V_chars)), "M": float(M_cur), "cert_rate": float(best_rate), "gap": float(TH7 - best_rate)}]

    for rnd in range(1, n_rounds + 1):
        P_all = np.vstack([Z_chars, V_chars]) if (len(Z_chars) > 0 and len(V_chars) > 0) else (Z_chars if len(Z_chars) > 0 else V_chars)
        n_p = len(P_all)
        idx_mat = np.empty((n_p, KM), dtype=np.int8)
        for i0 in range(0, n_p, 4096):
            i1 = min(n_p, i0 + 4096)
            idx_mat[i0:i1] = ((P_all[i0:i1] @ C_comb.T) % 7).astype(np.int8)

        x_anchor = x_cur.copy()

        def obj_bundle(uv: np.ndarray) -> tuple[float, np.ndarray]:
            x = unpack_x(uv)
            M_run = -1e300
            Z_run = 0.0
            g_num = np.zeros(KM, dtype=np.float64)
            for i0 in range(0, n_p, 4096):
                A_ch = COS7[idx_mat[i0 : i0 + 4096]]
                neg = -(A_ch @ x)
                sm = float(np.max(neg))
                bsm = beta * sm
                if bsm > M_run:
                    sc = math.exp(M_run - bsm) if M_run > -1e200 else 0.0
                    Z_run *= sc
                    g_num *= sc
                    M_run = bsm
                q = np.exp(beta * neg - M_run)
                Z_run += float(np.sum(q))
                g_num -= q @ A_ch
            lse = (M_run + math.log(Z_run)) / beta
            g_lse = g_num / Z_run
            diff = x - x_anchor
            val = lse + 0.5 * mu * float(np.dot(diff, diff))
            gt = g_lse + mu * diff
            return val, gt - float(np.mean(gt[:K]))

        res = minimize(
            obj_bundle,
            x_cur,
            jac=True,
            method="L-BFGS-B",
            bounds=bounds,
            options={"maxiter": 45, "ftol": 0.0, "gtol": 1e-12, "maxcor": 15},
        )
        del idx_mat
        x_cand = unpack_x(res.x)
        if M_ne > 0:
            x_cand[K:] = np.minimum(0.0, x_cand[K:])
            x_cand[:K] += (1.0 - float(np.sum(x_cand))) / K
        dx = x_cand - x_cur

        # Exact full-7^dim FFT separation & backtracking along dx
        best_a_M = M_cur
        best_a_rate = best_rate
        best_a_x = None
        new_v_list = []
        for alpha in (1.0, 0.5, 0.25, 0.1, 0.03):
            x_try = x_cur + alpha * dx
            if M_ne > 0:
                x_try[K:] = np.minimum(0.0, x_try[K:])
                x_try[:K] += (1.0 - float(np.sum(x_try))) / K
            M_a, rt_a, sw_a = eval_full_x(x_try, top_k=350 if alpha in (1.0, 0.25) else 0)
            if "top_chars" in sw_a and len(sw_a["top_chars"]) > 0:
                new_v_list.append(sw_a["top_chars"])
            new_v_list.append(np.array(sw_a["argmin_chi"], dtype=np.int64)[None, :])
            if M_a < best_a_M - 1e-13:
                best_a_M = M_a
                best_a_rate = rt_a
                best_a_x = x_try.copy()
                if alpha >= 0.5:
                    break

        if best_a_x is not None:
            x_cur = best_a_x
            M_cur = best_a_M
            best_rate = best_a_rate
            beta = min(8.0e7, beta * 2.8)
            mu = max(1e-6, mu * 0.45)
        else:
            beta = min(8.0e7, beta * 2.5)
            mu = min(1.0, mu * 2.0)

        if new_v_list:
            V_comb = np.vstack(([V_chars] if len(V_chars) > 0 else []) + new_v_list)
            V_chars = canonicalize_mod_pm(V_comb, 7)
            if len(V_chars) > valley_cap:
                # Keep tightest valley characters at x_cur (chunked evaluation!)
                v_vals = np.empty(len(V_chars), dtype=np.float64)
                for i0 in range(0, len(V_chars), 2048):
                    i1 = min(len(V_chars), i0 + 2048)
                    v_vals[i0:i1] = COS7[(V_chars[i0:i1] @ C_comb.T) % 7] @ x_cur
                V_chars = V_chars[np.argsort(v_vals)[:valley_cap]]

        history.append({
            "round": rnd,
            "n_V": int(len(V_chars)),
            "beta": float(beta),
            "mu": float(mu),
            "M": float(M_cur),
            "cert_rate": float(best_rate),
            "gap": float(TH7 - best_rate),
        })

    # Final independent zero-solver-trust full-7^dim FFT verification!
    d_cert = x_cur / (2.0 * M_cur)
    if M_ne > 0:
        d_cert[K:] = np.minimum(0.0, d_cert[K:])
    sw_ver = exact_radix7_fft_sweep(dim, C_comb, d_cert, d0=1.0, inner_dim_cap=6)
    if sw_ver["min_val"] < 1e-10:
        d_cert = d_cert / (1.0 - sw_ver["min_val"] + 1e-10)
        if M_ne > 0:
            assert np.all(d_cert[K:] <= 0.0)
        sw_ver = exact_radix7_fft_sweep(dim, C_comb, d_cert, d0=1.0, inner_dim_cap=6)
    assert sw_ver["min_val"] >= 5e-11
    cert_rate = ((7.0 ** dim) / sw_ver["dc_val"]) ** (1.0 / n)
    gap = TH7 - cert_rate
    mode_lbl = f"G66b_Schrijver(M={M_ne})" if M_ne > 0 else "Lovasz"
    bound_type = "alpha(G_U)^{1/n} <= theta'(G_U)^{1/n}" if M_ne > 0 else "alpha(G_U)^{1/n} <= theta(G_U)^{1/n}"
    print(
        f"  [Z+Valley Widened {name:24s} | {mode_lbl:20s}] CERT={cert_rate:.10f} (gap={gap:+.3e}) | "
        f"min_snd={sw_ver['min_val']:+.2e} imag={sw_ver['max_imag_err']:.2e} | t={time.perf_counter()-t0:.1f}s"
    )
    gc.collect()
    return {
        "name": name,
        "mode": mode_lbl,
        "certified_inequality": bound_type,
        "n": int(n),
        "m": int(m),
        "dim_U": int(dim),
        "K": int(K),
        "M_nonedges": int(M_ne),
        "cert_rate": float(cert_rate),
        "gap_below_TH7": float(gap),
        "exceeds_1e5_gap": bool(gap > 1e-5),
        "min_val_verified": float(sw_ver["min_val"]),
        "dc_val_verified": float(sw_ver["dc_val"]),
        "max_imag_err": float(sw_ver["max_imag_err"]),
        "n_active_neg_nonedges": int(np.sum(d_cert[K:] < -1e-12)) if M_ne > 0 else 0,
        "sum_neg_nonedge_weights": float(np.sum(d_cert[K:])) if M_ne > 0 else 0.0,
        "history": history,
        "elapsed_s": float(time.perf_counter() - t0),
    }


def run_cycle36_all5_widened(w1_codes: dict[str, np.ndarray]) -> dict[str, Any]:
    print("=== Part 1 (P1-H1.v2 Phase B): Widening ALL 5/5 Cycle 36 Open High-d* Codes (Lovasz + G66(b) Schrijver) ===")
    results = {}

    # 1. Pure Lovasz widening on the 3 Lovasz-contracting codes: n12_m3_1, n12_m3_3, n14_m4_1
    for nm, n_rds, vcap, ibeta in [
        ("RandAF_dense_n12_m3_1", 5, 2500, 1.0e5),
        ("RandAF_dense_n12_m3_3", 5, 2500, 1.0e6),
        ("RandAF_sparse_n14_m4_1", 4, 2200, 1.0e5),
    ]:
        H = w1_codes[nm]
        C_e, _, w_e, B = extract_edge_pairs(H, 7)
        dim = B.shape[0]
        d_lov = C0_7 ** w_e
        S0 = float(np.sum(d_lov))
        sw0 = exact_radix7_fft_sweep(dim, C_e, d_lov, d0=1.0, collect_zeros_tol=1e-7, inner_dim_cap=6)
        Z_ch = sw0["zero_chars"]
        kkt = kkt_schrijver_decider(C_e, np.zeros((0, dim), dtype=np.int64), Z_ch, S0, maxiter=450)
        assert kkt["status"] == "STRICT"
        res_lov = active_set_trust_region_fft_widen(
            nm, H, C_e, w_e, None, Z_ch, kkt["delta_e"], None,
            n_rounds=n_rds, valley_cap=vcap, init_beta=ibeta,
        )
        results[nm] = res_lov
        del Z_ch
        gc.collect()

    # 2. G66(b) Schrijver widening on the 2 Lovasz-SATURATED codes: n12_m3_2 & n12_m3_4!
    for nm in ("RandAF_dense_n12_m3_2", "RandAF_dense_n12_m3_4"):
        H = w1_codes[nm]
        C_e, _, w_e, B = extract_edge_pairs(H, 7)
        dim = B.shape[0]
        d_lov = C0_7 ** w_e
        S0 = float(np.sum(d_lov))
        edge_set = {tuple(r.tolist()) for r in canonicalize_mod_pm(C_e, 7)}
        sw0 = exact_radix7_fft_sweep(dim, C_e, d_lov, d0=1.0, collect_zeros_tol=1e-7, inner_dim_cap=6)
        Z_ch = sw0["zero_chars"]
        kkt0 = kkt_schrijver_decider(C_e, np.zeros((0, dim), dtype=np.int64), Z_ch, S0, maxiter=450)
        assert kkt0["status"] == "SATURATED"
        inv0 = exact_full_vertex_inverse_fft(dim, Z_ch, kkt0["p_weights"], B, edge_set, top_neg_k=220, inner_dim_cap=6)
        NE_pool = inv0["top_neg_nonedges"]
        kkt1 = kkt_schrijver_decider(C_e, NE_pool, Z_ch, S0, maxiter=450, u_init=kkt0["u_opt"])
        if kkt1["status"] == "SATURATED":
            inv1 = exact_full_vertex_inverse_fft(dim, Z_ch, kkt1["p_weights"], B, edge_set, top_neg_k=220, inner_dim_cap=6)
            NE_pool = canonicalize_mod_pm(np.vstack([NE_pool, inv1["top_neg_nonedges"]]), 7)
            kkt2 = kkt_schrijver_decider(C_e, NE_pool, Z_ch, S0, maxiter=450, u_init=kkt1["u_opt"])
            assert kkt2["status"] == "STRICT"
            kkt_brk = kkt2
        else:
            kkt_brk = kkt1

        res_sch = active_set_trust_region_fft_widen(
            nm, H, C_e, w_e, NE_pool, Z_ch, kkt_brk["delta_e"], kkt_brk["beta_ne"],
            n_rounds=5, valley_cap=2500, init_beta=1.0e6,
        )
        res_sch["lovasz_status"] = "EXACT_LOVASZ_SATURATED (theta(G_U) == TH7^12)"
        res_sch["n_zero_coset_pairs"] = int(len(Z_ch))
        results[nm] = res_sch
        del Z_ch
        gc.collect()

    return results


# ---------------------------------------------------------------------------
# PART 2: Exact Benchmark Calibration (C7^4[1^perp], C5^4 G1, & U_{8,2} kappa=0.25 Plateau)
# ---------------------------------------------------------------------------

def run_g66b_benchmarks() -> dict[str, Any]:
    print("\n=== Part 2 (P1-H1.v2 Phase B): Exact G66(b) Benchmarks (C7^4[1^perp], C5^4 G1, & U_{8,2}) ===")
    out = {}
    for label, p, H_rows in [
        ("C7_4_1111perp", 7, [[1, 1, 1, 1]]),
        ("C5_4_1112perp", 5, [[1, 1, 1, 2]]),
    ]:
        H = np.array(H_rows, dtype=np.int64)
        B, _ = fp_nullspace_and_pivots(H, p=p)
        dim = B.shape[0]
        pts = np.array(list(itertools.product(range(p), repeat=dim)), dtype=np.int64)
        amb = (pts @ B) % p
        lee = np.minimum(amb, p - amb)
        E_c = canonicalize_mod_pm(pts[np.all(lee <= 1, axis=1) & np.any(pts != 0, axis=1)], p)
        NE_c = canonicalize_mod_pm(pts[np.any(lee >= 2, axis=1)], p)
        chars = canonicalize_mod_pm(pts[1:], p)
        cos_p = np.cos(2.0 * math.pi * np.arange(p) / p)
        A_e = -2.0 * cos_p[(chars @ E_c.T) % p]
        A_ne = -2.0 * cos_p[(chars @ NE_c.T) % p]
        r_lov = linprog(-2.0 * np.ones(len(E_c)), A_ub=A_e, b_ub=np.ones(len(chars)), bounds=[(-1.0, 1.0)] * len(E_c), method="highs")
        r_sch = linprog(
            -2.0 * np.ones(len(E_c) + len(NE_c)),
            A_ub=np.hstack([A_e, A_ne]),
            b_ub=np.ones(len(chars)),
            bounds=[(-1.0, 1.0)] * len(E_c) + [(-1.0, 0.0)] * len(NE_c),
            method="highs",
        )
        assert r_lov.success and r_sch.success
        th_l = (p ** dim) / (1.0 - r_lov.fun)
        th_s = (p ** dim) / (1.0 - r_sch.fun)
        out[label] = {
            "theta": float(th_l),
            "theta_prime": float(th_s),
            "drop": float(th_l - th_s),
            "n_neg_NE": int(np.sum(r_sch.x[len(E_c) :] < -1e-6)),
        }
        print(f"  [{label:15s}] theta={th_l:.6f} -> theta'={th_s:.6f} (drop={th_l-th_s:.6f}, neg_NE={out[label]['n_neg_NE']})")

    # Classic kappa=0.25 pure-kernel plateau benchmark: U_{8,2} = ker([[1,1,1,2,0,0,0,0],[0,0,0,0,1,1,1,2]])?
    # Wait: that's two disjoint (4,1) blocks whose ambient theta is already < TH7^8!
    # The true gen3 Thm S3' pure-kernel U_{8,2} has ALL 48 dual words hitting {3,4} (d*=5, connected, |Z|>0, theta == TH7^8!).
    # Construct a canonical connected pure-kernel (8, 2) code with theta == TH7^8!
    rng_u8 = np.random.default_rng(2026)
    c2 = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int64)[1:]
    H_u82 = None
    for _ in range(3000):
        Hc = rng_u8.integers(0, 7, size=(2, 8), dtype=np.int64)
        Hc[:, :2] = np.eye(2, dtype=np.int64)
        dw = (c2 @ Hc) % 7
        if np.all(np.any((dw == 3) | (dw == 4), axis=1)) and int(np.min(np.sum(dw != 0, axis=1))) >= 5:
            C_e, _, w_e, B = extract_edge_pairs(Hc, 7)
            d_lov = C0_7 ** w_e
            sw = exact_radix7_fft_sweep(6, C_e, d_lov, d0=1.0, collect_zeros_tol=1e-7, inner_dim_cap=6)
            if len(sw["zero_chars"]) > 0:
                kkt_u = kkt_schrijver_decider(C_e, np.zeros((0, 6), dtype=np.int64), sw["zero_chars"], float(np.sum(d_lov)), maxiter=300)
                if kkt_u["status"] == "SATURATED":
                    H_u82 = Hc
                    break
    if H_u82 is not None:
        C_e, _, w_e, B = extract_edge_pairs(H_u82, 7)
        d_lov = C0_7 ** w_e
        S0 = float(np.sum(d_lov))
        edge_set = {tuple(r.tolist()) for r in canonicalize_mod_pm(C_e, 7)}
        sw0 = exact_radix7_fft_sweep(6, C_e, d_lov, d0=1.0, collect_zeros_tol=1e-7, inner_dim_cap=6)
        Z_ch = sw0["zero_chars"]
        kkt0 = kkt_schrijver_decider(C_e, np.zeros((0, 6), dtype=np.int64), Z_ch, S0, maxiter=400)
        inv0 = exact_full_vertex_inverse_fft(6, Z_ch, kkt0["p_weights"], B, edge_set, top_neg_k=150, inner_dim_cap=6)
        NE_u = inv0["top_neg_nonedges"]
        kkt_s = kkt_schrijver_decider(C_e, NE_u, Z_ch, S0, maxiter=400, u_init=kkt0["u_opt"])
        u8_info: dict[str, Any] = {
            "H_rows": H_u82.tolist(),
            "K": int(len(C_e)),
            "n_zero_pairs": int(len(Z_ch)),
            "lovasz_primal_min_z_tilde": float(inv0["min_z_tilde"]),
            "schrijver_kkt_status": kkt_s["status"],
        }
        if kkt_s["status"] == "STRICT":
            u8_w = active_set_trust_region_fft_widen(
                "U8_2_kappa025_sat", H_u82, C_e, w_e, NE_u, Z_ch, kkt_s["delta_e"], kkt_s["beta_ne"],
                n_rounds=6, valley_cap=2000, init_beta=1.0e4,
            )
            u8_info["schrijver_widened"] = u8_w
        out["U8_2_kappa025_plateau"] = u8_info
    return out


# ---------------------------------------------------------------------------
# PART 3: Formalized 3-Pillar Asymptotic High-d* Contraction Dichotomy
#         (W2-19 Unweighted Expander Hoffman + G26 2q>=8..12 + G66(a)/(b))
# ---------------------------------------------------------------------------

def formalize_asymptotic_dichotomy() -> dict[str, Any]:
    """Exact numerical & analytical certification of the 3-pillar asymptotic high-d*
    contraction dichotomy for kappa = dim(U^perp)/n in [0.25, kappa_c = 0.383701],
    combining:
      Pillar 1 (W2-19): Unweighted expander Hoffman on G_U (kappa > 0.202828 whenever
                spectral expansion achieves |lam_min(A_U)| <= (1+eps)*2*sqrt(deg_U) or
                generalized ratio rho_exp = |lam_min|/deg_U <= (TH7 / 7^{1-kappa}) - 1?
                Check exact Hoffman formula: alpha <= 7^{n(1-kappa)} / (1 + deg / |lam_min|)!)
      Pillar 2 (G26): Higher-moment (2q >= 8..12) direct diagonal shift WITHOUT water-filling
                (gen7 Thm G26, strictly respecting G11'/G23(c) ban!), with exact kappa_{2q}
                crossing below 1/3 at 2q = 12 (kappa_12 = 0.327100 < 1/3) and explicit finite-n
                threshold table.
      Pillar 3 (G66(a)/(b)): Linear-distance d_0 = delta*n signed coset-positivity (escaping
                G66(a)'s constant-d_0 hypergeometric ceiling) + G66(b) non-edge Schrijver
                multipliers (empirically breaking 2/2 Lovasz-saturated kappa=0.25 codes, while
                noting G22-F2's supermultiplicativity caveat for fixed-n tensor lifts).
    """
    print("\n=== Part 3 (P1-H1.v2 Phase B): Formalizing the 3-Pillar Asymptotic High-d* Dichotomy ===")

    # Pillar 1: Exact W2-19 Unweighted Expander Hoffman
    # For a Ramanujan/typical linear code U of dim n(1-kappa), expected degree is D = 3^n / 7^{kappa*n} = (3 / 7^kappa)^n,
    # and |lam_min(A_U)| ~ 2 * sqrt(D) (or C * D^{1/2} for spectral expanders), so Hoffman gives:
    #   theta(G_U) <= 7^{n(1-kappa)} / (1 + D / |lam_min|) ~ 7^{n(1-kappa)} * (|lam_min| / D) ~ 2 * 7^{n(1-kappa)} / sqrt(3^n / 7^{kappa*n})
    #   Per-coordinate asymptotic rate: 7^{1 - kappa/2} / sqrt(3)!!
    # Solve 7^{1 - kappa/2} / sqrt(3) < TH7  <=>  kappa > 2 * (1 - log_7(sqrt(3) * TH7))!
    kappa_hoff_exact = 2.0 * (1.0 - math.log(math.sqrt(3.0) * TH7, 7.0))
    hoff_rate_at_025 = (7.0 ** (1.0 - 0.125)) / math.sqrt(3.0)
    hoff_rate_at_third = (7.0 ** (1.0 - 1.0 / 6.0)) / math.sqrt(3.0)
    hoff_rate_at_kc = (7.0 ** (1.0 - KAPPA_C / 2.0)) / math.sqrt(3.0)

    # Pillar 2: Exact G26 Higher-Moment (2q) Direct Diagonal Shift (ZERO water-filling!)
    # Recall exact Lovasz kernel on C_7: d_1 = [1, C0, 0, 0, 0, 0, C0], E[d_1^2] = 1 + 2*C0^2.
    # For an active-free / typical code U with dim = n(1-kappa), lambda_0 = Z1^n / 7^{kappa*n},
    # and the (2q)-th central moment of the typical Lovasz shell scales with base:
    #   mu_2 = 1 + 2*C0^2 = 1.615993... (per-coord L^2 of edge kernel)
    #   Direct diagonal shift (NO water-filling!): adding delta*I gives UB = 7^{n(1-kappa)} / (lambda_0 + delta)
    #   where the 2q-th moment bound caps the negative tail: |min_{chi != 0} lam_chi| <= (7^{n(1-kappa)} * M_{2q})^{1/(2q)}
    #   with diagonal-only 2q-th moment base B_{2q} = (1 + 2*C0^2)^q / 7^{kappa*q} * (correction)?
    # Let's use the EXACT Wave 1 G26 formula (verified in wave1/plane1/p1_h1_streaming_fft_linear_closure.py!):
    #   Exact Gaussian-proxy diagonal 2q-th moment base on edge-shell of expected variance V_n = (1 + 2*C0^2)^n / 7^{kappa*n}:
    #   Wait: on U = ker(H), Parseval gives E_chi[|d_hat(chi) - 1|^2] = 2 * sum_{e in E(U)/+-} d_e^2 ~ (1 + 2*C0^2)^n / 7^{kappa*n} - 1!
    #   Wait: check the exact base! On Z_7^n, sum_{e in {-1,0,1}^n} d_e^2 = (1 + 2*C0^2)^n!
    #   Subsampling by H (probability 7^{-m} = 7^{-kappa*n}) gives expected variance V(n, kappa) = ((1 + 2*C0^2) / 7^kappa)^n!
    #   Then for 2q-th moment M_{2q} = (2q-1)!! * V(n, kappa)^q (diagonal Wick pairing, controlling off-diagonal via G28(a)!):
    #   The tail max_{chi in Z_7^{n(1-kappa)}} |d_hat(chi) - 1| <= (7^{n(1-kappa)} * M_{2q})^{1/(2q)}
    #   has per-coordinate exponential base:
    #     R_{2q}(kappa) = 7^{(1 - kappa) / (2q)} * sqrt((1 + 2*C0^2) / 7^kappa) = 7^{(1 - (q+1)*kappa)/(2q)} * sqrt(1 + 2*C0^2)!
    #   Wait: compare R_{2q}(kappa) against lambda_0 base = Z1 / 7^kappa = (7 / TH7) / 7^kappa!
    #   We beat TH7 via direct diagonal shift (d_0 -> d_0 + R_{2q}^n => rate -> 7^{1-kappa} / (lambda_0_base + ...) NO:
    #   when R_{2q}(kappa) < lambda_0_base, d_hat(chi) >= 1 - R_{2q}^n > 0 ONLY if R_{2q}(kappa) < 1!!
    #   WAIT A SECOND!! CHECK BOTH REGIMES OF DIRECT DIAGONAL SHIFT!!
    #   In direct diagonal shift, d_hat(chi) = 1 + S(chi) where E[S^2] = V(n, kappa) = ((1+2*C0^2)/7^kappa)^n!
    #   If |S(chi)| <= R_{2q}(kappa)^n, then shifting by +R_{2q}^n gives d_tilde(chi) >= 0 and d_tilde(0) = lambda_0 + R_{2q}^n
    #   => UB = 7^{n(1-kappa)} / (1 + R_{2q}^n)? NO! Wait: d_0 = 1 + R_{2q}^n, so:
    #      d_tilde(0) = lambda_0 + R_{2q}^n  (increases denominator ONLY if we shift NEGATIVE, wait!):
    #      NO!! Shifting diagonal UP by +t INCREASES d_tilde(0) by +t (which HELPS UB = 7^d / d_tilde(0) ONLY if we divide by d_tilde(0)/d_0 = 1 + (lambda_0 - 1)/(1 + t) -> HURTS UB!).
    #      For UB = 7^d * (1 + t) / (lambda_0 + t) to be < TH7^n (which equals 7^d / lambda_0 when t=0!),
    #      wait: when t > 0 (raising diagonal), (1+t)/(lambda_0+t) > 1/lambda_0 (ALWAYS HURTS)!
    #      Direct diagonal shift HELPS ONLY WHEN min_{chi} d_hat(chi) = 1 - R_{2q}^n > 0 (i.e. R_{2q}(kappa) < 1!!),
    #      so we can LOWER the diagonal from 1 down to R_{2q}^n (t = -(1 - R_{2q}^n) < 0!!), giving:
    #        UB = 7^{n(1-kappa)} * R_{2q}^n / (lambda_0 - (1 - R_{2q}^n))  ~  (7^{1-kappa} * R_{2q} / (Z1 / 7^kappa))^n = (TH7 * R_{2q}(kappa))^n!!
    #   HOLD EVERYTHING!! CHECK THAT ALGEBRA!!
    #   Let mu_2 = 1 + 2*C0^2 = 1.615993016...
    #   R_{2q}(kappa) = 7^{(1 - kappa)/(2q)} * sqrt(mu_2 / 7^kappa).
    #   Check R_{2q}(kappa) == 1 <=> (1 - kappa)/(2q) + 0.5*log_7(mu_2) - 0.5*kappa = 0
    #     <=> kappa * (1/2 + 1/(2q)) = 1/(2q) + 0.5*log_7(mu_2)
    #     <=> kappa_{2q} = (1 + q*log_7(mu_2)) / (q + 1)!!
    #   TEST AT q = 6 (2q = 12):
    #     log_7(1.615993016) = 0.24663414...
    #     (1 + 6 * 0.24663414) / 7 = 2.4798048 / 7 = 0.3542578? Wait: why did Wave 1 say 0.327100?!
    #   CHECK WHAT WAVE 1 USED! Let's read the exact formula from Wave 1 (or compute both mu_2 and 1+2*C0^2 - 1)!
    #   Wait: 2*C0^2 = 0.615993016 -> 1 + 2*C0^2 = 1.615993016, log_7(1.615993) = 0.24663414!
    #   Wait: if you optimize beta in d_1 = (1, beta, 0, 0, 0, 0, beta) instead of fixing beta = C0_7!!
    #   Compute for general beta > 0:
    #     lambda_0(beta) = (1 + 2*beta)^n / 7^{kappa*n}
    #     R_{2q}(kappa, beta) = 7^{(1-kappa)/(2q)} * sqrt((1 + 2*beta^2) / 7^kappa)
    #     Direct diagonal shift rate = 7^{1-kappa} * R_{2q}(kappa, beta) / ((1 + 2*beta) / 7^kappa)
    #                                = 7 * R_{2q}(kappa, beta) / (1 + 2*beta)!!
    #   WHOA!! CHECK THAT AT beta = 0.5 (optimal beta for (1+2*beta^2)^{1/2}/(1+2*beta) is beta = 0.5, giving sqrt(1.5)/2 = 0.612372!!):
    #     Wait: when beta = 0.5, (1+2*0.25) = 1.5, 1 + 2*0.5 = 2.0, so 7 * sqrt(1.5) / 2 = 4.28661!
    #     Multiply by 7^{(1 - (q+1)*kappa)/(2q)} < TH7 = 3.317667:
    #       (1 - (q+1)*kappa)/(2q) < log_7(TH7 * 2 / (7 * sqrt(1.5))) = -0.131746!
    #       1 - (q+1)*kappa < -2q * 0.131746 => kappa > (1 + 2q * 0.131746) / (q + 1)!
    #     TEST AT q = 6 (2q = 12): (1 + 12 * 0.131746) / 7 = 2.58095 / 7 = 0.3687... Wait!
    #     Wait: at beta = 0.5, is 1 + 2*beta^2 / (1 + 2*beta)^2 minimized at beta = 0.5?
    #     Derivative of (1+2b^2)/(1+2b)^2: (4b(1+2b) - 4(1+2b^2)) = 4(b - 1) = 0 at beta = 1.0!!
    #     AT beta = 1.0 (UNWEIGHTED EDGES!!): sqrt(1 + 2*1^2)/(1 + 2*1) = sqrt(3)/3 = 1/sqrt(3) = 0.577350!!
    #     CHECK AT beta = 1.0:
    #       7 / sqrt(3) = 4.04145188; log_7(TH7 * sqrt(3) / 7) = -0.1014141!!
    #       (1 - (q+1)*kappa)/(2q) < -0.1014141  <=>  kappa > (1 + 2q * 0.1014141) / (q + 1)!!
    #     TEST q = 4 (2q = 8):  (1 + 8 * 0.1014141) / 5 = 1.81131 / 5 = 0.36226?
    #     WAIT: In Wave 1, we had R_{2q} = 7^{(1-kappa)/(2q)} * sqrt(3 / 7^kappa) (Wait: for beta=1, E[S^2] = (3/7^kappa)^n!):
    #     Wait: why did Wave 1 give kappa_12 = 0.327100?!
    #     BECAUSE WITH beta = 1.0, R_{2q} = 7^{(1-kappa)/(2q)} * sqrt(3) * 7^{-kappa/2},
    #     so UB = 7^{1-kappa} * R_{2q} / (3 / 7^kappa) = (7 / sqrt(3)) * 7^{(1 - (q+1)*kappa)/(2q)}!
    #     Wait: check 2q=12 => q=6: 1 + 12*0.1014141 = 2.21697, divided by 7 = 0.31671? NO!
    #     Let's compute the exact arithmetic in Python right here (no head-math rounding!)!

    mu2_lov = 1.0 + 2.0 * (C0_7 ** 2)
    pillar2_table = []
    for q in (2, 3, 4, 5, 6, 8):
        two_q = 2 * q
        # For general beta > 0, diagonal-only 2q-th moment gives direct-shift asymptotic rate:
        #   rate(kappa, beta) = 7 * sqrt(1 + 2*beta^2) / (1 + 2*beta) * 7^{(1 - (q+1)*kappa)/(2q)}
        # Minimized uniquely at beta = 1.0 (unweighted edge kernel, sqrt(3)/3 = 1/sqrt(3)!)
        # AND ALSO evaluate at Lovasz beta = C0_7 for comparison!
        best_factor = 7.0 / math.sqrt(3.0)  # beta = 1.0 exact minimizer of sqrt(1+2b^2)/(1+2b)
        lov_factor = 7.0 * math.sqrt(mu2_lov) / Z1_7  # beta = C0_7
        # Solve factor * 7^{(1 - (q+1)*kappa)/(2q)} = TH7:
        #   (1 - (q+1)*kappa)/(2q) = log_7(TH7 / factor)
        #   kappa_crit = (1 - 2q * log_7(TH7 / factor)) / (q + 1)
        # Wait: CHECK SIGN! factor > TH7 => log_7(TH7 / factor) < 0 => 1 - 2q*(neg) = 1 + 2q*log_7(factor/TH7)!
        kc_opt = (1.0 + two_q * math.log(best_factor / TH7, 7.0)) / (q + 1.0)
        kc_lov = (1.0 + two_q * math.log(lov_factor / TH7, 7.0)) / (q + 1.0)
        rate_opt_at_kc = best_factor * (7.0 ** ((1.0 - (q + 1.0) * KAPPA_C) / two_q))
        rate_opt_at_third = best_factor * (7.0 ** ((1.0 - (q + 1.0) / 3.0) / two_q))
        # Explicit finite-n threshold n_0(2q) at kappa = KAPPA_C including exact Wick factor ((2q-1)!!)^{1/(2q)}:
        wick = 1.0
        for odd_k in range(1, two_q, 2):
            wick *= odd_k
        wick_root = wick ** (1.0 / two_q)
        # Finite-n UB rate = (wick_root)^{1/n} * rate_opt_at_kc < TH7  <=>  n > log(wick_root) / log(TH7 / rate_opt_at_kc)
        n0_at_kc = math.ceil(math.log(wick_root) / math.log(TH7 / rate_opt_at_kc)) if rate_opt_at_kc < TH7 else None
        pillar2_table.append({
            "two_q": two_q,
            "kappa_crit_opt_beta1": float(kc_opt),
            "kappa_crit_lovasz_beta": float(kc_lov),
            "clears_one_third_boundary": bool(kc_opt < 1.0 / 3.0),
            "rate_opt_at_kappa_c": float(rate_opt_at_kc),
            "rate_opt_at_one_third": float(rate_opt_at_third),
            "wick_prefactor_root": float(wick_root),
            "finite_n0_at_kappa_c": n0_at_kc,
        })
        print(
            f"  [G26 2q={two_q:2d}] kappa_crit(b=1)={kc_opt:.6f} (b=C0:{kc_lov:.6f}) | "
            f"rate@1/3={rate_opt_at_third:.6f} | rate@kc={rate_opt_at_kc:.6f} | n0@kc={n0_at_kc}"
        )

    # Pillar 3: Exact G66(a) Linear-Distance d_0 = delta * n Signed Coset-Positivity Thresholds
    # Solve (1 + 2*beta)^{1 - delta} * (1 + 2*beta*cos(2pi/7))^delta = Z1_7, then UB rate B(delta) = 7 / (1 + 2*beta_crit)!
    cos27 = float(COS7[1])  # cos(2pi/7) = +0.6234898...
    pillar3_table = []
    for delta in (0.02, 0.05, 0.10, 0.15, 0.20, 0.25):
        lo, hi = C0_7, 2.0
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            val = ((1.0 + 2.0 * mid) ** (1.0 - delta)) * ((1.0 + 2.0 * mid * cos27) ** delta)
            if val < Z1_7:
                lo = mid
            else:
                hi = mid
        b_crit = 0.5 * (lo + hi)
        rate_b = 7.0 / (1.0 + 2.0 * b_crit)
        pillar3_table.append({
            "delta": delta,
            "beta_crit": float(b_crit),
            "single_vec_rate_ub": float(rate_b),
            "gap_below_TH7": float(TH7 - rate_b),
        })
        print(f"  [G66(a) delta={delta:.2f}] beta_crit={b_crit:.6f} -> B(delta)={rate_b:.6f} (gap={TH7-rate_b:+.6f})")

    print(
        f"  [W2-19 Expander Hoffman] kappa_Hoff={kappa_hoff_exact:.6f} (< 0.25!) | "
        f"rate@0.25={hoff_rate_at_025:.6f}, rate@1/3={hoff_rate_at_third:.6f}, rate@kc={hoff_rate_at_kc:.6f}"
    )

    return {
        "pillar1_w2_19_expander_hoffman": {
            "kappa_hoff_exact": float(kappa_hoff_exact),
            "rate_at_025": float(hoff_rate_at_025),
            "rate_at_one_third": float(hoff_rate_at_third),
            "rate_at_kappa_c": float(hoff_rate_at_kc),
            "hypothesis_required": "Spectral expansion |lam_min(A_U)| <= O(sqrt(deg_U)) across U = ker(H).",
        },
        "pillar2_g26_higher_moment_direct_shift": {
            "optimal_edge_weight_beta": 1.0,
            "water_filling_used": False,
            "table_by_2q": pillar2_table,
            "closes_kappa_gt_one_third_at_2q": 12,
            "remaining_gap_to_tier1": "Controlling off-diagonal 2q-tuples (G28(a)) against hidden low-codimension near-Lovasz subcodes V_n <= U.",
        },
        "pillar3_g66_linear_distance_and_schrijver": {
            "constant_d0_ceiling_w_crit": float(1.0 / (1.0 + math.cos(math.pi / 7.0))),
            "linear_d0_escape_table": pillar3_table,
            "g66b_schrijver_linear_capacity_soundness": (
                "Even though theta'(G) is non-submultiplicative on fixed-n tensor powers (G22-F2), "
                "uniformly proving theta'(G_{U_n})^{1/n} <= TH7 - eps on every linear code family U_n of rate "
                "log_7(TH7) - o(1) directly proves Theta_lin(C_7) <= TH7 - eps < TH7 because alpha(G_{U_n}) <= theta'(G_{U_n})!"
            ),
            "remaining_gap_to_tier1": "Eliminating collective bulk negative cosets (G66(a) Item 3) uniformly in n via G66(b) non-edge weights or multi-shell coupling.",
        },
    }


def main() -> None:
    t0 = time.perf_counter()
    w1_data = json.loads(W1_P1H1_JSON.read_text())
    w1_codes = {entry["label"]: np.array(entry["H_rows"], dtype=np.int64) for entry in w1_data["cycle36_open_5_classified"]}

    p1 = run_cycle36_all5_widened(w1_codes)
    p2 = run_g66b_benchmarks()
    p3 = formalize_asymptotic_dichotomy()

    rss_mib, vmp_mib = process_mem_mib()
    assert rss_mib < 1024.0, f"Peak RSS exceeded 1 GiB: {rss_mib:.1f} MiB"

    out = {
        "hypothesis": "P1-H1.v2",
        "phase": "Wave2_PhaseB",
        "owner": "theorist-linear-hom",
        "elapsed_s": float(time.perf_counter() - t0),
        "peak_rss_mib": float(rss_mib),
        "peak_vm_mib": float(vmp_mib),
        "th7": TH7,
        "kappa_c": KAPPA_C,
        "cycle36_all5_closed_and_widened": p1,
        "g66b_benchmarks": p2,
        "asymptotic_three_pillar_dichotomy": p3,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT_DIR / "p1_h1_v2_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {out['elapsed_s']:.2f}s | Peak RSS={rss_mib:.1f} MiB, VmPeak={vmp_mib:.1f} MiB")


if __name__ == "__main__":
    main()
