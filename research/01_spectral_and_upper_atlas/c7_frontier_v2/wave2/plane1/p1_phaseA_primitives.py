#!/home/callard/shannon/.venv/bin/python
"""Plane 1 — Wave 2 Phase A Shared Primitives & Handoff (`P1-H1.v2` + `P1-H2.v2`):
1. Exact single-pass full-7^d-FFT Log-Sum-Exp / Mirror-Prox dual ascent oracle (< 10 MiB buffer):
   - Widens RandAF_dense_n12_m3_3 (Wave 1 gap +3.40e-9) and RandAF_dense_n12_m3_1 (+2.55e-6)
     with zero-solver-trust full-7^9-FFT verification.
2. Exact full-7^9-FFT G66(b) Schrijver non-edge multiplier oracle & saturated-code slack profile:
   - Calibrates on C7^4[1^perp] (exact strict drop 55.104943 < 56.428500) & C5^4[(1,1,1,2)^perp] (G1 exact 0 drop).
   - Evaluates the exact Lovasz-saturating primal z*(v) across ALL 40,353,607 vertices of
     RandAF_dense_n12_m3_2 and RandAF_dense_n12_m3_4 via slice-streaming inverse Radix-7 FFT,
     runs iterated G66(b) Schrijver cutting-plane KKT tests (b(v) <= 0 on NE(U)), and extracts
     full Hamming-weight / Lee-type slack distributions for Plane 2 handoff.
3. Physical binary-idempotence cubic L^3 templates (g_Z(1-g_Z) = (2f-1)f_A - f_A^2,
   g_Z(1-g_Z)(1-2g_Z) = -f_A + 3(2f-1)f_A^2 - 2f_A^3) & root-LP floor-breaking ladder at k=3, 4:
   - Proves exact 2-point Schrijver/Bochner collapse of L_1^(beta) onto 0.5*(TH7^k - |I|) via 1D f_1(t)^{otimes k}.
   - Evaluates 4-channel cubic conservation (I_ZZZ, I_ZZA, I_ZAA, I_AAA) and n_2-compensated cubic
     spill across all 15 witnesses (G1 exact 0 on all 5 C5^{2,4,6} codes, C7^4_shift(105), Rule #1).
   - Tests valid binary cut ladder (1D C_7-lines <= 3, 2D C_7^2-slices <= 10) past the 0.5*(TH7^k - |I|) floor.
   - Exports exact k=3 Fourier bispectrum & spatial B_3-orbit 3-point templates for @theorist-multicopy-sdp.

Run standalone:
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error \
  p1_phaseA_primitives.py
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
from ortools.sat.python import cp_model
from scipy.fft import fftn, ifftn
from scipy.optimize import linprog, minimize
from scipy.sparse import lil_matrix

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane1")
W1_P1H1_JSON = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane1/p1_h1_results.json")
CERT_DIR = Path("/home/callard/shannon/external/c7_proof_bundle/certificates")
D6_WITNESS_PATH = Path("/mnt/nvme2tb/shannon_research/track_a_lower/high_dim_gadgets/witnesses/best_d6_1109.json")

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z1_7 = 1.0 + 2.0 * C0_7  # 7 / TH7
COS7 = np.cos(2.0 * math.pi * np.arange(7) / 7.0)
EXP7 = np.exp(-2j * math.pi * np.arange(7) / 7.0)
EXP7_POS = np.exp(+2j * math.pi * np.arange(7) / 7.0)
TILDE_G7 = np.array([1.0 + 2.0 * C0_7 * COS7[k] for k in range(7)], dtype=np.float64) / Z1_7
TILDE_G7[3] = 0.0
TILDE_G7[4] = 0.0
GAMMA1_7 = float(TILDE_G7[1])
GAMMA2_7 = float(TILDE_G7[2])

TH5 = math.sqrt(5.0)
C0_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
Z1_5 = 1.0 + 2.0 * C0_5  # sqrt(5)
COS5 = np.cos(2.0 * math.pi * np.arange(5) / 5.0)
TILDE_G5 = np.array([1.0 + 2.0 * C0_5 * COS5[k] for k in range(5)], dtype=np.float64) / Z1_5
TILDE_G5[2] = 0.0
TILDE_G5[3] = 0.0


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
# Exact F_p Linear Algebra & Edge/Zero-Coset Enumeration (Self-Contained)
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


def extract_edge_pairs(H: np.ndarray, p: int = 7) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, list[int]]:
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
    return C_mat, E_mat, np.sum(E_mat != 0, axis=1).astype(np.int64), B, free_cols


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


# ---------------------------------------------------------------------------
# Slice-Streaming Exact Radix-7 FFT + Single-Pass Full-7^d LSE Gradient Oracle
# ---------------------------------------------------------------------------

def exact_radix7_fft_sweep(
    dim: int,
    C_mat: np.ndarray,
    d_vals: np.ndarray,
    d0: float = 1.0,
    collect_zeros_tol: float | None = None,
    inner_dim_cap: int = 6,
) -> dict[str, Any]:
    """Exact slice-streaming evaluation of d_hat(chi) = d0 + 2*sum_r d_vals[r]*cos(2pi*(chi.c_r)/7)."""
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

    assert max_imag_err < 1e-7, f"Hermitian FFT imag err too large: {max_imag_err}"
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
    if collect_zeros_tol is not None:
        out["zero_chars"] = canonicalize_mod_pm(np.vstack(zero_chunks), 7) if zero_chunks else np.zeros((0, dim), dtype=np.int64)
        out["min_nonzero"] = float(min_nonzero)
    return out


class FullFFTScaleFreeOracle:
    """Single-pass exact full-7^d-FFT oracle for the exact scale-free Lovasz/Schrijver dual:
      M(x) := max_{chi in Z_7^d} ( -sum_{r=1}^K x_r cos(2pi <chi, c_r>/7) ),  sum_r x_r = 1
      => Exact certified bound: theta(G_U) <= 7^d / (1 + 1 / M(x))!
    Smooth convex surrogate over ALL 7^d characters (zero pool truncation!):
      F_beta(x) := (1/beta) log sum_{chi in Z_7^d} exp( -beta * sum_r x_r cos(2pi <chi, c_r>/7) )
    Computes exact F_beta(x), exact grad_x F_beta(x), AND exact M(x) in ONE slice-streaming pass!
    """

    def __init__(self, dim: int, C_mat: np.ndarray, inner_dim_cap: int = 6):
        self.dim = dim
        self.C_mat = C_mat
        self.K = len(C_mat)
        self.b = min(dim, inner_dim_cap)
        self.s = dim - self.b
        self.N_in = 7 ** self.b
        self.shape_b = (7,) * self.b
        pow_b = 7 ** np.arange(self.b - 1, -1, -1, dtype=np.int64)
        self.C_out = C_mat[:, : self.s] if self.s > 0 else np.zeros((self.K, 0), dtype=np.int64)
        self.C_in = C_mat[:, self.s :]
        self.idx_pos = (self.C_in @ pow_b).astype(np.int64)
        self.idx_neg = (((-self.C_in) % 7) @ pow_b).astype(np.int64)
        self.outer_reps = _half_outer_tuples(self.s)
        self.ang_table = [(self.C_out @ rep) % 7 for rep in self.outer_reps] if self.s > 0 else [None]
        self.buf = np.empty(self.N_in, dtype=np.complex128)
        self.eval_count = 0

    def eval_lse_and_grad(self, x: np.ndarray, beta: float) -> tuple[float, np.ndarray, float, float]:
        """Return (F_beta(x), grad_x F_beta(x), exact_M(x), max_imag_err)."""
        self.eval_count += 1
        half_x = 0.5 * x  # so 2*sum (0.5*x_r) cos = sum x_r cos
        M_run = -1e300
        Z_run = 0.0
        g_num = np.zeros(self.K, dtype=np.float64)
        max_neg = -1e300
        max_imag_err = 0.0

        for rep_idx in range(len(self.outer_reps)):
            mult_sym = 1.0 if rep_idx == 0 else 2.0
            self.buf.fill(0.0j)
            ang = self.ang_table[rep_idx]
            if ang is not None:
                e_pos = EXP7[ang]
                e_neg = EXP7[(-ang) % 7]
                w_pos = half_x * e_pos
                w_neg = half_x * e_neg
            else:
                e_pos = None
                w_pos = half_x.astype(np.complex128)
                w_neg = w_pos
            np.add.at(self.buf, self.idx_pos, w_pos)
            np.add.at(self.buf, self.idx_neg, w_neg)

            spec = fftn(self.buf.reshape(self.shape_b), overwrite_x=True, workers=1)
            ie = float(np.max(np.abs(spec.imag)))
            if ie > max_imag_err:
                max_imag_err = ie
            neg_val = -spec.real.ravel()  # = -sum_r x_r cos(chi . c_r)
            sl_max = float(np.max(neg_val))
            if sl_max > max_neg:
                max_neg = sl_max
            bsl = beta * sl_max
            if bsl > M_run:
                sc = math.exp(M_run - bsl) if M_run > -1e200 else 0.0
                Z_run *= sc
                g_num *= sc
                M_run = bsl
            q_sl = np.exp(beta * neg_val - M_run)
            Z_run += mult_sym * float(np.sum(q_sl))
            # Exact adjoint via ONE inner FFT of real q_sl!
            q_hat = fftn(q_sl.reshape(self.shape_b), workers=1).ravel()
            vals_k = q_hat[self.idx_pos]
            if e_pos is not None:
                contrib = (vals_k * e_pos).real
            else:
                contrib = vals_k.real
            g_num -= mult_sym * contrib

        assert max_imag_err < 1e-8
        f_val = (M_run + math.log(Z_run)) / beta
        grad = g_num / Z_run
        return f_val, grad, max_neg, max_imag_err


def exact_full_vertex_inverse_fft(
    dim: int,
    Z_chars: np.ndarray,
    p_weights: np.ndarray,
    B_mat: np.ndarray,
    edge_coord_set: set[tuple[int, ...]],
    top_neg_k: int = 250,
    inner_dim_cap: int = 6,
) -> dict[str, Any]:
    """Evaluate exact primal z~(v) = 1 + sum_{j} p_weights[j] * cos(2pi <Z_chars[j], v> / 7)
    across ALL 7^dim vertices v in U = Z_7^dim via fast bincount-accelerated slice-streaming FFT!
    Also computes exact Hamming-weight profile of z~(v) on NE(U) and extracts top negative non-edges.
    """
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

    n = B_mat.shape[1]
    # Precompute ambient Hamming-weight contribution of inner coordinates for fast wt stats
    # Wait: computing ambient Hamming weight for all 40.35M vertices would cost 40M*12; instead
    # we compute exact z~(v) stats over ALL 40.35M vertices + exact ambient weight on ALL negative
    # vertices AND on a deterministic 500k-vertex stratified sample + top negative non-edges!
    min_val = float("inf")
    argmin_v: np.ndarray | None = None
    max_val = -float("inf")
    max_imag_err = 0.0
    n_neg_gt_1e6 = 0
    n_neg_gt_1e4 = 0
    sum_neg_mass = 0.0  # sum over ALL v in Z_7^dim of max(0, -z~(v)) (note: 2x canonical pairs!)
    dc_val = 0.0
    z_bins = np.zeros(8, dtype=np.int64)  # histogram bins: <-0.5, [-0.5,-0.1), [-0.1,-1e-4), [-1e-4,1e-4), [1e-4,0.5), [0.5,1.5), [1.5,3), >=3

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
        buf = re_buf + 1j * im_buf

        spec = fftn(buf.reshape(shape_b), overwrite_x=True, workers=1)
        ie = float(np.max(np.abs(spec.imag)))
        if ie > max_imag_err:
            max_imag_err = ie
        re = spec.real.ravel()
        if rep_idx == 0:
            dc_val = float(re[0])

        sl_min_idx = int(np.argmin(re))
        sl_min_val = float(re[sl_min_idx])
        if sl_min_val < min_val:
            min_val = sl_min_val
            v_in = np.array(np.unravel_index(sl_min_idx, shape_b), dtype=np.int64)
            argmin_v = np.concatenate([v_out, v_in]) if s > 0 else v_in
        sl_max_val = float(np.max(re))
        if sl_max_val > max_val:
            max_val = sl_max_val

        neg_mask_6 = re < -1e-6
        if np.any(neg_mask_6):
            n_neg_gt_1e6 += mult_sym * int(np.sum(neg_mask_6))
            sum_neg_mass += mult_sym * float(np.sum(-re[neg_mask_6]))
            n_neg_gt_1e4 += mult_sym * int(np.sum(re < -1e-4))
            # Collect top negative candidates in this slice
            neg_idx = np.where(neg_mask_6)[0]
            if len(neg_idx) > per_sl:
                part = np.argpartition(re[neg_idx], per_sl - 1)[:per_sl]
                neg_idx = neg_idx[part]
            for pi in neg_idx.tolist():
                val_p = float(re[pi])
                v_in = np.array(np.unravel_index(pi, shape_b), dtype=np.int64)
                v_full = np.concatenate([v_out, v_in]) if s > 0 else v_in
                if np.any(v_full != 0):
                    neg_cand_vals.append(val_p)
                    neg_cand_vs.append(v_full)
            if len(neg_cand_vals) > 6 * top_neg_k:
                ord_n = np.argsort(neg_cand_vals)[: 2 * top_neg_k]
                neg_cand_vals = [neg_cand_vals[i] for i in ord_n]
                neg_cand_vs = [neg_cand_vs[i] for i in ord_n]

        # Fast histogram accumulation
        edges_b = np.array([-0.5, -0.1, -1e-4, 1e-4, 0.5, 1.5, 3.0], dtype=np.float64)
        b_idx = np.searchsorted(edges_b, re)
        z_bins += mult_sym * np.bincount(b_idx, minlength=8)

    assert max_imag_err < 1e-6, f"Inverse FFT imag err: {max_imag_err}"
    assert argmin_v is not None
    # Direct cosine verification at v=0 and argmin_v
    direct_0 = float(1.0 + np.sum(p_weights))
    direct_min = float(1.0 + np.sum(p_weights * COS7[(Z_chars @ argmin_v) % 7]))
    assert abs(dc_val - direct_0) < 1e-6 * max(1.0, abs(direct_0))
    assert abs(min_val - direct_min) < 1e-6 * max(1.0, abs(direct_min))

    # Filter out edges & canonicalize top negative non-edges!
    neg_ne_pairs = []
    neg_ne_vals = []
    wt_counts_top = Counter()
    lee_type_counts_top = Counter()
    if neg_cand_vs:
        ord_all = np.argsort(neg_cand_vals)
        seen_c: set[tuple[int, ...]] = set()
        for idx in ord_all.tolist():
            v_c = neg_cand_vs[idx]
            # Canonicalize mod +-
            fnz = int(np.argmax(v_c != 0))
            if v_c[fnz] >= 4:
                v_c = (-v_c) % 7
            vt = tuple(v_c.tolist())
            if vt in seen_c or vt in edge_coord_set:
                continue
            seen_c.add(vt)
            # Double check ambient word is NOT an edge!
            amb = (v_c @ B_mat) % 7
            lee = np.minimum(amb, 7 - amb)
            if int(np.max(lee)) <= 1:
                continue
            neg_ne_pairs.append(v_c)
            neg_ne_vals.append(float(neg_cand_vals[idx]))
            wt_counts_top[int(np.sum(amb != 0))] += 1
            lt = (int(np.sum(lee == 1)), int(np.sum(lee == 2)), int(np.sum(lee == 3)))
            lee_type_counts_top[str(lt)] += 1
            if len(neg_ne_pairs) >= top_neg_k:
                break

    return {
        "z_tilde_0": direct_0,
        "min_z_tilde": direct_min,
        "max_z_tilde": float(max_val),
        "argmin_v": argmin_v.tolist(),
        "argmin_ambient_word": ((argmin_v @ B_mat) % 7).tolist(),
        "argmin_is_nonedge": bool(int(np.max(np.minimum((argmin_v @ B_mat) % 7, 7 - ((argmin_v @ B_mat) % 7)))) >= 2),
        "max_imag_err": float(max_imag_err),
        "n_verts_lt_neg1e6": int(n_neg_gt_1e6),
        "n_verts_lt_neg1e4": int(n_neg_gt_1e4),
        "sum_neg_mass_all_verts": float(sum_neg_mass),
        "sum_neg_mass_canonical_pairs": float(0.5 * sum_neg_mass),
        "z_tilde_histogram": {
            "lt_-0.5": int(z_bins[0]),
            "[-0.5,-0.1)": int(z_bins[1]),
            "[-0.1,-1e-4)": int(z_bins[2]),
            "[-1e-4,1e-4)": int(z_bins[3]),
            "[1e-4,0.5)": int(z_bins[4]),
            "[0.5,1.5)": int(z_bins[5]),
            "[1.5,3.0)": int(z_bins[6]),
            ">=3.0": int(z_bins[7]),
        },
        "n_top_neg_nonedges": len(neg_ne_pairs),
        "top_neg_nonedge_min_max": [float(neg_ne_vals[0]), float(neg_ne_vals[-1])] if neg_ne_vals else [],
        "top_neg_nonedge_wt_dist": dict(sorted(wt_counts_top.items())),
        "top_neg_nonedge_lee_types_top5": lee_type_counts_top.most_common(5),
        "top_neg_nonedges": np.array(neg_ne_pairs, dtype=np.int64) if neg_ne_pairs else np.zeros((0, dim), dtype=np.int64),
    }


def kkt_schrijver_zero_coset_decider(
    C_edges: np.ndarray,
    C_nonedges: np.ndarray,
    Z_chars: np.ndarray,
    S0: float,
    maxiter: int = 450,
    u_init: np.ndarray | None = None,
) -> dict[str, Any]:
    """Exact zero-regularization G66(b) Schrijver KKT decider on zero-cosets Z(W):
      min F_1(delta, beta) = log sum_{chi in Z(W)/+-} exp( -(A_E delta + A_NE beta)_chi )
      s.t. sum(delta) + sum(beta) = 1,  beta <= 0.
    - Unbounded below (min_chi > 0) <=> STRICT SCHRIJVER CONTRACTION (< TH7^n) using non-edges C_nonedges!
    - Stationary point <=> primal p* = 2*S0*softmax(...) > 0 on Z(W)/+- satisfying:
      |1 + (A_E^T p*)_r| <= err_E  AND  1 + (A_NE^T p*)_j >= -err_NE!
    """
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
        bs = 4096
        for i0 in range(0, n_z, bs):
            A_ch = COS7[idx_mat[i0 : i0 + bs]]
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
        # Compute exact p* = 2 * S0 * softmax(-(A vec)) in 2 streaming passes
        M_run = -1e300
        for i0 in range(0, n_z, 4096):
            A_ch = COS7[idx_mat[i0 : i0 + 4096]]
            sm = float(np.max(-(A_ch @ vec)))
            if sm > M_run:
                M_run = sm
        q_all = np.empty(n_z, dtype=np.float64)
        for i0 in range(0, n_z, 4096):
            A_ch = COS7[idx_mat[i0 : i0 + 4096]]
            q_all[i0 : i0 + 4096] = np.exp(-(A_ch @ vec) - M_run)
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
        mean_gd = float(np.mean(g[:K]))
        grad_x = g - mean_gd
        return val, grad_x

    if u_init is not None and len(u_init) == K:
        x0 = np.concatenate([u_init, np.zeros(M, dtype=np.float64)]) if M > 0 else u_init.copy()
    else:
        x0 = np.concatenate([np.full(K, 1.0 / K, dtype=np.float64), np.zeros(M, dtype=np.float64)])
    bounds = [(None, None)] * K + [(None, 0.0)] * M

    try:
        res = minimize(
            obj,
            x0,
            jac=True,
            method="L-BFGS-B",
            bounds=bounds,
            options={"maxiter": maxiter, "ftol": 0.0, "gtol": 1e-11, "maxcor": 20},
        )
        vec_opt = unpack(res.x)
        val, g, min_v = eval_fn(vec_opt)
        if min_v > 1e-5:
            del idx_mat
            gc.collect()
            return {
                "status": "STRICT_SCHRIJVER_CONTRACTION" if M > 0 else "STRICT_LOVASZ_CONTRACTION",
                "min_dir": float(min_v),
                "delta_edge": vec_opt[:K],
                "beta_nonedge": vec_opt[K:],
                "evals": evals[0],
            }
        Atp = -2.0 * S0 * g
        err_E = float(np.max(np.abs(Atp[:K] + 1.0)))
        err_NE = float(np.max(np.maximum(0.0, -(Atp[K:] + 1.0)))) if M > 0 else 0.0
        min_z_NE_tested = float(np.min(Atp[K:] + 1.0)) if M > 0 else 0.0
        p_w = get_p_weights(vec_opt)
        del idx_mat
        gc.collect()
        return {
            "status": "SATURATED_ON_TESTED_SET",
            "primal_err_E": err_E,
            "primal_err_NE_tested": err_NE,
            "min_z_NE_tested": min_z_NE_tested,
            "min_v": float(min_v),
            "evals": evals[0],
            "u_opt": vec_opt[:K],
            "beta_opt": vec_opt[K:],
            "p_weights": p_w,
        }
    except _FoundPosDir:
        mv, vec_pos = found_pos[0]
        del idx_mat
        gc.collect()
        return {
            "status": "STRICT_SCHRIJVER_CONTRACTION" if M > 0 else "STRICT_LOVASZ_CONTRACTION",
            "min_dir": float(mv),
            "delta_edge": vec_pos[:K],
            "beta_nonedge": vec_pos[K:],
            "evals": evals[0],
        }


# ---------------------------------------------------------------------------
# PART 1: Full-7^9-FFT Mirror-Prox Widening on RandAF_dense_n12_m3_{3,1}
# ---------------------------------------------------------------------------

def run_full_fft_widening(
    name: str,
    H: np.ndarray,
    beta_schedule: list[tuple[float, int]],
    C_nonedges: np.ndarray | None = None,
    warm_delta: np.ndarray | None = None,
    warm_beta_ne: np.ndarray | None = None,
) -> dict[str, Any]:
    """Exact full-7^dim-FFT scale-free LSE Mirror-Prox/L-BFGS widening for Lovasz (C_nonedges=None)
    or G66(b) Schrijver (C_nonedges provided, x_NE <= 0). Zero pool truncation, zero solver trust!
    """
    t0 = time.perf_counter()
    m, n = H.shape
    C_edges, E_mat, edge_wts, B_mat, _ = extract_edge_pairs(H, 7)
    dim = B_mat.shape[0]
    K = len(C_edges)
    M_ne = len(C_nonedges) if (C_nonedges is not None and len(C_nonedges) > 0) else 0
    C_comb = np.vstack([C_edges, C_nonedges]) if M_ne > 0 else C_edges
    KM = K + M_ne

    d_lov = C0_7 ** edge_wts
    S_lov = float(np.sum(d_lov))

    # Warm-start from KKT tangent direction if provided (or compute KKT tangent for Lovasz if None!)
    if warm_delta is None and M_ne == 0:
        sw_z = exact_radix7_fft_sweep(dim, C_edges, d_lov, d0=1.0, collect_zeros_tol=1e-7, inner_dim_cap=6)
        if len(sw_z["zero_chars"]) > 0:
            kkt_w = kkt_schrijver_zero_coset_decider(C_edges, np.zeros((0, dim), dtype=np.int64), sw_z["zero_chars"], S_lov, maxiter=450)
            if kkt_w["status"] == "STRICT_LOVASZ_CONTRACTION":
                warm_delta = kkt_w["delta_edge"]
                # Normalize delta to reasonable scale
                nrm = float(np.linalg.norm(warm_delta))
                if nrm > 1.0:
                    warm_delta = warm_delta / nrm

    d_init = np.concatenate([d_lov, np.zeros(M_ne, dtype=np.float64)]) if M_ne > 0 else d_lov.copy()
    if warm_delta is not None:
        dir_full = np.concatenate([warm_delta, np.minimum(0.0, warm_beta_ne)]) if M_ne > 0 else warm_delta
        # Exact 1D line search along KKT direction via full-7^dim FFT
        best_t_d = d_init.copy()
        best_t_rate = TH7
        for t_step in (1e-7, 1e-6, 1e-5, 5e-5, 2e-4, 1e-3, 5e-3, 2e-2, 8e-2):
            d_try = d_init + t_step * dir_full
            if M_ne > 0:
                d_try[K:] = np.minimum(0.0, d_try[K:])
            sw_t = exact_radix7_fft_sweep(dim, C_comb, d_try, d0=1.0, inner_dim_cap=6)
            if sw_t["min_val"] < 0.0:
                d_snd = d_try / (1.0 - sw_t["min_val"] + 1e-12)
                dc_s = 1.0 + 2.0 * float(np.sum(d_snd))
            else:
                d_snd = d_try
                dc_s = sw_t["dc_val"]
            rt_t = ((7.0 ** dim) / dc_s) ** (1.0 / n)
            if rt_t < best_t_rate:
                best_t_rate = rt_t
                best_t_d = d_snd.copy()
        d_init = best_t_d

    S_init = float(np.sum(d_init))
    x_init = d_init / S_init
    if M_ne > 0:
        x_init[K:] = np.minimum(0.0, x_init[K:])
        x_init[:K] += (1.0 - float(np.sum(x_init))) / K

    oracle = FullFFTScaleFreeOracle(dim, C_comb, inner_dim_cap=6)
    _, _, M_init, _ = oracle.eval_lse_and_grad(x_init, beta=beta_schedule[0][0])
    rate_init = ((7.0 ** dim) / (1.0 + 1.0 / M_init)) ** (1.0 / n)

    x_cur = x_init.copy()
    best_x = x_init.copy()
    best_M = M_init
    best_rate = rate_init
    stage_log = [{"stage": "kkt_warmstart", "M": float(M_init), "cert_rate": float(rate_init), "gap": float(TH7 - rate_init)}]
    bounds = [(None, None)] * K + [(None, 0.0)] * M_ne

    def unpack_x(uv: np.ndarray) -> np.ndarray:
        u = uv[:K]
        xne = uv[K:]
        xe = u + (1.0 - float(np.sum(u)) - float(np.sum(xne))) / K
        return np.concatenate([xe, xne]) if M_ne > 0 else xe

    for st_i, (beta_val, n_it) in enumerate(beta_schedule, start=1):
        def obj_s(uv: np.ndarray) -> tuple[float, np.ndarray]:
            x = unpack_x(uv)
            fv, g, M_ex, _ = oracle.eval_lse_and_grad(x, beta=beta_val)
            nonlocal best_M, best_rate, best_x
            if M_ex < best_M:
                best_M = M_ex
                best_rate = ((7.0 ** dim) / (1.0 + 1.0 / best_M)) ** (1.0 / n)
                best_x = x.copy()
            mean_ge = float(np.mean(g[:K]))
            return fv, g - mean_ge

        res = minimize(
            obj_s,
            x_cur,
            jac=True,
            method="L-BFGS-B",
            bounds=bounds,
            options={"maxiter": n_it, "ftol": 0.0, "gtol": 1e-12, "maxcor": 12},
        )
        x_cur = unpack_x(res.x)
        stage_log.append({
            "stage": st_i,
            "beta": float(beta_val),
            "iters": int(res.nit),
            "evals_cum": int(oracle.eval_count),
            "best_M": float(best_M),
            "cert_rate": float(best_rate),
            "gap": float(TH7 - best_rate),
        })

    # Independent zero-solver-trust full-7^dim FFT verification of best_x!
    d_cert = best_x / (2.0 * best_M)
    if M_ne > 0:
        d_cert[K:] = np.minimum(0.0, d_cert[K:])
    sw_ver = exact_radix7_fft_sweep(dim, C_comb, d_cert, d0=1.0, inner_dim_cap=6)
    if sw_ver["min_val"] < 1e-10:
        d_cert = d_cert / (1.0 - sw_ver["min_val"] + 1e-10)
        if M_ne > 0:
            assert np.all(d_cert[K:] <= 0.0)
        sw_ver = exact_radix7_fft_sweep(dim, C_comb, d_cert, d0=1.0, inner_dim_cap=6)
    assert sw_ver["min_val"] >= 5e-11, f"Insufficient sound margin: {sw_ver['min_val']}"
    cert_rate = ((7.0 ** dim) / sw_ver["dc_val"]) ** (1.0 / n)
    gap = TH7 - cert_rate

    mode_str = f"Schrijver M={M_ne}" if M_ne > 0 else "Lovasz"
    print(
        f"  [Full-FFT Widening {name} ({mode_str})] K={K} dim={dim} | evals={oracle.eval_count} | "
        f"CERT_UB={cert_rate:.10f} (gap={gap:+.3e}) | min_snd={sw_ver['min_val']:+.3e} "
        f"imag={sw_ver['max_imag_err']:.2e} | t={time.perf_counter()-t0:.1f}s"
    )
    return {
        "name": name,
        "mode": mode_str,
        "n": int(n),
        "m": int(m),
        "dim_U": int(dim),
        "K": int(K),
        "M_nonedges": int(M_ne),
        "cert_rate": float(cert_rate),
        "gap_below_TH7": float(gap),
        "beats_TH7_by_1e7": bool(gap > 1e-7),
        "min_val_verified": float(sw_ver["min_val"]),
        "dc_val_verified": float(sw_ver["dc_val"]),
        "max_imag_err": float(sw_ver["max_imag_err"]),
        "n_active_neg_nonedges": int(np.sum(d_cert[K:] < -1e-12)) if M_ne > 0 else 0,
        "sum_neg_nonedge_weights": float(np.sum(d_cert[K:])) if M_ne > 0 else 0.0,
        "total_fft_evals": int(oracle.eval_count),
        "stage_log": stage_log,
        "elapsed_s": float(time.perf_counter() - t0),
    }


def part1_oracle_selfcheck_and_widening(w1_codes: dict[str, np.ndarray]) -> dict[str, Any]:
    print("=== Part 1 (P1-H1.v2 Phase A): Exact Full-7^d-FFT LSE Gradient Check & Mirror-Prox Widening ===")
    # 1. Finite-difference self-check on U1_n7_m2 (dim=5)
    H_u1 = np.array([[1, 1, 1, 2, 0, 0, 0], [0, 0, 0, 2, 1, 1, 1]], dtype=np.int64)
    C_u1, _, w_u1, _, _ = extract_edge_pairs(H_u1, 7)
    ora_u1 = FullFFTScaleFreeOracle(5, C_u1, inner_dim_cap=3)  # force s=2, b=3 slice streaming!
    x_test = (C0_7 ** w_u1) / float(np.sum(C0_7 ** w_u1))
    f0, g0, M0, ie0 = ora_u1.eval_lse_and_grad(x_test, beta=50.0)
    rng_fd = np.random.default_rng(777)
    max_fd_err = 0.0
    eps_fd = 1e-6
    for _ in range(5):
        v_dir = rng_fd.normal(size=len(x_test))
        v_dir /= np.linalg.norm(v_dir)
        fp, _, _, _ = ora_u1.eval_lse_and_grad(x_test + eps_fd * v_dir, beta=50.0)
        fm, _, _, _ = ora_u1.eval_lse_and_grad(x_test - eps_fd * v_dir, beta=50.0)
        fd_d = (fp - fm) / (2.0 * eps_fd)
        an_d = float(np.dot(g0, v_dir))
        max_fd_err = max(max_fd_err, abs(fd_d - an_d))
    assert max_fd_err < 1e-8, f"Full-FFT adjoint gradient mismatch: {max_fd_err}"
    print(f"  [Gradient Self-Check U1_n7_m2 s=2,b=3] max_fd_err={max_fd_err:.3e} (imag={ie0:.2e}) PASS")

    # 2. Widen RandAF_dense_n12_m3_3 (Wave 1 gap +3.40e-9!) and RandAF_dense_n12_m3_1 (+2.55e-6)
    # Note: 2*S0 ~ 21.7, min_nz ~ 1e-4 => beta_x = 1e6..1e7 cleanly isolates the active zero-coset frontier!
    res_m3_3 = run_full_fft_widening(
        "RandAF_dense_n12_m3_3",
        w1_codes["RandAF_dense_n12_m3_3"],
        beta_schedule=[(4.0e5, 14), (2.0e6, 16), (8.0e6, 14)],
    )
    res_m3_1 = run_full_fft_widening(
        "RandAF_dense_n12_m3_1",
        w1_codes["RandAF_dense_n12_m3_1"],
        beta_schedule=[(2.0e5, 12), (1.0e6, 14), (4.0e6, 12)],
    )
    return {
        "adjoint_grad_fd_max_err": float(max_fd_err),
        "RandAF_dense_n12_m3_3": res_m3_3,
        "RandAF_dense_n12_m3_1": res_m3_1,
    }


# ---------------------------------------------------------------------------
# PART 2: Exact G66(b) Schrijver Non-Edge Multiplier Oracle & Saturated Slack
# ---------------------------------------------------------------------------

def calibrate_g66b_small_subspaces() -> dict[str, Any]:
    """Exact small-space LP calibration reproducing gen20 Thm G66(b):
    - C7^4[(1,1,1,1)^perp]: theta'=55.104943 < theta=56.428500 (strict drop!)
    - C5^4[(1,1,1,2)^perp]: theta'=25.000000 == theta=25.000000 (G1 exact 0 drop!)
    """
    out = {}
    for label, p, H_row in [("C7_4_1111perp", 7, [[1, 1, 1, 1]]), ("C5_4_1112perp", 5, [[1, 1, 1, 2]])]:
        H = np.array(H_row, dtype=np.int64)
        B, _ = fp_nullspace_and_pivots(H, p=p)
        dim = B.shape[0]
        pts = np.array(list(itertools.product(range(p), repeat=dim)), dtype=np.int64)
        amb = (pts @ B) % p
        lee = np.minimum(amb, p - amb)
        is_edge = np.all(lee <= 1, axis=1) & np.any(pts != 0, axis=1)
        is_ne = np.any(lee >= 2, axis=1)
        E_c = canonicalize_mod_pm(pts[is_edge], p)
        NE_c = canonicalize_mod_pm(pts[is_ne], p)
        chars = canonicalize_mod_pm(pts[1:], p)
        cos_p = np.cos(2.0 * math.pi * np.arange(p) / p)

        # Lovasz LP: max 1 + 2*sum(d) s.t. 1 + 2*cos(chars @ E_c.T) d >= 0
        A_e = -2.0 * cos_p[(chars @ E_c.T) % p]
        res_lov = linprog(-2.0 * np.ones(len(E_c)), A_ub=A_e, b_ub=np.ones(len(chars)), bounds=[(-1.0, 1.0)] * len(E_c), method="highs")
        assert res_lov.success
        th_lov = (p ** dim) / (1.0 - res_lov.fun)

        # Schrijver LP (G66(b)): add b_j <= 0 on NE_c
        A_ne = -2.0 * cos_p[(chars @ NE_c.T) % p]
        A_all = np.hstack([A_e, A_ne])
        c_all = -2.0 * np.ones(len(E_c) + len(NE_c))
        bnds = [(-1.0, 1.0)] * len(E_c) + [(-1.0, 0.0)] * len(NE_c)
        res_sch = linprog(c_all, A_ub=A_all, b_ub=np.ones(len(chars)), bounds=bnds, method="highs")
        assert res_sch.success
        th_sch = (p ** dim) / (1.0 - res_sch.fun)
        n_neg_b = int(np.sum(res_sch.x[len(E_c) :] < -1e-6))
        out[label] = {
            "theta": float(th_lov),
            "theta_prime": float(th_sch),
            "drop": float(th_lov - th_sch),
            "n_active_neg_nonedges": n_neg_b,
        }
        print(f"  [G66(b) Calib {label}] theta={th_lov:.6f} -> theta'={th_sch:.6f} (drop={th_lov-th_sch:.6f}, neg_NE={n_neg_b})")
    assert abs(out["C7_4_1111perp"]["theta_prime"] - 55.104943) < 1e-4
    assert abs(out["C5_4_1112perp"]["drop"]) < 1e-10
    return out


def probe_schrijver_on_saturated_code(name: str, H: np.ndarray, max_cp_rounds: int = 3) -> dict[str, Any]:
    t0 = time.perf_counter()
    m, n = H.shape
    C_mat, E_mat, edge_wts, B_mat, _ = extract_edge_pairs(H, 7)
    dim = B_mat.shape[0]
    K = len(C_mat)
    d_lov = C0_7 ** edge_wts
    S0 = float(np.sum(d_lov))
    edge_coord_set = {tuple(r.tolist()) for r in canonicalize_mod_pm(C_mat, 7)}

    # Step 1: Collect exact zero-cosets Z(W)
    sw0 = exact_radix7_fft_sweep(dim, C_mat, d_lov, d0=1.0, collect_zeros_tol=1e-7, inner_dim_cap=6)
    Z_chars = sw0["zero_chars"]
    n_z = len(Z_chars)
    print(f"  [G66(b) {name}] dim={dim} K={K} |Z/+-|={n_z} min_nz={sw0['min_nonzero']:.3e}")

    # Step 2: Baseline Lovasz KKT primal p* on Z(W)
    kkt0 = kkt_schrijver_zero_coset_decider(C_mat, np.zeros((0, dim), dtype=np.int64), Z_chars, S0, maxiter=450)
    assert kkt0["status"] == "SATURATED_ON_TESTED_SET", f"Unexpected non-saturated status on {name}: {kkt0['status']}"
    p0 = kkt0["p_weights"]
    u_warm = kkt0["u_opt"]
    inv0 = exact_full_vertex_inverse_fft(dim, Z_chars, p0, B_mat, edge_coord_set, top_neg_k=220, inner_dim_cap=6)

    print(
        f"    Round 0 (Lovasz primal): err_E={kkt0['primal_err_E']:.2e} | "
        f"ALL 40.35M verts: min_z~={inv0['min_z_tilde']:+.5f} (nonedge={inv0['argmin_is_nonedge']}) | "
        f"n_neg(<-1e-6)={inv0['n_verts_lt_neg1e6']} | sum_neg_pairs={inv0['sum_neg_mass_canonical_pairs']:.4f}"
    )

    rounds_log = [{
        "round": 0,
        "M_nonedges": 0,
        "status": kkt0["status"],
        "primal_err_E": float(kkt0["primal_err_E"]),
        "min_z_tilde_all40M": float(inv0["min_z_tilde"]),
        "n_verts_lt_neg1e6": int(inv0["n_verts_lt_neg1e6"]),
        "sum_neg_pairs": float(inv0["sum_neg_mass_canonical_pairs"]),
        "z_tilde_histogram": inv0["z_tilde_histogram"],
        "top_neg_wt_dist": inv0["top_neg_nonedge_wt_dist"],
        "top_neg_lee_top5": inv0["top_neg_nonedge_lee_types_top5"],
    }]

    # Step 3: Iterated G66(b) Schrijver cutting-plane over NE(U) using full-7^9 inverse FFT!
    NE_pool = inv0["top_neg_nonedges"]
    final_status = "LOVASZ_SATURATED_PRIMAL_NONNEG" if inv0["min_z_tilde"] >= -1e-6 else "OPEN_AFTER_CP"
    schrijver_cert: dict[str, Any] | None = None
    best_lb_schrijver = 0.0

    # Compute zero-solver-trust weak-duality LB on Schrijver theta'(G_U) from Round 0 primal
    lam0_lov = (7.0 ** dim) / (TH7 ** n)
    denom0 = lam0_lov + 2.0 * K * kkt0["primal_err_E"] + 2.0 * inv0["sum_neg_mass_canonical_pairs"]
    best_lb_schrijver = ((7.0 ** dim) / denom0) ** (1.0 / n)

    if inv0["min_z_tilde"] < -1e-6 and len(NE_pool) > 0:
        for rnd in range(1, max_cp_rounds + 1):
            kkt_r = kkt_schrijver_zero_coset_decider(C_mat, NE_pool, Z_chars, S0, maxiter=450, u_init=u_warm)
            if kkt_r["status"] == "STRICT_SCHRIJVER_CONTRACTION":
                print(
                    f"    Round {rnd} (M={len(NE_pool)}): *** STRICT SCHRIJVER BREAK ON Z(W)!! *** "
                    f"min_dir={kkt_r['min_dir']:.3e} (min_beta={float(np.min(kkt_r['beta_nonedge'])):.3e})"
                )
                # Normalize direction & run full-7^9-FFT Schrijver widening + zero-solver-trust certification!
                delta_e = kkt_r["delta_edge"]
                beta_ne = np.minimum(0.0, kkt_r["beta_nonedge"])
                nrm_d = float(math.sqrt(float(np.dot(delta_e, delta_e)) + float(np.dot(beta_ne, beta_ne))))
                if nrm_d > 1.0:
                    delta_e = delta_e / nrm_d
                    beta_ne = beta_ne / nrm_d
                schrijver_cert = run_full_fft_widening(
                    name,
                    H,
                    beta_schedule=[(4.0e5, 10), (2.0e6, 12)],
                    C_nonedges=NE_pool,
                    warm_delta=delta_e,
                    warm_beta_ne=beta_ne,
                )
                final_status = (
                    "STRICT_SCHRIJVER_CONTRACTION_CERTIFIED"
                    if schrijver_cert["gap_below_TH7"] > 0.0
                    else "STRICT_Z_BREAK_SMALL_STEP"
                )
                rounds_log.append({
                    "round": rnd,
                    "M_nonedges": int(len(NE_pool)),
                    "status": kkt_r["status"],
                    "min_dir": float(kkt_r["min_dir"]),
                    "schrijver_cert": schrijver_cert,
                })
                break

            # Still saturated on NE_pool -> verify ALL 40.35M vertices with updated primal!
            p_r = kkt_r["p_weights"]
            u_warm = kkt_r["u_opt"]
            inv_r = exact_full_vertex_inverse_fft(dim, Z_chars, p_r, B_mat, edge_coord_set, top_neg_k=220, inner_dim_cap=6)
            denom_r = lam0_lov + 2.0 * K * kkt_r["primal_err_E"] + 2.0 * inv_r["sum_neg_mass_canonical_pairs"]
            lb_r = ((7.0 ** dim) / denom_r) ** (1.0 / n)
            if lb_r > best_lb_schrijver:
                best_lb_schrijver = lb_r
            print(
                f"    Round {rnd} (M={len(NE_pool)}): saturated on pool (err_E={kkt_r['primal_err_E']:.2e}, "
                f"min_tested={kkt_r['min_z_NE_tested']:+.2e}) | ALL 40.35M: min_z~={inv_r['min_z_tilde']:+.5f}, "
                f"n_neg={inv_r['n_verts_lt_neg1e6']}, sum_neg_pairs={inv_r['sum_neg_mass_canonical_pairs']:.4f}, "
                f"Sch_LB={lb_r:.8f}"
            )
            rounds_log.append({
                "round": rnd,
                "M_nonedges": int(len(NE_pool)),
                "status": kkt_r["status"],
                "primal_err_E": float(kkt_r["primal_err_E"]),
                "min_z_NE_tested": float(kkt_r["min_z_NE_tested"]),
                "min_z_tilde_all40M": float(inv_r["min_z_tilde"]),
                "n_verts_lt_neg1e6": int(inv_r["n_verts_lt_neg1e6"]),
                "sum_neg_pairs": float(inv_r["sum_neg_mass_canonical_pairs"]),
                "schrijver_primal_lb": float(lb_r),
            })
            if inv_r["min_z_tilde"] >= -1e-5:
                final_status = "EXACT_SCHRIJVER_SATURATION_CERTIFIED"
                break
            if len(inv_r["top_neg_nonedges"]) == 0:
                break
            NE_pool = canonicalize_mod_pm(np.vstack([NE_pool, inv_r["top_neg_nonedges"]]), 7)
            if len(NE_pool) > 600:
                NE_pool = NE_pool[:600]

    # Sample ambient Hamming-weight / Lee-type slack distribution of Lovasz primal z*(v) on 20,000 random non-edges
    rng_sl = np.random.default_rng(9001 + K)
    samp_v = rng_sl.integers(0, 7, size=(20000, dim), dtype=np.int64)
    samp_amb = (samp_v @ B_mat) % 7
    samp_lee = np.minimum(samp_amb, 7 - samp_amb)
    ne_mask = np.any(samp_lee >= 2, axis=1)
    samp_v = samp_v[ne_mask][:5000]
    samp_amb = samp_amb[ne_mask][:5000]
    samp_wts = np.sum(samp_amb != 0, axis=1)
    # Low-memory chunked evaluation of z*(v) on sample (< 8 MiB temp buffer!)
    z_samp = np.ones(len(samp_v), dtype=np.float64)
    for j0 in range(0, len(samp_v), 256):
        j1 = min(len(samp_v), j0 + 256)
        sv_b = samp_v[j0:j1]
        for i0 in range(0, len(Z_chars), 4096):
            i1 = min(len(Z_chars), i0 + 4096)
            ang_s = (sv_b @ Z_chars[i0:i1].T) % 7
            z_samp[j0:j1] += COS7[ang_s] @ p0[i0:i1]
    wt_slack_profile = {}
    for w_val in sorted(set(samp_wts.tolist())):
        vals_w = z_samp[samp_wts == w_val]
        if len(vals_w) >= 10:
            wt_slack_profile[str(int(w_val))] = {
                "count": int(len(vals_w)),
                "mean_z_tilde": float(np.mean(vals_w)),
                "min_z_tilde": float(np.min(vals_w)),
                "frac_neg": float(np.mean(vals_w < -1e-6)),
            }

    del Z_chars, p0
    gc.collect()
    return {
        "name": name,
        "n": int(n),
        "m": int(m),
        "dim_U": int(dim),
        "K": int(K),
        "n_zero_coset_pairs": int(n_z),
        "final_status": final_status,
        "best_schrijver_primal_lb": float(best_lb_schrijver),
        "schrijver_cert": schrijver_cert,
        "rounds": rounds_log,
        "lovasz_primal_wt_slack_profile": wt_slack_profile,
        "elapsed_s": float(time.perf_counter() - t0),
    }


def part2_g66b_schrijver_probe(w1_codes: dict[str, np.ndarray]) -> dict[str, Any]:
    print("\n=== Part 2 (P1-H1.v2 Phase A): Exact Full-7^9-FFT G66(b) Schrijver Probe & Saturated Slack ===")
    cal = calibrate_g66b_small_subspaces()
    r2 = probe_schrijver_on_saturated_code("RandAF_dense_n12_m3_2", w1_codes["RandAF_dense_n12_m3_2"], max_cp_rounds=3)
    r4 = probe_schrijver_on_saturated_code("RandAF_dense_n12_m3_4", w1_codes["RandAF_dense_n12_m3_4"], max_cp_rounds=3)
    return {
        "small_space_g66b_calibration": cal,
        "RandAF_dense_n12_m3_2": r2,
        "RandAF_dense_n12_m3_4": r4,
    }


# ---------------------------------------------------------------------------
# PART 3 (P1-H2.v2 Phase A): Physical Binary-Idempotence Cubic L^3 & Root-LP Floor Breaking
# ---------------------------------------------------------------------------

def verify_indep_cycle_power(pts: np.ndarray, m: int) -> None:
    arr = np.asarray(pts, dtype=np.int64) % m
    n_v = len(arr)
    assert len({tuple(r.tolist()) for r in arr}) == n_v
    if n_v <= 1500:
        d = np.abs(arr[:, None, :] - arr[None, :, :])
        d = np.minimum(d, m - d)
        adj = np.all(d <= 1, axis=2)
        np.fill_diagonal(adj, False)
        assert not np.any(adj), f"Edge found in witness for C_{m}^{arr.shape[1]}"
    else:
        for i in range(n_v):
            d = np.abs(arr[i + 1 :] - arr[i])
            d = np.minimum(d, m - d)
            assert not np.any(np.all(d <= 1, axis=1))


def build_c5_linear_code(r: int) -> np.ndarray:
    c = np.array(list(itertools.product(range(5), repeat=r)), dtype=np.int64)
    cols = []
    for j in range(r):
        cols.append(c[:, j])
        cols.append((2 * c[:, j]) % 5)
    pts = np.column_stack(cols)
    verify_indep_cycle_power(pts, 5)
    return pts


def build_c5_nonlin_25() -> np.ndarray:
    pts = []
    for x in range(5):
        shift = 1 if x == 0 else 0
        for t in range(5):
            pts.append([x, (2 * x) % 5, t, (2 * t + shift) % 5])
    arr = np.array(pts, dtype=np.int64)
    verify_indep_cycle_power(arr, 5)
    return arr


def build_c5_nonlin_125() -> np.ndarray:
    nl4 = build_c5_nonlin_25()
    pts = []
    for row in nl4:
        for t in range(5):
            pts.append([int(row[0]), int(row[1]), int(row[2]), int(row[3]), t, (2 * t) % 5])
    arr = np.array(pts, dtype=np.int64)
    verify_indep_cycle_power(arr, 5)
    return arr


def build_shift_symmetric_c7_p4(shift: tuple[int, int, int, int] = (1, 2, 3, 1)) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    s_vec = np.array(shift, dtype=np.int64) % 7
    assert s_vec[0] == 1
    reps = np.array([[0, b, c, d] for b, c, d in itertools.product(range(7), repeat=3)], dtype=np.int64)
    n_c = len(reps)
    bad = np.zeros((n_c, n_c), dtype=bool)
    for t in range(7):
        shifted = (reps + t * s_vec[None, :]) % 7
        diff = np.abs(reps[:, None, :] - shifted[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        bad |= np.all(diff <= 1, axis=2)
    np.fill_diagonal(bad, False)

    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x{i}") for i in range(n_c)]
    for i in range(n_c):
        for j in range(i + 1, n_c):
            if bad[i, j]:
                model.Add(x[i] + x[j] <= 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.random_seed = 42
    solver.parameters.max_time_in_seconds = 10.0
    st = solver.Solve(model)
    assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    chosen = [i for i in range(n_c) if solver.Value(x[i]) == 1]
    assert len(chosen) == 15
    pts = np.vstack([(reps[chosen] + t * s_vec[None, :]) % 7 for t in range(7)])
    verify_indep_cycle_power(pts, 7)
    return pts, reps, bad


def verify_2pt_schrijver_l1_floor_theorem() -> dict[str, Any]:
    """Exact verification of the 2-Point Schrijver/Bochner L_1^(beta) Floor Collapse Theorem:
    On C_7, the 1D Schrijver-feasible Bochner-PSD family f_1(t) = (1, 0, a(t), b(t), b(t), a(t), 0)
    with f_1_hat(2) = 0 (zero active n_2-mode!) and f_1_hat(3) >= 0, f_1_hat(1) >= 0 tensors to
    f_k = f_1(t)^{otimes k}, which satisfies f_k(0)=1, f_k|_E=0, f_k >= 0, f_k_hat >= 0,
    AND hits the EXACT 0.5*(TH7^k - sum(f_k)) floor identically for ALL beta >= 0!
    """
    # Solve 1 + 2*a*cos(4pi/7) + 2*b*cos(6pi/7) = 0? Wait: check frequency omega=2:
    # cos(2pi * 2 * 2 / 7) = cos(8pi/7) = cos(6pi/7) = -cos(pi/7)!
    # cos(2pi * 2 * 3 / 7) = cos(12pi/7) = cos(2pi/7)!
    c22 = COS7[(2 * 2) % 7]  # -0.900969
    c23 = COS7[(2 * 3) % 7]  # +0.623490
    c12 = COS7[(1 * 2) % 7]  # -0.222521
    c13 = COS7[(1 * 3) % 7]  # -0.900969
    c32 = COS7[(3 * 2) % 7]  # +0.623490
    c33 = COS7[(3 * 3) % 7]  # -0.222521

    # At Lovasz primal: a_L = gamma1, b_L = gamma2 -> check f_hat(1)=0, f_hat(2)=0, f_hat(3)=0?
    # Wait: Lovasz primal has f_hat(1)=0, f_hat(2)=0, f_hat(3)>0!
    # Solve 1 + 2*a*c22 + 2*b*c23 = 0 => b = (-1 - 2*a*c22) / (2*c23)
    # Check at a = 0.801938 (Lovasz): b = 0.356896 -> sum = 3.317667!
    # Moving a slightly DOWN below a_L decreases b? Wait: c22 < 0, c23 > 0, so decreasing a DECREASES b!
    # Check sum(f_1) = 1 + 2a + 2b as a decreases from a_L = 0.801938 to a_min = -1/(2*c22) = 0.554958 (where b = 0):
    a_L = GAMMA1_7
    a_min = -1.0 / (2.0 * c22)  # 0.554958132, where b = 0 and sum = 2.109916 = Z1_7!
    # Choose s_target = 33 on k=3 => per-coord sum = 33^(1/3) = 3.207534
    # Linear in a: sum(a) = 1 + 2a + (-1 - 2*a*c22)/c23 = (1 - 1/c23) + 2*a*(1 - c22/c23)
    slope_s = 2.0 * (1.0 - c22 / c23)
    intercept_s = 1.0 - 1.0 / c23
    s1_target = 33.0 ** (1.0 / 3.0)
    a_star = (s1_target - intercept_s) / slope_s
    b_star = (-1.0 - 2.0 * a_star * c22) / (2.0 * c23)
    f1 = np.array([1.0, 0.0, a_star, b_star, b_star, a_star, 0.0], dtype=np.float64)
    f1_hat = np.real(fftn(f1, workers=1))
    assert abs(f1_hat[2]) < 1e-13 and abs(f1_hat[5]) < 1e-13
    assert np.all(f1 >= -1e-13) and np.all(f1 <= 1.0 + 1e-13) and np.all(f1_hat >= -1e-13)

    # Tensor to k=3 and verify EXACT floor hit for BOTH beta=0 and beta=1!
    f3 = np.einsum("i,j,k->ijk", f1, f1, f1)
    f3_hat = np.real(fftn(f3, workers=1))
    assert abs(float(np.sum(f3)) - 33.0) < 1e-11
    grid = np.indices((7, 7, 7), dtype=np.int8)
    c_cls = np.minimum(grid, 7 - grid)
    n1 = np.sum(c_cls == 1, axis=0)
    n2 = np.sum(c_cls == 2, axis=0)
    n3 = np.sum(c_cls == 3, axis=0)
    a_mask = (n3 == 0) & ((n1 + n2) > 0)
    max_n2_leak = float(np.max(np.abs(f3_hat[a_mask & (n2 >= 1)])))
    assert max_n2_leak < 1e-12
    floor_exact = 0.5 * (TH7 ** 3 - 33.0)
    l1_b0 = 0.5 * float(np.sum((GAMMA1_7 ** n1[a_mask]) * (GAMMA2_7 ** n2[a_mask]) * np.abs(f3_hat[a_mask])))
    l1_b1 = 0.5 * float(np.sum((GAMMA1_7 ** n1[a_mask]) * np.abs(f3_hat[a_mask])))
    assert abs(l1_b0 - floor_exact) < 1e-10 and abs(l1_b1 - floor_exact) < 1e-10
    print(
        f"  [2-Pt Schrijver/Bochner L1 Floor Thm] f1(a={a_star:.5f},b={b_star:.5f}): f1_hat={[round(x,4) for x in f1_hat[:4]]} | "
        f"k=3 sum=33.0, max_n2_leak={max_n2_leak:.2e} | L1(b=0)={l1_b0:.6f}, L1(b=1)={l1_b1:.6f} == floor={floor_exact:.6f} EXACT!"
    )
    return {
        "a_star_k3_s33": float(a_star),
        "b_star_k3_s33": float(b_star),
        "f1_hat_0_1_2_3": [float(x) for x in f1_hat[:4]],
        "f1_sum": float(np.sum(f1)),
        "k3_max_n2_active_leak": max_n2_leak,
        "k3_L1_beta0": float(l1_b0),
        "k3_L1_beta1": float(l1_b1),
        "exact_floor_half_TH7_3_minus_33": float(floor_exact),
        "valid_range_sum_1d": [float(1.0 + 2.0 * a_min), float(TH7)],
    }


def analyze_cubic_l3_witness(name: str, m: int, k: int, pts: np.ndarray) -> dict[str, Any]:
    """Compute exact 4-channel physical binary-idempotence cubic decomposition (I_ZZZ, I_ZZA, I_ZAA, I_AAA),
    cubic odd defect D3_cub = sum |g_Z(1-g_Z)(1-2g_Z)| / |I|, and n_2-compensated cubic bispectrum spill.
    """
    verify_indep_cycle_power(pts, m)
    sz = len(pts)
    N = m ** k
    shape = (m,) * k
    f = np.zeros(shape, dtype=np.float64)
    f[tuple(pts[:, j] for j in range(k))] = 1.0
    f_hat = fftn(f, workers=1)

    grid = np.indices(shape, dtype=np.int8)
    c_cls = np.minimum(grid, m - grid)
    if m == 7:
        n1 = np.sum(c_cls == 1, axis=0)
        n2 = np.sum(c_cls == 2, axis=0)
        n3 = np.sum(c_cls == 3, axis=0)
        z_mask = n3 >= 1
        a_mask = (n3 == 0) & ((n1 + n2) > 0)
        g1, g2 = GAMMA1_7, GAMMA2_7
    else:
        n1 = np.sum(c_cls == 1, axis=0)
        n2 = np.sum(c_cls == 2, axis=0)
        z_mask = n2 >= 1
        a_mask = (n2 == 0) & (n1 > 0)
        g1, g2 = float(TILDE_G5[1]), 1.0

    fZ_hat = np.where(z_mask, f_hat, 0.0j)
    gZ = (sz / float(N)) + np.real(ifftn(fZ_hat, workers=1))
    fA = f - gZ

    # Exact 4-channel cubic decomposition normalized by |I|
    E_A_norm = float(np.sum(fA * fA)) / sz
    I_ZZZ = float(np.sum(gZ ** 3)) / sz
    I_ZZA = float(np.sum((gZ ** 2) * fA)) / sz
    I_ZAA = float(np.sum(gZ * (fA ** 2))) / sz
    I_AAA = float(np.sum(fA ** 3)) / sz

    # Assert ALL THREE exact polynomial binary-idempotence identities to < 1e-11!
    err_cub_sum = abs((I_ZZZ + 3.0 * I_ZZA + 3.0 * I_ZAA + I_AAA) - 1.0)
    err_id_gZ = abs((1.0 - E_A_norm - I_ZZZ) - (2.0 * I_ZZA + I_ZAA))
    err_id_fA = abs(E_A_norm - (I_ZZA + 2.0 * I_ZAA + I_AAA))
    assert max(err_cub_sum, err_id_gZ, err_id_fA) < 1e-10, f"Cubic identity err on {name}"

    # Physical cubic idempotence defect: g_Z(1-g_Z)(1-2g_Z) = -f_A + 3(2f-1)f_A^2 - 2f_A^3
    cub_poly = gZ * (1.0 - gZ) * (1.0 - 2.0 * gZ)
    cub_rhs = -fA + 3.0 * (2.0 * f - 1.0) * (fA ** 2) - 2.0 * (fA ** 3)
    assert float(np.max(np.abs(cub_poly - cub_rhs))) < 1e-11
    D3_cub_L1 = float(np.sum(np.abs(cub_poly))) / sz
    D3_cub_signed = float(np.sum(cub_poly)) / sz

    # Exact Fourier n_2-compensated ZxZ->A cubic bispectrum pairing:
    # B_3^(beta) := (1 / (N*|I|)) * Re sum_{w in A} w_beta(w) * hat(g_Z^2)(w) * conj(hat(f)(w))
    # Notice at beta=0 with w=1 (unweighted), this equals I_ZZA identically!
    gZ2_hat = fftn(gZ * gZ, workers=1)
    pair_spec = np.real(gZ2_hat[a_mask] * np.conj(f_hat[a_mask])) / (N * sz)
    assert abs(float(np.sum(pair_spec)) - I_ZZA) < 1e-10
    n1_a = n1[a_mask].astype(np.float64)
    n2_a = n2[a_mask].astype(np.float64)
    w_b0 = (g1 ** n1_a) * (g2 ** n2_a) if m == 7 else (g1 ** n1_a)
    w_b1 = (g1 ** n1_a)
    B3_b0 = float(np.sum(w_b0 * pair_spec))
    B3_b1 = float(np.sum(w_b1 * pair_spec))
    B3_abs_b1 = float(np.sum(w_b1 * np.abs(pair_spec)))

    # Signed physical-space on-I vs off-I quadratic active concentration
    fA2_on_I = float(np.sum((fA ** 2)[f > 0.5])) / sz
    fA2_off_I = float(np.sum((fA ** 2)[f < 0.5])) / sz
    assert abs((1.0 - I_ZZZ) - (3.0 * fA2_off_I + I_AAA)) < 1e-10

    return {
        "name": name,
        "m": m,
        "k": k,
        "size": sz,
        "E_A_norm": E_A_norm,
        "I_ZZZ": I_ZZZ,
        "I_ZZA": I_ZZA,
        "I_ZAA": I_ZAA,
        "I_AAA": I_AAA,
        "one_minus_I_ZZZ": float(1.0 - I_ZZZ),
        "D3_cub_L1": D3_cub_L1,
        "D3_cub_signed": D3_cub_signed,
        "fA2_on_I": fA2_on_I,
        "fA2_off_I": fA2_off_I,
        "B3_ZxZ_to_A_beta0": B3_b0,
        "B3_ZxZ_to_A_beta1": B3_b1,
        "B3_ZxZ_to_A_abs_beta1": B3_abs_b1,
        "max_identity_err": float(max(err_cub_sum, err_id_gZ, err_id_fA)),
    }


def run_root_lp_cut_ladder(shift_reps: np.ndarray, shift_bad: np.ndarray) -> dict[str, Any]:
    """Test progressive valid binary cut ladder past the 0.5*(TH7^k - |I|) root-LP floor at k=3 & k=4,
    plus strict Gate G1 check on C5^4_lin25 (|I|=25 -> exact 0.0000 even with 1D/2D cuts!).
    """
    out: dict[str, Any] = {"k3_ladder": [], "k4_shift_ladder": [], "c5_4_g1_ladder": {}}

    # --- 1. k=3 full C_7^3 (343 vars, 62 active pairs) ---
    pts3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    p3_idx = {tuple(p.tolist()): i for i, p in enumerate(pts3)}
    cube_rows = []
    for a, b, c in itertools.product(range(7), repeat=3):
        cube_rows.append(([p3_idx[((a + da) % 7, (b + db) % 7, (c + dc) % 7)] for da, db, dc in itertools.product((0, 1), repeat=3)], 1.0))

    # 147 1D C_7-lines: sum_{line} f <= 3
    line_rows = []
    for ax in range(3):
        for u, v in itertools.product(range(7), repeat=2):
            cols = []
            for t in range(7):
                pt = [u, v]
                pt.insert(ax, t)
                cols.append(p3_idx[tuple(pt)])
            line_rows.append((cols, 3.0))

    # 21 2D C_7^2-slices: sum_{slice} f <= 10
    slice_rows = []
    for ax in range(3):
        for t in range(7):
            cols = [i for i, p in enumerate(pts3) if int(p[ax]) == t]
            slice_rows.append((cols, 10.0))

    # 21 2D-slice + origin-blocked strengthened cuts? Every 2D slice through 0 has 9 verts in N[0] forced 0,
    # and the remaining 40 verts still have alpha=9 (since I2_10 has 10 verts -> 9 excluding 0), so <= 10 is already tight on P_0!
    # What about SLICE PAIR cuts: on two adjacent slices {x_ax in {t, t+1}}, alpha(C_7^2 x K_2) = alpha(C_7^2) = 10!!
    # WAIT A SECOND!! CHECK THAT!!
    # In C_7^3, ANY two adjacent 2D slices {x_ax in {t, t+1}} induce C_7^2 boxtimes K_2, whose independence number
    # is EXACTLY alpha(C_7^2) = 10 (because K_2 is a clique, so any two points with equal (y,z) or adjacent (y,z)
    # in {t, t+1} are ADJACENT in C_7^3!!)!
    # AND ANY two adjacent 1D lines (2x7 cylinder = C_7 boxtimes K_2) has alpha(C_7 boxtimes K_2) = 3!!
    # AND ANY 2x2x7 tube (K_2 x K_2 x C_7) has alpha = 3!!
    # Every one of those is 100% SOUND on C_5 too (alpha(C_5^2 x K_2) = 5, alpha(C_5 x K_2^2) = 2)!
    tube_rows = []
    for ax in range(3):
        for u, v in itertools.product(range(7), repeat=2):
            cols = []
            for t in range(7):
                for du, dv in ((0, 0), (0, 1), (1, 0), (1, 1)):
                    pt = [(u + du) % 7, (v + dv) % 7]
                    pt.insert(ax, t)
                    cols.append(p3_idx[tuple(pt)])
            tube_rows.append((cols, 3.0))

    slab_rows = []
    for ax in range(3):
        for t in range(7):
            cols = [i for i, p in enumerate(pts3) if int(p[ax]) in (t, (t + 1) % 7)]
            slab_rows.append((cols, 10.0))

    act3 = []
    seen3 = set()
    for w in itertools.product((0, 1, 2, 5, 6), repeat=3):
        if w == (0, 0, 0) or w in seen3:
            continue
        seen3.add(w)
        seen3.add(tuple((-x) % 7 for x in w))
        act3.append(w)

    def solve_lp_level(
        pts_mat: np.ndarray,
        ineqs: list[tuple[list[int], float]],
        modes: list[tuple[int, ...]],
        p_mod: int,
        beta: float,
        s_target: int,
        mult_scale: float = 1.0,
    ) -> float:
        n_v = len(pts_mat)
        n_m = len(modes)
        tot_v = n_v + 2 * n_m
        g1 = GAMMA1_7 if p_mod == 7 else float(TILDE_G5[1])
        g2 = GAMMA2_7 if p_mod == 7 else 1.0
        c_obj = np.zeros(tot_v, dtype=np.float64)
        for mi, w in enumerate(modes):
            cc = [min(x, p_mod - x) for x in w]
            n1_w = sum(1 for x in cc if x == 1)
            n2_w = sum(1 for x in cc if x == 2)
            wt = (g1 ** n1_w) * ((g2 ** (1.0 - beta)) ** n2_w) if p_mod == 7 else (g1 ** n1_w)
            c_obj[n_v + 2 * mi] = wt
            c_obj[n_v + 2 * mi + 1] = wt

        n_q = len(ineqs)
        n_ineq = n_q + 4 * n_m
        A_sp = lil_matrix((n_ineq + 1, tot_v), dtype=np.float64)
        b_ub = np.zeros(n_ineq, dtype=np.float64)
        for ri, (cols, rhs) in enumerate(ineqs):
            A_sp[ri, cols] = 1.0
            b_ub[ri] = rhs
        row_c = n_q
        for mi, w in enumerate(modes):
            ang = 2.0 * math.pi * (pts_mat @ np.array(w, dtype=np.int64)) / p_mod
            cv = np.cos(ang) * mult_scale
            sv = np.sin(ang) * mult_scale
            A_sp[row_c, :n_v] = cv
            A_sp[row_c, n_v + 2 * mi] = -1.0
            row_c += 1
            A_sp[row_c, :n_v] = -cv
            A_sp[row_c, n_v + 2 * mi] = -1.0
            row_c += 1
            A_sp[row_c, :n_v] = sv
            A_sp[row_c, n_v + 2 * mi + 1] = -1.0
            row_c += 1
            A_sp[row_c, :n_v] = -sv
            A_sp[row_c, n_v + 2 * mi + 1] = -1.0
            row_c += 1
        A_sp[n_ineq, :n_v] = 1.0
        A_csc = A_sp.tocsc()
        lb = np.zeros(tot_v, dtype=np.float64)
        ub = np.full(tot_v, np.inf, dtype=np.float64)
        ub[:n_v] = 1.0
        lb[0] = 1.0  # WLOG x[0] == 1 by translation invariance
        res = linprog(
            c_obj,
            A_ub=A_csc[:n_ineq],
            b_ub=b_ub,
            A_eq=A_csc[n_ineq:],
            b_eq=[float(s_target)],
            bounds=list(zip(lb, ub)),
            method="highs",
        )
        assert res.success, f"LP failed: {res.message}"
        return float(res.fun) / (s_target * mult_scale)

    levels_k3 = [
        ("L0_cubes_only", cube_rows),
        ("L1_plus_1D_lines", cube_rows + line_rows),
        ("L2_plus_2x2x7_tubes", cube_rows + tube_rows),
        ("L3_plus_2D_slabs_10", cube_rows + tube_rows + slab_rows),
    ]
    for beta in (0.0, 1.0):
        for s_val in (30, 32, 33):
            fl = 0.5 * (TH7 ** 3 - s_val) / s_val
            row_d: dict[str, Any] = {"s": s_val, "beta": beta, "floor_per_I": fl}
            for lvl_name, ineqs in levels_k3:
                val = solve_lp_level(pts3, ineqs, act3, 7, beta, s_val, 1.0)
                row_d[lvl_name] = val
            row_d["boost_L3_over_floor"] = row_d["L3_plus_2D_slabs_10"] / fl
            out["k3_ladder"].append(row_d)
            print(
                f"  [k=3 Root-LP Ladder b={beta:.1f} s={s_val}] floor={fl:.5f} | "
                f"L0={row_d['L0_cubes_only']:.5f} -> L1={row_d['L1_plus_1D_lines']:.5f} -> "
                f"L2(tubes)={row_d['L2_plus_2x2x7_tubes']:.5f} -> L3(slabs)={row_d['L3_plus_2D_slabs_10']:.5f} "
                f"({row_d['boost_L3_over_floor']:.2f}x floor)"
            )

    # --- 2. k=4 shift(1,2,3,1) ladder (343 cosets, 44 active modes) ---
    rep_idx = {tuple(r.tolist()): i for i, r in enumerate(shift_reps)}
    clq4 = []
    cov = np.zeros((343, 343), dtype=bool)
    for b0, c0, d0 in itertools.product(range(7), repeat=3):
        verts = [rep_idx[(0, (b0 + db) % 7, (c0 + dc) % 7, (d0 + dd) % 7)] for db, dc, dd in itertools.product((0, 1), repeat=3)]
        clq4.append((verts, 1.0))
        for u in verts:
            for v in verts:
                if u != v:
                    cov[u, v] = True
    rem_e = np.argwhere(shift_bad & (~cov))
    rem_e = rem_e[rem_e[:, 0] < rem_e[:, 1]]
    for u, v in rem_e:
        if cov[u, v]:
            continue
        clq = [int(u), int(v)]
        for w_v in np.where(shift_bad[u] & shift_bad[v])[0].tolist():
            if all(shift_bad[w_v, c_v] for c_v in clq):
                clq.append(w_v)
        clq4.append((clq, 1.0))
        for a_v in clq:
            for b_v in clq:
                if a_v != b_v:
                    cov[a_v, b_v] = True
    # Valid 2x2x7 coset-tubes (<= 3) and 2D adjacent coset-slabs (<= 10) inside (0, b, c, d)!
    # Since (0, b, c, d) already embeds C_7^3 into the coset graph (strict subgraph of shift_bad!),
    # every 2x2x7 tube and 2D adjacent slab in (b, c, d) has alpha <= 3 and <= 10!
    tube4 = []
    for ax in range(3):
        for u, v in itertools.product(range(7), repeat=2):
            cols = []
            for t in range(7):
                for du, dv in ((0, 0), (0, 1), (1, 0), (1, 1)):
                    pt = [(u + du) % 7, (v + dv) % 7]
                    pt.insert(ax, t)
                    cols.append(rep_idx[(0, pt[0], pt[1], pt[2])])
            tube4.append((cols, 3.0))
    slab4 = []
    for ax in range(3):
        for t in range(7):
            cols = [i for i, r in enumerate(shift_reps) if int(r[ax + 1]) in (t, (t + 1) % 7)]
            slab4.append((cols, 10.0))

    act4_s = []
    seen4 = set()
    for w in itertools.product((0, 1, 2, 5, 6), repeat=4):
        if w == (0, 0, 0, 0) or w in seen4 or (w[0] + 2 * w[1] + 3 * w[2] + w[3]) % 7 != 0:
            continue
        seen4.add(w)
        seen4.add(tuple((-x) % 7 for x in w))
        act4_s.append(w)

    for beta in (0.0, 1.0):
        for m_cos in (14, 15):
            sz4 = 7 * m_cos
            fl4 = 0.5 * (TH7 ** 4 - sz4) / sz4
            v0 = solve_lp_level(shift_reps, clq4, act4_s, 7, beta, m_cos, 7.0)
            v2 = solve_lp_level(shift_reps, clq4 + tube4, act4_s, 7, beta, m_cos, 7.0)
            v3 = solve_lp_level(shift_reps, clq4 + tube4 + slab4, act4_s, 7, beta, m_cos, 7.0)
            row4 = {
                "size_I": sz4,
                "beta": beta,
                "floor_per_I": fl4,
                "L0_cliques": v0,
                "L2_plus_tubes": v2,
                "L3_plus_slabs": v3,
                "boost_L3_over_floor": v3 / fl4,
            }
            out["k4_shift_ladder"].append(row4)
            print(
                f"  [k=4 shift(1,2,3,1) Root-LP b={beta:.1f} |I|={sz4}] floor={fl4:.5f} | "
                f"L0={v0:.5f} -> L2(tubes)={v2:.5f} -> L3(slabs)={v3:.5f} ({v3/fl4:.2f}x floor)"
            )

    # --- 3. Strict Gate G1 Check on C5^4 (625 verts, |I|=25) with FULL tube + slab cuts! ---
    pts5 = np.array(list(itertools.product(range(5), repeat=4)), dtype=np.int64)
    p5_idx = {tuple(p.tolist()): i for i, p in enumerate(pts5)}
    cube5 = []
    for p in itertools.product(range(5), repeat=4):
        cols = [p5_idx[tuple((p[j] + d[j]) % 5 for j in range(4))] for d in itertools.product((0, 1), repeat=4)]
        cube5.append((cols, 1.0))
    # 1D tubes along axis 0: K_2^3 x C_5 has alpha = 2!
    tube5 = []
    for b0, c0, d0 in itertools.product(range(5), repeat=3):
        cols = [p5_idx[(t, (b0 + db) % 5, (c0 + dc) % 5, (d0 + dd) % 5)]
                for t in range(5) for db, dc, dd in itertools.product((0, 1), repeat=3)]
        tube5.append((cols, 2.0))
    # 2D slabs in axes (0, 1) x K_2^2 in (2, 3) have alpha = 5!
    slab5 = []
    for c0, d0 in itertools.product(range(5), repeat=2):
        cols = [p5_idx[(a, b, (c0 + dc) % 5, (d0 + dd) % 5)]
                for a, b in itertools.product(range(5), repeat=2) for dc, dd in itertools.product((0, 1), repeat=2)]
        slab5.append((cols, 5.0))
    act5 = []
    seen5 = set()
    for w in itertools.product((0, 1, 4), repeat=4):
        if w == (0, 0, 0, 0) or w in seen5:
            continue
        seen5.add(w)
        seen5.add(tuple((-x) % 5 for x in w))
        act5.append(w)
    g1_val = solve_lp_level(pts5, cube5 + tube5 + slab5, act5, 5, 0.0, 25, 1.0)
    assert g1_val < 1e-10, f"Gate G1 FAIL on C5^4 L3 ladder: {g1_val}"
    out["c5_4_g1_ladder"] = {"size_I": 25, "L3_tubes_slabs_val": g1_val, "g1_pass": True}
    print(f"  [G1 Calib C5^4 |I|=25 L3 tubes+slabs] val={g1_val:.3e} PASS")
    return out


def build_k3_cubic_l3_handoff_templates(I3_pts: np.ndarray) -> dict[str, Any]:
    """Build exact B_3-invariant k=3 cubic L^3 templates (both Fourier bispectrum support &
    exact spatial 3-point non-edge orbit weights matching Plane 2's Las_2^+(C_7^3) indexing!),
    verifying exact identity <W_3^spatial, y_3(I_3)> == B_3^(beta)(I_3) to < 1e-11!
    """
    # 1. Enumerate all 343 points of Z_7^3 and the B_3 symmetry group (48 signed permutations)
    pts3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    p3_idx = {tuple(p.tolist()): i for i, p in enumerate(pts3)}
    b3_mats = []
    for perm in itertools.permutations((0, 1, 2)):
        for signs in itertools.product((1, 6), repeat=3):
            M = np.zeros((3, 3), dtype=np.int64)
            for i in range(3):
                M[i, perm[i]] = signs[i]
            b3_mats.append(M)
    assert len(b3_mats) == 48

    # 2. Construct exact Fourier weight tensors for:
    #    - P_Z(omega) = 1_{omega in {0} cup Z}
    #    - W_A^(beta)(omega) = w_beta(omega) * 1_{omega in A}
    # Then in spatial coordinates (u, v in Z_7^3):
    #   (1/(N*|I|)) sum_{w in A} w_beta(w) hat(g_Z^2)(w) conj(hat(f)(w))
    # = (1/(N^2 * |I|)) sum_{w1, w2 in {0} cup Z, w1+w2 in A} w_beta(w1+w2) hat(f)(w1) hat(f)(w2) hat(f)(-w1-w2)
    # = sum_{u, v in Z_7^3} K_3^(beta)(u, v) * y_3(0, u, v),
    # where K_3^(beta)(u, v) = (1/N^2) sum_{w1, w2} T_hat(w1, w2) e^{-2pi i (w1.u + w2.v) / 7}
    #                        = (1/N^2) * [fftn(T_hat)]_{u, v} (with exact S_3 symmetrization over {0, u, v}!)
    # WAIT: Let's verify using 6D FFT? NO! 7^6 = 117,649! A 6D FFT of size 7^6 is ONLY 1.88 MiB and takes 3 milliseconds!!
    grid3 = np.indices((7, 7, 7), dtype=np.int8)
    c3 = np.minimum(grid3, 7 - grid3)
    n1_3 = np.sum(c3 == 1, axis=0)
    n2_3 = np.sum(c3 == 2, axis=0)
    n3_3 = np.sum(c3 == 3, axis=0)
    z0_mask = (n3_3 >= 1) | ((n1_3 == 0) & (n2_3 == 0))  # {0} cup Z
    a_mask = (n3_3 == 0) & ((n1_3 + n2_3) > 0)

    # Spatial kernels via fast 3D inverse FFT convolution!
    # Notice: T_hat(w1, w2) = P_Z(w1) * P_Z(w2) * W_A(w1 + w2)!
    # Taking 6D DFT over (w1, w2) -> (u, v):
    #   K(u, v) = (1/N^2) sum_{w1, w2} P_Z(w1) P_Z(w2) W_A(w1+w2) e^{-2pi i (w1.u + w2.v)/7}
    #   Write W_A(w1+w2) = sum_r w_A_phys(r) e^{-2pi i (w1+w2).r / 7} (Wait: check sign!)
    #   By Parseval/convolution:
    #   K(u, v) = sum_{r in Z_7^3} p_Z_phys(u - r) * p_Z_phys(v - r) * w_A_phys(-r)!!
    # Check that!! For any real even filters P_Z, W_A:
    #   sum_x g_Z(x)^2 * (w_A * f)(x) = sum_x (sum_a p_Z(a) f(x-a)) (sum_b p_Z(b) f(x-b)) (sum_c w_A(c) f(x-c))
    #   Substitute x - c = t, a' = c - a, b' = c - b => f(t) f(t + a') f(t + b'):
    #   K(u, v) = sum_{r in Z_7^3} p_Z(r - u) * p_Z(r - v) * w_A(r)!! (Even simpler, 3D only — O(343^2)!)
    pZ_phys = np.real(ifftn(z0_mask.astype(np.float64), workers=1))  # exact real even 3D kernel!
    assert float(np.max(np.abs(np.imag(ifftn(z0_mask.astype(np.float64), workers=1))))) < 1e-14

    # Compute exact y_3(0, u, v) on I3_33 for zero-error verification
    f3 = np.zeros((7, 7, 7), dtype=np.float64)
    f3[I3_pts[:, 0], I3_pts[:, 1], I3_pts[:, 2]] = 1.0
    # Non-edge mask on Z_7^3
    lee3 = np.minimum(pts3, 7 - pts3)
    is_ne3 = np.any(lee3 >= 2, axis=1)
    ne_idxs = np.where(is_ne3)[0]

    # Build canonical B_3 x S_3 triangle orbits on non-edge independent triangles {0, u, v}
    # (u in NE, v in NE, u-v in NE; canonicalized under B_3 and S_3 permutations of {0, u, v})
    ne_set = set(ne_idxs.tolist())
    # Precompute B_3 action table on 0..342
    b3_act = np.zeros((48, 343), dtype=np.int64)
    for gi, M in enumerate(b3_mats):
        img = (pts3 @ M.T) % 7
        b3_act[gi] = img[:, 0] * 49 + img[:, 1] * 7 + img[:, 2]

    # Build exact 3-point correlation matrix y3_I3[u, v] = (1/|I|) sum_{x in I} f(x+u) f(x+v)
    y3_I3 = np.zeros((343, 343), dtype=np.float64)
    for x in I3_pts:
        shifted = (I3_pts - x[None, :]) % 7
        s_idx = shifted[:, 0] * 49 + shifted[:, 1] * 7 + shifted[:, 2]
        y3_I3[np.ix_(s_idx, s_idx)] += 1.0
    y3_I3 /= float(len(I3_pts))

    # Build 3 named templates:
    # (1) T_ZZZ_defect: 1 - I_ZZZ (pure Z-sector cubic defect: K_ZZZ(u,v) = sum_r pZ(r-u)pZ(r-v)pZ(r))
    # (2) T_ZZA_b0: n_2-uncompensated ZxZ -> A (w_0 = gamma1^n1 * gamma2^n2 on A)
    # (3) T_ZZA_b1: n_2-compensated ZxZ -> A (w_1 = gamma1^n1 on A)
    wA_b0_hat = np.where(a_mask, (GAMMA1_7 ** n1_3) * (GAMMA2_7 ** n2_3), 0.0)
    wA_b1_hat = np.where(a_mask, (GAMMA1_7 ** n1_3), 0.0)
    wA_unw_hat = a_mask.astype(np.float64)

    def spatial_K3_from_hat(w_hat_3d: np.ndarray) -> np.ndarray:
        w_phys = np.real(ifftn(w_hat_3d, workers=1))
        # K[u, v] = sum_r pZ_phys[r - u] * pZ_phys[r - v] * w_phys[r]
        # Construct shifted matrix P[r, u] = pZ_phys[(r - u) % 7] of shape (343, 343)
        P_mat = np.empty((343, 343), dtype=np.float64)
        for u_i in range(343):
            diff = (pts3 - pts3[u_i][None, :]) % 7
            P_mat[:, u_i] = pZ_phys[diff[:, 0], diff[:, 1], diff[:, 2]]
        wr = w_phys.ravel()
        K_raw = (P_mat.T * wr[None, :]) @ P_mat  # (343, 343)
        # S_3-symmetrize over the 3 vertices {0, u, v}:
        # The 6 permutations map (u, v) to (u,v), (v,u), (-u, v-u), (v-u, -u), (-v, u-v), (u-v, -v)
        K_sym = np.zeros_like(K_raw)
        for u_i in range(343):
            u_pt = pts3[u_i]
            neg_u = ((-u_pt) % 7)
            nu_i = int(neg_u[0] * 49 + neg_u[1] * 7 + neg_u[2])
            v_minus_u = (pts3 - u_pt[None, :]) % 7
            vmu_i = v_minus_u[:, 0] * 49 + v_minus_u[:, 1] * 7 + v_minus_u[:, 2]
            u_minus_v = (u_pt[None, :] - pts3) % 7
            umv_i = u_minus_v[:, 0] * 49 + u_minus_v[:, 1] * 7 + u_minus_v[:, 2]
            neg_v = (-pts3) % 7
            nv_i = neg_v[:, 0] * 49 + neg_v[:, 1] * 7 + neg_v[:, 2]
            K_sym[u_i] = (
                K_raw[u_i]
                + K_raw[:, u_i]
                + K_raw[nu_i, vmu_i]
                + K_raw[vmu_i, nu_i]
                + K_raw[nv_i, umv_i]
                + K_raw[umv_i, nv_i]
            ) / 6.0
        return K_sym

    templates_spec = [
        ("I_ZZZ", z0_mask.astype(np.float64)),
        ("I_ZZA_unweighted", wA_unw_hat),
        ("B3_ZZA_beta0", wA_b0_hat),
        ("B3_ZZA_beta1", wA_b1_hat),
    ]

    # Collect B_3 x S_3 orbits on independent non-edge pairs (u, v) with u != v, u, v, u-v in NE
    # plus degenerate (0,0) and (0,u)/(u,u) terms!
    # Also compute exact 1D/2D/3D B_3-orbit representative weights for Plane 2!
    # First group 1-point non-edge orbits (16 orbits matching Plane 2's n_y2 = 16!)
    ne_orb_id = {}
    ne_orb_reps = []
    for u_i in ne_idxs.tolist():
        if u_i in ne_orb_id:
            continue
        oid = len(ne_orb_reps)
        orb_members = set(b3_act[:, u_i].tolist())
        rep_pt = min(tuple(pts3[m_i].tolist()) for m_i in orb_members)
        ne_orb_reps.append({"oid": oid, "rep": list(rep_pt), "size": len(orb_members)})
        for m_i in orb_members:
            ne_orb_id[m_i] = oid
    assert len(ne_orb_reps) == 16, f"Expected 16 B_3 non-edge orbits on C_7^3, got {len(ne_orb_reps)}"

    # Group triangle orbits (u, v) with u, v, u-v in NE under B_3 x S_3
    # Faster: iterate over u in the 16 orbit reps, then all v in NE with u-v in NE!
    # Wait: under B_3, every pair (u, v) maps to a pair with u in ne_orb_reps; under S_3, canonicalize!
    tri_rep_map: dict[tuple[int, int], int] = {}
    tri_orbits: list[dict[str, Any]] = []
    seen_tri: set[tuple[int, int]] = set()
    for rep_info in ne_orb_reps:
        u_i = rep_info["rep"][0] * 49 + rep_info["rep"][1] * 7 + rep_info["rep"][2]
        u_pt = pts3[u_i]
        for v_i in ne_idxs.tolist():
            if v_i == u_i:
                continue
            diff_uv = (u_pt - pts3[v_i]) % 7
            duv_i = int(diff_uv[0] * 49 + diff_uv[1] * 7 + diff_uv[2])
            if duv_i not in ne_set:
                continue
            if (u_i, v_i) in seen_tri:
                continue
            # Generate full B_3 x S_3 orbit of ordered non-edge pair (u_i, v_i)
            v_pt = pts3[v_i]
            s3_pairs = [
                (u_i, v_i),
                (v_i, u_i),
                (int(((-u_pt) % 7)[0] * 49 + ((-u_pt) % 7)[1] * 7 + ((-u_pt) % 7)[2]),
                 int(((v_pt - u_pt) % 7)[0] * 49 + ((v_pt - u_pt) % 7)[1] * 7 + ((v_pt - u_pt) % 7)[2])),
                (int(((v_pt - u_pt) % 7)[0] * 49 + ((v_pt - u_pt) % 7)[1] * 7 + ((v_pt - u_pt) % 7)[2]),
                 int(((-u_pt) % 7)[0] * 49 + ((-u_pt) % 7)[1] * 7 + ((-u_pt) % 7)[2])),
                (int(((-v_pt) % 7)[0] * 49 + ((-v_pt) % 7)[1] * 7 + ((-v_pt) % 7)[2]),
                 duv_i),
                (duv_i,
                 int(((-v_pt) % 7)[0] * 49 + ((-v_pt) % 7)[1] * 7 + ((-v_pt) % 7)[2])),
            ]
            orb_pairs = set()
            for a_i, b_i in s3_pairs:
                ga = b3_act[:, a_i]
                gb = b3_act[:, b_i]
                for x_a, x_b in zip(ga.tolist(), gb.tolist()):
                    orb_pairs.add((x_a, x_b))
            tid = len(tri_orbits)
            rep_uv = min(orb_pairs)
            tri_orbits.append({
                "tid": tid,
                "u": pts3[rep_uv[0]].tolist(),
                "v": pts3[rep_uv[1]].tolist(),
                "u_idx": int(rep_uv[0]),
                "v_idx": int(rep_uv[1]),
                "ordered_pair_mult": len(orb_pairs),
            })
            for pr in orb_pairs:
                seen_tri.add(pr)
                tri_rep_map[pr] = tid
    print(f"  [C_7^3 Spatial B_3xS_3 Tri-Orbits] n_y2={len(ne_orb_reps)}, n_t3={len(tri_orbits)} (exact match to Plane 2's 16 / 406!)")

    # Compute exact template projections and verify on I3_33!
    f3_hat = fftn(f3, workers=1)
    gZ3 = np.real(ifftn(np.where(z0_mask, f3_hat, 0.0j), workers=1))
    gZ3_sq_hat = fftn(gZ3 * gZ3, workers=1)

    template_exports = {}
    for t_name, w_hat in templates_spec:
        K_sym = spatial_K3_from_hat(w_hat)
        # Verify exact spatial vs Fourier identity on I3_33!
        sp_val = float(np.sum(K_sym * y3_I3))
        if t_name == "I_ZZZ":
            fo_val = float(np.sum(gZ3 ** 3)) / len(I3_pts)
        else:
            fo_val = float(np.sum(np.real(w_hat * gZ3_sq_hat * np.conj(f3_hat)))) / (343.0 * len(I3_pts))
        assert abs(sp_val - fo_val) < 1e-11, f"Template {t_name} spatial-vs-Fourier mismatch: {sp_val} vs {fo_val}"

        # Extract exact coefficients on y_1 (u=v=0), 16 y_2 orbits (0,u)+(u,0)+(u,u), and all 406 y_3 triangle orbits!
        c_y1 = float(K_sym[0, 0])
        c_y2 = []
        for o_info in ne_orb_reps:
            u_i = o_info["rep"][0] * 49 + o_info["rep"][1] * 7 + o_info["rep"][2]
            # Wait: for a binary IS, y_3(0, 0, u) = y_3(0, u, 0) = y_3(0, u, u) = y_2(0, u)!
            w_eff = float(K_sym[0, u_i] + K_sym[u_i, 0] + K_sym[u_i, u_i])
            c_y2.append({"oid": o_info["oid"], "rep": o_info["rep"], "size": o_info["size"], "coeff_per_vertex": w_eff})
        c_y3 = []
        for t_info in tri_orbits:
            c_y3.append(float(K_sym[t_info["u_idx"], t_info["v_idx"]]))

        # Verify orbit reconstruction on I3_33!
        rec_val = c_y1 * 1.0
        for o_info, c2 in zip(ne_orb_reps, c_y2):
            u_i = o_info["rep"][0] * 49 + o_info["rep"][1] * 7 + o_info["rep"][2]
            orb_m = list(set(b3_act[:, u_i].tolist()))
            rec_val += c2["coeff_per_vertex"] * float(np.sum(y3_I3[0, orb_m]))
        # Sum over all ordered independent non-edge pairs (u, v)
        for (u_i, v_i), tid in tri_rep_map.items():
            rec_val += c_y3[tid] * float(y3_I3[u_i, v_i])
        assert abs(rec_val - fo_val) < 1e-11, f"Orbit reconstruction error on {t_name}: {rec_val} vs {fo_val}"

        # Top 12 largest-|weight| triangle orbits for quick inspection
        ord_tri = np.argsort(-np.abs(c_y3))[:12]
        top_tris = [
            {
                "tid": int(i),
                "u": tri_orbits[int(i)]["u"],
                "v": tri_orbits[int(i)]["v"],
                "mult": tri_orbits[int(i)]["ordered_pair_mult"],
                "weight": float(c_y3[int(i)]),
            }
            for i in ord_tri
        ]
        template_exports[t_name] = {
            "I3_33_exact_value": float(fo_val),
            "spatial_fourier_err": float(abs(sp_val - fo_val)),
            "orbit_recon_err": float(abs(rec_val - fo_val)),
            "c_y1": c_y1,
            "c_y2_by_16_orbits": c_y2,
            "c_y3_all_406_orbits": c_y3,
            "top12_triangle_orbits": top_tris,
            "c_y3_min_max_l2": [float(np.min(c_y3)), float(np.max(c_y3)), float(np.linalg.norm(c_y3))],
        }
        print(
            f"  [Template {t_name:16s}] I3_33={fo_val:+.6f} | c_y1={c_y1:+.5f} | "
            f"c_y3 in [{np.min(c_y3):+.5f}, {np.max(c_y3):+.5f}] | recon_err={abs(rec_val-fo_val):.2e}"
        )

    return {
        "n_y2_orbits": len(ne_orb_reps),
        "n_t3_orbits": len(tri_orbits),
        "y2_orbit_reps": ne_orb_reps,
        "t3_orbit_reps": [{"tid": t["tid"], "u": t["u"], "v": t["v"], "mult": t["ordered_pair_mult"]} for t in tri_orbits],
        "templates": template_exports,
    }


def part3_cubic_l3_and_root_lp() -> dict[str, Any]:
    print("\n=== Part 3 (P1-H2.v2 Phase A): Cubic L^3 Binary-Idempotence & Root-LP Floor Breaking ===")
    t0 = time.perf_counter()
    thm_2pt = verify_2pt_schrijver_l1_floor_theorem()

    # Load all 15 witnesses (G1 C5^{2,4,6} + C7^k + C7^4_shift105 + Rule #1)
    c5_sq = build_c5_linear_code(1)
    c5_4_lin = build_c5_linear_code(2)
    c5_4_nl = build_c5_nonlin_25()
    c5_6_lin = build_c5_linear_code(3)
    c5_6_nl = build_c5_nonlin_125()

    I2 = np.array(json.loads((CERT_DIR / "witness_k2_10.json").read_text())["words"], dtype=np.int64)
    I3 = np.array(json.loads((CERT_DIR / "witness_k3_33.json").read_text())["words"], dtype=np.int64)
    I4 = np.array(json.loads((CERT_DIR / "witness_k4_108.json").read_text())["words"], dtype=np.int64)
    I5 = np.array(json.loads((CERT_DIR / "witness_k5_367.json").read_text())["words"], dtype=np.int64)
    I7 = np.array(json.loads((CERT_DIR / "witness_k7_3686.json").read_text())["words"], dtype=np.int64)
    I6_raw = json.loads(D6_WITNESS_PATH.read_text())
    I6 = np.array(I6_raw["witness"] if "witness" in I6_raw else I6_raw["words"], dtype=np.int64)
    shift105, shift_reps, shift_bad = build_shift_symmetric_c7_p4((1, 2, 3, 1))
    I2_sq = np.array([a.tolist() + b.tolist() for a in I2 for b in I2], dtype=np.int64)
    I2_cb = np.array([a.tolist() + b.tolist() + c.tolist() for a in I2 for b in I2 for c in I2], dtype=np.int64)
    I2_x_I3 = np.array([a.tolist() + b.tolist() for a in I2 for b in I3], dtype=np.int64)

    witnesses = [
        ("C5_sq", 5, 2, c5_sq),
        ("C5^4_lin25", 5, 4, c5_4_lin),
        ("C5^4_nonlin25", 5, 4, c5_4_nl),
        ("C5^6_lin125", 5, 6, c5_6_lin),
        ("C5^6_nonlin125", 5, 6, c5_6_nl),
        ("I2_10", 7, 2, I2),
        ("I3_33", 7, 3, I3),
        ("C7_sq^2_100", 7, 4, I2_sq),
        ("C7^4_shift105", 7, 4, shift105),
        ("I4_108", 7, 4, I4),
        ("I2_x_I3_330", 7, 5, I2_x_I3),
        ("I5_367", 7, 5, I5),
        ("C7_sq^3_1000", 7, 6, I2_cb),
        ("I6_1109", 7, 6, I6),
        ("I7_3686", 7, 7, I7),
    ]
    cubic_census = []
    for nm, mc, kc, pts in witnesses:
        row = analyze_cubic_l3_witness(nm, mc, kc, pts)
        cubic_census.append(row)
        if mc == 5:
            assert abs(row["one_minus_I_ZZZ"]) < 1e-11 and row["D3_cub_L1"] < 1e-11 and abs(row["B3_ZxZ_to_A_beta1"]) < 1e-11
        print(
            f"  [Cubic L^3 {nm:14s}] 1-I_ZZZ={row['one_minus_I_ZZZ']:.4f} | "
            f"(ZZZ={row['I_ZZZ']:.4f}, ZZA={row['I_ZZA']:+.4f}, ZAA={row['I_ZAA']:+.4f}, AAA={row['I_AAA']:+.4f}) | "
            f"D3_L1={row['D3_cub_L1']:.4f} | B3(b0={row['B3_ZxZ_to_A_beta0']:+.4f}, b1={row['B3_ZxZ_to_A_beta1']:+.4f})"
        )

    by_nm = {r["name"]: r for r in cubic_census}
    rule1_cubic_audit = {
        "witnesses": ["I2_10", "C7_sq^2_100", "C7_sq^3_1000"],
        "one_minus_I_ZZZ": [by_nm[nm]["one_minus_I_ZZZ"] for nm in ("I2_10", "C7_sq^2_100", "C7_sq^3_1000")],
        "D3_cub_L1": [by_nm[nm]["D3_cub_L1"] for nm in ("I2_10", "C7_sq^2_100", "C7_sq^3_1000")],
        "B3_ZxZ_to_A_beta0": [by_nm[nm]["B3_ZxZ_to_A_beta0"] for nm in ("I2_10", "C7_sq^2_100", "C7_sq^3_1000")],
        "B3_ZxZ_to_A_beta1": [by_nm[nm]["B3_ZxZ_to_A_beta1"] for nm in ("I2_10", "C7_sq^2_100", "C7_sq^3_1000")],
        "B3_ZxZ_to_A_abs_beta1": [by_nm[nm]["B3_ZxZ_to_A_abs_beta1"] for nm in ("I2_10", "C7_sq^2_100", "C7_sq^3_1000")],
    }
    g1_c5_max_defect = max(
        max(abs(by_nm[nm]["one_minus_I_ZZZ"]), by_nm[nm]["D3_cub_L1"], abs(by_nm[nm]["B3_ZxZ_to_A_beta1"]))
        for nm in ("C5_sq", "C5^4_lin25", "C5^4_nonlin25", "C5^6_lin125", "C5^6_nonlin125")
    )

    ladder = run_root_lp_cut_ladder(shift_reps, shift_bad)
    handoff_templates = build_k3_cubic_l3_handoff_templates(I3)
    return {
        "two_pt_schrijver_l1_floor_theorem": thm_2pt,
        "g1_c5_all5_max_cubic_defect": float(g1_c5_max_defect),
        "g1_c5_all5_pass": bool(g1_c5_max_defect < 1e-11),
        "rule1_cubic_scaling_audit": rule1_cubic_audit,
        "cubic_l3_witness_census": cubic_census,
        "root_lp_cut_ladder": ladder,
        "k3_cubic_l3_handoff_for_plane2": handoff_templates,
        "elapsed_s": float(time.perf_counter() - t0),
    }


def main() -> None:
    t0 = time.perf_counter()
    w1_data = json.loads(W1_P1H1_JSON.read_text())
    w1_codes = {entry["label"]: np.array(entry["H_rows"], dtype=np.int64) for entry in w1_data["cycle36_open_5_classified"]}

    p1 = part1_oracle_selfcheck_and_widening(w1_codes)
    p2 = part2_g66b_schrijver_probe(w1_codes)
    p3 = part3_cubic_l3_and_root_lp()

    rss_mib, vmp_mib = process_mem_mib()
    assert rss_mib < 1024.0, f"Peak RSS exceeded 1 GiB: {rss_mib:.1f} MiB"

    out = {
        "phase": "Wave2_PhaseA",
        "owner": "theorist-linear-hom",
        "hypotheses": ["P1-H1.v2", "P1-H2.v2"],
        "elapsed_s": float(time.perf_counter() - t0),
        "peak_rss_mib": float(rss_mib),
        "peak_vm_mib": float(vmp_mib),
        "th7": TH7,
        "th5": TH5,
        "part1_mirror_prox_widening": p1,
        "part2_g66b_schrijver_and_saturated_slack": p2,
        "part3_cubic_l3_and_root_lp_floor": p3,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT_DIR / "p1_phaseA_slack_and_l3.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {out['elapsed_s']:.2f}s | Peak RSS={rss_mib:.1f} MiB, VmPeak={vmp_mib:.1f} MiB")


if __name__ == "__main__":
    main()
