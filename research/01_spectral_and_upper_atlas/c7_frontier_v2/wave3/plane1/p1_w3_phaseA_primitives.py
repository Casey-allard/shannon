#!/home/callard/shannon/.venv/bin/python
"""Plane 1 — Wave 3 Phase A Shared Primitives & Handoff (`P1-H1.v3`, `P1-H2.v3`, & Open Multi-Box `(5,3)`):
100% FIXED-ITERATION DETERMINISTIC (ZERO wall-clock time_cap / time_limit stopping anywhere!).

1. `P1-H1.v3` Phase A (Closing kappa in (0.25, 1/3] Linear Gap):
   - Exact empirical 2q-th unweighted adjacency moments (2q = 2, 4, 6, 8, 10, 12) via exact slice-streaming
     Radix-7 FFT across high-d* connected codes in kappa in [0.25, 1/3]: (10,3), (11,3), (12,4), (13,4),
     plus Lovasz-saturated RandAF_dense_n12_m3_2 and a planted-subcode control (U_{8,2} embedded in (12,3))
     to quantify exact G28(a) off-diagonal excess rho_{2q}(U) = M_{2q} / ((2q-1)!! M_2^q) & subcode quotienting!
   - Direct test of uniform (subspace-oblivious) vs code-adaptive low-weight (wt <= 7, k_ne = 1) G66(b)
     non-edge damping against G66(a) collective bulk negative cosets at beta > C0_7 (honoring Thm S24/S26).
2. `P1-H2.v3` Phase A (Exact 343-Coset Shift Quotient C_7^4 / <(1,2,3,1)> Z_Gal Basis & Quartic/Cubic SOS Handoff):
   - Constructs exact 343-vertex shift quotient G_s = C_7^4 / <(1,2,3,1)> (deg=80, |NE|=262, alpha=15 <-> C7^4_shift(105),
     Schrijver/Lovasz-tight theta'(G_s) = theta(G_s) = TH7^4 / 7 = 17.30745617 via gen8 Thm S27(b)!).
   - Computes exact linear B_4-stabilizer (order 4: {I, -I, tau_03, -tau_03} -> 68 y_2 orbits, 95 char orbits,
     exact real center-of-mass phase gauge for S19-3), compares with higher-symmetry shifts s=(1,1,2,2) (order 8),
     and constructs exact C_5^4 shift-quotient Gate G1 calibrations: C_5^4 / <(1,2,1,2)> (C5^4_lin25) &
     C_5^4 / <(0,0,1,2)> (C5^4_nonlin25) where alpha = theta = Las_2^+ = 5.0 and all Z_Gal SOS cuts == 0.000000!
   - Exports exact 44 active pairs A_s, 254 Z_s / Z_Gal,s masks, 68 y_2-orbit coefficients, and exact
     QUARTIC binary-idempotence SOS functionals Q_idem = (1/|I|) sum (g_Z(1-g_Z))^2 = Q_idem_Z + Q_spill_A^(unw)
     and n_2-compensated Q_spill_A^(beta=1) + cubic (1-I_ZZZ, B3_ZZA_beta1, D3_cub_L1) for @theorist-multicopy-sdp!
3. Preserved Open Path — Shift-Coupled Multi-Box `(5,3)` Overlap Diagnostic (strictly outside single-box MS-W1-5):
   - Tests simultaneous r-projection averaged box kernel W_r(x) = (1/r) sum_{t=1}^r d_3(pi_t(x)) (r = 2, 5, 10
     coordinate projections + complementary linear pair with K_1 cap K_2 = {0}), calibrated to exact G1 = TH5^2 = 5.0
     on C_5^4 (all 6 (4,2) projections), plus exact 2-origin overlapping-box load max_{J} 0.5*(w_0(J)+w_v(J))!

Run standalone:
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error \
  p1_w3_phaseA_primitives.py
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
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np
from scipy.fft import fftn, ifftn
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import lil_matrix

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane1")
W1_P1H1_JSON = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane1/p1_h1_results.json")
CERT_DIR = Path("/home/callard/shannon/external/c7_proof_bundle/certificates")

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C0_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z1_7 = 1.0 + 2.0 * C0_7
COS7 = np.cos(2.0 * math.pi * np.arange(7) / 7.0)
EXP7 = np.exp(-2j * math.pi * np.arange(7) / 7.0)
TILDE_G7 = np.array([1.0 + 2.0 * C0_7 * COS7[k] for k in range(7)], dtype=np.float64) / Z1_7
TILDE_G7[3] = 0.0
TILDE_G7[4] = 0.0
GAMMA1_7 = float(TILDE_G7[1])
GAMMA2_7 = float(TILDE_G7[2])

TH5 = math.sqrt(5.0)
C0_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
Z1_5 = 1.0 + 2.0 * C0_5
COS5 = np.cos(2.0 * math.pi * np.arange(5) / 5.0)
TILDE_G5 = np.array([1.0 + 2.0 * C0_5 * COS5[k] for k in range(5)], dtype=np.float64) / Z1_5
TILDE_G5[2] = 0.0
TILDE_G5[3] = 0.0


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
# Self-Contained F_7 Linear Algebra & Exact Slice-Streaming Radix-7 FFT
# ---------------------------------------------------------------------------

def fp_rank(M: np.ndarray, p: int = 7) -> int:
    A = (M.copy() % p).astype(np.int64)
    m, n = A.shape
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
        r += 1
    return r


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
    return np.vstack(chunks)


def enumerate_kne1_nonedges_mitm(H: np.ndarray, max_wt: int = 7) -> tuple[np.ndarray, np.ndarray]:
    """Exact enumeration of k_ne = 1 non-edges v in ker(H) (exactly ONE coord in {2,3,4,5},
    all others in {0,1,6}) with Hamming weight <= max_wt! Returns (C_ne, E_ne) canonicalized mod +-."""
    m, n = H.shape
    B, free_cols = fp_nullspace_and_pivots(H, 7)
    dim = B.shape[0]
    pows = 7 ** np.arange(m, dtype=np.int64)
    # Build table of all {0, 1, 6}^{n-1} with weight <= max_wt - 1? For n <= 13, use MITM per special coord!
    # Even simpler & exact for n <= 13: split n into nL, nR; for each special coord j_sp in 0..n-1,
    # set x[j_sp] in {2, 3} (canonical half since -2=5, -3=4!) and run MITM on remaining n-1 coords in {0,1,6}!
    nL = n // 2
    nR = n - nL
    HL, HR = H[:, :nL], H[:, nL:]
    L_edge = np.array(list(itertools.product((0, 1, 6), repeat=nL)), dtype=np.int64)
    R_edge = np.array(list(itertools.product((0, 1, 6), repeat=nR)), dtype=np.int64)
    L_wt = np.sum(L_edge != 0, axis=1)
    R_wt = np.sum(R_edge != 0, axis=1)
    synL = (L_edge @ HL.T) % 7
    synR = (R_edge @ HR.T) % 7
    keyR = ((-synR) % 7) @ pows
    buckets_R: dict[int, list[int]] = defaultdict(list)
    for j, k in enumerate(keyR.tolist()):
        buckets_R[k].append(j)
    keyL = ((-synL) % 7) @ pows
    buckets_L: dict[int, list[int]] = defaultdict(list)
    for i, k in enumerate(keyL.tolist()):
        buckets_L[k].append(i)

    found = []
    # Case 1: special coord in left half (0..nL-1)
    for j_sp in range(nL):
        mask0 = L_edge[:, j_sp] == 0
        L_base = L_edge[mask0]
        Lb_wt = L_wt[mask0]
        syn_base = synL[mask0]
        h_col = H[:, j_sp]
        for val_sp in (2, 3):
            syn_tot = (syn_base + val_sp * h_col[None, :]) % 7
            k_tot = syn_tot @ pows
            for idx_l, kl in enumerate(k_tot.tolist()):
                r_idxs = buckets_R.get(kl)
                if r_idxs is None:
                    continue
                wl = int(Lb_wt[idx_l]) + 1
                for ri in r_idxs:
                    if wl + int(R_wt[ri]) <= max_wt:
                        vec = np.concatenate([L_base[idx_l], R_edge[ri]])
                        vec[j_sp] = val_sp
                        found.append(vec)
    # Case 2: special coord in right half (nL..n-1)
    for j_sp_r in range(nR):
        mask0 = R_edge[:, j_sp_r] == 0
        R_base = R_edge[mask0]
        Rb_wt = R_wt[mask0]
        syn_base = synR[mask0]
        h_col = H[:, nL + j_sp_r]
        for val_sp in (2, 3):
            syn_tot = (syn_base + val_sp * h_col[None, :]) % 7
            k_tot = syn_tot @ pows
            for idx_r, kr in enumerate(k_tot.tolist()):
                l_idxs = buckets_L.get(kr)
                if l_idxs is None:
                    continue
                wr = int(Rb_wt[idx_r]) + 1
                for li in l_idxs:
                    if wr + int(L_wt[li]) <= max_wt:
                        vec = np.concatenate([L_edge[li], R_base[idx_r]])
                        vec[nL + j_sp_r] = val_sp
                        found.append(vec)
    if not found:
        return np.zeros((0, dim), dtype=np.int64), np.zeros((0, n), dtype=np.int64)
    E_ne = np.unique(np.array(found, dtype=np.int64), axis=0)
    assert np.all((E_ne @ H.T) % 7 == 0)
    C_ne = E_ne[:, free_cols] % 7
    # Canonicalize mod +-
    seen = set()
    c_out, e_out = [], []
    for c_r, e_r in zip(C_ne, E_ne):
        ct = tuple(c_r.tolist())
        if ct in seen:
            continue
        seen.add(ct)
        seen.add(tuple(((-c_r) % 7).tolist()))
        c_out.append(c_r)
        e_out.append(e_r)
    return np.array(c_out, dtype=np.int64), np.array(e_out, dtype=np.int64)


def extract_edge_pairs(H: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    B, free_cols = fp_nullspace_and_pivots(H, 7)
    dim = B.shape[0]
    E_pts = enumerate_edges_mitm(H, 7)
    e_to_c = E_pts[:, free_cols] % 7
    seen = {tuple([0] * dim)}
    c_list, e_list = [], []
    for c_row, e_row in zip(e_to_c, E_pts):
        ct = tuple(c_row.tolist())
        if ct in seen:
            continue
        seen.add(ct)
        seen.add(tuple(((-c_row) % 7).tolist()))
        c_list.append(c_row)
        e_list.append(e_row)
    C_mat = np.array(c_list, dtype=np.int64) if c_list else np.zeros((0, dim), dtype=np.int64)
    E_mat = np.array(e_list, dtype=np.int64) if e_list else np.zeros((0, H.shape[1]), dtype=np.int64)
    return C_mat, E_mat, np.sum(E_mat != 0, axis=1).astype(np.int64), B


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


def exact_radix7_fft_moments_and_min(
    dim: int,
    C_mat: np.ndarray,
    d_vals: np.ndarray,
    d0: float = 0.0,
    compute_moments: bool = False,
    inner_dim_cap: int = 6,
) -> dict[str, Any]:
    """Exact slice-streaming evaluation of d_hat(chi) across ALL 7^dim characters,
    optionally computing exact non-DC moments M_{2q} (2q = 2, 4, 6, 8, 10, 12)!
    """
    b = min(dim, inner_dim_cap)
    s = dim - b
    N_in = 7 ** b
    shape_b = (7,) * b
    pow_b = 7 ** np.arange(b - 1, -1, -1, dtype=np.int64)
    C_out = C_mat[:, :s] if s > 0 else np.zeros((len(C_mat), 0), dtype=np.int64)
    C_in = C_mat[:, s:]
    idx_pos = (C_in @ pow_b).astype(np.int64)
    idx_neg = (((-C_in) % 7) @ pow_b).astype(np.int64)
    outer_reps = _half_outer_tuples(s)
    buf = np.empty(N_in, dtype=np.complex128)

    min_val = float("inf")
    min_non_dc = float("inf")
    argmin_chi: np.ndarray | None = None
    max_imag_err = 0.0
    dc_val = 0.0
    n_neg_chars = 0
    mom_sums = {q2: 0.0 for q2 in (2, 4, 6, 8, 10, 12)}

    for rep_idx in range(len(outer_reps)):
        chi_out = outer_reps[rep_idx]
        mult_sym = 1 if rep_idx == 0 else 2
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
            chi_in = np.array(np.unravel_index(sl_min_idx, shape_b), dtype=np.int64)
            argmin_chi = np.concatenate([chi_out, chi_in]) if s > 0 else chi_in

        if rep_idx == 0:
            m_nd = float(np.min(re[1:]))
        else:
            m_nd = sl_min_val
        if m_nd < min_non_dc:
            min_non_dc = m_nd

        n_neg_chars += mult_sym * int(np.sum(re < -1e-9))

        if compute_moments:
            # Exclude DC (chi = 0) cleanly!
            arr = re[1:] if rep_idx == 0 else re
            # Scale by max(1, |dc_val|) to prevent float64 overflow in 12th power!
            sc = max(1.0, abs(dc_val))
            u = arr / sc
            u2 = u * u
            u4 = u2 * u2
            u6 = u4 * u2
            mom_sums[2] += mult_sym * float(np.sum(u2))
            mom_sums[4] += mult_sym * float(np.sum(u4))
            mom_sums[6] += mult_sym * float(np.sum(u6))
            mom_sums[8] += mult_sym * float(np.sum(u4 * u4))
            mom_sums[10] += mult_sym * float(np.sum(u6 * u4))
            mom_sums[12] += mult_sym * float(np.sum(u6 * u6))

    assert max_imag_err < 1e-7 and argmin_chi is not None
    direct_dc = float(d0 + 2.0 * np.sum(d_vals))
    direct_min = float(d0 + 2.0 * np.sum(d_vals * COS7[(C_mat @ argmin_chi) % 7])) if len(d_vals) > 0 else float(d0)
    assert abs(dc_val - direct_dc) < 1e-7 * max(1.0, abs(direct_dc))
    assert abs(min_val - direct_min) < 1e-7 * max(1.0, abs(direct_min))

    res: dict[str, Any] = {
        "dc_val": direct_dc,
        "min_val": direct_min,
        "min_non_dc": float(min_non_dc),
        "n_neg_chars": int(n_neg_chars),
        "max_imag_err": float(max_imag_err),
    }
    if compute_moments:
        N_tot = float(7 ** dim)
        sc = max(1.0, abs(direct_dc))
        m_dict = {}
        for q2 in (2, 4, 6, 8, 10, 12):
            # True M_{2q} = (1 / 7^dim) * sum_{chi != 0} lam_chi^{2q}
            # Store log_val and (7^dim * M_{2q})^{1/(2q)} directly to avoid float64 overflow!
            raw_norm_sum = mom_sums[q2]
            root_lam = sc * (raw_norm_sum ** (1.0 / q2)) if raw_norm_sum > 0 else 0.0
            m_dict[q2] = {"sum_scaled": raw_norm_sum, "l2q_norm_bound": float(root_lam)}
        res["moments_2q"] = m_dict
    return res


# ---------------------------------------------------------------------------
# PART 1 (`P1-H1.v3` Phase A): kappa in (0.25, 1/3] Moments, G28(a), & G66(b) Bulk Test
# ---------------------------------------------------------------------------

def sample_connected_high_dstar(n: int, m: int, min_dstar: int, seed: int, require_af: bool = False) -> np.ndarray:
    rng = np.random.default_rng(seed)
    c_all = np.array(list(itertools.product(range(7), repeat=m)), dtype=np.int64)[1:]
    for _ in range(15000):
        H = rng.integers(0, 7, size=(m, n), dtype=np.int64)
        H[:, :m] = np.eye(m, dtype=np.int64)
        # Ensure no zero column
        if not np.all(np.any(H != 0, axis=0)):
            continue
        dw = (c_all @ H) % 7
        dstar = int(np.min(np.sum(dw != 0, axis=1)))
        if dstar < min_dstar:
            continue
        if require_af and not bool(np.all(np.any((dw == 3) | (dw == 4), axis=1))):
            continue
        # Quick matroid connectivity check via RREF bipartite BFS (H is already in RREF [I_m | P]!)
        P = H[:, m:]
        adj_g: list[list[int]] = [[] for _ in range(n)]
        for i in range(m):
            for j in range(n - m):
                if P[i, j] != 0:
                    adj_g[i].append(m + j)
                    adj_g[m + j].append(i)
        vis = [False] * n
        stk = [0]
        vis[0] = True
        while stk:
            u = stk.pop()
            for v in adj_g[u]:
                if not vis[v]:
                    vis[v] = True
                    stk.append(v)
        if all(vis):
            return H
    raise RuntimeError(f"Could not sample connected ({n},{m}) d*>={min_dstar}")


def part1_p1h1_v3_phaseA() -> dict[str, Any]:
    print("=== Part 1 (P1-H1.v3 Phase A): Exact 2q=2..12 Moments (G28(a)) & Low-Weight G66(b) Bulk Damping ===")
    t0 = time.perf_counter()
    w1_data = json.loads(W1_P1H1_JSON.read_text())
    w1_map = {e["label"]: np.array(e["H_rows"], dtype=np.int64) for e in w1_data["cycle36_open_5_classified"]}

    # Build deterministic kappa in [0.25, 1/3] test suite + planted-subcode U_{8,2} control!
    H_10_3 = sample_connected_high_dstar(10, 3, min_dstar=6, seed=3103, require_af=True)
    H_11_3 = sample_connected_high_dstar(11, 3, min_dstar=6, seed=3113, require_af=True)
    H_12_4 = sample_connected_high_dstar(12, 4, min_dstar=7, seed=3124, require_af=False)
    H_13_4 = sample_connected_high_dstar(13, 4, min_dstar=7, seed=3134, require_af=False)
    H_m3_2 = w1_map["RandAF_dense_n12_m3_2"]

    # Planted-subcode control: embed a (4, 1) parity check [1,1,1,2] + (8,2) block inside a (12, 3) code
    # (block-decomposable subcode structure to contrast G28(a) off-diagonal excess rho_{12}!)
    H_planted = np.array([
        [1, 0, 2, 4, 1, 2, 4, 5, 0, 0, 0, 0],
        [0, 1, 5, 2, 4, 1, 0, 4, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 2],
    ], dtype=np.int64)
    assert fp_rank(H_planted, 7) == 3

    suite = [
        ("AF_10_3_k0300", H_10_3),
        ("AF_11_3_k0273", H_11_3),
        ("HD_12_4_k0333", H_12_4),
        ("HD_13_4_k0308", H_13_4),
        ("Sat_n12_m3_2_k0250", H_m3_2),
        ("Planted_U82x41_k0250", H_planted),
    ]

    moment_audit = []
    bulk_damping_audit = []

    for nm, H in suite:
        m, n = H.shape
        dim = n - m
        C_e, E_e, w_e, B = extract_edge_pairs(H)
        K = len(C_e)
        deg_U = 2 * K
        # 1. Exact unweighted adjacency moments 2q = 2, 4, 6, 8, 10, 12 across ALL 7^dim chars!
        sw_A = exact_radix7_fft_moments_and_min(dim, C_e, np.ones(K, dtype=np.float64), d0=0.0, compute_moments=True)
        # Verify exact Parseval: M_2 * 7^dim == (7^dim - 1)*... wait: sum_{all chi} lam_chi^2 = 7^dim * deg_U!
        # So sum_{chi != 0} lam_chi^2 = 7^dim * deg_U - deg_U^2!
        expected_s2 = (7.0 ** dim) * deg_U - float(deg_U ** 2)
        sc_A = max(1.0, float(deg_U))
        got_s2 = sw_A["moments_2q"][2]["sum_scaled"] * (sc_A ** 2)
        assert abs(got_s2 - expected_s2) / max(1.0, expected_s2) < 1e-8
        M2_val = got_s2 / (7.0 ** dim)

        # Compute exact rho_{2q} = M_{2q} / ((2q-1)!! * M_2^q) AND exact certified direct-shift bound!
        # Since min_{chi != 0} lam_chi >= -(sum_{chi != 0} lam_chi^{2q})^{1/(2q)} = -l2q_norm_bound:
        #   Hoffman bound using L_{2q} proxy: alpha <= 7^dim / (1 + deg_U / l2q_norm_bound)!
        m_summary = {}
        for q2 in (2, 4, 6, 8, 10, 12):
            l2q = sw_A["moments_2q"][q2]["l2q_norm_bound"]
            # (M_{2q})^{1/(2q)} = l2q / 7^{dim/(2q)}
            m2q_root = l2q / ((7.0 ** dim) ** (1.0 / q2))
            wick = 1.0
            for odd_k in range(1, q2, 2):
                wick *= odd_k
            gauss_root = (wick ** (1.0 / q2)) * math.sqrt(M2_val)
            rho_root = m2q_root / gauss_root if gauss_root > 0 else 0.0
            cert_rate_2q = ((7.0 ** dim) / (1.0 + deg_U / l2q)) ** (1.0 / n) if l2q > 0 else TH7
            m_summary[str(q2)] = {
                "l2q_norm_bound": float(l2q),
                "rho_2q_root_excess": float(rho_root),
                "rho_2q_full_excess": float(rho_root ** q2),
                "cert_direct_2q_rate_ub": float(cert_rate_2q),
            }
        exact_hoff_rate = ((7.0 ** dim) / (1.0 + deg_U / abs(sw_A["min_non_dc"]))) ** (1.0 / n)
        c_all = np.array(list(itertools.product(range(7), repeat=m)), dtype=np.int64)[1:]
        dw_all = (c_all @ H) % 7
        dstar = int(np.min(np.sum(dw_all != 0, axis=1)))
        n_active_dual = int(np.sum(~np.any((dw_all == 3) | (dw_all == 4), axis=1)))
        row_m = {
            "name": nm,
            "n": n,
            "m": m,
            "dim_U": dim,
            "kappa": float(m / n),
            "dstar": dstar,
            "active_free": bool(n_active_dual == 0),
            "n_active_dual": n_active_dual,
            "K": K,
            "deg_U": deg_U,
            "exact_lam_min_A": float(sw_A["min_non_dc"]),
            "exact_w2_19_hoffman_rate": float(exact_hoff_rate),
            "moments": m_summary,
        }
        moment_audit.append(row_m)
        print(
            f"  [Moments {nm:20s}] k={m/n:.3f} d*={dstar} deg={deg_U:4d} | Hoff={exact_hoff_rate:.5f} | "
            f"rho_root(2q=4,8,12)=({m_summary['4']['rho_2q_root_excess']:.3f}, {m_summary['8']['rho_2q_root_excess']:.3f}, {m_summary['12']['rho_2q_root_excess']:.3f}) | "
            f"2q=12_UB={m_summary['12']['cert_direct_2q_rate_ub']:.5f}"
        )

        # 2. Low-weight (k_ne = 1, wt <= 7) G66(b) uniform vs bulk negative cosets test on n <= 12 codes (fast MITM!)
        if n <= 12 and nm != "Planted_U82x41_k0250":
            C_ne1, E_ne1 = enumerate_kne1_nonedges_mitm(H, max_wt=7)
            # Check G66(a) bulk negative cosets at beta = 0.58 > C0_7 = 0.554958
            beta_test = 0.58
            d_beta = beta_test ** w_e
            sw_b0 = exact_radix7_fft_moments_and_min(dim, C_e, d_beta, d0=1.0, compute_moments=False)
            # Baseline beta=0.58 sound-rescaled rate (eta=0)
            dc_b0_s = 1.0 + 2.0 * float(np.sum(d_beta / (1.0 - sw_b0["min_val"] + 1e-10))) if sw_b0["min_val"] < 0 else sw_b0["dc_val"]
            rt_b0 = ((7.0 ** dim) / dc_b0_s) ** (1.0 / n)
            # Test uniform negative damping b(v) = -eta * beta^{wt-1} on k_ne=1, wt <= 7 non-edges!
            best_unif_min = sw_b0["min_val"]
            best_unif_eta = 0.0
            best_unif_rate = rt_b0
            if len(C_ne1) > 0:
                wt_ne1 = np.sum(E_ne1 != 0, axis=1)
                C_comb = np.vstack([C_e, C_ne1])
                for eta in (0.002, 0.01, 0.03, 0.08, 0.15):
                    d_try = np.concatenate([d_beta, -eta * (beta_test ** (wt_ne1 - 1))])
                    sw_u = exact_radix7_fft_moments_and_min(dim, C_comb, d_try, d0=1.0, compute_moments=False)
                    if sw_u["min_val"] > best_unif_min:
                        best_unif_min = sw_u["min_val"]
                        best_unif_eta = eta
                    if sw_u["min_val"] < 1e-10:
                        d_s = d_try / (1.0 - sw_u["min_val"] + 1e-10)
                        dc_s = 1.0 + 2.0 * float(np.sum(d_s))
                    else:
                        dc_s = sw_u["dc_val"]
                    rt_u = ((7.0 ** dim) / dc_s) ** (1.0 / n) if dc_s > 0 else 9.9
                    if rt_u < best_unif_rate:
                        best_unif_rate = rt_u
            bulk_damping_audit.append({
                "name": nm,
                "beta": beta_test,
                "n_kne1_wt_le7_pairs": int(len(C_ne1)),
                "baseline_min_dhat": float(sw_b0["min_val"]),
                "baseline_n_neg_chars": int(sw_b0["n_neg_chars"]),
                "baseline_sound_rate": float(rt_b0),
                "uniform_damping_best_eta": float(best_unif_eta),
                "uniform_damping_best_min_dhat": float(best_unif_min),
                "uniform_damping_best_sound_rate": float(best_unif_rate),
                "uniform_improves_sound_rate": bool(best_unif_rate < rt_b0 - 1e-7),
                "uniform_beats_TH7": bool(best_unif_rate < TH7 - 1e-7),
            })
            print(
                f"  [G66(b) Bulk Damping {nm:18s} b={beta_test}] |NE1(wt<=7)|={len(C_ne1):4d} | "
                f"base(min={sw_b0['min_val']:+.4f}, neg={sw_b0['n_neg_chars']}, rt={rt_b0:.5f}) -> "
                f"unif(eta={best_unif_eta:.3f}, min={best_unif_min:+.4f}, rt={best_unif_rate:.5f})"
            )
        gc.collect()

    return {
        "moment_g28a_and_subcode_audit": moment_audit,
        "uniform_low_wt_g66b_bulk_damping": bulk_damping_audit,
        "elapsed_s": float(time.perf_counter() - t0),
    }


# ---------------------------------------------------------------------------
# PART 2 (`P1-H2.v3` Phase A): Exact 343-Coset Shift Quotient C_7^4 / <(1,2,3,1)>
#                              Z_Gal Basis, Automorphism Audit, & Quartic/Cubic SOS
# ---------------------------------------------------------------------------

def analyze_shift_quotient_graph(p: int, shift: tuple[int, int, int, int]) -> dict[str, Any]:
    """Exact algebraic, symmetry, Lovasz/Schrijver, and Z_Gal quartic/cubic SOS analysis
    of the 1D shift quotient G_s = C_p^4 / <s> (N = p^3 cosets).
    """
    s_vec = np.array(shift, dtype=np.int64) % p
    # Pick pivot coordinate where s_vec[piv] != 0 (prefer 0, else last nonzero)
    piv = next(i for i in range(4) if int(s_vec[i]) != 0)
    inv_piv = pow(int(s_vec[piv]), -1, p)
    s_norm = (s_vec * inv_piv) % p
    assert int(s_norm[piv]) == 1
    free_axes = [i for i in range(4) if i != piv]

    # Canonical coset representatives: coord[piv] == 0, other 3 coords in Z_p^3 (N = p^3)
    N = p ** 3
    reps = np.zeros((N, 4), dtype=np.int64)
    for idx, t3 in enumerate(itertools.product(range(p), repeat=3)):
        for j, ax in enumerate(free_axes):
            reps[idx, ax] = t3[j]

    # Exact adjacency in G_s: u ~ v iff exists t in Z_p with (u - v + t*s) in {-1,0,1}^4 \ {0}
    # By Cayley symmetry, just characterize edges E_s = {r != 0 : exists t with r + t*s in {-1,0,1}^4}!
    is_edge = np.zeros(N, dtype=bool)
    self_loop = False
    for t in range(p):
        cand = (reps + t * s_norm[None, :]) % p
        lee = np.minimum(cand, p - cand)
        hit = np.all(lee <= 1, axis=1)
        if t != 0 and bool(hit[0]):
            self_loop = True
        is_edge |= hit
    is_edge[0] = False
    assert not self_loop, f"Shift {shift} has self-loops!"
    deg = int(np.sum(is_edge))
    ne_idxs = np.where((~is_edge) & (np.arange(N) != 0))[0]
    K_ne = len(ne_idxs)

    # Exact B_4 linear point stabilizer Stab_{B_4}(<s>): signed permutations g in B_4 with g(s) in F_p^* s!
    s_line = {tuple(((t * s_norm) % p).tolist()) for t in range(1, p)}
    stab_mats = []
    for perm in itertools.permutations((0, 1, 2, 3)):
        for signs in itertools.product((1, p - 1), repeat=4):
            M = np.zeros((4, 4), dtype=np.int64)
            for i in range(4):
                M[i, perm[i]] = signs[i]
            img_s = tuple(((M @ s_norm) % p).tolist())
            if img_s in s_line:
                stab_mats.append(M)
    stab_order = len(stab_mats)

    # Action of Stab_{B_4}(<s>) on the p^3 cosets (projecting back to coord[piv]==0 via x -> x - x[piv]*s_norm)
    pows3 = np.array([p * p, p, 1], dtype=np.int64)
    stab_act = np.zeros((stab_order, N), dtype=np.int64)
    for gi, M in enumerate(stab_mats):
        img = (reps @ M.T) % p
        img = (img - np.outer(img[:, piv], s_norm)) % p
        stab_act[gi] = img[:, free_axes] @ pows3

    # Count non-edge y_2 orbits and character orbits under Stab_{B_4}(<s>)!
    y2_orbs = []
    seen_ne = set()
    for ui in ne_idxs.tolist():
        if ui in seen_ne:
            continue
        orb = sorted(set(stab_act[:, ui].tolist()))
        seen_ne.update(orb)
        y2_orbs.append({"oid": len(y2_orbs), "rep_idx": int(orb[0]), "rep_4d": reps[orb[0]].tolist(), "size": len(orb)})

    # Dual characters of Q_s = Z_p^4 / <s> are w in s^perp = {w in Z_p^4 : w . s_norm == 0 mod p}!
    # Map each (w_free) in Z_p^3 uniquely to w in s^perp via w[piv] = -(sum_{ax in free} w[ax] * s_norm[ax]) mod p!
    chars_4d = np.zeros((N, 4), dtype=np.int64)
    for idx, t3 in enumerate(itertools.product(range(p), repeat=3)):
        s_dot = 0
        for j, ax in enumerate(free_axes):
            chars_4d[idx, ax] = t3[j]
            s_dot += t3[j] * int(s_norm[ax])
        chars_4d[idx, piv] = (-s_dot) % p
    assert np.all((chars_4d @ s_norm) % p == 0)

    # Character orbits under dual action M^{-T} = M (since M in B_4 is orthogonal!)
    char_act = np.zeros((stab_order, N), dtype=np.int64)
    for gi, M in enumerate(stab_mats):
        c_img = (chars_4d @ M.T) % p
        char_act[gi] = c_img[:, free_axes] @ pows3
    chi_orbs = []
    seen_ch = set()
    for ci in range(N):
        if ci in seen_ch:
            continue
        orb = sorted(set(char_act[:, ci].tolist()))
        seen_ch.update(orb)
        chi_orbs.append({"cid": len(chi_orbs), "rep_idx": int(orb[0]), "rep_4d": chars_4d[orb[0]].tolist(), "size": len(orb)})

    # Classify characters into DC, A_s (active), Z_s (Lovasz-zero), and Z_Gal,s (strict Galois interior)
    lee_c = np.minimum(chars_4d, p - chars_4d)
    if p == 7:
        n1_c = np.sum(lee_c == 1, axis=1)
        n2_c = np.sum(lee_c == 2, axis=1)
        n3_c = np.sum(lee_c == 3, axis=1)
        z_mask = n3_c >= 1
        z_gal_mask = (n1_c >= 1) & (n2_c >= 1) & (n3_c >= 1)
        a_mask = (n3_c == 0) & ((n1_c + n2_c) > 0)
        th_p = TH7
        g1, g2 = GAMMA1_7, GAMMA2_7
        w0_c = np.where(a_mask, (g1 ** n1_c) * (g2 ** n2_c), 0.0)
        w1_c = np.where(a_mask, (g1 ** n1_c), 0.0)
    else:
        n1_c = np.sum(lee_c == 1, axis=1)
        n2_c = np.sum(lee_c == 2, axis=1)
        z_mask = n2_c >= 1
        z_gal_mask = (n1_c >= 1) & (n2_c >= 1)
        a_mask = (n2_c == 0) & (n1_c > 0)
        th_p = TH5
        g1, g2 = float(TILDE_G5[1]), 1.0
        w0_c = np.where(a_mask, (g1 ** n1_c), 0.0)
        w1_c = w0_c.copy()
    z0_mask = z_mask.copy()
    z0_mask[0] = True

    # Exact Lovasz theta(G_s) & Schrijver theta'(G_s) via exact compact orbit LP (on the 95 char orbits!)
    # Note: sum_{x in Q_s} d(x) e^{-2pi i <w, x>/p} with x=(0,b,c,d) and w in s^perp equals 3D DFT in free_axes!
    cos_p = np.cos(2.0 * math.pi * np.arange(p) / p)
    # Build edge orbits & non-edge orbits under Stab_{B_4}(<s>)
    edge_idxs = np.where(is_edge)[0]
    e_orbs = []
    seen_e = set()
    for ui in edge_idxs.tolist():
        if ui in seen_e:
            continue
        orb = sorted(set(stab_act[:, ui].tolist()))
        seen_e.update(orb)
        e_orbs.append(orb)
    chi_rep_idxs = [co["rep_idx"] for co in chi_orbs if co["rep_idx"] != 0]
    chi_reps_4d = chars_4d[chi_rep_idxs]  # (n_chi_nz, 4)
    A_e = np.zeros((len(chi_reps_4d), len(e_orbs)), dtype=np.float64)
    e_sizes = np.array([len(o) for o in e_orbs], dtype=np.float64)
    for j, orb in enumerate(e_orbs):
        ang = (chi_reps_4d @ reps[orb].T) % p
        A_e[:, j] = -np.sum(cos_p[ang], axis=1)
    r_lov = linprog(-e_sizes, A_ub=A_e, b_ub=np.ones(len(chi_reps_4d)), bounds=[(-1.0, 1.0)] * len(e_orbs), method="highs")
    assert r_lov.success
    theta_lov = N / (1.0 - float(r_lov.fun))

    A_ne = np.zeros((len(chi_reps_4d), len(y2_orbs)), dtype=np.float64)
    ne_sizes = np.array([o["size"] for o in y2_orbs], dtype=np.float64)
    for j, o in enumerate(y2_orbs):
        orb = sorted(set(stab_act[:, o["rep_idx"]].tolist()))
        ang = (chi_reps_4d @ reps[orb].T) % p
        A_ne[:, j] = -np.sum(cos_p[ang], axis=1)
    r_sch = linprog(
        -np.concatenate([e_sizes, ne_sizes]),
        A_ub=np.hstack([A_e, A_ne]),
        b_ub=np.ones(len(chi_reps_4d)),
        bounds=[(-1.0, 1.0)] * len(e_orbs) + [(-1.0, 0.0)] * len(y2_orbs),
        method="highs",
    )
    assert r_sch.success
    theta_sch = N / (1.0 - float(r_sch.fun))

    return {
        "p": p,
        "shift": list(shift),
        "N_cosets": N,
        "free_axes": free_axes,
        "piv_axis": piv,
        "degree": deg,
        "K_nonedges": K_ne,
        "K_half_pairs": K_ne // 2,
        "stab_B4_order": stab_order,
        "has_minus_I": True,
        "n_edge_orbits": len(e_orbs),
        "n_y2_orbits": len(y2_orbs),
        "n_chi_orbits": len(chi_orbs),
        "n_active_chars": int(np.sum(a_mask)),
        "n_active_pairs": int(np.sum(a_mask)) // 2,
        "n_Z_chars": int(np.sum(z_mask)),
        "n_Z_Gal_chars": int(np.sum(z_gal_mask)),
        "theta_lovasz": float(theta_lov),
        "theta_schrijver": float(theta_sch),
        "ambient_theta_p4_over_p": float((th_p ** 4) / p),
        "is_schrijver_tight_S27b": bool(abs(theta_sch - (th_p ** 4) / p) < 1e-6),
        "_internal": {
            "reps": reps,
            "is_edge": is_edge,
            "ne_idxs": ne_idxs,
            "chars_4d": chars_4d,
            "a_mask": a_mask,
            "z0_mask": z0_mask,
            "z_gal_mask": z_gal_mask,
            "w0_c": w0_c,
            "w1_c": w1_c,
            "y2_orbs": y2_orbs,
            "chi_orbs": chi_orbs,
            "stab_act": stab_act,
        },
    }


def eval_shift_quotient_sos_witness(q_info: dict[str, Any], chosen_cosets: list[int], label: str) -> dict[str, Any]:
    """Evaluate exact quartic binary-idempotence SOS functionals (Q_idem = Q_idem_Z + Q_spill_A^unw,
    Q_spill_A^(beta=0,1)), cubic (1-I_ZZZ, B3_ZZA_beta0/1, D3_cub_L1), and EA_beta1/floor
    on an exact independent set of cosets inside G_s = C_p^4 / <s>!
    """
    p = q_info["p"]
    N = q_info["N_cosets"]
    it = q_info["_internal"]
    reps = it["reps"]
    is_edge = it["is_edge"]
    free_axes = q_info["free_axes"]
    pows3 = np.array([p * p, p, 1], dtype=np.int64)

    # Zero-edge verify chosen_cosets in G_s!
    for i_a in range(len(chosen_cosets)):
        for i_b in range(i_a + 1, len(chosen_cosets)):
            diff = (reps[chosen_cosets[i_a], free_axes] - reps[chosen_cosets[i_b], free_axes]) % p
            d_idx = int(diff @ pows3)
            assert not is_edge[d_idx], f"Edge found in quotient witness {label}!"

    sz = len(chosen_cosets)
    shape3 = (p, p, p)
    f = np.zeros(shape3, dtype=np.float64)
    for ci in chosen_cosets:
        c3 = reps[ci, free_axes]
        f[c3[0], c3[1], c3[2]] = 1.0
    f_hat = fftn(f, workers=1).ravel()
    z0_mask = it["z0_mask"]
    a_mask = it["a_mask"]
    w0_c = it["w0_c"]
    w1_c = it["w1_c"]

    gZ = np.real(ifftn(np.where(z0_mask, f_hat, 0.0j).reshape(shape3), workers=1))
    fA = f - gZ
    gZ_hat = np.where(z0_mask, f_hat, 0.0j)
    gZ2_hat = fftn(gZ * gZ, workers=1).ravel()

    # Exact quartic binary-idempotence SOS: Q_idem = (1/|I|) sum (g_Z(1-g_Z))^2 = Q_idem_Z + Q_spill_A_unw
    Q_idem_phys = float(np.sum((gZ * (1.0 - gZ)) ** 2)) / sz
    Q_idem_Z = float(np.sum(np.abs(gZ_hat[z0_mask] - gZ2_hat[z0_mask]) ** 2)) / (N * sz)
    Q_spill_A_unw = float(np.sum(np.abs(gZ2_hat[a_mask]) ** 2)) / (N * sz)
    assert abs((Q_idem_Z + Q_spill_A_unw) - Q_idem_phys) < 1e-10
    Q_spill_A_b0 = float(np.sum(w0_c[a_mask] * (np.abs(gZ2_hat[a_mask]) ** 2))) / (N * sz)
    Q_spill_A_b1 = float(np.sum(w1_c[a_mask] * (np.abs(gZ2_hat[a_mask]) ** 2))) / (N * sz)

    # Exact 4-pt decomposition check: Q_idem == I_ZZ - 2*I_ZZZ + I_ZZZZ
    I_ZZ = float(np.sum(gZ ** 2)) / sz
    I_ZZZ = float(np.sum(gZ ** 3)) / sz
    I_ZZZZ = float(np.sum(gZ ** 4)) / sz
    assert abs((I_ZZ - 2.0 * I_ZZZ + I_ZZZZ) - Q_idem_phys) < 1e-10

    # Cubic & EA_b1 metrics
    D3_cub_L1 = float(np.sum(np.abs(gZ * (1.0 - gZ) * (1.0 - 2.0 * gZ)))) / sz
    pair_spec = np.real(gZ2_hat[a_mask] * np.conj(f_hat[a_mask])) / (N * sz)
    B3_b0 = float(np.sum(w0_c[a_mask] * pair_spec))
    B3_b1 = float(np.sum(w1_c[a_mask] * pair_spec))

    th_p = TH7 if p == 7 else TH5
    fl = 0.5 * ((th_p ** 4) / p - sz)
    EA_b0 = 0.5 * float(np.sum(w0_c[a_mask] * (np.abs(f_hat[a_mask]) ** 2) / sz))
    EA_b1 = 0.5 * float(np.sum(w1_c[a_mask] * (np.abs(f_hat[a_mask]) ** 2) / sz))
    assert abs(EA_b0 - fl) < 1e-9, f"Quotient Lovasz conservation error: {EA_b0} vs {fl}"

    return {
        "label": label,
        "p": p,
        "n_cosets_I": sz,
        "ambient_size_pI": p * sz,
        "floor_quotient": float(fl),
        "EA_b1": float(EA_b1),
        "EA_b1_over_floor": float(EA_b1 / fl) if fl > 1e-8 else 0.0,
        "I_ZZ": I_ZZ,
        "I_ZZZ": I_ZZZ,
        "I_ZZZZ": I_ZZZZ,
        "one_minus_I_ZZZ": float(1.0 - I_ZZZ),
        "Q_idem_quartic_SOS": Q_idem_phys,
        "Q_idem_Z_sector": Q_idem_Z,
        "Q_spill_A_unweighted": Q_spill_A_unw,
        "Q_spill_A_beta0": Q_spill_A_b0,
        "Q_spill_A_beta1": Q_spill_A_b1,
        "B3_ZZA_beta0": B3_b0,
        "B3_ZZA_beta1": B3_b1,
        "D3_cub_L1": D3_cub_L1,
    }


def part2_shift_quotient_handoff() -> dict[str, Any]:
    print("\n=== Part 2 (P1-H2.v3 Phase A): Exact 343-Coset Shift Quotient C_7^4 / <(1,2,3,1)> Z_Gal Basis & Quartic SOS ===")
    t0 = time.perf_counter()

    # 1. Primary 343-coset shift quotient C_7^4 / <(1,2,3,1)> + comparison with order-8 shift (1,1,2,2)
    q7_1231 = analyze_shift_quotient_graph(7, (1, 2, 3, 1))
    q7_1122 = analyze_shift_quotient_graph(7, (1, 1, 2, 2))
    # 2. Gate G1 calibrations on C_5^4 shift quotients: (1,2,1,2) [contains C5^4_lin25] & (0,0,1,2) [contains C5^4_nonlin25]!
    q5_lin = analyze_shift_quotient_graph(5, (1, 2, 1, 2))
    q5_nl = analyze_shift_quotient_graph(5, (0, 0, 1, 2))

    for nm, q in [("C7^4/<(1,2,3,1)>", q7_1231), ("C7^4/<(1,1,2,2)>", q7_1122), ("C5^4/<(1,2,1,2)>", q5_lin), ("C5^4/<(0,0,1,2)>", q5_nl)]:
        print(
            f"  [Shift Quotient {nm:16s}] N={q['N_cosets']} deg={q['degree']} K_ne={q['K_nonedges']} | "
            f"|Stab_B4|={q['stab_B4_order']} | y2_orbs={q['n_y2_orbits']} chi_orbs={q['n_chi_orbits']} | "
            f"|A|={q['n_active_chars']} |Z|={q['n_Z_chars']} |Z_Gal|={q['n_Z_Gal_chars']} | "
            f"theta={q['theta_lovasz']:.6f} theta'={q['theta_schrijver']:.6f} (tight={q['is_schrijver_tight_S27b']})"
        )

    # Solve EXACT optimal independent set of G_{(1,2,3,1)} (NO wall-clock time_limit! Exact proven optimality = 15!)
    it7 = q7_1231["_internal"]
    reps7 = it7["reps"]
    is_edge7 = it7["is_edge"]
    bad7 = np.zeros((343, 343), dtype=bool)
    pows7 = np.array([49, 7, 1], dtype=np.int64)
    for i in range(343):
        diff = (reps7[:, 1:] - reps7[i, 1:][None, :]) % 7
        bad7[i] = is_edge7[diff @ pows7]
    # Compact clique cover (2x2x2 cubes + greedy maximal cliques) -> HiGHS MILP solves to exact 15 in ~0.3s!
    clqs = []
    cov = np.zeros((343, 343), dtype=bool)
    for b0, c0, d0 in itertools.product(range(7), repeat=3):
        vs = [((b0 + db) % 7) * 49 + ((c0 + dc) % 7) * 7 + ((d0 + dd) % 7) for db, dc, dd in itertools.product((0, 1), repeat=3)]
        clqs.append(vs)
        for u in vs:
            for v in vs:
                if u != v:
                    cov[u, v] = True
    rem = np.argwhere(bad7 & (~cov))
    rem = rem[rem[:, 0] < rem[:, 1]]
    for u, v in rem:
        if cov[u, v]:
            continue
        clq = [int(u), int(v)]
        for w_v in np.where(bad7[u] & bad7[v])[0].tolist():
            if all(bad7[w_v, c_v] for c_v in clq):
                clq.append(w_v)
        clqs.append(clq)
        for a_v in clq:
            for b_v in clq:
                if a_v != b_v:
                    cov[a_v, b_v] = True
    assert np.all(cov[bad7])
    A_sp = lil_matrix((len(clqs), 343), dtype=np.float64)
    for ri, clq in enumerate(clqs):
        A_sp[ri, clq] = 1.0
    # Fix vertex 0 in I by Cayley transitivity -> exact optimal 15 proven deterministically in < 0.2s (NO time_limit!)
    lb_v = np.zeros(343, dtype=np.float64)
    lb_v[0] = 1.0
    res_m = milp(
        c=-np.ones(343, dtype=np.float64),
        integrality=np.ones(343, dtype=np.int64),
        bounds=Bounds(lb_v, np.ones(343, dtype=np.float64)),
        constraints=LinearConstraint(A_sp.tocsc(), -np.inf, np.ones(len(clqs))),
    )
    assert res_m.success and res_m.status == 0 and res_m.x is not None
    cosets_15 = [i for i in range(343) if res_m.x[i] > 0.5]
    assert len(cosets_15) == 15

    # Build exact C_5^4 quotient witnesses: C5^4_lin25 / <(1,2,1,2)> (size 5) & C5^4_nonlin25 / <(0,0,1,2)> (size 5)!
    # For C5^4_lin25 = {(a, 2a, b, 2b)}: modding by (1,2,1,2) puts a=0 -> reps (0, 0, b, 2b) for b=0..4!
    pows5 = np.array([25, 5, 1], dtype=np.int64)
    cosets_c5_lin = [int(np.array([0, b, (2 * b) % 5]) @ pows5) for b in range(5)]
    # For C5^4_nonlin25 = {(x, 2x, t, 2t + (1 if x==0 else 0))}: modding by (0,0,1,2) puts piv=2 (t=0) ->
    # free_axes=(0,1,3): reps (x, 2x, 0, 1 if x==0 else 0)!
    cosets_c5_nl = [int(np.array([x, (2 * x) % 5, 1 if x == 0 else 0]) @ pows5) for x in range(5)]

    ev_c7_105 = eval_shift_quotient_sos_witness(q7_1231, cosets_15, "C7^4_shift105_quotient15")
    ev_c5_lin = eval_shift_quotient_sos_witness(q5_lin, cosets_c5_lin, "C5^4_lin25_quotient5")
    ev_c5_nl = eval_shift_quotient_sos_witness(q5_nl, cosets_c5_nl, "C5^4_nonlin25_quotient5")
    for ev5 in (ev_c5_lin, ev_c5_nl):
        assert ev5["Q_idem_quartic_SOS"] < 1e-11 and abs(ev5["one_minus_I_ZZZ"]) < 1e-11 and ev5["D3_cub_L1"] < 1e-11
    print(
        f"  [G1 Shift-Quotient Calib] C5^4_lin25 Q_idem={ev_c5_lin['Q_idem_quartic_SOS']:.2e}, "
        f"C5^4_nonlin25 Q_idem={ev_c5_nl['Q_idem_quartic_SOS']:.2e} PASS!"
    )
    print(
        f"  [C7^4_shift(105) Quartic SOS] EA_b1/fl={ev_c7_105['EA_b1_over_floor']:.3f}x | "
        f"Q_idem={ev_c7_105['Q_idem_quartic_SOS']:.5f} (Z={ev_c7_105['Q_idem_Z_sector']:.5f} + "
        f"A_unw={ev_c7_105['Q_spill_A_unweighted']:.5f}) | Q_spill_b1={ev_c7_105['Q_spill_A_beta1']:.5f} | "
        f"1-I_ZZZ={ev_c7_105['one_minus_I_ZZZ']:.5f} | B3_b1={ev_c7_105['B3_ZZA_beta1']:+.5f} | D3_L1={ev_c7_105['D3_cub_L1']:.5f}"
    )

    # Export exact spatial & Fourier Z_Gal basis for Plane 2 (C_7^4 / <(1,2,3,1)>):
    # - 68 y_2 orbit reps + EA_b1 spatial weights on each y_2 orbit
    # - 95 character orbit reps + (a_mask, z_mask, z_gal_mask, w0_c, w1_c) flags
    # - Exact 15-coset witness cosets_15 (C7^4_shift(105)) for Plane 2's zero-float dual check!
    w1_phys7 = 0.5 * np.real(fftn(it7["w1_c"].reshape((7, 7, 7)), workers=1)).ravel()
    y2_export = []
    for o in it7["y2_orbs"]:
        ri = o["rep_idx"]
        y2_export.append({
            "oid": o["oid"],
            "rep_idx": ri,
            "rep_4d": o["rep_4d"],
            "size": o["size"],
            "EA_b1_coeff_per_vert": float(w1_phys7[ri]),
        })
    chi_export = []
    for co in it7["chi_orbs"]:
        ci = co["rep_idx"]
        chi_export.append({
            "cid": co["cid"],
            "rep_idx": ci,
            "rep_4d": co["rep_4d"],
            "size": co["size"],
            "in_A": bool(it7["a_mask"][ci]),
            "in_Z": bool(it7["z0_mask"][ci] and ci != 0),
            "in_Z_Gal": bool(it7["z_gal_mask"][ci]),
            "w0_lovasz": float(it7["w0_c"][ci]),
            "w1_n2comp": float(it7["w1_c"][ci]),
        })

    # Strip _internal before JSON serialization
    def clean_q(q: dict[str, Any]) -> dict[str, Any]:
        return {k: v for k, v in q.items() if k != "_internal"}

    return {
        "quotient_C7_4_s1231": clean_q(q7_1231),
        "quotient_C7_4_s1122_comparison": clean_q(q7_1122),
        "quotient_C5_4_lin25_calib": clean_q(q5_lin),
        "quotient_C5_4_nonlin25_calib": clean_q(q5_nl),
        "witness_C7_4_shift105_cosets15": cosets_15,
        "witness_C7_4_shift105_reps4d": reps7[cosets_15].tolist(),
        "quartic_sos_evaluations": {
            "C7_4_shift105": ev_c7_105,
            "C5_4_lin25_G1": ev_c5_lin,
            "C5_4_nonlin25_G1": ev_c5_nl,
        },
        "plane2_handoff_basis_s1231": {
            "y2_68_orbits": y2_export,
            "chi_orbits": chi_export,
            "EA_b1_origin_coeff": float(w1_phys7[0]),
            "edge_indices_80": np.where(is_edge7)[0].tolist(),
        },
        "elapsed_s": float(time.perf_counter() - t0),
    }


# ---------------------------------------------------------------------------
# PART 3 (Preserved Open Path): Shift-Coupled Multi-Box `(5,3)` Overlap
#                               (Strictly Outside Single-Box MS-W1-5!)
# ---------------------------------------------------------------------------

def part3_multibox_5_3_overlap_diagnostic() -> dict[str, Any]:
    """Fast, exact diagnostic on preserved open path: shift-coupled MULTI-BOX `(5,3)` overlap
    (outside retired single-box MS-W1-5). Tests:
    1. Averaged r-projection multi-box kernel W_r(x) = (1/r) sum_{t=1}^r d_3(pi_t(x)) for
       r = 2 complementary projections, r = 5 cyclic projections, r = 10 ALL C(5,3) projections,
       and a non-coordinate complementary linear pair (K_1 cap K_2 = {0})!
    2. Checks exact Gate G1 on C5^4_lin25 & C5^4_nonlin25 for r = 6 all C(4,2) projections (== TH5^2 = 5.0!).
    3. Tests whether explicit 0-edge integer independent sets J ni 0 inside C_7^5 can STILL exceed
       TH7^2 = 11.006916 on the multi-box averaged kernel W_10(x) (and on 2-origin overlapping boxes
       B(0) cup B(v)), cleanly deciding if shift-coupled multi-box overlap beats TH7^5 or hits an integer wall!
    """
    print("\n=== Part 3 (Preserved Open Path): Shift-Coupled Multi-Box `(5,3)` Overlap Diagnostic ===")
    t0 = time.perf_counter()
    th7_2 = TH7 ** 2
    th7_3 = TH7 ** 3
    th7_5 = TH7 ** 5

    # Build 1D/3D Lovasz dual kernel on Z_7
    d1_7 = np.array([1.0, C0_7, 0.0, 0.0, 0.0, 0.0, C0_7], dtype=np.float64)
    d3_7 = np.einsum("i,j,k->ijk", d1_7, d1_7, d1_7)

    # Gate G1 calibration on C_5^4: all 6 (4,2) coordinate projections -> W_6(x) = (1/6) sum_{|S|=2} d_2(x_S)
    d1_5 = np.array([1.0, C0_5, 0.0, 0.0, C0_5], dtype=np.float64)
    d2_5 = np.outer(d1_5, d1_5)
    c5_lin = np.array([[a, (2 * a) % 5, b, (2 * b) % 5] for a in range(5) for b in range(5)], dtype=np.int64)
    c5_nl = np.array([[x, (2 * x) % 5, t, (2 * t + (1 if x == 0 else 0)) % 5] for x in range(5) for t in range(5)], dtype=np.int64)
    pairs4 = list(itertools.combinations(range(4), 2))
    g1_c5 = {}
    for nm5, pts5 in [("C5^4_lin25", c5_lin), ("C5^4_nonlin25", c5_nl)]:
        diffs = (pts5[:, None, :] - pts5[None, :, :]) % 5  # (25, 25, 4)
        tot_w = np.zeros((25, 25), dtype=np.float64)
        for i1, i2 in pairs4:
            tot_w += d2_5[diffs[:, :, i1], diffs[:, :, i2]] / 6.0
        row_sums = np.sum(tot_w, axis=1)
        assert abs(float(np.mean(row_sums)) - 5.0) < 1e-10
        g1_c5[nm5] = {"mean_local_load": float(np.mean(row_sums)), "max_local_load": float(np.max(row_sums)), "TH5_sq": 5.0}
    print(f"  [G1 Multi-Box C_5^4 (r=6)] lin25 mean={g1_c5['C5^4_lin25']['mean_local_load']:.6f}, nonlin25 mean={g1_c5['C5^4_nonlin25']['mean_local_load']:.6f} (== 5.0 PASS)")

    # Load I5_367 and U5_lin_343 = {(a,b,c,(a+2b+3c)%7,(2a+3b+c)%7)? Build exact U5_lin_343 = ker([[1,2,3,1,0],[...]]? Wait:
    # standard linear 343 code: H_u5 = [[1,1,1,2,0], ...] no, C_7^5 has 343-word EF linear code only? Wait:
    # check witness_k5_367.json + I2 x I3 (330)!
    I5_367 = np.array(json.loads((CERT_DIR / "witness_k5_367.json").read_text())["words"], dtype=np.int64)
    I2_10 = np.array(json.loads((CERT_DIR / "witness_k2_10.json").read_text())["words"], dtype=np.int64)
    I3_33 = np.array(json.loads((CERT_DIR / "witness_k3_33.json").read_text())["words"], dtype=np.int64)
    I2xI3 = np.array([a.tolist() + b.tolist() for a in I2_10 for b in I3_33], dtype=np.int64)

    # All 16,807 points of Z_7^5
    pts5 = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int64)
    lee5 = np.minimum(pts5, 7 - pts5)
    is_ne5 = np.any(lee5 >= 2, axis=1)

    # Define 4 multi-box projection families:
    # (1) r=2 complementary coords: (0,1,2) & (2,3,4)
    # (2) r=5 cyclic 3-coord blocks: (0,1,2),(1,2,3),(2,3,4),(3,4,0),(4,0,1)
    # (3) r=10 ALL C(5,3) coordinate projections
    # (4) r=2 non-coordinate complementary linear pair with K_1 cap K_2 = {0}:
    M_lin1 = np.array([[1, 0, 0, 1, 2], [0, 1, 0, 2, 3], [0, 0, 1, 3, 1]], dtype=np.int64)
    M_lin2 = np.array([[1, 2, 0, 1, 0], [2, 3, 1, 0, 1], [0, 1, 2, 1, 3]], dtype=np.int64)
    assert fp_rank(M_lin1, 7) == 3 and fp_rank(M_lin2, 7) == 3
    assert fp_rank(np.vstack([M_lin1, M_lin2]), 7) == 5  # guarantees K_1 cap K_2 == {0}!

    def make_coord_M(cols: tuple[int, int, int]) -> np.ndarray:
        M = np.zeros((3, 5), dtype=np.int64)
        for r_i, c_i in enumerate(cols):
            M[r_i, c_i] = 1
        return M

    families = [
        ("r2_coord_comp", [make_coord_M((0, 1, 2)), make_coord_M((2, 3, 4))]),
        ("r5_coord_cyclic", [make_coord_M((i, (i + 1) % 5, (i + 2) % 5)) for i in range(5)]),
        ("r10_all_C53", [make_coord_M(c) for c in itertools.combinations(range(5), 3)]),
        ("r2_linear_triv_ker", [M_lin1, M_lin2]),
    ]

    fam_reports = []
    rng_g = np.random.default_rng(5307)
    pows5 = np.array([7 ** 4, 7 ** 3, 7 ** 2, 7, 1], dtype=np.int64)
    offsets5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int64)

    def untruncated_is_search(
        W_vec: np.ndarray,
        cand_mask_in: np.ndarray,
        fixed_idxs: list[int],
        seed_witness_pts: np.ndarray | None,
        n_greedy: int = 24,
        n_ls_steps: int = 200,
    ) -> tuple[float, list[int]]:
        """Full-support (NO vertex truncation!) 5D grid-blocking greedy + seed-guided 1-out greedy-in local search."""
        c_idxs = np.where(cand_mask_in)[0]
        c_wts = W_vec[c_idxs]
        ord_desc = c_idxs[np.argsort(-c_wts)].tolist()

        def local_opt(J_start: list[int]) -> tuple[float, list[int]]:
            cnt_blk = np.zeros(7 ** 5, dtype=np.int32)
            J = list(J_start)
            for idx in J:
                cnt_blk[((pts5[idx][None, :] + offsets5) % 7) @ pows5] += 1
            for idx in ord_desc:
                if cnt_blk[idx] == 0:
                    J.append(idx)
                    cnt_blk[((pts5[idx][None, :] + offsets5) % 7) @ pows5] += 1
            n_fix = len(fixed_idxs)
            cur = float(np.sum(W_vec[J]))
            for _ in range(n_ls_steps):
                imp = False
                for k_i in range(n_fix, len(J)):
                    i_out = J[k_i]
                    w_out = float(W_vec[i_out])
                    nbs = ((pts5[i_out][None, :] + offsets5) % 7) @ pows5
                    cnt_blk[nbs] -= 1
                    cand = [nb for nb in nbs.tolist() if cnt_blk[nb] == 0 and cand_mask_in[nb]]
                    cand.sort(key=lambda nb: -float(W_vec[nb]))
                    added: list[int] = []
                    gain = 0.0
                    for nb in cand:
                        if cnt_blk[nb] == 0:
                            added.append(nb)
                            gain += float(W_vec[nb])
                            cnt_blk[((pts5[nb][None, :] + offsets5) % 7) @ pows5] += 1
                    if gain > w_out + 1e-9:
                        J.pop(k_i)
                        J.extend(added)
                        cur += gain - w_out
                        imp = True
                        break
                    else:
                        for nb in added:
                            cnt_blk[((pts5[nb][None, :] + offsets5) % 7) @ pows5] -= 1
                        cnt_blk[nbs] += 1
                if not imp:
                    break
            return cur, J

        best_val = 0.0
        best_J: list[int] = list(fixed_idxs)
        # Candidate 1: Full-support randomized greedy trials
        for tr in range(n_greedy):
            if tr == 0:
                sc = c_wts.copy()
            elif tr == 1:
                sc = c_wts ** 2
            else:
                sc = c_wts * rng_g.uniform(0.35, 1.65, size=len(c_wts))
            order = c_idxs[np.argsort(-sc)].tolist()
            blk = np.zeros(7 ** 5, dtype=bool)
            J_tr = list(fixed_idxs)
            for fx in fixed_idxs:
                blk[((pts5[fx][None, :] + offsets5) % 7) @ pows5] = True
            for idx in order:
                if not blk[idx]:
                    J_tr.append(idx)
                    blk[((pts5[idx][None, :] + offsets5) % 7) @ pows5] = True
            val = float(np.sum(W_vec[J_tr]))
            if val > best_val:
                best_val = val
                best_J = J_tr
        # Local-optimize best greedy solution
        v_lo, J_lo = local_opt(best_J)
        if v_lo > best_val:
            best_val, best_J = v_lo, J_lo
        # Candidate 2: Peak shift of seed witness (I5_367) + 1-out local search!
        if seed_witness_pts is not None and len(fixed_idxs) == 1 and fixed_idxs[0] == 0:
            W_g = W_vec.reshape((7,) * 5)
            best_i = max(
                range(len(seed_witness_pts)),
                key=lambda i: float(np.sum(W_g[tuple(((seed_witness_pts - seed_witness_pts[i][None, :]) % 7)[:, j] for j in range(5))])),
            )
            sh = (seed_witness_pts - seed_witness_pts[best_i][None, :]) % 7
            sh_idxs = (sh @ pows5).tolist()
            J_seed = [0] + [idx for idx in sh_idxs if idx != 0 and cand_mask_in[idx]]
            v_s, J_s = local_opt(J_seed)
            if v_s > best_val:
                best_val, best_J = v_s, J_s
        return best_val, best_J

    for f_lbl, M_list in families:
        r_f = len(M_list)
        # Compute W_fam(x) = (1/r) sum_t d_3(M_t x) on all 16,807 points of Z_7^5!
        W_all = np.zeros(len(pts5), dtype=np.float64)
        for M in M_list:
            img = (pts5 @ M.T) % 7
            W_all += d3_7[img[:, 0], img[:, 1], img[:, 2]] / float(r_f)
        # Evaluate mean & max local load on I5_367 and I2xI3
        W_grid = W_all.reshape((7,) * 5)
        W_hat = fftn(W_grid, workers=1)
        load_stats = {}
        for w_nm, w_pts in [("I5_367", I5_367), ("I2xI3_330", I2xI3)]:
            f5 = np.zeros((7,) * 5, dtype=np.float64)
            f5[tuple(w_pts[:, j] for j in range(5))] = 1.0
            conv = np.real(ifftn(fftn(f5, workers=1) * W_hat, workers=1))
            vals = conv[tuple(w_pts[:, j] for j in range(5))]
            load_stats[w_nm] = {
                "mean_load": float(np.mean(vals)),
                "max_load": float(np.max(vals)),
                "min_load": float(np.min(vals)),
            }

        # Untruncated full-support deterministic search for 0-edge integer IS J ni 0!
        cand_mask = is_ne5 & (W_all > 1e-12)
        best_val, best_J_idxs = untruncated_is_search(W_all, cand_mask, [0], I5_367)
        J_pts = pts5[best_J_idxs]
        dfJ = np.abs(J_pts[:, None, :] - J_pts[None, :, :])
        dfJ = np.minimum(dfJ, 7 - dfJ)
        adjJ = np.all(dfJ <= 1, axis=2)
        np.fill_diagonal(adjJ, False)
        assert not np.any(adjJ)

        exceeds = bool(best_val > th7_2 + 1e-6)
        fam_reports.append({
            "family": f_lbl,
            "r_projections": r_f,
            "supp_non_nbr_verts": int(np.sum(cand_mask)),
            "witness_loads": load_stats,
            "integer_IS_load_LB": float(best_val),
            "integer_IS_size": int(len(J_pts)),
            "implied_TH7_3_times_LB": float(th7_3 * best_val),
            "exceeds_TH7_sq_11_0069": exceeds,
        })
        print(
            f"  [Multi-Box {f_lbl:18s} r={r_f:2d}] |supp|={int(np.sum(cand_mask)):5d} | "
            f"I5_367 mean={load_stats['I5_367']['mean_load']:.3f} max={load_stats['I5_367']['max_load']:.3f} | "
            f"Int_IS_LB={best_val:.4f} (|J|={len(J_pts)}, th3*LB={th7_3*best_val:.1f} vs th5={th7_5:.1f}, beats_th2={exceeds})"
        )

    # Diagnostic 3B: Exact 2-origin overlapping-box load for coord_proj (0,1,2) with v = (1,1,1,2,0) in B(0) \ N[0]:
    # Put 0 and v BOTH in J; maximize 0.5 * (sum_{x in J} d_3(pi(x)) + sum_{x in J} d_3(pi(x - v)))!
    v_pair = np.array([1, 1, 1, 2, 0], dtype=np.int64)
    v_idx = int(v_pair @ pows5)
    df_v = np.abs(pts5 - v_pair[None, :])
    df_v = np.minimum(df_v, 7 - df_v)
    ok_2orig = is_ne5 & np.any(df_v >= 2, axis=1)
    w_2orig = 0.5 * (d3_7[pts5[:, 0], pts5[:, 1], pts5[:, 2]] + d3_7[(pts5[:, 0] - 1) % 7, (pts5[:, 1] - 1) % 7, (pts5[:, 2] - 1) % 7])
    c2_mask = ok_2orig & (w_2orig > 1e-12)
    # Note: w_2orig[0] + w_2orig[v_idx] = 0.5*(1 + d3(1,1,1)) + 0.5*(d3(1,1,1) + 1) = 1 + d3(1,1,1)!
    best_2o, best_2o_idxs = untruncated_is_search(w_2orig, c2_mask, [0, v_idx], None)
    J2_pts = pts5[best_2o_idxs]
    dfJ2 = np.abs(J2_pts[:, None, :] - J2_pts[None, :, :])
    dfJ2 = np.minimum(dfJ2, 7 - dfJ2)
    adjJ2 = np.all(dfJ2 <= 1, axis=2)
    np.fill_diagonal(adjJ2, False)
    assert not np.any(adjJ2)
    print(
        f"  [2-Origin Overlap B(0) U B(1,1,1,2,0)] Int_IS_avg_load_LB={best_2o:.4f} "
        f"(|J|={len(J2_pts)}, th3*LB={th7_3*best_2o:.1f} vs th5={th7_5:.1f}, beats_th2={best_2o > th7_2})"
    )

    return {
        "c5_4_g1_multibox_calib": g1_c5,
        "theta_C7_sq": float(th7_2),
        "theta_C7_5": float(th7_5),
        "multibox_families": fam_reports,
        "two_origin_overlap_B0_Bv": {
            "v_shift": v_pair.tolist(),
            "integer_IS_avg_load_LB": float(best_2o),
            "integer_IS_size": int(len(J2_pts)),
            "implied_TH7_3_times_LB": float(th7_3 * best_2o),
            "exceeds_TH7_sq_11_0069": bool(best_2o > th7_2 + 1e-6),
        },
        "elapsed_s": float(time.perf_counter() - t0),
    }


def main() -> None:
    t0 = time.perf_counter()
    p1 = part1_p1h1_v3_phaseA()
    p2 = part2_shift_quotient_handoff()
    p3 = part3_multibox_5_3_overlap_diagnostic()

    rss_mib, vmp_mib = process_mem_mib()
    assert rss_mib < 1024.0, f"Peak RSS exceeded 1 GiB: {rss_mib:.1f} MiB"

    out = {
        "phase": "Wave3_PhaseA",
        "owner": "theorist-linear-hom",
        "hypotheses": ["P1-H1.v3", "P1-H2.v3", "Open_MultiBox_5_3"],
        "fixed_iter_deterministic": True,
        "wall_clock_caps_used": False,
        "bounds_semantics": "alpha(G_U)^(1/n) <= theta'(G_U)^(1/n) < TH7 (never Theta <= theta')",
        "quotient_scope_note": "7 * Las_2^+(C_7^4 / <(1,2,3,1)>) <= Las_2^+(C_7^4) is a LOWER bound on full Las_2^+(C_7^4), NEVER an upper bound on alpha(C_7^4)=108 or Theta(C_7)",
        "elapsed_s": float(time.perf_counter() - t0),
        "peak_rss_mib": float(rss_mib),
        "peak_vm_mib": float(vmp_mib),
        "th7": TH7,
        "th5": TH5,
        "part1_p1h1_v3_kappa_gap": p1,
        "part2_p1h2_v3_shift_quotient_handoff": p2,
        "part3_open_multibox_5_3_overlap": p3,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT_DIR / "p1_w3_phaseA_handoff.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {out['elapsed_s']:.2f}s | Peak RSS={rss_mib:.1f} MiB, VmPeak={vmp_mib:.1f} MiB")


if __name__ == "__main__":
    main()
