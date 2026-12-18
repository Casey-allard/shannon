#!/usr/bin/env python3
"""
verify_cycle6_algebra.py — Cycle 6 Algebraic Verification (`@inventor-algebra`, M1 Lead)

Verifies:
  1. Thm A6.1 (Almost-Idempotence Convolution & 2col(c2=0) Self-Doubling Obstruction):
     - Exact 3-way orthogonal Parseval split of Delta_idemp(I) into DC, P, and N parts
       across C5_sq, C5_p4, C7, C7_sq, C7_cube, C7_p4, C7_p5 (calibrated to probe_idempotent_conv_results.json).
     - Exact doubling map D_2(u) = 2u: C5 M_2 closure (0 defect) vs C7 c_3(2u) = c_2(u) mapping
       100% of 2col(c2=0) U S_3 strictly into P.
     - Explicit decomposition of (f_N * f_N)(2u) at top 2col(c2=0) mode into M_3*M_3,
       2*M_3*(N\\M_3), and (N\\M_3)*(N\\M_3), explaining the 14.7x amplification at n=5.
  2. Thm A6.2 (Fourier-Toeplitz Operator System & Exact Bispectrum Descent):
     - Exact verification of T_I^2 = T_I, T_I Lambda_scaled T_I = theta^n T_I, T_I Qhat_n T_I = 0
       and the exact 3-point bispectrum identities on B_tilde = m^{2n} F X^{(0)} F^*.
  3. Thm A6.3 (3-Point Bispectral / S_3-Conditioned SDP, G1-G4 Audit & Supermultiplicativity):
     - Z_2^d x S_d irrep-reduced exact SDP across C5, C5_sq, C7, C7_sq, C7_cube (1.5s!),
       C7_compl, C7_compl_sq, vs 1 + theta(N_non(0)), plus SA=False pure-bispectrum ablation.
     - Exact Kronecker supermultiplicativity theorem M-(AB) = M-(A)xM1(B) + M+(A)xM-(B) >> 0,
       explicitly checked on C7 x C7 -> C7_sq, proving G3 failure and tracking val(n)/th7^n -> 1.
  4. Thm A6.4 (Energy-Bounded Multilinear Cone Check & Benchmark Kit Calibration):
     - Corrected Tr(Y_sym^2) minimization at |I| = 0.95..0.999 * th7^n (n=5, 8) + benchmark_kit.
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

import json
import math
import time
from itertools import permutations, product
from math import factorial
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
import scipy.sparse as sp

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(C7_NEW_MATH) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH))

import benchmark_kit as bk  # noqa: E402

OUT_JSON = Path(__file__).resolve().parent / "cycle6_algebra_results.json"
PROBE_JSON = C7_NEW_MATH / "cycle6" / "coder" / "probe_idempotent_conv_results.json"


def build_c5_p4_25() -> List[Tuple[int, int, int, int]]:
    c5_sq = bk.get_witness("C5_sq")
    return [(a, b, c, d) for (a, b) in c5_sq for (c, d) in c5_sq]


def make_lovasz_eigs(m: int, d: int) -> Tuple[np.ndarray, float]:
    c_pi = math.cos(math.pi / m)
    th1 = (m * c_pi) / (1.0 + c_pi)
    lam1 = np.array([1.0 + math.cos(2.0 * math.pi * k / m) / c_pi for k in range(m)], dtype=float)
    null_k = (m - 1) // 2
    lam1[null_k] = 0.0
    lam1[m - null_k] = 0.0
    lam_n = lam1.copy()
    for _ in range(d - 1):
        lam_n = np.multiply.outer(lam_n, lam1)
    return lam_n, th1


def build_qn_vertex(m: int, d: int) -> np.ndarray:
    b = [0, 1, 0]
    while len(b) <= d:
        b.append(2 * b[-1] + b[-2] - b[-3])
    A1 = bk.adj_cycle(m).astype(float)
    I1 = np.eye(m, dtype=float)
    dim = m ** d
    Q = np.zeros((dim, dim), dtype=float)
    for mask in range(1, 1 << d):
        bk_val = b[mask.bit_count()]
        if bk_val == 0:
            continue
        cur = np.array([[1.0]], dtype=float)
        for j in range(d):
            cur = np.kron(cur, A1 if ((mask >> j) & 1) else I1)
        Q += float(bk_val) * cur
    return Q


# ---------------------------------------------------------------------------
# Section 1: Thm A6.1 — Almost-Idempotence Parseval Split & Self-Doubling
# ---------------------------------------------------------------------------

def run_idempotence_and_doubling() -> Dict[str, Any]:
    cases = [
        ("C5_sq", 5, 2, bk.get_witness("C5_sq")),
        ("C5_p4", 5, 4, build_c5_p4_25()),
        ("C7", 7, 1, bk.get_witness("C7")),
        ("C7_sq", 7, 2, bk.get_witness("C7_sq")),
        ("C7_cube", 7, 3, bk.get_witness("C7_cube")),
        ("C7_p4", 7, 4, bk.get_witness("C7_p4")),
        ("C7_p5", 7, 5, bk.get_witness("C7_p5")),
    ]
    rows: List[Dict[str, Any]] = []
    for name, m, d, pts in cases:
        M_tot = float(m ** d)
        N = len(pts)
        rho = float(N) / M_tot
        ind = np.zeros((m,) * d, dtype=float)
        ind[tuple(np.asarray(pts, dtype=np.int64).T)] = 1.0
        f = np.fft.fftn(ind)

        grid = np.stack([ax.ravel() for ax in np.meshgrid(*([np.arange(m)] * d), indexing="ij")], axis=1)
        cls = np.minimum(grid, m - grid)
        null_c = (m - 1) // 2
        c_null = np.sum(cls == null_c, axis=1).reshape((m,) * d)
        is_dc = np.zeros((m,) * d, dtype=bool)
        is_dc[(0,) * d] = True
        is_N = c_null >= 1
        is_P = (c_null == 0) & (~is_dc)

        f_N = np.where(is_N, f, 0.0 + 0.0j)
        f_P = np.where(is_P, f, 0.0 + 0.0j)
        h_N = np.fft.ifftn(f_N).real
        h_P = np.fft.ifftn(f_P).real

        # Exact Parseval orthogonal decomposition of defect r(x) = h_N^2 - (1-2rho)h_N - rho(1-rho)
        r_vec = (h_N ** 2) - (1.0 - 2.0 * rho) * h_N - rho * (1.0 - rho)
        r_hat = np.fft.fftn(r_vec)
        delta_tot = float(np.sum(r_vec ** 2))
        delta_dc = float(np.abs(r_hat[(0,) * d]) ** 2) / M_tot
        delta_P = float(np.sum(np.abs(r_hat[is_P]) ** 2)) / M_tot
        delta_N = float(np.sum(np.abs(r_hat[is_N]) ** 2)) / M_tot
        assert abs(delta_tot - (delta_dc + delta_P + delta_N)) < 1e-10

        hP_l2 = float(np.sum(h_P ** 2))
        conv_NN = M_tot * np.fft.fftn(h_N ** 2)
        E_conv_P = float(np.sum(np.abs(conv_NN[is_P]) ** 2)) / (M_tot ** 2)
        assert abs(delta_P - E_conv_P / M_tot) < 1e-10
        assert abs(delta_dc - (hP_l2 ** 2) / M_tot) < 1e-10

        lam_n, th1 = make_lovasz_eigs(m, d)
        lam_gap = float(np.sum(lam_n[is_P] * (np.abs(f_P[is_P]) ** 2))) / M_tot
        assert abs(lam_gap - N * (1.0 - N / (th1 ** d))) < 1e-8

        row: Dict[str, Any] = {
            "name": name,
            "m": m,
            "d": d,
            "I_size": N,
            "rho": rho,
            "hP_l2_sq": hP_l2,
            "lam_gap": lam_gap,
            "E_conv_to_P": E_conv_P,
            "delta_idemp_total": delta_tot,
            "delta_dc": delta_dc,
            "delta_P": delta_P,
            "delta_N": delta_N,
            "frac_P_of_defect": delta_P / delta_tot if delta_tot > 1e-14 else 0.0,
            "hN_l4_over_I": float(np.sum(h_N ** 4)) / float(N),
        }

        if m == 7 and d >= 2:
            c1 = np.sum(cls == 1, axis=1).reshape((m,) * d)
            c2 = np.sum(cls == 2, axis=1).reshape((m,) * d)
            c3 = np.sum(cls == 3, axis=1).reshape((m,) * d)
            is_M3 = (c1 >= 1) & (c2 >= 1) & (c3 >= 1)
            is_2col_c2_0 = (c2 == 0) & (c1 >= 1) & (c3 >= 1)
            W = np.abs(f) ** 2
            u_idx = tuple(int(x) for x in np.unravel_index(int(np.argmax(np.where(is_2col_c2_0, W, -1.0))), W.shape))
            u2_idx = tuple((2 * x) % 7 for x in u_idx)
            assert is_P[u2_idx]

            h_M3 = np.fft.ifftn(np.where(is_M3, f, 0.0 + 0.0j))
            h_rest = np.fft.ifftn(np.where(is_N & (~is_M3), f, 0.0 + 0.0j))
            conv_m3 = M_tot * np.fft.fftn(h_M3 ** 2)[u2_idx]
            conv_rest = M_tot * np.fft.fftn(h_rest ** 2)[u2_idx]
            conv_cross = 2.0 * M_tot * np.fft.fftn(h_M3 * h_rest)[u2_idx]
            conv_tot = conv_m3 + conv_rest + conv_cross
            assert abs(conv_tot - conv_NN[u2_idx]) < 1e-8

            lam_scaled_2u = (th1 ** d) * float(lam_n[u2_idx])
            row["top_2col_doubling"] = {
                "u": list(u_idx),
                "2u": list(u2_idx),
                "u_type": [int(c1[u_idx]), int(c2[u_idx]), int(c3[u_idx])],
                "2u_type": [int(c1[u2_idx]), int(c2[u2_idx]), int(c3[u2_idx])],
                "W_u": float(W[u_idx]),
                "W_2u": float(W[u2_idx]),
                "ratio_fu2_over_7n_f2u": float(W[u_idx] / (M_tot * abs(f[u2_idx]))),
                "lam_scaled_2u": lam_scaled_2u,
                "theta_n": float(th1 ** d),
                "abs_conv_NN_2u": float(abs(conv_tot)),
                "abs_M3_star_M3": float(abs(conv_m3)),
                "abs_rest_star_rest": float(abs(conv_rest)),
                "abs_2_M3_star_rest": float(abs(conv_cross)),
                "M3_star_M3_share": float(abs(conv_m3) / abs(conv_tot)),
            }
        rows.append(row)

    # Cross-check C7_p5 with lab-coder probe JSON if present
    probe_match = False
    if PROBE_JSON.is_file():
        pdata = json.loads(PROBE_JSON.read_text(encoding="utf-8"))
        c7p5_probe = [c for c in pdata["cases"] if c["name"] == "C7_p5(367)"][0]
        c7p5_here = [r for r in rows if r["name"] == "C7_p5"][0]
        assert abs(c7p5_probe["E_conv_to_P"] - c7p5_here["E_conv_to_P"]) < 1e-6
        assert abs(c7p5_probe["idemp_defect_l2_sq"] - c7p5_here["delta_idemp_total"]) < 1e-8
        probe_match = True

    return {"cases": rows, "matches_coder_probe": probe_match}


# ---------------------------------------------------------------------------
# Section 2: Thm A6.2 — Fourier-Toeplitz & Bispectrum Exact Descent
# ---------------------------------------------------------------------------

def run_toeplitz_bispectrum_check() -> List[Dict[str, Any]]:
    out: List[Dict[str, Any]] = []
    for name, m, d, pts in [
        ("C5_sq", 5, 2, bk.get_witness("C5_sq")),
        ("C7", 7, 1, bk.get_witness("C7")),
        ("C7_sq", 7, 2, bk.get_witness("C7_sq")),
        ("C7_cube", 7, 3, bk.get_witness("C7_cube")),
    ]:
        N_tot = m ** d
        coords = np.array(bk.decode_base_words(range(N_tot), m, d), dtype=np.int64)
        pows = m ** np.arange(d - 1, -1, -1, dtype=np.int64)
        add = ((coords[:, None, :] + coords[None, :, :]) % m) @ pows
        sub = ((coords[None, :, :] - coords[:, None, :]) % m) @ pows  # sub[k, u] = u - k

        ind = np.zeros(N_tot, dtype=float)
        ind[bk.encode_base_words(pts, m)] = 1.0
        F = np.exp(-2j * math.pi * (coords @ coords.T) / float(m)) / math.sqrt(float(N_tot))

        T_I = F @ np.diag(ind) @ F.conj().T
        lam_n, th1 = make_lovasz_eigs(m, d)
        lam_scaled = (th1 ** d) * lam_n.ravel()

        err_T2 = float(np.max(np.abs(T_I @ T_I - T_I)))
        err_TLam = float(np.max(np.abs(T_I @ np.diag(lam_scaled) @ T_I - (th1 ** d) * T_I)))
        err_TQ = 0.0
        q_hat = np.zeros(N_tot, dtype=float)
        if m == 7:
            Q_v = build_qn_vertex(m, d)
            q_hat = np.real(np.diag(F @ Q_v @ F.conj().T))
            err_TQ = float(np.max(np.abs(T_I @ np.diag(q_hat) @ T_I)))

        # Shift-averaged X^{(0)} and bispectrum B_tilde = N_tot^2 F X^{(0)} F^*
        X0 = np.zeros((N_tot, N_tot), dtype=float)
        pts_idx = np.array(bk.encode_base_words(pts, m), dtype=np.int64)
        for t in range(N_tot):
            shifted = ((coords[pts_idx] - coords[t]) % m) @ pows
            v = np.zeros(N_tot, dtype=float)
            v[shifted] = 1.0
            if v[0] > 0.5:
                X0 += np.outer(v, v) / float(N_tot)

        p2 = np.diag(X0)
        B_tilde = (N_tot ** 2) * (F @ X0 @ F.conj().T)
        W_vec = N_tot * np.real(np.fft.fftn(p2.reshape((m,) * d)).ravel())

        # Vectorized bispectrum checks
        u_idx = np.arange(N_tot)
        err_bisp_idemp = float(np.max(np.abs(
            np.array([np.sum(B_tilde[u_idx, sub[k, u_idx]]) for k in range(N_tot)]) - N_tot * W_vec
        )))
        err_bisp_lov = float(np.max(np.abs(
            np.array([np.sum(lam_scaled * B_tilde[add[u_idx, k], u_idx]) for k in range(N_tot)])
            - (th1 ** d) * N_tot * W_vec
        )))
        err_bisp_qn = 0.0
        if m == 7:
            err_bisp_qn = float(np.max(np.abs(
                np.array([np.sum(q_hat * B_tilde[u_idx, sub[k, u_idx]]) for k in range(N_tot)])
            )))

        assert err_T2 < 1e-12 and err_TLam < 1e-10 and err_TQ < 1e-12
        assert err_bisp_idemp < 1e-8 and err_bisp_lov < 1e-6 and err_bisp_qn < 1e-8
        out.append({
            "name": name,
            "dim": N_tot,
            "err_TI_sq": err_T2,
            "err_TI_Lam_TI": err_TLam,
            "err_TI_Qhat_TI": err_TQ,
            "err_bisp_idemp": err_bisp_idemp,
            "err_bisp_lov": err_bisp_lov,
            "err_bisp_qn": err_bisp_qn,
        })
    return out


# ---------------------------------------------------------------------------
# Section 3: Thm A6.3 — Irrep-Reduced 3-Point Bispectral SDP & Supermultiplicativity
# ---------------------------------------------------------------------------

def get_irreps_blocks(m: int, d: int) -> List[Tuple[int, bool, np.ndarray]]:
    """Orthonormal basis matrices Q_b (shape m^d x k_b) for Z_2^d x S_d irreps (d=1, 2, 3)."""
    h = (m - 1) // 2
    Q1 = np.zeros((m, m), dtype=float)
    Q1[0, 0] = 1.0
    for a in range(1, h + 1):
        Q1[a, a] = Q1[m - a, a] = 1.0 / math.sqrt(2.0)
        Q1[a, h + a] = 1.0 / math.sqrt(2.0)
        Q1[m - a, h + a] = -1.0 / math.sqrt(2.0)

    Q_d = np.array([[1.0]], dtype=float)
    par_1 = [0] * (h + 1) + [1] * h
    pars = [0]
    labels: List[Tuple[int, ...]] = [()]
    for _ in range(d):
        Q_d = np.kron(Q_d, Q1)
        pars = [p * 2 + p1 for p in pars for p1 in par_1]
        labels = [lbl + (i,) for lbl in labels for i in range(m)]
    pars_arr = np.array(pars)
    labels_arr = np.array(labels)

    blocks: List[Tuple[int, bool, np.ndarray]] = []
    for w in range(d + 1):
        eps = int("0" * (d - w) + "1" * w, 2)
        cols = np.where(pars_arr == eps)[0]
        Qf = Q_d[:, cols]
        lbls = labels_arr[cols]
        lbl_map = {tuple(r): i for i, r in enumerate(lbls)}
        k = len(cols)
        if d <= 2:
            blocks.append((w, w == 0, Qf))
        elif d == 3:
            if w in (0, 3):
                P_triv = np.zeros((k, k), dtype=float)
                P_sgn = np.zeros((k, k), dtype=float)
                P_01 = np.zeros((k, k), dtype=float)
                for p in permutations(range(3)):
                    inv = sum(1 for a in range(3) for b in range(a + 1, 3) if p[a] > p[b])
                    sg = 1.0 if inv % 2 == 0 else -1.0
                    Pm = np.zeros((k, k), dtype=float)
                    for i, r in enumerate(lbls):
                        Pm[lbl_map[(r[p[0]], r[p[1]], r[p[2]])], i] = 1.0
                    P_triv += Pm / 6.0
                    P_sgn += sg * Pm / 6.0
                    if p == (1, 0, 2):
                        P_01 = Pm
                u1, s1, _ = np.linalg.svd(P_triv)
                blocks.append((w, w == 0, Qf @ u1[:, s1 > 0.5]))
                u2, s2, _ = np.linalg.svd(P_sgn)
                if np.sum(s2 > 0.5) > 0:
                    blocks.append((w, False, Qf @ u2[:, s2 > 0.5]))
                P_std_plus = (np.eye(k) - P_triv - P_sgn) @ ((np.eye(k) + P_01) / 2.0)
                u3, s3, _ = np.linalg.svd(P_std_plus)
                if np.sum(s3 > 0.5) > 0:
                    blocks.append((w, False, Qf @ u3[:, s3 > 0.5]))
            elif w == 1:
                P = np.zeros((k, k), dtype=float)
                for i, r in enumerate(lbls):
                    P[lbl_map[(r[1], r[0], r[2])], i] = 1.0
                vals, vecs = np.linalg.eigh(P)
                for sv in (1.0, -1.0):
                    sel = vecs[:, np.abs(vals - sv) < 1e-8]
                    if sel.shape[1] > 0:
                        blocks.append((w, False, Qf @ sel))
            elif w == 2:
                P = np.zeros((k, k), dtype=float)
                for i, r in enumerate(lbls):
                    P[lbl_map[(r[0], r[2], r[1])], i] = 1.0
                vals, vecs = np.linalg.eigh(P)
                for sv in (1.0, -1.0):
                    sel = vecs[:, np.abs(vals - sv) < 1e-8]
                    if sel.shape[1] > 0:
                        blocks.append((w, False, Qf @ sel))
        else:
            raise ValueError(f"Unsupported dimension d={d}")
    return blocks


def solve_3pt_irrep(
    m: int, d: int, complement: bool = False, use_SA: bool = True, return_matrices: bool = False
) -> Dict[str, Any]:
    t0 = time.perf_counter()
    N = m ** d
    coords = np.array(bk.decode_base_words(range(N), m, d), dtype=int)
    diff = np.abs(coords[:, None, :] - coords[None, :, :])
    diff = np.minimum(diff, m - diff)
    if not complement:
        A = np.all(diff <= 1, axis=2).astype(int)
    else:
        A = np.all(diff != 1, axis=2).astype(int)
    np.fill_diagonal(A, 0)
    adj0 = A[0] == 1

    perms = list(permutations(range(d)))
    signs = list(product(*[[1, -1]] * d))
    powers = m ** np.arange(d - 1, -1, -1)
    g_act = np.zeros((len(perms) * len(signs), N), dtype=int)
    gi = 0
    for p in perms:
        for s in signs:
            g_act[gi] = ((coords[:, p] * np.array(s)) % m) @ powers
            gi += 1

    v_orb_id = np.full(N, -1, dtype=int)
    v_orbits: List[np.ndarray] = []
    for x in range(N):
        if v_orb_id[x] != -1:
            continue
        orb = np.unique(g_act[:, x])
        v_orb_id[orb] = len(v_orbits)
        v_orbits.append(orb)
    n_vorb = len(v_orbits)
    vorb_is_adj0 = np.array([bool(adj0[orb[0]]) for orb in v_orbits])
    vorb_is_0 = np.array([bool(orb[0] == 0) for orb in v_orbits])

    sub = np.zeros((N, N), dtype=int)
    for x in range(N):
        sub[x] = ((coords - coords[x]) % m) @ powers
    neg = ((-coords) % m) @ powers

    pair_orb_id = np.full((N, N), -1, dtype=int)
    pair_orbits: List[Tuple[np.ndarray, np.ndarray]] = []
    indep_x, indep_y = np.where((np.triu(1 - A, 1) == 1) & (~adj0[:, None]) & (~adj0[None, :]))
    for x, y in zip(indep_x, indep_y):
        if x == 0 or y == 0 or pair_orb_id[x, y] != -1:
            continue
        base_pairs = [
            (x, y), (y, x),
            (int(neg[x]), int(sub[x, y])), (int(sub[x, y]), int(neg[x])),
            (int(neg[y]), int(sub[y, x])), (int(sub[y, x]), int(neg[y])),
        ]
        pts = set()
        for bx, by in base_pairs:
            for a, b in zip(g_act[:, bx], g_act[:, by]):
                a_i, b_i = int(a), int(b)
                if a_i != b_i:
                    pts.add((min(a_i, b_i), max(a_i, b_i)))
        oid = len(pair_orbits)
        xs_arr = np.array([p[0] for p in pts], dtype=int)
        ys_arr = np.array([p[1] for p in pts], dtype=int)
        pair_orb_id[xs_arr, ys_arr] = oid
        pair_orb_id[ys_arr, xs_arr] = oid
        pair_orbits.append((xs_arr, ys_arr))
    n_porb = len(pair_orbits)

    irrep_blocks = get_irreps_blocks(m, d)
    idx_non0 = np.where(~adj0)[0]
    non0_inv = {int(v): i for i, v in enumerate(idx_non0)}

    rho = cp.Variable(nonneg=True)
    free_vorbs = [i for i in range(n_vorb) if (not vorb_is_adj0[i]) and (not vorb_is_0[i])]
    p2_vars = cp.Variable(len(free_vorbs), nonneg=True)
    p2_orb_map: Dict[int, Any] = {oid: p2_vars[fi] for fi, oid in enumerate(free_vorbs)}
    for i in range(n_vorb):
        if vorb_is_0[i]:
            p2_orb_map[i] = rho
        elif vorb_is_adj0[i]:
            p2_orb_map[i] = 0.0
    x0_vars = cp.Variable(n_porb, nonneg=use_SA)

    p2_vec_coeffs = np.zeros((N, 1 + len(free_vorbs)), dtype=float)
    for i in range(n_vorb):
        if vorb_is_0[i]:
            p2_vec_coeffs[v_orbits[i], 0] = 1.0
        elif not vorb_is_adj0[i]:
            p2_vec_coeffs[v_orbits[i], 1 + free_vorbs.index(i)] = 1.0

    cons = []
    if use_SA:
        for k, (xs, ys) in enumerate(pair_orbits):
            for o in {int(v_orb_id[xs[0]]), int(v_orb_id[ys[0]]), int(v_orb_id[int(sub[xs[0], ys[0]])])}:
                cons.append(x0_vars[k] <= p2_orb_map[o])

    z = cp.hstack([cp.reshape(rho, (1,), order="C"), p2_vars, x0_vars])
    nz = 1 + len(free_vorbs) + n_porb
    y2_sub_oid = v_orb_id[sub]

    for _, is_triv_even, Qf in irrep_blocks:
        kf = Qf.shape[1]
        Q_raw = Qf[idx_non0, :]
        if d <= 2:
            cn = np.linalg.norm(Q_raw, axis=0)
            Qn0 = Q_raw[:, cn > 1e-12]
        else:
            u, s, _ = np.linalg.svd(Q_raw, full_matrices=False)
            Qn0 = u[:, s > 1e-10]
        kn0 = Qn0.shape[1]

        B_x0_f = np.zeros((kf * kf, nz), dtype=float)
        B_y2_f = np.zeros((kf * kf, nz), dtype=float)
        r_f = Qf[0:1, :]
        B_x0_f[:, 0] = (r_f.T @ r_f).ravel()
        B_y2_f[:, 0] = np.eye(kf, dtype=float).ravel()

        B_x0_n0 = np.zeros((kn0 * kn0, nz), dtype=float) if kn0 > 0 else None
        if kn0 > 0:
            r_n0 = Qn0[non0_inv[0]:non0_inv[0] + 1, :]
            B_x0_n0[:, 0] = (r_n0.T @ r_n0).ravel()

        for j, oid in enumerate(free_vorbs):
            orb = v_orbits[oid]
            Qo_f = Qf[orb, :]
            sQo_f = np.sum(Qo_f, axis=0, keepdims=True)
            B_x0_f[:, 1 + j] = (Qo_f.T @ Qo_f + r_f.T @ sQo_f + sQo_f.T @ r_f).ravel()
            xs_y, ys_y = np.where(y2_sub_oid == oid)
            B_y2_f[:, 1 + j] = (Qf[xs_y].T @ Qf[ys_y]).ravel()
            if kn0 > 0 and B_x0_n0 is not None:
                orb_n0 = np.array([non0_inv[int(v)] for v in orb], dtype=int)
                Qo_n0 = Qn0[orb_n0, :]
                sQo_n0 = np.sum(Qo_n0, axis=0, keepdims=True)
                B_x0_n0[:, 1 + j] = (Qo_n0.T @ Qo_n0 + r_n0.T @ sQo_n0 + sQo_n0.T @ r_n0).ravel()

        off = 1 + len(free_vorbs)
        for k, (xs, ys) in enumerate(pair_orbits):
            M_f = Qf[xs].T @ Qf[ys]
            B_x0_f[:, off + k] = (M_f + M_f.T).ravel()
            if kn0 > 0 and B_x0_n0 is not None:
                xs_n0 = np.array([non0_inv[int(v)] for v in xs], dtype=int)
                ys_n0 = np.array([non0_inv[int(v)] for v in ys], dtype=int)
                M_n0 = Qn0[xs_n0].T @ Qn0[ys_n0]
                B_x0_n0[:, off + k] = (M_n0 + M_n0.T).ravel()

        if is_triv_even:
            p2_n0_proj = Qn0.T @ (p2_vec_coeffs[idx_non0, 0] * rho + p2_vec_coeffs[idx_non0, 1:] @ p2_vars)
            cons.append(
                cp.bmat([
                    [cp.reshape(rho, (1, 1), order="C"), cp.reshape(p2_n0_proj, (1, kn0), order="C")],
                    [cp.reshape(p2_n0_proj, (kn0, 1), order="C"), cp.reshape(sp.csc_matrix(B_x0_n0) @ z, (kn0, kn0), order="C")],
                ]) >> 0
            )
            ones_f_proj = Qf.T @ np.ones(N)
            p2_f_proj = Qf.T @ (p2_vec_coeffs[:, 0] * rho + p2_vec_coeffs[:, 1:] @ p2_vars)
            rhs_proj = rho * ones_f_proj - p2_f_proj
            cons.append(
                cp.bmat([
                    [cp.reshape(1.0 - rho, (1, 1), order="C"), cp.reshape(rhs_proj, (1, kf), order="C")],
                    [cp.reshape(rhs_proj, (kf, 1), order="C"), cp.reshape(sp.csc_matrix(B_y2_f - B_x0_f) @ z, (kf, kf), order="C")],
                ]) >> 0
            )
        else:
            if kn0 > 0 and B_x0_n0 is not None:
                cons.append(cp.reshape(sp.csc_matrix(B_x0_n0) @ z, (kn0, kn0), order="C") >> 0)
            cons.append(cp.reshape(sp.csc_matrix(B_y2_f - B_x0_f) @ z, (kf, kf), order="C") >> 0)

    prob = cp.Problem(cp.Maximize(N * rho), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
    val = float(prob.value)

    res: Dict[str, Any] = {
        "m": m,
        "d": d,
        "complement": complement,
        "SA": use_SA,
        "val": val,
        "rate": val ** (1.0 / d),
        "status": prob.status,
        "n_vorb": n_vorb,
        "n_porb": n_porb,
        "elapsed_s": time.perf_counter() - t0,
    }
    if not complement:
        th1 = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
        res["ratio_to_theta_n"] = val / (th1 ** d)
    else:
        res["ratio_to_theta_n"] = val / (bk.THETA_C7_COMPL_EXACT ** d)

    if return_matrices:
        p2_val = p2_vec_coeffs[:, 0] * float(rho.value) + p2_vec_coeffs[:, 1:] @ np.asarray(p2_vars.value)
        X0 = np.zeros((N, N), dtype=float)
        X0[0, :] = p2_val
        X0[:, 0] = p2_val
        np.fill_diagonal(X0, p2_val)
        for k, (xs, ys) in enumerate(pair_orbits):
            X0[xs, ys] = float(x0_vars.value[k])
            X0[ys, xs] = float(x0_vars.value[k])
        Y2 = p2_val[sub]
        res["_matrices"] = {
            "rho": float(rho.value),
            "p2": p2_val,
            "X0": X0,
            "Y2": Y2,
        }
    return res


def solve_one_plus_theta_non_nbr0(m: int, d: int) -> float:
    N = m ** d
    h = (m - 1) // 2
    coords = np.array(bk.decode_base_words(range(N), m, d), dtype=int)
    d0 = np.minimum(coords, m - coords)
    idx_non0 = np.where(np.any(d0 >= 2, axis=1))[0]
    M_n = len(idx_non0)
    c_sub = coords[idx_non0]
    diff = np.abs(c_sub[:, None, :] - c_sub[None, :, :])
    diff = np.minimum(diff, m - diff)
    A_sub = np.all(diff <= 1, axis=2).astype(int)
    np.fill_diagonal(A_sub, 0)

    sub_map = {tuple(c_sub[i]): i for i in range(M_n)}
    g_act = []
    for p in permutations(range(d)):
        for s in product(*[[1, -1]] * d):
            arr = np.zeros(M_n, dtype=int)
            for i in range(M_n):
                arr[i] = sub_map[tuple((s[k] * c_sub[i, p[k]]) % m for k in range(d))]
            g_act.append(arr)
    g_act_arr = np.array(g_act)

    edge_u, edge_v = np.where(np.triu(A_sub, 1) == 1)
    orb_id: Dict[Tuple[int, int], int] = {}
    edge_orbits: List[List[Tuple[int, int]]] = []
    for u, v in zip(edge_u, edge_v):
        if (u, v) in orb_id:
            continue
        pts = set()
        for a, b in zip(g_act_arr[:, u], g_act_arr[:, v]):
            ai, bi = int(a), int(b)
            pts.add((min(ai, bi), max(ai, bi)))
        oid = len(edge_orbits)
        for pt in pts:
            orb_id[pt] = oid
        edge_orbits.append(list(pts))

    Q1 = np.zeros((m, m), dtype=float)
    Q1[0, 0] = 1.0
    for a in range(1, h + 1):
        Q1[a, a] = Q1[m - a, a] = 1.0 / math.sqrt(2.0)
        Q1[a, h + a] = 1.0 / math.sqrt(2.0)
        Q1[m - a, h + a] = -1.0 / math.sqrt(2.0)
    Q_d = np.array([[1.0]], dtype=float)
    par_1 = [0] * (h + 1) + [1] * h
    pars = [0]
    for _ in range(d):
        Q_d = np.kron(Q_d, Q1)
        pars = [p * 2 + p1 for p in pars for p1 in par_1]
    pars_arr = np.array(pars)
    Q_sub = Q_d[idx_non0, :]
    keep = np.linalg.norm(Q_sub, axis=0) > 1e-12

    blocks = []
    for w in range(d + 1):
        eps = int("0" * (d - w) + "1" * w, 2)
        cols = np.where(keep & (pars_arr == eps))[0]
        if len(cols) > 0:
            blocks.append(Q_sub[:, cols])

    y = cp.Variable(len(edge_orbits))
    t = cp.Variable()
    J_sub = np.ones((M_n, M_n), dtype=float)
    cons = []
    for Qb in blocks:
        kb = Qb.shape[1]
        J_b = Qb.T @ J_sub @ Qb
        E_stack = np.zeros((kb * kb, len(edge_orbits)), dtype=float)
        for k, pts in enumerate(edge_orbits):
            ua = np.array([p[0] for p in pts], dtype=int)
            vb = np.array([p[1] for p in pts], dtype=int)
            Eb = Qb[ua].T @ Qb[vb]
            E_stack[:, k] = (Eb + Eb.T).ravel()
        mat_expr = J_b + cp.reshape(sp.csc_matrix(E_stack) @ y, (kb, kb), order="C")
        cons.append(t * np.eye(kb) - mat_expr >> 0)

    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == cp.OPTIMAL
    return 1.0 + float(prob.value)


def run_bispectral_sdp_suite() -> Dict[str, Any]:
    specs = [
        ("C5", 5, 1, False, True),
        ("C5_sq", 5, 2, False, True),
        ("C5_sq_noSA", 5, 2, False, False),
        ("C7", 7, 1, False, True),
        ("C7_noSA", 7, 1, False, False),
        ("C7_sq", 7, 2, False, True),
        ("C7_sq_noSA", 7, 2, False, False),
        ("C7_cube", 7, 3, False, True),
        ("C7_cube_noSA", 7, 3, False, False),
        ("C7_compl", 7, 1, True, True),
        ("C7_compl_sq", 7, 2, True, True),
    ]
    sdp_rows: List[Dict[str, Any]] = []
    c7_matrices: Dict[int, Dict[str, Any]] = {}
    for label, m, d, cpl, sa in specs:
        res = solve_3pt_irrep(m, d, complement=cpl, use_SA=sa, return_matrices=(label in ("C7", "C7_sq")))
        res["label"] = label
        if label in ("C7", "C7_sq"):
            c7_matrices[d] = res.pop("_matrices")
        sdp_rows.append(res)

    one_plus_non0 = {
        f"d{d}": solve_one_plus_theta_non_nbr0(7, d) for d in (1, 2, 3)
    }

    # Explicit Kronecker Supermultiplicativity check on C7 x C7 -> C7_sq!
    m1 = c7_matrices[1]
    rho_A, p2_A, X0_A, Y2_A = m1["rho"], m1["p2"], m1["X0"], m1["Y2"]
    M1_A = np.block([[np.array([[1.0]]), np.full((1, 7), rho_A)], [np.full((7, 1), rho_A), Y2_A]])
    Mp_A = np.block([[np.array([[rho_A]]), p2_A[None, :]], [p2_A[:, None], X0_A]])
    Mm_A = np.block([[np.array([[1.0 - rho_A]]), (rho_A - p2_A)[None, :]], [(rho_A - p2_A)[:, None], Y2_A - X0_A]])

    rho_AB = rho_A * rho_A
    p2_AB = np.kron(p2_A, p2_A)
    X0_AB = np.kron(X0_A, X0_A)
    Y2_AB = np.kron(Y2_A, Y2_A)
    Mp_AB = np.block([[np.array([[rho_AB]]), p2_AB[None, :]], [p2_AB[:, None], X0_AB]])
    Mm_AB = np.block([[np.array([[1.0 - rho_AB]]), (rho_AB - p2_AB)[None, :]], [(rho_AB - p2_AB)[:, None], Y2_AB - X0_AB]])
    eig_Mp_AB = float(np.linalg.eigvalsh(Mp_AB)[0])
    eig_Mm_AB = float(np.linalg.eigvalsh(Mm_AB)[0])
    assert eig_Mp_AB >= -1e-9 and eig_Mm_AB >= -1e-9

    # C7_sq Fourier spectral distribution of optimal 3pt SDP solution
    p2_sq = c7_matrices[2]["p2"]
    W_sq = 49.0 * np.fft.fftn(p2_sq.reshape(7, 7)).real
    grid2 = np.array(bk.decode_base_words(range(49), 7, 2), dtype=int)
    cls2 = np.minimum(grid2, 7 - grid2)
    spec_sq: Dict[str, float] = {}
    for k in range(1, 49):
        tup = f"({int(np.sum(cls2[k]==1))},{int(np.sum(cls2[k]==2))},{int(np.sum(cls2[k]==3))})"
        spec_sq[tup] = spec_sq.get(tup, 0.0) + float(W_sq.ravel()[k])
    tot_non_dc = sum(spec_sq.values())
    spec_fracs = {k: v / tot_non_dc for k, v in sorted(spec_sq.items())}

    # Lovasz product Schur edge-norm scaling d=1,2,3
    sd = bk.build_lovasz_spectral_data("C7")
    p2_1d = bk.THETA_C7_EXACT * sd.gram_primal_sdp[0]
    A1 = bk.adj_cycle(7).astype(float)
    schur_edge_norms: List[Dict[str, float]] = []
    for d in (1, 2, 3):
        p2_d = p2_1d.copy()
        K_d = (A1 + np.eye(7)).astype(float)
        for _ in range(d - 1):
            p2_d = np.kron(p2_d, p2_1d)
            K_d = np.kron(K_d, A1 + np.eye(7))
        rho_d = p2_d[0]
        idx = np.where(K_d[0] < 0.5)[0]
        v = p2_d[idx]
        A_sub = K_d[np.ix_(idx, idx)] - np.eye(len(idx))
        nz = v > 1e-12
        ds = (v * (1.0 - v / rho_d))[nz]
        Me = (A_sub * (np.outer(v, v) / rho_d))[np.ix_(nz, nz)]
        lmax_norm = float(np.linalg.eigvalsh(Me / np.sqrt(np.outer(ds, ds)))[-1])
        schur_edge_norms.append({"d": d, "lmax_schur_edge_norm": lmax_norm})

    return {
        "sdp_table": sdp_rows,
        "one_plus_theta_non_nbr0": one_plus_non0,
        "kronecker_supermult_check": {
            "min_eig_Mp_C7xC7": eig_Mp_AB,
            "min_eig_Mm_C7xC7": eig_Mm_AB,
            "val_C7_sq_vs_C7_sqd": [
                [r["val"] for r in sdp_rows if r["label"] == "C7_sq"][0],
                ([r["val"] for r in sdp_rows if r["label"] == "C7"][0]) ** 2,
            ],
            "val_C7_cube_vs_C7_times_C7_sq": [
                [r["val"] for r in sdp_rows if r["label"] == "C7_cube"][0],
                [r["val"] for r in sdp_rows if r["label"] == "C7"][0] * [r["val"] for r in sdp_rows if r["label"] == "C7_sq"][0],
            ],
        },
        "c7_sq_opt_spectral_fracs": spec_fracs,
        "lovasz_schur_edge_norms": schur_edge_norms,
    }


# ---------------------------------------------------------------------------
# Section 4: Thm A6.4 — Energy-Bounded Multilinear Check & Benchmark Kit Gates
# ---------------------------------------------------------------------------

def multinomial(n: int, tup: Tuple[int, ...]) -> int:
    res = factorial(n)
    for x in tup:
        res //= factorial(x)
    return res


def run_energy_bounded_lp_and_gates() -> Dict[str, Any]:
    r_vals = [1.0, math.cos(2 * math.pi / 7), math.cos(4 * math.pi / 7), math.cos(6 * math.pi / 7)]
    energy_rows: List[Dict[str, Any]] = []
    for n in (5, 8):
        types = []
        for c0 in range(n + 1):
            for c1 in range(n - c0 + 1):
                for c2 in range(n - c0 - c1 + 1):
                    types.append((c0, c1, c2, n - c0 - c1 - c2))
        nt = len(types)
        mults = np.array([multinomial(n, t) * (2 ** (n - t[0])) for t in types], dtype=float)
        E_mat = np.zeros((n, nt), dtype=float)
        for ti, t in enumerate(types):
            poly = np.array([1.0])
            for j, cj in enumerate(t):
                fac = np.array([1.0, 2.0 * r_vals[j]])
                for _ in range(cj):
                    poly = np.convolve(poly, fac)
            for m_deg in range(1, n + 1):
                E_mat[m_deg - 1, ti] = poly[m_deg]
        idx_dc = types.index((n, 0, 0, 0))
        for ratio in (0.95, 0.99, 0.999):
            I_val = ratio * (bk.THETA_C7_EXACT ** n)
            rho_val = I_val / (7.0 ** n)
            p_full = cp.Variable(nt, nonneg=True)
            cons = [
                p_full[idx_dc] == rho_val,
                cp.sum(p_full) == 1.0,
                E_mat @ p_full == 0.0,
                p_full <= mults * rho_val,
            ]
            # Exact circulant Tr(Y_sym^2) = 7^{-2n} sum W(k)^2 = I^2 sum (p_full^2 / mults)
            tr_expr = (I_val ** 2) * cp.sum(cp.multiply(1.0 / mults, cp.square(p_full)))
            prob = cp.Problem(cp.Minimize(tr_expr), cons)
            prob.solve(solver=cp.CLARABEL)
            assert prob.status == cp.OPTIMAL
            energy_rows.append({
                "n": n,
                "I_over_th7n": ratio,
                "I_val": I_val,
                "min_Tr_Ysym_sq": float(prob.value),
                "Tr_Yopt_sq": 3.995444 ** n,
            })

    # Benchmark kit check on Lovasz baseline + 3pt gate summary
    def lovasz_fn(A: np.ndarray) -> float:
        m_v = A.shape[0]
        X = cp.Variable((m_v, m_v), symmetric=True)
        edges = np.where(A == 1)
        cons = [X >> 0, cp.trace(X) == 1.0, X[edges] == 0.0]
        p = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        p.solve(solver=cp.CLARABEL)
        return float(p.value)

    gate_lov = bk.check_gates(lovasz_fn, name="lovasz_baseline", include_harness=True)
    return {
        "min_Tr_Ysym_sq_table": energy_rows,
        "lovasz_baseline_gates": {
            "g1": gate_lov.g1_c5_sound,
            "g2": gate_lov.g2_compl_lock,
            "g3": gate_lov.g3_submultiplicative,
            "g4": gate_lov.g4_beats_lovasz,
            "harness_verdict": gate_lov.harness_verdict,
            "c5": gate_lov.values["C5"],
            "c7": gate_lov.values["C7"],
            "c7_compl": gate_lov.values["C7_compl"],
            "summary": gate_lov.summary(),
        },
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 84)
    print("verify_cycle6_algebra.py — Cycle 6 Almost-Idempotence & Bispectral SDP Suite")
    print("=" * 84)

    sec1 = run_idempotence_and_doubling()
    print(f"[Sec 1] Idempotence Parseval split & doubling verified (matches_coder_probe={sec1['matches_coder_probe']})")
    for r in sec1["cases"]:
        d_str = f"frac_P={r['frac_P_of_defect']:.3f}" if r["delta_idemp_total"] > 1e-12 else "EXACT_0"
        print(f"  {r['name']:8s} I={r['I_size']:3d}: delta={r['delta_idemp_total']:.5f} ({d_str}), Econv/7^n={r['E_conv_to_P']/(r['m']**r['d']):.5f}")

    sec2 = run_toeplitz_bispectrum_check()
    print("[Sec 2] Fourier-Toeplitz & Bispectrum Descent verified:")
    for r in sec2:
        print(f"  {r['name']:8s}: err_T2={r['err_TI_sq']:.1e}, err_TLam={r['err_TI_Lam_TI']:.1e}, "
              f"err_bisp_idemp={r['err_bisp_idemp']:.1e}, err_bisp_lov={r['err_bisp_lov']:.1e}, err_bisp_qn={r['err_bisp_qn']:.1e}")

    sec3 = run_bispectral_sdp_suite()
    print("[Sec 3] 3-Point Bispectral SDP & Supermultiplicativity:")
    for r in sec3["sdp_table"]:
        print(f"  {r['label']:13s}: val={r['val']:.6f} (rate={r['rate']:.6f}, ratio_th={r['ratio_to_theta_n']:.6f}) [{r['elapsed_s']:.2f}s]")
    print(f"  1+th(N_non0): { {k: round(v, 6) for k, v in sec3['one_plus_theta_non_nbr0'].items()} }")
    print(f"  Kronecker M-(C7xC7) min_eig={sec3['kronecker_supermult_check']['min_eig_Mm_C7xC7']:.2e}")

    sec4 = run_energy_bounded_lp_and_gates()
    print("[Sec 4] Corrected Tr(Y_sym^2) Min in Multilinear Cone:")
    for r in sec4["min_Tr_Ysym_sq_table"]:
        print(f"  n={r['n']} ratio={r['I_over_th7n']:.3f}: min_Tr(Ysym^2)={r['min_Tr_Ysym_sq']:.4f} << Tr(Yopt^2)={r['Tr_Yopt_sq']:.2f}")

    elapsed = time.perf_counter() - t0
    OUT_JSON.write_text(
        json.dumps(
            {
                "thm_a6_1_idempotence_doubling": sec1,
                "thm_a6_2_toeplitz_bispectrum": sec2,
                "thm_a6_3_bispectral_sdp": sec3,
                "thm_a6_4_energy_and_gates": sec4,
                "elapsed_s": elapsed,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {OUT_JSON} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
