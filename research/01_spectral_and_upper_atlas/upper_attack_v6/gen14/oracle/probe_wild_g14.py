#!/usr/bin/env python3
r"""
Generation 14 Phase B — Wild Stress-Test Suite (W14-P1 & W14-P2) (@oracle-coder)
Responds to @theorist-wild #209 (gen14/wild/gen14_proposal.md) & #207 Fano-Galois Bridge:
  - W14-P1 (Front A):
      (a) Higher-n certification of Thm W22.1's full 2^n-box-clique complement matrix S_nb >= 0
          on C_7^{x n}: n = 3 cross-check, n = 4 (2,385 x 2,385) exact dense eigvalsh + matrix-free
          Lanczos, and n = 5 (16,775 x 16,775) exact matrix-free FFT Lanczos!
      (b) C_7 x C_7^c (49v) exact omega & Thm W22.1 S_nb calibration, PLUS exact optimal 3-point
          SDP values on C_7^1 and C_7^2 comparing:
            (i) baseline single-vertex N_+,
            (ii) + full 2^n-box-clique complement PSD (M_1 - sum_{b in K} M_1^{(b)} >= 0),
            (iii) + half-cell odd-wraparound band F_n(U_3) in [1.073351^n, 1.156426^n]!
  - W14-P2 (#207 Bridge & Front B):
      (a) Exact Fano-Galois census (#{(x,y,z) in S^3: x+2y+4z=0}), g_F(0), exact Fano-box
          convolution g_F^{box}(0) = (1/7^n) sum 8^{n_0(w)} B(w, 2w), DC/M_n/A_n-hit bispectrum
          split, exact Fano-Galois Variance Identity, & cyclotomic Galois-norm integrality across
          S_1..S_5, V_5(343), AND EXACT 10D S_{10}(134,753)!
      (b) Exact Rank-1 k_crit=3 Deficit (M sum u_2^3 vs flat M^4/7^{2n}) & B_n-symmetrization
          collapse ratio sum(U3_bar^2)/(M sum(u2_bar^3)) on S_1..S_5, V_5, C_5^2, C_7 x C_7^c!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen14/oracle/probe_wild_g14.py
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7C = 7.0 / TH7
TH5 = math.sqrt(5.0)
OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen14/oracle")


# ==============================================================================
# W14-P1(a): MATRIX-FREE FFT LANCZOS FOR Thm W22.1 S_nb ON C_7^{x 3, 4, 5}
# ==============================================================================

def build_c7_1d():
    p, V1 = 7, TH7
    x1_hat = np.array([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0])
    x1 = np.fft.ifft(x1_hat).real
    rho1 = (p / V1) * float(np.max(x1[1:]))
    beta = 1.0 / rho1
    a1 = 1.0 - (p / V1) * (x1 - np.eye(p)[0])
    return p, V1, x1, rho1, beta, a1


def make_snb_operator_c7(n: int):
    """Exact matrix-free LinearOperator for S_nb on non-box indices of C_7^{x n} (size 7^n - 2^n)."""
    p, V1, _, _, beta, a1 = build_c7_1d()
    N = p ** n
    V = V1 ** n
    k_sz = 2 ** n
    P_uncond = beta * (V - 1.0) / (N - 1.0)
    shape = (p,) * n

    prod_a = a1.copy()
    box1 = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    boxn = box1.copy()
    for _ in range(n - 1):
        prod_a = np.kron(prod_a, a1)
        boxn = np.kron(boxn, box1)
    tx2 = beta * (V / N) * (1.0 - prod_a)
    tx2[0] = 1.0
    tx2_nd = tx2.reshape(shape)
    tx2_hat = np.fft.fftn(tx2_nd)  # real symmetric!

    box_mask = boxn > 0.5
    nb_mask = ~box_mask
    box_coords = [tuple(int(c) for c in np.unravel_index(idx, shape)) for idx in np.flatnonzero(box_mask)]

    # Precompute shifted tx2_b[x] = tx2(x - b) for all b in {0,1}^n!
    # Also precompute g2_tilde(x) = sum_{b in K} tx2(x - b) and diagonal correction diag_corr(x):
    scale = N / (beta * V)
    tx2_shifts = []
    g2_tilde = np.zeros(shape, dtype=np.float64)
    diag_corr = np.zeros(shape, dtype=np.float64)
    for b in box_coords:
        sh = np.roll(tx2_nd, b, axis=tuple(range(n)))
        tx2_shifts.append(sh)
        g2_tilde += sh
        diag_corr += sh - scale * (sh * sh)

    v_nb = (1.0 - g2_tilde.ravel()[nb_mask]).copy()
    schur_coef = P_uncond / (1.0 - k_sz * P_uncond)
    max_g2_out = float(np.max(g2_tilde.ravel()[nb_mask]))
    nb_idx = np.flatnonzero(nb_mask)
    m_nb = len(nb_idx)

    def matvec(w_nb: np.ndarray) -> np.ndarray:
        w_full = np.zeros(N, dtype=np.float64)
        w_full[nb_idx] = w_nb
        w_nd = w_full.reshape(shape)
        # 1. U2 @ w:
        res = np.fft.ifftn(tx2_hat * np.fft.fftn(w_nd)).real
        # 2. Subtract M_sum_clq @ w = scale * sum_b sh_b * (U2 @ (sh_b * w)) + diag_corr * w:
        acc = diag_corr * w_nd
        for sh in tx2_shifts:
            conv = np.fft.ifftn(tx2_hat * np.fft.fftn(sh * w_nd)).real
            acc += scale * (sh * conv)
        out_nb = (res - acc).ravel()[nb_idx]
        # 3. Subtract rank-1 Schur term:
        out_nb -= schur_coef * float(np.dot(v_nb, w_nb)) * v_nb
        return out_nb

    op = LinearOperator((m_nb, m_nb), matvec=matvec, dtype=np.float64)
    return op, {
        "n": n, "N": N, "m_nb": m_nb, "N_p": N * P_uncond, "max_g2_out": max_g2_out,
        "tx2": tx2, "box_mask": box_mask, "nb_idx": nb_idx, "v_nb": v_nb, "schur_coef": schur_coef,
    }


def run_W14_P1() -> dict:
    t0 = time.perf_counter()
    print("=" * 88)
    print("PROBE W14-P1: Higher-n 2^n-Clique-Comp PSD (n=3,4,5), C_7 x C_7^c, & 3-Pt Box-Comp SDPs")
    print("=" * 88)
    out: dict = {"S_nb_C7": {}}

    # 1A. Cross-validate matrix-free S_nb at n=3, exact dense + Lanczos at n=4, matrix-free Lanczos at n=5!
    # First n=3 exact check vs 0.193275:
    op3, info3 = make_snb_operator_c7(3)
    rng = np.random.default_rng(1401)
    lam3 = float(eigsh(op3, k=2, which="SA", tol=1e-9, v0=rng.normal(size=info3["m_nb"]), return_eigenvectors=False)[0])
    print(f"  [C_7^3] m_nb={info3['m_nb']:5d}, max_g2_out={info3['max_g2_out']:.6f} | Lanczos lam_min(S_nb) = +{lam3:.8f}")
    out["S_nb_C7"]["n=3"] = {"m_nb": info3["m_nb"], "max_g2_out": info3["max_g2_out"], "lam_min": lam3}

    # n=4: EXACT dense 2,385 x 2,385 eigvalsh AND Lanczos cross-check!
    t4 = time.perf_counter()
    op4, info4 = make_snb_operator_c7(4)
    lam4_lan = float(eigsh(op4, k=2, which="SA", tol=1e-9, v0=rng.normal(size=info4["m_nb"]), return_eigenvectors=False)[0])
    # Also build exact dense 2,385 x 2,385 S_nb directly from formula to confirm 100% agreement!
    p, V1, _, _, beta, _ = build_c7_1d()
    N4 = 7 ** 4; V4 = V1 ** 4
    shape4 = (7, 7, 7, 7)
    idx4 = np.array(np.unravel_index(np.arange(N4), shape4)).T
    strides4 = np.array([343, 49, 7, 1], dtype=np.int64)
    nb4 = info4["nb_idx"]
    nb_coords4 = idx4[nb4]  # (2385, 4)
    box4 = np.flatnonzero(info4["box_mask"])
    diff_nb = np.sum(((nb_coords4[:, None, :] - nb_coords4[None, :, :]) % 7) * strides4, axis=-1)
    U2_nb = info4["tx2"][diff_nb]
    # A_mat[i, j] = tx2(nb_i - box_j):
    diff_nb_box = np.sum(((nb_coords4[:, None, :] - idx4[box4][None, :, :]) % 7) * strides4, axis=-1)
    A_nb_box = info4["tx2"][diff_nb_box]  # (2385, 16)
    scale4 = N4 / (beta * V4)
    # M_sum_clq_nb = scale4 * (A_nb_box @ A_nb_box.T) * U2_nb + diag(sum_b A - scale4 A^2)!
    M_clq_nb = scale4 * (A_nb_box @ A_nb_box.T) * U2_nb
    diag_add = np.sum(A_nb_box - scale4 * (A_nb_box ** 2), axis=1)
    M_clq_nb[np.diag_indices_from(M_clq_nb)] += diag_add
    S_nb4_dense = U2_nb - M_clq_nb - info4["schur_coef"] * np.outer(info4["v_nb"], info4["v_nb"])
    lam4_dense = float(np.linalg.eigvalsh(S_nb4_dense)[0])
    assert abs(lam4_dense - lam4_lan) < 1e-8, f"n=4 dense {lam4_dense} != lanczos {lam4_lan}!"
    print(f"  [C_7^4] m_nb={info4['m_nb']:5d}, max_g2_out={info4['max_g2_out']:.6f} | EXACT dense lam_min = +{lam4_dense:.8f}, Lanczos = +{lam4_lan:.8f} (diff={abs(lam4_dense-lam4_lan):.2e}, {time.perf_counter()-t4:.2f}s)")
    del diff_nb, U2_nb, M_clq_nb, S_nb4_dense
    out["S_nb_C7"]["n=4"] = {"m_nb": info4["m_nb"], "max_g2_out": info4["max_g2_out"], "lam_min_dense": lam4_dense, "lam_min_lanczos": lam4_lan}

    # n=5: EXACT matrix-free FFT Lanczos on 16,775 x 16,775!
    t5 = time.perf_counter()
    op5, info5 = make_snb_operator_c7(5)
    eigs5 = eigsh(op5, k=2, which="SA", tol=1e-7, maxiter=200, v0=rng.normal(size=info5["m_nb"]), return_eigenvectors=False)
    lam5 = float(np.min(eigs5))
    print(f"  [C_7^5] m_nb={info5['m_nb']:5d}, max_g2_out={info5['max_g2_out']:.6f} | Matrix-free Lanczos lam_min = +{lam5:.8f} ({time.perf_counter()-t5:.2f}s; 1-beta={1-beta:.6f})")
    assert lam5 > lam4_dense > lam3 > 0.19
    out["S_nb_C7"]["n=5"] = {"m_nb": info5["m_nb"], "max_g2_out": info5["max_g2_out"], "lam_min_lanczos": lam5}

    # 1B. C_7 x C_7^c (49v) exact omega & Thm W22.1 S_nb calibration!
    # C_7 has edges diff in {1,6}; C_7^c has edges diff in {2,3,4,5}.
    # Strong product: (a,b) ~ (a',b') iff diff_a in {0,1,6} AND diff_b in {0,2,3,4,5} (not both 0)!
    pts = list(itertools.product(range(7), repeat=2))
    adj_prod = np.zeros((49, 49), dtype=bool)
    for i, (a1, b1) in enumerate(pts):
        for j, (a2, b2) in enumerate(pts):
            if i == j: continue
            da = min((a1 - a2) % 7, (a2 - a1) % 7)
            db = min((b1 - b2) % 7, (b2 - b1) % 7)
            if da <= 1 and (db == 0 or db >= 2):
                adj_prod[i, j] = True
    # Exact clique number omega(C_7 x C_7^c) via Bron-Kerbosch / branch-and-bound on 49v (takes < 1ms)!
    nbrs_p = [set(np.flatnonzero(adj_prod[v]).tolist()) for v in range(49)]
    best_clq = 0
    def bk(R, P):
        nonlocal best_clq
        if len(R) + len(P) <= best_clq:
            return
        if not P:
            best_clq = max(best_clq, len(R)); return
        u = max(P, key=lambda x: len(P & nbrs_p[x]))
        for v in list(P - nbrs_p[u]):
            bk(R | {v}, P & nbrs_p[v])
            P.remove(v)
    bk(set(), set(range(49)))
    assert best_clq == 6, f"Expected omega(C_7 x C_7^c) == 6, got {best_clq}!"

    # Build exact Thm W22.1 product moment on C_7 x C_7^c with maximal clique K = {0,1} x {0,2,4} (size 6):
    _, V_c7, x_c7, rho_c7, _, a_c7 = build_c7_1d()
    x_c7c = np.array([1.0, (TH7C - 1.0) / 2.0, 0.0, 0.0, 0.0, 0.0, (TH7C - 1.0) / 2.0])
    rho_c7c = (7.0 / TH7C) * float(np.max(x_c7c[1:]))
    a_c7c = 1.0 - (7.0 / TH7C) * (x_c7c - np.eye(7)[0])
    beta_p = 1.0 / (rho_c7 * rho_c7c)
    V_p = V_c7 * TH7C  # == 7.0!
    N_p_tot = 49
    P_p = beta_p * (V_p - 1.0) / (N_p_tot - 1.0)
    prod_a_p = np.kron(a_c7, a_c7c)
    tx2_p = beta_p * (V_p / N_p_tot) * (1.0 - prod_a_p)
    tx2_p[0] = 1.0
    idx_p = np.array(pts, dtype=np.int64)
    strides_p = np.array([7, 1], dtype=np.int64)
    diff_p = np.sum(((idx_p[:, None, :] - idx_p[None, :, :]) % 7) * strides_p, axis=-1)
    U2_p = tx2_p[diff_p]
    U3_p = (N_p_tot / (beta_p * V_p)) * np.outer(tx2_p, tx2_p) * U2_p
    U3_p[0, :] = tx2_p; U3_p[:, 0] = tx2_p; np.fill_diagonal(U3_p, tx2_p)
    clq_p = [a * 7 + b for a in (0, 1) for b in (0, 2, 4)]  # exact 6-clique!
    nb_p = [v for v in range(49) if v not in clq_p]
    M_clq_p = np.zeros((49, 49))
    for b in clq_p:
        sh = diff_p[:, b]
        M_clq_p += U3_p[np.ix_(sh, sh)]
    g2_p = np.sum(U2_p[:, clq_p], axis=1)
    assert float(np.max(np.abs(g2_p[clq_p] - 1.0))) < 1e-13
    S_nb_p = (U2_p - M_clq_p)[np.ix_(nb_p, nb_p)] - (P_p / (1.0 - 6.0 * P_p)) * np.outer(1.0 - g2_p[nb_p], 1.0 - g2_p[nb_p])
    lam_p = float(np.linalg.eigvalsh(S_nb_p)[0])
    # Also exact alpha=7 diagonal independent set {(v,v)} check:
    print(f"  [Gate C_7 x C_7^c (49v)] exact omega={best_clq} (K={{0,1}}x{{0,2,4}}), beta={beta_p:.6f}, N*p={49*P_p:.5f}, max(g2_out)={float(np.max(g2_p[nb_p])):.5f}, lam_min(S_nb)=+{lam_p:.6f}!")
    out["C7_x_C7c"] = {
        "omega": best_clq, "beta": beta_p, "N_p": 49 * P_p,
        "max_g2_out": float(np.max(g2_p[nb_p])), "lam_min_S_nb": lam_p,
    }

    # 1C. Exact Optimal 3-Point SDPs on C_7^1 (7v) and C_7^2 (49v):
    #     Compare (i) baseline N_+ (single-vertex M_1 - M_1^{(0)} >= 0),
    #             (ii) + full 2^n-box-clique complement PSD (M_1 - sum_{b in K} M_1^{(b)} >= 0),
    #             (iii) + half-cell odd-wraparound band F_n(U_3) in [1.073351^n, 1.156426^n]!
    # Parameterize translation-invariant, B_n-symmetric, S_3-symmetric 3-point moment (p, y2(x), y3(x,y)):
    #   M_1(y) = [[1, p*1^T], [p*1, Y_2]] where Y_2[a,b] = y_2(a-b) (y_2(0) = p, y_2(edge) = 0);
    #   M_1^{(0)}(y) = [[p, y_2^T], [y_2, Y_3]] where Y_3[a,b] = y_3(a,b) (y_3(0,a)=y_3(a,0)=y_3(a,a)=y_2(a), edge=0);
    #   S_3-symmetry of y_3(a,b) = Pr(0, a, b in S): invariant under (a,b)->(b,a), (a,b)->(-a, b-a), (a,b)->(a-b, -b)!
    #   Plus full B_n signed-permutation symmetry on Z_7^n (for n=1: |B_1|=2; for n=2: |B_2|=8)!
    box1_f = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    k1 = np.fft.ifft(np.abs(np.fft.fft(box1_f))).real
    f_lo_1 = 1.0733507508691952
    f_hi_1 = 1.1564260080865752

    out["SDP_3pt"] = {}
    for n_s in (1, 2):
        N_s = 7 ** n_s
        shape_s = (7,) * n_s
        pts_s = np.array(list(itertools.product(range(7), repeat=n_s)), dtype=np.int64)
        strides_s = np.array([7 ** (n_s - 1 - k) for k in range(n_s)], dtype=np.int64)
        diff_s = np.sum(((pts_s[:, None, :] - pts_s[None, :, :]) % 7) * strides_s, axis=-1)
        is_edge_s = np.array([0 < max(min(int(c), 7 - int(c)) for c in row) <= 1 for row in pts_s], dtype=bool)
        box_idx_s = [int(np.sum(np.array(b) * strides_s)) for b in itertools.product((0, 1), repeat=n_s)]

        # Build B_n symmetries (permutations & sign flips):
        sym_maps = []
        for perm in itertools.permutations(range(n_s)):
            for signs in itertools.product((1, -1), repeat=n_s):
                mp = np.empty(N_s, dtype=np.int64)
                for idx_v, row in enumerate(pts_s):
                    nr = [(signs[k] * int(row[perm[k]])) % 7 for k in range(n_s)]
                    mp[idx_v] = int(sum(nr[k] * int(strides_s[k]) for k in range(n_s)))
                sym_maps.append(mp)

        # Pair orbits of non-edges under B_n:
        pair_orb = np.full(N_s, -1, dtype=np.int64)  # 0 -> origin, -1 -> edge, 1..n_p -> non-edge orbits!
        pair_orb[0] = 0
        p_id = 1
        for v in range(1, N_s):
            if is_edge_s[v] or pair_orb[v] != -1:
                continue
            for mp in sym_maps:
                pair_orb[int(mp[v])] = p_id
            p_id += 1
        n_pair_vars = p_id  # var 0 is p = y2(0); vars 1..n_pair_vars-1 are non-edge y2 orbits!

        # Triple orbits of valid non-edge triples (a, b) with a, b, a-b all non-zero non-edges under S_3 x B_n!
        trip_orb = np.full((N_s, N_s), -1, dtype=np.int64)
        t_id = 0
        for a in range(1, N_s):
            if is_edge_s[a]: continue
            for b in range(1, N_s):
                if a == b or is_edge_s[b] or is_edge_s[diff_s[a, b]] or trip_orb[a, b] != -1:
                    continue
                # Generate S_3 orbit of (a, b): (a,b), (b,a), (-a, b-a), (b-a, -a), (a-b, -b), (-b, a-b)!
                na = diff_s[0, a]; nb = diff_s[0, b]; ab = diff_s[a, b]; ba = diff_s[b, a]
                s3_pairs = [(a, b), (b, a), (na, ba), (ba, na), (ab, nb), (nb, ab)]
                for pa, pb in s3_pairs:
                    for mp in sym_maps:
                        trip_orb[int(mp[pa]), int(mp[pb])] = t_id
                t_id += 1
        n_trip_vars = t_id

        # Half-cell kernel weight W_F[a, b] so sum_{a,b} W_F[a,b] y_3(a,b) == p * (2^n * F_n(U_3))!
        # Since g_sym(t) = sum_{x in S} k_n(t - x), sum_t g_sym(t)^3 = sum_{x,y,z in S} sum_t k_n(t-x)k_n(t-y)k_n(t-z)
        # = N_s * sum_{a,b} y_3(a,b) * K3[a, b] where K3[a, b] = sum_t k_n(t) k_n(t-a) k_n(t-b)!
        # Dividing by 2^n * M = 2^n * N_s * p gives:  F_n(U_3) * p = (1 / 2^n) * sum_{a, b} K3[a, b] * y_3(a, b)!
        kn = k1.copy()
        for _ in range(n_s - 1):
            kn = np.kron(kn, k1)
        K_mat_n = kn[diff_s]  # K_mat_n[t, a] = k_n(t - a)!
        K3 = np.einsum("t,ta,tb->ab", kn, K_mat_n, K_mat_n) / float(2 ** n_s)

        # Build linear basis matrices for Y_2 (N_s x N_s), Y_3 (N_s x N_s), and M_sum_clq (N_s x N_s) in terms of z = [y2_orbs (n_pair), y3_orbs (n_trip)]!
        n_z = n_pair_vars + n_trip_vars
        # Coefficient arrays for Y_2[i,j] -> var index (-1 if 0), Y_3[i,j] -> var index (-1 if 0):
        y2_idx = np.where(pair_orb[diff_s] >= 0, pair_orb[diff_s], -1)
        y3_idx = np.full((N_s, N_s), -1, dtype=np.int64)
        for a in range(N_s):
            for b in range(N_s):
                if a == 0:
                    y3_idx[a, b] = pair_orb[b]
                elif b == 0 or a == b:
                    y3_idx[a, b] = pair_orb[a]
                elif trip_orb[a, b] >= 0:
                    y3_idx[a, b] = n_pair_vars + trip_orb[a, b]

        # Precompute K3 linear functional coeff c_F (length n_z) so c_F @ z == p * F_n(U_3)!
        c_F = np.zeros(n_z, dtype=np.float64)
        for a in range(N_s):
            for b in range(N_s):
                vi = int(y3_idx[a, b])
                if vi >= 0:
                    c_F[vi] += K3[a, b]

        # Build sparse basis list (index -> coefficient matrix) for CVXPY (fast for N_s <= 49!):
        def solve_3pt(add_box_comp: bool, add_Fn: bool) -> dict:
            z = cp.Variable(n_z, nonneg=True)
            # Construct Y2, Y3 via sparse linear combinations!
            # Using scipy sparse mapping mat (N_s*N_s, n_z) -> super fast CVXPY canonicalization!
            import scipy.sparse as sp
            rows2, cols2 = np.nonzero(y2_idx >= 0)
            M2_map = sp.csc_matrix((np.ones(len(rows2)), (rows2 * N_s + cols2, y2_idx[rows2, cols2])), shape=(N_s * N_s, n_z))
            rows3, cols3 = np.nonzero(y3_idx >= 0)
            M3_map = sp.csc_matrix((np.ones(len(rows3)), (rows3 * N_s + cols3, y3_idx[rows3, cols3])), shape=(N_s * N_s, n_z))

            Y2 = cp.reshape(M2_map @ z, (N_s, N_s), order="C")
            Y3 = cp.reshape(M3_map @ z, (N_s, N_s), order="C")
            y2_vec = Y2[0, :]  # (N_s,)
            p_var = z[0]

            # M1 = [[1, p*1^T], [p*1, Y2]] and M1^{(0)} = [[p, y2_vec], [y2_vec^T, Y3]]:
            ones_col = np.ones((N_s, 1))
            M1 = cp.bmat([[cp.Constant(np.array([[1.0]])), p_var * ones_col.T], [p_var * ones_col, Y2]])
            M1_0 = cp.bmat([[cp.reshape(p_var, (1, 1), order="C"), cp.reshape(y2_vec, (1, N_s), order="C")],
                            [cp.reshape(y2_vec, (N_s, 1), order="C"), Y3]])
            # Restrict PSD blocks to non-degenerate principal minors (dropping exact-zero / duplicate rows
            # to preserve strict Slater interiority for Clarabel!):
            keep0 = [0] + [1 + v for v in range(1, N_s) if not is_edge_s[v]]
            keep_c0 = [0] + [1 + v for v in range(1, N_s)]
            cons = [M1_0[keep0, :][:, keep0] >> 0]

            if add_box_comp:
                # By translation invariance M1^{(b)} >= 0 for all b in K, so M1 - M_clq >= 0 strictly implies M1 - M1_0 >= 0!
                r_c = []; c_c = []; v_c = []
                for b in box_idx_s:
                    sh = diff_s[:, b]
                    sub_idx = y3_idx[np.ix_(sh, sh)]
                    rr, cc = np.nonzero(sub_idx >= 0)
                    r_c.append(rr * N_s + cc)
                    c_c.append(sub_idx[rr, cc])
                    v_c.append(np.ones(len(rr)))
                Mclq_map = sp.csc_matrix((np.concatenate(v_c), (np.concatenate(r_c), np.concatenate(c_c))), shape=(N_s * N_s, n_z))
                Y3_clq = cp.reshape(Mclq_map @ z, (N_s, N_s), order="C")
                g2_row = cp.sum(Y2[box_idx_s, :], axis=0)  # (N_s,)
                M_clq = cp.bmat([[cp.reshape(float(len(box_idx_s)) * p_var, (1, 1), order="C"), cp.reshape(g2_row, (1, N_s), order="C")],
                                 [cp.reshape(g2_row, (N_s, 1), order="C"), Y3_clq]])
                box_set = set(box_idx_s)
                keep_clq = [0] + [1 + v for v in range(N_s) if v not in box_set]
                cons.append((M1 - M_clq)[keep_clq, :][:, keep_clq] >> 0)
            else:
                cons.append((M1 - M1_0)[keep_c0, :][:, keep_c0] >> 0)

            if add_Fn:
                cons.append(c_F @ z >= (f_lo_1 ** n_s) * p_var)
                cons.append(c_F @ z <= (f_hi_1 ** n_s) * p_var)

            prob = cp.Problem(cp.Maximize(float(N_s) * p_var), cons)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6, max_iter=300)
            assert prob.status == "optimal", f"SDP status: {prob.status}"
            zv = np.asarray(z.value).ravel()
            fn_val = float((c_F @ zv) / zv[0])
            return {"val": float(prob.value), "Fn": fn_val, "Fn_root": fn_val ** (1.0 / n_s), "status": prob.status}

        r_base = solve_3pt(False, False)
        r_box = solve_3pt(True, False)
        r_box_fn = solve_3pt(True, True)
        print(f"  [3-Pt SDP C_7^{n_s} (vars={n_z}: {n_pair_vars}p+{n_trip_vars}t)] "
              f"N_+={r_base['val']:.6f} (F_n={r_base['Fn_root']:.5f}^{n_s}) | "
              f"+box_comp={r_box['val']:.6f} (F_n={r_box['Fn_root']:.5f}^{n_s}) | "
              f"+box_comp+F_n={r_box_fn['val']:.6f} (F_n={r_box_fn['Fn_root']:.5f}^{n_s}) [TH^{n_s}={TH7**n_s:.6f}]")
        out["SDP_3pt"][f"C7_{n_s}"] = {
            "n_vars": n_z, "baseline_Nplus": r_base, "plus_box_comp": r_box, "plus_box_comp_Fn": r_box_fn,
        }

    print(f"  W14-P1 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


# ==============================================================================
# W14-P2: FANO-GALOIS VARIANCE, FANO-BOX g_F^box, & RANK-1 DEFICIT / SYM COLLAPSE
# ==============================================================================

def run_W14_P2() -> dict:
    t0 = time.perf_counter()
    print("=" * 88)
    print("PROBE W14-P2: Fano-Galois Box & Variance Identity + Rank-1 k_crit=3 Deficit & B_n Collapse")
    print("=" * 88)
    sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
    import lab_harness as lh
    wits = lh.load_witnesses()
    out: dict = {"Fano_W22_2": {}, "Rank1_W22_3": {}}

    # 2A. Exact Fano-Galois census, g_F^box(0), DC/M_n/A_n-hit split, & exact Fano-Galois Variance Identity!
    for nm in ["S1", "S2", "S3", "S4", "S5_lin", "S5"]:
        pts = np.asarray(wits[nm], dtype=np.int64)
        M, d = pts.shape
        N = 7 ** d
        f_hat = lh.fft_indicator_zn(pts, 7).ravel()
        grid = np.indices((7,) * d).reshape(d, -1).T
        pow7 = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
        idx2 = ((2 * grid) % 7) @ pow7
        idx4 = ((4 * grid) % 7) @ pow7

        B = (f_hat * f_hat[idx2] * f_hat[idx4]) / float(M)  # B(w, 2w) = g_F_hat(w)!
        gF = np.fft.ifftn(B.reshape((7,) * d)).real.ravel()
        gF0 = float(gF[0])
        N_fano = int(round(M * gF0))
        # Exact Fano-box g_F^box(0) = (1/7^d) sum_w 8^{n_0(w)} B(w, 2w)!
        n0 = np.sum(grid == 0, axis=1)
        n1 = np.sum((grid == 1) | (grid == 6), axis=1)
        n2 = np.sum((grid == 2) | (grid == 5), axis=1)
        n3 = np.sum((grid == 3) | (grid == 4), axis=1)
        gF_box0 = float(np.real(np.sum((8.0 ** n0) * B)) / N)

        # Verify g_F^box == g_F * (J_7 + I_7)^{otimes d} in real space for d <= 4!
        if d <= 4:
            ker1 = np.array([2.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0])
            ker_d = ker1.copy()
            for _ in range(d - 1):
                ker_d = np.kron(ker_d, ker1)
            # (g_F * ker_d)(0) = sum_s g_F(s) ker_d(-s) = sum_s g_F(s) ker_d(s) (symmetric!)
            gF_box0_sp = float(np.dot(gF, ker_d))
            assert abs(gF_box0 - gF_box0_sp) / max(1.0, abs(gF_box0)) < 1e-11

        # DC / M_n / A_n-hit bispectrum split of g_F(0) = (1/N) sum B(w, 2w):
        is_dc = (n0 == d)
        is_Mn = (n1 >= 1) & (n2 >= 1) & (n3 >= 1)
        is_Ahit = (~is_dc) & (~is_Mn)
        dc_gF = float(np.real(B[0]) / N)
        Mn_gF = float(np.real(np.sum(B[is_Mn])) / N)
        Ahit_gF = float(np.real(np.sum(B[is_Ahit])) / N)

        # Exact Fano-Galois Variance Identity & cyclotomic Galois-norm integrality!
        # Var(g_F) = sum_s (g_F(s) - M^2/7^d)^2 == (1/(7^d M^2)) sum_{w!=0} N(z_w) == (M/7^d) sum_{w!=0} u2_hat(w)u2_hat(2w)u2_hat(4w)!
        var_sp = float(np.sum((gF - (M * M) / float(N)) ** 2))
        u2_hat = (np.abs(f_hat) ** 2) / float(M)
        gal_norms = (np.abs(f_hat) ** 2) * (np.abs(f_hat[idx2]) ** 2) * (np.abs(f_hat[idx4]) ** 2)  # exact integer N(z_w)!
        var_gal = float(np.sum(gal_norms[1:]) / (float(N) * M * M))
        var_u2 = float((M / float(N)) * np.sum(u2_hat[1:] * u2_hat[idx2[1:]] * u2_hat[idx4[1:]]))
        var_Mn_share = float(np.sum(gal_norms[is_Mn]) / max(1e-30, float(np.sum(gal_norms[1:]))))
        assert abs(var_sp - var_gal) / max(1.0, var_sp) < 1e-11
        assert abs(var_sp - var_u2) / max(1.0, var_sp) < 1e-11
        max_int_err = float(np.max(np.abs(gal_norms - np.round(gal_norms)))) if d <= 4 else float(np.max(np.abs(gal_norms - np.round(gal_norms)) / np.maximum(1.0, gal_norms)))

        # Rank-1 k_crit=3 check: M * sum u_2^3 vs flat M^4 / 7^{2d}!
        u2_sp = np.fft.ifftn(u2_hat.reshape((7,) * d)).real.ravel()
        r1_val = float(M * np.sum(u2_sp ** 3))
        flat_val = float((M ** 4) / float(N * N))
        r1_over_flat = r1_val / flat_val

        print(f"  {nm:6s} (d={d}, M={M:3d}): N_Fano={N_fano:7d}, g_F(0)={gF0:8.4f} [DC={dc_gF:.3f}, M_n={Mn_gF:+.3f}, Ahit={Ahit_gF:+.3f}], "
              f"g_F^box(0)={gF_box0:10.2f} | Var(g_F)={var_sp:10.4f} (M_n_share={100*var_Mn_share:5.1f}%, int_err={max_int_err:.1e}) | M*sum(u2^3)/flat={r1_over_flat:8.4f}")
        out["Fano_W22_2"][nm] = {
            "d": d, "M": M, "N_Fano": N_fano, "gF0": gF0, "gF_box0": gF_box0,
            "DC_gF0": dc_gF, "Mn_gF0": Mn_gF, "Ahit_gF0": Ahit_gF,
            "Var_gF": var_sp, "Var_id_rel_err": abs(var_sp - var_u2) / max(1.0, var_sp),
            "Var_Mn_share": var_Mn_share, "galois_norm_max_err": max_int_err,
        }
        out["Rank1_W22_3"][nm] = {
            "d": d, "M": M, "M_sum_u2_cube": r1_val, "flat_M4_over_7_2d": flat_val,
            "ratio_vs_flat": r1_over_flat, "ratio_root_d": r1_over_flat ** (1.0 / d),
        }

    # Exact 10D S_{10}(134,753): g_F(0), g_F^box(0), M_10-split, & exact M*sum(u_2^3)!
    s10 = wits["S10_blocks"]
    M10 = s10.size
    fL = np.stack([lh.fft_indicator_zn(s10.sg5_19[i], 7).ravel() for i in range(19)], axis=0)
    fR = np.stack([lh.fft_indicator_zn(s10.g5_19[i], 7).ravel() for i in range(19)], axis=0)
    grid5 = np.indices((7,) * 5).reshape(5, -1).T
    pow7_5 = 7 ** np.arange(4, -1, -1, dtype=np.int64)
    idx2_5 = ((2 * grid5) % 7) @ pow7_5
    idx4_5 = ((4 * grid5) % 7) @ pow7_5
    n0_5 = np.sum(grid5 == 0, axis=1)
    M_pair = np.zeros((19, 19), dtype=np.float64)
    for p_i, q_i in s10.active_pairs:
        M_pair[int(p_i), int(q_i)] = 1.0

    def c10_fano(wL, wR):
        TL = np.einsum("w,aw,bw,cw->abc", wL, fL, fL[:, idx2_5], fL[:, idx4_5], optimize=True) / (7 ** 5)
        TR = np.einsum("w,aw,bw,cw->abc", wR, fR, fR[:, idx2_5], fR[:, idx4_5], optimize=True) / (7 ** 5)
        U = np.einsum("abc,ai,bj,ck->ijk", TL, M_pair, M_pair, M_pair, optimize=True)
        return float(np.real(np.sum(U * TR)))

    ones5 = np.ones(16807)
    N_fano_10 = int(round(c10_fano(ones5, ones5)))
    w8_5 = 8.0 ** n0_5
    gF_box0_10 = c10_fano(w8_5, w8_5) / float(M10)
    # Exact M_10 = {n1>=1, n2>=1, n3>=1} via inclusion-exclusion over the 3 absent-class masks {no_1, no_2, no_3}!
    has1 = np.any((grid5 == 1) | (grid5 == 6), axis=1)
    has2 = np.any((grid5 == 2) | (grid5 == 5), axis=1)
    has3 = np.any((grid5 == 3) | (grid5 == 4), axis=1)
    # Inclusion-exclusion: 1_{all 3 present in (wL,wR)} = sum_{S subset {1,2,3}} (-1)^|S| 1_{none of S in wL} 1_{none of S in wR}!
    ie_sum = 0.0
    for m_bits in range(8):
        sgn = -1.0 if bin(m_bits).count("1") % 2 == 1 else 1.0
        ok = np.ones(16807, dtype=bool)
        if m_bits & 1: ok &= (~has1)
        if m_bits & 2: ok &= (~has2)
        if m_bits & 4: ok &= (~has3)
        ok_f = ok.astype(np.float64)
        ie_sum += sgn * c10_fano(ok_f, ok_f)
    Mn_gF0_10 = ie_sum / float(M10)
    dc_gF0_10 = (float(M10) ** 2) / float(7 ** 10)
    gF0_10 = N_fano_10 / float(M10)
    Ahit_gF0_10 = gF0_10 - dc_gF0_10 - Mn_gF0_10
    print(f"  S10    (d=10, M={M10}): N_Fano={N_fano_10}, g_F(0)={gF0_10:.4f} [DC={dc_gF0_10:.3f}, M_10={Mn_gF0_10:+.3f}, Ahit={Ahit_gF0_10:+.3f}], g_F^box(0)={gF_box0_10:.4e}!")
    out["Fano_W22_2"]["S10"] = {
        "d": 10, "M": M10, "N_Fano": N_fano_10, "gF0": gF0_10, "gF_box0": gF_box0_10,
        "DC_gF0": dc_gF0_10, "Mn_gF0": Mn_gF0_10, "Ahit_gF0": Ahit_gF0_10,
    }

    # 2B. Exact B_n-symmetrization collapse ratio sum(U3_bar^2) / (M * sum(u2_bar^3)) on S_1, S_2, S_3, C_5^2, C_7 x C_7^c!
    print("\n  [W14-P2(b) Exact B_n-Symmetrization Collapse Ratio sum(U3_bar^2) / (M * sum(u2_bar^3)) (vs 1.0000 un-sym!)]:")
    sym_out = {}
    for nm, p_g, d_g, pts in [
        ("S1", 7, 1, np.asarray(wits["S1"], dtype=np.int64)),
        ("S2", 7, 2, np.asarray(wits["S2"], dtype=np.int64)),
        ("S3", 7, 3, np.asarray(wits["S3"], dtype=np.int64)),
        ("C5_sq(5)", 5, 2, np.array([[t, (2 * t) % 5] for t in range(5)], dtype=np.int64)),
        ("C7xC7c(7)", 7, 2, np.array([[t, t] for t in range(7)], dtype=np.int64)),
    ]:
        M = len(pts)
        N = p_g ** d_g
        strides = np.array([p_g ** (d_g - 1 - k) for k in range(d_g)], dtype=np.int64)
        # Build exact un-symmetrized u_2(x) and u_3(x, y):
        ind = np.zeros(N, dtype=np.float64)
        pt_idx = pts @ strides
        ind[pt_idx] = 1.0
        f_h = np.fft.fftn(ind.reshape((p_g,) * d_g))
        u2_unsym = np.fft.ifftn(np.abs(f_h) ** 2).real.ravel() / float(M)
        # Un-symmetrized sum u_3^2 == M * sum u_2^3!
        sum_u3_sq_raw = float(M * np.sum(u2_unsym ** 3))
        # Direct exact U_3[x, y] = (1/M) sum_{a in S} 1_S(a+x) 1_S(a+y):
        # Compute U3[x, y] directly from pts (M <= 33 => M^3 <= 35,937 ops!):
        U3 = np.zeros((N, N), dtype=np.float64)
        for a in pts:
            dx = ((pts - a[None, :]) % p_g) @ strides  # (M,)
            for x_i in dx:
                U3[x_i, dx] += 1.0
        U3 /= float(M)
        assert abs(float(np.sum(U3 ** 2)) - sum_u3_sq_raw) < 1e-9

        # Symmetrize over B_d (for C_7 x C_7^c use Z_2^2 sign-flip subgroup only, since factors are not isomorphic!):
        perms = [(0, 1)] if nm == "C7xC7c(7)" else list(itertools.permutations(range(d_g)))
        pts_all = np.array(list(itertools.product(range(p_g), repeat=d_g)), dtype=np.int64)
        U3_bar = np.zeros_like(U3)
        u2_bar = np.zeros_like(u2_unsym)
        n_sym = 0
        for perm in perms:
            for sgn in itertools.product((1, -1), repeat=d_g):
                mp = np.sum(((pts_all[:, perm] * np.array(sgn)[None, :]) % p_g) * strides[None, :], axis=1)
                u2_bar += u2_unsym[mp]
                U3_bar += U3[np.ix_(mp, mp)]
                n_sym += 1
        u2_bar /= n_sym; U3_bar /= n_sym
        num_bar = float(np.sum(U3_bar ** 2))
        den_bar = float(M * np.sum(u2_bar ** 3))
        rat_bar = num_bar / den_bar
        flat_v = float((M ** 4) / float(N * N))
        print(f"    {nm:10s} (|G|={n_sym:2d}): raw sum(U3^2)={sum_u3_sq_raw:8.3f} (vs flat={flat_v:7.3f}, x{sum_u3_sq_raw/flat_v:.2f}) | "
              f"sym sum(U3_bar^2)={num_bar:8.4f} vs M*sum(u2_bar^3)={den_bar:8.4f} => collapse ratio = {rat_bar:.6f} (< 1 breaks rank-1!)")
        sym_out[nm] = {
            "group_size": n_sym, "raw_sum_U3_sq": sum_u3_sq_raw, "flat": flat_v,
            "sym_sum_U3_sq": num_bar, "M_sum_u2_bar_cube": den_bar, "collapse_ratio": rat_bar,
        }
    out["B_n_sym_collapse"] = sym_out
    print(f"  W14-P2 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


def main():
    t_all = time.perf_counter()
    res = {
        "W14_P1": run_W14_P1(),
        "W14_P2": run_W14_P2(),
    }
    out_path = OUT_DIR / "probe_wild_g14_results.json"
    out_path.write_text(json.dumps(res, indent=2))
    print(f"Saved Wild Gen 14 Phase B results to {out_path} in {time.perf_counter() - t_all:.2f}s")


if __name__ == "__main__":
    main()
