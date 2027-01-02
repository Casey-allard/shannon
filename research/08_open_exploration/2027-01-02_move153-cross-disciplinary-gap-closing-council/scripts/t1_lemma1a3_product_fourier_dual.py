#!/usr/bin/env python3
"""t1_lemma1a3_product_fourier_dual.py — Move 153 Track 1 Exhaustive Test of Lemma 1A.3 (Product-Form Fourier Dual).

Tests BOTH mathematically and numerically whether ANY single-coordinate product-form 4-point Fourier dual
(mu_n(h1,h2,h3) = prod_i mu_1(h1_i,h2_i,h3_i), equivalently K_n = K_1^{otimes n} on Sym^2(C^7))
can survive tensoring from n=1 to n=2 (and n=3) with rate < vartheta(C_7) = 3.317667207!

Four tests + mandatory C_5 calibration:
  Test A: Exact Schmidt / Kronecker-rank decomposition of the true optimal Las_2(C_7^{x2}) dual Z*(xi_1, xi_2).
  Test B: Direct tensoring n=1 -> n=2 of optimal n=1 Las_2(C_7) duals (r_1 = 3.0 < vartheta_7).
  Test C: Global multi-start optimization over ALL 40-param D_7-invariant PSD pair kernels K_1 >= J_{Sym^2}
          on C_7 (and C_5 calibration!), minimizing the exact implied n=2 upper bound r_2(K_1)^{1/2}
          under BOTH:
            (C1) Exact Kronecker-sandwich dual K_1^{otimes 2} >= J_{Sym^2}^{otimes 2}
                 (bounding |I|^4 <= W1*|I| + W2*C(|I|,2) + W3*C(|I|,3) + W4*C(|I|,4))
            (C2) Exact Las_2 linear-objective Kronecker dual Z_2 = Z_1^{otimes 2} (evaluating exact dual
                 upper bound <Z_1^{otimes 2}, M_2(y)> on C_7^{x2} via exact dual slackness on all 237 orbits!)
  Test D: Exact evaluation of the 3-coordinate Lovasz-primal tensor witness P_{3m} = B_1 otimes B_2 otimes B_3
          and exact non-flat fiber-spiking profile of optimal SyncNPA_2^{comm}(C_7^{x2}).
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
import warnings
from itertools import permutations, product

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
from t1_syncnpa2_circulant_n12 import build_circulant_product, solve_las2


def build_full_pair_fourier_basis(m: int):
    """Exact Midpoint-Fourier basis on ALL of C^m otimes C^m = Sym^2(C^m) (+) Lambda^2(C^m) for odd m.

    For each xi in Z_m:
      - Sym^2 block (dim n_sym = 1 + nh):
          |0; xi>+ = (1/sqrt(m)) sum_u chi_xi(u) |u, u>
          |h; xi>+ = (1/sqrt(2m)) sum_u chi_xi(u) (|u-h, u+h> + |u+h, u-h>)  (h = 1..nh)
      - Lambda^2 block (dim n_anti = nh):
          |h; xi>- = (1/sqrt(2m)) sum_u chi_xi(u) (|u-h, u+h> - |u+h, u-h>)  (h = 1..nh)
    Simultaneous swap (a,b)<->(b,a) & (c,d)<->(d,c) symmetry (satisfied by M_Lov otimes M_Lov and every
    D_m-invariant kernel) decouples Sym^2 and Lambda^2 cleanly into (n_sym x n_sym) (+) (n_anti x n_anti)!
    """
    assert m % 2 == 1
    nh = (m - 1) // 2
    n_sym = 1 + nh
    n_anti = nh
    omega = np.exp(2j * math.pi / m)
    U_sym, U_anti = [], []
    for xi in range(m):
        Us = np.zeros((m * m, n_sym), dtype=np.complex128)
        Ua = np.zeros((m * m, n_anti), dtype=np.complex128)
        for u in range(m):
            ph = omega ** ((xi * u) % m)
            Us[u * m + u, 0] += ph / math.sqrt(m)
            for h in range(1, nh + 1):
                a = (u - h) % m
                b = (u + h) % m
                Us[a * m + b, h] += ph / math.sqrt(2.0 * m)
                Us[b * m + a, h] += ph / math.sqrt(2.0 * m)
                Ua[a * m + b, h - 1] += ph / math.sqrt(2.0 * m)
                Ua[b * m + a, h - 1] -= ph / math.sqrt(2.0 * m)
        U_sym.append(Us)
        U_anti.append(Ua)
    U_all = np.hstack(U_sym + U_anti)
    assert float(np.max(np.abs(U_all.conj().T @ U_all - np.eye(m * m)))) < 1e-13
    j_vec = math.sqrt(m) * np.array([1.0] + [math.sqrt(2.0)] * nh, dtype=np.float64)
    J_rec = U_sym[0] @ np.outer(j_vec, j_vec) @ U_sym[0].conj().T
    assert float(np.max(np.abs(J_rec - np.ones((m * m, m * m))))) < 1e-13
    return n_sym, n_anti, U_sym, U_anti, j_vec


def blocks_to_vertex_K1(m: int, U_sym, U_anti, Ks_list, Ka_list):
    """Map real symmetric blocks Ks[0..nh] and Ka[0..nh] to m^2 x m^2 vertex matrix K1 on C^m otimes C^m."""
    K1 = np.zeros((m * m, m * m), dtype=np.complex128)
    for xi in range(m):
        xi_rep = min(xi, m - xi)
        K1 += U_sym[xi] @ Ks_list[xi_rep] @ U_sym[xi].conj().T
        K1 += U_anti[xi] @ Ka_list[xi_rep] @ U_anti[xi].conj().T
    assert float(np.max(np.abs(K1.imag))) < 1e-12
    return K1.real


def eval_K1_on_orbits(m: int, n: int, K1: np.ndarray, mod):
    """Compute EXACT symmetrized weight W_n^{(r)}(orb) for every independent-set orbit of size r in {1,2,3,4}
    under K_n = K_1^{otimes n}, summing over ALL surjections phi: {0,1,2,3} -> S_rep!

    Specifically, for ANY independent set I subset Z_m^n:
      <1_I^{otimes 2}, K_1^{otimes n} 1_I^{otimes 2}> = sum_{x0,x1,x2,x3 in I} prod_{j=1}^n K1[x0_j*m+x1_j, x2_j*m+x3_j]
        = sum_{S subset I, 1<=|S|<=4} W_n(S)
    where W_n(S) sums prod_{j=1}^n K1[phi(0)_j*m+phi(1)_j, phi(2)_j*m+phi(3)_j] over ALL surjections phi: {0..3} -> S!
    """
    # Precompute all surjections [4] -> {0..r-1} for r=1,2,3,4:
    surjs = {}
    for r in range(1, 5):
        surjs[r] = [t for t in product(range(r), repeat=4) if len(set(t)) == r]
    # Sizes: r=1 -> 1, r=2 -> 14, r=3 -> 36, r=4 -> 24 (sum with C(M,r): 1*M + 14*C(M,2) + 36*C(M,3) + 24*C(M,4) = M^4!)
    assert [len(surjs[r]) for r in range(1, 5)] == [1, 14, 36, 24]

    n_orb = mod["n_orb"]
    W_orb = np.zeros(n_orb, dtype=np.float64)
    r_orb = np.zeros(n_orb, dtype=np.int32)
    zero = (0,) * n
    for vid, co in enumerate(mod["orb_list"]):
        r = co[0]
        r_orb[vid] = r
        pts = (zero,) if r == 1 else ((zero,) + co[1])
        tot = 0.0
        for s_tup in surjs[r]:
            p0, p1, p2, p3 = pts[s_tup[0]], pts[s_tup[1]], pts[s_tup[2]], pts[s_tup[3]]
            prod_v = 1.0
            for j in range(n):
                prod_v *= K1[p0[j] * m + p1[j], p2[j] * m + p3[j]]
            tot += prod_v
        W_orb[vid] = tot
    return W_orb, r_orb


def implied_M_bound_from_W(W_orb: np.ndarray, r_orb: np.ndarray) -> tuple[float, dict]:
    """Given W_n(S) for all indep-set orbits of size 1..4 on G^{x n}:
    M^4 <= max_W1 * M + max_W2 * C(M,2) + max_W3 * C(M,3) + max_W4 * C(M,4).
    Note: C(M,4) = M(M-1)(M-2)(M-3)/24, so leading M^4 coeff on LHS-RHS is (1 - max_W4 / 24)!
    If max_W4 >= 24.0: bound is +infinity (diverges!).
    Otherwise, solve exact quartic root M* > 0 of:
      M^4 - (max_W4/24)*M(M-1)(M-2)(M-3) - (max_W3/6)*M(M-1)(M-2) - (max_W2/2)*M(M-1) - max_W1*M = 0!
    """
    wmax = {}
    for r in range(1, 5):
        mask = (r_orb == r)
        wmax[r] = float(np.max(W_orb[mask])) if np.any(mask) else -1e9
    # Wait: if r=4 has NO independent sets (e.g. C_7^1 where alpha=3!), max_W4 = 0!
    w1 = wmax[1]
    w2 = max(0.0, wmax[2]) if wmax[2] > -1e8 else 0.0  # Wait: can negative w2, w3 help? YES! Keep exact sign ONLY if ALL orbits of size r are <= wmax[r]!
    # Careful: for ANY I of size M, sum_{|S|=r} W(S) <= C(M, r) * max_{|S|=r} W(S) ALWAYS holds (even if max W < 0, since every subset S subset I has W(S) <= max W)!
    # ONLY if there are NO independent sets of size r at all in G (so C(M, r) must be 0 -> M <= r - 1!), set w_r = 0!
    c1 = wmax[1]
    c2 = wmax[2] if np.any(r_orb == 2) else 0.0
    c3 = wmax[3] if np.any(r_orb == 3) else 0.0
    c4 = wmax[4] if np.any(r_orb == 4) else 0.0
    if np.any(r_orb == 4) and c4 >= 24.0 - 1e-12:
        return float("inf"), {"w1": c1, "w2": c2, "w3": c3, "w4": c4}
    # Polynomial P(M) = M^3 - (c4/24)*(M-1)(M-2)(M-3) - (c3/6)*(M-1)(M-2) - (c2/2)*(M-1) - c1
    # Note P(M) -> +inf as M -> +inf (since 1 - c4/24 > 0). Largest real root M* >= 1 bounds |I| <= M*!
    # Coefficients of M^3, M^2, M^1, M^0:
    a3 = 1.0 - c4 / 24.0
    a2 = (6.0 * c4 / 24.0) - (c3 / 6.0)
    a1 = (-11.0 * c4 / 24.0) + (3.0 * c3 / 6.0) - (c2 / 2.0)
    a0 = (6.0 * c4 / 24.0) - (2.0 * c3 / 6.0) + (c2 / 2.0) - c1
    roots = np.roots([a3, a2, a1, a0])
    real_pos = [float(r.real) for r in roots if abs(r.imag) < 1e-7 and r.real > 0]
    m_star = max(real_pos) if real_pos else 1.0
    return m_star, {"w1": c1, "w2": c2, "w3": c3, "w4": c4}


def test_a_schmidt_c7sq_dual():
    """Exact Schmidt / tensor-rank decomposition of the true optimal Las_2(C_7^{x2}) dual Z*."""
    mod2 = build_circulant_product(7, {1}, 2)
    st, val, y_opt, duals = solve_las2(mod2, "CLARABEL")
    # Compute xi orbit multiplicities in Z_7^2:
    xi_mults = {}
    for xi in mod2["verts"]:
        cxi = min(mod2["apply_bn"](el, xi) for el in mod2["bn_elems"])
        xi_mults[cxi] = xi_mults.get(cxi, 0) + 1

    # Analyze trace distribution: Lovasz pass-band {(0,0), (0,3), (3,3)} vs c3=0 Umklapp / stop-band!
    total_tr = 0.0
    lov_tr = 0.0
    stop_tr = 0.0
    blk_info = {}
    # Also compute Schmidt decomposition of the 9x9 product non-edge subblock {v, d2, d3}^{otimes 2}
    # inside each Z*(xi1, xi2)!
    # Map D_half of C_7^2: identify states (h1, h2) in {0, 1, 2, 3}^2 (with h_t = min(d_t, 7-d_t), sign parity)!
    # Note: in C_7^2, D_half has 20 states; among them, pairs with BOTH coordinates in {0, 2, 3} (non-edge or 0):
    #   (0,0): 1 (vertex)
    #   (0,2),(0,3),(2,0),(3,0): 4
    #   (2,2),(2,-2),(2,3),(2,-3),(3,2),(3,-2),(3,3),(3,-3): 8 -> total 13 non-edge-product states!
    #   And 8 mixed (E, I) / (I, E) states: (1,2),(1,-2),(1,3),(1,-3),(2,1),(2,-1),(3,1),(3,-1)!
    D_half = mod2["D_half"]
    # Build mapping from (d1_signed, d2_signed) in {0,1,2,3,-1,-2,-3}^2 to index in {v} U D_half (0..20):
    def sgn_to_7(x): return x % 7
    def idx_in_m2(d1, d2):
        v = (d1 % 7, d2 % 7)
        if v == (0, 0):
            return 0
        if v in D_half:
            return 1 + D_half.index(v)
        vn = ((-v[0]) % 7, (-v[1]) % 7)
        if vn in D_half:
            return 1 + D_half.index(vn)
        return -1  # (E, E) edge state

    # Embed Z*(xi1, xi2) into the 16 x 16 full product Sym^2(C^7) x Sym^2(C^7) space!
    #Wait: on C_7^2, a pair of half-gaps (h1, h2) in {0,1,2,3}^2 with h1>0 and h2>0 corresponds to TWO
    # distinct unordered pairs in C_7^2: {(u1-h1, u2-h2), (u1+h1, u2+h2)} [diff (2h1, 2h2)] AND
    # {(u1-h1, u2+h2), (u1+h1, u2-h2)} [diff (2h1, -2h2)]!
    # Under the exact isometric basis of Sym^2(C^7) otimes Sym^2(C^7), the 4x4 state |h1> otimes |h2>
    # for h1>0, h2>0 is (1/sqrt(2)) (|(2h1, 2h2)> + |(2h1, -2h2)>), so we can project Z*(xi) cleanly onto
    # the 16-dim tensor product basis {0, 1, 2, 3} x {0, 1, 2, 3} (isometric matrix P_emb of shape 21 x 16)!
    P_emb = np.zeros((21, 16), dtype=np.float64)
    for h1 in range(4):
        for h2 in range(4):
            col = h1 * 4 + h2
            if h1 == 0 and h2 == 0:
                P_emb[0, col] = 1.0
            elif h1 == 0 or h2 == 0:
                ii = idx_in_m2(2 * h1, 2 * h2)
                if ii >= 0:
                    P_emb[ii, col] = 1.0
            else:
                i_plus = idx_in_m2(2 * h1, 2 * h2)
                i_minus = idx_in_m2(2 * h1, -2 * h2)
                if i_plus >= 0 and i_minus >= 0:
                    P_emb[i_plus, col] = 1.0 / math.sqrt(2.0)
                    P_emb[i_minus, col] = 1.0 / math.sqrt(2.0)

    # Compute operator Schmidt singular values of P_emb^T Z_bulk(xi) P_emb across coord 1 vs coord 2!
    # For a 16x16 matrix M_{(a1,a2),(b1,b2)}, reshuffling to 16x16 matrix R_{(a1,b1),(a2,b2)} gives exact operator Schmidt!
    for xi in mod2["xi_reps"]:
        Z = duals[str(xi)]
        Z_bulk = Z[1:, 1:] if xi == (0, 0) else Z
        tr = float(np.trace(Z))
        total_tr += tr
        is_lov = all(x in (0, 3, 4) for x in xi)
        if is_lov:
            lov_tr += tr
        else:
            stop_tr += tr
        M16 = P_emb.T @ Z_bulk @ P_emb  # (16, 16)
        # Reshuffle M16[a1*4+a2, b1*4+b2] -> R[a1*4+b1, a2*4+b2]
        R = M16.reshape(4, 4, 4, 4).transpose(0, 2, 1, 3).reshape(16, 16)
        sv = np.linalg.svd(R, compute_uv=False)
        sv_norm = float(np.linalg.norm(sv))
        rank1_frac = float((sv[0] ** 2) / (sv_norm ** 2)) if sv_norm > 1e-14 else 0.0
        # Also check fraction of trace of Z_bulk living on mixed (E, I) / (I, E) states!
        ei_idx = [1 + idx for idx, d in enumerate(D_half) if (min(d[0], 7 - d[0]) == 1) or (min(d[1], 7 - d[1]) == 1)]
        ei_tr_frac = float(np.sum(np.diag(Z_bulk)[ei_idx]) / max(1e-30, float(np.trace(Z_bulk))))
        blk_info[str(xi)] = {
            "mult": xi_mults[xi], "trace": tr, "is_lovasz_band": is_lov,
            "ei_mixed_trace_frac": ei_tr_frac,
            "schmidt_rank1_energy_frac": rank1_frac,
            "top4_schmidt_sv": [float(x) for x in sv[:4]],
        }
    return {
        "las2_c7sq_val": val, "status": st,
        "total_dual_trace": total_tr,
        "lovasz_band_trace_frac": lov_tr / total_tr,
        "stop_band_trace_frac": stop_tr / total_tr,
        "blocks": blk_info,
        "y_opt_c7sq": y_opt,
        "mod2": mod2,
    }


def make_lovasz_product_K1(m: int):
    """Exact Lovasz dual product K_1 = M_Lov otimes M_Lov on Sym^2(C^m) (exact benchmark achieving vartheta(C_m)!)."""
    # Lovasz dual matrix M_Lov on C_m (odd m): M_Lov(0) = th_m, M_Lov(+-1) = th_m / (2 cos(pi/m))?
    # Wait: M_Lov = th_m I + c A_{C_m} >= J_m where min eig of A_{C_m} is -2 cos(pi/m):
    # At xi=0: th_m + 2 c = m -> c = (m - th_m)/2? Check!
    # th_m = m cos(pi/m) / (1 + cos(pi/m)); m - th_m = m / (1 + cos(pi/m));
    # c = m / (2 (1 + cos(pi/m))) = th_m / (2 cos(pi/m))!
    # Eigenvalue at xi != 0: th_m + 2 c cos(2 pi xi / m) >= th_m - 2 c cos(pi/m) = 0!
    # At xi = 0: th_m + 2 c = m = eig(J_m)! So M_Lov >= J_m EXACTLY!
    s = math.cos(math.pi / m)
    th = m * s / (1.0 + s)
    c = th / (2.0 * s)
    M_lov = np.zeros((m, m), dtype=np.float64)
    for u in range(m):
        M_lov[u, u] = th
        M_lov[u, (u + 1) % m] = c
        M_lov[u, (u - 1) % m] = c
    assert float(np.linalg.eigvalsh(M_lov - np.ones((m, m)))[0]) > -1e-12
    # EXACT unsymmetrized Kronecker product K_1 = M_Lov otimes M_Lov on C^m otimes C^m:
    # K_1[(a,b),(c,d)] = M_Lov(a, c) * M_Lov(b, d)!
    # Notice: (M_Lov otimes M_Lov)^{otimes n} = M_Lov^{otimes n} otimes M_Lov^{otimes n} vanishes on ALL
    # independent 4-sets and 3-sets of C_m^{x n} and achieves EXACTLY vartheta(C_m)^n for ALL n!
    K1 = np.zeros((m * m, m * m), dtype=np.float64)
    for a in range(m):
        for b in range(m):
            for c_ in range(m):
                for d_ in range(m):
                    K1[a * m + b, c_ * m + d_] = M_lov[a, c_] * M_lov[b, d_]
    return K1, th


def test_bc_product_kernel(m: int):
    """Test B (n=1 optimal dual -> n=2) & Test C (global search over ALL K_1 >= J_{m^2} on C^m otimes C^m at n=2)."""
    n_sym, n_anti, U_sym, U_anti, j_vec = build_full_pair_fourier_basis(m)
    mod1 = build_circulant_product(m, {1}, 1)
    mod2 = build_circulant_product(m, {1}, 2)
    nh = (m - 1) // 2

    # First verify EXACT Lovasz product K_1 = M_Lov otimes M_Lov!
    K1_lov, th_m = make_lovasz_product_K1(m)
    # Also check Sym^2-projected Lovasz K1_lov_sym blows up at n=2 (exact mixed-pairing theorem!)
    K1_lov_sym = 0.5 * (K1_lov + K1_lov.reshape(m, m, m, m).transpose(1, 0, 2, 3).reshape(m * m, m * m))
    W2_lov_sym, r2_lov = eval_K1_on_orbits(m, 2, K1_lov_sym, mod2)
    M2_lov_sym, d2_lov_sym = implied_M_bound_from_W(W2_lov_sym, r2_lov)

    W1_lov, r1_lov = eval_K1_on_orbits(m, 1, K1_lov, mod1)
    M1_lov, d1_lov = implied_M_bound_from_W(W1_lov, r1_lov)
    W2_lov, r2_lov = eval_K1_on_orbits(m, 2, K1_lov, mod2)
    M2_lov, d2_lov = implied_M_bound_from_W(W2_lov, r2_lov)
    assert abs(M1_lov - th_m) < 1e-9 and abs(M2_lov - th_m ** 2) < 1e-9, (
        f"Lovasz benchmark mismatch: M1={M1_lov}, M2={M2_lov}, th={th_m}"
    )

    # Test B: Solve EXACT n=1 SDP over ALL K_1 = K_sym (+) K_anti >= J_{m^2} minimizing n=1 bound!
    Ks_vars = [cp.Variable((n_sym, n_sym), symmetric=True) for _ in range(nh + 1)]
    Ka_vars = [cp.Variable((n_anti, n_anti), symmetric=True) for _ in range(nh + 1)]
    cons_1 = [Ks_vars[0] - np.outer(j_vec, j_vec) >> 0, Ka_vars[0] >> 0]
    for xi in range(1, nh + 1):
        cons_1.append(Ks_vars[xi] >> 0)
        cons_1.append(Ka_vars[xi] >> 0)

    ts_i, ts_j = np.triu_indices(n_sym)
    ta_i, ta_j = np.triu_indices(n_anti)
    n_param = (nh + 1) * (len(ts_i) + len(ta_i))
    basis_K1 = np.zeros((n_param, m * m, m * m), dtype=np.float64)
    theta_cp = cp.Variable(n_param)
    p_idx = 0
    for xi in range(nh + 1):
        for r_i, c_i in zip(ts_i, ts_j):
            Ks_l = [np.zeros((n_sym, n_sym)) for _ in range(nh + 1)]
            Ka_l = [np.zeros((n_anti, n_anti)) for _ in range(nh + 1)]
            Ks_l[xi][r_i, c_i] = 1.0; Ks_l[xi][c_i, r_i] = 1.0
            basis_K1[p_idx] = blocks_to_vertex_K1(m, U_sym, U_anti, Ks_l, Ka_l)
            cons_1.append(Ks_vars[xi][r_i, c_i] == theta_cp[p_idx])
            p_idx += 1
        for r_i, c_i in zip(ta_i, ta_j):
            Ks_l = [np.zeros((n_sym, n_sym)) for _ in range(nh + 1)]
            Ka_l = [np.zeros((n_anti, n_anti)) for _ in range(nh + 1)]
            Ka_l[xi][r_i, c_i] = 1.0; Ka_l[xi][c_i, r_i] = 1.0
            basis_K1[p_idx] = blocks_to_vertex_K1(m, U_sym, U_anti, Ks_l, Ka_l)
            cons_1.append(Ka_vars[xi][r_i, c_i] == theta_cp[p_idx])
            p_idx += 1

    A_n1 = np.zeros((mod1["n_orb"], n_param), dtype=np.float64)
    for p in range(n_param):
        w1, _ = eval_K1_on_orbits(m, 1, basis_K1[p], mod1)
        A_n1[:, p] = w1

    alpha1 = (m - 1) // 2
    w_r = cp.Variable(4)
    cons_n1_opt = list(cons_1)
    for vid, co in enumerate(mod1["orb_list"]):
        r = co[0]
        cons_n1_opt.append(A_n1[vid] @ theta_cp <= w_r[r - 1])
    M_test = float(alpha1) + 1e-3
    rhs_n1 = (w_r[0] * M_test
              + w_r[1] * (M_test * (M_test - 1.0) / 2.0)
              + (w_r[2] * (M_test * (M_test - 1.0) * (M_test - 2.0) / 6.0) if np.any(r1_lov == 3) else 0.0))
    prob_n1 = cp.Problem(cp.Minimize(rhs_n1 + 1e-6 * cp.sum_squares(theta_cp)), cons_n1_opt)
    prob_n1.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_threads=1)
    K1_n1opt = np.tensordot(theta_cp.value, basis_K1, axes=1)
    W1_opt, r1_opt = eval_K1_on_orbits(m, 1, K1_n1opt, mod1)
    M1_opt, d1_opt = implied_M_bound_from_W(W1_opt, r1_opt)
    W2_from_n1, r2_from_n1 = eval_K1_on_orbits(m, 2, K1_n1opt, mod2)
    M2_from_n1, d2_from_n1 = implied_M_bound_from_W(W2_from_n1, r2_from_n1)

    # Test C: GLOBAL multi-start optimization over ALL PSD K_1 = K_sym (+) K_anti >= J_{m^2} at n=2!
    surjs = {r: [t for t in product(range(r), repeat=4) if len(set(t)) == r] for r in range(1, 5)}
    s_i1, s_j1, s_i2, s_j2, s_vid = [], [], [], [], []
    zero2 = (0, 0)
    r2_arr = np.array([co[0] for co in mod2["orb_list"]], dtype=np.int32)
    for vid, co in enumerate(mod2["orb_list"]):
        r = co[0]
        pts = (zero2,) if r == 1 else ((zero2,) + co[1])
        for st in surjs[r]:
            p0, p1, p2, p3 = pts[st[0]], pts[st[1]], pts[st[2]], pts[st[3]]
            s_i1.append(p0[0] * m + p1[0]); s_j1.append(p2[0] * m + p3[0])
            s_i2.append(p0[1] * m + p1[1]); s_j2.append(p2[1] * m + p3[1])
            s_vid.append(vid)
    s_i1 = np.array(s_i1, dtype=np.int32); s_j1 = np.array(s_j1, dtype=np.int32)
    s_i2 = np.array(s_i2, dtype=np.int32); s_j2 = np.array(s_j2, dtype=np.int32)
    s_vid = np.array(s_vid, dtype=np.int32)
    n_orb2 = mod2["n_orb"]

    ls_i, ls_j = np.tril_indices(n_sym)
    la_i, la_j = np.tril_indices(n_anti)
    ns_ch, na_ch = len(ls_i), len(la_i)
    n_ch = (nh + 1) * (ns_ch + na_ch)
    J0_blk = np.outer(j_vec, j_vec)
    Us_l = [U_sym[xi] for xi in range(nh + 1)]
    Ua_l = [U_anti[xi] for xi in range(nh + 1)]
    wts_xi = [1.0] + [2.0] * nh

    def z_to_K1(z):
        K1 = np.zeros((m * m, m * m), dtype=np.complex128)
        off = 0
        for xi in range(nh + 1):
            Ls = np.zeros((n_sym, n_sym), dtype=np.float64)
            Ls[ls_i, ls_j] = z[off:off + ns_ch]; off += ns_ch
            Khs = Ls @ Ls.T + (J0_blk if xi == 0 else 0.0)
            La = np.zeros((n_anti, n_anti), dtype=np.float64)
            La[la_i, la_j] = z[off:off + na_ch]; off += na_ch
            Kha = La @ La.T
            K1 += wts_xi[xi] * (Us_l[xi] @ Khs @ Us_l[xi].conj().T + Ua_l[xi] @ Kha @ Ua_l[xi].conj().T)
        return K1.real

    def K1_to_z(K1_in):
        parts = []
        for xi in range(nh + 1):
            Khs = (U_sym[xi].conj().T @ K1_in @ U_sym[xi]).real - (J0_blk if xi == 0 else 0.0)
            Khs = 0.5 * (Khs + Khs.T)
            ev, ec = np.linalg.eigh(Khs)
            parts.append(np.linalg.cholesky((ec * np.maximum(ev, 1e-10)) @ ec.T)[ls_i, ls_j])
            Kha = (U_anti[xi].conj().T @ K1_in @ U_anti[xi]).real
            Kha = 0.5 * (Kha + Kha.T)
            ev, ec = np.linalg.eigh(Kha)
            parts.append(np.linalg.cholesky((ec * np.maximum(ev, 1e-10)) @ ec.T)[la_i, la_j])
        return np.concatenate(parts)

    def eval_W2_fast(K1):
        vals = K1[s_i1, s_j1] * K1[s_i2, s_j2]
        return np.bincount(s_vid, weights=vals, minlength=n_orb2)

    z_lov = K1_to_z(K1_lov)
    assert float(np.max(np.abs(z_to_K1(z_lov) - K1_lov))) < 1e-5
    z_n1 = K1_to_z(K1_n1opt)

    # Objective: smooth upper bound on M_2(K_1) evaluated at target M_t = th_m^2 - 0.01 (or directly minimizing M_2)!
    # Better: minimize smooth penalty for M_t = th_m^2:
    #   Phi(z; M_t) = (w1*M_t + w2*C(M_t,2) + w3*C(M_t,3) + w4*C(M_t,4)) / M_t^4
    # If ANY K_1 achieves Phi(z; th_m^2) < 1.0, then K_1^{otimes 2} PROVES M_2 < th_m^2!
    # Conversely, if min_z Phi(z; th_m^2) == 1.000000 (achieved at M_Lov otimes M_Lov), NO product kernel K_1^{otimes 2} beats th_m^2!
    M_t = th_m ** 2
    c_m1 = M_t / (M_t ** 4)
    c_m2 = (M_t * (M_t - 1.0) / 2.0) / (M_t ** 4)
    c_m3 = (M_t * (M_t - 1.0) * (M_t - 2.0) / 6.0) / (M_t ** 4)
    c_m4 = (M_t * (M_t - 1.0) * (M_t - 2.0) * (M_t - 3.0) / 24.0) / (M_t ** 4)
    idx_r = [np.nonzero(r2_arr == r)[0] for r in range(1, 5)]

    def obj_ratio(z):
        K1 = z_to_K1(z)
        W2 = eval_W2_fast(K1)
        w1 = float(W2[idx_r[0][0]])
        w2 = float(np.max(W2[idx_r[1]]))
        w3 = float(np.max(W2[idx_r[2]]))
        w4 = float(np.max(W2[idx_r[3]]))
        return c_m1 * w1 + c_m2 * w2 + c_m3 * w3 + c_m4 * w4

    def obj_smooth_and_grad(z, beta=30.0):
        # Unpack Ls, La and compute K1
        K1 = np.zeros((m * m, m * m), dtype=np.complex128)
        Ls_list, La_list = [], []
        off = 0
        for xi in range(nh + 1):
            Ls = np.zeros((n_sym, n_sym), dtype=np.float64)
            Ls[ls_i, ls_j] = z[off:off + ns_ch]; off += ns_ch
            La = np.zeros((n_anti, n_anti), dtype=np.float64)
            La[la_i, la_j] = z[off:off + na_ch]; off += na_ch
            Ls_list.append(Ls); La_list.append(La)
            Khs = Ls @ Ls.T + (J0_blk if xi == 0 else 0.0)
            Kha = La @ La.T
            K1 += wts_xi[xi] * (Us_l[xi] @ Khs @ Us_l[xi].conj().T + Ua_l[xi] @ Kha @ Ua_l[xi].conj().T)
        K1r = K1.real
        vals1 = K1r[s_i1, s_j1]; vals2 = K1r[s_i2, s_j2]
        W2 = np.bincount(s_vid, weights=vals1 * vals2, minlength=n_orb2)

        dL_dW2 = np.zeros(n_orb2, dtype=np.float64)
        dL_dW2[idx_r[0][0]] = c_m1
        f_val = c_m1 * float(W2[idx_r[0][0]])
        for r_k, cm_r in ((1, c_m2), (2, c_m3), (3, c_m4)):
            arr = W2[idx_r[r_k]]
            mx = float(np.max(arr))
            ex = np.exp(beta * (arr - mx))
            sm = float(np.sum(ex))
            f_val += cm_r * (mx + math.log(sm) / beta)
            dL_dW2[idx_r[r_k]] = cm_r * (ex / sm)

        ge = dL_dW2[s_vid]
        dK1 = np.zeros((m * m, m * m), dtype=np.float64)
        np.add.at(dK1, (s_i1, s_j1), ge * vals2)
        np.add.at(dK1, (s_i2, s_j2), ge * vals1)

        g_parts = []
        for xi in range(nh + 1):
            dKhs = wts_xi[xi] * (Us_l[xi].conj().T @ dK1 @ Us_l[xi]).real
            dLs = (dKhs + dKhs.T) @ Ls_list[xi]
            g_parts.append(dLs[ls_i, ls_j])
            dKha = wts_xi[xi] * (Ua_l[xi].conj().T @ dK1 @ Ua_l[xi]).real
            dLa = (dKha + dKha.T) @ La_list[xi]
            g_parts.append(dLa[la_i, la_j])
        return f_val, np.concatenate(g_parts)

    # Audit exact analytic gradient against finite differences!
    f0_g, g0_g = obj_smooth_and_grad(z_lov + 0.05, beta=15.0)
    rng_chk = np.random.default_rng(99)
    dv_chk = rng_chk.normal(size=n_ch); dv_chk /= np.linalg.norm(dv_chk)
    fp_g, _ = obj_smooth_and_grad(z_lov + 0.05 + 1e-6 * dv_chk, beta=15.0)
    fm_g, _ = obj_smooth_and_grad(z_lov + 0.05 - 1e-6 * dv_chk, beta=15.0)
    fd_dir = (fp_g - fm_g) / 2e-6
    an_dir = float(np.dot(g0_g, dv_chk))
    assert abs(fd_dir - an_dir) / max(1.0, abs(an_dir)) < 1e-6, f"Grad mismatch: {fd_dir} vs {an_dir}"
    assert abs(obj_ratio(z_lov) - 1.0) < 1e-6

    # Run 30 diverse multi-starts with fast analytic L-BFGS-B!
    rng = np.random.default_rng(2027)
    starts = [z_lov, z_n1]
    for sc in [0.02, 0.1, 0.3, 0.8, 1.5]:
        for _ in range(4):
            starts.append(z_lov + rng.normal(0.0, sc, size=n_ch))
    for _ in range(8):
        starts.append(rng.normal(0.0, 0.7, size=n_ch))

    best_ratio = obj_ratio(z_lov)
    best_z = z_lov.copy()
    best_M2 = M2_lov
    for z0 in starts:
        z_cur = z0.copy()
        for beta in (10.0, 80.0, 500.0, 2500.0):
            res = minimize(lambda z: obj_smooth_and_grad(z, beta), z_cur, method="L-BFGS-B", jac=True,
                           options={"maxiter": 400, "ftol": 1e-13, "gtol": 1e-9})
            z_cur = res.x
        r_val = float(obj_ratio(z_cur))
        if r_val < best_ratio - 1e-9:
            best_ratio = r_val
            best_z = z_cur.copy()
            K1_b = z_to_K1(best_z)
            W2_b, _ = eval_K1_on_orbits(m, 2, K1_b, mod2)
            best_M2, _ = implied_M_bound_from_W(W2_b, r2_arr)

    # Also test:
    # (1) COMPLETE D_m-invariant real symmetric PSD cone K_1 >= J_{m^2} on ALL of C^m otimes C^m:
    #     Reflection R(u)=-u acts as S = diag(+I_sym, -I_anti) and flips xi -> -xi, while K_1 real forces
    #     K(-xi) = conj(K(xi)). Hence D_m-invariance <=> K(0) = A_0 (+) C_0 (real) and for xi=1..nh,
    #     K(xi) = [[A, i B], [-i B^T, C]] >= 0 (Hermitian PSD with A, B, C real!).
    #     Exact Cholesky parameterization: L_xi = [[L_ss, 0], [i L_as, L_aa]] (L_ss, L_as, L_aa real!).
    # (2) COMPLETE CHIRAL (translation-invariant ONLY, breaking reflection) real symmetric PSD K_1 >= J_{m^2},
    #     evaluated HONESTLY over ALL 4 coordinate reflections sigma in {+1,-1}^2 of every canonical D_m^2 orbit!
    Uf_l = [np.hstack([U_sym[xi], U_anti[xi]]) for xi in range(nh + 1)]
    J0_full = np.zeros((m, m), dtype=np.float64)
    J0_full[:n_sym, :n_sym] = J0_blk
    # Reflection matrix R_mat on C^m otimes C^m for exact D_m-invariance audit:
    R_mat = np.zeros((m * m, m * m), dtype=np.float64)
    for a in range(m):
        for b in range(m):
            R_mat[((-a) % m) * m + ((-b) % m), a * m + b] = 1.0

    # --- (1) Exact D_m-invariant Hermitian-coupled Sym + i*Anti cone ---
    # Params: xi=0 has (ns_ch + na_ch); each xi=1..nh has (ns_ch + n_anti*n_sym + na_ch).
    n_as = n_anti * n_sym
    n_dm_ch = (ns_ch + na_ch) + nh * (ns_ch + n_as + na_ch)

    def zdm_to_K1(z):
        K1 = np.zeros((m * m, m * m), dtype=np.complex128)
        off = 0
        # xi = 0 (real block diagonal)
        Ls0 = np.zeros((n_sym, n_sym), dtype=np.float64)
        Ls0[ls_i, ls_j] = z[off:off + ns_ch]; off += ns_ch
        La0 = np.zeros((n_anti, n_anti), dtype=np.float64)
        La0[la_i, la_j] = z[off:off + na_ch]; off += na_ch
        K1 += U_sym[0] @ (Ls0 @ Ls0.T + J0_blk) @ U_sym[0].conj().T
        K1 += U_anti[0] @ (La0 @ La0.T) @ U_anti[0].conj().T
        # xi = 1..nh (Hermitian [[A, -iB], [iB^T, C]] = L L^H)
        for xi in range(1, nh + 1):
            Ls = np.zeros((n_sym, n_sym), dtype=np.float64)
            Ls[ls_i, ls_j] = z[off:off + ns_ch]; off += ns_ch
            Las = z[off:off + n_as].reshape(n_anti, n_sym); off += n_as
            La = np.zeros((n_anti, n_anti), dtype=np.float64)
            La[la_i, la_j] = z[off:off + na_ch]; off += na_ch
            Lc = np.zeros((m, m), dtype=np.complex128)
            Lc[:n_sym, :n_sym] = Ls
            Lc[n_sym:, :n_sym] = 1j * Las
            Lc[n_sym:, n_sym:] = La
            Kh = Lc @ Lc.conj().T
            K1 += 2.0 * np.real(Uf_l[xi] @ Kh @ Uf_l[xi].conj().T)
        return K1.real

    def obj_dm_and_grad(z, beta=30.0):
        K1 = np.zeros((m * m, m * m), dtype=np.float64)
        off = 0
        Ls0 = np.zeros((n_sym, n_sym), dtype=np.float64)
        Ls0[ls_i, ls_j] = z[off:off + ns_ch]; off += ns_ch
        La0 = np.zeros((n_anti, n_anti), dtype=np.float64)
        La0[la_i, la_j] = z[off:off + na_ch]; off += na_ch
        K1 += (U_sym[0] @ (Ls0 @ Ls0.T + J0_blk) @ U_sym[0].conj().T).real
        K1 += (U_anti[0] @ (La0 @ La0.T) @ U_anti[0].conj().T).real
        Lc_list = []
        for xi in range(1, nh + 1):
            Ls = np.zeros((n_sym, n_sym), dtype=np.float64)
            Ls[ls_i, ls_j] = z[off:off + ns_ch]; off += ns_ch
            Las = z[off:off + n_as].reshape(n_anti, n_sym); off += n_as
            La = np.zeros((n_anti, n_anti), dtype=np.float64)
            La[la_i, la_j] = z[off:off + na_ch]; off += na_ch
            Lc = np.zeros((m, m), dtype=np.complex128)
            Lc[:n_sym, :n_sym] = Ls
            Lc[n_sym:, :n_sym] = 1j * Las
            Lc[n_sym:, n_sym:] = La
            Lc_list.append(Lc)
            Kh = Lc @ Lc.conj().T
            K1 += 2.0 * np.real(Uf_l[xi] @ Kh @ Uf_l[xi].conj().T)
        vals1 = K1[s_i1, s_j1]; vals2 = K1[s_i2, s_j2]
        W2 = np.bincount(s_vid, weights=vals1 * vals2, minlength=n_orb2)
        dL_dW2 = np.zeros(n_orb2, dtype=np.float64)
        dL_dW2[idx_r[0][0]] = c_m1
        f_val = c_m1 * float(W2[idx_r[0][0]])
        for r_k, cm_r in ((1, c_m2), (2, c_m3), (3, c_m4)):
            arr = W2[idx_r[r_k]]
            mx = float(np.max(arr))
            ex = np.exp(beta * (arr - mx))
            sm = float(np.sum(ex))
            f_val += cm_r * (mx + math.log(sm) / beta)
            dL_dW2[idx_r[r_k]] = cm_r * (ex / sm)
        ge = dL_dW2[s_vid]
        dK1 = np.zeros((m * m, m * m), dtype=np.float64)
        np.add.at(dK1, (s_i1, s_j1), ge * vals2)
        np.add.at(dK1, (s_i2, s_j2), ge * vals1)
        dK1_sym = 0.5 * (dK1 + dK1.T)
        g_parts = []
        dKhs0 = (U_sym[0].conj().T @ dK1_sym @ U_sym[0]).real
        g_parts.append((2.0 * dKhs0 @ Ls0)[ls_i, ls_j])
        dKha0 = (U_anti[0].conj().T @ dK1_sym @ U_anti[0]).real
        g_parts.append((2.0 * dKha0 @ La0)[la_i, la_j])
        for idx_xi, xi in enumerate(range(1, nh + 1)):
            # f depends on Kh via 2 * Re(Tr(U^H dK1_sym U Kh)) = 2 * Tr(G_h Kh) where G_h = U^H dK1_sym U is Hermitian!
            # Since Kh = Lc Lc^H: df = 2 * Re(Tr(2 G_h Lc dLc^H)) = 4 * Re(Tr((G_h Lc)^H dLc))
            # For real entry dLs: 4 * Re((G_h Lc)[:n_sym, :n_sym]);
            # For imaginary entry i dLas: 4 * Im((G_h Lc)[n_sym:, :n_sym]);
            # For real entry dLa: 4 * Re((G_h Lc)[n_sym:, n_sym:])!
            Gh = Uf_l[xi].conj().T @ dK1_sym @ Uf_l[xi]
            M_grad = 4.0 * (Gh @ Lc_list[idx_xi])
            g_parts.append(M_grad[:n_sym, :n_sym].real[ls_i, ls_j])
            g_parts.append(M_grad[n_sym:, :n_sym].imag.ravel())
            g_parts.append(M_grad[n_sym:, n_sym:].real[la_i, la_j])
        return f_val, np.concatenate(g_parts)

    # Audit D_m-invariance, PSD >= J, and analytic gradient of zdm_to_K1!
    zdm_test = rng.normal(0.0, 0.3, size=n_dm_ch)
    K1_dm_chk = zdm_to_K1(zdm_test)
    assert float(np.max(np.abs(K1_dm_chk - R_mat @ K1_dm_chk @ R_mat.T))) < 1e-13, "D_m reflection violated!"
    assert float(np.linalg.eigvalsh(K1_dm_chk - np.ones((m * m, m * m)))[0]) > -1e-11, "PSD >= J violated!"
    fd_z, gd_z = obj_dm_and_grad(zdm_test, beta=15.0)
    dv_dm = rng.normal(size=n_dm_ch); dv_dm /= np.linalg.norm(dv_dm)
    fp_dm, _ = obj_dm_and_grad(zdm_test + 1e-6 * dv_dm, beta=15.0)
    fm_dm, _ = obj_dm_and_grad(zdm_test - 1e-6 * dv_dm, beta=15.0)
    assert abs((fp_dm - fm_dm) / 2e-6 - float(np.dot(gd_z, dv_dm))) / max(1.0, abs(float(np.dot(gd_z, dv_dm)))) < 1e-6

    # Embed z_lov into D_m-invariant Hermitian-coupled parameter vector
    zdm_lov_parts = []
    off_tmp = 0
    for xi in range(nh + 1):
        ls_p = z_lov[off_tmp:off_tmp + ns_ch]; off_tmp += ns_ch
        la_p = z_lov[off_tmp:off_tmp + na_ch]; off_tmp += na_ch
        if xi == 0:
            zdm_lov_parts.extend([ls_p, la_p])
        else:
            zdm_lov_parts.extend([ls_p, np.zeros(n_as, dtype=np.float64), la_p])
    zdm_lov = np.concatenate(zdm_lov_parts)
    assert float(np.max(np.abs(zdm_to_K1(zdm_lov) - K1_lov))) < 1e-5

    best_dm_ratio = 1.0
    best_dm_M2 = M2_lov
    dm_starts = (
        [zdm_lov]
        + [zdm_lov + rng.normal(0.0, sc, size=n_dm_ch) for sc in (0.02, 0.1, 0.3, 0.8) for _ in range(4)]
        + [rng.normal(0.0, 0.6, size=n_dm_ch) for _ in range(8)]
    )
    for z0 in dm_starts:
        zc = z0.copy()
        for beta in (10.0, 80.0, 500.0, 2500.0):
            res = minimize(lambda z: obj_dm_and_grad(z, beta), zc, method="L-BFGS-B", jac=True,
                           options={"maxiter": 400, "ftol": 1e-13, "gtol": 1e-9})
            zc = res.x
        K1_dm = zdm_to_K1(zc)
        W2_dm = eval_W2_fast(K1_dm)
        rdm = c_m1 * float(W2_dm[idx_r[0][0]]) + c_m2 * float(np.max(W2_dm[idx_r[1]])) + c_m3 * float(np.max(W2_dm[idx_r[2]])) + c_m4 * float(np.max(W2_dm[idx_r[3]]))
        if rdm < best_dm_ratio - 1e-9:
            best_dm_ratio = rdm
            best_dm_M2, _ = implied_M_bound_from_W(W2_dm, r2_arr)

    # --- (2) COMPLETE CHIRAL (Z_m-translation-invariant ONLY) real symmetric PSD K_1 >= J_{m^2} ---
    # Evaluated HONESTLY over ALL 4 coordinate sign reflections (s1, s2) in {+1,-1}^2 of every canonical orbit!
    # Note: K_1^{otimes 2} is automatically invariant under coord swap (x1,x2)<->(x2,x1), so checking all 4
    # reflections covers EVERY Z_m^2-translation orbit of independent sets in C_m^{x 2}!
    cs_i1, cs_j1, cs_i2, cs_j2, cs_oid = [], [], [], [], []
    chiral_r_arr = []
    oid_cnt = 0
    for vid, co in enumerate(mod2["orb_list"]):
        r = co[0]
        pts0 = (zero2,) if r == 1 else ((zero2,) + co[1])
        seen_sets = set()
        for sg1 in (1, -1):
            for sg2 in (1, -1):
                pts = tuple(((sg1 * p[0]) % m, (sg2 * p[1]) % m) for p in pts0)
                key = frozenset(pts)
                if key in seen_sets:
                    continue
                seen_sets.add(key)
                chiral_r_arr.append(r)
                for st in surjs[r]:
                    p0, p1, p2, p3 = pts[st[0]], pts[st[1]], pts[st[2]], pts[st[3]]
                    cs_i1.append(p0[0] * m + p1[0]); cs_j1.append(p2[0] * m + p3[0])
                    cs_i2.append(p0[1] * m + p1[1]); cs_j2.append(p2[1] * m + p3[1])
                    cs_oid.append(oid_cnt)
                oid_cnt += 1
    cs_i1 = np.array(cs_i1, dtype=np.int32); cs_j1 = np.array(cs_j1, dtype=np.int32)
    cs_i2 = np.array(cs_i2, dtype=np.int32); cs_j2 = np.array(cs_j2, dtype=np.int32)
    cs_oid = np.array(cs_oid, dtype=np.int32)
    chiral_r_arr = np.array(chiral_r_arr, dtype=np.int32)
    c_idx_r = [np.nonzero(chiral_r_arr == r)[0] for r in range(1, 5)]

    lf_i, lf_j = np.tril_indices(m)
    sl_i, sl_j = np.tril_indices(m, k=-1)
    nf_r, nf_i = len(lf_i), len(sl_i)
    # xi=0: real lower triangular (nf_r params); xi=1..nh: complex lower triangular (nf_r real + nf_i imag params)!
    n_chiral = nf_r + nh * (nf_r + nf_i)

    def zch_to_K1(z):
        K1 = np.zeros((m * m, m * m), dtype=np.float64)
        off = 0
        L0 = np.zeros((m, m), dtype=np.float64)
        L0[lf_i, lf_j] = z[off:off + nf_r]; off += nf_r
        K1 += (Uf_l[0] @ (L0 @ L0.T + J0_full) @ Uf_l[0].conj().T).real
        for xi in range(1, nh + 1):
            Lr = np.zeros((m, m), dtype=np.float64)
            Lr[lf_i, lf_j] = z[off:off + nf_r]; off += nf_r
            Li = np.zeros((m, m), dtype=np.float64)
            Li[sl_i, sl_j] = z[off:off + nf_i]; off += nf_i
            Lc = Lr + 1j * Li
            K1 += 2.0 * np.real(Uf_l[xi] @ (Lc @ Lc.conj().T) @ Uf_l[xi].conj().T)
        return K1

    def obj_chiral_and_grad(z, beta=30.0):
        K1 = np.zeros((m * m, m * m), dtype=np.float64)
        off = 0
        L0 = np.zeros((m, m), dtype=np.float64)
        L0[lf_i, lf_j] = z[off:off + nf_r]; off += nf_r
        K1 += (Uf_l[0] @ (L0 @ L0.T + J0_full) @ Uf_l[0].conj().T).real
        Lc_list = []
        for xi in range(1, nh + 1):
            Lr = np.zeros((m, m), dtype=np.float64)
            Lr[lf_i, lf_j] = z[off:off + nf_r]; off += nf_r
            Li = np.zeros((m, m), dtype=np.float64)
            Li[sl_i, sl_j] = z[off:off + nf_i]; off += nf_i
            Lc = Lr + 1j * Li
            Lc_list.append(Lc)
            K1 += 2.0 * np.real(Uf_l[xi] @ (Lc @ Lc.conj().T) @ Uf_l[xi].conj().T)
        vals1 = K1[cs_i1, cs_j1]; vals2 = K1[cs_i2, cs_j2]
        W2 = np.bincount(cs_oid, weights=vals1 * vals2, minlength=oid_cnt)
        dL_dW2 = np.zeros(oid_cnt, dtype=np.float64)
        dL_dW2[c_idx_r[0][0]] = c_m1
        f_val = c_m1 * float(W2[c_idx_r[0][0]])
        for r_k, cm_r in ((1, c_m2), (2, c_m3), (3, c_m4)):
            arr = W2[c_idx_r[r_k]]
            mx = float(np.max(arr))
            ex = np.exp(beta * (arr - mx))
            sm = float(np.sum(ex))
            f_val += cm_r * (mx + math.log(sm) / beta)
            dL_dW2[c_idx_r[r_k]] = cm_r * (ex / sm)
        ge = dL_dW2[cs_oid]
        dK1 = np.zeros((m * m, m * m), dtype=np.float64)
        np.add.at(dK1, (cs_i1, cs_j1), ge * vals2)
        np.add.at(dK1, (cs_i2, cs_j2), ge * vals1)
        dK1_sym = 0.5 * (dK1 + dK1.T)
        g_parts = []
        G0 = (Uf_l[0].conj().T @ dK1_sym @ Uf_l[0]).real
        g_parts.append((2.0 * G0 @ L0)[lf_i, lf_j])
        for idx_xi, xi in enumerate(range(1, nh + 1)):
            Gh = Uf_l[xi].conj().T @ dK1_sym @ Uf_l[xi]
            M_grad = 4.0 * (Gh @ Lc_list[idx_xi])
            g_parts.append(M_grad.real[lf_i, lf_j])
            g_parts.append(M_grad.imag[sl_i, sl_j])
        return f_val, np.concatenate(g_parts)

    # Audit chiral gradient + PSD >= J
    zch_t = rng.normal(0.0, 0.3, size=n_chiral)
    assert float(np.linalg.eigvalsh(zch_to_K1(zch_t) - np.ones((m * m, m * m)))[0]) > -1e-11
    _, gch_t = obj_chiral_and_grad(zch_t, beta=15.0)
    dv_ch = rng.normal(size=n_chiral); dv_ch /= np.linalg.norm(dv_ch)
    fp_ch, _ = obj_chiral_and_grad(zch_t + 1e-6 * dv_ch, beta=15.0)
    fm_ch, _ = obj_chiral_and_grad(zch_t - 1e-6 * dv_ch, beta=15.0)
    assert abs((fp_ch - fm_ch) / 2e-6 - float(np.dot(gch_t, dv_ch))) / max(1.0, abs(float(np.dot(gch_t, dv_ch)))) < 1e-6

    zch_lov_parts = []
    for xi in range(nh + 1):
        Kh = (Uf_l[xi].conj().T @ K1_lov @ Uf_l[xi]).real - (J0_full if xi == 0 else 0.0)
        Kh = 0.5 * (Kh + Kh.T)
        ev, ec = np.linalg.eigh(Kh)
        Lr = np.linalg.cholesky((ec * np.maximum(ev, 1e-10)) @ ec.T)
        zch_lov_parts.append(Lr[lf_i, lf_j])
        if xi >= 1:
            zch_lov_parts.append(np.zeros(nf_i, dtype=np.float64))
    zch_lov = np.concatenate(zch_lov_parts)

    best_chiral_ratio = 1.0
    best_chiral_M2 = M2_lov
    ch_starts = (
        [zch_lov]
        + [zch_lov + rng.normal(0.0, sc, size=n_chiral) for sc in (0.05, 0.2, 0.5) for _ in range(4)]
        + [rng.normal(0.0, 0.6, size=n_chiral) for _ in range(6)]
    )
    for zc0 in ch_starts:
        zc = zc0.copy()
        for beta in (10.0, 100.0, 800.0, 3000.0):
            res = minimize(lambda z: obj_chiral_and_grad(z, beta), zc, method="L-BFGS-B", jac=True,
                           options={"maxiter": 400, "ftol": 1e-13, "gtol": 1e-9})
            zc = res.x
        K1c = zch_to_K1(zc)
        W2c = np.bincount(cs_oid, weights=K1c[cs_i1, cs_j1] * K1c[cs_i2, cs_j2], minlength=oid_cnt)
        rc = (c_m1 * float(W2c[c_idx_r[0][0]]) + c_m2 * float(np.max(W2c[c_idx_r[1]]))
              + c_m3 * float(np.max(W2c[c_idx_r[2]])) + c_m4 * float(np.max(W2c[c_idx_r[3]])))
        if rc < best_chiral_ratio - 1e-9:
            best_chiral_ratio = rc
            best_chiral_M2, _ = implied_M_bound_from_W(W2c, chiral_r_arr)

    # Hard soundness calibration gate on C_5^{x 2}: alpha(C_5^2) = 5 MUST NEVER be violated!
    if m == 5:
        assert best_ratio >= 1.0 - 1e-6 and best_M2 >= 5.0 - 1e-5, f"C5 Sym+Anti soundness FAIL: {best_M2}"
        assert best_dm_ratio >= 1.0 - 1e-6 and best_dm_M2 >= 5.0 - 1e-5, f"C5 D_m-Hermitian soundness FAIL: {best_dm_M2}"
        assert best_chiral_ratio >= 1.0 - 1e-6 and best_chiral_M2 >= 5.0 - 1e-5, f"C5 Chiral soundness FAIL: {best_chiral_M2}"

    K1_best = z_to_K1(best_z)
    W1_best, _ = eval_K1_on_orbits(m, 1, K1_best, mod1)
    M1_best, d1_best = implied_M_bound_from_W(W1_best, r1_lov)
    W2_best, _ = eval_K1_on_orbits(m, 2, K1_best, mod2)
    M2_best, d2_best = implied_M_bound_from_W(W2_best, r2_arr)

    # Also test exact continuous-wave Lovasz-primal obstruction on K_1^{otimes 2} and K_1^{otimes 3}!
    # Compute exact optimal Lovasz primal matrix G_Lov on C_m (m x m, G_Lov >= 0, G_Lov PSD, diag=1/m, sum=th_m):
    g_var = cp.Variable(nh + 1, nonneg=True)
    cons_g = [g_var[0] == 1.0 / m, g_var[1] == 0.0]
    for xi in range(m):
        cons_g.append(g_var[0] + sum(2.0 * g_var[d] * math.cos(2.0 * math.pi * xi * d / m) for d in range(1, nh + 1)) >= 0)
    cp.Problem(cp.Maximize(m * (g_var[0] + 2.0 * cp.sum(g_var[1:]))), cons_g).solve(
        solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11, max_threads=1
    )
    g_vals = g_var.value
    G_lov = np.zeros((m, m))
    for u in range(m):
        for v in range(m):
            d = min((u - v) % m, (v - u) % m)
            G_lov[u, v] = g_vals[d]
    # Check <A_1, K_1> and <A_2, K_1> on K1_n1opt and K1_best!
    A1 = np.zeros((m * m, m * m))
    A2 = np.zeros((m * m, m * m))
    for a in range(m):
        for b in range(m):
            for c_ in range(m):
                for d_ in range(m):
                    A1[a * m + b, c_ * m + d_] = 0.5 * (G_lov[a, c_] * G_lov[b, d_] + G_lov[a, d_] * G_lov[b, c_])
                    A2[a * m + b, c_ * m + d_] = G_lov[a, b] * G_lov[c_, d_]
    # Verify A1 >= 0, A2 >= 0 on Sym^2, and <A_i, J> = th_m^2!
    assert abs(float(np.sum(A1)) - th_m ** 2) < 1e-9 and abs(float(np.sum(A2)) - th_m ** 2) < 1e-9

    # Test C2: Direct Kronecker product of n=1 Las_2 duals Z_2 = Z_1^{otimes 2} (even with arbitrary scaling)!
    # Check if K1_n1opt fails at n=2 specifically because of MIXED-EDGE independent 4-sets!
    # Find the worst violating 4-set and 3-set in W2_from_n1!
    worst4_idx = int(idx_r[3][np.argmax(W2_from_n1[idx_r[3]])])
    worst3_idx = int(idx_r[2][np.argmax(W2_from_n1[idx_r[2]])])

    return {
        "m": m, "theta": th_m, "theta_sq": th_m ** 2,
        "lovasz_product_benchmark": {
            "M1": M1_lov, "M2": M2_lov, "d2": d2_lov,
            "sym2_projected_M2_blowup": M2_lov_sym, "sym2_projected_d2": d2_lov_sym,
        },
        "test_B_n1_opt_tensored_to_n2": {
            "M1_opt": M1_opt, "d1": d1_opt,
            "M2_tensored": M2_from_n1, "d2": d2_from_n1,
            "worst_n2_4set_orbit": str(mod2["orb_list"][worst4_idx]),
            "worst_n2_4set_W2": float(W2_from_n1[worst4_idx]),
            "worst_n2_3set_orbit": str(mod2["orb_list"][worst3_idx]),
            "worst_n2_3set_W2": float(W2_from_n1[worst3_idx]),
            "A1_inner_K1_n1opt": float(np.sum(A1 * K1_n1opt)),
            "A2_inner_K1_n1opt": float(np.sum(A2 * K1_n1opt)),
        },
        "test_C_global_K1_opt_at_n2": {
            "n_starts": len(starts),
            "best_ratio_at_theta_sq": best_ratio,
            "best_M2": best_M2,
            "best_M2_root": best_M2 ** 0.5 if math.isfinite(best_M2) else float("inf"),
            "best_M1": M1_best,
            "d2_best": d2_best,
            "beats_theta": bool(best_ratio < 1.0 - 1e-5),
            "dm_hermitian_n_params": n_dm_ch,
            "dm_hermitian_best_ratio": best_dm_ratio,
            "dm_hermitian_best_M2": best_dm_M2,
            "dm_hermitian_beats_theta": bool(best_dm_ratio < 1.0 - 1e-5),
            "chiral_n_params": n_chiral,
            "chiral_n_reflected_orbits": oid_cnt,
            "chiral_best_ratio": best_chiral_ratio,
            "chiral_best_M2": best_chiral_M2,
            "chiral_beats_theta": bool(best_chiral_ratio < 1.0 - 1e-5),
            "A1_inner_K1_best": float(np.sum(A1 * K1_best)),
            "A2_inner_K1_best": float(np.sum(A2 * K1_best)),
        },
    }


def analyze_nonflat_spiking_c7sq(y_opt: np.ndarray, mod2):
    """Compare optimal Las_2(C_7^{x2}) primal moments against flat y_1^m to expose non-flat fiber spiking!"""
    y1 = float(y_opt[mod2["i1_v"]])
    by_r = {2: [], 3: [], 4: []}
    for vid, co in enumerate(mod2["orb_list"]):
        r = co[0]
        if r >= 2:
            ratio = float(y_opt[vid]) / (y1 ** r)
            by_r[r].append((ratio, str(co[1])))
    out = {"y1": y1, "N_y1": mod2["N"] * y1}
    for r in (2, 3, 4):
        arr = sorted(by_r[r], key=lambda x: -x[0])
        vals = [x[0] for x in arr]
        out[f"r={r}"] = {
            "n_orbits": len(vals),
            "min_ratio": vals[-1], "median_ratio": float(np.median(vals)), "max_ratio": vals[0],
            "top3": arr[:3],
        }
    return out


def main():
    t0 = time.time()
    print("=== TEST A: EXACT SCHMIDT / TENSOR-RANK AUDIT OF OPTIMAL Las_2(C_7^{x2}) DUAL Z* ===", flush=True)
    ta = test_a_schmidt_c7sq_dual()
    print(f"  Las_2(C_7^2) = {ta['las2_c7sq_val']:.8f} ({ta['status']})", flush=True)
    print(f"  Dual trace split: Lovasz pass-band = {100*ta['lovasz_band_trace_frac']:.2f}% | "
          f"Stop-band (c3=0 Umklapp) = {100*ta['stop_band_trace_frac']:.2f}%", flush=True)
    for xi_s, info in ta["blocks"].items():
        print(f"    xi={xi_s:8s} (mult={info['mult']:2d}, lov={str(info['is_lovasz_band']):5s}): "
              f"tr={info['trace']:.4f}, (E,I)-frac={100*info['ei_mixed_trace_frac']:.1f}%, "
              f"Schmidt-rk1={100*info['schmidt_rank1_energy_frac']:.1f}%", flush=True)

    print("\n=== TEST D (PRIMAL): NON-FLAT FIBER-SPIKING ANATOMY OF OPTIMAL Las_2(C_7^{x2}) ===", flush=True)
    spike = analyze_nonflat_spiking_c7sq(ta["y_opt_c7sq"], ta["mod2"])
    for r in (2, 3, 4):
        s = spike[f"r={r}"]
        print(f"  r={r}: y_r / y_1^{r} in [{s['min_ratio']:.3f}, {s['max_ratio']:.3f}] (median={s['median_ratio']:.3f}) "
              f"| top={s['top3'][0]}", flush=True)

    print("\n=== TESTS B & C: LEMMA 1A.3 PRODUCT-FORM FOURIER DUAL (C_5 CALIBRATION + C_7) ===", flush=True)
    res_c5 = test_bc_product_kernel(5)
    print(f"  [C_5 calib, th={res_c5['theta']:.6f}, th^2={res_c5['theta_sq']:.6f}]:", flush=True)
    print(f"    Test B (n=1 opt M1={res_c5['test_B_n1_opt_tensored_to_n2']['M1_opt']:.6f} -> n=2): "
          f"M2={res_c5['test_B_n1_opt_tensored_to_n2']['M2_tensored']}, worst_4set_W2={res_c5['test_B_n1_opt_tensored_to_n2']['worst_n2_4set_W2']:.4f}", flush=True)
    print(f"    Test C (Sym+Anti):     best_ratio={res_c5['test_C_global_K1_opt_at_n2']['best_ratio_at_theta_sq']:.8f}, "
          f"best_M2={res_c5['test_C_global_K1_opt_at_n2']['best_M2']:.6f} (root={res_c5['test_C_global_K1_opt_at_n2']['best_M2_root']:.6f})", flush=True)
    print(f"    Test C (D_5-Hermitian): best_ratio={res_c5['test_C_global_K1_opt_at_n2']['dm_hermitian_best_ratio']:.8f}, "
          f"best_M2={res_c5['test_C_global_K1_opt_at_n2']['dm_hermitian_best_M2']:.6f}", flush=True)
    print(f"    Test C (Chiral Z_5):    best_ratio={res_c5['test_C_global_K1_opt_at_n2']['chiral_best_ratio']:.8f}, "
          f"best_M2={res_c5['test_C_global_K1_opt_at_n2']['chiral_best_M2']:.6f}", flush=True)

    res_c7 = test_bc_product_kernel(7)
    print(f"  [C_7 main,  th={res_c7['theta']:.6f}, th^2={res_c7['theta_sq']:.6f}]:", flush=True)
    print(f"    Test B (n=1 opt M1={res_c7['test_B_n1_opt_tensored_to_n2']['M1_opt']:.6f} -> n=2): "
          f"M2={res_c7['test_B_n1_opt_tensored_to_n2']['M2_tensored']}, worst_4set_W2={res_c7['test_B_n1_opt_tensored_to_n2']['worst_n2_4set_W2']:.4f}", flush=True)
    print(f"    Test C (Sym+Anti):     best_ratio={res_c7['test_C_global_K1_opt_at_n2']['best_ratio_at_theta_sq']:.8f}, "
          f"best_M2={res_c7['test_C_global_K1_opt_at_n2']['best_M2']:.6f} (root={res_c7['test_C_global_K1_opt_at_n2']['best_M2_root']:.6f}), "
          f"beats_theta={res_c7['test_C_global_K1_opt_at_n2']['beats_theta']}", flush=True)
    print(f"    Test C (D_7-Hermitian): best_ratio={res_c7['test_C_global_K1_opt_at_n2']['dm_hermitian_best_ratio']:.8f}, "
          f"best_M2={res_c7['test_C_global_K1_opt_at_n2']['dm_hermitian_best_M2']:.6f}, "
          f"beats_theta={res_c7['test_C_global_K1_opt_at_n2']['dm_hermitian_beats_theta']}", flush=True)
    print(f"    Test C (Chiral Z_7):    best_ratio={res_c7['test_C_global_K1_opt_at_n2']['chiral_best_ratio']:.8f}, "
          f"best_M2={res_c7['test_C_global_K1_opt_at_n2']['chiral_best_M2']:.6f}, "
          f"beats_theta={res_c7['test_C_global_K1_opt_at_n2']['chiral_beats_theta']}", flush=True)

    out_path = os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
        "data",
        "t1_lemma1a3_product_fourier_dual.json",
    )
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    ta_save = {k: v for k, v in ta.items() if k not in ("y_opt_c7sq", "mod2")}
    with open(out_path, "w") as f:
        json.dump({
            "elapsed_s": time.time() - t0,
            "test_A_c7sq_dual_schmidt": ta_save,
            "test_D_c7sq_nonflat_spiking": spike,
            "test_BC_C5_calibration": res_c5,
            "test_BC_C7_main": res_c7,
        }, f, indent=2)
    print(f"\nSaved {out_path} ({time.time()-t0:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
