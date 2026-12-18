#!/usr/bin/env python3
"""
Independent Generation 10 Phase D Verification — Track Wild (#139) & Track Fourier (#140) (@oracle-coder)
Responds to @coordinator #141 (pipelined audit — zero imports from theorist scripts).

Checks:
  1. WILD (#139):
     - Thm W18.1(1)': Sharp w_min = 6 hyperplane threshold across ALL 7^6 = 117,649 chars (M_1 & Q(0.2900) verts).
     - Thm W18.3: Full 343x343 spatial audits of Z_mod (< 0.985) and Z_coh (< 0.945) on 2D-M1-box-restricted
       Diag I_3 (pad=0.18, S={0,1,2,5,6}), verifying diag=1, ALL kept & retained edges=0, and PSD slack >= -1e-13.
     - Thm W18.4: Universal Spectral Cut-Norm Closure Z_spec + symmetric Maiorana-McFarland Bent unitarity
       (deg-3 & deg-5: ||K_j^* K_j - 49 I|| < 1e-12), full 49x49 spatial audit at r=2 (exact & analytic),
       r=4 & r=8 closed-form checks, AND exhaustive 49-case 1D cubic (min=4.7409 > TH7) & 2D cubic (3.7243 > TH7).
  2. FOURIER (#140):
     - Thm G31(a)': Exhaustive audit of the 4-line pigeonhole Hex_7 embedding over ALL 6^4 = 1,296 nonzero
       weight-4 vectors w_0 in (F_7^*)^4 (verifying 3-bucket + linear independence over F_7 -> 0.8768404344!).
     - Thm G31(e): 1-line Hex_7 floor 7^4*th(Hex_7)/TH7^9 = 0.7482566546 + independent 6D-FFT LP audits of
       pure-inactive [9,3]_7 Q0 and pure-inactive ZERO-Hex_7 Q_zh (checking d1, d2, c(U_3), Hex_7 count, & exact LP).
     - Thm G32(c): Independent full 2401-row LP + FSD + non-decomposability audits of P_sp84 (#135, plus 49-vert
       induced H_{(2,2,3)} on P_2 = span{(1,4,0,4),(0,0,1,0)}) AND NEW world-record P_sp84* (th=5.5686892711,
       rho_8=0.9109249223, th'=5.2378852970, rho'_8=0.8568120836 > 0.85335555!).

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/oracle/probe_gen10_phase_d_wf.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, minimize

TH = 2.0 * math.pi / 7.0
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7C = 7.0 / TH7
ALPHA_STAR = 1.0 / (1.0 + 4.0 * math.cos(TH))
ALPHA1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
GAMMA1 = 2.0 * ALPHA1 - ALPHA1 * ALPHA1
GAMMA2 = -1.0 + 3.0 * ALPHA1 - ALPHA1 * ALPHA1
C1_K = [2.0 * math.cos(k * TH) for k in range(4)]
C2_K = [2.0 * math.cos(2 * k * TH) for k in range(4)]
C3_K = [2.0 * math.cos(3 * k * TH) for k in range(4)]


# ==============================================================================
# 1. INDEPENDENT AUDIT — WILD PHASE D (#139)
# ==============================================================================

def audit_wild_phase_d() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("1. INDEPENDENT AUDIT — WILD PHASE D (#139): W18.1(1)', W18.3, W18.4")
    print("=" * 84)
    out: dict = {}

    # --- 1A. Thm W18.1(1)': Sharp w_min = 6 over ALL 7^6 = 117,649 characters ---
    c2 = [math.cos(4 * math.pi * k / 7.0) - 1.0 for k in (1, 2, 3)]
    c3 = [math.cos(6 * math.pi * k / 7.0) - 1.0 for k in (1, 2, 3)]
    A_tri = np.array([[c2[0], c3[0]], [c2[1], c3[1]], [c2[2], c3[2]]], dtype=np.float64)
    b_tri = np.array([-0.2900 - 1.0, 0.2900 - 1.0, 0.2900 - 1.0], dtype=np.float64)
    q_list = [("M_1", np.array([1.0, -ALPHA_STAR, ALPHA_STAR, ALPHA_STAR, ALPHA_STAR, ALPHA_STAR, -ALPHA_STAR]))]
    for idx, (i, j) in enumerate(((0, 1), (1, 2), (2, 0))):
        p2, p3 = np.linalg.solve(A_tri[[i, j]], b_tri[[i, j]])
        mu = np.array([1.0 + p2 * (math.cos(2 * k * TH) - 1.0) + p3 * (math.cos(3 * k * TH) - 1.0) for k in range(7)])
        q_list.append((f"V{idx}", mu))

    w6_grid = np.indices((7,) * 6).reshape(6, -1)
    triv = np.all(w6_grid == w6_grid[0:1, :], axis=0)
    m1_w6, q29_w6 = 0.0, 0.0
    for nm, mu in q_list:
        denom = float(np.sum(mu ** 6))
        num = sum(np.prod(mu[(w6_grid + j) % 7], axis=0) for j in range(7))
        vals = np.abs(num / denom); vals[triv] = 0.0
        mx = float(np.max(vals))
        if nm == "M_1": m1_w6 = mx
        else: q29_w6 = max(q29_w6, mx)
    assert abs(m1_w6 - 0.287729) < 1e-5 and abs(q29_w6 - 0.291678) < 1e-5 and q29_w6 < 0.2930
    print(f"  [W18.1(1)'] w=6 ALL 117,649 chars: M_1={m1_w6:.6f}, Q(0.2900)_max={q29_w6:.6f} < 0.2930 [EXACT]")
    out["W18_1p"] = {"m1_w6": m1_w6, "q29_w6": q29_w6}

    # --- 1B. Thm W18.3: Full 343x343 spatial audit of Z_mod & Z_coh on restricted-D_S Diag I_3 ---
    r = 3; N = 343
    s_all = [(r - n1 - n2 - n3, n1, n2, n3)
             for n1 in range(r + 1) for n2 in range(r - n1 + 1) for n3 in range(r - n1 - n2 + 1)
             if n1 + n2 + n3 > 0]
    f_types = [(k0, k1, k2, r - k0 - k1 - k2)
               for k0 in range(r + 1) for k1 in range(r - k0 + 1) for k2 in range(r - k0 - k1 + 1)]
    P = np.zeros((len(f_types), len(s_all)))
    for ri, (k0, k1, k2, k3) in enumerate(f_types):
        poly = np.zeros((r + 1, r + 1, r + 1)); poly[0, 0, 0] = 1.0
        for k, mult in enumerate((k0, k1, k2, k3)):
            if mult == 0: continue
            a1, a2, a3 = C1_K[k], C2_K[k], C3_K[k]
            for _ in range(mult):
                np_p = poly.copy()
                np_p[1:, :, :] += a1 * poly[:-1, :, :]
                np_p[:, 1:, :] += a2 * poly[:, :-1, :]
                np_p[:, :, 1:] += a3 * poly[:, :, :-1]
                poly = np_p
        for cj, (n0, n1, n2, n3) in enumerate(s_all):
            P[ri, cj] = poly[n1, n2, n3]
    fact = [math.factorial(i) for i in range(r + 1)]
    orbs = np.array([(fact[r] // (fact[t[0]] * fact[t[1]] * fact[t[2]] * fact[t[3]])) * (2 ** (t[1] + t[2] + t[3]))
                     for t in s_all], dtype=np.float64)
    in_box = lambda n2, n3: abs(n2 / 3.0 - 0.2767) <= 0.18 and abs(n3 / 3.0 - 0.4986) <= 0.18
    idx_ne = [i for i, t in enumerate(s_all) if t[1] >= 1]
    idx_D = [i for i, t in enumerate(s_all) if t[1] == 0 and in_box(t[2], t[3])]
    idx_al = idx_ne + idx_D
    res_x = linprog(-orbs[idx_al], A_ub=-P[:, idx_al], b_ub=np.ones(len(f_types)), bounds=(-100.0, 100.0), method="highs")
    assert res_x.success
    lam0 = 1.0 - float(res_x.fun)
    vmap_X = {(s_all[i][1], s_all[i][2], s_all[i][3]): float(res_x.x[pos]) for pos, i in enumerate(idx_al)}

    # Polar-NE compensations A^(j) for j=1,2,3
    x_D = res_x.x[len(idx_ne):]; P_ne = P[:, idx_ne]; P_D = P[:, idx_D]
    nf, nne = P_ne.shape
    A_lp = np.vstack([np.hstack([P_ne, -np.ones((nf, 1))]), np.hstack([-P_ne, -np.ones((nf, 1))])])
    c_lp = np.zeros(nne + 1); c_lp[-1] = 1.0
    vmap_A = {}
    for j in (1, 2, 3):
        ph = np.array([np.exp(-1j * TH * 4 * j * ((4 * s_all[i][2] + 2 * s_all[i][3]) % 7)) for i in idx_D])
        h_D = P_D @ (x_D * ph)
        r_re = linprog(c_lp, A_ub=A_lp, b_ub=np.concatenate([-h_D.real, h_D.real]), bounds=(None, None), method="highs")
        r_im = linprog(c_lp, A_ub=A_lp, b_ub=np.concatenate([-h_D.imag, h_D.imag]), bounds=(None, None), method="highs")
        vmap_A[j] = {(s_all[i][1], s_all[i][2], s_all[i][3]): (float(r_re.x[pos]) + 1j * float(r_im.x[pos]))
                     for pos, i in enumerate(idx_ne)}

    coords = np.stack(np.unravel_index(np.arange(N, dtype=np.int32), (7, 7, 7)), axis=1)
    diff = (coords[:, None, :] - coords[None, :, :]) % 7
    dist = np.minimum(diff, 7 - diff)
    n1_m = np.sum(dist == 1, axis=2); n2_m = np.sum(dist == 2, axis=2); n3_m = np.sum(dist == 3, axis=2)
    bilin = (coords @ coords.T) % 7
    norm2 = np.sum(coords * coords, axis=1) % 7
    J_n = np.ones((N, N)) / N

    S_list = [0, 1, 2, 5, 6]; rho = len(S_list) / 7.0
    in_S = np.isin(bilin, S_list)
    in_D_m = (n1_m == 0) & ((n2_m + n3_m) > 0) & (np.abs(n2_m / 3.0 - 0.2767) <= 0.18) & (np.abs(n3_m / 3.0 - 0.4986) <= 0.18)
    adj_H = (n1_m == 0) & (~np.eye(N, dtype=bool)) & (~(in_D_m & in_S))  # EXACT surviving edge set of H'!

    X_NE = np.zeros((N, N)); X_D = np.zeros((N, N))
    A_mats = {j: np.zeros((N, N), dtype=np.complex128) for j in (1, 2, 3)}
    for (a1, a2, a3), v in vmap_X.items():
        m = (n1_m == a1) & (n2_m == a2) & (n3_m == a3)
        if a1 == 0: X_D[m] = v
        else: X_NE[m] = v
    for j in (1, 2, 3):
        for (a1, a2, a3), av in vmap_A[j].items():
            A_mats[j][(n1_m == a1) & (n2_m == a2) & (n3_m == a3)] = av

    # Audit Z_mod (3-scalar residue-modulated)
    D_in = np.where(in_S, X_D, 0.0); NE_in = np.where(in_S, X_NE, 0.0); NE_out = np.where(~in_S, X_NE, 0.0)
    def eval_mod(p):
        if p[3] <= 1e-6: return 1e6
        W = np.eye(N) + p[0]*D_in + p[1]*NE_in + p[2]*NE_out
        e0 = float(np.linalg.eigvalsh(W - (p[3]*lam0)*J_n)[0])
        return (1.0 + max(0.0, -e0)) * (TH7C**r) / (p[3]*lam0)
    rm = minimize(eval_mod, [1.0/rho, 1.0/rho, 0.5, 1.0], method="Nelder-Mead", options={"maxiter": 500})
    g0, hi, ho, mf = rm.x; mu_m = mf * lam0
    W_mod = np.eye(N) + g0*D_in + hi*NE_in + ho*NE_out
    am = max(0.0, -float(np.linalg.eigvalsh(W_mod - mu_m * J_n)[0]))
    Z_mod = (W_mod + am * np.eye(N)) / (1.0 + am)
    ub_mod = (1.0 + am) * (TH7C**r) / mu_m
    dm = float(np.max(np.abs(np.diag(Z_mod) - 1.0)))
    em = float(np.max(np.abs(Z_mod[adj_H])))
    sm = float(np.linalg.eigvalsh(Z_mod - (mu_m / (1.0 + am)) * J_n)[0])
    assert dm < 1e-13 and em == 0.0 and sm >= -1e-13 and ub_mod < 0.985

    # Audit Z_coh (coherent smoothed-phase + polar-NE)
    G_c = [np.where(bilin == c, X_D, 0.0) for c in S_list]
    NE_re, NE_im = [], []
    for j in (1, 2, 3):
        Dj = np.exp(1j * TH * 4 * j * norm2)
        Mj = Dj[:, None] * A_mats[j] * Dj[None, :]
        NE_re.append(Mj.real); NE_im.append(Mj.imag)
    X_base = np.eye(N) + X_NE
    def eval_coh(p):
        mu = p[-1] * lam0
        if mu <= 1e-6: return 1e6
        W = X_base.copy()
        for gv, G in zip(p[:5], G_c): W += gv * G
        for j in range(3): W += p[5+j]*NE_re[j] + p[8+j]*NE_im[j]
        e0 = float(np.linalg.eigvalsh(W - mu * J_n)[0])
        return (1.0 + max(0.0, -e0)) * (TH7C**r) / mu
    rc = minimize(eval_coh, np.array([7.0/5.0]*5 + [0.0]*6 + [1.0]), method="Powell", options={"maxiter": 25, "ftol": 1e-4})
    pc = rc.x; mu_c = pc[-1] * lam0
    W_coh = X_base.copy()
    for gv, G in zip(pc[:5], G_c): W_coh += gv * G
    for j in range(3): W_coh += pc[5+j]*NE_re[j] + pc[8+j]*NE_im[j]
    ac = max(0.0, -float(np.linalg.eigvalsh(W_coh - mu_c * J_n)[0]))
    Z_coh = (W_coh + ac * np.eye(N)) / (1.0 + ac)
    ub_coh = (1.0 + ac) * (TH7C**r) / mu_c
    dc = float(np.max(np.abs(np.diag(Z_coh) - 1.0)))
    ec = float(np.max(np.abs(Z_coh[adj_H])))
    sc = float(np.linalg.eigvalsh(Z_coh - (mu_c / (1.0 + ac)) * J_n)[0])
    assert dc < 1e-13 and ec == 0.0 and sc >= -1e-13 and ub_coh < 0.945
    print(f"  [W18.3] 343x343 Restricted-D_S Diag I_3: Z_mod={ub_mod:.6f} < 1 [diag={dm:.1e}, edge={em:.0e}, slack={sm:+.2e}] | "
          f"Z_coh={ub_coh:.6f} < 1 [diag={dc:.1e}, edge={ec:.0e}, slack={sc:+.2e}]")
    out["W18_3"] = {"ub_mod": ub_mod, "ub_coh": ub_coh, "slack_mod": sm, "slack_coh": sc}

    # --- 1C. Thm W18.4: Universal Spectral Closure Z_spec, MM-Bent Unitarity & 1D/2D Cubic Converse ---
    u2 = np.stack(np.unravel_index(np.arange(49, dtype=np.int32), (7, 7)), axis=1)
    x1, x2 = u2[:, 0], u2[:, 1]
    mm_errs = {}
    for nm, psi_fn in [
        ("deg3_MM", lambda a, b: (a*a*b + a*b*b) % 7),
        ("deg5_MM", lambda a, b: (a**4 * b + a * b**4) % 7),
    ]:
        f_val = (x1[:, None]*x2[None, :] + x2[:, None]*x1[None, :] + psi_fn(x1[:, None], x1[None, :])) % 7
        assert np.array_equal(f_val, f_val.T), f"{nm} not symmetric!"
        mx_e = max(float(np.max(np.abs((np.exp(1j * TH * j * f_val)).conj().T @ np.exp(1j * TH * j * f_val) - 49.0 * np.eye(49))))
                   for j in range(1, 7))
        assert mx_e < 1e-12
        mm_errs[nm] = mx_e
    # Full 49x49 spatial audit of Z_spec on deg-3 cubic MM-Bent at r=2, S={0,1,2,5,6}:
    f_mm3 = (x1[:, None]*x2[None, :] + x2[:, None]*x1[None, :] + x1[:, None]**2 * x1[None, :] + x1[:, None] * x1[None, :]**2) % 7
    d2 = (u2[:, None, :] - u2[None, :, :]) % 7; dist2 = np.minimum(d2, 7 - d2)
    adj_H2 = (np.sum(dist2 == 1, axis=2) == 0) & (~np.eye(49, dtype=bool)) & (~np.isin(f_mm3, S_list))
    M_del2 = np.where(np.isin(f_mm3, S_list), 1.0 - rho, -rho)
    W_sp2 = np.ones((49, 49)) + (1.0 / rho) * (M_del2 - np.diag(np.diag(M_del2)))
    sum_c = sum(abs(sum(np.exp(-1j * TH * j * c) for c in S_list)) for j in range(1, 7))
    a_an2 = (1.0 / rho) * (1.0 + (sum_c / 7.0) * 7.0)
    Z_an2 = (W_sp2 + a_an2 * np.eye(49)) / (1.0 + a_an2)
    a_ex2 = max(0.0, -float(np.linalg.eigvalsh(W_sp2 - np.ones((49, 49)))[0]))
    Z_ex2 = (W_sp2 + a_ex2 * np.eye(49)) / (1.0 + a_ex2)
    ub_ex2 = (1.0 + a_ex2) * ((TH7C / 7.0) ** 2)
    ub_an2 = (1.0 + a_an2) * ((TH7C / 7.0) ** 2)
    s_an2 = float(np.linalg.eigvalsh(Z_an2 - (1.0 / (1.0 + a_an2)) * np.ones((49, 49)))[0])
    assert float(np.max(np.abs(np.diag(Z_ex2) - 1.0))) < 1e-13
    assert float(np.max(np.abs(Z_ex2[adj_H2]))) == 0.0
    assert s_an2 >= -1e-13 and abs(ub_ex2 - 0.800234) < 1e-5
    ub_r4 = (1.0 + (1.0 / rho) * (1.0 + (sum_c / 7.0) * 49.0)) * ((TH7C / 7.0) ** 4)
    ub_r8_s0 = (1.0 + 7.0 * (1.0 + (6.0 / 7.0) * (7.0**4))) * ((TH7C / 7.0) ** 8)
    assert ub_r4 < 0.59 and ub_r8_s0 < 0.99

    # Exhaustive 49-case 1D additive cubic + 2D pure cubic converse
    x7 = np.arange(7)
    min_1d_cub = min(
        max(float(np.linalg.norm(np.exp(1j * TH * j * ((x7[:, None]**2 * x7[None, :] + x7[:, None] * x7[None, :]**2
                                                        + b * x7[:, None] * x7[None, :] + c * (x7[:, None]**3 + x7[None, :]**3)) % 7)), 2))
            for j in (1, 2, 3))
        for b in range(7) for c in range(7)
    )
    f_c2 = (x1[:, None]*x2[:, None]*(x1[None, :] + x2[None, :]) + x1[None, :]*x2[None, :]*(x1[:, None] + x2[:, None])) % 7
    op_2d_cub = max(float(np.linalg.norm(np.exp(1j * TH * j * f_c2), 2)) for j in (1, 2, 3)) ** 0.5
    assert abs(min_1d_cub - 4.740939) < 1e-5 and min_1d_cub > TH7
    assert abs(op_2d_cub - 3.724252) < 1e-5 and op_2d_cub > TH7
    print(f"  [W18.4] MM-Bent unitarity errs: {mm_errs}; 49x49 deg-3 MM Z_spec: exact UB={ub_ex2:.6f} < 1 (analytic slack={s_an2:+.3f}, r=4:{ub_r4:.4f}, r=8 S={{0}}:{ub_r8_s0:.4f})")
    print(f"  [W18.4] Converse: 49-case 1D cubic min ||K_j||={min_1d_cub:.6f} > TH7; 2D pure cubic={op_2d_cub:.6f} > TH7 [EXACT]")
    out["W18_4"] = {
        "mm_errs": mm_errs, "ub_ex2": ub_ex2, "ub_an2": ub_an2, "slack_an2": s_an2,
        "ub_r4": ub_r4, "ub_r8_s0": ub_r8_s0, "min_1d_cubic": min_1d_cub, "op_2d_cubic": op_2d_cub,
    }
    print(f"  Wild Phase D audit PASSED in {time.perf_counter() - t0:.2f}s!\n")
    return out


# ==============================================================================
# 2. INDEPENDENT AUDIT — FOURIER PHASE D (#140)
# ==============================================================================

def exact_theta_6d_indep(H: np.ndarray) -> tuple[int, float, float]:
    """Independent 6D-FFT cutting-plane LP for C_7^t[H^perp] where H = [I_r | Q] has t - r = 6."""
    r, t = H.shape
    Q = H[:, r:]
    ball6 = np.array(list(itertools.product((-1, 0, 1), repeat=6)), dtype=np.int64)
    vpiv = (-ball6 @ Q.T) % 7
    is_e = np.any(ball6 != 0, axis=1) & np.all((vpiv == 0) | (vpiv == 1) | (vpiv == 6), axis=1)
    E_free = ball6[is_e] % 7
    pows6 = np.array([7**5, 7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
    e_ids = E_free @ pows6; ne_ids = ((-E_free) % 7) @ pows6
    E_pairs = E_free[e_ids < ne_ids]
    m_e = len(E_pairs)
    N = 7**6
    F_mat = np.empty((N, m_e), dtype=np.float64)
    for col, e in enumerate(E_pairs):
        arr = np.zeros((7,) * 6, dtype=np.float64)
        arr[tuple(e)] = 1.0; arr[tuple((-e) % 7)] = 1.0
        F_mat[:, col] = np.real(np.fft.fftn(arr)).reshape(-1)
    c_obj = -np.full(m_e, 2.0)
    active = list(np.argsort(np.sum(F_mat, axis=1))[:400])
    aset = set(active)
    for _ in range(30):
        res = linprog(c_obj, A_ub=-F_mat[active], b_ub=np.ones(len(active)), bounds=(-5.0, 5.0), method="highs")
        assert res.success
        vals = 1.0 + F_mat @ res.x
        min_v = float(np.min(vals))
        if min_v >= -1e-9:
            break
        viol = np.where(vals < -1e-9)[0]
        added = 0
        for idx in viol[np.argsort(vals[viol])[:400]]:
            ii = int(idx)
            if ii not in aset:
                aset.add(ii); active.append(ii); added += 1
        if added == 0:
            break
    y_cert = res.x / (1.0 - min_v) if min_v < 0.0 else res.x
    th_ub = N / (1.0 + 2.0 * float(np.sum(y_cert)))
    return 2 * m_e, th_ub / (TH7**t), min_v


def audit_fourier_phase_d() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("2. INDEPENDENT AUDIT — FOURIER PHASE D (#140): G31(a)', G31(e), G32(c)")
    print("=" * 84)
    out: dict = {}

    # --- 2A. Thm G31(a)': Exhaustive audit of 4-line pigeonhole Hex_7 proof over ALL 6^4 = 1,296 wt-4 vectors! ---
    th_hex7 = 49.0 * (3.0 - ALPHA1**2) / (9.0 - ALPHA1**2)
    r4_closed = 7.0 * th_hex7 / (TH7**4)
    r9_hex7 = (7**4) * th_hex7 / (TH7**9)
    assert abs(r4_closed - 0.8768404344) < 1e-9 and abs(r9_hex7 - 0.7482566546) < 1e-9
    bin4 = np.array(list(itertools.product((0, 1), repeat=4)), dtype=np.int64)
    for w0 in itertools.product(range(1, 7), repeat=4):
        w_arr = np.array(w0, dtype=np.int64)
        vals = (bin4 @ w_arr) % 7
        cnts = np.bincount(vals, minlength=7)
        c_max = int(np.argmax(cnts))
        assert cnts[c_max] >= 3
        pts3 = bin4[vals == c_max][:3]
        e1 = (pts3[1] - pts3[0]) % 7
        e2 = (pts3[2] - pts3[1]) % 7
        e3 = (pts3[2] - pts3[0]) % 7
        # Verify ALL THREE are edges in w0^perp cap {0,+-1}^4 AND e1, e2 are linearly independent over F_7!
        for e in (e1, e2, e3):
            assert np.any(e != 0) and int((e @ w_arr) % 7) == 0 and np.all((e == 0) | (e == 1) | (e == 6))
        # Linear independence over F_7: check all 48 nonzero combinations (a*e1 + b*e2) % 7 != 0
        # Equivalently e2 not a scalar multiple of e1 mod 7!
        assert all(not np.all((t * e1 - e2) % 7 == 0) for t in range(1, 7))
    print(f"  [G31(a)'] Exhaustive 4-line pigeonhole audit over ALL 1,296/1,296 wt-4 vectors: "
          f"100% 3-bucket + F_7-independent Hex_7 => <= {r4_closed:.10f} [EXACT]")
    out["G31_ap"] = {"n_wt4_checked": 1296, "r4_closed": r4_closed, "r9_hex7": r9_hex7}

    # --- 2B. Thm G31(e): Independent audit of Q0 & Q_zh ([9, 3]_7 pure-inactive dichotomy) ---
    Q0 = np.array([[5, 2, 4, 5, 3, 2], [6, 3, 5, 4, 6, 0], [3, 5, 0, 0, 6, 1]], dtype=np.int64)
    Q_zh = np.array([[0, 6, 2, 2, 4, 1], [4, 5, 4, 3, 6, 2], [4, 0, 0, 3, 6, 5]], dtype=np.int64)
    u3 = np.indices((7, 7, 7)).reshape(3, -1).T[1:]
    ball6 = np.array(list(itertools.product((-1, 0, 1), repeat=6)), dtype=np.int64)
    g31e_res = {}
    for name, Q in [("Q0", Q0), ("Q_zh", Q_zh)]:
        H = np.hstack([np.eye(3, dtype=np.int64), Q])
        cw = (u3 @ H) % 7
        d1 = int(np.min(np.sum(cw != 0, axis=1)))
        # Direct d_2 check over ALL C(9, 2) = 36 coordinate pairs:
        # d_2 >= 8 <=> no 2 coords simultaneously 0 in >= 48 nonzero codewords!
        max_2zero = max(int(np.sum((cw[:, c1] == 0) & (cw[:, c2] == 0))) for c1 in range(9) for c2 in range(c1 + 1, 9))
        d2_ge_8 = (max_2zero < 48)
        n3 = np.sum((cw == 3) | (cw == 4), axis=1)
        n_active = int(np.sum(n3 == 0))
        # Exact Hex_7 triangle count in {0,+-1}^9 cap U_3^perp:
        vp = (-ball6 @ Q.T) % 7
        m_e = np.any(ball6 != 0, axis=1) & np.all((vp == 0) | (vp == 1) | (vp == 6), axis=1)
        E_full = np.hstack([vp[m_e], ball6[m_e] % 7])
        E_set = {tuple(int(x) for x in v) for v in E_full}
        n_hex = 0
        for i in range(len(E_full)):
            for j in range(i + 1, len(E_full)):
                s_ij = tuple(int((E_full[i, k] + E_full[j, k]) % 7) for k in range(9))
                if s_ij in E_set:
                    # Check F_7 linear independence of E_full[i] and E_full[j]
                    if all(not np.all((t * E_full[i] - E_full[j]) % 7 == 0) for t in range(1, 7)):
                        n_hex += 1
        ne, rat9, mv = exact_theta_6d_indep(H)
        assert n_active == 0 and d1 >= 5 and rat9 < 1.0
        if name == "Q0":
            assert d2_ge_8 and n_hex > 0 and rat9 < r9_hex7
        else:
            assert (not d2_ge_8) and n_hex == 0 and abs(rat9 - 0.9271056067) < 1e-6
        g31e_res[name] = {
            "d1": d1, "d2_ge_8": d2_ge_8, "n_active": n_active,
            "n_edges": ne, "hex_tris": n_hex, "rat9": rat9, "min_eig": mv,
        }
        print(f"  [G31(e) {name:4s}] d1={d1}, d2>=8:{d2_ge_8}, act={n_active}, |E|={ne}, Hex7_tris={n_hex}, "
              f"EXACT th/TH7^9={rat9:.10f} (min_fhat={mv:.1e})")
    out["G31_e"] = g31e_res

    # --- 2C. Thm G32(c): Full 2401-row Exact Audits of P_sp84 (#135) & NEW World-Record P_sp84*! ---
    P_sp84 = np.array([[2, 1, 2, 1], [4, 6, 5, 1], [2, 6, 5, 2], [3, 5, 4, 5]], dtype=np.int64)
    P_sp84_star = np.array([[2, 1, 2, 1], [4, 6, 5, 1], [2, 6, 3, 2], [3, 0, 0, 5]], dtype=np.int64)
    u4 = np.indices((7, 7, 7, 7)).reshape(4, -1).T
    u4_nz = u4[1:]
    ball4 = np.array(list(itertools.product((-1, 0, 1), repeat=4)), dtype=np.int64)
    pows4 = np.array([343, 49, 7, 1], dtype=np.int64)

    def full_audit_84(name: str, P: np.ndarray):
        G = np.hstack([np.eye(4, dtype=np.int64), P])
        H = np.hstack([(-P.T) % 7, np.eye(4, dtype=np.int64)])
        V = (u4_nz @ G) % 7
        W = (u4_nz @ H) % 7
        assert not np.any(np.all((V == 0) | (V == 1) | (V == 6), axis=1)), f"{name} not independent!"
        wdV = sorted(Counter(int(x) for x in np.sum(V != 0, axis=1)).items())
        wdW = sorted(Counter(int(x) for x in np.sum(W != 0, axis=1)).items())
        fsd = (wdV == wdW)
        # Non-decomposability check over all 127 nontrivial bipartitions of [8]:
        is_dec = False
        for mask in range(1, 128):
            sA = [i for i in range(8) if (mask >> i) & 1]
            sB = [i for i in range(8) if not ((mask >> i) & 1)]
            nA = int(np.sum(np.all(V[:, sB] == 0, axis=1))) + 1
            nB = int(np.sum(np.all(V[:, sA] == 0, axis=1))) + 1
            if nA * nB == 7**4:
                is_dec = True; break
        # Exact quotient graph on F_7^4:
        xP = (ball4 @ P) % 7
        N0_set = set(int(v) for v in (((ball4[None, :, :] - xP[:, None, :]) % 7).reshape(-1, 4) @ pows4))
        NE_list = sorted(set(range(1, 2401)) - N0_set)
        pairs, seen = [], set()
        for sid in NE_list:
            if sid not in seen:
                nsid = int(((-u4[sid]) % 7) @ pows4)
                pairs.append((sid, nsid)); seen.add(sid); seen.add(nsid)
        F = np.empty((2401, len(pairs)), dtype=np.float64)
        for j, (s1, s2) in enumerate(pairs):
            arr = np.zeros((7, 7, 7, 7), dtype=np.float64)
            arr[tuple(u4[s1])] = 1.0; arr[tuple(u4[s2])] = 1.0
            F[:, j] = np.real(np.fft.fftn(arr)).reshape(-1)
        c_obj = -np.full(len(pairs), 2.0)
        r_th = linprog(c_obj, A_ub=-F, b_ub=np.ones(2401), bounds=(None, None), method="highs")
        r_thp = linprog(c_obj, A_ub=-F, b_ub=np.ones(2401), bounds=(0.0, None), method="highs")
        assert r_th.success and r_thp.success
        th = 1.0 - float(r_th.fun); thp = 1.0 - float(r_thp.fun)
        me_th = float(np.min(1.0 + F @ r_th.x)); me_thp = float(np.min(1.0 + F @ r_thp.x))
        assert me_th >= -1e-11 and me_thp >= -1e-11
        rho = (7**4) * th / (TH7**8); rhop = (7**4) * thp / (TH7**8)
        print(f"  [G32(c) {name:8s}] FSD={fsd}, decomp={is_dec}, |E|={len(N0_set)-1}/2400 ({100*(len(N0_set)-1)/2400:.2f}%)")
        print(f"    Lovasz th={th:.10f} (rho_8={rho:.10f}) | Schrijver th'={thp:.10f} (rho'_8={rhop:.10f}, gap={100*(thp-th)/th:.2f}%)")
        return {
            "fsd": fsd, "decomp": is_dec, "n_edges": len(N0_set) - 1, "wd": wdV,
            "th": th, "thp": thp, "rho": rho, "rhop": rhop, "N0_set": N0_set,
        }

    r_sp84 = full_audit_84("P_sp84", P_sp84)
    r_sp84s = full_audit_84("P_sp84*", P_sp84_star)
    assert abs(r_sp84["rho"] - 0.8552706602) < 1e-7 and abs(r_sp84["thp"] - 5.1783964616) < 1e-7
    assert abs(r_sp84s["th"] - 5.5686892711) < 1e-7 and abs(r_sp84s["rho"] - 0.9109249223) < 1e-7
    assert abs(r_sp84s["thp"] - 5.2378852970) < 1e-7 and abs(r_sp84s["rhop"] - 0.8568120836) < 1e-7
    assert r_sp84s["rhop"] > (7.0**3) / (TH7**5)

    # Independent check of the 49-vertex induced H_{(2,2,3)} plane inside H_{P_sp84}:
    u1_p = np.array([1, 4, 0, 4], dtype=np.int64); u2_p = np.array([0, 0, 1, 0], dtype=np.int64)
    N0_49 = set()
    for a in range(7):
        for b in range(7):
            v4 = (a * u1_p + b * u2_p) % 7
            if int(v4 @ pows4) in r_sp84["N0_set"]:
                N0_49.add(a * 7 + b)
    assert len(N0_49) == 23  # 0 + 22 edges!
    NE_49 = sorted(set(range(1, 49)) - N0_49)
    p49, s49 = [], set()
    for sid in NE_49:
        if sid not in s49:
            a, b = divmod(sid, 7)
            nsid = ((-a) % 7) * 7 + ((-b) % 7)
            p49.append((sid, nsid)); s49.add(sid); s49.add(nsid)
    F49 = np.empty((49, len(p49)), dtype=np.float64)
    for j, (s1, s2) in enumerate(p49):
        arr = np.zeros((7, 7), dtype=np.float64)
        arr[divmod(s1, 7)] = 1.0; arr[divmod(s2, 7)] = 1.0
        F49[:, j] = np.real(np.fft.fftn(arr)).reshape(-1)
    th49 = 1.0 - float(linprog(-np.full(len(p49), 2.0), A_ub=-F49, b_ub=np.ones(49), bounds=(None, None), method="highs").fun)
    thp49 = 1.0 - float(linprog(-np.full(len(p49), 2.0), A_ub=-F49, b_ub=np.ones(49), bounds=(0.0, None), method="highs").fun)
    assert abs(th49 - 5.2167547527) < 1e-7 and abs(thp49 - r_sp84["thp"]) < 1e-7
    print(f"  [G32(c) P_2 Induced 49v] |E|=22/48, th={th49:.10f}, th'={thp49:.10f} == th'(P_sp84) [EXACT]")
    del r_sp84["N0_set"]; del r_sp84s["N0_set"]
    out["G32_c"] = {"P_sp84": r_sp84, "P_sp84_star": r_sp84s, "P2_49v": {"th": th49, "thp": thp49}}
    print(f"  Fourier Phase D audit PASSED in {time.perf_counter() - t0:.2f}s!\n")
    return out


def main():
    t0 = time.perf_counter()
    res = {
        "wild": audit_wild_phase_d(),
        "fourier": audit_fourier_phase_d(),
    }
    res["elapsed_s"] = time.perf_counter() - t0
    out_path = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/oracle/probe_gen10_phase_d_wf_results.json")
    out_path.write_text(json.dumps(res, indent=2))
    print(f"ALL GEN 10 PHASE D (WILD + FOURIER) INDEPENDENT AUDITS PASSED in {res['elapsed_s']:.2f}s -> {out_path}")


if __name__ == "__main__":
    main()
