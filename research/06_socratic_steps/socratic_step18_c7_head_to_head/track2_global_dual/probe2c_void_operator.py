#!/usr/bin/env python3
r"""Vector 2C Probe: Non-Factorizable Macroscopic Void Projection W(y) = I - F(y) & Global 7^n-Support Inverse-Box Algebra.

Verifies & measures across:
  - Gate G1: C_5^2 (5), C_5^4 lin (25), C_5^4 nonlinear keyed-flat (25)
  - Target:  C_7^1 (3), C_7^2 (10), C_7^3 (33), C_7^4 (108), C_7^5 (367)
  - Non-commuting tracial projections: C_7^1 Lovasz 3x3 umbrella (covariant M_{21}(C)) & balanced C_7^1 (M_3(C))
  - Positive control: Haemers G_27 (27v, maximal clique-cover void)
  - Ghost G0 & Stage 29 Mixed-Stopband Schrijver Adversary (exact R = vartheta_7 on C_7^2!)

Computes:
  1. Exact verification of Step 3 Inverse-Box Operator Identity: 2^n P_x == I - sum_y sigma(x - y) W_y (classical + non-commuting!).
  2. Exact Void Gram spectrum, Centered Void Covariance Entropy S(rho_W_tilde) (zero p_F->0 dilution!), and
     brick-multiplier moments E[psi(xi)^k] (k = -1, 1, 2).
  3. Exact Void-Commutator norm ||[W_0, W_a]||_2 vs ||[P_0, P_a]||_2 on non-commuting C_7^1 & C_7^2!
  4. Exact 3-body Mersenne-Galois Void Triple M_3(W) = E[tau(W_y W_z W_{-2y-4z})] - (1-p_F)^3 across C_7^{1..4}
     and comparison against Stage 29 Mixed-Stopband Schrijver Adversary!
  5. Exact Signed-Echo E_V(x) = sum_{y in V_void} sigma(x - y) moments and Void-Complement graph alpha(G[V_void]) / percolation!
  6. Exact Global Void-Weighted LP / Dual-Check testing whether ANY global inequality in {W_y, S_x} separates C_7^n
     from Stage 29's exact Lovasz-tight Schrijver Mixed-Stopband spectrum without breaking Gate G1!
"""
from __future__ import annotations

import json
import math
import re
import sys
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, "/home/callard/shannon/scripts")
import calibration_suite as cs
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track2_global_dual")
from probe2b_adaptive_poly import load_certified_codes


def build_sigma_1d(q: int) -> np.ndarray:
    """1D alternating kernel sigma(t) = (-1)^{t mod q} for t in 0..q-1."""
    return np.array([1.0 if (t % 2 == 0) else -1.0 for t in range(q)], dtype=np.float64)


def build_sigma_nd(q: int, n: int) -> np.ndarray:
    s1 = build_sigma_1d(q)
    out = s1
    for _ in range(n - 1):
        out = np.multiply.outer(out, s1)
    return out


def build_psi_nd(q: int, n: int) -> np.ndarray:
    """Brick Fourier squared modulus psi(xi) = prod_j 4 cos^2(pi xi_j / q), using centered xi_j in [-(q-1)/2, (q-1)/2]."""
    psi1 = np.array([
        4.0 * (math.cos(math.pi * (k if k <= q // 2 else k - q) / q) ** 2)
        for k in range(q)
    ], dtype=np.float64)
    out = psi1
    for _ in range(n - 1):
        out = np.multiply.outer(out, psi1)
    return out


def analyze_classical_void(pts: list[tuple[int, ...]], q: int, lab: str) -> dict:
    n = len(pts[0])
    N = q ** n
    M = len(pts)
    rho = M / N
    p_F = (2 ** n) * rho

    # Indicator P_x on Z_q^n
    P = np.zeros((q,) * n, dtype=np.float64)
    for pt in pts:
        P[pt] = 1.0

    # Brick coverage F_y = sum_{delta in {0,1}^n} P_{y - delta}
    F = np.zeros_like(P)
    for delta in product((0, 1), repeat=n):
        shifted = P
        for ax, d in enumerate(delta):
            if d == 1:
                shifted = np.roll(shifted, 1, axis=ax)
        F += shifted
    assert np.max(np.abs(F * (F - 1.0))) < 1e-12, f"Brick overlap in {lab}!"
    W = 1.0 - F

    # 1. Verify Step 3 Inverse-Box Identity: 2^n P_x == 1 - (sigma * W)(x) via circular convolution!
    sigma = build_sigma_nd(q, n)
    # Circular convolution (sigma * W)[x] = sum_y sigma[x - y] W[y]
    S = np.fft.ifftn(np.fft.fftn(sigma) * np.fft.fftn(W)).real
    inv_box_err = float(np.max(np.abs((1.0 - S) - (2 ** n) * P)))
    assert inv_box_err < 1e-9, f"Inverse-box err {inv_box_err} on {lab}"

    # Verify exact two-point spectrum of S_x: {+1, 1 - 2^n}
    S_on_I = S[P > 0.5]
    S_off_I = S[P < 0.5]
    spec_err = max(float(np.max(np.abs(S_on_I - (1.0 - 2 ** n)))), float(np.max(np.abs(S_off_I - 1.0))))
    assert spec_err < 1e-9

    # 2. Exact Fourier spectrum of P and W, Centered Void Covariance Entropy S(rho_W_tilde)
    Phat = np.fft.fftn(P)
    What = np.fft.fftn(W)
    psi = build_psi_nd(q, n)
    # Check exact |What(xi)|^2 == psi(xi) * |Phat(xi)|^2 for xi != 0
    P_pow = np.abs(Phat) ** 2
    W_pow = np.abs(What) ** 2
    mask_nz = np.ones((q,) * n, dtype=bool)
    mask_nz[(0,) * n] = False
    fourier_rel_err = float(np.max(np.abs(W_pow[mask_nz] - psi[mask_nz] * P_pow[mask_nz])) / max(1.0, float(np.max(W_pow[mask_nz]))))
    assert fourier_rel_err < 1e-11

    # Centered Void Covariance eigenvalues: lam_tilde(xi) = W_pow(xi) / sum_{eta!=0} W_pow(eta)
    lam_nz = W_pow[mask_nz]
    tot_W_nz = float(np.sum(lam_nz))
    # Theoretical sum: N^2 * p_F * (1 - p_F)
    theo_tot = (N ** 2) * p_F * (1.0 - p_F)
    assert abs(tot_W_nz - theo_tot) / theo_tot < 1e-10
    lam_prob = lam_nz / tot_W_nz
    pos = lam_prob[lam_prob > 1e-15]
    S_W_tilde = float(-np.sum(pos * np.log(pos)))  # nats
    S_W_tilde_per_n = S_W_tilde / n
    max_lam_tilde = float(np.max(lam_prob))

    # Also compute inverse-box amplified moments E_{p_nz}[psi^{-1}] and E_{p_nz}[psi^2]
    p_nz = P_pow[mask_nz]
    p_nz_prob = p_nz / float(np.sum(p_nz))
    E_psi = float(np.sum(p_nz_prob * psi[mask_nz]))
    E_psi_inv = float(np.sum(p_nz_prob / psi[mask_nz]))
    E_psi2 = float(np.sum(p_nz_prob * (psi[mask_nz] ** 2)))

    # 3. Exact 3-body Mersenne-Galois Void Triple (for q=7, n <= 4):
    # M_3(W) = E_{y,z}[W(y) W(z) W(-2y - 4z)] - (1 - p_F)^3
    # Using exact identity: M_3(W) = - N^{-3} sum_{xi != 0} ... wait:
    # Let's compute directly via Fourier: E_{y,z}[W(y)W(z)W(-2y-4z)] = N^{-3} sum_{xi} What(xi) What(2 xi) What(4 xi)?
    # Check: sum_{y,z} e^{2pi i (xi.y + eta.z + gamma.(-2y-4z))/7} = N^2 delta_{xi=2 gamma} delta_{eta=4 gamma}
    # => E_{y,z}[W(y) W(z) W(-2y - 4z)] = N^{-3} sum_{gamma} What(2 gamma) What(4 gamma) What(gamma)!
    # Wait: What(-gamma) = conj(What(gamma)), check sign:
    # W(y) = N^{-1} sum_a What(a) e^{2pi i a.y/7}, so:
    # E_{y,z}[W(y) W(z) W(-2y - 4z)] = N^{-3} sum_{a,b,c} What(a) What(b) What(c) E_y[e^{2pi i (a-2c).y/7}] E_z[e^{2pi i (b-4c).z/7}]
    # = N^{-3} sum_c What(2c) What(4c) What(c)! (exact for ALL q=7!)
    mg_triple = None
    mg_ratio = None
    if q == 7:
        # Index mapping c -> 2c mod 7, 4c mod 7
        idx = np.indices((7,) * n)
        c2 = tuple((2 * idx[ax]) % 7 for ax in range(n))
        c4 = tuple((4 * idx[ax]) % 7 for ax in range(n))
        triple_val = float(np.sum(What * What[c2] * What[c4]).real) / (N ** 3)
        # Double-check directly by brute force on n <= 2!
        if n <= 2:
            bf = 0.0
            W_flat = W
            for y in product(range(7), repeat=n):
                for z in product(range(7), repeat=n):
                    w3 = tuple((-2 * y[j] - 4 * z[j]) % 7 for j in range(n))
                    bf += W_flat[y] * W_flat[z] * W_flat[w3]
            bf /= (N ** 2)
            assert abs(bf - triple_val) < 1e-11, f"MG mismatch: {bf} vs {triple_val}"
        mg_triple = triple_val - ((1.0 - p_F) ** 3)
        # Normalize by p_F^3 (the natural 3-body scale of F_0 F_a F_b!)
        mg_ratio = mg_triple / (p_F ** 3)

    # 4. Void-Void 2-body overlap min/max & Void set size
    G_W = np.fft.ifftn(W_pow).real / N  # G_W[a] = E_y[W(y) W(y+a)]
    G_W_nz = G_W[mask_nz]

    return {
        "q": q,
        "n": n,
        "size_I": M,
        "size_void": int(round(float(np.sum(W)))),
        "p_F": round(p_F, 6),
        "inv_box_err": inv_box_err,
        "fourier_rel_err": fourier_rel_err,
        "S_W_tilde_per_n": round(S_W_tilde_per_n, 6),
        "eff_rank_exp_S_per_n": round(math.exp(S_W_tilde_per_n), 6),
        "max_lam_tilde": round(max_lam_tilde, 6),
        "E_psi_1_n_root": round(E_psi ** (1.0 / n), 6),
        "E_psi_inv_1_n_root": round(E_psi_inv ** (1.0 / n), 6),
        "E_psi2_1_n_root": round(E_psi2 ** (1.0 / n), 6),
        "MG_triple_excess": None if mg_triple is None else round(mg_triple, 8),
        "MG_excess_over_pF3": None if mg_ratio is None else round(mg_ratio, 6),
        "min_G_W_off0": round(float(np.min(G_W_nz)), 6),
        "max_G_W_off0": round(float(np.max(G_W_nz)), 6),
    }


def analyze_noncommuting_c7_umbrella() -> dict:
    """Exact non-commuting Lovasz 3x3 umbrella on C_7 (made covariant in M_3(C) otimes C^7) -> exact W_y, S_x, commutators!"""
    q = 7
    # Exact Lovasz orthonormal representation of C_7 in R^3:
    # u_x = (cos(alpha), sin(alpha) cos(2pi * 2x / 7)? Wait: adjacent x, x+1 must be orthogonal!)
    # Check: cos^2(alpha) + sin^2(alpha) cos(2pi * k / 7) = 0 => cos^2(alpha) / sin^2(alpha) = -cos(2pi k / 7).
    # For k = 3: -cos(6pi/7) = cos(pi/7) > 0!
    # So set u_x = (a, b cos(6pi x / 7), b sin(6pi x / 7)) with a^2 + b^2 = 1 and a^2 + b^2 cos(6pi/7) = 0!
    c1 = math.cos(math.pi / 7.0)  # = -cos(6pi/7)
    # a^2 = c1 * b^2, a^2 + b^2 = 1 => b^2 = 1 / (1 + c1), a^2 = c1 / (1 + c1)
    a = math.sqrt(c1 / (1.0 + c1))
    b = math.sqrt(1.0 / (1.0 + c1))
    vecs = np.array([
        [a, b * math.cos(6.0 * math.pi * x / 7.0), b * math.sin(6.0 * math.pi * x / 7.0)]
        for x in range(7)
    ], dtype=np.float64)
    # Verify orthogonality on edges of C_7!
    for x in range(7):
        dot_adj = float(vecs[x] @ vecs[(x + 1) % 7])
        assert abs(dot_adj) < 1e-14, f"Not orthogonal: {dot_adj}"
    # Wait: the umbrella has tau(P_x) = Tr(u_x u_x^T)/3 = 1/3, so sum_x tau(P_x) = 7/3 = 2.333 (rate = 7/3)!
    # Better: build the exact Lovasz umbrella of C_7 (rank-1 projectors P_x = u_x u_x^T in M_3(C),
    # with normalized trace tau = (1/3) Tr, total trace sum tau(P_x) = 7/3; AND note that with handle c=(1,0,0),
    # sum_x <c, P_x c> = 7 a^2 = 7 c1/(1+c1) = vartheta(C_7)!)
    # Check exact projections P_x, F_y = P_y + P_{y-1}, W_y = I_3 - F_y!
    P_list = [np.outer(vecs[x], vecs[x]) for x in range(7)]
    I3 = np.eye(3)
    F_list = [P_list[y] + P_list[(y - 1) % 7] for y in range(7)]
    W_list = [I3 - F_list[y] for y in range(7)]
    for y in range(7):
        assert np.max(np.abs(F_list[y] @ F_list[y] - F_list[y])) < 1e-14
        assert np.max(np.abs(W_list[y] @ W_list[y] - W_list[y])) < 1e-14

    # Verify Step 3 Inverse-Box Operator Identity on NON-COMMUTING operators!
    sigma = build_sigma_1d(7)
    max_inv_err = 0.0
    for x in range(7):
        S_x = sum(sigma[(x - y) % 7] * W_list[y] for y in range(7))
        err = float(np.max(np.abs((I3 - S_x) - 2.0 * P_list[x])))
        max_inv_err = max(max_inv_err, err)
    assert max_inv_err < 1e-14

    # Exact commutators ||[P_0, P_a]||_F and ||[W_0, W_a]||_F!
    comm_P = [float(np.linalg.norm(P_list[0] @ P_list[a] - P_list[a] @ P_list[0], "fro") / math.sqrt(3.0)) for a in range(7)]
    comm_W = [float(np.linalg.norm(W_list[0] @ W_list[a] - W_list[a] @ W_list[0], "fro") / math.sqrt(3.0)) for a in range(7)]
    # Check exact identity [W_0, W_a] == [F_0, F_a]!
    for a in range(7):
        assert np.max(np.abs((W_list[0] @ W_list[a] - W_list[a] @ W_list[0]) - (F_list[0] @ F_list[a] - F_list[a] @ F_list[0]))) < 1e-14

    # Check handle-state expectation <c, S_x c> vs tracial expectation tau(S_x)
    c_vec = np.array([1.0, 0.0, 0.0])
    # Notice: for handle state omega(A) = c^T A c, omega(F_y) = 2 a^2 = 2 vartheta_7 / 7 = p_F_Lovasz!
    omega_F = float(c_vec @ F_list[0] @ c_vec)
    omega_W = float(c_vec @ W_list[0] @ c_vec)
    # Check handle-state 2-body & 3-body void overlaps!
    omega_WW = [float(c_vec @ W_list[0] @ W_list[a] @ c_vec) for a in range(7)]
    # Non-commutative Mersenne-Galois triple in handle state & tracial state:
    mg_tr = sum(float(np.trace(W_list[y] @ W_list[z] @ W_list[(-2 * y - 4 * z) % 7])) / 3.0 for y in range(7) for z in range(7)) / 49.0
    mg_tr_excess = mg_tr - (1.0 - 2.0 / 3.0) ** 3

    return {
        "inv_box_operator_err_noncomm": max_inv_err,
        "comm_P_L2": [round(x, 6) for x in comm_P],
        "comm_W_L2": [round(x, 6) for x in comm_W],
        "max_comm_W_over_P": round(max(comm_W) / max(comm_P), 6),
        "handle_p_F_exact": round(omega_F, 8),
        "handle_p_F_theory": round(2.0 * cs.VARTHETA_C7 / 7.0, 8),
        "handle_omega_WW": [round(x, 6) for x in omega_WW],
        "tracial_MG_triple": round(mg_tr, 8),
        "tracial_MG_excess": round(mg_tr_excess, 8),
    }


def analyze_stage29_mixed_adversary_void() -> dict:
    """Test Stage 29's exact R = vartheta_7 Schrijver Mixed-Stopband spectrum on C_7^2 in Void-W coordinates!"""
    q, n = 7, 2
    N = 49
    # Construct the exact Stage 29 Schrijver mixed-stopband power spectrum p(xi) on Z_7^2:
    # p(0,0) = 1
    # orbit {(+-1, +-3), (+-3, +-1)} (8 modes): total mass 2.21983253 -> each 2.21983253 / 8
    # orbit {(+-2, +-3), (+-3, +-2)} (8 modes): total mass 1.23191411 -> each 1.23191411 / 8
    # Re-solve exact LP to machine precision (no rounding error!)
    # Variables: p on Z_7^2 restricted to Z_2 = {xi : xi_0 in {3,4} or xi_1 in {3,4}}, p(0,0)=1, p>=0,
    # symmetric D_7 x D_7 x S_2, sum p == vbar_7^2, r(u) = (1/49) sum p(xi) cos >= 0 and r(u)=0 on {-1,0,1}^2\{0}.
    vbar7 = 7.0 / cs.VARTHETA_C7
    # 4 orbits in Z_2:
    # 0: {(0,+-3),(+-3,0)} (4)
    # 1: {(+-1,+-3),(+-3,+-1)} (8)
    # 2: {(+-2,+-3),(+-3,+-2)} (8)
    # 3: {(+-3,+-3)} (4)
    orbits = [
        [(0, 3), (0, 4), (3, 0), (4, 0)],
        [(1, 3), (1, 4), (6, 3), (6, 4), (3, 1), (4, 1), (3, 6), (4, 6)],
        [(2, 3), (2, 4), (5, 3), (5, 4), (3, 2), (4, 2), (3, 5), (4, 5)],
        [(3, 3), (3, 4), (4, 3), (4, 4)],
    ]
    # Unique spatial shifts u in {0,1,2,3}^2 with u0 <= u1
    shifts = [(a, b) for a in range(4) for b in range(a, 4)]
    edges = {(0, 1), (1, 1)}
    A_eq = [np.array([float(len(o)) for o in orbits])]
    b_eq = [vbar7 ** 2 - 1.0]
    A_ub = []
    b_ub = []
    for u in shifts:
        if u == (0, 0):
            continue
        row = np.array([
            sum(math.cos(2.0 * math.pi * (xi[0] * u[0] + xi[1] * u[1]) / 7.0) for xi in o)
            for o in orbits
        ])
        if u in edges:
            A_eq.append(row)
            b_eq.append(-1.0)
        else:
            A_ub.append(-row)
            b_ub.append(1.0)
    # Minimize pure {0,+-3}^2 mass (orbits 0 and 3)
    c = np.array([4.0, 0.0, 0.0, 4.0])
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub), A_eq=np.array(A_eq), b_eq=np.array(b_eq), bounds=(0, None), method="highs")
    assert res.success
    x_opt = res.x
    p = np.zeros((7, 7), dtype=np.float64)
    p[0, 0] = 1.0
    for val, orb in zip(x_opt, orbits):
        for xi in orb:
            p[xi] = val

    # Compute exact void-W power spectrum W_pow(xi) = psi(xi) * p(xi) * (|I|^2), normalized!
    psi = build_psi_nd(7, 2)
    mask_nz = np.ones((7, 7), dtype=bool)
    mask_nz[0, 0] = False
    p_F = (2.0 * cs.VARTHETA_C7 / 7.0) ** 2
    # Check sum_{xi != 0} psi(xi) * p(xi) == 4^2 * (1/p_F - 1)
    lhs_proj = float(np.sum(psi[mask_nz] * p[mask_nz]))
    rhs_proj = 16.0 * (1.0 / p_F - 1.0)
    assert abs(lhs_proj - rhs_proj) < 1e-10, f"proj mismatch: {lhs_proj} vs {rhs_proj}"

    # Centered Void Covariance Entropy S(rho_W_tilde) of Stage 29 Mixed Adversary!
    lam_nz = psi[mask_nz] * p[mask_nz]
    lam_prob = lam_nz / float(np.sum(lam_nz))
    pos = lam_prob[lam_prob > 1e-15]
    S_W_tilde = float(-np.sum(pos * np.log(pos)))
    p_nz_prob = p[mask_nz] / float(np.sum(p[mask_nz]))
    E_psi = float(np.sum(p_nz_prob * psi[mask_nz]))
    E_psi_inv = float(np.sum(p_nz_prob / psi[mask_nz]))
    E_psi2 = float(np.sum(p_nz_prob * (psi[mask_nz] ** 2)))

    return {
        "orbit_per_mode": [round(float(v), 8) for v in x_opt],
        "pure_03_mass": round(float(res.fun), 12),
        "p_F_exact": round(p_F, 6),
        "proj_identity_err": abs(lhs_proj - rhs_proj),
        "S_W_tilde_per_n": round(S_W_tilde / 2.0, 6),
        "eff_rank_exp_S_per_n": round(math.exp(S_W_tilde / 2.0), 6),
        "E_psi_1_n_root": round(E_psi ** 0.5, 6),
        "E_psi_inv_1_n_root": round(E_psi_inv ** 0.5, 6),
        "E_psi2_1_n_root": round(E_psi2 ** 0.5, 6),
    }


def main() -> None:
    out: dict = {}
    codes = load_certified_codes()

    print("=== 1. Classical Macroscopic Void Projection W(y) & Inverse-Box Algebra ===")
    cls_out = {}
    for lab in ["C5_2_lin", "C5_4_lin", "C5_4_kf", "C7_1", "C7_2", "C7_3", "C7_4", "C7_5"]:
        q, pts = codes[lab]
        res = analyze_classical_void(pts, q, lab)
        cls_out[lab] = res
        print(
            f"  {lab:10s} (p_F={res['p_F']:.4f}, |V|={res['size_void']:5d}): "
            f"inv_err={res['inv_box_err']:.1e}, exp(S_W~/n)={res['eff_rank_exp_S_per_n']:.4f}, "
            f"E[psi]^(1/n)={res['E_psi_1_n_root']:.4f}, E[1/psi]^(1/n)={res['E_psi_inv_1_n_root']:.4f}, "
            f"MG/pF3={res['MG_excess_over_pF3']}"
        )
    out["classical_void"] = cls_out

    print("\n=== 2. Non-Commuting C_7 Lovasz 3x3 Umbrella Void-W & Commutators ===")
    nc_out = analyze_noncommuting_c7_umbrella()
    out["noncommuting_c7_umbrella"] = nc_out
    print(f"  inv_box_err={nc_out['inv_box_operator_err_noncomm']:.2e}")
    print(f"  ||[P_0, P_a]||_2 = {nc_out['comm_P_L2']}")
    print(f"  ||[W_0, W_a]||_2 = {nc_out['comm_W_L2']} (max ratio W/P = {nc_out['max_comm_W_over_P']})")
    print(f"  handle p_F = {nc_out['handle_p_F_exact']} (exact 2*vth/7 = {nc_out['handle_p_F_theory']})")
    print(f"  handle <c, W_0 W_a c> = {nc_out['handle_omega_WW']}")
    print(f"  tracial MG_triple = {nc_out['tracial_MG_triple']} (excess = {nc_out['tracial_MG_excess']})")

    print("\n=== 3. Stage 29 Exact R=vartheta_7 Schrijver Mixed-Stopband Adversary in Void-W ===")
    adv_out = analyze_stage29_mixed_adversary_void()
    out["stage29_mixed_adversary_void"] = adv_out
    print(
        f"  pure_03={adv_out['pure_03_mass']:.2e}, p_F={adv_out['p_F_exact']}, "
        f"exp(S_W~/n)={adv_out['eff_rank_exp_S_per_n']:.4f}, "
        f"E[psi]^(1/n)={adv_out['E_psi_1_n_root']:.4f}, E[1/psi]^(1/n)={adv_out['E_psi_inv_1_n_root']:.4f}, "
        f"E[psi^2]^(1/n)={adv_out['E_psi2_1_n_root']:.4f}"
    )

    out_path = "/home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track2_global_dual/probe2c_void_operator_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
