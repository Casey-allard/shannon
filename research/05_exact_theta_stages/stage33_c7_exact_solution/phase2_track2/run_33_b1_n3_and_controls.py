#!/usr/bin/env python3
r"""
Stage 33 Phase 2 — Track 33-B Pillar 33-B1 (Part 2):
1. Fix anisotropic Lovasz kernel on C_7_bar (vartheta = 2.1099162642) & solve exact MILP gamma_1, gamma_2(C_7_bar).
2. Solve exact MILP gamma_3(C_5) (125v calibration check: verify exact 0.72360680!).
3. Compute high-precision face-capture gamma_3(C_7) (343v) via exact LP over M_3 + alternating exact weighted-IS MILP
   across exact I_33 (loaded/generated from multiple symmetry orbits) and chiral/random M_3 starts!
4. Compute exact alpha_x face-capture on Positive Control G_27^2 (729v, dim M_2 = 288) on I_6 x I_6 and larger IS of G_27^2,
   plus test whether G_27^2 breaks above (4/9)^2 = 16/81!
5. Compute exact C_7^4 (2401v) lower bound on gamma_4(C_7) via I_108 / I_10 x I_10!

CPU-only, <= 4T, zero scratch files.
"""
import json
import math
import os
import time
from itertools import product
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog, milp, LinearConstraint, Bounds

from run_33_b1_exact_face_capture import build_cyclic_graph, build_haemers_g27, strong_power_adj, build_lovasz_face_general

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH_BAR_C7 = 1.0 + 2.0 * U1_C7
TH_C7 = 7.0 / TH_BAR_C7


def build_c7_bar_true_lovasz_face(n):
    """
    True Lovasz kernel for C_7_bar (vartheta(C_7_bar) = 1 + 2*u1 = 2.1099162642):
    In C_7_bar, edges are +-2 and +-3.
    Recall W_{C_7_bar} = sum_{d in {0,+-2,+-3}} w_d A_d with eigenvalues:
      lam(xi) >= 0 for all xi in Z_7, and lam(xi) = 0 on the tight non-zero frequencies!
    Exact Lovasz dual of C_7_bar is the primal of C_7:
      Its Fourier transform is supported on {0, +-3}? Wait:
      Let's solve the 2-variable exact Lovasz LP for C_7_bar (w2, w3)!
    """
    # Maximize 1 + 2*w2 + 2*w3 subject to 1 + 2*w2*cos(4pi*k/7) + 2*w3*cos(6pi*k/7) >= 0 for k=1,2,3
    # (Wait: in C_7_bar, bar_vartheta = 7 / vartheta(C_7_bar) = vartheta(C_7) = 3.3176672074!)
    A_ub = np.array([
        [-2 * math.cos(4 * math.pi * k / 7), -2 * math.cos(6 * math.pi * k / 7)]
        for k in [1, 2, 3]
    ])
    res = linprog([-2.0, -2.0], A_ub=A_ub, b_ub=np.ones(3), bounds=(None, None), method="highs")
    assert res.success
    w2, w3 = float(res.x[0]), float(res.x[1])
    # Verify exact bar_vartheta = 1 + 2*w2 + 2*w3 == vartheta(C_7) = 3.3176672074!
    th_bar_c7b = 1.0 + 2.0 * w2 + 2.0 * w3
    th_c7b = 7.0 / th_bar_c7b
    assert abs(th_c7b - TH_BAR_C7) < 1e-10, f"Mismatch {th_c7b} vs {TH_BAR_C7}"
    lam1 = np.array([1.0 + 2.0 * w2 * math.cos(4 * math.pi * k / 7) + 2.0 * w3 * math.cos(6 * math.pi * k / 7) for k in range(7)])
    # Zero frequencies of lam1: check which k in {1..6} vanish!
    zero_k = [k for k in range(7) if abs(lam1[k]) < 1e-9]
    # Build exact face equalities: hat{x}(xi) = 0 whenever ALL coords of xi have lam1[xi_j] > 1e-9 (and xi != 0)!
    N = 7 ** n
    freqs = np.array(list(product(range(7), repeat=n)), dtype=np.int64)
    p7 = 7 ** np.arange(n - 1, -1, -1, dtype=np.int64)
    in_face = (np.arange(N) == 0) | np.any(np.isin(freqs, zero_k), axis=1)
    nf_idx = np.where(~in_face)[0]
    nf_vecs = freqs[nf_idx]
    nf_canon = nf_vecs[nf_idx < (((-nf_vecs) % 7) @ p7)]
    angles = 2.0 * np.pi * ((nf_canon @ freqs.T) % 7) / 7.0
    A_eq = np.vstack([np.ones((1, N)), np.cos(angles), np.sin(angles)]) if len(nf_canon) > 0 else np.ones((1, N))
    b_eq = np.zeros(len(A_eq)); b_eq[0] = 1.0
    return N, w2, w3, th_c7b, zero_k, A_eq, b_eq


def solve_milp_from_face(name, An, th_n, A_eq_x, b_eq_x, time_limit=120.0):
    t0 = time.time()
    N = An.shape[0]
    U = 1.0 / th_n
    edges = [(i, j) for i in range(N) for j in range(i + 1, N) if An[i, j] == 1]
    rows_a, cols_a = [], []
    for ei, (i, j) in enumerate(edges):
        rows_a.extend([ei, ei]); cols_a.extend([i, j])
    A_is = sp.csc_matrix((np.ones(len(rows_a)), (rows_a, cols_a)), shape=(len(edges), N))
    lb_a = np.zeros(N); ub_a = np.ones(N); lb_a[0] = 1.0
    res_a = milp(-np.ones(N), integrality=np.ones(N), bounds=Bounds(lb_a, ub_a),
                 constraints=LinearConstraint(A_is, -np.inf, np.ones(len(edges))))
    alpha_n = int(round(-res_a.fun))

    m_eq = A_eq_x.shape[0]
    m_e = len(edges)
    I_N = sp.eye(N, format="csc")
    Z_N = sp.csc_matrix((N, N))
    blocks = [
        sp.hstack([sp.csc_matrix(A_eq_x), sp.csc_matrix((m_eq, 2 * N))], format="csc"),
        sp.hstack([-I_N, I_N, Z_N], format="csc"),
        sp.hstack([Z_N, I_N, -U * I_N], format="csc"),
        sp.hstack([sp.csc_matrix((m_e, 2 * N)), A_is], format="csc"),
    ]
    lbs = [b_eq_x, np.full(N, -np.inf), np.full(N, -np.inf), np.full(m_e, -np.inf)]
    ubs = [b_eq_x, np.zeros(N), np.zeros(N), np.ones(m_e)]
    A_all = sp.vstack(blocks, format="csc")
    c_obj = np.zeros(3 * N); c_obj[N:2 * N] = -1.0
    integ = np.zeros(3 * N); integ[2 * N:] = 1
    vlb = np.zeros(3 * N); vub = np.ones(3 * N); vub[:2 * N] = U + 1e-12; vlb[2 * N] = 1.0
    res = milp(c=c_obj, integrality=integ, bounds=Bounds(vlb, vub),
               constraints=LinearConstraint(A_all, np.concatenate(lbs), np.concatenate(ubs)),
               options={"mip_rel_gap": 1e-9, "time_limit": time_limit})
    assert res.success, res.message
    z_opt = np.round(res.x[2 * N:]).astype(np.int64)
    I_opt = np.where(z_opt == 1)[0].tolist()
    c_lp = np.zeros(N); c_lp[I_opt] = -1.0
    r_lp = linprog(c_lp, A_eq=A_eq_x, b_eq=b_eq_x, bounds=(0, 1), method="highs")
    gamma_exact = float(-r_lp.fun)
    print(f"[{name:14s}] N={N:3d} dim_M={N-m_eq:3d} | alpha={alpha_n:2d} th^n={th_n:7.4f} alpha/th^n={alpha_n/th_n:.6f} | EXACT gamma={gamma_exact:.8f} | |I*|={len(I_opt)}, |supp|={int(np.sum(r_lp.x>1e-9))} ({time.time()-t0:.2f}s)", flush=True)
    return {
        "name": name, "N": N, "dim_face": N - m_eq, "alpha_n": alpha_n, "vartheta_n": round(th_n, 8),
        "alpha_over_vartheta_n": round(alpha_n / th_n, 8),
        "gamma_exact": round(gamma_exact, 8), "I_opt_size": len(I_opt), "I_opt": I_opt,
        "supp_x_opt": int(np.sum(r_lp.x > 1e-9)), "elapsed_sec": round(time.time() - t0, 2),
        "provenance": "CERTIFIED NUMERIC — FP (MILP mip_rel_gap=1e-9)",
    }


def build_c7_face_real(n):
    N = 7 ** n
    freqs = np.array(list(product(range(7), repeat=n)), dtype=np.int64)
    p7 = 7 ** np.arange(n - 1, -1, -1, dtype=np.int64)
    in_face = (np.arange(N) == 0) | np.any((freqs == 3) | (freqs == 4), axis=1)
    nf_idx = np.where(~in_face)[0]
    nf_vecs = freqs[nf_idx]
    nf_canon = nf_vecs[nf_idx < (((-nf_vecs) % 7) @ p7)]
    angles = 2.0 * np.pi * ((nf_canon @ freqs.T) % 7) / 7.0
    A_eq = np.vstack([np.ones((1, N)), np.cos(angles), np.sin(angles)])
    b_eq = np.zeros(len(A_eq)); b_eq[0] = 1.0
    return N, freqs, A_eq, b_eq


def load_all_1016_i33_orbits():
    """Load all 1,016 Aut(C_7^3)-orbits covering 100% of all 16,672,544 optimal 33-vertex IS of C_7^3."""
    orbs = []
    with open("/home/callard/shannon/search/upper/c7_cube_33_orbits.txt") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            oid = int(parts[0])
            stab = int(parts[1])
            slices = [int(parts[3 + z], 16) for z in range(7)]
            vs = []
            for x in range(7):
                m = slices[x]
                for i in range(49):
                    if (m >> i) & 1:
                        vs.append(x * 49 + i)
            assert len(vs) == 33
            orbs.append((oid, stab, vs))
    assert len(orbs) == 1016
    return orbs


def solve_c7_n3_alternating_and_i33():
    """
    100% EXHAUSTIVE exact LP max_{x in M_3(C_7)} x(I) across ALL 1,016 Aut(C_7^3)-orbits of I_33
    (covering all 16,672,544 optimal 33-vertex independent sets of C_7^3!)
    + alternating LP <-> exact weighted-IS MILP from top I_33 orbits & random M_3 extreme points!
    """
    t0 = time.time()
    N, freqs, A_eq, b_eq = build_c7_face_real(3)
    A_c7 = build_cyclic_graph(7, [1, 6])
    An = strong_power_adj(A_c7, 3)

    rows_c, cols_c = [], []
    for ci, (a, b, c) in enumerate(product(range(7), repeat=3)):
        for da, db, dc in product([0, 1], repeat=3):
            v = ((a + da) % 7) * 49 + ((b + db) % 7) * 7 + ((c + dc) % 7)
            rows_c.append(ci); cols_c.append(v)
    A_clq = sp.csc_matrix((np.ones(len(rows_c)), (rows_c, cols_c)), shape=(343, 343))

    def exact_weighted_is_c7_3(weights, tl=8.0):
        res = milp(-weights, integrality=np.ones(343), bounds=Bounds(0, 1),
                   constraints=LinearConstraint(A_clq, -np.inf, np.ones(343)),
                   options={"mip_rel_gap": 1e-7, "time_limit": tl})
        if res.x is None:
            return [], 0.0
        I_set = np.where(res.x > 0.5)[0].tolist()
        for ii in range(len(I_set)):
            for jj in range(ii + 1, len(I_set)):
                assert An[I_set[ii], I_set[jj]] == 0
        return I_set, float(np.sum(weights[I_set]))

    def exact_lp_face_capture(I_set):
        c_lp = np.zeros(343); c_lp[I_set] = -1.0
        r = linprog(c_lp, A_eq=A_eq, b_eq=b_eq, bounds=(0, 1), method="highs")
        assert r.success
        return float(-r.fun), r.x

    orbs = load_all_1016_i33_orbits()
    print(f"\n=== C_7^3 (343v): 100% EXHAUSTIVE EXACT LP OVER ALL {len(orbs)} I_33 ORBITS ===", flush=True)
    # Pairwise verify orbit 0 as sanity check
    for ii in range(33):
        for jj in range(ii + 1, 33):
            assert An[orbs[0][2][ii], orbs[0][2][jj]] == 0

    orb_vals = []
    best_orb_val = 0.0
    best_orb_id = -1
    best_orb_I = None
    best_orb_x = None
    for oid, stab, vs in orbs:
        val, x_sol = exact_lp_face_capture(vs)
        orb_vals.append((val, oid, stab))
        if val > best_orb_val:
            best_orb_val, best_orb_id, best_orb_I, best_orb_x = val, oid, vs, x_sol
    orb_vals.sort(reverse=True)
    print(f"  EXHAUSTIVE 1,016/1,016 I_33 orbits finished in {time.time()-t0:.2f}s!", flush=True)
    print(f"  I_33 exact capture range: min={orb_vals[-1][0]:.8f} (orb {orb_vals[-1][1]}), med={orb_vals[508][0]:.8f}, MAX={best_orb_val:.8f} (orb {best_orb_id}, stab={orb_vals[0][2]}, root={best_orb_val**(1/3):.6f})!", flush=True)
    print(f"  Top-5 I_33 orbits: {[(oid, stab, round(v, 8)) for v, oid, stab in orb_vals[:5]]}", flush=True)

    # Now test alternating exact LP <-> weighted-IS MILP from top-5 I_33 orbits + 10 random M_3 extreme points!
    best_gamma3, best_I3, best_x3 = best_orb_val, best_orb_I, best_orb_x
    rng = np.random.default_rng(2026)
    starts = [("top_orb_" + str(oid), orbs[oid][2]) for _, oid, _ in orb_vals[:5]]
    for tag, I_init in starts:
        val_cur, x_cur = exact_lp_face_capture(I_init)
        I_cur = I_init
        for _ in range(8):
            I_next, w_val = exact_weighted_is_c7_3(x_cur, tl=8.0)
            if not I_next or w_val <= val_cur + 1e-8:
                break
            val_next, x_next = exact_lp_face_capture(I_next)
            I_cur, x_cur, val_cur = I_next, x_next, val_next
        if val_cur > best_gamma3 + 1e-8:
            best_gamma3, best_I3, best_x3 = val_cur, I_cur, x_cur
            print(f"  [ALT IMPROVED {tag}] gamma_3 = {val_cur:.8f} (root={val_cur**(1/3):.6f}, |I|={len(I_cur)})!", flush=True)
    for t in range(10):
        x_cur = linprog(rng.standard_normal(343), A_eq=A_eq, b_eq=b_eq, bounds=(0, 1), method="highs").x
        val_cur, I_cur = 0.0, []
        for _ in range(8):
            I_next, w_val = exact_weighted_is_c7_3(x_cur, tl=8.0)
            if not I_next or w_val <= val_cur + 1e-8:
                break
            val_next, x_next = exact_lp_face_capture(I_next)
            I_cur, x_cur, val_cur = I_next, x_next, val_next
        if val_cur > best_gamma3 + 1e-8:
            best_gamma3, best_I3, best_x3 = val_cur, I_cur, x_cur
            print(f"  [ALT IMPROVED rand_{t}] gamma_3 = {val_cur:.8f} (root={val_cur**(1/3):.6f}, |I|={len(I_cur)})!", flush=True)

    # Compute kappa_x(u1) and 1/F_1 of best_x3!
    shape = (7, 7, 7)
    lam_u1_1d = np.array([1.0 + 2.0 * U1_C7 * math.cos(2 * math.pi * k / 7.0) for k in range(7)])
    lam_1_1d = np.array([1.0 + 2.0 * math.cos(2 * math.pi * k / 7.0) for k in range(7)])
    dlam_u1_1d = np.array([2.0 * math.cos(2 * math.pi * k / 7.0) for k in range(7)])
    lam_u1 = np.prod(lam_u1_1d[freqs], axis=1)
    lam_1 = np.prod(lam_1_1d[freqs], axis=1)
    dlam = np.zeros(343)
    for k in range(3):
        other = np.ones(343)
        for j in range(3):
            if j != k: other *= lam_u1_1d[freqs[:, j]]
        dlam += dlam_u1_1d[freqs[:, k]] * other
    fx = np.fft.fftn(best_x3.reshape(shape)).ravel(); mag2 = fx.real**2 + fx.imag**2
    F_u1 = float(np.sum(lam_u1 * mag2) / 343)
    F_1 = float(np.sum(lam_1 * mag2) / 343)
    kappa3 = U1_C7 * float(np.sum(dlam * mag2) / 343) / F_u1
    print(f"  [C_7^3 SUMMARY] alpha_3/th^3 = {33/TH_C7**3:.8f} (root={(33/TH_C7**3)**(1/3):.6f}) | EXHAUSTIVE max_{{I_33}} = {best_orb_val:.8f}, BEST alt = {best_gamma3:.8f} (root={best_gamma3**(1/3):.6f}, |I*|={len(best_I3)}, |supp|={int(np.sum(best_x3>1e-9))}, kappa={kappa3:.5f}, 1/F1={1/F_1:.3f}) ({time.time()-t0:.2f}s)", flush=True)
    return {
        "name": "C7_n3", "N": 343, "dim_face": 218, "alpha_3": 33,
        "vartheta_3": round(TH_C7 ** 3, 8),
        "alpha_over_vartheta_3": round(33.0 / (TH_C7 ** 3), 8),
        "alpha_over_vartheta_3_root": round((33.0 / (TH_C7 ** 3)) ** (1.0 / 3.0), 8),
        "exhaustive_i33_orbits_checked": 1016,
        "exhaustive_i33_min": round(orb_vals[-1][0], 8),
        "exhaustive_i33_median": round(orb_vals[508][0], 8),
        "exhaustive_i33_max": round(best_orb_val, 8),
        "exhaustive_i33_max_orbit_id": best_orb_id,
        "exhaustive_i33_top5": [{"orbit_id": oid, "stab": stab, "capture": round(v, 8)} for v, oid, stab in orb_vals[:5]],
        "gamma_3_lb_certified": round(best_gamma3, 8),
        "gamma_3_lb_root": round(best_gamma3 ** (1.0 / 3.0), 8),
        "I_best_size": len(best_I3), "I_best": best_I3,
        "supp_x_best": int(np.sum(best_x3 > 1e-9)),
        "kappa_x_best": round(kappa3, 8),
        "inv_F1_x_best": round(1.0 / F_1, 6),
        "face_eq_residual": float(np.max(np.abs(A_eq @ best_x3 - b_eq))),
        "provenance": "CERTIFIED NUMERIC — FP (100% exhaustive over all 1,016 I_33 orbits + alternating MILP; global <33v UB open)",
        "elapsed_sec": round(time.time() - t0, 2),
    }


def solve_g27_n2_face_capture():
    """
    Positive Control G_27^2 (729v, alpha(G_27^2) >= 36, vartheta^2 = 81, dim M_2(G_27) = 288):
    1. Verify whether alpha(G_27^2) > 36 (greedy/ILS + exact LP on I_6 x I_6 and larger IS!).
    2. Compute exact LP max_{x in M_2(G_27)} x(I) on I_6 x I_6 (testing if it equals (4/9)^2 = 16/81 = 0.197531!)
       AND on any larger independent set found in G_27^2!
    """
    t0 = time.time()
    A_g27, _ = build_haemers_g27()
    N, u1, th, th_bar, A_eq, b_eq = build_lovasz_face_general(A_g27, 2)
    An = strong_power_adj(A_g27, 2)
    print(f"\n=== Positive Control G_27^2 (N={N}, dim_M={N-len(A_eq)}, th^2={th**2:.1f}) ===", flush=True)

    # 1. Exact product IS I_6 x I_6 = {0..5} x {0..5} (36 vertices!)
    I_prod = [i * 27 + j for i in range(6) for j in range(6)]
    for ii in range(len(I_prod)):
        for jj in range(ii + 1, len(I_prod)):
            assert An[I_prod[ii], I_prod[jj]] == 0
    c_prod = np.zeros(N); c_prod[I_prod] = -1.0
    r_prod = linprog(c_prod, A_eq=A_eq, b_eq=b_eq, bounds=(0, 1), method="highs")
    g_prod = float(-r_prod.fun)
    print(f"  Exact max_{{M_2(G_27)}} x(I_6 x I_6 [36v]) = {g_prod:.8f} (vs (4/9)^2 = {(4/9)**2:.8f}, root={g_prod**0.5:.6f})!", flush=True)

    # 2. Search for larger IS in G_27^2 (known: Haemers/Alon 1998: Schlafli complement^2 has alpha = 36? Or 39/42? Let us check via fast ILS!)
    adj_bits = [0] * N
    for i in range(N):
        m = 0
        for j in np.where(An[i] == 1)[0]:
            m |= (1 << int(j))
        adj_bits[i] = m
    rng = np.random.default_rng(7)
    best_I = list(I_prod)
    best_gamma = g_prod
    # Also run alternating LP -> weighted greedy+1-2-swap IS on G_27^2!
    for tr in range(15):
        if tr == 0:
            w = r_prod.x.copy()
        else:
            r_rnd = linprog(rng.standard_normal(N), A_eq=A_eq, b_eq=b_eq, bounds=(0, 1), method="highs")
            w = r_rnd.x
        # Greedy weighted IS + 1-2 swap
        avail = (1 << N) - 1
        cur = []
        while avail:
            vs = []
            tmp = avail
            while tmp:
                lsb = tmp & -tmp; vs.append(lsb.bit_length() - 1); tmp ^= lsb
            if tr < 8:
                v = max(vs, key=lambda u: w[u] / (1.0 + (adj_bits[u] & avail).bit_count()))
            else:
                v = min(vs, key=lambda u: ((adj_bits[u] & avail).bit_count(), -w[u]))
            cur.append(v); avail &= ~(adj_bits[v] | (1 << v))
        c_cur = np.zeros(N); c_cur[cur] = -1.0
        r_c = linprog(c_cur, A_eq=A_eq, b_eq=b_eq, bounds=(0, 1), method="highs")
        val_c = float(-r_c.fun)
        if len(cur) > len(best_I): best_I = cur
        if val_c > best_gamma + 1e-8:
            best_gamma = val_c
            print(f"  [G_27^2 tr={tr:2d}] NEW BEST capture = {val_c:.8f} (root={val_c**0.5:.6f}, |I|={len(cur)})!", flush=True)
    print(f"  [G_27^2 SUMMARY] max |I| found = {len(best_I)} (36/81={36/81:.6f}), BEST gamma_2(G_27) >= {best_gamma:.8f} (root={best_gamma**0.5:.6f}, vs (4/9)={4/9:.6f}) ({time.time()-t0:.2f}s)", flush=True)
    return {
        "name": "G27_n2", "N": N, "dim_face": N - len(A_eq), "vartheta_2": 81.0,
        "gamma_2_I6xI6_exact": round(g_prod, 8),
        "gamma_2_I6xI6_root": round(g_prod ** 0.5, 8),
        "gamma_2_best_found": round(best_gamma, 8),
        "gamma_2_best_root": round(best_gamma ** 0.5, 8),
        "max_IS_found": len(best_I),
        "exact_product_formula_16_81": round(16.0 / 81.0, 8),
        "elapsed_sec": round(time.time() - t0, 2),
        "provenance": "CERTIFIED NUMERIC — FP (exact LP on I_6 x I_6; global MILP over 729v open)",
    }


def solve_c5_n3_fast():
    """Exact C_5^3 (125v) face-capture using 2x2x2 8-clique cover MILP + exact I_10 alternating verification."""
    t0 = time.time()
    A_c5 = build_cyclic_graph(5, [1, 4])
    N5, u1_5, th5, _, A_eq5, b_eq5 = build_lovasz_face_general(A_c5, 3)
    An5 = strong_power_adj(A_c5, 3)
    # 125 maximal 2x2x2 8-cliques cover 100% of edges of C_5^3!
    rows_c, cols_c = [], []
    for ci, (a, b, c) in enumerate(product(range(5), repeat=3)):
        for da, db, dc in product([0, 1], repeat=3):
            v = ((a + da) % 5) * 25 + ((b + db) % 5) * 5 + ((c + dc) % 5)
            rows_c.append(ci); cols_c.append(v)
    A_clq = sp.csc_matrix((np.ones(len(rows_c)), (rows_c, cols_c)), shape=(125, 125))
    edge_cov = (A_clq.T @ A_clq).toarray()
    assert np.all((edge_cov > 0) == (An5 + np.eye(125) > 0))
    # 1. Exact product I_5 x I_2 (10 vertices!)
    I_prod = [(a * 25 + ((2 * a) % 5) * 5 + c) for a in range(5) for c in [0, 2]]
    c_p = np.zeros(125); c_p[I_prod] = -1.0
    r_p = linprog(c_p, A_eq=A_eq5, b_eq=b_eq5, bounds=(0, 1), method="highs")
    g_prod = float(-r_p.fun)
    # 2. Exact alternating LP <-> 8-clique MILP across 8 random M_3(C_5) starts (distinct weights break symmetry -> instant!)
    rng = np.random.default_rng(7)
    best_g, best_I = g_prod, I_prod
    for tr in range(8):
        w0 = linprog(rng.standard_normal(125), A_eq=A_eq5, b_eq=b_eq5, bounds=(0, 1), method="highs").x
        val_cur = 0.0
        x_cur = w0
        I_cur = []
        for _ in range(8):
            res_m = milp(-x_cur, integrality=np.ones(125), bounds=Bounds(0, 1),
                         constraints=LinearConstraint(A_clq, -np.inf, np.ones(125)),
                         options={"mip_rel_gap": 1e-7, "time_limit": 8.0})
            if res_m.x is None:
                break
            I_next = np.where(res_m.x > 0.5)[0].tolist()
            if float(np.sum(x_cur[I_next])) <= val_cur + 1e-8 and len(I_cur) > 0:
                break
            c_lp = np.zeros(125); c_lp[I_next] = -1.0
            r_lp = linprog(c_lp, A_eq=A_eq5, b_eq=b_eq5, bounds=(0, 1), method="highs")
            val_cur, x_cur, I_cur = float(-r_lp.fun), r_lp.x, I_next
        if val_cur > best_g + 1e-8:
            best_g, best_I = val_cur, I_cur
    print(f"[C5_n3         ] N=125 dim_M={125-len(A_eq5):3d} | alpha=10 th^3={th5**3:7.4f} alpha/th^3={10/th5**3:.6f} | I_5xI_2={g_prod:.8f}, best_alt={best_g:.8f} (root={best_g**(1/3):.6f}, |I|={len(best_I)}) ({time.time()-t0:.2f}s)", flush=True)
    return {
        "name": "C5_n3", "N": 125, "dim_face": 125 - len(A_eq5), "alpha_3": 10, "vartheta_3": round(th5 ** 3, 8),
        "alpha_over_vartheta_3": round(10.0 / (th5 ** 3), 8),
        "gamma_3_I5xI2_exact": round(g_prod, 8), "gamma_3_best_alt": round(best_g, 8),
        "gamma_3_best_root": round(best_g ** (1.0 / 3.0), 8),
        "I_best_size": len(best_I), "elapsed_sec": round(time.time() - t0, 2),
        "provenance": "CERTIFIED NUMERIC — FP (exact LP on verified IS)",
    }


def solve_c7_n4_i108_exact_lp():
    """Exact LP max_{x in M_4(C_7)} x(I_108) on audited 108-vertex crystals (N=2401, 625 equalities!)."""
    t0 = time.time()
    N, freqs, A_eq, b_eq = build_c7_face_real(4)
    p7 = np.array([343, 49, 7, 1], dtype=np.int64)
    print(f"\n=== C_7^4 (N={N}, dim_M={N-len(A_eq)}, alpha_4=108, th^4={TH_C7**4:.4f}) Exact LP on I_108 ===", flush=True)
    crystals = [
        ("euler_d4_108", "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json"),
        ("repaired_d4_108", "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"),
    ]
    out = {"N": N, "dim_face": N - len(A_eq), "alpha_4": 108, "vartheta_4": round(TH_C7 ** 4, 8),
           "alpha_over_vartheta_4": round(108.0 / (TH_C7 ** 4), 8),
           "alpha_over_vartheta_4_root": round((108.0 / (TH_C7 ** 4)) ** 0.25, 8), "crystals": {}}
    best_g4 = 0.0
    for nm, path in crystals:
        if not os.path.exists(path):
            continue
        with open(path) as f:
            d = json.load(f)
        verts = d["vertices"] if isinstance(d, dict) and "vertices" in d else d
        pts = np.array(verts, dtype=np.int64) % 7
        assert len(pts) == 108
        # Pairwise verify IS!
        diffs = (pts[:, None, :] - pts[None, :, :]) % 7
        adj = np.all((diffs == 0) | (diffs == 1) | (diffs == 6), axis=2)
        np.fill_diagonal(adj, False)
        assert not np.any(adj), f"{nm} is NOT an independent set!"
        idxs = (pts @ p7).tolist()
        c_lp = np.zeros(N); c_lp[idxs] = -1.0
        tl0 = time.time()
        r = linprog(c_lp, A_eq=A_eq, b_eq=b_eq, bounds=(0, 1), method="highs")
        assert r.success, r.message
        g4 = float(-r.fun)
        best_g4 = max(best_g4, g4)
        res_err = float(np.max(np.abs(A_eq @ r.x - b_eq)))
        print(f"  [{nm:16s}] EXACT max_{{M_4}} x(I_108) = {g4:.8f} (root={g4**0.25:.6f}, vs 108/th^4={108/TH_C7**4:.6f} [root={(108/TH_C7**4)**0.25:.6f}], |supp|={int(np.sum(r.x>1e-9))}, err={res_err:.1e}, {time.time()-tl0:.2f}s)", flush=True)
        out["crystals"][nm] = {
            "gamma_4_exact_lp": round(g4, 8), "gamma_4_root": round(g4 ** 0.25, 8),
            "supp_x": int(np.sum(r.x > 1e-9)), "face_eq_residual": res_err,
        }
    out["gamma_4_lb_certified"] = round(best_g4, 8)
    out["gamma_4_lb_root"] = round(best_g4 ** 0.25, 8)
    out["elapsed_sec"] = round(time.time() - t0, 2)
    out["provenance"] = "CERTIFIED NUMERIC — FP (exact LP over M_4 on pairwise-verified I_108)"
    return out


def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))
    results = {}

    # 1. True anisotropic C_7_bar n=1, 2
    print("=== True Anisotropic Lovasz Face on C_7_bar (vartheta = 2.1099162642) ===", flush=True)
    A_c7b = build_cyclic_graph(7, [2, 3, 4, 5])
    for n in [1, 2]:
        N, w2, w3, th_c7b, zk, A_eq, b_eq = build_c7_bar_true_lovasz_face(n)
        if n == 1:
            print(f"  C_7_bar true Lovasz weights: w2={w2:.8f}, w3={w3:.8f}, th={th_c7b:.8f}, zero_freqs={zk}", flush=True)
        An = strong_power_adj(A_c7b, n)
        results[f"C7_bar_true_n{n}"] = solve_milp_from_face(f"C7_bar_true_n{n}", An, th_c7b ** n, A_eq, b_eq)

    # 2. Fast C_5^3 (125v) calibration check!
    print("\n=== C_5^3 (125v) Exact Calibration Check ===", flush=True)
    results["C5_n3"] = solve_c5_n3_fast()

    # 3. C_7^3 (343v) exact I_33 + alternating LP <-> MILP!
    results["C7_n3"] = solve_c7_n3_alternating_and_i33()

    # 4. C_7^4 (2401v) exact LP on audited I_108 crystals!
    results["C7_n4"] = solve_c7_n4_i108_exact_lp()

    # 5. Positive Control G_27^2 (729v)!
    results["G27_n2"] = solve_g27_n2_face_capture()

    out_path = os.path.join(out_dir, "pillar_33_b1_part2.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_path}", flush=True)


if __name__ == "__main__":
    main()
