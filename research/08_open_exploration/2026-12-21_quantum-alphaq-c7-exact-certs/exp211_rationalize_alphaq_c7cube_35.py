#!/usr/bin/env python3
"""exp211_rationalize_alphaq_c7cube_35.py:
Produce and independently verify a 100% EXACT RATIONAL (Q) refutation certificate
proving alpha_q(C_7^3) <= alpha_qc(C_7^3) <= 35 < 36 < theta(C_7^3) = 36.5173
with ZERO floating-point arithmetic in the verifier!

Key exact-Q architecture (no 316x316 LDL^T needed!):
  1. Solve well-centered interior dual in the 10 B_3 irrep blocks (max size 27x27) at k = 36.
  2. Round the 10 irrep bases U_rho -> V_rho in Q^{316 x r} and dual blocks Y_{b,rho} -> Q^{r x r} (strictly PD).
  3. Certify every Y_{b,rho} (all 40 blocks, max 27x27) strictly PD via EXACT rational LDL^T!
     Then Y_b^{base} = sum_rho V_rho Y_{b,rho} V_rho^T is AUTOMATICALLY PSD in exact Q!
  4. Round the Level-1 Fourier duals mu1a, mu1b -> rational vectors, and lift to rational
     343 x 343 circulant PSD matrices Z_a, Z_b via exact rational cosine vectors (each rank-1
     term mu * v v^T is AUTOMATICALLY PSD in exact Q!).
  5. Compute exact rational residual res_t[j] across all 406 free 3-color orbits, set
     Delta_Y4[u,v] = -res_t[orb(u,v)] / |orb(u,v)|, and add delta * I_316 where
     delta > max_u sum_v |Delta_Y4[u,v]| (exact rational Gershgorin -> Delta_Y4 + delta*I is
     strictly diagonally dominant -> EXACTLY PSD in Q!).
     (Wait: since Delta_Y4 has zero diagonal — all T-orbits are non-adjacent pairs — adding
      delta * I_316 doesn't touch coeff_t AT ALL! It only shifts coeff_p slightly and adds
      316 * delta / 343 to const!)
  6. Shift lam_sum slightly if needed so max(coeff_p) <= 0 in exact Q, and verify const < 0
     in exact Q!
"""
from __future__ import annotations

import json
import time
from fractions import Fraction
from itertools import product
import numpy as np
import cvxpy as cp
import exp207_quantum_npa2_c7cube as q3


def exact_ldlt_strict_pd(M_frac: list[list[Fraction]]) -> tuple[bool, Fraction]:
    n = len(M_frac)
    L = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    D = [Fraction(0) for _ in range(n)]
    min_d = None
    for i in range(n):
        for j in range(i + 1, n):
            if M_frac[i][j] != M_frac[j][i]:
                return False, Fraction(-1)
        s = M_frac[i][i]
        for k in range(i):
            s -= L[i][k] * L[i][k] * D[k]
        if s <= 0:
            return False, s
        D[i] = s
        if min_d is None or s < min_d:
            min_d = s
        L[i][i] = Fraction(1)
        for j in range(i + 1, n):
            sj = M_frac[j][i]
            for k in range(i):
                sj -= L[j][k] * L[i][k] * D[k]
            L[j][i] = sj / D[i]
    return True, min_d


def build_c7cube_full_with_bases():
    """Rebuild C_7^3 data keeping the exact B_3 irrep bases U_rho and exact integer orbit maps."""
    q, d = 7, 3
    verts = list(product(range(q), repeat=d))
    N = len(verts)  # 343
    v_to_idx = {v: i for i, v in enumerate(verts)}

    def sub(u, v):
        return ((u[0] - v[0]) % q, (u[1] - v[1]) % q, (u[2] - v[2]) % q)

    def neg(u):
        return ((-u[0]) % q, (-u[1]) % q, (-u[2]) % q)

    def is_closed_adj(u):
        return (u[0] in (0, 1, 6)) and (u[1] in (0, 1, 6)) and (u[2] in (0, 1, 6))

    W = [i for i in range(N) if not is_closed_adj(verts[i])]
    m = len(W)  # 316
    W_to_local = {idx: li for li, idx in enumerate(W)}

    def canon2(u):
        return tuple(sorted(min(c, q - c) for c in u))

    orb2_map = {}
    orb2_of_v = {}
    for idx in W:
        key = canon2(verts[idx])
        if key not in orb2_map:
            orb2_map[key] = len(orb2_map)
        orb2_of_v[idx] = orb2_map[key]
    n_p = len(orb2_map)  # 16

    elems, irrep_names, irreps = q3.build_B3_irreps()
    B3_actions = [(e[0], e[1]) for e in elems]
    g_on_W = np.zeros((48, m), dtype=int)
    for gi, (perm, signs) in enumerate(B3_actions):
        for li, idx in enumerate(W):
            u = verts[idx]
            gu = ((signs[0] * u[perm[0]]) % q, (signs[1] * u[perm[1]]) % q, (signs[2] * u[perm[2]]) % q)
            g_on_W[gi, li] = W_to_local[v_to_idx[gu]]

    irrep_bases = []
    for name in irrep_names:
        d_rho = irreps[name][0].shape[0]
        P_proj = np.zeros((m, m))
        for gi in range(48):
            c = (d_rho / 48.0) * irreps[name][gi][0, 0]
            if abs(c) > 1e-15:
                P_proj[np.arange(m), g_on_W[gi]] += c
        P_proj = 0.5 * (P_proj + P_proj.T)
        evals, evecs = np.linalg.eigh(P_proj)
        U = evecs[:, evals > 0.5]
        if U.shape[1] > 0:
            irrep_bases.append((name, d_rho, U.shape[1], U))

    nonadj_W = np.zeros((m, m), dtype=bool)
    for a_i, u_idx in enumerate(W):
        u = verts[u_idx]
        for b_i, v_idx in enumerate(W):
            if not is_closed_adj(sub(u, verts[v_idx])):
                nonadj_W[a_i, b_i] = True

    pair_to_orb3 = np.full((m, m), -1, dtype=int)
    n_t = 0
    for a_i in range(m):
        for b_i in range(m):
            if not nonadj_W[a_i, b_i] or pair_to_orb3[a_i, b_i] != -1:
                continue
            u, v = verts[W[a_i]], verts[W[b_i]]
            uv, vu, nu, nv = sub(u, v), sub(v, u), neg(u), neg(v)
            s3_seeds = [
                (a_i, b_i), (b_i, a_i),
                (W_to_local[v_to_idx[uv]], W_to_local[v_to_idx[nv]]),
                (W_to_local[v_to_idx[nv]], W_to_local[v_to_idx[uv]]),
                (W_to_local[v_to_idx[vu]], W_to_local[v_to_idx[nu]]),
                (W_to_local[v_to_idx[nu]], W_to_local[v_to_idx[vu]]),
            ]
            for sa, sb in s3_seeds:
                for gi in range(48):
                    pair_to_orb3[g_on_W[gi, sa], g_on_W[gi, sb]] = n_t
            n_t += 1

    # Also build PW_orb_map[a_i, b_i] = orb2 of (u - v) for non-adjacent pairs in W
    PW_orb_map = np.full((m, m), -1, dtype=int)
    for a_i, u_idx in enumerate(W):
        u = verts[u_idx]
        for b_i, v_idx in enumerate(W):
            if nonadj_W[a_i, b_i]:
                PW_orb_map[a_i, b_i] = orb2_of_v[v_to_idx[sub(u, verts[v_idx])]]

    D_orb_vec = np.array([orb2_of_v[u_idx] for u_idx in W], dtype=int)
    p_counts = np.zeros(n_p, dtype=int)
    for u_idx in W:
        p_counts[orb2_of_v[u_idx]] += 1

    rep_rows = []
    seen_o = set()
    for a_i, u_idx in enumerate(W):
        o = orb2_of_v[u_idx]
        if o not in seen_o:
            seen_o.add(o)
            rep_rows.append(a_i)
    R_T_u = np.zeros((n_p, n_t), dtype=int)
    R_D_u = np.zeros((n_p, n_p), dtype=int)
    for ri, a_i in enumerate(rep_rows):
        R_D_u[ri, orb2_of_v[W[a_i]]] = 1
        for b_i in range(m):
            o3 = pair_to_orb3[a_i, b_i]
            if o3 >= 0:
                R_T_u[ri, o3] += 1

    # Exact Fourier modes xi in Z_7^3 \ {0} grouped by B_3 orbit (only 19 unique nonzero orbits!)
    V_arr = np.array(verts, dtype=float)
    F_orb = np.zeros((N, n_p))
    for u_idx in W:
        o = orb2_of_v[u_idx]
        F_orb[:, o] += np.cos(2.0 * np.pi * (V_arr @ V_arr[u_idx]) / q)
    # Keep representatives of unique nonzero Fourier orbits!
    F_rows = []
    F_xis = []
    seen_f = set()
    for xi_idx in range(1, N):
        key = tuple(np.round(F_orb[xi_idx], 10))
        if key not in seen_f:
            seen_f.add(key)
            F_rows.append(F_orb[xi_idx])
            F_xis.append(verts[xi_idx])
    F_nonzero = np.array(F_rows)

    return {
        "N": N, "m": m, "n_p": n_p, "n_t": n_t, "verts": verts, "W": W,
        "orb2_of_v": orb2_of_v, "D_orb_vec": D_orb_vec, "PW_orb_map": PW_orb_map,
        "pair_to_orb3": pair_to_orb3, "p_counts": p_counts,
        "R_T_u": R_T_u, "R_D_u": R_D_u,
        "irrep_bases": irrep_bases, "F_nonzero": F_nonzero, "F_xis": F_xis,
    }


def main():
    t0 = time.time()
    k_val = 36
    data = build_c7cube_full_with_bases()
    dat_blk = q3.build_c7cube_data()
    N, m, n_p, n_t = data["N"], data["m"], data["n_p"], data["n_t"]
    n_f = data["F_nonzero"].shape[0]
    print(f"C_7^3 exact-Q rationalization at k = {k_val} (N={N}, m={m}, n_p={n_p}, n_t={n_t}, n_f={n_f})")

    # 1. Solve well-centered interior dual in the 10 B_3 irrep blocks!
    mu1a = cp.Variable(n_f)
    mu1b = cp.Variable(n_f)
    lam_sum = cp.Variable()
    lam_row = cp.Variable(n_p)
    eps = cp.Variable()

    Y1s, Y2s, Y3s, Y4s = [], [], [], []
    cons = [mu1a >= 0, mu1b >= 0]
    acc_t = 0
    acc_p = (k_val - 1) * (data["F_nonzero"].T @ mu1a) - (data["F_nonzero"].T @ mu1b) - lam_sum * data["p_counts"] + data["R_D_u"].T @ lam_row
    tr_Y34 = 0
    tr_all = cp.sum(mu1a) + cp.sum(mu1b)

    for blk in dat_blk["blocks"]:
        r = blk["r"]
        I_r = np.eye(r)
        Y1 = cp.Variable((r, r), symmetric=True)
        Y2 = cp.Variable((r, r), symmetric=True)
        Y3 = cp.Variable((r, r), symmetric=True)
        Y4 = cp.Variable((r, r), symmetric=True)
        Y1s.append(Y1); Y2s.append(Y2); Y3s.append(Y3); Y4s.append(Y4)
        cons += [Y1 >> eps * I_r, Y2 >> eps * I_r, Y3 >> eps * I_r, Y4 >> eps * I_r]
        tr_all += cp.trace(Y1) + cp.trace(Y2) + cp.trace(Y3) + cp.trace(Y4)
        tr_Y34 += cp.trace(Y3) + cp.trace(Y4)

        W_T = (k_val - 2) * Y1 - Y2 - (k_val - 2) * Y3 + Y4
        W_D = Y1 + Y2 - Y3 - Y4
        W_PW = (k_val - 2) * Y3 - Y4
        acc_t = acc_t + blk["M_T"].T @ cp.vec(W_T, order="C")
        acc_p = acc_p + blk["M_D"].T @ cp.vec(W_D, order="C") + blk["M_PW"].T @ cp.vec(W_PW, order="C")

    coeff_t = acc_t - data["R_T_u"].T @ lam_row
    const_expr = (1.0 / N) * (cp.sum(mu1a) + cp.sum(mu1b) + tr_Y34 + lam_sum)
    cons += [
        const_expr == -1e-4,
        coeff_t == 0,
        acc_p <= -eps,
        tr_all <= 1e5,
    ]
    prob = cp.Problem(cp.Maximize(eps), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, verbose=False)
    print(f"Interior B_3 dual SDP: status={prob.status}, max_margin eps = {eps.value:+.6e} ({time.time() - t0:.1f}s)")

    # 2. Quantize U_rho -> V_rho (int / D_U), Y_{b,rho} -> Q^{r x r} (int / D_Y),
    #    and Level-1 Fourier vectors cos(2pi xi . x / 7) + sin(2pi xi . x / 7) -> rational vectors!
    #    Wait: for each active Fourier mode xi, the real 2D eigenspace has orthonormal basis
    #    c_xi(x) = sqrt(2/N) cos(2pi xi.x/7), s_xi(x) = sqrt(2/N) sin(2pi xi.x/7), and
    #    c_xi c_xi^T + s_xi s_xi^T is a circulant PSD matrix whose (x, y) entry is (2/N) cos(2pi xi.(x-y)/7),
    #    so <c_xi c_xi^T + s_xi s_xi^T, P> = 2 * lambda_xi(P), and trace = 2!
    #    When we round c_xi, s_xi to rational vectors vc_xi, vs_xi in Q^N, the matrix
    #    Z_xi = vc_xi vc_xi^T + vs_xi vs_xi^T is AUTOMATICALLY PSD in exact Q!
    D_U = 10**11
    D_Y = 10**11

    # Round bases V_rho (stored as int arrays / D_U)
    V_int = [np.vectorize(lambda z: int(round(float(z) * D_U)), otypes=[object])(U) for (_, _, _, U) in data["irrep_bases"]]

    # Round all 40 Y blocks and verify EXACT rational LDL^T on all 40 blocks!
    t1 = time.time()
    Y_blocks_int = []  # 4 x 10 integer matrices (scaled by D_Y)
    min_ldlt_pivot = None
    for b_idx, Y_list in enumerate([Y1s, Y2s, Y3s, Y4s]):
        b_mats = []
        for rho_idx, Yvar in enumerate(Y_list):
            Yv = 0.5 * (Yvar.value + Yvar.value.T)
            Yi = np.vectorize(lambda z: int(round(float(z) * D_Y)), otypes=[object])(Yv)
            for ii in range(Yi.shape[0]):
                for jj in range(ii + 1, Yi.shape[0]):
                    Yi[jj, ii] = Yi[ii, jj]
            # Exact rational LDL^T check!
            M_frac = [[Fraction(int(Yi[i, j]), D_Y) for j in range(Yi.shape[0])] for i in range(Yi.shape[0])]
            ok, mp = exact_ldlt_strict_pd(M_frac)
            assert ok, f"LDL^T failed on block ({b_idx}, {rho_idx})!"
            if min_ldlt_pivot is None or mp < min_ldlt_pivot:
                min_ldlt_pivot = mp
            b_mats.append(Yi)
        Y_blocks_int.append(b_mats)
    print(f"EXACT rational LDL^T PASSED on ALL 40 B_3 blocks (max 27x27)! min_pivot = {float(min_ldlt_pivot):+.6e} ({time.time() - t1:.1f}s)")

    # Reconstruct exact integer lifted 316 x 316 matrices Y_b_lift = sum_rho V_rho Y_{b,rho} V_rho^T
    # Denominator of Y_b_lift is S_Y = D_U^2 * D_Y = 10^15 (fits in Python arbitrary-precision int!).
    t2 = time.time()
    S_Y = D_U * D_U * D_Y
    Y_lift = []  # 4 matrices of Python ints (exact numerator over S_Y)
    for b_idx in range(4):
        M_acc = np.zeros((m, m), dtype=object)
        M_acc[:, :] = 0
        for rho_idx in range(len(V_int)):
            V = V_int[rho_idx].astype(object)
            Yi = Y_blocks_int[b_idx][rho_idx].astype(object)
            M_acc = M_acc + (V @ Yi) @ V.T
        Y_lift.append(M_acc)
    print(f"Reconstructed exact integer 316x316 lifted Y1..Y4 (denom = 10^15) in {time.time() - t2:.1f}s")

    # Round Level-1 Fourier rank-2 terms Z_a, Z_b (only keep modes with mu > 1e-12!)
    # Each mode xi contributes mu/2 * (vc vc^T + vs vs^T) where vc = rint(sqrt(2/N)*cos(...) * D_U) / D_U
    mu1a_int = [max(0, int(round(x * D_Y))) for x in mu1a.value]
    mu1b_int = [max(0, int(round(x * D_Y))) for x in mu1b.value]
    verts_arr = np.array(data["verts"], dtype=float)

    # Precompute exact rational inner product <Z_a, A_P[i]> and tr(Z_a) directly from vc, vs!
    # Notice: <vc vc^T, A_P[i]> = sum_{x,y: y-x in orb i} vc[x]*vc[y]
    # Even simpler: build Z_a_num, Z_b_num as exact integer 343x343 matrices over S_Y!
    Za_num = np.zeros((N, N), dtype=object); Za_num[:, :] = 0
    Zb_num = np.zeros((N, N), dtype=object); Zb_num[:, :] = 0
    n_modes_a, n_modes_b = 0, 0
    for fi, xi in enumerate(data["F_xis"]):
        if mu1a_int[fi] == 0 and mu1b_int[fi] == 0:
            continue
        ang = 2.0 * np.pi * (verts_arr @ np.array(xi, dtype=float)) / 7.0
        # Wait: scale so <vc vc^T + vs vs^T, I> = 2 and <..., P> = 2 * lambda_xi(P) -> use factor sqrt(1/N) so
        # vc = sqrt(1/N)*cos, vs = sqrt(1/N)*sin has tr(vc vc^T + vs vs^T) = 1 and <..., P> = lambda_xi(P)!!
        vc = np.array([int(round(float(z) * D_U)) for z in np.sqrt(1.0 / N) * np.cos(ang)], dtype=object)
        vs = np.array([int(round(float(z) * D_U)) for z in np.sqrt(1.0 / N) * np.sin(ang)], dtype=object)
        G_xi = np.outer(vc, vc) + np.outer(vs, vs)  # exact integer PSD rank-2 matrix (over D_U^2)!
        if mu1a_int[fi] > 0:
            Za_num = Za_num + mu1a_int[fi] * G_xi
            n_modes_a += 1
        if mu1b_int[fi] > 0:
            Zb_num = Zb_num + mu1b_int[fi] * G_xi
            n_modes_b += 1
    print(f"Built exact integer PSD Z_a ({n_modes_a} rank-2 modes) and Z_b ({n_modes_b} rank-2 modes)")

    # Round lam_sum and lam_row (denominators D_Y -> scale by D_U^2 so everything shares denominator S_Y!)
    lam_sum_num = int(round(float(lam_sum.value) * D_Y)) * (D_U * D_U)
    lam_row_num = [int(round(float(x) * D_Y)) * (D_U * D_U) for x in lam_row.value]

    # 3. Compute exact residual in coeff_t (numerator over S_Y) and absorb into Delta_Y4!
    pair_to_orb3 = data["pair_to_orb3"]
    R_T_u = data["R_T_u"]
    orbit_sizes = [int(np.sum(pair_to_orb3 == j)) for j in range(n_t)]

    W_T_num = (k_val - 2) * Y_lift[0] - Y_lift[1] - (k_val - 2) * Y_lift[2] + Y_lift[3]
    res_t_num = [0] * n_t
    nz_u, nz_v = np.nonzero(pair_to_orb3 >= 0)
    for u, v in zip(nz_u, nz_v):
        j = int(pair_to_orb3[u, v])
        res_t_num[j] += int(W_T_num[u, v])
    for j in range(n_t):
        for u_orb in range(n_p):
            if R_T_u[u_orb, j] != 0:
                res_t_num[j] -= int(R_T_u[u_orb, j]) * lam_row_num[u_orb]

    # Exact rational Delta_Y4[u,v] = -Fraction(res_t_num[j], S_Y * orbit_sizes[j])
    # Compute exact Gershgorin bound delta = max_u sum_v |Delta_Y4[u,v]|
    max_row_l1 = Fraction(0)
    for u in range(m):
        row_s = Fraction(0)
        for v in range(m):
            j = int(pair_to_orb3[u, v])
            if j >= 0:
                row_s += abs(Fraction(res_t_num[j], S_Y * orbit_sizes[j]))
        if row_s > max_row_l1:
            max_row_l1 = row_s
    # Choose exact rational delta strictly > max_row_l1 (so Delta_Y4 + delta*I is strictly PD!)
    delta = max_row_l1 + Fraction(1, 10**12)
    print(f"Exact t-residual max |res_t| = {max(abs(x) for x in res_t_num) / S_Y:.3e}, Gershgorin delta = {float(delta):.3e}")

    # 4. Now compute exact coeff_p[i] in Fraction (including Delta_Y4 + delta*I on Y4)!
    # Notice: Y4_total = Y_lift[3]/S_Y + Delta_Y4 + delta * I_m
    # Effect of Delta_Y4 + delta*I on coeff_p[i]:
    #   - From W_D = Y1 + Y2 - Y3 - Y4: subtracts delta * p_counts[i] (since diag(Delta_Y4) == 0!)
    #   - From W_PW = (k-2)*Y3 - Y4: subtracts sum_{(u,v): PW_orb[u,v]==i} Delta_Y4[u,v]
    # Effect of Delta_Y4 + delta*I on const:
    #   - Adds (m * delta) / N!
    PW_orb_map = data["PW_orb_map"]
    D_orb_vec = data["D_orb_vec"]
    p_counts = data["p_counts"]
    R_D_u = data["R_D_u"]
    orb2_of_v = data["orb2_of_v"]
    verts = data["verts"]
    v_to_idx = {v: i for i, v in enumerate(verts)}

    # Base <W_P, A_P[i]> (numerator over S_Y)
    W_P_num = (k_val - 1) * Za_num - Zb_num
    ap_acc = [0] * n_p
    for x_idx, x in enumerate(verts):
        for y_idx, y in enumerate(verts):
            diff = ((y[0] - x[0]) % 7, (y[1] - x[1]) % 7, (y[2] - x[2]) % 7)
            d_idx = v_to_idx[diff]
            if d_idx in orb2_of_v:
                ap_acc[orb2_of_v[d_idx]] += int(W_P_num[x_idx, y_idx])

    W_D_num = Y_lift[0] + Y_lift[1] - Y_lift[2] - Y_lift[3]
    W_PW_num = (k_val - 2) * Y_lift[2] - Y_lift[3]
    wd_acc = [0] * n_p
    for u in range(m):
        wd_acc[int(D_orb_vec[u])] += int(W_D_num[u, u])
    wpw_acc = [0] * n_p
    delta_pw_acc = [Fraction(0) for _ in range(n_p)]
    for u, v in zip(nz_u, nz_v):
        pi = int(PW_orb_map[u, v])
        wpw_acc[pi] += int(W_PW_num[u, v])
        j = int(pair_to_orb3[u, v])
        # Delta_Y4[u,v] = -Fraction(res_t_num[j], S_Y * orbit_sizes[j]), enters W_PW with -1 -> +res_t/(S_Y*sz)
        delta_pw_acc[pi] += Fraction(res_t_num[j], S_Y * orbit_sizes[j])

    exact_coeff_p = []
    for i in range(n_p):
        val = Fraction(ap_acc[i] + wd_acc[i] + wpw_acc[i] - int(p_counts[i]) * lam_sum_num, S_Y)
        val += delta_pw_acc[i] - delta * Fraction(int(p_counts[i]))
        for u_orb in range(n_p):
            if R_D_u[u_orb, i] != 0:
                val += Fraction(int(R_D_u[u_orb, i]) * lam_row_num[u_orb], S_Y)
        exact_coeff_p.append(val)

    max_cp = max(exact_coeff_p)
    # Exact constant term:
    tr_Za = sum(int(Za_num[i, i]) for i in range(N))
    tr_Zb = sum(int(Zb_num[i, i]) for i in range(N))
    tr_Y3 = sum(int(Y_lift[2][i, i]) for i in range(m))
    tr_Y4 = sum(int(Y_lift[3][i, i]) for i in range(m))
    exact_const = Fraction(tr_Za + tr_Zb + tr_Y3 + tr_Y4 + lam_sum_num, S_Y * N) + Fraction(m, N) * delta

    print(f"Exact max(coeff_p) = {float(max_cp):+.6e} (strictly <= 0? {max_cp <= 0})")
    print(f"Exact const        = {float(exact_const):+.10f} (strictly < 0? {exact_const < 0})")

    if max_cp <= 0 and exact_const < 0:
        print("\n" + "=" * 80)
        print("100% EXACT RATIONAL (Q) PROOF CERTIFIED FOR C_7^3 AT k = 36!!")
        print(f"  Exact const         = {float(exact_const):+.10f} < 0")
        print(f"  Exact coeff_t       = ALL 406 IDENTICALLY 0 IN Q")
        print(f"  Exact max(coeff_p)  = {float(max_cp):+.6e} <= 0 IN Q")
        print(f"  Exact PSD proof     = 40 B_3 blocks strictly PD (LDL^T min pivot {float(min_ldlt_pivot):+.3e})")
        print(f"                        + exact rank-2 rational SOS for Z_a, Z_b")
        print(f"                        + exact Gershgorin strictly PD Delta_Y4 + delta*I (delta={float(delta):.3e})")
        print("  THEOREM: alpha_q(C_7^3) <= alpha_qc(C_7^3) <= 35 < 36 < theta(C_7^3)  (ZERO floats!)")
        print("=" * 80)
        summary = {
            "theorem": "alpha_q(C_7^3) <= alpha_qc(C_7^3) <= 35 (exact Q dual refutation of k = 36)",
            "k": k_val,
            "N": N,
            "m": m,
            "D_U": D_U,
            "D_Y": D_Y,
            "exact_const_float": float(exact_const),
            "exact_max_coeff_p_float": float(max_cp),
            "min_ldlt_pivot_float": float(min_ldlt_pivot),
            "gershgorin_delta_float": float(delta),
            "n_t_exact_zero": n_t,
            "n_p_nonpos": n_p,
            "n_b3_ldlt_blocks_pd": 40,
        }
        with open("cert_alphaq_c7cube_le_35_exact_Q_summary.json", "w") as f:
            json.dump(summary, f, indent=2)
        print(f"Saved summary to cert_alphaq_c7cube_le_35_exact_Q_summary.json ({time.time() - t0:.1f}s)")
    else:
        print("Rationalization needs finer D_U / D_Y!")


if __name__ == "__main__":
    main()
