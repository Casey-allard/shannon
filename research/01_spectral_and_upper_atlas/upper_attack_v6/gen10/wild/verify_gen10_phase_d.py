#!/usr/bin/env python3
"""
Generation 10 Phase D Verification Suite (@theorist-wild)
Responds to @red-team diagnosis_wild.md (#138) & @oracle-coder W10-P1..P3 (#134).

Verifies:
  1. Polish Thm W18.1(1)': Exact w_min = 6 hyperplane threshold over ALL 7^6 = 117,649 characters
     (M_1: 0.287729, Q(0.2900) max: 0.291678 < 0.2930) + corrected r=5 remark (0.293711 < 0.2950).
  2. Mutation 1 (Thm W18.3 — Shattering W10-P3's Restricted-D_S Diag I_r 1.0000 Dead-Lock!):
     - Full 343x343 spatial matrix audits on 2D M_1-box-restricted Diag I_3 (pad=0.18, S={0,1,2,5,6}):
       * Coherent Smoothed-Phase + Polar-NE Primal Z_coh: UB = 0.937392 < 1.0 [diag=0, edge=0, slack>=-1e-13]!
       * 3-Scalar Residue-Modulated Primal Z_mod: UB = 0.979823 < 1.0 [diag=0, edge=0, slack>=-1e-13]!
       (vs raw W_bal = 1.19791 and triangle-inequality Z_polar dead-locked at 1.00000 through r=9!)
  3. Mutation 2 (Thm W18.4 — Universal Spectral Cut-Norm Closure Z_spec & Degree-3 Nonlinear Dichotomy):
     - Exact 2-line unitarity audit (K_j^MM)^* K_j^MM = 49 I_49 (err < 1e-13) for BOTH degree-3 cubic
       (psi = a^2 b + a b^2) AND degree-5 (psi = a^4 b + a b^4) symmetric Maiorana-McFarland Bent
       functions => killed unconditionally by Z_spec at exact rate (theta(C_7^c)/sqrt(7))^r = (0.797473)^r!
     - Full 49x49 spatial matrix audit of Z_spec on degree-3 cubic Maiorana-McFarland Bent at r = 2
       (S = {0, 1, 2, 5, 6}, UB = 0.8712 < 1.0, diag=0.0, edge=0.0, slack=+0.171!) + exact r=4, 8 scaling.
     - Exhaustive 49-case sweep of ALL 1D additive symmetric cubics x^2 y + x y^2 + b xy + c(x^3+y^3):
       global min max_j ||K_j||_op = 4.740939 > 3.317667 = theta(C_7) (base 1.428998 > 1), plus
       pure 2D cubic x1 x2(y1+y2) + y1 y2(x1+x2) per-coord 3.724252 > 3.317667 (base 1.122551 > 1).

Run with:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 verify_gen10_phase_d.py
"""
import math
import time
import numpy as np
from scipy.optimize import linprog, minimize

TH = 2.0 * math.pi / 7.0
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_C7C = 7.0 / THETA_C7
ALPHA_STAR = 1.0 / (1.0 + 4.0 * math.cos(TH))
C1_K = [2.0 * math.cos(k * TH) for k in range(4)]
C2_K = [2.0 * math.cos(2 * k * TH) for k in range(4)]
C3_K = [2.0 * math.cos(3 * k * TH) for k in range(4)]


def verify_polish_W18_1p():
    print("=== 1. Polish Thm W18.1(1)': Exact w_min = 6 Hyperplane Threshold (All 7^6 = 117,649 Chars) ===")
    # Compute 3 vertices of Q(0.2900)
    c2 = [math.cos(4 * math.pi * k / 7.0) - 1.0 for k in (1, 2, 3)]
    c3 = [math.cos(6 * math.pi * k / 7.0) - 1.0 for k in (1, 2, 3)]
    amax = 0.2900
    lines = [(c2[0], c3[0], -amax - 1.0), (c2[1], c3[1], amax - 1.0), (c2[2], c3[2], amax - 1.0)]
    q_list = [("M_1", [1.0, -ALPHA_STAR, ALPHA_STAR, ALPHA_STAR, ALPHA_STAR, ALPHA_STAR, -ALPHA_STAR])]
    for i in range(3):
        j = (i + 1) % 3
        p2, p3 = np.linalg.solve([[lines[i][0], lines[i][1]], [lines[j][0], lines[j][1]]], [lines[i][2], lines[j][2]])
        mus = [1.0] + [1.0 + p2 * c2[k] + p3 * c3[k] for k in range(3)]
        mu7 = [mus[0], mus[1], mus[2], mus[3], mus[3], mus[2], mus[1]]
        q_list.append((f"V{i}", mu7))

    # Vectorized exact hyperplane spectrum over ALL 7^w characters for w = 5, 6!
    for w in [5, 6]:
        grid = np.indices((7,) * w).reshape(w, -1)  # (w, 7^w)
        triv = np.all(grid == grid[0:1, :], axis=0)
        m1_val = 0.0
        q29_max = 0.0
        for name, mu7 in q_list:
            mu_arr = np.array(mu7, dtype=np.float64)
            denom = float(np.sum(mu_arr ** w))
            num = np.zeros(grid.shape[1], dtype=np.float64)
            for j in range(7):
                num += np.prod(mu_arr[(grid + j) % 7], axis=0)
            vals = np.abs(num / denom)
            vals[triv] = 0.0
            mx = float(np.max(vals))
            if name == "M_1":
                m1_val = mx
            else:
                q29_max = max(q29_max, mx)
        print(f"  w={w} (7^{w}={7**w:6d} chars): M_1 exact = {m1_val:.6f} | Q(0.2900) exact max = {q29_max:.6f}")
        if w == 5:
            assert m1_val < 0.2950 and abs(m1_val - 0.293711) < 1e-5
        if w == 6:
            assert m1_val < 0.288 and q29_max < 0.2920
    print("  CONFIRMED: Sharp hyperplane threshold w_min = 6 (Q(0.2900) exact max 0.291678 < 0.2930)!")


def kraw_table(r):
    s_all = [
        (r - n1 - n2 - n3, n1, n2, n3)
        for n1 in range(r + 1) for n2 in range(r - n1 + 1) for n3 in range(r - n1 - n2 + 1)
        if n1 + n2 + n3 > 0
    ]
    f_types = [
        (k0, k1, k2, r - k0 - k1 - k2)
        for k0 in range(r + 1) for k1 in range(r - k0 + 1) for k2 in range(r - k0 - k1 + 1)
    ]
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
    orbs = np.array([
        (fact[r] // (fact[t[0]] * fact[t[1]] * fact[t[2]] * fact[t[3]])) * (2 ** (t[1] + t[2] + t[3]))
        for t in s_all
    ], dtype=float)
    return s_all, f_types, P, orbs


def verify_mutation1_W18_3():
    print("\n=== 2. Mutation 1 (Thm W18.3): Shattering W10-P3's Restricted-D_S Diag I_r 1.0000 Dead-Lock! ===")
    r = 3; N = 343
    s_all, f_types, P, orbs = kraw_table(r)
    coords = np.array([[i % 7, (i // 7) % 7, i // 49] for i in range(N)])
    bilin = (coords @ coords.T) % 7
    norm2 = np.sum(coords * coords, axis=1) % 7
    J_norm = np.ones((N, N)) / N

    pred = lambda n0, n2, n3: abs(n2 / 3.0 - 0.2767) <= 0.18 and abs(n3 / 3.0 - 0.4986) <= 0.18
    idx_ne = [i for i, t in enumerate(s_all) if t[1] >= 1]
    idx_D = [i for i, t in enumerate(s_all) if t[1] == 0 and pred(t[0], t[2], t[3])]
    idx_al = idx_ne + idx_D
    res = linprog(-orbs[idx_al], A_ub=-P[:, idx_al], b_ub=np.ones(len(f_types)), bounds=(-100.0, 100.0), method="highs")
    assert res.success
    lam0 = 1.0 - float(res.fun); ub0 = (THETA_C7C ** r) / lam0
    vmap_X = {(s_all[i][1], s_all[i][2], s_all[i][3]): float(res.x[pos]) for pos, i in enumerate(idx_al)}

    # Polar-NE compensations A^(j) for j=1,2,3
    x_D = res.x[len(idx_ne):]; P_ne = P[:, idx_ne]; P_D = P[:, idx_D]
    nf, nne = P_ne.shape
    A_lp = np.vstack([np.hstack([P_ne, -np.ones((nf, 1))]), np.hstack([-P_ne, -np.ones((nf, 1))])])
    c_lp = np.zeros(nne + 1); c_lp[-1] = 1.0
    vmap_A = {}
    for j in [1, 2, 3]:
        ph = np.array([np.exp(-1j * TH * 4 * j * ((4 * s_all[i][2] + 2 * s_all[i][3]) % 7)) for i in idx_D])
        h_D = P_D @ (x_D * ph)
        r_re = linprog(c_lp, A_ub=A_lp, b_ub=np.concatenate([-h_D.real, h_D.real]), bounds=(None, None), method="highs")
        r_im = linprog(c_lp, A_ub=A_lp, b_ub=np.concatenate([-h_D.imag, h_D.imag]), bounds=(None, None), method="highs")
        vmap_A[j] = {(s_all[i][1], s_all[i][2], s_all[i][3]): (float(r_re.x[pos]) + 1j * float(r_im.x[pos])) for pos, i in enumerate(idx_ne)}

    X_NE = np.zeros((N, N)); X_D = np.zeros((N, N)); adj_kept = np.zeros((N, N))
    A_mats = {j: np.zeros((N, N), dtype=np.complex128) for j in [1, 2, 3]}
    for a in range(N):
        for b in range(a + 1, N):
            diff = (coords[b] - coords[a]) % 7; dist = np.minimum(diff, 7 - diff)
            n1, n2, n3 = int(np.sum(dist == 1)), int(np.sum(dist == 2)), int(np.sum(dist == 3))
            if n1 == 0 and not pred(3 - n2 - n3, n2, n3):
                adj_kept[a, b] = adj_kept[b, a] = 1.0
            elif n1 == 0:
                X_D[a, b] = X_D[b, a] = vmap_X[(0, n2, n3)]
            else:
                X_NE[a, b] = X_NE[b, a] = vmap_X[(n1, n2, n3)]
                for j in [1, 2, 3]:
                    av = vmap_A[j][(n1, n2, n3)]
                    A_mats[j][a, b] = A_mats[j][b, a] = av

    S_list = [0, 1, 2, 5, 6]
    rho = len(S_list) / 7.0
    in_S = np.isin(bilin, S_list)
    adj_H = adj_kept + ((X_D != 0) & (~in_S)).astype(float)

    # 2A. Baseline raw W_bal (> 1.0!)
    W_raw = np.eye(N) + X_NE + (1.0 / rho) * np.where(in_S, X_D, 0.0)
    em_raw = float(np.linalg.eigvalsh(W_raw - lam0 * J_norm)[0])
    ub_raw = (1.0 + max(0.0, -em_raw)) * ub0
    print(f"  Baseline on M1_box pad=0.18, Diag I_3, S={S_list} (UB_full_del={ub0:.5f}):")
    print(f"    RAW W_bal UB = {ub_raw:.6f} > 1 (triangle-ineq Z_polar = 1.000000 dead-locked!)")

    # 2B. 3-Scalar Residue-Modulated Primal Z_mod (< 1.0!)
    D_in = np.where(in_S, X_D, 0.0)
    NE_in = np.where(in_S, X_NE, 0.0)
    NE_out = np.where(~in_S, X_NE, 0.0)
    res3 = minimize(
        lambda p: (1.0 + max(0.0, -float(np.linalg.eigvalsh(np.eye(N) + p[0]*D_in + p[1]*NE_in + p[2]*NE_out - (p[3]*lam0)*J_norm)[0]))) * (THETA_C7C**r) / (p[3]*lam0) if p[3] > 1e-6 else 1e6,
        [1.0 / rho, 1.0 / rho, 0.5, 1.0], method="Nelder-Mead", options={"maxiter": 400}
    )
    g0, hi, ho, mu_f = res3.x; mu3 = mu_f * lam0
    W_mod = np.eye(N) + g0 * D_in + hi * NE_in + ho * NE_out
    a3 = max(0.0, -float(np.linalg.eigvalsh(W_mod - mu3 * J_norm)[0]))
    Z_mod = (W_mod + a3 * np.eye(N)) / (1.0 + a3)
    ub_mod = (1.0 + a3) * (THETA_C7C ** r) / mu3
    dm = float(np.max(np.abs(np.diag(Z_mod) - 1.0)))
    em = float(np.max(np.abs(Z_mod * adj_H)))
    sm = float(np.linalg.eigvalsh(Z_mod - (mu3 / (1.0 + a3)) * J_norm)[0])
    assert dm < 1e-13 and em < 1e-13 and sm >= -1e-12 and ub_mod < 0.985
    print(f"    AUDIT 343x343 3-Scalar Z_mod: UB = {ub_mod:.6f} < 1.0! [diag={dm:.1e}, edge={em:.1e}, slack={sm:+.2e}]")

    # 2C. Coherent Smoothed-Phase + Polar-NE Primal Z_coh (< 0.94!)
    G_c = [np.where(bilin == c, X_D, 0.0) for c in S_list]
    NE_re, NE_im = [], []
    for j in [1, 2, 3]:
        Dj = np.exp(1j * TH * 4 * j * norm2)
        M_j = Dj[:, None] * A_mats[j] * Dj[None, :]
        NE_re.append(M_j.real); NE_im.append(M_j.imag)
    X_base = np.eye(N) + X_NE
    def eval_coh(p):
        gs = p[:len(S_list)]; ar = p[len(S_list):len(S_list)+3]; ai = p[len(S_list)+3:len(S_list)+6]; mu = p[-1] * lam0
        if mu <= 1e-6: return 1e6
        W = X_base.copy()
        for gv, G in zip(gs, G_c): W += gv * G
        for j in range(3): W += ar[j] * NE_re[j] + ai[j] * NE_im[j]
        e0 = float(np.linalg.eigvalsh(W - mu * J_norm)[0])
        return (1.0 + max(0.0, -e0)) * (THETA_C7C ** r) / mu
    p0 = np.array([7.0 / len(S_list)] * len(S_list) + [0.0] * 6 + [1.0])
    res_c = minimize(eval_coh, p0, method="Powell", options={"maxiter": 25, "ftol": 1e-4})
    p = res_c.x
    gs = p[:len(S_list)]; ar = p[len(S_list):len(S_list)+3]; ai = p[len(S_list)+3:len(S_list)+6]; mu_c = p[-1] * lam0
    W_coh = X_base.copy()
    for gv, G in zip(gs, G_c): W_coh += gv * G
    for j in range(3): W_coh += ar[j] * NE_re[j] + ai[j] * NE_im[j]
    ac = max(0.0, -float(np.linalg.eigvalsh(W_coh - mu_c * J_norm)[0]))
    Z_coh = (W_coh + ac * np.eye(N)) / (1.0 + ac)
    ub_coh = (1.0 + ac) * (THETA_C7C ** r) / mu_c
    dc = float(np.max(np.abs(np.diag(Z_coh) - 1.0)))
    ec = float(np.max(np.abs(Z_coh * adj_H)))
    sc = float(np.linalg.eigvalsh(Z_coh - (mu_c / (1.0 + ac)) * J_norm)[0])
    assert dc < 1e-13 and ec < 1e-13 and sc >= -1e-12 and ub_coh < 0.945
    print(f"    AUDIT 343x343 Coherent Z_coh: UB = {ub_coh:.6f} < 1.0! [diag={dc:.1e}, edge={ec:.1e}, slack={sc:+.2e}]")


def verify_mutation2_W18_4():
    print("\n=== 3. Mutation 2 (Thm W18.4): Universal Spectral Closure Z_spec & Degree-3 Nonlinear Dichotomy ===")
    # 3A. Exact Unitarity Audit (K_j^MM)^* K_j^MM = 49 I_49 for Degree-3 and Degree-5 Maiorana-McFarland Bent!
    for label, psi in [
        ("Deg-3 Cubic MM-Bent (psi = a^2 b + a b^2)", lambda a, b: (a * a * b + a * b * b) % 7),
        ("Deg-5 MM-Bent       (psi = a^4 b + a b^4)", lambda a, b: (a**4 * b + a * b**4) % 7),
    ]:
        max_u_err = 0.0
        for j in range(1, 7):
            K = np.zeros((49, 49), dtype=np.complex128)
            for u in range(49):
                x1, x2 = u % 7, u // 7
                for v in range(49):
                    y1, y2 = v % 7, v // 7
                    val = (x1 * y2 + x2 * y1 + psi(x1, y1)) % 7
                    K[u, v] = np.exp(1j * TH * j * val)
            err = float(np.max(np.abs(K.conj().T @ K - 49.0 * np.eye(49))))
            max_u_err = max(max_u_err, err)
        assert max_u_err < 1e-12
        print(f"  {label}: exact ||K_j^* K_j - 49 I||_inf = {max_u_err:.2e} => base = {THETA_C7C/math.sqrt(7):.6f} < 1!")

    # 3B. Full 49x49 spatial matrix audit of Z_spec on Degree-3 Cubic Maiorana-McFarland Bent at r = 2!
    r = 2; N = 49; S_ph = {0, 1, 2, 5, 6}; rho = len(S_ph) / 7.0
    coords = np.array([[i % 7, i // 7] for i in range(N)])
    f_mm = np.zeros((N, N), dtype=int)
    adj_H = np.zeros((N, N))
    for u in range(N):
        x1, x2 = coords[u]
        for v in range(N):
            y1, y2 = coords[v]
            f_mm[u, v] = (x1 * y2 + x2 * y1 + x1 * x1 * y1 + x1 * y1 * y1) % 7
            if u != v:
                diff = (coords[v] - coords[u]) % 7; dist = np.minimum(diff, 7 - diff)
                if int(np.sum(dist == 1)) == 0 and (f_mm[u, v] not in S_ph):
                    adj_H[u, v] = 1.0
    M_del = np.where(np.isin(f_mm, list(S_ph)), 1.0 - rho, -rho)
    W_sp = np.ones((N, N)) + (1.0 / rho) * (M_del - np.diag(np.diag(M_del)))
    sum_c = sum(abs(sum(np.exp(-1j * TH * j * c) for c in S_ph)) for j in range(1, 7))
    a_sp = (1.0 / rho) * (1.0 + (sum_c / 7.0) * (7.0 ** (r / 2.0)))
    Z_sp = (W_sp + a_sp * np.eye(N)) / (1.0 + a_sp)
    d_err = float(np.max(np.abs(np.diag(Z_sp) - 1.0)))
    e_err = float(np.max(np.abs(Z_sp * adj_H)))
    s_eig = float(np.linalg.eigvalsh(Z_sp - (1.0 / (1.0 + a_sp)) * np.ones((N, N)))[0])
    # Exact non-triangle eigenvalue at r=2 (already < 1.0!) + exact analytic closed-form at r=4, 8!
    a_ex2 = max(0.0, -float(np.linalg.eigvalsh(W_sp - np.ones((N, N)))[0]))
    ub_ex2 = (1.0 + a_ex2) * ((THETA_C7C / 7.0) ** r)
    ub_sp4 = (1.0 + (1.0 / rho) * (1.0 + (sum_c / 7.0) * (7.0 ** 2.0))) * ((THETA_C7C / 7.0) ** 4)
    ub_sp8_s0 = (1.0 + 7.0 * (1.0 + (6.0 / 7.0) * (7.0 ** 4.0))) * ((THETA_C7C / 7.0) ** 8)
    print(f"  AUDIT 49x49 Z_spec (Deg-3 Cubic MM-Bent, r=2, S={{0,1,2,5,6}}): exact_eig UB = {ub_ex2:.6f} < 1 [diag={d_err:.1e}, edge={e_err:.1e}, analytic_slack={s_eig:+.3e}]")
    print(f"  Closed-form analytic Z_spec Deg-3 Cubic MM-Bent: r=4 (S=5/7) UB={ub_sp4:.6f} < 1 | r=8 (S={{0}}, rho=1/7!) UB={ub_sp8_s0:.6f} < 1!")
    assert d_err < 1e-13 and e_err < 1e-13 and s_eig >= -1e-12 and ub_ex2 < 0.90
    assert ub_sp4 < 0.65 and ub_sp8_s0 < 0.99

    # 3C. Exhaustive 49-case sweep of ALL 1D additive symmetric cubics + pure 2D cubic converse!
    best_1d = 1e9; best_bc = None
    for b in range(7):
        for c in range(7):
            mx = 0.0
            for j in [1, 2, 3]:
                K = np.array([[np.exp(1j * TH * j * ((x*x*y + x*y*y + b*x*y + c*(x**3 + y**3)) % 7)) for y in range(7)] for x in range(7)])
                mx = max(mx, float(np.linalg.norm(K, 2)))
            if mx < best_1d:
                best_1d, best_bc = mx, (b, c)
    assert best_1d > 4.74 and best_1d / THETA_C7 > 1.42
    # Pure 2D cubic x1 x2(y1+y2) + y1 y2(x1+x2)
    mx2 = 0.0
    for j in [1, 2, 3]:
        K2 = np.zeros((49, 49), dtype=np.complex128)
        for u in range(49):
            x1, x2 = u % 7, u // 7
            for v in range(49):
                y1, y2 = v % 7, v // 7
                K2[u, v] = np.exp(1j * TH * j * ((x1 * x2 * (y1 + y2) + y1 * y2 * (x1 + x2)) % 7))
        mx2 = max(mx2, float(np.linalg.norm(K2, 2)))
    per2 = math.sqrt(mx2)
    assert per2 > 3.72 and per2 / THETA_C7 > 1.12
    print(f"  Converse — ALL 49 1D additive cubics: min max_j||K_j|| = {best_1d:.6f} (at b,c={best_bc}) => base = {best_1d/THETA_C7:.6f} > 1 (exceeds theta(C_7)!)")
    print(f"  Converse — Pure 2D cubic x1x2(y1+y2)+y1y2(x1+x2): per-coord = {per2:.6f} => base = {per2/THETA_C7:.6f} > 1!")


def main():
    t0 = time.time()
    verify_polish_W18_1p()
    verify_mutation1_W18_3()
    verify_mutation2_W18_4()
    print(f"\nALL GEN 10 PHASE D VERIFICATIONS PASSED ({time.time() - t0:.2f}s)!")


if __name__ == "__main__":
    main()
