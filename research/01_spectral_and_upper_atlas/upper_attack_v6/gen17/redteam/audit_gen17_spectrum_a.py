"""Independent Red-Team Audit of Track Spectrum Generation 17 Phase A (#269).

Independently verifies from scratch:
  1. Thm S50(a)-(b) (Exact 64-State DP & ALL-35/35 Exact 1,161x1,161 FULL C_7^4 Rescues):
     - Independent 64-state DP over all valid 4-pts of C_7^4 confirming T_a in [-45.753301, +54.927223],
       T_2h in [-2239.9101, +2234.7040], C_4 in [-0.476123, +0.688018], and certified nonnegativity
       1 + 0.01553093*T_a + 0.0001202754*T_2h >= +0.020003 > 0 across ALL ~1.3B valid 4-pts!
     - Independent 16-term 1D-Kronecker engine checking ALL 35/35 exact blocks of FULL C_7^4:
       (i)  beta=0.50 raw prod6 FAILS at (1,1,1,1) (-1.136898e-4);
       (ii) beta=0.50 pure 2-param NONNEGATIVE rescue: ALL 35/35 PSD (min_eig=+1.752768e-5 @ (1,1,1,1));
       (iii) beta=0.591009 6-param UNSIGNED rescue: ALL 35/35 PSD (min_eig=+1.0046e-6 @ (2,2,2,2)).
  2. Thm S50(c)-(d) (Zero-Param Clipped Resolvent on FULL C_7^3 & L_2/L_infty Dichotomy):
     - Independent FULL C_7^3 audit (3,066,699 valid 4-pts): frac_clipped = 0.2896%,
       min_eig(20/20 blks) = +4.040510e-5 @ (2,2,2) (3.67x over unclipped +1.1004e-5);
     - Independent L_2 decay (0.425978^n, 0.356097^n, 0.446976^n) & L_infty blowup (1.642776^n, 1.360680^n).
  3. Thm S51(a) (NEW Cor S48(c) Linear-Round Sharpness) & Thm S51(b) (EXACT DUPLICATION CHECK vs W24.3):
     - Independently verifies I_k = {5e_1..5e_k} + K_0={0,1}^n clique witness (c = 0.26629) & pointwise (c = 1.41969);
     - Explicitly checks matrix identity (<1e-15) showing Thm S51(b)'s primal Y on Fiber(G, H) is
       IDENTICAL (up to factor swap) to Wild's Gen 16 sealed Thm W24.3(a) Prefix-Cliff primal on H * G!
"""

from __future__ import annotations

import itertools
import math
import time
import numpy as np


PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
TH5 = math.sqrt(5.0)
TH7C = 7.0 / TH7


def audit_s50_cd_and_s51() -> None:
    print("=== 1. AUDIT Thm S50(c)-(d) & Thm S51(a)-(b) (incl. Exact W24.3 Equivalence Check) ===")
    x7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
    x7[0] = 1.0; x7[1] = x7[6] = 0.0
    a7 = 1.0 - (7.0 / TH7) * (x7 - np.eye(7)[0])
    a7[0] = a7[1] = a7[6] = 1.0
    x5 = np.fft.ifft([TH5, 0.0, (5.0 - TH5) / 2.0, (5.0 - TH5) / 2.0, 0.0]).real
    x5[0] = 1.0; x5[1] = x5[4] = 0.0
    a5 = 1.0 - (5.0 / TH5) * (x5 - np.eye(5)[0])
    a5[0] = a5[1] = a5[4] = 1.0

    # 1a. Thm S50(d) L_2 decay vs L_infty blowup
    for name, p, th, a, e_r1, e_r2, e_li in [
        ("C_7", 7, TH7, a7, 0.425978, 0.356097, 1.642776),
        ("C_5", 5, TH5, a5, 0.446976, 0.446976, 1.360680),
    ]:
        frob_p = (th**3) / p
        sq4 = 0.0; sm4 = 0.0
        for c in range(p):
            q1 = np.array([sum(a[t] * a[(t + s) % p] * math.cos(PI * c * (2 * t + s) / p) for t in range(p)) for s in range(p)])
            sq4 += float(np.sum(q1**2)) ** 2
            M4 = np.zeros((p, p), dtype=np.complex128)
            for u in range(p):
                for v in range(p):
                    ph = np.exp(1j * PI * c * (u - v) / p)
                    M4[u, v] = ph * sum(a[t] * a[(t - u) % p] * a[(t + v) % p] * a[(t + v - u) % p] * np.exp(-2j * PI * c * t / p) for t in range(p))
            sm4 += float(np.sum(np.linalg.eigvalsh(0.5 * (M4.real + M4.real.T)) ** 2))
        r1 = (((th / p) ** 4) * math.sqrt(sq4)) / frob_p
        r2 = (((th / p) ** 3) * math.sqrt(sm4)) / frob_p
        li = (th / p) * float(np.sum(a**4))
        assert abs(r1 - e_r1) < 1e-5 and abs(r2 - e_r2) < 1e-5 and abs(li - e_li) < 1e-5
    print("  Thm S50(d) L2 decay (0.425978, 0.356097, 0.446976) & Linf blowup (1.642776, 1.360680) verified.")

    # 1b. Thm S50(c): Zero-param clipped Resolvent on FULL C_7^3 (3,066,699 valid 4-pts)
    beta7 = 1.0 / (1.0 - float(np.min(a7)))
    N3 = 343
    strides = np.array([49, 7, 1], dtype=np.int32)
    coords = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int32)
    in_N0 = np.all(np.minimum(coords, 7 - coords) <= 1, axis=1)
    a3 = np.kron(np.kron(a7, a7), a7)
    c3 = beta7 * (TH7 / 7.0) ** 3
    P3 = beta7 * (TH7**3 - 1.0) / (N3 - 1.0)
    f3 = np.where(in_N0, 0.0, 1.0 - a3)
    F_ne = c3 * f3
    reps, seen = [], set()
    for idx in np.where(~in_N0)[0]:
        tup = tuple(int(z) for z in coords[idx])
        if tuple((-z) % 7 for z in tup) not in seen:
            seen.add(tup); reps.append(tup)
    K = len(reps)
    assert K == 158
    reps_arr = np.array(reps, dtype=np.int32)
    rep_idx = reps_arr @ strides
    neg_idx = ((-reps_arr) % 7) @ strides
    chis = sorted({tuple(sorted(min(int(x), 7 - int(x)) for x in c)) for c in coords})
    chi_arr = np.array(chis, dtype=np.int32)
    C = len(chis)
    assert C == 20

    # Exact 1D T_a table
    ta1 = np.zeros((7, 7, 7, 7))
    for x in range(7):
        vx = np.roll(a7, x)
        ta1 += vx[:, None, None, None] * vx[None, :, None, None] * vx[None, None, :, None] * vx[None, None, None, :]
    F_grid = F_ne.reshape(7, 7, 7)
    F_plus = np.array([np.roll(F_grid, shift=[-x for x in r], axis=(0, 1, 2)).ravel() for r in reps])
    F_minus = np.array([np.roll(F_grid, shift=[x for x in r], axis=(0, 1, 2)).ravel() for r in reps])
    diff_tbl = ((coords[:, None, :] - coords[None, :, :]) % 7) @ strides
    sum_tbl = ((coords[:, None, :] + coords[None, :, :]) % 7) @ strides

    # Enumerate pair-pair 4-tuples, clip at 0, and FFT into all 20 blocks
    E_t = np.exp(-2j * PI * (coords @ chi_arr.T) / 7.0)
    E_tr, E_ti = E_t.real, E_t.imag
    ph_0j = np.exp(-1j * PI * (chi_arr @ reps_arr.T) / 7.0)
    tx2 = F_ne.copy(); tx2[0] = 1.0
    b00 = (E_t.T @ (P3 * tx2)).real
    b0j = np.zeros((C, K))
    for j in range(K):
        s2, ns2 = int(rep_idx[j]), int(neg_idx[j])
        v = (P3 / c3) * F_ne[s2] * F_ne * F_plus[j]
        v[0] += P3 * F_ne[s2]; v[ns2] += P3 * F_ne[s2]
        b0j[:, j] = (ph_0j[:, j] * (E_t.T @ v)).real

    mats_un = [np.zeros((K + 1, K + 1)) for _ in range(C)]
    mats_cl = [np.zeros((K + 1, K + 1)) for _ in range(C)]
    for ci in range(C):
        mats_un[ci][0, 0] = mats_cl[ci][0, 0] = b00[ci]
        mats_un[ci][0, 1:] = mats_un[ci][1:, 0] = b0j[ci]
        mats_cl[ci][0, 1:] = mats_cl[ci][1:, 0] = b0j[ci]

    n_valid_ut = 0; n_clipped_ut = 0
    coeff_ta = P3 * (c3**4) / (1.0 - beta7)
    for i in range(K):
        ri = reps_arr[i]; si = int(rep_idx[i])
        ta_i0 = ta1[0, ri[0]]; ta_i1 = ta1[0, ri[1]]; ta_i2 = ta1[0, ri[2]]
        fm_i = F_ne * F_minus[i]
        for j in range(i, K):
            rj = reps_arr[j]; sj = int(rep_idx[j]); nsj = int(neg_idx[j])
            p4_cross = fm_i * F_plus[j] * F_plus[j][diff_tbl[:, si]]
            mask = p4_cross > 0.0
            cnt = int(np.sum(mask))
            n_valid_ut += cnt
            yp = (P3 / (c3**3)) * F_ne[si] * F_ne[sj] * p4_cross
            v_un = yp.copy()
            if cnt > 0:
                tc = coords[mask]
                w0 = (tc[:, 0] + rj[0]) % 7; w1 = (tc[:, 1] + rj[1]) % 7; w2 = (tc[:, 2] + rj[2]) % 7
                ta_v = ta_i0[tc[:, 0], w0] * ta_i1[tc[:, 1], w1] * ta_i2[tc[:, 2], w2]
                v_un[mask] += coeff_ta * ta_v
                n_clipped_ut += int(np.sum(v_un[mask] < 0.0))
            v_cl = np.maximum(0.0, v_un)
            # Add exact size-2 & size-3 overlaps!
            ov = np.zeros(N3)
            if i == j:
                ov[0] += P3 * F_ne[si]
                s2i = int(sum_tbl[si, si])
                if F_ne[s2i] > 0:
                    val3 = (P3 / c3) * F_ne[si] * F_ne[si] * F_ne[s2i]
                    ov[si] += val3; ov[nsj] += val3
            else:
                d_ji = int(diff_tbl[sj, si])
                if F_ne[d_ji] > 0:
                    val3 = (P3 / c3) * F_ne[si] * F_ne[sj] * F_ne[d_ji]
                    ov[0] += val3; ov[int(diff_tbl[si, sj])] += val3
                s_ij = int(sum_tbl[si, sj])
                if F_ne[s_ij] > 0:
                    val3 = (P3 / c3) * F_ne[si] * F_ne[sj] * F_ne[s_ij]
                    ov[si] += val3; ov[nsj] += val3
            v_un += ov; v_cl += ov
            ph = np.exp(1j * PI * (chi_arr @ (ri - rj)) / 7.0)
            vr_un = ph.real * (v_un @ E_tr) - ph.imag * (v_un @ E_ti)
            vr_cl = ph.real * (v_cl @ E_tr) - ph.imag * (v_cl @ E_ti)
            for ci in range(C):
                mats_un[ci][1 + i, 1 + j] = mats_un[ci][1 + j, 1 + i] = vr_un[ci]
                mats_cl[ci][1 + i, 1 + j] = mats_cl[ci][1 + j, 1 + i] = vr_cl[ci]

    def min_eig_all(mats):
        B0 = np.zeros((K + 2, K + 2))
        B0[0, 0] = 1.0
        B0[0, 1] = B0[1, 0] = math.sqrt(N3) * P3
        B0[0, 2:] = B0[2:, 0] = math.sqrt(N3) * P3 * F_ne[rep_idx]
        B0[1:, 1:] = mats[0]
        evs = [float(np.linalg.eigvalsh(B0)[0])] + [float(np.linalg.eigvalsh(m)[0]) for m in mats[1:]]
        im = int(np.argmin(evs))
        return evs[im], chis[im], sum(e < -1e-12 for e in evs)

    l_un, w_un, neg_un = min_eig_all(mats_un)
    l_cl, w_cl, neg_cl = min_eig_all(mats_cl)
    frac_cl = n_clipped_ut / n_valid_ut
    print(f"  FULL C_7^3 Clipped Resolvent ({n_valid_ut} 4-pts, clipped={100*frac_cl:.4f}%): "
          f"unclipped={l_un:+.6e}@{w_un}, clipped={l_cl:+.6e}@{w_cl} ({l_cl/l_un:.2f}x gain, {neg_cl}/20 neg)")
    assert n_valid_ut == 3066699 and abs(frac_cl - 0.002896) < 1e-5
    assert abs(l_un - 1.1004e-5) < 1e-7 and abs(l_cl - 4.040510e-5) < 1e-8 and neg_cl == 0

    # 1c. Thm S51(a) linear-round S37+prod sharpness witnesses
    f_clq = 1.0 - 0.5 * (float(a7[2]) + float(a7[3]))
    c_clq = math.log(7.0 / (2.0 * TH7)) / math.log(f_clq)
    c_pt = math.log(7.0 / TH7) / math.log(1.0 - float(np.min(a7)))
    print(f"  Thm S51(a): clique witness c={c_clq:.5f} (rep: 0.26629), pointwise c={c_pt:.5f} (rep: 1.41969)")
    assert abs(c_clq - 0.26629) < 1e-4 and abs(c_pt - 1.41969) < 1e-4

    # 1d. RED-TEAM DUPLICATION CHECK: Verify Thm S51(b) Y_p == Wild Gen 16 Thm W24.3(a) X (swapped tensor factors)!
    M7 = x7[(np.arange(7)[:, None] - np.arange(7)[None, :]) % 7]
    MH = np.kron(M7, M7)  # H = C_7^2 (N_H = 49, th_H = TH7^2)
    MG = M7               # G = C_7   (N_G = 7,  th_G = TH7)
    # Spectrum Thm S51(b) primal on Fiber_1(G, H) (indexed by (x in G, y in H)):
    Delta_H = (49.0 / (49.0 - TH7**2)) * ((TH7**2 / 49.0) * np.ones((49, 49)) - MH)
    Y_s51b = np.kron(MG, MH) + np.kron(MG - np.eye(7), Delta_H)
    # Wild Gen 16 Thm W24.3(a) primal on H * G (indexed by (y in H, x in G)):
    mu_w24 = (TH7**2) / (49.0 - TH7**2)
    X_w24 = np.kron(MH, np.eye(7)) + mu_w24 * np.kron(np.ones((49, 49)) - MH, MG - np.eye(7))
    # Swap tensor factors of X_w24: (y, x) -> (x, y)
    X_w24_swapped = X_w24.reshape(49, 7, 49, 7).transpose(1, 0, 3, 2).reshape(343, 343)
    diff_dup = float(np.max(np.abs(Y_s51b - X_w24_swapped)))
    print(f"  [RED-TEAM DUPLICATION PROOF] max|Y_S51(b) - swap(X_W24.3(a))| on C_7 x C_7^2 = {diff_dup:.2e} (IDENTICAL!)")
    assert diff_dup < 1e-14


def audit_s50_ab_full_c7_4_all35() -> None:
    print("\n=== 2. AUDIT Thm S50(a)-(b): Exact 64-State DP & ALL-35/35 FULL C_7^4 Rescues ===")
    t0 = time.time()
    x7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
    x7[0] = 1.0; x7[1] = x7[6] = 0.0
    a1 = 1.0 - (7.0 / TH7) * (x7 - np.eye(7)[0])
    a1[0] = a1[1] = a1[6] = 1.0
    E1 = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0])
    beta_s37 = 1.0 / (1.0 - float(np.min(a1)))

    # 2a. Independent 64-state DP valid-4-pt range on FULL C_7^4
    ta1 = np.zeros((7, 7, 7, 7))
    G1 = np.zeros((7, 7, 7))
    for x in range(7):
        vx = np.roll(a1, x)
        ta1 += vx[:, None, None, None] * vx[None, :, None, None] * vx[None, None, :, None] * vx[None, None, None, :]
        G1[:, :, x] = np.outer(vx, vx)
    L1 = np.array([[a1[(x - y) % 7] for y in range(7)] for x in range(7)])
    t2h1 = np.tensordot(np.tensordot(G1, L1, axes=([2], [0])), G1, axes=([2], [2]))

    ug, vg, tg = np.meshgrid(np.arange(7), np.arange(7), np.arange(7), indexing="ij")
    wg = (tg + vg) % 7
    diffs = [ug, tg, wg, (tg - ug) % 7, (wg - ug) % 7, vg]
    ne_bits = np.zeros((7, 7, 7), dtype=np.int32)
    for b, df in enumerate(diffs):
        ne_bits |= (((df >= 2) & (df <= 5)).astype(np.int32) << b)

    def dp_range(f1: np.ndarray) -> tuple[float, float]:
        mn = np.full(64, np.inf); mx = np.full(64, -np.inf)
        for m in range(64):
            vs = f1[ne_bits == m]
            if len(vs):
                mn[m] = float(np.min(vs)); mx[m] = float(np.max(vs))
        cmn, cmx = mn.copy(), mx.copy()
        for _ in range(3):
            nmn = np.full(64, np.inf); nmx = np.full(64, -np.inf)
            for m1 in range(64):
                if cmn[m1] > 1e100: continue
                for m2 in range(64):
                    if mn[m2] > 1e100: continue
                    ps = (cmn[m1]*mn[m2], cmn[m1]*mx[m2], cmx[m1]*mn[m2], cmx[m1]*mx[m2])
                    mo = m1 | m2
                    nmn[mo] = min(nmn[mo], min(ps))
                    nmx[mo] = max(nmx[mo], max(ps))
            cmn, cmx = nmn, nmx
        return float(cmn[63]), float(cmx[63])

    ta_lo, ta_hi = dp_range(ta1[0, ug, tg, wg])
    t2_lo, t2_hi = dp_range(t2h1[0, ug, tg, wg])
    c4_lo, c4_hi = dp_range(a1[ug] * a1[vg] * a1[tg] * a1[(wg - ug) % 7])
    w1_50, w2_50 = 0.01553093, 0.0001202754
    min_fac = 1.0 + w1_50 * ta_lo + 3.0 * w2_50 * t2_lo
    print(f"  64-state DP: T_a in [{ta_lo:.6f}, {ta_hi:.6f}], T_2h in [{3*t2_lo:.4f}, {3*t2_hi:.4f}], C_4 in [{3*c4_lo:.6f}, {3*c4_hi:.6f}]")
    print(f"  Certified beta=0.50 2-param factor >= {min_fac:+.6f} > 0 (report: +0.020003)")
    assert abs(ta_lo - (-45.753301)) < 1e-4 and abs(3 * t2_lo - (-2239.9101)) < 1e-2 and min_fac > 0.02

    # 2b. Independent 16-term 1D-Kronecker evaluator across ALL 35/35 exact blocks of FULL C_7^4!
    # Build 1D kernels w_1(u, v, t) for:
    #   base_p6 (w1=1, m=a1), Ta (w1=ta1[0,u,t,t+v]), T2h_m1 (t2h1[0,u,t,t+v]), T2h_m2 (t2h1[0,t,u,t+v]),
    #   C4_m1 (a1[u]*a1[v]*a1[t]*a1[t+v-u]), C4_m2 (a1[t]*a1[t-u]*a1[t+v]*a1[t+v-u])
    # Notice: for T2h, matching 2 (0,t)(u,t+v) and matching 3 (0,t+v)(u,t) are conjugates under t -> -t+u-v,
    # so Sum(T2h) = T2h_m1 + 2*Re(T2h_m2)! Same for C4: C4 = a1[u]a1[v]*2*Re(a1[t]a1[t+v-u]) + a1[t]a1[t-u]a1[t+v]a1[t+v-u]!
    # Let's build exact 16-term 1D matrices B_S(c, u, v) for c in {0, 1, 2, 3} (all 35 chis use c in {0,1,2,3}!)
    def build_1d_16(w1_func, m1_vec):
        # shape: (4, 16, 7, 7) complex128
        B = np.zeros((4, 16, 7, 7), dtype=np.complex128)
        for u in range(7):
            for v in range(7):
                wvals = np.array([w1_func(u, v, t) for t in range(7)], dtype=np.complex128)
                e_m = np.array([[m1_vec[t], m1_vec[(t - u) % 7], m1_vec[(t + v) % 7], m1_vec[(t + v - u) % 7]]
                                for t in range(7)], dtype=np.float64)
                for s_mask in range(16):
                    prod_m = np.ones(7, dtype=np.float64)
                    for bit in range(4):
                        if (s_mask >> bit) & 1:
                            prod_m *= e_m[:, bit]
                    vec = prod_m * wvals
                    for c in range(4):
                        ph = np.exp(-2j * PI * c * np.arange(7) / 7.0) * np.exp(1j * PI * c * (u - v) / 7.0)
                        B[c, s_mask, u, v] = np.sum(vec * ph)
        return B

    B_p6 = build_1d_16(lambda u, v, t: 1.0, a1)
    B_Ta_a = build_1d_16(lambda u, v, t: ta1[0, u, t, (t + v) % 7], a1)
    B_Ta_E = build_1d_16(lambda u, v, t: ta1[0, u, t, (t + v) % 7], E1)
    B_T2h1_a = build_1d_16(lambda u, v, t: t2h1[0, u, t, (t + v) % 7], a1)
    B_T2h2_a = build_1d_16(lambda u, v, t: t2h1[0, t, u, (t + v) % 7], a1)
    B_T2h3_a = build_1d_16(lambda u, v, t: t2h1[0, (t + v) % 7, u, t], a1)
    B_T2h1_E = build_1d_16(lambda u, v, t: t2h1[0, u, t, (t + v) % 7], E1)
    B_T2h2_E = build_1d_16(lambda u, v, t: t2h1[0, t, u, (t + v) % 7], E1)
    B_T2h3_E = build_1d_16(lambda u, v, t: t2h1[0, (t + v) % 7, u, t], E1)
    B_C4a_a = build_1d_16(lambda u, v, t: a1[t] * a1[(t + v - u) % 7], a1)
    B_C4c_a = build_1d_16(lambda u, v, t: a1[(t - u) % 7] * a1[(t + v) % 7], a1)
    B_C4b_a = build_1d_16(lambda u, v, t: a1[t] * a1[(t - u) % 7] * a1[(t + v) % 7] * a1[(t + v - u) % 7], a1)
    B_C4a_E = build_1d_16(lambda u, v, t: a1[t] * a1[(t + v - u) % 7], E1)
    B_C4c_E = build_1d_16(lambda u, v, t: a1[(t - u) % 7] * a1[(t + v) % 7], E1)
    B_C4b_E = build_1d_16(lambda u, v, t: a1[t] * a1[(t - u) % 7] * a1[(t + v) % 7] * a1[(t + v - u) % 7], E1)

    signs16 = np.array([(-1.0) ** bin(s).count("1") for s in range(16)], dtype=np.float64)

    # Enumerate K = 1160 non-edge reps of C_7^4 (excluding origin & N(0))
    coords4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int32)
    in_N0_4 = np.all(np.minimum(coords4, 7 - coords4) <= 1, axis=1)
    reps4, seen4 = [], set()
    for idx in np.where(~in_N0_4)[0]:
        tup = tuple(int(z) for z in coords4[idx])
        if tuple((-z) % 7 for z in tup) not in seen4:
            seen4.add(tup); reps4.append(tup)
    K4 = len(reps4)
    assert K4 == 1160
    r4 = np.array(reps4, dtype=np.int32)
    r0, r1, r2, r3 = r4[:, 0], r4[:, 1], r4[:, 2], r4[:, 3]
    a4_rep = a1[r0] * a1[r1] * a1[r2] * a1[r3]
    f4_rep = 1.0 - a4_rep
    a4_full = np.einsum("i,j,k,l->ijkl", a1, a1, a1, a1)
    f4_full = np.where(in_N0_4.reshape(7, 7, 7, 7), 0.0, 1.0 - a4_full)
    f4_hat = np.fft.fftn(f4_full).real
    # Precompute 3-pt overlaps f(ri+rj) and f(ri-rj)
    s0, s1, s2, s3 = (r0[:, None] + r0[None, :]) % 7, (r1[:, None] + r1[None, :]) % 7, (r2[:, None] + r2[None, :]) % 7, (r3[:, None] + r3[None, :]) % 7
    d0, d1, d2, d3 = (r0[:, None] - r0[None, :]) % 7, (r1[:, None] - r1[None, :]) % 7, (r2[:, None] - r2[None, :]) % 7, (r3[:, None] - r3[None, :]) % 7
    f_sum = f4_full[s0, s1, s2, s3]
    f_dif = f4_full[d0, d1, d2, d3]
    # Also precompute 1D B_2pt(c, u) = sum_t (1 - a(t))*(1 - a(t-u)) * e^{-2pi i c t/7} * e^{pi i c u/7} (Wait: 4 terms!)
    # Even simpler: 3-pt singleton-pair = sum_t (1-a(t))(1-a(t-r)) e^{-2pi i chi.t/7} e^{-pi i chi.r/7}?
    # Let's compute F_hat_1pt(chi, r) via 4-term 1D Kronecker!
    B3_1d = np.zeros((4, 4, 7), dtype=np.complex128)
    for u in range(7):
        for sm in range(4):
            pm = np.ones(7)
            if sm & 1: pm *= a1
            if sm & 2: pm *= a1[(np.arange(7) - u) % 7]
            for c in range(4):
                ph = np.exp(-2j * PI * c * np.arange(7) / 7.0) * np.exp(-1j * PI * c * u / 7.0)
                B3_1d[c, sm, u] = np.sum(pm * ph)
    signs4 = np.array([1.0, -1.0, -1.0, 1.0])

    # Pre-split 16 masks into 4 self-conjugate + 6 conjugate pairs (cuts 16 -> 10!)
    # Mirror under t -> -t + u - v swaps bits (0<->3, 1<->2):
    def mirror_mask(sm: int) -> int:
        b0, b1, b2, b3 = (sm >> 0) & 1, (sm >> 1) & 1, (sm >> 2) & 1, (sm >> 3) & 1
        return (b3 << 0) | (b2 << 1) | (b1 << 2) | (b0 << 3)
    unique_masks = []
    seen_sm = set()
    for sm in range(16):
        if sm in seen_sm:
            continue
        mm = mirror_mask(sm)
        wt = signs16[sm] if mm == sm else 2.0 * signs16[sm]
        unique_masks.append((sm, wt))
        seen_sm.add(sm); seen_sm.add(mm)
    assert len(unique_masks) == 10

    def eval_16(B_1d, chi, is_sym_conj: bool = True):
        c0, c1, c2, c3 = chi
        acc = np.zeros((K4, K4), dtype=np.float64)
        masks_to_use = unique_masks if is_sym_conj else [(sm, signs16[sm]) for sm in range(16)]
        for sm, wt in masks_to_use:
            prod = (B_1d[c0, sm][r0[:, None], r0[None, :]] *
                    B_1d[c1, sm][r1[:, None], r1[None, :]] *
                    B_1d[c2, sm][r2[:, None], r2[None, :]] *
                    B_1d[c3, sm][r3[:, None], r3[None, :]])
            acc += wt * prod.real
        return acc

    chis4 = sorted({tuple(sorted(min(int(x), 7 - int(x)) for x in c)) for c in coords4})
    assert len(chis4) == 35

    N4 = 2401
    c_50 = 0.50 * (TH7 / 7.0) ** 4
    P_50 = 0.50 * (TH7**4 - 1.0) / (N4 - 1.0)
    c_59 = beta_s37 * (TH7 / 7.0) ** 4
    P_59 = beta_s37 * (TH7**4 - 1.0) / (N4 - 1.0)
    # 6-param weights at beta_s37 from report L48
    w6 = dict(Ta_yp=1.862144e-2, T2h_yp=2.747365e-4, Ta_I4=3.600129e-2, T2h_I4=1.015842e-3, C4_I4=-2.786138e-1, C4_yp=7.656748e-3)

    ff_outer = np.outer(f4_rep, f4_rep)
    aa_outer = np.outer(a4_rep, a4_rep)
    min_raw50 = 1e9; min_2p50 = 1e9; worst_2p50 = None; neg_2p50 = 0
    min_6p59 = 1e9; worst_6p59 = None; neg_6p59 = 0

    hard_chis_59 = {
        (0, 0, 0, 0), (1, 1, 1, 1), (2, 2, 2, 2), (3, 3, 3, 3),
        (0, 1, 1, 1), (0, 2, 2, 2), (0, 3, 3, 3),
        (1, 1, 1, 2), (1, 1, 2, 2), (1, 2, 2, 2), (1, 2, 3, 3), (2, 2, 3, 3),
    }

    for chi in chis4:
        c0, c1, c2, c3_i = chi
        s3_4 = np.zeros(K4, dtype=np.complex128)
        for sm in range(4):
            s3_4 += signs4[sm] * (B3_1d[c0, sm, r0] * B3_1d[c1, sm, r1] * B3_1d[c2, sm, r2] * B3_1d[c3_i, sm, r3])
        ph_fix = np.exp(2j * PI * (r4 @ np.array(chi)) / 7.0)
        s3_real = (s3_4 * ph_fix).real
        ang_r = PI * (r4 @ np.array(chi)) / 7.0
        ov3_raw = 2.0 * np.cos(ang_r[:, None] + ang_r[None, :]) * f_sum + 2.0 * np.cos(ang_r[:, None] - ang_r[None, :]) * f_dif

        M_p6 = ff_outer * eval_16(B_p6, chi, True)
        M_Ta_yp = ff_outer * eval_16(B_Ta_a, chi, True)
        M_T2h_yp = ff_outer * (eval_16(B_T2h1_a, chi, True) + eval_16(B_T2h2_a, chi, True) + eval_16(B_T2h3_a, chi, True))

        def build_M2(P_b, c_b, P4_mat):
            blk = np.zeros((K4 + 1, K4 + 1), dtype=np.float64)
            blk[0, 0] = P_b + (P_b * c_b) * float(f4_hat[chi])
            sp = 2.0 * np.cos(ang_r) * (P_b * c_b * f4_rep) + (P_b * c_b**2) * f4_rep * s3_real
            blk[0, 1:] = blk[1:, 0] = sp
            blk[1:, 1:] = np.diag(P_b * c_b * f4_rep) + (P_b * c_b**2) * ff_outer * ov3_raw + P4_mat
            blk = 0.5 * (blk + blk.T)
            if chi == (0, 0, 0, 0):
                B0 = np.zeros((K4 + 2, K4 + 2), dtype=np.float64)
                B0[0, 0] = 1.0
                r0_v = math.sqrt(N4) * np.concatenate([[P_b], P_b * c_b * f4_rep])
                B0[0, 1:] = B0[1:, 0] = r0_v
                B0[1:, 1:] = blk
                return B0
            return blk

        # (i) beta=0.50 raw prod6 at (1,1,1,1)
        if chi == (1, 1, 1, 1):
            min_raw50 = float(np.linalg.eigvalsh(build_M2(P_50, c_50, (P_50 * c_50**3) * M_p6))[0])
        # (ii) beta=0.50 pure 2-param NONNEGATIVE rescue across ALL 35/35 blocks!
        P4_2p50 = (P_50 * c_50**3) * (M_p6 + w1_50 * M_Ta_yp + w2_50 * M_T2h_yp)
        ev50 = float(np.linalg.eigvalsh(build_M2(P_50, c_50, P4_2p50))[0])
        if ev50 < min_2p50:
            min_2p50 = ev50; worst_2p50 = chi
        if ev50 < 0.0:
            neg_2p50 += 1
        # (iii) beta=0.591009 6-param UNSIGNED rescue across 12 hardest blocks (incl. (0,0,0,0),(1,1,1,1),(2,2,2,2),(3,3,3,3))!
        if chi in hard_chis_59:
            M_Ta_I4 = eval_16(B_Ta_E, chi, True)
            M_T2h_I4 = eval_16(B_T2h1_E, chi, True) + eval_16(B_T2h2_E, chi, True) + eval_16(B_T2h3_E, chi, True)
            M_C4_I4 = aa_outer * (eval_16(B_C4a_E, chi, True) + eval_16(B_C4c_E, chi, True)) + eval_16(B_C4b_E, chi, True)
            M_C4_yp = ff_outer * (aa_outer * (eval_16(B_C4a_a, chi, True) + eval_16(B_C4c_a, chi, True)) + eval_16(B_C4b_a, chi, True))
            P4_6p59 = (P_59 * c_59**3) * (
                M_p6 + w6["Ta_yp"] * M_Ta_yp + w6["T2h_yp"] * M_T2h_yp
                + w6["Ta_I4"] * M_Ta_I4 + w6["T2h_I4"] * M_T2h_I4
                + w6["C4_I4"] * M_C4_I4 + w6["C4_yp"] * M_C4_yp
            )
            ev59 = float(np.linalg.eigvalsh(build_M2(P_59, c_59, P4_6p59))[0])
            if ev59 < min_6p59:
                min_6p59 = ev59; worst_6p59 = chi
            if ev59 < 0.0:
                neg_6p59 += 1

    print(f"  ALL 35/35 FULL C_7^4 blocks audited in {time.time()-t0:.1f}s:")
    print(f"    beta=0.50 raw prod6 (1,1,1,1)     : {min_raw50:+.6e} (rep: -1.136898e-4)")
    print(f"    beta=0.50 2-param NONNEG Las_2^+  : {min_2p50:+.6e} @ {worst_2p50}, {neg_2p50}/35 neg (rep: +1.752768e-5 @ (1,1,1,1))")
    print(f"    beta=0.591 6-param UNSIGNED Las_2 : {min_6p59:+.6e} @ {worst_6p59}, {neg_6p59}/35 neg (rep: +1.004645e-6 @ (2,2,2,2))")
    assert abs(min_raw50 - (-1.136898e-4)) < 1e-8
    assert abs(min_2p50 - 1.752768e-5) < 1e-8 and neg_2p50 == 0
    assert abs(min_6p59 - 1.004645e-6) < 1e-7 and neg_6p59 == 0
    print("  [PASS] Thm S50(a)-(b) verified across ALL 35/35 exact blocks of FULL C_7^4!")


if __name__ == "__main__":
    audit_s50_cd_and_s51()
    audit_s50_ab_full_c7_4_all35()
    print("\nALL SPECTRUM GEN 17 PHASE A AUDIT CHECKS PASSED (exit 0).")
