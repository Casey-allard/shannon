#!/usr/bin/env python3
r"""
Stage 26 Cycle 8 Breakthrough — Hat 2 Option 8-B Rapid Concept Testbed (`primal-architect`, <= 7T CPU).

Quantitatively stress-tests Cycle 8 Blackboard (#64) Option 8-B & Cross-Track Isomorphism I
mechanisms across our full certified quiet C_5 vs. quiet C_7 witness library:
  1. Cross-Track Isomorphism I (Nonlinear Lift of Thm S26-C7-4 onto nu_I(xi) = |hat(1_I)(xi)|^2/(|I| q^n)):
     Tests BOTH:
       (a) f_0(xi) = 1_{xi=0} - 1/q  (standard indicator Krawtchouk-Square)
       (b) g_cos(xi) = cos(2*pi*xi/q) (Blackboard #64 §4: centered hat(psi_2) whose square lives PURELY
           on {0, +-1, +-2}^n in physical space, vanishing identically on all {0, +-1}^n \ {0} edges
           AND on all 2n +-2-twins for quiet codes!)
     Computes exact LHS = E_{nu_I}[Q_r(xi)^2] / E_Unif[Q_r^2], exact Fourier/physical expansion,
     and exact Thm S26-C7-4 RHS = 1 + sum_{0 < wt(d) <= 2r} bar_p_I(d) * lam_g(rho)^{wt(d)}!
  2. Blueprint 8-B1a (Multi-Observer Disjoint-Ball Correlation at separation delta in {+-3}^d on C_7
     vs {+-2}^d on C_5): exact Corr(L_a(y), L_a(y+delta)), joint high-load rate, and 2-observer
     conditional mutual information / variance of L_a(y) + L_a(y+delta)!
  3. Blueprint 8-B1b (Global {0,1}-Convolution 5^n-Shift Auto-Correlation on mix1):
     exact ratio || (v * v)|_{A*} ||_2 / || v ||_2^2 where v = hat(1_C)|_{Z_n}, plus exact
     pair-separator spectrum bar_p_C(s2, s3) (Blueprint 8-B1c)!

Mandatory Asymptotic Litmus Test:
"If this succeeds, it quantitatively stress-tests Option 8-B's Blueprints 8-B1a (multi-observer +-3
 disjointness), 8-B1b (mix1 5^n-shift auto-correlation), and Cross-Track Isomorphism I (nonlinear
 Thm S26-C7-4 with g(xi)=cos(2*pi*xi/q)) across our certified quiet C_5 vs. C_7 witness library,
 revealing in minutes which nonlinear mechanisms survive Gate G1 as n -> infinity."
"""
import json
import math
import os
import numpy as np

C7_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame"
C6_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused"
OUT_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough"

A_STAR_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
A2_7 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
Z2_7 = 1.0 + 2.0 * A2_7
A_916 = 9.0 / 16.0
A_58 = 5.0 / 8.0


def elem_sym_poly_array(vals, r):
    """
    Compute elementary symmetric polynomial e_r(vals[:, 0], ..., vals[:, d-1]) for all rows
    in O(N * d * r) via exact Newton/DP!
    """
    N, d = vals.shape
    dp = np.zeros((r + 1, N), dtype=np.float64)
    dp[0, :] = 1.0
    for j in range(d):
        v = vals[:, j]
        for k in range(min(j + 1, r), 0, -1):
            dp[k] += dp[k - 1] * v
    return dp[r]


def analyze_opt8b_code(name, q, d, a_val, code_ids):
    """Exact full-torus evaluation of Blueprints 8-B1a, 8-B1b, 8-B1c, and Isomorphism I."""
    N = q ** d
    M = len(code_ids)
    rate = M ** (1.0 / d)
    shape = (q,) * d

    ind = np.zeros(N, dtype=np.float64)
    ind[code_ids] = 1.0
    ind_nd = ind.reshape(shape)
    F_ind = np.fft.fftn(ind_nd)

    # 1. Exact pair difference count bar_p_I(d) = |I cap (I + d)| / |I| via autocorrelation!
    #    autocorr = ifftn(|F_ind|^2).real = |{(x, y) in I^2 : x - y = d}|
    bar_p = (np.fft.ifftn(np.abs(F_ind) ** 2).real / M).ravel()
    assert abs(bar_p[0] - 1.0) < 1e-9

    # Normalized Fourier power measure nu_I(xi) = |hat{1_I}(xi)|^2 / (M * N)
    nu_I = (np.abs(F_ind) ** 2 / (M * N)).ravel()
    assert abs(np.sum(nu_I) - 1.0) < 1e-9

    # Coordinate grid of Z_q^d (N, d)
    idx = np.arange(N, dtype=np.int64)
    grid = np.zeros((N, d), dtype=np.int64)
    for j in range(d - 1, -1, -1):
        grid[:, j] = idx % q
        idx //= q

    # 2. Cross-Track Isomorphism I (Nonlinear Thm S26-C7-4 with BOTH f_0 and g_cos = cos(2*pi*xi/q)!)
    #    For g_cos(xi) = cos(2*pi*xi/q):
    #      E[g_cos] = 0, sigma^2 = E[g_cos^2] = 1/2 (for any q >= 3!)
    #      Fourier transform of g_cos on Z_q: hat{g}(+-1) = 1/2, all other 0 => c_1 = (1/2) / (1/sqrt(2)) = 1/sqrt(2)!
    #      Fourier transform of g_cos^2 = (1 + cos(4*pi*xi/q))/2: hat{g^2}(+-2) = 1/4 => c_2 = (1/4) / (1/2) = 1/2!
    #    CHECK THAT! For g_cos:
    #      - ONLY physical differences d in {0, +-1, +-2}^d EVER contribute (ZERO c_3 >= 1 terms!!)!
    #      - Because g_cos^2 has ZERO weight on +-1 and g_cos has ZERO weight on +-2, EVERY contributing
    #        physical difference d = (d_1, ..., d_n) MUST have wt_1(d) = 2t (even!) and wt_2(d) = w - 2t,
    #        with EXACT Fourier coefficient (NOT just upper bound!):
    #          hat{Q_r^2}(d) / E_Unif[Q_r^2]  at wt_1 = 2t, wt_2 = m2!
    #      - And exact Thm S26-C7-4 lam_g(rho) = 2 * (1/sqrt(2)) * sqrt(rho) + (1/2) * rho = sqrt(2*rho) + rho/2!
    r_iso = max(1, d // 2)  # degree r = floor(d/2) -> 2r <= d
    rho_iso = r_iso / float(d)

    # Evaluate g_cos(xi) = cos(2*pi*xi/q)
    g1d = np.array([math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    sig2_g = float(np.mean(g1d ** 2))  # 0.5 exact for q >= 3!
    Q_g = elem_sym_poly_array(g1d[grid], r_iso)
    E_unif_Qg2 = math.comb(d, r_iso) * (sig2_g ** r_iso)
    LHS_g_ratio = float(np.dot(nu_I, Q_g ** 2) / E_unif_Qg2)
    # Also compute exact uniform check
    assert abs(float(np.mean(Q_g ** 2)) / E_unif_Qg2 - 1.0) < 1e-10

    # Compute exact Thm S26-C7-4 RHS for g_cos (summing ONLY over d in {0, +-1, +-2}^d with 0 < wt(d) <= 2*r_iso!)
    lam_g = math.sqrt(2.0 * rho_iso) + 0.5 * rho_iso
    dist_c = np.minimum(grid, q - grid)  # cyclic Lee distance in {0, 1, 2, 3}
    wt_all = np.count_nonzero(dist_c, axis=1)
    c3_cnt = np.sum(dist_c == 3, axis=1) if q == 7 else np.zeros(N, dtype=np.int64)
    c2_cnt = np.sum(dist_c == 2, axis=1)
    # Note: for g_cos, ONLY c3_cnt == 0 differences can contribute to hat{Q_g^2}(d)!
    mask_g_def = (wt_all >= 1) & (wt_all <= 2 * r_iso) & (c3_cnt == 0)
    RHS_g_C74 = 1.0 + float(np.sum(bar_p[mask_g_def] * (lam_g ** wt_all[mask_g_def])))
    # Also check how much of RHS_g_C74 comes from pure +-2 differences (c1 == 0, c3 == 0)!
    mask_pure2 = mask_g_def & (wt_all == c2_cnt)
    pure2_def_mass = float(np.sum(bar_p[mask_pure2] * ((0.5 * rho_iso) ** c2_cnt[mask_pure2])))

    # Evaluate f_0(xi) = 1_{xi=0} - 1/q
    f0_1d = np.array([1.0 - 1.0 / q if k == 0 else -1.0 / q for k in range(q)], dtype=np.float64)
    sig2_f0 = (1.0 / q) * (1.0 - 1.0 / q)
    Q_f0 = elem_sym_poly_array(f0_1d[grid], r_iso)
    E_unif_Qf02 = math.comb(d, r_iso) * (sig2_f0 ** r_iso)
    LHS_f0_ratio = float(np.dot(nu_I, Q_f0 ** 2) / E_unif_Qf02)
    c1_f0 = 1.0 / math.sqrt(q - 1.0)
    c2_f0 = (q - 2.0) / float(q - 1.0)
    lam_f0 = 2.0 * c1_f0 * math.sqrt(rho_iso) + c2_f0 * rho_iso
    mask_f0_def = (wt_all >= 1) & (wt_all <= 2 * r_iso)
    RHS_f0_C74 = 1.0 + float(np.sum(bar_p[mask_f0_def] * (lam_f0 ** wt_all[mask_f0_def])))

    # 3. Blueprint 8-B1a: Multi-Observer Disjoint-Ball Correlation at max-distance shift delta = (q//2, ..., q//2)!
    #    On C_7: delta = (3, 3, ..., 3) has 100% DISJOINT visible balls V(y) cap V(y + delta) = empty!
    #    On C_5: delta = (2, 2, ..., 2) still overlaps on every coordinate (y+1 == y+2-1)!
    #    Also check 1-coordinate +-3 shift delta_1 = (3, 0, ..., 0) (STILL 100% disjoint visible balls on C_7!!)!
    ka_1d = np.zeros(q, dtype=np.float64); ka_1d[0] = 1.0; ka_1d[1] = a_val; ka_1d[q - 1] = a_val
    f_ka_1d = np.fft.fft(ka_1d).real
    f_ka = f_ka_1d
    for _ in range(d - 1):
        f_ka = np.multiply.outer(f_ka, f_ka_1d)
    La = np.fft.ifftn(F_ind * f_ka).real
    La_mean = float(np.mean(La))
    La_var = float(np.var(La))

    # Shift by delta_1 = (q//2, 0, ..., 0) AND delta_all = (q//2, ..., q//2)
    sh = q // 2
    La_shift1 = np.roll(La, -sh, axis=0)
    La_shiftAll = np.roll(La, tuple([-sh] * d), axis=tuple(range(d)))
    corr_sh1 = float(np.mean((La - La_mean) * (La_shift1 - La_mean)) / La_var) if La_var > 1e-18 else 0.0
    corr_shAll = float(np.mean((La - La_mean) * (La_shiftAll - La_mean)) / La_var) if La_var > 1e-18 else 0.0
    # Max pairwise sum L_a(y) + L_a(y + delta_1) and mean of L_a(y) * L_a(y + delta_1) / mean^2
    max_pair_sh1 = float(np.max(La + La_shift1))
    joint_ratio_sh1 = float(np.mean(La * La_shift1) / (La_mean ** 2))
    joint_ratio_shAll = float(np.mean(La * La_shiftAll) / (La_mean ** 2))

    # 4. Blueprint 8-B1b: Global {0,1}-Convolution 5^n-Shift Auto-Correlation Residual on A_n \ {0}!
    #    v = hat{1_I}|_{Z_n} (zero on A_n), compute (v * v) = FFT(ifft(v)^2) * N!
    #    Exact idempotence: (hat{1_I} * hat{1_I})[alpha] = N * hat{1_I}[alpha]!
    #    So on A^* = A_n \ {0}: || (v * v)|_{A^*} ||_2 / || v ||_2^2 measures how sharply v self-cancels on A^*!
    outer_hi = q // 2
    outer_lo = q - outer_hi
    c_out = np.sum((grid == outer_hi) | (grid == outer_lo), axis=1)
    mask_Z = (c_out >= 1)
    mask_Astar = (c_out == 0); mask_Astar[0] = False

    v_spec = np.where(mask_Z.reshape(shape), F_ind, 0.0 + 0.0j)
    v_phys = np.fft.ifftn(v_spec)  # real!
    vv_conv = np.fft.fftn(v_phys ** 2) * N  # exact discrete circular convolution (v * v)[alpha]!
    # Check: at alpha=0, vv_conv[0] = sum |v|^2 (Wait: v(-xi)=conj(v(xi)) so (v*v)[0] = sum |v|^2!)
    v_l2_sq = float(np.sum(np.abs(v_spec) ** 2))
    vv_Astar_l2 = float(np.sqrt(np.sum(np.abs(vv_conv.ravel()[mask_Astar]) ** 2)))
    vv_Astar_ratio = vv_Astar_l2 / v_l2_sq if v_l2_sq > 1e-18 else 0.0
    # Also exact active-cone fraction ||hat{1_I}|_{A^*}||_2^2 / ||hat{1_I}|_{nz}||_2^2
    nz_l2_sq = float(np.sum(np.abs(F_ind.ravel()[1:]) ** 2))
    act_l2_frac = float(np.sum(np.abs(F_ind.ravel()[mask_Astar]) ** 2) / nz_l2_sq) if nz_l2_sq > 1e-18 else 0.0

    # 5. Blueprint 8-B1c: Exact close-separator pair count bar_p(s <= 1) (twin check = 0!) and bar_p(s == 2)!
    sep_cnt = c2_cnt + c3_cnt
    p_sep1 = float(np.sum(bar_p[sep_cnt == 1]))
    p_sep2 = float(np.sum(bar_p[sep_cnt == 2]))

    return {
        "name": name, "q": q, "d": d, "M": M, "rate": rate, "r_iso": r_iso,
        "iso_g_LHS": LHS_g_ratio, "iso_g_RHS": RHS_g_C74, "iso_g_pure2_def": pure2_def_mass,
        "iso_f0_LHS": LHS_f0_ratio, "iso_f0_RHS": RHS_f0_C74,
        "corr_sh1": corr_sh1, "corr_shAll": corr_shAll,
        "joint_ratio_sh1": joint_ratio_sh1, "joint_ratio_shAll": joint_ratio_shAll, "max_pair_sh1": max_pair_sh1,
        "vv_Astar_ratio": vv_Astar_ratio, "act_l2_frac": act_l2_frac,
        "p_sep1": p_sep1, "p_sep2": p_sep2,
    }


def main():
    with open(f"{C7_BASE}/forge2_c5_quiet58_witnesses.json") as f:
        c5_w = json.load(f)
    with open(f"{C7_BASE}/forge2_c7_quiet_witnesses.json") as f:
        c7_w = json.load(f)
    with open(f"{C6_BASE}/q4_916_witness_79.json") as f:
        q4_79 = json.load(f)

    # Also build exact I_5^2 (d=4, M=25) & I_5^3 (d=6, M=125) and EF[5,3]_7 (d=5, M=343) explicit code_ids!
    I5 = [(t, (2 * t) % 5) for t in range(5)]
    def build_I5k(k, parity0=False):
        ids = []
        for idx in range(5 ** k):
            t = idx
            ts = [0] * k
            for j in range(k - 1, -1, -1):
                ts[j] = t % 5; t //= 5
            if parity0 and (sum(ts) % 5 != 0):
                continue
            vid = 0
            for j in range(k):
                x0, x1 = I5[ts[j]]
                vid = vid * 25 + x0 * 5 + x1
            ids.append(vid)
        return ids

    # Build EF[5,3]_7 explicit code_ids (343 words in Z_7^5)
    # Recall H = [[1, 0, 1, 1, 2], [0, 1, 2, 4, 3]]? Let's grab exact kernel of first valid EF[5,3]_7!
    ef5_ids = None
    grid5 = np.zeros((7 ** 5, 5), dtype=np.int64)
    idx5 = np.arange(7 ** 5, dtype=np.int64)
    for j in range(4, -1, -1):
        grid5[:, j] = idx5 % 7; idx5 //= 7
    for a1 in range(1, 7):
        for a2 in range(1, 7):
            for b1 in range(1, 7):
                for b2 in range(1, 7):
                    H = np.array([[1, 0, 1, a1, a2], [0, 1, 2, b1, b2]], dtype=np.int64)
                    syn = (grid5 @ H.T) % 7
                    cands = np.nonzero((syn[:, 0] == 0) & (syn[:, 1] == 0))[0]
                    # Check independent (no nonzero vector in {-1,0,1}^5!)
                    cw = grid5[cands]
                    dist = np.minimum(cw, 7 - cw)
                    if int(np.sum(np.all(dist <= 1, axis=1))) == 1:
                        ef5_ids = cands.tolist()
                        break
                if ef5_ids:
                    break
            if ef5_ids:
                break
        if ef5_ids:
            break

    tests = [
        ("I5_pow2_d4_M25 (non-quiet)", 5, 4, A_58, build_I5k(2, False)),
        ("C0_I5k_d4_M5 (5/8-quiet)",   5, 4, A_58, build_I5k(2, True)),
        ("C0_I5k_d6_M25 (5/8-quiet)",  5, 6, A_58, build_I5k(3, True)),
    ]
    for rec in c5_w["nonlinear_ils"]:
        if rec["d"] <= 6:
            tests.append((f"C5_ILS_d{rec['d']}_M{rec['M']}", 5, rec["d"], A_58, rec["code_ids"]))
    tests.append(("C7_C6cert_d4_M79 (9/16)", 7, 4, A_916, q4_79["labels_base7"]))
    for rec in c7_w["nonlinear_ils"]:
        if rec["d"] in (3, 4, 5):
            tests.append((f"C7_ILS_d{rec['d']}_M{rec['M']}", 7, rec["d"], A_916, rec["code_ids"]))
    if ef5_ids:
        tests.append(("EF_5_3_7_astar (d=5)", 7, 5, A_STAR_7, ef5_ids))
    for rec in c7_w["spectral_adversaries"]:
        if rec["name"] in ("AdvC7_d4_916_minKap3", "AdvC7_d4_astar_minKap3"):
            tests.append((rec["name"], 7, rec["d"], A_STAR_7 if rec["is_astar"] else A_916, rec["code_ids"]))

    print("=== Stage 26 Cycle 8 — Hat 2 Option 8-B Rapid Concept Testbed (Isomorphism I + Multi-Observer + mix1) ===\n", flush=True)
    print(f"{'Witness':27s} | q d |  rate  | g_cos LHS/RHS (pure2)  | f0 LHS/RHS      | corr(sh1,shAll) | J_sh1 | vv_A*/v2 | act%  | p_s1  p_s2", flush=True)
    print("-" * 150, flush=True)

    results = []
    for name, q, d, a_v, ids in tests:
        r = analyze_opt8b_code(name, q, d, a_v, ids)
        results.append(r)
        print(
            f"{r['name']:27s} | {q} {d} | {r['rate']:.4f} | "
            f"{r['iso_g_LHS']:6.3f}/{r['iso_g_RHS']:7.3f} ({r['iso_g_pure2_def']:.3f}) | "
            f"{r['iso_f0_LHS']:6.3f}/{r['iso_f0_RHS']:7.3f} | "
            f"{r['corr_sh1']:+.4f}, {r['corr_shAll']:+.4f} | {r['joint_ratio_sh1']:.3f} | "
            f"{r['vv_Astar_ratio']:.5f}  | {100*r['act_l2_frac']:4.1f}% | {r['p_sep1']:5.2f} {r['p_sep2']:5.2f}",
            flush=True,
        )

    out_path = f"{OUT_BASE}/forge8c_opt8b_cross_testbed.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nExported {len(results)} Option 8-B rapid testbed benchmarks to {out_path}", flush=True)


if __name__ == "__main__":
    main()
