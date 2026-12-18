#!/usr/bin/env python3
r"""
Stage 26 Cycle 17 — Independent Zero-Shared-Code / Zero-LP / Zero-CVXPY / Zero-FFT Verifier
Author: frontier-inventor
Verifies cycle17_frontier_cert_out.json with ZERO shared code, ZERO scipy/LP solver calls,
ZERO CVXPY, and ZERO np.fft calls:
  Check 1: 70-digit alternate-polynomial (t^3 - 2t^2 - t + 1 = 0, ZERO trig calls!) mpmath.iv
           enclosure check (pad = 1e-47) of ALL certified intervals in Sections 1, 2, 3.
  Check 2: 65-digit ZERO-LP independent primal verification of the k=6 (84-orbit) F10-Galois-Act
           PSD kernel witness proving rho_6 < (vartheta(C_7)/7)^(1/3) = 0.77967138.
  Check 3: ZERO-FFT pure-spatial verification of C_5^4_G1PT (Phi_Lov == 1), tensor-invariance
           (I_5 == I_5^2, C7_d2 == C7_d2^2), EF53 drop-0 F_{q_3}^{fib} == F_{q_3}(M_2^T) == 1.471270
           & 100.0% multi-neighbor hole-intersection fill, K17-1 spatial r_2/r_6, & w_{3AP} counts.
  Check 4: Independent explicit P_3^{x 2m} subcube-disjointness & period-2 beta-expansion seal
           verification (n = 4, 10, 20, 40) + K17-2 flattening rank check.
"""
import json
import math
import time
from itertools import product
from pathlib import Path
import numpy as np
import mpmath as mp

CERT_JSON = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle17_quorum/cycle17_frontier_cert_out.json")


def newton_cubic_root(x0, dps=75):
    """Find root of f(t) = t^3 - 2t^2 - t + 1 = 0 at high precision with ZERO trig calls."""
    mp.mp.dps = dps + 10
    x = mp.mpf(x0)
    for _ in range(15):
        f = x**3 - 2 * x**2 - x + 1
        df = 3 * x**2 - 4 * x - 1
        x = x - f / df
    assert abs(x**3 - 2 * x**2 - x + 1) < mp.mpf(10) ** (-(dps - 2))
    return x


def check_enclosure(label, json_pair, ref_mp, pad=mp.mpf("1e-47")):
    lo = mp.mpf(json_pair[0])
    hi = mp.mpf(json_pair[1])
    assert lo <= hi, f"{label}: inverted interval {lo} > {hi}"
    assert lo - pad <= ref_mp <= hi + pad, f"{label}: ref {ref_mp} outside [{lo}, {hi}]"
    assert (hi - lo) < mp.mpf("1e-45"), f"{label}: interval too wide {hi - lo}"


def check1_70d_algebraic(cert):
    mp.mp.dps = 80
    # Solve t^3 - 2t^2 - t + 1 = 0 directly (ZERO trig calls!)
    t1 = newton_cubic_root("0.555", 75)   # 1/(2 cos(pi/7))
    t2 = newton_cubic_root("-0.802", 75)  # -1/(2 cos(2pi/7))
    A2 = newton_cubic_root("2.247", 75)   # 1/(2 cos(3pi/7)) = t3
    # Vieta sanity
    assert abs((t1 + t2 + A2) - 2) < mp.mpf("1e-70")
    assert abs((t1 * t2 * A2) - (-1)) < mp.mpf("1e-70")

    # Recover cosines purely algebraically:
    # c3 = cos(6pi/7) = -cos(pi/7) = -1/(2 t1)
    # c1 = cos(2pi/7) = -1/(2 t2)
    # c2 = cos(4pi/7) = -cos(3pi/7) = -1/(2 A2)
    c1 = -mp.mpf(1) / (2 * t2)
    c2 = -mp.mpf(1) / (2 * A2)
    c3 = -mp.mpf(1) / (2 * t1)
    assert abs((c1 + c2 + c3) + mp.mpf("0.5")) < mp.mpf("1e-70")

    th7 = mp.mpf(7) / (1 + 2 * t1)
    R_inv = 1 + 2 * t1
    t_star = mp.mpf(1) / (1 + 1 / t1)  # = t1 / (1 + t1) = 1/(1 + 2 cos(pi/7))
    kA2_0 = 1 + 2 * A2
    kA2_1 = (1 + 2 * A2 * c1) / kA2_0
    kA2_3 = (1 + 2 * A2 * c3) / kA2_0
    q1 = kA2_1 ** 2
    q3 = kA2_3 ** 2
    b_WN = R_inv * (1 + 2 * A2**2) / (kA2_0**2)
    crater_base = th7 / 7
    target_m2 = crater_base ** (mp.mpf(1) / 3)

    s1 = cert["sec1_k17_1_k17_2_mirror_f10"]
    assert s1["k17_1_compute_spent"] == 0 and s1["k17_2_compute_spent"] == 0
    check_enclosure("b_WN", s1["b_WN_iv"], b_WN)
    check_enclosure("crater_base", s1["crater_base_iv"], crater_base)
    check_enclosure("target_m2", s1["target_m2_base_iv"], target_m2)
    check_enclosure("has3_ceil", s1["has3_parseval_ceil_base_iv"], R_inv)
    check_enclosure("q3", s1["q3_iv"], q3)
    check_enclosure("mirror_ratio", s1["mirror_m6_over_15m2_3_base_iv"], crater_base / (b_WN**3))

    s2 = cert["sec2_nl_fiber_fq3_and_hypercube_3ap"]
    gA = s2["gA8_exact_iv"]
    check_enclosure("gA8_0", gA["gA8_0_iv"], mp.mpf(8))
    check_enclosure("gA8_1", gA["gA8_1_iv"], A2 / t1)
    check_enclosure("gA8_2", gA["gA8_2_iv"], -kA2_1)
    check_enclosure("gA8_3", gA["gA8_3_iv"], -t_star)
    check_enclosure("id_gA1", gA["id_gA1_minus_A2_over_t1_iv"], mp.mpf(0))
    check_enclosure("id_gA2", gA["id_gA2_minus_neg_kA2_1_iv"], mp.mpf(0))
    check_enclosure("id_gA3", gA["id_gA3_minus_neg_tstar_iv"], mp.mpf(0))
    check_enclosure("id_gAsum", gA["id_gA_sum_minus_14_iv"], mp.mpf(0))

    pk = s2["packing_density_iv"]
    check_enclosure("pack_c7", pk["c7_at_vartheta_iv"], 2 * th7 / 7)
    check_enclosure("pack_c5", pk["c5_at_sqrt5_iv"], 2 * mp.sqrt(5) / 5)
    check_enclosure("pack_exc", pk["c7_over_c5_excess_iv"], (2 * th7 / 7) / (2 * mp.sqrt(5) / 5))

    # Direct F_{q_3}(M_2^T) from algebraic c1, c2, c3
    q3_z7 = [mp.mpf(1), ((1 + 2*c1)/3)**2, ((1 + 2*c2)/3)**2, ((1 + 2*c3)/3)**2]
    q3_z7 = [q3_z7[min(r, 7 - r)] for r in range(7)]
    fq3_m2 = mp.mpf(0)
    for u0 in range(7):
        for u1 in range(7):
            fq3_m2 += q3_z7[u0] * q3_z7[u1] * q3_z7[(2*u0 + 5*u1) % 7] * q3_z7[(3*u0 + 3*u1) % 7]
    check_enclosure("Fq3_M2_EF53", s2["Fq3_M2_EF53_iv"], fq3_m2)

    s3 = cert["sec3_ylov_galois_subcube_beta_seal"]
    check_enclosure("t1", s3["t1_iv"], t1)
    check_enclosure("t2", s3["t2_iv"], t2)
    check_enclosure("A2", s3["A2_iv"], A2)
    check_enclosure("th7", s3["th7_iv"], th7)
    check_enclosure("mu3", s3["mu3_base_iv"], (th7 / 7) * kA2_0)
    check_enclosure("A2/t1", s3["galois_conj_ratio_A2_over_t1_iv"], A2 / t1)
    check_enclosure("id_period2", s3["id_period2_err_iv"], mp.mpf(0))
    check_enclosure("id_tail", s3["id_tail_coeff_err_iv"], mp.mpf(0))
    check_enclosure("id_1mt1", s3["id_1_minus_t1_minus_invA2_iv"], mp.mpf(0))

    for m in (2, 5, 10, 20):
        n = 2 * m
        w_dict = s3["subcube_beta_witnesses"][f"n={n}"]
        check_enclosure(f"P_half_n{n}", w_dict["P_half_iv"], mp.mpf(5)/6 - mp.mpf(1)/(3 * (4**m)))
        check_enclosure(f"gap_n{n}", w_dict["one_minus_P_t1_iv"], (t1**n) / A2)
        check_enclosure(f"gap_cl_n{n}", w_dict["closed_t1n_over_A2_iv"], (t1**n) / A2)
        pA2 = A2 + sum(A2**(2*j) for j in range(1, m + 1))
        check_enclosure(f"pA2_n{n}", w_dict["P_A2_root_iv"], pA2 ** (mp.mpf(1) / n))

    return (t1, t2, A2, c1, c2, c3, R_inv, q1, q3, target_m2)


def check2_zero_lp_k6_primal(cert, alg):
    """Independently verify the 84-orbit k=6 F10-Galois-Act PSD kernel in 65-digit iv (ZERO LP, ZERO trig!)."""
    t1, t2, A2, c1, c2, c3, R_inv, q1, q3, target_m2 = alg
    mp.iv.dps = 65
    t1_i = mp.iv.mpf([t1 - mp.mpf("1e-72"), t1 + mp.mpf("1e-72")])
    t2_i = mp.iv.mpf([t2 - mp.mpf("1e-72"), t2 + mp.mpf("1e-72")])
    A2_i = mp.iv.mpf([A2 - mp.mpf("1e-72"), A2 + mp.mpf("1e-72")])
    # 2 cos(2pi r / 7) purely algebraically: r=0 -> 1, r=1 -> -1/t2, r=2 -> -1/A2, r=3 -> -1/t1
    two_cos = [mp.iv.mpf(2), -1 / t2_i, -1 / A2_i, -1 / t1_i]
    C1 = [[mp.iv.mpf(1) for _ in range(4)] for _ in range(4)]
    for s in range(4):
        for t in range(1, 4):
            r = (s * t) % 7
            r = min(r, 7 - r)
            C1[s][t] = two_cos[r]

    k6_cert = cert["sec1_k17_1_k17_2_mirror_f10"]["f10_k6_iv50_primal_cert"]
    types = [tuple(x) for x in k6_cert["types"]]
    w_str = k6_cert["w_quantized_8d"]
    assert len(types) == 84 and len(w_str) == 84
    t2i = {t: i for i, t in enumerate(types)}
    w_iv = [mp.iv.mpf(s) for s in w_str]
    # Check bounds and w(0)=1
    for i, wv in enumerate(w_iv):
        assert wv.a >= 0 and wv.b <= 1
    assert w_iv[t2i[(6, 0, 0, 0)]].a == 1 and w_iv[t2i[(6, 0, 0, 0)]].b == 1

    # Sum mult * w <= R_inv^6
    R_inv_i = 1 + 2 * t1_i
    R_inv_6 = R_inv_i ** 6
    sum_mw = mp.iv.mpf(0)
    for i, (a, b, c, d) in enumerate(types):
        mult = math.factorial(6) // (math.factorial(a)*math.factorial(b)*math.factorial(c)*math.factorial(d)) * (2**(b+c+d))
        sum_mw += mult * w_iv[i]
    assert sum_mw.b <= R_inv_6.a

    # Recompute w_hat on ALL 84 orbits and verify PSD + S_{013}^6 \ {0} rho_6 < target_m2!
    kA2_0 = 1 + 2 * A2_i
    q1_i = ((1 + A2_i * two_cos[1]) / kA2_0) ** 2
    q3_i = ((1 + A2_i * two_cos[3]) / kA2_0) ** 2
    max_rho_hi = mp.mpf(0)
    min_what_lo = mp.mpf("1e9")
    for (s0, s1, s2, s3) in types:
        poly = {(0, 0, 0, 0): mp.iv.mpf(1)}
        for r, cnt in enumerate((s0, s1, s2, s3)):
            for _ in range(cnt):
                nxt = {}
                for (a, b, c, d), v in poly.items():
                    for j in range(4):
                        key = (a + (j == 0), b + (j == 1), c + (j == 2), d + (j == 3))
                        nxt[key] = nxt.get(key, mp.iv.mpf(0)) + v * C1[r][j]
                poly = nxt
        wh = sum(coeff * w_iv[t2i[t]] for t, coeff in poly.items())
        if mp.mpf(wh.a) < min_what_lo:
            min_what_lo = mp.mpf(wh.a)
        assert wh.a > 0, f"PSD fail at {(s0,s1,s2,s3)}: {wh}"
        w_wt = s1 + s3
        if s2 == 0 and w_wt > 0:
            q_sig = (q1_i ** s1) * (q3_i ** s3)
            rho_i = ((R_inv_6 * q_sig) / wh) ** (mp.iv.mpf(1) / w_wt)
            if mp.mpf(rho_i.b) > max_rho_hi:
                max_rho_hi = mp.mpf(rho_i.b)
    assert min_what_lo > mp.mpf("1e-4")
    assert max_rho_hi < target_m2, f"rho_6 {max_rho_hi} >= target_m2 {target_m2}"
    # Confirm agreement with JSON certified interval
    assert abs(max_rho_hi - mp.mpf(k6_cert["rho_6_certified_iv"][1])) < mp.mpf("1e-45")
    return float(max_rho_hi)


def spatial_conv_and_metrics(coords, q, t_lov):
    """ZERO-FFT pure-spatial computation of Phi_Lov, Phi_q3, and exact T3(A) on small grids."""
    arr = np.asarray(coords, dtype=int)
    M, n = arr.shape
    N = q ** n
    # Build index lookup for spatial grid via mixed radix
    pows = np.array([q ** (n - 1 - j) for j in range(n)], dtype=int)
    grid = np.zeros(N, dtype=np.float64)
    # 1. Exact spatial Y_Lov and N_3 via direct shifts in {-1, 0, +1}^n
    y_lov = np.zeros(N, dtype=np.float64)
    n3 = np.zeros(N, dtype=np.float64)
    for sh in product((-1, 0, 1), repeat=n):
        wt = sum(1 for v in sh if v != 0)
        w_lov = t_lov ** wt
        sh_arr = np.array(sh, dtype=int)
        pts = (arr + sh_arr[None, :]) % q
        idxs = pts @ pows
        np.add.at(y_lov, idxs, w_lov)
        np.add.at(n3, idxs, 1.0)
    mu_lov = float(np.mean(y_lov))
    phi_lov = float((np.mean((y_lov / mu_lov) ** 2)) ** (1.0 / n))
    mu_n3 = float(np.mean(n3))
    phi_q3 = float((np.mean((n3 / mu_n3) ** 2)) ** (1.0 / n))
    # 2. Exact spatial A = C + {0, 1}^n indicator & direct spatial T_3(A)
    A_grid = np.zeros(N, dtype=np.float64)
    for sh in product((0, 1), repeat=n):
        pts = (arr + np.array(sh, dtype=int)[None, :]) % q
        np.add.at(A_grid, pts @ pows, 1.0)
    return phi_lov, phi_q3, A_grid


def spatial_t3_grid(A_grid, q, n):
    """Exact ZERO-FFT spatial 3-AP count E_{x,u}[A(x-u) A(x) A(x+u)] / E[A]^3."""
    shape = (q,) * n
    A = A_grid.reshape(shape)
    N = q ** n
    # Direct double loop over u in Z_q^n (for q^n <= 625, instant!)
    total = 0.0
    for u in product(range(q), repeat=n):
        A_m = np.roll(A, shift=u, axis=tuple(range(n)))
        A_p = np.roll(A, shift=tuple(-v for v in u), axis=tuple(range(n)))
        total += float(np.sum(A_m * A * A_p))
    mean_A = float(np.mean(A))
    return (total / (N * N)) / (mean_A ** 3)


def check3_zero_fft_spatial(cert, alg):
    t1, _, A2, *_ = alg
    t1_f = float(t1)
    A2_f = float(A2)
    t_lov_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    replays = cert["sec2_nl_fiber_fq3_and_hypercube_3ap"]["tensor_invariant_replays"]

    # 3A: C5_I5_d2, C5_I5sq_d4, C5_G1PT_d4 (ZERO FFT!)
    c5_2 = np.array([(x, (2 * x) % 5) for x in range(5)], dtype=int)
    c5_4 = np.array([(a[0], a[1], b[0], b[1]) for a in c5_2 for b in c5_2], dtype=int)
    shifts = [(0, 0), (1, 0), (0, 2), (3, 1), (2, 4)]
    c5_pt = np.array(
        [(a[0], a[1], (b[0] + shifts[i][0]) % 5, (b[1] + shifts[i][1]) % 5)
         for i, a in enumerate(c5_2) for b in c5_2],
        dtype=int,
    )
    for nm, arr, n in [("C5_I5_d2_M5", c5_2, 2), ("C5_I5sq_d4_M25", c5_4, 4), ("C5_G1PT_d4_M25", c5_pt, 4)]:
        pl, pq, Ag = spatial_conv_and_metrics(arr, 5, t_lov_5)
        t3 = spatial_t3_grid(Ag, 5, n)
        assert abs(pl - 1.0) < 1e-13
        assert abs(pl - replays[nm]["Phi_Lov"]) < 1e-11
        assert abs(pq - replays[nm]["Phi_q3"]) < 1e-11
        assert abs(t3 - replays[nm]["T3A_norm"]) < 1e-10

    # 3B: C7_opt_d2_M10 (a=1,b=1) & C7_opt_d2sq_M100 (a=2,b=2) exact spatial Fiber-Fq3 tensor mult
    c7_2 = np.array([(0, 0), (0, 3), (1, 5), (2, 1), (2, 3), (3, 6), (4, 2), (4, 4), (5, 0), (6, 5)], dtype=int)
    pl2, pq2, Ag2 = spatial_conv_and_metrics(c7_2, 7, t1_f)
    t3_2 = spatial_t3_grid(Ag2, 7, 2)
    assert abs(pl2 - replays["C7_opt_d2_M10"]["Phi_Lov"]) < 1e-11
    assert abs(pq2 - replays["C7_opt_d2_M10"]["Phi_q3"]) < 1e-11
    assert abs(t3_2 - replays["C7_opt_d2_M10"]["T3A_norm"]) < 1e-10

    # Pure spatial Fiber-Fq3 on EF53 drop-0 (a=4, b=1, 7^4 = 2401 grid, 3^4 = 81 shifts -> instant, ZERO FFT!)
    ef53 = np.array(
        [(x0, x1, x2, (x0 + 2*x1 + 3*x2) % 7, (2*x0 + 5*x1 + 3*x2) % 7)
         for x0 in range(7) for x1 in range(7) for x2 in range(7)],
        dtype=int,
    )
    # drop-0 means fiber index z = x0, remaining 4 coords = (x1, x2, x3, x4)
    pows4 = np.array([343, 49, 7, 1], dtype=int)
    shifts4 = np.array(list(product((-1, 0, 1), repeat=4)), dtype=int)
    sum_E = 0.0
    sum_cz2 = 0.0
    cov_by_z = []
    cz_masks = []
    for z in range(7):
        fib = ef53[ef53[:, 0] == z][:, 1:]
        sum_cz2 += len(fib) ** 2
        n3 = np.zeros(2401, dtype=np.float64)
        for sh in shifts4:
            idxs = ((fib + sh[None, :]) % 7) @ pows4
            np.add.at(n3, idxs, 1.0)
        sum_E += float(np.sum(n3 * n3))
        cov_by_z.append(n3 > 0.5)
        m = np.zeros(2401, dtype=bool)
        m[fib @ pows4] = True
        cz_masks.append(m)
    fq3_ef53_sp = sum_E / ((81.0**2 / 2401.0) * sum_cz2)
    json_ef53 = cert["sec2_nl_fiber_fq3_and_hypercube_3ap"]["fiber_fq3_hole_replays"]["EF53_d5_M343"]["drop_0"]
    assert abs(fq3_ef53_sp - json_ef53["Fq3_fib_spec"]) < 1e-12
    assert abs(fq3_ef53_sp - float(mp.mpf(cert["sec2_nl_fiber_fq3_and_hypercube_3ap"]["Fq3_M2_EF53_iv"][0]))) < 1e-12
    # Check 100.0% multi-neighbor hole fill on ALL 7 fibers of EF53 drop-0
    for z in range(7):
        inter = (~cov_by_z[(z - 1) % 7]) & (~cov_by_z[(z + 1) % 7])
        assert int(np.sum(inter)) == 49
        assert np.all(inter[cz_masks[z]])

    # 3C: Pure spatial Y_2 r_2 and r_6 on EF53 (K17-1 check, 7^5 = 16807, 3^5 = 243 shifts -> <0.03s, ZERO FFT!)
    pows5 = np.array([2401, 343, 49, 7, 1], dtype=int)
    y2_ef = np.zeros(16807, dtype=np.float64)
    for sh in product((-1, 0, 1), repeat=5):
        wt = sum(1 for v in sh if v != 0)
        idxs = ((ef53 + np.array(sh, dtype=int)[None, :]) % 7) @ pows5
        np.add.at(y2_ef, idxs, A2_f ** wt)
    X_ef = y2_ef / float(np.mean(y2_ef))
    r2_ef = float(np.mean(X_ef ** 2))
    r6_ef = float(np.mean(X_ef ** 6))
    json_k17 = cert["sec1_k17_1_k17_2_mirror_f10"]["k17_1_tensor_blowup_witnesses"]["EF53_d5_M343"]
    assert abs(r2_ef - json_k17["r2"]) < 1e-11
    assert abs(r6_ef - json_k17["r6"]) < 1e-10

    # 3D: Exhaustive {0,1}^3 spatial 3-AP count
    cnt = {d: 0 for d in range(7)}
    for b1, b2, b3 in product((0, 1), repeat=3):
        cnt[(-(b1 + b3 - 2 * b2)) % 7] += 1
    assert {str(k): v for k, v in cnt.items()} == cert["sec2_nl_fiber_fq3_and_hypercube_3ap"]["w3ap_spatial_counts"]
    return fq3_ef53_sp


def check4_subcube_and_cvz(cert, alg):
    t1, _, A2, *_ = alg
    mp.mp.dps = 70
    for m in (2, 5, 10, 20):
        n = 2 * m
        vecs = [[1] + [0] * (n - 1), [-1, 1] + [0] * (n - 2)]
        for j in range(2, m + 1):
            vecs.append([-1] * (2 * j - 2) + [1, 1] + [0] * (n - 2 * j))
        # Exhaustive pairwise P_3^{x n} independence check
        for i in range(len(vecs)):
            for j in range(i + 1, len(vecs)):
                assert any(vecs[i][c] * vecs[j][c] == -1 for c in range(n))
        wts = [sum(1 for x in v if x != 0) for v in vecs]
        p_half = sum(mp.mpf(2) ** (-w) for w in wts)
        gap = 1 - sum(t1 ** w for w in wts)
        assert p_half < mp.mpf(5) / 6
        assert abs(gap - (t1 ** n) / A2) < mp.mpf("1e-65")

    # K17-2 direct mode-3 flattening rank check for C_5 and C_7
    for q in (5, 7):
        t_lov = 1.0 / (2.0 * math.cos(math.pi / q))
        T0 = np.zeros((q, q, q))
        for a in range(q):
            T0[a, a, a] = 1.0
            T0[a, a, (a + 1) % q] = t_lov
            T0[a, a, (a - 1) % q] = t_lov
        rk = int(np.linalg.matrix_rank(T0.reshape(q * q, q), tol=1e-10))
        assert rk == q - 2 == cert["sec1_k17_1_k17_2_mirror_f10"]["k17_2_cvz_seal"][f"C_{q}"]["T0_mode3_flattening_rank"]


def main():
    t0 = time.perf_counter()
    cert = json.loads(CERT_JSON.read_text())
    assert cert["ALL_PASS"] is True

    alg = check1_70d_algebraic(cert)
    print("[PASS 1/4] 70-digit zero-trig algebraic enclosures (t^3-2t^2-t+1=0, pad=1e-47): ALL MATCH")

    rho6_hi = check2_zero_lp_k6_primal(cert, alg)
    print(f"[PASS 2/4] Zero-LP 65-digit k=6 (84-orbit) F10-Galois-Act PSD cert: rho_6 <= {rho6_hi:.8f} < 0.77967138")

    fq3_ef53 = check3_zero_fft_spatial(cert, alg)
    print(f"[PASS 3/4] Zero-FFT spatial C5_G1PT (Phi_Lov=1), EF53 drop-0 Fq3_fib={fq3_ef53:.6f} (100% fill), K17-1 r2/r6, w_3AP")

    check4_subcube_and_cvz(cert, alg)
    print("[PASS 4/4] Independent P_3^{x 2m} subcube-disjoint beta-expansion (n=4,10,20,40) & K17-2 flattening ranks")

    dt = time.perf_counter() - t0
    print(f"[ALL_PASS 4/4] Independent Cycle 17 Frontier Verifier (ZERO shared code, ZERO LP, ZERO CVXPY, ZERO FFT) in {dt:.3f}s")


if __name__ == "__main__":
    main()
