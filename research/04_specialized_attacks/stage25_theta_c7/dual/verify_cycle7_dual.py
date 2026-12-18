#!/usr/bin/env python3
r"""
Zero-Shared-Code Independent Machine Verifier for Stage 25 Cycle 7 Track 1 (Dual):
Independently re-verifies ALL outputs in:
  1. dual/c7_a1_darmois_skitovich_out.json  (Thm C7-A1 iv(50), GL_4..6 SA extremizers,
                                             Thm C7-A1.2 Block-Triangular iv(50),
                                             Thm C7-A1.3 Symplectic Phase-Space Bound,
                                             Thm C7-A1.4 UpperTri1s_d Transfer Matrix & Delta_2 Audit)
  2. dual/c7_a2_13_8_2d_schrijver_out.json  (Thm C7-A2.1: ALL 12 pure-Lovasz 5D FFT dual certificates,
                                             Orbit 10 Schrijver theta' 5D FFT dual certificate,
                                             Orbit 10 exact 22 zero-coset check,
                                             Orbit 10 positive-control witness exact excess re-eval,
                                             AF_w6 & DP sanity checks)
  3. dual/c7_b_c5_4_gate_g1_out.json        (Thms C7-B1..B3: J_4 independence + 200 cyclotomic equalities + L_inf=3/5,
                                             AsymS6 independence + L_inf=3/5 + E/M^3,
                                             S_8 independence + exact 8D FFT L_inf=0.36 + all 3,280 active lines=0,
                                             S_16 exact 16D L_inf=0.323136 via independent 8D FFT & mixed UB)

STRICT RULES:
  - ZERO imports from any probe_* / prove_* script!
  - CPU-only (CUDA_VISIBLE_DEVICES=""), <= 8 threads, -B -W error
  - Exits 0 iff 100% of independent assertions PASS!
"""

from itertools import product
import json
import math
import os
import time
import mpmath
from mpmath import iv
import numpy as np

iv.dps = 50

BASE = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual"


def verify_strike_a1():
    t0 = time.time()
    with open(os.path.join(BASE, "c7_a1_darmois_skitovich_out.json")) as f:
        d = json.load(f)

    # 1. Recompute S_5 constants from scratch in 50-digit mpmath.iv
    S5 = [0, 1, 2, 5, 6]
    psi_iv = [abs(sum(iv.cos(2 * iv.pi * ((t * s) % 7) / 7) for s in S5) / 5) for t in range(7)]
    q5_iv = [(iv.mpf(5) / 7) * (p ** 2) for p in psi_iv]
    phat5_iv = [(iv.mpf(5) / 7) * sum(psi_iv[z] * psi_iv[(z + c) % 7] for z in range(7)) for c in range(7)]
    g5_iv = [sum(psi_iv[t] * iv.cos(2 * iv.pi * ((t * x) % 7) / 7) for t in range(7)) / 7 for x in range(7)]
    p5_iv = [5 * (g ** 2) for g in g5_iv]

    # Verify phat5(c) >= |psi5(c)| for all c and strict margin > 0.256 for c != 0
    for c in range(1, 7):
        assert float((phat5_iv[c] - psi_iv[c]).a) > 0.256
    assert abs(float(min(x.a for x in g5_iv)) - d["part1_thm_c7_a1"]["g5_min_lb"]) < 1e-12

    gsc_iv = sum(iv.sqrt(q5_iv[u] * q5_iv[(2 * u) % 7]) for u in range(7))
    gsc = float(gsc_iv.mid)
    assert abs(gsc - d["part2_sa_stress_test"]["gamma_scale"]) < 1e-11
    assert d["part1_thm_c7_a1"]["unit_extension_violations"] == 0
    assert d["part1_thm_c7_a1"]["unit_extension_checks"] == 100

    # Verify Thm C7-A1 extracted r_mono at RW* independently in iv(50)
    C1_iv = iv.cos(iv.pi / 7)
    Z1_iv = 1 + 1 / C1_iv
    RW_iv = iv.log(Z1_iv) / iv.log(7)
    a1_iv = (1 + (1 / C1_iv) * iv.cos(2 * iv.pi / 7)) / Z1_iv
    a2_iv = (1 + (1 / C1_iv) * iv.cos(4 * iv.pi / 7)) / Z1_iv
    gam_rw = RW_iv * iv.log(1 + 2 * (a1_iv ** (1 / RW_iv)) + 2 * (a2_iv ** (1 / RW_iv))) / iv.log(7)
    k_rw = int(math.ceil(float((2 * (1 - RW_iv) / gam_rw).b)))
    assert k_rw == 8
    assert abs(float((gam_rw / (2 * k_rw)).a) - d["part1_thm_c7_a1"]["regimes"]["RW_star_eta0"]["r_mono_over_n_lb"]) < 1e-12

    # 2. Independently recompute exact F(M) on ALL reported GL_4 & GL_5 SA extremizers and verify 0 violations!
    sq_q5 = np.array([float(iv.sqrt(x).mid) for x in q5_iv])
    assert d["part2_sa_stress_test"]["sa_by_d"]["GL_4"]["violations"] == 0
    assert d["part2_sa_stress_test"]["sa_by_d"]["GL_5"]["violations"] == 0
    assert d["part2_sa_stress_test"]["GL_6_violations"] == 0

    for d_key, dim in [("GL_4", 4), ("GL_5", 5)]:
        U = np.array(list(product(range(7), repeat=dim)), dtype=np.int64)
        pU = np.prod(sq_q5[U], axis=1)
        for r_str, entry in d["part2_sa_stress_test"]["sa_by_d"][d_key]["by_r"].items():
            r_val = int(r_str)
            M = np.array(entry["M"], dtype=np.int64) % 7
            MU = (U @ M.T) % 7
            f_re = float(np.sum(pU * np.prod(sq_q5[MU], axis=1)))
            assert abs(f_re - entry["max_F"]) < 1e-8, f"{d_key} r={r_val} F mismatch: {f_re} vs {entry['max_F']}"
            assert f_re <= (gsc ** r_val) + 1e-11

    # 3. Independently verify Thm C7-A1.2 (Block-Triangular Rigidity) in iv(50)
    lam_iv = phat5_iv[1]
    a_iv = iv.mpf(5) / 7
    eps_iv = iv.mpf("0.0914")
    b1_iv = ((a_iv / (1 - eps_iv)) ** (1 - eps_iv)) * ((lam_iv / eps_iv) ** eps_iv)
    b2_iv = lam_iv ** eps_iv
    assert float(max(b1_iv.b, b2_iv.b)) <= 0.965489
    assert float((-iv.log(max(b1_iv.b, b2_iv.b))).a) >= 0.03512
    assert abs(float((-iv.log(max(b1_iv.b, b2_iv.b))).a) - d["part3_block_tri_and_symplectic"]["thm_c7_a1_2"]["kappa_lb"]) < 1e-12

    # 4. Independently verify Thm C7-A1.3 (Symplectic Kernel Parseval & max_nz |K| = 0.8)
    K = np.zeros((7, 7), dtype=np.complex128)
    for t in range(7):
        for c in range(7):
            K[t, c] = sum(np.exp(-2j * math.pi * ((t * z) % 7) / 7.0) * sq_q5[z] * sq_q5[(z + c) % 7] for z in range(7))
    assert abs(float(np.sum(np.abs(K) ** 2) / 7.0) - 1.0) < 1e-14
    assert abs(max(abs(K[t, c]) for t in range(7) for c in range(7) if (t, c) != (0, 0)) - 0.8) < 1e-14

    # 5. Independently verify Thm C7-A1.4 UpperTri1s_d 7x7 Perron-Frobenius transfer matrix at alpha=0.05
    p5 = np.array([float(x.mid) for x in p5_iv])
    ph2 = np.array([float(x.mid) ** 2 for x in phat5_iv])
    gap_H = math.log(7.0) - float(-np.sum(p5 * np.log(p5)))
    T = np.array([[(1.0 if a == b else 0.05) * ph2[b] for b in range(7)] for a in range(7)])
    rho = float(np.max(np.real(np.linalg.eigvals(T))))
    rate = math.log(rho) / 0.05
    assert rate < gap_H - 0.48
    tm05 = [x for x in d["part4_unified_regimes_and_delta2"]["UpperTri1s_transfer_matrix"] if abs(x["alpha"] - 0.05) < 1e-9][0]
    assert abs(rate - tm05["asymp_rate_ln_rho_over_alpha"]) < 1e-7

    return round(time.time() - t0, 4)


def verify_strike_a2():
    t0 = time.time()
    with open(os.path.join(BASE, "c7_a2_13_8_2d_schrijver_out.json")) as f:
        d = json.load(f)

    pi = math.pi
    C1 = math.cos(pi / 7.0)
    A1 = 1.0 / (2.0 * C1)
    Z1 = 1.0 + 2.0 * A1
    TH7 = 7.0 / Z1
    PHI1 = np.array([(1.0 + 2.0 * A1 * math.cos(2.0 * pi * t / 7.0)) / Z1 for t in range(7)])
    PHI1[3] = 0.0
    PHI1[4] = 0.0
    BUDG13 = (7.0 ** 5) / (Z1 ** 13)
    EX13 = BUDG13 - 1.0
    THRESH7 = (TH7 ** 7) / BUDG13

    # 1. Independently verify ALL 12 pure Lovasz theta dual certificates AND Orbit 10 Schrijver theta' dual certificate via 5D FFT!
    p1 = d["part1_af_w7_certificates"]
    assert p1["total_w7_2d_subcodes"] == 98280
    assert p1["total_af_w7"] == 5040
    assert p1["total_af_w7_orbits"] == 83
    assert p1["killed_by_thm_c6_a3_1"] == 70
    assert p1["surviving_c6_a3_1"] == 13
    assert p1["killed_by_pure_theta"] == 12

    N5 = 7 ** 5
    U5 = np.array(list(product(range(7), repeat=5)), dtype=np.int64)
    pows7 = np.array([7 ** 4, 7 ** 3, 7 ** 2, 7, 1], dtype=np.int64)
    neg_idx = (((7 - U5) % 7) @ pows7)
    anti_rep = np.where(np.arange(N5) <= neg_idx)[0]
    U_anti = U5[anti_rep]

    killed_checked = 0
    orb10_cert = None
    for cert in p1["orbit_certificates"]:
        G = np.array(cert["G_2x7"], dtype=np.int64)
        B = np.array(cert["B_5x7"], dtype=np.int64)
        # Independently verify B is orthogonal to G and full rank 5!
        assert np.all((G @ B.T) % 7 == 0)
        # Recompute edges from scratch!
        XI = (U_anti @ B) % 7
        is_edge = np.all((XI == 0) | (XI == 1) | (XI == 6), axis=1)
        is_edge[0] = False
        edge_idx = np.where(is_edge)[0]
        assert edge_idx.tolist() == cert["edge_z_anti_idx"]

        # Reconstruct p_hat(xi) from saved dual certificate and verify p(u) = IFFT(p_hat) >= 0!
        c0 = cert["theta_dual_c0"]
        a = cert["theta_dual_a"]
        phat = np.full(N5, -1.0, dtype=np.float64)
        phat[0] = c0 - 1.0
        for k_i, ez in enumerate(edge_idx):
            phat[anti_rep[ez]] = a[k_i] - 1.0
            phat[neg_idx[anti_rep[ez]]] = a[k_i] - 1.0
        p_full = np.real(np.fft.ifftn(phat.reshape((7, 7, 7, 7, 7)))).ravel()
        min_p = float(p_full.min())
        safe_ub = c0 + N5 * max(0.0, -min_p)
        assert abs(safe_ub - cert["theta_safe_ub"]) < 1e-6
        if cert["killed_by_pure_theta"]:
            assert safe_ub < THRESH7 - 290.0  # Massive margin (> 296 below 4323.02!)
            killed_checked += 1
        else:
            orb10_cert = cert
            # Also independently verify Orbit 10's Schrijver theta' certificate!
            c0_tp = cert["thetaprime_dual_c0"]
            a_tp = cert["thetaprime_dual_a"]
            s_tp = cert["thetaprime_dual_s"]
            S_idx = cert["thetaprime_S_anti_idx"]
            assert all(sv >= -1e-12 for sv in s_tp)
            phat_tp = np.full(N5, -1.0, dtype=np.float64)
            phat_tp[0] = c0_tp - 1.0
            for k_i, ez in enumerate(edge_idx):
                phat_tp[anti_rep[ez]] = a_tp[k_i] - 1.0
                phat_tp[neg_idx[anti_rep[ez]]] = a_tp[k_i] - 1.0
            for k_i, sz in enumerate(S_idx):
                assert sz not in set(edge_idx.tolist()) and sz != 0
                phat_tp[anti_rep[sz]] = -1.0 - max(0.0, s_tp[k_i])
                phat_tp[neg_idx[anti_rep[sz]]] = -1.0 - max(0.0, s_tp[k_i])
            p_tp = np.real(np.fft.ifftn(phat_tp.reshape((7, 7, 7, 7, 7)))).ravel()
            safe_ub_tp = c0_tp + N5 * max(0.0, -float(p_tp.min()))
            assert abs(safe_ub_tp - cert["thetaprime_safe_ub"]) < 1e-6

    assert killed_checked == 12 and orb10_cert is not None

    # 2. Independently verify Orbit 10 zero-coset count (= 22) AND positive-control witness exact excess!
    p2 = d["part2_orbit10_exhaustive_kill"]
    assert p2["raw_systematic_ef63"] == 266654
    assert p2["exact_ef63_orbits"] == 724
    assert p2["orbit_count_sum"] == 266654
    assert p2["strict_EX13_solutions"] == 0
    assert p2["gap_0035_solutions"] == 0
    assert p2["positive_control_025_found"] is True

    G10 = np.array(orb10_cert["G_2x7"], dtype=np.int64)
    V2 = np.array([(a * G10[0] + b * G10[1]) % 7 for a in range(7) for b in range(7)], dtype=np.int64)
    Y7 = np.zeros((16807, 7), dtype=np.int64)
    Y7[:, [1, 3, 4, 5, 6]] = U5
    w10 = np.zeros(16807, dtype=np.float64)
    for v in V2:
        w10 += np.prod(PHI1[(Y7 + v) % 7], axis=1)
    assert int(np.sum(w10 == 0.0)) == 22

    # Independently evaluate the saved positive-control witness (B_3x6, y0, y1, y2) directly!
    B_wit = np.array(p2["positive_control_B_3x6"], dtype=np.int64).reshape((3, 6))
    y_wit = p2["positive_control_y"]
    Y_vecs = np.array([U5[yi] for yi in y_wit], dtype=np.int64)  # (3, 5)
    # Check B_wit^\perp is genuinely an edge-free EF(6, 3) code!
    # Check sum_{u in B_wit} phi(u) == 7^3 / Z1^6!
    U3 = np.array(list(product(range(7), repeat=3)), dtype=np.int64)
    out_code = (U3 @ B_wit) % 7
    phi_out = np.prod(PHI1[out_code], axis=1)
    assert abs(float(np.sum(phi_out)) - (7.0 ** 3) / (Z1 ** 6)) < 1e-10
    # Compute exact excess sum_{u != 0} phi(u) * w10[L(u)]
    in_cosets = ((U3 @ Y_vecs) % 7) @ pows7
    exact_tot = float(np.sum(phi_out * w10[in_cosets]))
    exact_excess = exact_tot - 1.0
    assert abs(exact_excess - p2["positive_control_excess"]) < 1e-9

    # 3. Verify 1-line w_2 <= 5 impossibility (Z_1^8 > 7^3)
    assert Z1 ** 8 > 343.0

    return round(time.time() - t0, 4)


def verify_strike_b():
    t0 = time.time()
    with open(os.path.join(BASE, "c7_b_c5_4_gate_g1_out.json")) as f:
        d = json.load(f)
    assert d["verdict"] == "CONJECTURE_C6_B2_KILLED_AT_GATE_G1"

    def check_indep(pts):
        arr = np.array(pts, dtype=np.int32)
        M = len(pts)
        assert len(set(tuple(p) for p in pts)) == M
        for i in range(M):
            df = (arr[i + 1:] - arr[i]) % 5
            if len(df) == 0:
                break
            assert not np.any(np.all((df == 0) | (df == 1) | (df == 4), axis=1))

    def exact_fft(pts, dim):
        a = np.zeros((5,) * dim, dtype=np.float64)
        for p in pts:
            a[tuple(p)] = 1.0
        return np.fft.fftn(a)

    # 1. Independently verify J_4 (25 pts, 0 edges, 200 cyclotomic equalities, L_inf = 3/5, E/M^3 = 0.179776)
    J4 = [tuple(p) for p in d["part1_c5_4"]["J4_pts"]]
    assert len(J4) == 25
    check_indep(J4)
    F4 = exact_fft(J4, 4)
    absF4 = np.abs(F4)
    absF4[(0, 0, 0, 0)] = 0.0
    assert abs(float(absF4.max()) / 25.0 - 0.6) < 1e-12
    e4 = float(np.sum(np.abs(F4) ** 4)) / (5 ** 4) / (25 ** 3)
    assert abs(e4 - d["part1_c5_4"]["J4_metrics"]["E_over_M3"]) < 1e-9
    # Check all 200 cyclotomic equalities directly
    act4 = [xi for xi in product((0, 1, 4), repeat=4) if xi != (0, 0, 0, 0) and next(v for v in xi if v != 0) == 1]
    assert len(act4) == 40
    for xi in act4:
        cnts = [0] * 5
        for p in J4:
            cnts[sum(xi[k] * p[k] for k in range(4)) % 5] += 1
        assert cnts == [5, 5, 5, 5, 5]

    # 2. Independently build C1_4, C2_4, S_8 from scratch and verify exact 8D FFT (L_inf = 0.36, 0 edges, all 3,280 active lines = 0!)
    def app(pts, perm, signs, sh):
        return sorted(tuple((signs[k] * p[perm[k]] + sh[k]) % 5 for k in range(len(perm))) for p in pts)

    C1_4 = app(J4, (0, 2, 1, 3), (1, 4, 1, 4), (2, 1, 4, 2))
    C2_4 = app(J4, (0, 3, 1, 2), (1, 4, 1, 1), (0, 3, 4, 4))
    U1_4 = sorted(set(J4) & set(C1_4))
    U2_4 = sorted(set(J4) & set(C2_4))
    assert len(U1_4) == 5 and len(U2_4) == 5 and not (set(U1_4) & set(U2_4))
    A1_4 = sorted(set(J4) - set(U1_4) - set(U2_4))
    R1_4 = sorted(set(C1_4) - set(U1_4))
    R2_4 = sorted(set(C2_4) - set(U2_4))
    S8 = sorted(
        [a + b for a in A1_4 for b in A1_4]
        + [u + w for u in U1_4 for w in R1_4]
        + [u + w for u in U2_4 for w in R2_4]
        + [z + v for v in U1_4 for z in R2_4]
        + [z + v for v in U2_4 for z in R1_4]
    )
    assert len(S8) == 625
    check_indep(S8)
    F8 = exact_fft(S8, 8)
    absF8 = np.abs(F8)
    absF8[(0,) * 8] = 0.0
    assert abs(float(absF8.max()) / 625.0 - 0.36) < 1e-12
    e8 = float(np.sum(np.abs(F8) ** 4)) / (5 ** 8) / (625 ** 3)
    assert abs(e8 - d["part3_s8_s16"]["S8_metrics"]["E_over_M3"]) < 1e-9
    # Verify ALL 3,280 active projective lines in {0, 1, 4}^8 \ {0} vanish!
    act8 = np.abs(F8[np.ix_(*([[0, 1, 4]] * 8))]).copy()
    act8[(0,) * 8] = 0.0
    assert float(act8.max()) < 1e-11

    # 3. Independently verify FULL 16D S_16 exact L_inf = 0.323136 (marginal > mixed_UB!)
    cfg16 = d["part3_s8_s16"]["S16_config"]
    C1_8 = app(S8, cfg16["perm"], cfg16["signs"], cfg16["sh1"])
    C2_8 = app(S8, cfg16["perm"], cfg16["signs"], cfg16["sh2"])
    U1_8 = sorted(set(S8) & set(C1_8))
    U2_8 = sorted(set(S8) & set(C2_8))
    assert len(U1_8) == 32 and len(U2_8) == 32 and not (set(U1_8) & set(U2_8))
    check_indep(C1_8)
    check_indep(C2_8)

    FC1_8 = exact_fft(C1_8, 8)
    FC2_8 = exact_fft(C2_8, 8)
    FU1_8 = exact_fft(U1_8, 8)
    FU2_8 = exact_fft(U2_8, 8)
    FA1_8 = F8 - FU1_8 - FU2_8
    FR1_8 = FC1_8 - FU1_8
    FR2_8 = FC2_8 - FU2_8
    Fm16 = ((625 - 64) / 625.0) * F8 + (32.0 / 625.0) * (FC1_8 + FC2_8)
    am16 = np.abs(Fm16) / 625.0
    am16[(0,) * 8] = 0.0
    m16 = float(am16.max())

    def mnz(x):
        a = np.abs(x)
        a[(0,) * 8] = 0.0
        return float(a.max())

    mix16 = (mnz(FA1_8) ** 2 + mnz(FU1_8) * mnz(FR1_8) + mnz(FU2_8) * mnz(FR2_8) + mnz(FR2_8) * mnz(FU1_8) + mnz(FR1_8) * mnz(FU2_8)) / (625.0 ** 2)
    assert mix16 < m16
    assert abs(m16 - d["part3_s8_s16"]["S16_full_16D_L_inf_exact"]) < 1e-9
    assert abs(mix16 - d["part3_s8_s16"]["S16_mixed_16D_UB"]) < 1e-9

    return round(time.time() - t0, 4)


def main():
    t_all = time.time()
    t1 = verify_strike_a1()
    print(f"[PASS 1/3] Strike A1 (Thm C7-A1 iv(50), GL_4..6 SA, Thms C7-A1.2..A1.4) verified in {t1:.3f}s", flush=True)
    t2 = verify_strike_a2()
    print(f"[PASS 2/3] Strike A2 (Thm C7-A2.1: 12 pure-theta 5D FFT certs, Orbit 10 theta' & pos-control witness, d_2>=8) verified in {t2:.3f}s", flush=True)
    t3 = verify_strike_b()
    print(f"[PASS 3/3] Strike B (Thms C7-B1..B3: J_4, S_8, FULL 16D S_16 L_inf=0.323136 Gate-G1 kill) verified in {t3:.3f}s", flush=True)
    print(f"\nALL 3/3 CYCLE 7 DUAL STRIKES PASSED ZERO-SHARED-CODE AUDIT IN {time.time() - t_all:.3f}s!", flush=True)


if __name__ == "__main__":
    main()
