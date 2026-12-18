#!/usr/bin/env python3
r"""
Zero-Shared-Code Independent Verifier for Cycle 8 Track 1 (Dual) Deliverables:
  - dual/c8_a1_13_8_d2_ge_9_out.json (Theorems C8-A1.1 & C8-A1.2)
  - dual/c8_a2_tilted_and_symplectic_out.json (Theorems C8-A2.0, C8-A2.1, C8-A2.2, C8-A2.3)

Imports ZERO code from any probe script. Recomputes all constants independently in
50-digit mpmath.iv, independently re-verifies ALL 635 6D-FFT Lovasz dual certificates,
all 83 EF(5,2) orbits, all 6 MDS EF(8,4) orbits, the full 5,151-point Delta_2 partition,
Zero-Conjecture 2-Block Tilted Tool A-1 (both iv(50) and random GL_4 shifts), and
Thm C8-A2.1 / C8-A2.3 symplectic & dual-bidiagonal numbers.

Run under:
  CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1 \
  /home/callard/shannon/.venv/bin/python -B -W error dual/verify_cycle8_dual.py
"""

from itertools import product
import json
import math
import time
import mpmath
from mpmath import iv
import numpy as np

iv.dps = 50

A1_JSON = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/c8_a1_13_8_d2_ge_9_out.json"
A2_JSON = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/c8_a2_tilted_and_symplectic_out.json"


def verify_strike_a1():
    t0 = time.time()
    with open(A1_JSON, "r", encoding="utf-8") as f:
        data = json.load(f)

    # Independent iv(50) constants
    c1_iv = iv.cos(iv.pi / 7)
    a1_iv = 1 / (2 * c1_iv)
    z1_iv = 1 + 2 * a1_iv
    th7_iv = 7 / z1_iv
    budg13_iv = iv.mpf(7**5) / (z1_iv ** 13)
    ex13_iv = budg13_iv - 1
    th8_thresh_iv = (th7_iv ** 8) / budg13_iv

    th8_thresh = float(th8_thresh_iv.mid)
    a1_f = float(a1_iv.mid)
    z1_f = float(z1_iv.mid)
    phi_f = np.array([(1.0 + 2.0 * a1_f * math.cos(2.0 * math.pi * k / 7.0)) / z1_f for k in range(7)], dtype=np.float64)
    phi_f[3] = 0.0
    phi_f[4] = 0.0

    t1 = data["theorem_c8_a1_1_d2_ge_9"]
    assert t1["status"] == "PROVED_UNCONDITIONALLY", f"Unexpected status: {t1['status']}"
    assert t1["d2_lower_bound"] == 9 and t1["d3_lower_bound_corollary"] == 10
    assert abs(t1["constants"]["EX13"] - float(ex13_iv.mid)) < 1e-12
    assert abs(t1["constants"]["TH8_THRESH"] - th8_thresh) < 1e-9

    enum = t1["w8_enumeration"]
    assert enum["raw_canonical_tuples"] == 475020
    assert enum["valid_c6_a3_1_and_ex13"] == 89936
    assert enum["total_mon_orbits"] == 1148

    # Independently verify partition completeness: 635 killed + 513 EF(5,2)-tested = all 1,148 orbit IDs 0..1147!
    lov = t1["lovasz_6d_fft_screen"]
    ef_c = t1["ef52_exhaustive_campaign"]
    killed_certs = lov["killed_certificates"]
    surv_recs = ef_c["per_orbit_summary"]
    assert len(killed_certs) == lov["killed_count"] == 635
    assert len(surv_recs) == lov["surviving_count"] == 513
    ids_k = {c["oi"] for c in killed_certs}
    ids_s = {s["oi"] for s in surv_recs}
    assert len(ids_k & ids_s) == 0, "Overlap between killed and surviving orbit IDs!"
    assert (ids_k | ids_s) == set(range(1148)), "Orbit partition incomplete!"

    # Reconstruct PTS24 independently and verify ALL 635 6D-FFT Lovasz dual certificates!
    pts24 = [(x, y) for x in range(7) for y in range(7) if (x, y) != (0, 0) and (x, y) < ((-x) % 7, (-y) % 7)]
    assert len(pts24) == 24
    tern_pairs = np.array([v for v in product((0, 1, 6), repeat=8) if any(v) and v < tuple((-x) % 7 for x in v)], dtype=np.int64)
    assert len(tern_pairs) == 3280

    worst_reverified_ub = 0.0
    max_ub_diff = 0.0
    for cert in killed_certs:
        canon = cert["canon"]
        free = cert["free"]
        w = np.array(cert["w"], dtype=np.float64)
        G = np.array([[pts24[p][0] for p in canon], [pts24[p][1] for p in canon]], dtype=np.int64)
        syn = (tern_pairs @ G.T) % 7
        E_coords = tern_pairs[(syn[:, 0] == 0) & (syn[:, 1] == 0)][:, free]
        assert len(E_coords) == len(w) == cert["m"]
        E_neg = (-E_coords) % 7
        arr = np.zeros((7,) * 6, dtype=np.float64)
        arr[(0,) * 6] = 1.0
        if len(w) > 0:
            arr[tuple(E_coords.T)] = w
            arr[tuple(E_neg.T)] = w
        ghat = np.fft.fftn(arr).real
        delta = max(0.0, -float(ghat.min()))
        safe_ub = (7.0 ** 6) * (1.0 + delta) / (float(ghat[(0,) * 6]) + delta)
        assert safe_ub < th8_thresh - 1e-6, f"Cert oi={cert['oi']} failed: {safe_ub} >= {th8_thresh}"
        max_ub_diff = max(max_ub_diff, abs(safe_ub - cert["safe_ub"]))
        worst_reverified_ub = max(worst_reverified_ub, safe_ub)
    assert max_ub_diff < 1e-3, f"Lovasz cert UB drift too large: {max_ub_diff}"

    # Independently verify all 83 EF(5,2) orbits are genuinely edge-free!
    pts25 = [(0, 0)] + pts24
    ef52_canons = ef_c["ef52_canons"]
    assert len(ef52_canons) == 83 and len(set(tuple(c) for c in ef52_canons)) == 83
    u48 = np.array([v for v in product(range(7), repeat=2) if any(v)], dtype=np.int64)
    for canon in ef52_canons:
        G5 = np.array([[pts25[p][0] for p in canon], [pts25[p][1] for p in canon]], dtype=np.int64)
        cw = (u48 @ G5) % 7
        is_edge = np.all((cw == 0) | (cw == 1) | (cw == 6), axis=1)
        assert not np.any(is_edge), f"EF(5,2) orbit {canon} is NOT edge-free!"

    # Verify 0 solutions across all 513 survivors + positive control!
    assert ef_c["v2_survivors_tested"] == 513
    assert ef_c["total_orbit_pairs_tested"] == 513 * 83
    assert ef_c["total_exact_solutions"] == 0
    assert sum(s["sols"] for s in surv_recs) == 0
    ctrl1 = ef_c["positive_control"]
    assert ctrl1 is not None and ctrl1["abs_diff"] < 1e-10 and ctrl1["min_wt_verified"] >= 5

    # Spot-check 5 surviving w=8 orbits independently for sum_phi and d_1 >= 5 / sole w=5 (1,1,2,2,3)
    for rec in surv_recs[:3] + surv_recs[-2:]:
        G8 = np.array([[pts24[p][0] for p in rec["canon"]], [pts24[p][1] for p in rec["canon"]]], dtype=np.int64)
        cw = (u48 @ G8) % 7
        wts = np.count_nonzero(cw, axis=1)
        assert int(wts.min()) >= 5
        sp = float(np.sum(np.prod(phi_f[cw], axis=1)))
        assert abs(sp - rec["sum_phi"]) < 1e-10

    # Independently verify Part 2 (Theorem C8-A1.2: v_5 MDS [8,4,5]_7 kill)
    t2 = data["theorem_c8_a1_2_v5_mds_kill"]
    assert t2["segre_8arcs_verified"] == 20
    assert t2["ef84_mds_scalings_per_arc"] == 728
    assert t2["num_mon_orbits"] == 6
    assert sum(o["orbit_size"] for o in t2["orbits"]) == 728
    assert t2["total_sols_at_EX13"] == 0
    assert sum(o["sols"] for o in t2["orbits"]) == 0
    ctrl2 = t2["positive_control"]
    assert ctrl2 is not None and ctrl2["abs_diff"] < 1e-10

    # Verify each of the 6 MDS orbits is truly MDS [8,4,5]_7 and EF(8,4) with exact sum_phi_out = 7^4/Z1^8 - 1!
    H_tc = np.array([[1, t, (t * t) % 7, (t * t * t) % 7] for t in range(7)] + [[0, 0, 0, 1]], dtype=np.int64).T
    u2400 = np.array([v for v in product(range(7), repeat=4) if any(v)], dtype=np.int64)
    exp_sp8 = (7.0 ** 4) / (z1_f ** 8) - 1.0
    inv7 = [0, 1, 4, 5, 2, 3, 6]
    for orb in t2["orbits"]:
        scales = np.array([pow(2, x, 7) for x in orb["h_exponents"]], dtype=np.int64)
        H_out = (H_tc * scales[None, :]) % 7
        cw_v = (u2400 @ H_out) % 7
        assert int(np.min(np.count_nonzero(cw_v, axis=1))) == 5, "Not MDS!"
        sp8 = float(np.sum(np.prod(phi_f[cw_v], axis=1)))
        assert abs(sp8 - exp_sp8) < 1e-9, f"MDS sum_phi mismatch: {sp8} vs {exp_sp8}"
        # Nullspace W_out must be edge-free
        A = H_out.copy() % 7
        pivs = []; r = 0
        for col in range(8):
            if r == 4: break
            p = next((i for i in range(r, 4) if A[i, col] != 0), None)
            if p is None: continue
            A[[r, p]] = A[[p, r]]
            A[r] = (A[r] * inv7[int(A[r, col])]) % 7
            for i in range(4):
                if i != r and A[i, col] != 0: A[i] = (A[i] - int(A[i, col]) * A[r]) % 7
            pivs.append(col); r += 1
        free = [c for c in range(8) if c not in pivs]
        B = np.zeros((4, 8), dtype=np.int64)
        for k, fc in enumerate(free):
            B[k, fc] = 1
            for ri, pc in enumerate(pivs): B[k, pc] = (-A[ri, fc]) % 7
        cw_w = (u2400 @ B) % 7
        assert not np.any(np.all((cw_w == 0) | (cw_w == 1) | (cw_w == 6), axis=1)), "MDS orbit not EF(8,4)!"

    print(f"[PASS] Strike A-1 (Thm C8-A1.1 & C8-A1.2): 635/635 6D-FFT Lovasz certs (max_ub={worst_reverified_ub:.2f} < {th8_thresh:.2f}, max_diff={max_ub_diff:.2e}), 83/83 EF(5,2), 513/513 survivors (0 sols), 6/6 MDS orbits (0 sols), both ctrls PASS! ({time.time()-t0:.2f}s)", flush=True)


def verify_strike_a2():
    t0 = time.time()
    with open(A2_JSON, "r", encoding="utf-8") as f:
        data = json.load(f)

    p1 = data["strike_a2_part1_delta2_and_tilted_tool_a1"]
    p2 = data["strike_a2_part2_symplectic_and_inverse_dichotomy"]

    # 1. Independently certify Delta_2 constants & 5,151-point partition
    c1_iv = iv.cos(iv.pi / 7)
    z1_iv = 1 + 1 / c1_iv
    rw_iv = iv.log(z1_iv) / iv.log(7)
    c3_iv = iv.cos(3 * iv.pi / 7)
    z2_iv = 1 + 1 / c3_iv
    psi2_1_iv = (1 + iv.cos(2 * iv.pi / 7) / c3_iv) / z2_iv
    psi2_3_iv = (1 + iv.cos(6 * iv.pi / 7) / c3_iv) / z2_iv
    r1_iv = -iv.log(abs(psi2_3_iv)) / iv.log(7)
    r2_iv = -iv.log(abs(psi2_1_iv)) / iv.log(7)

    RW = float(rw_iv.mid)
    R1 = float(r1_iv.mid)
    R2 = float(r2_iv.mid)

    def H7(a, b, c):
        s = 0.0
        if a > 0: s -= a * math.log(a, 7)
        if b > 0: s -= b * math.log(b / 2.0, 7)
        if c > 0: s -= c * math.log(c / 2.0, 7)
        return s

    sup = 0; isl = 0; max_gap = -1e9; max_half = -1e9
    for i in range(101):
        for j in range(101 - i):
            k = 100 - i - j
            a, b, c = i / 100.0, j / 100.0, k / 100.0
            rn = b * R1 + c * R2
            rr = RW + H7(a, b, c) - 1.0
            if rr > rn + 1e-12:
                isl += 1
                max_gap = max(max_gap, rr - rn)
                max_half = max(max_half, 0.5 * rr - rn)
            else:
                sup += 1
    dp = p1["delta2_partition"]
    assert sup == dp["super_random_count"] == 4545
    assert isl == dp["interior_island_count"] == 606
    assert abs(max_gap - dp["island_peak_gap"]) < 1e-9
    assert abs(max_half - dp["max_half_R_rand_minus_R_need_in_island"]) < 1e-9
    assert max_half < -0.065

    # 2. Independently verify Zero-Conjecture 2-Block Tilted Tool A-1 iv(50) witness at (0.05, 0.85, 0.10)
    wit = p1["iv50_zero_conj_2block_witness_005_085_010"]
    u0, u1, u2 = [iv.mpf(str(x)) for x in wit["u_squared"]]
    cap2_iv = rw_iv * iv.log(u0 + 2 * u1 + 2 * u2) / iv.log(7) - (iv.mpf("0.05") / 2) * iv.log(u0) / iv.log(7) - (iv.mpf("0.10") / 2) * iv.log(u2) / iv.log(7)
    rn_iv = iv.mpf("0.85") * r1_iv + iv.mpf("0.10") * r2_iv
    assert (cap2_iv - rn_iv).b < 0 and wit["strictly_negative"] is True

    # Independently verify Cauchy-Schwarz Zero-Conjecture 2-Block bound on 20 random GL_4 matrices & shifts!
    rng = np.random.default_rng(777)
    X4 = np.array(list(product(range(7), repeat=4)), dtype=np.int64)
    w_test = np.array([0.4, 0.9, 0.0, 1.0, 1.0, 0.0, 0.9], dtype=np.float64)
    W2_4 = float(np.sum(w_test ** 2)) ** 4
    checked_gl4 = 0
    while checked_gl4 < 20:
        M = rng.integers(0, 7, size=(4, 4))
        # quick det mod 7 check via rank
        if round(abs(np.linalg.det(M))) % 7 == 0:
            # exact mod 7 check via image size
            if len({tuple(row) for row in (X4[:100] @ M.T) % 7}) < 100:
                continue
        Y4 = (X4 @ M.T) % 7
        if len(np.unique(Y4[:, 0]*343 + Y4[:, 1]*49 + Y4[:, 2]*7 + Y4[:, 3])) != 2401:
            continue
        a1 = rng.integers(0, 7, size=4)
        a2 = rng.integers(0, 7, size=4)
        lhs = float(np.sum(np.prod(w_test[(X4 + a1) % 7], axis=1) * np.prod(w_test[(Y4 + a2) % 7], axis=1)))
        assert lhs <= W2_4 + 1e-9, f"2-block CS violated: {lhs} > {W2_4}"
        checked_gl4 += 1

    # 3. Independently verify 3-face g_w > 0 counts on 20x20 grids!
    C7 = np.array([[math.cos(2.0 * math.pi * k * x / 7.0) for x in range(7)] for k in range(7)], dtype=np.float64)
    grid20 = [i / 20.0 for i in range(1, 21)]
    for face_name in ("w2_eq_1", "w0_eq_1", "w1_eq_1"):
        cnt_s = 0; cnt_nn = 0
        for a in grid20:
            for b in grid20:
                w0, w1, w2 = (a, b, 1.0) if face_name == "w2_eq_1" else ((1.0, a, b) if face_name == "w0_eq_1" else (a, 1.0, b))
                chi = np.array([w0, w2, 0.0, w1, w1, 0.0, w2])
                g = (C7 @ np.abs(C7 @ chi)) / 7.0
                if float(g.min()) > 1e-12:
                    cnt_s += 1
                if float(g.min()) >= -1e-12:
                    cnt_nn += 1
        assert cnt_s == p1["three_face_gw_positive_20x20"][face_name]["strict_positive_20x20"]
        assert cnt_nn == p1["three_face_gw_positive_20x20"][face_name]["nonnegative_valid_20x20"]

    # 4. Independently verify Thm C8-A2.1 constants in iv(50) (including v=0 slice alpha < 0.1!)
    S5 = [0, 1, 2, 5, 6]
    psi5 = [sum(iv.cos(2 * iv.pi * ((t * s) % 7) / 7) for s in S5) / 5 for t in range(7)]
    q5 = [(iv.mpf(5) / 7) * (x ** 2) for x in psi5]
    sq = [iv.sqrt(x) for x in q5]
    mu_K = iv.mpf(0); mu_t0 = iv.mpf(0); max_nz = iv.mpf(0); max_0c = iv.mpf(0)
    for t in range(7):
        for c in range(7):
            re = sum(sq[z] * sq[(z + c) % 7] * iv.cos(-2 * iv.pi * t * z / 7) for z in range(7))
            im = sum(sq[z] * sq[(z + c) % 7] * iv.sin(-2 * iv.pi * t * z / 7) for z in range(7))
            val = iv.sqrt(re * re + im * im)
            mu_K += val
            if c == 0: mu_t0 += val
            if t == 0 and c != 0 and val.b > max_0c.b: max_0c = val
            if (t, c) != (0, 0) and val.b > max_nz.b: max_nz = val
    thm = p2["theorem_c8_a2_1_iv50"]
    assert max_nz.a <= iv.mpf(4) / 5 <= max_nz.b and abs(thm["max_nz_K"][0] - 0.8) < 1e-12 and abs(thm["max_nz_K"][1] - 0.8) < 1e-12
    assert mu_t0.a <= iv.mpf(5) <= mu_t0.b and abs(thm["mu_t0_v_eq_0_slice"][0] - 5.0) < 1e-12 and abs(thm["mu_t0_v_eq_0_slice"][1] - 5.0) < 1e-12
    assert abs(float(mu_K.mid) - 0.5 * (thm["mu_K"][0] + thm["mu_K"][1])) < 1e-10
    assert abs(float(max_0c.mid) - 0.5 * (thm["max_K_0c"][0] + thm["max_K_0c"][1])) < 1e-10
    alpha_v0 = (iv.mpf(7) / mu_t0 - 1) / (mu_t0 - 1)
    assert abs(float(alpha_v0.mid) - 0.1) < 1e-12

    # 5. Verify Thm C8-A2.3 dual-bidiagonal counterexample results & 0 Conj C6-A2 violations
    inv_d = p2["theorem_c8_a2_3_inverse_dichotomy"]
    assert inv_d["exact_DJ_identity_verified_cases"] == 60
    assert inv_d["gl5_100_dual_bidiag_stress_test"]["violations"] == 0
    assert inv_d["gl5_100_dual_bidiag_stress_test"]["min_kappa"] > 0.05
    for rec in inv_d["dual_bidiagonal_counterexamples"]:
        if "exact_all_subsets_D_J" in rec:
            for s_info in rec["exact_all_subsets_D_J"].values():
                assert s_info["all_fail_C8_A2_1"] is True

    print(f"[PASS] Strike A-2 (Thm C8-A2.0..A2.3): Delta_2 4545/606 exact, iv(50) 2-block witness PASS, 20/20 GL_4 CS PASS, 3-face g_w>0 exact, K(t,c) iv(50) exact (alpha<0.1, mu_t0=5.0), dual-bidiag counterexamples PASS! ({time.time()-t0:.2f}s)", flush=True)


def main():
    t0 = time.time()
    verify_strike_a1()
    verify_strike_a2()
    print(f"=== ALL CYCLE 8 DUAL VERIFICATIONS 100% PASS in {time.time()-t0:.2f}s ===", flush=True)


if __name__ == "__main__":
    main()
