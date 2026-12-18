#!/usr/bin/env python3
"""
Standalone Zero-Shared-Code 70-Digit Independent Verifier for Cycle 16 Frontier Certification Suite.
  - ZERO imports from cycle16_frontier_cert.py.
  - ZERO CVXPY and ZERO FFT (pure 70-digit mpmath + direct spatial ball summation & direct spatial 3-AP!).
  - Runs cleanly under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python -B -W error`.
"""
import itertools
import json
import math
import time
from pathlib import Path

import mpmath as mp

mp.mp.dps = 70


def assert_enclosed(iv_pair, exact_val, label, pad="1e-47"):
    lo = mp.mpf(iv_pair[0])
    hi = mp.mpf(iv_pair[1])
    p = mp.mpf(pad)
    assert lo <= hi, f"{label}: inverted interval [{lo}, {hi}]"
    assert lo - p <= exact_val <= hi + p, (
        f"{label}: exact={mp.nstr(exact_val, 55)} outside [{mp.nstr(lo, 55)}, {mp.nstr(hi, 55)}]"
    )


def build_ef53_generator():
    words = []
    for x0, x1, x2 in itertools.product(range(7), repeat=3):
        x3 = (x0 + 2 * x1 + 3 * x2) % 7
        x4 = (2 * x0 + 5 * x1 + 3 * x2) % 7
        words.append((x0, x1, x2, x3, x4))
    return words


def verify_check1_70d_enclosures(data):
    """Independently compute ALL 26 iv(50) intervals at 70-digit precision via alternate algebraic forms."""
    c1 = mp.cos(mp.pi / 7)
    c2 = mp.cos(2 * mp.pi / 7)
    theta7 = 7 * c1 / (1 + c1)
    # Alternate cubic-polynomial root form for A2: A2^3 - 2*A2^2 - A2 + 1 = 0, A2 = 1 + 2*cos(2*pi/7)
    A2 = 1 + 2 * c2
    assert abs(A2 ** 3 - 2 * A2 ** 2 - A2 + 1) < mp.mpf("1e-65")

    # Independent polynomial expressions for kA2_hat(+-3) = 2 - A2^2 and kA2_hat(+-1) = 1 - A2 + A2^2!
    k0 = 1 + 2 * A2
    k1 = 1 - A2 + A2 ** 2
    k3 = 2 - A2 ** 2
    q3 = (k3 / k0) ** 2
    q1 = k1 / k0
    assert abs((q3 + q1) - 1) < mp.mpf("1e-65")

    s1 = data["sec1_galois_y2_3ap"]["iv50"]
    assert_enclosed(s1["q3_kA2_hat_3_sq_ratio"], q3, "s1.q3")
    assert_enclosed(s1["q1_kA2_hat_1_ratio"], q1, "s1.q1")
    assert_enclosed(s1["gamma_1d_galois_decay"], q3 * q1, "s1.gamma_1d")

    def ck(k):
        return (1 + 2 * (A2 ** k)) / (k0 ** k)

    c2_v, c3_v, c4_v, c6_v = ck(2), ck(3), ck(4), ck(6)
    assert abs(c3_v - mp.mpf(1) / 7) < mp.mpf("1e-65")

    s2 = data["sec2_crater_p6_phase_transition"]["iv50"]
    assert_enclosed(s2["c2"], c2_v, "s2.c2")
    assert_enclosed(s2["c3_exact_1_over_7"], mp.mpf(1) / 7, "s2.c3")
    assert_enclosed(s2["c4"], c4_v, "s2.c4")
    assert_enclosed(s2["c6"], c6_v, "s2.c6")

    R6_g = 7 * (c2_v ** (mp.mpf(3) / 4))
    R6_24 = 7 * ((c2_v * c4_v) ** (mp.mpf(1) / 5))
    R6_33 = mp.mpf(7) ** (mp.mpf(3) / 5)
    R6_6 = 7 * (c6_v ** (mp.mpf(1) / 6))
    R4_g = 7 * (c2_v ** (mp.mpf(2) / 3))
    R8_g = 7 * (c2_v ** (mp.mpf(4) / 5))
    assert_enclosed(s2["R6_gauss_star"], R6_g, "s2.R6_g")
    assert_enclosed(s2["R6_24_star"], R6_24, "s2.R6_24")
    assert_enclosed(s2["R6_33_star_exact_7pow3over5"], R6_33, "s2.R6_33")
    assert_enclosed(s2["R6_6_star"], R6_6, "s2.R6_6")
    assert_enclosed(s2["R4_gauss_star_above_theta7"], R4_g, "s2.R4_g")
    assert_enclosed(s2["R8_gauss_star_below_Rach"], R8_g, "s2.R8_g")

    b_wn = 7 * c2_v / theta7
    cr_th = theta7 / 7
    g6_th = b_wn ** 3
    k24_th = b_wn * (343 * c4_v / (theta7 ** 3))
    k33_th = (49 * c3_v / (theta7 ** 2)) ** 2
    k6_th = (7 ** 5) * c6_v / (theta7 ** 5)
    assert_enclosed(s2["b_WN_A2_at_theta7"], b_wn, "s2.b_wn")
    assert_enclosed(s2["crater_base_at_theta7"], cr_th, "s2.cr_th")
    assert_enclosed(s2["gauss6_base_at_theta7"], g6_th, "s2.g6_th")
    assert_enclosed(s2["k2k4_base_at_theta7"], k24_th, "s2.k24_th")
    assert_enclosed(s2["k3sq_base_at_theta7"], k33_th, "s2.k33_th")
    assert_enclosed(s2["k6_base_at_theta7"], k6_th, "s2.k6_th")
    assert_enclosed(s2["crater_over_gauss6_ratio_at_theta7"], cr_th / g6_th, "s2.cr_over_g6")
    assert_enclosed(s2["forced_subgauss_var_base_at_theta7"], cr_th ** (mp.mpf(1) / 3), "s2.forced_var")
    assert_enclosed(s2["p_star_A2"], 2 * mp.log(cr_th) / mp.log(b_wn), "s2.p_star")

    # Independent root check of b_WN(t) = 1: 7(1+2t^2) = theta7(1+2t)^2
    qa, qb, qc = 14 - 4 * theta7, -4 * theta7, 7 - theta7
    disc = mp.sqrt(qb ** 2 - 4 * qa * qc)
    assert_enclosed(s2["K16_1_bWN_lt_1_t_lo"], (-qb - disc) / (2 * qa), "s2.t_lo")
    assert_enclosed(s2["K16_1_bWN_lt_1_t_hi"], (-qb + disc) / (2 * qa), "s2.t_hi")
    assert_enclosed(s2["C5_t1_crater_base"], mp.sqrt(5) / 5, "s2.c5_cr")
    assert_enclosed(s2["C5_t1_gauss6_base"], (mp.sqrt(5) / 3) ** 3, "s2.c5_g6")
    return 26


def verify_check2_spatial_galois_3ap(data):
    """Direct ZERO-FFT spatial evaluation of E_{x,u}[Y_2(x-u) Y_2(x) Y_2(x+u)] on C7^2 & C7^3 + Lambda_3(C)."""
    A2 = 1.0 + 2.0 * math.cos(2.0 * math.pi / 7.0)
    c7_2 = [(0, 0), (0, 3), (1, 5), (2, 1), (2, 3), (3, 6), (4, 2), (4, 4), (5, 0), (6, 5)]
    w3_raw = json.loads(Path("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json").read_text())
    c7_3 = [tuple(int(z) % 7 for z in x) for x in (w3_raw["words"] if isinstance(w3_raw, dict) else w3_raw)]

    for cname, n, words in [("C7^2_opt10", 2, c7_2), ("C7^3_opt33", 3, c7_3)]:
        N_tot = 7 ** n
        Y2 = {}
        for x in words:
            for s in itertools.product((-1, 0, 1), repeat=n):
                u = tuple((x[j] - s[j]) % 7 for j in range(n))
                dh = sum(1 for v in s if v != 0)
                Y2[u] = Y2.get(u, 0.0) + (A2 ** dh)
        mu2 = sum(Y2.values()) / N_tot
        # Direct double spatial loop over all (x, u) in Z_7^n x Z_7^n (49^2 = 2401 for n=2, 343^2 = 117649 for n=3!)
        all_pts = list(itertools.product(range(7), repeat=n))
        ap3_sum = 0.0
        for x in all_pts:
            yx = Y2.get(x, 0.0)
            if yx == 0.0:
                continue
            for u in all_pts:
                xm = tuple((x[j] - u[j]) % 7 for j in range(n))
                xp = tuple((x[j] + u[j]) % 7 for j in range(n))
                ap3_sum += Y2.get(xm, 0.0) * yx * Y2.get(xp, 0.0)
        ap3_mean = ap3_sum / (N_tot ** 2)
        c3_dev = ap3_mean / (mu2 ** 3) - 1.0
        rep = data["sec1_galois_y2_3ap"]["replays"][cname]
        assert abs(c3_dev - rep["C3_Y2_dev"]) < 1e-11

        # Direct 3-AP count Lambda_3(C) without FFT + forbidden {0,+-3}^n\{0} step check
        wset = set(words)
        lam3 = 0
        for x in words:
            for y in words:
                # x - u = y => u = x - y => x + u = 2x - y
                z = tuple((2 * x[j] - y[j]) % 7 for j in range(n))
                if z in wset:
                    lam3 += 1
                    u = tuple((x[j] - y[j]) % 7 for j in range(n))
                    if any(v != 0 for v in u):
                        assert not all(v in (0, 3, 4) for v in u), "Forbidden {0,+-3}^n 3-AP found!"
        assert abs(lam3 - rep["Lambda3_C"]) < 1e-9
    return 2


def verify_check3_spatial_p4p6_crater(data):
    """Direct ZERO-FFT spatial ball summation of m2, m4, m6, crater4, crater6 on C7^2, C7^3, EF53."""
    A2 = 1.0 + 2.0 * math.cos(2.0 * math.pi / 7.0)
    c7_2 = [(0, 0), (0, 3), (1, 5), (2, 1), (2, 3), (3, 6), (4, 2), (4, 4), (5, 0), (6, 5)]
    w3_raw = json.loads(Path("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json").read_text())
    c7_3 = [tuple(int(z) % 7 for z in x) for x in (w3_raw["words"] if isinstance(w3_raw, dict) else w3_raw)]
    ef53 = build_ef53_generator()

    for cname, n, words in [("C7^2_opt10", 2, c7_2), ("C7^3_opt33", 3, c7_3), ("EF53_d5_M343", 5, ef53)]:
        N_tot = 7 ** n
        Y2 = {}
        for x in words:
            for s in itertools.product((-1, 0, 1), repeat=n):
                u = tuple((x[j] - s[j]) % 7 for j in range(n))
                dh = sum(1 for v in s if v != 0)
                Y2[u] = Y2.get(u, 0.0) + (A2 ** dh)
        mu2 = sum(Y2.values()) / N_tot
        n_zero = N_tot - len(Y2)
        m2 = (sum((v / mu2 - 1.0) ** 2 for v in Y2.values()) + n_zero) / N_tot
        m4 = (sum((v / mu2 - 1.0) ** 4 for v in Y2.values()) + n_zero) / N_tot
        m6 = (sum((v / mu2 - 1.0) ** 6 for v in Y2.values()) + n_zero) / N_tot
        cr4 = sum((Y2[x] / mu2 - 1.0) ** 4 for x in words) / N_tot
        cr6 = sum((Y2[x] / mu2 - 1.0) ** 6 for x in words) / N_tot

        rep = data["sec3_crater_parity_p4p6"]["replays"][cname]
        assert abs(m2 - rep["m2"]) < 1e-11
        assert abs(m4 - rep["m4"]) < 1e-11
        assert abs(m6 - rep["m6"]) < 1e-11
        assert abs(cr4 - rep["crater_m4"]) < 1e-11
        assert abs(cr6 - rep["crater_m6"]) < 1e-11
        if cname == "EF53_d5_M343":
            # Verify EF53 has ZERO dual words in {0,+-1}^5\{0} directly against generator rows!
            G_rows = [(1, 0, 0, 1, 2), (0, 1, 0, 2, 5), (0, 0, 1, 3, 3)]
            for eta in itertools.product((0, 1, 6), repeat=5):
                if any(v != 0 for v in eta):
                    assert any(sum(eta[j] * g[j] for j in range(5)) % 7 != 0 for g in G_rows)
    return 3


def verify_check4_deg4_odd3_arithmetic(data):
    """Exhaustive check of Z_7 S_{013} deg-4 odd-3 4-tuples & Galois 1D support intersection."""
    s013 = (0, 1, 3, 4, 6)
    inter = sorted(r for r in s013 if ((-2 * r) % 7) in s013)
    assert inter == data["sec1_galois_y2_3ap"]["galois_1d_support_intersection"] == [0, 3, 4]
    odd4 = [
        [a, b, c, d]
        for a, b, c, d in itertools.product(s013, repeat=4)
        if (a + b + c + d) % 7 == 0 and sum(1 for v in (a, b, c, d) if v in (3, 4)) % 2 == 1
    ]
    assert len(odd4) == data["sec3_crater_parity_p4p6"]["z7_s013_deg4_odd3_count"] == 8
    return len(odd4)


def main():
    t0 = time.perf_counter()
    cert_path = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle16_quorum/cycle16_frontier_cert_out.json")
    data = json.loads(cert_path.read_text())
    assert data["meta"]["all_sections_pass"] is True
    assert data["meta"]["k16_1_compute_spent"] == 0

    n1 = verify_check1_70d_enclosures(data)
    n2 = verify_check2_spatial_galois_3ap(data)
    n3 = verify_check3_spatial_p4p6_crater(data)
    n4 = verify_check4_deg4_odd3_arithmetic(data)

    dt = time.perf_counter() - t0
    print(f"[ALL_PASS 4/4] Zero-shared-code 70-digit Cycle 16 Frontier verification PASSED in {dt:.3f}s")
    print(f"  Check 1 (70-digit iv(50) enclosures + c3==1/7 + q3+q1==1): {n1} intervals PASS (pad=1e-47)")
    print(f"  Check 2 (Direct zero-FFT spatial E[Y2(x-u)Y2(x)Y2(x+u)] & 3-AP): {n2} C_7 codes PASS (err < 1e-11)")
    print(f"  Check 3 (Direct zero-FFT spatial m2,m4,m6 & crater + EF53 {{0,+-1}}^5 check): {n3} C_7 codes PASS")
    print(f"  Check 4 (Exhaustive Z_7 S_{{013}} Galois intersection & deg-4 odd3): {n4} tuples PASS")


if __name__ == "__main__":
    main()
