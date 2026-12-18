#!/usr/bin/env python3
"""
Standalone Zero-Shared-Code 70-Digit Independent Verifier for Cycle 15 Frontier Certification Suite.
  - ZERO imports from cycle15_frontier_cert.py.
  - ZERO CVXPY dependency (pure 70-digit mpmath + direct generator-matrix/spatial ball replays + exact arithmetic).
  - Runs cleanly under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python -B -W error`.
"""
import itertools
import json
import math
import time
from pathlib import Path

import mpmath as mp
import numpy as np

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
    """Independent generator-matrix construction of EF[5,3]_7 (x3 = x0+2x1+3x2, x4 = 2x0+5x1+3x2 mod 7)."""
    words = []
    for x0, x1, x2 in itertools.product(range(7), repeat=3):
        x3 = (x0 + 2 * x1 + 3 * x2) % 7
        x4 = (2 * x0 + 5 * x1 + 3 * x2) % 7
        words.append((x0, x1, x2, x3, x4))
    return words


def verify_check1_70d_enclosures(data):
    """Independently compute ALL 70-digit constants & EF[5,3]_7^{oplus k} tower intervals via alternate identities."""
    c1 = mp.cos(mp.pi / 7)
    c2 = mp.cos(2 * mp.pi / 7)
    theta7 = 7 * c1 / (1 + c1)
    A2 = 1 + 2 * c2  # independent of 1/(2*cos(3*pi/7))
    theta5 = mp.sqrt(5)

    s1 = data["sec1_nl_fiber_schrijver"]["iv50"]
    assert_enclosed(s1["theta7"], theta7, "s1.theta7")
    assert_enclosed(s1["theta7_sq"], theta7 ** 2, "s1.theta7_sq")
    assert_enclosed(s1["theta7_cube"], theta7 ** 3, "s1.theta7_cube")
    assert_enclosed(s1["ef53_dc_m1_343_over_theta4"], 343 / (theta7 ** 4), "s1.ef53_dc_m1")
    assert_enclosed(s1["ef53_dc_m2_343_over_theta3"], 343 / (theta7 ** 3), "s1.ef53_dc_m2")
    assert_enclosed(s1["theta5"], theta5, "s1.theta5")

    s2 = data["sec2_y2_parity_skew"]["iv50"]
    k0 = 1 + 2 * A2
    k1 = 1 + 2 * A2 * c2
    k3 = 1 - 2 * A2 * c1
    assert abs(1 + 2 * A2 * mp.cos(4 * mp.pi / 7)) < mp.mpf("1e-65")
    assert_enclosed(s2["A2"], A2, "s2.A2")
    assert_enclosed(s2["kA2_hat_0"], k0, "s2.k0")
    assert_enclosed(s2["kA2_hat_1"], k1, "s2.k1")
    assert_enclosed(s2["kA2_hat_3_negative"], k3, "s2.k3")

    # Independently derive r2 = E[Y_2^2]/mu_2^2 for EF[5,3]_7 from the 6 exact nonzero S_{013} dual words
    # (found directly by orthogonality to the 3 generator rows!)
    G_rows = [(1, 0, 0, 1, 2), (0, 1, 0, 2, 5), (0, 0, 1, 3, 3)]
    dual_s013 = []
    for w in itertools.product((0, 1, 3, 4, 6), repeat=5):
        if all(sum(w[j] * g[j] for j in range(5)) % 7 == 0 for g in G_rows):
            dual_s013.append(w)
    assert len(dual_s013) == 7  # 0 + 6 nonzero
    kmap = {0: k0, 1: k1, 6: k1, 3: k3, 4: k3}
    r2 = mp.mpf(0)
    for w in dual_s013:
        pr = mp.mpf(1)
        for c in w:
            pr *= kmap[c] / k0
        r2 += pr ** 2
        if any(c != 0 for c in w):
            assert sum(1 for c in w if c in (3, 4)) % 2 == 1  # pure Odd3!

    s3 = data["sec3_y2_even3_forcing"]["iv50"]
    assert_enclosed(s3["pure_odd3_DKL_ceiling_log2"], mp.log(2), "s3.log2")
    assert_enclosed(s3["ef53_exact_r2_E_Y2sq_over_mu2sq"], r2, "s3.r2")
    assert_enclosed(s3["ef53_exact_var_over_mu2sq"], r2 - 1, "s3.var_rat")
    assert_enclosed(s3["ef53_per_coord_r2_base"], r2 ** (mp.mpf(1) / 5), "s3.r2_base")

    tower = data["sec3_y2_even3_forcing"]["ef53_product_tower_k1_to_8"]
    n_iv = 14
    for k in range(1, 9):
        rk = r2 ** k
        vr = rk - 1
        k3n = (3 * r2 - 2) ** k - 3 * rk + 2
        epn = (vr - 1) / 3
        tk = tower[f"k={k}"]
        assert_enclosed(tk["E_Y2sq_over_mu2sq"], rk, f"tower.k{k}.rk")
        assert_enclosed(tk["var_over_mu2sq"], vr, f"tower.k{k}.vr")
        assert_enclosed(tk["kap3_over_mu2cube"], k3n, f"tower.k{k}.k3")
        assert_enclosed(tk["even_peak_lb_over_mu2"], epn, f"tower.k{k}.ep")
        n_iv += 4
    return n_iv


def verify_check2_fiber_gram_independent(data):
    """Independent direct pairwise replay of Sec 1 Fiber-Exclusion Gram G_a* across all splits (no FFT!)."""
    a_star = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    a5 = (math.sqrt(5.0) - 1.0) / 2.0

    c7_2 = [(0, 0), (0, 3), (1, 5), (2, 1), (2, 3), (3, 6), (4, 2), (4, 4), (5, 0), (6, 5)]
    w3_raw = json.loads(Path("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json").read_text())
    c7_3 = [tuple(int(z) % 7 for z in x) for x in (w3_raw["words"] if isinstance(w3_raw, dict) else w3_raw)]
    ef53 = build_ef53_generator()
    I5 = [(i, (2 * i) % 5) for i in range(5)]
    sh = [(0, 0), (1, 3), (4, 2), (2, 1), (3, 4)]
    I5_4 = [(w1[0], w1[1], (w2[0] + sh[i][0]) % 5, (w2[1] + sh[i][1]) % 5) for i, w1 in enumerate(I5) for w2 in I5]

    for cname, q, n, words in [
        ("C7^2_opt10", 7, 2, c7_2),
        ("C7^3_opt33", 7, 3, c7_3),
        ("EF53_d5_M343", 7, 5, ef53),
        ("C5^2_I5", 5, 2, I5),
        ("C5^4_PrefixTree", 5, 4, I5_4),
    ]:
        lam = a_star if q == 7 else a5
        M = len(words)
        r_vals = []
        for j in range(n):
            # Direct double loop (no NumPy broadcasting!)
            tot_G = 0.0
            for x in words:
                for y in words:
                    ok = True
                    dh = 0
                    for c in range(n):
                        if c == j:
                            continue
                        d = (x[c] - y[c]) % q
                        if d == 0:
                            continue
                        elif d == 1 or d == q - 1:
                            dh += 1
                        else:
                            ok = False
                            break
                    if ok:
                        # Must have x[j] == y[j] or non-edge in C_q!
                        dj = (x[j] - y[j]) % q
                        if x != y:
                            assert dj not in (1, q - 1), f"Edge violation on {cname} split {j}"
                        tot_G += lam ** dh
            r_vals.append(tot_G / M)
        rep = data["sec1_nl_fiber_schrijver"]["replays_m1_all_splits"][cname]
        assert abs(min(r_vals) - rep["R_Ga_min"]) < 1e-11
        assert abs(max(r_vals) - rep["R_Ga_max"]) < 1e-11
        assert abs((sum(r_vals) / n) - rep["R_Ga_mean"]) < 1e-11
    return 5


def verify_check3_spatial_y2_moments(data):
    """Independent ZERO-FFT direct spatial ball summation of Y_2(u) = P_u(A_2) on C7^2, C7^3, EF53."""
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
        # Include zeros for uncovered observers
        vals = list(Y2.values())
        n_zero = N_tot - len(vals)
        mu2 = sum(vals) / N_tot
        var = (sum((v - mu2) ** 2 for v in vals) + n_zero * (mu2 ** 2)) / N_tot
        kap3 = (sum((v - mu2) ** 3 for v in vals) - n_zero * (mu2 ** 3)) / N_tot
        rep2 = data["sec2_y2_parity_skew"]["replays"][cname]
        assert abs(mu2 - rep2["mu2"]) < 1e-10
        assert abs(var - rep2["var_Y2"]) < 1e-9
        assert abs(kap3 - rep2["kap3_Y2"]) < 1e-7
        if cname == "EF53_d5_M343":
            assert abs(kap3) < 1e-8  # EXACT zero skewness verified spatially without FFT!
        # Verify nonnegativity lower bound kap3 >= var*(var - mu2^2)/mu2
        assert kap3 >= (var / mu2) * (var - mu2 ** 2) - 1e-8
    return 3


def verify_check4_z7_triad_arithmetic(data):
    """Independent exhaustive verification of Z_7 S_{013} degree-3 parity theorem & degree-5 counterexample."""
    s013 = {0, 1, 3, 4, 6}
    n_even = 0
    for a, b, c in itertools.product(s013, repeat=3):
        if (a + b + c) % 7 == 0:
            n3 = (1 if a in (3, 4) else 0) + (1 if b in (3, 4) else 0) + (1 if c in (3, 4) else 0)
            assert n3 % 2 == 0, f"Unexpected odd-3 triad {(a, b, c)}"
            n_even += 1
    assert n_even == data["sec2_y2_parity_skew"]["z7_deg3_s013_even3_triads_count"] == 19
    assert data["sec2_y2_parity_skew"]["z7_deg3_s013_odd3_triads_count"] == 0
    w5 = data["sec2_y2_parity_skew"]["z7_deg5_s013_odd3_break_witness"]
    assert len(w5) == 5 and all(v in s013 for v in w5) and sum(w5) % 7 == 0
    assert sum(1 for v in w5 if v in (3, 4)) % 2 == 1
    return 19


def main():
    t0 = time.perf_counter()
    cert_path = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle15_quorum/cycle15_frontier_cert_out.json")
    data = json.loads(cert_path.read_text())
    assert data["meta"]["all_sections_pass"] is True
    assert data["meta"]["k15_1_to_4_compute_spent"] == 0

    n1 = verify_check1_70d_enclosures(data)
    n2 = verify_check2_fiber_gram_independent(data)
    n3 = verify_check3_spatial_y2_moments(data)
    n4 = verify_check4_z7_triad_arithmetic(data)

    dt = time.perf_counter() - t0
    print(f"[ALL_PASS 4/4] Zero-shared-code 70-digit Cycle 15 Frontier verification PASSED in {dt:.3f}s")
    print(f"  Check 1 (70-digit iv(50) enclosures + EF53 tower k=1..8): {n1} intervals PASS (pad=1e-47)")
    print(f"  Check 2 (Direct no-FFT Fiber-Exclusion Gram all m=1 splits): {n2} physical codes PASS (err < 1e-11)")
    print(f"  Check 3 (Zero-FFT spatial ball summation of Y_2 moments): {n3} C_7 codes PASS (EF53 kap3 == 0)")
    print(f"  Check 4 (Exhaustive Z_7 S_{{013}} deg-3 parity + deg-5 break): {n4} even / 0 odd triads PASS")


if __name__ == "__main__":
    main()
