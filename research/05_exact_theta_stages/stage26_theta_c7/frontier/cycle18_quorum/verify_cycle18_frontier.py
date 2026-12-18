#!/usr/bin/env python3
r"""
Independent Zero-Shared-Code Verifier for Stage 26 Cycle 18 Frontier Track
Directory: research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle18_quorum/

Zero imports from cycle18_frontier_cert.py, ZERO LP/ADMM/CVXPY/scipy solvers,
ZERO trig calls in Check 1 & Check 2 (70-digit algebraic cubic Newton roots only!):
  Check 1: 70-digit algebraic cubic (8 c^3 - 4 c^2 - 4 c + 1 = 0) verification of ALL
           iv(55) constants + Gate #104 M_3 star-shear 4-pair exact regression.
  Check 2: Pure zero-FFT, zero-trig analytical verification of d=3 (induced C_7 line V_1)
           and d=4 (2D subspace V_2 + closed-form non-negative PSD Schrijver witness X_Lov^3).
  Check 3: Independent 1-FFT zero-solver audit of all 4 exported sparse H_{d-1} dual
           witnesses at d=5, 6 (M5_ut Lov & Sch, M6_full Lov, M6_bidiag Sch) + M5_jord contrast.
  Check 4: Pure brute-force spatial audit of K18-1 (C5_G1PT 100% hole-intersection coverage),
           K18-B1-Final (order-3 Galois triangle + 6-orbit disjointness + EF53 triples),
           and strict 4-pair invariance F < 1 on all 5 staircase matrices.
"""
import json
import time
from itertools import product
from pathlib import Path
import numpy as np
import mpmath as mp

CERT_JSON = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle18_quorum/cycle18_frontier_cert_out.json")


def newton_cos_pi_over_7():
    """Solve 8 c^3 - 4 c^2 - 4 c + 1 = 0 for c = cos(pi/7) in 75-digit mpmath (ZERO trig!)."""
    mp.mp.dps = 75
    c = mp.mpf("0.9009688679024191")
    for _ in range(12):
        f = 8 * c**3 - 4 * c**2 - 4 * c + 1
        df = 24 * c**2 - 8 * c - 4
        c = c - f / df
    assert abs(8 * c**3 - 4 * c**2 - 4 * c + 1) < mp.mpf("1e-70")
    assert mp.mpf("0.9009") < c < mp.mpf("0.9010")
    return c


def check_enclosure(iv_pair_str, true_val, label, pad=mp.mpf("1e-47")):
    lo = mp.mpf(iv_pair_str[0])
    hi = mp.mpf(iv_pair_str[1])
    assert lo <= hi, f"{label}: inverted interval"
    assert lo - pad <= true_val <= hi + pad, (
        f"{label}: true={mp.nstr(true_val, 30)} outside [{iv_pair_str[0]}, {iv_pair_str[1]}]"
    )
    assert (hi - lo) < mp.mpf("1e-44"), f"{label}: interval too wide ({mp.nstr(hi - lo, 8)})"


def inv_mod7(mat):
    M = [[int(x) % 7 for x in row] for row in mat]
    d = len(M)
    aug = [M[r][:] + [1 if c == r else 0 for c in range(d)] for r in range(d)]
    for col in range(d):
        piv = next(r for r in range(col, d) if aug[r][col] != 0)
        aug[col], aug[piv] = aug[piv], aug[col]
        inv_p = pow(aug[col][col], 5, 7)
        aug[col] = [(v * inv_p) % 7 for v in aug[col]]
        for r in range(d):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                aug[r] = [(aug[r][j] - fac * aug[col][j]) % 7 for j in range(2 * d)]
    out = [row[d:] for row in aug]
    for r in range(d):
        for c in range(d):
            s = sum(M[r][k] * out[k][c] for k in range(d)) % 7
            assert s == (1 if r == c else 0)
    return out


def verify_L0_is_1(M_list):
    M = np.asarray(M_list, dtype=int) % 7
    d = M.shape[0]
    b1 = np.array(list(product((-1, 0, 1), repeat=d)), dtype=int) % 7
    vM = (b1 @ M) % 7
    hits = int(np.sum(np.all((vM <= 1) | (vM == 6), axis=1)))
    assert hits == 1, f"L_0(M) = {hits} != 1"


def build_SM_from_M(M_list):
    M = np.asarray(M_list, dtype=int) % 7
    d = M.shape[0]
    b1 = np.array(list(product((-1, 0, 1), repeat=d)), dtype=int) % 7
    vM = (b1 @ M) % 7
    pows = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=int)
    mask = np.zeros(7 ** d, dtype=bool)
    for u in b1:
        mask[((vM + u[None, :]) % 7) @ pows] = True
    return mask


def eval_4pair_alg(M_list, vec_mp):
    d = len(M_list)
    tot = mp.mpf(0)
    for x in product(range(7), repeat=d):
        p = mp.mpf(1)
        for j in range(d):
            p *= vec_mp[x[j]]
        for i in range(d):
            yi = sum(M_list[i][k] * x[k] for k in range(d)) % 7
            p *= vec_mp[yi]
        tot += p
    return tot


def main():
    t0 = time.perf_counter()
    data = json.loads(CERT_JSON.read_text())
    assert data["ALL_PASS"] is True and data["cycle"] == 18

    # =========================================================================
    # CHECK 1: 70-digit Algebraic Cubic Enclosures (ZERO trig!) + #104 M_3
    # =========================================================================
    c = newton_cos_pi_over_7()  # cos(pi/7)
    # Exact algebraic cosines cos(2pi r / 7) from c = cos(pi/7):
    # cos(2pi/7) = 2c^2 - 1, cos(4pi/7) = 2(2c^2-1)^2 - 1, cos(6pi/7) = -c
    c2 = 2 * c**2 - 1
    c4 = 2 * c2**2 - 1
    c6 = -c
    cos7 = [mp.mpf(1), c2, c4, c6, c6, c4, c2]
    assert abs(sum(cos7)) < mp.mpf("1e-70")

    th7 = 7 * c / (1 + c)
    th7c = 7 / th7
    F0 = (th7 ** 2) / 7
    p0_1d = th7c ** 2
    xhat3 = (7 - th7) / 2
    X1 = [
        mp.mpf(1),
        mp.mpf(0),
        (th7 + 2 * xhat3 * cos7[6]) / 7,
        (th7 + 2 * xhat3 * cos7[2]) / 7,
    ]
    X1_z7 = [X1[min(r, 7 - r)] for r in range(7)]
    assert abs((th7 + 2 * xhat3 * cos7[3]) / 7) < mp.mpf("1e-70")

    s1 = data["sec1_18b_zero_sprawl_seals"]
    s2 = data["sec2_utk_zerogap_and_staircase_barrier"]
    s3 = data["sec3_18a1_factorization_and_4pair"]

    check_enclosure(s1["beta_max_c7_iv"], mp.log(3 * th7 / 7) / mp.log(3), "beta_max_c7")
    check_enclosure(s1["beta_max_c5_iv"], mp.log(3 / mp.sqrt(5)) / mp.log(3), "beta_max_c5")
    check_enclosure(s1["pack_c7_iv"], 2 * th7 / 7, "pack_c7")
    check_enclosure(s1["pack_c5_iv"], 2 * mp.sqrt(5) / 5, "pack_c5")
    check_enclosure(s1["doubling_A_c7_iv"], 7 / (2 * th7), "doubling_A")
    assert s1["k18_1_compute_spent"] == 0 and s1["k18_b1_compute_spent"] == 0
    assert s1["k18_b2_compute_spent"] == 0 and s1["k18_a3_compute_spent"] == 0

    check_enclosure(s2["F0_iv"], F0, "F0")
    check_enclosure(s2["th7_iv"], th7, "th7")
    check_enclosure(s2["th7c_iv"], th7c, "th7c")
    check_enclosure(s2["p0_1d_iv"], p0_1d, "p0_1d")
    for k in range(4):
        check_enclosure(s2["X1_Lov_iv"][k], X1[k], f"X1_Lov[{k}]")
    check_enclosure(s2["exact_d3_M3_jord"]["tgt3_F0_th7c_iv"], F0 * th7c, "tgt3")
    check_enclosure(s2["exact_d4_M4_jord"]["tgt4_F0sq_th7c_iv"], (F0**2) * th7c, "tgt4")
    check_enclosure(s2["tgt5_F0_3_th7c_iv"], (F0**3) * th7c, "tgt5")
    check_enclosure(s2["tgt6_F0_4_th7c_iv"], (F0**4) * th7c, "tgt6")
    check_enclosure(s3["no_factorized_lift_ceiling_1d_iv"], p0_1d, "no_fact_1d")
    check_enclosure(s3["clique_seed_gap_p0_minus_4_iv"], p0_1d - 4, "clique_gap")

    # Algebraic Gate #104 M_3 regression (zero trig!)
    S5_mp = [abs(1 + 2 * cos7[r] + 2 * cos7[(2 * r) % 7]) / mp.sqrt(35) for r in range(7)]
    SD_mp = [sum(S5_mp[x] * cos7[(u * x) % 7] for x in range(7)) / mp.sqrt(7) for u in range(7)]
    M3_104 = [[1, 0, 0], [1, 1, 0], [1, 0, 1]]
    M3_104_inv = inv_mod7(M3_104)
    M3_104_T = [[M3_104[c_i][r_i] for c_i in range(3)] for r_i in range(3)]
    M3_104_invT = [[M3_104_inv[c_i][r_i] for c_i in range(3)] for r_i in range(3)]

    f_m3 = eval_4pair_alg(M3_104, S5_mp)
    f_m3inv = eval_4pair_alg(M3_104_inv, S5_mp)
    f_m3T = eval_4pair_alg(M3_104_T, SD_mp)
    f_m3invT = eval_4pair_alg(M3_104_invT, SD_mp)
    f_m3_wrong = eval_4pair_alg(M3_104_T, S5_mp)
    assert abs(f_m3 - f_m3inv) < mp.mpf("1e-65")
    assert abs(f_m3 - f_m3T) < mp.mpf("1e-65")
    assert abs(f_m3 - f_m3invT) < mp.mpf("1e-65")
    assert (f_m3 - f_m3_wrong) > mp.mpf("0.01152")
    reg = s3["regression_104_M3"]
    check_enclosure(reg["F_M3_S5_iv"], f_m3, "#104 F_M3_S5")
    check_enclosure(reg["F_M3inv_S5_iv"], f_m3inv, "#104 F_M3inv_S5")
    check_enclosure(reg["F_M3T_SD_iv"], f_m3T, "#104 F_M3T_SD")
    check_enclosure(reg["F_M3invT_SD_iv"], f_m3invT, "#104 F_M3invT_SD")
    check_enclosure(reg["F_M3T_S5_WRONG_PAIR_iv"], f_m3_wrong, "#104 F_M3T_S5_wrong")
    check_enclosure(reg["asymmetry_gap_iv"], f_m3 - f_m3_wrong, "#104 gap")
    print("[CHECK 1 PASS] 70-digit algebraic cubic (ZERO trig!) enclosures + #104 M_3 verified (<1e-47).")

    # =========================================================================
    # CHECK 2: Pure Zero-FFT, Zero-Trig Analytical d=3 & d=4 X_Lov^3 Proofs
    # =========================================================================
    d3 = s2["exact_d3_M3_jord"]
    verify_L0_is_1(d3["M"])
    sm3 = build_SM_from_M(d3["M"])
    g1, g2, g3 = d3["V1_generator"]
    pat3 = [bool(sm3[((t * g1) % 7) * 49 + ((t * g2) % 7) * 7 + ((t * g3) % 7)]) for t in range(7)]
    assert pat3 == [True, True, False, False, False, False, True]
    f3_sum = sum(X1_z7)
    assert abs(f3_sum - F0 * th7c) < mp.mpf("1e-65")
    check_enclosure(d3["f3_sum_iv"], f3_sum, "d3 f3_sum")

    d4 = s2["exact_d4_M4_jord"]
    verify_L0_is_1(d4["M"])
    sm4 = build_SM_from_M(d4["M"])
    c1_v, c2_v = d4["V2_a_coeffs"]
    f4_grid = [[mp.mpf(0) for _ in range(7)] for _ in range(7)]
    edge_cnt = 0
    for i in range(7):
        for j in range(7):
            a = (c1_v * i + c2_v * j) % 7
            idx4 = i * 343 + j * 49 + a * 7 + ((-a) % 7)
            val = X1_z7[i] * X1_z7[(2 * i + j) % 7] * X1_z7[(2 * j) % 7]
            f4_grid[i][j] = val
            if i == 0 and j == 0:
                assert abs(val - 1) < mp.mpf("1e-70")
            elif sm4[idx4]:
                edge_cnt += 1
                assert val == 0, f"f4 nonzero on edge {(i,j)}: {val}"
            else:
                assert val >= 0, f"f4 negative (not Schrijver!) at {(i,j)}: {val}"
    assert edge_cnt == 26
    # Pure algebraic 49-pt 2D DFT (ZERO FFT, ZERO trig!)
    min_hat = mp.mpf("1e9")
    for k1 in range(7):
        for k2 in range(7):
            s_hat = mp.mpf(0)
            for i in range(7):
                for j in range(7):
                    s_hat += f4_grid[i][j] * cos7[(k1 * i + k2 * j) % 7]
            if s_hat < min_hat:
                min_hat = s_hat
            assert s_hat >= -mp.mpf("1e-60"), f"f4_hat negative at {(k1,k2)}: {s_hat}"
    f4_sum = sum(f4_grid[i][j] for i in range(7) for j in range(7))
    assert abs(f4_sum - (F0**2) * th7c) < mp.mpf("1e-65")
    check_enclosure(d4["f4_sum_iv"], f4_sum, "d4 f4_sum")
    print(f"[CHECK 2 PASS] Zero-FFT d=3 exact C_7 & d=4 exact X_Lov^3 Schrijver = {mp.nstr(f4_sum, 12)} (26 edges, min_hat={mp.nstr(min_hat, 4)}).")

    # =========================================================================
    # CHECK 3: 1-FFT Zero-Solver Audit of Exported Sparse d=5 & d=6 Dual Witnesses
    # =========================================================================
    witness_specs = [
        ("cert_d5_M5_ut_Lov", False, 8.195),
        ("cert_d5_M5_ut_Sch", True, 8.135),
        ("cert_d6_M6_full_Lov", False, 12.75),
        ("cert_d6_M6_bidiag_Sch", True, 12.64),
    ]
    for key, is_sch, floor_val in witness_specs:
        entry = s2[key]
        M_mat = entry["M"]
        d = len(M_mat)
        assert entry["d"] == d and entry["schrijver"] is is_sch
        verify_L0_is_1(M_mat)
        sm = build_SM_from_M(M_mat)
        # Build H_{d-1} = {x_{d-1} + x_d = 0} edge mask directly
        N_H = 7 ** (d - 1)
        mask_S_H = np.zeros(N_H, dtype=bool)
        for idx_h in range(N_H):
            # Decode (x_0, ..., x_{d-2}) base 7, set x_{d-1} = (-x_{d-2}) mod 7
            x_last = idx_h % 7
            idx_full = idx_h * 7 + ((-x_last) % 7)
            mask_S_H[idx_h] = sm[idx_full]
        f_flat = np.zeros(N_H, dtype=np.float64)
        f_flat[0] = 1.0
        for idx_i, val_v in entry["sparse_H_witness"]:
            assert 0 < idx_i < N_H
            assert not mask_S_H[idx_i], f"{key}: exported nonzero at edge {idx_i}!"
            if is_sch:
                assert val_v >= 0.0, f"{key}: negative Schrijver entry {val_v}!"
            f_flat[idx_i] = float(val_v)
        # Verify f is even (real FFT) and PSD in ONE FFT!
        f_grid = f_flat.reshape((7,) * (d - 1))
        f_hat = np.fft.fftn(f_grid)
        max_imag = float(np.max(np.abs(f_hat.imag)))
        min_real = float(np.min(f_hat.real))
        assert max_imag < 1e-7, f"{key}: witness not symmetric (max_imag={max_imag})"
        assert min_real >= -1e-10, f"{key}: PSD violated (min_f_hat={min_real})"
        lb_rec = float(np.sum(f_flat))
        assert abs(lb_rec - entry["lb_certified"]) < 1e-9, f"{key}: sum mismatch {lb_rec} vs {entry['lb_certified']}"
        assert lb_rec >= floor_val, f"{key}: {lb_rec} < floor {floor_val}"
    # Verify M5_jord contrast cap <= 7.0001
    c_j5 = s2["contrast_d5_M5_jord_H4_cap7"]
    verify_L0_is_1(c_j5["M"])
    assert c_j5["ub_H_est"] <= 7.0001
    print("[CHECK 3 PASS] All 4 exported sparse d=5,6 H_{d-1} dual witnesses independently verified in 1 FFT (0 solver!).")

    # =========================================================================
    # CHECK 4: Brute-Force Spatial K18-1, K18-B1-Final, & 5-Matrix 4-Pair Audit
    # =========================================================================
    # 4A: Pure integer brute-force C5_G1PT_d4 hole-intersection coverage (zero FFT!)
    c5_2 = [(x, (2 * x) % 5) for x in range(5)]
    shifts5 = [(0, 0), (1, 0), (0, 2), (3, 1), (2, 4)]
    c5_pt = [
        (a[0], a[1], (b[0] + shifts5[i][0]) % 5, (b[1] + shifts5[i][1]) % 5)
        for i, a in enumerate(c5_2) for b in c5_2
    ]
    # Check C5_G1PT is a valid independent set of C_5^4
    for p_i in range(len(c5_pt)):
        for p_j in range(p_i + 1, len(c5_pt)):
            diffs = [min((c5_pt[p_i][k] - c5_pt[p_j][k]) % 5, (c5_pt[p_j][k] - c5_pt[p_i][k]) % 5) for k in range(4)]
            assert max(diffs) >= 2
    for ax in range(4):
        other = [k for k in range(4) if k != ax]
        covs = []
        for z in range(5):
            cz = [tuple(pt[k] for k in other) for pt in c5_pt if pt[ax] == z]
            assert len(cz) == 5
            cov = set()
            for c0, c1, c2 in cz:
                for d0, d1, d2 in product((-1, 0, 1), repeat=3):
                    cov.add(((c0 + d0) % 5, (c1 + d1) % 5, (c2 + d2) % 5))
            covs.append(cov)
        all_3d = set(product(range(5), repeat=3))
        for z in range(5):
            h_prev = all_3d - covs[(z - 1) % 5]
            h_curr = all_3d - covs[z]
            h_next = all_3d - covs[(z + 1) % 5]
            assert len(h_prev & h_next) == s1["c5_g1pt_d4_all_axes"][f"axis_{ax}"]["H_prev_and_next_sizes"][z]
            assert len(h_prev & h_curr & h_next) == 0

    # 4B: K18-B1-Final Galois triangle + 6-orbit disjointness + EF53 triples
    tri = s1["galois_n2_indep_triangle"]
    for i in range(3):
        for j in range(i + 1, 3):
            assert max(min((tri[i][k] - tri[j][k]) % 7, (tri[j][k] - tri[i][k]) % 7) for k in range(2)) >= 2
    assert all((tri[0][k] + 2 * tri[1][k] + 4 * tri[2][k]) % 7 == 0 for k in range(2))
    for r in range(1, 7):
        assert len({(s * m * r) % 7 for s in (1, 6) for m in (1, 2, 4)}) == 6
    ef53_pts = {
        (x0, x1, x2, (x0 + 2 * x1 + 3 * x2) % 7, (2 * x0 + 5 * x1 + 3 * x2) % 7)
        for x0 in range(7) for x1 in range(7) for x2 in range(7)
    }
    assert len(ef53_pts) == 343
    # Verify (5a + 3b) in EF53 for all a, b in EF53 (so a + 2b + 4c == 0)
    assert all(tuple((5 * a[k] + 3 * b[k]) % 7 for k in range(5)) in ef53_pts for a in ef53_pts for b in ef53_pts)

    # 4C: Independent 5-matrix 4-pair strict kill < 1 verification
    S5_f = np.array([float(v) for v in S5_mp], dtype=np.float64)
    SD_f = np.array([float(v) for v in SD_mp], dtype=np.float64)
    M_lookup = {
        "M3_jord": s2["exact_d3_M3_jord"]["M"],
        "M4_jord": s2["exact_d4_M4_jord"]["M"],
        "M5_ut": s2["cert_d5_M5_ut_Lov"]["M"],
        "M6_bidiag": s2["cert_d6_M6_bidiag_Sch"]["M"],
        "M6_full": s2["cert_d6_M6_full_Lov"]["M"],
    }
    for nm, M_list in M_lookup.items():
        rec = s3["staircase_4pair_checks"][nm]
        M_arr = np.asarray(M_list, dtype=int) % 7
        Minv = np.asarray(inv_mod7(M_list), dtype=int)
        d_m = M_arr.shape[0]
        pts = np.array(list(product(range(7), repeat=d_m)), dtype=int)
        vals = []
        for mat, vec in [(M_arr, SD_f), (Minv, SD_f), (M_arr.T, S5_f), (Minv.T, S5_f)]:
            img = (pts @ mat.T) % 7
            vals.append(float(np.sum(np.prod(vec[pts], axis=1) * np.prod(vec[img], axis=1))))
        assert max(vals) - min(vals) < 1e-12
        assert abs(vals[0] - rec["F_M_SD"]) < 1e-12
        assert vals[0] < 1.0
    print("[CHECK 4 PASS] Brute-force spatial K18-1, K18-B1-Final, & 5-matrix strict 4-pair verified.")

    print(f"\n[ALL_PASS 4/4] Cycle 18 Frontier independent verification clean in {time.perf_counter() - t0:.2f}s (0 solver, 0 trig in Checks 1-2).")


if __name__ == "__main__":
    main()
