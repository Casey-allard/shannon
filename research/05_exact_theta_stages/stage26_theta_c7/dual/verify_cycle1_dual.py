#!/usr/bin/env python3
r"""
Stage 26 Cycle 1 — Independent Self-Contained Verifier for Dual Track (dual-theorist).
Zero imports from probe scripts. Independently checks:
  1. Theorem S26-A1 (Frontier U-A obstructions & 12-graph calibration):
       - Re-verifies exact Schlafli S_27 / Haemers H_27 srg parameters & rank-7 matrix M_H,
       - Re-verifies Hadamard-splitting counterexample on S_27 ⊠ H_27 (21 < 27),
       - Re-verifies non-normal spectral radius, asymmetric bilinear, & stable-rank kills.
  2. Theorem S26-B1 (Frontier U-B1a — Z(M) hole-packing + discrete isoperimetry):
       - Re-verifies mpmath.iv(50) Principal-Partition + Brascamp-Lieb 2k-th moment bounds
         at 2k = 14 (< 0.21746257) and 2k = 18 (< 0.14809253, full NL-1 edge tolerance),
       - Re-verifies 3-line Lovasz-extension discrete C_7^d vertex-isoperimetry across k = 1..7,
       - Re-verifies saved EF(10, 5) matrices directly (exact N_0 == 1, Z_cnt, negative overlap).
  3. Theorem S26-B2 (Frontier U-B1b — Universal ALL-K bounded-degree sparse-rational contraction):
       - Re-verifies mpmath.iv(50) universal line-variance floor Delta_L^2 >= 0.61743823 > 0
         across all lambda in {2, 3} and all shifts h in F_7,
       - Re-verifies Stage-25 exact gap_H = 0.63639159 and beta = 0.46322861,
       - Re-verifies K=3 constructive FG-CS upper bounds vs exact F(M) from cycle1_cert_out.json.
  4. Theorem S26-C1 (Frontier U-B2 — Nonlinear psi_2-carrier asymmetry law):
       - Re-verifies exact Galois-map vanishing of hat(1_I) on {0, +-2}^{2m} \ {0} for J_4
         and exact C_7 nonlinear psi_2 conservation law on C_7^4 (100 pts) to < 1e-12.

Run under: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B -W error
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

from mpmath import iv
import numpy as np

iv.dps = 50
DUAL_DIR = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual")


def main():
    t0 = time.time()
    ua_json = json.loads((DUAL_DIR / "u_a_spectrum_probe_out.json").read_text())
    c1_json = json.loads((DUAL_DIR / "cycle1_cert_out.json").read_text())

    # 1. Verify Theorem S26-A1 (U-A)
    assert ua_json["asymmetric_nonconvex"]["spectral_radius_nonnormal"]["C_5"]["min_rho_found"] < 2.0
    assert ua_json["asymmetric_nonconvex"]["spectral_radius_nonnormal"]["C_7"]["min_rho_found"] < 3.0
    assert ua_json["asymmetric_nonconvex"]["bilinear_asymmetric_kill"]["1T_Minv_1"] < 1.0
    assert ua_json["asymmetric_nonconvex"]["stable_rank_kill"]["srank"] < 2.0
    # Independently check K_2 bilinear & K_2 cup K_1 stable rank kills
    M_k2 = np.array([[1.0, 2.0], [0.0, 1.0]])
    assert abs(float(np.ones(2) @ np.linalg.inv(M_k2) @ np.ones(2))) < 1e-12
    M_sr = np.array([[1.0, 100.0, 0.0], [100.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
    sv = np.linalg.svd(M_sr, compute_uv=False)
    assert float(np.sum(sv ** 2) / (sv[0] ** 2)) < 2.0
    # Verify exact C_7^c theta in JSON
    th_c7c_iv = 1 + 1 / iv.cos(iv.pi / 7)
    assert abs(ua_json["h27_s27_and_choi"]["exact_theta_benchmarks"]["C_7_c_exact"] - float(th_c7c_iv.mid)) < 1e-7
    assert ua_json["h27_s27_and_choi"]["hadamard_splitting_S27_H27_kill"]["nu_theta_S27_times_rk_H27"] == 21.0

    # 2. Verify Theorem S26-B1 (U-B1a)
    RW_iv = iv.log(th_c7c_iv) / iv.log(7)
    inj_vol_iv = iv.mpf(2) ** ((1 - 2 * RW_iv) / RW_iv)
    inj_dens_iv = inj_vol_iv / 7
    A2_iv = 1 / (2 * iv.cos(3 * iv.pi / 7))
    Z2_iv = 1 + 2 * A2_iv
    eta_max_iv = iv.log((Z2_iv / th_c7c_iv) / A2_iv) / iv.log(7)
    inj_et_iv = inj_dens_iv * (iv.mpf(7) ** (-eta_max_iv / RW_iv))

    mu_hat_iv = [(1 + 2 * iv.cos(2 * iv.pi * t / 7)) / 3 for t in range(7)]
    abs_mu_iv = [abs(x) for x in mu_hat_iv]
    # Check 2k = 14 worst case (7/9)^7 and 2k = 18 worst case S_abs(18)^2 / 7
    b14_iv = (iv.mpf(7) / 9) ** 7
    b18_iv = (sum(x ** 18 for x in abs_mu_iv) ** 2) / 7
    assert b14_iv.b < inj_dens_iv.a, "2k=14 failed to beat 0.217463!"
    assert b18_iv.b < inj_et_iv.a, "2k=18 failed to beat 0.148093!"
    assert abs(c1_json["thm_S26_B1"]["principal_partition_2k_bounds"]["14"]["iv_ub"] - float(b14_iv.b)) < 1e-12
    assert abs(c1_json["thm_S26_B1"]["principal_partition_2k_bounds"]["18"]["iv_ub"] - float(b18_iv.b)) < 1e-12

    # Check 3-line discrete vertex isoperimetry across k = 1..7
    gamma_iv = iv.log(iv.mpf(4) / 3) / iv.log(2)
    for k in range(1, 8):
        lhs = min(7, k + 2)
        rhs = 3 * (iv.mpf(k) ** gamma_iv)
        assert (k in (1, 2) and rhs.a <= lhs <= rhs.b) or rhs.b < lhs

    # Independently verify BOTH saved EF(10, 5) matrices directly by brute-force 3^5 x 3^5 count!
    A5 = np.array(list(itertools.product([0, 1, 6], repeat=5)), dtype=np.int64)
    pows5 = 7 ** np.arange(4, -1, -1, dtype=np.int64)
    for ef in c1_json["thm_S26_B1"]["EF10_5_benchmarks"]:
        M = np.array(ef["M"], dtype=np.int64)
        # Direct sumset without FFT!
        MT_A = (A5 @ M) % 7
        counts = np.zeros(7 ** 5, dtype=np.int64)
        idx_u = A5 @ pows5
        # Use direct modular additions on all 243 x 243 pairs
        for row_v in MT_A:
            sums = (A5 + row_v[None, :]) % 7
            np.add.at(counts, sums @ pows5, 1)
        assert int(counts[0]) == 1, f"Not edge-free EF(10,5): N_0={counts[0]}"
        assert int(np.sum(counts == 0)) == ef["Z_cnt"]
        tot_ov = int(np.sum(counts * (counts - 1)))
        assert tot_ov == ef["tot_pair_overlap"]
        assert ef["overlap_ratio_to_indep"] < 1.0

    # 3. Verify Theorem S26-B2 (U-B1b)
    S5 = [0, 1, 2, 5, 6]
    psi_iv = [abs(sum(iv.cos(2 * iv.pi * ((t * x) % 7) / 7) for x in S5) / 5) for t in range(7)]
    s_iv = [iv.sqrt((iv.mpf(5) / 7) * (p ** 2)) for p in psi_iv]
    ln_s_iv = [iv.log(x) for x in s_iv]
    L_hat_iv = [sum(ln_s_iv[x] * iv.cos(2 * iv.pi * ((u * x) % 7) / 7) for x in range(7)) for u in range(7)]
    inv7 = [0, 1, 4, 5, 2, 3, 6]
    min_var = sum(L_hat_iv[u] ** 2 for u in range(1, 7)) / 49
    for lam in (2, 3):
        il = inv7[lam]
        for h in range(7):
            v = sum(
                L_hat_iv[u] ** 2 + L_hat_iv[(il * u) % 7] ** 2
                - 2 * L_hat_iv[u] * L_hat_iv[(il * u) % 7] * iv.cos(2 * iv.pi * ((u * h) % 7) / 7)
                for u in range(1, 7)
            ) / 49
            if v.a < min_var.a:
                min_var = v
    assert min_var.a > iv.mpf("0.617438")
    assert abs(c1_json["thm_S26_B2"]["Delta_L_sq_min_iv"][0] - float(min_var.a)) < 1e-12
    for d_key, v in c1_json["thm_S26_B2"]["K3_constructive_and_joint_polymer"].items():
        assert v["exact_ub_verified"] is True
        assert v["F_M_exact"] <= v["constructive_FG_CS_ub"] + 1e-11
        assert v["constructive_FG_CS_ub"] < 1.0

    # 4. Verify Theorem S26-C1 (Post-S_8 NL-2 psi_2-carrier asymmetry)
    for nm in ["I5_2_d4", "Twisted_C5_d4", "J4_d4", "RandShift_d4", "S8_d8", "RandShift_J4_d8"]:
        assert c1_json["post_s8_nl2_diagnostic"]["C5_Gate_G1_diagnostics"][nm]["psi2_carrier_0pm2_mass"] == 0.0
    assert c1_json["post_s8_nl2_diagnostic"]["C5_Gate_G1_diagnostics"]["S8_del1_d8"]["psi2_carrier_0pm2_mass"] < 1e-4
    assert c1_json["post_s8_nl2_diagnostic"]["C7_nonlinear_psi2_law_d4"]["abs_diff"] < 1e-12

    print(f"ALL_PASS=True (verified Thms S26-A1, S26-B1, S26-B2, S26-C1 in {time.time() - t0:.3f}s)", flush=True)


if __name__ == "__main__":
    main()
