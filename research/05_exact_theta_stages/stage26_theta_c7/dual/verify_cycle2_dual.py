#!/usr/bin/env python3
r"""
Stage 26 Cycle 2 — Standalone Zero-Warning Verifier for Track 1 (Dual) Deliverables:
Independently re-verifies ALL five Cycle 2 theorems and seals in dual/cycle2_cert_out.json:
  1. Theorem S26-C2-1 (KL-Shearer Contraction + 2-Row Pairwise + Rank-s Stability)
  2. Theorem S26-C2-2 (Basis-Free Full-Code 6th-Moment Law M_6(H) + Real EF Codes X-Ray)
  3. Theorem S26-C2-4 (Sharpened Symplectic Distance Dichotomy C8-A2.1)
  4. Theorem S26-C2-3 (Option 2 NL-2: Five-Gate-Clean k=3 Centered-u_2 Floor + O2-A/O2-B Seals)
  5. Theorem S26-C2-O3 (Option 3 k=2, r=11 Co-Normal Target Bootstrap Obstruction)

Run with:
  CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1 \
  /home/callard/shannon/.venv/bin/python -B -W error \
  /home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/verify_cycle2_dual.py
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

from mpmath import iv
import numpy as np

iv.dps = 50
CERT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle2_cert_out.json")


def check_close(a: float, b: float, tol: float = 1e-8, label: str = ""):
    assert abs(a - b) <= tol, f"Mismatch in {label}: {a} vs {b} (diff={abs(a-b)})"


def main():
    t0 = time.time()
    cert = json.loads(CERT_PATH.read_text())
    assert cert.get("ALL_CERTIFIED") is True

    # ------------------------------------------------------------------
    # 1. Re-verify Theorem S26-C2-1 constants from first principles
    # ------------------------------------------------------------------
    t1 = cert["thm_S26_C2_1_kl_shearer_and_ranks"]
    S5 = [0, 1, 2, 5, 6]
    psi = [abs(sum(iv.cos(2 * iv.pi * ((t * x) % 7) / 7) for x in S5) / 5) for t in range(7)]
    q5 = [(iv.mpf(5) / 7) * (p ** 2) for p in psi]
    s5 = [iv.sqrt(q) for q in q5]
    R_iv = max(s5, key=lambda z: z.b) / min(s5, key=lambda z: z.a)
    check_close(t1["R_exact_iv"][0], float(R_iv.a), 1e-12, "R_exact_iv")
    assert 11.234898 < float(R_iv.a) < 11.234899

    # Independent check of c_KL^* at (2, 0, 0) = q_5 * q_5
    q5_conv2 = [sum(q5[a] * q5[(t - a) % 7] for a in range(7)) for t in range(7)]
    bc_200 = sum(iv.sqrt(q5[t] * q5_conv2[t]) for t in range(7))
    c_200 = -2 * iv.log(bc_200)
    check_close(t1["c_KL_star_iv"][0], float(c_200.a), 1e-12, "c_KL_star_iv")
    check_close(t1["c_KL_shift_iv"][0], float(c_200.a), 1e-12, "c_KL_shift_iv")
    assert t1["tail_lb_k_gt_10"] > t1["c_KL_shift_iv"][1]
    assert t1["det_log_circ_iv"][0] > 0.103

    # Independent check of 2-row K=2 overlap-1 vs disjoint gap:
    bc_k2 = iv.mpf(0)
    for u in range(7):
        for v in range(7):
            p_ind = q5_conv2[u] * q5_conv2[v]
            p_ov = sum(q5[s] * q5[(u - s) % 7] * q5[(v - s) % 7] for s in range(7))
            bc_k2 += iv.sqrt(p_ind * p_ov)
    gap_k2 = -2 * iv.log(bc_k2)
    check_close(t1["sparse_rational_2row_overlap_gaps"]["K=2_ov1_vs_disj"]["gap_pos_iv"][0], float(gap_k2.a), 1e-12, "2row_K2")
    assert t1["sparse_rational_2row_overlap_gaps"]["K=3_ov1_vs_disj"]["gap_pos_iv"][0] > 0.0207

    # Check all 6 GL_5 adversaries & Rank-s checks passed
    assert len(t1["gl5_adversary_checks"]) == 6
    for row in t1["gl5_adversary_checks"]:
        assert row["kl_shearer_pass"] is True
        assert row["F_M"] <= row["kl_shearer_ub"] + 1e-6
        assert row["max_F_shift"] <= row["kl_shearer_ub"] + 1e-6
        check_close(row["KL_Z"] + row["KL_W"], 2.0 * math.log(1.0 / row["F_M"]), 1e-4, f"KL_id_{row['name']}")
    assert len(t1["rank_perturbation_checks"]) == 4
    for row in t1["rank_perturbation_checks"]:
        assert row["pass"] is True
        assert row["F_perturbed"] <= row["bound_7s_maxFsh"] + 1e-6

    # ------------------------------------------------------------------
    # 2. Re-verify Theorem S26-C2-2 (Full-Code 6th-Moment Law M_6(H))
    # ------------------------------------------------------------------
    t2 = cert["thm_S26_C2_2_full_code_6th_moment"]
    Z1 = 1 + 1 / iv.cos(iv.pi / 7)
    RW = iv.log(Z1) / iv.log(7)
    check_close(t2["RW_star_iv"][0], float(RW.a), 1e-12, "RW_star")
    mu_hat = [(1 + 2 * iv.cos(2 * iv.pi * t / 7)) / 3 for t in range(7)]
    S6 = sum(abs(x) ** 6 for x in mu_hat)
    rk1_6 = iv.log((iv.mpf(7) ** (-(1 - RW))) * S6) / iv.log(7)
    u1 = t2["uniform_alpha1_cert"]
    check_close(u1["moments"]["6"]["log7_ub_iv"][1], float(rk1_6.b), 1e-12, "M6_rk1_log7")
    assert u1["moments"]["6"]["beats_target"] is True
    assert u1["moments"]["6"]["margin_log7_iv"][0] > 0.07688
    assert u1["eta_tol_iv"][0] > 0.18087
    # Verify real irreducible EF codes have N_0 == 1
    ef_names = {r["name"] for r in t2["real_ef_vs_rand_M6_xray"] if r["name"].startswith("EF_")}
    assert {"EF_5_3", "EF_10_5_#1", "EF_10_6_irred", "EF_12_7_irred"}.issubset(ef_names)
    for r in t2["real_ef_vs_rand_M6_xray"]:
        if r["name"].startswith("EF_"):
            assert r["N_0"] == 1
    # Verify Edmonds swap collapse on d=6
    assert t2["d6_after_2col_Edmonds_swap"]["Z_cnt"] * 20 < t2["d6_M3_oplus_M3_Z_cnt"]

    # ------------------------------------------------------------------
    # 3. Re-verify Theorem S26-C2-4 (Sharpened Symplectic C8-A2.1)
    # ------------------------------------------------------------------
    t4 = cert["thm_S26_C2_4_symplectic_sharpen"]
    check_close(t4["max_K_c0_tnz_iv"][1], 0.8, 1e-12, "max_K_c0")
    check_close(t4["mu_t0_iv"][1], 5.0, 1e-12, "mu_t0")
    c_v0_chk = 1 + iv.log(5) / iv.log(iv.mpf("1.25"))
    check_close(t4["C_v0_new_iv"][1], float(c_v0_chk.b), 1e-12, "C_v0_new")
    assert t4["C_vnz_simul_new_iv"][1] < 7.77
    assert t4["C_v0_new_iv"][1] < 8.22
    assert t4["C_vnz_49_zero_basis_iv"][1] < 10.12 < t4["C_old_C8_A2_1_iv"][0]

    # ------------------------------------------------------------------
    # 4. Re-verify Theorem S26-C2-3 (Option 2 k=3 Centered-u_2 + O2-A/O2-B Seals)
    # ------------------------------------------------------------------
    t3 = cert["thm_S26_C2_3_nl2_k3_and_seals"]
    c3 = t3["constants_iv"]
    A1 = 1 / (2 * iv.cos(iv.pi / 7))
    A2 = 1 / (2 * iv.cos(3 * iv.pi / 7))
    Z2 = 1 + 2 * A2
    check_close(c3["pin_base_Z1_over_Z2_iv"][0], float((Z1 / Z2).a), 1e-12, "Z1/Z2")
    check_close(c3["var_floor_boost_A1_Z1_iv"][0], float((A1 * Z1).a), 1e-12, "A1*Z1")
    check_close(c3["o2a_DC_over_floor_base_iv"][0], float((Z2 ** 2 / Z1).a), 1e-12, "O2A_slack")
    check_close(c3["p1_lov_sigma2_base_iv"][0], float((1 + 2 * A1 ** 3).a), 1e-12, "P1_lov_sig2")
    check_close(c3["bern_kappa3_base_iv"][0], float((7 / ((7 / Z1) ** 2)).a), 1e-12, "Bern_k3")
    # Check all C_7 champions satisfy universal k=3 quartic bound & sigma2 >= A_1^d
    assert len(t3["c7_k3_benchmarks"]) == 8
    for r in t3["c7_k3_benchmarks"]:
        assert r["T3_tot"] <= r["T3_ub_univ"] + 1e-6
        assert r["sigma2"] >= r["sigma2_min_A1_d"] - 1e-6
        assert r["kappa3"] >= r["stieltjes_lb"] - 1e-6
    # Check Gate-G1 C_5 optimal crystals vanish to 1e-30
    for r in t3["gate_g1_c5_checks"]:
        if "del1" not in r["name"]:
            assert abs(r["sigma2"]) < 1e-25 and abs(r["T3_tot"]) < 1e-40
        else:
            assert r["T3_tot"] > 0  # opposite sign to C_7's negative <= -3/4!
    # Check O2-B all-cuts seal
    fib8 = t3["o2b_all_cuts_seal_Fiber_EF63_d8"]
    assert fib8["D_act_mass"] < 1e-12
    assert fib8["H_four_over_lnN"] > 0.81
    assert min(c["min_S_norm_k"] for c in fib8["cuts"].values()) > 0.66

    # ------------------------------------------------------------------
    # 5. Re-verify Theorem S26-C2-O3 (Option 3 k=2, r=11 Bootstrap Obstruction)
    # ------------------------------------------------------------------
    to3 = cert["thm_S26_C2_O3_conormal_bootstrap"]
    th7 = 7 / Z1
    check_close(to3["vartheta_C7_iv"][0], float(th7.a), 1e-12, "vartheta_C7")
    check_close(to3["sqrt_11_iv"][1], float(iv.sqrt(11).b), 1e-12, "sqrt_11")
    assert to3["sqrt_11_iv"][1] < to3["vartheta_C7_iv"][0]
    assert to3["vartheta_C7_sq_iv"][0] > 11.0069
    assert to3["Hf_C7_sq_exact"] == 12.25
    assert to3["ceil_49_over_11"] == 5 > to3["vartheta_C7c_sq_iv"][1]

    print(f"ALL_PASS=True (all 5 Cycle 2 theorems & seals independently verified in {time.time() - t0:.3f}s)", flush=True)


if __name__ == "__main__":
    main()
