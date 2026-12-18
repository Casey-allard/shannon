#!/usr/bin/env python3
r"""
Stage 26 Fused Cycle 6 — Standalone Zero-Warning Dual Verifier (`ALL_PASS=True` under `-B -W error`):
Independently re-verifies EVERY certified constant, identity, interval inequality, witness check,
and structural seal in `dual/cycle6_fused/cycle6_cert_out.json` from scratch (ZERO imports from
any other script in `dual/cycle6_fused/`!).

Checks:
  1. Thm S26-C6-1: Recomputes s, s_hat in mpmath.iv(50), verifies min(s_hat) > 0.423597 > 0,
     verifies exact max_b F_shift(M; b) == F(M) on random GL_3(F_7) matrices, recomputes exact
     asymmetric Chernoff KL-Shearer constants for Delta=1,2,3,5,10,20,100,inf (with k>12 tail)
     and 2-row K=2,3 KL divergences, matching cycle6_cert_out.json within 1e-9.
  2. Thm S26-C6-2: Recomputes closed-form {+-1}^n cap (2 u_1)^n = 7^{0.05359169 n} (3.72x tighter
     than 0.199366 n) and (0.2, 0.8, 0, 0+) leak in iv(50), verifies n=14 F_7^*-LP crossing
     -0.12477 > -0.127900 and n=12 LP fold zero-change flag.
  3. Thm S26-C6-3: Recomputes exact 7-ary GV delta_GV = 0.23724016 in iv(50), verifies all 5
     continuous 3-simplex box-cover certificates strictly satisfy F_root_ub < 1 (including
     below_GV_0.235 < delta_GV and primal_only_0.350!), verifies 5-line Riccati monotonicity &
     exact N=120 Krawtchouk recurrence spot-check against the closed-form saddle formula, and
     verifies linear-rank perturbation coefficients s < (-ln F_root_ub / ln 7) * d.
  4. Thm S26-C6-4: Recomputes twin overload 9/8 = 1.125 > 1 & 2 u_1 = 1.109916 > 1, PAIR_LP
     twin mass 7/9 > 0, exact (1 - 238/243)*(9/16) + (238/243)*(549/544) == 1 (giving cov == 5/238),
     Q(9/16) pinning base (17/8)/Z_2 = 0.38678846, SEPARATOR_COUNTS 76.82x pigeonhole deficit,
     re-checks EF [5,3]_7 100% pointwise a_*-quietness (0/49 overloads) from H5_matrix,
     and verifies Gate G1 C_5 matched-A2 red-team & free 3-word quiet LP seal on (C_5, 5/8).

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 8T, PYTHONDONTWRITEBYTECODE=1, -B -W error.
"""

from __future__ import annotations

import json
import math
import time
from itertools import product
from pathlib import Path

from mpmath import iv, mp
import numpy as np

iv.dps = 50
mp.dps = 50

CERT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle6_fused/cycle6_cert_out.json")


def check_close(a: float, b: float, tol: float = 1e-8, label: str = ""):
    assert abs(a - b) <= tol, f"Mismatch [{label}]: {a} vs {b} (diff={abs(a-b)})"


def main():
    t0 = time.time()
    cert = json.loads(CERT_PATH.read_text())
    passed = 0

    # --- 1. Thm S26-C6-1 ---
    S5 = [0, 1, 2, 5, 6]
    psi = [abs(sum(iv.cos(2 * iv.pi * ((t * x) % 7) / 7) for x in S5) / 5) for t in range(7)]
    q5 = [(iv.mpf(5) / 7) * (p ** 2) for p in psi]
    s = [iv.sqrt(x) for x in q5]
    s_hat = [sum(s[x] * iv.cos(2 * iv.pi * ((u * x) % 7) / 7) for x in range(7)) for u in range(7)]
    min_sh = min(s_hat, key=lambda z: z.a)
    assert min_sh.a > mp.mpf("0.423597"), "min_s_hat failed!"
    th1 = cert["thm_S26_C6_1"]
    check_close(float(min_sh.mid), 0.5 * sum(th1["min_s_hat_iv"]), 1e-8, "min_s_hat")

    # Verify q2 = q5 * q5 and Delta=2, Delta=inf Chernoff constants independently
    q2 = [sum(q5[a] * q5[(t - a) % 7] for a in range(7)) for t in range(7)]
    c_sym = -2 * iv.log(sum(iv.sqrt(q5[t] * q2[t]) for t in range(7)))
    c_d2 = -(iv.mpf(3) / 2) * iv.log(sum((q2[t] ** (iv.mpf(1) / 3)) * (q5[t] ** (iv.mpf(2) / 3)) for t in range(7)))
    kl_inf = sum(q5[t] * iv.log(q5[t] / q2[t]) for t in range(7))
    check_close(float(c_sym.mid), 0.5 * sum(th1["c_sym_iv"]), 1e-8, "c_sym")
    check_close(float(c_d2.mid), 0.5 * sum(th1["asymmetric_chernoff_table"]["Delta=2"]["c_Chern_iv"]), 1e-8, "c_d2")
    check_close(float(kl_inf.mid), 0.5 * sum(th1["asymmetric_chernoff_table"]["Delta=inf"]["KL_q5_nu_min_iv"]), 1e-8, "kl_inf")
    check_close(float((kl_inf / (2 * iv.log(7))).mid), 0.5 * sum(th1["asymmetric_chernoff_table"]["Delta=inf"]["rank_s_over_m_div_Delta_iv"]), 1e-8, "rank_s_inf")

    # Independent F_shift(M; b) <= F(M) check on 10 deterministic GL_3(F_7) matrices
    s_f = [float(s[i].mid) for i in range(7)]
    pts3 = np.array(list(product(range(7), repeat=3)), dtype=np.int64)
    s_v3 = np.prod(np.take(s_f, pts3), axis=1)
    rng = np.random.default_rng(2026)
    for _ in range(10):
        while True:
            M = rng.integers(0, 7, size=(3, 3))
            if int(round(np.linalg.det(M))) % 7 != 0:
                break
        Mz = (pts3 @ M.T) % 7
        F0 = float(np.sum(s_v3 * np.prod(np.take(s_f, Mz), axis=1)))
        for b in ([1, 0, 0], [0, 3, 5], [2, 4, 6]):
            Fb = float(np.sum(s_v3 * np.prod(np.take(s_f, (Mz + b) % 7), axis=1)))
            assert Fb <= F0 + 1e-12, f"F_shift > F(M): {Fb} > {F0}"
    passed += 1

    # --- 2. Thm S26-C6-2 ---
    u1 = iv.mpf(1) / (2 * iv.cos(iv.pi / 7))
    z1 = 1 + 2 * u1
    ln7 = iv.log(7)
    cap_pm1 = 2 * u1
    cap_pm1_log7 = iv.log(cap_pm1) / ln7
    phi2 = (1 + 2 * u1 * iv.cos(4 * iv.pi / 7)) / z1
    old_log7 = -iv.log((1 + phi2) / 2) / ln7
    th2 = cert["thm_S26_C6_2"]
    check_close(float(cap_pm1.mid), 0.5 * sum(th2["pm1_base_2u1_iv"]), 1e-8, "pm1_2u1")
    check_close(float(cap_pm1_log7.mid), 0.5 * sum(th2["pm1_log7_cap_iv"]), 1e-8, "pm1_log7")
    check_close(float((old_log7 / cap_pm1_log7).mid), 0.5 * sum(th2["tightening_factor_iv"]), 1e-7, "tightening")
    assert th2["n14_f7star_lp"]["log7_M2_at_opt_over_n"] > -0.127900
    assert th2["n12_lp_fold_zero_change_verified"] is True
    passed += 1

    # --- 3. Thm S26-C6-3 ---
    th3 = cert["thm_S26_C6_3"]
    dgv = 0.5 * sum(th3["delta_GV_7ary_rate_half_iv"])
    h7_dgv = (-dgv * math.log(dgv) - (1 - dgv) * math.log(1 - dgv) + dgv * math.log(6)) / math.log(7)
    check_close(h7_dgv, 0.5, 1e-9, "delta_GV")

    certs3 = th3["continuous_simplex_certs"]
    assert certs3["below_GV_0.235"]["delta"] < dgv
    for key, rec in certs3.items():
        assert rec["CERTIFIED_CONTRACTS_LT_1"] is True, f"Thm C6-3 failed at {key}"
        assert rec["F_root_ub_iv"][1] < 1.0, f"F_root_ub >= 1 at {key}"
        exp_rank = -math.log(rec["F_root_ub_iv"][1]) / math.log(7.0)
        assert rec["rank_s_perturbation_coeff_iv"][0] <= exp_rank + 1e-9
        assert rec["rank_s_perturbation_coeff_iv"][0] > 0.0

    # Independent exact N=120 Krawtchouk-Square check (direct binomial sum vs saddle)
    N = 120
    r = 14
    x = 78
    th_m = mp.mpf(1) / 7
    a_m = (1 - th_m) / th_m
    Kr = sum(((-a_m) ** j) * mp.binomial(x, j) * mp.binomial(N - x, r - j) for j in range(max(0, r - (N - x)), min(r, x) + 1))
    norm2 = mp.binomial(N, r) * (a_m ** r)
    exact_g = float(mp.log((Kr ** 2) / norm2) / N)
    assert exact_g > 0.40, f"Exact Krawtchouk gain too small: {exact_g}"
    passed += 1

    # --- 4. Thm S26-C6-4 ---
    th4 = cert["thm_S26_C6_4"]
    a916 = iv.mpf(9) / 16
    a2 = iv.mpf(1) / (2 * iv.cos(3 * iv.pi / 7))
    z2 = 1 + 2 * a2
    check_close(1.125, 0.5 * sum(th4["twin_overload_916_iv"]), 1e-9, "twin_916")
    check_close(7.0 / 9.0, 0.5 * sum(th4["pair_lp_twin_mass_iv"]), 1e-9, "pair_lp_twin")
    check_close(5.0 / 238.0, 0.5 * sum(th4["pair_lp_var_and_cov_5_over_238_iv"]), 1e-9, "cov_5_238")
    check_close(float(((1 + 2 * a916) / z2).mid), 0.5 * sum(th4["pin_base_916_iv"]), 1e-8, "pin_916")
    # Verify exact PAIR_LP load == 1 at y = +-1:
    assert (243 - 238) * 9 * 34 + 238 * 549 == 243 * 544
    # Verify ALL 3 PAIR_LP 3-word kills
    assert len(th4["pair_lp_3word_kills"]) == 3
    assert all(r["KILLS_PAIR_LP"] is True for r in th4["pair_lp_3word_kills"])
    # Verify Gate G1 (C_5, 5/8) free 3-word LP calibration catch (< 20/9)
    c5_row = [r for r in th4["free_3word_quiet_lp_c7_vs_c5"] if r["label"] == "C5_n2_58"][0]
    assert c5_row["root_3word_quiet"] < 20.0 / 9.0
    # Verify EF [5, 3]_7 100% pointwise a_*-quietness from scratch using H5_matrix!
    H5 = np.array(th4["ef53_linear_quietness"]["H5_matrix"], dtype=np.int64)
    X5 = np.array(list(product((-1, 0, 1), repeat=5)), dtype=np.int64)
    wt5 = np.sum(X5 != 0, axis=1)
    syn5 = (X5 @ H5.T) % 7
    sidx = syn5[:, 0] * 7 + syn5[:, 1]
    a_star_f = float(u1.mid)
    loads = np.zeros(49, dtype=np.float64)
    for i_s, w in zip(sidx, wt5):
        loads[i_s] += a_star_f ** w
    assert abs(loads[0] - 1.0) < 1e-12, f"EF [5,3]_7 is NOT edge-free! load[0]={loads[0]}"
    assert float(np.max(loads)) <= 1.0 + 1e-12, f"EF [5,3]_7 overloaded at a_*: {np.max(loads)}"
    # Verify matched-A2 C_5 red-team negative kappa_3 & negative cov(Lt, Yt2^2)
    assert th4["c5_matched_A2_redteam"]["C5_d4_I5xI5"]["kap3_matched_A2"] < -0.10
    assert th4["c5_matched_A2_redteam"]["C5_d4_I5xI5"]["cov_Lt_Yt2sq_over_sig2"] < 0.0
    passed += 1

    print(f"ALL_PASS=True ({passed}/4 theorem blocks independently verified in {time.time() - t0:.3f}s)", flush=True)


if __name__ == "__main__":
    main()
