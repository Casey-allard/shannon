"""
Standalone Zero-Warning Self-Verifier for Stage 26 Cycle 8 Frontier Deliverables (`frontier-inventor`).
Independently checks every certified numerical claim and assertion in `cycle8_frontier_cert_out.json`
without importing `cycle8_frontier_cert.py`.
"""

import json
import math
from pathlib import Path
import mpmath as mp


def main():
    base = Path(__file__).parent
    data = json.loads((base / "cycle8_frontier_cert_out.json").read_text())
    assert data["all_pass"] is True

    # 1. Independent mpmath(60) check of Galois conjugates & key thresholds
    mp.mp.dps = 60
    c1 = mp.cos(2 * mp.pi / 7)
    c2 = mp.cos(4 * mp.pi / 7)
    c3 = mp.cos(6 * mp.pi / 7)
    a1, a2, a3 = -1 / (2 * c3), -1 / (2 * c2), -1 / (2 * c1)
    Z1, Z2, Z3 = 1 + 2 * a1, 1 + 2 * a2, 1 + 2 * a3
    th1, th2, th3 = 7 / Z1, 7 / Z2, 7 / Z3

    iv = data["iv50_constants"]
    for key, val in [("a1", a1), ("a2", a2), ("a3", a3), ("theta1", th1), ("theta2", th2), ("theta3", th3)]:
        lo, hi = iv[key]
        assert lo <= float(val) + 1e-14 and float(val) - 1e-14 <= hi, f"Mismatch on {key}"
        assert abs(0.5 * (lo + hi) - float(val)) < 1e-14

    # Check exact shift identity on K^(3): 2|Z3|/7
    shift3 = 2 * abs(Z3) / 7
    assert abs(0.5 * sum(iv["k3_shift_const"]) - float(shift3)) < 1e-14
    # Check exact L'_{a_*} var/n UB = 1 / (a1^2 * Z1^2 * (-c3))
    var_ub = 1 / (a1 ** 2 * Z1 ** 2 * (-c3))
    assert abs(0.5 * sum(iv["var_lp_ub_per_n"]) - float(var_ub)) < 1e-14
    # Check Jensen ratio < 1
    mean_h = (2 * a1) / Z1
    j_rat = ((a2 / a1) ** mean_h) / (th1 / th2)
    assert abs(0.5 * sum(iv["jensen_ratio"]) - float(j_rat)) < 1e-14 and j_rat < 0.802

    # Check selection-rule counts
    assert iv["c7_triples_total"] == 19 and iv["c7_triples_odd_n3"] == 0
    assert iv["c7_quads_odd_n3"] == 8 and iv["c7_quads_n3_eq_3"] == 0
    assert iv["c5_triples_odd_n2"] == 6 and iv["c5_quads_n2_eq_3"] == 8

    # 2. Check Thm F1-A, F1-B, F1-C, Isomorphism I across all 4 C_7 + 2 C_5 witnesses
    f1 = data["thm_f1_abc"]
    assert len(f1["c7"]) == 4 and len(f1["c5"]) == 2
    for r in f1["c7"]:
        assert abs(r["ward_W1_all"]) < 1e-12
        assert abs(r["ward_W2_all"]) < 1e-12
        assert abs(r["ward_W1_S0"]) < 1e-12
        assert abs(r["ward_W2_S0"]) < 1e-12
        assert abs(r["m3_diff"]) < 1e-12
        assert r["y4_m4_err"] < 1e-12
        assert r["code_lock_err"] < 1e-12
        assert r["ward_floor_lhs"] >= r["ward_floor_rhs"] - 1e-12
        assert abs(r["k1_res"]) < 1e-12 and abs(r["k2_res"]) < 1e-12 and abs(r["k3_res"]) < 1e-12
        assert r["max_Lp_onC"] < 1e-12
        assert r["E_Lp_L2m"] > 0
        assert r["var_Lp_over_d"] < float(var_ub) + 1e-9
        assert r["iso1_exact_err"] < 1e-11
        assert r["iso1_E_nu_Q1sq"] <= r["iso1_ub"] + 1e-12
    for r in f1["c5"]:
        assert r["m3_diff_c5"] > 0.05
        assert r["m4_over_y4_c5"] > 1.15

    # 3. Check Thm F1-CT continuous-torus & circ7m(m)
    ct = data["thm_f1_ct"]
    # Verify k=7 Umklapp negative mode at beta=0.895810 on C_7 T_{3.5}
    row_th = [row for row in ct["kbeta"]["C7_T3.5"] if abs(row["beta"] - 0.895810) < 1e-6][0]
    assert row_th["k0_to_k7"][3] > 0 and row_th["k0_to_k7"][7] < 0
    # Verify circ7m(m=3,4,5) total 1-coord twin exclusion & m=5 ceiling < theta(C_7)
    for row in ct["circ7m"]:
        m = row["m"]
        expected_forb = (m >= 3)
        assert row["all_1coord_twins_forbidden"] is expected_forb
        expected_ceil = (7 * m) / (1.0 + (4 * m - 2) * (17.0 / 32.0))
        assert abs(row["frac_ceiling_a_17_32"] - expected_ceil) < 1e-12
        if m == 5:
            assert row["frac_ceiling_a_17_32"] < float(th1)
    assert ct["circ5_lim_a056"] < math.sqrt(5)

    # 4. Check Thm F2-A..D W32.3 seals
    f2 = data["thm_f2_w323"]
    assert f2["sym2_seal"]["C5"] < math.sqrt(5) - 0.1
    assert f2["sym2_seal"]["C5_ppt"] < math.sqrt(5) - 0.1
    assert f2["sym2_C7_prod_C7c"] < 7.0 - 0.4
    assert f2["tropical_C5xK2_has_4x4_unique"] is False
    assert abs(f2["hausdorff_young_seal"]["Phi_HY_C7c_ub_all_q_ge_2"] - float(1 + 1 / mp.cos(mp.pi / 7))) < 1e-12

    print("VERIFY_CYCLE8_FRONTIER: 100% ALL_PASS (4/4 blocks, zero warnings)")


if __name__ == "__main__":
    main()
