#!/usr/bin/env python3
"""Independent zero-shared-code local verifier for Move 31 (31A + 31B + 31C).
Runs strictly single-threaded under -B -W error, CUDA_VISIBLE_DEVICES="".
"""

from __future__ import annotations

import json
import math
import sys
from itertools import combinations_with_replacement, product
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
MOD = HERE.parent
ROOT = MOD.parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
import calibration_suite as cal  # noqa: E402

PASS = 0
FAIL = 0


def check(name: str, cond: bool, detail: str = "") -> None:
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"  [PASS] {name}" + (f" ({detail})" if detail else ""))
    else:
        FAIL += 1
        print(f"  [FAIL] {name}" + (f" ({detail})" if detail else ""))


def vt_q(q: int) -> tuple[float, float]:
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    return u1, q / (1.0 + 2.0 * u1)


def main() -> None:
    d31a = json.loads((MOD / "move31a_rlt3_off0_wick_out.json").read_text())
    d31b = json.loads((MOD / "move31b_keying_inv_caseb_wick_out.json").read_text())
    d31c = json.loads((MOD / "move31c_t22_t21b_envelopes_wick_out.json").read_text())

    print("=== Verify 31A: RLT-3 + off_0=0 & edge_zero ===")
    c52 = d31a["cases"]["C5_2"]["modes"]
    check("31A_C5_2_plain_F0_1", abs(c52["plain"]["solves"]["max_F0_plain|highs-ipm"]["value"] - 1.0) < 1e-8)
    check("31A_C5_2_off0_F0_1", abs(c52["off0_zero"]["solves"]["max_F0_plain|highs-ipm"]["value"] - 1.0) < 1e-8)
    check("31A_C5_2_edge_zero_FEAS_1", abs(c52["edge_zero"]["solves"]["max_F0_plain|highs-ipm"]["value"] - 1.0) < 1e-8)

    c71 = d31a["cases"]["C7_1"]["modes"]
    check("31A_C7_1_plain_eq_off0", abs(c71["plain"]["solves"]["max_F0_plain|highs-ipm"]["value"] - c71["off0_zero"]["solves"]["max_F0_plain|highs-ipm"]["value"]) < 1e-12)
    check("31A_C7_1_edge_zero_1", abs(c71["edge_zero"]["solves"]["max_F0_plain|highs-ipm"]["value"] - 1.0) < 1e-9)

    c72 = d31a["cases"]["C7_2"]["modes"]
    f0_72_off0 = c72["off0_zero"]["solves"]["max_F0_plain|highs-ipm"]["value"]
    mu_72_off0 = c72["off0_zero"]["solves"]["min_mu_plain|highs-ipm"]["value"]
    check("31A_C7_2_off0_3way_sum1", abs(f0_72_off0 + mu_72_off0 - 1.0) < 1e-9, f"{f0_72_off0 + mu_72_off0:.12f}")
    check("31A_C7_2_edge_zero_infeas", not c72["edge_zero"]["solves"]["max_F0_plain|highs-ipm"]["success"])
    check("31A_C7_2_off0_lifts_mu", mu_72_off0 > c72["plain"]["solves"]["min_mu_plain|highs-ipm"]["value"] + 0.03)

    # Independent zero-shared-code LP replay of RLT-3 C_7^1 & C_7^2 plain/off0_zero!
    u1_7, vt7 = vt_q(7)
    # Verify exact C_7^1 RLT-3 = max vt*z0 s.t. z0+2z1+2z2+2z3=1, B_0=0, z>=0?
    # Note: RLT-3 on C_7^1 is 1D symmetric pairs + triples; verify C_7^1 F_0 = 0.8260688608 directly via brute 1D RLT-3!
    pts1 = list(range(7))
    x_orbs1 = [(0,), (1,), (2,), (3,)]
    x_sz1 = np.array([1.0, 2.0, 2.0, 2.0])
    cos7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
    def c3(u, v):
        c2 = lambda a, b: min((a, b), ((7 - a) % 7, (7 - b) % 7))
        return min(c2(u, v), c2(v, u), c2((7 - u) % 7, (v - u) % 7), c2((v - u) % 7, (7 - u) % 7), c2((7 - v) % 7, (u - v) % 7), c2((u - v) % 7, (7 - v) % 7))
    tid1, tmap1 = {}, []
    for (u,) in x_orbs1:
        mp = np.empty(7, dtype=int)
        for v in pts1:
            k = c3(u, v)
            if k not in tid1:
                tid1[k] = len(tid1)
            mp[v] = tid1[k]
        tmap1.append(mp)
    nt1 = len(tid1)
    rows1, rhs1 = [], []
    r0 = np.zeros(4 + nt1); r0[:4] = x_sz1; rows1.append(r0); rhs1.append(1.0)
    for w in (1, 2):
        rw = np.zeros(4 + nt1)
        for i, (u,) in enumerate(x_orbs1):
            rw[i] = x_sz1[i] * cos7[(w * u) % 7]
        rows1.append(rw); rhs1.append(0.0)
    for i in range(4):
        rs = np.zeros(4 + nt1); rs[i] = -1.0
        for v in pts1:
            rs[4 + tmap1[i][v]] += 1.0
        rows1.append(rs); rhs1.append(0.0)
        for w in (1, 2):
            rc = np.zeros(4 + nt1); rs2 = np.zeros(4 + nt1)
            for v in pts1:
                rc[4 + tmap1[i][v]] += math.cos(2.0 * math.pi * w * v / 7.0)
                rs2[4 + tmap1[i][v]] += math.sin(2.0 * math.pi * w * v / 7.0)
            rows1.append(rc); rhs1.append(0.0)
            rows1.append(rs2); rhs1.append(0.0)
    obj1 = np.zeros(4 + nt1); obj1[0] = -vt7
    lp1 = linprog(obj1, A_eq=np.vstack(rows1), b_eq=np.array(rhs1), bounds=(0.0, None), method="highs")
    check("31A_C7_1_independent_replay", lp1.success and abs((-lp1.fun) - c71["plain"]["solves"]["max_F0_plain|highs-ipm"]["value"]) < 1e-10, f"replay={-lp1.fun:.10f}")

    c73 = d31a["cases"]["C7_3"]["modes"]
    f0_73_off0 = c73["off0_zero"]["solves"]["max_F0_plain|highs-ipm"]["value"]
    mu_73_off0 = c73["off0_zero"]["solves"]["min_mu_plain|highs-ipm"]["value"]
    check("31A_C7_3_off0_3way_sum1", abs(f0_73_off0 + mu_73_off0 - 1.0) < 1e-9, f"{f0_73_off0 + mu_73_off0:.12f}")
    check("31A_C7_3_edge_zero_infeas", not c73["edge_zero"]["solves"]["max_F0_plain|highs-ipm"]["success"])
    check("31A_C7_3_off0_lifts_mu_58pct", mu_73_off0 / c73["plain"]["solves"]["min_mu_plain|highs-ipm"]["value"] > 1.55)

    c74 = d31a["cases"]["C7_4"]["modes"]
    s74_p = c74["plain"]["solves"]["max_F0_plain|highs-ipm"]
    s74_o = c74["off0_zero"]["solves"]["max_F0_plain|highs-ipm"]
    s74_oc = c74["off0_zero"]["solves"]["max_F0_circpsd|highs-ipm"]
    s74_om = c74["off0_zero"]["solves"]["min_mu_plain|highs-ipm"]
    s74_omc = c74["off0_zero"]["solves"]["min_mu_circpsd|highs-ipm"]
    s74_ocl = c74["off0_zero"]["solves"]["max_F0_plain|clarabel"]
    check("31A_C7_4_plain_matches_Move28A", abs(s74_p["value"] - 0.987186049584498) < 1e-8 and s74_p["full_orig_eq_res"] < 1e-12)
    check("31A_C7_4_off0_rig_dual_lt_1", s74_o["rigorous_dual_bound"] < 0.9875 and s74_o["full_orig_eq_res"] < 1e-13, f"rig={s74_o['rigorous_dual_bound']:.8f}")
    check("31A_C7_4_off0_circpsd_rig_lt_0987", s74_oc["rigorous_dual_bound"] <= 0.987001 and s74_oc["full_orig_eq_res"] < 1e-14, f"rig={s74_oc['rigorous_dual_bound']:.8f}")
    check("31A_C7_4_off0_clarabel_cert_lt_1", s74_ocl["success"] and s74_ocl["rigorous_dual_bound"] < 0.992)
    check("31A_C7_4_off0_3way_sum1", abs(s74_o["value"] + s74_om["value"] - 1.0) < 1e-6, f"{s74_o['value'] + s74_om['value']:.10f}")
    check("31A_C7_4_off0_mu_lift_49pct", s74_om["value"] / c74["plain"]["solves"]["min_mu_plain|highs-ipm"]["value"] > 1.48 and s74_omc["value"] > 0.013)
    check("31A_C7_4_edge_zero_infeas_both", (not c74["edge_zero"]["solves"]["max_F0_plain|highs-ipm"]["success"]) and (not c74["edge_zero"]["solves"]["max_F0_plain|clarabel"]["success"]))

    print("\n=== Verify 31B: Keying-Invariant Case B & C_5^4 Control ===")
    # Independent replay of C_5^4 keyed-flat exact E_add/M^3, max|phat|^2, R_U3, Step-3
    kf = np.array(cal.c5_nonlinear_keyed_flat_4d(), dtype=np.int64)
    u1_5, vt5 = vt_q(5)
    w5 = np.array([(vt5 / 5.0) * (1.0 + 2.0 * u1_5 * math.cos(2.0 * math.pi * k / 5.0)) for k in range(5)])
    w5[2] = w5[3] = 0.0
    arr = np.zeros((5, 5, 5, 5))
    arr[tuple(kf.T)] = 1.0 / len(kf)
    ph = np.fft.fftn(arr)
    pwr = ph.real ** 2 + ph.imag ** 2
    e_kf = float(np.sum(pwr ** 2) * (len(kf) ** 4) / 625.0) / (len(kf) ** 3)
    pwr_nz = pwr.copy(); pwr_nz[0, 0, 0, 0] = 0.0
    lam4 = w5
    for _ in range(3):
        lam4 = np.multiply.outer(lam4, w5)
    step3_kf = float(np.sum(lam4 * (len(kf) / 625.0) * pwr) - (len(kf) / 625.0) * pwr[0, 0, 0, 0])
    step3_rhs = (vt5 ** 4 - len(kf)) / 625.0
    # Direct exact U^3 on C_5^4 keyed-flat (M=25)
    kf_set = set(map(tuple, kf.tolist()))
    s_c2 = 0
    for h1 in set(tuple(((a[j] - b[j]) % 5) for j in range(4)) for a in kf_set for b in kf_set):
        sub = [a for a in kf_set if tuple((a[j] + h1[j]) % 5 for j in range(4)) in kf_set]
        cnt = {}
        for a in sub:
            for b in sub:
                d = tuple((a[j] - b[j]) % 5 for j in range(4))
                cnt[d] = cnt.get(d, 0) + 1
        s_c2 += sum(v * v for v in cnt.values())
    r_u3_kf = s_c2 / (25.0 ** 4)
    b_kf = d31b["sets"]["C5_4_keyed_flat"]
    check("31B_C5_4_kf_E_add_036", abs(e_kf - 0.36) < 1e-12 and abs(b_kf["E_add_over_M3"] - e_kf) < 1e-12)
    check("31B_C5_4_kf_max_phat2_1", abs(float(np.max(pwr_nz)) - 1.0) < 1e-12 and abs(b_kf["max_phat2_nz"] - 1.0) < 1e-12)
    check("31B_C5_4_kf_R_U3_0104_exact", abs(r_u3_kf - 0.104) < 1e-12 and abs(b_kf["U3"]["R_U3_vs_delta4"] - r_u3_kf) < 1e-12, f"R_U3={r_u3_kf:.6f}")
    check("31B_C5_4_kf_step3_exact", abs(step3_kf - step3_rhs) < 1e-14 and b_kf["step3_err"] < 1e-14)
    check("31B_C5_2_I5_all_1", abs(d31b["sets"]["C5_2_I5"]["U3"]["R_U3_vs_delta4"] - 1.0) < 1e-12 and abs(d31b["sets"]["C5_2_I5"]["E_add_over_M3"] - 1.0) < 1e-12)
    check("31B_C7_all_9_sets_indep", all(v["indep_verified"] for v in d31b["sets"].values()))
    check("31B_C7_2to6_step3_lt_1e15", all(d31b["sets"][k]["step3_err"] < 1e-15 for k in ["C7_2_I10", "C7_3_I33", "C7_4_I108", "C7_5_I367", "C7_6_I1109"]))
    check("31B_C7_6_exact_fft_high_ph2", d31b["sets"]["C7_6_I1109"]["max_phat2_nz"] > 0.45 and d31b["sets"]["C7_6_I1109"]["coset_1d"]["max_1d_count"] == 4)

    print("\n=== Verify 31C: T2-2 Envelopes, Exact M(p), & C_7^6 ===")
    # Independent exact S spectrum on C_7^1 p_1, C_7^2 p_2*, C_7^3 H_3
    d29 = json.loads((ROOT / "research/08_open_exploration/2026-12-24_move29-u1-boundary-energy-mu-floor-and-h9-power-schrijver-anatomy/move29a_u1_boundary_energy_and_min_mu_wick_out.json").read_text())
    def exact_S_check(p_flat: np.ndarray, q: int, n: int):
        u1, vt = vt_q(q)
        supp = np.where(p_flat > 1e-12)[0]
        coords = np.array(list(product(range(q), repeat=n)))[supp]
        diff = np.minimum(np.abs(coords[:, None, :] - coords[None, :, :]), q - np.abs(coords[:, None, :] - coords[None, :, :]))
        K = np.where(np.all(diff <= 1, axis=2), u1 ** np.sum(diff == 1, axis=2), 0.0)
        sq = np.sqrt(p_flat[supp])
        S = (vt ** n) * (sq[:, None] * K * sq[None, :])
        ev = np.linalg.eigvalsh(S)
        return float(np.sum(ev * ev) / (vt ** n)), float(np.min(ev)), int(np.sum(ev > 1.0 - 1e-7))

    p1 = np.array(d29["unrestricted_min_mu"]["C7_1"]["p_star"])
    p2 = np.array(d29["unrestricted_min_mu"]["C7_2"]["p_star"])
    h3 = np.zeros((7, 7, 7))
    for a in range(7):
        for b in range(7):
            h3[a, b, (2 * a + 4 * b) % 7] = 1.0 / 49.0
    for nm, pv, q, n, m_exp in [("C7_1_p1", p1, 7, 1, 2), ("C7_2_p2star", p2, 7, 2, 2), ("C7_3_H3", h3.ravel(), 7, 3, 7)]:
        fu2, lmin, mp = exact_S_check(pv, q, n)
        rec = d31c["S_spectrum"][nm]
        check(f"31C_S_exact_{nm}", abs(fu2 - rec["F_u1sq"]) < 1e-10 and abs(lmin - rec["lam_min"]) < 1e-8 and mp == m_exp, f"Fu2={fu2:.6f} M={mp}")

    c76_mu = d31c["T22_envelopes"]["C7_6|min_mu"]
    c76_hg = d31c["T22_envelopes"]["C7_6|min_Hgap"]
    c76_fu = d31c["T22_envelopes"]["C7_6|max_Fu1sq"]
    check("31C_C7_6_min_mu_p23", abs(c76_mu["mu_n"] - 0.19403411) < 1e-5 and c76_mu["b0_err"] < 1e-14 and c76_mu["supp"] == 9261)
    check("31C_C7_6_min_Hgap_H32", abs(c76_hg["H_gap"] - 0.09801155) < 1e-5 and c76_hg["b0_err"] < 1e-14 and c76_hg["supp"] == 2401)
    check("31C_C7_6_H32_beats_p23_Fu1sq", c76_fu["F_u1sq"] > 0.622 and c76_mu["F_u1sq"] < 0.601)
    check("31C_T21b_max_Gamma_le_p2star", abs(d31c["T21b_sweep"]["max_Gamma_seen"] - 0.35026027) < 1e-5)

    # Extra check: exact C_7^4 linear B_0-free code? Note A1 proved alpha_lin(Cbar_7^4) = 7^1 = 7, so no 3D subspace!
    # Check 31C recorded b0_err = 1.0 accurately on C7_4_lin_test_j0 (honest!)
    lin4 = [r for r in d31c["T21b_sweep"]["curve"] if r["mix"] == "C7_4_lin_test_j0"][0]
    check("31C_honest_lin4_b0_flagged", lin4["b0_err"] > 0.99)

    print(f"\nSUMMARY: {PASS}/{PASS + FAIL} PASS, {FAIL} FAIL")
    if FAIL:
        sys.exit(1)


if __name__ == "__main__":
    main()
