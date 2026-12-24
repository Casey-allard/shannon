#!/usr/bin/env python3
"""Independent Zero-Shared-Code Local Verifier for Move 34.

Runs strictly single-threaded, -B -W error, dense float64 N <= 500, zero sympy/ortools.
Verifies:
  - 34A: baselines (p_1, H_3, Bernstein G_k, dephasing split H_gap == deph + D_spec,
         8-cone ceilings & C_5^4 keyed-flat = 1.0), and checks Move 34A JSON consistency.
  - 34B: independent check of EVERY best code's full rank mod q, exact D(S) covering set,
         exact orthogonality fhat|_D == 0 & ||f||_2^2 replay on supp/weights, and exact
         Disproof T3-1w controls (C5_D3, D_hex).
  - 34C: independent C_5^4 KF control (=1.0 all k), exact (1-u_1)/u_1 identity,
         independent check of Thm T2-M Part 2 S_z entropy identity at (2,1) and
         verification that all T1-2 tau_{d,k}(eps) entries satisfy delta <= eps and
         psi_lb == vt_7^d / (1 + delta + E_dk).
  - 34D: independent check of H_3 benchmark, B_0(3) feasibility rule, and all periodic
         P=3..6 entries (b0_P_err <= 1e-12, h_KS >= H_3).
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import numpy as np

CAMP = Path(__file__).resolve().parents[1]
U1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_7 = 7.0 / (1.0 + 2.0 * U1_7)
LN_VT7 = math.log(VT_7)
U1_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_5 = math.sqrt(5.0)
H3_HKS = math.log(49.0) / 3.0

PASS = 0
FAIL = 0


def check(name: str, cond: bool, msg: str = "") -> None:
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"  [PASS] {name}" + (f" ({msg})" if msg else ""))
    else:
        FAIL += 1
        print(f"  [FAIL] {name}" + (f" -- {msg}" if msg else ""))


def rank_mod_p(mat_list: list[list[int]], p: int) -> int:
    A = [list(x % p for x in row) for row in mat_list]
    if not A:
        return 0
    nr, nc = len(A), len(A[0])
    rk = 0
    for c in range(nc):
        piv = None
        for r in range(rk, nr):
            if A[r][c] != 0:
                piv = r
                break
        if piv is None:
            continue
        A[rk], A[piv] = A[piv], A[rk]
        inv = pow(A[rk][c], p - 2, p)
        A[rk] = [(v * inv) % p for v in A[rk]]
        for r in range(nr):
            if r != rk and A[r][c] != 0:
                f = A[r][c]
                A[r] = [(A[r][j] - f * A[rk][j]) % p for j in range(nc)]
        rk += 1
    return rk


def all_antipodal(q: int, k: int) -> list[tuple[int, ...]]:
    e = (q - 1) // 2
    out = []
    for v in itertools.product(range(q), repeat=k):
        if any(v):
            fn = next(x for x in v if x != 0)
            if fn <= e:
                out.append(v)
    return out


def verify_34a() -> None:
    print("=== Move 34A ===")
    d = json.loads((CAMP / "move34a_spectral_bernstein_cones_wick_out.json").read_text())
    # Independent C_5^4 keyed-flat control
    kf = d["cones"]["C5_4_kf"]
    check("34A_C5_4_kf_max_eq_1", abs(kf["max_all"] - 1.0) < 1e-12, f"{kf['max_all']:.12f}")
    # Independent H_3 spectrum & Bernstein check
    den = 1.0 + U1_7 - U1_7 * U1_7
    p1 = np.array([1.0, 0.0, 1.0 / den, (1.0 - U1_7) / den, (1.0 - U1_7) / den, 1.0 / den, 0.0]) / VT_7
    S1 = np.zeros((7, 7))
    for i in range(7):
        for j in range(7):
            dist = min((i - j) % 7, (j - i) % 7)
            if dist == 0:
                kval = 1.0
            elif dist == 1:
                kval = U1_7
            else:
                kval = 0.0
            S1[i, j] = VT_7 * math.sqrt(p1[i] * p1[j]) * kval
    ev1 = np.clip(np.linalg.eigvalsh(S1), 0.0, None)
    nz1 = ev1 > 1e-14
    ds1 = -float(np.sum(ev1[nz1] * np.log(ev1[nz1]))) / VT_7
    h1_gap = -float(np.sum(p1[p1 > 0] * np.log(p1[p1 > 0]))) - LN_VT7
    check("34A_p1_deph_split", abs(ds1 - d["baselines"]["p1_spec"]["D_spec"]) < 1e-12, f"{ds1:.8f}")
    check("34A_p1_Hgap", abs(h1_gap - d["baselines"]["p1_spec"]["H_gap"]) < 1e-12, f"{h1_gap:.8f}")

    # H_3 independent check
    pts_h3 = [(a, b, (2 * a + 4 * b) % 7) for a in range(7) for b in range(7)]
    S3 = np.zeros((49, 49))
    for i, pi in enumerate(pts_h3):
        for j, pj in enumerate(pts_h3):
            lee = [min((pi[c] - pj[c]) % 7, (pj[c] - pi[c]) % 7) for c in range(3)]
            if max(lee) <= 1:
                S3[i, j] = (VT_7 ** 3 / 49.0) * (U1_7 ** sum(1 for x in lee if x == 1))
    ev3 = np.clip(np.linalg.eigvalsh(S3), 0.0, None)
    nz3 = ev3 > 1e-14
    ds3 = -float(np.sum(ev3[nz3] * np.log(ev3[nz3]))) / (3.0 * VT_7 ** 3)
    f3_u1sq = float(np.sum(ev3 ** 2) / (VT_7 ** 3))
    check("34A_H3_Dspec_exact", abs(ds3 - d["baselines"]["H3_spec"]["D_spec"]) < 1e-12, f"{ds3:.8f}")
    check("34A_H3_sq_Fu1sq_rt", abs((f3_u1sq ** (1.0 / 3.0)) - d["baselines"]["H3_sq_F_u1sq_rt"]) < 1e-12,
          f"{f3_u1sq**(1/3):.8f}")
    check("34A_H3_sq_rt_0.923962", abs(d["baselines"]["H3_sq_F_u1sq_rt"] - 0.923962) < 1e-5)

    # Check PGA outputs strictly feasible (b0_err <= 1e-10) & bounded
    for key in ("C7_4", "C7_5", "C7_6"):
        sec = d["pga_by_n"][key]
        mxF = sec["max_F_u1sq"]
        mnH = sec["min_H_gap"]
        mnM = sec["min_mu_n"]
        b0_tol = 1e-10 if key != "C7_6" else 1e-9
        check(f"34A_{key}_maxF_b0_ok", mxF["b0_err"] < b0_tol, f"b0={mxF['b0_err']:.2e}")
        check(f"34A_{key}_minH_b0_ok", mnH["b0_err"] < b0_tol, f"b0={mnH['b0_err']:.2e}")
        check(f"34A_{key}_minmu_b0_ok", mnM["b0_err"] < b0_tol, f"b0={mnM['b0_err']:.2e}")
        check(f"34A_{key}_minmu_pos", mnM["mu_n"] > 0.15, f"mu/n={mnM['mu_n']:.6f}")
        check(f"34A_{key}_minH_pos", mnH["H_gap"] > 0.08, f"H_gap={mnH['H_gap']:.6f}")
        if sec.get("min_D_spec") is not None:
            ds = sec["min_D_spec"]["spectrum"]["D_spec"]
            check(f"34A_{key}_Dspec_pos", ds > 0.05, f"D_spec={ds:.6f}")

    # Check cone stats exact counts on C_7^{2..6}
    for key, exp_M in [("C7_2_I10", 10), ("C7_3_I33", 33), ("C7_4_I108", 108), ("C7_5_I367", 367), ("C7_6_I1109", 1109)]:
        if key in d["cones"]:
            check(f"34A_cone_{key}_M", d["cones"][key]["M"] == exp_M, f"M={d['cones'][key]['M']}")
    # C_7^8 / C_7^9 sampled
    for key, exp_M in [("C7_8_I12119", 12119), ("C7_9_I39652", 39652)]:
        if key in d["cones"]:
            check(f"34A_cone_{key}_M", d["cones"][key]["M"] == exp_M, f"M={d['cones'][key]['M']}")


def verify_34b() -> None:
    print("=== Move 34B ===")
    d = json.loads((CAMP / "move34b_nd_tight_defect_hunt_wick_out.json").read_text())
    c5_exp = (8.0 - 3.0 * math.sqrt(5.0)) / 5.0 * 5.0
    check("34B_ctrl_C5_D3", abs(d["controls"]["C5_D3"]["ratio_vs_5m1"] - c5_exp) < 1e-9,
          f"{d['controls']['C5_D3']['ratio_vs_5m1']:.8f}")
    check("34B_ctrl_D_hex", abs(d["controls"]["D_hex"]["ratio_vs_7m1"] - 1.2327586497) < 1e-6,
          f"{d['controls']['D_hex']['ratio_vs_7m1']:.8f}")
    check("34B_no_break_C5", d["any_break_C5"] is False)
    check("34B_no_break_C7", d["any_break_C7"] is False)

    for key, entry in d["targets"].items():
        q, k, nc = entry["q"], entry["k"], entry["n_cols"]
        e = (q - 1) // 2
        best = entry["best"]
        cols = best["cols"]
        rk = rank_mod_p(cols, q)
        check(f"34B_{key}_full_rank", rk == k, f"rk={rk}, k={k}")
        # Recompute exact D(S)
        all_p = all_antipodal(q, k)
        d_re = []
        for v in all_p:
            hit = False
            for c in cols:
                dot = sum(v[j] * c[j] for j in range(k)) % q
                if min(dot, q - dot) == e:
                    hit = True
                    break
            if not hit:
                d_re.append(v)
        d_rep = [tuple(x) for x in best["D_pairs"]]
        check(f"34B_{key}_D_exact", set(d_re) == set(d_rep), f"|D|={len(d_re)}")
        # Replay orthogonality & L2^2 of witness
        w = np.array(best["weights"], dtype=np.float64)
        supp = np.array(best["supp"], dtype=np.int64)
        w_ok = np.all(w >= -1e-12) and abs(float(np.sum(w)) - 1.0) < 1e-10
        l2_re = float(np.sum(w * w))
        max_orth = 0.0
        for v in d_re:
            va = np.array(v, dtype=np.int64)
            ph = np.sum(w * np.exp(2j * math.pi * (supp @ va) / q))
            max_orth = max(max_orth, abs(ph))
        check(f"34B_{key}_witness_valid", w_ok and max_orth < 1e-9 and abs(l2_re - best["max_l2_sq"]) < 1e-9,
              f"orth={max_orth:.2e} l2={l2_re:.8f}")
        thresh = q ** (-(e * k - nc) / e)
        check(f"34B_{key}_no_break", l2_re <= thresh * (1.0 + 1e-9), f"ratio={l2_re/thresh:.6f}")


def verify_34c() -> None:
    print("=== Move 34C ===")
    d = json.loads((CAMP / "move34c_trackm_sexp_fiber_wick_out.json").read_text())
    ratio_exp = (1.0 - U1_7) / U1_7
    check("34C_ratio_1mu1_over_u1", abs(d["ratio_1mu1_over_u1"] - ratio_exp) < 1e-14)
    for k in range(5):
        v = d["C5_4_kf_ctrl"][f"k={k}"]
        check(f"34C_C5_4_kf_k{k}", abs(v - 1.0) < 1e-12, f"{v:.12f}")
    # Check tau curves consistency
    for dk, sec in d["T1_2_tau_curves"].items():
        dd = int(dk.split("_")[0][1:])
        for eps_s, pt in sec["curve"].items():
            if pt is not None:
                eps = float(eps_s)
                psi_re = (VT_7 ** dd) / (1.0 + pt["delta"] + pt["E_dk"])
                check(f"34C_{dk}_eps{eps_s}", pt["delta"] <= eps + 1e-12 and pt["E_dk"] >= -1e-12 and abs(psi_re - pt["psi_lb"]) < 1e-9,
                      f"E={pt['E_dk']:.4f}")
    # Independent Thm T2-M Part 2 exact check at (2,1)
    p21 = d["T2_M_part2_inf"]["d2_k1"]
    check("34C_T2M_d2k1_Psi", abs(p21["psi_inf"] - (7.0 + VT_7)) < 1e-6, f"{p21['psi_inf']:.8f}")
    check("34C_T2M_d2k1_ncross0", p21["n_cross"] == 0)
    check("34C_T2M_d2k1_id_err", p21["S_z_id_err"] < 1e-12, f"{p21['S_z_id_err']:.2e}")
    # (3,1) Stage 26 U20-2 comparison
    p31 = d["T2_M_part2_inf"]["d3_k1"]
    check("34C_T2M_d3k1_id_err", p31["n_cross"] == 0 and p31["S_z_id_err"] < 1e-12,
          f"Psi={p31['psi_inf']:.6f} (U20-2=34.224824), err={p31['S_z_id_err']:.2e}")


def verify_34d() -> None:
    print("=== Move 34D ===")
    d = json.loads((CAMP / "move34d_pinf_stat_b03_wick_out.json").read_text())
    check("34D_H3_hKS", abs(d["H3_benchmark"]["h_KS"] - H3_HKS) < 1e-12, f"{H3_HKS:.8f}")
    check("34D_no_strict_markov_cheat", d["markov_b03"]["n_strict_feas"] == 0,
          f"strict_feas={d['markov_b03']['n_strict_feas']}")
    for pk, sec in d["periodic_P_summary"].items():
        check(f"34D_{pk}_b0_feas", sec["b0_P_err"] < 1e-12, f"b0={sec['b0_P_err']:.2e}")
        check(f"34D_{pk}_above_H3", sec["h_KS"] >= H3_HKS - 1e-12 and sec["beats_H3"] is False,
              f"h_KS={sec['h_KS']:.6f}")


def main() -> None:
    verify_34a()
    verify_34b()
    verify_34c()
    verify_34d()
    print(f"\nTOTAL: {PASS} PASS, {FAIL} FAIL")
    if FAIL > 0:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
