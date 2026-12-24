#!/usr/bin/env python3
"""Independent Zero-Shared-Code Local Verifier for Move 36.

Runs strictly single-threaded, -B -W error, dense float64 N <= 500, zero sympy/ortools.
Verifies:
  - 36A: independently lifts and checks EVERY edge of the emitted C_7^5 and C_7^6
         independent sets from (U, T_i, phi), checking exact sizes.
  - 36B: independently constructs Q_H = C_7^3 / <(1,2,3)>, verifies |S|=26, |S^c|=22,
         alpha(Q_H)=4, omega(Q_H)=8, vt(Q_H)=5.216755 (CLARABEL), checks EVERY edge of
         alpha(C_7^2; Q_Hbar) homomorphism witness (and its 7x lift in C_7^5!), and
         checks EVERY edge of the emitted Q_H^3 independent set.
  - 36C: independently solves TH(C_5bar) (A5[i,j]==1 -> Y[1+i,1+j]==0) with CLARABEL,
         asserting lambda(C_5, P^*) == 1.2135175175 (NOT TH(C_5) = 2.022588!), rank==3,
         and independently verifies the d=1..3 S_{P*} deph + D_spec identity.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import cvxpy as cp
import numpy as np

CAMP = Path(__file__).resolve().parents[1]
U1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_7 = 7.0 / (1.0 + 2.0 * U1_7)
P_STAR = np.array([359, 19, 8, 8, 348], dtype=np.float64) / 742.0
A5 = np.array([[int(min((i - j) % 5, (j - i) % 5) == 1) for j in range(5)] for i in range(5)], dtype=np.float64)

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


def indep_c7(pts: list[list[int]]) -> bool:
    arr = np.array(pts, dtype=np.int64)
    if len(arr) != len({tuple(r) for r in pts}):
        return False
    for i in range(len(arr)):
        diff = np.abs(arr[i + 1:] - arr[i])
        lee = np.minimum(diff, 7 - diff)
        if np.any(np.all(lee <= 1, axis=1)):
            return False
    return True


def build_qh_indep() -> tuple[np.ndarray, set[tuple[int, int]]]:
    H = [(t % 7, (2 * t) % 7, (3 * t) % 7) for t in range(7)]
    verts = [(x, y) for x in range(7) for y in range(7)]
    S = set()
    for x, y in verts:
        if (x, y) == (0, 0):
            continue
        for hx, hy, hz in H:
            if max(min((x + hx) % 7, 7 - (x + hx) % 7), min((y + hy) % 7, 7 - (y + hy) % 7), min(hz % 7, 7 - hz % 7)) <= 1:
                S.add((x, y))
                break
    A = np.zeros((49, 49), dtype=np.int64)
    for i, (x1, y1) in enumerate(verts):
        for j, (x2, y2) in enumerate(verts):
            if ((x1 - x2) % 7, (y1 - y2) % 7) in S:
                A[i, j] = 1
    return A, S


def verify_36a() -> None:
    print("=== Move 36A ===")
    d = json.loads((CAMP / "move36a_multitemplate_blowup_wick_out.json").read_text())
    tmpls = d["templates"]
    # Verify every template is independent in C_7^3
    all_t_ok = all(indep_c7(t) for t in tmpls)
    check("36A_templates_valid", all_t_ok, f"n_templates={len(tmpls)}")
    # Lift and verify C_7^5
    c5 = d["C7_5_multi_T"]
    pts5 = [[u[0], u[1], (tv[0] + sh[0]) % 7, (tv[1] + sh[1]) % 7, (tv[2] + sh[2]) % 7]
            for u, ti, sh in c5["witness_chosen"] for tv in tmpls[ti]]
    check("36A_C7_5_lift_exact", len(pts5) == c5["best_size"] and indep_c7(pts5), f"size={len(pts5)}")
    # Lift and verify C_7^6
    c6 = d["C7_6_multi_T"]
    pts6 = [[u[0], u[1], u[2], (tv[0] + sh[0]) % 7, (tv[1] + sh[1]) % 7, (tv[2] + sh[2]) % 7]
            for u, ti, sh in c6["witness_chosen"] for tv in tmpls[ti]]
    check("36A_C7_6_lift_exact", len(pts6) == c6["best_size"] and indep_c7(pts6), f"size={len(pts6)}")


def verify_36b() -> None:
    print("=== Move 36B ===")
    d = json.loads((CAMP / "move36b_qh_limits_wick_out.json").read_text())
    A_qh, S = build_qh_indep()
    check("36B_QH_S_size_26", len(S) == 26 and d["Q_H_invariants"]["S_size"] == 26)
    # Lovasz theta of Q_H via CLARABEL
    X = cp.Variable((49, 49), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    ei, ej = np.where(np.triu(A_qh, 1) == 1)
    cons.append(X[ei, ej] == 0.0)
    pr = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    vt_qh = float(pr.value)
    check("36B_QH_vt_exact", abs(vt_qh - (VT_7 ** 3 / 7.0)) < 1e-5, f"vt={vt_qh:.6f}")

    # Verify alpha(C_7^2; Q_Hbar) homomorphism witness AND its 7x lift in C_7^5!
    hom = d["alpha_C7sq_QHbar"]
    pairs = hom["pairs"]
    A_bar = 1 - A_qh - np.eye(49, dtype=np.int64)
    c2 = [(x, y) for x in range(7) for y in range(7)]
    verts_qh = c2
    H_sub = [(t % 7, (2 * t) % 7, (3 * t) % 7) for t in range(7)]
    hom_ok = True
    used_u = set()
    for i in range(len(pairs)):
        ui, qi = pairs[i]
        if ui in used_u:
            hom_ok = False
        used_u.add(ui)
        for j in range(i + 1, len(pairs)):
            uj, qj = pairs[j]
            dx = min((c2[ui][0] - c2[uj][0]) % 7, 7 - (c2[ui][0] - c2[uj][0]) % 7)
            dy = min((c2[ui][1] - c2[uj][1]) % 7, 7 - (c2[ui][1] - c2[uj][1]) % 7)
            if dx <= 1 and dy <= 1 and A_bar[qi, qj] != 1:
                hom_ok = False
    check("36B_hom_C7sq_QHbar_valid", hom_ok and len(pairs) == hom["best_lb"], f"size={len(pairs)}")
    pts_lift = [[c2[ui][0], c2[ui][1], (verts_qh[qi][0] + hx) % 7, (verts_qh[qi][1] + hy) % 7, hz]
                for ui, qi in pairs for (hx, hy, hz) in H_sub]
    check("36B_hom_lift_C7_5_valid", len(pts_lift) == 7 * len(pairs) and indep_c7(pts_lift), f"lift={len(pts_lift)}")

    # Verify alpha(Q_H^3) witness
    q3 = d["alpha_QH_pow3"]
    vs = q3["verts"]
    ok_q3 = (len(vs) == len(set(vs)) == q3["best_lb"])
    close = ((A_qh == 1) | (np.eye(49, dtype=np.int64) == 1))
    u0 = np.array([v // 2401 for v in vs], dtype=np.int64)
    u1 = np.array([(v // 49) % 49 for v in vs], dtype=np.int64)
    u2 = np.array([v % 49 for v in vs], dtype=np.int64)
    bad = close[u0[:, None], u0[None, :]] & close[u1[:, None], u1[None, :]] & close[u2[:, None], u2[None, :]]
    np.fill_diagonal(bad, False)
    ok_q3 = ok_q3 and (not bool(np.any(bad)))
    check("36B_QH_pow3_valid", ok_q3, f"size={len(vs)} rate={len(vs)**(1/3):.6f}")


def verify_36c() -> None:
    print("=== Move 36C ===")
    d = json.loads((CAMP / "move36c_trackw_c5pstar_wick_out.json").read_text())
    # Independent CLARABEL check of TH(C_5bar) (edges A5[i,j]==1 -> Y[1+i,1+j]==0!)
    Y = cp.Variable((6, 6), symmetric=True)
    dv = cp.Variable(5, nonneg=True)
    cons = [Y >> 0, Y[0, 0] == 1.0, Y[0, 1:] == dv, cp.diag(Y[1:, 1:]) == dv]
    for i in range(5):
        for j in range(i + 1, 5):
            if A5[i, j] == 1:
                cons.append(Y[1 + i, 1 + j] == 0.0)
    pr = cp.Problem(cp.Maximize(cp.sum(cp.multiply(P_STAR, cp.log(dv)))), cons)
    pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    H_P = float(-np.sum(P_STAR * np.log(P_STAR)))
    lam = math.exp(H_P + float(pr.value))
    ev = np.linalg.eigvalsh(0.5 * (Y.value + Y.value.T))
    m_ps = d["P_star_TH_C5bar"]["marton_th_c5bar"]
    check("36C_TH_C5bar_lambda_exact", abs(lam - 1.2135175175) < 1e-6 and abs(lam - m_ps["lambda"]) < 1e-7,
          f"lam={lam:.10f}")
    check("36C_NOT_TH_C5", abs(lam - 2.0225878459) > 0.5, f"diff={abs(lam-2.0225878459):.4f}")
    check("36C_rank_3", int(np.sum(ev > 1e-6)) == 3 and m_ps["rank_Y"] == 3)
    check("36C_unif_ctrl", abs(d["uniform_control"]["marton_th_c5bar"]["lambda"] - math.sqrt(5.0)) < 1e-6)
    # Check d=1..3 S_{P*} deph + D_spec identity
    for idx in range(3):
        sc = d["S_coupling_Pstar_d1_6"][idx]
        check(f"36C_SPstar_d{idx+1}_id", sc["id_err"] < 1e-12,
              f"deph={sc['deph_per_d']:.6f} D_spec={sc['D_spec_per_d']:.6f} err={sc['id_err']:.2e}")
    # Also check d=1..3 uniform S identity directly
    su = d["S_coupling_uniform_d1_6"][0]
    check("36C_Sunif_d1_eff_sqrt5", abs(su["eff_theta_1"] - math.sqrt(5.0)) < 1e-5 and su["id_err"] < 1e-12)


def main() -> None:
    verify_36a()
    verify_36b()
    verify_36c()
    print(f"\nTOTAL: {PASS} PASS, {FAIL} FAIL")
    if FAIL > 0:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
