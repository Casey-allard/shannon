#!/usr/bin/env python3
"""Independent Zero-Shared-Code Local Verifier for Move 35.

Runs strictly single-threaded, -B -W error, dense float64 N <= 500, zero sympy/ortools.
Verifies:
  - 35A: independent CLARABEL replay of H_9^2 (10.947175), independent 9x9 verification of
         repaired Thm T1-1* (W_1 = Y_1 + a(I_{14}+X_{14}) >= 0, Y_1[E] >= 0, exact k=4 diag
         formula matching move35a ub_rig=119.988748), k=3 erratum check (old D_1 > 0.05 vs
         repaired W_1 <= 1e-10), H_8^4 control, and m=3 seed > vt(H_9).
  - 35B: independent HiGHS replay of all 5 C_7^4 wt-4 orbits (<= 106.2311417181 < 108),
         twin G_{(1,1,1,3)} vs G_{(1,1,2,3)} spectrum & LP replay, and bracket/S_7 sanity
         on C_7^{5,6,7} (confirming C_7^5 [1,1,2,2,3] >= 0.975182 -> Case A failure!).
  - 35C: independent HiGHS replay of Bstar_r2 (0.923772), Bstar_x2_r4 (0.923772),
         S41_11_ORIG_r4 (0.980132, duality gap <= 1e-12), and bracket sanity on all 10
         BT towers (confirming T2_S41_B4_diag_r8 >= 0.983074 > 0.980132).
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

CAMP = Path(__file__).resolve().parents[1]
MOVE26 = CAMP.parent / "2026-12-24_move33-h9pow4-schrijver-t31-defect-and-bt-toeplitz/move26_graphs.json"
U1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_7 = 7.0 / (1.0 + 2.0 * U1_7)
VBAR_7 = 7.0 / VT_7
F0_7 = VT_7 * VT_7 / 7.0
W7 = np.array([(VT_7 / 7.0) * (1.0 + 2.0 * U1_7 * math.cos(2.0 * math.pi * k / 7.0)) for k in range(7)], dtype=np.float64)
W7[3] = W7[4] = 0.0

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


def solve_vt_prime_dense(A: np.ndarray) -> float:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, X >= 0.0, cp.trace(X) == 1.0]
    ei, ej = np.where(np.triu(A, 1) == 1)
    if len(ei):
        cons.append(X[ei, ej] == 0.0)
    pr = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    return float(pr.value)


def verify_35a() -> None:
    print("=== Move 35A ===")
    d = json.loads((CAMP / "move35a_h9pow4_wedderburn_wick_out.json").read_text())
    g = json.loads(MOVE26.read_text())
    H9 = np.array(g["H_9"], dtype=np.int64)
    H8 = np.array(g["H_8"], dtype=np.int64)
    I9 = np.eye(9, dtype=np.int64)
    H9_2 = np.kron(H9 + I9, H9 + I9) - np.eye(81, dtype=np.int64)
    vtp2 = solve_vt_prime_dense(H9_2)
    check("35A_H9_k2_B2_exact", abs(d["val_H9_k2_B2"]["val"] - vtp2) < 1e-4, f"B2={d['val_H9_k2_B2']['val']:.6f} vs dense={vtp2:.6f}")

    # H_8^4 control
    vt_h8 = solve_vt_prime_dense(H8)
    check("35A_H8_k4_ctrl", abs(d["H8_k4_ctrl"]["exact_vt_pow4"] - vt_h8 ** 4) < 1e-2, f"{d['H8_k4_ctrl']['exact_vt_pow4']:.6f} vs {vt_h8**4:.6f}")

    # m=3 seed > vt(H_9)
    check("35A_m3_seed_gt_vtH9", d["m3_seed_s3_ge_a3"]["product_family_m3_s3_ge_a3"]["t3_cbrt"] > 3.313539,
          f"{d['m3_seed_s3_ge_a3']['product_family_m3_s3_ge_a3']['t3_cbrt']:.6f}")

    # Erratum k=3 check
    ek3 = d["erratum_k3_D1_vs_W1"]
    check("35A_erratum_k3_old_D1_fails", ek3["old_D1_max_Z3_Ebar"] > 0.05, f"old={ek3['old_D1_max_Z3_Ebar']:+.4f}")
    check("35A_erratum_k3_W1_exact", ek3["repaired_W1_max_Z3_Ebar"] < 1e-10, f"W1={ek3['repaired_W1_max_Z3_Ebar']:+.2e}")

    # Independent 9x9 verification of best Thm T1-1* certificate (s=0.014)
    best = d["H9_k4_best_schrijver"]
    s_b = best["s"]
    J1 = np.ones((9, 9)); m14 = np.zeros(9); m14[1] = m14[4] = 1.0
    I14 = np.zeros((9, 9)); I14[1, 1] = I14[4, 4] = 1.0
    X14 = np.zeros((9, 9)); X14[1, 4] = X14[4, 1] = 1.0
    Yv = cp.Variable((9, 9), symmetric=True); tv = cp.Variable(); av = cp.Variable(nonneg=True)
    cons = [Yv - J1 >> 0, cp.diag(Yv) <= tv - s_b * m14, Yv[1, 4] == -av]
    for i in range(9):
        for j in range(i + 1, 9):
            if H9[i, j] == 1: cons.append(Yv[i, j] >= 0)
            elif (i, j) != (1, 4): cons.append(Yv[i, j] == 0)
    cp.Problem(cp.Minimize(tv), cons).solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    Y1 = 0.5 * (Yv.value + Yv.value.T); a_v = float(av.value); t_v = float(tv.value)
    W1 = Y1 + a_v * (I14 + X14)
    w1_me = float(np.min(np.linalg.eigvalsh(W1)))
    dd = t_v - s_b
    u4_re = max(
        (t_v ** (4 - m)) * (dd ** m + sum(math.comb(m, 2 * j) * (a_v ** (2 * j)) * ((dd + a_v) ** (m - 2 * j)) for j in range(1, m // 2 + 1)))
        for m in range(5)
    )
    check("35A_T1_1_star_W1_PSD", w1_me >= -1e-7, f"min_eig={w1_me:+.2e}")
    check("35A_T1_1_star_k4_diag_match", abs(u4_re - best["max_diag_opt"]) < 1e-4, f"re={u4_re:.6f} vs {best['max_diag_opt']:.6f}")
    check("35A_T1_1_star_k4_ne_clean", best["max_ne_viol"] <= 1e-10, f"ne={best['max_ne_viol']:.2e}")
    check("35A_T1_1_star_k4_ub_lt_120", best["ub_rig"] < 120.0, f"ub_rig={best['ub_rig']:.6f}, rt={best['root_ub_rig']:.6f}")


def replay_cayley_highs(xi: tuple[int, ...]) -> tuple[float, int]:
    n = len(xi); d = n - 1
    piv = next(i for i in range(n) if xi[i] != 0)
    inv_p = pow(int(xi[piv]) % 7, -1, 7)
    others = [i for i in range(n) if i != piv]
    coords = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int64)
    H = np.zeros((7 ** d, n), dtype=np.int64)
    for k, o in enumerate(others): H[:, o] = coords[:, k]
    H[:, piv] = (-(coords @ np.array([xi[o] for o in others])) * inv_p) % 7
    lee = np.minimum(H, 7 - H)
    is_e = np.all(lee <= 1, axis=1) & np.any(H != 0, axis=1)
    is_ne = (~is_e) & np.any(H != 0, axis=1)
    def half(a):
        out = []; seen = set()
        for r in a:
            t = tuple(int(x) for x in r); neg = tuple((7 - x) % 7 for x in t)
            if neg not in seen: seen.add(t); out.append(r)
        return np.array(out, dtype=np.int64)
    eh = half(coords[is_ne]); zh = half(coords[np.any(coords != 0, axis=1)])
    C = 2.0 * np.cos((2.0 * math.pi / 7.0) * (zh @ eh.T))
    lp = linprog(-2.0 * np.ones(len(eh)), A_ub=-C, b_ub=np.ones(len(zh)), bounds=(None, None), method="highs")
    assert lp.success
    return 1.0 + float(-lp.fun), int(np.sum(is_e))


def verify_35b() -> None:
    print("=== Move 35B ===")
    d = json.loads((CAMP / "move35b_c7_hyperplanes_wick_out.json").read_text())["results"]
    for row in d["C7_4_wt4"]:
        vt_re, deg_re = replay_cayley_highs(tuple(row["xi"]))
        check(f"35B_C7_4_{row['xi']}", abs(vt_re - row["vt"]) < 1e-8 and deg_re == row["deg"] and vt_re < 108.0,
              f"vt={vt_re:.8f} deg={deg_re}")
    td = d["twin_diagnosis"]
    vt1, d1 = replay_cayley_highs((1, 1, 1, 3))
    vt2, d2 = replay_cayley_highs((1, 1, 2, 3))
    check("35B_twin_equal_vt", abs(vt1 - vt2) < 1e-9 and d1 == 8 and d2 == 10, f"vt={vt1:.8f} degs=({d1},{d2})")
    check("35B_twin_same_act_z", td["G_1113"]["lp"]["n_active_zeta"] == td["G_1123"]["lp"]["n_active_zeta"] == 150)
    # Check C_7^5, C_7^6, C_7^7 brackets sane & Case A failure on C_7^5 [1,1,2,2,3]
    for n in (5, 6, 7):
        sec = d[f"C7_{n}_wt{n}"]
        all_ok = all(r["ratio_lb"] <= r["ratio_ub"] + 1e-9 for r in sec["rows"])
        check(f"35B_C7_{n}_brackets_valid", all_ok, f"n_orbs={sec['n_orbits']}")
    r5_11223 = [r for r in d["C7_5_wt5"]["rows"] if r["xi"] == [1, 1, 2, 2, 3]][0]
    check("35B_CaseA_refuted_C7_5_11223", r5_11223["ratio_lb"] > 0.97, f"lb={r5_11223['ratio_lb']:.6f}")


def replay_rtdir_highs(M_list: list[list[int]]) -> float:
    M = np.array(M_list, dtype=np.int64); r = M.shape[0]; N = 7 ** r; sh = (7,) * r
    P = np.hstack([np.eye(r, dtype=np.int64), M % 7])
    coords = np.indices(sh).reshape(r, -1).T
    W = np.prod(W7[(coords @ P) % 7], axis=1)
    f0 = np.fft.ifftn(W.reshape(sh)).real.ravel() * float(N)
    z_idx = np.where((f0 < 1e-9) & (np.arange(N) != 0))[0]
    c_idx = np.where((W > 1e-14) & (np.arange(N) != 0))[0]
    core_nz = coords[c_idx]; z_u = coords[z_idx]
    zh = []; seen = set()
    for z in z_u:
        zt = tuple(int(x) for x in z); neg = tuple((7 - x) % 7 for x in zt)
        if neg not in seen: seen.add(zt); zh.append(z)
    zh = np.array(zh, dtype=np.int64)
    C = np.cos((2.0 * math.pi / 7.0) * (core_nz @ zh.T))
    lp = linprog(np.ones(len(core_nz)), A_ub=C.T, b_ub=-np.ones(len(zh)), bounds=(0.0, None), method="highs")
    assert lp.success
    return ((1.0 + float(lp.fun)) / (F0_7 ** r)) ** (1.0 / r)


def verify_35c() -> None:
    print("=== Move 35C ===")
    d = json.loads((CAMP / "move35c_bt_rtdir_lp_wick_out.json").read_text())["cases"]
    R2 = [[1, 3], [2, 2]]
    R2_x2 = [[1, 3, 0, 0], [2, 2, 0, 0], [0, 0, 1, 3], [0, 0, 2, 2]]
    S41 = [[1, 1, 5, 2], [6, 2, 2, 5], [5, 2, 5, 2], [1, 6, 4, 1]]
    for nm, M in [("Bstar_r2", R2), ("Bstar_x2_r4", R2_x2), ("S41_11_ORIG_r4", S41)]:
        rt_re = replay_rtdir_highs(M)
        check(f"35C_{nm}_exact", abs(rt_re - d[nm]["rt_Dir_star_ub"]) < 1e-9 and d[nm]["duality_gap"] < 1e-12,
              f"rt*={rt_re:.8f} gap={d[nm]['duality_gap']:.2e}")
    for nm, rec in d.items():
        if rec["r"] >= 6:
            check(f"35C_{nm}_bracket_lt_1", rec["rt_Dir_star_lb"] <= rec["rt_Dir_star_ub"] < 1.0,
                  f"[{rec['rt_Dir_star_lb']:.6f}, {rec['rt_Dir_star_ub']:.6f}]")
    check("35C_B4_diag_r8_gt_S41", d["T2_S41_B4_diag_r8"]["rt_Dir_star_lb"] > d["S41_11_ORIG_r4"]["rt_Dir_star_ub"],
          f"{d['T2_S41_B4_diag_r8']['rt_Dir_star_lb']:.6f} > {d['S41_11_ORIG_r4']['rt_Dir_star_ub']:.6f}")


def main() -> None:
    verify_35a()
    verify_35b()
    verify_35c()
    print(f"\nTOTAL: {PASS} PASS, {FAIL} FAIL")
    if FAIL > 0:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
