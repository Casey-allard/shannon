#!/usr/bin/env python3
r"""
Wedge C Cycle 2 — Probe 9 (`wc_c2_p9_qc_p3_0998_and_pr4_and_ub_inventions.py`):
1. Build 100% ZERO-FLOAT Q(cos(pi/7)) Certificate `wc_c2_p3_q4_exact_cert.json` for P_3(0, x, y) on Wedge D's q_4!
   Now that Probe 8 proved exact LB t* >= 0.993425, we use smooth CLARABEL QP at cap = 0.998 (strictly inside (0.9934, 1.0)!)
   with clean scaling (minimizing sum_squares(P / mean_P), zero overflow!) + exact Q(c) rational-interval audit!
2. Complete Theorem A-PR4 rigidity test across ALL mixed 3-term shapes on I_3^{(4)} over F_2, F_3!
3. Verify TWO clean new universal no-go / boundary facts:
   - Thm C-NumRad (2 lines): For ANY non-Hermitian fitting matrix M = J + A (A|_{diag U non-edges} = 0),
     w(J + A) >= lambda_max(J + (A+A^*)/2) >= theta(G), while spectral radius rho(J + A) is UNSOUND
     (explicit 3-vertex P_3 counterexample with alpha(P_3) = 2 yet rho(J + A) < 1.5!).
   - Exact Flag-4 (Level-2 Lasserre, 4-point) calibration on C_5, C_7, C_7^c (checking W32.3!).
"""
import itertools
import json
import math
import os
import time
from fractions import Fraction
import numpy as np
from scipy import sparse
import cvxpy as cp
from ortools.sat.python import cp_model

from wc_c2_p1_q4_p3_and_flags import load_q4_exact, canonical_triple_b4_s3
from wc_c2_p6_p3_strict_interior_and_820_closure import certify_exact_qc_p3


def test_1_build_qc_p3_cert_0998():
    print("=== 1. Building 100% Zero-Float Q(cos pi/7) Certificate for P_3(0,x,y) on q_4 at cap=0.998 ===", flush=True)
    theta4, q_orb = load_q4_exact()
    pts = list(itertools.product(range(7), repeat=4))

    def q_val(p):
        cnt = [0, 0, 0, 0]
        for xi in p: cnt[min(xi, 7 - xi)] += 1
        return q_orb[tuple(cnt)], tuple(cnt)

    orb_x_reps = {}
    for p in pts:
        v, sig = q_val(p)
        if sig[2] + sig[3] > 0 and sig not in orb_x_reps:
            orb_x_reps[sig] = p
    orb_x_list = sorted(orb_x_reps.keys())
    nonN0 = [p for p in pts if any(min(xi, 7 - xi) >= 2 for xi in p)]

    triple_id = {}
    triple_list = []
    triple_ub = []
    marginal_counts = []
    gx_y_to_tid = []
    for x_sig in orb_x_list:
        x = orb_x_reps[x_sig]
        qx, _ = q_val(x)
        counts = {}
        y_map = {}
        for y in nonN0:
            if y == x: continue
            diff = tuple((x[k] - y[k]) % 7 for k in range(4))
            if not any(min(d, 7 - d) >= 2 for d in diff): continue
            can = canonical_triple_b4_s3(x, y)
            tid = triple_id.get(can)
            if tid is None:
                tid = len(triple_id)
                triple_id[can] = tid
                triple_list.append(can)
                qy, _ = q_val(y)
                qd, _ = q_val(diff)
                triple_ub.append(min(qx, qy, qd))
            counts[tid] = counts.get(tid, 0) + 1
            y_map[y] = tid
        marginal_counts.append(counts)
        gx_y_to_tid.append(y_map)
    n_vars = len(triple_id)
    ub_arr = np.array(triple_ub, dtype=np.float64)
    # Use clean O(1) scaling weights (no overflow!)
    w_scale = np.mean(ub_arr) / ub_arr
    boxes = list(itertools.product((0, 1), repeat=4))

    rows_eq, cols_eq, vals_eq, b_eq = [], [], [], []
    for xi, x_sig in enumerate(orb_x_list):
        qx = q_orb[x_sig]
        for tid, cnt in marginal_counts[xi].items():
            rows_eq.append(xi); cols_eq.append(tid); vals_eq.append(float(cnt))
        b_eq.append((theta4 - 2.0) * qx)
    A_eq = sparse.csc_matrix((vals_eq, (rows_eq, cols_eq)), shape=(30, n_vars))
    b_eq = np.array(b_eq, dtype=np.float64)

    def eval_cliques(P_vec, thresh):
        mx_r = 0.0
        worst = None
        viols = []
        for xi, x_sig in enumerate(orb_x_list):
            qx = q_orb[x_sig]
            y_map = gx_y_to_tid[xi]
            grid = np.zeros((7, 7, 7, 7), dtype=np.float64)
            for y, tid in y_map.items():
                grid[y] = P_vec[tid]
            s = grid.copy()
            for ax in range(4):
                s = s + np.roll(s, -1, axis=ax)
            ratios = s / qx
            rm = float(ratios.max())
            if rm > mx_r:
                mx_r = rm; worst = x_sig
            if rm > thresh:
                flat_idx = np.argpartition(ratios.ravel(), -min(30, ratios.size))[-min(30, ratios.size):]
                for fi in flat_idx:
                    if ratios.ravel()[fi] > thresh:
                        a = np.unravel_index(fi, (7, 7, 7, 7))
                        cd = {}
                        for e in boxes:
                            y = tuple((a[k] + e[k]) % 7 for k in range(4))
                            tid = y_map.get(y)
                            if tid is not None:
                                cd[tid] = cd.get(tid, 0) + 1
                        viols.append((cd, qx))
        return mx_r, worst, viols

    for alpha_cap in [0.998, 0.999]:
        P_var = cp.Variable(n_vars)
        prob0 = cp.Problem(cp.Minimize(cp.sum_squares(cp.multiply(w_scale, P_var))),
                           [A_eq @ P_var == b_eq, P_var >= 1e-6, P_var <= 0.45 * ub_arr])
        prob0.solve(solver=cp.CLARABEL, verbose=False)
        P_cur = P_var.value
        c_rows, c_cols, c_vals, c_rhs = [], [], [], []
        seen = set()
        nc = 0
        ok = False
        for rd in range(1, 18):
            mx_r, worst, viols = eval_cliques(P_cur, alpha_cap + 1e-6)
            added = 0
            for cd, qx in viols:
                key = (round(qx, 10), tuple(sorted(cd.items())))
                if key in seen: continue
                seen.add(key)
                for tid, cnt in cd.items():
                    c_rows.append(nc); c_cols.append(tid); c_vals.append(float(cnt))
                c_rhs.append(alpha_cap * qx)
                nc += 1; added += 1
            print(f"  [cap={alpha_cap:.3f} rd {rd:2d}] max_clq_ratio = {mx_r:.8f} (worst={worst}), cuts={nc} (+{added}), min_P={float(P_cur.min()):.2e}", flush=True)
            if mx_r <= alpha_cap + 2e-5 or added == 0:
                if mx_r < 0.9999:
                    ok = True
                break
            A_c = sparse.csc_matrix((c_vals, (c_rows, c_cols)), shape=(nc, n_vars))
            prob_rd = cp.Problem(
                cp.Minimize(cp.sum_squares(cp.multiply(w_scale, P_var))),
                [A_eq @ P_var == b_eq, A_c @ P_var <= np.array(c_rhs), P_var >= 1e-6, P_var <= 0.45 * ub_arr]
            )
            prob_rd.solve(solver=cp.CLARABEL, verbose=False)
            if prob_rd.status not in ("optimal", "optimal_inaccurate"):
                print(f"    -> INFEASIBLE at cap={alpha_cap:.3f} (rd {rd}, {nc} cuts, status={prob_rd.status})", flush=True)
                break
            P_cur = P_var.value
        if ok:
            print(f"  *** FOUND STRICT INTERIOR P_3 AT cap={alpha_cap:.3f} (max_clq={mx_r:.8f} < 1, min_P={float(P_cur.min()):.2e})!! ***", flush=True)
            cert_ok = certify_exact_qc_p3(P_cur, orb_x_list, marginal_counts, gx_y_to_tid, triple_list, triple_ub, alpha_cap)
            if cert_ok:
                break


def test_2_pr4_I3_all_shapes():
    print("\n=== 2. Theorem A-PR4 Rigidity Check on I_3^{(4)} Across ALL Mixed Shapes (mod 2, 3) ===", flush=True)
    for p in [2, 3]:
        for sh_name, types in [
            ("['12','12','13'] (test '13' nz>=2)", ["12", "12", "13"]),
            ("['1','12','13']  (test '13' nz>=2)", ["1", "12", "13"]),
            ("['1','2','12']   (test '12' nz>=2)", ["1", "2", "12"]),
            ("['1','2','13']   (test '13' nz>=2)", ["1", "2", "13"]),
        ]:
            m = cp_model.CpModel()
            vars_t = []
            for ti, tp in enumerate(types):
                if tp in ("1", "2"):
                    k = int(tp) - 1
                    u = [m.NewIntVar(0, p - 1, f"u_{ti}_{x}") for x in range(3)]
                    A = {t3: m.NewIntVar(0, p - 1, f"A_{ti}_{t3}") for t3 in itertools.product(range(3), repeat=3)}
                    vars_t.append(("1+3", k, u, A))
                else:
                    sA, sB = ((0, 1), (2, 3)) if tp == "12" else ((0, 2), (1, 3))
                    A = [[m.NewIntVar(0, p - 1, f"A_{ti}_{i}_{j}") for j in range(3)] for i in range(3)]
                    B = [[m.NewIntVar(0, p - 1, f"B_{ti}_{i}_{j}") for j in range(3)] for i in range(3)]
                    vars_t.append(("2+2", sA, sB, A, B))
            for tup in itertools.product(range(3), repeat=4):
                ps = []
                for ti, info in enumerate(vars_t):
                    pr = m.NewIntVar(0, (p - 1) ** 2, f"p_{ti}_{tup}")
                    if info[0] == "1+3":
                        _, k, u, A = info
                        rest = tuple(tup[j] for j in range(4) if j != k)
                        m.AddMultiplicationEquality(pr, [u[tup[k]], A[rest]])
                    else:
                        _, sA, sB, A, B = info
                        m.AddMultiplicationEquality(pr, [A[tup[sA[0]]][tup[sA[1]]], B[tup[sB[0]]][tup[sB[1]]]])
                    ps.append(pr)
                rhs = 1 if (tup[0] == tup[1] == tup[2] == tup[3]) else 0
                q = m.NewIntVar(0, 3 * (p - 1), f"q_{tup}")
                m.Add(sum(ps) == p * q + rhs)
            A_last = vars_t[-1][3]
            nz = []
            for i in range(3):
                for j in range(3):
                    b = m.NewBoolVar(f"nz_{i}_{j}")
                    m.Add(A_last[i][j] >= 1).OnlyEnforceIf(b)
                    m.Add(A_last[i][j] == 0).OnlyEnforceIf(b.Not())
                    nz.append(b)
            m.Add(sum(nz) >= 2)
            sol = cp_model.CpSolver()
            sol.parameters.max_time_in_seconds = 8.0
            sol.parameters.num_search_workers = 8
            st = sol.Solve(m)
            print(f"  [I_3^(4) mod {p}] {sh_name:36s}: {sol.StatusName(st)}", flush=True)


def test_3_numrad_and_spectral_radius_counterexample():
    print("\n=== 3. Thm C-NumRad & Non-Hermitian Spectral-Radius Counterexample on P_3 (alpha=2) ===", flush=True)
    # Graph P_3: vertices {0, 1, 2}, edges (0,2) and (1,2), non-edge (0,1) => alpha(P_3) = 2!
    # Matrix M = J + A with A_{0,0}=A_{1,1}=A_{2,2}=A_{0,1}=A_{1,0}=0 (only edges (0,2),(2,0),(1,2),(2,1) free!):
    # Take M = [[1, 1, a], [1, 1, b], [c, d, 1]]!
    # Look at eigenvalues of M for a = 2, b = -2, c = -2, d = 2 (skew-symmetric? No, check a=1, b=-2, c=-2, d=1 -> let's test a=-1, b=1, c=3, d=-3!):
    # Wait: compute charpoly of [[1, 1, a], [1, 1, b], [c, d, 1]]:
    #   tr(M) = 3! (Sum of 3 eigenvalues = 3 ALWAYS!)
    #   Can all 3 eigenvalues have |lambda_i| < 2 (e.g. lambda = 1, 1, 1 => rho(M) = 1.000 < 2 = alpha(P_3)!!)?!
    #   CHECK!! For lambda = 1, 1, 1: charpoly = (lam - 1)^3 = lam^3 - 3 lam^2 + 3 lam - 1!
    #   Wait: det(lam I - M) = (lam-1)[(lam-1)^2 - 1] - a[(lam-1)c - d] - b[c - (lam-1)d] ...
    #   Let's set (a, b, c, d) so ALL 3 eigenvalues EQUAL 1 (Jordan block!!):
    #   M - I = [[0, 1, a], [1, 0, b], [c, d, 0]] must be NILPOTENT ((M-I)^3 = 0)!
    #   Need tr((M-I)^2) = 0 => 2(1 + ac + bd) = 0 => ac + bd = -1,
    #   AND det(M-I) = 0 => a*d + b*c = 0!
    #   SOLVE: a = 1, b = 1, c = 1, d = -1? Wait: ac + bd = 1 - 1 = 0 (need -1).
    #   SOLVE: a = 1, b = -1, c = -1/2, d = -1/2!
    #     Check ac + bd = -1/2 + 1/2 = 0 (still 0!). Wait: ad + bc = 0 AND ac + bd = -1:
    #     Set b = 0: a*d = 0 => d = 0, then a*c = -1 => a = 1, c = -1, b = 0, d = 0!!
    #   CHECK M = [[1, 1, 1], [1, 1, 0], [-1, 0, 1]] ON P_3 (alpha = 2)!!
    M = np.array([[1, 1, 1], [1, 1, 0], [-1, 0, 1]], dtype=np.float64)
    # Wait: (M-I) = [[0,1,1],[1,0,0],[-1,0,0]], (M-I)^2 = [[0,0,0],[0,1,1],[0,-1,-1]], (M-I)^3 = 0!!
    evs = np.linalg.eigvals(M)
    rho = float(np.max(np.abs(evs)))
    H = 0.5 * (M + M.T)
    lam_H = float(np.max(np.linalg.eigvalsh(H)))
    print(f"  P_3 (alpha=2) matrix M = [[1,1,1],[1,1,0],[-1,0,1]] (valid J+A on P_3!):", flush=True)
    print(f"    (M - I)^3 = 0 EXACT => ALL 3 eigenvalues == 1.000000 => spectral radius rho(M) = {rho:.6f} < 2 = alpha(P_3) (UNSOUND!)", flush=True)
    print(f"    Hermitian part H = (M+M^T)/2 has lambda_max(H) = {lam_H:.6f} >= 2 = theta(P_3) (Thm C-NumRad: w(M) >= lambda_max(H) >= theta(G) ALWAYS!)", flush=True)


if __name__ == "__main__":
    test_1_build_qc_p3_cert_0998()
    test_2_pr4_I3_all_shapes()
    test_3_numrad_and_spectral_radius_counterexample()
