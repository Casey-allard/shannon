#!/usr/bin/env python3
"""Probe L1C: Exact Integer MacWilliams Closure for [13, 8]_7 (with H_5 & [10, 6]_7 Calibration).

Uses exact Z[u] / (u^3 + u^2 - 2u - 1) integer arithmetic (zero float rounding in K_mat).
Calibrates FIRST on H_5 ([5, 3]_7) and [10, 6]_7 (checking non-H_5^(+2) spectra),
then solves [13, 8]_7 with ALL exact linear-code constraints via HiGHS MILP (<=120s)
and OR-Tools CP-SAT (<=120s, 12 workers).
"""

import itertools
import json
import math
import os
import time
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import Bounds, LinearConstraint, milp


# ==============================================================================
# Exact Z[u] / (u^3 + u^2 - 2u - 1) arithmetic (u = 2 cos(2pi/7))
# ==============================================================================

def zu_add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def zu_scale(a, k):
    return (a[0] * k, a[1] * k, a[2] * k)


def zu_mul(a, b):
    a0, a1, a2 = a
    b0, b1, b2 = b
    d0 = a0 * b0
    d1 = a0 * b1 + a1 * b0
    d2 = a0 * b2 + a1 * b1 + a2 * b0
    d3 = a1 * b2 + a2 * b1
    d4 = a2 * b2
    return (
        d0 + d3 - d4,
        d1 + 2 * d3 - d4,
        d2 - d3 + 3 * d4,
    )


def poly_mul_zu(p, q, deg):
    res = {}
    for (a1, b1, c1), v1 in p.items():
        if v1 == (0, 0, 0):
            continue
        for (a2, b2, c2), v2 in q.items():
            if a1 + a2 + b1 + b2 + c1 + c2 <= deg:
                k = (a1 + a2, b1 + b2, c1 + c2)
                prod = zu_mul(v1, v2)
                if k in res:
                    res[k] = zu_add(res[k], prod)
                else:
                    res[k] = prod
    return res


def poly_add_scaled_zu(acc, p, scale):
    for k, v in p.items():
        sv = zu_scale(v, scale)
        if k in acc:
            acc[k] = zu_add(acc[k], sv)
        else:
            acc[k] = sv


def canon(a, b, c):
    return min((a, b, c), (b, c, a), (c, a, b))


def build_exact_kmat(d):
    """Build exact integer K0, K_mat for F_7^d nonzero projective classes."""
    u0 = (1, 0, 0)
    u1 = (0, 1, 0)      # 2 cos(2pi/7)
    u2 = (-2, 0, 1)     # 2 cos(4pi/7)
    u3 = (1, -1, -1)    # 2 cos(6pi/7)
    P = [
        [(1, 0, 0), (2, 0, 0), (2, 0, 0), (2, 0, 0)],
        [(1, 0, 0), u1, u2, u3],
        [(1, 0, 0), u2, u3, u1],
        [(1, 0, 0), u3, u1, u2],
    ]
    L_polys = [
        {(0, 0, 0): P[i][0], (1, 0, 0): P[i][1], (0, 1, 0): P[i][2], (0, 0, 1): P[i][3]}
        for i in range(4)
    ]
    pows = [[{(0, 0, 0): u0}] for _ in range(4)]
    for i in range(4):
        for _ in range(1, d + 1):
            pows[i].append(poly_mul_zu(pows[i][-1], L_polys[i], d))

    types = [(a, b, c) for a in range(d + 1) for b in range(d + 1 - a) for c in range(d + 1 - a - b)]
    classes = sorted({canon(*t) for t in types if sum(t) >= 1})
    c_idx = {cl: i for i, cl in enumerate(classes)}
    n_cls = len(classes)

    K0 = [0] * n_cls
    p0_d = pows[0][d]
    for i, clp in enumerate(classes):
        val = p0_d.get(clp, (0, 0, 0))
        assert val[1] == 0 and val[2] == 0, f"Non-rational K0 at {clp}: {val}"
        K0[i] = int(val[0])

    K_mat = [[0] * n_cls for _ in range(n_cls)]
    for j, cld in enumerate(classes):
        a, b, c = cld
        if a == b == c:
            reps_d = [(a, b, c, 6)]
        else:
            reps_d = [(a, b, c, 2), (b, c, a, 2), (c, a, b, 2)]
        acc = {}
        for da, db, dc, mult in reps_d:
            dz = d - da - db - dc
            p = poly_mul_zu(poly_mul_zu(pows[0][dz], pows[1][da], d), poly_mul_zu(pows[2][db], pows[3][dc], d), d)
            poly_add_scaled_zu(acc, p, mult)
        for i, clp in enumerate(classes):
            val = acc.get(clp, (0, 0, 0))
            assert val[1] == 0 and val[2] == 0, f"Non-integer K_mat[{i},{j}] at {clp}: {val}"
            K_mat[i][j] = int(val[0])

    mults = [6 if cl[0] == cl[1] == cl[2] else 2 for cl in classes]
    return classes, c_idx, K0, K_mat, mults


def lovasz_params(d, k):
    c_lov = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    lam = [1.0 + 2.0 * c_lov * math.cos(2.0 * math.pi * j / 7.0) for j in range(4)]
    w = [lam[j] / lam[0] for j in range(4)]
    theta = 7.0 / lam[0]
    budget = (theta ** d) / (7 ** k) - 1.0

    def line_e(a, b, c):
        def t(x, y, z):
            return 0.0 if z > 0 else (w[1] ** x) * (w[2] ** y)
        return 2.0 * (t(a, b, c) + t(b, c, a) + t(c, a, b))

    return theta, budget, line_e


# ==============================================================================
# 1. Exact Calibration on H_5 ([5, 3]_7) and H_5^(+2) ([10, 6]_7)
# ==============================================================================

def find_h5_parity_check():
    """Find exact 2 x 5 parity-check matrix P for H_5 ([5, 3]_7)."""
    pts = [(a, b) for a in range(7) for b in range(7) if (a, b) != (0, 0)]
    base = [(1, 0), (0, 1)]
    for c1, c2, c3 in itertools.combinations(pts, 3):
        cols = base + [c1, c2, c3]
        sums = set()
        ok = True
        for bits in itertools.product((0, 1), repeat=5):
            v0 = sum(bits[j] * cols[j][0] for j in range(5)) % 7
            v1 = sum(bits[j] * cols[j][1] for j in range(5)) % 7
            if (v0, v1) in sums:
                ok = False
                break
            sums.add((v0, v1))
        if ok:
            return np.array(cols, dtype=np.int64).T  # shape (2, 5)
    raise RuntimeError("H_5 not found")


def compute_exact_spectrum_from_P(P_mat, classes, c_idx, K0, K_mat, mults):
    """Given r x d parity-check matrix P_mat over F_7, compute exact dual n_j and primal m_i."""
    r, d = P_mat.shape
    n_cls = len(classes)
    u_all = np.array(np.meshgrid(*([np.arange(7)] * r), indexing="ij")).reshape(r, -1).T
    dual_words = (u_all @ P_mat) % 7
    c1 = np.sum((dual_words == 1) | (dual_words == 6), axis=1)
    c2 = np.sum((dual_words == 2) | (dual_words == 5), axis=1)
    c3 = np.sum((dual_words == 3) | (dual_words == 4), axis=1)
    vec_counts = np.zeros(n_cls, dtype=np.int64)
    for a, b, c in zip(c1[1:], c2[1:], c3[1:]):
        vec_counts[c_idx[canon(int(a), int(b), int(c))]] += 1
    assert np.all(vec_counts % 6 == 0)
    n_vec = (vec_counts // 6).tolist()
    assert sum(n_vec) == (7 ** r - 1) // 6

    m_vec = []
    for i, clp in enumerate(classes):
        total = K0[i] + sum(K_mat[i][j] * n_vec[j] for j in range(n_cls))
        denom = mults[i] * (7 ** r)
        assert total >= 0 and total % denom == 0, f"MacWilliams fail at {clp}: {total} mod {denom}"
        m_vec.append(total // denom)
        if clp[0] == 0 and clp[1] == 0:
            assert total == 0, f"Edge-free violated at {clp}: {total}"
    return n_vec, m_vec


def calibrate_h5_and_10_6():
    print("=== CALIBRATION: H_5 ([5, 3]_7) & [10, 6]_7 ===")
    P5 = find_h5_parity_check()
    classes5, c_idx5, K0_5, K_mat5, mults5 = build_exact_kmat(5)
    n5, m5 = compute_exact_spectrum_from_P(P5, classes5, c_idx5, K0_5, K_mat5, mults5)

    # Verify Pless P1 and P2 on H_5!
    wts5 = [sum(cl) for cl in classes5]
    p1_lhs = sum(wts5[j] * n5[j] for j in range(len(classes5)))
    p1_rhs = 5 * (7 ** 1)
    assert p1_lhs == p1_rhs, f"Pless P1 mismatch on H_5: {p1_lhs} != {p1_rhs}"

    m_wt2_5 = m5[c_idx5[(0, 1, 1)]]
    p2_lhs = sum((wts5[j] ** 2) * n5[j] for j in range(len(classes5)))
    p2_rhs = (7 ** 0) * (5 * (6 * 5 + 1) + 2 * m_wt2_5)
    assert p2_lhs == p2_rhs, f"Pless P2 mismatch on H_5: {p2_lhs} != {p2_rhs}"
    assert m_wt2_5 <= 5 // 2, f"Collinearity bound violated on H_5: {m_wt2_5} > 2"

    theta5, budget5, line_e5 = lovasz_params(5, 3)
    e_lov5 = sum(line_e5(*classes5[j]) * n5[j] for j in range(len(classes5)))
    print(f"  H_5 ([5,3]_7) VERIFIED:")
    print(f"    Dual n_j (sum={sum(n5)}): { {str(classes5[j]): n5[j] for j in range(len(classes5)) if n5[j] > 0} }")
    print(f"    Primal m_i (wt2={m_wt2_5} <= 2): { {str(classes5[i]): m5[i] for i in range(len(classes5)) if m5[i] > 0} }")
    print(f"    Pless P1={p1_lhs}=={p1_rhs}, Pless P2={p2_lhs}=={p2_rhs}, E_Lov={e_lov5:.6f} <= budget={budget5:.6f}")

    # Now analyze [10, 6]_7: compare H_5^(+2) exact spectrum vs ALL integer MacWilliams spectra!
    P10 = np.block([[P5, np.zeros((2, 5), dtype=np.int64)], [np.zeros((2, 5), dtype=np.int64), P5]])
    classes10, c_idx10, K0_10, K_mat10, mults10 = build_exact_kmat(10)
    n10_ref, m10_ref = compute_exact_spectrum_from_P(P10, classes10, c_idx10, K0_10, K_mat10, mults10)
    wts10 = [sum(cl) for cl in classes10]
    p1_10 = sum(wts10[j] * n10_ref[j] for j in range(len(classes10)))
    assert p1_10 == 10 * (7 ** 3)
    m_wt2_10 = m10_ref[c_idx10[(0, 1, 1)]]
    p2_10 = sum((wts10[j] ** 2) * n10_ref[j] for j in range(len(classes10)))
    assert p2_10 == (7 ** 2) * (10 * (6 * 10 + 1) + 2 * m_wt2_10)
    assert m_wt2_10 <= 10 // 2

    # Check if [10, 6]_7 admits ANY integer MacWilliams spectrum DISTINCT from H_5^(+2)!
    # Exact constraints for [10, 6]_7 (r=4, d_max(3)=7 => dual wt >= 3, sum n_j = (7^4-1)/6 = 400):
    n_cls10 = len(classes10)
    theta10, budget10, line_e10 = lovasz_params(10, 6)
    e_vec10 = [line_e10(*cl) for cl in classes10]
    ubs10 = []
    for j, ej in enumerate(e_vec10):
        if sum(classes10[j]) < 3:
            ubs10.append(0)
        elif ej > budget10 + 1e-12:
            ubs10.append(0)
        elif ej > 0.0:
            ubs10.append(min(400, int(math.floor((budget10 + 1e-12) / ej))))
        else:
            ubs10.append(400)

    bad_rows10 = [c_idx10[(0, 0, wt)] for wt in range(1, 11)]
    good_rows10 = [i for i in range(n_cls10) if i not in bad_rows10]

    model = cp_model.CpModel()
    nv = [model.NewIntVar(0, ubs10[j], f"n_{j}") for j in range(n_cls10)]
    model.Add(sum(nv) == 400)
    # Lovasz budget
    e_scale = 10 ** 12
    e_coeffs = [int(math.floor(e_vec10[j] * e_scale)) for j in range(n_cls10)]
    b_rhs = int(math.ceil(budget10 * e_scale)) + 100
    model.Add(sum(e_coeffs[j] * nv[j] for j in range(n_cls10) if e_coeffs[j] > 0 and ubs10[j] > 0) <= b_rhs)
    # Exact bad and good rows
    m_vars10 = {}
    for i in bad_rows10:
        model.Add(sum(K_mat10[i][j] * nv[j] for j in range(n_cls10) if K_mat10[i][j] != 0 and ubs10[j] > 0) == -K0_10[i])
    for i in good_rows10:
        denom = mults10[i] * (7 ** 4)
        max_pos = K0_10[i] + sum(K_mat10[i][j] * ubs10[j] for j in range(n_cls10) if K_mat10[i][j] > 0)
        mv = model.NewIntVar(0, max(0, max_pos // denom), f"m_{i}")
        m_vars10[i] = mv
        model.Add(K0_10[i] + sum(K_mat10[i][j] * nv[j] for j in range(n_cls10) if K_mat10[i][j] != 0 and ubs10[j] > 0) == denom * mv)
    # Collinearity bound m_{(0,1,1)} <= 5
    model.Add(m_vars10[c_idx10[(0, 1, 1)]] <= 5)
    # Exclude exact H_5^(+2) spectrum: at least one n_j != n10_ref[j]
    diff_bools = []
    for j in range(n_cls10):
        if ubs10[j] > 0 or n10_ref[j] > 0:
            b = model.NewBoolVar(f"diff_{j}")
            model.Add(nv[j] != n10_ref[j]).OnlyEnforceIf(b)
            model.Add(nv[j] == n10_ref[j]).OnlyEnforceIf(b.Not())
            diff_bools.append(b)
    model.Add(sum(diff_bools) >= 1)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 30.0
    solver.parameters.num_search_workers = 12
    t0 = time.time()
    status = solver.Solve(model)
    dt10 = time.time() - t0
    st10_name = solver.StatusName(status)
    non_h5sq = {"status": st10_name, "time_s": round(dt10, 3)}
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        n_alt = [int(solver.Value(v)) for v in nv]
        non_h5sq["alt_e_lov"] = float(sum(e_vec10[j] * n_alt[j] for j in range(n_cls10)))
        non_h5sq["alt_min_dual_wt"] = int(min(sum(classes10[j]) for j in range(n_cls10) if n_alt[j] > 0))
        non_h5sq["alt_m_wt2"] = int(solver.Value(m_vars10[c_idx10[(0, 1, 1)]]))
        non_h5sq["alt_nonzero_n"] = {str(classes10[j]): n_alt[j] for j in range(n_cls10) if n_alt[j] > 0}
    print(f"  [10, 6]_7 non-H_5^(+2) integer MacWilliams search: status={st10_name} ({dt10:.2f}s)")

    return {
        "H5_parity_check": P5.tolist(),
        "H5_dual_n": {str(classes5[j]): n5[j] for j in range(len(classes5)) if n5[j] > 0},
        "H5_primal_m": {str(classes5[i]): m5[i] for i in range(len(classes5)) if m5[i] > 0},
        "H5_pless_P1_verified": [p1_lhs, p1_rhs],
        "H5_pless_P2_verified": [p2_lhs, p2_rhs],
        "H5_primal_wt2": int(m_wt2_5),
        "H5_e_lov": float(e_lov5),
        "H5_budget": float(budget5),
        "code_10_6_ref_m_wt2": int(m_wt2_10),
        "code_10_6_ref_min_dual_wt": int(min(sum(classes10[j]) for j in range(n_cls10) if n10_ref[j] > 0)),
        "code_10_6_non_H5sq_search": non_h5sq,
    }


# ==============================================================================
# 2. Exact [13, 8]_7 Integer MacWilliams Closure (HiGHS MILP + OR-Tools CP-SAT)
# ==============================================================================

def solve_13_8():
    print("\n=== TARGET: EXACT [13, 8]_7 INTEGER MACWILLIAMS CLOSURE ===")
    t0 = time.time()
    classes, c_idx, K0, K_mat, mults = build_exact_kmat(13)
    n_cls = len(classes)
    assert n_cls == 189
    print(f"  Built exact 189-class Z[u] K_mat in {time.time()-t0:.2f}s")

    theta, budget, line_e = lovasz_params(13, 8)
    e_vec = [line_e(*cl) for cl in classes]
    wts = [sum(cl) for cl in classes]

    # Exact upper bounds on n_j:
    # - Dual hyperplane cap: n_0(w) <= d_max(4) = 10 => wt(w) >= 3!
    # - Dual Lovasz budget: e_j * n_j <= budget
    # - GHW d_2(H^perp) >= 13 - d_max(3) = 6 => any two wt-3 lines are disjoint => sum_{wt=3} n_j <= 4!
    ubs = []
    for j in range(n_cls):
        if wts[j] < 3:
            ubs.append(0)
        elif e_vec[j] > budget + 1e-12:
            ubs.append(0)
        elif e_vec[j] > 0.0:
            ubs.append(min(2801, int(math.floor((budget + 1e-12) / e_vec[j]))))
        else:
            ubs.append(2801)

    wt3_idx = [j for j in range(n_cls) if wts[j] == 3 and ubs[j] > 0]
    for j in wt3_idx:
        ubs[j] = min(ubs[j], 4)

    bad_rows = [c_idx[(0, 0, wt)] for wt in range(1, 14)]
    good_rows = [i for i in range(n_cls) if i not in bad_rows]
    wt2_primal_idx = c_idx[(0, 1, 1)]

    m_ubs = {}
    for i in good_rows:
        denom = mults[i] * 16807
        max_pos = K0[i] + sum(K_mat[i][j] * ubs[j] for j in range(n_cls) if K_mat[i][j] > 0)
        m_ubs[i] = max(0, max_pos // denom)
    # Exact collinearity bound: primal weight-2 projective lines <= floor(13/2) = 6!
    m_ubs[wt2_primal_idx] = min(m_ubs[wt2_primal_idx], 6)

    n_active_n = sum(1 for u in ubs if u > 0)
    print(f"  budget={budget:.8f}, active dual classes={n_active_n}/189, active wt3 classes={[classes[j] for j in wt3_idx]}")

    # Exact verification helper
    def verify_exact_solution(n_sol):
        if len(n_sol) != 189 or sum(n_sol) != 2801:
            return False, "sum != 2801"
        if any(n_sol[j] < 0 or n_sol[j] > ubs[j] for j in range(189)):
            return False, "bounds violated"
        if sum(n_sol[j] for j in range(189) if wts[j] == 3) > 4:
            return False, "N_3 > 4"
        if sum(wts[j] * n_sol[j] for j in range(189)) != 13 * (7 ** 4):
            return False, "Pless P1 failed"
        for i in bad_rows:
            if K0[i] + sum(K_mat[i][j] * n_sol[j] for j in range(189)) != 0:
                return False, f"bad row {classes[i]} nonzero"
        m_sol = {}
        for i in good_rows:
            val = K0[i] + sum(K_mat[i][j] * n_sol[j] for j in range(189))
            denom = mults[i] * 16807
            if val < 0 or val % denom != 0:
                return False, f"good row {classes[i]} not divisible/nonneg"
            m_sol[i] = val // denom
        if m_sol[wt2_primal_idx] > 6:
            return False, f"primal wt2 {m_sol[wt2_primal_idx]} > 6"
        p2_lhs = sum((wts[j] ** 2) * n_sol[j] for j in range(189))
        p2_rhs = (7 ** 3) * (13 * (6 * 13 + 1) + 2 * m_sol[wt2_primal_idx])
        if p2_lhs != p2_rhs:
            return False, f"Pless P2 failed: {p2_lhs} != {p2_rhs}"
        e_val = sum(e_vec[j] * n_sol[j] for j in range(189))
        if e_val > budget + 1e-10:
            return False, f"Lovasz budget exceeded: {e_val} > {budget}"
        return True, {"e_lov": e_val, "m_wt2": m_sol[wt2_primal_idx], "N_3": sum(n_sol[j] for j in range(189) if wts[j] == 3)}

    # ------------------------------------------------------------------
    # Solver 1: OR-Tools CP-SAT (exact int64 arithmetic, <= 120s, 12 workers)
    # ------------------------------------------------------------------
    int64_max = (1 << 63) - 1
    model = cp_model.CpModel()
    n_vars = [model.NewIntVar(0, ubs[j], f"n_{j}") for j in range(n_cls)]
    model.Add(sum(n_vars) == 2801)

    # Pless P1: sum wt(j) * n_j == 13 * 7^4 = 31213
    model.Add(sum(wts[j] * n_vars[j] for j in range(n_cls) if ubs[j] > 0) == 13 * (7 ** 4))

    # GHW d_2 >= 6 => sum_{wt=3} n_j <= 4
    if wt3_idx:
        model.Add(sum(n_vars[j] for j in wt3_idx) <= 4)

    # Dual Lovasz knapsack
    e_scale = 10 ** 12
    e_coeffs = [int(math.floor(e_vec[j] * e_scale)) for j in range(n_cls)]
    b_rhs = int(math.ceil(budget * e_scale)) + 100
    model.Add(sum(e_coeffs[j] * n_vars[j] for j in range(n_cls) if e_coeffs[j] > 0 and ubs[j] > 0) <= b_rhs)

    # Bad primal rows == 0
    for i in bad_rows:
        ub_row = abs(K0[i]) + sum(abs(K_mat[i][j]) * ubs[j] for j in range(n_cls))
        assert ub_row < int64_max // 2
        model.Add(sum(K_mat[i][j] * n_vars[j] for j in range(n_cls) if K_mat[i][j] != 0 and ubs[j] > 0) == -K0[i])

    # Good primal rows == denom * m_i
    m_vars = {}
    for i in good_rows:
        denom = mults[i] * 16807
        ub_row = abs(K0[i]) + sum(abs(K_mat[i][j]) * ubs[j] for j in range(n_cls))
        assert ub_row < int64_max // 4, f"Row {i} exceeds int64: {ub_row}"
        mv = model.NewIntVar(0, m_ubs[i], f"m_{i}")
        m_vars[i] = mv
        model.Add(K0[i] + sum(K_mat[i][j] * n_vars[j] for j in range(n_cls) if K_mat[i][j] != 0 and ubs[j] > 0) == denom * mv)

    # Pless P2: sum wt(j)^2 * n_j == 7^3 * (13 * 79 + 2 * m_{(0,1,1)})
    model.Add(
        sum((wts[j] ** 2) * n_vars[j] for j in range(n_cls) if ubs[j] > 0)
        == (7 ** 3) * (13 * (6 * 13 + 1)) + 2 * (7 ** 3) * m_vars[wt2_primal_idx]
    )

    print("  Running OR-Tools CP-SAT (<= 120s, 12 workers)...")
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 120.0
    solver.parameters.num_search_workers = 12
    t1 = time.time()
    status = solver.Solve(model)
    dt_cp = time.time() - t1
    cp_name = solver.StatusName(status)
    cpsat_res = {"status": cp_name, "time_s": round(dt_cp, 3)}
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        n_sol = [int(solver.Value(v)) for v in n_vars]
        ok, info = verify_exact_solution(n_sol)
        cpsat_res["exact_verified"] = ok
        cpsat_res["verify_info"] = info
        cpsat_res["min_dual_wt"] = int(min(wts[j] for j in range(189) if n_sol[j] > 0))
        cpsat_res["nonzero_n"] = {str(classes[j]): n_sol[j] for j in range(189) if n_sol[j] > 0}
        # Weight histogram of dual
        wt_hist = {}
        for j in range(189):
            if n_sol[j] > 0:
                wt_hist[str(wts[j])] = wt_hist.get(str(wts[j]), 0) + n_sol[j]
        cpsat_res["dual_wt_histogram"] = wt_hist
    print(f"  [CP-SAT] status={cp_name}, time={dt_cp:.2f}s" + (f", verified={cpsat_res.get('exact_verified')}, info={cpsat_res.get('verify_info')}" if "exact_verified" in cpsat_res else ""))

    # ------------------------------------------------------------------
    # Solver 2: HiGHS MILP (<= 120s)
    # ------------------------------------------------------------------
    print("  Running HiGHS MILP (<= 120s)...")
    num_vars = 189 + len(good_rows)
    col_ub = [float(ubs[j]) for j in range(189)] + [float(m_ubs[i]) for i in good_rows]
    integrality = np.ones(num_vars, dtype=int)
    bounds = Bounds(lb=np.zeros(num_vars), ub=np.array(col_ub, dtype=float))

    A_eq_rows = []
    b_eq_vals = []
    # sum n_j == 2801
    r_sum = np.zeros(num_vars)
    r_sum[:189] = 1.0
    A_eq_rows.append(r_sum)
    b_eq_vals.append(2801.0)
    # Pless P1
    r_p1 = np.zeros(num_vars)
    r_p1[:189] = np.array(wts, dtype=float)
    A_eq_rows.append(r_p1)
    b_eq_vals.append(float(13 * (7 ** 4)))
    # Pless P2
    wt2_pos_in_good = good_rows.index(wt2_primal_idx)
    r_p2 = np.zeros(num_vars)
    r_p2[:189] = np.array([w * w for w in wts], dtype=float)
    r_p2[189 + wt2_pos_in_good] = -2.0 * (7 ** 3)
    A_eq_rows.append(r_p2)
    b_eq_vals.append(float((7 ** 3) * 13 * (6 * 13 + 1)))

    # Bad rows
    for i in bad_rows:
        denom = float(mults[i] * 16807)
        r = np.zeros(num_vars)
        for j in range(189):
            r[j] = K_mat[i][j] / denom
        A_eq_rows.append(r)
        b_eq_vals.append(-K0[i] / denom)
    # Good rows
    for idx_g, i in enumerate(good_rows):
        denom = float(mults[i] * 16807)
        r = np.zeros(num_vars)
        for j in range(189):
            r[j] = K_mat[i][j] / denom
        r[189 + idx_g] = -1.0
        A_eq_rows.append(r)
        b_eq_vals.append(-K0[i] / denom)

    A_eq = np.array(A_eq_rows)
    b_eq = np.array(b_eq_vals)

    # Inequalities: Lovasz budget + sum_{wt=3} n_j <= 4
    r_lov = np.zeros(num_vars)
    r_lov[:189] = np.array(e_vec)
    r_n3 = np.zeros(num_vars)
    for j in wt3_idx:
        r_n3[j] = 1.0
    A_ub = np.vstack([r_lov, r_n3])
    b_ub = np.array([budget + 1e-11, 4.0])

    constraints = [
        LinearConstraint(A_eq, b_eq, b_eq),
        LinearConstraint(A_ub, -np.inf, b_ub),
    ]
    t2 = time.time()
    res = milp(c=np.zeros(num_vars), integrality=integrality, bounds=bounds, constraints=constraints, options={"time_limit": 120.0})
    dt_milp = time.time() - t2
    milp_res = {
        "status": int(res.status),
        "success": bool(res.success),
        "message": str(res.message),
        "time_s": round(dt_milp, 3),
    }
    if res.success:
        n_sol = np.round(res.x[:189]).astype(int).tolist()
        ok, info = verify_exact_solution(n_sol)
        milp_res["exact_verified"] = ok
        milp_res["verify_info"] = info
        milp_res["min_dual_wt"] = int(min(wts[j] for j in range(189) if n_sol[j] > 0))
        milp_res["nonzero_n"] = {str(classes[j]): n_sol[j] for j in range(189) if n_sol[j] > 0}
        wt_hist = {}
        for j in range(189):
            if n_sol[j] > 0:
                wt_hist[str(wts[j])] = wt_hist.get(str(wts[j]), 0) + n_sol[j]
        milp_res["dual_wt_histogram"] = wt_hist
    print(f"  [HiGHS MILP] status={res.status} ({res.message}), time={dt_milp:.2f}s" + (f", verified={milp_res.get('exact_verified')}, info={milp_res.get('verify_info')}" if "exact_verified" in milp_res else ""))

    return {
        "budget": budget,
        "active_dual_classes": n_active_n,
        "active_wt3_classes": [list(classes[j]) for j in wt3_idx],
        "constraints_applied": [
            "sum n_j == 2801",
            "dual hyperplane cap: n_0(w) <= d_max(4) = 10 => wt(w) >= 3",
            "GHW d_2 >= 6 => sum_{wt=3} n_j <= 4",
            "Pless P1: sum wt(j) n_j == 13 * 7^4 = 31213",
            "Pless P2: sum wt(j)^2 n_j == 7^3 * (13*79 + 2*m_{(0,1,1)})",
            "Primal collinearity bound: m_{(0,1,1)} <= floor(13/2) = 6",
            "Exact 189-class Z[u] MacWilliams divisibility & nonnegativity",
            "Dual Lovasz budget <= theta^13 / 7^8 - 1",
        ],
        "cpsat": cpsat_res,
        "highs_milp": milp_res,
    }


def main():
    t_start = time.time()
    out = {
        "calibration": calibrate_h5_and_10_6(),
        "target_13_8": solve_13_8(),
        "total_time_s": round(time.time() - t_start, 3),
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "probeL1C_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['total_time_s']}s")


if __name__ == "__main__":
    main()
