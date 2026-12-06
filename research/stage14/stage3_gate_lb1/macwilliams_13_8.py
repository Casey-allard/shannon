#!/usr/bin/env python3
"""Exact 189-class MacWilliams/Krawtchouk integer verification & MILP/CP-SAT for [13, 8]_7."""

import json
import math
import os
import time
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import Bounds, LinearConstraint, milp


# Exact arithmetic in Z[u] / (u^3 + u^2 - 2u - 1), where u = 2 cos(2pi/7)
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


def poly_mul_zu(p, q, deg=13):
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


def build_exact_kmat():
    # Character table P[i][j] in Z[u], i,j in {0,1,2,3}
    # 0:{0}, 1:{1,6}, 2:{2,5}, 3:{3,4}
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
        for _ in range(1, 14):
            pows[i].append(poly_mul_zu(pows[i][-1], L_polys[i], 13))

    types = [(a, b, c) for a in range(14) for b in range(14 - a) for c in range(14 - a - b)]
    classes = sorted({canon(*t) for t in types if sum(t) >= 1})
    c_idx = {cl: i for i, cl in enumerate(classes)}
    assert len(classes) == 189

    K0 = [0] * 189
    p0_13 = pows[0][13]
    for i, clp in enumerate(classes):
        val = p0_13.get(clp, (0, 0, 0))
        assert val[1] == 0 and val[2] == 0, f"Non-rational K0 at {clp}: {val}"
        K0[i] = int(val[0])

    K_mat = [[0] * 189 for _ in range(189)]
    for j, cld in enumerate(classes):
        a, b, c = cld
        if a == b == c:
            reps_d = [(a, b, c, 6)]
        else:
            reps_d = [(a, b, c, 2), (b, c, a, 2), (c, a, b, 2)]
        acc = {}
        for da, db, dc, mult in reps_d:
            dz = 13 - da - db - dc
            p = poly_mul_zu(poly_mul_zu(pows[0][dz], pows[1][da], 13), poly_mul_zu(pows[2][db], pows[3][dc], 13), 13)
            poly_add_scaled_zu(acc, p, mult)
        for i, clp in enumerate(classes):
            val = acc.get(clp, (0, 0, 0))
            assert val[1] == 0 and val[2] == 0, f"Non-integer K_mat[{i},{j}] at {clp}: {val}"
            K_mat[i][j] = int(val[0])

    mults = [6 if cl[0] == cl[1] == cl[2] else 2 for cl in classes]
    return classes, c_idx, K0, K_mat, mults


def self_test(classes, c_idx, K0, K_mat, mults):
    rng = np.random.default_rng(20261206)
    A = rng.integers(0, 7, size=(8, 5), dtype=np.int64)
    # Build parity-check matrix H = [-A^T | I_5] mod 7 (5 x 13)
    H = np.hstack([(-A.T) % 7, np.eye(5, dtype=np.int64)]) % 7
    # Enumerate all 7^5 = 16807 dual codewords
    u5 = np.array(np.meshgrid(*([np.arange(7)] * 5), indexing="ij")).reshape(5, -1).T  # 16807 x 5
    dual_words = (u5 @ H) % 7  # 16807 x 13
    # Tally histogram over the 189 projective classes (each dual line has 6 nonzero vectors)
    c1 = np.sum((dual_words == 1) | (dual_words == 6), axis=1)
    c2 = np.sum((dual_words == 2) | (dual_words == 5), axis=1)
    c3 = np.sum((dual_words == 3) | (dual_words == 4), axis=1)
    vec_counts = np.zeros(189, dtype=np.int64)
    for a, b, c in zip(c1[1:], c2[1:], c3[1:]):  # skip index 0 which is (0,0,0,0,0)
        vec_counts[c_idx[canon(int(a), int(b), int(c))]] += 1
    assert np.all(vec_counts % 6 == 0)
    n_test = (vec_counts // 6).tolist()
    assert sum(n_test) == 2801

    # Check exact primal counts & divisibility
    bad_primal_lines = 0
    for i, clp in enumerate(classes):
        total = K0[i] + sum(K_mat[i][j] * n_test[j] for j in range(189))
        denom = mults[i] * 16807
        assert total % denom == 0, f"Divisibility failed at {clp}: {total} mod {denom}"
        if clp[0] == 0 and clp[1] == 0:  # canonical of (w,0,0)
            bad_primal_lines += (total // 16807) // 2

    # Direct brute force over 3280 projective directions in {0,+-1}^8\{0}
    # Generate all 3^8 - 1 nonzero {0,1,6} vectors and take canonical half (first nonzero entry == 1)
    t_all = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * 8), indexing="ij")).reshape(8, -1).T
    nz = np.any(t_all != 0, axis=1)
    t_nz = t_all[nz]
    # Canonical: first nonzero coord == 1
    first_nz_idx = np.argmax(t_nz != 0, axis=1)
    is_canon = t_nz[np.arange(len(t_nz)), first_nz_idx] == 1
    deltas = t_nz[is_canon]
    assert len(deltas) == 3280
    y = (deltas @ A) % 7
    is_bad = np.all((y == 0) | (y == 1) | (y == 6), axis=1)
    brute_bad = int(np.sum(is_bad))
    assert brute_bad == bad_primal_lines, f"Mismatch bad: {brute_bad} vs {bad_primal_lines}"

    # Verify Poisson summation identity
    c_lov = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    lam = [1.0 + 2.0 * c_lov * math.cos(2.0 * math.pi * k / 7.0) for k in range(4)]
    w = [lam[k] / lam[0] for k in range(4)]
    theta = 7.0 / lam[0]
    def line_e(a, b, c):
        def t(x, y, z):
            return 0.0 if z > 0 else (w[1] ** x) * (w[2] ** y)
        return 2.0 * (t(a, b, c) + t(b, c, a) + t(c, a, b))
    e_lov = sum(line_e(*classes[j]) * n_test[j] for j in range(189))
    bad_wts = np.sum(deltas[is_bad] != 0, axis=1) + np.sum(y[is_bad] != 0, axis=1)
    rhs = (theta ** 13 / (7 ** 8) - 1.0) + (theta ** 13 / (7 ** 8)) * 2.0 * sum(c_lov ** int(wt) for wt in bad_wts)
    diff = abs(e_lov - rhs)
    assert diff < 1e-11, f"Poisson mismatch: {diff}"
    return {"test_bad": brute_bad, "test_e_lov": e_lov, "poisson_err": diff}


def run_solvers(classes, c_idx, K0, K_mat, mults):
    c_lov = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    lam = [1.0 + 2.0 * c_lov * math.cos(2.0 * math.pi * k / 7.0) for k in range(4)]
    w = [lam[k] / lam[0] for k in range(4)]
    theta = 7.0 / lam[0]
    budget = (theta ** 13) / (7 ** 8) - 1.0

    def line_e(a, b, c):
        def t(x, y, z):
            return 0.0 if z > 0 else (w[1] ** x) * (w[2] ** y)
        return 2.0 * (t(a, b, c) + t(b, c, a) + t(c, a, b))

    e_vec = [line_e(*cl) for cl in classes]
    ubs = []
    for ej in e_vec:
        if ej > budget + 1e-12:
            ubs.append(0)
        elif ej > 0.0:
            ubs.append(min(2801, int(math.floor((budget + 1e-12) / ej))))
        else:
            ubs.append(2801)

    max_abs_k = max(abs(K_mat[i][j]) for i in range(189) for j in range(189))
    max_row_ub = max(abs(K0[i]) + sum(abs(K_mat[i][j]) * ubs[j] for j in range(189)) for i in range(189))

    bad_rows = [c_idx[(0, 0, wt)] for wt in range(1, 14)]
    good_rows = [i for i in range(189) if i not in bad_rows]

    # Precompute exact integer upper bounds on m_i = (K0[i] + sum K_mat[i,j] n_j) / (mult_i * 16807)
    m_ubs = {}
    for i in good_rows:
        denom = mults[i] * 16807
        max_pos = K0[i] + sum(K_mat[i][j] * ubs[j] for j in range(189) if K_mat[i][j] > 0)
        m_ubs[i] = max(0, max_pos // denom)

    # First run OR-Tools CP-SAT exact integer model if int64-safe!
    int64_max = (1 << 63) - 1
    cpsat_results = {}
    for label, dmin, tlim in [("full_dmin_any", 1, 45.0), ("dmin_ge_8", 8, 20.0)]:
        model = cp_model.CpModel()
        n_vars = [
            model.NewIntVar(0, 0 if sum(classes[j]) < dmin else ubs[j], f"n_{j}")
            for j in range(189)
        ]
        model.Add(sum(n_vars) == 2801)
        # Dual Lovasz knapsack: sum floor(e_j * 1e12) * n_j <= ceil(budget * 1e12) + 100
        e_scale = 10 ** 12
        e_coeffs = [int(math.floor(e_vec[j] * e_scale)) for j in range(189)]
        b_rhs = int(math.ceil(budget * e_scale)) + 100
        model.Add(sum(e_coeffs[j] * n_vars[j] for j in range(189) if e_coeffs[j] > 0 and ubs[j] > 0) <= b_rhs)

        # Check all rows fit int64
        safe_rows = 0
        for i in bad_rows:
            ub_row = abs(K0[i]) + sum(abs(K_mat[i][j]) * (0 if sum(classes[j]) < dmin else ubs[j]) for j in range(189))
            assert ub_row < int64_max // 2
            expr = sum(K_mat[i][j] * n_vars[j] for j in range(189) if K_mat[i][j] != 0 and ubs[j] > 0)
            model.Add(expr == -K0[i])
            safe_rows += 1

        for i in good_rows:
            denom = mults[i] * 16807
            ub_row = abs(K0[i]) + sum(abs(K_mat[i][j]) * (0 if sum(classes[j]) < dmin else ubs[j]) for j in range(189))
            if ub_row < int64_max // 4:
                m_var = model.NewIntVar(0, m_ubs[i], f"m_{i}")
                expr = sum(K_mat[i][j] * n_vars[j] for j in range(189) if K_mat[i][j] != 0 and ubs[j] > 0)
                model.Add(K0[i] + expr == denom * m_var)
                safe_rows += 1
            else:
                raise RuntimeError(f"Row {i} exceeds int64 safe bound: {ub_row}")

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = tlim
        solver.parameters.num_search_workers = 16
        t0 = time.time()
        status = solver.Solve(model)
        dt = time.time() - t0
        status_name = solver.StatusName(status)
        entry = {"status": status_name, "time_s": round(dt, 3), "rows_checked": safe_rows}
        if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            n_sol = [int(solver.Value(v)) for v in n_vars]
            entry["e_lov"] = sum(e_vec[j] * n_sol[j] for j in range(189))
            entry["nonzero_n"] = {str(classes[j]): n_sol[j] for j in range(189) if n_sol[j] > 0}
            entry["min_dual_wt"] = min(sum(classes[j]) for j in range(189) if n_sol[j] > 0)
        cpsat_results[label] = entry

    # Also run HiGHS MILP on the relaxed+integer m_i problem
    # Note: divide row i by mult_i * 16807 to keep matrix well-scaled for float64 MILP!
    milp_results = {}
    for label, dmin, tlim in [("full_dmin_any", 1, 30.0), ("dmin_ge_8", 8, 15.0)]:
        # Variables: n_0..n_188 (189 vars), m_i for i in good_rows (176 vars) -> total 365 integer vars
        num_vars = 189 + len(good_rows)
        col_ub = [0 if sum(classes[j]) < dmin else ubs[j] for j in range(189)] + [m_ubs[i] for i in good_rows]
        integrality = np.ones(num_vars, dtype=int)
        bounds = Bounds(lb=np.zeros(num_vars), ub=np.array(col_ub, dtype=float))

        A_eq_rows = []
        b_eq_vals = []
        # Sum n_j == 2801
        r_sum = np.zeros(num_vars)
        r_sum[:189] = 1.0
        A_eq_rows.append(r_sum)
        b_eq_vals.append(2801.0)

        # Bad rows: normalize by 16807 * mults[i] to keep entries well-scaled!
        for i in bad_rows:
            denom = float(mults[i] * 16807)
            r = np.zeros(num_vars)
            for j in range(189):
                r[j] = K_mat[i][j] / denom
            A_eq_rows.append(r)
            b_eq_vals.append(-K0[i] / denom)

        # Good rows: sum_j (K_mat[i,j]/denom) n_j - m_i == -K0[i]/denom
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
        # Lovasz budget inequality: sum e_vec[j] * n_j <= budget + 1e-11
        r_lov = np.zeros(num_vars)
        r_lov[:189] = np.array(e_vec)
        constraints = [
            LinearConstraint(A_eq, b_eq, b_eq),
            LinearConstraint(r_lov.reshape(1, -1), -np.inf, budget + 1e-11),
        ]
        t0 = time.time()
        res = milp(c=np.zeros(num_vars), integrality=integrality, bounds=bounds, constraints=constraints, options={"time_limit": tlim})
        dt = time.time() - t0
        entry = {"status": int(res.status), "success": bool(res.success), "message": res.message, "time_s": round(dt, 3)}
        if res.success:
            n_sol = np.round(res.x[:189]).astype(int)
            # Exact integer check!
            exact_ok = (int(np.sum(n_sol)) == 2801)
            for i in bad_rows:
                if K0[i] + sum(K_mat[i][j] * int(n_sol[j]) for j in range(189)) != 0:
                    exact_ok = False
            for i in good_rows:
                val = K0[i] + sum(K_mat[i][j] * int(n_sol[j]) for j in range(189))
                if val < 0 or (val % (mults[i] * 16807) != 0):
                    exact_ok = False
            entry["exact_integer_verified"] = exact_ok
            entry["e_lov"] = float(sum(e_vec[j] * int(n_sol[j]) for j in range(189)))
            entry["min_dual_wt"] = int(min(sum(classes[j]) for j in range(189) if n_sol[j] > 0))
        milp_results[label] = entry

    return {
        "budget": budget,
        "forced_zero_classes": sum(1 for u in ubs if u == 0),
        "positive_bounded_classes": sum(1 for j, u in enumerate(ubs) if u > 0 and e_vec[j] > 0),
        "zero_energy_classes": sum(1 for e in e_vec if e == 0.0),
        "max_abs_K_mat": int(max_abs_k),
        "max_abs_row_bound": int(max_row_ub),
        "int64_max": int(int64_max),
        "cpsat": cpsat_results,
        "milp": milp_results,
    }


def main():
    t_start = time.time()
    classes, c_idx, K0, K_mat, mults = build_exact_kmat()
    st = self_test(classes, c_idx, K0, K_mat, mults)
    print(f"[SELF-TEST PASS] test_bad={st['test_bad']}, E_Lov={st['test_e_lov']:.8f}, poisson_err={st['poisson_err']:.3e}")
    res = run_solvers(classes, c_idx, K0, K_mat, mults)
    res["self_test"] = st
    res["total_time_s"] = round(time.time() - t_start, 3)
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "macwilliams_result.json")
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(json.dumps({k: v for k, v in res.items() if k != "self_test"}, indent=2))


if __name__ == "__main__":
    main()
