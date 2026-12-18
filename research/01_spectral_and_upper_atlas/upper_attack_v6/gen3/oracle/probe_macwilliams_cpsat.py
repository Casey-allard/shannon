#!/usr/bin/env python3
"""
Gen 3 Phase B — Probe G3-P2(a): Exact int64 CP-SAT on Theorem G5 Integer MacWilliams
System for Linear (13, 8) Codes in C_7^{13} (F_7^5 parity-check space).

Computes K_cyc in exact algebraic Z[alpha_1, alpha_2] arithmetic (zero float error!),
verifies every entry is an exact integer (alpha_1, alpha_2 coefficients == 0),
and solves exact int64 OR-Tools CP-SAT with single worker (num_search_workers=1).
"""
from __future__ import annotations

import json
import math
import time
from decimal import Decimal, getcontext
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from ortools.sat.python import cp_model


def build_exact_krawtchouk_f7_int(d: int) -> Tuple[List[List[Tuple[int, int, int, int]]], List[int], np.ndarray]:
    """
    Build exact integer cyclic Krawtchouk matrix K_cyc in Z^{C x C} using exact arithmetic
    in O_K = Z[a1, a2] where a1=2cos(2pi/7), a2=2cos(4pi/7), a3=-1-a1-a2.
    Multiplication table in basis (1, a1, a2):
      a1^2 = 2 + a2
      a2^2 = 1 - a1 - a2
      a1*a2 = -1 - a2
    """
    orbs = []
    for n0 in range(d + 1):
        for n1 in range(d - n0 + 1):
            for n2 in range(d - n0 - n1 + 1):
                orbs.append((n0, n1, n2, d - n0 - n1 - n2))

    cyc_orbs: List[List[Tuple[int, int, int, int]]] = []
    orb_to_cyc: Dict[Tuple[int, int, int, int], int] = {}
    for o in orbs:
        n0, n1, n2, n3 = o
        c1, c2, c3 = (n0, n1, n2, n3), (n0, n3, n1, n2), (n0, n2, n3, n1)
        rep = min(c1, c2, c3)
        if rep not in orb_to_cyc:
            orb_to_cyc[rep] = len(cyc_orbs)
            cyc_orbs.append(sorted(set([c1, c2, c3])))
        orb_to_cyc[o] = orb_to_cyc[rep]

    C = len(cyc_orbs)
    fact = [math.factorial(i) for i in range(d + 1)]
    cyc_sizes: List[int] = []
    for members in cyc_orbs:
        sz = 0
        for (n0, n1, n2, n3) in members:
            sz += (fact[d] // (fact[n0] * fact[n1] * fact[n2] * fact[n3])) * (1 << (n1 + n2 + n3))
        cyc_sizes.append(sz)

    # K1[w][x] as (c0, c1, c2) in basis (1, a1, a2)
    # w=0: [1, 2, 2, 2]
    # w=1: [1, a1, a2, -1-a1-a2]
    # w=2: [1, a2, -1-a1-a2, a1]
    # w=3: [1, -1-a1-a2, a1, a2]
    K1 = [
        [(1, 0, 0), (2, 0, 0), (2, 0, 0), (2, 0, 0)],
        [(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -1)],
        [(1, 0, 0), (0, 0, 1), (-1, -1, -1), (0, 1, 0)],
        [(1, 0, 0), (-1, -1, -1), (0, 1, 0), (0, 0, 1)],
    ]

    def mul_elem(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, q: Tuple[int, int, int]):
        q0, q1, q2 = q
        # (p0 + p1 a1 + p2 a2)(q0 + q1 a1 + q2 a2)
        # = (p0 q0 + 2 p1 q1 + p2 q2 - p1 q2 - p2 q1)
        # + (p0 q1 + p1 q0 - p2 q2) a1
        # + (p0 q2 + p2 q0 + p1 q1 - p1 q2 - p2 q1 - p2 q2) a2
        r0 = p0 * q0 + 2 * (p1 * q1) + (p2 * q2) - (p1 * q2) - (p2 * q1)
        r1 = p0 * q1 + p1 * q0 - (p2 * q2)
        r2 = p0 * q2 + p2 * q0 + (p1 * q1) - (p1 * q2) - (p2 * q1) - (p2 * q2)
        return r0, r1, r2

    def poly_mul_linear(p0, p1, p2, row_coeffs, cur_deg):
        nd = cur_deg + 1
        o0 = np.zeros((nd + 1, nd + 1, nd + 1), dtype=object)
        o1 = np.zeros((nd + 1, nd + 1, nd + 1), dtype=object)
        o2 = np.zeros((nd + 1, nd + 1, nd + 1), dtype=object)
        # Use int64 directly (max intermediate coeff for d=13 is < 10^12 << 9e18)
        o0 = np.zeros((nd + 1, nd + 1, nd + 1), dtype=np.int64)
        o1 = np.zeros((nd + 1, nd + 1, nd + 1), dtype=np.int64)
        o2 = np.zeros((nd + 1, nd + 1, nd + 1), dtype=np.int64)

        r0, r1, r2 = mul_elem(p0, p1, p2, row_coeffs[0])
        o0[:nd, :nd, :nd] += r0; o1[:nd, :nd, :nd] += r1; o2[:nd, :nd, :nd] += r2

        r0, r1, r2 = mul_elem(p0, p1, p2, row_coeffs[1])
        o0[1:nd+1, :nd, :nd] += r0; o1[1:nd+1, :nd, :nd] += r1; o2[1:nd+1, :nd, :nd] += r2

        r0, r1, r2 = mul_elem(p0, p1, p2, row_coeffs[2])
        o0[:nd, 1:nd+1, :nd] += r0; o1[:nd, 1:nd+1, :nd] += r1; o2[:nd, 1:nd+1, :nd] += r2

        r0, r1, r2 = mul_elem(p0, p1, p2, row_coeffs[3])
        o0[:nd, :nd, 1:nd+1] += r0; o1[:nd, :nd, 1:nd+1] += r1; o2[:nd, :nd, 1:nd+1] += r2
        return o0, o1, o2

    K_cyc = np.zeros((C, C), dtype=np.int64)
    for wi, w_members in enumerate(cyc_orbs):
        m0, m1, m2, m3 = w_members[0]
        p0 = np.array([[[1]]], dtype=np.int64)
        p1 = np.array([[[0]]], dtype=np.int64)
        p2 = np.array([[[0]]], dtype=np.int64)
        deg = 0
        for a, cnt in enumerate([m0, m1, m2, m3]):
            for _ in range(cnt):
                p0, p1, p2 = poly_mul_linear(p0, p1, p2, K1[a], deg)
                deg += 1
        for xi, x_members in enumerate(cyc_orbs):
            s0 = sum(int(p0[o[1], o[2], o[3]]) for o in x_members)
            s1 = sum(int(p1[o[1], o[2], o[3]]) for o in x_members)
            s2 = sum(int(p2[o[1], o[2], o[3]]) for o in x_members)
            assert s1 == 0 and s2 == 0, f"Non-integer K_cyc at ({wi},{xi}): ({s0},{s1},{s2})"
            K_cyc[wi, xi] = s0

    # Exact orthogonality / symmetry audit: cyc_sizes[i] * K_cyc[i, j] == cyc_sizes[j] * K_cyc[j, i]
    sym_err = 0
    for i in range(C):
        for j in range(i + 1, C):
            if cyc_sizes[i] * int(K_cyc[i, j]) != cyc_sizes[j] * int(K_cyc[j, i]):
                sym_err += 1
    assert sym_err == 0, f"K_cyc symmetry errors: {sym_err}"
    return cyc_orbs, cyc_sizes, K_cyc


def high_prec_constants(d: int, k: int) -> Tuple[Decimal, Decimal, Decimal]:
    """Compute cos(pi/7), gamma1, gamma2, slack to 50-digit precision via Newton on 8c^3 - 4c^2 - 4c + 1 = 0."""
    getcontext().prec = 55
    # cos(pi/7) is the largest root of 8c^3 - 4c^2 - 4c + 1 = 0 (since cos(3pi/7)+cos(pi/7)-cos(2pi/7)=... actually 8c^3-4c^2-4c+1=0)
    c = Decimal("0.9009688679024191")
    for _ in range(20):
        f = 8 * c**3 - 4 * c**2 - 4 * c + 1
        fp = 24 * c**2 - 8 * c - 4
        c = c - f / fp
    assert abs(8 * c**3 - 4 * c**2 - 4 * c + 1) < Decimal("1e-50")
    theta7 = (Decimal(7) * c) / (Decimal(1) + c)
    gamma1 = Decimal(2) * c - Decimal(1)
    gamma2 = Decimal(1) - gamma1 * gamma1
    slack = (theta7 ** d) / Decimal(7 ** k) - Decimal(1)
    return gamma1, gamma2, slack


def solve_macwilliams_cpsat(time_limit_s: float = 55.0) -> Dict[str, Any]:
    t0 = time.perf_counter()
    d, k = 13, 8
    m = d - k
    W_size = 7 ** m  # 16807
    V_size = 7 ** k  # 5764801
    n_lines_W = (W_size - 1) // 6  # 2801
    n_lines_V = (V_size - 1) // 6  # 960800

    cyc_orbs, cyc_sizes, K_cyc = build_exact_krawtchouk_f7_int(d)
    t_k = time.perf_counter() - t0
    C = len(cyc_orbs)
    max_K = int(np.max(np.abs(K_cyc)))
    print(f"Built exact integer K_cyc ({C}x{C}), max|K|={max_K}, 0 sym errors in {t_k:.2f}s")

    gamma1, gamma2, slack = high_prec_constants(d, k)
    SCALE = 10 ** 11  # exact int64 range: sum <= 2.34e9 << 9e18

    zero_idx = -1
    pure_idxs: List[int] = []
    c_lov_dec: List[Decimal] = [Decimal(0)] * C
    c_lov_lo: List[int] = [0] * C
    c_lov_hi: List[int] = [0] * C
    u_tau: List[int] = [n_lines_W] * C

    for ci, members in enumerate(cyc_orbs):
        n0, n1, n2, n3 = members[0]
        if n0 == d:
            zero_idx = ci
            u_tau[ci] = 0
            continue
        if (n1 == 0 and n2 == 0) or (n1 == 0 and n3 == 0) or (n2 == 0 and n3 == 0):
            pure_idxs.append(ci)
        contrib = Decimal(0)
        for (a1, a2, a3) in [(n1, n2, n3), (n3, n1, n2), (n2, n3, n1)]:
            if a3 == 0:
                contrib += Decimal(2) * (gamma1 ** a1) * (gamma2 ** a2)
        c_lov_dec[ci] = contrib
        if contrib > 0:
            val_s = contrib * Decimal(SCALE)
            c_lov_lo[ci] = int(val_s.to_integral_value(rounding="ROUND_FLOOR"))
            c_lov_hi[ci] = int(val_s.to_integral_value(rounding="ROUND_CEILING"))
            u_val = int((slack / contrib).to_integral_value(rounding="ROUND_FLOOR"))
            u_tau[ci] = min(n_lines_W, cyc_sizes[ci] // 6, u_val)
        else:
            u_tau[ci] = min(n_lines_W, cyc_sizes[ci] // 6)

    slack_lo = int((slack * Decimal(SCALE)).to_integral_value(rounding="ROUND_FLOOR"))
    slack_hi = int((slack * Decimal(SCALE)).to_integral_value(rounding="ROUND_CEILING"))

    n_forb = sum(1 for ci in range(C) if ci != zero_idx and c_lov_dec[ci] > 0 and u_tau[ci] == 0)
    n_small = sum(1 for ci in range(C) if ci != zero_idx and c_lov_dec[ci] > 0 and 1 <= u_tau[ci] <= 10)
    n_act_tot = sum(1 for ci in range(C) if ci != zero_idx and c_lov_dec[ci] > 0)
    print(f"Active types: {n_act_tot}, forbidden (u=0): {n_forb}, 1<=u<=10: {n_small}, pure_idxs: {len(pure_idxs)}")
    print(f"slack = {float(slack):.12f}, slack_lo={slack_lo}, slack_hi={slack_hi}")

    # Build CP-SAT model (ZERO unverified heuristic cuts — 100% rigorous necessary conditions!)
    model = cp_model.CpModel()
    x_vars: Dict[int, cp_model.IntVar] = {}
    y_vars: Dict[int, cp_model.IntVar] = {}

    for ci in range(C):
        if ci == zero_idx:
            continue
        if u_tau[ci] > 0:
            x_vars[ci] = model.NewIntVar(0, int(u_tau[ci]), f"x_{ci}")
        # Primal variable y_ci (number of lines of type ci in V)
        if ci not in pure_idxs:
            y_ub = min(n_lines_V, cyc_sizes[ci] // 6)
            y_vars[ci] = model.NewIntVar(0, int(y_ub), f"y_{ci}")

    # 1. Total dual lines == 2801, total primal lines == 960800
    model.Add(sum(x_vars.values()) == n_lines_W)
    model.Add(sum(y_vars.values()) == n_lines_V)

    # 2. Exact integer MacWilliams equations:
    #    sum_{tau} K_cyc[tau, sigma] * x_tau - W_size * y_sigma == -(cyc_sizes[sigma] // 6)
    for xi in range(C):
        if xi == zero_idx:
            continue
        assert cyc_sizes[xi] % 6 == 0
        rhs = -(cyc_sizes[xi] // 6)
        terms = []
        for wi, xvar in x_vars.items():
            coeff = int(K_cyc[wi, xi])
            if coeff != 0:
                terms.append(coeff * xvar)
        if xi in y_vars:
            terms.append(-W_size * y_vars[xi])
        model.Add(sum(terms) == rhs)

    # 3. Exact rigorous two-sided Lovasz Active-Mode Conservation equality (scaled by 10^11)
    lov_lo_terms = [c_lov_lo[ci] * x_vars[ci] for ci in x_vars if c_lov_lo[ci] > 0]
    lov_hi_terms = [c_lov_hi[ci] * x_vars[ci] for ci in x_vars if c_lov_hi[ci] > 0]
    model.Add(sum(lov_lo_terms) <= slack_hi)
    model.Add(sum(lov_hi_terms) >= slack_lo)

    # Note: Check also if weight <= 2 dual lines are forbidden (implied by u_tau==0 for active,
    # and wait: is a weight-2 dual vector ALWAYS active? Weight-2 has n1+n2+n3=2, so one of n1,n2,n3 is 0 -> YES, always active!)
    w_le2_free = [ci for ci in x_vars if (d - cyc_orbs[ci][0][0]) <= 2]
    assert len(w_le2_free) == 0, f"Unexpected free w<=2 dual types: {w_le2_free}"

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.max_time_in_seconds = float(time_limit_s)
    solver.parameters.log_search_progress = False

    t_solve0 = time.perf_counter()
    status = solver.Solve(model)
    t_solve = time.perf_counter() - t_solve0
    status_name = solver.StatusName(status)

    result: Dict[str, Any] = {
        "d": d,
        "k": k,
        "C": C,
        "max_abs_K": max_K,
        "active_types_total": n_act_tot,
        "forbidden_active_u0": n_forb,
        "small_active_1_to_10": n_small,
        "free_x_vars": len(x_vars),
        "free_y_vars": len(y_vars),
        "status": status_name,
        "solve_time_s": t_solve,
        "total_time_s": time.perf_counter() - t0,
        "num_branches": int(solver.NumBranches()),
        "num_conflicts": int(solver.NumConflicts()),
    }

    print(
        f"CP-SAT status: {status_name} in {t_solve:.2f}s "
        f"(branches={result['num_branches']}, conflicts={result['num_conflicts']})"
    )

    if status in (cp_model.FEASIBLE, cp_model.OPTIMAL):
        x_sol = {ci: int(solver.Value(var)) for ci, var in x_vars.items() if solver.Value(var) > 0}
        y_sol = {ci: int(solver.Value(var)) for ci, var in y_vars.items() if solver.Value(var) > 0}
        # Exact residual verification
        x_vec = np.zeros(C, dtype=object)
        y_vec = np.zeros(C, dtype=object)
        for ci, v in x_sol.items():
            x_vec[ci] = v
        for ci, v in y_sol.items():
            y_vec[ci] = v
        max_mac_err = 0
        for xi in range(C):
            if xi == zero_idx:
                continue
            lhs = sum(int(K_cyc[wi, xi]) * int(x_vec[wi]) for wi in range(C)) - W_size * int(y_vec[xi])
            rhs = -(cyc_sizes[xi] // 6)
            max_mac_err = max(max_mac_err, abs(lhs - rhs))
        lov_exact = sum(c_lov_dec[ci] * Decimal(v) for ci, v in x_sol.items())
        lov_err = abs(lov_exact - slack)
        act_lines = sum(v for ci, v in x_sol.items() if c_lov_dec[ci] > 0)
        w3_lines = sum(v for ci, v in x_sol.items() if (d - cyc_orbs[ci][0][0]) == 3)
        min_dual_wt = min(d - cyc_orbs[ci][0][0] for ci in x_sol)
        result["feasible_solution"] = {
            "exact_macwilliams_max_err": int(max_mac_err),
            "lovasz_sum_exact": f"{lov_exact:.18f}",
            "lovasz_err": float(lov_err),
            "active_lines": int(act_lines),
            "dual_w3_lines": int(w3_lines),
            "min_dual_weight": int(min_dual_wt),
            "nonzero_x_types": len(x_sol),
            "active_x_breakdown": {
                str(cyc_orbs[ci][0]): int(v)
                for ci, v in sorted(x_sol.items())
                if c_lov_dec[ci] > 0
            },
        }
        print(
            f"  EXACT INTEGER SOLUTION FOUND! mac_err={max_mac_err}, lov_err={float(lov_err):.3e}, "
            f"act_lines={act_lines}, w3={w3_lines}, d(W)={min_dual_wt}"
        )

    out_path = Path(__file__).with_name("probe_macwilliams_cpsat_results.json")
    out_path.write_text(json.dumps(result, indent=2))
    print(f"Saved results to {out_path}")
    return result


if __name__ == "__main__":
    solve_macwilliams_cpsat(time_limit_s=55.0)
