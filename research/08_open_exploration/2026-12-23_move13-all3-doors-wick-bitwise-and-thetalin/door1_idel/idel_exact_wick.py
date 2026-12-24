#!/usr/bin/env python3
"""Move 13 — Door 1: Exact 32-core HiGHS + CP-SAT IDel Solver with WLOG B_n Symmetry Breaking.

Solves exact feasibility/infeasibility for:
  - C_5^3 at C = 11 (= 55 and >= 55) [Gate G1]
  - C_7^3 at C = 36, 35, 34 (= and >=) [skips any (C, exact_sum) already found feasible by idel_search.cpp]

Adds 100% WLOG coordinate-permutation symmetry breaking on hyperplane sums S_k = sum_{t_k = 0} N_t:
  S_0 >= S_1 >= ... >= S_{n-1}.
Note: Does NOT impose any unproved symmetry on N_t itself — purely relabels coordinate axes!
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import highspy
import numpy as np
from ortools.sat.python import cp_model


def build_idel(q: int, n: int):
    N = q**n
    allt = list(itertools.product(range(q), repeat=n))
    in_B = lambda t: all(x in (0, 1, q - 1) for x in t)
    reps = []
    seen = set()
    for t in allt:
        if in_B(t) or t in seen:
            continue
        neg = tuple((-x) % q for x in t)
        seen.add(t)
        seen.add(neg)
        reps.append(t)
    nv = len(reps)
    A = np.zeros((N, nv), dtype=float)
    for r, xi in enumerate(allt):
        for j, t in enumerate(reps):
            v = sum(xi[k] * t[k] for k in range(n)) % q
            A[r, j] = 2.0 * math.cos(2.0 * math.pi * v / q)
    # Hyperplane sum indices for WLOG S_0 >= S_1 >= ... >= S_{n-1}
    hyp_idx = [[j for j, t in enumerate(reps) if t[k] == 0] for k in range(n)]
    return N, nv, reps, A, hyp_idx


def solve_highs(q: int, n: int, C: int, exact_sum: bool, time_limit: float) -> dict:
    t0 = time.perf_counter()
    N, nv, reps, A, hyp_idx = build_idel(q, n)
    target = (C * (C - 1)) // 2

    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 32)
    h.setOptionValue("time_limit", float(time_limit))
    h.setOptionValue("parallel", "on")

    # Variables: N_0 .. N_{nv-1} in [0, C], integer
    inf = highspy.kHighsInf
    for j in range(nv):
        h.addCol(0.0, 0.0, float(C), 0, [], [])
        h.changeColIntegrality(j, highspy.HighsVarType.kInteger)

    # Fourier inequalities: sum_j A[xi, j] N_j >= -C
    # Skip xi = 0 (always >= 0) and deduplicate {xi, -xi} pairs!
    allt = list(itertools.product(range(q), repeat=n))
    seen_xi = set()
    for r, xi in enumerate(allt):
        if r == 0 or xi in seen_xi:
            continue
        neg = tuple((-x) % q for x in xi)
        seen_xi.add(xi)
        seen_xi.add(neg)
        nz = np.where(np.abs(A[r]) > 1e-12)[0]
        h.addRow(-float(C), inf, len(nz), nz.tolist(), A[r, nz].tolist())

    # Sum constraint: sum N_j == target (or >= target)
    upper = float(target) if exact_sum else inf
    h.addRow(float(target), upper, nv, list(range(nv)), [1.0] * nv)

    # WLOG coordinate permutation symmetry breaking: S_k - S_{k+1} >= 0
    for k in range(n - 1):
        idx_map: dict[int, float] = {}
        for j in hyp_idx[k]:
            idx_map[j] = idx_map.get(j, 0.0) + 1.0
        for j in hyp_idx[k + 1]:
            idx_map[j] = idx_map.get(j, 0.0) - 1.0
        cols = sorted(j for j, v in idx_map.items() if abs(v) > 0.5)
        vals = [idx_map[j] for j in cols]
        h.addRow(0.0, inf, len(cols), cols, vals)

    h.run()
    st = h.getModelStatus()
    st_str = str(st)
    elapsed = time.perf_counter() - t0
    out = {
        "solver": "HiGHS-32t",
        "q": q, "n": n, "C": C, "nv": nv,
        "exact_sum": exact_sum,
        "target_sum": target,
        "status": st_str,
        "elapsed_s": elapsed,
    }
    if "Optimal" in st_str:
        sol = h.getSolution()
        x = [int(round(v)) for v in sol.col_value]
        mn = float(np.min(C + A @ np.array(x, dtype=float)))
        out["feasible"] = True
        out["sum"] = int(sum(x))
        out["min_hat"] = mn
        out["N_reps"] = x
    elif "Infeasible" in st_str:
        out["feasible"] = False
    else:
        out["feasible"] = None
    print(f"  [HiGHS] q={q} n={n} C={C} eq={exact_sum} -> {st_str} ({elapsed:.2f}s)", flush=True)
    return out


def solve_cpsat(q: int, n: int, C: int, exact_sum: bool, time_limit: float) -> dict:
    """Sound outer relaxation using floor(A * SCALE) + 1? Wait: to NEVER cut off a valid witness,
    we use ceil(A * SCALE) in sum(a_ij * N_j) >= -C * SCALE!
    For exact infeasibility proofs, ceil guarantees every truly feasible N stays feasible."""
    t0 = time.perf_counter()
    N, nv, reps, A, hyp_idx = build_idel(q, n)
    target = (C * (C - 1)) // 2
    SCALE = 100000  # 1e5 exact int rounding

    model = cp_model.CpModel()
    x = [model.NewIntVar(0, C, f"n_{j}") for j in range(nv)]

    if exact_sum:
        model.Add(sum(x) == target)
    else:
        model.Add(sum(x) >= target)

    # WLOG coordinate permutation breaking: S_k >= S_{k+1}
    for k in range(n - 1):
        model.Add(sum(x[j] for j in hyp_idx[k]) >= sum(x[j] for j in hyp_idx[k + 1]))

    # Sound outer Fourier inequalities (ceil on coeffs => relaxation >= true feasible set!)
    allt = list(itertools.product(range(q), repeat=n))
    seen_xi = set()
    rhs = -C * SCALE
    for r, xi in enumerate(allt):
        if r == 0 or xi in seen_xi:
            continue
        neg = tuple((-x_) % q for x_ in xi)
        seen_xi.add(xi)
        seen_xi.add(neg)
        coeffs = [int(math.ceil(A[r, j] * SCALE - 1e-12)) for j in range(nv)]
        terms = [coeffs[j] * x[j] for j in range(nv) if coeffs[j] != 0]
        model.Add(sum(terms) >= rhs)

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 32
    solver.parameters.max_time_in_seconds = float(time_limit)
    st = solver.Solve(model)
    st_str = solver.StatusName(st)
    elapsed = time.perf_counter() - t0
    out = {
        "solver": "CP-SAT-32w",
        "q": q, "n": n, "C": C, "nv": nv,
        "exact_sum": exact_sum,
        "target_sum": target,
        "scale": SCALE,
        "status": st_str,
        "elapsed_s": elapsed,
    }
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        xv = [int(solver.Value(v)) for v in x]
        mn = float(np.min(C + A @ np.array(xv, dtype=float)))
        out["feasible_outer"] = True
        out["exact_min_hat"] = mn
        out["feasible_exact"] = (mn >= -1e-9)
        out["sum"] = int(sum(xv))
        out["N_reps"] = xv
    elif st == cp_model.INFEASIBLE:
        out["feasible_outer"] = False
        out["feasible_exact"] = False
    else:
        out["feasible_outer"] = None
        out["feasible_exact"] = None
    print(f"  [CPSAT] q={q} n={n} C={C} eq={exact_sum} -> {st_str} ({elapsed:.2f}s)" + (f" min_hat={out['exact_min_hat']:.5f}" if "exact_min_hat" in out else ""), flush=True)
    return out


def main():
    sa_path = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    out_path = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("door1_results.json")

    sa_results = []
    sa_found = set()
    if sa_path and sa_path.exists():
        sa_data = json.loads(sa_path.read_text())
        sa_results = sa_data.get("results", [])
        for r in sa_results:
            if r.get("found"):
                sa_found.add((r["q"], r["n"], r["C"], r["exact_sum"]))

    exact_runs = []
    # 1. Gate G1: C_5^3 at C = 11 (= and >=)
    for eq in (True, False):
        if (5, 3, 11, eq) in sa_found:
            print(f"  [SKIP] C_5^3 C=11 eq={eq} already solved by SA", flush=True)
            continue
        exact_runs.append(solve_highs(5, 3, 11, eq, 30.0))
        exact_runs.append(solve_cpsat(5, 3, 11, eq, 30.0))

    # 2. C_7^3 at C = 36, 35, 34 (smallest slack first!)
    for C in (36, 35, 34):
        for eq in (True, False):
            if (7, 3, C, eq) in sa_found:
                print(f"  [SKIP] C_7^3 C={C} eq={eq} already solved by SA", flush=True)
                continue
            r_h = solve_highs(7, 3, C, eq, 60.0)
            exact_runs.append(r_h)
            if r_h["feasible"] is not None:
                # Dual-confirm any decision!
                exact_runs.append(solve_cpsat(7, 3, C, eq, 60.0))
            else:
                r_c = solve_cpsat(7, 3, C, eq, 60.0)
                exact_runs.append(r_c)

    payload = {
        "sa_results": sa_results,
        "exact_runs": exact_runs,
    }
    out_path.write_text(json.dumps(payload, indent=2))
    print(f"Saved {out_path}", flush=True)


if __name__ == "__main__":
    main()
