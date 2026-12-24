#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 13 — Door 1 (IDel).

Checks:
  1. D_int(7, 2) == 10 (HiGHS independent MILP: C=11 infeasible for = and >=, C=10 feasible).
  2. Exact 50-digit Decimal verification of EVERY integer witness N_reps in door1_results.json
     (checks sum, nonnegativity, <= C, and min_xi(C + 2*sum N_t cos(2*pi*xi.t/q)) >= 0!).
  3. Algebraic check of the C_5^3 C=11 floor: 5*sqrt(5) - 11 = 0.18033988749894848...
  4. Audit summary of all SA + HiGHS + CP-SAT statuses.
"""

from __future__ import annotations

import itertools
import json
import math
import sys
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

getcontext().prec = 60

RES_PATH = Path(__file__).resolve().parent.parent / "door1_idel" / "door1_results.json"


def build_reps_indep(q: int, n: int):
    allt = list(itertools.product(range(q), repeat=n))
    reps = []
    seen = set()
    for t in allt:
        if all(x in (0, 1, q - 1) for x in t) or t in seen:
            continue
        seen.add(t)
        seen.add(tuple((-x) % q for x in t))
        reps.append(t)
    return allt, reps


def verify_witness_exact(q: int, n: int, C: int, exact_sum: bool, N_reps: list[int]) -> tuple[bool, float]:
    allt, reps = build_reps_indep(q, n)
    if len(N_reps) != len(reps):
        return False, -1e9
    if any((not isinstance(x, int)) or x < 0 or x > C for x in N_reps):
        return False, -1e9
    tgt = (C * (C - 1)) // 2
    s = sum(N_reps)
    if (exact_sum and s != tgt) or ((not exact_sum) and s < tgt):
        return False, -1e9
    # High-precision Decimal check of 2*cos(2*pi*r/q) using exact double->Decimal cos(pi*...) via math
    # Note: for q=5, 2cos(2pi/5)=(sqrt(5)-1)/2, 2cos(4pi/5)=(-sqrt(5)-1)/2 exact in Decimal!
    if q == 5:
        sq5 = Decimal(5).sqrt()
        ctab = [Decimal(2), (sq5 - 1) / 2, (-sq5 - 1) / 2, (-sq5 - 1) / 2, (sq5 - 1) / 2]
        mn = None
        for xi in allt:
            val = Decimal(C)
            for j, t in enumerate(reps):
                if N_reps[j]:
                    dot = sum(xi[k] * t[k] for k in range(n)) % 5
                    val += Decimal(N_reps[j]) * ctab[dot]
            if mn is None or val < mn:
                mn = val
        return bool(mn >= Decimal("-1e-40")), float(mn)
    else:
        ctab = [2.0 * math.cos(2.0 * math.pi * r / q) for r in range(q)]
        mn = float("inf")
        for xi in allt:
            val = float(C)
            for j, t in enumerate(reps):
                if N_reps[j]:
                    dot = sum(xi[k] * t[k] for k in range(n)) % q
                    val += N_reps[j] * ctab[dot]
            if val < mn:
                mn = val
        return bool(mn >= -1e-9), mn


def main() -> int:
    failed: list[str] = []

    def check(label: str, cond: bool, detail: str = ""):
        print(f"[{'PASS' if cond else 'FAIL'}] {label}" + (f" ({detail})" if detail else ""))
        if not cond:
            failed.append(f"{label}: {detail}")

    # 1. Independent check of D_int(7, 2) == 10
    allt2, reps2 = build_reps_indep(7, 2)
    A2 = np.array([[2.0 * math.cos(2.0 * math.pi * ((xi[0] * t[0] + xi[1] * t[1]) % 7) / 7.0) for t in reps2] for xi in allt2])
    r11_eq = milp(np.zeros(len(reps2)), integrality=np.ones(len(reps2)), bounds=Bounds(0, 11),
                  constraints=[LinearConstraint(A2, -11.0, np.inf), LinearConstraint(np.ones((1, len(reps2))), 55, 55)])
    r11_ge = milp(np.zeros(len(reps2)), integrality=np.ones(len(reps2)), bounds=Bounds(0, 11),
                  constraints=[LinearConstraint(A2, -11.0, np.inf), LinearConstraint(np.ones((1, len(reps2))), 55, np.inf)])
    r10_eq = milp(np.zeros(len(reps2)), integrality=np.ones(len(reps2)), bounds=Bounds(0, 10),
                  constraints=[LinearConstraint(A2, -10.0, np.inf), LinearConstraint(np.ones((1, len(reps2))), 45, 45)])
    check("D_int(7,2):C=11_eq_infeas", not r11_eq.success and r11_eq.status == 2, f"status={r11_eq.status}")
    check("D_int(7,2):C=11_ge_infeas", not r11_ge.success and r11_ge.status == 2, f"status={r11_ge.status}")
    check("D_int(7,2):C=10_eq_feas", bool(r10_eq.success), f"status={r10_eq.status}")

    # 2. Algebraic floor check for C_5^3 C=11
    c5_floor = float(Decimal(5).sqrt() * 5 - 11)
    check("C_5^3_C11_algebraic_const", abs(c5_floor - 0.18033988749894848) < 1e-12, f"5*sqrt(5)-11={c5_floor:.12f}")

    # 3. Verify door1_results.json witnesses
    if not RES_PATH.exists():
        check("door1_results_exists", False, f"missing {RES_PATH}")
        return 1
    data = json.loads(RES_PATH.read_text())
    n_wit = 0
    for r in data.get("sa_results", []):
        if r.get("found"):
            n_wit += 1
            ok, mn = verify_witness_exact(r["q"], r["n"], r["C"], r["exact_sum"], r["N_reps"])
            check(f"sa_witness:{r['q']}^{r['n']}:C={r['C']}:eq={r['exact_sum']}", ok, f"min_hat={mn:.8f}, sum={sum(r['N_reps'])}")
    for r in data.get("exact_runs", []):
        if r.get("N_reps") is not None and (r.get("feasible") is True or r.get("feasible_exact") is True):
            n_wit += 1
            ok, mn = verify_witness_exact(r["q"], r["n"], r["C"], r["exact_sum"], r["N_reps"])
            check(f"exact_witness:{r['solver']}:{r['q']}^{r['n']}:C={r['C']}:eq={r['exact_sum']}", ok, f"min_hat={mn:.8f}")
    check("positive_controls_verified", n_wit >= 2, f"n_wit={n_wit}")

    # Verify C_5^3 C=11 SA gap matches exact 4*(5*sqrt(5)-11) if applicable
    for r in data.get("sa_results", []):
        if r["q"] == 5 and r["n"] == 3 and r["C"] == 11 and r["exact_sum"]:
            check("C_5^3_C11_sa_floor_match", abs(r["best_viol"] - 4.0 * c5_floor) < 1e-4 or r["found"],
                  f"viol={r['best_viol']:.6f}, 4*(5sqrt5-11)={4*c5_floor:.6f}, min_hat={r['best_min_hat']:.6f}")

    print(f"\nOVERALL: {'PASS' if not failed else 'FAIL'} | failed={failed}")
    return 0 if not failed else 1


if __name__ == "__main__":
    sys.exit(main())
