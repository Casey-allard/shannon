#!/usr/bin/env python3
"""Exact CP-SAT on all 343 = 49 x 7 states of idx4 (unrestricted s: F_7^2 -> Z_7 in col 4)."""

import time
import numpy as np
from ortools.sat.python import cp_model


def main():
    t0 = time.time()
    # Vertices: (u5, u7) in F_7^2, color c in F_7 (shift in col 4).
    # Two distinct vertices (u5, u7, c) and (u5', u7', c') are incompatible iff:
    # d5 = u5' - u5 in {0,1,6}, d7 = u7' - u7 in {0,1,6}, AND (c' - c + 2*d5 + 4*d7) % 7 in {0, 1, 6}!
    # Wait: if (d5, d7) == (0, 0), can ONE u have >1 color (FiberGaugeCode)?
    # Even if we allow FiberGaugeCode (multiple c for same (u5, u7)), check BOTH SwitchedAffine (<=1 per (u5,u7)) AND FiberGauge (<=7)!
    for allow_multi in [False, True]:
        model = cp_model.CpModel()
        x = [[[model.NewBoolVar(f"x_{i}_{j}_{c}") for c in range(7)] for j in range(7)] for i in range(7)]
        if not allow_multi:
            for i in range(7):
                for j in range(7):
                    model.Add(sum(x[i][j][c] for c in range(7)) <= 1)
        # Add edge constraints
        for i in range(7):
            for j in range(7):
                for c in range(7):
                    for di in (-1, 0, 1):
                        for dj in (-1, 0, 1):
                            ni, nj = (i + di) % 7, (j + dj) % 7
                            for nc in range(7):
                                if (di, dj) == (0, 0) and nc == c:
                                    continue
                                val = (nc - c + 2 * di + 4 * dj) % 7
                                if val in (0, 1, 6):
                                    # Enforce canonical order to avoid dup constraints
                                    a_id = (i * 7 + j) * 7 + c
                                    b_id = (ni * 7 + nj) * 7 + nc
                                    if a_id < b_id:
                                        model.Add(x[i][j][c] + x[ni][nj][nc] <= 1)
        model.Maximize(sum(x[i][j][c] for i in range(7) for j in range(7) for c in range(7)))
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 6.0
        solver.parameters.num_search_workers = 8
        st = solver.Solve(model)
        print(f"[idx4 exact 343-state CP-SAT] multi={allow_multi}: status={solver.StatusName(st)}, obj={solver.ObjectiveValue():.0f}/49 ({solver.ObjectiveValue()/49:.5f}), ub={solver.BestObjectiveBound():.1f}/49 ({solver.BestObjectiveBound()/49:.5f}) (need >=40/49=0.81103)")
    print(f"Elapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
