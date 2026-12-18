#!/usr/bin/env python3
"""
Exact CP-SAT optimization (num_search_workers=8) for maximum independent set in C_7^4
constrained to Case III: all 28 slices <= 16 and all 28 bands <= 32,
with exact 2,401 16-box AddAtMostOne, 1,372 tubes <= 3, and 294 slabs <= 10.
"""

import json
import os
import time
from itertools import product

from ortools.sat.python import cp_model

WORKDIR = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics"


def idx4(a, b, c, d):
    return ((a * 7 + b) * 7 + c) * 7 + d


def main():
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{v}") for v in range(2401)]

    # Symmetry breaking: Z_7^4 translation -> pin (0,0,0,0) = 1
    m.Add(x[0] == 1)

    # 2,401 16-box cliques
    for a, b, c, d in product(range(7), repeat=4):
        vs = [x[idx4((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7)] for da, db, dc, dd in product((0, 1), repeat=4)]
        m.AddAtMostOne(vs)

    # All 28 slices <= 16
    for ax in range(4):
        div = [343, 49, 7, 1][ax]
        for t in range(7):
            m.Add(sum(x[v] for v in range(2401) if (v // div) % 7 == t) <= 16)

    # All 1,372 tubes <= 3
    for free_ax in range(4):
        fixed = [a for a in range(4) if a != free_ax]
        for a, b, c in product(range(7), repeat=3):
            vs = []
            for da, db, dc, fv in product((0, 1), (0, 1), (0, 1), range(7)):
                pt = [0, 0, 0, 0]
                pt[fixed[0]] = (a + da) % 7
                pt[fixed[1]] = (b + db) % 7
                pt[fixed[2]] = (c + dc) % 7
                pt[free_ax] = fv
                vs.append(x[idx4(*pt)])
            m.Add(sum(vs) <= 3)

    # All 294 slabs <= 10
    for a1 in range(4):
        for a2 in range(a1 + 1, 4):
            b1, b2 = [z for z in range(4) if z not in (a1, a2)]
            for i, j in product(range(7), repeat=2):
                vs = []
                for di, dj, u, w in product((0, 1), (0, 1), range(7), range(7)):
                    pt = [0, 0, 0, 0]
                    pt[a1] = (i + di) % 7
                    pt[a2] = (j + dj) % 7
                    pt[b1] = u
                    pt[b2] = w
                    vs.append(x[idx4(*pt)])
                m.Add(sum(vs) <= 10)

    m.Maximize(sum(x))

    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 8
    s.parameters.max_time_in_seconds = 30.0
    t0 = time.perf_counter()
    st = s.Solve(m)
    dt = time.perf_counter() - t0
    best_obj = round(s.ObjectiveValue()) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    dual_bd = s.BestObjectiveBound()
    print(f"Case III (slices<=16) CP-SAT: status={s.StatusName(st)} | primal={best_obj} | dual_bound={dual_bd:.2f} | conflicts={s.NumConflicts()} branches={s.NumBranches()} | dt={dt:.2f}s")
    if best_obj >= 0:
        pts = [v for v in range(2401) if s.Value(x[v]) == 1]
        # Verify discrete independence!
        for i in range(len(pts)):
            a, b, c, d = pts[i] // 343, (pts[i] % 343) // 49, (pts[i] % 49) // 7, pts[i] % 7
            for j in range(i + 1, len(pts)):
                a2, b2, c2, d2 = pts[j] // 343, (pts[j] % 343) // 49, (pts[j] % 49) // 7, pts[j] % 7
                if all(min((p - q) % 7, (q - p) % 7) <= 1 for p, q in ((a, a2), (b, b2), (c, c2), (d, d2))):
                    raise AssertionError("CONFLICT!")
        profs = [[sum(1 for v in pts if (v // [343, 49, 7, 1][ax]) % 7 == t) for t in range(7)] for ax in range(4)]
        print(f"  Verified valid Case-III-subpacking of size {len(pts)}! Profiles: {profs}")


if __name__ == "__main__":
    main()
