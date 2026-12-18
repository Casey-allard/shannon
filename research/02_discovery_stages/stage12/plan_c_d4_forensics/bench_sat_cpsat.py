#!/usr/bin/env python3
"""
Benchmark CaDiCaL (CNF + Totalizer slab/band/slice cuts + symmetry breaking + LRAT)
and OR-Tools CP-SAT on C_7^4 for N=115, N=114, and N=112 Case III ((16^7)^4).
"""

import os
import subprocess
import time
from itertools import product

from ortools.sat.python import cp_model
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool

WORKDIR = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics"
CNF_DIR = os.path.join(WORKDIR, "scratch_cnf")
os.makedirs(CNF_DIR, exist_ok=True)


def idx(a, b, c, d):
    return ((a * 7 + b) * 7 + c) * 7 + d


def build_edges():
    edges = []
    for v in range(2401):
        a = v // 343
        r = v % 343
        b = r // 49
        r %= 49
        c = r // 7
        d = r % 7
        for da, db, dc, dd in product([-1, 0, 1], repeat=4):
            u = idx((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7)
            if v < u:
                edges.append((v, u))
    return edges


def build_bands():
    bands = []
    for ax in range(4):
        for t in range(7):
            grp = []
            for v in range(2401):
                coords = (v // 343, (v // 49) % 7, (v // 7) % 7, v % 7)
                if coords[ax] == t or coords[ax] == (t + 1) % 7:
                    grp.append(v)
            bands.append((ax, t, grp))
    return bands


def build_slabs():
    slabs = []
    for a1 in range(4):
        for a2 in range(a1 + 1, 4):
            for i in range(7):
                for j in range(7):
                    grp = []
                    for v in range(2401):
                        coords = (v // 343, (v // 49) % 7, (v // 7) % 7, v % 7)
                        if coords[a1] in (i, (i + 1) % 7) and coords[a2] in (j, (j + 1) % 7):
                            grp.append(v)
                    slabs.append((a1, a2, i, j, grp))
    return slabs


def build_tubes():
    tubes = []
    for free_ax in range(4):
        fixed = [a for a in range(4) if a != free_ax]
        for i, j, k in product(range(7), repeat=3):
            grp = []
            for v in range(2401):
                coords = (v // 343, (v // 49) % 7, (v // 7) % 7, v % 7)
                if (coords[fixed[0]] in (i, (i + 1) % 7) and
                    coords[fixed[1]] in (j, (j + 1) % 7) and
                    coords[fixed[2]] in (k, (k + 1) % 7)):
                    grp.append(v)
            tubes.append(grp)
    return tubes


def build_slices():
    slices = [[[] for _ in range(7)] for _ in range(4)]
    for v in range(2401):
        coords = (v // 343, (v // 49) % 7, (v // 7) % 7, v % 7)
        for ax in range(4):
            slices[ax][coords[ax]].append(v)
    return slices


EDGES = build_edges()
BANDS = build_bands()
SLABS = build_slabs()
TUBES = build_tubes()
SLICES = build_slices()


def run_cadical_test(name, N, profile_ax0=None, all_axes_eq16=False, add_slabs=False, add_tubes=False,
                     pin_sym=True, timeout_s=10, lrat=False):
    t0 = time.perf_counter()
    vpool = IDPool(start_from=2402)
    clauses = [[-(u + 1), -(v + 1)] for u, v in EDGES]

    # Symmetry breaking: under Z_7^4 translation, pin a vertex in S_0 (if non-empty) or (0,0,0,0) = 1?
    # Wait: if N=115, S_0 has size 16, so S_0 is non-empty, and under Z_7^3 on S_0 we can pin (0,0,0,0)=1!
    # Also under D_7 reflections of axes 1,2,3 fixing 0 (x -> -x mod 7), we can break x_{0,1,*,*} vs x_{0,6,*,*}?
    # Wait: to stay 100% sound, let's ONLY pin (0,0,0,0)=1 (valid whenever S_0 is non-empty, by Z_7^3 translation)!
    if pin_sym:
        clauses.append([1])  # x_{0,0,0,0} = 1

    # Totalizers for axis-0 slices or global N
    if all_axes_eq16:
        for ax in range(4):
            for t in range(7):
                lits = [v + 1 for v in SLICES[ax][t]]
                cnf = CardEnc.equals(lits=lits, bound=16, vpool=vpool, encoding=EncType.totalizer)
                clauses.extend(cnf.clauses)
    elif profile_ax0 is not None:
        for t, s_t in enumerate(profile_ax0):
            lits = [v + 1 for v in SLICES[0][t]]
            cnf = CardEnc.equals(lits=lits, bound=s_t, vpool=vpool, encoding=EncType.totalizer)
            clauses.extend(cnf.clauses)
    else:
        lits = list(range(1, 2402))
        cnf = CardEnc.atleast(lits=lits, bound=N, vpool=vpool, encoding=EncType.totalizer)
        clauses.extend(cnf.clauses)

    # Bands <= 33
    for ax, t, grp in BANDS:
        if all_axes_eq16 or (ax == 0 and profile_ax0 is not None):
            continue
        cnf = CardEnc.atmost(lits=[v + 1 for v in grp], bound=33, vpool=vpool, encoding=EncType.totalizer)
        clauses.extend(cnf.clauses)

    if add_slabs:
        for _, _, _, _, grp in SLABS:
            cnf = CardEnc.atmost(lits=[v + 1 for v in grp], bound=10, vpool=vpool, encoding=EncType.totalizer)
            clauses.extend(cnf.clauses)

    if add_tubes:
        for grp in TUBES:
            cnf = CardEnc.atmost(lits=[v + 1 for v in grp], bound=3, vpool=vpool, encoding=EncType.totalizer)
            clauses.extend(cnf.clauses)

    nvars = vpool.top
    cnf_path = os.path.join(CNF_DIR, f"{name}.cnf")
    with open(cnf_path, "w") as f:
        f.write(f"p cnf {nvars} {len(clauses)}\n")
        for cl in clauses:
            f.write(" ".join(map(str, cl)) + " 0\n")

    cmd = ["/usr/bin/cadical", "-q", f"-t", str(timeout_s)]
    lrat_path = os.path.join(CNF_DIR, f"{name}.lrat")
    if lrat:
        cmd.extend(["--lrat=true", cnf_path, lrat_path])
    else:
        cmd.append(cnf_path)

    t_build = time.perf_counter() - t0
    ts0 = time.perf_counter()
    res = subprocess.run(cmd, capture_output=True, text=True)
    t_solve = time.perf_counter() - ts0
    status = {10: "SAT", 20: "UNSAT", 0: "TIMEOUT"}.get(res.returncode, f"RC={res.returncode}")
    print(f"[CaDiCaL] {name:28s}: {status:7s} | vars={nvars:7d} cls={len(clauses):8d} | build={t_build:.2f}s solve={t_solve:.2f}s")
    return status, cnf_path, lrat_path


def run_cpsat_test(name, N, profile_ax0=None, all_axes_eq16=False, add_slabs=True, add_tubes=True, timeout_s=10):
    t0 = time.perf_counter()
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x{v}") for v in range(2401)]
    model.Add(x[0] == 1)  # Z_7^3 translation symmetry break within slice 0 (if S_0 nonempty)

    for u, v in EDGES:
        model.AddBoolOr([x[u].Not(), x[v].Not()])

    if all_axes_eq16:
        for ax in range(4):
            for t in range(7):
                model.Add(sum(x[v] for v in SLICES[ax][t]) == 16)
    elif profile_ax0 is not None:
        for t, s_t in enumerate(profile_ax0):
            model.Add(sum(x[v] for v in SLICES[0][t]) == s_t)
        for ax in range(1, 4):
            for t in range(7):
                model.Add(sum(x[v] for v in SLICES[ax][t]) <= 20)
    else:
        model.Add(sum(x) >= N)

    for ax, t, grp in BANDS:
        if all_axes_eq16 or (ax == 0 and profile_ax0 is not None):
            continue
        model.Add(sum(x[v] for v in grp) <= 33)

    if add_slabs:
        for _, _, _, _, grp in SLABS:
            model.Add(sum(x[v] for v in grp) <= 10)

    if add_tubes:
        for grp in TUBES:
            model.Add(sum(x[v] for v in grp) <= 3)

    t_build = time.perf_counter() - t0
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = timeout_s
    solver.parameters.num_search_workers = 8
    ts0 = time.perf_counter()
    st = solver.Solve(model)
    t_solve = time.perf_counter() - ts0
    st_name = solver.StatusName(st)
    print(f"[CP-SAT ] {name:28s}: {st_name:10s} | build={t_build:.2f}s solve={t_solve:.2f}s branches={solver.NumBranches()} conflicts={solver.NumConflicts()}")
    return st_name


def main():
    print(f"Edges={len(EDGES)}, Bands={len(BANDS)}, Slabs={len(SLABS)}, Tubes={len(TUBES)}")
    # 1. N=115 calibration
    p115 = (16, 17, 16, 17, 16, 17, 16)
    run_cadical_test("n115_p115_base", 115, profile_ax0=p115, add_slabs=False, add_tubes=False, timeout_s=8, lrat=False)
    run_cadical_test("n115_p115_slabs", 115, profile_ax0=p115, add_slabs=True, add_tubes=False, timeout_s=8, lrat=False)
    run_cpsat_test("n115_p115_cpsat", 115, profile_ax0=p115, add_slabs=True, add_tubes=True, timeout_s=8)

    # 2. N=112 Case III: (16^7) on ALL 4 axes!
    run_cadical_test("n112_16x7_4ax_base", 112, all_axes_eq16=True, add_slabs=False, add_tubes=False, timeout_s=10, lrat=False)
    run_cadical_test("n112_16x7_4ax_slabs", 112, all_axes_eq16=True, add_slabs=True, add_tubes=False, timeout_s=10, lrat=False)
    run_cpsat_test("n112_16x7_4ax_cpsat", 112, all_axes_eq16=True, add_slabs=True, add_tubes=True, timeout_s=10)


if __name__ == "__main__":
    main()
