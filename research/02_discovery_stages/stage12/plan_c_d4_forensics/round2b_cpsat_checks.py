#!/usr/bin/env python3
"""
Round 2b CP-SAT checks requested by Stage12_Synthesizer:
1. N=112 Case III ((16^7)^4) with F_1 fixed (1 canonical 16-slice at w0=0) from:
   - Orbit #9442's 16-slice (LP = 111.9167)
   - Case III 100-packing's c3_ax0_t2 16-slice (LP = 110.0000)
   - Orbit #0's 16-slice (LP ~ 111.34)
   Enforcing all 28 slices == 16, 16-boxes AddAtMostOne, k=3 tubes <= 3, k=2 slabs <= 10.
2. Remaining 4-slice (57% melted) 108->109 CP-SAT runs on #1, #105, #106 (45s cap, 10 workers).
"""

import json
import os
import time
from itertools import product

from ortools.sat.python import cp_model

WORKDIR = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics"


def idx4(a, b, c, d):
    return ((a * 7 + b) * 7 + c) * 7 + d


def build_nbr4():
    nbr = [set() for _ in range(2401)]
    for v in range(2401):
        a, b, c, d = v // 343, (v % 343) // 49, (v % 49) // 7, v % 7
        for da, db, dc, dd in product((-1, 0, 1), repeat=4):
            u = idx4((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7)
            if u != v:
                nbr[v].add(u)
    return nbr


NBR4 = build_nbr4()


def reorient_slice_to_w0_0(pts, ax, t):
    out = []
    div = [343, 49, 7, 1][ax]
    for v in pts:
        if (v // div) % 7 == t:
            cs = [v // 343, (v % 343) // 49, (v % 49) // 7, v % 7]
            other = [cs[j] for j in range(4) if j != ax]
            out.append(idx4(0, other[0], other[1], other[2]))
    return sorted(out)


def test_case3_f1_cpsat(name, fixed1, timeout_s=30.0):
    assert len(fixed1) == 16
    forb = set(fixed1)
    for v in fixed1:
        forb |= NBR4[v]
    active = sorted(v for v in range(2401) if v not in forb and v >= 343)
    fixed_set = set(fixed1)

    m = cp_model.CpModel()
    x = {v: m.NewBoolVar(f"x{v}") for v in active}

    for a, b, c, d in product(range(7), repeat=4):
        vs = [x[idx4((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7)]
              for da, db, dc, dd in product((0, 1), repeat=4)
              if idx4((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7) in x]
        if len(vs) > 1:
            m.AddAtMostOne(vs)

    # All 28 slices == 16 (w0=0 is already == 16!)
    for ax in range(4):
        div = [343, 49, 7, 1][ax]
        for t in range(7):
            if ax == 0 and t == 0:
                continue
            k_cnt = sum(1 for v in fixed1 if (v // div) % 7 == t)
            vs = [x[v] for v in active if (v // div) % 7 == t]
            if len(vs) < 16 - k_cnt:
                return {"name": name, "active": len(active), "status": "PRESOLVE_UNSAT", "sec": 0.0, "conflicts": 0, "branches": 0}
            m.Add(sum(vs) == 16 - k_cnt)

    # k=3 tubes <= 3
    for free_ax in range(4):
        fixed = [a for a in range(4) if a != free_ax]
        for a, b, c in product(range(7), repeat=3):
            k_cnt = 0
            vs = []
            for da, db, dc, fv in product((0, 1), (0, 1), (0, 1), range(7)):
                pt = [0, 0, 0, 0]
                pt[fixed[0]] = (a + da) % 7
                pt[fixed[1]] = (b + db) % 7
                pt[fixed[2]] = (c + dc) % 7
                pt[free_ax] = fv
                u = idx4(*pt)
                if u in fixed_set:
                    k_cnt += 1
                elif u in x:
                    vs.append(x[u])
            if len(vs) > 3 - k_cnt:
                m.Add(sum(vs) <= 3 - k_cnt)

    # k=2 slabs <= 10
    for a1 in range(4):
        for a2 in range(a1 + 1, 4):
            b1, b2 = [z for z in range(4) if z not in (a1, a2)]
            for i, j in product(range(7), repeat=2):
                k_cnt = 0
                vs = []
                for di, dj, u, w in product((0, 1), (0, 1), range(7), range(7)):
                    pt = [0, 0, 0, 0]
                    pt[a1] = (i + di) % 7
                    pt[a2] = (j + dj) % 7
                    pt[b1] = u
                    pt[b2] = w
                    v4 = idx4(*pt)
                    if v4 in fixed_set:
                        k_cnt += 1
                    elif v4 in x:
                        vs.append(x[v4])
                if len(vs) > 10 - k_cnt:
                    m.Add(sum(vs) <= 10 - k_cnt)

    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 10
    s.parameters.max_time_in_seconds = timeout_s
    t0 = time.perf_counter()
    st = s.Solve(m)
    dt = time.perf_counter() - t0
    res = {
        "name": name, "active": len(active), "status": s.StatusName(st),
        "sec": round(dt, 3), "conflicts": int(s.NumConflicts()), "branches": int(s.NumBranches())
    }
    print(f"  Case III F1+s16 [{name:14s}]: active={len(active):4d} -> {res['status']:10s} ({res['sec']:5.2f}s) conf={res['conflicts']} br={res['branches']}", flush=True)
    return res


def test_4slice_lns(oid, stab, mb, c32, pts, timeout_s=45.0):
    melt_set = {0, 1, 2, 3}
    keep = [v for v in pts if (v // 343) not in melt_set]
    keep_set = set(keep)
    forb = set(keep)
    for v in keep:
        forb |= NBR4[v]
    free = sorted(set(range(2401)) - forb)
    need = 109 - len(keep)

    m = cp_model.CpModel()
    x = {v: m.NewBoolVar(f"x{v}") for v in free}
    for a, b, c, d in product(range(7), repeat=4):
        vs = [x[idx4((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7)]
              for da, db, dc, dd in product((0, 1), repeat=4)
              if idx4((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7) in x]
        if len(vs) > 1:
            m.AddAtMostOne(vs)
    for ax in range(4):
        div = [343, 49, 7, 1][ax]
        for t in range(7):
            k_cnt = sum(1 for v in keep if ((v // div) % 7) in (t, (t + 1) % 7))
            vs = [x[v] for v in free if ((v // div) % 7) in (t, (t + 1) % 7)]
            if len(vs) > 33 - k_cnt:
                m.Add(sum(vs) <= 33 - k_cnt)
    for free_ax in range(4):
        fixed = [a for a in range(4) if a != free_ax]
        for a, b, c in product(range(7), repeat=3):
            k_cnt = 0
            vs = []
            for da, db, dc, fv in product((0, 1), (0, 1), (0, 1), range(7)):
                pt = [0, 0, 0, 0]
                pt[fixed[0]] = (a + da) % 7
                pt[fixed[1]] = (b + db) % 7
                pt[fixed[2]] = (c + dc) % 7
                pt[free_ax] = fv
                u = idx4(*pt)
                if u in keep_set:
                    k_cnt += 1
                elif u in x:
                    vs.append(x[u])
            if len(vs) > 3 - k_cnt:
                m.Add(sum(vs) <= 3 - k_cnt)
    for a1 in range(4):
        for a2 in range(a1 + 1, 4):
            b1, b2 = [z for z in range(4) if z not in (a1, a2)]
            for i, j in product(range(7), repeat=2):
                k_cnt = 0
                vs = []
                for di, dj, u, w in product((0, 1), (0, 1), range(7), range(7)):
                    pt = [0, 0, 0, 0]
                    pt[a1] = (i + di) % 7
                    pt[a2] = (j + dj) % 7
                    pt[b1] = u
                    pt[b2] = w
                    v4 = idx4(*pt)
                    if v4 in keep_set:
                        k_cnt += 1
                    elif v4 in x:
                        vs.append(x[v4])
                if len(vs) > 10 - k_cnt:
                    m.Add(sum(vs) <= 10 - k_cnt)
    m.Add(sum(x.values()) >= need)

    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 10
    s.parameters.max_time_in_seconds = timeout_s
    t0 = time.perf_counter()
    st = s.Solve(m)
    dt = time.perf_counter() - t0
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        chosen = [v for v in free if s.Value(x[v]) == 1]
        full_pts = sorted(keep + chosen)
        for i in range(len(full_pts)):
            for j in range(i + 1, len(full_pts)):
                assert full_pts[j] not in NBR4[full_pts[i]]
        with open(os.path.join(WORKDIR, f"witness_4s_109_o{oid}.txt"), "w") as fw:
            for v in full_pts:
                fw.write(f"{v}\n")
    res = {
        "oid": oid, "stab": stab, "mb": mb, "c32": c32,
        "keep": len(keep), "free": len(free), "need": need,
        "status": s.StatusName(st), "sec": round(dt, 3),
        "conflicts": int(s.NumConflicts()), "branches": int(s.NumBranches())
    }
    print(f"  4-slice o={oid:5d} (st={stab},mb={mb},c32={c32}): keep={len(keep)} free={len(free)} need={need} -> {res['status']:10s} ({res['sec']:5.2f}s) conf={res['conflicts']} br={res['branches']}", flush=True)
    return res


def main():
    orbs = {}
    with open(os.path.join(WORKDIR, "atlas_108_orbits.txt")) as f:
        for line in f:
            vals = [int(x) for x in line.split()]
            if vals[0] in (0, 1, 105, 106, 9442):
                orbs[vals[0]] = (vals[1], vals[2], vals[3], vals[4:])

    c3_pts = [int(x) for x in open(os.path.join(WORKDIR, "best_case3_packing.txt"))]
    s16_9442 = reorient_slice_to_w0_0(orbs[9442][3], 3, 3)
    s16_c3 = reorient_slice_to_w0_0(c3_pts, 0, 2)
    s16_orb0 = reorient_slice_to_w0_0(orbs[0][3], 0, 0)

    print("=== 1. Case III F_1+s16 Exact CP-SAT (30s cap, 10 workers) ===", flush=True)
    res_f1 = [
        test_case3_f1_cpsat("orb9442_ax3t3", s16_9442, timeout_s=30.0),
        test_case3_f1_cpsat("case3_ax0t2", s16_c3, timeout_s=30.0),
        test_case3_f1_cpsat("orb0_ax0t0", s16_orb0, timeout_s=30.0),
    ]

    print("\n=== 2. Remaining 4-Slice 108->109 CP-SAT (#1, #105, #106, 45s cap, 10 workers) ===", flush=True)
    res_4s = []
    for oid in (1, 105, 106):
        stab, mb, c32, pts = orbs[oid]
        res_4s.append(test_4slice_lns(oid, stab, mb, c32, pts, timeout_s=45.0))

    with open(os.path.join(WORKDIR, "round2b_cpsat_results.json"), "w") as f:
        json.dump({"case3_f1_cpsat": res_f1, "lns_4slice_45s": res_4s}, f, indent=2)
    print("Saved round2b_cpsat_results.json!", flush=True)


if __name__ == "__main__":
    main()
