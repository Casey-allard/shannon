#!/usr/bin/env python3
"""
Exact 4-slice (57% melted) & 5-slice (71% melted, only 1 band kept!) CP-SAT LNS (N >= 109)
across extreme/diverse 108-orbits (|Stab|=2, max_band=31, cnt32=2, (14,18)),
with exact 16-box AddAtMostOne, 2-slice bands <= 33, 2x2 slabs <= 10, and k=3 tubes <= 3!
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


def solve_cpsat_lns(oid, stab, mb, c32, pts, melt_slices, timeout_s=20.0):
    melt_set = set(melt_slices)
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
    s.parameters.num_search_workers = 8
    s.parameters.max_time_in_seconds = timeout_s
    t0 = time.perf_counter()
    st = s.Solve(m)
    dt = time.perf_counter() - t0
    st_name = s.StatusName(st)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        chosen = [v for v in free if s.Value(x[v]) == 1]
        full_pts = sorted(keep + chosen)
        # Standalone pairwise check!
        for i in range(len(full_pts)):
            for j in range(i + 1, len(full_pts)):
                assert full_pts[j] not in NBR4[full_pts[i]]
        with open(os.path.join(WORKDIR, f"witness_cpsat_109_o{oid}.txt"), "w") as fw:
            for v in full_pts:
                fw.write(f"{v}\n")
        print(f"  !!! FOUND N={len(full_pts)} WITNESS on oid={oid} melt={melt_slices} !!!", flush=True)

    return {
        "oid": oid, "stab": stab, "mb": mb, "c32": c32,
        "melt": list(melt_slices), "keep": len(keep), "free": len(free),
        "need": need, "status": st_name, "sec": round(dt, 3),
        "conflicts": int(s.NumConflicts()), "branches": int(s.NumBranches()),
    }


def main():
    orbs_108 = []
    with open(os.path.join(WORKDIR, "atlas_108_orbits.txt")) as f:
        for line in f:
            parts = [int(x) for x in line.strip().split()]
            orbs_108.append((parts[0], parts[1], parts[2], parts[3], parts[4:]))

    picks = []
    picks.extend([x for x in orbs_108 if x[1] == 2][:2])
    picks.extend([x for x in orbs_108 if x[2] == 31][:2])
    picks.extend([x for x in orbs_108 if x[3] == 2][:2])

    results = []
    print("=== 4-Slice (57% melted) & 5-Slice (71% melted) CP-SAT LNS (N >= 109) ===", flush=True)
    for oid, stab, mb, c32, pts in picks:
        r4 = solve_cpsat_lns(oid, stab, mb, c32, pts, (0, 1, 2, 3), timeout_s=20.0)
        print(f"  4-slice o={oid:5d} (st={stab},mb={mb},c32={c32}) keep={r4['keep']} free={r4['free']} need={r4['need']}: {r4['status']:10s} ({r4['sec']:5.2f}s) conf={r4['conflicts']} br={r4['branches']}", flush=True)
        results.append(r4)
        if r4["status"] in ("OPTIMAL", "FEASIBLE"):
            break

    # Test 5-slice (71% melted -> keep only 2 slices!) on the first 3 picks
    for oid, stab, mb, c32, pts in picks[:3]:
        r5 = solve_cpsat_lns(oid, stab, mb, c32, pts, (0, 1, 2, 3, 4), timeout_s=20.0)
        print(f"  5-slice o={oid:5d} (st={stab},mb={mb},c32={c32}) keep={r5['keep']} free={r5['free']} need={r5['need']}: {r5['status']:10s} ({r5['sec']:5.2f}s) conf={r5['conflicts']} br={r5['branches']}", flush=True)
        results.append(r5)
        if r5["status"] in ("OPTIMAL", "FEASIBLE"):
            break

    with open(os.path.join(WORKDIR, "lns_4_5slice_cpsat.json"), "w") as f:
        json.dump(results, f, indent=2)
    print("Saved lns_4_5slice_cpsat.json!", flush=True)


if __name__ == "__main__":
    main()
