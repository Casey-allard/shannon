#!/usr/bin/env python3
"""
Stage 21 Cycle 2 - Strike B2-3 (Tight Certified-Cut CP-SAT on C_5 x C_7^3):
Tests exact optimality of 12,143 (b - d_{23} = 4) on C_5 x C_7^3 AND exact d=18 s15_p0 push
(b=4, d_{23}=0 => 1,643,110,031) using ALL FOUR tiers of 100%-certified cutting planes from Main.lean:
  1. 343 2x2x2 box cliques: sum <= 1
  2. 147 1D C_7-lines per adjacent fiber pair: sum <= 3 (alpha_c7_pow1)
  3. 21  2D 2-bands (K_2 x C_7^2) per adjacent fiber pair: sum <= 10 (alpha_c7_pow2)
  4. 5   3D adjacent-pair bounds: c_h + c_{h+1} <= 33 (alpha_c7_pow3)
  5. Lemma B2-0a (U_1 cap U_4 = empty) + Lemma B2-0c (c_0 + c_1 == 33, c_0 + c_4 >= 29, |U| >= 71)
  6. Exact symmetry break: (0,0,0) in U_0 union U_1 (x[0][0] + x[1][0] == 1, NO mod-7!).
Tests BOTH:
  - Exact b=4, d23=0 (c0=29, c1=4, c4=4, c2+c3=33 -> d=18 = 1,643,110,031, +61,312 over A2-2!)
  - Exact b=5, d23=0 (c0=28, c1=5, c4=5, c2+c3=33 -> d=8 = 12,151, d=18 = 1,645,553,335!)
  - Exact b=6, d23<=1 (c0=27, c1=6, c4=6, c2+c3>=32 -> d=8 = 12,151!)
  - Global W_baseR5 >= 12,144 across ALL b in [5..28] and d04 in [0..4]!
"""
import json, os, time
from itertools import product
from ortools.sat.python import cp_model

N3 = 7**3
COORDS = []
for idx in range(N3):
    x = idx; c = []
    for _ in range(3): c.append(x % 7); x //= 7
    COORDS.append(tuple(c))
COORD_TO_IDX = {c: i for i, c in enumerate(COORDS)}
BOX_DELTAS = list(product((0, 1), repeat=3))
BOX_CLIQUES = [[COORD_TO_IDX[tuple((COORDS[idx][k]+d[k])%7 for k in range(3))] for d in BOX_DELTAS] for idx in range(N3)]

# Precompute 147 1D lines (size 7, max IS = 3) and 21 2D 2-bands (size 98, max IS = 10)
LINES_1D = []
for axis in range(3):
    for a in range(7):
        for b in range(7):
            line = []
            for t in range(7):
                pt = [0, 0, 0]
                pt[axis] = t
                rem = [k for k in range(3) if k != axis]
                pt[rem[0]] = a; pt[rem[1]] = b
                line.append(COORD_TO_IDX[tuple(pt)])
            LINES_1D.append(line)

BANDS_2D = []
for axis in range(3):
    for t in range(7):
        t2 = (t + 1) % 7
        band = [v for v in range(N3) if COORDS[v][axis] in (t, t2)]
        BANDS_2D.append(band)

W_B5  = (359, 341, 8, 8, 26)
W_S15 = (46990439, 41253285, 2504616, 2504616, 8180458)

def verify_c5_c7_3(fibers):
    DELTAS = list(product((-1, 0, 1), repeat=3))
    nbrs = [set(COORD_TO_IDX[tuple((COORDS[idx][k]+d[k])%7 for k in range(3))] for d in DELTAS) for idx in range(N3)]
    for h in range(5):
        fh = fibers[h]
        assert len(fh) == len(set(fh))
        for i in range(len(fh)):
            for j in range(i+1, len(fh)):
                assert fh[j] not in nbrs[fh[i]]
        h2 = (h + 1) % 5
        for u in fh:
            for v in fibers[h2]:
                assert v not in nbrs[u]
    cnts = [len(fibers[h]) for h in range(5)]
    return cnts, sum(W_B5[h]*cnts[h] for h in range(5)), sum(W_S15[h]*cnts[h] for h in range(5))

def solve_case(name, constraints_fn, objective_wts, min_target=None, time_s=60.0):
    t0 = time.time()
    m = cp_model.CpModel()
    x = [[m.NewBoolVar(f"x_{h}_{v}") for v in range(N3)] for h in range(5)]
    c = [sum(x[h]) for h in range(5)]

    # Tier 1: 343 2x2x2 box cliques per adjacent C_5 fiber pair
    for h in range(5):
        h2 = (h + 1) % 5
        for box in BOX_CLIQUES:
            m.Add(sum(x[h][v] + x[h2][v] for v in box) <= 1)
    # Tier 2: 147 1D C_7-lines <= 3 per adjacent pair
    for h in range(5):
        h2 = (h + 1) % 5
        for ln in LINES_1D:
            m.Add(sum(x[h][v] + x[h2][v] for v in ln) <= 3)
    # Tier 3: 21 2D 2-bands <= 10 per adjacent pair
    for h in range(5):
        h2 = (h + 1) % 5
        for bd in BANDS_2D:
            m.Add(sum(x[h][v] + x[h2][v] for v in bd) <= 10)
    # Tier 4: 5 3D adjacent-pair bounds <= 33
    for h in range(5):
        m.Add(c[h] + c[(h + 1) % 5] <= 33)
    # Lemma B2-0a: U_1 cap U_4 = empty (lossless!)
    for v in range(N3):
        m.Add(x[1][v] + x[4][v] <= 1)
    # Exact translation symmetry break: (0,0,0) in U_0 union U_1 (lossless when c_0+c_1 == 33 > 0!)
    m.Add(x[0][0] + x[1][0] == 1)

    constraints_fn(m, x, c)

    obj = sum(objective_wts[h] * c[h] for h in range(5))
    if min_target is not None:
        m.Add(obj >= min_target)
    m.Maximize(obj)

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 16
    solver.parameters.max_time_in_seconds = time_s
    st = solver.Solve(m)
    res = {"name": name, "status": solver.StatusName(st), "sec": round(time.time()-t0, 2),
           "best_bound": int(solver.BestObjectiveBound())}
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        fib = [[v for v in range(N3) if solver.Value(x[h][v]) == 1] for h in range(5)]
        cnts, wb, ws = verify_c5_c7_3(fib)
        res.update({"counts": cnts, "baseR5": wb, "s15": ws})
        print(f"  *** [HIT {name}!] st={res['status']} ({res['sec']}s) counts={cnts} baseR5={wb:,} s15={ws:,} ***", flush=True)
        if wb > 12143 or ws > 1643048719:
            wpath = f"/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wb_c2_c5_c7_d3_pow8_{wb}_pow18_{ws}.json"
            with open(wpath, "w") as f:
                json.dump({"name": name, "h_counts": cnts, "baseR5_lift_size": wb, "s15_lift_size": ws,
                           "vertices": [[h, list(COORDS[v])] for h in range(5) for v in fib[h]]}, f)
            print(f"  *** SAVED NEW D=8 / D=18 WORLD RECORD -> {wpath} ***", flush=True)
    else:
        print(f"  [{name}] st={res['status']} ({res['sec']}s) ub={res['best_bound']}", flush=True)
    return res

def main():
    t0 = time.time()
    results = []

    # Case 1: Exact b=4, d23=0 (c0=29, c1=4, c4=4, c2+c3=33 => d=18 = 1,643,110,031, +61,312 over A2-2!)
    results.append(solve_case(
        "d3_b4_d23_0_pow18_push",
        lambda m, x, c: (m.Add(c[0]==29), m.Add(c[1]==4), m.Add(c[4]==4), m.Add(c[2]+c[3]==33)),
        W_S15, min_target=None, time_s=90.0
    ))
    # Case 2: Exact b=5, d23=0 (c0=28, c1=5, c4=5, c2+c3=33 => d=8 = 12,151!)
    results.append(solve_case(
        "d3_b5_d23_0_pow8_12151",
        lambda m, x, c: (m.Add(c[0]==28), m.Add(c[1]==5), m.Add(c[4]==5), m.Add(c[2]+c[3]==33)),
        W_B5, min_target=None, time_s=90.0
    ))
    # Case 3: Exact b=6, d23<=1 (c0=27, c1=6, c4=6, c2+c3>=32 => d=8 = 12,151!)
    results.append(solve_case(
        "d3_b6_d23le1_pow8_12151",
        lambda m, x, c: (m.Add(c[0]==27), m.Add(c[1]==6), m.Add(c[4]==6), m.Add(c[2]+c[3]>=32)),
        W_B5, min_target=None, time_s=90.0
    ))
    # Case 4: Global W_baseR5 >= 12,144 with ALL certified cuts + Lemma B2-0c!
    results.append(solve_case(
        "d3_global_W_ge_12144",
        lambda m, x, c: (m.Add(c[0]+c[1]==33), m.Add(c[0]+c[4]>=29), m.Add(sum(c)>=71)),
        W_B5, min_target=12144, time_s=180.0
    ))

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wb_c2_b23_c5_c7_3_tight_cpsat.json"
    with open(out_path, "w") as f:
        json.dump({"elapsed_sec": round(time.time()-t0, 2), "results": results}, f, indent=2)
    print(f"\nDONE in {time.time()-t0:.1f}s -> {out_path}", flush=True)

if __name__ == "__main__":
    main()
