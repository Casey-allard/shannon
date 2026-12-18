#!/usr/bin/env python3
"""Stage 21 Cycle 1 — Wedge B Strike 2B-1 (Direct Exact CP-SAT + CaDiCaL195):
Exact decision of alpha(C_5 ⊠ (C_7^c)^3) in {19, 20}!
Theorem (proved in #420): Since alpha((C_7^c)^3) = 8, every 20-vertex IS in C_5 ⊠ (C_7^c)^3
MUST have exact slice counts c_0 = c_1 = c_2 = c_3 = c_4 = 4 (every adjacent union is an 8-IS).
We exploit full Aut(C_5 ⊠ (C_7^c)^3) symmetry:
  - WLOG (0, (0,0,0)) in U_0.
  - Furthermore, on U_0 u U_1 (an 8-IS in (C_7^c)^3), every 2-plane K_3 x (C_7^c)^2 has <= 4,
    every 1-tube K_3 x K_3 x C_7^c has <= 2, and every K_3^3 has <= 1!
  - Even better: EVERY K_3(C_7^c) slice in C_5 ⊠ (C_7^c)^3 is C_5 ⊠ K_3 ⊠ (C_7^c)^2, which has
    EXACT alpha = alpha(C_5 ⊠ (C_7^c)^2) = 9 (certified in Stage20Records.lean)!!
  - AND every K_3 x K_3 tube in C_5 ⊠ (C_7^c)^3 is C_5 ⊠ K_3^2 ⊠ C_7^c, which has
    EXACT alpha = alpha(C_5 ⊠ C_7^c) = 4 (certified in Stage20Records.lean)!!
Look at the power of those C_5 x K_3 cuts:
  Sum over 7 cyclic K_3's along axis j: 3 * 20 = 60 <= 7 * 9 = 63 (slack ONLY 3 across all 7 K_3-slabs!!).
  Sum over 49 K_3 x K_3 tubes: 9 * 20 = 180 <= 49 * 4 = 196!
"""
import json, os, sys, time
from ortools.sat.python import cp_model

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle1"
os.makedirs(OUT_DIR, exist_ok=True)

def c7c_compat(a, b):
    return ((a - b) % 7) in (0, 2, 3, 4, 5)

def verify_c5_c7c3(verts):
    for i in range(len(verts)):
        p = verts[i]
        for j in range(i + 1, len(verts)):
            q = verts[j]
            assert p != q, "duplicate"
            c5_c = ((p[0] - q[0]) % 5) in (0, 1, 4)
            g_c = all(c7c_compat(p[d], q[d]) for d in (1, 2, 3))
            assert not (c5_c and g_c), f"CONFLICT {p} vs {q}"
    return True

def solve_c5_c7c3_20(tlim=300.0):
    t_start = time.time()
    m = cp_model.CpModel()
    x = [[[[m.NewBoolVar(f"x_{k}_{a}_{b}_{c}") for c in range(7)] for b in range(7)] for a in range(7)] for k in range(5)]

    # Symmetry breaking 1: WLOG (0, 0, 0, 0) in U_0!
    m.Add(x[0][0][0][0] == 1)

    # Exact slice counts: M=20 <=> c_k = 4 for all k=0..4 (since alpha((C_7^c)^3)=8)!
    for k in range(5):
        m.Add(sum(x[k][a][b][c] for a in range(7) for b in range(7) for c in range(7)) == 4)

    tris = [(a, (a + 2) % 7, (a + 4) % 7) for a in range(7)]

    # 1. All 5 * 343 = 1,715 exact 54-cliques (K_2(C_5) ⊠ K_3^3) — covers EVERY edge!
    for k in range(5):
        k2 = (k + 1) % 5
        for t0 in tris:
            for t1 in tris:
                for t2 in tris:
                    m.Add(sum(x[kk][a][b][c] for kk in (k, k2) for a in t0 for b in t1 for c in t2) <= 1)

    # 2. Certified C_5 x K_3-slab cuts: alpha(C_5 ⊠ (C_7^c)^2) = 9 (21 cuts, slack ONLY 3 per axis!)
    slab_vars = [[], [], []]
    for a0, t0 in enumerate(tris):
        s0 = m.NewIntVar(0, 9, f"s0_{a0}")
        m.Add(s0 == sum(x[k][a][b][c] for k in range(5) for a in t0 for b in range(7) for c in range(7)))
        slab_vars[0].append(s0)
        s1 = m.NewIntVar(0, 9, f"s1_{a0}")
        m.Add(s1 == sum(x[k][a][b][c] for k in range(5) for a in range(7) for b in t0 for c in range(7)))
        slab_vars[1].append(s1)
        s2 = m.NewIntVar(0, 9, f"s2_{a0}")
        m.Add(s2 == sum(x[k][a][b][c] for k in range(5) for a in range(7) for b in range(7) for c in t0))
        slab_vars[2].append(s2)

    # 3. Certified C_5 x K_3^2-tube cuts: alpha(C_5 ⊠ C_7^c) = 4 (147 cuts!)
    for t0 in tris:
        for t1 in tris:
            m.Add(sum(x[k][a][b][c] for k in range(5) for a in t0 for b in t1 for c in range(7)) <= 4)
            m.Add(sum(x[k][a][b][c] for k in range(5) for a in t0 for b in range(7) for c in t1) <= 4)
            m.Add(sum(x[k][a][b][c] for k in range(5) for a in range(7) for b in t0 for c in t1) <= 4)

    # 4. Certified K_2(C_5) x K_3-slab cuts: alpha((C_7^c)^2) = 4 (105 cuts!)
    for k in range(5):
        k2 = (k + 1) % 5
        for t0 in tris:
            m.Add(sum(x[kk][a][b][c] for kk in (k, k2) for a in t0 for b in range(7) for c in range(7)) <= 4)
            m.Add(sum(x[kk][a][b][c] for kk in (k, k2) for a in range(7) for b in t0 for c in range(7)) <= 4)
            m.Add(sum(x[kk][a][b][c] for kk in (k, k2) for a in range(7) for b in range(7) for c in t0) <= 4)

    # 5. Certified K_2(C_5) x K_3^2-tube cuts: alpha(C_7^c) = 2 (735 cuts!)
    for k in range(5):
        k2 = (k + 1) % 5
        for t0 in tris:
            for t1 in tris:
                m.Add(sum(x[kk][a][b][c] for kk in (k, k2) for a in t0 for b in t1 for c in range(7)) <= 2)
                m.Add(sum(x[kk][a][b][c] for kk in (k, k2) for a in t0 for b in range(7) for c in t1) <= 2)
                m.Add(sum(x[kk][a][b][c] for kk in (k, k2) for a in range(7) for b in t0 for c in t1) <= 2)

    # 6. Coordinate symmetry breaking on the 3 axes + sign flips of (0,0,0)!
    # Since (0,0,0) is fixed in U_0, the stabilizer of (0, (0,0,0)) in Aut(C_5 ⊠ (C_7^c)^3) has:
    # - Reflection of C_5: swap k=1 <-> k=4, k=2 <-> k=3
    # - Permutations S_3 of the 3 axes (0, 1, 2)
    # - Sign flips {-1, +1}^3 on each axis: a -> -a mod 7!
    # Break sign flips on each axis using count of slice-0+1+2+3+4 in {1,2,3} vs {6,5,4}:
    # Actually simplest valid sym-break on axis j: total weight on coord_j == 1 >= coord_j == 6!
    w1 = [sum(x[k][1][b][c] for k in range(5) for b in range(7) for c in range(7)),
          sum(x[k][a][1][c] for k in range(5) for a in range(7) for c in range(7)),
          sum(x[k][a][b][1] for k in range(5) for a in range(7) for b in range(7))]
    w6 = [sum(x[k][6][b][c] for k in range(5) for b in range(7) for c in range(7)),
          sum(x[k][a][6][c] for k in range(5) for a in range(7) for c in range(7)),
          sum(x[k][a][b][6] for k in range(5) for a in range(7) for b in range(7))]
    for j in range(3):
        m.Add(w1[j] >= w6[j])
    # Break S_3 axis permutations using total count on coord_j == 0:
    z0 = [sum(x[k][0][b][c] for k in range(5) for b in range(7) for c in range(7)),
          sum(x[k][a][0][c] for k in range(5) for a in range(7) for c in range(7)),
          sum(x[k][a][b][0] for k in range(5) for a in range(7) for b in range(7))]
    m.Add(z0[0] >= z0[1])
    m.Add(z0[1] >= z0[2])

    print(f"[C_5 ⊠ (C_7^c)^3 M=20] Model built in {time.time()-t_start:.2f}s (1715 54-cliques, 21 C5-slabs<=9, 147 C5-tubes<=4, 105 K2-slabs<=4, 735 K2-tubes<=2). Solving...", flush=True)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = tlim
    s.parameters.num_search_workers = 16
    s.parameters.log_search_progress = False
    t1 = time.time()
    st = s.Solve(m)
    el = time.time() - t1
    sname = s.StatusName(st)
    print(f"[C_5 ⊠ (C_7^c)^3 M=20] Status={sname} in {el:.2f}s (branches={s.NumBranches()}, conflicts={s.NumConflicts()})", flush=True)

    res = {
        "graph": "C_5 ⊠ (C_7^c)^3",
        "target_M": 20,
        "status": sname,
        "elapsed_sec": round(el, 3),
        "branches": s.NumBranches(),
        "conflicts": s.NumConflicts(),
    }
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        verts = [[k, a, b, c] for k in range(5) for a in range(7) for b in range(7) for c in range(7) if s.Value(x[k][a][b][c]) == 1]
        verify_c5_c7c3(verts)
        assert len(verts) == 20
        res["alpha"] = 20
        res["vertices"] = verts
        print("!!! BREAKTHROUGH: alpha(C_5 ⊠ (C_7^c)^3) = 20 VERIFIED 0 CONFLICTS -> alpha((C_7^c)^6) >= 80 -> Theta(C_7^c) >= 2.0758 !!!", flush=True)
        with open(f"{OUT_DIR}/witness_wb_c1_c5_c7c3_M20.json", "w") as f:
            json.dump({"M": 20, "c5_adj": "std_014", "vertices": verts}, f, indent=2)
    elif st == cp_model.INFEASIBLE:
        res["alpha"] = 19
        print("!!! EXACT RESULT: alpha(C_5 ⊠ (C_7^c)^3) = 19 PROVED EXACTLY (M=20 INFEASIBLE) !!!", flush=True)

    with open(f"{OUT_DIR}/wb_c1_s2b_c5_c7c3_exact.json", "w") as f:
        json.dump(res, f, indent=2)

if __name__ == "__main__":
    solve_c5_c7c3_20(tlim=300.0)
