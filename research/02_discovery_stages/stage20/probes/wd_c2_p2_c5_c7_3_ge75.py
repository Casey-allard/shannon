"""
Stage 20 Cycle 2 - Wedge D (Track D-C2.1(ii) — alpha(C_7^6) >= 1,125 > 1,109 KILLER!):
Exact Symmetry-Broken Clique-Cut CP-SAT + Slice-LNS CP-SAT on C_5 x C_7^3 (1,715 vertices)!

Current certified-ready record: 74 (Wedge C Cycle 1, witness_c2_c5_c7_d3_std_M74.json).
Breakthrough target:
  alpha(C_5 x C_7^3) >= 75  ==>  IMMEDIATELY certifies alpha(C_7^6) >= ceil(75^2 / 5) = 1,125 > 1,109
  via Stage20C1.lean's ALREADY-PROVED 0-sorry `thmC1_c5_quad_lift`!!
  (And if >= 75 is UNSAT, exact proof of alpha(C_5 x C_7^3) = 74!)

Tight Exact Formulation on C_5 x C_7^3 (1,715 binary vars):
  - All 1,715 16-cliques: (a in {r, r+1} mod 5) x (x_i in {c_i, c_i+1} mod 7) <= 1  [LP <= 107.2]
  - All 5 * 3 * 49 = 735 tube cuts: {r, r+1} x K_2 x K_2 x C_7 <= 3  [LP <= 102.9]
  - All 5 * 3 * 7  = 105 slab cuts: {r, r+1} x K_2 x C_7^2 <= 10  [LP <= 87.5]
  - All 5          = 5   band cuts: {r, r+1} x C_7^3 <= 33        [LP <= 82.5!!]
  - Symmetry breaking: w_0 >= w_1..w_4, w_1 >= w_4, x[0,0,0,0] = 1!
  - Plus Slice-LNS CP-SAT warm-started from M = 74 unfixing 2-3 C_5 slices or 3-4 C_7 slices!
"""
import json
import os
import random
import time
import numpy as np
from ortools.sat.python import cp_model

OUT = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"

def vid(a, x, y, z):
    return ((a * 7 + x) * 7 + y) * 7 + z

def decode_vid(v):
    z = v % 7; v //= 7
    y = v % 7; v //= 7
    x = v % 7; v //= 7
    a = v
    return a, x, y, z

def is_indep_c5_c7_3(pts):
    """Verify standard C_5 x C_7^3 independence (da in {0,1,4} mod 5, dx in {0,1,6} mod 7)."""
    for i in range(len(pts)):
        a1, x1, y1, z1 = pts[i]
        for j in range(i + 1, len(pts)):
            a2, x2, y2, z2 = pts[j]
            if ((a1 - a2) % 5) in (0, 1, 4):
                if ((x1 - x2) % 7) in (0, 1, 6) and ((y1 - y2) % 7) in (0, 1, 6) and ((z1 - z2) % 7) in (0, 1, 6):
                    return False
    return True

def save_witness_c5_c7_3(pts, tag):
    assert is_indep_c5_c7_3(pts), "CONFLICT IN WITNESS!"
    M = len(pts)
    ws = [0] * 5
    for a, x, y, z in pts: ws[a] += 1
    # Best C_5^2 lift across all 10 shifts (2a+c, 3a+c)
    best_lift = 0
    for mul in (2, 3):
        for sh in range(5):
            tot = sum(ws[a] * ws[(mul * a + sh) % 5] for a in range(5))
            if tot > best_lift: best_lift = tot
    wpath = f"{OUT}/witness_wd_c2_c5_c7_d3_std_M{M}_{tag}.json"
    json.dump({
        "graph": "C_5 x C_7^3 (standard adjacency: da in {0,1,4} mod 5, dx_k in {0,1,6} mod 7)",
        "c5_adj": "std_014",
        "size": M,
        "c5_weights": ws,
        "c5_sq_lift_d6": best_lift,
        "points": [[a, [x, y, z]] for a, x, y, z in pts],
    }, open(wpath, "w"), indent=2)
    print(f"  *** SAVED NEW RECORD M={M} (c5_weights={ws}, C_5^2 d=6 lift = {best_lift} > 1,109!!) -> {wpath} ***", flush=True)
    return wpath

def build_base_model(target_min=75, sym_break=True, add_valid_cuts=True, weight_profile=None):
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{v}") for v in range(1715)]

    # 1. Exact 1,715 16-cliques (covers EVERY single edge of C_5 x C_7^3!)
    for a in range(5):
        a2 = (a + 1) % 5
        for i in range(7):
            i2 = (i + 1) % 7
            for j in range(7):
                j2 = (j + 1) % 7
                for k in range(7):
                    k2 = (k + 1) % 7
                    model.Add(
                        x[vid(a,i,j,k)]   + x[vid(a,i,j,k2)]   + x[vid(a,i,j2,k)]   + x[vid(a,i,j2,k2)] +
                        x[vid(a,i2,j,k)]  + x[vid(a,i2,j,k2)]  + x[vid(a,i2,j2,k)]  + x[vid(a,i2,j2,k2)] +
                        x[vid(a2,i,j,k)]  + x[vid(a2,i,j,k2)]  + x[vid(a2,i,j2,k)]  + x[vid(a2,i,j2,k2)] +
                        x[vid(a2,i2,j,k)] + x[vid(a2,i2,j,k2)] + x[vid(a2,i2,j2,k)] + x[vid(a2,i2,j2,k2)]
                        <= 1
                    )

    # 2. Exact valid cuts from alpha(C_7)=3, alpha(C_7^2)=10, alpha(C_7^3)=33!
    if add_valid_cuts:
        # Band cuts: {a, a+1} x C_7^3 <= 33 (5 cuts -> LP <= 82.5!)
        w_slice = []
        for a in range(5):
            s = sum(x[vid(a, i, j, k)] for i in range(7) for j in range(7) for k in range(7))
            w_slice.append(s)
        for a in range(5):
            model.Add(w_slice[a] + w_slice[(a + 1) % 5] <= 33)
        # Slab cuts: {a, a+1} x {c, c+1} x C_7^2 <= 10 (105 cuts!)
        for a in range(5):
            a2 = (a + 1) % 5
            for c in range(7):
                c2 = (c + 1) % 7
                # axis 0
                model.Add(sum(x[vid(aa, ii, j, k)] for aa in (a, a2) for ii in (c, c2) for j in range(7) for k in range(7)) <= 10)
                # axis 1
                model.Add(sum(x[vid(aa, i, jj, k)] for aa in (a, a2) for jj in (c, c2) for i in range(7) for k in range(7)) <= 10)
                # axis 2
                model.Add(sum(x[vid(aa, i, j, kk)] for aa in (a, a2) for kk in (c, c2) for i in range(7) for j in range(7)) <= 10)
        # Tube cuts: {a, a+1} x {c1,c1+1} x {c2,c2+1} x C_7 <= 3 (735 cuts!)
        for a in range(5):
            a2 = (a + 1) % 5
            for c1 in range(7):
                c1b = (c1 + 1) % 7
                for c2 in range(7):
                    c2b = (c2 + 1) % 7
                    model.Add(sum(x[vid(aa, ii, jj, k)] for aa in (a, a2) for ii in (c1, c1b) for jj in (c2, c2b) for k in range(7)) <= 3)
                    model.Add(sum(x[vid(aa, ii, j, kk)] for aa in (a, a2) for ii in (c1, c1b) for kk in (c2, c2b) for j in range(7)) <= 3)
                    model.Add(sum(x[vid(aa, i, jj, kk)] for aa in (a, a2) for jj in (c1, c1b) for kk in (c2, c2b) for i in range(7)) <= 3)
        if sym_break:
            # Break C_5 dihedral symmetry: w_0 is max slice, w_1 >= w_4, AND fix (0, 0, 0, 0) = 1!
            for a in range(1, 5):
                model.Add(w_slice[0] >= w_slice[a])
            model.Add(w_slice[1] >= w_slice[4])
            model.Add(x[vid(0, 0, 0, 0)] == 1)
        if weight_profile is not None:
            for a in range(5):
                model.Add(w_slice[a] == weight_profile[a])

    if target_min is not None:
        model.Add(sum(x) >= target_min)
    return model, x

def run_slice_lns_from_74(n_rounds=60, seed=2026):
    """
    Weapon 1: Warm-started Large Neighborhood Search (Slice-LNS CP-SAT) from Wedge C's M=74!
    Unfix 2 or 3 slices of C_5, or 3-4 slices along a C_7 axis, and solve EXACT CP-SAT!
    """
    print("=== WEAPON 1: Exact Slice-LNS CP-SAT from M = 74 (Hunting M >= 75 -> 1,125 in d=6!) ===", flush=True)
    w74 = json.load(open(f"{OUT}/witness_c2_c5_c7_d3_std_M74.json"))
    cur_pts = [(p[0], p[1][0], p[1][1], p[1][2]) for p in w74["points"]]
    assert len(cur_pts) == 74 and is_indep_c5_c7_3(cur_pts)
    cur_set = set(vid(*p) for p in cur_pts)
    rng = random.Random(seed)
    best_M = 74
    best_pts = list(cur_pts)

    for rnd in range(n_rounds):
        mode = rnd % 3
        if mode == 0:
            # Unfix 3 slices of C_5 (keep 2 non-adjacent OR adjacent slices fixed!)
            fixed_a = set(rng.sample(range(5), 2))
            fixed_v = {v for v in cur_set if decode_vid(v)[0] in fixed_a}
            free_mask = lambda v: decode_vid(v)[0] not in fixed_a
            desc = f"unfix_3_C5(keep={sorted(fixed_a)})"
        elif mode == 1:
            # Unfix 4 slices along a random C_7 axis (keep 3 slices fixed!)
            ax = rng.randrange(3)
            fixed_c = set(rng.sample(range(7), 3))
            fixed_v = {v for v in cur_set if decode_vid(v)[1 + ax] in fixed_c}
            free_mask = lambda v: decode_vid(v)[1 + ax] not in fixed_c
            desc = f"unfix_4_ax{ax}(keep={sorted(fixed_c)})"
        else:
            # Random drop of 45% of vertices (fix 55% of current 74 vertices!)
            fixed_v = set(rng.sample(sorted(cur_set), 40))
            free_mask = lambda v: v not in fixed_v
            desc = "unfix_34_random"

        # Build reduced CP-SAT strictly on free vertices not blocked by fixed_v!
        blocked = set()
        for fv in fixed_v:
            a, i, j, k = decode_vid(fv)
            for da in (-1, 0, 1):
                aa = (a + da) % 5
                for di in (-1, 0, 1):
                    ii = (i + di) % 7
                    for dj in (-1, 0, 1):
                        jj = (j + dj) % 7
                        for dk in (-1, 0, 1):
                            blocked.add(vid(aa, ii, jj, (k + dk) % 7))
        free_vs = [v for v in range(1715) if free_mask(v) and v not in blocked]
        if len(free_vs) == 0: continue
        fpos = {v: idx for idx, v in enumerate(free_vs)}

        model = cp_model.CpModel()
        xf = [model.NewBoolVar(f"f_{idx}") for idx in range(len(free_vs))]
        # Add 16-clique cuts restricted to free_vs!
        for a in range(5):
            a2 = (a + 1) % 5
            for i in range(7):
                i2 = (i + 1) % 7
                for j in range(7):
                    j2 = (j + 1) % 7
                    for k in range(7):
                        k2 = (k + 1) % 7
                        clq = []
                        for aa in (a, a2):
                            for ii in (i, i2):
                                for jj in (j, j2):
                                    for kk in (k, k2):
                                        idx = fpos.get(vid(aa, ii, jj, kk), -1)
                                        if idx >= 0: clq.append(idx)
                        if len(clq) >= 2:
                            model.Add(sum(xf[u] for u in clq) <= 1)
        # Hint current active free vertices!
        for idx, v in enumerate(free_vs):
            if v in cur_set: model.AddHint(xf[idx], 1)
            else: model.AddHint(xf[idx], 0)

        # Objective: maximize |free| + tiny random tie-break to walk across the M=74 plateau!
        w_rand = [1000 + rng.randint(0, 3) for _ in range(len(free_vs))]
        model.Maximize(sum(w_rand[idx] * xf[idx] for idx in range(len(free_vs))))
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 6.0
        solver.parameters.num_search_workers = 8
        st = solver.Solve(model)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            new_free = [free_vs[idx] for idx in range(len(free_vs)) if solver.Value(xf[idx]) == 1]
            new_set = fixed_v | set(new_free)
            new_M = len(new_set)
            if new_M >= len(cur_set):
                cur_set = new_set
                cur_pts = [decode_vid(v) for v in sorted(cur_set)]
            if new_M > best_M:
                best_M = new_M
                best_pts = list(cur_pts)
                save_witness_c5_c7_3(best_pts, f"lns_r{rnd}")
                return best_M, best_pts
            if rnd % 10 == 0 or new_M > 74:
                print(f"  LNS rnd {rnd:2d} ({desc:22s}, free={len(free_vs):3d}): M={new_M} ({solver.StatusName(st)})", flush=True)
    print(f"  Slice-LNS finished {n_rounds} rounds: best M = {best_M}", flush=True)
    return best_M, best_pts

def run_global_exact_cpsat(time_limit=180.0):
    """
    Weapon 2: Full global symmetry-broken clique+tube+slab+band-cut CP-SAT for M >= 75!
    Tests BOTH unconstrained M >= 75 AND exact balanced profile [15,15,15,15,15]!
    """
    print("\n=== WEAPON 2: Global Exact Symmetry-Broken Clique+Tube+Slab+Band CP-SAT (C_5 x C_7^3 >= 75) ===", flush=True)
    # First check [15, 15, 15, 15, 15] (clean balanced 75, 45s cap)
    for tag, prof, tlim in [
        ("balanced_15x5", [15, 15, 15, 15, 15], 60.0),
        ("global_ge75",   None,                 time_limit),
    ]:
        t0 = time.time()
        model, x = build_base_model(target_min=75, sym_break=(prof is None), add_valid_cuts=True, weight_profile=prof)
        if prof is not None:
            model.Add(x[vid(0, 0, 0, 0)] == 1)
        # Hint M=74 on global solve to help primal heuristics!
        if prof is None:
            w74 = json.load(open(f"{OUT}/witness_c2_c5_c7_d3_std_M74.json"))
            # Rotate so max slice (16 at a=4) is slice 0!
            s74 = set(vid((p[0] - 4) % 5, p[1][0], p[1][1], p[1][2]) for p in w74["points"])
            for v in range(1715): model.AddHint(x[v], 1 if v in s74 else 0)
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = tlim
        solver.parameters.num_search_workers = 8
        st = solver.Solve(model)
        sname = solver.StatusName(st)
        dt = time.time() - t0
        print(f"  [{tag}] status={sname} in {dt:.1f}s!", flush=True)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            pts = [decode_vid(v) for v in range(1715) if solver.Value(x[v]) == 1]
            save_witness_c5_c7_3(pts, tag)
            return len(pts), pts
        elif st == cp_model.INFEASIBLE:
            print(f"  *** PROVEN INFEASIBLE ({tag}) in {dt:.1f}s!! ***", flush=True)
            if prof is None:
                return 74, None
    return 74, None

if __name__ == "__main__":
    m1, pts1 = run_slice_lns_from_74(n_rounds=60, seed=2026)
    if m1 < 75:
        run_global_exact_cpsat(time_limit=180.0)
