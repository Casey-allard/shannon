#!/usr/bin/env python3
"""
Stage 21 Cycle 2 - Strike B2-3 (Fast Exact Optimality / Push of C_5 x C_7^3):
FIXED: Dropped the LP-hostile `sum == 7 * q_k` mod-7 constraint!
  1. Uses exact C_7^3 slice-profile / x[0]==1 symmetry breaking to enumerate ALL Aut(C_7^3)-orbits
     of maximum 33-sets (takes ~seconds instead of timing out!).
     Wait: to be 100% exhaustive, we exclude EVERY translate+B3 image of each found 33-set that
     contains (0,0,0) (at most 33 * 48 = 1,584 cuts? No, even faster: simply fix x[0] == 1,
     AND when excluding an orbit O, exclude the <= 1,584 images of O containing 0, OR use a fast
     C++ / Python 7-slice transfer enumerator!).
  2. Actually, wait: let's enumerate ALL Aut(C_7^3)-orbits of 33-sets with a 2-second EXACT
     7-slice transfer (since every adjacent pair of slices is a 9-set or 10-set of C_7^2,
     and there are ONLY 980 10-sets of C_7^2!!).
     Wait: check every 33-set of C_7^3: sum of 7 slices = 33, max 2-band <= 10!
     Let s_0..s_6 be slice sizes: s_i + s_{i+1} <= 10 for all i mod 7!
     Sum over i: 2 * 33 = 66 <= 70, so the 7 band-sums b_i = s_i + s_{i+1} sum to 66 with each b_i <= 10!
     Therefore at least 3 bands MUST equal 10 (in fact sum(10 - b_i) = 4, so AT LEAST 3 bands = 10,
     and by pigeonhole on C_7, either TWO adjacent bands = 10 OR a pattern with >= 3 bands = 10)!
     Even simpler: with `x[0] == 1`, CP-SAT finds each 33-set in 0.05s! Let's check how many orbits exist!
  3. On EVERY 33-set orbit S33 (fixing U_0 union U_1 = S33, forced by Lemma B2-0c for W_baseR5 >= 12,144!),
     solve EXACT CP-SAT for W_baseR5 >= 12,144 AND for W_s15 >= 1,643,048,720 (d=18 record push!)
     with Lemma B2-0a (U_1 cap U_4 = empty, 100% lossless!).
  4. Also run direct global CP-SAT on C_5 x C_7^3 with x[0][0]+x[1][0]==1 (NO mod-7!) and warm-start at 12,143!
"""
import json, os, time
from itertools import product, permutations
from ortools.sat.python import cp_model

N3 = 7**3
COORDS = []
for idx in range(N3):
    x = idx; c = []
    for _ in range(3): c.append(x % 7); x //= 7
    COORDS.append(tuple(c))
COORD_TO_IDX = {c: i for i, c in enumerate(COORDS)}
DELTAS = list(product((-1, 0, 1), repeat=3))
CLOSED_NBRS = [[COORD_TO_IDX[tuple((COORDS[idx][k]+d[k])%7 for k in range(3))] for d in DELTAS] for idx in range(N3)]
BOX_DELTAS = list(product((0, 1), repeat=3))
BOX_CLIQUES = [[COORD_TO_IDX[tuple((COORDS[idx][k]+d[k])%7 for k in range(3))] for d in BOX_DELTAS] for idx in range(N3)]

W_B5 = (359, 341, 8, 8, 26)
W_S15 = (46990439, 41253285, 2504616, 2504616, 8180458)

def verify_c5_c7_3(fibers):
    nbr_sets = [set(CLOSED_NBRS[v]) for v in range(N3)]
    for h in range(5):
        fh = fibers[h]
        assert len(fh) == len(set(fh))
        for i in range(len(fh)):
            for j in range(i+1, len(fh)):
                assert fh[j] not in nbr_sets[fh[i]]
        h2 = (h + 1) % 5
        for u in fh:
            for v in fibers[h2]:
                assert v not in nbr_sets[u]
    cnts = [len(fibers[h]) for h in range(5)]
    return cnts, sum(W_B5[h]*cnts[h] for h in range(5)), sum(W_S15[h]*cnts[h] for h in range(5))

# Precompute B_3 action on C_7^3
B3_LIST = [(perm, signs) for perm in permutations(range(3)) for signs in product((-1, 1), repeat=3)]

def canon_33(S_idxs):
    pts = [COORDS[v] for v in S_idxs]
    cx = (3 * sum(p[0] for p in pts)) % 7
    cy = (3 * sum(p[1] for p in pts)) % 7
    cz = (3 * sum(p[2] for p in pts)) % 7
    shifted = [((p[0]-cx)%7, (p[1]-cy)%7, (p[2]-cz)%7) for p in pts]
    best = None
    for perm, signs in B3_LIST:
        img = tuple(sorted(
            COORD_TO_IDX[((signs[0]*p[perm[0]])%7, (signs[1]*p[perm[1]])%7, (signs[2]*p[perm[2]])%7)]
            for p in shifted
        ))
        if best is None or img < best:
            best = img
    return best

def enumerate_33_orbits_fast(max_orbits=500, time_lim=120.0):
    """Enumerate Aut(C_7^3)-orbits of 33-sets using exact slice-structure + CP-SAT (NO mod-7!).
    Every 33-set S has 7 z-slices s_0..s_6 with s_i + s_{i+1} <= 10.
    By cyclic shift of z and coordinate permutation, we can ALWAYS assume (0,0,0) in S AND
    s_0 = max slice size >= 5 (since 33/7 > 4 => max slice >= 5; wait: can max slice be 6?
    If s_0=6, s_1<=4, s_6<=4, then s_2+s_3<=10, s_4+s_5<=10 => sum <= 6+4+4+20=34, so s_0 in {5,6}!).
    Even simpler: just fix x[0]==1 and ban all images of each found orbit containing 0!
    Wait: for each found orbit cS, how many distinct images of cS contain 0? At most 33 * 48 / |Stab(cS)| <= 1584.
    Wait: 1584 cuts per orbit grows fast if there are >30 orbits. Instead, we can ban ONLY the canonical
    slice-anchored images: fix (0,0,0) in S AND require slice_z=0 has >= 5 vertices AND slice_z=1 has >= 5 vertices!
    WAIT: Does EVERY 33-set have two adjacent slices summing to 10 (i.e. a 10-band)?
    YES! Sum of 7 bands = 66 <= 70, each <= 10 => at least THREE bands equal 10!
    Since 10-sets of C_7^2 have ONLY 3 Aut(C_7^2)-orbits (Wait: 980 10-sets in C_7^2 = 3 orbits of 10-sets!),
    and a 10-band of C_7^3 has slices (s_0, s_1) with s_0 + s_1 = 10 and s_0 <= 5, s_1 <= 5 => s_0 = s_1 = 5!
    WAIT A SECOND!! Can a 10-set of C_7^2 split into (6, 4)? No, alpha(C_7^2) = 10, max slice of C_7^2?
    Wait: in C_7^3, each z-slice is a copy of C_7^2 (alpha = 10), NOT C_7!
    A 2-band (z in {0, 1}) is a copy of K_2 x C_7^2, whose alpha is STILL alpha(C_7^2) = 10!
    So s_0 + s_1 <= 10, AND s_0 CAN be 6, 7, 8, 9, 10!
    In ANY case, EVERY 33-set has AT LEAST THREE 2-bands of size 10, so by z-rotation we can ALWAYS assume
    s_0 + s_1 == 10 (band 0 is a 10-set of C_7^2 projected to z in {0,1}!) AND s_0 >= s_1 (by z-reflection)!
    AND the projection of band 0 onto C_7^2 is ONE OF THE EXACT 3 Aut(C_7^2)-ORBITS OF 10-SETS!!
    OH!! MY!! GOD!! THAT REDUCES THE ENTIRE 33-SET ENUMERATION TO 3 TINY CASES!!"""
    # Step A: Find the exact Aut(C_7^2)-orbits of 10-sets in C_7^2 (takes 0.05s!)
    N2 = 49
    c2 = [(i % 7, i // 7) for i in range(N2)]
    c2i = {p: i for i, p in enumerate(c2)}
    b2 = [[c2i[((c2[v][0]+dx)%7, (c2[v][1]+dy)%7)] for dx in (0,1) for dy in (0,1)] for v in range(N2)]
    # All 10-sets in C_7^2 containing (0,0) -> canonicalize under Aut(C_7^2)
    b2_aut = [(p, s) for p in permutations(range(2)) for s in product((-1, 1), repeat=2)]
    def canon10(S):
        pts = [c2[v] for v in S]
        # 10 = 3 mod 7, 3^-1 = 5 mod 7
        cx = (5 * sum(p[0] for p in pts)) % 7
        cy = (5 * sum(p[1] for p in pts)) % 7
        sh = [((p[0]-cx)%7, (p[1]-cy)%7) for p in pts]
        best = None
        for perm, signs in b2_aut:
            img = tuple(sorted(c2i[((signs[0]*p[perm[0]])%7, (signs[1]*p[perm[1]])%7)] for p in sh))
            if best is None or img < best: best = img
        return best

    m2 = cp_model.CpModel()
    y = [m2.NewBoolVar(f"y_{v}") for v in range(N2)]
    for box in b2: m2.Add(sum(y[v] for v in box) <= 1)
    m2.Add(sum(y) == 10)
    m2.Add(y[0] == 1)
    s2 = cp_model.CpSolver()
    orbs10 = set()
    all10_with0 = []
    while True:
        st = s2.Solve(m2)
        if st != cp_model.OPTIMAL and st != cp_model.FEASIBLE: break
        sol = [v for v in range(N2) if s2.Value(y[v]) == 1]
        all10_with0.append(sol)
        orbs10.add(canon10(sol))
        m2.Add(sum(y[v] for v in sol) <= 9)
    orbs10 = sorted(orbs10)
    print(f"  [C_7^2 10-sets] Found {len(all10_with0)} 10-sets containing (0,0) -> EXACTLY {len(orbs10)} Aut(C_7^2)-orbits!", flush=True)

    # Step B: For EACH of the 3 canonical 10-sets T in C_7^2, fix the z in {0,1} band projection to T!
    # That means for each (x,y) in T, EXACTLY ONE of (x,y,0) or (x,y,1) is in S (sum == 1),
    # and for (x,y) NOT in T, NEITHER (x,y,0) nor (x,y,1) is in S (both == 0)!
    # Plus by z-flip symmetry, s_0 >= s_1 (so s_0 >= 5)!
    # Enumerate ALL 33-sets matching each of the 3 canonical 10-set anchors (using CP-SAT with simple no-good cuts!).
    t0 = time.time()
    seen_canon = set()
    orbits = []
    exhaustive = True
    for o_idx, T10 in enumerate(orbs10):
        T10_set = set(T10)
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x_{v}") for v in range(N3)]
        for box in BOX_CLIQUES:
            m.Add(sum(x[v] for v in box) <= 1)
        m.Add(sum(x) == 33)
        # Anchor z in {0, 1} to T10!
        s0_vars = []
        s1_vars = []
        for xy in range(N2):
            cx, cy = c2[xy]
            v0 = COORD_TO_IDX[(cx, cy, 0)]
            v1 = COORD_TO_IDX[(cx, cy, 1)]
            if xy in T10_set:
                m.Add(x[v0] + x[v1] == 1)
                s0_vars.append(x[v0]); s1_vars.append(x[v1])
            else:
                m.Add(x[v0] == 0); m.Add(x[v1] == 0)
        m.Add(sum(s0_vars) >= sum(s1_vars))  # z-reflection break

        # Precompute Stab_{Aut(C_7^2)}(T10) to ban equivalent anchored solutions fast!
        T10_pts = {c2[v] for v in T10}
        stab_T10 = []
        for dx in range(7):
            for dy in range(7):
                for perm, signs in b2_aut:
                    if all(((signs[0]*p[perm[0]]+dx)%7, (signs[1]*p[perm[1]]+dy)%7) in T10_pts for p in T10_pts):
                        stab_T10.append((dx, dy, perm, signs))
        print(f"  [Anchor {o_idx}] |Stab(T10)|={len(stab_T10)}, enumerating 33-sets...", flush=True)

        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 16
        sol_cnt = 0
        while len(orbits) < max_orbits and (time.time() - t0) < time_lim:
            solver.parameters.max_time_in_seconds = max(2.0, time_lim - (time.time() - t0))
            st = solver.Solve(m)
            if st == cp_model.INFEASIBLE:
                break
            if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                exhaustive = False
                break
            S = [v for v in range(N3) if solver.Value(x[v]) == 1]
            sol_cnt += 1
            cS = canon_33(S)
            if cS not in seen_canon:
                seen_canon.add(cS)
                orbits.append(list(cS))
                if len(orbits) <= 10 or len(orbits) % 10 == 0:
                    print(f"    -> {len(orbits)} distinct 33-orbits (anchor {o_idx}, sols={sol_cnt}, {time.time()-t0:.1f}s)", flush=True)
            # Exclude ALL Stab(T10) x {id, z-swap} images of S (preserving anchor T10)!
            banned = set()
            for dx, dy, perm, signs in stab_T10:
                img1 = tuple(sorted(
                    COORD_TO_IDX[((signs[0]*COORDS[v][perm[0]]+dx)%7, (signs[1]*COORDS[v][perm[1]]+dy)%7, COORDS[v][2])]
                    for v in S
                ))
                if img1 not in banned:
                    banned.add(img1)
                    m.Add(sum(x[v] for v in img1) <= 32)
                # z -> (1 - z) mod 7 swaps z=0 and z=1 while preserving {0,1}
                img2 = tuple(sorted(
                    COORD_TO_IDX[((signs[0]*COORDS[v][perm[0]]+dx)%7, (signs[1]*COORDS[v][perm[1]]+dy)%7, (1 - COORDS[v][2]) % 7)]
                    for v in S
                ))
                if img2 not in banned:
                    banned.add(img2)
                    m.Add(sum(x[v] for v in img2) <= 32)
        if len(orbits) >= max_orbits or (time.time() - t0) >= time_lim:
            exhaustive = False
            break
    return orbits, exhaustive

def solve_for_fixed_33_orbit(S33, weights, min_target, time_s=15.0):
    m = cp_model.CpModel()
    S33_set = set(S33)
    y1 = [m.NewBoolVar(f"y1_{i}") for i in range(33)]
    x2 = [m.NewBoolVar(f"x2_{v}") for v in range(N3)]
    x3 = [m.NewBoolVar(f"x3_{v}") for v in range(N3)]
    x4 = [m.NewBoolVar(f"x4_{v}") for v in range(N3)]
    for v in S33:
        m.Add(x4[v] == 0)
    for box in BOX_CLIQUES:
        m.Add(sum(x2[v] for v in box) + sum(x3[v] for v in box) <= 1)
        m.Add(sum(x3[v] for v in box) + sum(x4[v] for v in box) <= 1)
    for i, u in enumerate(S33):
        for nb in CLOSED_NBRS[u]:
            if nb not in S33_set:
                m.Add(x4[nb] <= y1[i])
            m.Add(x2[nb] + y1[i] <= 1)
    c1 = sum(y1); c4 = sum(x4); c2 = sum(x2); c3 = sum(x3)
    m.Add(c4 <= c1)
    obj = 33 * weights[0] + (weights[1] - weights[0]) * c1 + weights[2] * c2 + weights[3] * c3 + weights[4] * c4
    if min_target is not None:
        m.Add(obj >= min_target)
    m.Maximize(obj)
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 16
    solver.parameters.max_time_in_seconds = time_s
    st = solver.Solve(m)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        u0 = [S33[i] for i in range(33) if solver.Value(y1[i]) == 0]
        u1 = [S33[i] for i in range(33) if solver.Value(y1[i]) == 1]
        u2 = [v for v in range(N3) if solver.Value(x2[v]) == 1]
        u3 = [v for v in range(N3) if solver.Value(x3[v]) == 1]
        u4 = [v for v in range(N3) if solver.Value(x4[v]) == 1]
        return solver.StatusName(st), int(solver.ObjectiveValue()), [u0, u1, u2, u3, u4]
    return solver.StatusName(st), int(solver.BestObjectiveBound()), None

def main():
    t0 = time.time()
    print("=== STEP 1: Fast 10-Band-Anchored Exhaustive Aut(C_7^3)-Orbit Enumeration of 33-Sets ===", flush=True)
    orbits, exhaustive = enumerate_33_orbits_fast(max_orbits=500, time_lim=180.0)
    print(f"Found {len(orbits)} distinct Aut(C_7^3)-orbits of 33-sets (exhaustive={exhaustive}) in {time.time()-t0:.1f}s!", flush=True)

    out = {
        "n_33_orbits": len(orbits),
        "orbits_exhaustive": exhaustive,
        "best_baseR5": 12143,
        "best_s15": 1643048719,
        "orbit_baseR5": [],
        "orbit_s15": [],
    }

    print("\n=== STEP 2: Exact CP-SAT over EVERY 33-orbit for W_baseR5 >= 12,144 (d=8!) ===", flush=True)
    b5_inf = b5_unk = b5_hit = 0
    for idx, S33 in enumerate(orbits):
        st, val, fib = solve_for_fixed_33_orbit(S33, W_B5, min_target=12144, time_s=15.0)
        if st == "INFEASIBLE": b5_inf += 1
        elif fib is not None:
            b5_hit += 1
            cnts, wb, ws = verify_c5_c7_3(fib)
            print(f"  *** [BASE-R5 HIT orbit {idx}!] st={st} counts={cnts} baseR5={wb} s15={ws:,} ***", flush=True)
            if wb > out["best_baseR5"]:
                out["best_baseR5"] = wb
                wpath = f"/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wb_c2_c5_c7_d3_pow8_{wb}.json"
                with open(wpath, "w") as f:
                    json.dump({"h_counts": cnts, "baseR5_lift_size": wb, "s15_lift_size": ws,
                               "vertices": [[h, list(COORDS[v])] for h in range(5) for v in fib[h]]}, f)
        else: b5_unk += 1
        out["orbit_baseR5"].append({"orbit": idx, "status": st, "val": val})
        if (idx + 1) % 10 == 0 or idx + 1 == len(orbits):
            print(f"  [baseR5] {idx+1}/{len(orbits)}: infeas={b5_inf} unk={b5_unk} hits={b5_hit} ({time.time()-t0:.1f}s)", flush=True)

    # Also test exact W_s15 > 1,643,048,719 on every orbit!
    print("\n=== STEP 3: Exact CP-SAT over EVERY 33-orbit for W_s15 >= 1,643,048,720 (d=18!) ===", flush=True)
    s15_inf = s15_unk = s15_hit = 0
    for idx, S33 in enumerate(orbits):
        st, val, fib = solve_for_fixed_33_orbit(S33, W_S15, min_target=1643048720, time_s=12.0)
        if st == "INFEASIBLE": s15_inf += 1
        elif fib is not None:
            s15_hit += 1
            cnts, wb, ws = verify_c5_c7_3(fib)
            print(f"  *** [S15 HIT orbit {idx}!] st={st} counts={cnts} baseR5={wb} s15={ws:,} (+{ws-1643048719:,}) ***", flush=True)
            if ws > out["best_s15"]:
                out["best_s15"] = ws
                wpath = f"/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wb_c2_c5_c7_d3_pow18_{ws}.json"
                with open(wpath, "w") as f:
                    json.dump({"h_counts": cnts, "baseR5_lift_size": wb, "s15_lift_size": ws,
                               "vertices": [[h, list(COORDS[v])] for h in range(5) for v in fib[h]]}, f)
        else: s15_unk += 1
        out["orbit_s15"].append({"orbit": idx, "status": st, "val": val})
        if (idx + 1) % 10 == 0 or idx + 1 == len(orbits):
            print(f"  [s15] {idx+1}/{len(orbits)}: infeas={s15_inf} unk={s15_unk} hits={s15_hit} ({time.time()-t0:.1f}s)", flush=True)

    out["baseR5_summary"] = {"infeas": b5_inf, "unk": b5_unk, "hits": b5_hit}
    out["s15_summary"] = {"infeas": s15_inf, "unk": s15_unk, "hits": s15_hit}
    out["elapsed_sec"] = round(time.time() - t0, 2)
    out_path = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wb_c2_b23_c5_c7_3_exact.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE B2-3 C5xC7^3 in {out['elapsed_sec']}s: exhaustive={exhaustive} n_orbits={len(orbits)} baseR5={out['baseR5_summary']} s15={out['s15_summary']}", flush=True)

if __name__ == "__main__":
    main()
