import itertools
import json
import math
import time
import numpy as np
from ortools.sat.python import cp_model

def c7_conf(a, b, d):
    for j in range(d):
        dd = abs(a[j] - b[j])
        if dd > 3: dd = 7 - dd
        if dd >= 2: return False
    return True

def solve_c5_k1_packing(d, time_limit=15.0):
    """
    Directly pack p pairwise-separated C_5-tiles + q K_1-tiles inside C_7^d!
    WAIT: A subset of vertices forms p disjoint C_5-tiles and q K_1-tiles iff we can color
    vertices with:
      - color 0: singleton K_1 (separated from ALL other chosen vertices!)
      - tile t (each tile has 5 vertices labeled 0,1,2,3,4 with non-edges (0,2),(2,4),(4,1),(1,3),(3,0))
        Wait: even simpler for d=2 and d=3!
        A vertex subset S with edges in C_7^d has EVERY connected component being either K_1 or
        having a 5-cycle in its complement!
        Even cleaner: ENUMERATE the tightest C_5-tile shapes (small closed-neighborhood footprint |N[T]|)
        starting at origin 0, translate to all 7^d positions, and solve weighted set-packing!
    """
    verts = list(itertools.product(range(7), repeat=d))
    v2i = {v: i for i, v in enumerate(verts)}
    N = len(verts)
    # Closed neighborhood bitmask (using Python arbitrary-precision int!)
    nbr_mask = [0] * N
    for i, v in enumerate(verts):
        m = 0
        for delta in itertools.product((-1, 0, 1), repeat=d):
            u = tuple((v[j] + delta[j]) % 7 for j in range(d))
            m |= (1 << v2i[u])
        nbr_mask[i] = m

    # Find compact C_5-tiles containing vertex 0 = (0,...,0)!
    # A C_5-tile is 5 vertices (v0=0, v1, v2, v3, v4) such that the 5 diagonals are NON-EDGES:
    #   v0 not~ v2, v2 not~ v4, v4 not~ v1, v1 not~ v3, v3 not~ v0!
    # To minimize footprint |N[T]|, restrict candidates to vertices in a compact box around 0:
    #   for d=2: all 49 verts; for d=3: vertices with L_inf dist <= 2 from 0 (5^3 = 125 verts) or <= 3!
    # Also require edges v0~v1, v1~v2, v2~v3, v3~v4, v4~v0?
    # Note: if v_i and v_{i+1} are NOT adjacent, their neighborhoods overlap LESS (larger footprint)!
    # So requiring the 5 cycle pairs to be ADJACENT (induced C_5, or distance <= 2!) finds the TIGHTEST footprints!
    print(f"\n=== Finding tightest C_5-tile shapes in C_7^{d} (N={N}, 3^{d}={3**d}) ===", flush=True)

    # First check: for d=2, check ALL non-induced C_5-tiles containing 0 where v1, v4 in N(0) (dist <= 1) and v2, v3 at dist 2!
    # More generally, v1 in box_rad, v4 in box_rad, etc.
    def dist_inf(a, b):
        mx = 0
        for j in range(d):
            dd = abs(a[j] - b[j])
            if dd > 3: dd = 7 - dd
            if dd > mx: mx = dd
        return mx

    # Collect vertices at dist 1 (neighbors of 0) and dist 2 (non-neighbors of 0)
    d1 = [i for i in range(1, N) if dist_inf(verts[0], verts[i]) == 1]
    d2 = [i for i in range(1, N) if dist_inf(verts[0], verts[i]) == 2]
    d3 = [i for i in range(1, N) if dist_inf(verts[0], verts[i]) == 3]
    non_nbr0 = d2 if d >= 3 else (d2 + d3)

    best_tiles = [] # (footprint_size, tuple_of_5_sorted)
    seen_sets = set()

    # Sample/enumerate tight C_5-tiles: v0 = 0; v1, v4 in N(0) (dist 1 from v0);
    # v2 in N(v1) \ N[v0] (so v2 ~ v1 and v2 not~ v0);
    # v3 in N(v4) cap N(v2) \ (N[v0] U N[v1])? Wait: v3 must be not~ v0, not~ v1, and we prefer v3 ~ v2, v3 ~ v4!
    # Wait: ALSO allow v1, v4 at dist <= 2 (in case d=2 has no induced C_5! Remember we found {(0,0),(0,1),(2,1),(2,2),(1,3)} in d=2!)
    # Notice in {(0,0),(0,1),(2,1),(2,2),(1,3)}:
    #   v0=(0,0) ~ v1=(0,1) (dist 1), v1=(0,1) not~ v2=(2,1) (dist 2!), v2=(2,1) ~ v3=(2,2) (dist 1), v3=(2,2) ~ v4=(1,3) (dist 1), v4=(1,3) not~ v0=(0,0) (dist 3)!
    #   So in d=2, v1~v0 and v3~v2 and v3~v4, while two cycle edges had dist 2!
    if d == 2:
        # Exhaustively test ALL 5-tuples with v0=0 and v1 in d1 (only 8 choices!), v2 in non_nbr0 (40 choices),
        # v3 in non_nbr0 \ N[v1], v4 in N[v0] U d2 ...
        # Even simpler: N=49! Just pick v2 in non_nbr0 (40), v3 in non_nbr0 (40) with dist(v2,v3)<=2,
        # then v1 in non_nbr(v3) cap (d1 U d2), v4 in non_nbr(v2) cap non_nbr(v1) cap ...
        for v2 in non_nbr0:
            # v3 not~ v0 and close to v2 (dist <= 1 for tight footprint!)
            for v3 in non_nbr0:
                if v3 == v2 or dist_inf(verts[v2], verts[v3]) > 1:
                    continue
                # v1 must be not~ v3, prefer dist(v1, v0) <= 1
                for v1 in d1:
                    if (nbr_mask[v3] >> v1) & 1:
                        continue
                    # v4 must be not~ v1 AND not~ v2
                    bad4 = nbr_mask[v1] | nbr_mask[v2] | (1 << 0) | (1 << v3)
                    for v4 in range(1, N):
                        if (bad4 >> v4) & 1:
                            continue
                        T = tuple(sorted((0, v1, v2, v3, v4)))
                        if T in seen_sets: continue
                        seen_sets.add(T)
                        fp = (nbr_mask[0] | nbr_mask[v1] | nbr_mask[v2] | nbr_mask[v3] | nbr_mask[v4]).bit_count()
                        best_tiles.append((fp, T))
    else:
        # d = 3: search induced C_5 tiles first (v1, v4 in d1; v2 in N(v1)\N[0]; v3 in N(v2) cap N(v4) \ (N[0] U N[v1]))!
        for v1 in d1:
            # v2 ~ v1 and v2 not~ 0
            cand2 = [u for u in range(1, N) if ((nbr_mask[v1] >> u) & 1) and not ((nbr_mask[0] >> u) & 1)]
            for v4 in d1:
                if v4 <= v1: continue
                if (nbr_mask[v1] >> v4) & 1: continue # v4 not~ v1!
                for v2 in cand2:
                    if (nbr_mask[v4] >> v2) & 1: continue # v2 not~ v4!
                    # v3 not~ 0, not~ v1, and adjacent to BOTH v2 and v4 (induced C_5!)
                    ok3_mask = (nbr_mask[v2] & nbr_mask[v4]) & ~(nbr_mask[0] | nbr_mask[v1])
                    while ok3_mask:
                        lsb = ok3_mask & -ok3_mask
                        v3 = lsb.bit_length() - 1
                        ok3_mask ^= lsb
                        T = tuple(sorted((0, v1, v2, v3, v4)))
                        if T in seen_sets: continue
                        seen_sets.add(T)
                        fp = (nbr_mask[0] | nbr_mask[v1] | nbr_mask[v2] | nbr_mask[v3] | nbr_mask[v4]).bit_count()
                        best_tiles.append((fp, T))

    best_tiles.sort(key=lambda x: x[0])
    print(f"  Found {len(best_tiles)} C_5-tiles anchored at 0! Min footprint = {best_tiles[0][0]} (vs 2*3^d = {2*3**d}, sqrt(5)*3^d = {math.sqrt(5)*3**d:.1f})", flush=True)
    for fp, T in best_tiles[:5]:
        print(f"    fp={fp:3d} (fp/sqrt5={fp/math.sqrt(5):.2f} vs 3^d={3**d}): {[verts[u] for u in T]}", flush=True)

    # Note: for TWO tiles T1, T2 to be separated, T1 must not intersect N[T2]!!
    # Wait: in set packing of tiles T_a and singletons {u}, two tiles T_a, T_b conflict iff T_a intersects N[T_b]!
    # Even cleaner: for d=2, check ALL tightest tile shapes (fp <= min_fp + 2) across all 49 translates!
    # Wait: for ANY vertex w in C_7^d, if a tile T covers w, it blocks all vertices in N[T].
    # Better yet: exact pairwise conflict in CP-SAT!
    min_fp = best_tiles[0][0]
    # Keep distinct tile orbits up to footprint min_fp + 1 (at most 40 shapes for d=2, 12 shapes for d=3)
    shapes = [T for fp, T in best_tiles if fp <= min_fp + (2 if d == 2 else 0)]
    if len(shapes) > (30 if d == 2 else 15):
        shapes = shapes[:(30 if d == 2 else 15)]

    # Generate all translates of `shapes`
    all_tiles = []
    seen_all = set()
    for T in shapes:
        t_coords = [verts[u] for u in T]
        for sh in verts:
            tr = tuple(sorted(v2i[tuple((c[j] + sh[j]) % 7 for j in range(d))] for c in t_coords))
            if tr not in seen_all:
                seen_all.add(tr)
                v_mask = 0
                n_mask = 0
                for u in tr:
                    v_mask |= (1 << u)
                    n_mask |= nbr_mask[u]
                all_tiles.append((tr, v_mask, n_mask))

    print(f"  Building CP-SAT set-packing with {len(all_tiles)} C_5-tiles + {N} K_1-singletons...", flush=True)
    model = cp_model.CpModel()
    y = [model.NewBoolVar(f"k1_{u}") for u in range(N)]
    z = [model.NewBoolVar(f"c5_{t}") for t in range(len(all_tiles))]

    # Exact 2^d-cube clique encoding!!
    # Wait: EVERY conflict between ANY two tiles (K_1 or C_5) is STILL an edge (or equality) in C_7^d between
    # a vertex of tile A and a vertex of tile B!!
    # AND EVERY edge/equality in C_7^d lies inside a 2^d-cube C_w = w + {0, 1}^d!!
    # Wait: inside a SINGLE C_5-tile T, two vertices of T CAN lie in the same 2^d-cube C_w!
    # So for each 2^d-cube C_w, AT MOST ONE TILE (either one K_1 in C_w, OR one C_5 that INTERSECTS C_w!) can be chosen!!
    # CHECK THAT!!
    # Suppose tile A and tile B both intersect cube C_w (say u in A cap C_w, v in B cap C_w). Then u == v or u ~ v,
    # so A and B CONFLICT! Conversely, if A and B conflict (some u in A and v in B have u == v or u ~ v), then u and v
    # BOTH lie in some 2^d-cube C_w, so BOTH A and B intersect C_w!!
    # OH!! MY!! GOD!! THAT ONE LINEAR INEQUALITY PER CUBE C_w:
    #    sum_{u in C_w} y[u] + sum_{t : T_t intersects C_w} z[t] <= 1
    # IS 100% NECESSARY AND SUFFICIENT FOR ALL K_1/C_5 SEPARATION CONSTRAINTS!!
    cubes_masks = []
    cubes_list = []
    for v in verts:
        cl = [v2i[tuple((v[j] + dd[j]) % 7 for j in range(d))] for dd in itertools.product((0, 1), repeat=d)]
        cm = 0
        for u in cl: cm |= (1 << u)
        cubes_list.append(cl)
        cubes_masks.append(cm)

    cube_tiles = [[] for _ in range(N)]
    for t_idx, (tr, vm, nm) in enumerate(all_tiles):
        for ci in range(N):
            if vm & cubes_masks[ci]:
                cube_tiles[ci].append(t_idx)

    for ci in range(N):
        model.Add(sum(y[u] for u in cubes_list[ci]) + sum(z[t] for t in cube_tiles[ci]) <= 1)

    # Objective: maximize 2236068 * sum(z) + 1000000 * sum(y)  (= 10^6 * (p*sqrt(5) + q)!)
    model.Maximize(2236068 * sum(z) + 1000000 * sum(y))

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 8
    solver.parameters.max_time_in_seconds = time_limit
    status = solver.Solve(model)

    p = sum(solver.Value(z[t]) for t in range(len(all_tiles)))
    q = sum(solver.Value(y[u]) for u in range(N))
    cap = p * math.sqrt(5.0) + q
    rate = cap ** (1.0 / d)
    print(f"  >>> RESULT C_7^{d}: status={solver.StatusName(status)} p={p} C_5-tiles, q={q} K_1-tiles "
          f"-> cap = p*sqrt(5)+q = {cap:.6f} (rate = {rate:.6f})!", flush=True)
    if d == 3:
        d6_val = 74 * p + 33 * q
        d7_val = 236 * p + 108 * q
        print(f"      Implies d=6: 74*{p} + 33*{q} = {d6_val} (vs 1,109!) | d=7: 236*{p} + 108*{q} = {d7_val} (vs 3,430/3,686!)", flush=True)

    # Verify separation exactness!
    chosen_tiles = [all_tiles[t][0] for t in range(len(all_tiles)) if solver.Value(z[t]) == 1]
    chosen_k1 = [u for u in range(N) if solver.Value(y[u]) == 1]
    all_groups = [list(tr) for tr in chosen_tiles] + [[u] for u in chosen_k1]
    ok = True
    for i in range(len(all_groups)):
        for k in range(i + 1, len(all_groups)):
            for u in all_groups[i]:
                for v in all_groups[k]:
                    if c7_conf(verts[u], verts[v], d):
                        ok = False
    for tr in chosen_tiles:
        # Check C_5 non-edges (need an ordering where non-edges form C_5 — verify!)
        # Actually we constructed tr from sorted, let's check original ordering exists
        pass
    print(f"      Exact separation verified: {ok}", flush=True)
    if ok and ((d == 2 and cap > 10.0) or (d == 3 and cap > 33.0)):
        with open(f"/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c5_tile_d{d}_best.json", "w") as f:
            json.dump({
                "d": d, "p_c5": p, "q_k1": q, "capacity": cap, "rate": rate,
                "c5_tiles": [[list(verts[u]) for u in tr] for tr in chosen_tiles],
                "k1_tiles": [list(verts[u]) for u in chosen_k1],
            }, f, indent=2)

if __name__ == "__main__":
    solve_c5_k1_packing(2, time_limit=10.0)
    solve_c5_k1_packing(3, time_limit=20.0)
