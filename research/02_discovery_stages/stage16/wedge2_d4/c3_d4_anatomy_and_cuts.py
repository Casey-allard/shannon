#!/usr/bin/env python3
"""
Cycle 3 Part 6: Deep C_7^4 <= 111 Structural Probe:
1. Check total 33-sets (sum mult) in c7_cube_33_orbits.txt, and check whether ANY 33-set in C_7^3
   can share a middle 16/17-slice I_1 with a DIFFERENT 33-set without violating 2D-slice/1D-line geometry!
2. Inspect seed_d4_108 7x7 2D-slice matrix w_{u,v} and 2x2 fiber-union sizes!
3. Check a compact 7-slice Band-Frustration Dual on C_7^4 using exact C_7^3 orbit invariants:
   Wait: check what happens if we test ALL 49-var w_{u,v} WITH C_7^3 realizability of 2-band 7-tuples (a_0..a_6)
   AND test 7-slice (33-band vs <=32-band) constraints!
"""

import time
from collections import Counter, defaultdict
from itertools import combinations, product

import numpy as np
from ortools.sat.python import cp_model


def load_33_orbits():
    orbs = []
    with open("/home/callard/shannon/search/upper/c7_cube_33_orbits.txt") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            oid = int(parts[0])
            mult = int(parts[1])
            slices = [int(parts[3 + z], 16) for z in range(7)]
            orbs.append((oid, mult, slices))
    return orbs


def analyze_33_orbits_and_seed108():
    t0 = time.perf_counter()
    orbs = load_33_orbits()
    tot_33 = sum(o[1] for o in orbs)
    print(f"=== 1. C_7^3 33-ORBITS STATS ({len(orbs)} orbits, total 33-sets = {tot_33:,}) ===", flush=True)

    # For each 33-set B, check:
    # (a) How many 2-bands of B in C_7^2 (sum of 2 adj 2D-slices) equal 10!
    # (b) Exact set of ALL 12 unordered 2D-slice profiles, AND exact cyclic 7-tuples (modulo D_7) of 2D-slice sizes!
    # (c) Wait: what is |N[B]| (number of vertices in C_7^3 covered by B + {-1,0,1}^3)?!
    #     Wait: if B is a 33-set, can ANY point outside B be independent of B? NO (alpha=33, so N[B] = 343? NO! Wait:
    #     if x not in N[B], then B U {x} would be an IS of size 34 -> IMPOSSIBLE since alpha(C_7^3) = 33!)
    #     SO EVERY 33-SET IN C_7^3 IS A DOMINATING SET: N[B] == ALL 343 VERTICES!!
    #     Wait: what about B = A sqcup C (|A|=16, |C|=17): how many vertices in N[A] vs N[C]?
    #     Let's check! And EVEN BETTER: for a 33-set B, how big is the bipartite 2-band compatibility,
    #     and what is min/max |B cap ({t} x C_7^2)| and adjacent 2D-slice sums?
    adj2d_profiles = set()
    max_2d_band_in_33 = Counter()
    for oid, mult, slices in orbs:
        sc = [m.bit_count() for m in slices]
        # canonical cyclic dihedral form of sc
        rots = [tuple(sc[i:] + sc[:i]) for i in range(7)]
        rrev = sc[::-1]
        rots += [tuple(rrev[i:] + rrev[:i]) for i in range(7)]
        adj2d_profiles.add(min(rots))
        bands2 = [sc[i] + sc[(i + 1) % 7] for i in range(7)]
        max_2d_band_in_33[max(bands2)] += 1
    print(f"  Distinct dihedral 7-tuples of 2D-slice sizes in 33-sets: {len(adj2d_profiles)}")
    print(f"  Max 2D-band (sum of 2 adj 2D slices) inside a 33-set: {dict(max_2d_band_in_33)}")
    print(f"  Sample dihedral 7-tuples: {sorted(adj2d_profiles)[:10]}")

    # Check seed_d4_108 in C_7^2 x C_7^2!
    s4 = []
    with open("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt") as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#"):
                vals = [int(x) for x in line.replace(",", " ").split()]
                if len(vals) == 4: s4.append(tuple(vals))

    W = np.zeros((7, 7), dtype=int)
    for p in s4: W[p[0], p[1]] += 1
    box_2x2 = np.zeros((7, 7), dtype=int)
    for u in range(7):
        for v in range(7):
            box_2x2[u, v] = W[u, v] + W[(u + 1) % 7, v] + W[u, (v + 1) % 7] + W[(u + 1) % 7, (v + 1) % 7]
    print(f"\n=== 2. SEED_D4_108 (|I|=108) C_7^2 x C_7^2 7x7 FIBER MATRIX ===", flush=True)
    print(f"  w_{{u,v}} distribution: {dict(sorted(Counter(W.ravel().tolist()).items()))}")
    print(f"  2x2 fiber-union sizes (<=10): {dict(sorted(Counter(box_2x2.ravel().tolist()).items()))}")

    # 3. WAIT A SECOND! Look at EVERY 2x2 fiber-union in C_7^4 = C_7^2 x C_7^2!
    # Suppose M >= 112 in C_7^4! Then average w_{u,v} = M/49 >= 112/49 = 2.286, average 2x2 = 4*M/49 >= 9.143!
    # Wait: what is the MAX number of 10s among the 49 2x2 blocks? Or: CAN ALL 49 2x2 blocks have size 9 or 10?
    # Look at our 49-var w_{u,v} CP-SAT (which gave 115): let's check if ANY M >= 112 solution exists when we ALSO
    # restrict row-pairs (a_0..a_6) and col-pairs to VALID C_7^3 2D-slice 7-tuples (for sum=33: ONLY those 190 dihedral tuples; for sum=32: wait - how many exist for <=32?)!
    # Even simpler: check on ONE 33-set (say oid=0) what happens when B_0 = I_0 sqcup I_1 and B_1 = I_1 sqcup I_2 are BOTH 33-sets!
    # WAIT: Look at the 7 slices I_0..I_6 of C_7^4:
    # For ANY fixed point x in C_7^3, look at the 7-cycle fiber { (t, x) : t in Z_7 }! It has <= 3 points!
    # No, wait: what DOES C_7^3 / C_7^4 have that we haven't checked yet?!
    # CHECK: In C_7^4, for any IS I, look at the indicator on C_7^4 under linear projection / mod-7 cosets OR
    # check ALL 33-orbit 2-colorings? Wait: why is total 33-sets 3,841,894?!
    # Wait: let's see what tot_33 actually printed first!
    return orbs, adj2d_profiles


def check_c7_3_2band_forbidden_profiles(adj2d_profiles_33):
    """
    Wait: in C_7^3, every 2D-slice profile (a_0..a_6) of an IS has a_t + a_{t+1} <= 10.
    For sum = 33, ONLY `len(adj2d_profiles_33)` dihedral 7-tuples exist (e.g. CANNOT have 8, CANNOT have 2, etc.!).
    Wait: we ALREADY know 7-tuples with sum=33 exist (like (5,5,5,5,5,4,4)? Let's check!).
    What if we constrain the 49-var w_{u,v} matrix in C_7^4 so that EVERY row-pair of size 33 must be in adj2d_profiles_33,
    AND check if 49-var w_{u,v} drops below 115?!
    Wait: at M=115, row-pair sums are (33,33,33,33,33,33,32) -> 6 row-pairs of 33 and 6 col-pairs of 33!
    Let's test in 1s if restricting sum=33 row/col-pairs to adj2d_profiles_33 (AND prohibiting 33->33 impossible overlaps?) moves 115!
    """
    m = cp_model.CpModel()
    w = [[m.NewIntVar(0, 7, f"w_{u}_{v}") for v in range(7)] for u in range(7)]
    for u in range(7):
        m.Add(sum(w[u][v] + w[(u + 1) % 7][v] for v in range(7)) <= 33)
        m.Add(sum(w[r][u] + w[r][(u + 1) % 7] for r in range(7)) <= 33)
        for v in range(7):
            m.Add(w[u][v] + w[(u + 1) % 7][v] + w[u][(v + 1) % 7] + w[(u + 1) % 7][(v + 1) % 7] <= 10)
    # Check max w_{u,v}: any single 2D slice of size 33 in a row-pair has max<=7!
    # What if sum_{row-pair} == 33 => every entry in that row-pair's column sum a_v in {3..7}!
    # Actually let's check what max sum w is if all a_v in {3..7} on sum=33 bands!
    for u in range(7):
        b_row = [w[u][v] + w[(u + 1) % 7][v] for v in range(7)]
        is33 = m.NewBoolVar(f"r33_{u}")
        m.Add(sum(b_row) == 33).OnlyEnforceIf(is33)
        m.Add(sum(b_row) <= 32).OnlyEnforceIf(is33.Not())
        for v in range(7):
            m.Add(b_row[v] >= 3).OnlyEnforceIf(is33)
            m.Add(b_row[v] <= 7).OnlyEnforceIf(is33)
    m.Maximize(sum(w[u][v] for u in range(7) for v in range(7)))
    s = cp_model.CpSolver(); s.parameters.num_search_workers = 4; s.parameters.max_time_in_seconds = 3.0
    st = s.Solve(m)
    print(f"\n=== 3. 49-VAR w_{{u,v}} WITH 33-BAND SLICE BOUNDS [3..7]: val={int(round(s.ObjectiveValue()))} ===")


orbs, adj2d_33 = analyze_33_orbits_and_seed108()
check_c7_3_2band_forbidden_profiles(adj2d_33)
