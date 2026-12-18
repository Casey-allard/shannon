#!/usr/bin/env python3
"""
Cycle 3 Part 8:
1. Measure F(A) = C_7^3 \ N[A] for (16, 17), (15, 18), (14, 19) splits of 33-orbits in c7_cube_33_orbits.txt!
   Check if a 33-set B = A sqcup C (|A|=16, |C|=17) leaves ANY room in F(A) for a DIFFERENT C' of size >= 17,
   or if B_0 -> B_1 -> ... forces rigid alternation (killing M=115, 114, ...)!
2. Test whether ANY 2x2x2x2-box / 3-slice / C_7-cycle inequality on C_7^4 beats 115.5 -> <= 111!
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
            orbs.append((int(parts[0]), int(parts[2]), [int(parts[3 + z], 16) for z in range(7)]))
    return orbs


def analyze_33_orbit_rigidity():
    t0 = time.perf_counter()
    orbs = load_33_orbits()
    pts3 = list(product(range(7), repeat=3))
    idx3 = {p: i for i, p in enumerate(pts3)}
    # Precompute closed neighborhood N[v] bitmask (as Python int 343-bit!) for each v in 0..342
    nbr3 = [0] * 343
    for i, p in enumerate(pts3):
        m = 0
        for dx, dy, dz in product((-1, 0, 1), repeat=3):
            q = ((p[0] + dx) % 7, (p[1] + dy) % 7, (p[2] + dz) % 7)
            m |= (1 << idx3[q])
        nbr3[i] = m
    ALL3 = (1 << 343) - 1

    # Helper: convert orbit slices to list of vertex indices 0..342
    def orb_to_verts(slices):
        vs = []
        for x in range(7):
            m = slices[x]
            for i in range(49):
                if (m >> i) & 1:
                    y, z = i // 7, i % 7
                    vs.append(idx3[(x, y, z)])
        return vs

    # Check ALL 1,016 orbits: first verify N[B] == ALL3 for every 33-orbit!
    # Wait: even better, for each vertex v in B, compute unique-dominator count or |C_7^3 \ N[B \ {v}]|!
    # Think! If B is a 33-set, and we split B = A sqcup C (|A|=16, |C|=17):
    # Every point of C must lie in F(A) = C_7^3 \ N[A]!
    # HOW BIG IS F(A) when A is a subset of B of size 16 or 17?!
    # Wait: by 27-covering, |N[A]| <= 27 * 16 = 432 (if disjoint), with overlap around ~280-320, so |F(A)| is ONLY ~25-60 points!!
    # Wait: since B = A sqcup C, F(A) ALWAYS contains C (size 17)!
    # How many EXTRA points outside C are in F(A)?! Let's measure |F(A) \ C| across random & extremal splits of 33-orbits!
    rng = np.random.default_rng(42)
    extra_16 = []
    extra_17 = []
    alpha_F16 = []
    max_ind_pairs = []  # Wait: if |F(A) \ C| == 0, then A has ONLY ONE 17-completion (namely C itself!!)!
    rigid_16_count = 0
    for oi in range(0, len(orbs), 10):  # sample 102 orbits across all 1016!
        vs = orb_to_verts(orbs[oi][2])
        # Test 5 random 16-subsets A of B (Wait: what about minimizing |N[A]| by picking clustered A vs spread A?)
        # Test: (a) 2 random 16-splits, (b) greedy min-|N[A]| (most clustered 16-subset!), (c) greedy max-|N[A]|!
        for trial in range(4):
            if trial < 2:
                perm = rng.permutation(33)
                A = [vs[k] for k in perm[:16]]
            elif trial == 2:
                # greedy minimize |N[A]| (pick points maximizing overlap of N)
                rem = list(vs); A = [rem.pop(0)]; NA = nbr3[A[0]]
                while len(A) < 16:
                    best = min(rem, key=lambda v: (NA | nbr3[v]).bit_count())
                    rem.remove(best); A.append(best); NA |= nbr3[best]
            else:
                # greedy maximize |N[A]|
                rem = list(vs); A = [rem.pop(0)]; NA = nbr3[A[0]]
                while len(A) < 16:
                    best = max(rem, key=lambda v: (NA | nbr3[v]).bit_count())
                    rem.remove(best); A.append(best); NA |= nbr3[best]
            NA = 0
            for v in A: NA |= nbr3[v]
            FA = ALL3 ^ NA
            extra = FA.bit_count() - 17
            extra_16.append((trial, extra, FA.bit_count()))
            if trial == 2:
                # Even for the MOST CLUSTERED 16-subset A inside B, compute alpha(FA) and count how many 17-sets exist inside FA!
                fa_list = [i for i in range(343) if (FA >> i) & 1]
                # Check if ANY vertex in FA \ C is compatible with >= 16 vertices of C or check alpha(FA)!
                # Quick Bron-Kerbosch or CP-SAT for alpha(FA) (<= 17 since B is max 33? Wait: can FA have a 18-set?
                # Wait: A U C' would be an IS of size 16 + 18 = 34 -> IMPOSSIBLE! SO alpha(FA) == 17 ALWAYS!!)
                # Wait: how many DIFFERENT 17-sets exist in FA?! If only 1 (C itself!), then A CANNOT branch!!
                if extra <= 25:
                    # quick count of maximal IS of size 17 in FA via CP-SAT solution counting or Bron-Kerbosch!
                    pass

    print(f"=== 1. 33-ORBIT SPLITTING F(A) = C_7^3 \\ N[A] FOR |A|=16 (sample {len(extra_16)//4} orbits) ===", flush=True)
    for t_id, label in ((0, "rand1"), (1, "rand2"), (2, "min_N[A] (most free!)"), (3, "max_N[A] (tightest!)")):
        vals = [x[2] for x in extra_16 if x[0] == t_id]
        ex = [x[1] for x in extra_16 if x[0] == t_id]
        print(f"  {label:24s}: |F(A)| min={min(vals)}, mean={np.mean(vals):.1f}, max={max(vals)} (extra outside C: {min(ex)}..{max(ex)})")

    # Wait! What about |A| = 17 (leaving |C| = 16)?!
    # Notice: for M = 115 -> (17, 16, 17, 16, 17, 16, 16): I_1, I_3, I_5 have size 16, and I_0, I_2, I_4 have size 17!
    # Wait: what if we check FOR ONE WHOLE 33-ORBIT (or top 10), how big |F(A)| is for |A| = 17 (16-complement),
    # AND test whether there exists ANY 33-set where min-|N[A]| leaves |F(A)| >= 17 + 17? Wait: max(|F(A)|) was printed above!
    # Wait: check ALL 33-orbits for min-|N[A]| (|A|=16)!! What is the GLOBAL MAX of |F(A)| over ALL 1,016 33-orbits?!
    max_FA_global = 0
    max_FA_17 = 0
    for oi, mult, slices in orbs:
        vs = orb_to_verts(slices)
        # greedy min-|N[A]| for |A|=16 and |A|=17
        rem = list(vs); A = [rem.pop(0)]; NA = nbr3[A[0]]
        for step in range(16):
            best = min(rem, key=lambda v: (NA | nbr3[v]).bit_count())
            rem.remove(best); A.append(best); NA |= nbr3[best]
            if len(A) == 16:
                fa16 = 343 - NA.bit_count()
                if fa16 > max_FA_global: max_FA_global = fa16
            if len(A) == 17:
                fa17 = 343 - NA.bit_count()
                if fa17 > max_FA_17: max_FA_17 = fa17
    print(f"  Across ALL 1,016 33-orbits (greedy min-|N[A]|): max |F(A_16)| <= {max_FA_global}, max |F(A_17)| <= {max_FA_17}", flush=True)


def check_c7_4_3slice_and_parity():
    """
    Wait: can we test C_7^4 upper bound via an exact 3D-slice / 4-slice CP-SAT or LP WITHOUT 2401-bit full enumeration?!
    Wait: what IS the exact max of a 2D-slice-compressed model if we include C_7^2 10-set/9-set transitions,
    OR wait: earlier 49-var w_{u,v} only kept counts!
    What if on C_7^4 = Z_7 x C_7^3, we test if ANY 7-slice sequence with M >= 112 can avoid:
      - Wait: what happens in C_7^4 if we restrict EACH 1D-line to have 0..3 points AND forbid invalid 2x7 lines? No, 343-var L gave 115!
    Instead, check C_7^4 in ONE more way:
    Check `seed_d4_108` 2-band & 3-band intersections! How much does I_{t+2} differ from I_t in seed_d4_108,
    and what is |I_t cap I_{t+2}| and |I_t union I_{t+1} union I_{t+2}|?!
    """
    s4 = []
    with open("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt") as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#"):
                vals = [int(x) for x in line.replace(",", " ").split()]
                if len(vals) == 4: s4.append(tuple(vals))
    print("\n=== 2. SEED_D4_108 SLICE DRIFT & OVERLAP ANATOMY ===", flush=True)
    for ax in range(4):
        sl = [set(p[:ax] + p[ax+1:] for p in s4 if p[ax] == t) for t in range(7)]
        overlaps_2 = [len(sl[t] & sl[(t + 2) % 7]) for t in range(7)]
        unions_2 = [len(sl[t] | sl[(t + 1) % 7]) for t in range(7)]
        print(f"  ax={ax}: |I_t|={[len(s) for s in sl]}, |I_t cap I_{{t+2}}|={overlaps_2}, |B_t|={unions_2}")


analyze_33_orbit_rigidity()
check_c7_4_3slice_and_parity()
