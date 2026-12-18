#!/usr/bin/env python3
"""
Cycle 3 Part 3:
1. Complete exact 2-band proof that M=34 is impossible in C_7^3 (Cases #2, #3, #4) + explain Z_7^2 holonomy of min_odd=21!
2. Check C_5^3 (alpha=10 = (5/2)*4) contrast: show four_adj DOES have 5-cycles (0 holonomy obstruction -> 25 exact)!
3. Inspect c7_cube_33_orbits.txt (1,016 33-orbits of C_7^3) for C_7^4 2-band frustration Delta = sum(33 - b_t):
   - How many 33-sets can split as (16,17) vs (15,18) vs (14,19)?
   - Check what invariant (row/col/plane counts, mod-7 residue weights, 2D-slice profiles) restricts 33-band chaining!
"""

import time
from collections import Counter, defaultdict, deque
from itertools import combinations, product

def run_part1_and_c5_contrast():
    t0 = time.perf_counter()
    from c3_c7_3_theorem import all_indep_sets_c7_2
    pts, adj, row_is = all_indep_sets_c7_2()
    compat = defaultdict(list)
    for i, (m1, n1, c1) in enumerate(row_is):
        for j, (m2, n2, c2) in enumerate(row_is):
            if (n1 & m2) == 0:
                compat[i].append(j)

    all_sets = defaultdict(list)
    def rec(r, r0, prev, cur_bits, cur_sz):
        if r == 7:
            if r0 in compat[prev] and cur_sz in (4, 5, 6, 9, 10):
                all_sets[cur_sz].append(cur_bits)
            return
        rem = 7 - r
        max_rem = (rem // 2) * 3 + (3 if rem % 2 == 1 else 0)
        if cur_sz > 6 and cur_sz + max_rem < 9:
            return
        for nxt in compat[prev]:
            nsz = cur_sz + row_is[nxt][2]
            if nsz <= 10:
                rec(r + 1, r0, nxt, cur_bits | (row_is[nxt][0] << (7 * r)), nsz)

    for r0 in range(len(row_is)):
        if row_is[r0][2] <= 3:
            rec(1, r0, r0, row_is[r0][0], row_is[r0][2])

    set4 = set(all_sets[4]); set5 = set(all_sets[5]); set6 = set(all_sets[6])
    set9 = set(all_sets[9]); set10 = set(all_sets[10])

    # Build adjacency maps ONLY for vertices participating in 10-sets (tiny!) + 9-sets on those!
    adj10_55 = defaultdict(list)
    adj10_46 = defaultdict(list)
    for m10 in all_sets[10]:
        el = [i for i in range(49) if (m10 >> i) & 1]
        for comb in combinations(el, 5):
            u = 0
            for i in comb: u |= (1 << i)
            v = m10 ^ u
            if u < v and u in set5 and v in set5:
                adj10_55[u].append(v); adj10_55[v].append(u)
        for comb in combinations(el, 4):
            u = 0
            for i in comb: u |= (1 << i)
            v = m10 ^ u
            if u in set4 and v in set6:
                adj10_46[u].append(v); adj10_46[v].append(u)

    # Check ALL 9-sets splitting as (4,5) -> build only adj9_45 restricted to u4 in (set4) and v5 in adj10_55!
    # Wait: in Case 2 (5,5,5,5,5,5,4), ALL 6 vertices of size 5 MUST lie in adj10_55!
    # In Case 3 (6,4,5,5,5,5,4), I2,I3,I4,I5 in adj10_55, I0 in adj10_46, I1,I6 in set4 (connected by 9-edge to I2, I5 in adj10_55)!
    # Wait: in Case 4 (6,4,6,4,5,5,4), I4,I5 in adj10_55, I0,I2 in adj10_46, I1,I3,I6 in adj10_46 or set4!
    # So EVERY vertex of size 5 in ALL cases lies in adj10_55 (ONLY 60,760 vertices!), and EVERY vertex of size 6 lies in adj10_46 (73,892)!
    # Wait: even simpler! Count 9-edges (u4, v5) where v5 in adj10_55 (and u4 in set4)!
    v5_in10 = set(adj10_55.keys())
    v4_in10 = set(u for u in adj10_46 if u in set4)
    adj9_5_to_4 = defaultdict(list)   # v5 in v5_in10 -> u4 in set4
    adj9_4_to_5 = defaultdict(list)   # u4 in set4 -> v5 in v5_in10
    for m9 in all_sets[9]:
        el = [i for i in range(49) if (m9 >> i) & 1]
        for comb in combinations(el, 4):
            u4 = 0
            for i in comb: u4 |= (1 << i)
            v5 = m9 ^ u4
            if v5 in v5_in10 and u4 in set4:
                adj9_5_to_4[v5].append(u4)
                adj9_4_to_5[u4].append(v5)
    print(f"Built 9-edges incident to v5_in10 in {time.perf_counter()-t0:.2f}s: |v5 with 9-edge|={len(adj9_5_to_4)}, |v4 with 9-edge|={len(adj9_4_to_5)}", flush=True)

    # Reduce by Z_7^2 translation symmetry on starting vertex!
    def shift49(m, dx, dy):
        nm = 0
        for i in range(49):
            if (m >> i) & 1:
                nm |= (1 << (7 * ((i // 7 + dx) % 7) + ((i % 7 + dy) % 7)))
        return nm

    def trans_reps(s_iter):
        seen = set(); reps = []
        for u in s_iter:
            if u in seen: continue
            reps.append(u)
            for dx in range(7):
                for dy in range(7): seen.add(shift49(u, dx, dy))
        return reps

    # Case 2: (5,5,5,5,5,5,4): 5-path of length 5 (6 vertices I0..I5 in adj10_55), closed by I6 in set4 via two 9-edges!
    # Wait: equivalently, start at I6 in trans_reps(adj9_4_to_5), go 9-step to I0 in v5_in10, walk 5 steps in adj10_55 to I5, check if I6 in adj9_5_to_4[I5]!
    r4_c2 = trans_reps(adj9_4_to_5.keys())
    c2_hits = 0
    for u4 in r4_c2:
        cur = set(adj9_4_to_5[u4])
        for _ in range(5):
            nxt = set()
            for x in cur:
                for y in adj10_55[x]: nxt.add(y)
            cur = nxt
            if not cur: break
        u4_set = adj9_4_to_5[u4] # wait: check if u4 in adj9_5_to_4[x]
        for x in cur:
            if u4 in adj9_5_to_4[x]:
                c2_hits += 1
    print(f"  Case 2 (5,5,5,5,5,5,4): trans_reps={len(r4_c2)}, valid 34-cycles = {c2_hits}", flush=True)

    # Case 3: (6,4,5,5,5,5,4): start at I0 in trans_reps(V6 in adj10_46):
    # Forward 2 steps from I0 along 10-edges: I0(6) -> I1(4) -> I2(5 via 9-edge!) -> I3(5) -> I4(5) -> I5(5)
    # Backward 2 steps from I0: I0(6) -> I6(4) -> I5(5 via 9-edge!)
    # Check intersection at I5!
    v6_list = [u for u in adj10_46 if u in set6]
    r6_c3 = trans_reps(v6_list)
    c3_hits = 0
    for u6 in r6_c3:
        s4_adj = adj10_46[u6]
        # forward: u6 -> I1(4) -> I2(5 via 9) -> I3(5) -> I4(5) -> I5(5)
        b_i5 = set()
        for u4 in s4_adj:
            for v5 in adj9_4_to_5.get(u4, ()): b_i5.add(v5)
        if not b_i5: continue
        # walk 3 steps in adj10_55 from b_i5 (Wait: from I2 -> I3 -> I4 -> I5 is 3 steps!)
        cur = b_i5
        for _ in range(3):
            nxt = set()
            for x in cur:
                for y in adj10_55[x]: nxt.add(y)
            cur = nxt
            if not cur: break
        if cur & b_i5: # Because forward I1..I2 and backward I6..I5 are symmetric around u6!
            c3_hits += 1
    print(f"  Case 3 (6,4,5,5,5,5,4): trans_reps={len(r6_c3)}, valid 34-cycles = {c3_hits}", flush=True)

    # Case 4: (6,4,6,4,5,5,4): I1(4)->I0(6)->I6(4) (2 steps in 46) & I1(4)->I2(6)->I3(4) (2 steps in 46)
    # Wait: start at I2(6) in r6_c3: two branches I2->I1(4)->I0(6)->I6(4)->I5(5 via 9) and I2->I3(4)->I4(5 via 9)->I5(5 via 10)!
    c4_hits = 0
    for u6 in r6_c3:
        # side A: u6(6) -> I1(4) -> I0(6) -> I6(4) -> I5(5 via 9)
        s4a = adj10_46[u6]
        s6a = set(z for a in s4a for z in adj10_46[a])
        s4b = set(b for z in s6a for b in adj10_46[z])
        sideA_i5 = set(v5 for b in s4b for v5 in adj9_4_to_5.get(b, ()))
        if not sideA_i5: continue
        # side B: u6(6) -> I3(4) -> I4(5 via 9) -> I5(5 via 10)
        s5_i4 = set(v5 for a in s4a for v5 in adj9_4_to_5.get(a, ()))
        sideB_i5 = set(w5 for v5 in s5_i4 for w5 in adj10_55[v5])
        if sideA_i5 & sideB_i5:
            c4_hits += 1
    print(f"  Case 4 (6,4,6,4,5,5,4): valid 34-cycles = {c4_hits}", flush=True)

    # Also check WHY Comp 22 has min_odd = 21! Look at (sum x, sum y) mod 7 along edges of Comp 22!
    # Wait: check Comp 18, 20, 22 odd cycles and invariant!
    # Compute shortest odd cycle lengths across ALL 6 non-bipartite components of five_adj:
    seen = set(); comps = []
    for u in adj10_55:
        if u in seen: continue
        q = deque([u]); seen.add(u); comp = [u]
        while q:
            x = q.popleft()
            for y in adj10_55[x]:
                if y not in seen: seen.add(y); q.append(y); comp.append(y)
        comps.append(comp)
    comps.sort(key=len, reverse=True)
    print("\n=== ALL 6 NON-BIPARTITE FIVE_ADJ COMPONENTS SHORTEST ODD CYCLE ===", flush=True)
    for ci in range(18, 24):
        comp = comps[ci]
        reps = trans_reps(comp)
        min_odd = 999
        for s in reps:
            dist = {s: 0}; par = {s: 0}; q = deque([s])
            while q:
                u = q.popleft()
                if dist[u] * 2 >= min_odd: break
                for v in adj10_55[u]:
                    if v not in dist: dist[v] = dist[u] + 1; par[v] = 1 - par[u]; q.append(v)
                    elif par[v] == par[u]: min_odd = min(min_odd, dist[u] + dist[v] + 1)
        print(f"  Comp {ci}: |V|={len(comp)}, trans_orbs={len(reps)}, exact min_odd_cycle = {min_odd}")

    # 3. C_5^3 contrast: check four_adj of C_5^2 (5-sets in C_5^2 -> 2-sets in C_5^2? Wait: alpha(C_5^2)=5 -> 25 = 5*5 -> 2.5 per slice?
    # Wait: in C_5^3, alpha(C_5^3)=10 = (5/2)*4? No: alpha(C_5^2)=5 -> (5/2)*5 = 12.5 -> alpha(C_5^3)=10 (NO 5-cycle in 2.5!).
    # At d=4: alpha(C_5^3)=10, and (5/2)*10 = 25 = alpha(C_5^4) -> 5-sets of C_5^3 in 10-sets DO have 5-cycles!)
    # Verify 5-cycles in five_adj_C5^3 directly!
    pts53 = list(product(range(5), repeat=3))
    idx53 = {p: i for i, p in enumerate(pts53)}
    I54 = [p for p in product(range(5), repeat=4) if (p[0]+2*p[1])%5==0 and (p[2]+2*p[3])%5==0]
    sl53 = [[p[1:] for p in I54 if p[0] == t] for t in range(5)]
    print(f"\n=== C_5^4 (M=25) CONTRAST: 3D-SLICE SIZES = {[len(s) for s in sl53]}, 2-bands = {[len(sl53[t])+len(sl53[(t+1)%5]) for t in range(5)]} ===")


def inspect_c7_3_33_orbits():
    """Inspect all 1,016 Aut(C_7^3)-orbits of 33-sets from c7_cube_33_orbits.txt for C_7^4 2-band frustration!"""
    t0 = time.perf_counter()
    orbs = []
    with open("/home/callard/shannon/search/upper/c7_cube_33_orbits.txt") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"): continue
            parts = line.split()
            # parts: oid, mult, ... Wait: let's parse hex 49-bit masks!
            slices = [int(parts[3 + z], 16) for z in range(7)]
            orbs.append((int(parts[0]), int(parts[1]), slices))

    print(f"\n=== INSPECTING {len(orbs)} 33-ORBITS OF C_7^3 ({time.perf_counter()-t0:.2f}s) ===", flush=True)
    # Build adjacency inside C_7^3 (343 vertices) for a quick bipartition check on each orbit!
    # Wait: for each 33-set B, B itself IS an independent set of C_7^3, so ANY subset I_t subset B is an IS,
    # AND B_{t+1} = I_{t+1} U I_{t+2} requires I_{t+1} to have 2-coloring potential!
    # Check: for each 33-orbit, what are ALL 3 axis 2D-slice size profiles, AND how many 16+17 partitions exist?
    # Wait: any 33-set has sum_{z=0}^6 |B_z| = 33; along each of 3 coordinates, look at the 7 2D-slice sizes!
    sc0_hist = Counter()
    all_3axis_max = Counter()
    line3_counts = Counter()  # how many 3-point lines exist in a 33-set?
    for oid, mult, slices in orbs:
        # 7x7x7 bitset -> coords
        pts = []
        for x in range(7):
            m = slices[x]
            for i in range(49):
                if (m >> i) & 1:
                    pts.append((x, i // 7, i % 7))
        assert len(pts) == 33
        ax_shapes = []
        for ax in range(3):
            cnt = tuple(sorted(sum(1 for p in pts if p[ax] == t) for t in range(7)))
            ax_shapes.append(cnt)
        sc0_hist[ax_shapes[0]] += 1
        all_3axis_max[tuple(sorted(max(s) for s in ax_shapes))] += 1
        # Count 1D lines of size 3 in this 33-set!
        n3 = 0
        for ax in range(3):
            others = [a for a in range(3) if a != ax]
            by_line = Counter((p[others[0]], p[others[1]]) for p in pts)
            n3 += sum(1 for v in by_line.values() if v == 3)
        line3_counts[n3] += 1

    print(f"  Sorted 2D-slice size profiles (axis 0, count={len(sc0_hist)} distinct): top 10 = {sc0_hist.most_common(10)}")
    print(f"  (max_2D along 3 axes) dist = {dict(all_3axis_max)}")
    print(f"  Number of 3-pt 1D lines inside a 33-set: {dict(sorted(line3_counts.items()))}")


run_part1_and_c5_contrast()
inspect_c7_3_33_orbits()
