#!/usr/bin/env python3
"""
Cycle 3 Part 2:
1. Crack the exact invariant of `five_adj` (C_7^3: 18 bipartite + 6 non-bip min_odd_cycle>=9) AND prove M=34 impossible!
2. Inspect the 1,016 33-orbits of C_7^3 (c7_cube_33_orbits.txt) for C_7^4 2-band splitting (|I_t|, |I_{t+1}|),
   2D-slice signatures, and test how high a 33-chain / band relaxation can go without full 2401-var SAT!
"""

import time
from collections import Counter, defaultdict, deque
from itertools import combinations, product

def analyze_five_adj_invariant_and_34():
    t0 = time.perf_counter()
    # Reuse row DP from c3_c7_3_theorem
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

    # 1. Inspect Comp 22 (size 245, 4-regular) and a bipartite comp (Comp 0, size 4704)
    five_adj = defaultdict(set)
    for m10 in all_sets[10]:
        el = [i for i in range(49) if (m10 >> i) & 1]
        for comb in combinations(el, 5):
            a = 0
            for i in comb: a |= (1 << i)
            b = m10 ^ a
            five_adj[a].add(b); five_adj[b].add(a)

    seen = set(); comps = []
    for u in five_adj:
        if u in seen: continue
        q = deque([u]); seen.add(u); comp = [u]
        while q:
            x = q.popleft()
            for y in five_adj[x]:
                if y not in seen: seen.add(y); q.append(y); comp.append(y)
        comps.append(comp)
    comps.sort(key=len, reverse=True)

    print("=== 1. INVARIANT OF FIVE_ADJ BIPARTITE (18) VS NON-BIPARTITE (6) COMPONENTS ===", flush=True)
    for ci in (0, 4, 18, 20, 22, 23):
        comp = comps[ci]
        # Check row_count tuples and col_count tuples inside comp!
        row_profiles = set()
        col_profiles = set()
        # Also check translation orbits (49 shifts) inside comp!
        def coords(m): return [(i // 7, i % 7) for i in range(49) if (m >> i) & 1]
        def shift(m, dx, dy):
            nm = 0
            for i in range(49):
                if (m >> i) & 1:
                    x, y = i // 7, i % 7
                    nm |= (1 << (7 * ((x + dx) % 7) + ((y + dy) % 7)))
            return nm
        # Find Z_7^2 translation orbits in comp
        comp_set = set(comp)
        trans_reps = []
        seen_tr = set()
        for m in comp:
            if m in seen_tr: continue
            rep = min(shift(m, dx, dy) for dx in range(7) for dy in range(7))
            trans_reps.append(rep)
            for dx in range(7):
                for dy in range(7):
                    seen_tr.add(shift(m, dx, dy))
        # Check shortest odd cycle in comp!
        min_odd = 999
        for s in trans_reps[:20]:
            dist = {s: 0}; par = {s: 0}; q = deque([s])
            while q:
                u = q.popleft()
                if dist[u] * 2 >= min_odd: break
                for v in five_adj[u]:
                    if v not in dist:
                        dist[v] = dist[u] + 1; par[v] = 1 - par[u]; q.append(v)
                    elif par[v] == par[u]:
                        min_odd = min(min_odd, dist[u] + dist[v] + 1)
        # Look at row_counts & col_counts of vertices in comp!
        rc_set = Counter(tuple(sorted(Counter(x for x, y in coords(m)).values())) for m in comp)
        # For bipartite comps, check what distinguishes left vs right side (e.g., sum x, sum y, row indices, or sorted row/col multiset!)
        color = {comp[0]: 0}; q = deque([comp[0]]); bip = True
        while q:
            u = q.popleft()
            for v in five_adj[u]:
                if v not in color: color[v] = 1 - color[u]; q.append(v)
                elif color[v] == color[u]: bip = False
        print(f"  Comp {ci:2d} (|V|={len(comp):4d}, trans_orbs={len(comp)//49:2d}, bip={str(bip):5s}, min_odd={min_odd}): row_cnt_shapes={dict(rc_set)}")
        if ci == 22:
            print(f"    Comp 22 trans_reps (5 of them!):")
            for rep in trans_reps:
                cs = coords(rep)
                # Check edge shifts inside Comp 22!
                edges_to = []
                for v in five_adj[rep]:
                    # find which trans_rep v is a shift of
                    for ri, r2 in enumerate(trans_reps):
                        for dx in range(7):
                            for dy in range(7):
                                if shift(r2, dx, dy) == v:
                                    edges_to.append((ri, (dx, dy)))
                print(f"      rep={cs} -> edges(to_rep, shift)={edges_to}")
            # Wait! Check EVERY 7-cycle test on Comp 22 shifts: why is min_odd >= 9 (namely 9 or 11)?!
            # Wait: check what dx+dy or (a*dx + b*dy) mod 7 EVERY edge of Comp 22 adds!
            print(f"    Notice: Comp 22 has ONLY 5 translation orbits x 49 = 245 vertices!")

    # 2. Prove M=34 in C_7^3 impossible via exact 2-band compatibility on |I_t| in {4,5,6}!
    # Remember: we proved analytically in 1 line that EVERY M >= 34 set has s_t in {4,5,6} for ALL t in Z_7!
    # Check what edges exist in (set4 U set5 U set6) for sum >= 9 (b_t in {9, 10}) AND sum >= 8 (b_t in {8,9,10})!
    set4 = set(all_sets[4]); set5 = set(all_sets[5]); set6 = set(all_sets[6])
    # Wait: even simpler! In ANY M=34 set, sum_{t=0}^6 b_t = 68 => either:
    #   Case A: six 10s + one 8  => a PATH of 7 vertices in five_adj (wait: 6 consecutive 10s = 7 vertices I_0..I_6? NO, 6 edges = 7 vertices, Wait: (5,5,5,5,5,5,4)? No! If one band is 8, and ALL OTHER 6 BANDS are 10:
    #     either s=(5,5,5,5,5,5,4) -> bands = [10,10,10,10,10,9,9] (ONLY FIVE 10s + two 9s! NOT six 10s!)
    #     OR s=(4,6,4,6,4,6,4) -> bands = [10,10,10,10,10,10,8] (SIX 10s between 4 and 6, and ONE 8=(4,4)!))
    # Let's test BOTH Case A ((4,6)^3 + 4 -> 6 consecutive (4,6) edges!) AND Case B (any 7-cycle in G_{>=9} + <=1 edge of weight 8, i.e., ANY 7-cycle with sum(weights) >= 68 over {4,5,6})!
    # Wait: building full edges on 486k + 230k + 63k sets is big if careless, SO build ONLY adjacency from all_sets[10] (980 sets -> tiny!) and all_sets[9] (81k sets)!
    adj10_46 = defaultdict(list)  # 4 <-> 6 via 10-sets
    for m10 in all_sets[10]:
        el = [i for i in range(49) if (m10 >> i) & 1]
        for comb in combinations(el, 4):
            u = 0
            for i in comb: u |= (1 << i)
            v = m10 ^ u
            if u in set4 and v in set6:
                adj10_46[u].append(v); adj10_46[v].append(u)
    print(f"\n=== 2. CASE A FOR M=34: (4,6)-ALTERNATING 10-CHAINS ===", flush=True)
    # Count max path length in adj10_46 (4-6-4-6-4-6-4) and check if ends (4,4) can be non-adjacent in C_7^3!
    # Wait: how many vertices in adj10_46?
    deg4 = [len(adj10_46[u]) for u in adj10_46 if u in set4]
    deg6 = [len(adj10_46[u]) for u in adj10_46 if u in set6]
    print(f"  |V4 in 10-sets|={len(deg4)}, |V6 in 10-sets|={len(deg6)}, max_deg4={max(deg4) if deg4 else 0}, max_deg6={max(deg6) if deg6 else 0}")
    # Check 4-6-4-6-4-6-4 chains (6 edges of size 10): are ANY two ends (u0, u6) compatible (sum=8 IS in C_7^2)?
    # Notice: let's check connected components of adj10_46 first!
    seen46 = set(); c46_sizes = []
    for u in adj10_46:
        if u in seen46: continue
        q = deque([u]); seen46.add(u); sz = 0
        while q:
            x = q.popleft(); sz += 1
            for y in adj10_46[x]:
                if y not in seen46: seen46.add(y); q.append(y)
        c46_sizes.append(sz)
    print(f"  adj10_46 component count={len(c46_sizes)}, top sizes={sorted(c46_sizes, reverse=True)[:10]}")
    # Check if ANY 7-cycle exists with six 10-edges in adj10_46 + one 8-edge (non-adj 4-sets)!
    # Precompute neighbor mask for each u in C_7^2
    nbr_mask = {}
    for u in set4:
        if u not in adj10_46: continue
        nm = u
        for i in range(49):
            if (u >> i) & 1: nm |= adj[i]
        nbr_mask[u] = nm
    # Enumerate 6-edge paths starting from one trans rep of V4!
    def shift49(m, dx, dy):
        nm = 0
        for i in range(49):
            if (m >> i) & 1:
                nm |= (1 << (7 * ((i // 7 + dx) % 7) + ((i % 7 + dy) % 7)))
        return nm
    v4_reps = []
    seen_r = set()
    for u in nbr_mask:
        if u in seen_r: continue
        v4_reps.append(u)
        for dx in range(7):
            for dy in range(7): seen_r.add(shift49(u, dx, dy))
    # Count 6-step paths from v4_reps whose start and end are compatible (no edge in C_7^2)!
    n_34_caseA = 0
    for u0 in v4_reps:
        # 6 steps: u0(4)->v1(6)->u2(4)->v3(6)->u4(4)->v5(6)->u6(4)
        cur = [u0]
        for _ in range(3):
            nxt6 = set()
            for a in cur:
                for b in adj10_46[a]: nxt6.add(b)
            nxt4 = set()
            for b in nxt6:
                for c in adj10_46[b]: nxt4.add(c)
            cur = nxt4
        nm0 = nbr_mask[u0]
        for u6 in cur:
            if (nm0 & u6) == 0:
                n_34_caseA += 1
    print(f"  v4_reps={len(v4_reps)}, compatible (4,6,4,6,4,6,4) 34-cycles (Case A) = {n_34_caseA}!", flush=True)

analyze_five_adj_invariant_and_34()
