#!/usr/bin/env python3
"""
Cycle 3 Part 1: Conceptual Theorem for C_7^3 (alpha = 33 < 35 = (7/2)*10)!
1. Classify all 3 Aut(C_7^2)-orbits of 10-sets, all 24 components of five_adj, and find the EXACT
   combinatorial / modular invariant explaining why 18 comps are bipartite and 6 have min_odd_cycle >= 9 (0 7-cycles!).
2. Extend to size 34 (b_t in {9, 10} with sum b_t = 68 -> at least 5 of the 7 2-bands have size 10, <=2 have size 9)!
   Check exact max-weight 7-cycle on (4,5,6)-sets using 2-band compatibility (without full 343-var SAT) -> prove <= 33!
3. Check the C_5^3 -> C_5^4 contrast (why C_5^2 4-sets DO have 5-cycles in four_adj -> 25 exact!).
"""

import time
from collections import Counter, defaultdict, deque
from itertools import combinations, product

def all_indep_sets_c7_2():
    pts = list(product(range(7), repeat=2))
    idx = {p: i for i, p in enumerate(pts)}
    adj = [0] * 49
    for i, p in enumerate(pts):
        mask = 0
        for j, q in enumerate(pts):
            if i != j and all(min((p[k] - q[k]) % 7, (q[k] - p[k]) % 7) <= 1 for k in range(2)):
                mask |= (1 << j)
        adj[i] = mask

    # Recursive Bron-Kerbosch / DFS collecting independent sets grouped by size
    by_size = defaultdict(list)
    def dfs(v, mask, cur_mask, sz):
        if v == 49:
            by_size[sz].append(cur_mask)
            return
        # Option 1: skip v
        dfs(v + 1, mask, cur_mask, sz)
        # Option 2: take v if allowed
        if not (mask & (1 << v)):
            dfs(v + 1, mask | adj[v] | (1 << v), cur_mask | (1 << v), sz + 1)

    # Wait: 1,796,859 total IS -> collecting all takes ~1s, or row-by-row DP!
    # Row-by-row over 7 rows of C_7^1 (only 1+7+14+7 = 29 IS per row!) is 50x faster!
    row_is = []
    for mask in range(1 << 7):
        ok = True
        for i in range(7):
            if (mask & (1 << i)) and (mask & (1 << ((i + 1) % 7))):
                ok = False; break
        if ok:
            # neighborhood mask in adjacent row (within <=1 cyclically)
            nbr = 0
            for i in range(7):
                if mask & (1 << i):
                    for d in (-1, 0, 1):
                        nbr |= (1 << ((i + d) % 7))
            row_is.append((mask, nbr, mask.bit_count()))
    return pts, adj, row_is

def analyze_c7_3_theorem():
    t0 = time.perf_counter()
    pts, adj, row_is = all_indep_sets_c7_2()
    # Enumerate all 980 10-sets and 9-sets of C_7^2 cleanly using row_is!
    # Wait: even better, max size of 1 row is 3; max 2 adj rows sum <= 3!
    # Check all valid (r0..r6) combinations with sum(r_t) == 10 or 9 or 8, or just DP!
    sets_by_sz = {s: [] for s in (4, 5, 6, 9, 10)}
    # Fast recursion over 7 rows with suffix upper bound!
    # Note: remaining k rows have max sum (k//2)*3 + (3 if k%2==1 else 0), actually DP over (row, first_r, prev_r)
    compat = defaultdict(list)
    for i, (m1, n1, c1) in enumerate(row_is):
        for j, (m2, n2, c2) in enumerate(row_is):
            if (n1 & m2) == 0:
                compat[i].append(j)

    # Backtrack all 7-row IS of C_7^2? Total is 1,796,859, we only need sizes 4,5,6,9,10!
    # Wait: a 10-set has sum=10 across 7 rows -> max row sum 3, 2-row sum <= 3!
    # And a 4,5,6-set has sum<=6! Let's enumerate sizes 4,5,6,9,10 via branch-and-bound in <0.5s!
    all_sets = defaultdict(list)
    def rec(r, r0, prev, cur_bits, cur_sz, target_max):
        if r == 7:
            if prev in compat and r0 in compat[prev]:
                if cur_sz in (4, 5, 6, 9, 10):
                    all_sets[cur_sz].append(cur_bits)
            return
        # Max remaining from rows r..6: pairs of rows contribute <=3 each!
        rem = 7 - r
        max_rem = (rem // 2) * 3 + (3 if rem % 2 == 1 else 0)
        if cur_sz > 6 and cur_sz + max_rem < 9:
            return
        for nxt in compat[prev]:
            nsz = cur_sz + row_is[nxt][2]
            if nsz <= target_max:
                rec(r + 1, r0, nxt, cur_bits | (row_is[nxt][0] << (7 * r)), nsz, target_max)

    for r0 in range(len(row_is)):
        sz0 = row_is[r0][2]
        if sz0 <= 3:
            rec(1, r0, r0, row_is[r0][0], sz0, 10)
    print(f"Enumerated sets in {time.perf_counter()-t0:.2f}s: " + ", ".join(f"|I_{k}|={len(all_sets[k])}" for k in (4, 5, 6, 9, 10)), flush=True)

    # Analyze the 980 10-sets: how do they split into Aut(C_7^2)-orbits and (4,6) vs (5,5) bipartitions?
    # Build automorphism group of C_7^2: translations (7x7=49) * D_7^2? No, reflections (2x2) * swap (2) * translations (49) = 392! Wait: in C_7^2, Aut = D_7 wr S_2 = 14^2 * 2 = 392!
    perms_c72 = []
    for s0 in (1, -1):
        for s1 in (1, -1):
            for t0 in range(7):
                for t1 in range(7):
                    for sw in (False, True):
                        p = [0] * 49
                        for x in range(7):
                            for y in range(7):
                                nx = (s0 * x + t0) % 7
                                ny = (s1 * y + t1) % 7
                                if sw: nx, ny = ny, nx
                                p[7 * x + y] = 7 * nx + ny
                        perms_c72.append(p)

    def canon(mask):
        best = mask
        # Wait: checking 392 perms on 980 masks = 384k ops (~0.1s? let's map bits!)
        pts_m = [i for i in range(49) if (mask >> i) & 1]
        for p in perms_c72:
            nm = 0
            for i in pts_m:
                nm |= (1 << p[i])
            if nm < best: best = nm
        return best

    orbs10 = defaultdict(list)
    for m10 in all_sets[10]:
        orbs10[canon(m10)].append(m10)
    print(f"\n=== 10-SETS OF C_7^2: {len(all_sets[10])} sets, {len(orbs10)} Aut-orbits ===", flush=True)
    for oi, (rep, lst) in enumerate(orbs10.items()):
        coords = [(i // 7, i % 7) for i in range(49) if (rep >> i) & 1]
        rows = Counter(x for x, y in coords); cols = Counter(y for x, y in coords)
        # Check Fourier/modular signature: e.g., x+2y mod 7, x+3y mod 7, coset!
        print(f"  Orbit {oi}: size={len(lst)}, rep={coords}")
        print(f"    row_counts={sorted(rows.values())}, col_counts={sorted(cols.values())}")
        # Check pairwise distances or lattice basis!
        diffs = set()
        for a in coords:
            for b in coords:
                if a != b:
                    diffs.add(((b[0]-a[0])%7, (b[1]-a[1])%7))
        # Check residue distributions mod 7 of a*x + b*y
        for a, b in ((1,2), (1,3), (2,1), (3,1)):
            cnt = Counter((a*x + b*y) % 7 for x, y in coords)
            if len(cnt) <= 5:
                print(f"    ({a}x+{b}y)%7 = {dict(sorted(cnt.items()))}")

    # Now inspect the 24 components of five_adj (60,760 5-sets participating in 10-sets)!
    # A 5-set S5 participates in a 10-set iff S5 is a subset of some m10 in all_sets[10], AND S5 adj S5' iff (S5 | S5') in all_sets[10]!
    # Even simpler: check what distinguishes the 6 non-bipartite components of five_adj from the 18 bipartite ones!
    five_adj = defaultdict(set)
    edge_orbs = Counter()
    orb_id_of_m10 = {}
    for oi, (rep, lst) in enumerate(orbs10.items()):
        for m10 in lst: orb_id_of_m10[m10] = oi

    for m10 in all_sets[10]:
        oi = orb_id_of_m10[m10]
        el = [i for i in range(49) if (m10 >> i) & 1]
        for comb in combinations(el, 5):
            a = 0
            for i in comb: a |= (1 << i)
            b = m10 ^ a
            five_adj[a].add(b)
            five_adj[b].add(a)
            edge_orbs[oi] += 1

    nodes5 = list(five_adj.keys())
    print(f"\n=== FIVE_ADJ GRAPH: |V|={len(nodes5)}, edges={sum(len(v) for v in five_adj.values())//2} ===", flush=True)
    # Wait: check which 10-set orbit each component's edges belong to!!
    seen = set(); comps = []
    for u in nodes5:
        if u in seen: continue
        q = deque([u]); seen.add(u); comp = [u]
        while q:
            x = q.popleft()
            for y in five_adj[x]:
                if y not in seen: seen.add(y); q.append(y); comp.append(y)
        comps.append(comp)
    comps.sort(key=len, reverse=True)
    for ci, comp in enumerate(comps):
        # check bipartiteness + which 10-set orbits occur inside comp + invariant (e.g. which 2-bands / coordinates mod 7)!
        color = {comp[0]: 0}; q = deque([comp[0]]); bip = True
        while q:
            x = q.popleft()
            for y in five_adj[x]:
                if y not in color: color[y] = 1 - color[x]; q.append(y)
                elif color[y] == color[x]: bip = False
        orbs_in_comp = Counter(orb_id_of_m10[x | y] for x in comp for y in five_adj[x] if x < y)
        degs = Counter(len(five_adj[x]) for x in comp)
        if ci < 8 or not bip:
            # Check what (sum x, sum y) mod 7 or row/col parity distinguishes vertices!
            ex = [(i // 7, i % 7) for i in range(49) if (comp[0] >> i) & 1]
            print(f"  Comp {ci:2d}: |V|={len(comp):4d}, bip={str(bip):5s}, degs={dict(degs)}, 10-orbs={dict(orbs_in_comp)}, ex0={ex}")

    # WAIT: What about M = 34 in C_7^3?!
    # Sum of 7 2-bands is 2*34 = 68 = 7*10 - 2.
    # Possible band-size multisets (each b_t <= 10):
    #   [10,10,10,10,10,10,8] (6 consecutive 10s!) or [10,10,10,10,10,9,9] (5 consecutive 10s!).
    # Look! In EVERY M=34 set, there is a path of >= 5 consecutive 10-bands (6 vertices I_0..I_5 in a 10-chain!),
    # OR EVEN SIMPLER: check max-weight 7-cycle over ALL (4,5,6)-sets in C_7^3?!
    # Wait: if s_t + s_{t+1} <= 10, can s_t ever be 7 or 8? If s_t = 7 => s_{t-1}, s_{t+1} <= 3, so two bands sum <= 10+10!
    # Wait: how many 10-sets split as (4,6) vs (5,5) vs (3,7) etc.? Let's check for M=34:
    # A 34-set CANNOT have any slice s_t <= 2? Wait: if s_t <= 2, remaining 6 slices are P_6 x C_7^2 -> max 3 * 10 = 30 -> sum <= 32 < 34!!
    # PROVED IN 1 LINE: for M >= 34, EVERY slice satisfies s_t >= 3! Wait: what if s_t = 3 -> P_6 max = 30 -> sum <= 33 < 34!!
    # PROVED IN 1 LINE: FOR M >= 34, EVERY SLICE HAS s_t in {4, 5, 6}! (Wait: if s_t >= 7 -> s_{t-1},s_{t+1} <= 3 -> contradiction since <=33!)
    # AND in {4, 5, 6} with s_t + s_{t+1} <= 10 summing to 34:
    # Either (5,5,5,5,5,5,4) OR (6,4,6,4,5,5,4) OR ...
    # WAIT: Let's check the EXACT component structure of (4,5,6)-sets where adjacent edges have sum in {9, 10} (or 8,9,10)!
    #Wait: sum = 34 => sum_{t} (s_t + s_{t+1}) = 68, and only pairs (4,5),(4,6),(5,5) can sum to 9 or 10!
    # In fact, check if ANY 6-chain of 10-bands (or 5-chain + two 9-bands) exists in C_7^3?!
    # Let's check directly on all_sets[4], all_sets[5], all_sets[6] in <=2s!
    adj9_10 = defaultdict(list) # Wait: just check 7-cycles in five_adj (already 0!) AND check paths of length 5 in five_adj!
    # Actually: for ANY M=34 with s_t in {4,5,6}, EVERY 6 is adjacent ONLY to 4s (since 6+5=11>10)!
    # Wait: if there are k vertices of size 6, they have k*2? No, each 6 needs neighbors <=4.
    # Let's count 4-6 pairs (10-sets split into 4+6) and 4-5, 5-5 pairs in <=2s!
    set5 = set(all_sets[5]); set4 = set(all_sets[4]); set6 = set(all_sets[6])
    # All pairs (u,v) with u in set4, v in set6 and (u|v) in set10:
    e46 = 0
    for m10 in all_sets[10]:
        el = [i for i in range(49) if (m10 >> i) & 1]
        for comb in combinations(el, 4):
            u = 0
            for i in comb: u |= (1 << i)
            v = m10 ^ u
            if u in set4 and v in set6: e46 += 1
    print(f"\n=== CHECK M=34 STRUCTURE: 10-sets splitting as (4,6) = {e46} ===", flush=True)
    # Check 9-sets!
    e45 = 0
    for m9 in all_sets[9]:
        el = [i for i in range(49) if (m9 >> i) & 1]
        for comb in combinations(el, 4):
            u = 0
            for i in comb: u |= (1 << i)
            v = m9 ^ u
            if u in set4 and v in set5: e45 += 1
    print(f"  9-sets splitting as (4,5) = {e45}", flush=True)

analyze_c7_3_theorem()
