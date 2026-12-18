#!/usr/bin/env python3
r"""
Cycle 2 Part 4:
1. Crack WHY C_7^3's five_adj has 24 components (18 bipartite, 0 7-cycles): inspect component invariants!
2. Compute exact Aut(C_7^2)-orbit 7-cycle transfer bound (max weight / Tr(T^7)^{1/7}) on C_7^3 (for s=0..10, or s in {4,5,6}!)
   AND test a coarsened non-enumerative invariant (e.g. sublattice coset counts / blocking shadow) on C_7^3 & C_7^4!
3. Check C_7^4: in Grid2401 + 1-slice symmetry breaking, what invariant of a single 16-slice kills 112?
"""

import json
import math
import os
import time
from collections import Counter, defaultdict
from itertools import combinations, product

import numpy as np

OUTDIR = "/home/callard/shannon/research/02_discovery_stages/stage16/wedge2_d4"


def inspect_five_adj_components():
    t0 = time.perf_counter()
    nbr = [0] * 49
    for r0 in range(7):
        for c0 in range(7):
            mask = 0
            for dr, dc in product((-1, 0, 1), repeat=2):
                mask |= 1 << (((r0 + dr) % 7) * 7 + ((c0 + dc) % 7))
            nbr[r0 * 7 + c0] = mask

    all_10 = []
    def dfs10(start, rem, avail, cur):
        if rem == 0: all_10.append(cur); return
        if avail.bit_count() < rem: return
        mv = avail >> start
        while mv:
            lsb = mv & -mv; v = start + lsb.bit_length() - 1
            dfs10(v + 1, rem - 1, avail & ~nbr[v], cur | (1 << v))
            mv ^= lsb
    dfs10(0, 10, (1 << 49) - 1, 0)

    five_adj = defaultdict(set)
    for mask in all_10:
        pts = [v for v in range(49) if (mask >> v) & 1]
        for comb in combinations(range(10), 5):
            a = 0
            for idx_c in comb: a |= (1 << pts[idx_c])
            five_adj[a].add(mask ^ a)

    # Check components & inspect invariants of vertices in each component!
    seen = {}
    comps = []
    for st in five_adj:
        if st in seen: continue
        q = [st]; seen[st] = len(comps); nodes = []
        col = {st: 0}; is_bip = True
        while q:
            u = q.pop(); nodes.append(u)
            for w in five_adj[u]:
                if w not in seen:
                    seen[w] = seen[st]; col[w] = 1 - col[u]; q.append(w)
                elif col[w] == col[u]:
                    is_bip = False
        comps.append((nodes, is_bip))
    comps.sort(key=lambda x: -len(x[0]))
    print(f"=== 1. FIVE_ADJ COMPONENT INVARIANTS ({time.perf_counter()-t0:.2f}s) ===")
    for ci, (nodes, is_bip) in enumerate(comps[:8]):
        # Check invariants of nodes[0] and across component:
        # 1) sum of coords mod 7? 2) x + 2y mod 7 coset histogram? 3) row counts / col counts? 4) |N[a]|?
        u0 = nodes[0]
        pts0 = [(v // 7, v % 7) for v in range(49) if (u0 >> v) & 1]
        # Check if union of all nodes in component covers < 49 vertices (e.g. a fixed 10-set or 14-set?)
        union_mask = 0
        for u in nodes: union_mask |= u
        blk_sizes = Counter(bin(sum(nbr[v] for v in range(49) if (u >> v) & 1) if False else 0) for u in nodes[:1])
        # Actual blocked set size |N[u]|
        bsizes = []
        for u in nodes[:50]:
            bm = 0
            for v in range(49):
                if (u >> v) & 1: bm |= nbr[v]
            bsizes.append(bm.bit_count())
        # Check longest odd cycle / spectral radius in non-bipartite components!
        max_c7 = False
        if not is_bip:
            # exact check if ANY 7-cycle in this component
            for u in nodes[:50]:
                reach = {u}
                for _ in range(7):
                    nxt = set()
                    for x in reach: nxt.update(five_adj[x])
                    reach = nxt
                if u in reach:
                    max_c7 = True; break
        print(f"  Comp {ci:2d}: size={len(nodes):4d}, bip={str(is_bip):5s}, |union_verts|={union_mask.bit_count():2d}, |N[u]|_range=[{min(bsizes)},{max(bsizes)}], sample_has_C7={max_c7}")
        if union_mask.bit_count() <= 20:
            upts = [(v // 7, v % 7) for v in range(49) if (union_mask >> v) & 1]
            print(f"    union_verts={upts}")

    # Check ALL non-bipartite components exhaustively for 7-cycles & odd cycles!
    for ci, (nodes, is_bip) in enumerate(comps):
        if is_bip: continue
        # Build adjacency matrix of component (max size <= 4704? No, let's check sizes!)
        nset = set(nodes)
        # Check min odd cycle length via BFS from first 100 nodes!
        min_odd = 999
        has_7 = False
        for u in nodes:
            # BFS levels
            dist = {u: 0}
            q = [u]
            qi = 0
            while qi < len(q):
                x = q[qi]; qi += 1
                dx = dist[x]
                if dx >= 4: break
                for y in five_adj[x]:
                    if y not in dist:
                        dist[y] = dx + 1; q.append(y)
                    elif (dx + dist[y] + 1) % 2 == 1:
                        min_odd = min(min_odd, dx + dist[y] + 1)
        print(f"  Non-bip Comp {ci}: size={len(nodes)}, min_odd_cycle={min_odd}")


def compute_c7_3_orbit_transfer_bound():
    """
    Exact coarsened transfer over Aut(C_7^2)-orbits? Wait: let's check how many Aut(C_7^2)-orbits
    exist for IS of size s in {0..10} in C_7^2, OR even faster:
    Compute the MAX 7-cycle weight in C_7^3 using coarsened 2D-slice states!
    Wait: What if we classify EVERY IS I_t subset C_7^2 of size s in {3,4,5,6,7}
    by its (row_profile_sorted, col_profile_sorted, |N[I_t]|, diag_coset_profile)?
    Wait: FIRST let's count TOTAL IS of C_7^2 up to Aut(C_7^2) by size s=0..10!
    """
    t0 = time.perf_counter()
    nbr = [0] * 49
    for r0 in range(7):
        for c0 in range(7):
            mask = 0
            for dr, dc in product((-1, 0, 1), repeat=2):
                mask |= 1 << (((r0 + dr) % 7) * 7 + ((c0 + dc) % 7))
            nbr[r0 * 7 + c0] = mask

    # Count total IS of C_7^2 of ALL sizes using simple backtracking!
    cnt_by_sz = [0] * 11
    def dfs(start, sz, avail):
        cnt_by_sz[sz] += 1
        mv = avail >> start
        while mv:
            lsb = mv & -mv; v = start + lsb.bit_length() - 1
            dfs(v + 1, sz + 1, avail & ~nbr[v])
            mv ^= lsb
    dfs(0, 0, (1 << 49) - 1)
    print(f"\n=== 2. TOTAL INDEPENDENT SETS IN C_7^2 ({time.perf_counter()-t0:.2f}s) ===", flush=True)
    for sz, cnt in enumerate(cnt_by_sz):
        print(f"  s={sz:2d}: {cnt:7d} sets", flush=True)
    print(f"  TOTAL IS in C_7^2 = {sum(cnt_by_sz)}", flush=True)


def main():
    inspect_five_adj_components()
    compute_c7_3_orbit_transfer_bound()


if __name__ == "__main__":
    main()
