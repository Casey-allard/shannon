#!/usr/bin/env python3
r"""
Cycle 2 Part 5:
1. Inspect Comp 0 (4704 nodes, bipartite!) and Comp 4 (2450 nodes, bipartite!) of five_adj in C_7^2:
   What exact invariant separates bipartition col=0 vs col=1?!
2. Build exact Aut(C_7^2)-orbit 7-cycle transfer bound on C_7^3 (all IS of C_7^2 of size s<=10? Wait: check count of Aut-orbits!)
   and check Tr(T^7) / max 7-cycle on C_7^3 (vs C_5^3, C_5^4)!
"""

import math
import time
from collections import Counter, defaultdict
from itertools import combinations, product

import numpy as np

OUTDIR = "/home/callard/shannon/research/02_discovery_stages/stage16/wedge2_d4"


def crack_bipartition_five_adj():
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

    seen = {}
    comps = []
    for st in five_adj:
        if st in seen: continue
        q = [st]; seen[st] = len(comps); col = {st: 0}; is_bip = True
        while q:
            u = q.pop()
            for w in five_adj[u]:
                if w not in seen:
                    seen[w] = seen[st]; col[w] = 1 - col[u]; q.append(w)
                elif col[w] == col[u]:
                    is_bip = False
        comps.append((col, is_bip))
    comps.sort(key=lambda x: -len(x[0]))

    print(f"=== 1. CRACKING BIPARTITE COMPONENTS OF FIVE_ADJ ({time.perf_counter()-t0:.2f}s) ===", flush=True)
    for ci in (0, 4):
        col, is_bip = comps[ci]
        # Compare col=0 vs col=1 nodes across:
        #   - vertex union of col=0 vs col=1!
        #   - row sums / col sums / coset sums!
        #   - number of edges in 5-set? (0 always)
        #   - shared 10-set orbit?
        u_masks = [0, 0]
        row_profs = [Counter(), Counter()]
        col_profs = [Counter(), Counter()]
        deg_hists = [Counter(), Counter()]
        coset12 = [Counter(), Counter()]
        for u, c in col.items():
            u_masks[c] |= u
            pts = [(v // 7, v % 7) for v in range(49) if (u >> v) & 1]
            rc = tuple(sum(1 for r0, _ in pts if r0 == k) for k in range(7))
            cc = tuple(sum(1 for _, c0 in pts if c0 == k) for k in range(7))
            row_profs[c][rc] += 1
            col_profs[c][cc] += 1
            deg_hists[c][len(five_adj[u])] += 1
            c12 = tuple(sum(1 for r0, c0 in pts if (c0 - 2*r0) % 7 == k) for k in range(7))
            coset12[c][c12] += 1
        print(f"  Comp {ci} (size={len(col)}, bip={is_bip}):")
        print(f"    |union(col=0)|={u_masks[0].bit_count()}, |union(col=1)|={u_masks[1].bit_count()}, |inter|={(u_masks[0]&u_masks[1]).bit_count()}")
        print(f"    deg_hist col0={dict(deg_hists[0])} vs col1={dict(deg_hists[1])}")
        print(f"    row_profs overlap: {len(set(row_profs[0]) & set(row_profs[1]))} / ({len(row_profs[0])}, {len(row_profs[1])})")
        print(f"    col_profs overlap: {len(set(col_profs[0]) & set(col_profs[1]))} / ({len(col_profs[0])}, {len(col_profs[1])})")
        print(f"    coset12 overlap: {len(set(coset12[0]) & set(coset12[1]))} / ({len(coset12[0])}, {len(coset12[1])})")
        # Print one example from col=0 and its neighbor in col=1
        u0 = next(u for u, c in col.items() if c == 0)
        w0 = next(iter(five_adj[u0]))
        p0 = [(v // 7, v % 7) for v in range(49) if (u0 >> v) & 1]
        p1 = [(v // 7, v % 7) for v in range(49) if (w0 >> v) & 1]
        print(f"    example u0(col=0): {p0}")
        print(f"    example w0(col=1): {p1}")
        # Check which vertices of 7x7 ONLY appear in col=0 vs col=1!
        only0 = [(v // 7, v % 7) for v in range(49) if ((u_masks[0] & ~u_masks[1]) >> v) & 1]
        only1 = [(v // 7, v % 7) for v in range(49) if ((u_masks[1] & ~u_masks[0]) >> v) & 1]
        print(f"    only_in_col0 ({len(only0)}): {only0[:12]}")
        print(f"    only_in_col1 ({len(only1)}): {only1[:12]}")


def check_c7_2_orbit_transfer():
    """
    Build exact Aut(C_7^2)-orbit count and check if a coarsened transfer matrix over C_7^2
    is fast! Wait: 1,796,859 IS / 392 ~ 4,600 orbits!
    Better yet: for ALL s in {4, 5, 6} (since s_t >= 7 forces neighbors <= 3 -> sum in 3 slices <= 13,
    or s_t <= 3 forces avg <= 4.71!):
    Wait: can we count Aut-orbits of size 4, 5, 6 AND check how fast Tr(T^7) runs?
    First just count Aut-orbits by size s=0..10 using fast canonicalization!
    """
    t0 = time.perf_counter()
    nbr = [0] * 49
    for r0 in range(7):
        for c0 in range(7):
            mask = 0
            for dr, dc in product((-1, 0, 1), repeat=2):
                mask |= 1 << (((r0 + dr) % 7) * 7 + ((c0 + dc) % 7))
            nbr[r0 * 7 + c0] = mask

    # Wait: Instead of calling 392 perms on 1.8M sets, ONLY build from s=0..10 by canonicalizing? Still 1.8M*392 is 700M ops (too slow in pure Python).
    # Instead, let's check a COARSENED 2D signature:
    # What if we classify a 2D slice S subset C_7^2 by its (sorted_row_counts, sorted_col_counts, |N[S]|)? No,
    # Wait: Look at crack_bipartition_five_adj output FIRST! If |union(col=0)| vs |union(col=1)| is disjoint or has a crystal rule, THAT IS WAY BETTER!
    pass


def main():
    crack_bipartition_five_adj()


if __name__ == "__main__":
    main()
