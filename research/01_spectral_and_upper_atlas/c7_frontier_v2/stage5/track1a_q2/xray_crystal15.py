#!/usr/bin/env python3
"""Deep X-Ray of the newly discovered |S1|=15, |S2|=228 367-crystal in C_7^5!"""
import numpy as np
from collections import Counter, defaultdict

N5 = 16807
coords = np.zeros((N5, 5), dtype=np.int8)
for v in range(N5):
    t = v
    for i in range(4, -1, -1):
        coords[v, i] = t % 7
        t //= 7

def is_close(u, v):
    d = (coords[u] - coords[v]) % 7
    return bool(np.all((d == 0) | (d == 1) | (d == 6)))

def load_set(path):
    with open(path) as f:
        return sorted(int(x) for x in f.read().split())

def xray(name, S):
    print(f"\n================ X-RAY: {name} ================")
    assert len(S) == len(set(S)), "DUPLICATES!"
    n = len(S)
    # 1. Exact standalone independence check
    C = coords[S]
    edges = 0
    for i in range(n):
        d = (C[i+1:] - C[i]) % 7
        ok = np.all((d == 0) | (d == 1) | (d == 6), axis=1)
        edges += int(np.sum(ok))
    print(f"Size = {n} | Exact zero-edge check: edges = {edges} ({'PASS' if edges == 0 else 'FAIL'})")

    # 2. Compute deg_S(u) for all u in Z_7^5
    inS = np.zeros(N5, dtype=bool)
    inS[S] = True
    deg = np.zeros(N5, dtype=np.int16)
    bl = np.full(N5, -1, dtype=np.int32)
    # Build offsets
    offs = []
    for d0 in (-1,0,1):
      for d1 in (-1,0,1):
        for d2 in (-1,0,1):
          for d3 in (-1,0,1):
            for d4 in (-1,0,1):
              if (d0,d1,d2,d3,d4) != (0,0,0,0,0):
                offs.append((d0,d1,d2,d3,d4))
    offs = np.array(offs, dtype=np.int32)
    coords32 = coords.astype(np.int32)
    for v in S:
        nb = (coords32[v] + offs) % 7
        idx = nb[:,0]*2401 + nb[:,1]*343 + nb[:,2]*49 + nb[:,3]*7 + nb[:,4]
        deg[idx] += 1
        bl[idx] = v
    hist = Counter(int(deg[u]) for u in range(N5) if not inS[u])
    print("Blocker deg histogram (outside S):", sorted(hist.items()))

    # 3. Analyze S1(S)
    s1_verts = [u for u in range(N5) if (not inS[u]) and deg[u] == 1]
    print(f"|S1(S)| = {len(s1_verts)}")
    by_bl = defaultdict(list)
    for u in s1_verts:
        by_bl[int(bl[u])].append(u)
    print(f"Unique blockers in S1: {len(by_bl)} | counts per blocker: {Counter(len(v) for v in by_bl.values())}")
    for b_v, us in sorted(by_bl.items()):
        bc = tuple(int(x) for x in coords[b_v])
        ucs = [(u, tuple(int(x) for x in coords[u]), tuple(int((coords[u][k]-coords[b_v][k])%7) for k in range(5))) for u in us]
        print(f"  blocker {b_v:5d} {bc} -> {len(us)} S1 moves: {[(u, diff) for u,_,diff in ucs]}")

    # 4. S1 conflict graph (both graph adjacency and shared-blocker adjacency!)
    m = len(s1_verts)
    g_adj = [[False]*m for _ in range(m)]
    full_adj = [[False]*m for _ in range(m)]
    for i in range(m):
        for j in range(i+1, m):
            ge = is_close(s1_verts[i], s1_verts[j])
            be = (bl[s1_verts[i]] == bl[s1_verts[j]])
            g_adj[i][j] = g_adj[j][i] = ge
            full_adj[i][j] = full_adj[j][i] = (ge or be)
    # Connected components under full_adj
    vis = [False]*m
    comps = []
    for i in range(m):
        if not vis[i]:
            q = [i]; vis[i] = True; comp = []
            while q:
                x = q.pop(); comp.append(x)
                for y in range(m):
                    if full_adj[x][y] and not vis[y]:
                        vis[y] = True; q.append(y)
            comps.append(comp)
    print(f"S1 full-conflict (edge OR same-blocker) components ({len(comps)}):")
    for ci, comp in enumerate(comps):
        n_ge = sum(1 for a in range(len(comp)) for b in range(a+1, len(comp)) if g_adj[comp[a]][comp[b]])
        n_be = sum(1 for a in range(len(comp)) for b in range(a+1, len(comp)) if bl[s1_verts[comp[a]]] == bl[s1_verts[comp[b]]])
        n_bl = len(set(int(bl[s1_verts[x]]) for x in comp))
        # Exact alpha(comp)
        k = len(comp)
        best_a = 0
        for mask in range(1, 1<<k):
            ok = True
            bits = [comp[b] for b in range(k) if (mask>>b)&1]
            if len(bits) <= best_a: continue
            for a in range(len(bits)):
                for b in range(a+1, len(bits)):
                    if full_adj[bits[a]][bits[b]]:
                        ok = False; break
                if not ok: break
            if ok: best_a = len(bits)
        print(f"  comp {ci}: size={k}, uniq_blockers={n_bl}, graph_edges={n_ge}, same_bl_edges={n_be}, alpha={best_a}")

    # 5. Exact 2-side matching b_2side on S1 (M_A, M_B disjoint ind sets, disjoint blocker sets!)
    # AND check chromatic number / q=3 (3-side independent sets with disjoint blockers OR shared blockers!)
    # Notice: for q=3 on a single crystal S, if blocker b has TWO moves u1, u2 with u1 ~ u2:
    # State 0 uses b; State 1 uses u1; State 2 uses u2!! That's a 3-STATE PORT AT A SINGLE SITE!!
    # Check exact maximum 2-side and 3-side assignments per component!
    tot_alpha = 0
    tot_2side_disj_bl = 0
    tot_2side_shared_bl = 0
    tot_3state_sites = 0
    for comp in comps:
        k = len(comp)
        # Valid independent sets of moves in comp (under full_adj)
        ind_sets = []
        for mask in range(1<<k):
            bits = [comp[b] for b in range(k) if (mask>>b)&1]
            ok = True
            for a in range(len(bits)):
                for b in range(a+1, len(bits)):
                    if full_adj[bits[a]][bits[b]]:
                        ok = False; break
                if not ok: break
            if ok:
                bl_set = frozenset(int(bl[s1_verts[x]]) for x in bits)
                ind_sets.append((mask, len(bits), bl_set))
        tot_alpha += max(sz for _, sz, _ in ind_sets)
        # Max |M_A| + |M_B| with disjoint blocker sets (giving I_A = (S\B_A)U M_A, I_B = (S\B_B)U M_B at dist |M_A|+|M_B|!)
        best2_disj = 0
        best2_any = 0
        for m1, s1, b1 in ind_sets:
            for m2, s2, b2 in ind_sets:
                if (m1 & m2) == 0:
                    # Wait: I_A = (S\b1) U M1, I_B = (S\b2) U M2.
                    # Symmetric difference distance |I_A \ I_B| = |b1 \ b2| + |M1| = |b1 U b2|?
                    # Specifically, vertices in I_A \ I_B are M1 U (b2 \ b1), size = |M1| + |b2 \ b1| = |b1 U b2|!!
                    # Wait: if a blocker b is in BOTH b1 and b2, then I_A uses u1 and I_B uses u2 (and NEITHER uses b!),
                    # so b is dropped from BOTH, and (u1, u2) is a port pair! Size of H = |M1| + |b2\b1| = |b1 U b2|!
                    dist = len(b1 | b2)
                    if dist > best2_any: best2_any = dist
                    if b1.isdisjoint(b2) and (s1 + s2) > best2_disj:
                        best2_disj = s1 + s2
        tot_2side_disj_bl += best2_disj
        tot_2side_shared_bl += best2_any
        # Max 3-state (I0=S, I1=(S\b1)UM1, I2=(S\b2)UM2) total moves |M1|+|M2| with disjoint moves
        best3 = max(s1 + s2 for m1, s1, _ in ind_sets for m2, s2, _ in ind_sets if (m1 & m2) == 0)
        tot_3state_sites += best3
    print(f"EXACT S1 PORT METRICS: alpha(S1)={tot_alpha} | b_2side(disj bl)={tot_2side_disj_bl} | b_2side(shared bl!)={tot_2side_shared_bl} | 3-state total moves={tot_3state_sites}")

    # 6. Coordinate marginals & difference spectrum
    for d in range(5):
        print(f"  coord[{d}] hist:", dict(sorted(Counter(int(x) for x in C[:, d]).items())))

base = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2"
xray("ref367 (base_X)", load_set(f"{base}/base_X.txt"))
xray("CRYSTAL367_tid6_s1_11", load_set(f"{base}/CRYSTAL367_tid6_s1_11_s2_228.txt"))
xray("CRYSTAL367_tid6_s1_13", load_set(f"{base}/CRYSTAL367_tid6_s1_13_s2_228.txt"))
xray("CRYSTAL367_tid6_s1_15", load_set(f"{base}/CRYSTAL367_tid6_s1_15_s2_228.txt"))
