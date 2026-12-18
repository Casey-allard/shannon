#!/usr/bin/env python3
r"""
Cycle 2 Part 1:
1. Dissect f_115_slabs vs f_seed_108 (which orbits carry the 0.2616 Period-2 surplus?) and test targeted cuts.
2. Build & test Coarsened 7-Cycle Slice-Transfer Matrix T (Tr(T^7) & max-weight 7-cycle) on C_7^3 (35 -> 33)
   and check zero excess on C_5^4 (25.0000).
3. Check C_7^4 D_2^4 x S_4 SA_2 size and test whether B_4^T S >= 1 (maximal IS) / B_4^T S >= 5 constrains G_S / f!
"""

import json
import math
import os
import time
from collections import Counter, defaultdict
from itertools import combinations, permutations, product

import highspy
import numpy as np

OUTDIR = "/home/callard/shannon/research/02_discovery_stages/stage16/wedge2_d4"


def build_orbit_system(n, d):
    orbits = {}
    orb_pts = []
    pt_to_orb = {}
    for pt in product(range(n), repeat=d):
        sig = tuple(sorted(min(x, n - x) for x in pt))
        if sig not in orbits:
            orbits[sig] = len(orb_pts)
            orb_pts.append([])
        oid = orbits[sig]
        orb_pts[oid].append(pt)
        pt_to_orb[pt] = oid
    sigs = [None] * len(orb_pts)
    for sig, oid in orbits.items():
        sigs[oid] = sig
    mults = np.array([len(ps) for ps in orb_pts], dtype=np.int32)
    m = len(sigs)
    K = np.zeros((m, m), dtype=np.float64)
    for o_xi in range(m):
        xi = orb_pts[o_xi][0]
        for o_z in range(m):
            s = 0.0
            for z in orb_pts[o_z]:
                dot = sum(xi[k] * z[k] for k in range(d)) % n
                s += math.cos(2.0 * math.pi * dot / n)
            K[o_xi, o_z] = s
    return sigs, orb_pts, pt_to_orb, mults, K


def dissect_f115_vs_f108():
    pts4 = []
    with open("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt") as f:
        for line in f:
            if line.strip():
                pts4.append(tuple(int(x) for x in line.split()))
    sigs, orb_pts, pt_to_orb, mults, K = build_orbit_system(7, 4)
    m = len(sigs)

    cnt = np.zeros(m, dtype=np.float64)
    for p in pts4:
        for q in pts4:
            cnt[pt_to_orb[tuple((p[k] - q[k]) % 7 for k in range(4))]] += 1.0
    f_seed = cnt / (len(pts4) * mults)

    is_edge = np.array([all(c <= 1 for c in sig) and sig != (0, 0, 0, 0) for sig in sigs], dtype=bool)
    a_by_k = {1: 33.0, 2: 10.0, 3: 3.0}
    slab_rows = [(np.array([sum(1.0 for pt in orb_pts[o] if all(pt[i] in (0, 1) for i in range(k))) for o in range(m)]), a_by_k[k]) for k in (1, 2, 3)]

    h = highspy.Highs()
    h.setOptionValue("output_flag", False); h.setOptionValue("threads", 1); h.setOptionValue("solver", "simplex")
    lb = np.zeros(m); ub = np.ones(m)
    for o in range(m):
        if sigs[o] == (0, 0, 0, 0): lb[o] = 1.0
        elif is_edge[o]: ub[o] = 0.0
    h.addCols(m, mults.astype(np.float64), lb, ub, 0, np.array([], np.int32), np.array([], np.int32), np.array([], np.float64))
    h.changeObjectiveSense(highspy.ObjSense.kMaximize)
    starts, idxs, vals, lo, hi = [], [], [], [], []
    for r in range(m):
        starts.append(len(idxs))
        for c in range(m):
            if abs(K[r, c]) > 1e-13: idxs.append(c); vals.append(K[r, c])
        lo.append(0.0); hi.append(highspy.kHighsInf)
    for coef, rhs in slab_rows:
        starts.append(len(idxs))
        for c in range(m):
            if abs(coef[c]) > 1e-13: idxs.append(c); vals.append(coef[c])
        lo.append(-highspy.kHighsInf); hi.append(rhs)
    h.addRows(len(lo), np.array(lo), np.array(hi), len(idxs),
              np.array(starts, np.int32), np.array(idxs, np.int32), np.array(vals, np.float64))
    h.run()
    f_115 = np.array(h.getSolution().col_value)

    print("=== 1. F_115_SLABS VS F_SEED_108 ORBIT SPECTRUM ===")
    diffs = []
    for o in range(m):
        diffs.append((f_115[o] - f_seed[o], mults[o] * (f_115[o] - f_seed[o]), sigs[o], mults[o], f_115[o], f_seed[o]))
    diffs.sort(key=lambda x: -x[1])
    print("  Top 10 orbits by MASS excess mult*(f_115 - f_108):")
    for df, dmass, sig, mult, v115, v108 in diffs[:10]:
        print(f"    sig={sig} mult={mult:3d}: f_115={v115:.4f}, f_108={v108:.4f}, dmass={dmass:+.3f}")
    diffs.sort(key=lambda x: -x[0])
    print("  Top 8 orbits by POINT excess (f_115 - f_108):")
    for df, dmass, sig, mult, v115, v108 in diffs[:8]:
        print(f"    sig={sig} mult={mult:3d}: f_115={v115:.4f}, f_108={v108:.4f}, diff={df:+.4f}")


def build_c7_3_transfer():
    """
    Coarsened 7-Cycle Slice-Transfer on C_7^3 (35 -> 33):
    1) Check exact Aut(C_7^2)-orbit graph of independent sets of size s in {0..10} -> wait: let's see how many orbits exist!
    2) EVEN MORE CONCEPTUAL: Check a coarsened invariant on C_7^2 that DOES NOT enumerate all IS of C_7^2,
       vs exact orbit-class transfer on C_7^2!
    Wait: On C_7^2 (49 verts), let's first test how many Aut(C_7^2)-orbits of size 4, 5, 6 exist and what
    7-cycle max weight / Tr(T^7) gives, AND see which tiny invariant of a slice drives 35 -> 33!
    """
    t0 = time.perf_counter()
    nbr = [0] * 49
    for r in range(7):
        for c in range(7):
            m = 0
            for dr in (-1, 0, 1):
                for dc in (-1, 0, 1):
                    m |= 1 << (((r + dr) % 7) * 7 + ((c + dc) % 7))
            nbr[r * 7 + c] = m

    # Enumerate Aut(C_7^2) = D_7 wr S_2 (size 392)
    aut2 = []
    for sr in (1, 6):
        for tr in range(7):
            for sc in (1, 6):
                for tc in range(7):
                    for sw in (0, 1):
                        mp = [0] * 49
                        for v in range(49):
                            r, c = v // 7, v % 7
                            r1, c1 = (sr * r + tr) % 7, (sc * c + tc) % 7
                            if sw: r1, c1 = c1, r1
                            mp[v] = r1 * 7 + c1
                        aut2.append(mp)

    # First check: why can't a 7x7 integer matrix r_{t, j} (row sums) be realizable in C_7^3 with sum = 35?
    # Let's enumerate ALL 5-sets of C_7^2? Wait: how many 5-sets exist in C_7^2? C(49,5)=1.9M, with edges maybe ~300k, orbits ~1000!
    # Wait: Instead of enumerating all 5-sets, let's check:
    # A pair (S_0, S_1) with |S_0|+|S_1| = 10 is a 10-set split! Earlier we found ONLY 980 10-sets in C_7^2!
    # And how many Aut(C_7^2)-orbits of 10-sets? Let's check!
    all_10 = []
    def dfs10(start, rem, avail, cur):
        if rem == 0:
            all_10.append(cur); return
        if avail.bit_count() < rem: return
        m = avail >> start
        while m:
            lsb = m & -m
            v = start + lsb.bit_length() - 1
            dfs10(v + 1, rem - 1, avail & ~nbr[v], cur | (1 << v))
            m ^= lsb
    dfs10(0, 10, (1 << 49) - 1, 0)
    orbs_10 = {}
    for mask in all_10:
        pts = [v for v in range(49) if (mask >> v) & 1]
        best = min(sum(1 << mp[v] for v in pts) for mp in aut2)
        orbs_10[best] = orbs_10.get(best, 0) + 1
    print(f"\n=== 2. C_7^2 -> C_7^3 TRANSFER ANATOMY ({time.perf_counter()-t0:.2f}s) ===")
    print(f"  10-sets in C_7^2: {len(all_10)} total, ONLY {len(orbs_10)} Aut-orbits!")

    # Wait: What about ALL subsets of size 5 inside ANY 10-set (to test if (5,5,5,5,5,5,5) can even exist via 10-sets)?
    # Actually, let's build the exact coarsened state-class transfer graph for:
    #   S_t subset C_7^2, coarsened by:
    #   Wait: What is a NON-ENUMERATIVE coarsening of C_7^2 -> C_7^3 that STILL drops below 35?!
    #   Let's check the 1D row-sum + column-sum coarsening FIRST, OR 7-slice LP of (r, c) counts + 2D-line compatibility!
    #   Wait: Let's test! In C_7^2, every vertex v=(r, c) maps to row r (7 buckets) or col c (7 buckets) or sublattice coset!
    #   Wait: What if we coarsen C_7^2 into a 7-vertex graph or 14-vertex graph?
    #   No! Remember: ANY quotient C_7^2 / L preserves vartheta! Let's check:
    #   What is the Aut-orbit transfer over ALL independent sets of C_7^2? No, wait: for size 4..6 how many?
    #   Even better: In ANY 35-set of C_7^3, every pair (S_t, S_{t+1}) MUST BE ONE OF THE 980 10-SETS!!
    #   Let's test THAT immediately: extract all (A, B) 5+5 splits of the 980 10-sets and check the transfer matrix of 5-sets!
    #   Wait: there are 980 * C(10,5) = 980 * 252 = 246,960 labeled (A, B) 5+5 edges!
    five_adj = defaultdict(set)
    for mask in all_10:
        pts = [v for v in range(49) if (mask >> v) & 1]
        for comb in combinations(range(10), 5):
            a = 0
            for idx_c in comb: a |= (1 << pts[idx_c])
            b = mask ^ a
            five_adj[a].add(b)
    print(f"  Distinct 5-sets participating in 10-sets: {len(five_adj)}")
    seen = {}
    comps = []
    odd_comps = 0
    bip_check = {}
    for st in five_adj:
        if st in seen: continue
        q = [st]; seen[st] = len(comps); bip_check[st] = 0; csz = 0; is_bip = True
        while q:
            u = q.pop(); csz += 1
            for w in five_adj[u]:
                if w not in seen:
                    seen[w] = seen[st]; bip_check[w] = 1 - bip_check[u]; q.append(w)
                elif bip_check[w] == bip_check[u]:
                    is_bip = False
        comps.append(csz)
        if not is_bip:
            odd_comps += 1
    comps.sort(reverse=True)
    print(f"  five_adj components: {len(comps)} (top 10 sizes: {comps[:10]}), non-bipartite comps={odd_comps}")
    has_tri = any(bool(five_adj[u] & five_adj[v]) for u in five_adj for v in five_adj[u])
    print(f"  five_adj has 3-cycle: {has_tri}")
    if odd_comps > 0:
        # Check shortest odd cycle among nodes in non-bipartite components!
        # Group by aut2 orbit ONLY if <= 10000 nodes, else check sample
        has_c5 = False
        has_c7 = False
        checked = 0
        for st in five_adj:
            reach = {st}
            for step in range(1, 8):
                nxt = set()
                for u in reach:
                    nxt.update(five_adj[u])
                reach = nxt
                if step == 5 and st in reach: has_c5 = True
                if step == 7 and st in reach: has_c7 = True
            checked += 1
            if checked >= 200 or (has_c5 and has_c7):
                break
        print(f"  five_adj sample({checked}) has 5-cycle: {has_c5}, has 7-cycle: {has_c7}")


def check_c7_4_sa2_size():
    """Count D_2^4 x S_4 vertex & pair orbits on C_7^4 \ N[0] to verify SA_2(C_7^4) feasibility."""
    t0 = time.perf_counter()
    pts = list(product(range(7), repeat=4))
    g0 = [p for p in pts if not all(min(c, 7 - c) <= 1 for c in p)]
    nv = len(g0)
    g0_idx = {p: i for i, p in enumerate(g0)}
    syms = []
    for perm in permutations(range(4)):
        for sg in product((1, 6), repeat=4):
            syms.append((perm, sg))
    v_orb_id = [-1] * nv
    v_orbs = []
    for i, p in enumerate(g0):
        if v_orb_id[i] >= 0: continue
        oid = len(v_orbs); orb = []
        for perm, sg in syms:
            q = tuple((sg[k] * p[perm[k]]) % 7 for k in range(4))
            qi = g0_idx[q]
            if v_orb_id[qi] == -1:
                v_orb_id[qi] = oid; orb.append(qi)
        v_orbs.append(orb)
    print(f"\n=== 3. C_7^4 SA_2 ORBIT SIZE ({time.perf_counter()-t0:.2f}s) ===")
    print(f"  g0={nv}, v_orbs={len(v_orbs)}, syms={len(syms)}")


def main():
    dissect_f115_vs_f108()
    build_c7_3_transfer()
    check_c7_4_sa2_size()


if __name__ == "__main__":
    main()
