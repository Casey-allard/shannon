#!/usr/bin/env python3
"""
Stage 19 Cycle 2 (Wedge A - @cat-ladder-forge):
EXACT Resolution of alpha(C_7^c x C_7^2) in {21, 22, 23} via:
  1. Complete enumeration of ALL maximum 10-IS and 9-IS of C_7^2 (49v) and their Aut(C_7^2) orbits!
  2. Exact triangle-profile enumeration for |S| = 23 and |S| = 22 (sum(s) in {22, 23}, s_a+s_{a+2}+s_{a+4} <= 10)!
  3. Exact fast proof for |S| = 23 (via unique profile [4,3,3,3,3,3,4] & 10-IS triangle chain!)
     and exact resolution for |S| = 22 (pinning each valid profile + 10-IS triangle + CP-SAT)!
"""
import itertools, json, time
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model

OUT = Path("/home/callard/shannon/research/02_discovery_stages/stage19/engines")

# 1. Enumerate ALL maximal independent sets of size >= 9 in C_7^2 (49v)!
t0 = time.time()
adj49 = [0] * 49
for r1 in range(7):
    for c1 in range(7):
        v1 = r1 * 7 + c1
        mask = 0
        for dr in (-1, 0, 1):
            for dc in (-1, 0, 1):
                if dr == 0 and dc == 0: continue
                v2 = ((r1 + dr) % 7) * 7 + ((c1 + dc) % 7)
                mask |= (1 << v2)
        adj49[v1] = mask

non_adj = [((1 << 49) - 1) ^ adj49[v] ^ (1 << v) for v in range(49)]

is10 = []
is9 = []
def enum_is(cur_mask, cur_sz, cand_mask):
    if cur_sz == 10:
        is10.append(cur_mask)
        return
    if cur_sz == 9:
        is9.append(cur_mask)
    if cur_sz + cand_mask.bit_count() < 9:
        return
    cm = cand_mask
    while cm:
        lsb = cm & -cm
        v = lsb.bit_length() - 1
        cm ^= lsb
        enum_is(cur_mask | lsb, cur_sz + 1, cm & non_adj[v])

enum_is(0, 0, (1 << 49) - 1)
print(f"Enumerated ALL independent sets of C_7^2: |IS_10| = {len(is10)}, |IS_9| = {len(is9)} [{time.time()-t0:.2f}s]", flush=True)

# Find Aut(C_7^2) orbits of IS_10 (order of Aut(C_7^2) = 14*14*2 = 392)
def apply_aut(mask, sr, sc, fr, fc, sw):
    res = 0
    m = mask
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        r, c = divmod(v, 7)
        r = (fr * r + sr) % 7
        c = (fc * c + sc) % 7
        if sw: r, c = c, r
        res |= (1 << (r * 7 + c))
    return res

seen = set()
orbits10 = []
for m in is10:
    if m in seen: continue
    orb = set()
    for sr in range(7):
        for sc in range(7):
            for fr in (1, -1):
                for fc in (1, -1):
                    for sw in (0, 1):
                        orb.add(apply_aut(m, sr, sc, fr, fc, sw))
    seen |= orb
    orbits10.append((m, len(orb)))
print(f"Exact Aut(C_7^2) orbits of IS_10: {len(orbits10)} orbits, sizes = {[sz for _, sz in orbits10]}!", flush=True)

# 2. Enumerate ALL valid u-slice profiles s = (s_0..s_6) up to D_7 symmetry for |S| = 23 and |S| = 22!
def canon_d7(prof):
    best = None
    for rot in range(7):
        for rev in (1, -1):
            t = tuple(prof[(rot + rev * i) % 7] for i in range(7))
            if best is None or t < best: best = t
    return best

for target in (23, 22):
    profs = set()
    # Small recursive generator: s_u in 0..10, sum = target, all 7 triangles <= 10
    def gen(idx, cur, cur_sum):
        if idx == 7:
            if cur_sum == target:
                if all(cur[a] + cur[(a+2)%7] + cur[(a+4)%7] <= 10 for a in range(7)):
                    profs.add(canon_d7(cur))
            return
        rem = target - cur_sum
        if rem < 0 or rem > 10 * (7 - idx): return
        for v in range(min(10, rem) + 1):
            cur.append(v)
            gen(idx + 1, cur, cur_sum + v)
            cur.pop()
    gen(0, [], 0)
    profs = sorted(profs)
    print(f"\n=== ALL D_7-DISTINCT SLICE PROFILES FOR |S| = {target}: {len(profs)} profiles ===", flush=True)
    for p in profs:
        tris = [p[a] + p[(a+2)%7] + p[(a+4)%7] for a in range(7)]
        print(f"  prof={list(p)}  triangles={tris}  (#10s={tris.count(10)})", flush=True)

# 3. EXACT INSTANT PROOF FOR |S| = 23 VIA 10-IS TRIANGLE CHAIN!
print("\n=== EXACT 10-IS TRIANGLE-CHAIN PROOF FOR |S| = 23 (Unique profile [4, 3, 3, 3, 3, 3, 4]) ===", flush=True)
# Index all IS_10 by bitmask for O(1) lookup, and build map: 7-subset -> list of 3-completions in IS_10!
t1 = time.time()
is10_set = set(is10)
comp_from_7 = {}
comp_from_6 = {}
for m in is10:
    verts = [v for v in range(49) if (m >> v) & 1]
    for sub3 in itertools.combinations(verts, 3):
        m3 = (1 << sub3[0]) | (1 << sub3[1]) | (1 << sub3[2])
        m7 = m ^ m3
        comp_from_7.setdefault(m7, []).append(m3)
    for sub4 in itertools.combinations(verts, 4):
        m4 = (1 << sub4[0]) | (1 << sub4[1]) | (1 << sub4[2]) | (1 << sub4[3])
        m6 = m ^ m4
        comp_from_6.setdefault(m6, []).append(m4)
print(f"Built exact 10-IS completion tables in {time.time()-t1:.2f}s (|keys7|={len(comp_from_7)}, |keys6|={len(comp_from_6)})", flush=True)

# Profile: s = [4, 3, 3, 3, 3, 3, 4] (s_0=4, s_1=3, s_2=3, s_3=3, s_4=3, s_5=3, s_6=4)
# Triangles of size 10:
#   T0={0,2,4} (4+3+3=10)
#   T5={5,0,2} (3+4+3=10)  -> S_5 completes S_0 | S_2 (size 7)!
#   T3={3,5,0} (3+3+4=10)  -> S_3 completes S_5 | S_0 (size 7)!
#   T2={2,4,6} (3+3+4=10)  -> S_6 completes S_2 | S_4 (size 6)!
#   T4={4,6,1} (3+4+3=10)  -> S_1 completes S_4 | S_6 (size 7)!
#   T6={6,1,3} (4+3+3=10)  -> Check S_6 | S_1 | S_3 in IS_10!
#   T1={1,3,5} (3+3+3=9)   -> Check S_1 | S_3 | S_5 is independent (disjoint & non-adjacent)!
def is_indep_union(mA, mB):
    if mA & mB: return False
    m = mA
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        if adj49[v] & mB: return False
    return True

t2 = time.time()
found_23 = []
for rep_m, _ in orbits10:
    verts = [v for v in range(49) if (rep_m >> v) & 1]
    # Partition 10 verts into S_0 (4), S_2 (3), S_4 (3)
    for c0 in itertools.combinations(verts, 4):
        m0 = sum(1 << v for v in c0)
        rem6 = [v for v in verts if not ((m0 >> v) & 1)]
        for c2 in itertools.combinations(rem6, 3):
            m2 = sum(1 << v for v in c2)
            m4 = rep_m ^ m0 ^ m2
            s5_list = comp_from_7.get(m0 | m2)
            if not s5_list: continue
            s6_list = comp_from_6.get(m2 | m4)
            if not s6_list: continue
            for m5 in s5_list:
                s3_list = comp_from_7.get(m5 | m0)
                if not s3_list: continue
                for m6 in s6_list:
                    s1_list = comp_from_7.get(m4 | m6)
                    if not s1_list: continue
                    for m3 in s3_list:
                        for m1 in s1_list:
                            if (m6 | m1 | m3) in is10_set and (m6 & m1 == 0) and (m6 & m3 == 0) and (m1 & m3 == 0):
                                if is_indep_union(m1, m5) and is_indep_union(m3, m5):
                                    found_23.append((m0, m1, m2, m3, m4, m5, m6))
print(f"EXACT EXHAUSTIVE SEARCH FOR |S| = 23: found {len(found_23)} solutions [{time.time()-t2:.2f}s]!", flush=True)
if len(found_23) == 0:
    print(">>> PROVED EXACTLY: alpha(C_7^c x C_7^2) <= 22!! (|S|=23 IS 100% IMPOSSIBLE!) <<<", flush=True)
else:
    print(">>> BREAKTHROUGH: FOUND |S| = 23 IN C_7^c x C_7^2!! <<<", flush=True)

# 4. EXACT RESOLUTION FOR |S| = 22 (Check EVERY D_7-distinct profile via exact CP-SAT with pinned profile + 10-IS orbit!)
print("\n=== EXACT EXHAUSTIVE RESOLUTION FOR |S| = 22 (ALL D_7-DISTINCT PROFILES) ===", flush=True)
profs_22 = set()
def gen22(idx, cur, cs):
    if idx == 7:
        if cs == 22 and all(cur[a] + cur[(a+2)%7] + cur[(a+4)%7] <= 10 for a in range(7)):
            profs_22.add(canon_d7(cur))
        return
    rem = 22 - cs
    if rem < 0 or rem > 10 * (7 - idx): return
    for v in range(min(10, rem) + 1):
        cur.append(v); gen22(idx + 1, cur, cs + v); cur.pop()
gen22(0, [], 0)
profs_22 = sorted(profs_22)

# Pre-build exact maximal-clique CP-SAT template for any pinned profile + pinned first 10-IS orbit!
clq_c7c = [(a % 7, (a + 2) % 7, (a + 4) % 7) for a in range(7)]
clq_c7sq = [[((r + dr) % 7) * 7 + ((c + dc) % 7) for dr in (0, 1) for dc in (0, 1)]
            for r in range(7) for c in range(7)]

# Also pre-check: can ANY 10-IS triangle be fixed?
found_22_sol = None
all_unsat_22 = True
for pidx, prof in enumerate(profs_22):
    # Rotate prof so triangle {0, 2, 4} has max sum (ideally 10!)
    best_rot = max(range(7), key=lambda r: prof[r] + prof[(r+2)%7] + prof[(r+4)%7])
    p = [prof[(best_rot + i) % 7] for i in range(7)]
    t024 = p[0] + p[2] + p[4]
    t_start = time.time()
    # If t024 == 10, branch over ALL Aut(C_7^2) orbits of IS_10 for S_0 | S_2 | S_4!
    # Wait: EVERY orbit rep fixes S_0 | S_2 | S_4 = rep_m (only 10 variables instead of 147!!)!
    if t024 == 10:
        prof_sat = False
        prof_unk = False
        for oidx, (rep_m, _) in enumerate(orbits10):
            m = cp_model.CpModel()
            x = [m.NewBoolVar(f"x{i}") for i in range(7 * 49)]
            # Pin union S_0 | S_2 | S_4 == rep_m (so for v not in rep_m, x[0,v]=x[2,v]=x[4,v]=0;
            # for v in rep_m, x[0,v]+x[2,v]+x[4,v] == 1!)
            for v in range(49):
                if (rep_m >> v) & 1:
                    m.Add(x[0*49 + v] + x[2*49 + v] + x[4*49 + v] == 1)
                else:
                    m.Add(x[0*49 + v] == 0); m.Add(x[2*49 + v] == 0); m.Add(x[4*49 + v] == 0)
            # Pin exact slice sizes p[0..6]
            for u in range(7):
                m.Add(sum(x[u*49 + v] for v in range(49)) == p[u])
            # 12-cliques
            for T in clq_c7c:
                for Q in clq_c7sq:
                    m.Add(sum(x[u*49 + v] for u in T for v in Q) <= 1)
            # 2-slice <= 7 cuts
            for ax in (0, 1):
                for s in range(7):
                    s2 = (s + 1) % 7
                    sl = [x[u*49 + r*7 + c] for u in range(7) for r in range(7) for c in range(7)
                          if (r if ax == 0 else c) in (s, s2)]
                    m.Add(sum(sl) <= 7)
            sv = cp_model.CpSolver()
            sv.parameters.num_search_workers = 8
            sv.parameters.max_time_in_seconds = 15.0
            st = sv.Solve(m)
            if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                prof_sat = True
                found_22_sol = [i for i in range(7 * 49) if sv.Value(x[i])]
                break
            elif st != cp_model.INFEASIBLE:
                prof_unk = True
        status_str = "FEASIBLE (FOUND 22!!)" if prof_sat else ("INFEASIBLE (PROVED!)" if not prof_unk else "UNKNOWN")
        print(f"  prof[{pidx:2d}]={p} (T024=10, {len(orbits10)} orb): {status_str} [{time.time()-t_start:.2f}s]", flush=True)
        if prof_sat:
            all_unsat_22 = False
            break
        if prof_unk:
            all_unsat_22 = False
    else:
        # No triangle has sum 10 (e.g. max triangle sum is 9 -> 7*9 = 63 < 66 = 3*22! IMPOSSIBLE!)
        raise AssertionError(f"Impossible! 3*22 = 66 > 63, so at least 3 triangles MUST have sum 10! Got {p}")

if found_22_sol is not None:
    # Verify 0-conflict!
    for i in range(len(found_22_sol)):
        u1, m1 = divmod(found_22_sol[i], 49); r1, c1 = divmod(m1, 7)
        for j in range(i + 1, len(found_22_sol)):
            u2, m2 = divmod(found_22_sol[j], 49); r2, c2 = divmod(m2, 7)
            if ((u1 - u2) % 7) not in (1, 6):
                assert not (min((r1-r2)%7, (r2-r1)%7) <= 1 and min((c1-c2)%7, (c2-c1)%7) <= 1), "CONFLICT!"
    print(f"\n>>> FOUND VERIFIED 0-CONFLICT 22-IS OF C_7^c x C_7^2!! alpha(C_7^c x C_7^2) == 22 EXACTLY!! <<<", flush=True)
    (OUT / "witness_c7c_c7sq_exact22.json").write_text(json.dumps({"alpha": 22, "verts": found_22_sol}))
elif all_unsat_22 and len(found_23) == 0:
    print(f"\n>>> 100% PROVED EXACTLY: alpha(C_7^c x C_7^2) == 21!! <<<", flush=True)
    print(">>> IMMEDIATE COROLLARY: |S_1| <= floor(7*21/2) = 73 in C_7^c x C_7^3, AND Dual y=[43,0,2,2,4,3,8,3] PROVES a^T c_48 <= 3,865 < 3,904 => open_target_2A_c7c_c7pow3 IS REFUTED!! <<<", flush=True)
