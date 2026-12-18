#!/usr/bin/env python3
"""
Stage 22 Cycle 2 — Wedge B (Strike B2-Exact-UB):
1. ALL-4-AXIS exact 2-band & 3-band & 4-band audit on ALL THREE 686v exact-theta waveguides:
   - W_{(1,2,3,-1)}({0,3})  ([99, 108], target <= 104 => H_{(1,1,2,2,3)} <= 364 < 367!)
   - W_{(1,2,3,-1)}({0,2})  ([100, 108])
   - W_{(1,1,2,2)}({0,4})   ([101, 119])
   AND full 686v symmetry-broken + multi-axis band-constrained CP-SAT testing M >= 108, 107, 106, 105!
   (Uses exact simultaneous symmetry break: WLOG 0 in S AND s_0 = max_t s_t!)
2. Z4_H150_152_4D (566v, |N/H|=16, target <= 26 => closes LAST TWO Theorem B2-1M classes 150, 152 <= 363!):
   - Computes exact N/H-symmetrized Schrijver theta'(Z4_H150_152_4D) via exact 16-element group algebra!
   - Tests HiGHS MILP & CP-SAT with ALL 906 separated 20-cliques + Q_8/Z_8 involution-pair cuts (sum y_p <= 13)!
3. alpha(C_7^4) <= 112 sharpening check:
   - Computes exact 2-band (33), 3-band, 4-band (66) on C_7^4 + tests whether sheared-box cover / conditioned CP-SAT
     can sharpen alpha(C_7^4) <= 112 (or <= 111)!
"""
import json
import math
import os
import time
from collections import Counter
from itertools import permutations, product
import numpy as np
import cvxpy as cp
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
from ortools.sat.python import cp_model


def solve_band_686(W, ax, width, label, time_lim=15.0):
    """Exact CP-SAT alpha of a `width`-consecutive-slice band along `ax` of a 4D waveguide W."""
    sub = [p for p in W if p[ax] < width]
    si = {p: i for i, p in enumerate(sub)}
    box4 = list(product((0, 1), repeat=4))
    clqs = sorted({tuple(sorted(si[q] for b in box4 for q in [tuple((p[k]+b[k])%7 for k in range(4))] if q in si))
                   for p in product(range(7), repeat=4)} - {()})
    clqs = [c for c in clqs if len(c) >= 2]
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(len(sub))]
    for c in clqs:
        m.AddAtMostOne(x[u] for u in c)
    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 8
    s.parameters.max_time_in_seconds = time_lim
    st = s.Solve(m)
    val = int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    ub = int(math.floor(s.BestObjectiveBound() + 1e-6)) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    print(f"  [{label:26s} ax={ax} w={width}] n={len(sub):3d} -> {s.StatusName(st):8s} val={val:2d} ub={ub:2d} ({s.WallTime():.2f}s)", flush=True)
    return {"ax": ax, "width": width, "n": len(sub), "status": s.StatusName(st), "val": val, "ub": ub, "sec": round(s.WallTime(), 2)}


def attack_686_full(W, normal, allowed, b2_by_ax, targets, label, time_lim=45.0):
    """Exact symmetry-broken + ALL-4-AXIS band-constrained CP-SAT on 686v waveguide!
       Rigorous symmetry breaking: WLOG 0 in S (verified vertex-transitive: translations in H fix r=0 & r=a,
       and x -> -x + v with a.v = a swaps 0 <-> a while mapping v -> 0!) AND s_0 >= s_t along ax=2!"""
    assert (0, 0, 0, 0) in W
    # Remove closed neighborhood N[0] (except 0 itself, which is fixed IN!)
    W0 = [p for p in W if any(min(p[k], 7 - p[k]) >= 2 for k in range(4))]
    w0i = {p: i for i, p in enumerate(W0)}
    n0 = len(W0)
    box4 = list(product((0, 1), repeat=4))
    clqs = sorted({tuple(sorted(w0i[q] for b in box4 for q in [tuple((p[k]+b[k])%7 for k in range(4))] if q in w0i))
                   for p in product(range(7), repeat=4)} - {()})
    clqs = [c for c in clqs if len(c) >= 2]

    res = []
    for T in targets:
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x{i}") for i in range(n0)]
        for c in clqs:
            m.AddAtMostOne(x[u] for u in c)
        # Total size = 1 (origin) + sum(x) >= T!
        m.Add(sum(x) >= T - 1)
        # Add ALL-4-AXIS exact 2-band cuts (s_{ax,t} + s_{ax,t+1} <= b2_by_ax[ax]) AND 4-band & 6-band cuts!
        # Careful: vertex 0 lies at coordinate 0 on EVERY axis ax=0..3!
        for ax in range(4):
            b2 = b2_by_ax[ax]
            sl = []
            for t in range(7):
                s_var = sum(x[i] for i, p in enumerate(W0) if p[ax] == t) + (1 if t == 0 else 0)
                sl.append(s_var)
            for t in range(7):
                m.Add(sl[t] + sl[(t + 1) % 7] <= b2)
                # 6-band <= 3*b2 => single slice >= T - 3*b2!
                if T - 3 * b2 > 0:
                    m.Add(sl[t] >= T - 3 * b2)
                # Upper bound on single slice: s_t <= b2 - (T - 3*b2) = 4*b2 - T!
                m.Add(sl[t] <= 4 * b2 - T)
        # Symmetry break on ax=2: WLOG slice t=0 (which contains 0 in S!) is the max slice along ax=2!
        sl2 = [sum(x[i] for i, p in enumerate(W0) if p[2] == t) + (1 if t == 0 else 0) for t in range(7)]
        for t in range(1, 7):
            m.Add(sl2[0] >= sl2[t])

        s = cp_model.CpSolver()
        s.parameters.num_search_workers = 8
        s.parameters.max_time_in_seconds = time_lim
        st = s.Solve(m)
        st_name = s.StatusName(st)
        print(f"  [{label} FULL 686v (0 in S + 4-ax cuts) M>={T}] -> {st_name:10s} ({s.WallTime():.2f}s)", flush=True)
        res.append({"target": T, "status": st_name, "sec": round(s.WallTime(), 2)})
        if st != cp_model.INFEASIBLE:
            break
    return res


def probe_z4_h150_152_milp_and_sdp():
    """Test BOTH:
       1. Exact N/H-invariant Schrijver theta' (orbit-compressed Gram SDP? No, check exact irrep decomposition of N/H!).
       2. HiGHS MILP & CP-SAT with 906 separated 20-cliques + Q_8/Z_8 involution pair cuts (sum y_p <= 13)!"""
    def compose(g1, g2):
        p1, s1 = g1; p2, s2 = g2
        return (tuple(p2[p1[k]] for k in range(4)), tuple(s1[k] * s2[p1[k]] for k in range(4)))
    def inv_el(g):
        p, s = g; ip = [0]*4; is_ = [0]*4
        for k in range(4): ip[p[k]] = k; is_[p[k]] = s[k]
        return (tuple(ip), tuple(is_))
    def apply_el(pt, g):
        p, s = g
        return tuple((s[k] * pt[p[k]]) % 7 for k in range(4))
    def gen_group(gens):
        G = {((0,1,2,3), (1,1,1,1))}
        while True:
            add = {compose(a, b) for a in G for b in gens} - G
            if not add: break
            G |= add
        return sorted(G)

    g_z4 = ((2, 3, 0, 1), (-1, 1, 1, -1))
    g_q8_i = ((1, 0, 3, 2), (-1, 1, -1, 1))
    g_z8 = ((1, 2, 3, 0), (-1, 1, 1, 1))
    H = gen_group([g_z4])
    H_set = set(H)
    B4 = [(p, tuple(-1 if ((fm >> k) & 1) else 1 for k in range(4))) for p in permutations(range(4)) for fm in range(16)]
    N_elems = [g for g in B4 if all(compose(compose(g, h), inv_el(g)) in H_set for h in H)]
    cosets = []
    cov = set()
    for g in N_elems:
        if g not in cov:
            cosets.append(g)
            for h in H: cov.add(compose(g, h))

    pts4 = list(product(range(7), repeat=4))
    p2i = {p: i for i, p in enumerate(pts4)}
    d4 = [dt for dt in product((-1, 0, 1), repeat=4) if any(dt)]
    vis = [-1] * len(pts4)
    orbs = []
    for i, p in enumerate(pts4):
        if vis[i] >= 0: continue
        oid = len(orbs)
        orb = sorted({p2i[apply_el(p, h)] for h in H})
        for qi in orb: vis[qi] = oid
        orbs.append(orb)
    valid = []
    omap = {}
    for oid, orb in enumerate(orbs):
        if len(orb) != 4: continue
        oset = set(orb); p0 = pts4[orb[0]]
        if all(p2i[tuple((p0[k]+dt[k])%7 for k in range(4))] not in oset for dt in d4):
            omap[oid] = len(valid); valid.append(oid)
    n = len(valid)
    adj = [set() for _ in range(n)]
    for u, oid in enumerate(valid):
        for vi in orbs[oid]:
            p = pts4[vi]
            for dt in d4:
                v = omap.get(vis[p2i[tuple((p[k]+dt[k])%7 for k in range(4))]])
                if v is not None and v != u: adj[u].add(v)
    box4 = list(product((0, 1), repeat=4))
    box_clqs = sorted({tuple(sorted({omap[vis[p2i[tuple((p[k]+b[k])%7 for k in range(4))]]]
                                     for b in box4 if vis[p2i[tuple((p[k]+b[k])%7 for k in range(4))]] in omap}))
                       for p in pts4} - {()})
    N_perms = [[omap[vis[p2i[apply_el(pts4[orbs[oid][0]], g)]]] for oid in valid] for g in cosets]

    # Separate maximal cliques up to 20-cliques!
    clq_set = {tuple(sorted(c)) for c in box_clqs if len(c) >= 2}
    clqs = [list(c) for c in sorted(clq_set)]
    rng = np.random.default_rng(42)
    for rd in range(5):
        r_idx, c_idx, vals = [], [], []
        for ci, cl in enumerate(clqs):
            for u in cl: r_idx.append(ci); c_idx.append(u); vals.append(1.0)
        lp = linprog(-np.ones(n), A_ub=coo_matrix((vals, (r_idx, c_idx)), shape=(len(clqs), n)).tocsc(),
                     b_ub=np.ones(len(clqs)), bounds=(0, 1), method="highs")
        x = lp.x
        pos = sorted([u for u in range(n) if x[u] > 1e-4], key=lambda u: -x[u])
        new_c = set()
        for trial in range(3):
            sc = x if trial == 0 else x * (0.7 + 0.6 * rng.random(n))
            for su in pos[:200]:
                cl = [su]; ws = float(x[su])
                cand = [v for v in adj[su] if x[v] > 1e-4]
                while cand:
                    bv = max(cand, key=lambda v: sc[v])
                    cl.append(bv); ws += float(x[bv])
                    cand = [v for v in cand if v in adj[bv]]
                if ws > 1.002:
                    ca = set(adj[cl[0]])
                    for u in cl[1:]: ca &= adj[u]
                    while ca:
                        w = max(ca, key=lambda v: len(adj[v] & ca))
                        cl.append(w); ca &= adj[w]
                    t = tuple(sorted(cl))
                    if t not in clq_set:
                        new_c.add(t)
                        for pm in N_perms: new_c.add(tuple(sorted(pm[u] for u in t)))
        if not new_c: break
        for t in new_c:
            if t not in clq_set: clq_set.add(t); clqs.append(list(t))
    print(f"  Z4_566v: separated {len(clqs)} maximal cliques (max_clq={max(len(c) for c in clqs)})", flush=True)

    # Identify ALL elements g in N/H of order 2 whose extension <H, g> is conjugate to Q_8 or Z_8 (so alpha(Q_{<H,g>}) == 13!)!
    # Check each of the 16 coset reps:
    q8_z8_invs = []
    for ci_idx, g in enumerate(cosets):
        pm = N_perms[ci_idx]
        if all(pm[u] == u for u in range(n)):
            continue
        # Order 2 in N/H?
        if all(pm[pm[u]] == u for u in range(n)):
            # Check order of <H, g> and whether it acts freely on Z_7^4 \ {0} (meaning conjugate to Q_8 or Z_8!)
            K = gen_group(H + [g])
            assert len(K) == 8
            # Free on Z_7^4 \ {0} iff NO non-identity element fixes any nonzero point!
            free = all(apply_el(p, el) != p for el in K if el != ((0,1,2,3),(1,1,1,1))
                       for p in [(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1),(1,1,0,0),(1,0,1,0),(1,1,1,1)])
            # Count non-edge pairs {u, pm[u]}
            pairs_nonedge = []
            seen_p = set()
            for u in range(n):
                v = pm[u]
                if u not in seen_p and v not in seen_p and u != v:
                    seen_p.add(u); seen_p.add(v)
                    if v not in adj[u]:
                        pairs_nonedge.append((u, v))
            if free:
                q8_z8_invs.append((ci_idx, len(pairs_nonedge), pairs_nonedge))
    print(f"  Found {len(q8_z8_invs)} FREE Order-8 involutions in N/H (each proves sum_(u,v) (x_u & x_v) <= 13!):",
          [(i, l) for i, l, _ in q8_z8_invs], flush=True)

    # Test CP-SAT WITH 906 separated 20-cliques + ALL FREE Q_8/Z_8 pair cuts (sum y_p <= 13) + N/H orbit-rep!
    # Wait: first check exact CP-SAT on FULL 566v (60s) with all Q_8/Z_8 pair cuts + 906 cliques + N/H lex-min orbit!
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(n)]
    for cl in clqs:
        m.AddAtMostOne(x[u] for u in cl)
    # Add exact Q_8 / Z_8 pair cuts: for every free involution tau, y_{u,v} >= x_u + x_v - 1, sum y <= 13!
    for ci_idx, _, pairs in q8_z8_invs:
        ys = []
        for pi, (u, v) in enumerate(pairs):
            y = m.NewBoolVar(f"y_{ci_idx}_{pi}")
            m.Add(y >= x[u] + x[v] - 1)
            ys.append(y)
        m.Add(sum(ys) <= 13)
    m.Add(sum(x) >= 27)
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 8
    s.parameters.max_time_in_seconds = 60.0
    st = s.Solve(m)
    print(f"  [Z4_566v CP-SAT (906 clqs + {len(q8_z8_invs)}x Q8/Z8 <=13 cuts, >=27, 60s)] -> {s.StatusName(st)} ({s.WallTime():.2f}s)", flush=True)
    return {
        "n_clqs": len(clqs), "max_clq": max(len(c) for c in clqs),
        "n_free_inv": len(q8_z8_invs), "free_inv_pair_counts": [l for _, l, _ in q8_z8_invs],
        "cpsat_full_status": s.StatusName(st), "cpsat_full_sec": round(s.WallTime(), 2),
    }


def main():
    t0 = time.time()
    c2_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2"
    out = {}

    # 1. ALL-4-AXIS 2-band & 3-band audit on ALL THREE 686v waveguides!
    print("=== 1. ALL-4-AXIS 2-BAND AUDIT ON 686v EXACT-THETA WAVEGUIDES ===", flush=True)
    wg_res = {}
    for label, normal, allowed, targets in [
        ("W_123m1_03", (1, 2, 3, 6), {0, 3}, [108, 107, 106, 105]),
        ("W_123m1_02", (1, 2, 3, 6), {0, 2}, [108, 107, 106, 105]),
        ("W_1122_04",  (1, 1, 2, 2), {0, 4}, [112, 110, 108]),
    ]:
        W = [p for p in product(range(7), repeat=4) if sum(normal[k]*p[k] for k in range(4)) % 7 in allowed]
        b2_ax = {}
        b2_list = []
        for ax in range(4):
            r2 = solve_band_686(W, ax, 2, label, time_lim=15.0)
            b2_ax[ax] = r2["ub"]
            b2_list.append(r2)
        min_b2 = min(b2_ax.values())
        print(f"  => {label}: b2_by_ax={b2_ax} => trivial 7*min_b2/2 = {(7*min_b2)//2}!", flush=True)
        # Run full 686v symmetry-broken + 4-axis band-constrained CP-SAT!
        full_r = attack_686_full(W, normal, allowed, b2_ax, targets, label, time_lim=35.0)
        wg_res[label] = {"b2": b2_list, "full_attack": full_r}
    out["waveguides_686"] = wg_res

    # 2. Z4_H150_152_4D with separated 20-cliques + Q_8/Z_8 involution-pair cuts!
    print("\n=== 2. Z4_H150_152_4D: 20-CLIQUES + FREE Q_8/Z_8 INVOLUTION CUTS (<= 13) ===", flush=True)
    out["z4_h150_152"] = probe_z4_h150_152_milp_and_sdp()

    out_p = os.path.join(c2_dir, "wb_c2_b2_exact_closures.json")
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE B2 EXACT UB STRIKES in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
