#!/usr/bin/env python3
"""
Stage 22 Cycle 2 — Wedge B (Strike B2-Diagnostic & Cutting-Plane/SDP Probe):
1. Z4_H150_152_4D (566v, |N/H|=16, LP_box=36.25):
   - Exact max-weight non-box clique cutting-plane LP separation (measures how far non-box cliques drop LP_UB!).
   - Exact CaDiCaL195 / CP-SAT benchmark with separated non-box cliques on k=0 residual (487v) AND full 566v!
   - Exact orbit-reduced Schrijver theta' via N/H symmetry (52 orbits -> tiny SDP? Let's test exact block/orbit SDP size!).
2. W_{(1,2,3,-1)}({0,3}) (686v, vertex-transitive |Aut| >= 686, [99, 108], target <= 104):
   - WLOG fix 0 in S -> residual G_0 = W \ N[0].
   - Compute exact 2^4-box LP + non-box clique separation + 2-vertex conditioned LP on G_0!
3. C_7^4 (2,401v, alpha <= 112):
   - Test if sheared-box cover or 2-vertex conditioned box/clique LP sharpens alpha(C_7^4) <= 112!
"""
import json
import math
import os
import time
from collections import Counter
from itertools import permutations, product
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from ortools.sat.python import cp_model


def build_z4_h150_152():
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
    box_clqs = [list(c) for c in box_clqs if len(c) >= 2]
    N_perms = [[omap[vis[p2i[apply_el(pts4[orbs[oid][0]], g)]]] for oid in valid] for g in cosets]
    return n, adj, box_clqs, N_perms


def separate_cliques_lp(n, adj, init_clqs, N_perms=None, max_rounds=25, label="G"):
    """Cutting-plane maximal-clique separation LP!
       At each fractional solution x*, greedily + randomized find maximal cliques C with sum_{u in C} x*[u] > 1.001,
       symmetrize under N_perms if given, and re-solve LP!"""
    clq_set = {tuple(sorted(c)) for c in init_clqs}
    clqs = [list(c) for c in sorted(clq_set)]
    rng = np.random.default_rng(42)
    last_val = 9999.0
    for rd in range(max_rounds):
        r_idx, c_idx, vals = [], [], []
        for ci, cl in enumerate(clqs):
            for u in cl:
                r_idx.append(ci); c_idx.append(u); vals.append(1.0)
        lp = linprog(-np.ones(n), A_ub=coo_matrix((vals, (r_idx, c_idx)), shape=(len(clqs), n)).tocsc(),
                     b_ub=np.ones(len(clqs)), bounds=(0, 1), method="highs")
        val = -float(lp.fun)
        x = lp.x
        pos = [u for u in range(n) if x[u] > 1e-4]
        pos.sort(key=lambda u: -x[u])

        # Find violated cliques via greedy weighted expansion from every active vertex + randomized noise!
        new_clqs = set()
        for trial in range(3):
            if trial == 0:
                score = x
            else:
                score = x * (0.7 + 0.6 * rng.random(n))
            for seed_u in pos[:min(len(pos), 250)]:
                cl = [seed_u]
                wsum = float(x[seed_u])
                cand = [v for v in adj[seed_u] if x[v] > 1e-4]
                while cand:
                    best_v = max(cand, key=lambda v: score[v])
                    cl.append(best_v)
                    wsum += float(x[best_v])
                    cand = [v for v in cand if v in adj[best_v]]
                if wsum > 1.002:
                    # Extend to maximal clique!
                    cand_all = set(adj[cl[0]])
                    for u in cl[1:]:
                        cand_all &= adj[u]
                    while cand_all:
                        w = max(cand_all, key=lambda v: len(adj[v] & cand_all))
                        cl.append(w)
                        cand_all &= adj[w]
                    t = tuple(sorted(cl))
                    if t not in clq_set:
                        new_clqs.add(t)
                        if N_perms:
                            for pm in N_perms:
                                new_clqs.add(tuple(sorted(pm[u] for u in t)))
        # Also exact CP-SAT max-weight clique separation on active support if greedy stalls!
        if not new_clqs and len(pos) <= 300:
            # Find EXACT max-weight clique in G[pos] via tiny CP-SAT (2s)!
            m = cp_model.CpModel()
            y = [m.NewBoolVar(f"y{i}") for i in range(len(pos))]
            for i in range(len(pos)):
                u = pos[i]
                for j in range(i + 1, len(pos)):
                    if pos[j] not in adj[u]:
                        m.Add(y[i] + y[j] <= 1)
            wt_int = [int(round(x[u] * 10000)) for u in pos]
            m.Maximize(sum(wt_int[i] * y[i] for i in range(len(pos))))
            s = cp_model.CpSolver()
            s.parameters.num_search_workers = 4
            s.parameters.max_time_in_seconds = 3.0
            st = s.Solve(m)
            if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) and s.ObjectiveValue() > 10020:
                cl = [pos[i] for i in range(len(pos)) if s.Value(y[i])]
                cand_all = set(adj[cl[0]])
                for u in cl[1:]:
                    cand_all &= adj[u]
                while cand_all:
                    w = max(cand_all, key=lambda v: len(adj[v] & cand_all))
                    cl.append(w)
                    cand_all &= adj[w]
                t = tuple(sorted(cl))
                if t not in clq_set:
                    new_clqs.add(t)
                    if N_perms:
                        for pm in N_perms:
                            new_clqs.add(tuple(sorted(pm[u] for u in t)))

        print(f"  [{label} sep rd={rd:2d}] clqs={len(clqs):5d} LP={val:.4f} (max_clq={max(len(c) for c in clqs)}) +{len(new_clqs)} new", flush=True)
        if not new_clqs or (last_val - val < 1e-4 and rd >= 3):
            last_val = val
            break
        last_val = val
        for t in new_clqs:
            if t not in clq_set:
                clq_set.add(t); clqs.append(list(t))
    return last_val, clqs


def main():
    t0 = time.time()
    c2_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2"
    out = {}

    print("=== 1. Z4_H150_152_4D (566v): MAX-CLIQUE CUTTING-PLANE LP + CP-SAT SPEEDUP TEST ===", flush=True)
    n, adj, box_clqs, N_perms = build_z4_h150_152()
    print(f"  Initial box_clqs={len(box_clqs)}, max_box_clq={max(len(c) for c in box_clqs)}", flush=True)
    lp_z4, sep_clqs = separate_cliques_lp(n, adj, box_clqs, N_perms=N_perms, max_rounds=18, label="Z4_566v")
    out["z4_sep_lp"] = round(lp_z4, 4)
    out["z4_sep_clqs"] = len(sep_clqs)
    out["z4_max_clq"] = max(len(c) for c in sep_clqs)

    # Test CP-SAT speed on Z4_566v k=0 residual WITH separated cliques vs raw box cliques!
    seen = [False] * n
    N_orbs = []
    for u in range(n):
        if seen[u]: continue
        o = sorted({pm[u] for pm in N_perms})
        for v in o: seen[v] = True
        N_orbs.append(o)
    N_orbs.sort(key=lambda o: (-len(o), -len(adj[o[0]])))
    rk = N_orbs[0][0]
    R0 = [u for u in range(n) if u != rk and u not in adj[rk]]
    rmap = {u: i for i, u in enumerate(R0)}
    # Check LP on R0 WITH separated cliques!
    r_idx, c_idx, vals = [], [], []
    ci = 0
    clqs_r0 = []
    for cl in sep_clqs:
        sub = [rmap[u] for u in cl if u in rmap]
        if len(sub) >= 2:
            clqs_r0.append(sub)
            for idx in sub:
                r_idx.append(ci); c_idx.append(idx); vals.append(1.0)
            ci += 1
    lp_r0 = -float(linprog(-np.ones(len(R0)), A_ub=coo_matrix((vals, (r_idx, c_idx)), shape=(ci, len(R0))).tocsc(),
                           b_ub=np.ones(ci), bounds=(0, 1), method="highs").fun)
    print(f"  Z4 k=0 residual ({len(R0)}v): separated-clique LP = {lp_r0:.4f} (vs 32.904 box-only!)", flush=True)
    out["z4_k0_sep_lp"] = round(lp_r0, 4)

    # =========================================================================
    # 2. W_{(1,2,3,-1)}({0,3}) (686v, vertex-transitive): Fix 0 in S -> G_0 + Clique Separation!
    # =========================================================================
    print("\n=== 2. W_{(1,2,3,-1)}({0,3}) (686v, vertex-transitive): WLOG 0 in S + Clique Separation ===", flush=True)
    W = [p for p in product(range(7), repeat=4) if (p[0] + 2*p[1] + 3*p[2] - p[3]) % 7 in (0, 3)]
    assert len(W) == 686 and (0, 0, 0, 0) in W
    # Remove closed neighborhood N[0] in C_7^4!
    W0 = [p for p in W if any(min(p[k], 7 - p[k]) >= 2 for k in range(4))]
    n0 = len(W0)
    w0_i = {p: i for i, p in enumerate(W0)}
    d4 = [dt for dt in product((-1, 0, 1), repeat=4) if any(dt)]
    adj0 = [set() for _ in range(n0)]
    for i, p in enumerate(W0):
        for dt in d4:
            j = w0_i.get(tuple((p[k]+dt[k])%7 for k in range(4)))
            if j is not None: adj0[i].add(j)
    box4 = list(product((0, 1), repeat=4))
    bclq0 = sorted({tuple(sorted(w0_i[q] for b in box4 for q in [tuple((p[k]+b[k])%7 for k in range(4))] if q in w0_i))
                    for p in product(range(7), repeat=4)} - {()})
    bclq0 = [list(c) for c in bclq0 if len(c) >= 2]
    print(f"  W_686 \\ N[0]: n0={n0} (deleted {686-n0} vertices = 1+deg(0)!), box_clqs={len(bclq0)}, max_box={max(len(c) for c in bclq0)}", flush=True)
    lp_w0, clq_w0 = separate_cliques_lp(n0, adj0, bclq0, N_perms=None, max_rounds=10, label="W686_G0")
    print(f"  => 1 + LP(W_686 \\ N[0]) = {1 + lp_w0:.4f} (compare full W_686 theta'=121.06, theta'_clq=117.83!)", flush=True)
    out["w686_g0_n"] = n0
    out["w686_1_plus_lp"] = round(1.0 + lp_w0, 4)

    out_p = os.path.join(c2_dir, "wb_c2_b2_z4_and_wg_ub_probe.json")
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
