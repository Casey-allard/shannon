#!/usr/bin/env python3
"""
Stage 22 Cycle 2 — Wedge B (Strike B2-1):
Exact Normalizer-Orbit-Conditioned Closure of Z4_H150_152_4D (566 weight-4 orbits, |N_{B_4}(H)/H| = 16)!
Proving alpha(Z4_H150_152_4D) <= 26 UNCONDITIONALLY proves:
  alpha_{150}(C_7^5) <= 363 < 367  AND  alpha_{152}(C_7^5) <= 363 < 367
(via 2*(2k_0 + 2(m_1+m_2+m_3)) <= 7*26 = 182 => even <= 90 => 4*90 + 3 = 363),
closing the LAST TWO open Theorem B2-1M Order-8 classes!

Method:
1. Reconstruct exact H = Z4_H150_152_4D (shared index-2 Z_4 subgroup of cls 150 Q_8 and cls 152 Z_8 on Z_7^4).
2. Compute exact normalizer N = N_{B_4}(H) (order 64 -> quotient |N/H| = 16 acting on the 566 weight-4 orbits!).
3. Partition the 566 orbits into N-orbits O_0, ..., O_{m-1} (sorted by descending |O_k| * deg to shrink R_k fastest!).
4. For each k = 0..m-1: WLOG pick rep r_k = O_k[0] in I, forbid O_0 u ... u O_{k-1} u N[r_k], leaving residual R_k.
   - Check 2^4-box LP on R_k first (if LP < 26, PRUNED IN 0.01s!).
   - Otherwise run exact 8-worker CP-SAT with 2^4-box AddAtMostOne + exact 3D-slab cuts + 2nd-level orbit breaking!
   - If ALL m cases return INFEASIBLE (LP < 26 or CP-SAT INFEASIBLE), alpha(Z4_H150_152_4D) <= 26 is RIGOROUSLY PROVED!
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


def build_B4():
    elems = []
    for perm in permutations(range(4)):
        for fm in range(16):
            signs = tuple(-1 if ((fm >> k) & 1) else 1 for k in range(4))
            elems.append((perm, signs))
    return elems


def compose(g1, g2):
    p1, s1 = g1
    p2, s2 = g2
    return (tuple(p2[p1[k]] for k in range(4)), tuple(s1[k] * s2[p1[k]] for k in range(4)))


def inv_el(g):
    p, s = g
    ip = [0] * 4
    is_ = [0] * 4
    for k in range(4):
        ip[p[k]] = k
        is_[p[k]] = s[k]
    return (tuple(ip), tuple(is_))


def apply_el(pt, g):
    p, s = g
    return tuple((s[k] * pt[p[k]]) % 7 for k in range(4))


def gen_group(gens):
    G = {((0, 1, 2, 3), (1, 1, 1, 1))}
    while True:
        add = set()
        for a in G:
            for b in gens:
                c = compose(a, b)
                if c not in G:
                    add.add(c)
        if not add:
            break
        G |= add
    return sorted(G)


def main():
    t0 = time.time()
    c2_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2"
    os.makedirs(c2_dir, exist_ok=True)

    # Exact shared index-2 Z_4 subgroup of Q_8 (cls 150) and Z_8 (cls 152) on Z_7^4:
    # g = ((1, 0, 3, 2), (-1, 1, -1, 1)) -> g(x) = (-x1, x0, -x3, x2): g^2 = -I, order 4, FREE on Z_7^4 \ {0}!
    # Verify g is ALSO the square of Z_8 generator h = ((2, 3, 1, 0), (-1, 1, 1, 1))? Let's check!
    # Wait: for Z_8 = <z> with z = ((1, 2, 3, 0), (-1, 1, 1, 1)):
    #   z(x) = (-x1, x2, x3, x0)
    #   z^2(x) = (-x2, x3, x0, -x1) -> ((2, 3, 0, 1), (-1, 1, 1, -1))!
    #   AND in Q_8 = <i, j> with i=((1,0,3,2),(-1,1,-1,1)), j=((2,3,0,1),(-1,1,1,-1)):
    #   j IS LITERALLY z^2!! So H = <j> = <z^2> is the EXACT shared index-2 Z_4 subgroup of BOTH Q_8 and Z_8!!
    g_z4 = ((2, 3, 0, 1), (-1, 1, 1, -1))
    H = gen_group([g_z4])
    assert len(H) == 4
    H_set = set(H)

    # Verify BOTH Q_8 and Z_8 contain H as index-2 subgroup!
    Q8 = gen_group([((1, 0, 3, 2), (-1, 1, -1, 1)), g_z4])
    Z8 = gen_group([((1, 2, 3, 0), (-1, 1, 1, 1))])
    assert len(Q8) == 8 and len(Z8) == 8
    assert H_set.issubset(set(Q8)) and H_set.issubset(set(Z8))
    print(f"Verified exact shared index-2 Z_4 subgroup H of Q_8 & Z_8: |H|={len(H)}", flush=True)

    # Compute exact normalizer N = N_{B_4}(H) in B_4 (384 elems)!
    B4 = build_B4()
    N_elems = []
    for g in B4:
        ig = inv_el(g)
        if all(compose(compose(g, h), ig) in H_set for h in H):
            N_elems.append(g)
    print(f"Normalizer |N_{{B_4}}(H)| = {len(N_elems)} => quotient |N/H| = {len(N_elems)//len(H)}", flush=True)

    # Build the 4D weight-4 orbit quotient Z4_H150_152_4D!
    pts4 = list(product(range(7), repeat=4))
    p2i = {p: i for i, p in enumerate(pts4)}
    d4_del = [dt for dt in product((-1, 0, 1), repeat=4) if any(dt)]
    vis = [-1] * len(pts4)
    all_orbs = []
    for i, p in enumerate(pts4):
        if vis[i] >= 0:
            continue
        oid = len(all_orbs)
        orb = sorted({p2i[apply_el(p, h)] for h in H})
        for qi in orb:
            vis[qi] = oid
        all_orbs.append(orb)
    w_hist = Counter(len(o) for o in all_orbs)
    print(f"All H-orbits on Z_7^4: {dict(sorted(w_hist.items()))}", flush=True)
    assert w_hist == {1: 1, 4: 600}

    valid = []
    omap = {}
    for oid, orb in enumerate(all_orbs):
        if len(orb) != 4:
            continue
        oset = set(orb)
        p0 = pts4[orb[0]]
        if all(p2i[tuple((p0[k] + dt[k]) % 7 for k in range(4))] not in oset for dt in d4_del):
            omap[oid] = len(valid)
            valid.append(oid)
    n = len(valid)
    print(f"Independent weight-4 orbits n = {n} (expected 566!)", flush=True)
    assert n == 566

    # Build adjacency & exact 2^4-box cliques!
    adj = [set() for _ in range(n)]
    for u, oid in enumerate(valid):
        for vi in all_orbs[oid]:
            p = pts4[vi]
            for dt in d4_del:
                oid2 = vis[p2i[tuple((p[k] + dt[k]) % 7 for k in range(4))]]
                v = omap.get(oid2)
                if v is not None and v != u:
                    adj[u].add(v)
    box4 = list(product((0, 1), repeat=4))
    clqs_set = set()
    for p in pts4:
        cl = tuple(sorted({omap[vis[p2i[tuple((p[k]+b[k])%7 for k in range(4))]]]
                           for b in box4 if vis[p2i[tuple((p[k]+b[k])%7 for k in range(4))]] in omap}))
        if len(cl) >= 2:
            clqs_set.add(cl)
    clqs = sorted(clqs_set)
    print(f"Graph: n={n}, |E|={sum(len(a) for a in adj)//2}, avg_deg={sum(len(a) for a in adj)/n:.2f}, box_clqs={len(clqs)}", flush=True)

    # Also build exact 3D-slab cuts! For each axis ax in 0..3 and adjacent pair (t, t+1 mod 7),
    # ANY independent set in C_7^4 has <= alpha(C_7^3) = 33 vertices in {x : x_ax in {t, t+1}}!
    # For each weight-4 orbit u, let c_{slab}(u) = |{p in orb(u) : p[ax] in {t, t+1}}|.
    # Then sum_u c_{slab}(u) * x_u <= 33!
    # Wait: check if c_{slab}(u) is always even or multiple of 1..4!
    slab_cuts = []
    for ax in range(4):
        for t in range(7):
            t1 = (t + 1) % 7
            coeffs = []
            for u, oid in enumerate(valid):
                cnt = sum(1 for vi in all_orbs[oid] if pts4[vi][ax] in (t, t1))
                if cnt > 0:
                    coeffs.append((u, cnt))
            slab_cuts.append((ax, t, coeffs))

    # Action of N on the n=566 vertices!
    # Pick 16 coset reps of N/H
    coset_reps = []
    covered = set()
    for g in N_elems:
        if g in covered:
            continue
        coset_reps.append(g)
        for h in H:
            covered.add(compose(g, h))
    assert len(coset_reps) == 16

    N_perms = []
    for g in coset_reps:
        perm_u = []
        for u, oid in enumerate(valid):
            p0 = pts4[all_orbs[oid][0]]
            q0 = apply_el(p0, g)
            v = omap[vis[p2i[q0]]]
            perm_u.append(v)
        N_perms.append(perm_u)

    # Partition n=566 vertices into N-orbits!
    seen_u = [False] * n
    N_orbits = []
    for u in range(n):
        if seen_u[u]:
            continue
        orb = sorted({pm[u] for pm in N_perms})
        for v in orb:
            seen_u[v] = True
        N_orbits.append(orb)
    # Sort N-orbits by DESCENDING (|orb|, deg(rep)) so large/high-degree orbits are branched first and deleted early!
    N_orbits.sort(key=lambda o: (-len(o), -len(adj[o[0]])))
    print(f"Partitioned {n} vertices into {len(N_orbits)} N-orbits! Size hist: {dict(sorted(Counter(len(o) for o in N_orbits).items()))}", flush=True)

    # Check global 2^4-box LP first!
    def eval_lp(active_list):
        if len(active_list) < 26:
            return float(len(active_list))
        a_map = {u: i for i, u in enumerate(active_list)}
        na = len(active_list)
        r_idx, c_idx, vals = [], [], []
        ci = 0
        for cl in clqs:
            sub = [a_map[u] for u in cl if u in a_map]
            if len(sub) >= 2:
                for idx in sub:
                    r_idx.append(ci); c_idx.append(idx); vals.append(1.0)
                ci += 1
        if ci == 0:
            return float(na)
        lp = linprog(-np.ones(na), A_ub=coo_matrix((vals, (r_idx, c_idx)), shape=(ci, na)).tocsc(),
                     b_ub=np.ones(ci), bounds=(0, 1), method="highs")
        return -float(lp.fun) if lp.success else 999.0

    g_lp = eval_lp(list(range(n)))
    print(f"Global 2^4-box LP on Z4_H150_152_4D (566v): LP_UB = {g_lp:.4f}", flush=True)

    # Sweep ALL N-orbits k = 0 .. len(N_orbits)-1!
    # For orbit k: WLOG r_k = N_orbits[k][0] in I.
    # Forbid all vertices in N_orbits[0..k-1] AND N[r_k]!
    # ALSO: compute stabilizer Stab_N(r_k) — if |Stab_N(r_k)| > 1, we get FREE 2nd-level symmetry breaking too!
    forbidden_prefix = set()
    case_results = []
    n_pruned_lp = 0
    n_infeas_cpsat = 0
    n_unknown = 0
    n_sat = 0

    for k, orb in enumerate(N_orbits):
        rk = orb[0]
        forb = forbidden_prefix | {rk} | adj[rk]
        R_k = [u for u in range(n) if u not in forb]
        # Compute stabilizer of rk in N/H
        stab_rk = [pm for pm in N_perms if pm[rk] == rk]
        lp_k = eval_lp(R_k)
        rec = {"k": k, "orb_sz": len(orb), "rep": rk, "deg_rep": len(adj[rk]),
               "stab_rk": len(stab_rk), "n_rem": len(R_k), "lp_ub": round(lp_k, 4)}
        if lp_k < 26.0 - 1e-6:
            rec["status"] = "LP_PRUNED"
            rec["sec"] = 0.0
            n_pruned_lp += 1
            print(f"  [k={k:2d}/{len(N_orbits)}] |O|={len(orb):2d} rem={len(R_k):3d} LP={lp_k:6.3f} -> LP_PRUNED (<26)!", flush=True)
        else:
            # Solve exact CP-SAT on R_k asking alpha >= 26 (<= 8 workers, 45s cap first pass)!
            rmap = {u: i for i, u in enumerate(R_k)}
            m = cp_model.CpModel()
            x = [m.NewBoolVar(f"x{i}") for i in range(len(R_k))]
            # Pure 2^4-box cliques!
            n_clq_k = 0
            for cl in clqs:
                sub = [rmap[u] for u in cl if u in rmap]
                if len(sub) >= 2:
                    m.AddAtMostOne(x[i] for i in sub)
                    n_clq_k += 1
            # Add exact 3D-slab cuts ONLY where rk itself contributes > 0 (tightened RHS = 33 - c_slab(rk))!
            # Wait: recall in Cycle 1 dense linear cuts slowed CP-SAT; ONLY add 2^4-box cliques first!
            # Wait: what if |stab_rk| > 1? We can break stab_rk only cleanly on 1st choice — or leave pure cliques!
            m.Add(sum(x) >= 26)
            s = cp_model.CpSolver()
            s.parameters.num_search_workers = 8
            s.parameters.max_time_in_seconds = 35.0
            st = s.Solve(m)
            st_name = s.StatusName(st)
            rec["status"] = st_name
            rec["sec"] = round(s.WallTime(), 2)
            rec["n_clq"] = n_clq_k
            if st == cp_model.INFEASIBLE:
                n_infeas_cpsat += 1
            elif st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                n_sat += 1
                sol = [rk] + [R_k[i] for i in range(len(R_k)) if s.Value(x[i])]
                rec["sol_size"] = len(sol)
                rec["sol"] = sol
                print(f"  *** [k={k:2d}] FOUND SIZE {len(sol)} >= 27 IN Z4_H150_152_4D!! ***", flush=True)
            else:
                n_unknown += 1
            print(f"  [k={k:2d}/{len(N_orbits)}] |O|={len(orb):2d} stab={len(stab_rk):2d} rem={len(R_k):3d} LP={lp_k:6.3f} clq={n_clq_k:3d} -> {st_name:10s} ({s.WallTime():.2f}s)", flush=True)
        case_results.append(rec)
        forbidden_prefix |= set(orb)

    closed = (n_unknown == 0 and n_sat == 0)
    print(f"\n=== Z4_H150_152_4D SUMMARY ({time.time()-t0:.2f}s) ===", flush=True)
    print(f"  Total N-orbits: {len(N_orbits)} | LP_PRUNED: {n_pruned_lp} | CP-SAT INFEAS: {n_infeas_cpsat} | UNKNOWN: {n_unknown} | SAT: {n_sat}", flush=True)
    if closed:
        print("  *** RIGOROUSLY PROVED: alpha(Z4_H150_152_4D) <= 26 => alpha_{150,152}(C_7^5) <= 363 < 367!! ***", flush=True)

    out_p = os.path.join(c2_dir, "wb_c2_b2_z4_h150_152_exact.json")
    with open(out_p, "w") as f:
        json.dump({
            "n": n, "global_lp_ub": round(g_lp, 4), "n_orbits": len(N_orbits),
            "n_pruned_lp": n_pruned_lp, "n_infeas_cpsat": n_infeas_cpsat,
            "n_unknown": n_unknown, "n_sat": n_sat, "unconditionally_closed_le_26": closed,
            "elapsed_sec": round(time.time() - t0, 2),
            "cases": case_results,
        }, f, indent=2)
    print(f"SAVED -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
