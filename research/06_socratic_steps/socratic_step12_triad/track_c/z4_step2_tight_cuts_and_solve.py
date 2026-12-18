#!/usr/bin/env python3
"""Track C - Attack 1 (Step 2):
1. Compute exact alpha of -I-invariant C_7^3 \ {0} (exact parity tightening of slab S_{3,4}!).
2. Also check exact H-invariant 3D-slab and 2D-slab tight RHS (parity / subproblem alpha).
3. Benchmark HiGHS MILP vs OR-Tools CP-SAT with exact geometric cuts (clq + slab3 + slab2 + tube1)
   both globally (sum(x) >= 27) and on progressive N-orbits (with 32+/52 already LP-pruned!).
"""
from __future__ import annotations

import json
import os
import time
from itertools import product

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "6"
os.environ["OPENBLAS_NUM_THREADS"] = "6"
os.environ["MKL_NUM_THREADS"] = "6"

Z4_SPEC = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/feeds/Z4_H150_152_4D_spec.json"
OUT_JSON = "/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_c/z4_step2_solver_bench.json"


def solve_minus_I_c7_3():
    """Exact max size of a (-I)-invariant independent set in C_7^3 \ {0} (i.e., A and -A conflict-free!)."""
    pts3 = list(product(range(7), repeat=3))
    p2i = {p: i for i, p in enumerate(pts3)}
    d3 = [dt for dt in product((-1, 0, 1), repeat=3) if any(dt)]
    # Pair p with -p for p != 0
    seen = set()
    pairs = []
    for p in pts3:
        if p == (0, 0, 0) or p in seen:
            continue
        np_ = tuple((-x) % 7 for x in p)
        seen.add(p)
        seen.add(np_)
        # Check if p and -p conflict in C_7^3 (difference 2p in [-1,1]^3 mod 7)
        diff = [min((p[k] - np_[k]) % 7, (np_[k] - p[k]) % 7) for k in range(3)]
        if all(d <= 1 for d in diff):
            continue
        pairs.append((p, np_))
    m = len(pairs)
    adj = [set() for _ in range(m)]
    for i in range(m):
        pi, npi = pairs[i]
        for j in range(i + 1, m):
            pj, npj = pairs[j]
            # Conflict if pi~pj or pi~npj
            ok = True
            for a in (pi, npi):
                for b in (pj, npj):
                    if all(min((a[k] - b[k]) % 7, (b[k] - a[k]) % 7) <= 1 for k in range(3)):
                        ok = False
                        break
                if not ok:
                    break
            if not ok:
                adj[i].add(j)
                adj[j].add(i)
    # Exact CP-SAT with 2^3 box cliques
    box3 = list(product((0, 1), repeat=3))
    p_to_pair = {}
    for idx, (a, b) in enumerate(pairs):
        p_to_pair[a] = idx
        p_to_pair[b] = idx
    clqs = set()
    for p in pts3:
        cl = tuple(sorted({p_to_pair[tuple((p[k] + b[k]) % 7 for k in range(3))]
                           for b in box3 if tuple((p[k] + b[k]) % 7 for k in range(3)) in p_to_pair}))
        if len(cl) >= 2:
            clqs.add(cl)
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"p{i}") for i in range(m)]
    for cl in clqs:
        model.AddAtMostOne(x[i] for i in cl)
    # Also ensure all edges covered
    for i in range(m):
        for j in adj[i]:
            if i < j:
                model.Add(x[i] + x[j] <= 1)
    model.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 6
    st = s.Solve(model)
    val = int(round(s.ObjectiveValue()))
    print(f"[Exact -I-inv C_7^3 \\ {{0}}] m={m} pairs, status={s.StatusName(st)}, max_pairs={val} => max_verts={2*val} (in {s.WallTime():.3f}s)", flush=True)
    return 2 * val


def build_z4_and_cuts():
    spec = json.load(open(Z4_SPEC))
    g_z4 = ((2, 3, 0, 1), (-1, 1, 1, -1))
    # Generate H
    H = [((0, 1, 2, 3), (1, 1, 1, 1))]
    def compose(g1, g2):
        p1, s1 = g1; p2, s2 = g2
        return (tuple(p2[p1[k]] for k in range(4)), tuple(s1[k] * s2[p1[k]] for k in range(4)))
    cur = g_z4
    for _ in range(3):
        H.append(cur)
        cur = compose(cur, g_z4)
    def apply_el(pt, g):
        p, s = g
        return tuple((s[k] * pt[p[k]]) % 7 for k in range(4))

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
    assert n == 566
    orb_pts = [[pts4[vi] for vi in all_orbs[oid]] for oid in valid]

    adj_bits = [0] * n
    adj = [set() for _ in range(n)]
    for u, v in spec["edges"]:
        adj[u].add(v); adj[v].add(u)
        adj_bits[u] |= (1 << v); adj_bits[v] |= (1 << u)

    # All 3,056 maximal cliques
    cliques = []
    all_ones = (1 << n) - 1
    def bk(R, P, X):
        if P == 0 and X == 0:
            clq = []
            tmp = R
            while tmp:
                lsb = tmp & -tmp
                clq.append(lsb.bit_length() - 1)
                tmp ^= lsb
            cliques.append(tuple(clq))
            return
        px = P | X
        best_u = -1; best_deg = -1; tmp = px
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            deg = (P & adj_bits[u]).bit_count()
            if deg > best_deg:
                best_deg = deg; best_u = u
            tmp ^= lsb
        cand = P & ~adj_bits[best_u]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            bk(R | lsb, P & adj_bits[v], X & adj_bits[v])
            P ^= lsb; X |= lsb; cand ^= lsb
    bk(0, all_ones, 0)

    # 3D-slab cuts (checking parity on S_{3,4}!)
    slab3_map = {}
    for ax in range(4):
        for t in range(7):
            t1 = (t + 1) % 7
            entries = []
            for u in range(n):
                cnt = sum(1 for p in orb_pts[u] if p[ax] in (t, t1))
                if cnt > 0:
                    entries.append((u, cnt))
            rhs = 33
            # If all coeffs are even, tighten rhs by parity (and if {3,4} use exact -I bound!)
            if all(c % 2 == 0 for _, c in entries):
                rhs = 32
            key = tuple(entries)
            slab3_map[key] = min(slab3_map.get(key, 999), rhs)
    slab3_cuts = [(list(k), v) for k, v in slab3_map.items()]

    # 2D-slab cuts
    slab2_map = {}
    for a in range(4):
        for b in range(a + 1, 4):
            for sa in range(7):
                sa1 = (sa + 1) % 7
                for sb in range(7):
                    sb1 = (sb + 1) % 7
                    entries = []
                    for u in range(n):
                        cnt = sum(1 for p in orb_pts[u] if p[a] in (sa, sa1) and p[b] in (sb, sb1))
                        if cnt > 0:
                            entries.append((u, cnt))
                    rhs = 10
                    if all(c % 2 == 0 for _, c in entries):
                        # Still 10 (even)
                        pass
                    key = tuple(entries)
                    slab2_map[key] = min(slab2_map.get(key, 999), rhs)
    slab2_cuts = [(list(k), v) for k, v in slab2_map.items()]

    # 1D-tube cuts (tighten by parity if all coeffs even -> rhs=2!)
    tube1_map = {}
    for free_ax in range(4):
        fix_axes = [ax for ax in range(4) if ax != free_ax]
        for s0 in range(7):
            for s1 in range(7):
                for s2 in range(7):
                    r0 = (s0, (s0 + 1) % 7)
                    r1 = (s1, (s1 + 1) % 7)
                    r2 = (s2, (s2 + 1) % 7)
                    entries = []
                    for u in range(n):
                        cnt = sum(
                            1 for p in orb_pts[u]
                            if p[fix_axes[0]] in r0 and p[fix_axes[1]] in r1 and p[fix_axes[2]] in r2
                        )
                        if cnt > 0:
                            entries.append((u, cnt))
                    rhs = 3
                    if entries and all(c % 2 == 0 for _, c in entries):
                        rhs = 2
                    if sum(c for _, c in entries) > rhs:
                        key = tuple(entries)
                        tube1_map[key] = min(tube1_map.get(key, 999), rhs)
    tube1_cuts = [(list(k), v) for k, v in tube1_map.items()]
    print(f"Parity-tightened cuts: slab3={[(len(e), b) for e, b in slab3_cuts]}, tube1(rhs=2)={sum(1 for _, b in tube1_cuts if b==2)}/{len(tube1_cuts)}", flush=True)
    return n, adj, adj_bits, spec, cliques, slab3_cuts, slab2_cuts, tube1_cuts, orb_pts


def main():
    t0 = time.time()
    max_minus_I_c73 = solve_minus_I_c7_3()
    n, adj, adj_bits, spec, cliques, slab3_cuts, slab2_cuts, tube1_cuts, orb_pts = build_z4_and_cuts()

    # Tighten S_{3,4} cuts with exact max_minus_I_c73!
    # Wait: verify! In slab S_{3,4} = {x_ax in {3,4}}, let A = I \cap {x_ax = 3}.
    # Because -I in H, I \cap {x_ax = 4} = -A! And since I is independent in C_7^4 and 3~4 in C_7,
    # A and -A must have NO conflict in C_7^3, and 0 is NOT in A (Wait: could (3,0,0,0) be in I?
    # CHECK! Does (3,0,0,0) conflict with (-3,0,0,0) = (4,0,0,0)? YES! Because 3 and 4 are adjacent in C_7,
    # so (3,0,0,0) and (4,0,0,0) differ by (1,0,0,0) in [-1,1]^4! Thus (3,0,0,0) is SELF-CONFLICTING under -I,
    # hence NOT in Z4_H150_152_4D! So A \subset C_7^3 \ {0} ALWAYS!!)
    for i, (ents, b) in enumerate(slab3_cuts):
        if b == 32 and max_minus_I_c73 < 32:
            slab3_cuts[i] = (ents, max_minus_I_c73)
    print(f"After exact -I-inv C_7^3 tightening: slab3 RHS = {[b for _, b in slab3_cuts]}", flush=True)

    # Also check: what about slab S_{0,0} = {x_ax = 0}? Every point in {x_ax = 0} \ {0} is paired with -x,
    # AND x and -x don't conflict unless x in {0, ±3}^3, so |I \cap {x_ax = 0}| <= max_minus_I_c73 too!
    # Wait: even better, check exact alpha of a single slice {x_ax = 0} vs {x_ax in {3,4}}!
    # Let's verify wit26 on the tightened cuts!
    wit26 = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d3_z4_1vtx_and_cpsat.json"))["local_search"]["witness"]
    wset = set(wit26)
    for ents, b in slab3_cuts:
        lhs = sum(c for u, c in ents if u in wset)
        assert lhs <= b, f"Tightened slab3 violated by wit26: {lhs} > {b}"

    # Check if we can tighten the 2D-slab {x_a in {3,4}, x_b in {3,4}} or {x_a in {3,4}, x_b in {t,t+1}}!
    # Also check global LP with tightened slab3!
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    def run_lp(cut_list):
        r, c, v, rhs = [], [], [], []
        for ci, (ents, b) in enumerate(cut_list):
            for u, coeff in ents:
                r.append(ci); c.append(u); v.append(float(coeff))
            rhs.append(float(b))
        A = coo_matrix((v, (r, c)), shape=(len(cut_list), n)).tocsc()
        res = linprog(-np.ones(n), A_ub=A, b_ub=np.array(rhs), bounds=(0, 1), method="highs")
        return -float(res.fun)

    clq_cuts = [([(u, 1) for u in clq], 1.0) for clq in cliques]
    lp_tight = run_lp(clq_cuts + slab3_cuts + slab2_cuts + tube1_cuts)
    print(f"Tightened Global LP = {lp_tight:.6f}!", flush=True)

    # Benchmark 1: CP-SAT global feasibility sum(x) >= 27 with AddAtMostOne(cliques) + slab3 + slab2 (30s)
    # Wait: compare 3 formulations on global sum(x) >= 27 (25s each) AND on hardest orbit k=19 / k=0!
    N_orbits = sorted(spec["N_orbits"], key=lambda o: (-len(o), -len(adj[o[0]])))

    def test_cpsat_global(name, use_slab3=True, use_slab2=False, use_tube1=False, use_symbreak=True, tlim=25.0):
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x{i}") for i in range(n)]
        for clq in cliques:
            m.AddAtMostOne(x[v] for v in clq)
        if use_slab3:
            for ents, b in slab3_cuts:
                m.Add(sum(c * x[u] for u, c in ents) <= int(b))
        if use_slab2:
            for ents, b in slab2_cuts:
                m.Add(sum(c * x[u] for u, c in ents) <= int(b))
        if use_tube1:
            for ents, b in tube1_cuts:
                m.Add(sum(c * x[u] for u, c in ents) <= int(b))
        if use_symbreak:
            # Clean compact orbit symmetry breaking using auxiliary indicator b_k = OR(x_v for v in orb_k)!
            # If b_k = 1 and all previous b_0..b_{k-1} = 0, then x[orb[0]] = 1!
            # Equivalently: for each v in orb[1:], x[v] <= x[rep] + sum(b_0..b_{k-1}) (only 52 b_k vars, NOT 566!)
            b_orbs = []
            for k, orb in enumerate(N_orbits):
                rep = orb[0]
                if k == 0:
                    for v in orb[1:]:
                        m.Add(x[v] <= x[rep])
                else:
                    # pre_any = OR(b_orbs)
                    pre = m.NewBoolVar(f"pre{k}")
                    m.AddMaxEquality(pre, b_orbs)
                    for v in orb[1:]:
                        m.Add(x[v] <= x[rep] + pre)
                bk = m.NewBoolVar(f"orb{k}")
                m.AddMaxEquality(bk, [x[u] for u in orb])
                b_orbs.append(bk)
        m.Add(sum(x) >= 27)
        s = cp_model.CpSolver()
        s.parameters.num_search_workers = 6
        s.parameters.max_time_in_seconds = tlim
        st = s.Solve(m)
        print(f"  [CP-SAT Global {name:22s}] status={s.StatusName(st):10s} branches={s.NumBranches():9,} conflicts={s.NumConflicts():8,} ({s.WallTime():.2f}s)", flush=True)
        sol = [v for v in range(n) if s.Value(x[v]) == 1] if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else []
        return {"name": name, "status": s.StatusName(st), "branches": int(s.NumBranches()), "conflicts": int(s.NumConflicts()), "sec": round(s.WallTime(), 2), "sol": sol}

    # Test cleanest global CP-SAT configs
    r1 = test_cpsat_global("clq+slab3+sym", True, False, False, True, 25.0)
    if r1["status"] in ("INFEASIBLE", "FEASIBLE", "OPTIMAL"):
        out = {"max_minus_I_c73": max_minus_I_c73, "lp_tight": lp_tight, "result": r1, "elapsed_sec": round(time.time() - t0, 2)}
        json.dump(out, open(OUT_JSON, "w"), indent=2)
        return
    r2 = test_cpsat_global("clq+slab3+slab2+sym", True, True, False, True, 25.0)
    if r2["status"] in ("INFEASIBLE", "FEASIBLE", "OPTIMAL"):
        out = {"max_minus_I_c73": max_minus_I_c73, "lp_tight": lp_tight, "result": r2, "elapsed_sec": round(time.time() - t0, 2)}
        json.dump(out, open(OUT_JSON, "w"), indent=2)
        return

    # Test progressive orbit k=19 (first non-LP-pruned orbit, smallest rem) and k=0 with CP-SAT!
    # First identify exact non-LP-pruned orbits under tightened slab3!
    all_cuts = clq_cuts + slab3_cuts + slab2_cuts + tube1_cuts
    forbidden = set()
    active_orbs = []
    for k, orb in enumerate(N_orbits):
        u0 = orb[0]
        rem = [v for v in range(n) if v != u0 and v not in adj[u0] and v not in forbidden]
        # LP on rem
        amap = {u: i for i, u in enumerate(rem)}
        na = len(rem)
        r_i, c_i, v_i, rhs_i = [], [], [], []
        ci = 0
        for ents, b in all_cuts:
            c0 = sum(coeff for u, coeff in ents if u == u0)
            b_eff = b - c0
            sub = [(amap[u], coeff) for u, coeff in ents if u in amap]
            if not sub or sum(coeff for _, coeff in sub) <= b_eff + 1e-9:
                continue
            for idx, coeff in sub:
                r_i.append(ci); c_i.append(idx); v_i.append(float(coeff))
            rhs_i.append(float(b_eff))
            ci += 1
        if ci == 0:
            lp_v = float(na)
        else:
            A = coo_matrix((v_i, (r_i, c_i)), shape=(ci, na)).tocsc()
            res = linprog(-np.ones(na), A_ub=A, b_ub=np.array(rhs_i), bounds=(0, 1), method="highs")
            lp_v = -float(res.fun) if res.success else 999.0
        if 1.0 + lp_v >= 27.0 - 1e-6:
            active_orbs.append((k, u0, len(orb), len(rem), round(1.0 + lp_v, 4), rem, set(forbidden)))
        forbidden |= set(orb)

    print(f"\nTightened progressive LP leaves {len(active_orbs)}/52 active orbits (pruned {52 - len(active_orbs)}/52)!", flush=True)
    for item in active_orbs:
        print(f"  active k={item[0]:2d} u0={item[1]:3d} |O|={item[2]:2d} rem={item[3]:3d} 1+lp={item[4]:.4f}", flush=True)

    # Benchmark CP-SAT on the last 3 active orbits (smallest rem) and first active orbit (k=0)!
    orb_bench = []
    for k, u0, osz, nrem, lp1, rem, forb in active_orbs[-4:]:
        rmap = {u: i for i, u in enumerate(rem)}
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x{i}") for i in range(nrem)]
        for clq in cliques:
            sub = [rmap[u] for u in clq if u in rmap]
            if len(sub) >= 2:
                m.AddAtMostOne(x[i] for i in sub)
        for ents, b in slab3_cuts + slab2_cuts:
            c0 = sum(coeff for u, coeff in ents if u == u0)
            sub = [(rmap[u], coeff) for u, coeff in ents if u in rmap]
            if sub and sum(coeff for _, coeff in sub) > b - c0:
                m.Add(sum(coeff * x[i] for i, coeff in sub) <= int(b - c0))
        m.Add(sum(x) >= 26)
        s = cp_model.CpSolver()
        s.parameters.num_search_workers = 6
        s.parameters.max_time_in_seconds = 15.0
        st = s.Solve(m)
        print(f"  [Orbit k={k:2d} rem={nrem:3d} 1+lp={lp1:.3f}] status={s.StatusName(st):10s} branches={s.NumBranches():8,} ({s.WallTime():.2f}s)", flush=True)
        orb_bench.append({"k": k, "rem": nrem, "1+lp": lp1, "status": s.StatusName(st), "branches": int(s.NumBranches()), "sec": round(s.WallTime(), 2)})

    out = {
        "max_minus_I_c73": max_minus_I_c73,
        "lp_tight": round(lp_tight, 6),
        "n_active_orbs": len(active_orbs),
        "global_r1": r1,
        "global_r2": r2,
        "orb_bench": orb_bench,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    json.dump(out, open(OUT_JSON, "w"), indent=2)
    print(f"Saved -> {OUT_JSON} ({out['elapsed_sec']}s)", flush=True)


if __name__ == "__main__":
    main()
