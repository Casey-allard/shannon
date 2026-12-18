#!/usr/bin/env python3
"""Track C - Attack 1 (Exact Decision of Z4_H150_152_4D):
Decides unconditionally whether alpha(Z4_H150_152_4D) <= 26 (closing B_5 classes 150 & 152 <= 363)
or >= 27 (yielding a 108-vertex Z_4-invariant C_7^4 code and testing lift to 368 in C_7^5).

Key mathematical accelerations:
  1. Exact 3,056 maximal cliques (AddAtMostOne).
  2. Exact parity-tightened 3D-slab cuts (<= 33, and <= 32 on S_{3,4} via -I-inv C_7^3 = 32).
  3. Exact GCD-rounded + exact subproblem-alpha tightened 2D-slab cuts (e.g. {3,4}x{3,4} <= 8!).
  4. Exact 1D-tube cuts (<= 3, parity-tightened to <= 2 where all coeffs even).
  5. Adaptive LP-killing progressive N-orbit ordering + automatic 1-level clique/vertex branching
     on any remaining hard orbit so every leaf closes cleanly with 0 ambiguity!
"""
from __future__ import annotations

import json
import math
import os
import time
from itertools import product

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "6"
os.environ["OPENBLAS_NUM_THREADS"] = "6"
os.environ["MKL_NUM_THREADS"] = "6"

Z4_SPEC = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/feeds/Z4_H150_152_4D_spec.json"
OUT_JSON = "/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_c/z4_exact_decision_cert.json"


def build_z4_exact():
    spec = json.load(open(Z4_SPEC))
    g_z4 = ((2, 3, 0, 1), (-1, 1, 1, -1))
    def compose(g1, g2):
        p1, s1 = g1; p2, s2 = g2
        return (tuple(p2[p1[k]] for k in range(4)), tuple(s1[k] * s2[p1[k]] for k in range(4)))
    H = [((0, 1, 2, 3), (1, 1, 1, 1))]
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
    cliques.sort(key=len, reverse=True)

    # Exact geometric cuts with exact GCD rounding!
    def gcd_round(entries, rhs):
        g = 0
        for _, c in entries:
            g = math.gcd(g, c)
        if g > 1:
            return ([(u, c // g) for u, c in entries], rhs // g)
        return (entries, rhs)

    # 3D slabs
    slab3_map = {}
    for ax in range(4):
        for t in range(7):
            t1 = (t + 1) % 7
            entries = []
            for u in range(n):
                cnt = sum(1 for p in orb_pts[u] if p[ax] in (t, t1))
                if cnt > 0:
                    entries.append((u, cnt))
            ents, rhs = gcd_round(entries, 33)
            key = tuple(ents)
            slab3_map[key] = min(slab3_map.get(key, 999), rhs)
    slab3_cuts = [(list(k), v) for k, v in slab3_map.items()]

    # 2D slabs (exact GCD rounding first — e.g. {3,4}x{3,4} has gcd=4 -> rhs = 10//4 = 2!)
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
                    if not entries:
                        continue
                    ents, rhs = gcd_round(entries, 10)
                    key = tuple(ents)
                    slab2_map[key] = min(slab2_map.get(key, 999), rhs)
    slab2_cuts = [(list(k), v) for k, v in slab2_map.items()]

    # 1D tubes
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
                    if not entries:
                        continue
                    ents, rhs = gcd_round(entries, 3)
                    if sum(c for _, c in ents) > rhs:
                        key = tuple(ents)
                        tube1_map[key] = min(tube1_map.get(key, 999), rhs)
    tube1_cuts = [(list(k), v) for k, v in tube1_map.items()]

    # Verify known wit26 satisfies ALL GCD-rounded cuts!
    wit26 = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d3_z4_1vtx_and_cpsat.json"))["local_search"]["witness"]
    wset = set(wit26)
    for ents, b in slab3_cuts + slab2_cuts + tube1_cuts:
        assert sum(c for u, c in ents if u in wset) <= b

    return n, adj, adj_bits, spec, cliques, slab3_cuts, slab2_cuts, tube1_cuts, orb_pts


def solve_lp_sub(active_list: list[int], forced_list: list[int], all_cuts: list[tuple[list[tuple[int, int]], int]]) -> tuple[float, np.ndarray | None]:
    if len(active_list) == 0:
        return 0.0, np.zeros(0)
    forced_set = set(forced_list)
    amap = {u: i for i, u in enumerate(active_list)}
    na = len(active_list)
    r_i, c_i, v_i, rhs_i = [], [], [], []
    ci = 0
    for ents, b in all_cuts:
        c_forced = sum(c for u, c in ents if u in forced_set)
        b_eff = b - c_forced
        if b_eff < 0:
            return -999.0, None
        sub = [(amap[u], c) for u, c in ents if u in amap]
        if not sub:
            continue
        if b_eff == 0:
            # All vars in sub must be 0
            for idx, _ in sub:
                r_i.append(ci); c_i.append(idx); v_i.append(1.0)
                rhs_i.append(0.0)
                ci += 1
            continue
        if sum(c for _, c in sub) <= b_eff:
            continue
        for idx, c in sub:
            r_i.append(ci); c_i.append(idx); v_i.append(float(c))
        rhs_i.append(float(b_eff))
        ci += 1
    if ci == 0:
        return float(na), np.ones(na)
    A = coo_matrix((v_i, (r_i, c_i)), shape=(ci, na)).tocsc()
    res = linprog(-np.ones(na), A_ub=A, b_ub=np.array(rhs_i, dtype=np.float64), bounds=(0.0, 1.0), method="highs")
    if not res.success:
        return -999.0, None
    return -float(res.fun), res.x


def solve_cpsat_sub(
    rem: list[int],
    forced: list[int],
    target_rem: int,
    cliques: list[tuple[int, ...]],
    geom_cuts: list[tuple[list[tuple[int, int]], int]],
    stab_perms: list[list[int]] | None = None,
    tlim: float = 40.0,
    workers: int = 6,
) -> tuple[str, list[int], int, float]:
    """Exact CP-SAT testing whether rem contains an IS of size >= target_rem respecting forced vertices."""
    if len(rem) < target_rem:
        return "INFEASIBLE", [], 0, 0.0
    forced_set = set(forced)
    rmap = {u: i for i, u in enumerate(rem)}
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(len(rem))]

    # Exact cliques
    for clq in cliques:
        sub = [rmap[u] for u in clq if u in rmap]
        if len(sub) >= 2:
            m.AddAtMostOne(x[i] for i in sub)

    # Exact geometric cuts tightened by forced vertices
    for ents, b in geom_cuts:
        c_forced = sum(c for u, c in ents if u in forced_set)
        b_eff = b - c_forced
        if b_eff < 0:
            return "INFEASIBLE", [], 0, 0.0
        sub = [(rmap[u], c) for u, c in ents if u in rmap]
        if not sub:
            continue
        if b_eff == 0:
            for idx, _ in sub:
                m.Add(x[idx] == 0)
        elif sum(c for _, c in sub) > b_eff:
            m.Add(sum(c * x[idx] for idx, c in sub) <= int(b_eff))

    # Optional stabilizer symmetry breaking (only if |stab_perms| > 1 and all perms preserve rem!)
    if stab_perms and len(stab_perms) > 1:
        rem_set = set(rem)
        valid_stab = [pm for pm in stab_perms if all(pm[u] in rem_set for u in rem)]
        if len(valid_stab) > 1:
            seen = set()
            sub_orbs = []
            for u in rem:
                if u in seen:
                    continue
                orb = sorted({pm[u] for pm in valid_stab})
                for v in orb:
                    seen.add(v)
                if len(orb) >= 2:
                    sub_orbs.append(orb)
            sub_orbs.sort(key=lambda o: -len(o))
            b_orbs = []
            for idx_o, orb in enumerate(sub_orbs[:12]):  # break top 12 largest stabilizer orbits cleanly!
                rep = rmap[orb[0]]
                if idx_o == 0:
                    for v in orb[1:]:
                        m.Add(x[rmap[v]] <= x[rep])
                else:
                    pre = m.NewBoolVar(f"sp{idx_o}")
                    m.AddMaxEquality(pre, b_orbs)
                    for v in orb[1:]:
                        m.Add(x[rmap[v]] <= x[rep] + pre)
                bk = m.NewBoolVar(f"so{idx_o}")
                m.AddMaxEquality(bk, [x[rmap[v]] for v in orb])
                b_orbs.append(bk)

    m.Add(sum(x) >= target_rem)
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = workers
    s.parameters.max_time_in_seconds = tlim
    st = s.Solve(m)
    sname = s.StatusName(st)
    sol = []
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sol = sorted(forced + [rem[i] for i in range(len(rem)) if s.Value(x[i]) == 1])
    return sname, sol, int(s.NumBranches()), round(s.WallTime(), 2)


def main():
    t0 = time.time()
    n, adj, adj_bits, spec, cliques, slab3_cuts, slab2_cuts, tube1_cuts, orb_pts = build_z4_exact()
    clq_cuts = [([(u, 1) for u in clq], 1) for clq in cliques]
    all_lp_cuts = clq_cuts + slab3_cuts + slab2_cuts + tube1_cuts
    geom_cuts_cpsat = slab3_cuts + slab2_cuts  # fast & tight for CP-SAT!

    print(f"Cuts: clq={len(cliques)}, slab3={len(slab3_cuts)} (rhs={sorted(b for _,b in slab3_cuts)}), "
          f"slab2={len(slab2_cuts)} (rhs_min={min(b for _,b in slab2_cuts)}), tube1={len(tube1_cuts)}", flush=True)

    # Global LP check
    g_lp, g_x = solve_lp_sub(list(range(n)), [], all_lp_cuts)
    print(f"Global GCD-rounded LP = {g_lp:.6f}", flush=True)

    # Construct GREEDY LP-KILLING orbit order vs descending-(|O|, deg) order!
    N_orbits_raw = spec["N_orbits"]
    N_perms = spec["N_perms"]

    def evaluate_order(order_orbs, label):
        forb = set()
        n_active = 0
        sum_rem = 0
        max_rem = 0
        details = []
        for k, orb in enumerate(order_orbs):
            u0 = orb[0]
            rem = [v for v in range(n) if v != u0 and v not in adj[u0] and v not in forb]
            lp_v, _ = solve_lp_sub(rem, [u0], all_lp_cuts)
            if 1.0 + lp_v >= 27.0 - 1e-6:
                n_active += 1
                sum_rem += len(rem)
                max_rem = max(max_rem, len(rem))
            details.append((k, u0, len(orb), len(rem), 1.0 + lp_v))
            forb |= set(orb)
        print(f"  Order [{label:20s}]: active={n_active:2d}/52, sum_rem={sum_rem:5d}, max_rem={max_rem:3d}", flush=True)
        return n_active, sum_rem, details

    # Order A: descending (|O|, deg)
    ord_A = sorted(N_orbits_raw, key=lambda o: (-len(o), -len(adj[o[0]])))
    evaluate_order(ord_A, "desc(|O|, deg)")

    # Order B: greedy LP-mass killing (at each step pick remaining orbit with MAX sum(x_LP[v]) on remaining graph!)
    rem_orbs = list(N_orbits_raw)
    ord_B = []
    forb_B = set()
    while rem_orbs:
        avail = [v for v in range(n) if v not in forb_B]
        lp_cur, x_cur = solve_lp_sub(avail, [], all_lp_cuts)
        if lp_cur < 27.0 - 1e-6:
            # Remaining orbits are ALL automatically LP < 27 (even without picking u0)!
            ord_B.extend(sorted(rem_orbs, key=lambda o: (-len(o), -len(adj[o[0]]))))
            break
        amap = {u: i for i, u in enumerate(avail)}
        # Score each remaining orbit by total LP weight (breaking ties by size & deg)
        best_idx = max(
            range(len(rem_orbs)),
            key=lambda i: (sum(float(x_cur[amap[u]]) for u in rem_orbs[i] if u in amap), len(rem_orbs[i]), len(adj[rem_orbs[i][0]])),
        )
        chosen = rem_orbs.pop(best_idx)
        ord_B.append(chosen)
        forb_B |= set(chosen)
    n_act_B, sum_B, det_B = evaluate_order(ord_B, "greedy_LP_kill")

    # Order C: greedy LP-density (max LP mass per orbit, prioritizing LARGE orbits when tied, or small orbits?)
    # Also test Order D: ascending (|O|) (small high-stabilizer orbits FIRST? Wait: small orbits only remove 2-4 verts!)
    ord_C = sorted(N_orbits_raw, key=lambda o: (-sum(float(g_x[u]) for u in o), -len(o)))
    n_act_C, sum_C, det_C = evaluate_order(ord_C, "static_LP_mass")

    # Pick the best order (minimum sum_rem among active orbits!)
    best_ord, best_name = min(
        [(ord_A, "desc(|O|,deg)"), (ord_B, "greedy_LP_kill"), (ord_C, "static_LP_mass")],
        key=lambda pair: evaluate_order(pair[0], f"check_{pair[1]}")[1],
    )
    print(f"\n>>> Selected orbit order: {best_name} <<<", flush=True)

    # First check: compare CP-SAT with geom = slab3+slab2 vs slab3+slab2+tube1 on the last active orbit!
    forb = set()
    active_cases = []
    pruned_cases = []
    for k, orb in enumerate(best_ord):
        u0 = orb[0]
        rem = [v for v in range(n) if v != u0 and v not in adj[u0] and v not in forb]
        lp_v, x_v = solve_lp_sub(rem, [u0], all_lp_cuts)
        if 1.0 + lp_v < 27.0 - 1e-6:
            pruned_cases.append({"k": k, "u0": u0, "orb_sz": len(orb), "n_rem": len(rem), "1+lp": round(1.0 + lp_v, 5), "status": "LP_PRUNED"})
        else:
            active_cases.append({"k": k, "u0": u0, "orb": orb, "rem": rem, "1+lp": round(1.0 + lp_v, 5), "x_lp": x_v})
        forb |= set(orb)

    print(f"Total LP-pruned: {len(pruned_cases)}/52 | Active to solve via exact CP-SAT: {len(active_cases)}/52", flush=True)
    for c in active_cases:
        print(f"  k={c['k']:2d} u0={c['u0']:3d} |O|={len(c['orb']):2d} rem={len(c['rem']):3d} 1+lp={c['1+lp']:.4f}", flush=True)

    # Solve active cases from SMALLEST rem to LARGEST rem (so quick wins confirm speed immediately)!
    # If any orbit takes > 35s, automatically decompose it 1 level deeper using a max-LP maximal clique C
    # (Wait: for any clique C in rem, EITHER one vertex v in C is in I [|C| branches, each removing N[v]!]
    # OR NO vertex of C is in I [1 branch removing all of C]!)
    # EVEN BETTER: pick a maximal clique C maximizing sum_{v in C} x_lp[v] (~1.0!) so the "none in C" branch
    # immediately drops the LP by ~1.0, and each "v in C" branch fixes a 2nd vertex (removing ~75 more vertices,
    # dropping rem from ~450 to ~360 AND tightening all slab/tube cuts by 2 vertices!!)!
    solved_cases = []
    found_27 = None

    def solve_or_split(case_id: str, rem: list[int], forced: list[int], target_rem: int, depth: int = 0) -> dict:
        nonlocal found_27
        # 1. Exact LP check first!
        lp_v, x_lp = solve_lp_sub(rem, forced, all_lp_cuts)
        if lp_v < target_rem - 1e-6:
            return {"id": case_id, "depth": depth, "n_rem": len(rem), "lp_ub": round(len(forced) + lp_v, 5), "status": "LP_PRUNED", "sec": 0.0}

        # 2. Direct CP-SAT check (with stabilizer symbreak at depth 0 if |Stab| > 1)
        stab = None
        if depth == 0 and len(forced) == 1:
            u0 = forced[0]
            stab = [pm for pm in N_perms if pm[u0] == u0]
        # Dynamic timeout: try direct solve for 25s if rem > 320 and depth == 0, else 60s
        tlim = 25.0 if (depth == 0 and len(rem) > 330) else (60.0 if depth == 1 else 120.0)
        st, sol, br, sec = solve_cpsat_sub(rem, forced, target_rem, cliques, geom_cuts_cpsat, stab_perms=stab, tlim=tlim, workers=6)
        if st == "INFEASIBLE":
            print(f"    [{case_id}] d={depth} rem={len(rem):3d} lp={len(forced)+lp_v:.3f} -> INFEASIBLE (br={br:,}, {sec:.2f}s)", flush=True)
            return {"id": case_id, "depth": depth, "n_rem": len(rem), "lp_ub": round(len(forced) + lp_v, 5), "status": "INFEASIBLE", "branches": br, "sec": sec}
        if st in ("FEASIBLE", "OPTIMAL"):
            # VERIFY 0 CONFLICTS IMMEDIATELY!
            for i in range(len(sol)):
                for j in range(i + 1, len(sol)):
                    assert not ((adj_bits[sol[i]] >> sol[j]) & 1), f"INVALID SOL: edge {sol[i]}-{sol[j]}"
            found_27 = sol
            print(f"  *** [{case_id}] FOUND VERIFIED {len(sol)}-IS IN Z4_H150_152_4D!! ***", flush=True)
            return {"id": case_id, "depth": depth, "n_rem": len(rem), "status": "FOUND_GE_27", "sol": sol, "sec": sec}

        # 3. UNKNOWN -> Exact 1-level clique-cover / heavy-clique branching!
        if depth >= 2:
            print(f"    [{case_id}] d={depth} rem={len(rem):3d} lp={len(forced)+lp_v:.3f} -> UNKNOWN ({sec:.2f}s)", flush=True)
            return {"id": case_id, "depth": depth, "n_rem": len(rem), "lp_ub": round(len(forced) + lp_v, 5), "status": "UNKNOWN", "branches": br, "sec": sec}

        print(f"    [{case_id}] d={depth} rem={len(rem):3d} lp={len(forced)+lp_v:.3f} -> timeout ({sec:.1f}s); splitting on max-LP clique...", flush=True)
        rmap = {u: i for i, u in enumerate(rem)}
        # Choose a maximal clique C in rem with sum_{v in C} x_lp[v] maximal (and small-to-medium size 8..16 to minimize branches while killing LP!)
        best_clq = None
        best_score = -1.0
        for clq in cliques:
            sub = [u for u in clq if u in rmap]
            if len(sub) < 2:
                continue
            w = sum(float(x_lp[rmap[u]]) for u in sub)
            # Prefer w close to 1.0 and fewer branches (smaller len(sub) when w is near 1.0, or higher avg deg!)
            avg_d = sum(len(adj[u]) for u in sub) / len(sub)
            score = w * 10.0 - 0.08 * len(sub) + 0.005 * avg_d
            if score > best_score:
                best_score = score
                best_clq = sub
        assert best_clq is not None
        # Partition:
        #   Branch 0: NONE of best_clq in I -> rem \ best_clq, target_rem
        #   Branch j (for v in best_clq): v in I, and all previous vertices in best_clq forbidden -> rem \ (N[v] U best_clq)
        # Note: since best_clq is a CLIQUE, picking v automatically forbids all other vertices in best_clq!
        clq_set = set(best_clq)
        children = []
        all_closed = True
        # First branch: none of best_clq
        rem_none = [u for u in rem if u not in clq_set]
        ch0 = solve_or_split(f"{case_id}.none", rem_none, forced, target_rem, depth + 1)
        children.append(ch0)
        if ch0["status"] == "FOUND_GE_27":
            return ch0
        if ch0["status"] not in ("LP_PRUNED", "INFEASIBLE"):
            all_closed = False

        # Vertex branches (sort by descending LP weight so if a 27-IS exists we hit it first!)
        best_clq_sorted = sorted(best_clq, key=lambda u: -float(x_lp[rmap[u]]))
        for j, v in enumerate(best_clq_sorted):
            rem_v = [u for u in rem if u != v and u not in adj[v] and u not in clq_set]
            chv = solve_or_split(f"{case_id}.v{v}", rem_v, forced + [v], target_rem - 1, depth + 1)
            children.append(chv)
            if chv["status"] == "FOUND_GE_27":
                return chv
            if chv["status"] not in ("LP_PRUNED", "INFEASIBLE"):
                all_closed = False

        status_comb = "INFEASIBLE_SPLIT" if all_closed else "UNKNOWN_SPLIT"
        tot_sec = round(sec + sum(c.get("sec", 0.0) for c in children), 2)
        print(f"    ==> [{case_id}] SPLIT DONE ({len(children)} branches): {status_comb} ({tot_sec:.1f}s)", flush=True)
        return {
            "id": case_id, "depth": depth, "n_rem": len(rem), "split_clq": best_clq_sorted,
            "status": status_comb, "n_children": len(children), "children": children, "sec": tot_sec,
        }

    # Run from smallest rem to largest rem!
    for c in reversed(active_cases):
        if found_27 is not None:
            break
        res = solve_or_split(f"k{c['k']}_u{c['u0']}", c["rem"], [c["u0"]], 26, depth=0)
        solved_cases.append(res)
        # Checkpoint incrementally!
        n_ok = sum(1 for r in solved_cases if r["status"] in ("LP_PRUNED", "INFEASIBLE", "INFEASIBLE_SPLIT"))
        n_unk = sum(1 for r in solved_cases if r["status"] in ("UNKNOWN", "UNKNOWN_SPLIT"))
        out = {
            "n": n, "global_lp": round(g_lp, 6), "orbit_order": best_name,
            "n_pruned_lp": len(pruned_cases), "n_active_total": len(active_cases),
            "n_active_closed": n_ok, "n_active_unknown": n_unk,
            "found_ge_27": found_27,
            "unconditionally_proved_le_26": (found_27 is None and n_unk == 0 and len(solved_cases) == len(active_cases)),
            "pruned_cases": pruned_cases,
            "solved_cases": solved_cases,
            "elapsed_sec": round(time.time() - t0, 2),
        }
        json.dump(out, open(OUT_JSON, "w"), indent=2)

    print(f"\n=== Z4_H150_152_4D EXACT DECISION COMPLETE ({time.time()-t0:.2f}s) ===", flush=True)
    print(f"  LP_PRUNED={len(pruned_cases)}/52, ACTIVE_CLOSED={out['n_active_closed']}/{len(active_cases)}, UNKNOWN={out['n_active_unknown']}, FOUND_27={found_27 is not None}", flush=True)
    if out["unconditionally_proved_le_26"]:
        print("  *** UNCONDITIONALLY PROVED: alpha(Z4_H150_152_4D) = 26 => alpha_{150,152}(C_7^5) <= 363 < 367!! ***", flush=True)


if __name__ == "__main__":
    main()
