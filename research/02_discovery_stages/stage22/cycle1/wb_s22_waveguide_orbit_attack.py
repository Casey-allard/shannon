#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B:
Exact 147v K_2-Blowup 31-IS Orbit Enumeration & Exact Orbit-Branching Tightening of:
  1. W_{(1,2,3,-1)}({0,3}) (686v, [98, 108]; proving <= 104 IMMEDIATELY proves alpha(H_{(1,1,2,2,3)}) <= 364 < 367!)
  2. W_{(1,2,3,-1)}({0,2}) (686v, [100, 108])
"""
import json
import os
import time
from collections import Counter
from itertools import product
import numpy as np
from ortools.sat.python import cp_model


def build_waveguide(d, a, R):
    a = tuple(x % 7 for x in a)
    R_set = set(r % 7 for r in R)
    verts = [p for p in product(range(7), repeat=d) if sum(a[k] * p[k] for k in range(d)) % 7 in R_set]
    n = len(verts)
    v_idx = {p: i for i, p in enumerate(verts)}
    adj = [set() for _ in range(n)]
    deltas = [dt for dt in product((-1, 0, 1), repeat=d) if any(dt)]
    for i, p in enumerate(verts):
        for dt in deltas:
            q = tuple((p[k] + dt[k]) % 7 for k in range(d))
            j = v_idx.get(q)
            if j is not None and j > i:
                adj[i].add(j)
                adj[j].add(i)
    return verts, v_idx, adj


def enumerate_maximal_cliques(adj):
    n = len(adj)
    adj_bits = [0] * n
    for u in range(n):
        b = 0
        for v in adj[u]:
            b |= (1 << v)
        adj_bits[u] = b
    cliques = []

    def bk(R_list, P, X):
        if P == 0 and X == 0:
            if len(R_list) >= 2:
                cliques.append(tuple(sorted(R_list)))
            return
        PX = P | X
        best_u, best_c = -1, -1
        tmp = PX
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            tmp ^= lsb
            c = (P & adj_bits[u]).bit_count()
            if c > best_c:
                best_c = c
                best_u = u
        cand = P & ~adj_bits[best_u]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            cand ^= lsb
            bk(R_list + [v], P & adj_bits[v], X & adj_bits[v])
            P &= ~lsb
            X |= lsb

    bk([], (1 << n) - 1, 0)
    return cliques


def build_2band_147_and_orbits(a4, R2, special_ax, target_k=31):
    """
    For W_{a4}(R2) with R2 = {0, a4[special_ax]}, the 2-band x_{special_ax} in {0, 1}
    projects onto the 147v 3-residue graph G_147 in Z_7^3 with residues {-d, 0, +d}
    where d = a4[special_ax] mod 7, normal a3 = other 3 coords of a4.
    Enumerates ALL target_k-ISs of G_147 up to the exact symmetry group extending to B_2(0,1) of W_{a4}(R2)!
    """
    d_val = a4[special_ax] % 7
    assert sorted(R2) == sorted([0, d_val]) or sorted(R2) == sorted([0, (-d_val) % 7])
    # Determine exact residues in Z_7^3 for x_{special_ax} = 0 and x_{special_ax} = 1:
    # sum_{j!=ax} a_j x_j + a_ax x_ax in R2
    # x_ax = 0 => sum a3 . y in R2
    # x_ax = 1 => sum a3 . y in R2 - a_ax
    R_set = {r % 7 for r in R2}
    R_s0 = R_set
    R_s1 = {(r - d_val) % 7 for r in R_set}
    overlap = R_s0 & R_s1
    assert len(overlap) == 1, f"Expected overlap size 1, got {overlap}"
    r_mid = next(iter(overlap))
    R3 = sorted(R_s0 | R_s1)
    assert len(R3) == 3

    other_axes = [j for j in range(4) if j != special_ax]
    a3 = tuple(a4[j] % 7 for j in other_axes)
    verts3, v3_idx, adj3 = build_waveguide(3, a3, R3)
    assert len(verts3) == 147
    cliques3 = enumerate_maximal_cliques(adj3)

    # Compute exact automorphism group of G_147 that EXTENDS to W_{a4}(R2) preserving B_2(0,1):
    # 1. All 49 translations t in Z_7^3 with a3 . t = 0 mod 7 (extends with t_ax = 0, fixes slices 0 & 1!)
    H0_3 = [p for p in product(range(7), repeat=3) if sum(a3[k] * p[k] for k in range(3)) % 7 == 0]
    assert len(H0_3) == 49
    # 2. All signed permutations (perm3, signs3) of the 3 coords (plus optional slice swap x_ax -> 1 - x_ax,
    #    which negates a3.y + r_mid? Wait: check directly on W_{a4}(R2)!)
    # Let's check which signed permutations of Z_7^3 map a3.y -> +a3.y (preserving each residue)
    # OR map a3.y -> 2*r_mid - a3.y (negating a3.y + shift, swapping R_s0 <-> R_s1)!
    from itertools import permutations
    lin_syms = []  # (perm3, signs3, shift_val, swap_slices)
    for perm3 in permutations(range(3)):
        for fm in range(8):
            signs3 = tuple(-1 if ((fm >> k) & 1) else 1 for k in range(3))
            # Check how a3 . (signs3 * y[perm3]) relates to a3 . y
            # Linear functional coeff on y_m is signs3[k] * a3[k] where perm3[k] = m
            coeff = [0, 0, 0]
            for k in range(3):
                coeff[perm3[k]] = (signs3[k] * a3[k]) % 7
            if tuple(coeff) == a3:
                lin_syms.append((perm3, signs3, False))
            elif tuple((-c) % 7 for c in coeff) == a3:
                # Negates a3.y! Need a constant shift c0 in Z_7^3 with a3.c0 = 2*r_mid mod 7
                # so that a3.(c0 - y') = 2*r_mid - (-a3.y) Wait: a3.(y') = -a3.y,
                # so a3.(c0 + y') = 2*r_mid - a3.y, which swaps R_s0 <-> R_s1 and fixes r_mid!
                # And in 4D: x_ax -> 1 - x_ax sends a_ax * x_ax -> a_ax - a_ax * x_ax,
                # so a3.(c0 + y') + a_ax*(1 - x_ax) = (2*r_mid + a_ax) - (a3.y + a_ax*x_ax).
                # Check: R2 = {r_mid, r_mid + a_ax} (if r_mid in R_s0 and r_mid + a_ax in R_s0? Let's check!)
                # Sum of the two elements of R2 is sum(R2) mod 7.
                # For (c0 + y', 1 - x_ax) to map R2 -> R2, we need a3.c0 + a_ax == sum(R2) mod 7!
                lin_syms.append((perm3, signs3, True))

    # Build explicit vertex permutations of G_147 for all extending symmetries!
    r2_sum = sum(R2) % 7
    # Find a fixed vector c0_swap with a3 . c0_swap == (r2_sum - d_val) mod 7
    target_c0_res = (r2_sum - d_val) % 7
    c0_swap = next(p for p in product(range(7), repeat=3) if sum(a3[k] * p[k] for k in range(3)) % 7 == target_c0_res)

    sym_perms = []
    seen_p = set()
    for perm3, signs3, is_swap in lin_syms:
        for t in H0_3:
            p_map = []
            ok = True
            for y in verts3:
                ny = tuple(((signs3[k] * y[perm3[k]]) + t[k] + (c0_swap[k] if is_swap else 0)) % 7 for k in range(3))
                idx = v3_idx.get(ny)
                if idx is None:
                    ok = False
                    break
                p_map.append(idx)
            if ok:
                tp = tuple(p_map)
                if tp not in seen_p:
                    seen_p.add(tp)
                    sym_perms.append(tp)

    print(f"  G_147 (a3={a3}, R3={R3}, r_mid={r_mid}): |V|=147, |cliques|={len(cliques3)}, |Aut_ext|={len(sym_perms)}", flush=True)

    # First verify exact alpha(G_147) and enumerate ALL target_k-ISs up to Aut_ext using CP-SAT blocking!
    # Wait: even better, break translation symmetry FIRST (pin one vertex of residue r_mid, OR pin min-index vertex?
    # Wait: Aut_ext has ONLY 2 vertex orbits on G_147: the 49 vertices of r_mid and the 98 vertices of R3 \ {r_mid}!)
    # If we break symmetry by picking a solution S, adding its ENTIRE Aut_ext orbit to a set, and blocking via
    # a single CP-SAT nogood per orbit? No — blocking all 196 images of an orbit is tiny (196 linear cuts!)
    # OR even better: fix a vertex v0 in the 98-orbit? Wait: a 31-IS MUST contain some vertex in the 98-orbit
    # (since r_mid has only 49 vertices with alpha(49v) <= 14!).
    # Let's check exact alpha(r_mid) first, then pin ONE fixed vertex v_pin in the 98-orbit!
    # That immediately kills factor 98 of the symmetry group (reducing 196 -> 2, or 392 -> 4)!
    r_mid_verts = [i for i, y in enumerate(verts3) if sum(a3[k] * y[k] for k in range(3)) % 7 == r_mid]
    outer_verts = [i for i in range(147) if i not in set(r_mid_verts)]

    # Verify outer_verts is a single orbit under Aut_ext:
    v_pin = outer_verts[0]
    orb_vpin = {p[v_pin] for p in sym_perms}
    print(f"  |orbit(v_pin={verts3[v_pin]})| = {len(orb_vpin)} (outer_verts={len(outer_verts)})", flush=True)
    assert orb_vpin == set(outer_verts), "outer_verts is not a single orbit!"

    # Also build 2-band cuts on G_147 (each 2-band along axis j of Z_7^3 projects to C_7^2 -> <= 10!)
    cuts3 = []
    for ax3 in range(3):
        for r in range(7):
            sub = [i for i, y in enumerate(verts3) if y[ax3] in (r, (r + 1) % 7)]
            if len(sub) > 10:
                cuts3.append((sub, 10))

    # Solve exact alpha(G_147) first (pinning v_pin=1, which is WLOG since alpha(r_mid) <= 14 < 31!)
    m0 = cp_model.CpModel()
    x0 = [m0.NewBoolVar(f"x{i}") for i in range(147)]
    for cl in cliques3:
        m0.Add(sum(x0[i] for i in cl) <= 1)
    for sub, cap in cuts3:
        m0.Add(sum(x0[i] for i in sub) <= cap)
    m0.Add(x0[v_pin] == 1)
    m0.Maximize(sum(x0))
    s0 = cp_model.CpSolver()
    s0.parameters.num_search_workers = 8
    st0 = s0.Solve(m0)
    alpha147 = int(round(s0.ObjectiveValue()))
    print(f"  EXACT alpha(G_147) = {alpha147} ({s0.StatusName(st0)} in {s0.WallTime():.3f}s)", flush=True)

    # Enumerate ALL alpha147-ISs containing v_pin using AllSolutions callback, then mod out by Aut_ext!
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(147)]
    for cl in cliques3:
        m.Add(sum(x[i] for i in cl) <= 1)
    for sub, cap in cuts3:
        m.Add(sum(x[i] for i in sub) <= cap)
    m.Add(x[v_pin] == 1)
    m.Add(sum(x) == target_k)

    # Wait: even better, iteratively find a solution S, canonicalize S under Aut_ext,
    # and add nogoods blocking ALL images of S that contain v_pin! That way we NEVER enumerate duplicates!
    orbits_reps = []
    seen_canon = set()
    t_enum = time.time()
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 8
    s.parameters.max_time_in_seconds = 60.0

    def canon_set(S_tuple):
        return min(tuple(sorted(p[v] for v in S_tuple)) for p in sym_perms)

    while True:
        st = s.Solve(m)
        if st == cp_model.INFEASIBLE:
            print(f"  EXHAUSTIVE {target_k}-IS ORBIT ENUMERATION COMPLETE: {len(orbits_reps)} orbits in {time.time()-t_enum:.2f}s!", flush=True)
            break
        elif st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            S = tuple(sorted(i for i in range(147) if s.Value(x[i])))
            cS = canon_set(S)
            assert cS not in seen_canon, "Duplicate orbit!"
            seen_canon.add(cS)
            # Count how many vertices in r_mid vs s0-only vs s1-only
            c_mid = sum(1 for v in S if v in set(r_mid_verts))
            orbits_reps.append({"rep": list(cS), "n_mid": c_mid, "n_outer": target_k - c_mid})
            # Block ALL images of cS under Aut_ext that contain v_pin!
            blocked_here = set()
            for p in sym_perms:
                img = tuple(sorted(p[v] for v in cS))
                if v_pin in img and img not in blocked_here:
                    blocked_here.add(img)
                    m.Add(sum(x[v] for v in img) <= target_k - 1)
            if len(orbits_reps) <= 20 or len(orbits_reps) % 25 == 0:
                print(f"    orbit #{len(orbits_reps)}: n_mid={c_mid}, blocked {len(blocked_here)} pinned imgs (t={time.time()-t_enum:.2f}s)", flush=True)
            if len(orbits_reps) >= 500:
                print(f"  Reached 500 orbits cap — stopping orbit enum.", flush=True)
                break
        else:
            print(f"  Stopped with status {s.StatusName(st)} after {len(orbits_reps)} orbits", flush=True)
            break

    return verts3, r_mid, R_s0, R_s1, other_axes, alpha147, orbits_reps


def test_orbit_branching_686(name, a4, R2, special_ax, target_M=105):
    """
    Tests whether W_{a4}(R2) (686v) has an independent set of size >= target_M!
    Step 1: Enumerate all 31-IS orbits of the 147v 2-band on special_ax.
    Step 2: For each 31-IS orbit rep, fix B_2(0,1) to project to that rep (allowing each r_mid vertex
            to choose x_{ax}=0 or x_{ax}=1!), add ALL maximal cliques + 2-band cuts across ALL 4 axes,
            and test feasibility of |S| >= target_M!
    Step 3: Also test the complementary case max_t |B_2(t,t+1)| <= 30 (which for M=105 forces EVERY slice = 15!).
    """
    print(f"\n============================================================", flush=True)
    print(f"EXACT ORBIT-BRANCHING ATTACK: {name}  target >= {target_M}", flush=True)
    print(f"============================================================", flush=True)
    t0 = time.time()
    verts, v_idx, adj = build_waveguide(4, a4, R2)
    cliques = enumerate_maximal_cliques(adj)
    verts3, r_mid, R_s0, R_s1, other_axes, alpha147, orbits_reps = build_2band_147_and_orbits(
        a4, R2, special_ax, target_k=31
    )

    # Precompute ALL 2-band cuts across all 4 axes!
    # Wait: special_ax 2-bands have cap = alpha147 (31); other 3 axes have cap <= 32 (since 4-res 196v has alpha=32!)
    # Let's verify 2-band caps on other axes quickly or use exact 32 (verified in ROUTING_TWISTOR_REPORT: ALL 2 orbits of W_{123}(4) have alpha=32!)
    # Wait: for W_{123m1}({0,2}), let's check what 4-residue graph the other axes project to!
    band2_cuts = []
    for ax in range(4):
        cap = alpha147 if ax == special_ax else 33  # safe! Let's check exact cap for other axes below
        if ax != special_ax:
            # Verify 2-band exact cap on axis ax (width=2, 196v):
            sub_ax = [i for i, p in enumerate(verts) if p[ax] in (0, 1)]
            # Check how many distinct 3D projections exist:
            o3 = [j for j in range(4) if j != ax]
            proj_set = {tuple(verts[i][j] for j in o3) for i in sub_ax}
            # All 196 distinct => W_{a'}(4 residues). Check exact alpha with symmetry breaking!
            if len(proj_set) == 196:
                a3_o = tuple(a4[j] % 7 for j in o3)
                # Check if a3_o is {1,2,3}-complete (up to signs & perm):
                abs_set = {min(c, 7 - c) for c in a3_o}
                if abs_set == {1, 2, 3}:
                    cap = 32  # Proven exact in ROUTING_TWISTOR_REPORT for BOTH B_3 orbits of W_{123}(4)!
        for r in range(7):
            sv = [i for i, p in enumerate(verts) if p[ax] in (r, (r + 1) % 7)]
            band2_cuts.append((ax, r, sv, cap))
    print(f"  2-band caps by axis: { {ax: next(c for a, _, _, c in band2_cuts if a == ax) for ax in range(4)} }", flush=True)

    # Map each vertex in B_2(0,1) of special_ax to its 3D projection index in verts3
    v3_idx = {p: i for i, p in enumerate(verts3)}
    b2_by_v3 = [[] for _ in range(147)]  # list of 4D vertex indices in B_2(0,1) projecting to each 3D vertex
    b2_all = []
    for i, p in enumerate(verts):
        if p[special_ax] in (0, 1):
            y = tuple(p[j] for j in other_axes)
            b2_by_v3[v3_idx[y]].append(i)
            b2_all.append(i)

    # Check if we got an exhaustive orbit list (and <= 500 orbits)
    orbit_results = []
    n_infeas = 0
    n_feas = 0
    n_unk = 0
    best_found = None

    if len(orbits_reps) < 500:
        print(f"\n  Testing ALL {len(orbits_reps)} exact 31-IS orbits for |S| >= {target_M}...", flush=True)
        for oi, rec in enumerate(orbits_reps):
            rep_set = set(rec["rep"])
            m = cp_model.CpModel()
            x = [m.NewBoolVar(f"x{i}") for i in range(686)]
            for cl in cliques:
                m.Add(sum(x[i] for i in cl) <= 1)
            for ax, r, sv, cap in band2_cuts:
                m.Add(sum(x[i] for i in sv) <= cap)
            # Pin B_2(0,1) projection to rep_set!
            for v3 in range(147):
                cands = b2_by_v3[v3]
                if v3 in rep_set:
                    m.Add(sum(x[i] for i in cands) == 1)
                else:
                    for i in cands:
                        m.Add(x[i] == 0)
            m.Add(sum(x) >= target_M)
            s = cp_model.CpSolver()
            s.parameters.num_search_workers = 8
            s.parameters.max_time_in_seconds = 20.0
            st = s.Solve(m)
            sn = s.StatusName(st)
            if st == cp_model.INFEASIBLE:
                n_infeas += 1
            elif st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                n_feas += 1
                sz = int(round(sum(s.Value(v) for v in x)))
                best_found = [verts[i] for i in range(686) if s.Value(x[i])]
                print(f"    *** ORBIT #{oi} FEASIBLE! |S| = {sz} (t={s.WallTime():.2f}s) ***", flush=True)
                orbit_results.append({"orb": oi, "status": sn, "size": sz, "time": round(s.WallTime(), 3)})
                break
            else:
                n_unk += 1
            orbit_results.append({"orb": oi, "status": sn, "time": round(s.WallTime(), 3)})
            if (oi + 1) <= 10 or (oi + 1) % 10 == 0 or (oi + 1) == len(orbits_reps):
                print(f"    [{oi+1}/{len(orbits_reps)}] infeas={n_infeas} feas={n_feas} unk={n_unk} (last={sn} {s.WallTime():.2f}s)", flush=True)

        # If ALL 31-IS orbits were INFEASIBLE, ALSO test Case B: ALL 7 2-bands <= 30 (if 7*30 >= 2*target_M)!
        case_b_res = None
        if n_feas == 0 and n_unk == 0 and 7 * 30 >= 2 * target_M:
            print(f"\n  ALL {len(orbits_reps)} 31-IS orbits INFEASIBLE! Now testing Case B: all 7 2-bands <= 30 with |S| >= {target_M}...", flush=True)
            m = cp_model.CpModel()
            x = [m.NewBoolVar(f"x{i}") for i in range(686)]
            for cl in cliques:
                m.Add(sum(x[i] for i in cl) <= 1)
            for ax, r, sv, cap in band2_cuts:
                c = 30 if ax == special_ax else cap
                m.Add(sum(x[i] for i in sv) <= c)
            # For target_M = 105 and cap = 30: every single slice MUST have size 15!
            if target_M == 105:
                for r in range(7):
                    sl = [i for i, p in enumerate(verts) if p[special_ax] == r]
                    m.Add(sum(x[i] for i in sl) == 15)
            # Symmetry break: pick vertex 0 in slice 0!
            # (Wait: slice 0 has 98 vertices = 2 orbits of size 49 under H0_3, and negation swaps them -> 1 orbit!)
            # Actually check vertex-transitivity of slice 0: in W_{123m1}({0,3}), slice x_2=0 has r in {0,3},
            # and (x_0,x_1,0,x_3) -> (-x_0,-x_1,0,-x_3) + shift maps {0,3}->{3,0}! Let's NOT assume, just test!
            m.Add(sum(x) >= target_M)
            s = cp_model.CpSolver()
            s.parameters.num_search_workers = 8
            s.parameters.max_time_in_seconds = 60.0
            st = s.Solve(m)
            case_b_res = {"status": s.StatusName(st), "time": round(s.WallTime(), 3)}
            print(f"  Case B (all 2-bands <= 30, |S| >= {target_M}): {case_b_res}", flush=True)
    else:
        case_b_res = None

    return {
        "name": name, "target_M": target_M, "alpha147": alpha147,
        "n_31_orbits": len(orbits_reps), "n_infeas": n_infeas, "n_feas": n_feas, "n_unk": n_unk,
        "case_b": case_b_res, "elapsed": round(time.time() - t0, 2),
        "best_found_size": len(best_found) if best_found else None,
    }


def main():
    res = {}
    res["W_123m1_03_ge105"] = test_orbit_branching_686("W_{(1,2,3,-1)}({0,3})", (1, 2, 3, 6), [0, 3], special_ax=2, target_M=105)
    res["W_123m1_02_ge105"] = test_orbit_branching_686("W_{(1,2,3,-1)}({0,2})", (1, 2, 3, 6), [0, 2], special_ax=1, target_M=105)
    out = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wb_s22_waveguide_orbit_attack.json"
    with open(out, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nDONE -> {out}", flush=True)


if __name__ == "__main__":
    main()
