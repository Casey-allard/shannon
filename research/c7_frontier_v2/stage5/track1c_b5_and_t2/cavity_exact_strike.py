#!/usr/bin/env python3
"""
EXACT MACROSCOPIC CAVITY-PACKING STRIKE (NO K=2 RESTRICTION — FULL 16,807-VERTEX CAVITY V \ N[B]!!):
Tests 4 geometric families of cavities P_0 subset I_0 (= X_tandon, size 367) against fixed X = rotX (and 3 more X orientations):
  A) 5D Balls (b0 = 12..90)
  B) 4D Coordinate Slabs, 3D Tubes, AND B_5 Bragg Hyperplanes (xi . u mod 7 in S)!
  C) X-Void-Aligned Greedy Clusters (minimizing |X cap N[P_0]|!)
  D) Perturbed 10-port X_tandon (expanding around the 2 colliding ports to unlock b>=11..25!)
For EACH cavity:
  - q = 2: EXACT CP-SAT on G_cav2 = V \ (N[B] u N[X cap N[P_0]]) -> exact max b_1, N, I_10^asym, deep_BPZ!
  - q = 3: EXACT CP-SAT on FULL UN-PRUNED V_cav3 = V \ N[B] for (P_1, P_2) with ZERO triple shadow -> exact LB-AC4 I_15!
"""
import json
import os
import time
import numpy as np
from ortools.sat.python import cp_model

from track1c_q2_b5 import (
    ALIGN_JSON, BASE_DIR, WAVE25_RATE, WAVE25_D10,
    build_c7_5_adj_table, encode5, decode5, verify_indep5_ids, load_exact_tandon_X,
    log, save_breakthrough, evaluate_triple
)
from track1c_breakthrough_hunter import apply_sym_coords
from strike_b9_b10_exact import eval_exact_deep_bpz

WAVE25_D15 = 49652960


def eval_lb_ac4_exact(B_ids, P0_ids, P1_ids, P2_ids, X_ids, adj):
    m = [np.zeros(16807, dtype=bool) for _ in range(3)]
    Ps = [P0_ids, P1_ids, P2_ids]
    order = sorted(range(3), key=lambda r: -len(Ps[r]))
    Ps = [Ps[r] for r in order]
    for r in range(3):
        for u in Ps[r]: m[r][adj[u]] = True
    cnts = [0] * 8
    for x in X_ids:
        bit = (1 if m[0][x] else 0) | (2 if m[1][x] else 0) | (4 if m[2][x] else 0)
        cnts[bit] += 1
    assert cnts[7] == 0, f"BUG: triple shadow drop={cnts[7]}!"
    nB = len(B_ids)
    b0, b1, b2 = len(Ps[0]), len(Ps[1]), len(Ps[2])
    nN = cnts[0]
    nX0, nX1, nX2 = cnts[1], cnts[2], cnts[4]
    nX01, nX12, nX02 = cnts[3], cnts[6], cnts[5]
    D1 = nX0 + nX1 + nX2
    D2 = nX01 + nX12 + nX02
    r1 = b0 * (D1 + nX12) + b1 * (nX0 + nX1 + nX02) + b2 * (nX2 + nX01)
    i15 = nB**3 + 3 * b0 * nN**2 + 3 * nN * r1 + (b0 + b1 + b2) * D1 * (D1 + D2)
    return i15, i15 ** (1.0 / 15.0), nN, D1, D2, cnts


def solve_q2_cavity(B_ids, P0_ids, X_ids, adj, max_time=8.0):
    mB = np.zeros(16807, dtype=bool)
    for u in B_ids: mB[adj[u]] = True
    mP0 = np.zeros(16807, dtype=bool)
    for u in P0_ids: mP0[adj[u]] = True

    X_hit = [x for x in X_ids if mP0[x]]
    X_free = [x for x in X_ids if not mP0[x]]
    mXhit = np.zeros(16807, dtype=bool)
    for x in X_hit: mXhit[adj[x]] = True

    V_freeB = np.where(~mB)[0]
    V_cav2 = [int(u) for u in V_freeB if not mXhit[u]]
    M = len(V_cav2)
    if M == 0:
        return None, len(V_freeB), 0, len(X_hit)

    # Also build edges in G_cav2
    c2i = {u: i for i, u in enumerate(V_cav2)}
    edges = []
    for i, u in enumerate(V_cav2):
        for nb in adj[u]:
            nbi = c2i.get(int(nb))
            if nbi is not None and nbi > i:
                edges.append((i, nbi))

    model = cp_model.CpModel()
    z = [model.NewBoolVar(f"p1_{i}") for i in range(M)]
    for i, j in edges:
        model.Add(z[i] + z[j] <= 1)

    # Track N = X_free not hit by P1!
    isN = [model.NewBoolVar(f"N_{k}") for k in range(len(X_free))]
    for k, x in enumerate(X_free):
        hits = [c2i[int(nb)] for nb in adj[x] if int(nb) in c2i]
        for ci in hits:
            model.Add(isN[k] + z[ci] <= 1)

    # Maximize b1 primarily, then N!
    model.Maximize(1000 * sum(z) + 5 * sum(isN))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = max_time
    solver.parameters.num_search_workers = 32
    solver.parameters.linearization_level = 0
    st = solver.Solve(model)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None, len(V_freeB), M, len(X_hit)

    P1_ids = [V_cav2[i] for i in range(M) if solver.Value(z[i]) == 1]
    I0_ids = sorted(set(B_ids) | set(P0_ids))
    I1_ids = sorted(set(B_ids) | set(P1_ids))
    assert verify_indep5_ids(I1_ids, adj)
    ev = evaluate_triple(I0_ids, I1_ids, X_ids, adj)
    assert ev["drop"] == 0, f"BUG: drop={ev['drop']}"
    br, bd = eval_exact_deep_bpz(ev["w5"])
    ev["bpz_rate"] = br; ev["bpz_desc"] = bd
    ev["I0_ids"] = I0_ids; ev["I1_ids"] = I1_ids; ev["X_ids"] = list(X_ids)
    ev["BEATS_WAVE25"] = (br > WAVE25_RATE) or (ev["I10_asym"] >= WAVE25_D10)
    ev["status"] = solver.StatusName(st)
    return ev, len(V_freeB), M, len(X_hit)


def solve_q3_cavity(B_ids, P0_ids, X_ids, adj, max_time=12.0):
    """EXACT CP-SAT for (P_1, P_2) inside FULL UN-PRUNED cavity V_cav3 = V \ N[B] avoiding triple shadow!"""
    mB = np.zeros(16807, dtype=bool)
    for u in B_ids: mB[adj[u]] = True
    mP0 = np.zeros(16807, dtype=bool)
    for u in P0_ids: mP0[adj[u]] = True

    V_cav3 = [int(u) for u in np.where(~mB)[0]]
    M = len(V_cav3)
    if M == 0 or M > 1800:
        return None, M

    c2i = {u: i for i, u in enumerate(V_cav3)}
    edges = []
    for i, u in enumerate(V_cav3):
        for nb in adj[u]:
            nbi = c2i.get(int(nb))
            if nbi is not None and nbi > i:
                edges.append((i, nbi))

    model = cp_model.CpModel()
    z1 = [model.NewBoolVar(f"p1_{i}") for i in range(M)]
    z2 = [model.NewBoolVar(f"p2_{i}") for i in range(M)]
    for i, j in edges:
        model.Add(z1[i] + z1[j] <= 1)
        model.Add(z2[i] + z2[j] <= 1)

    # Disjointness bonus/constraint: don't let P1 or P2 pick P0 vertices (that shrinks B? Wait: P1 cap P0 != empty still keeps B = I0 cap I1 cap I2,
    # EXCEPT if u in P0 cap P1 cap P2 then u moves into B! Better: ban P0 from P1 and P2, OR ban P1 cap P2!
    # Wait: if u in P1 cap P2, u hits BOTH P1 and P2 -> huge D2! Ban z1[i] + z2[i] <= 1 for clean disjoint ports!)
    p0_set = set(P0_ids)
    for i, u in enumerate(V_cav3):
        model.Add(z1[i] + z2[i] <= 1)
        if u in p0_set:
            model.Add(z1[i] == 0)
            model.Add(z2[i] == 0)

    # Exact X-shadow tracking!
    h1 = [model.NewBoolVar(f"h1_{k}") for k in range(len(X_ids))]
    h2 = [model.NewBoolVar(f"h2_{k}") for k in range(len(X_ids))]
    d2_vars = []
    isN_vars = []
    for k, x in enumerate(X_ids):
        hits = [c2i[int(nb)] for nb in adj[x] if int(nb) in c2i]
        for ci in hits:
            model.Add(h1[k] >= z1[ci])
            model.Add(h2[k] >= z2[ci])
        if not hits:
            model.Add(h1[k] == 0)
            model.Add(h2[k] == 0)
        if mP0[x]:
            # ZERO TRIPLE SHADOW: x is ALREADY in N[P0], so h1[k] + h2[k] <= 1!
            model.Add(h1[k] + h2[k] <= 1)
            # If h1[k] + h2[k] == 1, then x is in D2 (hits P0 and one of P1/P2)!
            d2_vars.append(h1[k] + h2[k])
        else:
            # x not in N[P0]: in D2 iff h1[k] == 1 and h2[k] == 1; in N iff h1[k] == 0 and h2[k] == 0!
            d2k = model.NewBoolVar(f"d2_{k}")
            model.Add(d2k >= h1[k] + h2[k] - 1)
            d2_vars.append(d2k)
            nk = model.NewBoolVar(f"N_{k}")
            model.Add(nk + h1[k] <= 1)
            model.Add(nk + h2[k] <= 1)
            isN_vars.append(nk)

    # Maximize b1 + b2 strongly, minimize D2 (crucial for LB-AC4: need b > D2!), reward N!
    model.Maximize(400 * sum(z1) + 400 * sum(z2) - 120 * sum(d2_vars) + 15 * sum(isN_vars))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = max_time
    solver.parameters.num_search_workers = 32
    solver.parameters.linearization_level = 0
    st = solver.Solve(model)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None, M

    P1_ids = [V_cav3[i] for i in range(M) if solver.Value(z1[i]) == 1]
    P2_ids = [V_cav3[i] for i in range(M) if solver.Value(z2[i]) == 1]
    assert verify_indep5_ids(list(set(B_ids) | set(P1_ids)), adj)
    assert verify_indep5_ids(list(set(B_ids) | set(P2_ids)), adj)
    i15, r15, nN, D1, D2, cnts = eval_lb_ac4_exact(B_ids, P0_ids, P1_ids, P2_ids, X_ids, adj)
    return {
        "I15": i15, "r15": r15, "nB": len(B_ids), "b": (len(P0_ids), len(P1_ids), len(P2_ids)),
        "N": nN, "D1": D1, "D2": D2, "cnts": cnts, "status": solver.StatusName(st),
        "P0_ids": P0_ids, "P1_ids": P1_ids, "P2_ids": P2_ids, "B_ids": B_ids,
        "BEATS_WAVE25": (i15 >= WAVE25_D15)
    }, M


def main():
    log("=== EXACT MACROSCOPIC CAVITY-PACKING STRIKE (FULL 16,807-VERTEX CAVITY V \\ N[B]!) ===")
    coords, adj = build_c7_5_adj_table()
    Xt = load_exact_tandon_X()
    I0_ids = [encode5(v) for v in Xt]
    I0_set = set(I0_ids)
    # Phase-locked rotX (0/10 self-shadow hits on X_tandon!)
    rotX_c = apply_sym_coords(Xt, [1, 3, 0, 2, 4], [6, 1, 1, 6, 1], [2, 0, 0, 2, 0])
    X_ids = [encode5(v) for v in rotX_c]
    X_set = set(X_ids)

    # Precompute X neighbors for each u in I0
    u_to_xhits = {}
    for u in I0_ids:
        u_to_xhits[u] = set(int(nb) for nb in adj[u] if int(nb) in X_set)

    # Build diverse geometric cavities P_0 subset I_0!
    cavities = []

    # Family A: 5D Balls around (0,0,0,0,0) and (3,3,3,3,3)
    for c_tag, ctr in [("c0", (0,0,0,0,0)), ("c3", (3,2,5,4,6))]:
        dists = []
        for u in I0_ids:
            cu = decode5(u)
            d2 = sum(min(abs(cu[k]-ctr[k]), 7-abs(cu[k]-ctr[k]))**2 for k in range(5))
            dists.append((d2, u))
        dists.sort()
        for b0 in [14, 20, 26, 35, 50, 75]:
            cavities.append((f"Ball_{c_tag}_b{b0}", [u for _, u in dists[:b0]]))

    # Family B: 4D Slabs, 3D Tubes, AND B_5 Bragg Hyperplanes!
    cavities.append(("Slab1_x0=0", [u for u in I0_ids if decode5(u)[0] == 0]))
    cavities.append(("Slab2_x0=01", [u for u in I0_ids if decode5(u)[0] in (0, 1)]))
    cavities.append(("Tube_x01=01x01", [u for u in I0_ids if decode5(u)[0] in (0, 1) and decode5(u)[1] in (0, 1)]))
    cavities.append(("Tube_x01=01x012", [u for u in I0_ids if decode5(u)[0] in (0, 1) and decode5(u)[1] in (0, 1, 2)]))
    # B_5 dual Bragg hyperplane: (3,1,6,6,0) or (1,2,3,4,5) mod 7 in {0} or {0,1}!
    for htag, wvec, sl in [
        ("Bragg_31660_s1", (3,1,6,6,0), {0}),
        ("Bragg_31660_s2", (3,1,6,6,0), {0, 1}),
        ("Bragg_11111_s1", (1,1,1,1,1), {0}),
        ("Bragg_12345_s1", (1,2,3,4,5), {0}),
    ]:
        cavities.append((htag, [u for u in I0_ids if sum(decode5(u)[k]*wvec[k] for k in range(5)) % 7 in sl]))

    # Family C: X-Void-Aligned Greedy P_0 (explicitly minimizing |X cap N[P_0]|!)
    for seed_idx in [0, 50]:
        P0_g = [I0_ids[seed_idx]]
        cur_xh = set(u_to_xhits[P0_g[0]])
        rem = set(I0_ids) - set(P0_g)
        for step in range(1, 65):
            best_u = min(rem, key=lambda u: len(cur_xh | u_to_xhits[u]))
            P0_g.append(best_u)
            cur_xh |= u_to_xhits[best_u]
            rem.remove(best_u)
            if len(P0_g) in (14, 20, 26, 35, 50):
                cavities.append((f"XVoid_s{seed_idx}_b{len(P0_g)}", list(P0_g)))

    # Family D: Start from X_tandon's 10 cov==1 owners + greedily add neighbors of the 2 colliding ports!
    cov = np.zeros(16807, dtype=int); owner = np.full(16807, -1, dtype=int)
    for u in I0_ids:
        for nb in adj[u]: cov[nb] += 1; owner[nb] = u
    c1_owners = sorted(set(int(owner[u]) for u in range(16807) if cov[u] == 1 and u not in I0_set))
    cavities.append(("Xt_10ports", c1_owners))
    # Expand around those 10 ports by adding lowest-X-hit neighbors
    P0_d = list(c1_owners)
    cur_xh = set().union(*(u_to_xhits[u] for u in P0_d))
    rem = set(I0_ids) - set(P0_d)
    for b_t in [14, 18, 24, 32]:
        while len(P0_d) < b_t:
            best_u = min(rem, key=lambda u: len(cur_xh | u_to_xhits[u]))
            P0_d.append(best_u); cur_xh |= u_to_xhits[best_u]; rem.remove(best_u)
        cavities.append((f"Xt10_exp_b{b_t}", list(P0_d)))

    log(f"Built {len(cavities)} diverse macroscopic cavities across Families A-D!")

    best_q2 = (0.0, "")
    best_q3 = (0, "")

    for tag, P0_ids in cavities:
        b0 = len(P0_ids)
        B_ids = sorted(I0_set - set(P0_ids))
        # Test q=2 EXACT G_cav2!
        ev2, n_freeB, n_cav2, n_xhit = solve_q2_cavity(B_ids, P0_ids, X_ids, adj, max_time=8.0)
        if ev2 is not None:
            log(f"  [Q2 {tag:18s} b0={b0:3d}] freeB={n_freeB:4d} cav2={n_cav2:4d} xhit={n_xhit:3d} -> "
                f"b1={ev2['w5'][6]:3d} a=({ev2['a0']},{ev2['a1']}) N={ev2['w5'][1]:3d} I10={ev2['I10_asym']} "
                f"BPZ={ev2['bpz_rate']:.8f} ({ev2['status']}) BEATS={ev2['BEATS_WAVE25']}")
            if ev2["bpz_rate"] > best_q2[0]:
                best_q2 = (ev2["bpz_rate"], f"{tag} w5={ev2['w5']} I10={ev2['I10_asym']}")
            if ev2["BEATS_WAVE25"]:
                save_breakthrough(f"CAVQ2_{tag}", ev2)
        else:
            log(f"  [Q2 {tag:18s} b0={b0:3d}] freeB={n_freeB:4d} cav2={n_cav2:4d} xhit={n_xhit:3d} -> NONE")

        # Test q=3 EXACT LB-AC4 on FULL V_cav3 (if n_freeB <= 1600 and b0 >= 14)!
        if 14 <= b0 <= 60 and n_freeB <= 1600:
            ev3, M3 = solve_q3_cavity(B_ids, P0_ids, X_ids, adj, max_time=10.0)
            if ev3 is not None:
                log(f"    [Q3 {tag:16s} M3={M3:4d}] b={ev3['b']} N={ev3['N']:3d} D1={ev3['D1']:3d} D2={ev3['D2']:3d} "
                    f"I15={ev3['I15']} (r15={ev3['r15']:.8f}, {ev3['status']}) BEATS={ev3['BEATS_WAVE25']}")
                if ev3["I15"] > best_q3[0]:
                    best_q3 = (ev3["I15"], f"{tag} b={ev3['b']} N={ev3['N']} D2={ev3['D2']} r15={ev3['r15']:.8f}")
                if ev3["BEATS_WAVE25"]:
                    outp = os.path.join(BASE_DIR, f"BREAKTHROUGH_CAVQ3_{tag}.json")
                    json.dump(ev3, open(outp, "w"))
                    log(f"    *** BOOM!! Q3 LB-AC4 BREAKTHROUGH SAVED TO {outp}!! ***")

    log(f"\n=== [CAVITY STRIKE SUMMARY] ===")
    log(f"  BEST Q2: {best_q2[0]:.9f} ({best_q2[1]})")
    log(f"  BEST Q3: I15={best_q3[0]} ({best_q3[1]})")


if __name__ == "__main__":
    main()
