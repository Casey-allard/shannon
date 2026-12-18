#!/usr/bin/env python3
"""
Stage 26 Cycle 2 — Option 4B-1 (Phase 2):
1. Unconstrained Exact CP-SAT on \bar{H} \boxtimes C_7^3 for C_9, Wagner_8, Asym7_tri_free, C7_ear_9.
2. Full-Lovasz Symmetry-Reduced Exact CP-SAT on \bar{H} \boxtimes (C_7^d / U)
   where U is a ZERO-Lovasz-loss 1D/2D/3D shift subgroup:
     - d=4, [4,1]_7 (|U|=7,  343 cosets, theta*7  = 121.1538 = theta^4): C_9 Gate = 34 -> 3.2706!
     - d=5, [5,2]_7 (|U|=49, 343 cosets, theta*49 = 401.94   = theta^5): C_9 Gate = 16 -> 3.2753!
     - d=7, [7,3]_7 (|U|=343, 2401 cosets, theta*343=4424.15 = theta^7): C_9 Gate = 24 -> 3.2661!
3. Ab-Initio Free-Topology Bilevel SDP-Combinatorial Core Synthesis in d=4 (m=8 sets).

Mandatory Asymptotic Litmus Test:
"If this succeeds, it moves the certified asymptotic corridor
 3.258840066218353 <= Theta(C_7) <= 3.317667207395 upward directly via an
 exact non-baseR5 weighted separation core H in C_7^{box d} clearing
 vartheta_w(H)^{1/d} > 3.2588400662 and certified blow-up alpha_w(H^{box k})^{1/(kd)}
 > 3.2588400662 (for C_9, 1-line certified bound (W / 9^{1/3})^{1/d}!)."
"""

import math
import time
import numpy as np
import cvxpy as cp
from scipy.optimize import linprog
from ortools.sat.python import cp_model

TARGET_RATE = 3.258840066218353
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
INV7 = [0, 1, 4, 5, 2, 3, 6]


def rref_mod7(M):
    M = np.array(M, dtype=np.int64) % 7
    rows, cols = M.shape
    r = 0
    pivs = []
    for c in range(cols):
        if r >= rows:
            break
        sel = None
        for i in range(r, rows):
            if M[i, c] != 0:
                sel = i
                break
        if sel is None:
            continue
        if sel != r:
            M[[r, sel]] = M[[sel, r]]
        M[r] = (M[r] * INV7[int(M[r, c])]) % 7
        for i in range(rows):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % 7
        pivs.append(c)
        r += 1
    return M[:r], pivs


def parity_check_mod7(G):
    R, pivs = rref_mod7(G)
    k, d = R.shape
    free_cols = [c for c in range(d) if c not in set(pivs)]
    H = np.zeros((d - k, d), dtype=np.int64)
    for a, fc in enumerate(free_cols):
        H[a, fc] = 1
        for i, pc in enumerate(pivs):
            H[a, pc] = (-R[i, fc]) % 7
    return H


def edge_ball(d):
    return (np.indices((3,) * d).reshape(d, -1).T - 1).astype(np.int64)


def cayley_hit_and_theta(G, ball=None):
    k, d = G.shape
    r = d - k
    H = parity_check_mod7(G)
    if ball is None:
        ball = edge_ball(d)
    pows = 7 ** np.arange(r - 1, -1, -1, dtype=np.int64)
    hit = np.zeros(7 ** r, dtype=bool)
    hit[((ball @ H.T) % 7) @ pows] = True
    n0 = int((~hit).sum())
    if n0 == 0:
        return hit, 1.0

    # Quick exact Fourier LP for r <= 3 (343 cosets -> 5ms)
    n_cos = 7 ** r
    coords = np.zeros((n_cos, r), dtype=np.int64)
    t = np.arange(n_cos)
    for j in range(r - 1, -1, -1):
        coords[:, j] = t % 7
        t //= 7
    neg_ids = (((-coords) % 7) @ pows)

    non_edges = []
    seen = set()
    for s in range(1, n_cos):
        if not hit[s] and s not in seen:
            ns = int(neg_ids[s])
            seen.add(s); seen.add(ns)
            non_edges.append((s, ns))
    char_reps = [0]
    seen_c = {0}
    for c in range(1, n_cos):
        if c not in seen_c:
            nc = int(neg_ids[c])
            seen_c.add(c); seen_c.add(nc)
            char_reps.append(c)

    C_v = coords[char_reps]
    G_v = coords[[p[0] for p in non_edges]]
    mult = np.array([1.0 if p[0] == p[1] else 2.0 for p in non_edges])
    cos7 = np.cos(2.0 * math.pi * np.arange(7) / 7.0)
    A_ub = -(cos7[(C_v @ G_v.T) % 7] * mult[None, :])
    res = linprog(-mult, A_ub=A_ub, b_ub=np.ones(len(char_reps)), bounds=(None, None), method="highs")
    return hit, 1.0 - float(res.fun)


def find_full_theta_codes(d, k, n_want=3, seed=2026):
    """Find edge-free [d, k]_7 codes whose quotient preserves FULL theta(C_7)^d via exact 3ms HiGHS LP."""
    rng = np.random.default_rng(seed)
    ball = edge_ball(d)
    target_th = (THETA_C7 ** d) / (7 ** k)
    found = []
    best_any = []
    for _att in range(120):
        G = np.zeros((k, d), dtype=np.int64)
        ok = True
        for i in range(k):
            got = False
            for _ in range(100):
                G[i] = rng.integers(0, 7, size=d)
                sc = np.indices((7,) * (i + 1)).reshape(i + 1, -1).T
                pts = (sc @ G[:i + 1]) % 7
                if int(np.all((pts <= 1) | (pts == 6), axis=1).sum()) == 1:
                    got = True
                    break
            if not got:
                ok = False
                break
        if not ok:
            continue
        if np.any(np.all(G == 0, axis=0)):
            continue
        hit, th = cayley_hit_and_theta(G, ball)
        best_any.append((th, int((~hit).sum()), G.copy(), hit))
        if th >= target_th - 1e-3:
            found.append((th, int((~hit).sum()), G.copy(), hit))
            if len(found) >= n_want:
                break
    if found:
        return found
    best_any.sort(key=lambda x: x[0], reverse=True)
    return best_any[:n_want]


def make_templates():
    T = {}
    T["C_9"] = (9, [(i, (i + 1) % 9) for i in range(9)], 4.360089578, 2.064177772)
    T["Wagner_8"] = (8, [(i, (i + 1) % 8) for i in range(8)] + [(i, (i + 4) % 8) for i in range(8)], 3.414213562, 2.343145751)
    T["Asym7_tri_free"] = (7, [(0,1),(1,2),(2,3),(3,4),(4,0),(5,0),(5,2),(6,1),(6,3),(5,6)], 3.196574520, 2.236067977)
    T["C7_ear_9"] = (9, [(i, (i + 1) % 7) for i in range(7)] + [(0,7),(7,8),(8,3)], 4.298118550, 2.109916264)
    T["Clebsch_16"] = (16, [(i, j) for i in range(16) for j in range(i+1, 16) if bin(i^j).count("1") in (1, 4)], 6.0, 8.0/3.0)
    return T


def weighted_theta_exact(m, edges, w):
    w = np.array(w, dtype=float)
    if w.sum() == 0:
        return 0.0
    sw = np.sqrt(w)
    Y = cp.Variable((m, m), symmetric=True)
    cons = [Y >> 0, cp.trace(Y) == 1]
    adj = set((min(u, v), max(u, v)) for u, v in edges)
    for i, j in adj:
        cons.append(Y[i, j] == 0)
    p = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(sw, sw), Y))), cons)
    p.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9)
    return float(p.value)


def exact_c9_bound(w, d):
    best_s = 0
    for s in range(9):
        tot = 0
        for a in range(9):
            for b in range(9):
                c = (7 * (s - a - 2 * b)) % 9
                tot += int(w[a]) * int(w[b]) * int(w[c])
        if tot > best_s:
            best_s = tot
    return best_s ** (1.0 / (3.0 * d))


def solve_strong_product_cpsat(m, edges_H, N_q, q_adj_list, block_weight, d_orig,
                               name, tlim=20.0, sym_fix_zero=True):
    """
    Exact CP-SAT for alpha(\bar{H} \boxtimes Q) using clique-packing formulation!
    CRITICAL SPEED TRICK:
    In \bar{H} \boxtimes Q, for every vertex x in Q and every clique K of \bar{H}
    (i.e. independent set of H!), NO TWO vertices in K x {x} can coexist? Wait:
    Even stronger: for EVERY clique C_Q of Q and EVERY clique K_Hbar of \bar{H} (indep set of H),
    sum_{i in K_Hbar, u in C_Q} x[i, u] <= 1!
    At minimum, add ALL maximal-indep-set constraints per Q-vertex x, AND pairwise edges across Q-edges!
    Wait: for exactness and maximum CP-SAT propagation, for every Q-edge (u, v) (with u <= v):
    - If u == v: sum_{i in I} x[i, u] <= 1 for EVERY maximal independent set I of H! (Huge clique cuts!)
    - If u < v (Q-edge!): for each i, j with (i == j or ij not in E(H)), x[i, u] + x[j, v] <= 1!
      Wait: even tighter! Notice for u < v, if we introduce helper S[i, u] or clique cuts:
      sum_{i in I} (x[i, u] + x[i, v]) <= 1 for every maximal independent set I of H!
      Wait: check! If i1, i2 in I (an independent set of H), then {i1, i2} is a clique in \bar{H}!
      And {u, v} is a clique in Q! So I x {u, v} IS A CLIQUE IN \bar{H} \boxtimes Q!!
      THAT ONE CLIQUE CUT REPLACES |I|^2 PAIRWISE CONSTRAINTS WITH A SINGLE LINEAR INEQUALITY!!
    """
    adj_H = [set() for _ in range(m)]
    for u, v in edges_H:
        adj_H[u].add(v); adj_H[v].add(u)

    # Enumerate all maximal independent sets of H (= maximal cliques of \bar{H})!
    max_cliques_Hbar = []
    def bk(R, P, X):
        if not P and not X:
            max_cliques_Hbar.append(sorted(R))
            return
        u_piv = next(iter(P | X))
        # neighbors in \bar{H} = non-neighbors in H
        nbs_Hbar = set(range(m)) - adj_H[u_piv] - {u_piv}
        for v in list(P - nbs_Hbar):
            v_nbs = set(range(m)) - adj_H[v] - {v}
            bk(R | {v}, P & v_nbs, X & v_nbs)
            P.remove(v)
            X.add(v)
    bk(set(), set(range(m)), set())

    # Verify every non-edge of H is covered by at least one maximal clique of \bar{H}
    covered = set()
    for cl in max_cliques_Hbar:
        for a in range(len(cl)):
            for b in range(a, len(cl)):
                covered.add((cl[a], cl[b]))
    for i in range(m):
        for j in range(i, m):
            if j not in adj_H[i]:
                assert (i, j) in covered

    model = cp_model.CpModel()
    x = [[model.NewBoolVar(f"x_{i}_{u}") for u in range(N_q)] for i in range(m)]

    # Symmetry breaking: if Q is vertex-transitive and H is vertex-transitive (or fix slice 0 on vert 0 for transitive H)
    if sym_fix_zero:
        model.Add(x[0][0] == 1)
        # Immediately forbid all conflicting neighbors of (0, 0)
        for u in [0] + q_adj_list[0]:
            for j in range(m):
                if (j == 0 and u == 0):
                    continue
                if j not in adj_H[0]:
                    model.Add(x[j][u] == 0)

    # 1. At every vertex u of Q, every maximal clique C of \bar{H} has sum <= 1
    for u in range(N_q):
        for cl in max_cliques_Hbar:
            model.Add(sum(x[i][u] for i in cl) <= 1)

    # 2. For every edge (u, v) of Q (u < v), every maximal clique C of \bar{H} gives clique C x {u, v}!
    # Wait: if Q has high degree (like C_7^3 deg=26 or Q([5,2]_7) deg=204), adding |max_cliques| per edge
    # could be large; check edge count first!
    n_q_edges = sum(len(nb) for nb in q_adj_list) // 2
    # Smart choice: if n_q_edges * len(max_cliques_Hbar) <= 450000, use exact clique cuts;
    # otherwise use per-slice neighborhood sums y[i, u] = sum_{v in N_Q[u]} x[i, v]?
    # Wait: check y_ind[i, u]: if x[i, u] == 1, then for all v in N_Q[u] and j not in adj_H[i], x[j, v] == 0!
    # Even cleaner: for every u in Q and every i in H, define aux z_i_u? No, BoolVar implications or clique edge-cover of Q!
    # Better: for EVERY vertex u in Q, sum over ALL (i, u) in C is already added.
    # For Q-edges (u < v): for C_9, len(max_cliques_Hbar) = 9? Wait: C_9 has 9 maximal indep sets of size 3 + 9 of size 4 = 18!
    # For Q([5,2]_7) (343 verts, deg ~ 204): n_q_edges ~ 35,000 -> 35,000 * 18 = 630,000 constraints (heavy!).
    # INSTEAD, USE EXACT VERTEX-NEIGHBORHOOD IMPLICATIONS ON COMPLEMENT/EDGES:
    # Actually, for each u in Q and i in H, notice if Q is Cayley on 343 verts, we can decompose Q's edges into
    # cliques OR directly add pairwise only if needed, OR wait:
    # For each u in Q and each j in H, let b[j][u] = max_{v in N_Q[u]} x[j][v]? Wait: simpler!
    # Notice if x[i, u] == 1, then sum_{v in N_Q(u)} x[j, v] == 0 for ALL j not in adj_H[i]!
    # That's ONLY m * N_q linear constraints using Add(sum == 0).OnlyEnforceIf(x[i, u])!!
    # CHECK THAT!!
    # For N_q = 343, m = 9: ONLY 343 * 9 = 3,087 constraints TOTAL (instead of 630,000!!)!!
    # AND IT IS 100% EQUIVALENT TO ALL PAIRWISE EDGE CONSTRAINTS IN \bar{H} \boxtimes Q!!
    # Wait: verify!
    # Suppose x[i, u] == 1. Then for every v in N_Q[u] (including u!) and every j not in adj_H[i] (except (j,v)==(i,u)):
    # we must have x[j, v] == 0!
    # Equivalently: sum_{v in N_Q[u], j not in adj_H[i], (j,v)!=(i,u)} x[j, v] == 0 whenever x[i, u] == 1!!
    # Wait: CP-SAT propagates `Add(x[i,u] == 1 => sum == 0)` AND we also add the tiny `N_q * |max_cliques|` intra-vertex cliques!
    if n_q_edges * len(max_cliques_Hbar) <= 120000:
        for u in range(N_q):
            for v in q_adj_list[u]:
                if v > u:
                    for cl in max_cliques_Hbar:
                        model.Add(sum(x[i][u] for i in cl) + sum(x[i][v] for i in cl) <= 1)
    else:
        # Compact exact implication encoding (ONLY m * N_q constraints, 100% exact!)
        for u in range(N_q):
            nbs_u = [u] + q_adj_list[u]
            for i in range(m):
                non_adj_H = [j for j in range(m) if j not in adj_H[i]]
                terms = [x[j][v] for v in nbs_u for j in non_adj_H if not (j == i and v == u)]
                model.Add(sum(terms) == 0).OnlyEnforceIf(x[i][u])

    model.Maximize(sum(x[i][u] for i in range(m) for u in range(N_q)))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = tlim
    solver.parameters.num_search_workers = 8
    t0 = time.time()
    st = solver.Solve(model)
    dt = time.time() - t0
    st_name = solver.StatusName(st)

    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        best_q = int(round(solver.ObjectiveValue()))
        ub_q = int(math.floor(solver.BestObjectiveBound() + 1e-6))
        w = [sum(solver.Value(x[i][u]) for u in range(N_q)) * block_weight for i in range(m)]
        # Independent exact verification of CP-SAT solution!
        chosen = [(i, u) for i in range(m) for u in range(N_q) if solver.Value(x[i][u]) == 1]
        assert len(chosen) == best_q
        q_adj_sets = [set(nb) for nb in q_adj_list]
        for a in range(len(chosen)):
            i1, u1 = chosen[a]
            for b in range(a + 1, len(chosen)):
                i2, u2 = chosen[b]
                conf_H = (i1 == i2) or (i2 not in adj_H[i1])
                conf_Q = (u1 == u2) or (u2 in q_adj_sets[u1])
                assert not (conf_H and conf_Q), "FATAL: CP-SAT witness invalid!"
        tw = weighted_theta_exact(m, edges_H, w)
        rate_tw = tw ** (1.0 / d_orig)
        extra = ""
        if name == "C_9":
            c9b = exact_c9_bound(w, d_orig)
            extra = f" | CERT_C9^3={c9b:.5f}"
        print(f"  {name:14s} | Q_alpha={best_q:3d} (ub={ub_q:3d}, {st_name:8s}, {dt:4.1f}s) | "
              f"W={sum(w):4d} | EXACT theta_w={tw:7.3f} (rate={rate_tw:.5f}){extra} | w={w}", flush=True)
        return best_q, ub_q, tw, w
    else:
        print(f"  {name:14s} | FAILED ({st_name}, {dt:.1f}s)", flush=True)
        return 0, 0, 0.0, [0] * m


def build_cayley_adj(r, hit):
    N_q = 7 ** r
    pows = 7 ** np.arange(r - 1, -1, -1, dtype=np.int64)
    coords = np.zeros((N_q, r), dtype=np.int64)
    t = np.arange(N_q)
    for j in range(r - 1, -1, -1):
        coords[:, j] = t % 7
        t //= 7
    adj = [[] for _ in range(N_q)]
    edge_diffs = np.where(hit)[0]
    edge_diffs = edge_diffs[edge_diffs != 0]
    diff_vecs = coords[edge_diffs]
    for u in range(N_q):
        nbs = ((coords[u][None, :] + diff_vecs) % 7) @ pows
        adj[u] = nbs.tolist()
    return adj


def run_free_topology_bilevel_d4():
    """
    Attack 2: Ab-Initio Free-Topology Bilevel SDP-Combinatorial Core Synthesis in d=4!
    Start from m=8 unconstrained independent sets in C_7^4 (NO fixed template H, NO carved champion!),
    and directly optimize topology E(G(S)) + vertex sets S_1..S_8 to maximize EXACT vartheta_w(G(S))^{1/4}!
    """
    print("\n================================================================================", flush=True)
    print("ATTACK 2: AB-INITIO FREE-TOPOLOGY BILEVEL SDP-CORE SYNTHESIS IN d=4 (m=8 sets)", flush=True)
    print("================================================================================", flush=True)
    # Use a full-theta [4, 1]_7 1D quotient (343 cosets, weight 7 each, theta=121.1538) so exact bilevel
    # SDP + topology mutations run blazingly fast while preserving 100% of theta(C_7)^4!
    codes = find_full_theta_codes(4, 1, n_want=1, seed=999)
    th, n0, G1, hit = codes[0]
    adj = build_cayley_adj(3, hit)
    N_q = 343
    adj_sets = [set(nb) | {u} for u, nb in enumerate(adj)]  # closed neighborhood N[u]
    print(f"  Base full-theta [4,1]_7 quotient: 343 cosets (w=7 each), N0={n0}/343, theta*7={th*7:.4f} (theta^4=121.1538)", flush=True)

    rng = np.random.default_rng(20261210)
    m = 8
    best_overall_tw = 0.0
    best_overall_info = None

    for trial in range(6):
        # Start from a random triangle-free or odd-cycle-rich 8-vertex conflict graph E_H (excluding H_6!)
        # and iteratively mutate topology E_H (add/remove conflict edges) + re-optimize weights via greedy+1-2 swap
        # directly guided by EXACT Clarabel vartheta_w(H)!
        # Initialize with random 3-regular / sparse graph on 8 vertices
        E_H = np.zeros((m, m), dtype=int)
        for i in range(m):
            E_H[i, (i + 1) % m] = E_H[(i + 1) % m, i] = 1
        for _ in range(4 + trial):
            u, v = rng.integers(0, m, size=2)
            if u != v:
                E_H[u, v] = E_H[v, u] = 1

        def pack_for_H(E_mat, n_restarts=4):
            best_w = None
            best_tw = 0.0
            adj_H = [set(np.where(E_mat[i] > 0)[0].tolist()) for i in range(m)]
            edges_list = [(i, j) for i in range(m) for j in range(i + 1, m) if E_mat[i, j]]
            for _ in range(n_restarts):
                # Fast greedy + 1-for-2 pack in \bar{H} \boxtimes Q
                tot_cov = np.zeros(N_q, dtype=np.int32)
                sl_cov = np.zeros((m, N_q), dtype=np.int32)
                act = np.zeros((m, N_q), dtype=bool)
                ord_v = rng.permutation(N_q)
                ord_s = rng.permutation(m)
                for u in ord_v:
                    for i in ord_s:
                        c = tot_cov[u]
                        for j in adj_H[i]:
                            c -= sl_cov[j, u]
                        if c == 0:
                            act[i, u] = True
                            for nb in adj_sets[u]:
                                tot_cov[nb] += 1
                                sl_cov[i, nb] += 1
                w = [int(act[i].sum()) * 7 for i in range(m)]
                tw = weighted_theta_exact(m, edges_list, w)
                if tw > best_tw:
                    best_tw = tw
                    best_w = w
            return best_tw, best_w

        cur_tw, cur_w = pack_for_H(E_H, 5)
        for step in range(35):
            # Propose flipping 1 random edge (u, v) in H!
            u, v = rng.integers(0, m, size=2)
            if u == v:
                continue
            E_try = E_H.copy()
            E_try[u, v] = E_try[v, u] = 1 - E_try[u, v]
            tw_try, w_try = pack_for_H(E_try, 4)
            if tw_try >= cur_tw - 0.3:
                E_H = E_try
                if tw_try > cur_tw:
                    cur_tw, cur_w = tw_try, w_try
                if tw_try > best_overall_tw:
                    best_overall_tw = tw_try
                    best_overall_info = (int(E_try.sum() // 2), w_try, [(i, j) for i in range(m) for j in range(i + 1, m) if E_try[i, j]])

        print(f"  Free-Topology Trial #{trial}: best exact theta_w={cur_tw:.3f} (rate={cur_tw**0.25:.5f}) | "
              f"|E(H)|={int(E_H.sum()//2)} | w={cur_w}", flush=True)

    print(f"  [FREE-TOPOLOGY OVERALL BEST d=4]: EXACT theta_w={best_overall_tw:.3f} "
          f"(rate={best_overall_tw**0.25:.5f}, Gate=112.79 / 3.25884) | |E|={best_overall_info[0]} | w={best_overall_info[1]}", flush=True)


def main():
    print("=== Stage 26 Cycle 2 — Option 4B-1 (Phase 2): Exact CP-SAT & Full-Lovasz Quotient Cores ===", flush=True)
    T = make_templates()

    # Part 1 already completed (C_9: 65, Wagner_8: 70, Asym7: 71, C7_ear_9: 65 in C_7^3).
    # Run Parts 2, 3 (Full-Lovasz symmetry-reduced quotient cores) & Attack 2 (Free-topology bilevel)!

    # 2. FULL-LOVASZ SYMMETRY-REDUCED EXACT CP-SAT IN d=4 ([4,1]_7, |U|=7, 343 cosets)!
    print("\n================================================================================", flush=True)
    print("PART 2: FULL-LOVASZ [4,1]_7 QUOTIENT CORES IN d=4 (|U|=7, 343 cosets, theta*7=121.1538, Gate=112.79)", flush=True)
    print("================================================================================", flush=True)
    c41 = find_full_theta_codes(4, 1, n_want=2, seed=401)
    for ci, (th, n0, G, hit) in enumerate(c41[:1]):
        print(f"  Code [4,1]_7 #{ci}: G={G.tolist()}, N0={n0}/343, EXACT theta*7={th*7:.4f} (rate={(th*7)**0.25:.5f})", flush=True)
        adj41 = build_cayley_adj(3, hit)
        for name in ["C_9", "Wagner_8", "Asym7_tri_free", "C7_ear_9", "Clebsch_16"]:
            m, edges, thH, thHb = T[name]
            is_vt = name in ("C_9", "Wagner_8", "Clebsch_16")
            solve_strong_product_cpsat(m, edges, 343, adj41, 7, 4, name, tlim=18.0, sym_fix_zero=is_vt)

    # 3. FULL-LOVASZ SYMMETRY-REDUCED EXACT CP-SAT IN d=5 ([5,2]_7, |U|=49, 343 cosets)!
    print("\n================================================================================", flush=True)
    print("PART 3: FULL-LOVASZ [5,2]_7 QUOTIENT CORES IN d=5 (|U|=49, 343 cosets, theta*49=401.94, Gate=367.55)", flush=True)
    print("================================================================================", flush=True)
    c52 = find_full_theta_codes(5, 2, n_want=2, seed=502)
    for ci, (th, n0, G, hit) in enumerate(c52[:2]):
        print(f"  Code [5,2]_7 #{ci}: G={G.tolist()}, N0={n0}/343, EXACT theta*49={th*49:.4f} (rate={(th*49)**0.2:.5f})", flush=True)
        adj52 = build_cayley_adj(3, hit)
        for name in ["C_9", "Wagner_8", "Asym7_tri_free", "C7_ear_9", "Clebsch_16"]:
            m, edges, thH, thHb = T[name]
            is_vt = name in ("C_9", "Wagner_8", "Clebsch_16")
            solve_strong_product_cpsat(m, edges, 343, adj52, 49, 5, name, tlim=20.0, sym_fix_zero=is_vt)

    # 4. ATTACK 2: FREE-TOPOLOGY BILEVEL SDP-CORE SYNTHESIS IN d=4!
    run_free_topology_bilevel_d4()


if __name__ == "__main__":
    main()
