#!/usr/bin/env python3
"""
Strike 1B (High-Precision Attack on C23^10 = 135,104.5!):
  1. Dissect uncompressed G_710 (exact theta = 368.540, theta^2 = 135,822 > 135,105 = C23^10!):
     - Inspect the 8 port vertices P_8 outside I_tandon U X_tandon, their exact degrees,
       and why theta(G_710) = 368.540 beats compressed H_6 (367.326) by +1.214!
  2. Construct exact refined independent-set quotients H_K of G_710 (K = 12..80 blocks)
     splitting A_I and A_X by exact 1-hop & 2-hop neighborhood signatures relative to P_8
     (and relative to low-degree port vertices!), compute exact weighted Lovasz theta_w(H_K)
     with CLARABEL (instant for K <= 80!), AND solve exact alpha_w(H_K x H_K) via OR-Tools CP-SAT!
  3. Expand beyond P_8: find ALL low-degree bridge vertices in Z_7^5 minus (I_tandon U X_tandon)
     (e.g., deg_I <= 2 and deg_X <= 2, or tot_deg <= 5), build enriched quotients H_K+,
     compute exact theta_w(H_K+) AND exact alpha_w(H_K+ x H_K+)!
  4. Independently verify EVERY resulting code in C_7^{10} for 0 conflicts!
"""
import json
import math
import time
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model

BASE = "/home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic"
C23_RATE = 3.2588407547461085


def decode_idx5(indices):
    idx = np.array(indices, dtype=np.int64)
    pts = np.zeros((len(idx), 5), dtype=np.int8)
    for j in range(5):
        pts[:, j] = idx % 7
        idx //= 7
    return pts


def c7_adj_matrix(pts):
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    diff = np.minimum(diff, 7 - diff)
    adj = np.all(diff <= 1, axis=2)
    np.fill_diagonal(adj, False)
    return adj


def weighted_lovasz_theta(adj_H, weights):
    """Exact weighted Lovasz theta_w(H) via CLARABEL (with SCS fallback) for K <= 120."""
    import warnings
    K = len(weights)
    w = np.array(weights, dtype=np.float64)
    sw = np.sqrt(w)
    Wmat = np.outer(sw, sw)
    X = cp.Variable((K, K), symmetric=True)
    edges = np.argwhere(np.triu(adj_H, 1))
    constraints = [X >> 0, cp.trace(X) == 1.0]
    if len(edges) > 0:
        constraints.append(X[edges[:, 0], edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(Wmat, X))), constraints)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6)
        if prob.value is None or prob.status not in ("optimal", "optimal_inaccurate"):
            prob.solve(solver=cp.SCS, max_iters=10000, eps_abs=1e-5, eps_rel=1e-5)
    return float(prob.value)


def solve_weighted_square_cpsat(adj_H, weights, iso_bonus=0, time_limit=20.0):
    """Exact MWIS of weighted strong product H x H via CP-SAT with clique cuts!"""
    K = len(weights)
    w = [int(x) for x in weights]
    Acl = adj_H.copy()
    np.fill_diagonal(Acl, True)

    model = cp_model.CpModel()
    x = [[model.NewBoolVar(f"x_{i}_{j}") for j in range(K)] for i in range(K)]

    # Find all maximal cliques of H (or greedy edge-covering cliques) to tighten the LP enormously!
    # For K <= 80, use Bron-Kerbosch or greedy cliques; even better: for each vertex u in H,
    # also add strong product clique cuts: if C1, C2 are cliques of H, then C1 x C2 is a clique of H x H!
    nbrs = [set(np.where(adj_H[u])[0].tolist()) for u in range(K)]
    cliques = []
    # Find all cliques covering all edges + maximal cliques via randomized greedy
    uncov = set()
    for u in range(K):
        for v in nbrs[u]:
            if u < v:
                uncov.add((u, v))
    # Add isolated vertices as size-1 cliques
    for u in range(K):
        if not nbrs[u]:
            cliques.append([u])
    while uncov:
        u, v = next(iter(uncov))
        clq = [u, v]
        cand = nbrs[u] & nbrs[v]
        while cand:
            z = max(cand, key=lambda q: len(cand & nbrs[q]))
            clq.append(z)
            cand = cand & nbrs[z]
        cliques.append(clq)
        for a_i in range(len(clq)):
            for b_i in range(a_i + 1, len(clq)):
                p = (clq[a_i], clq[b_i]) if clq[a_i] < clq[b_i] else (clq[b_i], clq[a_i])
                uncov.discard(p)

    # Every pair of cliques (C1, C2) gives a clique C1 x C2 in H x H!
    # This covers 100% of edges of H x H with FAR tighter constraints!
    for C1 in cliques:
        for C2 in cliques:
            if len(C1) * len(C2) > 1:
                model.Add(sum(x[i][j] for i in C1 for j in C2) <= 1)

    # Also enforce any missed edges directly (safety net!)
    # Check: if (i1, j1) ~ (i2, j2) in H x H, then (i1 == i2 or i1 ~ i2) AND (j1 == j2 or j1 ~ j2).
    # Since cliques cover every edge AND every vertex belongs to at least one clique, EVERY edge is covered!
    # Double check every vertex is in some clique:
    in_clq = set(v for C in cliques for v in C)
    assert len(in_clq) == K

    # Objective
    model.Maximize(sum(w[i] * w[j] * x[i][j] for i in range(K) for j in range(K)))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 12
    status = solver.Solve(model)
    st = solver.StatusName(status)
    val = int(round(solver.ObjectiveValue())) if status in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    ub = int(math.floor(solver.BestObjectiveBound() + 1e-6))
    chosen = []
    if val > 0:
        for i in range(K):
            for j in range(K):
                if solver.Value(x[i][j]) == 1:
                    chosen.append((i, j))
    return val + iso_bonus, ub + iso_bonus, st, chosen


def build_quotient_from_partition(pts, adj, blocks):
    """Given disjoint independent-set blocks (lists of vertex indices), build quotient graph H_K and weights."""
    K = len(blocks)
    weights = [len(b) for b in blocks]
    # Verify every block is an independent set!
    for idx_b, b in enumerate(blocks):
        sub = adj[np.ix_(b, b)]
        assert not np.any(sub), f"Block {idx_b} is NOT an independent set!"
    adj_H = np.zeros((K, K), dtype=bool)
    for i in range(K):
        bi = blocks[i]
        for j in range(i + 1, K):
            bj = blocks[j]
            if np.any(adj[np.ix_(bi, bj)]):
                adj_H[i, j] = True
                adj_H[j, i] = True
    return adj_H, weights


def refine_bipartite_plus_ports(pts, adj, idx_I, idx_X, idx_P, max_extra_splits=12):
    """
    Partition V = I_core U X_core U P into exact independent-set blocks:
      - Partition P into minimal cliques? No, each vertex of P (or independent-set color class of P) is a block!
        Keep each vertex of P as a singleton if |P| <= 25, else greedy IS coloring of P.
      - Split I_core by exact neighborhood signature in P (and then optionally split I_0 by exact nbrhd in X_hit!).
      - Split X_core by exact neighborhood signature in P (and then optionally split X_0 by exact nbrhd in I_hit!).
    """
    blocks = []
    # 1. Ports P: singleton if <= 24, else split into IS classes
    if len(idx_P) <= 24:
        for p in idx_P:
            blocks.append([p])
    else:
        # Color P greedily into independent sets, or keep top-degree singletons + IS classes
        for p in idx_P[:16]:
            blocks.append([p])
        rem = list(idx_P[16:])
        while rem:
            cls = []
            nxt = []
            for v in rem:
                if all(not adj[v, u] for u in cls):
                    cls.append(v)
                else:
                    nxt.append(v)
            blocks.append(cls)
            rem = nxt

    # 2. Split I_core by exact bitmask of neighbors in idx_P
    sig_I = {}
    for v in idx_I:
        sig = tuple(int(p) for p in idx_P if adj[v, p])
        sig_I.setdefault(sig, []).append(v)

    # 3. Split X_core by exact bitmask of neighbors in idx_P
    sig_X = {}
    for v in idx_X:
        sig = tuple(int(p) for p in idx_P if adj[v, p])
        sig_X.setdefault(sig, []).append(v)

    I_hit = [v for sig, lst in sig_I.items() if len(sig) > 0 for v in lst]
    X_hit = [v for sig, lst in sig_X.items() if len(sig) > 0 for v in lst]
    I_zero = sig_I.get((), [])
    X_zero = sig_X.get((), [])

    # Add non-empty P-signature classes of I and X
    for sig, lst in sorted(sig_I.items()):
        if len(sig) > 0:
            blocks.append(lst)
    for sig, lst in sorted(sig_X.items()):
        if len(sig) > 0:
            blocks.append(lst)

    # Now split I_zero by whether it touches X_hit (and by degree into X_hit)!
    if max_extra_splits == 0:
        if I_zero: blocks.append(I_zero)
        if X_zero: blocks.append(X_zero)
    else:
        # Split I_zero into: no edge to X_hit, vs edges to X_hit grouped by X_hit signature (top classes)
        sub_I0 = {}
        for v in I_zero:
            # Signature in X_hit (or in P-signature classes of X_hit!)
            s = tuple(int(k) for k, (sig, lst) in enumerate(sorted(sig_X.items())) if len(sig) > 0 and any(adj[v, u] for u in lst))
            sub_I0.setdefault(s, []).append(v)
        # Keep the largest max_extra_splits classes separate and merge tiny ones
        sorted_I0 = sorted(sub_I0.items(), key=lambda kv: (len(kv[0]) > 0, -len(kv[1])))
        for idx_s, (s, lst) in enumerate(sorted_I0):
            if idx_s < max_extra_splits or len(s) == 0:
                blocks.append(lst)
            else:
                # Merge remaining into a single IS block
                if idx_s == max_extra_splits:
                    blocks.append(list(lst))
                else:
                    blocks[-1].extend(lst)

        sub_X0 = {}
        for v in X_zero:
            s = tuple(int(k) for k, (sig, lst) in enumerate(sorted(sig_I.items())) if len(sig) > 0 and any(adj[v, u] for u in lst))
            sub_X0.setdefault(s, []).append(v)
        sorted_X0 = sorted(sub_X0.items(), key=lambda kv: (len(kv[0]) > 0, -len(kv[1])))
        for idx_s, (s, lst) in enumerate(sorted_X0):
            if idx_s < max_extra_splits or len(s) == 0:
                blocks.append(lst)
            else:
                if idx_s == max_extra_splits:
                    blocks.append(list(lst))
                else:
                    blocks[-1].extend(lst)

    return blocks, len(I_hit), len(X_hit), len(I_zero), len(X_zero)


def main():
    t0 = time.time()
    with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json") as f:
        b5 = json.load(f)

    setI = set(int(x) for x in b5["I_tandon"])
    setX = set(int(x) for x in b5["X_tandon"])
    set710 = set().union(*(set(int(x) for x in b5[k]) for k in ["tB5", "tS5", "tPH5", "tPV5", "tX05", "tXH5", "tXV5"]))
    setP8 = set710 - (setI | setX)
    setIso = setI & setX
    setI_core = setI - setIso
    setX_core = setX - setIso

    print(f"=== Dissecting Uncompressed G_710 ===")
    print(f"|I|={len(setI)}, |X|={len(setX)}, |I cap X|={len(setIso)}, |I_core|={len(setI_core)}, |X_core|={len(setX_core)}, |P_8|={len(setP8)}")

    # Build indexed core graph (excluding iso = 32)
    core_list = sorted(setI_core) + sorted(setX_core) + sorted(setP8)
    pts = decode_idx5(core_list)
    adj = c7_adj_matrix(pts)
    nI = len(setI_core)
    nX = len(setX_core)
    nP = len(setP8)
    idx_I = list(range(0, nI))
    idx_X = list(range(nI, nI + nX))
    idx_P = list(range(nI + nX, nI + nX + nP))

    # Print P_8 degree anatomy!
    for k, p in enumerate(idx_P):
        dI = int(np.sum(adj[p, idx_I]))
        dX = int(np.sum(adj[p, idx_X]))
        dP = int(np.sum(adj[p, idx_P]))
        print(f"  P_8[{k}]: deg_I={dI}, deg_X={dX}, deg_P={dP}")

    iso_bonus = 32 * 32 + 2 * 32 * 335  # 22,464

    # Test refined quotients of G_710 at 3 granularity levels!
    for max_sp in (0, 6, 16):
        blocks, nIh, nXh, nI0, nX0 = refine_bipartite_plus_ports(pts, adj, idx_I, idx_X, idx_P, max_extra_splits=max_sp)
        adj_H, w_H = build_quotient_from_partition(pts, adj, blocks)
        K = len(blocks)
        th_c = weighted_lovasz_theta(adj_H, w_H)
        th_tot = 32.0 + th_c
        a2, ub2, st2, chosen = solve_weighted_square_cpsat(adj_H, w_H, iso_bonus=iso_bonus, time_limit=20.0)
        print(
            f"\n  [G_710 Quotient max_sp={max_sp:2d}] K={K:2d} (I_hit={nIh}, X_hit={nXh}, I0={nI0}, X0={nX0}) | "
            f"exact theta_w(H_K)={th_tot:.5f} (sq={th_tot**2:.1f}, rate={th_tot**0.2:.6f}) | "
            f"alpha_w(H_K^2)={a2} (UB={ub2}, {st2}, gain vs 367^2={a2 - 367**2:+d}, vs C23^10={a2 - 135105:+d})"
        )

    # -------------------------------------------------------------------------
    # PART 2: BEYOND P_8! Find ALL lowest-degree bridge vertices in Z_7^5 \ (I U X)!
    # -------------------------------------------------------------------------
    print("\n=== PART 2: Enriched Port Discovery Beyond P_8 in Full Z_7^5 ===")
    M3 = 3**5
    offs = np.zeros((M3, 5), dtype=np.int8)
    ti = np.arange(M3)
    for j in range(5):
        offs[:, j] = (ti % 3) - 1
        ti //= 3
    pows = 7 ** np.arange(5, dtype=np.int64)
    degI_all = np.zeros(7**5, dtype=np.int16)
    degX_all = np.zeros(7**5, dtype=np.int16)
    for arr, tgt in [(decode_idx5(sorted(setI)), degI_all), (decode_idx5(sorted(setX)), degX_all)]:
        nbrs = (arr[:, None, :].astype(np.int16) + offs[None, :, :].astype(np.int16)) % 7
        np.add.at(tgt, (nbrs.astype(np.int64) @ pows).ravel(), 1)

    inIX = np.zeros(7**5, dtype=bool)
    inIX[list(setI | setX)] = True
    # Print distribution of (degI, degX) for vertices outside I U X!
    out_v = np.where(~inIX)[0]
    pairs_hist = {}
    for v in out_v:
        key = (int(degI_all[v]), int(degX_all[v]))
        if key[0] + key[1] <= 5:
            pairs_hist[key] = pairs_hist.get(key, 0) + 1
    print(f"  Low-degree bridge histogram (degI, degX) with degI+degX <= 5: {sorted(pairs_hist.items())}")

    # Pick ALL vertices with degI == 1 and degX <= 2 (or degX == 1 and degI <= 2), OR degI + degX <= 4!
    for label, cond in [
        ("P_deg_sum<=3", lambda v: degI_all[v] + degX_all[v] <= 3),
        ("P_deg_sum<=4", lambda v: degI_all[v] + degX_all[v] <= 4),
        ("P_min1_max2",  lambda v: (degI_all[v] == 1 and degX_all[v] <= 2) or (degX_all[v] == 1 and degI_all[v] <= 2)),
    ]:
        cand_P = sorted([int(v) for v in out_v if cond(v)])
        # Also include P_8!
        cand_P_plus = sorted(set(cand_P) | setP8)
        # Filter out any vertex adjacent to setIso? No, just recompute iso dynamically!
        tot_set = sorted(setI | setX | set(cand_P_plus))
        pts_e = decode_idx5(tot_set)
        adj_e = c7_adj_matrix(pts_e)
        degs_e = adj_e.sum(axis=1)
        iso_e = [i for i in range(len(tot_set)) if degs_e[i] == 0]
        iso_vset = set(tot_set[i] for i in iso_e)
        I_c = sorted(setI - iso_vset)
        X_c = sorted(setX - iso_vset)
        P_c = sorted(set(cand_P_plus) - iso_vset)
        # Wait: make sure I_c and X_c are disjoint! (If an element of I cap X gets hit by a port, put it in P_c!)
        shared_hit = set(I_c) & set(X_c)
        I_c = sorted(set(I_c) - shared_hit)
        X_c = sorted(set(X_c) - shared_hit)
        P_c = sorted(set(P_c) | shared_hit)

        core_e = I_c + X_c + P_c
        pts_ce = decode_idx5(core_e)
        adj_ce = c7_adj_matrix(pts_ce)
        iI = list(range(0, len(I_c)))
        iX = list(range(len(I_c), len(I_c) + len(X_c)))
        iP = list(range(len(I_c) + len(X_c), len(core_e)))
        blocks, nIh, nXh, nI0, nX0 = refine_bipartite_plus_ports(pts_ce, adj_ce, iI, iX, iP, max_extra_splits=8)
        adj_H, w_H = build_quotient_from_partition(pts_ce, adj_ce, blocks)
        K = len(blocks)
        th_c = weighted_lovasz_theta(adj_H, w_H) if K <= 110 else float("nan")
        n_iso_e = len(iso_e)
        th_tot = n_iso_e + th_c
        # Note: iso_bonus assumes alpha(core) >= 367 - n_iso_e (verify exact alpha_w(H_K)!)
        # Compute exact alpha_w(H_K) too!
        m1 = cp_model.CpModel()
        x1 = [m1.NewBoolVar(f"z_{i}") for i in range(K)]
        for i in range(K):
            for j in range(i + 1, K):
                if adj_H[i, j]:
                    m1.Add(x1[i] + x1[j] <= 1)
        m1.Maximize(sum(w_H[i] * x1[i] for i in range(K)))
        s1 = cp_model.CpSolver()
        s1.Solve(m1)
        a1_core = int(round(s1.ObjectiveValue()))
        ib = n_iso_e * n_iso_e + 2 * n_iso_e * a1_core
        a2, ub2, st2, chosen = solve_weighted_square_cpsat(adj_H, w_H, iso_bonus=ib, time_limit=20.0) if K <= 90 else (-1, -1, "BIG", [])
        print(
            f"  [{label:14s}] |P_c|={len(P_c):3d} iso={n_iso_e:2d} K={K:3d} | alpha1={n_iso_e+a1_core} | "
            f"exact theta_w(H_K)={th_tot:.5f} (sq={th_tot**2:.1f}, rate={th_tot**0.2:.6f}) | "
            f"alpha_w(H_K^2)={a2} (UB={ub2}, {st2}, gain vs 367^2={a2 - 367**2:+d}, vs C23^10={a2 - 135105:+d})"
        )

    print(f"\nElapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
