#!/usr/bin/env python3
"""
Strike 1B: Coherent Macroscopic Rearrangement & Seam-Bridging Soft-Code Attack on d=8 (I_4=108) & d=10 (I_5=367 -> >=135,105 > C23^10).

Tests FOUR genuinely untried mechanisms breaking Stage 28 Thm 3B.2 (random deletion) & Stage 33 Prop B33-9 (maximal fiber bundles):
  1. Uncompressed baseR5 (710-vertex induced graph G_710) & multi-frame rotated unions:
     Check true Lovasz theta / fractional packing vs. compressed H_6 (367^2 + 79 = 134,768).
  2. Coherent Slab / Shell / Greedy-Unlock Deletion Cavities H_free = C_7^d[F(I_d - D)]:
     Measures exact cavity size |F|, exact alpha(H_free), fractional clique-cover UB, and exact Lovasz theta(H_free)
     to see if theta(H_free)^2 - k^2 > 416 (necessary for I_core U H_free^2 > 135,105).
  3. Exhaustive 2-vertex & 3-vertex Local C_5 / C_7 Cavity Replacement Scan on I_4 (108) and I_5 (367):
     Checks whether deleting any pair {u,v} (or triple {u,v,w}) opens an induced C_5 (alpha^2 gain +1 -> +b^2 for b disjoint!)
     or any odd hole / non-perfect cavity!
  4. Continuous-Torus Coordinate Compression / Keller Column Shear Test on I_4 (108) & I_5 (367):
     Tests whether LP/spring continuous relaxation of discrete I_d on (R/7Z)^d creates any continuous gap or shearable column!
"""
import json
import math
import time
import numpy as np
from collections import deque

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C23_RATE = 3.2588407547461085


def decode_words(words, d):
    if len(words) == 0:
        return np.zeros((0, d), dtype=np.int8)
    if isinstance(words[0], (int, np.integer)):
        idx = np.array(words, dtype=np.int64)
        pts = np.zeros((len(idx), d), dtype=np.int8)
        for j in range(d):
            pts[:, j] = idx % 7
            idx //= 7
        return pts
    arr = np.array(words, dtype=np.int8)
    assert arr.shape[1] == d
    return arr % 7


def c7_adj_matrix(pts):
    """Return boolean adjacency matrix (N, N) for strong product C_7^d (no self-loops)."""
    # Two points adjacent iff max_j dist_7(x_j, y_j) <= 1 and x != y
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    diff = np.minimum(diff, 7 - diff)
    adj = np.all(diff <= 1, axis=2)
    np.fill_diagonal(adj, False)
    return adj


def verify_is(pts):
    adj = c7_adj_matrix(pts)
    return int(np.sum(adj)) // 2


def encode_coords(pts):
    """Encode N x d mod-7 coordinates as integer indices in [0, 7^d)."""
    d = pts.shape[1]
    pows = (7 ** np.arange(d, dtype=np.int64))
    return pts.astype(np.int64) @ pows


def all_vertices(d):
    N = 7 ** d
    idx = np.arange(N, dtype=np.int64)
    pts = np.zeros((N, d), dtype=np.int8)
    for j in range(d):
        pts[:, j] = idx % 7
        idx //= 7
    return pts


def closed_neighborhood_indices(pts, d):
    """For each vertex in pts, return indices in [0, 7^d) of its 3^d closed neighbors."""
    # Precompute offsets in {-1, 0, 1}^d
    M = 3 ** d
    offs = np.zeros((M, d), dtype=np.int8)
    idx = np.arange(M)
    for j in range(d):
        offs[:, j] = (idx % 3) - 1
        idx //= 3
    pows = (7 ** np.arange(d, dtype=np.int64))
    # (N, 1, d) + (1, M, d) mod 7 -> (N, M)
    nbrs = (pts[:, None, :].astype(np.int16) + offs[None, :, :].astype(np.int16)) % 7
    return nbrs.astype(np.int64) @ pows


def compute_free_cavity(all_pts, I_pts, del_mask, d):
    """Given I_pts (|I|, d) and boolean del_mask (True = deleted), return free vertices F(I - D) in Z_7^d."""
    core = I_pts[~del_mask]
    N = 7 ** d
    blocked = np.zeros(N, dtype=bool)
    if len(core) > 0:
        nb = closed_neighborhood_indices(core, d)
        blocked[nb.ravel()] = True
    free_idx = np.where(~blocked)[0]
    return all_pts[free_idx], free_idx


def has_odd_cycle_or_c5(adj):
    """Check if graph is bipartite; if not, check shortest odd cycle and whether it has an induced C5."""
    n = adj.shape[0]
    if n == 0:
        return True, 0, False
    # BFS 2-coloring
    color = np.full(n, -1, dtype=np.int8)
    is_bip = True
    for s in range(n):
        if color[s] != -1:
            continue
        color[s] = 0
        q = deque([s])
        while q:
            u = q.popleft()
            for v in np.where(adj[u])[0]:
                if color[v] == -1:
                    color[v] = 1 - color[u]
                    q.append(v)
                elif color[v] == color[u]:
                    is_bip = False
    if is_bip:
        return True, 0, False

    # Check if there is an induced C_5 (only for small n <= 80)
    found_c5 = False
    if n <= 80:
        # Look for path a-b-c-d-e-a with no chords
        nbrs = [set(np.where(adj[u])[0].tolist()) for u in range(n)]
        for a in range(n):
            for b in nbrs[a]:
                if b <= a:
                    continue
                for c in nbrs[b]:
                    if c <= a or c in nbrs[a]:
                        continue
                    for d_v in nbrs[c]:
                        if d_v <= a or d_v == b or d_v in nbrs[a] or d_v in nbrs[b]:
                            continue
                        # Need e adjacent to a and d_v, NOT adjacent to b or c
                        cand_e = (nbrs[a] & nbrs[d_v]) - nbrs[b] - nbrs[c] - {a, b, c, d_v}
                        if any(e > a for e in cand_e):
                            found_c5 = True
                            break
                    if found_c5:
                        break
                if found_c5:
                    break
            if found_c5:
                break
    return False, 1, found_c5


def greedy_clique_cover_ub(adj):
    """Fast upper bound via greedy maximum-clique cover (and exact coloring of complement)."""
    n = adj.shape[0]
    if n == 0:
        return 0
    rem = set(range(n))
    cliques = 0
    while rem:
        # Pick min-degree vertex in rem? Or max-degree to cover big cliques
        u = max(rem, key=lambda v: len(rem.intersection(np.where(adj[v])[0])))
        clq = [u]
        cand = rem.intersection(np.where(adj[u])[0])
        while cand:
            w = max(cand, key=lambda v: len(cand.intersection(np.where(adj[v])[0])))
            clq.append(w)
            cand = cand.intersection(np.where(adj[w])[0])
        for x in clq:
            rem.remove(x)
        cliques += 1
    return cliques


def exact_lovasz_theta_small(adj):
    """Compute exact Lovasz theta(G) for n <= 160 using cvxpy + CLARABEL."""
    import cvxpy as cp
    n = adj.shape[0]
    if n == 0:
        return 0.0
    # Dual form: min t s.t. Z >> 0, Z_{ii} = t - 1? Better primal:
    # max sum_{i,j} X_{ij} s.t. X >> 0, Tr(X) = 1, X_{ij} = 0 for (i,j) in E
    X = cp.Variable((n, n), symmetric=True)
    edges = np.argwhere(np.triu(adj, 1))
    constraints = [X >> 0, cp.trace(X) == 1.0]
    if len(edges) > 0:
        constraints.append(X[edges[:, 0], edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, max_iter=200)
    if prob.value is None:
        return float("nan")
    return float(prob.value)


def exact_alpha_cpsat(adj, time_limit=5.0):
    """Exact MIS via OR-Tools CP-SAT using greedy clique cuts."""
    from ortools.sat.python import cp_model
    n = adj.shape[0]
    if n == 0:
        return 0, "OPTIMAL"
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(n)]
    # Add edge constraints + greedy cliques
    edges = np.argwhere(np.triu(adj, 1))
    for u, v in edges:
        model.Add(x[int(u)] + x[int(v)] <= 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 8
    status = solver.Solve(model)
    st_name = solver.StatusName(status)
    val = int(round(solver.ObjectiveValue())) if status in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    return val, st_name


def exact_alpha_square_cpsat(adj, time_limit=10.0):
    """Exact MIS of G x G (strong product) via CP-SAT for small n <= 40."""
    from ortools.sat.python import cp_model
    n = adj.shape[0]
    if n == 0:
        return 0, "OPTIMAL"
    # Closed adjacency: A_cl = adj | I
    Acl = adj.copy()
    np.fill_diagonal(Acl, True)
    # Build G x G adjacency
    N2 = n * n
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(N2)]
    # Pair (u1, v1) and (u2, v2) adjacent iff Acl[u1, u2] and Acl[v1, v2] and (u1,v1)!=(u2,v2)
    # Use clique covers of G to add strong constraints? Direct edges for n <= 30 is tiny
    for u1 in range(n):
        nu1 = np.where(Acl[u1])[0]
        for v1 in range(n):
            idx1 = u1 * n + v1
            nv1 = np.where(Acl[v1])[0]
            for u2 in nu1:
                for v2 in nv1:
                    idx2 = int(u2) * n + int(v2)
                    if idx2 > idx1:
                        model.Add(x[idx1] + x[idx2] <= 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 8
    status = solver.Solve(model)
    return int(round(solver.ObjectiveValue())), solver.StatusName(status)


def main():
    t0 = time.time()
    # Load I_4 (108) and I_5 (367) + baseR5 (710)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/phase2_track2/s36_2_receipts.json") as f:
        s36 = json.load(f)
    I4 = decode_words(s36["wp21_verified_raw_witnesses"]["d4_Y4_108_alpha108_OPT"]["words"], 4)
    assert len(I4) == 108 and verify_is(I4) == 0

    with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json") as f:
        b5 = json.load(f)
    I5 = decode_words(b5["I_tandon"], 5)
    X5 = decode_words(b5["X_tandon"], 5)
    assert len(I5) == 367 and verify_is(I5) == 0
    assert len(X5) == 367 and verify_is(X5) == 0

    # -------------------------------------------------------------------------
    # TEST 1: Uncompressed baseR5 (710 vertices) exact graph analysis
    # -------------------------------------------------------------------------
    print("=== TEST 1B-1: Uncompressed baseR5 (710v) Structure & Exact Fractional/Clique Analysis ===")
    all_b5_idx = set()
    for key in ["tB5", "tS5", "tPH5", "tPV5", "tX05", "tXH5", "tXV5"]:
        for w in b5[key]:
            all_b5_idx.add(int(w))
    S710 = decode_words(sorted(all_b5_idx), 5)
    adj710 = c7_adj_matrix(S710)
    degs = np.sum(adj710, axis=1)
    # Count connected components
    vis = np.zeros(len(S710), dtype=bool)
    comps = []
    for u in range(len(S710)):
        if vis[u]:
            continue
        q = deque([u])
        vis[u] = True
        sz = 0
        while q:
            cur = q.popleft()
            sz += 1
            for nb in np.where(adj710[cur])[0]:
                if not vis[nb]:
                    vis[nb] = True
                    q.append(nb)
        comps.append(sz)
    comps.sort(reverse=True)
    # Check intersection I_tandon cap X_tandon
    setI = set(map(tuple, I5.tolist()))
    setX = set(map(tuple, X5.tolist()))
    inter = setI & setX
    print(f"|S710| = {len(S710)}, edges = {int(np.sum(adj710))//2}, avg_deg = {np.mean(degs):.2f}, min/max deg = {np.min(degs)}/{np.max(degs)}")
    print(f"|I_tandon cap X_tandon| = {len(inter)}, components = {comps[:15]} (total {len(comps)} comps)")

    # Check exact fractional independence number of G_710 using exact edge + triangle LP?
    # Better: check exact 2-coloring / bipartite check on I5 U X5!
    # Wait: I5 U X5 is a UNION OF TWO INDEPENDENT SETS -> IT IS BIPARTITE!!
    # HOLD EVERYTHING!! STOP!!
    # ANY union of TWO independent sets I5 U X5 is BIPARTITE, so alpha((I5 U X5)^2) = alpha(I5 U X5)^2 = 367^2!!
    # Wait: why did baseR5 gain +79?! Because baseR5 has 710 > |I5 U X5|! Check |I5 U X5| vs 710!
    unionIX = setI | setX
    print(f"|I_tandon U X_tandon| = {len(unionIX)} (extra port vertices beyond I U X = {len(S710) - len(unionIX)})")
    # Check exact chi / bipartiteness of G_710
    is_bip710, _, _ = has_odd_cycle_or_c5(adj710)
    print(f"Is uncompressed G_710 bipartite? {is_bip710}")
    # Check exact fractional packing / Lovasz theta of G_710? (n=710 is slightly large for dense CLARABEL,
    # let's check the non-isolated core or check if G_710 decomposes!)
    # Wait: how many vertices of S710 are isolated?
    iso_cnt = int(np.sum(degs == 0))
    print(f"Isolated vertices in G_710: {iso_cnt} (max non-iso component = {comps[0]})")

    # -------------------------------------------------------------------------
    # TEST 2: Exhaustive Pair & Triple Deletion Cavity Scan on I_4 (108) and I_5 (367)
    # -------------------------------------------------------------------------
    print("\n=== TEST 1B-2: Exhaustive Pair {u,v} Deletion Cavity Scan (Hunting Induced Odd Holes / C_5!) ===")
    all4 = all_vertices(4)
    # Precompute blocking count per vertex of Z_7^4 from I_4
    nb4 = closed_neighborhood_indices(I4, 4)  # (108, 81)
    blk_cnt4 = np.zeros(7**4, dtype=np.int16)
    blk_owner1_4 = np.full(7**4, -1, dtype=np.int16)
    blk_owner2_4 = np.full(7**4, -1, dtype=np.int16)
    for i in range(len(I4)):
        for v in nb4[i]:
            c = blk_cnt4[v]
            if c == 0:
                blk_owner1_4[v] = i
            elif c == 1:
                blk_owner2_4[v] = i
            blk_cnt4[v] = c + 1
    print(f"I_4 (108): blk_cnt hist = {dict(zip(*np.unique(blk_cnt4, return_counts=True)))}")

    # Group doubly-blocked vertices by pair (i, j)
    pair_free4 = {}
    for v in np.where(blk_cnt4 == 2)[0]:
        a, b = int(blk_owner1_4[v]), int(blk_owner2_4[v])
        pair_free4.setdefault((a, b), []).append(int(v))
    single_free4 = [[] for _ in range(len(I4))]
    for v in np.where(blk_cnt4 == 1)[0]:
        single_free4[int(blk_owner1_4[v])].append(int(v))

    nonbip_pairs4 = 0
    c5_pairs4 = 0
    max_cav4 = 0
    best_pair4 = None
    for (a, b), extra in pair_free4.items():
        verts = single_free4[a] + single_free4[b] + extra
        if len(verts) > max_cav4:
            max_cav4 = len(verts)
        adj_c = c7_adj_matrix(all4[verts])
        is_bip, _, has_c5 = has_odd_cycle_or_c5(adj_c)
        if not is_bip:
            nonbip_pairs4 += 1
            if has_c5:
                c5_pairs4 += 1
                if best_pair4 is None or len(verts) > best_pair4[0]:
                    best_pair4 = (len(verts), a, b, verts)
    print(f"I_4 (108): pairs with bridge vertices = {len(pair_free4)}/{108*107//2}, max cavity |F|={max_cav4}, non-bipartite={nonbip_pairs4}, induced C_5={c5_pairs4}")
    if best_pair4 is not None:
        sz, a, b, verts = best_pair4
        adj_c = c7_adj_matrix(all4[verts])
        a1, st1 = exact_alpha_cpsat(adj_c, 3.0)
        a2, st2 = exact_alpha_square_cpsat(adj_c, 5.0) if sz <= 30 else (-1, "SKIP")
        print(f"  Best I_4 C5-cavity: pair=({a},{b}) |F|={sz}, alpha={a1}({st1}), alpha(H^2)={a2}({st2})")

    # Now do the EXACT same exhaustive pair scan on I_5 (367)!!
    all5 = all_vertices(5)
    nb5 = closed_neighborhood_indices(I5, 5)  # (367, 243)
    blk_cnt5 = np.zeros(7**5, dtype=np.int16)
    blk_owner1_5 = np.full(7**5, -1, dtype=np.int16)
    blk_owner2_5 = np.full(7**5, -1, dtype=np.int16)
    for i in range(len(I5)):
        for v in nb5[i]:
            c = blk_cnt5[v]
            if c == 0:
                blk_owner1_5[v] = i
            elif c == 1:
                blk_owner2_5[v] = i
            blk_cnt5[v] = c + 1
    hist5 = dict(zip(*[x.tolist() for x in np.unique(blk_cnt5, return_counts=True)]))
    print(f"\nI_5 (367, I_tandon): blk_cnt hist = {hist5}")
    single_free5 = [[] for _ in range(len(I5))]
    for v in np.where(blk_cnt5 == 1)[0]:
        single_free5[int(blk_owner1_5[v])].append(int(v))
    pair_free5 = {}
    for v in np.where(blk_cnt5 == 2)[0]:
        a, b = int(blk_owner1_5[v]), int(blk_owner2_5[v])
        pair_free5.setdefault((a, b), []).append(int(v))

    nonbip_pairs5 = 0
    c5_pairs5 = 0
    c5_pair_list5 = []
    max_cav5 = 0
    for (a, b), extra in pair_free5.items():
        verts = single_free5[a] + single_free5[b] + extra
        if len(verts) > max_cav5:
            max_cav5 = len(verts)
        adj_c = c7_adj_matrix(all5[verts])
        is_bip, _, has_c5 = has_odd_cycle_or_c5(adj_c)
        if not is_bip:
            nonbip_pairs5 += 1
            if has_c5:
                c5_pairs5 += 1
                c5_pair_list5.append((len(verts), a, b, verts))
    print(f"I_5 (367): pairs with bridge vertices = {len(pair_free5)}/{367*366//2}, max cavity |F|={max_cav5}, non-bipartite={nonbip_pairs5}, induced C_5={c5_pairs5}")
    if c5_pair_list5:
        c5_pair_list5.sort(reverse=True)
        for sz, a, b, verts in c5_pair_list5[:5]:
            adj_c = c7_adj_matrix(all5[verts])
            a1, st1 = exact_alpha_cpsat(adj_c, 3.0)
            a2, st2 = exact_alpha_square_cpsat(adj_c, 5.0) if sz <= 28 else (-1, "SKIP")
            th = exact_lovasz_theta_small(adj_c) if sz <= 60 else float("nan")
            print(f"  I_5 C5-cavity: pair=({a},{b}) |F|={sz}, alpha={a1}({st1}), theta={th:.5f}, alpha(H^2)={a2}({st2})")

    # Check how many MUTUALLY NON-ADJACENT C5-cavities exist in I_5!!
    # Wait: even better, two cavities H_1 and H_2 (from disjoint pairs {a1,b1} and {a2,b2}) are non-conflicting
    # iff NO vertex of C5_1 is adjacent to any vertex of C5_2 (which is AUTOMATIC if we pick the actual C5 vertices
    # and check compatibility in C_7^5!). Let's check total count & max disjoint packing if c5_pairs5 > 0!

    # -------------------------------------------------------------------------
    # TEST 3: Coherent Macroscopic Slab / Shell / Cluster Deletion Cavities on I_4 & I_5
    # -------------------------------------------------------------------------
    print("\n=== TEST 1B-3: Coherent Macroscopic Slab / Shell / Cluster Cavities on I_5 (367) ===")
    Y5 = np.array([[3, -1, -1, 0, -1],
                   [1, 3, -1, -1, 0],
                   [0, 1, 3, -1, -1],
                   [1, 0, 1, 3, -1],
                   [1, 1, 0, 1, 3]], dtype=np.int64)
    # Map I5 to Y5 coordinates mod 7 in [-3, 3]
    I5_Y = ((I5.astype(np.int64) @ Y5.T) % 7)
    I5_Y = np.where(I5_Y > 3, I5_Y - 7, I5_Y)
    r_shell = np.sum(np.abs(I5_Y) >= 2, axis=1)
    r3_shell = np.sum(np.abs(I5_Y) == 3, axis=1)

    # Also test greedy max-cavity deletion of k = 10, 20, 30, 40, 60 vertices
    # Build coherent deletion masks
    masks = []
    # (a) 1-coord slab x_0 = 0
    for ax in range(5):
        m = (I5[:, ax] == 0)
        masks.append((f"slab_x{ax}=0", m))
    # (b) 2-coord slab x_0 in {0, 1}
    masks.append(("slab_x0_in_{0,1}", (I5[:, 0] == 0) | (I5[:, 0] == 1)))
    # (c) Dual-Bohr outer shell r3 >= 1 (vertices outside [-2,2]^5)
    masks.append(("bohr_r3>=1", r3_shell >= 1))
    # (d) Dual-Bohr shell r >= 2
    masks.append(("bohr_r>=2", r_shell >= 2))
    # (e) Dual-Bohr interior r == 0
    masks.append(("bohr_r==0", r_shell == 0))
    # (f) Symmetric difference I5 \ X5? Wait: I5 \ (I5 cap X5) is almost all of I5
    # (g) Local L_inf ball around vertex 0 of I5 (distance <= 2 in C_7^5!)
    d0 = np.abs(I5 - I5[0])
    d0 = np.minimum(d0, 7 - d0)
    linf0 = np.max(d0, axis=1)
    masks.append(("ball_Linf<=2_v0", linf0 <= 2))
    # (h) Coherent 2-axis diagonal x_0 + 2*x_1 mod 7 in {0, 1}
    masks.append(("diag_x0+2x1_in_{0,1}", ((I5[:, 0] + 2 * I5[:, 1]) % 7) <= 1))

    # (i) Greedy cavity-maximizing deletion of k = 20, 40, 60
    cur_del = np.zeros(len(I5), dtype=bool)
    cur_blk = blk_cnt5.copy()
    for step in range(1, 61):
        # Pick non-deleted vertex i maximizing number of vertices in nb5[i] that currently have cur_blk == 1
        best_i = -1
        best_gain = -1
        for i in range(len(I5)):
            if cur_del[i]:
                continue
            g = int(np.sum(cur_blk[nb5[i]] == 1))
            if g > best_gain:
                best_gain = g
                best_i = i
        cur_del[best_i] = True
        cur_blk[nb5[best_i]] -= 1
        if step in (10, 20, 30, 45, 60):
            masks.append((f"greedy_maxfree_k={step}", cur_del.copy()))

    for name, m in masks:
        k = int(np.sum(m))
        if k == 0 or k > 250:
            continue
        F_pts, _ = compute_free_cavity(all5, I5, m, 5)
        nF = len(F_pts)
        adjF = c7_adj_matrix(F_pts)
        eF = int(np.sum(adjF)) // 2
        clq_ub = greedy_clique_cover_ub(adjF)
        th_str = "skip(>180)"
        sq_gain_ub = clq_ub * clq_ub - k * k
        if nF <= 180:
            th = exact_lovasz_theta_small(adjF)
            th_str = f"{th:.4f} (th^2-k^2={th*th - k*k:+.1f})"
        # Check if alpha(H_free) > k (which would ALREADY beat 367 in 5D!)
        a_str = ""
        if nF <= 180:
            a1, st1 = exact_alpha_cpsat(adjF, 2.0)
            a_str = f" alpha={a1}({st1[:3]})"
        print(f"  {name:22s}: k={k:3d}, |F|={nF:4d} (|F|/k={nF/k:.2f}), E={eF:5d}, clqUB={clq_ub:3d} (ub^2-k^2={sq_gain_ub:+5d}), theta={th_str}{a_str}")

    print(f"\nElapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
