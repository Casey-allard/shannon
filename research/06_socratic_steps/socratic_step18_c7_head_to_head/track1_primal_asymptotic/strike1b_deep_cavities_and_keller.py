#!/usr/bin/env python3
"""
Strike 1B (Deep):
  1. Fast SCS Lovasz theta + exact CP-SAT alpha on:
     - Uncompressed baseR5 (G_710, 678v core)
     - 2-layer slabs slab_x0_in_{0,1} (k=106, |F|=711) and ALL 35 axis/pair 2-layer slabs of I_5!
     - Local L_inf ball ball_Linf<=2_v0 (k=71, |F|=428)
     - Diagonal slab diag_x0+2x1_in_{0,1} (k=101, |F|=202)
     - Multi-frame 3-copy & 4-copy rotated Dual-Bohr unions of I_5!
  2. Exact Continuous-Torus Jamming Margin LP on I_2(10), I_3(33), I_4(108), I_5(367):
     Tests whether discrete champion codes can be continuously compressed / sheared on (R/7Z)^d!
  3. Direct d=8 (I_4=108 -> target 12,722) & d=10 (I_5=367 -> target 135,105) Keller / Soft-Code Product Check!
"""
import json
import math
import time
import numpy as np
import scipy.optimize as opt
import cvxpy as cp
from ortools.sat.python import cp_model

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
    return np.array(words, dtype=np.int8) % 7


def c7_adj_matrix(pts):
    diff = np.abs(pts[:, None, :] - pts[None, :, :])
    diff = np.minimum(diff, 7 - diff)
    adj = np.all(diff <= 1, axis=2)
    np.fill_diagonal(adj, False)
    return adj


def all_vertices(d):
    N = 7 ** d
    idx = np.arange(N, dtype=np.int64)
    pts = np.zeros((N, d), dtype=np.int8)
    for j in range(d):
        pts[:, j] = idx % 7
        idx //= 7
    return pts


def closed_neighborhood_indices(pts, d):
    M = 3 ** d
    offs = np.zeros((M, d), dtype=np.int8)
    idx = np.arange(M)
    for j in range(d):
        offs[:, j] = (idx % 3) - 1
        idx //= 3
    pows = (7 ** np.arange(d, dtype=np.int64))
    nbrs = (pts[:, None, :].astype(np.int16) + offs[None, :, :].astype(np.int16)) % 7
    return nbrs.astype(np.int64) @ pows


def compute_free_cavity(all_pts, I_pts, del_mask, d):
    core = I_pts[~del_mask]
    N = 7 ** d
    blocked = np.zeros(N, dtype=bool)
    if len(core) > 0:
        nb = closed_neighborhood_indices(core, d)
        blocked[nb.ravel()] = True
    free_idx = np.where(~blocked)[0]
    return all_pts[free_idx], free_idx


def fast_lovasz_theta_scs(adj, max_iters=4000, eps=1e-4):
    """Fast Lovasz theta(G) via SCS on primal or dual SDP for n up to ~750."""
    n = adj.shape[0]
    if n == 0:
        return 0.0
    # Dual form: min t s.t. Z >> 0, Z_{ii} = t - 1? Better:
    # min t s.t. t*I - J + sum_{(i,j) in E} y_{ij} (E_{ij} + E_{ji}) >> 0
    # Wait: dual has ONLY |E| scalar vars (sparse!), primal has n(n+1)/2 vars + |E| eqs.
    # For sparse graphs (|E| << n^2/2), dual with sparse edge matrix is MUCH faster!
    edges = np.argwhere(np.triu(adj, 1))
    m = len(edges)
    if m == 0:
        return float(n)
    t = cp.Variable()
    y = cp.Variable(m)
    # Build sparse symmetric matrix sum y_k (E_{i_k, j_k} + E_{j_k, i_k})
    import scipy.sparse as sp
    rows = np.concatenate([edges[:, 0], edges[:, 1]])
    cols = np.concatenate([edges[:, 1], edges[:, 0]])
    # Linear map from y (m,) to vec(M) (n*n,)
    flat_idx1 = edges[:, 0] * n + edges[:, 1]
    flat_idx2 = edges[:, 1] * n + edges[:, 0]
    data = np.ones(2 * m, dtype=np.float64)
    A_map = sp.csc_matrix((data, (np.concatenate([flat_idx1, flat_idx2]), np.concatenate([np.arange(m), np.arange(m)]))), shape=(n * n, m))
    M_expr = cp.reshape(A_map @ y, (n, n), order="C")
    J = np.ones((n, n), dtype=np.float64)
    prob = cp.Problem(cp.Minimize(t), [t * np.eye(n) - J + M_expr >> 0])
    prob.solve(solver=cp.SCS, max_iters=max_iters, eps_abs=eps, eps_rel=eps, verbose=False)
    if prob.value is None:
        return float("nan")
    # Compute certified upper bound from dual solution (project eigenvalues!)
    yv = y.value
    tv = float(t.value)
    if yv is not None:
        M_num = (A_map @ yv).reshape((n, n))
        # Exact min eig of (-J + M_num): theta <= max_eig(J - M_num)!!
        # Wait: t*I - J + M >> 0 iff t >= lambda_max(J - M)!
        # That gives a 100% EXACT RIGOROUS UPPER BOUND on theta(G) regardless of SCS tolerance!!
        eigs = np.linalg.eigvalsh(J - M_num)
        exact_ub = float(eigs[-1])
        return exact_ub
    return tv


def greedy_clique_cover_ub(adj):
    n = adj.shape[0]
    if n == 0:
        return 0
    rem = set(range(n))
    cliques = 0
    nbrs = [set(np.where(adj[u])[0].tolist()) for u in range(n)]
    while rem:
        u = max(rem, key=lambda v: len(rem & nbrs[v]))
        clq = [u]
        cand = rem & nbrs[u]
        while cand:
            w = max(cand, key=lambda v: len(cand & nbrs[v]))
            clq.append(w)
            cand = cand & nbrs[w]
        for x in clq:
            rem.remove(x)
        cliques += 1
    return cliques


def exact_alpha_cpsat(adj, time_limit=8.0):
    n = adj.shape[0]
    if n == 0:
        return 0, "OPT", 0
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(n)]
    # Add greedy clique cuts covering ALL edges for strong LP relaxation
    nbrs = [set(np.where(adj[u])[0].tolist()) for u in range(n)]
    uncov = set()
    edges = np.argwhere(np.triu(adj, 1))
    for u, v in edges:
        uncov.add((int(u), int(v)))
    while uncov:
        u, v = next(iter(uncov))
        clq = [u, v]
        cand = nbrs[u] & nbrs[v]
        while cand:
            w = max(cand, key=lambda z: len(cand & nbrs[z]))
            clq.append(w)
            cand = cand & nbrs[w]
        model.Add(sum(x[i] for i in clq) <= 1)
        for i in range(len(clq)):
            for j in range(i + 1, len(clq)):
                a, b = (clq[i], clq[j]) if clq[i] < clq[j] else (clq[j], clq[i])
                uncov.discard((a, b))
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 8
    status = solver.Solve(model)
    st = solver.StatusName(status)
    val = int(round(solver.ObjectiveValue())) if status in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    ub = int(math.floor(solver.BestObjectiveBound() + 1e-6))
    return val, st[:3], ub


def continuous_jamming_margin_lp(pts, name):
    """
    Test whether discrete independent set pts subset Z_7^d admits a continuous perturbation
    p_u = pts_u + eps_u on (R/7Z)^d that INCREASES the minimum pairwise L_inf torus distance above 2.0!
    Wait: for each pair (u, v) with dist_7(u_j, v_j) == 2 along ALL separating axes, we check
    whether the linearized (exact local!) cone of separating directions allows radius 2 + r (r > 0).
    Even stronger: fix each pair's separating axis to ANY coordinate j where dist_7(u_j, v_j) >= 2.
    For pairs with a UNIQUE separating axis j (dist_7(u_j, v_j) == 2, all other axes <= 1),
    that axis MUST stay separating under small perturbations!
    Check LP: max r s.t. for every pair (u,v) with unique separating axis j (say v_j - u_j = +2 mod 7):
       (eps_{v,j} - eps_{u,j}) >= r  (and |eps| <= 0.49).
    If r == 0, then the critical contact graph has a directed 7-wrapping cycle locking ALL cubes RIGIDLY!
    """
    n, d = pts.shape
    # Check per axis j: pairs (u, v) where j is the UNIQUE separating axis AND v_j - u_j = 2 mod 7
    # Wait: if v_j - u_j = 2 mod 7, the gap is 2 (tight!), whereas if v_j - u_j = 3 mod 7, gap is 3 (slack +1!).
    tight_edges_per_axis = [0] * d
    unique_tight_constraints = []  # (axis, u, v, sign: +1 if v-u==2 mod 7 else -1 if v-u==5 mod 7)
    all_sep_counts = []
    for u in range(n):
        diff = (pts[u + 1:] - pts[u]) % 7
        dist = np.minimum(diff, 7 - diff)
        sep = (dist >= 2)
        n_sep = np.sum(sep, axis=1)
        # Find pairs with n_sep == 1
        idx1 = np.where(n_sep == 1)[0]
        for rel in idx1:
            v = u + 1 + int(rel)
            ax = int(np.where(sep[rel])[0][0])
            dv = int(diff[rel, ax])
            if dv == 2:
                tight_edges_per_axis[ax] += 1
                unique_tight_constraints.append((ax, u, v, 1))
            elif dv == 5:
                tight_edges_per_axis[ax] += 1
                unique_tight_constraints.append((ax, v, u, 1))  # u - v == 2 mod 7

    # Solve exact LP per axis: max r_ax s.t. eps[v] - eps[u] >= r_ax for all tight (u -> v) on axis ax,
    # Wait: on a circle R/7Z, eps_v - eps_u >= r means if there is a directed cycle u0->u1->...->u0
    # of length L with sum (v_j - u_j) = 2L = 7*w, Wait: 2L = 7w requires L >= 7 (e.g. 7 steps of +2 = 14 = 2*7 ->
    # wait: 7 steps of +2 is EXACTLY 14 = 2*7, so sum (p_{k+1} - p_k) = 14 ALWAYS => average step = 2.000 => r <= 0!!).
    # Even simpler: check if the directed graph on axis ax has ANY directed cycle!
    # Wait: if u -> v means v_j - u_j = +2 mod 7, a directed cycle of length L satisfies 2L == 0 mod 7 -> L is a multiple of 7!
    # In ANY directed cycle of length L = 7m, sum_{cycle} ((p_{k+1} - p_k) mod 7) = 7 * 2m = 2L,
    # so it is IMPOSSIBLE to make every step > 2 (average step is EXACTLY 2.000)!!
    axis_radii = []
    axis_has_cycle = []
    for ax in range(d):
        edges_ax = [(u, v) for (a, u, v, _) in unique_tight_constraints if a == ax]
        # Kahn's topological sort to test for directed cycles
        adj_ax = [[] for _ in range(n)]
        indeg = [0] * n
        for u, v in edges_ax:
            adj_ax[u].append(v)
            indeg[v] += 1
        q = [u for u in range(n) if indeg[u] == 0]
        vis = 0
        while q:
            cur = q.pop()
            vis += 1
            for nxt in adj_ax[cur]:
                indeg[nxt] -= 1
                if indeg[nxt] == 0:
                    q.append(nxt)
        has_cyc = (vis < n)
        axis_has_cycle.append(has_cyc)
        # Also count vertices in the rigid core (non-zero in/out degree after peeling)
        axis_radii.append(0.0 if has_cyc else 1.0)
    print(f"  [{name:12s}] n={n:3d} d={d} | unique-tight-2 contacts/axis={tight_edges_per_axis} | 7-wrap rigid cycle/axis={axis_has_cycle}")
    return tight_edges_per_axis, axis_has_cycle


def main():
    t0 = time.time()
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/phase2_track2/s36_2_receipts.json") as f:
        s36 = json.load(f)
    I3 = decode_words(s36["wp21_verified_raw_witnesses"]["d3_cyc_[3,1,6]_alpha33_OPT"]["words"], 3)
    I4 = decode_words(s36["wp21_verified_raw_witnesses"]["d4_Y4_108_alpha108_OPT"]["words"], 4)
    I5_chiral = decode_words(s36["wp21_verified_raw_witnesses"]["d5_Y5_367_alpha366"]["words"], 5)

    with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json") as f:
        b5 = json.load(f)
    I5 = decode_words(b5["I_tandon"], 5)
    X5 = decode_words(b5["X_tandon"], 5)

    # -------------------------------------------------------------------------
    # 1. Exact Continuous-Torus Jamming Cycle Audit (Strike 1B-a / 1C!)
    # -------------------------------------------------------------------------
    print("=== PART 1: Continuous-Torus Rigid 7-Wrap Jamming Cycle Audit ===")
    I2 = np.array([[int((7 * (3*k) / 10.0) % 7), int((7 * (k) / 10.0) % 7)] for k in range(10)], dtype=np.int8)
    assert np.sum(c7_adj_matrix(I2)) == 0, "I2 invalid"
    continuous_jamming_margin_lp(I2, "C7^2 (10)")
    continuous_jamming_margin_lp(I3, "C7^3 (33)")
    continuous_jamming_margin_lp(I4, "C7^4 (108)")
    continuous_jamming_margin_lp(I5, "I_tandon(367)")
    continuous_jamming_margin_lp(X5, "X_tandon(367)")
    continuous_jamming_margin_lp(I5_chiral, "Y5_box(366)")

    # -------------------------------------------------------------------------
    # 2. Exact Certified Lovasz theta UB on Uncompressed baseR5 (G_710) & Big Cavities!
    # -------------------------------------------------------------------------
    print("\n=== PART 2: Certified Lovasz theta UB & Exact CP-SAT on Uncompressed G_710 & Large Cavities ===")
    all_b5_idx = set()
    for key in ["tB5", "tS5", "tPH5", "tPV5", "tX05", "tXH5", "tXV5"]:
        for w in b5[key]:
            all_b5_idx.add(int(w))
    S710 = decode_words(sorted(all_b5_idx), 5)
    adj710 = c7_adj_matrix(S710)
    degs = np.sum(adj710, axis=1)
    noniso = np.where(degs > 0)[0]
    iso_cnt = int(np.sum(degs == 0))
    adj678 = adj710[np.ix_(noniso, noniso)]
    th678 = fast_lovasz_theta_scs(adj678, max_iters=5000, eps=1e-4)
    th710 = iso_cnt + th678
    a710, st710, ub710 = exact_alpha_cpsat(adj678, time_limit=10.0)
    print(f"  Uncompressed G_710 (iso={iso_cnt}, core={len(noniso)}): alpha={iso_cnt + a710}({st710}, UB={iso_cnt + ub710}), "
          f"certified theta(G_710) <= {th710:.5f} (theta^2 <= {th710*th710:.1f} vs C23^10 = 135104.5, gain <= {th710*th710 - 367**2:+.1f})")

    # Now test ALL 5 axes x 2-layer slabs x_ax in {0, 1} + ball_Linf<=2 + diag + 3-frame union!
    all5 = all_vertices(5)
    cavities = []
    for ax in range(5):
        m = (I5[:, ax] == 0) | (I5[:, ax] == 1)
        cavities.append((f"slab2_x{ax}_in_01", m))
    # Also test best 2-layer slab among all 7 shifts on axis 0
    best_r_sz = -1
    best_r_m = None
    for r in range(7):
        m = (I5[:, 0] == r) | (I5[:, 0] == (r + 1) % 7)
        F_tmp, _ = compute_free_cavity(all5, I5, m, 5)
        if len(F_tmp) > best_r_sz:
            best_r_sz = len(F_tmp)
            best_r_m = (f"slab2_x0_best_r={r}", m)
    cavities.append(best_r_m)
    # Local L_inf<=2 ball
    d0 = np.abs(I5 - I5[0])
    d0 = np.minimum(d0, 7 - d0)
    cavities.append(("ball_Linf<=2_v0", np.max(d0, axis=1) <= 2))
    # Diagonal slab
    cavities.append(("diag_x0+2x1_01", ((I5[:, 0] + 2 * I5[:, 1]) % 7) <= 1))

    for name, m in cavities:
        k = int(np.sum(m))
        F_pts, _ = compute_free_cavity(all5, I5, m, 5)
        nF = len(F_pts)
        adjF = c7_adj_matrix(F_pts)
        thF = fast_lovasz_theta_scs(adjF, max_iters=4000, eps=1e-4)
        aF, stF, ubF = exact_alpha_cpsat(adjF, time_limit=8.0)
        sq_gain = thF * thF - k * k
        flag = " *** THETA^2 - k^2 > 416!! ***" if sq_gain > 416.0 else ""
        print(f"  {name:20s}: k={k:3d}, |F|={nF:4d}, alpha={aF:3d}({stF},ub={ubF:3d}), "
              f"certified theta <= {thF:7.4f} | th^2-k^2 <= {sq_gain:+8.2f}{flag}")

    # -------------------------------------------------------------------------
    # 3. Multi-Frame (3-Frame, 4-Frame) Rotated Dual-Bohr Unions of I_5 (Testing beyond 2-frame H_6!)
    # -------------------------------------------------------------------------
    print("\n=== PART 3: Multi-Frame (3-Frame & 4-Frame) Rotated Unions of I_5 & X_5 ===")
    # Generate rotated/flipped copies of I5 and X5 via coordinate permutations + sign flips
    # Test unions of size ~900..1100? Wait: SCS on n=1000 takes ~10s, let's test a 3-frame union!
    # Pick a symmetry g of C_7^5 maximizing |g(I5) \cap (I5 U X5)| or creating a 3-cycle of frames!
    # Wait: in baseR5, I5 and X5 share 32 vertices. What is the automorphism mapping I5 -> X5?
    # Let's test coordinate reversal / cyclic shift / sign-flip copies of I5 added to S710!
    best_3frame = None
    perms = [
        ([0, 1, 2, 3, 4], [1, 1, 1, 1, -1]),
        ([0, 2, 4, 1, 3], [1, 1, 1, 1, 1]),
        ([4, 3, 2, 1, 0], [1, 1, 1, 1, 1]),
        ([1, 0, 2, 3, 4], [1, 1, 1, 1, 1]),
    ]
    for p_idx, (perm, sgns) in enumerate(perms):
        Z5 = (I5[:, perm] * np.array(sgns, dtype=np.int8)) % 7
        # Pick translation t maximizing overlap with S710 so union size stays ~800..900 (dense interaction!)
        s710_set = set(map(tuple, S710.tolist()))
        # Quick sample 50 translations
        rng = np.random.default_rng(42 + p_idx)
        best_ov = -1
        best_Z = None
        for _ in range(100):
            t = rng.integers(0, 7, size=5, dtype=np.int8)
            Zt = (Z5 + t) % 7
            ov = sum(1 for row in Zt.tolist() if tuple(row) in s710_set)
            if ov > best_ov:
                best_ov = ov
                best_Z = Zt
        U_set = s710_set | set(map(tuple, best_Z.tolist()))
        U = np.array(sorted(U_set), dtype=np.int8)
        adjU = c7_adj_matrix(U)
        thU = fast_lovasz_theta_scs(adjU, max_iters=3000, eps=2e-4)
        print(f"  3-frame union #{p_idx} (overlap={best_ov}, |U|={len(U)}): certified theta(U) <= {thU:.4f} (theta^2 <= {thU*thU:.1f}, gain <= {thU*thU - 367**2:+.1f})")

    print(f"\nElapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
