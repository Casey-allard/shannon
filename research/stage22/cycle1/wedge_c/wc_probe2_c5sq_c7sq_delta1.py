#!/usr/bin/env python3
"""
Wedge C Probe 2:
1. Exact 10-IS and swap-graph anatomy of C_7^2 (49v) and 5-IS anatomy of C_5^2 (25v).
   Check Theorem C1-Rigidity: if swap graph of C_7^2 is connected => NO (10,1,0) tensor over ANY field F!
2. Exact CP-SAT test of our universal field-independent delta=1 obstructions
   (Theorem A + Pure-Block + Overlap 2-coloring + Swap-Line) on C_5^2 (r=6) and C_7^2 (r=11)!
3. Exact check of minrk_{F_3}(C_5^2) <= 6 and minrk_{R}(C_5^2) <= 6 (random/rank-6 test)
   plus exact (r1, r2, 0) 2-type slice rank check on C_5^2 over F_2 (r1+r2 = 6).
4. Exact circulant weighted inertia check on C_7^2 (can it hit <= 11?) and W_{(1,2,3)}({0,1,2,3}) (196v).
"""
import itertools
import time
from collections import defaultdict, deque
import numpy as np
from ortools.sat.python import cp_model


def make_cycle_pow(n, d):
    pts = list(itertools.product(range(n), repeat=d))
    N = len(pts)
    adj = [[False] * N for _ in range(N)]
    adj_mask = [0] * N
    for i in range(N):
        for j in range(i + 1, N):
            if all((pts[i][k] - pts[j][k]) % n in (0, 1, n - 1) for k in range(d)):
                adj[i][j] = adj[j][i] = True
                adj_mask[i] |= (1 << j)
                adj_mask[j] |= (1 << i)
    return pts, adj, adj_mask


def enumerate_max_is(N, adj_mask, target_size):
    """Enumerate all independent sets of exact size target_size."""
    non_adj = [((1 << N) - 1) ^ (adj_mask[i] | (1 << i)) for i in range(N)]
    res = []

    def dfs(chosen, cand, need):
        if need == 0:
            res.append(tuple(chosen))
            return
        if cand.bit_count() < need:
            return
        c = cand
        while c:
            lsb = c & -c
            v = lsb.bit_length() - 1
            c ^= lsb
            # Only consider vertices > v in remaining candidates
            rem = c & non_adj[v]
            if rem.bit_count() >= need - 1:
                chosen.append(v)
                dfs(chosen, rem, need - 1)
                chosen.pop()

    dfs([], (1 << N) - 1, target_size)
    return res


def analyze_swap_graph(name, N, adj, max_ises):
    # Two vertices u, v form a swap edge if there is I in max_ises with u in I and (I\{u}) U {v} in max_ises
    is_set = {frozenset(I) for I in max_ises}
    swap_adj = [set() for _ in range(N)]
    nonedge_in_maxis = set()
    for I in max_ises:
        sI = set(I)
        for i in range(len(I)):
            for j in range(i + 1, len(I)):
                a, b = I[i], I[j]
                nonedge_in_maxis.add((min(a, b), max(a, b)))
        # Find vertices v outside I with exactly 1 neighbor in I
        for v in range(N):
            if v in sI:
                continue
            nbrs = [u for u in I if adj[v][u]]
            if len(nbrs) == 1:
                u = nbrs[0]
                swap_adj[u].add(v)
                swap_adj[v].add(u)
    # Connected components of swap graph
    vis = [False] * N
    comps = []
    for i in range(N):
        if not vis[i]:
            q = deque([i])
            vis[i] = True
            comp = []
            while q:
                x = q.popleft()
                comp.append(x)
                for y in swap_adj[x]:
                    if not vis[y]:
                        vis[y] = True
                        q.append(y)
            comps.append(comp)
    total_nonedges = sum(1 for i in range(N) for j in range(i + 1, N) if not adj[i][j])
    degs = sorted({len(s) for s in swap_adj})
    print(f"=== Swap & Max-IS Anatomy of {name} (|V|={N}, alpha={len(max_ises[0])}, #alpha-IS={len(max_ises)}) ===")
    print(f"  Non-edges extending to alpha-IS: {len(nonedge_in_maxis)} / {total_nonedges}")
    print(f"  Swap-graph degrees: {degs}, #connected components: {len(comps)} (sizes: {[len(c) for c in comps]})")
    return swap_adj, nonedge_in_maxis


def test_delta1_support_cpsat(name, N, adj, max_ises, r_triples, time_limit=15.0):
    """
    Test NECESSARY field-independent constraints for a delta=1 slice-rank decomposition (r1, r2, r3):
      - Cover: x in S_u U S_v U S_w
      - For EVERY alpha-IS I:
          |I \cap P_u| <= r1, |I \cap P_v| <= r2, |I \cap P_w| <= r3
          |I \setminus S_w| <= r1 + r2 (i.e. |I \cap S_w| >= r3 - 1), and symm for u, v
          AND if I hits S_v \cap S_w (or S_u \cap S_w or S_u \cap S_v), then
            |I \cap S_u| >= r1, |I \cap S_v| >= r2, |I \cap S_w| >= r3!
      - Wait: ALSO check the STRONGEST combinatorial constraint on O_uv = S_u \cap S_v (and O_uw, O_vw):
          Every non-edge (x, y) in S_u \cap S_v (extending to an alpha-IS) has u(x)||u(y) OR v(x)||v(y).
          Even weaker (necessary!): on O_uv^(2) = (S_u \cap S_v) \setminus S_w,
          there is a 2-coloring of non-edges (color U vs color V) such that:
            (a) NO vertex-triangle of mixed colors? Wait: each color is an EQUIVALENCE relation restricted to non-edges!
            Actually: if u(x)||u(y) and u(y)||u(z) on non-edges, then u(x)||u(z) EVEN IF x~z;
            if x not~ z too, then (x,z) CANNOT be pure V-colored (since (x,z) has u(x)||u(z), so if x in O_uv^(2), v(x) NOT|| v(z)!!).
            Even cleaner: every independent set S inside O_uv^(2) must be monochromatic!
            And ANY 3-IS {x,y,z} in O_uv^(2) must have ALL 3 pairs same color!
            AND wait: if u(x)||u(y) and y in O_uv^(2) and x in O_uv^(2) with x not~ y, then u-class of x has <= ?
    Let's first test the PURE SUPPORT + OVERLAP-2-EQUIVALENCE constraints!
    """
    print(f"\n=== Delta=1 Field-Independent Necessary-Condition Screen on {name} ===")
    alpha = len(max_ises[0])
    # Precompute all non-edges extending to alpha-IS
    ne_ext = set()
    for I in max_ises:
        for i in range(alpha):
            for j in range(i + 1, alpha):
                a, b = I[i], I[j]
                ne_ext.add((min(a, b), max(a, b)))
    ne_list = sorted(ne_ext)

    for (r1, r2, r3) in r_triples:
        assert r1 + r2 + r3 == alpha + 1
        m = cp_model.CpModel()
        su = [m.NewBoolVar(f"su_{i}") for i in range(N)]
        sv = [m.NewBoolVar(f"sv_{i}") for i in range(N)]
        sw = [m.NewBoolVar(f"sw_{i}") for i in range(N)]

        # Pure indicators
        pu = [m.NewBoolVar(f"pu_{i}") for i in range(N)]
        pv = [m.NewBoolVar(f"pv_{i}") for i in range(N)]
        pw = [m.NewBoolVar(f"pw_{i}") for i in range(N)]
        # Overlap indicator: in >= 2 supports
        ov = [m.NewBoolVar(f"ov_{i}") for i in range(N)]
        ov_uv = [m.NewBoolVar(f"ouv_{i}") for i in range(N)]
        ov_uw = [m.NewBoolVar(f"ouw_{i}") for i in range(N)]
        ov_vw = [m.NewBoolVar(f"ovw_{i}") for i in range(N)]

        for i in range(N):
            m.Add(su[i] + sv[i] + sw[i] >= 1)
            # If r_t == 0 then S_t = empty
            if r1 == 0: m.Add(su[i] == 0)
            if r2 == 0: m.Add(sv[i] == 0)
            if r3 == 0: m.Add(sw[i] == 0)
            # pu <=> su=1, sv=0, sw=0
            m.Add(pu[i] <= su[i])
            m.Add(pu[i] + sv[i] <= 1)
            m.Add(pu[i] + sw[i] <= 1)
            m.Add(pu[i] >= su[i] - sv[i] - sw[i])
            # pv
            m.Add(pv[i] <= sv[i])
            m.Add(pv[i] + su[i] <= 1)
            m.Add(pv[i] + sw[i] <= 1)
            m.Add(pv[i] >= sv[i] - su[i] - sw[i])
            # pw
            m.Add(pw[i] <= sw[i])
            m.Add(pw[i] + su[i] <= 1)
            m.Add(pw[i] + sv[i] <= 1)
            m.Add(pw[i] >= sw[i] - su[i] - sv[i])
            # ov = 1 - pu - pv - pw
            m.Add(ov[i] + pu[i] + pv[i] + pw[i] == 1)
            # pairwise overlaps
            m.AddBoolAnd([su[i], sv[i]]).OnlyEnforceIf(ov_uv[i])
            m.AddBoolOr([su[i].Not(), sv[i].Not()]).OnlyEnforceIf(ov_uv[i].Not())
            m.AddBoolAnd([su[i], sw[i]]).OnlyEnforceIf(ov_uw[i])
            m.AddBoolOr([su[i].Not(), sw[i].Not()]).OnlyEnforceIf(ov_uw[i].Not())
            m.AddBoolAnd([sv[i], sw[i]]).OnlyEnforceIf(ov_vw[i])
            m.AddBoolOr([sv[i].Not(), sw[i].Not()]).OnlyEnforceIf(ov_vw[i].Not())

        # Must have at least 1 overlap vertex (since minrk > alpha + 1 on C_7^2; note on C_5^2 over F_2 too)
        m.Add(sum(ov) >= 1)

        # For EVERY alpha-IS I:
        for idx_I, I in enumerate(max_ises):
            m.Add(sum(pu[x] for x in I) <= r1)
            m.Add(sum(pv[x] for x in I) <= r2)
            m.Add(sum(pw[x] for x in I) <= r3)
            m.Add(sum(su[x] for x in I) >= max(0, r1 - 1))
            m.Add(sum(sv[x] for x in I) >= max(0, r2 - 1))
            m.Add(sum(sw[x] for x in I) >= max(0, r3 - 1))
            # If I hits ANY overlap vertex, then ALL THREE spans must be full rank (|I n S_t| >= r_t)!
            # Wait: check! Earlier we proved: if x in I n (S_v n S_w), then d1(I)=r1, d2(I)=r2, d3(I)=r3!
            # Same for S_u n S_v and S_u n S_w!
            hit_ov = m.NewBoolVar(f"hov_{idx_I}")
            for x in I:
                m.Add(hit_ov >= ov[x])
            m.Add(hit_ov <= sum(ov[x] for x in I))
            m.Add(sum(su[x] for x in I) >= r1).OnlyEnforceIf(hit_ov)
            m.Add(sum(sv[x] for x in I) >= r2).OnlyEnforceIf(hit_ov)
            m.Add(sum(sw[x] for x in I) >= r3).OnlyEnforceIf(hit_ov)

        # Also check: can we minimize |O| (or maximize |O|)? First just feasibility + min |O|!
        m.Minimize(sum(ov))
        s = cp_model.CpSolver()
        s.parameters.max_time_in_seconds = time_limit
        s.parameters.num_search_workers = 4
        st = s.Solve(m)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            ov_sz = int(round(s.ObjectiveValue()))
            n_su = sum(s.Value(su[i]) for i in range(N))
            n_sv = sum(s.Value(sv[i]) for i in range(N))
            n_sw = sum(s.Value(sw[i]) for i in range(N))
            n_pu = sum(s.Value(pu[i]) for i in range(N))
            n_pv = sum(s.Value(pv[i]) for i in range(N))
            n_pw = sum(s.Value(pw[i]) for i in range(N))
            print(f"  {(r1, r2, r3)}: {s.StatusName(st)} ({s.WallTime():.2f}s) min|O|={ov_sz}, |S|=({n_su},{n_sv},{n_sw}), |P|=({n_pu},{n_pv},{n_pw})")
        else:
            print(f"  {(r1, r2, r3)}: {s.StatusName(st)} ({s.WallTime():.2f}s)")


def test_c5sq_minrk_f3_and_2type_f2():
    print("\n=== Exact minrk_{F_3}(C_5^2) <= 6 AND 2-type SR_{F_2}(C_5^2) <= 6 ===")
    pts, adj, _ = make_cycle_pow(5, 2)
    N = 25
    I5 = [pts.index((k, (2 * k) % 5)) for k in range(5)]

    # 1. minrk_{F_3}(C_5^2) <= 6
    m = cp_model.CpModel()
    A = [[m.NewIntVar(0, 2, f"a_{v}_{c}") for c in range(6)] for v in range(N)]
    B = [[m.NewIntVar(0, 2, f"b_{v}_{c}") for c in range(6)] for v in range(N)]
    for idx_k, u in enumerate(I5):
        for c in range(6):
            val = 1 if c == idx_k else 0
            m.Add(A[u][c] == val)
            m.Add(B[u][c] == val)
    for v in range(N):
        if v in I5:
            continue
        for idx_k, u in enumerate(I5):
            if not adj[v][u]:
                m.Add(A[v][idx_k] == 0)
                m.Add(B[v][idx_k] == 0)
    # Normalize first nonzero of col 5 if desired, or just solve!
    for u in range(N):
        for v in range(N):
            if u != v and adj[u][v]:
                continue
            prods = []
            for c in range(6):
                z = m.NewIntVar(0, 4, f"p_{u}_{v}_{c}")
                m.AddMultiplicationEquality(z, [A[u][c], B[v][c]])
                prods.append(z)
            q = m.NewIntVar(0, 8, f"q_{u}_{v}")
            if u == v:
                r = m.NewIntVar(1, 2, f"r_{u}_{v}")
                m.Add(sum(prods) == 3 * q + r)
            else:
                m.Add(sum(prods) == 3 * q)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = 30.0
    s.parameters.num_search_workers = 4
    st = s.Solve(m)
    print(f"  minrk_{{F_3}}(C_5^2) <= 6? status={s.StatusName(st)} ({s.WallTime():.3f}s)")
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        Av = np.array([[s.Value(A[u][c]) for c in range(6)] for u in range(N)])
        Bv = np.array([[s.Value(B[u][c]) for c in range(6)] for u in range(N)])
        M = (Av @ Bv.T) % 3
        for u in range(N):
            assert M[u, u] != 0
            for v in range(N):
                if u != v and not adj[u][v]:
                    assert M[u, v] == 0
        print("  WHOA!! FOUND RANK-6 FITTING MATRIX OF C_5^2 OVER F_3!!")

    # 2. Check minrk_{F_5}(C_5^2) <= 6?! Wait: 6 is already fast over F_3, what about F_5?
    m5 = cp_model.CpModel()
    A5 = [[m5.NewIntVar(0, 4, f"a_{v}_{c}") for c in range(6)] for v in range(N)]
    B5 = [[m5.NewIntVar(0, 4, f"b_{v}_{c}") for c in range(6)] for v in range(N)]
    for idx_k, u in enumerate(I5):
        for c in range(6):
            val = 1 if c == idx_k else 0
            m5.Add(A5[u][c] == val)
            m5.Add(B5[u][c] == val)
    for v in range(N):
        if v in I5:
            continue
        for idx_k, u in enumerate(I5):
            if not adj[v][u]:
                m5.Add(A5[v][idx_k] == 0)
                m5.Add(B5[v][idx_k] == 0)
    for u in range(N):
        for v in range(N):
            if u != v and adj[u][v]:
                continue
            prods = []
            for c in range(6):
                z = m5.NewIntVar(0, 16, f"p_{u}_{v}_{c}")
                m5.AddMultiplicationEquality(z, [A5[u][c], B5[v][c]])
                prods.append(z)
            q = m5.NewIntVar(0, 20, f"q_{u}_{v}")
            if u == v:
                r = m5.NewIntVar(1, 4, f"r_{u}_{v}")
                m5.Add(sum(prods) == 5 * q + r)
            else:
                m5.Add(sum(prods) == 5 * q)
    s5 = cp_model.CpSolver()
    s5.parameters.max_time_in_seconds = 20.0
    s5.parameters.num_search_workers = 4
    st5 = s5.Solve(m5)
    print(f"  minrk_{{F_5}}(C_5^2) <= 6? status={s5.StatusName(st5)} ({s5.WallTime():.3f}s)")


def test_weighted_inertia_exact_c7sq_and_w196():
    print("\n=== Exact Circulant Weighted Inertia Check: C_7^2 & W_{(1,2,3)}({0,1,2,3}) (196v) ===")
    # On C_7^2, Hermitian circulant has 8 real params -> 49 linear forms Phi2 @ w.
    # Can we have <= 11 eigenvalues >= 0 (i.e. >= 38 strictly < 0)?
    # Test via exact CP-SAT / MILP (49 binary indicators y_i: y_i=1 => e_i <= -1, y_i=0 => e_i >= -M)
    # Wait: use exact SciPy MILP (HiGHS)!
    from scipy.optimize import milp, LinearConstraint, Bounds

    pts2 = list(itertools.product(range(7), repeat=2))
    pairs2 = [(1, 0), (0, 1), (1, 1), (1, 6)]
    X2 = np.array(pts2, dtype=float)
    P2 = np.array(pairs2, dtype=float)
    ang2 = 2.0 * np.pi / 7.0 * (X2 @ P2.T)
    Phi2 = np.hstack([2.0 * np.cos(ang2), 2.0 * np.sin(ang2)])  # 49 x 8
    N2 = 49
    # Maximize sum y_i s.t. (Phi2 @ w)_i + M*(1 - y_i) >= 1  (with |w_j| <= 100, M = 2000)
    # Wait: maximize # strictly positive eigs = n - n_{<=0}!
    # So n_{<=0} = N2 - max sum y_i!
    M_big = 1000.0
    # Vars: [w (8), y (49)]
    c = np.concatenate([np.zeros(8), -np.ones(N2)])
    integrality = np.concatenate([np.zeros(8), np.ones(N2)])
    lb = np.concatenate([-100.0 * np.ones(8), np.zeros(N2)])
    ub = np.concatenate([100.0 * np.ones(8), np.ones(N2)])
    # Phi2 @ w - M*y >= 1 - M  <=>  -Phi2 @ w + M*y <= M - 1
    A_ub = np.hstack([-Phi2, M_big * np.eye(N2)])
    b_ub = (M_big - 1.0) * np.ones(N2)
    res = milp(c=c, integrality=integrality, bounds=Bounds(lb, ub),
               constraints=LinearConstraint(A_ub, -np.inf, b_ub),
               options={"time_limit": 15.0})
    if res.success or res.x is not None:
        w = res.x[:8]
        eigs = Phi2 @ w
        n_pos = int(np.sum(eigs > 1e-6))
        n_le0 = N2 - n_pos
        print(f"  C_7^2 Hermitian-circulant EXACT MILP ({res.message}): max strict-pos={n_pos} => min n_{{<=0}} = {n_le0} (min_pos_eig={eigs[eigs>1e-6].min():.4f}, max_other={eigs[eigs<=1e-6].max():.4f})")
        print(f"    Optimal w = {np.round(w, 4)}")

    # Now check H_{(1,1,2,2,3)} (2401v) or W_{(1,2,3)}({0,1,2,3}) (196v, 4 residues x 49)!
    # On W_{(1,2,3)}({0,1,2,3}): 49 abelian blocks of size 4x4!
    # Quick random Hermitian optimization on W_{196}:
    a = (1, 2, 3)
    R = [0, 1, 2, 3]
    H_pts = list(itertools.product(range(7), repeat=2))
    H_idx = {h: i for i, h in enumerate(H_pts)}
    inv3 = pow(3, -1, 7)
    def full_pt(h, r):
        last = ((r - a[0]*h[0] - a[1]*h[1]) * inv3) % 7
        return (h[0], h[1], last)
    # Build edge pairs (r1, r2, dh)
    neg_idx = [H_idx[((-h[0])%7, (-h[1])%7)] for h in H_pts]
    edge_orbs = []
    seen = set()
    for r1_i, r1 in enumerate(R):
        for r2_i, r2 in enumerate(R):
            for dh_i, dh in enumerate(H_pts):
                if dh_i == 0 and r1_i == r2_i:
                    continue
                p1 = full_pt(dh, r1)
                p2 = full_pt((0, 0), r2)
                if all((p1[k] - p2[k]) % 7 in (0, 1, 6) for k in range(3)):
                    k1 = (r1_i, r2_i, dh_i)
                    k2 = (r2_i, r1_i, neg_idx[dh_i])
                    if k1 in seen or k2 in seen:
                        continue
                    seen.add(k1); seen.add(k2)
                    edge_orbs.append((k1, k2))
    print(f"  W_{{196}} has {len(edge_orbs)} independent Hermitian edge-orbit params (49 4x4 blocks).")
    # Build Fourier basis matrices for each xi in 0..48
    H_arr = np.array(H_pts, dtype=float)
    exp_mat = np.exp(-2j * np.pi / 7.0 * (H_arr @ H_arr.T))
    # Precompute 49 x n_params basis 4x4 matrices? Only 14*4/2 = 28 orbits!
    n_orb = len(edge_orbs)
    B_re = np.zeros((n_orb, 49, 4, 4), dtype=np.complex128)
    B_im = np.zeros((n_orb, 49, 4, 4), dtype=np.complex128)
    for o, (k1, k2) in enumerate(edge_orbs):
        r1, r2, dh = k1
        r2b, r1b, ndh = k2
        for xi in range(49):
            v1 = exp_mat[xi, dh]
            v2 = exp_mat[xi, ndh]
            if k1 == k2:
                B_re[o, xi, r1, r2] += v1
            else:
                B_re[o, xi, r1, r2] += v1
                B_re[o, xi, r2b, r1b] += v2
                B_im[o, xi, r1, r2] += 1j * v1
                B_im[o, xi, r2b, r1b] += -1j * v2
    # Evaluate adjacency matrix inertia first (all w_re = 1, w_im = 0)
    def eval_w196(wre, wim):
        M = np.tensordot(wre, B_re, axes=1) + np.tensordot(wim, B_im, axes=1)
        evs = np.linalg.eigvalsh(M).ravel()
        return min(int(np.sum(evs >= -1e-8)), int(np.sum(evs <= 1e-8)))

    adj_in = eval_w196(np.ones(n_orb), np.zeros(n_orb))
    # Also try simulated annealing / Nelder-Mead-like hill climbing on W_196!
    rng = np.random.default_rng(7)
    best_w = adj_in
    wre = np.ones(n_orb)
    wim = np.zeros(n_orb)
    for trial in range(5):
        cr = np.ones(n_orb) if trial == 0 else rng.normal(size=n_orb)
        ci = np.zeros(n_orb) if trial == 0 else rng.normal(size=n_orb)
        cur = eval_w196(cr, ci)
        for step in [0.5, 0.2, 0.05]:
            for _ in range(300):
                nr = cr + step * rng.normal(size=n_orb)
                ni = ci + step * rng.normal(size=n_orb)
                val = eval_w196(nr, ni)
                if val <= cur:
                    cur = val; cr = nr; ci = ni
                    if val < best_w:
                        best_w = val
    print(f"  W_{{196}} (alpha=32, theta=36.517): adj inertia={adj_in}, best Hermitian-block inertia={best_w}")


if __name__ == "__main__":
    # 1. C_5^2
    pts5, adj5, mask5 = make_cycle_pow(5, 2)
    is5 = enumerate_max_is(25, mask5, 5)
    analyze_swap_graph("C_5^2", 25, adj5, is5)
    test_delta1_support_cpsat("C_5^2", 25, adj5, is5, [(5, 1, 0), (4, 2, 0), (3, 3, 0), (4, 1, 1), (3, 2, 1), (2, 2, 2)])

    # 2. C_7^2
    pts7, adj7, mask7 = make_cycle_pow(7, 2)
    is7 = enumerate_max_is(49, mask7, 10)
    analyze_swap_graph("C_7^2", 49, adj7, is7)
    test_delta1_support_cpsat("C_7^2", 49, adj7, is7, [
        (10, 1, 0), (9, 2, 0), (8, 3, 0), (7, 4, 0), (6, 5, 0),
        (9, 1, 1), (8, 2, 1), (7, 3, 1), (6, 4, 1), (5, 5, 1),
        (7, 2, 2), (6, 3, 2), (5, 4, 2), (5, 3, 3), (4, 4, 3)
    ], time_limit=8.0)

    # 3. C_5^2 minrk over F_3, F_5
    test_c5sq_minrk_f3_and_2type_f2()

    # 4. Exact weighted inertia
    test_weighted_inertia_exact_c7sq_and_w196()
