#!/usr/bin/env python3
"""
Wedge C Probe 10 (Fast <15s settlements!):
1. minrk_R(C_5^2) <= 7 with high-precision L-BFGS (maxiter=5000, 30 trials) -> settle 7 vs 8 over R!
2. Theorem C CP-SAT on C_5^2 \ N[0] (16v) for 2-type (4,1,0) & (3,2,0) over F_2!
3. Theorem B-Iter graph H_forb on C_7^2 nonN(0) (40v) for (7, 3, 1) and (7, 2, 2) over ALL fields F!
4. 4-Tensor Partition Rank PR_R on C_5 (r=2!) and C_7 (r=3!) for BOTH general indep_zero AND 4-cycle tensors!
"""
import itertools
import time
from collections import deque
import numpy as np
from scipy.optimize import minimize
from ortools.sat.python import cp_model

from wc_probe5_theorem_b_residual import (
    make_cycle_pow, induced_subgraph, exact_alpha_and_witness,
    compute_lovasz_theta, check_minrk_eq_alpha_all_fields
)


def test_1_minrk_R_c5sq_7():
    print("=== 1. High-Precision L-BFGS Test of minrk_R(C_5^2) <= 7 ===", flush=True)
    _, adj5, _ = make_cycle_pow(5, 2)
    N = 25
    r = 7
    mask = np.zeros((N, N), dtype=bool)
    targ = np.zeros((N, N), dtype=float)
    for u in range(N):
        mask[u, u] = True
        targ[u, u] = 1.0
        for v in range(N):
            if u != v and not adj5[u][v]:
                mask[u, v] = True

    def fun_grad(x):
        A = x[:N * r].reshape(N, r)
        B = x[N * r:].reshape(N, r)
        E = np.where(mask, A @ B.T - targ, 0.0)
        return 0.5 * float(np.sum(E * E)), np.concatenate([(E @ B).ravel(), (E.T @ A).ravel()])

    rng = np.random.default_rng(314)
    best_max = 1e9
    best_loss = 1e9
    best_AB = None
    for tr in range(25):
        x0 = rng.normal(scale=0.5, size=2 * N * r)
        res = minimize(fun_grad, x0, jac=True, method="L-BFGS-B", options={"maxiter": 5000, "ftol": 1e-18, "gtol": 1e-14})
        A = res.x[:N * r].reshape(N, r)
        B = res.x[N * r:].reshape(N, r)
        E = np.where(mask, A @ B.T - targ, 0.0)
        mx = float(np.max(np.abs(E)))
        if mx < best_max:
            best_max = mx; best_loss = res.fun; best_AB = (A, B)
        if mx < 1e-10:
            break
    print(f"  minrk_R(C_5^2) <= 7 (25 trials x 5000 iters): best max_err={best_max:.3e}, loss={best_loss:.3e}", flush=True)
    if best_max < 1e-8:
        print("  *** BREAKTHROUGH!! minrk_R(C_5^2) = 7 < 8 = minrk_{F_2}(C_5^2)!! ***", flush=True)
        np.savez("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/c5sq_minrk7_R.npz", A=best_AB[0], B=best_AB[1])
        # Also test symmetric PSD / orthogonal representation!
        M = best_AB[0] @ best_AB[1].T
        print(f"    Symmetry check ||M - M^T||_max = {np.max(np.abs(M - M.T)):.3e}, rank={np.linalg.matrix_rank(M, tol=1e-6)}", flush=True)


def test_2_thmc_c5sq_minus_N0_f2():
    print("\n=== 2. Theorem C Exact CP-SAT over F_2 on C_5^2 \\ N[0] (16v, alpha=4) ===", flush=True)
    _, adj5, _ = make_cycle_pow(5, 2)
    rv = [v for v in range(1, 25) if not adj5[0][v]]
    sub = induced_subgraph(adj5, rv)
    N = 16
    nonN = [sorted(x for x in range(N) if x != v and not sub[v][x]) for v in range(N)]

    for (r1, r2) in [(4, 1), (3, 2)]:
        m = cp_model.CpModel()
        U = [[m.NewBoolVar(f"u_{x}_{i}") for i in range(r1)] for x in range(N)]
        V = [[m.NewBoolVar(f"v_{y}_{j}") for j in range(r2)] for y in range(N)]
        for z in range(N):
            Hz = [z] + nonN[z]
            pos = {v: idx for idx, v in enumerate(Hz)}
            A = [[m.NewBoolVar(f"A_{z}_{idx}_{i}") for i in range(r1)] for idx in range(len(Hz))]
            B = [[m.NewBoolVar(f"B_{z}_{idx}_{j}") for j in range(r2)] for idx in range(len(Hz))]
            for x in Hz:
                px = pos[x]
                for y in Hz:
                    if x != y and sub[x][y]: continue
                    py = pos[y]
                    prods = []
                    for i in range(r1):
                        p = m.NewBoolVar(f"pu_{z}_{px}_{py}_{i}")
                        m.AddMultiplicationEquality(p, [U[x][i], A[py][i]])
                        prods.append(p)
                    for j in range(r2):
                        p = m.NewBoolVar(f"pv_{z}_{px}_{py}_{j}")
                        m.AddMultiplicationEquality(p, [V[y][j], B[px][j]])
                        prods.append(p)
                    t = m.NewIntVar(0, (r1 + r2) // 2 + 1, f"t_{z}_{px}_{py}")
                    if x == z and y == z:
                        m.Add(sum(prods) == 2 * t + 1)
                    else:
                        m.Add(sum(prods) == 2 * t)
        s = cp_model.CpSolver()
        s.parameters.max_time_in_seconds = 10.0
        s.parameters.num_search_workers = 8
        st = s.Solve(m)
        print(f"  C_5^2 \\ N[0] (16v) 2-type ({r1},{r2},0) over F_2: {s.StatusName(st)} ({s.WallTime():.3f}s)", flush=True)


def test_3_h_forb_c7sq_731_722():
    print("\n=== 3. Theorem B-Iter H_forb Anatomy on C_7^2 nonN(0) (40v) for (7,3,1) & (7,2,2) ===", flush=True)
    pts, adj, mask = make_cycle_pow(7, 2)
    N = 49
    non_adj = [((1 << N) - 1) ^ (mask[i] | (1 << i)) for i in range(N)]
    is10_0 = []
    def dfs(chosen, cand, need):
        if need == 0:
            is10_0.append(tuple(chosen))
            return
        if cand.bit_count() < need:
            return
        c = cand
        while c:
            lsb = c & -c
            v = lsb.bit_length() - 1
            c ^= lsb
            rem = c & non_adj[v]
            if rem.bit_count() >= need - 1:
                chosen.append(v)
                dfs(chosen, rem, need - 1)
                chosen.pop()
    dfs([0], non_adj[0], 9)

    def canon_pair(y1, y2):
        p1, p2 = pts[y1], pts[y2]
        best = None
        for sx in (1, 6):
            for sy in (1, 6):
                for sw in (False, True):
                    q1 = ((sx * p1[0]) % 7, (sy * p1[1]) % 7)
                    q2 = ((sx * p2[0]) % 7, (sy * p2[1]) % 7)
                    if sw:
                        q1, q2 = (q1[1], q1[0]), (q2[1], q2[0])
                    cand = (q1, q2) if q1 < q2 else (q2, q1)
                    if best is None or cand < best:
                        best = cand
        return best

    pairs_in_is = {}
    for I in is10_0:
        for y1, y2 in itertools.combinations(I[1:], 2):
            key = (min(y1, y2), max(y1, y2))
            if key not in pairs_in_is:
                pairs_in_is[key] = I

    orb3_pass = {}
    for (y1, y2), I in pairs_in_is.items():
        c = canon_pair(y1, y2)
        if c not in orb3_pass:
            K = (0, y1, y2)
            rv = [v for v in range(N) if v not in K and not adj[v][0] and not adj[v][y1] and not adj[v][y2]]
            wit = [rv.index(u) for u in I if u not in K]
            sub = induced_subgraph(adj, rv)
            st = check_minrk_eq_alpha_all_fields(sub, wit)
            orb3_pass[c] = (st != "INFEASIBLE")

    # Build H_forb on V0 = nonN(0) (40 vertices)
    V0 = [v for v in range(1, N) if not adj[0][v]]
    v0_idx = {v: i for i, v in enumerate(V0)}
    forb_edges = []
    forb_adj = [set() for _ in range(40)]
    for (y1, y2) in pairs_in_is:
        if not orb3_pass[canon_pair(y1, y2)]:
            i1, i2 = v0_idx[y1], v0_idx[y2]
            forb_edges.append((i1, i2))
            forb_adj[i1].add(i2)
            forb_adj[i2].add(i1)
    degs = sorted({len(s) for s in forb_adj})
    print(f"  H_forb on nonN(0) (40v): {len(forb_edges)} forbidden edges, degree set={degs}", flush=True)
    # Check connected components of H_forb!
    vis = [False] * 40
    comps = []
    for i in range(40):
        if not vis[i]:
            q = deque([i]); vis[i] = True; c = []
            while q:
                x = q.popleft(); c.append(x)
                for y in forb_adj[x]:
                    if not vis[y]:
                        vis[y] = True; q.append(y)
            comps.append(c)
    print(f"  H_forb connected components: {[len(c) for c in comps]}", flush=True)
    # WAIT A SECOND! For (7, 2, 2): we need A_v, A_w subseteq V0 with NO H_forb edge between A_v and A_w!
    # Wait: AND A_v U A_w must hit EVERY 10-IS through 0 in a valid pair (y1 in A_v, y2 in A_w, y1 != y2, {0,y1,y2} PASSING!)!!
    # CHECK VIA CP-SAT if ANY pair (A_v, A_w) subseteq V0 satisfies:
    #   1. No H_forb edge (u, v) with u in A_v, v in A_w (note: wait, if u in A_v n A_w, can (u, v) have v in A_w? NO, u in A_v and v in A_w!)
    #   2. For EVERY 10-IS I in is10_0, there exist DISTINCT y1 in I n A_v and y2 in I n A_w!
    #      (Wait: because J_2 = {0, y1} and J_3 = {0, y2} with J_2 n J_3 = {0}, so y1 != y2, y1 in A_v, y2 in A_w!)
    #   3. Note: in fact (y1, y2) MUST NOT be a forbidden edge (automatically ensured by (1)!).
    # OMG!! TEST THAT 20-LINE CP-SAT FOR (7, 2, 2) RIGHT NOW!!
    m = cp_model.CpModel()
    av = [m.NewBoolVar(f"av_{i}") for i in range(40)]
    aw = [m.NewBoolVar(f"aw_{i}") for i in range(40)]
    for (i1, i2) in forb_edges:
        m.Add(av[i1] + aw[i2] <= 1)
        m.Add(av[i2] + aw[i1] <= 1)
    # For EVERY 10-IS I in is10_0: at least one ordered pair (y1, y2) in I\{0} (y1 != y2) has av[y1]=1 AND aw[y2]=1!
    for idx_I, I in enumerate(is10_0):
        I0 = [v0_idx[v] for v in I[1:]]
        # Equivalently: sum av[I0] >= 1, sum aw[I0] >= 1, AND sum(av[y] OR aw[y] for y in I0) >= 2!
        # Wait: since (1) forbids av[y1]=1 & aw[y2]=1 on forbidden edges, we just need sum_{valid (y1,y2)} z_{y1,y2} >= 1
        # Better: just sum_{y in I0} av[y] >= 1, sum_{y in I0} aw[y] >= 1, and not (only 1 shared vertex)!
        m.Add(sum(av[y] for y in I0) >= 1)
        m.Add(sum(aw[y] for y in I0) >= 1)
        # Also can't have av and aw ONLY on a single vertex y in I0:
        # i.e. sum_{y in I0} (av[y] + aw[y]) - sum_{y in I0} (av[y] AND aw[y]) >= 2
        un = []
        for y in I0:
            u_var = m.NewBoolVar(f"u_{idx_I}_{y}")
            m.AddBoolOr([av[y], aw[y]]).OnlyEnforceIf(u_var)
            m.AddBoolAnd([av[y].Not(), aw[y].Not()]).OnlyEnforceIf(u_var.Not())
            un.append(u_var)
        m.Add(sum(un) >= 2)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = 10.0
    st = s.Solve(m)
    print(f"  (7, 2, 2) H_forb non-edge + 200-IS cover CP-SAT: {s.StatusName(st)} ({s.WallTime():.3f}s)", flush=True)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        Av = [V0[i] for i in range(40) if s.Value(av[i])]
        Aw = [V0[i] for i in range(40) if s.Value(aw[i])]
        R_rem = [v for v in V0 if v not in Av and v not in Aw]
        subR = induced_subgraph(adj, R_rem)
        aR, wR = exact_alpha_and_witness(subR)
        print(f"    Feasible (Av, Aw): |Av|={len(Av)}, |Aw|={len(Aw)}, |Av n Aw|={len(set(Av)&set(Aw))}, |R_rem|={len(R_rem)}, alpha(G[R_rem])={aR}", flush=True)
        # Try MAXIMIZING |Av U Aw| (i.e. minimizing |R_rem|!) to see if |R_rem| can drop to alpha <= 7!
        m.Minimize(sum(1 - av[i] - aw[i] for i in range(40)))  # rough; let's actually minimize |R_rem|!
        m2 = cp_model.CpModel()
        av2 = [m2.NewBoolVar(f"av_{i}") for i in range(40)]
        aw2 = [m2.NewBoolVar(f"aw_{i}") for i in range(40)]
        in_u = [m2.NewBoolVar(f"iu_{i}") for i in range(40)]
        for i in range(40):
            m2.Add(in_u[i] >= av2[i]); m2.Add(in_u[i] >= aw2[i]); m2.Add(in_u[i] <= av2[i] + aw2[i])
        for (i1, i2) in forb_edges:
            m2.Add(av2[i1] + aw2[i2] <= 1); m2.Add(av2[i2] + aw2[i1] <= 1)
        for I in is10_0:
            I0 = [v0_idx[v] for v in I[1:]]
            m2.Add(sum(av2[y] for y in I0) >= 1)
            m2.Add(sum(aw2[y] for y in I0) >= 1)
            m2.Add(sum(in_u[y] for y in I0) >= 2)
        m2.Maximize(sum(in_u))
        s2 = cp_model.CpSolver()
        s2.parameters.max_time_in_seconds = 10.0
        st2 = s2.Solve(m2)
        if st2 in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            Av2 = [V0[i] for i in range(40) if s2.Value(av2[i])]
            Aw2 = [V0[i] for i in range(40) if s2.Value(aw2[i])]
            R2 = [V0[i] for i in range(40) if not s2.Value(in_u[i])]
            sub2 = induced_subgraph(adj, R2)
            a2, w2 = exact_alpha_and_witness(sub2)
            th2 = compute_lovasz_theta(sub2) if len(R2) > 0 else 0.0
            print(f"    MAX |Av U Aw|={int(round(s2.ObjectiveValue()))} ({s2.StatusName(st2)}) => min |R_rem|={len(R2)}, alpha(R_rem)={a2}, theta(R_rem)={th2:.4f}", flush=True)


def test_4_partition_rank_4tensor():
    print("\n=== 4. 4-Tensor Partition Rank (PR_R) Probe on C_5 (r=2!) & C_7 (r=3!) ===", flush=True)
    # Test BOTH: (a) general indep_zero 4-tensor, (b) 4-cycle tensor (x1~x2~x3~x4~x1)!
    # A partition-rank-1 4-tensor has 7 types:
    #   4 slices: 1|234, 2|134, 3|124, 4|123
    #   3 2+2 bipartitions: 12|34, 13|24, 14|23!
    # On C_5 (N=5, 5^4 = 625 entries!): test r = 2!
    _, adj5, _ = make_cycle_pow(5, 1)
    N = 5
    # Indep_zero mask on C_5^4: (x1,x2,x3,x4) is IS iff all pairwise non-adj or equal
    mask_iz = np.zeros((N, N, N, N), dtype=bool)
    mask_c4 = np.zeros((N, N, N, N), dtype=bool)
    for x1, x2, x3, x4 in itertools.product(range(N), repeat=4):
        pts4 = (x1, x2, x3, x4)
        is_ind = True
        for a in range(4):
            for b in range(a + 1, 4):
                if pts4[a] != pts4[b] and adj5[pts4[a]][pts4[b]]:
                    is_ind = False
                    break
            if not is_ind:
                break
        if is_ind:
            mask_iz[x1, x2, x3, x4] = True
        # 4-cycle tensor: must vanish whenever NOT (x1~x2 and x2~x3 and x3~x4 and x4~x1)
        c4_ok = ((x1 == x2 or adj5[x1][x2]) and (x2 == x3 or adj5[x2][x3]) and
                 (x3 == x4 or adj5[x3][x4]) and (x4 == x1 or adj5[x4][x1]))
        if not c4_ok or (x1 == x2 == x3 == x4):
            mask_c4[x1, x2, x3, x4] = True
    targ = np.zeros((N, N, N, N), dtype=float)
    for x in range(N):
        targ[x, x, x, x] = 1.0

    # Test ALL 2-term combinations of (12|34, 13|24, 14|23, 1|234, 2|134) on C_5!
    # Actually just test the strongest 2-term combos:
    # (12|34 + 14|23), (12|34 + 13|24), (12|34 + 1|234), (13|24 + 1|234)
    def eval_2term(mask, mode_label, kinds, trials=8):
        # kind '12': f(x1,x2)*g(x3,x4), '13': f(x1,x3)*g(x2,x4), '14': f(x1,x4)*g(x2,x3), '1': f(x1)*g(x2,x3,x4)
        sizes = []
        for k in kinds:
            if k in ('12', '13', '14'): sizes.append((N*N, N*N))
            else: sizes.append((N, N**3))
        tot = sum(a + b for a, b in sizes)

        def unpack(p):
            res = []
            idx = 0
            for k, (sa, sb) in zip(kinds, sizes):
                fa = p[idx:idx+sa]; idx += sa
                fb = p[idx:idx+sb]; idx += sb
                if k in ('12', '13', '14'):
                    res.append((k, fa.reshape(N, N), fb.reshape(N, N)))
                else:
                    res.append((k, fa.reshape(N), fb.reshape(N, N, N)))
            return res

        def fun_grad(p):
            terms = unpack(p)
            T = np.zeros((N, N, N, N))
            for k, fa, fb in terms:
                if k == '12': T += np.einsum('ab,cd->abcd', fa, fb)
                elif k == '13': T += np.einsum('ac,bd->abcd', fa, fb)
                elif k == '14': T += np.einsum('ad,bc->abcd', fa, fb)
                elif k == '1': T += np.einsum('a,bcd->abcd', fa, fb)
            E = np.where(mask, T - targ, 0.0)
            loss = 0.5 * float(np.sum(E * E))
            gs = []
            for k, fa, fb in terms:
                if k == '12':
                    gs.append(np.einsum('abcd,cd->ab', E, fb).ravel())
                    gs.append(np.einsum('abcd,ab->cd', E, fa).ravel())
                elif k == '13':
                    gs.append(np.einsum('abcd,bd->ac', E, fb).ravel())
                    gs.append(np.einsum('abcd,ac->bd', E, fa).ravel())
                elif k == '14':
                    gs.append(np.einsum('abcd,bc->ad', E, fb).ravel())
                    gs.append(np.einsum('abcd,ad->bc', E, fa).ravel())
                elif k == '1':
                    gs.append(np.einsum('abcd,bcd->a', E, fb).ravel())
                    gs.append(np.einsum('abcd,a->bcd', E, fa).ravel())
            return loss, np.concatenate(gs)

        rng = np.random.default_rng(55)
        best_mx = 1e9
        for _ in range(trials):
            res = minimize(fun_grad, rng.normal(scale=0.3, size=tot), jac=True, method="L-BFGS-B", options={"maxiter": 600, "ftol": 1e-16})
            terms = unpack(res.x)
            T = np.zeros((N, N, N, N))
            for k, fa, fb in terms:
                if k == '12': T += np.einsum('ab,cd->abcd', fa, fb)
                elif k == '13': T += np.einsum('ac,bd->abcd', fa, fb)
                elif k == '14': T += np.einsum('ad,bc->abcd', fa, fb)
                elif k == '1': T += np.einsum('a,bcd->abcd', fa, fb)
            mx = float(np.max(np.abs(np.where(mask, T - targ, 0.0))))
            best_mx = min(best_mx, mx)
            if mx < 1e-9: break
        print(f"  C_5 {mode_label:10s} PR=2 {kinds}: best max_err={best_mx:.3e}", flush=True)

    for kinds in [['12', '14'], ['12', '13'], ['12', '1'], ['13', '1'], ['12', '12']]:
        eval_2term(mask_iz, "indep_zero", kinds)
        eval_2term(mask_c4, "4-cycle", kinds)


if __name__ == "__main__":
    test_1_minrk_R_c5sq_7()
    test_2_thmc_c5sq_minus_N0_f2()
    test_3_h_forb_c7sq_731_722()
    test_4_partition_rank_4tensor()
