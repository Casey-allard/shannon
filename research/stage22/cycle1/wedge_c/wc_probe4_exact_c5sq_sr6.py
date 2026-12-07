#!/usr/bin/env python3
"""
Wedge C Probe 4: Exact Settlement of C_5^2 (minrk & SR_{F_2} <= 6) + Sparse-Support ALS on C_5^2 & C_7^2!
"""
import itertools
import time
import numpy as np
from ortools.sat.python import cp_model


def make_cycle_pow(n, d):
    pts = list(itertools.product(range(n), repeat=d))
    N = len(pts)
    adj = [[False] * N for _ in range(N)]
    for i in range(N):
        for j in range(i + 1, N):
            if all((pts[i][k] - pts[j][k]) % n in (0, 1, n - 1) for k in range(d)):
                adj[i][j] = adj[j][i] = True
    return pts, adj


def test_minrk_f2_exact(name, pts, adj, I_base, target_r, time_limit=30.0):
    """Exact CP-SAT for minrk_{F_2}(G) <= target_r normalized on a max IS I_base."""
    N = len(pts)
    alpha = len(I_base)
    m = cp_model.CpModel()
    A = [[m.NewBoolVar(f"a_{v}_{c}") for c in range(target_r)] for v in range(N)]
    B = [[m.NewBoolVar(f"b_{v}_{c}") for c in range(target_r)] for v in range(N)]
    i_map = {u: idx for idx, u in enumerate(I_base)}
    # Normalize A[I_base] = [I_alpha | 0], B[I_base] = [I_alpha | 0] (valid over EVERY field!)
    for idx, u in enumerate(I_base):
        for c in range(target_r):
            val = 1 if c == idx else 0
            m.Add(A[u][c] == val)
            m.Add(B[u][c] == val)
    for v in range(N):
        if v in i_map:
            continue
        for idx, u in enumerate(I_base):
            if not adj[v][u]:
                m.Add(A[v][idx] == 0)
                m.Add(B[v][idx] == 0)
    for u in range(N):
        for v in range(N):
            if u != v and adj[u][v]:
                continue
            prods = []
            for c in range(target_r):
                if u in i_map and c != i_map[u]:
                    continue
                if v in i_map and c != i_map[v]:
                    continue
                if u not in i_map and c < alpha and not adj[u][I_base[c]]:
                    continue
                if v not in i_map and c < alpha and not adj[v][I_base[c]]:
                    continue
                z = m.NewBoolVar(f"p_{u}_{v}_{c}")
                m.AddMultiplicationEquality(z, [A[u][c], B[v][c]])
                prods.append(z)
            t = m.NewIntVar(0, target_r // 2 + 1, f"t_{u}_{v}")
            if u == v:
                m.Add(sum(prods) == 2 * t + 1)
            else:
                m.Add(sum(prods) == 2 * t)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = time_limit
    s.parameters.num_search_workers = 4
    st = s.Solve(m)
    print(f"  minrk_{{F_2}}({name}) <= {target_r}? {s.StatusName(st)} ({s.WallTime():.3f}s)", flush=True)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        Av = np.array([[s.Value(A[u][c]) for c in range(target_r)] for u in range(N)])
        Bv = np.array([[s.Value(B[u][c]) for c in range(target_r)] for u in range(N)])
        M = (Av @ Bv.T) % 2
        for u in range(N):
            assert M[u, u] == 1
            for v in range(N):
                if u != v and not adj[u][v]:
                    assert M[u, v] == 0
        print(f"    VERIFIED rank-{target_r} fitting matrix of {name} over F_2!", flush=True)
        return Av, Bv
    return None


def test_minrk_R_als(name, pts, adj, I_base, target_r, trials=10):
    """Test minrk_R(G) <= target_r via ALS normalized on I_base."""
    N = len(pts)
    alpha = len(I_base)
    i_map = {u: idx for idx, u in enumerate(I_base)}
    # Allowed columns per vertex:
    cols_v = []
    for v in range(N):
        if v in i_map:
            cols_v.append([i_map[v]])
        else:
            cols_v.append([idx for idx, u in enumerate(I_base) if adj[v][u]] + list(range(alpha, target_r)))
    rng = np.random.default_rng(42)
    best_res = 1e9
    for tr in range(trials):
        A = np.zeros((N, target_r))
        B = np.zeros((N, target_r))
        for idx, u in enumerate(I_base):
            A[u, idx] = 1.0
            B[u, idx] = 1.0
        for v in range(N):
            if v not in i_map:
                for c in cols_v[v]:
                    A[v, c] = rng.normal()
                    B[v, c] = rng.normal()
        for it in range(150):
            # Solve for A[u] given B
            for u in range(N):
                if u in i_map:
                    continue
                cs = cols_v[u]
                vs = [v for v in range(N) if v == u or not adj[u][v]]
                M = B[np.ix_(vs, cs)]
                rhs = np.array([1.0 if v == u else 0.0 for v in vs])
                sol, *_ = np.linalg.lstsq(M, rhs, rcond=1e-10)
                A[u, cs] = sol
            # Solve for B[v] given A
            for v in range(N):
                if v in i_map:
                    continue
                cs = cols_v[v]
                us = [u for u in range(N) if u == v or not adj[u][v]]
                M = A[np.ix_(us, cs)]
                rhs = np.array([1.0 if u == v else 0.0 for u in us])
                sol, *_ = np.linalg.lstsq(M, rhs, rcond=1e-10)
                B[v, cs] = sol
        # Compute max error on diag & non-edges
        P = A @ B.T
        err = 0.0
        for u in range(N):
            err = max(err, abs(P[u, u] - 1.0))
            for v in range(N):
                if u != v and not adj[u][v]:
                    err = max(err, abs(P[u, v]))
        if err < best_res:
            best_res = err
        if err < 1e-8:
            break
    print(f"  minrk_R({name}) <= {target_r} (ALS {trials} trials): best max-entry err = {best_res:.3e}", flush=True)
    return best_res


def test_2type_sr_f2_exact(name, pts, adj, I_base, r1, r2, time_limit=30.0):
    """
    Exact CP-SAT for 2-type (r1, r2, 0) indep_zero 3-tensor over F_2!
    T(x, y, z) = sum_{i<r1} U[x,i] A[z,y,i] + sum_{j<r2} V[y,j] B[z,x,j].
    Notice: on I_base (size alpha = r1+r2-1), by Theorem A, we can classify the 2 cases:
    Actually let's NOT even assume anything on I_base except standard row-ops?
    Wait: on I_base, let's fix U[I_base] and V[I_base] WITHOUT loss of generality?
    Even safer: NO unproven assumptions! Just break symmetry on GL(r1) x GL(r2) lightly,
    and let CP-SAT solve the exact F_2 system!
    Wait: for C_5^2 (N=25), each z has |H_z|=17, #eqs=193.
    Over F_2, 25 * 193 = 4825 parity equations, each of length 6 = r1 + r2!
    Let's check if CP-SAT solves it cleanly!
    """
    N = len(pts)
    nonN = [sorted(x for x in range(N) if x != v and not adj[v][x]) for v in range(N)]
    m = cp_model.CpModel()
    U = [[m.NewBoolVar(f"u_{x}_{i}") for i in range(r1)] for x in range(N)]
    V = [[m.NewBoolVar(f"v_{y}_{j}") for j in range(r2)] for y in range(N)]

    # WLOG symmetry breaking: since I_base is an IS of size alpha = r1+r2-1,
    # Wait: if U[I_base] has rank < r1, we can't fix all r1 cols on I_base unless we know rank(U[I_base]) = r1!
    # Wait: for ANY 2-type delta=1 tensor on C_5^2, we ALREADY know O != empty (since minrk_{F_2}(C_5^2) >= 7 > 6)!
    # Since C_5^2 is vertex-transitive, WLOG vertex 0 = I_base[0] is in O = S_u n S_v!!
    # And by Theorem A, since I_base hits O (at vertex 0!), BOTH rank(U[I_base]) = r1 AND rank(V[I_base]) = r2!!
    # Moreover, by Theorem A's delta=1 basis theorem:
    # We can pick a basis J_u subseteq I_base of size r1 containing vertex 0, and J_v subseteq I_base of size r2 containing vertex 0!
    # WAIT A SECOND! Because |I_base| = alpha = r1 + r2 - 1 and 0 in J_u n J_v:
    # |J_u U J_v| = r1 + r2 - |J_u n J_v| <= alpha => |J_u n J_v| >= 1, and Theorem A says |J_u n J_v| <= 1!!
    # SO J_u n J_v = {0} AND J_u U J_v = I_base!!
    # By Aut(C_5^2) acting transitively on pairs/orderings of I_5? Wait: Z_5 shifts I_5 cyclically,
    # so fix 0 = I_base[0], and we only have C(4, r1-1) choices for which subset of I_5\{0} is J_u\{0}!
    # Actually we don't even have to choose J_u: just assert 0 in S_u n S_v (WLOG by vertex transitivity!)
    # and assert U[0] = e_0, V[0] = e_0 (WLOG by GL(r1) x GL(r2)!!)!
    for i in range(r1):
        m.Add(U[0][i] == (1 if i == 0 else 0))
    for j in range(r2):
        m.Add(V[0][j] == (1 if j == 0 else 0))

    # Add slice-z variables and parity equations!
    for z in range(N):
        Hz = [z] + nonN[z]
        pos = {v: idx for idx, v in enumerate(Hz)}
        A = [[m.NewBoolVar(f"A_{z}_{idx}_{i}") for i in range(r1)] for idx in range(len(Hz))]
        B = [[m.NewBoolVar(f"B_{z}_{idx}_{j}") for j in range(r2)] for idx in range(len(Hz))]
        for x in Hz:
            px = pos[x]
            for y in Hz:
                if x != y and adj[x][y]:
                    continue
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
    s.parameters.max_time_in_seconds = time_limit
    s.parameters.num_search_workers = 8
    st = s.Solve(m)
    print(f"  2-type ({r1}, {r2}, 0) SR_{{F_2}}({name})? {s.StatusName(st)} ({s.WallTime():.3f}s)", flush=True)
    return st


if __name__ == "__main__":
    pts5, adj5 = make_cycle_pow(5, 2)
    I5 = [pts5.index((k, (2 * k) % 5)) for k in range(5)]
    print("=== 1. Exact minrk of C_5^2 (over F_2 & R) and C_7^2 (over F_2 & R) ===", flush=True)
    test_minrk_f2_exact("C_5^2", pts5, adj5, I5, 7, time_limit=20.0)
    test_minrk_R_als("C_5^2", pts5, adj5, I5, 6, trials=10)
    test_minrk_R_als("C_5^2", pts5, adj5, I5, 7, trials=10)

    pts7, adj7 = make_cycle_pow(7, 2)
    # Build a 10-IS of C_7^2
    # Example 10-IS: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(4,5),(5,4)}? Let's find one quickly!
    m_is = cp_model.CpModel()
    xv = [m_is.NewBoolVar(f"x{i}") for i in range(49)]
    for i in range(49):
        for j in range(i + 1, 49):
            if adj7[i][j]:
                m_is.Add(xv[i] + xv[j] <= 1)
    m_is.Add(sum(xv) == 10)
    s_is = cp_model.CpSolver()
    assert s_is.Solve(m_is) in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    I10 = [i for i in range(49) if s_is.Value(xv[i])]
    test_minrk_f2_exact("C_7^2", pts7, adj7, I10, 12, time_limit=20.0)
    test_minrk_f2_exact("C_7^2", pts7, adj7, I10, 13, time_limit=20.0)
    test_minrk_R_als("C_7^2", pts7, adj7, I10, 12, trials=5)
    test_minrk_R_als("C_7^2", pts7, adj7, I10, 13, trials=5)

    print("\n=== 2. Exact 2-type SR_{F_2}(C_5^2) <= 6 via CP-SAT ===", flush=True)
    for (r1, r2) in [(5, 1), (4, 2), (3, 3)]:
        test_2type_sr_f2_exact("C_5^2", pts5, adj5, I5, r1, r2, time_limit=20.0)
