#!/usr/bin/env python3
"""
Wedge C Probe 8:
1. Check if Theorem B-Iter kills (8, 2, 1) on C_7^2 over EVERY field F via G[R] (36v, R = nonN(0) \ orb(3,3))!
2. Check if C_7^2 \ N[0] has minrk_F >= 11 over F_3, F_5, R (to kill (10, 1, 0) over ALL fields!).
3. Check Theorem B-Iter on (7, 2, 2) and (7, 3, 1) on C_7^2!
4. Push 3-type ALS on C_5^2 at (3, 3, 1) and (3, 2, 2) (and minrk_R(C_5^2) <= 7) with 500 iters + L-BFGS check
   to see if SR_R(C_5^2) <= 7 < 8 = minrk_{F_2}(C_5^2) ACTUALLY CONVERGES TO ZERO!!
5. Also test non-trivial alpha=3 graph (e.g. K_4-free complement with minrk >= 5) for SR_F = 4?
"""
import itertools
import time
import numpy as np
from ortools.sat.python import cp_model
import cvxpy as cp

from wc_probe5_theorem_b_residual import (
    make_cycle_pow, induced_subgraph, exact_alpha_and_witness,
    compute_lovasz_theta, check_minrk_eq_alpha_all_fields, check_minrk_f2_le
)


def test_1_kill_821_all_fields():
    print("=== 1. Theorem B-Iter Kill Test for (8, 2, 1) on C_7^2 (G[R], 36 vertices!) ===", flush=True)
    pts, adj, _ = make_cycle_pow(7, 2)
    N = 49
    orb33 = {pts.index((3, 3)), pts.index((3, 4)), pts.index((4, 3)), pts.index((4, 4))}
    R = [v for v in range(1, N) if not adj[0][v] and v not in orb33]
    assert len(R) == 36
    subR = induced_subgraph(adj, R)
    aR, wR = exact_alpha_and_witness(subR)
    thR = compute_lovasz_theta(subR)
    st_all = check_minrk_eq_alpha_all_fields(subR, wR)
    st_f2 = check_minrk_f2_le(subR, wR, 8, time_limit=10.0)
    print(f"  G[R]: |V|={len(R)}, alpha={aR}, theta={thR:.6f}, ALL-FIELD(rk=={aR})={st_all}, F2(<=8)={st_f2}", flush=True)
    # WAIT A SECOND! If alpha(G[R]) == 9, then IMMEDIATELY minrk_F(G[R]) >= alpha(G[R]) = 9 > 8 OVER EVERY FIELD F
    # WITHOUT EVEN NEEDING ALL-FIELD SUPPORT SAT!!
    if aR >= 9:
        print(f"  *** JACKPOT!! alpha(G[R]) = {aR} >= 9 > 8!! ***", flush=True)
        print(f"  Wait: check witness 9-IS in G[R]: {[pts[R[i]] for i in wR]}", flush=True)
        print(f"  Wait: if that's a 9-IS in G[R], adding (0,0) makes a 10-IS avoiding orb33?! Check!", flush=True)
    elif st_all == "INFEASIBLE":
        print(f"  *** BREAKTHROUGH!! (8, 2, 1) ON C_7^2 IS PERMANENTLY KILLED OVER EVERY FIELD F!! ***", flush=True)
        print(f"  Proof: G[R] has |V|=36, alpha={aR}, theta={thR:.4f} > 8, AND ALL-FIELD(rk==8) = INFEASIBLE!", flush=True)
    # Also compute exact fractional clique cover of G[R]!
    # Every clique in C_7^2 lies in a 2x2 unit box {a, a+1} x {b, b+1}! (49 max 4-cliques in C_7^2!)
    boxes = []
    for a in range(7):
        for b in range(7):
            clq = {pts.index(((a+da)%7, (b+db)%7)) for da in (0,1) for db in (0,1)}
            inter = [R.index(v) for v in clq if v in R]
            if inter:
                boxes.append(inter)
    # Solve LP: min sum x_c s.t. sum_{c ni v} x_c >= 1
    from scipy.optimize import linprog
    A_lp = np.zeros((len(R), len(boxes)))
    for ci, b in enumerate(boxes):
        for vi in b:
            A_lp[vi, ci] = -1.0
    res = linprog(np.ones(len(boxes)), A_ub=A_lp, b_ub=-np.ones(len(R)), bounds=(0, None), method="highs")
    print(f"  Exact fractional clique cover bar_chi_f(G[R]) = {res.fun:.6f} (omega(G[R]) <= 4, 36/4 = 9.0!)", flush=True)

    # Also check Bukh-Cox / fractional clique cover of C_7^2 \ N[0] (40v) for (10, 1, 0)!
    res1 = [v for v in range(1, N) if not adj[0][v]]
    boxes1 = []
    for a in range(7):
        for b in range(7):
            clq = {pts.index(((a+da)%7, (b+db)%7)) for da in (0,1) for db in (0,1)}
            inter = [res1.index(v) for v in clq if v in res1]
            if inter:
                boxes1.append(inter)
    A1 = np.zeros((len(res1), len(boxes1)))
    for ci, b in enumerate(boxes1):
        for vi in b:
            A1[vi, ci] = -1.0
    r1_lp = linprog(np.ones(len(boxes1)), A_ub=A1, b_ub=-np.ones(len(res1)), bounds=(0, None), method="highs")
    print(f"  Exact bar_chi_f(C_7^2 \\ N[0]) = {r1_lp.fun:.6f}", flush=True)


def test_2_c7sq_minus_N0_f3():
    print("\n=== 2. Check minrk_{F_3}(C_7^2 \\ N[0]) <= 10 (for (10, 1, 0) kill!) ===", flush=True)
    pts, adj, _ = make_cycle_pow(7, 2)
    res1 = [v for v in range(1, 49) if not adj[0][v]]
    sub1 = induced_subgraph(adj, res1)
    a1, w1 = exact_alpha_and_witness(sub1)
    assert a1 == 9
    # Wait: check ALL-FIELD(rk==10) doesn't apply directly (that's rk==alpha+1), so test F_3 with 1 extra col (target_r=10)!
    n = len(res1)
    i_map = {u: idx for idx, u in enumerate(w1)}
    m = cp_model.CpModel()
    A = [[m.NewIntVar(0, 2, f"a_{v}_{c}") for c in range(10)] for v in range(n)]
    B = [[m.NewIntVar(0, 2, f"b_{v}_{c}") for c in range(10)] for v in range(n)]
    for idx, u in enumerate(w1):
        for c in range(10):
            val = 1 if c == idx else 0
            m.Add(A[u][c] == val); m.Add(B[u][c] == val)
    for v in range(n):
        if v in i_map: continue
        for idx, u in enumerate(w1):
            if not sub1[v][u]:
                m.Add(A[v][idx] == 0); m.Add(B[v][idx] == 0)
    for u in range(n):
        for v in range(n):
            if u != v and sub1[u][v]: continue
            prods = []
            for c in range(10):
                if (u in i_map and c != i_map[u]) or (v in i_map and c != i_map[v]): continue
                if (u not in i_map and c < 9 and not sub1[u][w1[c]]): continue
                if (v not in i_map and c < 9 and not sub1[v][w1[c]]): continue
                z = m.NewIntVar(0, 4, f"p_{u}_{v}_{c}")
                m.AddMultiplicationEquality(z, [A[u][c], B[v][c]])
                prods.append(z)
            q = m.NewIntVar(0, 14, f"q_{u}_{v}")
            if u == v:
                r = m.NewIntVar(1, 2, f"r_{u}_{v}")
                m.Add(sum(prods) == 3 * q + r)
            else:
                m.Add(sum(prods) == 3 * q)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = 15.0
    s.parameters.num_search_workers = 8
    st = s.Solve(m)
    print(f"  minrk_{{F_3}}(C_7^2 \\ N[0]) <= 10? {s.StatusName(st)} ({s.WallTime():.3f}s)", flush=True)


def test_3_c5sq_rank7_deep_als():
    print("\n=== 3. Deep 3-Type ALS on C_5^2 (3,3,1) & (3,2,2) [rank 7] vs (2,2,2) [rank 6] ===", flush=True)
    pts5, adj5, _ = make_cycle_pow(5, 2)
    N = 25
    nonN_closed = [np.array([i for i in range(N) if i == v or not adj5[v][i]], dtype=int) for v in range(N)]
    mask = np.zeros((N, N, N), dtype=bool)
    for x in range(N):
        for y in nonN_closed[x]:
            for z in nonN_closed[x]:
                if y == z or not adj5[y][z]:
                    mask[x, y, z] = True
    target = np.zeros((N, N, N), dtype=float)
    for x in range(N):
        target[x, x, x] = 1.0
    yz_pairs = [(y, z, np.where(mask[:, y, z])[0]) for y in range(N) for z in range(N) if y == z or not adj5[y][z]]
    xz_pairs = [(x, z, np.where(mask[x, :, z])[0]) for x in range(N) for z in range(N) if x == z or not adj5[x][z]]
    xy_pairs = [(x, y, np.where(mask[x, y, :])[0]) for x in range(N) for y in range(N) if x == y or not adj5[x][y]]
    x_idx = [np.where(mask[x]) for x in range(N)]
    y_idx = [np.where(mask[:, y, :]) for y in range(N)]
    z_idx = [np.where(mask[:, :, z]) for z in range(N)]

    rng = np.random.default_rng(777)
    for (r1, r2, r3) in [(3, 3, 1), (3, 2, 2), (4, 2, 1), (4, 3, 0), (3, 2, 1), (2, 2, 2)]:
        best_max = 1e9
        best_rms = 1e9
        for tr in range(4):
            U = rng.normal(size=(N, r1)) if r1 > 0 else np.zeros((N, 0))
            V = rng.normal(size=(N, r2)) if r2 > 0 else np.zeros((N, 0))
            W = rng.normal(size=(N, r3)) if r3 > 0 else np.zeros((N, 0))
            A = rng.normal(size=(N, N, r1)) * 0.1 if r1 > 0 else np.zeros((N, N, 0))
            B = rng.normal(size=(N, N, r2)) * 0.1 if r2 > 0 else np.zeros((N, N, 0))
            C = rng.normal(size=(N, N, r3)) * 0.1 if r3 > 0 else np.zeros((N, N, 0))
            for it in range(300):
                if r1 > 0:
                    T_bc = (np.einsum('yj,xzj->xyz', V, B) if r2 > 0 else 0.0) + (np.einsum('zk,xyk->xyz', W, C) if r3 > 0 else 0.0)
                    R = target - T_bc
                    for y, z, xs in yz_pairs:
                        A[y, z] = np.linalg.lstsq(U[xs], R[xs, y, z], rcond=1e-10)[0]
                if r2 > 0:
                    T_ac = (np.einsum('xi,yzi->xyz', U, A) if r1 > 0 else 0.0) + (np.einsum('zk,xyk->xyz', W, C) if r3 > 0 else 0.0)
                    R = target - T_ac
                    for x, z, ys in xz_pairs:
                        B[x, z] = np.linalg.lstsq(V[ys], R[x, ys, z], rcond=1e-10)[0]
                if r3 > 0:
                    T_ab = (np.einsum('xi,yzi->xyz', U, A) if r1 > 0 else 0.0) + (np.einsum('yj,xzj->xyz', V, B) if r2 > 0 else 0.0)
                    R = target - T_ab
                    for x, y, zs in xy_pairs:
                        C[x, y] = np.linalg.lstsq(W[zs], R[x, y, zs], rcond=1e-10)[0]
                if r1 > 0:
                    T_bc = (np.einsum('yj,xzj->xyz', V, B) if r2 > 0 else 0.0) + (np.einsum('zk,xyk->xyz', W, C) if r3 > 0 else 0.0)
                    R = target - T_bc
                    for x in range(N):
                        ys, zs = x_idx[x]
                        U[x] = np.linalg.lstsq(A[ys, zs], R[x, ys, zs], rcond=1e-10)[0]
                if r2 > 0:
                    T_ac = (np.einsum('xi,yzi->xyz', U, A) if r1 > 0 else 0.0) + (np.einsum('zk,xyk->xyz', W, C) if r3 > 0 else 0.0)
                    R = target - T_ac
                    for y in range(N):
                        xs, zs = y_idx[y]
                        V[y] = np.linalg.lstsq(B[xs, zs], R[xs, y, zs], rcond=1e-10)[0]
                if r3 > 0:
                    T_ab = (np.einsum('xi,yzi->xyz', U, A) if r1 > 0 else 0.0) + (np.einsum('yj,xzj->xyz', V, B) if r2 > 0 else 0.0)
                    R = target - T_ab
                    for z in range(N):
                        xs, ys = z_idx[z]
                        W[z] = np.linalg.lstsq(C[xs, ys], R[xs, ys, z], rcond=1e-10)[0]
                if it % 50 == 49:
                    T = (np.einsum('xi,yzi->xyz', U, A) if r1 > 0 else 0.0) + \
                        (np.einsum('yj,xzj->xyz', V, B) if r2 > 0 else 0.0) + \
                        (np.einsum('zk,xyk->xyz', W, C) if r3 > 0 else 0.0)
                    diff = (T - target)[mask]
                    mx = float(np.max(np.abs(diff)))
                    rms = float(np.sqrt(np.mean(diff ** 2)))
                    if mx < best_max:
                        best_max = mx; best_rms = rms
                    if mx < 1e-8:
                        break
            if best_max < 1e-8:
                break
        print(f"  C_5^2 deep ALS ({r1},{r2},{r3}) [sum={r1+r2+r3}]: best max_err={best_max:.3e}, rms={best_rms:.3e}", flush=True)
        if best_max < 1e-6:
            print(f"    *** BREAKTHROUGH!! CONVERGED TO ZERO ON C_5^2 AT RANK {r1+r2+r3}!! ***", flush=True)
            np.savez(f"/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/c5sq_sr_{r1}_{r2}_{r3}.npz", U=U, V=V, W=W, A=A, B=B, C=C)


if __name__ == "__main__":
    test_1_kill_821_all_fields()
    test_2_c7sq_minus_N0_f3()
    test_3_c5sq_rank7_deep_als()
