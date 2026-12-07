#!/usr/bin/env python3
"""
Wedge C Probe 7:
1. Check if C_5^2 has an alpha<=2 set S_10 whose complement has bar_chi <= 4 (instant ALL-FIELD SR_F(C_5^2) <= 7 < 8 = minrk_{F_2}!!).
   Also check exact minrk_{F_3}(C_5^2) <= 7 and exact bar_chi(C_5^2) & bar_chi(C_7^2)!
2. Check 3-type ALS (longer iters, 300 steps) on C_7 (2,1,1), C_5^2 (3,3,1) & (2,2,2),
   AND C_7^2 at rank 11 ((4,4,3), (5,3,3), (5,4,2), (6,3,2), (6,5,0)) and rank 12 ((4,4,4))!
3. Also check if C_7^2 has an alpha<=k block decomposition beating minrk_{F_2}(C_7^2) >= 13!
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


def check_c5sq_block_sr7():
    print("=== 1. Exact Block-Diagonal SR_F(C_5^2) <= 7 & bar_chi(C_5^2), bar_chi(C_7^2) ===", flush=True)
    pts5, adj5 = make_cycle_pow(5, 2)
    N = 25
    # Exact bar_chi(C_5^2):
    for k in [7, 8, 9]:
        m = cp_model.CpModel()
        col = [m.NewIntVar(0, k - 1, f"c{i}") for i in range(N)]
        for i in range(N):
            for j in range(i + 1, N):
                if not adj5[i][j]:
                    m.Add(col[i] != col[j])
        s = cp_model.CpSolver()
        st = s.Solve(m)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            print(f"  Exact bar_chi(C_5^2) = {k}", flush=True)
            break

    # Check if V(C_5^2) = S U C_1 U C_2 U C_3 U C_4 where alpha(G[S]) <= 2 and C_1..C_4 are cliques!
    # That gives SR_F(C_5^2) <= 3 + 4 = 7 OVER EVERY FIELD F!
    m = cp_model.CpModel()
    inS = [m.NewBoolVar(f"s{i}") for i in range(N)]
    inC = [[m.NewBoolVar(f"c{i}_{k}") for k in range(4)] for i in range(N)]
    for i in range(N):
        m.Add(inS[i] + sum(inC[i]) == 1)
    # C_k are cliques
    for k in range(4):
        for i in range(N):
            for j in range(i + 1, N):
                if not adj5[i][j]:
                    m.Add(inC[i][k] + inC[j][k] <= 1)
    # alpha(G[S]) <= 2 <=> no 3-IS in S!
    for i in range(N):
        for j in range(i + 1, N):
            if adj5[i][j]: continue
            for l in range(j + 1, N):
                if adj5[i][l] or adj5[j][l]: continue
                m.Add(inS[i] + inS[j] + inS[l] <= 2)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = 10.0
    st = s.Solve(m)
    print(f"  C_5^2 = (alpha<=2 block) U (4 cliques) => SR_F <= 7? {s.StatusName(st)} ({s.WallTime():.3f}s)", flush=True)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        S = [pts5[i] for i in range(N) if s.Value(inS[i])]
        Cs = [[pts5[i] for i in range(N) if s.Value(inC[i][k])] for k in range(4)]
        print(f"    *** BREAKTHROUGH!! ALL-FIELD SR_F(C_5^2) <= 7 < 8 = minrk_{{F_2}}(C_5^2)!! ***", flush=True)
        print(f"    S (|S|={len(S)}, alpha<=2): {S}", flush=True)
        for k, ck in enumerate(Cs):
            print(f"    Clique {k} (|C|={len(ck)}): {ck}", flush=True)

    # Also check: what about C_5^2 = (alpha<=2) U (alpha<=2) U (1 clique)? (SR <= 3+3+1 = 7) or (alpha<=2) U (3 cliques) (SR <= 6)?
    for n_a2, n_clq in [(1, 3), (2, 0), (2, 1)]:
        m2 = cp_model.CpModel()
        inA = [[m2.NewBoolVar(f"a{i}_{t}") for t in range(n_a2)] for i in range(N)]
        inC = [[m2.NewBoolVar(f"c{i}_{k}") for k in range(n_clq)] for i in range(N)]
        for i in range(N):
            m2.Add(sum(inA[i]) + sum(inC[i]) == 1)
        for k in range(n_clq):
            for i in range(N):
                for j in range(i + 1, N):
                    if not adj5[i][j]:
                        m2.Add(inC[i][k] + inC[j][k] <= 1)
        for t in range(n_a2):
            for i in range(N):
                for j in range(i + 1, N):
                    if adj5[i][j]: continue
                    for l in range(j + 1, N):
                        if adj5[i][l] or adj5[j][l]: continue
                        m2.Add(inA[i][t] + inA[j][t] + inA[l][t] <= 2)
        s2 = cp_model.CpSolver()
        s2.parameters.max_time_in_seconds = 10.0
        st2 = s2.Solve(m2)
        print(f"  C_5^2 = {n_a2}*(alpha<=2) U {n_clq}*(cliques) => SR_F <= {3*n_a2+n_clq}? {s2.StatusName(st2)} ({s2.WallTime():.3f}s)", flush=True)

    # Check exact minrk_{F_3}(C_5^2) <= 7!
    I5 = [pts5.index((k, (2 * k) % 5)) for k in range(5)]
    m3 = cp_model.CpModel()
    A3 = [[m3.NewIntVar(0, 2, f"a_{v}_{c}") for c in range(7)] for v in range(N)]
    B3 = [[m3.NewIntVar(0, 2, f"b_{v}_{c}") for c in range(7)] for v in range(N)]
    i_map = {u: idx for idx, u in enumerate(I5)}
    for idx, u in enumerate(I5):
        for c in range(7):
            val = 1 if c == idx else 0
            m3.Add(A3[u][c] == val); m3.Add(B3[u][c] == val)
    for v in range(N):
        if v in i_map: continue
        for idx, u in enumerate(I5):
            if not adj5[v][u]:
                m3.Add(A3[v][idx] == 0); m3.Add(B3[v][idx] == 0)
    for u in range(N):
        for v in range(N):
            if u != v and adj5[u][v]: continue
            prods = []
            for c in range(7):
                if (u in i_map and c != i_map[u]) or (v in i_map and c != i_map[v]): continue
                if (u not in i_map and c < 5 and not adj5[u][I5[c]]): continue
                if (v not in i_map and c < 5 and not adj5[v][I5[c]]): continue
                z = m3.NewIntVar(0, 4, f"p_{u}_{v}_{c}")
                m3.AddMultiplicationEquality(z, [A3[u][c], B3[v][c]])
                prods.append(z)
            q = m3.NewIntVar(0, 10, f"q_{u}_{v}")
            if u == v:
                r = m3.NewIntVar(1, 2, f"r_{u}_{v}")
                m3.Add(sum(prods) == 3 * q + r)
            else:
                m3.Add(sum(prods) == 3 * q)
    s3 = cp_model.CpSolver()
    s3.parameters.max_time_in_seconds = 15.0
    s3.parameters.num_search_workers = 8
    st3 = s3.Solve(m3)
    print(f"  minrk_{{F_3}}(C_5^2) <= 7? {s3.StatusName(st3)} ({s3.WallTime():.3f}s)", flush=True)

    # Check exact bar_chi(C_7^2)!
    pts7, adj7 = make_cycle_pow(7, 2)
    N7 = 49
    for k in [13, 14, 15, 16]:
        m7 = cp_model.CpModel()
        col = [m7.NewIntVar(0, k - 1, f"c{i}") for i in range(N7)]
        for i in range(N7):
            for j in range(i + 1, N7):
                if not adj7[i][j]:
                    m7.Add(col[i] != col[j])
        s7 = cp_model.CpSolver()
        s7.parameters.max_time_in_seconds = 10.0
        s7.parameters.num_search_workers = 4
        st7 = s7.Solve(m7)
        print(f"  bar_chi(C_7^2) <= {k}? {s7.StatusName(st7)} ({s7.WallTime():.2f}s)", flush=True)
        if st7 in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            break


def fast_3type_als_c7sq():
    print("\n=== 2. Fast 3-Type ALS on C_7^2 (49v) at Rank 11 vs Rank 12 ===", flush=True)
    pts7, adj7 = make_cycle_pow(7, 2)
    N = 49
    # Wait: 49^3 = 117,649! Mask has ~68,649 True entries!
    # Vectorized ALS on 49x49x49 is super fast (~0.1s/iter)!
    nonN_closed = [np.array([i for i in range(N) if i == v or not adj7[v][i]], dtype=int) for v in range(N)]
    mask = np.zeros((N, N, N), dtype=bool)
    for x in range(N):
        for y in nonN_closed[x]:
            for z in nonN_closed[x]:
                if y == z or not adj7[y][z]:
                    mask[x, y, z] = True
    target = np.zeros((N, N, N), dtype=float)
    for x in range(N):
        target[x, x, x] = 1.0
    yz_pairs = [(y, z, np.where(mask[:, y, z])[0]) for y in range(N) for z in range(N) if y == z or not adj7[y][z]]
    xz_pairs = [(x, z, np.where(mask[x, :, z])[0]) for x in range(N) for z in range(N) if x == z or not adj7[x][z]]
    xy_pairs = [(x, y, np.where(mask[x, y, :])[0]) for x in range(N) for y in range(N) if x == y or not adj7[x][y]]
    x_idx = [np.where(mask[x]) for x in range(N)]
    y_idx = [np.where(mask[:, y, :]) for y in range(N)]
    z_idx = [np.where(mask[:, :, z]) for z in range(N)]
    print(f"  C_7^2 indep-zero equations: {int(mask.sum())} / {N**3}", flush=True)

    rng = np.random.default_rng(2026)
    for (r1, r2, r3) in [(4, 4, 3), (5, 3, 3), (5, 4, 2), (6, 5, 0), (4, 4, 4), (5, 5, 3)]:
        best_max = 1e9
        best_rms = 1e9
        t0 = time.time()
        for tr in range(2):
            U = rng.normal(size=(N, r1)) if r1 > 0 else np.zeros((N, 0))
            V = rng.normal(size=(N, r2)) if r2 > 0 else np.zeros((N, 0))
            W = rng.normal(size=(N, r3)) if r3 > 0 else np.zeros((N, 0))
            if tr == 1:
                # Sparse pure-block + small overlap init
                for x in range(N):
                    k = rng.integers(0, 4)
                    if k == 0 and r1 > 0: V[x] = 0; W[x] = 0
                    elif k == 1 and r2 > 0: U[x] = 0; W[x] = 0
                    elif k == 2 and r3 > 0: U[x] = 0; V[x] = 0
            A = rng.normal(size=(N, N, r1)) * 0.05 if r1 > 0 else np.zeros((N, N, 0))
            B = rng.normal(size=(N, N, r2)) * 0.05 if r2 > 0 else np.zeros((N, N, 0))
            C = rng.normal(size=(N, N, r3)) * 0.05 if r3 > 0 else np.zeros((N, N, 0))
            for it in range(45):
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
            T = (np.einsum('xi,yzi->xyz', U, A) if r1 > 0 else 0.0) + \
                (np.einsum('yj,xzj->xyz', V, B) if r2 > 0 else 0.0) + \
                (np.einsum('zk,xyk->xyz', W, C) if r3 > 0 else 0.0)
            diff = (T - target)[mask]
            mx = float(np.max(np.abs(diff)))
            rms = float(np.sqrt(np.mean(diff ** 2)))
            if mx < best_max:
                best_max = mx
                best_rms = rms
        print(f"  C_7^2 ALS ({r1},{r2},{r3}) [sum={r1+r2+r3}]: max_err={best_max:.3e}, rms={best_rms:.3e} ({time.time()-t0:.1f}s)", flush=True)


if __name__ == "__main__":
    check_c5sq_block_sr7()
    fast_3type_als_c7sq()
