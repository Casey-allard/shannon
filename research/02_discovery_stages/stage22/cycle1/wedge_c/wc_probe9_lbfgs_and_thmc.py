#!/usr/bin/env python3
"""
Wedge C Probe 9:
1. Fast SciPy L-BFGS-B (exact analytic gradient!) for:
   - minrk_R(C_5^2) <= 6, 7 (is minrk_R(C_5^2) = 7 < 8 = minrk_{F_2}?)
   - 2-type SR_R(C_5^2) at (3,3,0) [6], (4,3,0) [7], (5,2,0) [7]
   - 3-type SR_R(C_5^2) at (2,2,2) [6], (3,2,1) [6], (3,3,1) [7], (4,2,1) [7]
   - minrk_R(C_7^2) <= 12, 13
   - 2-type & 3-type SR_R(C_7^2) at rank 11 ((6,5,0), (4,4,3)), rank 12 ((6,6,0), (4,4,4)), rank 13 ((7,6,0))!
2. Theorem C Exact CP-SAT over F_2 on C_5^2 \ N[0] (16v, alpha=4):
   Test 2-type (3,2,0) & (4,1,0) over F_2 (if INFEASIBLE => kills (3,2,1) & (4,1,1) on C_5^2 over F_2!).
3. Check if C_5^2 has exact SR_{F_2}(C_5^2) <= 7 via 2-type (4,3,0) or (5,2,0)!
"""
import itertools
import time
import numpy as np
from scipy.optimize import minimize
from ortools.sat.python import cp_model

from wc_probe5_theorem_b_residual import make_cycle_pow, induced_subgraph


def lbfgs_minrk_R(name, adj, r, trials=10, maxiter=500):
    N = len(adj)
    # Loss = sum_{u} (M[u,u] - 1)^2 + sum_{u != v, non-adj} M[u,v]^2, where M = A @ B.T
    mask = np.zeros((N, N), dtype=bool)
    targ = np.zeros((N, N), dtype=float)
    for u in range(N):
        mask[u, u] = True
        targ[u, u] = 1.0
        for v in range(N):
            if u != v and not adj[u][v]:
                mask[u, v] = True

    def fun_grad(x):
        A = x[:N * r].reshape(N, r)
        B = x[N * r:].reshape(N, r)
        M = A @ B.T
        E = np.where(mask, M - targ, 0.0)
        loss = 0.5 * float(np.sum(E * E))
        gA = E @ B
        gB = E.T @ A
        return loss, np.concatenate([gA.ravel(), gB.ravel()])

    rng = np.random.default_rng(101)
    best_loss = 1e9
    best_max = 1e9
    best_AB = None
    for tr in range(trials):
        x0 = rng.normal(scale=0.5, size=2 * N * r)
        res = minimize(fun_grad, x0, jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-15, "gtol": 1e-12})
        A = res.x[:N * r].reshape(N, r)
        B = res.x[N * r:].reshape(N, r)
        E = np.where(mask, A @ B.T - targ, 0.0)
        mx = float(np.max(np.abs(E)))
        if mx < best_max:
            best_max = mx
            best_loss = res.fun
            best_AB = (A, B)
        if mx < 1e-9:
            break
    print(f"  L-BFGS minrk_R({name}) <= {r:2d}: best max_err={best_max:.3e}, loss={best_loss:.3e}", flush=True)
    return best_max, best_AB


def lbfgs_sr_R(name, adj, r1, r2, r3, trials=5, maxiter=400):
    N = len(adj)
    nonN_closed = [[i for i in range(N) if i == v or not adj[v][i]] for v in range(N)]
    mask = np.zeros((N, N, N), dtype=bool)
    for x in range(N):
        for y in nonN_closed[x]:
            for z in nonN_closed[x]:
                if y == z or not adj[y][z]:
                    mask[x, y, z] = True
    targ = np.zeros((N, N, N), dtype=float)
    for x in range(N):
        targ[x, x, x] = 1.0

    sU = N * r1
    sV = N * r2
    sW = N * r3
    sA = N * N * r1
    sB = N * N * r2
    sC = N * N * r3
    tot = sU + sV + sW + sA + sB + sC

    def fun_grad(p):
        idx = 0
        U = p[idx:idx+sU].reshape(N, r1); idx += sU
        V = p[idx:idx+sV].reshape(N, r2); idx += sV
        W = p[idx:idx+sW].reshape(N, r3); idx += sW
        A = p[idx:idx+sA].reshape(N, N, r1); idx += sA
        B = p[idx:idx+sB].reshape(N, N, r2); idx += sB
        C = p[idx:idx+sC].reshape(N, N, r3); idx += sC

        T = np.zeros((N, N, N))
        if r1: T += np.einsum('xi,yzi->xyz', U, A)
        if r2: T += np.einsum('yj,xzj->xyz', V, B)
        if r3: T += np.einsum('zk,xyk->xyz', W, C)
        E = np.where(mask, T - targ, 0.0)
        loss = 0.5 * float(np.sum(E * E))

        grads = []
        grads.append(np.einsum('xyz,yzi->xi', E, A).ravel() if r1 else np.zeros(0))
        grads.append(np.einsum('xyz,xzj->yj', E, B).ravel() if r2 else np.zeros(0))
        grads.append(np.einsum('xyz,xyk->zk', E, C).ravel() if r3 else np.zeros(0))
        grads.append(np.einsum('xyz,xi->yzi', E, U).ravel() if r1 else np.zeros(0))
        grads.append(np.einsum('xyz,yj->xzj', E, V).ravel() if r2 else np.zeros(0))
        grads.append(np.einsum('xyz,zk->xyk', E, W).ravel() if r3 else np.zeros(0))
        return loss, np.concatenate(grads)

    rng = np.random.default_rng(202)
    best_max = 1e9
    best_loss = 1e9
    best_p = None
    t0 = time.time()
    for tr in range(trials):
        x0 = rng.normal(scale=0.3, size=tot)
        res = minimize(fun_grad, x0, jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-16, "gtol": 1e-12})
        # Eval max err
        idx = 0
        U = res.x[idx:idx+sU].reshape(N, r1); idx += sU
        V = res.x[idx:idx+sV].reshape(N, r2); idx += sV
        W = res.x[idx:idx+sW].reshape(N, r3); idx += sW
        A = res.x[idx:idx+sA].reshape(N, N, r1); idx += sA
        B = res.x[idx:idx+sB].reshape(N, N, r2); idx += sB
        C = res.x[idx:idx+sC].reshape(N, N, r3); idx += sC
        T = np.zeros((N, N, N))
        if r1: T += np.einsum('xi,yzi->xyz', U, A)
        if r2: T += np.einsum('yj,xzj->xyz', V, B)
        if r3: T += np.einsum('zk,xyk->xyz', W, C)
        E = np.where(mask, T - targ, 0.0)
        mx = float(np.max(np.abs(E)))
        if mx < best_max:
            best_max = mx; best_loss = res.fun; best_p = res.x
        if mx < 1e-8:
            break
    print(f"  L-BFGS SR_R({name:5s}, {(r1,r2,r3)}) [sum={r1+r2+r3:2d}]: best max_err={best_max:.3e}, loss={best_loss:.3e} ({time.time()-t0:.1f}s)", flush=True)
    return best_max, best_p


def test_thmc_c5sq_minus_N0_f2():
    print("\n=== 2. Theorem C Exact CP-SAT over F_2 on C_5^2 \\ N[0] (16v, alpha=4) ===", flush=True)
    pts5, adj5, _ = make_cycle_pow(5, 2)
    rv = [v for v in range(1, 25) if not adj5[0][v]]
    assert len(rv) == 16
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
        s.parameters.max_time_in_seconds = 15.0
        s.parameters.num_search_workers = 8
        st = s.Solve(m)
        print(f"  C_5^2 \\ N[0] (16v) 2-type ({r1},{r2},0) over F_2: {s.StatusName(st)} ({s.WallTime():.3f}s)", flush=True)


if __name__ == "__main__":
    pts5, adj5, _ = make_cycle_pow(5, 2)
    pts7, adj7, _ = make_cycle_pow(7, 2)
    _, adj_c7, _ = make_cycle_pow(7, 1)

    print("=== 1. L-BFGS-B Exact Analytic Gradient Hunt (minrk_R & SR_R) ===", flush=True)
    # Positive controls on C_7!
    lbfgs_minrk_R("C_7", adj_c7, 4, trials=4, maxiter=300)
    lbfgs_sr_R("C_7", adj_c7, 2, 1, 1, trials=4, maxiter=400)
    lbfgs_sr_R("C_7", adj_c7, 2, 2, 0, trials=4, maxiter=400)

    # C_5^2: minrk_R at 6, 7, 8!
    lbfgs_minrk_R("C_5^2", adj5, 6, trials=8, maxiter=600)
    mx7, ab7 = lbfgs_minrk_R("C_5^2", adj5, 7, trials=12, maxiter=800)
    if mx7 < 1e-7:
        print("  *** HUGE!! minrk_R(C_5^2) <= 7 < 8 = minrk_{F_2}(C_5^2)!! ***", flush=True)
        np.savez("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/c5sq_minrk7_R.npz", A=ab7[0], B=ab7[1])
    lbfgs_minrk_R("C_5^2", adj5, 8, trials=4, maxiter=400)

    # C_5^2: SR_R at rank 6 and rank 7!
    for (r1, r2, r3) in [(3, 3, 0), (3, 2, 1), (2, 2, 2), (4, 3, 0), (3, 3, 1), (3, 2, 2)]:
        mx, p = lbfgs_sr_R("C_5^2", adj5, r1, r2, r3, trials=5, maxiter=600)
        if mx < 1e-6:
            print(f"  *** JACKPOT!! SR_R(C_5^2) <= {r1+r2+r3} via {(r1,r2,r3)}!! ***", flush=True)

    # C_7^2: minrk_R at 12, 13, 14!
    lbfgs_minrk_R("C_7^2", adj7, 12, trials=4, maxiter=500)
    lbfgs_minrk_R("C_7^2", adj7, 13, trials=8, maxiter=700)
    lbfgs_minrk_R("C_7^2", adj7, 14, trials=4, maxiter=500)

    # C_7^2: SR_R at rank 11, 12, 13!
    for (r1, r2, r3) in [(4, 4, 3), (5, 4, 2), (6, 5, 0), (4, 4, 4), (5, 4, 4)]:
        lbfgs_sr_R("C_7^2", adj7, r1, r2, r3, trials=2, maxiter=300)

    test_thmc_c5sq_minus_N0_f2()
