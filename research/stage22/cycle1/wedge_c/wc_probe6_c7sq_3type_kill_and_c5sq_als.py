#!/usr/bin/env python3
"""
Wedge C Probe 6:
1. Check ALL 200 10-ISs of C_7^2 through (0,0) for Theorem B at |K|=2 (kills (8,2,1) over ALL fields if any 10-IS avoids orb (3,3)!)
   and at |K|=3 (r1=7: (7,3,1) and (7,2,2)!).
2. Also check C_7^2 \ N[0] minrk_{F_3} <= 10 (to check if (10,1,0) is killed over ALL fields!).
3. 3-Type Alternating Least Squares (ALS) on:
   - POSITIVE CONTROLS: C_5 at (1,1,1), C_7 at (2,1,1), Cay(Z_41, H10)^c at (1,1,1)
   - TARGET 1: C_5^2 at (2,2,2) and (3,2,1) (dense + sparse-support initializations!)
   - TARGET 2: C_7^2 at (4,4,3), (5,3,3), (5,4,2), (6,3,2) (quick pilot!)
"""
import itertools
import time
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


def test_1_c7sq_all200_k2_k3():
    print("=== 1. Theorem B Exhaustive Audit Across ALL 200 10-ISs of C_7^2 Through (0,0) ===", flush=True)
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
    assert len(is10_0) == 200

    # Orbit (3,3) vertices = {(3,3), (3,4), (4,3), (4,4)}
    orb33 = {pts.index((3, 3)), pts.index((3, 4)), pts.index((4, 3)), pts.index((4, 4))}
    avoid_33 = [I for I in is10_0 if not (set(I) & orb33)]
    print(f"  |K|=2 ((8,2,1) test): 10-ISs through (0,0) AVOIDING orb-(3,3) = {len(avoid_33)} / 200", flush=True)
    if avoid_33:
        ex = avoid_33[0]
        print(f"  *** BREAKTHROUGH!! (8, 2, 1) ON C_7^2 IS PERMANENTLY KILLED OVER EVERY FIELD F!! ***", flush=True)
        print(f"      Witness 10-IS avoiding {{(3,3),(3,4),(4,3),(4,4)}}: {[pts[v] for v in ex]}", flush=True)
        # Double-check ALL 9 non-edges {0, y} for y in ex[1:] have orbit != (3,3)!
        for y in ex[1:]:
            a, b = pts[y]
            key = tuple(sorted([min(a, 7 - a), min(b, 7 - b)]))
            assert key != (3, 3)

    # Also check (9, 2, 0) 2-type!!
    # Wait: in (9, 2, 0), J_2 has size 2 ({0, y}), and Theorem B requires minrk_F(C_7^2 \ N[{0, y}]) <= 9!
    # In Probe 5, we saw F2(<= 9) = INFEASIBLE for orbs (0, 2) and (0, 3), and OPTIMAL for (1,2), (1,3), (2,2), (2,3), (3,3).
    bad_f2_9 = set()
    for y in range(1, N):
        if not adj[0][y]:
            a, b = pts[y]
            key = tuple(sorted([min(a, 7 - a), min(b, 7 - b)]))
            if key in ((0, 2), (0, 3)):
                bad_f2_9.add(y)
    only_bad_9 = [I for I in is10_0 if set(I[1:]).issubset(bad_f2_9)]
    print(f"  |K|=2 ((9,2,0) F2 test): 10-ISs with ALL y in orbs (0,2)/(0,3) = {len(only_bad_9)} / 200", flush=True)

    # Check |K|=3 (r1 = 7: kills (7,3,1) and (7,2,2) if ANY 10-IS has ZERO valid K of size 3!)
    # First cache ALL-FIELD(rk==7) for all 3-subsets {0, y1, y2} that appear in is10_0?
    # Wait: count how many distinct pairs {y1, y2} in is10_0 exist!
    pairs_in_is = set()
    for I in is10_0:
        for y1, y2 in itertools.combinations(I[1:], 2):
            pairs_in_is.add((y1, y2))
    print(f"  |K|=3: {len(pairs_in_is)} distinct pairs {{y1, y2}} appear in 10-ISs through (0,0).", flush=True)
    # Deduplicate by D_7 x D_7 x S_2 stabilizer of (0,0) (size 8: (+-x, +-y) and swap)!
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

    orb3_map = {}
    for y1, y2 in pairs_in_is:
        c = canon_pair(y1, y2)
        if c not in orb3_map:
            orb3_map[c] = (y1, y2)
    print(f"  |K|=3: only {len(orb3_map)} symmetry orbits of {{0, y1, y2}}! Testing ALL-FIELD(rk==7) on each...", flush=True)

    # Fast ALL-FIELD(rk==alpha) check
    from wc_probe5_theorem_b_residual import induced_subgraph, check_minrk_eq_alpha_all_fields
    orb3_pass = {}
    for c, (y1, y2) in orb3_map.items():
        K = (0, y1, y2)
        rv = [v for v in range(N) if v not in K and not adj[v][0] and not adj[v][y1] and not adj[v][y2]]
        # find one I containing K
        for I in is10_0:
            if y1 in I and y2 in I:
                wit = [rv.index(u) for u in I if u not in K]
                break
        sub = induced_subgraph(adj, rv)
        st = check_minrk_eq_alpha_all_fields(sub, wit)
        orb3_pass[c] = (st != "INFEASIBLE")

    n_orb_pass = sum(orb3_pass.values())
    print(f"  |K|=3: {n_orb_pass} / {len(orb3_map)} orbits pass ALL-FIELD(rk==7).", flush=True)
    # Check if ANY of the 200 10-ISs has ZERO passing |K|=3 subsets!
    min_valid_k3 = 999
    worst_I = None
    for I in is10_0:
        cnt = sum(1 for y1, y2 in itertools.combinations(I[1:], 2) if orb3_pass[canon_pair(y1, y2)])
        if cnt < min_valid_k3:
            min_valid_k3 = cnt
            worst_I = I
    print(f"  |K|=3: min #passing K subseteq I across ALL 200 10-ISs = {min_valid_k3} / 36 (worst I: {[pts[v] for v in worst_I]})", flush=True)


def run_3type_als(name, adj, r1, r2, r3, trials=8, iters=60, seed=42):
    """
    Exact 3-type Alternating Least Squares for T(x,y,z) = u(x).A(y,z) + v(y).B(x,z) + w(z).C(x,y)
    over R!
    Wait: instead of solving a giant N^3 linear system for (A, B, C), alternate:
      - Fix (u, v, w, B, C) -> solve for A(y, z) independently for EVERY pair (y, z) (tiny r1-dim LS!)
      - Fix (u, v, w, A, C) -> solve for B(x, z) independently for EVERY pair (x, z) (tiny r2-dim LS!)
      - Fix (u, v, w, A, B) -> solve for C(x, y) independently for EVERY pair (x, y) (tiny r3-dim LS!)
      - Fix (A, B, C, v, w) -> solve for u(x) independently for EVERY x (tiny r1-dim LS!)
      - Fix (A, B, C, u, w) -> solve for v(y) independently for EVERY y (tiny r2-dim LS!)
      - Fix (A, B, C, u, v) -> solve for w(z) independently for EVERY z (tiny r3-dim LS!)
    WHOA!! Every single block update is TINY (size r_i <= 6) and EXACT!!
    Let's vectorize it cleanly and allow diagonal values d_x to be FIXED = 1 (or free >= 1)!
    Wait: for 3-type, scaling T(x,y,z) by s_x s_y s_z preserves slice rank AND indep_zero,
    Wait: over R, if d_x > 0 we can scale d_x = 1 via s_x = d_x^{-1/3} (and if d_x < 0, s_x = -|d_x|^{-1/3})!
    YES!! OVER R, EVERY indep_zero 3-tensor can be normalized to T(x, x, x) = 1 FOR ALL x WLOG!!
    """
    N = len(adj)
    # Build mask M_mask[x, y, z] = True iff {x, y, z} is an independent set (including x=y=z)
    # Precompute for each (y, z) the list of x such that {x,y,z} is IS (only if y==z or not adj[y][z]!)
    nonN_closed = [np.array([i for i in range(N) if i == v or not adj[v][i]], dtype=int) for v in range(N)]
    mask = np.zeros((N, N, N), dtype=bool)
    for x in range(N):
        for y in nonN_closed[x]:
            for z in nonN_closed[x]:
                if y == z or not adj[y][z]:
                    mask[x, y, z] = True
    target = np.zeros((N, N, N), dtype=float)
    for x in range(N):
        target[x, x, x] = 1.0
    n_eq = int(mask.sum())

    # Precompute valid pairs for fast updates
    yz_pairs = [(y, z, np.where(mask[:, y, z])[0]) for y in range(N) for z in range(N) if y == z or not adj[y][z]]
    xz_pairs = [(x, z, np.where(mask[x, :, z])[0]) for x in range(N) for z in range(N) if x == z or not adj[x][z]]
    xy_pairs = [(x, y, np.where(mask[x, y, :])[0]) for x in range(N) for y in range(N) if x == y or not adj[x][y]]

    rng = np.random.default_rng(seed)
    best_max = 1e9
    best_rms = 1e9
    for tr in range(trials):
        U = rng.normal(size=(N, r1)) if r1 > 0 else np.zeros((N, 0))
        V = rng.normal(size=(N, r2)) if r2 > 0 else np.zeros((N, 0))
        W = rng.normal(size=(N, r3)) if r3 > 0 else np.zeros((N, 0))
        # On half the trials, initialize with mild random sparsity on U, V, W!
        if tr >= trials // 2:
            for x in range(N):
                k = rng.integers(0, 4)
                if k == 0 and r1 > 0: V[x] = 0; W[x] = 0
                elif k == 1 and r2 > 0: U[x] = 0; W[x] = 0
                elif k == 2 and r3 > 0: U[x] = 0; V[x] = 0
        A = rng.normal(size=(N, N, r1)) * 0.1 if r1 > 0 else np.zeros((N, N, 0))
        B = rng.normal(size=(N, N, r2)) * 0.1 if r2 > 0 else np.zeros((N, N, 0))
        C = rng.normal(size=(N, N, r3)) * 0.1 if r3 > 0 else np.zeros((N, N, 0))

        # Current tensor T = einsum('xi,yzi->xyz', U, A) + ...
        def get_T():
            T = np.zeros((N, N, N))
            if r1 > 0: T += np.einsum('xi,yzi->xyz', U, A)
            if r2 > 0: T += np.einsum('yj,xzj->xyz', V, B)
            if r3 > 0: T += np.einsum('zk,xyk->xyz', W, C)
            return T

        for it in range(iters):
            # Update A
            if r1 > 0:
                T_bc = (np.einsum('yj,xzj->xyz', V, B) if r2 > 0 else 0.0) + (np.einsum('zk,xyk->xyz', W, C) if r3 > 0 else 0.0)
                R = target - T_bc
                for y, z, xs in yz_pairs:
                    if len(xs) == 0: continue
                    sol, *_ = np.linalg.lstsq(U[xs], R[xs, y, z], rcond=1e-10)
                    A[y, z] = sol
            # Update B
            if r2 > 0:
                T_ac = (np.einsum('xi,yzi->xyz', U, A) if r1 > 0 else 0.0) + (np.einsum('zk,xyk->xyz', W, C) if r3 > 0 else 0.0)
                R = target - T_ac
                for x, z, ys in xz_pairs:
                    if len(ys) == 0: continue
                    sol, *_ = np.linalg.lstsq(V[ys], R[x, ys, z], rcond=1e-10)
                    B[x, z] = sol
            # Update C
            if r3 > 0:
                T_ab = (np.einsum('xi,yzi->xyz', U, A) if r1 > 0 else 0.0) + (np.einsum('yj,xzj->xyz', V, B) if r2 > 0 else 0.0)
                R = target - T_ab
                for x, y, zs in xy_pairs:
                    if len(zs) == 0: continue
                    sol, *_ = np.linalg.lstsq(W[zs], R[x, y, zs], rcond=1e-10)
                    C[x, y] = sol
            # Update U
            if r1 > 0:
                T_bc = (np.einsum('yj,xzj->xyz', V, B) if r2 > 0 else 0.0) + (np.einsum('zk,xyk->xyz', W, C) if r3 > 0 else 0.0)
                R = target - T_bc
                for x in range(N):
                    ys, zs = np.where(mask[x])
                    sol, *_ = np.linalg.lstsq(A[ys, zs], R[x, ys, zs], rcond=1e-10)
                    U[x] = sol
            # Update V
            if r2 > 0:
                T_ac = (np.einsum('xi,yzi->xyz', U, A) if r1 > 0 else 0.0) + (np.einsum('zk,xyk->xyz', W, C) if r3 > 0 else 0.0)
                R = target - T_ac
                for y in range(N):
                    xs, zs = np.where(mask[:, y, :])
                    sol, *_ = np.linalg.lstsq(B[xs, zs], R[xs, y, zs], rcond=1e-10)
                    V[y] = sol
            # Update W
            if r3 > 0:
                T_ab = (np.einsum('xi,yzi->xyz', U, A) if r1 > 0 else 0.0) + (np.einsum('yj,xzj->xyz', V, B) if r2 > 0 else 0.0)
                R = target - T_ab
                for z in range(N):
                    xs, ys = np.where(mask[:, :, z])
                    sol, *_ = np.linalg.lstsq(C[xs, ys], R[xs, ys, z], rcond=1e-10)
                    W[z] = sol

            if it % 10 == 9 or it == iters - 1:
                T = get_T()
                diff = (T - target)[mask]
                mx = float(np.max(np.abs(diff)))
                rms = float(np.sqrt(np.mean(diff ** 2)))
                if mx < best_max:
                    best_max = mx
                    best_rms = rms
                if mx < 1e-7:
                    break
        if best_max < 1e-7:
            break
    print(f"  3-type ALS {name:12s} ({r1},{r2},{r3}): best max_err={best_max:.3e}, rms={best_rms:.3e} ({n_eq} eqs)", flush=True)
    return best_max


def test_2_als_controls_and_c5sq():
    print("\n=== 2. 3-Type ALS Positive Controls & C_5^2 Rank-6 / Rank-7 Hunt ===", flush=True)
    # Positive Control 1: C_5 at (1,1,1)
    _, adj_c5, _ = make_cycle_pow(5, 1)
    run_3type_als("C_5", adj_c5, 1, 1, 1, trials=4, iters=50)
    # Positive Control 2: C_7 at (2,1,1) and (2,2,0)
    _, adj_c7, _ = make_cycle_pow(7, 1)
    run_3type_als("C_7", adj_c7, 2, 1, 1, trials=6, iters=60)
    run_3type_als("C_7", adj_c7, 2, 2, 0, trials=6, iters=60)
    # Positive Control 3: C_5 at (1,1,0) -> MUST FAIL (alpha=2, SR=3)!
    run_3type_als("C_5 [FAIL]", adj_c5, 1, 1, 0, trials=4, iters=40)

    # Now TARGET 1: C_5^2 (25v, alpha=5, minrk_{F_2}=8!) at rank 6 AND rank 7!
    _, adj5, _ = make_cycle_pow(5, 2)
    for (r1, r2, r3) in [(2, 2, 2), (3, 2, 1), (3, 3, 0), (3, 2, 2), (3, 3, 1)]:
        run_3type_als("C_5^2", adj5, r1, r2, r3, trials=6, iters=80)


if __name__ == "__main__":
    test_1_c7sq_all200_k2_k3()
    test_2_als_controls_and_c5sq()
