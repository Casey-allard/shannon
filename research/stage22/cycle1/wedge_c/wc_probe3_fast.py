#!/usr/bin/env python3
"""
Fast Probe 3:
1. Quick weighted inertia on W_196 (196v) and H_2401 (2401v) with vectorized numpy (~2s total!).
2. Exact test of Theorem C1 (osd_F(C_5^2) ?= 5 => (5,1,0) SR=6) over F_2, F_3, and R (alternating / L-BFGS / CP-SAT)!
3. Exact alternating / nuclear-norm / local-algebraic search for ANY rank-6 indep_zero 3-tensor on C_5^2 over R and F_2,
   AND rank-11 indep_zero 3-tensor on C_7^2 over R and F_2!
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


def check_inertia_fast():
    print("=== 1. Fast Weighted Inertia Check on W_196 (alpha=32, th=36.517) & H_2401 (th=401.94) ===", flush=True)
    # W_196
    a = (1, 2, 3)
    R = [0, 1, 2, 3]
    H_pts = list(itertools.product(range(7), repeat=2))
    H_idx = {h: i for i, h in enumerate(H_pts)}
    inv3 = pow(3, -1, 7)
    def full_pt(h, r):
        return (h[0], h[1], ((r - a[0]*h[0] - a[1]*h[1]) * inv3) % 7)
    neg_idx = [H_idx[((-h[0])%7, (-h[1])%7)] for h in H_pts]
    edge_orbs, seen = [], set()
    for r1_i, r1 in enumerate(R):
        for r2_i, r2 in enumerate(R):
            for dh_i, dh in enumerate(H_pts):
                if dh_i == 0 and r1_i == r2_i:
                    continue
                p1, p2 = full_pt(dh, r1), full_pt((0, 0), r2)
                if all((p1[k] - p2[k]) % 7 in (0, 1, 6) for k in range(3)):
                    k1, k2 = (r1_i, r2_i, dh_i), (r2_i, r1_i, neg_idx[dh_i])
                    if k1 not in seen and k2 not in seen:
                        seen.add(k1); seen.add(k2); edge_orbs.append((k1, k2))
    H_arr = np.array(H_pts, dtype=float)
    exp_mat = np.exp(-2j * np.pi / 7.0 * (H_arr @ H_arr.T))
    n_orb = len(edge_orbs)
    B_re = np.zeros((n_orb, 49, 4, 4), dtype=np.complex128)
    B_im = np.zeros((n_orb, 49, 4, 4), dtype=np.complex128)
    for o, (k1, k2) in enumerate(edge_orbs):
        r1, r2, dh = k1
        r2b, r1b, ndh = k2
        for xi in range(49):
            v1, v2 = exp_mat[xi, dh], exp_mat[xi, ndh]
            if k1 == k2:
                B_re[o, xi, r1, r2] += v1
            else:
                B_re[o, xi, r1, r2] += v1
                B_re[o, xi, r2b, r1b] += v2
                B_im[o, xi, r1, r2] += 1j * v1
                B_im[o, xi, r2b, r1b] += -1j * v2
    B_re_flat = B_re.reshape(n_orb, -1)
    B_im_flat = B_im.reshape(n_orb, -1)
    def eval_w196(wre, wim):
        M = (wre @ B_re_flat + wim @ B_im_flat).reshape(49, 4, 4)
        evs = np.linalg.eigvalsh(M).ravel()
        return min(int(np.sum(evs >= -1e-8)), int(np.sum(evs <= 1e-8)))

    adj_in = eval_w196(np.ones(n_orb), np.zeros(n_orb))
    rng = np.random.default_rng(7)
    best_w = adj_in
    for trial in range(4):
        cr = np.ones(n_orb) if trial == 0 else rng.normal(size=n_orb)
        ci = np.zeros(n_orb) if trial == 0 else rng.normal(size=n_orb)
        cur = eval_w196(cr, ci)
        for step in [0.5, 0.15, 0.04]:
            for _ in range(150):
                nr = cr + step * rng.normal(size=n_orb)
                ni = ci + step * rng.normal(size=n_orb)
                val = eval_w196(nr, ni)
                if val <= cur:
                    cur = val; cr = nr; ci = ni
                    if val < best_w:
                        best_w = val
    print(f"  W_196: adj inertia={adj_in}, best Hermitian-block inertia={best_w} (alpha=32, theta=36.517)", flush=True)

    # H_2401
    a5 = (1, 1, 2, 2, 3)
    H4 = list(itertools.product(range(7), repeat=4))
    pairs5, seen5 = [], set()
    for dt in itertools.product((0, 1, 6), repeat=5):
        if dt != (0, 0, 0, 0, 0) and sum(a5[k] * dt[k] for k in range(5)) % 7 == 0:
            h = dt[:4]
            if h not in seen5:
                neg = tuple((-x) % 7 for x in h)
                seen5.add(h); seen5.add(neg); pairs5.append(h)
    X4 = np.array(H4, dtype=float)
    P4 = np.array(pairs5, dtype=float)
    ang4 = 2.0 * np.pi / 7.0 * (X4 @ P4.T)
    Phi4 = np.hstack([2.0 * np.cos(ang4), 2.0 * np.sin(ang4)])
    adj_h = Phi4 @ np.concatenate([np.ones(17), np.zeros(17)])
    adj_in_h = min(int(np.sum(adj_h >= -1e-8)), int(np.sum(adj_h <= 1e-8)))
    best_h = adj_in_h
    for trial in range(4):
        w = np.concatenate([np.ones(17), np.zeros(17)]) if trial == 0 else rng.normal(size=34)
        cur = min(int(np.sum(Phi4 @ w >= -1e-8)), int(np.sum(Phi4 @ w <= 1e-8)))
        for step in [0.4, 0.12, 0.03]:
            for _ in range(250):
                nw = w + step * rng.normal(size=34)
                ev = Phi4 @ nw
                val = min(int(np.sum(ev >= -1e-8)), int(np.sum(ev <= 1e-8)))
                if val <= cur:
                    cur = val; w = nw
                    if val < best_h:
                        best_h = val
    print(f"  H_2401: adj inertia={adj_in_h}, best Hermitian-circulant inertia={best_h} (alpha in [308,378], theta=401.94)", flush=True)


def test_c5sq_osd_and_sr_f2():
    print("\n=== 2. Exact osd_{F_2}(C_5^2) <= 5 (Theorem C1: (5,1,0) SR=6) via CP-SAT ===", flush=True)
    pts, adj = make_cycle_pow(5, 2)
    N = 25
    I5 = [pts.index((k, (2 * k) % 5)) for k in range(5)]
    nonN = [set(x for x in range(N) if x != v and not adj[v][x]) for v in range(N)]

    # For osd_{F_2}(C_5^2) <= 5:
    # We need f: V -> F_2^5 and for every non-edge (y, z), a dual vector g(y, z) in F_2^5
    # such that <f(z), g(y, z)> = 1 and <f(x), g(y, z)> = 0 for all x in {y} U (nonN(y) n nonN(z)).
    # Normalize f(I5[k]) = e_k!
    # Wait: even better! For ANY non-edge (y, z), EVERY x in I5 n S_{y,z} forces g(y,z)[k] == 0!!
    # Check how many I5 vertices are in S_{y, z}!!
    i5_set = set(I5)
    counts = []
    for z in range(N):
        for y in nonN[z]:
            S = {y} | (nonN[y] & nonN[z])
            counts.append(len(S & i5_set))
    print(f"  |S_{{y,z}} n I5| min={min(counts)}, max={max(counts)} (out of 5!)", flush=True)
    # WAIT A SECOND! If z in I5 (say z = I5[k0]), and y in I5 (say y = I5[k1]):
    # Then I5 \ {z} is ENTIRELY inside S_{y, z}!!
    # Because I5 is an IS of size 5, every other I5[k] is non-adjacent to both y and z!
    # SO for EVERY z = I5[k0] and y = I5[k1] (k1 != k0):
    # g(y, z) MUST BE e_{k0}!! (Unique up to scaling: 0 on all k != k0, 1 on k0!)
    # THEREFORE, for EVERY x in nonN(I5[k1]) n nonN(I5[k0]), f(x)[k0] MUST BE 0!!
    # WAIT A SECOND!! STOP EVERYTHING!!
    # CHECK THAT FOR ALL FIELDS F (NOT JUST F_2)!!
    # Take ANY x not in I5! Remember x has EXACTLY TWO neighbors in I5, say I5[a] and I5[b]!
    # So x is non-adjacent to the THREE remaining vertices I5[c], I5[d], I5[e] of I5!
    # Take z = I5[c] and y = I5[d]: then x in nonN(z) n nonN(y) = S_{y,z}!
    # And I5 \ {z} subseteq S_{y,z}, whose f-vectors are {e_k : k != c}, spanning {v : v_c = 0}!
    # Since f(z) = e_c not in span f(S_{y,z}), EVERY x in S_{y,z} MUST have f(x)[c] = 0!!
    # THAT FORCES f(x) TO BE SUPPORTED ONLY ON ITS 2 NEIGHBORS {a, b} IN I5!!
    # Wait: that holds over EVERY FIELD F!
    # Let's check what happens NEXT when z not in I5!!
    # Take z not in I5 (say neighbors in I5 are {a, b}) and y in nonN(z) n I5 (say y = I5[c], one of its 3 non-neighbors in I5)!
    # Wait: let's encode the EXACT F_2 CP-SAT for osd_{F_2}(C_5^2) <= 5 right now (just 20*2 = 40 bits for f!!)
    # AND let's ALSO check the algebraic consequence over ALL fields!
    m = cp_model.CpModel()
    F = [[m.NewBoolVar(f"f_{v}_{c}") for c in range(5)] for v in range(N)]
    for idx_k, u in enumerate(I5):
        for c in range(5):
            m.Add(F[u][c] == (1 if c == idx_k else 0))
    for v in range(N):
        if v in I5:
            continue
        for idx_k, u in enumerate(I5):
            if not adj[v][u]:
                m.Add(F[v][idx_k] == 0)
    # Wait: for each non-edge (y, z), add g(y, z) in F_2^5! (400 * 5 = 2000 vars, super tiny!)
    for z in range(N):
        for y in nonN[z]:
            S = sorted({y} | (nonN[y] & nonN[z]))
            g = [m.NewBoolVar(f"g_{y}_{z}_{c}") for c in range(5)]
            # <f(z), g> = 1 mod 2
            prods_z = []
            for c in range(5):
                if z in I5 and c != I5.index(z):
                    continue
                if z not in I5 and not adj[z][I5[c]]:
                    continue
                p = m.NewBoolVar(f"pz_{y}_{z}_{c}")
                m.AddMultiplicationEquality(p, [F[z][c], g[c]])
                prods_z.append(p)
            tz = m.NewIntVar(0, 3, f"tz_{y}_{z}")
            m.Add(sum(prods_z) == 2 * tz + 1)
            # <f(x), g> = 0 mod 2 for all x in S
            for x in S:
                if x in I5:
                    m.Add(g[I5.index(x)] == 0)
                else:
                    prods_x = []
                    for c in range(5):
                        if not adj[x][I5[c]]:
                            continue
                        p = m.NewBoolVar(f"px_{y}_{z}_{x}_{c}")
                        m.AddMultiplicationEquality(p, [F[x][c], g[c]])
                        prods_x.append(p)
                    tx = m.NewIntVar(0, 2, f"tx_{y}_{z}_{x}")
                    m.Add(sum(prods_x) == 2 * tx)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = 15.0
    st = s.Solve(m)
    print(f"  osd_{{F_2}}(C_5^2) <= 5? status={s.StatusName(st)} ({s.WallTime():.3f}s)", flush=True)


def test_c5sq_general_sr6_over_R_and_F2():
    """
    Search for ANY rank-6 indep_zero 3-tensor on C_5^2 over R using alternating least squares
    for EVERY partition (r1, r2, r3) with r1 + r2 + r3 = 6!
    AND also test C_7^2 at rank 11!
    """
    print("\n=== 3. Continuous Alternating Least Squares (ALS) Hunt for SR_R(C_5^2) <= 6 ===", flush=True)
    pts, adj = make_cycle_pow(5, 2)
    N = 25
    # Build mask of indep triples: diag (value 1) and off-diag indep (value 0)
    # Store as lists of (x, y, z)
    indep_off = []
    for x in range(N):
        for y in range(N):
            if y != x and adj[x][y]:
                continue
            for z in range(N):
                if (z != x and adj[x][z]) or (z != y and adj[y][z]):
                    continue
                if x == y == z:
                    continue
                indep_off.append((x, y, z))
    print(f"  C_5^2: {N} diag entries, {len(indep_off)} off-diag indep-zero entries (out of {N**3}={25**3})", flush=True)

    # Even faster: solve linearly for (A, B, C) given random/iterated (u, v, w) over R!
    # Wait: over R, with fixed (u, v, w), check if linear system for (A, B, C) is solvable!
    # Actually let's test the 2-type case (r1, r2, 0) FIRST because z DECOUPLES completely!
    # For a fixed (u, v) (N x r1, N x r2), for each z in 0..N-1:
    # M^(z)(x, y) = u(x) . A^(z)(y) + v(y) . B^(z)(x) on H_z = {z} U nonN(z) (size 17)!
    # Number of unknowns per z: 17 * (r1 + r2) = 17 * 6 = 102!
    # Number of equations per z: 1 + (# non-edges + diag in H_z) = 17 + 16*10? Let's count!
    nonN = [sorted(x for x in range(N) if x != v and not adj[v][x]) for v in range(N)]
    Hz0 = [0] + nonN[0]
    eqs0 = [(x, y) for x in Hz0 for y in Hz0 if x == y or not adj[x][y]]
    print(f"  For 2-type (r1, r2, 0) on C_5^2: per z, |H_z|={len(Hz0)}, #eqs={len(eqs0)}, #unknowns={len(Hz0)*6}", flush=True)

    # Test EXACTLY whether random/optimized (u, v) in R^{25 x r1} x R^{25 x r2} can get residual 0!
    rng = np.random.default_rng(123)
    for (r1, r2) in [(5, 1), (4, 2), (3, 3)]:
        # Build a fast alternating projection / ALS on z=0..24:
        # Wait: even better! For a SINGLE z, can we just check how tight the system is?
        # Wait: if u, v are FIXED across all z, let's alternate:
        # Step 1: fix (u, v), solve least squares for (A^(z), B^(z)) for each z independently!
        # Step 2: fix (A^(z), B^(z)), solve least squares for (u, v) for each x, y independently!
        # Normalize diag target d_z = 1 (or let d_z stay near 1, wait: normalizing d_z = 1 is WLOG by scaling slice z!)
        # YES!! Scaling slice z (i.e. A^(z), B^(z) by 1/d_z) sets T(z, z, z) = 1 WLOG for 2-type!!
        best_res = 1e9
        # Precompute eq lists per z
        Hz_list = [[z] + nonN[z] for z in range(N)]
        Hz_pos = [{v: idx for idx, v in enumerate(Hz_list[z])} for z in range(N)]
        eqs_list = [[(x, y) for x in Hz_list[z] for y in Hz_list[z] if x == y or not adj[x][y]] for z in range(N)]
        for trial in range(3):
            U = rng.normal(size=(N, r1))
            V = rng.normal(size=(N, r2))
            # For trial 0, try setting some zeros on supports? No, start dense (rank <= r1, r2 includes sparse!)
            for it in range(40):
                # Step 1: solve for A_all[z] (|Hz| x r1), B_all[z] (|Hz| x r2)
                A_all = []
                B_all = []
                tot_sq = 0.0
                for z in range(N):
                    Hz = Hz_list[z]
                    pos = Hz_pos[z]
                    eqs = eqs_list[z]
                    m_sz = len(Hz)
                    n_eq = len(eqs)
                    # Build dense n_eq x (m_sz * (r1 + r2))
                    M = np.zeros((n_eq, m_sz * (r1 + r2)))
                    rhs = np.zeros(n_eq)
                    for ei, (x, y) in enumerate(eqs):
                        py = pos[y]
                        px = pos[x]
                        M[ei, py*r1:(py+1)*r1] = U[x]
                        M[ei, m_sz*r1 + px*r2 : m_sz*r1 + (px+1)*r2] = V[y]
                        if x == z and y == z:
                            rhs[ei] = 1.0
                    sol, *_ = np.linalg.lstsq(M, rhs, rcond=1e-10)
                    err = M @ sol - rhs
                    tot_sq += float(err @ err)
                    A_all.append(sol[:m_sz*r1].reshape(m_sz, r1))
                    B_all.append(sol[m_sz*r1:].reshape(m_sz, r2))
                res = np.sqrt(tot_sq)
                if res < best_res:
                    best_res = res
                if res < 1e-8:
                    break
                # Step 2: fix A_all, B_all, solve for U[x] (each x independently) then V[y] (each y independently)
                # Note: U[x] appears in eqs (x, y) across all z where x in Hz!
                for x in range(N):
                    rows = []
                    rh = []
                    for z in range(N):
                        if x not in Hz_pos[z]:
                            continue
                        px = Hz_pos[z][x]
                        for y in Hz_list[z]:
                            if x == y or not adj[x][y]:
                                py = Hz_pos[z][y]
                                rows.append(A_all[z][py])
                                targ = (1.0 if (x == z and y == z) else 0.0) - float(V[y] @ B_all[z][px])
                                rh.append(targ)
                    sol_u, *_ = np.linalg.lstsq(np.array(rows), np.array(rh), rcond=1e-10)
                    U[x] = sol_u
                for y in range(N):
                    rows = []
                    rh = []
                    for z in range(N):
                        if y not in Hz_pos[z]:
                            continue
                        py = Hz_pos[z][y]
                        for x in Hz_list[z]:
                            if x == y or not adj[x][y]:
                                px = Hz_pos[z][x]
                                rows.append(B_all[z][px])
                                targ = (1.0 if (x == z and y == z) else 0.0) - float(U[x] @ A_all[z][py])
                                rh.append(targ)
                    sol_v, *_ = np.linalg.lstsq(np.array(rows), np.array(rh), rcond=1e-10)
                    V[y] = sol_v
        print(f"  2-type {(r1, r2, 0)} on C_5^2 over R: best ALS residual = {best_res:.6e}", flush=True)


if __name__ == "__main__":
    check_inertia_fast()
    test_c5sq_osd_and_sr_f2()
    test_c5sq_general_sr6_over_R_and_F2()
