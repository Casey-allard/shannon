#!/usr/bin/env python3
"""Stage 21 Cycle 2 Wedge C (C2-1):
1) Test signed-Fourier star-biclique separation ({0}, N(0)) on C_7^4 at m = 8, 9, 10 pairs (dim = 16..20 < 19.82!)
   and check whether ANY surviving 9-pair (dim 18/19) support separates all tested maximal bicliques of C_7^4!
2) Test invariant svc on (C_7^c)^3 (343v, omega=27, (svc+1)^3=27) and K_{11/3} x C_7^c (77v, (svc+1)^2=9)!
3) Test non-invariant svc on K_{11/3}^2 at k = 11, 12!
"""
import itertools, json, os, sys, time
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds, minimize

HERE = os.path.dirname(os.path.abspath(__file__))


def test_c7_4_signed_star():
    """On C_7^4, for a Z_7^4-equivariant embedding phi_S (m pairs, dim 2m or 2m+1),
    separating the SINGLE star biclique ({0}, N(0)) is equivalent to finding SIGNED weights
    a_s in R (and a_0 in R if use0) such that:
        a_0 + sum_{s in S} a_s > 0   and   a_0 + sum_{s in S} a_s cos(2pi s.z / 7) < 0  for all z in E_4!
    Notice: for svc_inv we required a_s >= 0; for bsd_inv a_s can be NEGATIVE too!
    Test Stage 19's best 11-pair support subsets (size 8, 9, 10) + random/IRL1 sparse signed supports!"""
    print("=== 1) C_7^4 signed-Fourier star-biclique test (bsd_inv lower-bound filter) ===", flush=True)
    # Build E_4 / +- (size (3^4 - 1)/2 = 40!)
    E = []
    seen_e = set()
    for z in itertools.product((0, 1, 6), repeat=4):
        if not any(z) or z in seen_e: continue
        seen_e.add(z); seen_e.add(tuple((-x) % 7 for x in z))
        E.append(z)
    Ez = np.array(E, dtype=float)
    assert len(E) == 40

    # First test Stage 19's 11-pair support and its subsets of size 8, 9, 10!
    s19 = [(3, 6, 6, 0), (1, 4, 2, 3), (2, 4, 4, 4), (2, 3, 4, 0), (1, 6, 1, 4),
           (2, 4, 6, 3), (2, 1, 5, 4), (2, 1, 2, 4), (1, 0, 3, 1), (2, 5, 2, 0), (1, 3, 0, 0)]

    def check_signed_star(supp, use0):
        S_arr = np.array(supp, dtype=float)
        M = np.cos(2.0 * np.pi * (Ez @ S_arr.T) / 7.0)  # 40 x m
        row0 = np.ones((1, len(supp)))
        if use0:
            M = np.hstack([M, np.ones((len(E), 1))])
            row0 = np.hstack([row0, np.ones((1, 1))])
        # Need: M a <= -1,  -row0 a <= -1  (i.e. row0 a >= 1),  a FREE!
        A_ub = np.vstack([M, -row0])
        b_ub = -np.ones(len(E) + 1)
        res = linprog(np.zeros(M.shape[1]), A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * M.shape[1], method="highs")
        return res.status == 0, res.x if res.status == 0 else None

    for m_sub in (8, 9, 10):
        for use0 in (False, True):
            hits = []
            for sub in itertools.combinations(s19, m_sub):
                ok, a = check_signed_star(sub, use0)
                if ok:
                    hits.append((sub, a))
            print(f"  Stage-19 subsets m={m_sub}, use0={use0} (dim={2*m_sub+int(use0)}): {len(hits)}/{len(list(itertools.combinations(s19,m_sub)))} pass signed star", flush=True)
            if hits and 2 * m_sub + int(use0) <= 19:
                # Immediately test the first hit on 100 random maximal bicliques of C_7^4 containing 0!
                sub0, _ = hits[0]
                test_c7_4_bicliques(sub0, use0)

    # Also test IRL1 over ALL 1,200 character pairs of Z_7^4 with SIGNED weights a_s in R!
    pairs = []
    seen_p = set()
    for s in itertools.product(range(7), repeat=4):
        if not any(s) or s in seen_p: continue
        seen_p.add(s); seen_p.add(tuple((-x) % 7 for x in s))
        pairs.append(s)
    P_arr = np.array(pairs, dtype=float)
    M_all = np.cos(2.0 * np.pi * (Ez @ P_arr.T) / 7.0)  # 40 x 1200
    n_p = len(pairs)
    # Split a_s = p_s - q_s (p_s, q_s >= 0), plus const c0 = p0 - q0!
    # Minimize sum w_s (p_s + q_s) s.t. M(p - q) + (p0 - q0) <= -1, sum(p-q) + (p0-q0) >= 1!
    A_pos = np.hstack([M_all, -M_all, np.ones((len(E), 1)), -np.ones((len(E), 1))])
    r0 = np.concatenate([np.ones(n_p), -np.ones(n_p), [1.0, -1.0]])
    A_ub = np.vstack([A_pos, -r0[None, :]])
    b_ub = -np.ones(len(E) + 1)
    rng = np.random.default_rng(7)
    best_m = 999
    best_cand = None
    for trial in range(15):
        w = np.concatenate([rng.uniform(0.5, 1.5, n_p), np.zeros(n_p), [0.1, 0.1]])
        w[n_p:2*n_p] = w[:n_p]
        for it in range(10):
            res = linprog(w, A_ub=A_ub, b_ub=b_ub, bounds=[(0, None)] * (2 * n_p + 2), method="highs")
            if res.status != 0: break
            a = res.x[:n_p] - res.x[n_p:2*n_p]
            sp = np.where(np.abs(a) > 1e-6)[0]
            if len(sp) < best_m:
                best_m = len(sp)
                best_cand = [pairs[i] for i in sp]
                print(f"  Signed-IRL1 trial {trial} it {it}: FOUND {len(sp)} pairs (dim={2*len(sp)+1}) passing signed star!", flush=True)
            w_new = 1.0 / (np.abs(a) + 1e-3)
            w[:n_p] = w_new; w[n_p:2*n_p] = w_new
        if best_m <= 8:
            break
    if best_cand and 2 * len(best_cand) + 1 <= 19:
        test_c7_4_bicliques(best_cand, True)


def test_c7_4_bicliques(supp, use0):
    """Sample 200 diverse bicliques (A, B) of C_7^4 with 0 in A (including splits of {0,1}^4 and random maximal bicliques)
    and test whether phi_S separates all of them!"""
    # Neighbors of 0 in Z_7^4
    N0 = [o for o in itertools.product((-1, 0, 1), repeat=4) if any(o)]
    def adj(u, v):
        return u != v and all((u[k] - v[k]) % 7 in (0, 1, 6) for k in range(4))
    def cn_set(S):
        # intersection of closed-minus-self neighborhoods of S
        # Since S contains 0 (or is subset of N0), candidate pool is {-2,-1,0,1,2}^4
        res = []
        for x in itertools.product((-2, -1, 0, 1, 2), repeat=4):
            if all(adj(x, s) for s in S):
                res.append(x)
        return res
    def phi(pts):
        arr = np.array(pts, dtype=float)
        cols = []
        for s in supp:
            ang = 2.0 * np.pi * (arr @ np.array(s, dtype=float)) / 7.0
            cols.append(np.cos(ang)); cols.append(np.sin(ang))
        if use0:
            cols.append(np.ones(len(pts)))
        return np.column_stack(cols)
    def sep(A, B):
        PA, PB = phi(A), phi(B)
        M = np.vstack([-PA, PB])
        res = linprog(np.zeros(PA.shape[1]), A_ub=M, b_ub=-np.ones(len(M)),
                      bounds=[(None, None)] * PA.shape[1], method="highs")
        return res.status == 0

    rng = np.random.default_rng(123)
    fails = 0
    tested = 0
    # Test random maximal bicliques generated by taking 0 + random subset of {-1,0,1}^4, taking B = CN(A), A = CN(B)
    for t in range(150):
        sz = int(rng.integers(1, 7))
        seed_B = [N0[i] for i in rng.choice(len(N0), size=sz, replace=False)]
        A = cn_set(seed_B)
        if not A: continue
        B = cn_set(A)
        if not B: continue
        tested += 1
        if not sep(A, B):
            fails += 1
            if fails == 1:
                print(f"    -> FAILED biclique (|A|={len(A)}, |B|={len(B)}) on support len={len(supp)} use0={use0}!", flush=True)
    # Also test splits of the 16-clique {0,1}^4!
    Q = list(itertools.product((0, 1), repeat=4))
    q_fails = 0
    for t in range(100):
        mask = rng.integers(0, 2, size=16)
        if mask.sum() in (0, 16): continue
        A = [Q[i] for i in range(16) if mask[i] == 1]
        B = [Q[i] for i in range(16) if mask[i] == 0]
        if not sep(A, B):
            q_fails += 1
    print(f"    Biclique check (dim={2*len(supp)+int(use0)}): max-bic fails={fails}/{tested}, 16-clique split fails={q_fails}/100", flush=True)
    return fails == 0 and q_fails == 0


def test_k11_c7c_and_c7c3():
    print("\n=== 2) Invariant svc MILP on K_{11/3} x C_7^c (77v, (svc+1)^2=9) ===", flush=True)
    e1 = [0, 3, 4, 5, 6, 7, 8]
    e2 = [0, 2, 3, 4, 5]
    E = []
    seen = set()
    for a in e1:
        for b in e2:
            if a == 0 and b == 0: continue
            if (a, b) in seen: continue
            seen.add((a, b)); seen.add(((-a) % 11, (-b) % 7))
            E.append((a, b))
    pairs = []
    seen_p = set()
    for a in range(11):
        for b in range(7):
            if a == 0 and b == 0: continue
            if (a, b) in seen_p: continue
            seen_p.add((a, b)); seen_p.add(((-a) % 11, (-b) % 7))
            pairs.append((a, b))
    M = np.zeros((len(E), len(pairs)))
    for i, (ea, eb) in enumerate(E):
        for j, (sa, sb) in enumerate(pairs):
            M[i, j] = 2.0 * np.cos(2.0 * np.pi * (ea * sa / 11.0 + eb * sb / 7.0))
    n_p = len(pairs)
    U = 1e4
    nv = 2 * n_p
    obj = np.zeros(nv); obj[n_p:] = 2.0
    integ = np.zeros(nv); integ[n_p:] = 1
    lb = np.zeros(nv); ub = np.full(nv, U); ub[n_p:] = 1.0
    A1 = np.hstack([M, np.zeros((len(E), n_p))])
    A2 = np.hstack([np.eye(n_p), -U * np.eye(n_p)])
    mr = milp(obj, integrality=integ, bounds=Bounds(lb, ub),
              constraints=LinearConstraint(np.vstack([A1, A2]), -np.inf, np.concatenate([-np.ones(len(E)), np.zeros(n_p)])),
              options={"time_limit": 30.0})
    ys = np.where(mr.x[n_p:] > 0.5)[0] if mr.x is not None else []
    print(f"  K_11/3 x C_7^c: |E/+-|={len(E)}, |pairs|={n_p}, MILP status={mr.status}, min_inv_dim={mr.fun}, pairs={[pairs[i] for i in ys]}", flush=True)

    print("\n=== 3) Invariant svc IRL1/MILP on (C_7^c)^3 (343v, omega=27, (svc+1)^3=27) ===", flush=True)
    e = [0, 2, 3, 4, 5]
    E3 = []
    seen = set()
    for z in itertools.product(e, repeat=3):
        if not any(z) or z in seen: continue
        seen.add(z); seen.add(tuple((-x) % 7 for x in z))
        E3.append(z)
    p3 = []
    seen_p = set()
    for s in itertools.product(range(7), repeat=3):
        if not any(s) or s in seen_p: continue
        seen_p.add(s); seen_p.add(tuple((-x) % 7 for x in s))
        p3.append(s)
    M3 = 2.0 * np.cos(2.0 * np.pi * (np.array(E3, dtype=float) @ np.array(p3, dtype=float).T) / 7.0)
    n_p3 = len(p3)
    rng = np.random.default_rng(1)
    best_np = 999
    for tr in range(25):
        w = rng.uniform(0.5, 1.5, n_p3)
        for it in range(12):
            r = linprog(w, A_ub=M3, b_ub=-np.ones(len(E3)), bounds=[(0, None)] * n_p3, method="highs")
            if r.status != 0: break
            sp = np.where(r.x > 1e-7)[0]
            if len(sp) < best_np:
                best_np = len(sp)
                print(f"  (C_7^c)^3 IRL1 trial {tr} it {it}: {len(sp)} pairs (dim={2*len(sp)})", flush=True)
            w = 1.0 / (r.x + 1e-3)
    # Also run HiGHS MILP (60s cap) on (C_7^c)^3!
    U = 1e4
    nv = 2 * n_p3
    obj = np.zeros(nv); obj[n_p3:] = 2.0
    integ = np.zeros(nv); integ[n_p3:] = 1
    lb = np.zeros(nv); ub = np.full(nv, U); ub[n_p3:] = 1.0
    A1 = np.hstack([M3, np.zeros((len(E3), n_p3))])
    A2 = np.hstack([np.eye(n_p3), -U * np.eye(n_p3)])
    mr3 = milp(obj, integrality=integ, bounds=Bounds(lb, ub),
               constraints=LinearConstraint(np.vstack([A1, A2]), -np.inf, np.concatenate([-np.ones(len(E3)), np.zeros(n_p3)])),
               options={"time_limit": 60.0})
    print(f"  (C_7^c)^3 MILP (60s): status={mr3.status} ({mr3.message}) fun={mr3.fun}", flush=True)


def test_k11_noninv_11_12():
    print("\n=== 4) Non-invariant L-BFGS svc on K_{11/3}^2 at k = 11, 12 ===", flush=True)
    p, q = 11, 3
    A1 = np.zeros((p, p), dtype=bool)
    for i in range(p):
        for j in range(p):
            d = (i - j) % p
            if q <= d <= p - q: A1[i, j] = True
    A = np.kron(A1 | np.eye(p, dtype=bool), A1 | np.eye(p, dtype=bool)).astype(bool)
    np.fill_diagonal(A, False)
    n = len(A)
    E = np.array([(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]])
    for k in (11, 12):
        rng = np.random.default_rng(100 + k)
        best = 1.0
        for r in range(8):
            def f(xflat):
                X = xflat.reshape(n, k)
                nr = np.linalg.norm(X, axis=1) + 1e-12
                U = X / nr[:, None]
                c = np.einsum("ij,ij->i", U[E[:, 0]], U[E[:, 1]])
                h = np.maximum(c + 0.01, 0.0)
                GU = np.zeros_like(U)
                np.add.at(GU, E[:, 0], 2 * h[:, None] * U[E[:, 1]])
                np.add.at(GU, E[:, 1], 2 * h[:, None] * U[E[:, 0]])
                GX = (GU - np.einsum("ij,ij->i", GU, U)[:, None] * U) / nr[:, None]
                return float(np.sum(h * h)), GX.ravel()
            res = minimize(f, rng.standard_normal(n * k), jac=True, method="L-BFGS-B", options={"maxiter": 2000})
            X = res.x.reshape(n, k); U = X / np.linalg.norm(X, axis=1)[:, None]
            mx = float(np.max(np.einsum("ij,ij->i", U[E[:, 0]], U[E[:, 1]])))
            best = min(best, mx)
            if mx < -1e-5: break
        print(f"  Non-inv K_11/3^2 k={k}: best max-cos = {best:.6f}", flush=True)


if __name__ == "__main__":
    test_c7_4_signed_star()
    test_k11_c7c_and_c7c3()
    test_k11_noninv_11_12()
