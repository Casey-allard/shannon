#!/usr/bin/env python3
"""
Fast Probe 2b:
1. Exact minrk(C_5^2) over F_3, F_5, F_7 (remember minrk_{F_2}(C_5^2) >= 7 in 0.02s!)
   Wait: can minrk_F(C_5^2) == 6 over ANY field (e.g. R or F_p)?! Let's check!
2. Exact circulant weighted inertia on C_7^2 (MILP) and W_{(1,2,3)}({0,1,2,3}) (196v) + H_{(1,1,2,2,3)} (2401v).
3. Exact 2-type (r1, r2, 0) SR_{F_2}(C_5^2) <= 6 test!
"""
import itertools
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import milp, LinearConstraint, Bounds


def make_cycle_pow(n, d):
    pts = list(itertools.product(range(n), repeat=d))
    N = len(pts)
    adj = [[False] * N for _ in range(N)]
    for i in range(N):
        for j in range(i + 1, N):
            if all((pts[i][k] - pts[j][k]) % n in (0, 1, n - 1) for k in range(d)):
                adj[i][j] = adj[j][i] = True
    return pts, adj


def test_c5sq_minrk_fields():
    print("=== 1. Exact minrk_{F_p}(C_5^2) <= 6 for p = 2, 3, 5 ===")
    pts, adj = make_cycle_pow(5, 2)
    N = 25
    I5 = [pts.index((k, (2 * k) % 5)) for k in range(5)]
    for p in [2, 3, 5]:
        m = cp_model.CpModel()
        A = [[m.NewIntVar(0, p - 1, f"a_{v}_{c}") for c in range(6)] for v in range(N)]
        B = [[m.NewIntVar(0, p - 1, f"b_{v}_{c}") for c in range(6)] for v in range(N)]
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
        for u in range(N):
            for v in range(N):
                if u != v and adj[u][v]:
                    continue
                prods = []
                for c in range(6):
                    # skip statically zero terms
                    if (u in I5 and c != I5.index(u)) or (v in I5 and c != I5.index(v)):
                        continue
                    if (u not in I5 and c < 5 and not adj[u][I5[c]]):
                        continue
                    if (v not in I5 and c < 5 and not adj[v][I5[c]]):
                        continue
                    z = m.NewIntVar(0, (p - 1) ** 2, f"p_{u}_{v}_{c}")
                    m.AddMultiplicationEquality(z, [A[u][c], B[v][c]])
                    prods.append(z)
                q = m.NewIntVar(0, 6 * (p - 1), f"q_{u}_{v}")
                if u == v:
                    r = m.NewIntVar(1, p - 1, f"r_{u}_{v}")
                    m.Add(sum(prods) == p * q + r)
                else:
                    m.Add(sum(prods) == p * q)
        s = cp_model.CpSolver()
        s.parameters.max_time_in_seconds = 20.0
        s.parameters.num_search_workers = 4
        st = s.Solve(m)
        print(f"  minrk_{{F_{p}}}(C_5^2) <= 6? status={s.StatusName(st)} ({s.WallTime():.3f}s)")
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            Av = np.array([[s.Value(A[u][c]) for c in range(6)] for u in range(N)])
            Bv = np.array([[s.Value(B[u][c]) for c in range(6)] for u in range(N)])
            M = (Av @ Bv.T) % p
            for u in range(N):
                assert M[u, u] != 0
                for v in range(N):
                    if u != v and not adj[u][v]:
                        assert M[u, v] == 0
            print(f"    VERIFIED rank-6 fitting matrix of C_5^2 over F_{p}!!")


def test_weighted_inertia_exact():
    print("\n=== 2. Exact Weighted Inertia (C_7^2, W_196, H_2401) ===")
    # C_7^2 Hermitian-circulant exact MILP
    pts2 = list(itertools.product(range(7), repeat=2))
    pairs2 = [(1, 0), (0, 1), (1, 1), (1, 6)]
    X2 = np.array(pts2, dtype=float)
    P2 = np.array(pairs2, dtype=float)
    ang2 = 2.0 * np.pi / 7.0 * (X2 @ P2.T)
    Phi2 = np.hstack([2.0 * np.cos(ang2), 2.0 * np.sin(ang2)])  # 49 x 8
    N2 = 49
    M_big = 2000.0
    c = np.concatenate([np.zeros(8), -np.ones(N2)])
    integrality = np.concatenate([np.zeros(8), np.ones(N2)])
    lb = np.concatenate([-100.0 * np.ones(8), np.zeros(N2)])
    ub = np.concatenate([100.0 * np.ones(8), np.ones(N2)])
    A_ub = np.hstack([-Phi2, M_big * np.eye(N2)])
    b_ub = (M_big - 1.0) * np.ones(N2)
    res = milp(c=c, integrality=integrality, bounds=Bounds(lb, ub),
               constraints=LinearConstraint(A_ub, -np.inf, b_ub),
               options={"time_limit": 15.0})
    if res.x is not None:
        w = res.x[:8]
        eigs = Phi2 @ w
        n_pos = int(np.sum(eigs > 1e-6))
        print(f"  C_7^2 Hermitian-circulant MILP ({res.message}): max strict-pos={n_pos} => min n_{{<=0}}={N2 - n_pos}")
        print(f"    w = {np.round(w, 4)}")

    # W_{(1,2,3)}({0,1,2,3}) (196v, 49 4x4 blocks)
    a = (1, 2, 3)
    R = [0, 1, 2, 3]
    H_pts = list(itertools.product(range(7), repeat=2))
    H_idx = {h: i for i, h in enumerate(H_pts)}
    inv3 = pow(3, -1, 7)
    def full_pt(h, r):
        return (h[0], h[1], ((r - a[0]*h[0] - a[1]*h[1]) * inv3) % 7)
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
    H_arr = np.array(H_pts, dtype=float)
    exp_mat = np.exp(-2j * np.pi / 7.0 * (H_arr @ H_arr.T))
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
    def eval_w196(wre, wim):
        M = np.tensordot(wre, B_re, axes=1) + np.tensordot(wim, B_im, axes=1)
        evs = np.linalg.eigvalsh(M).ravel()
        return min(int(np.sum(evs >= -1e-8)), int(np.sum(evs <= 1e-8)))

    adj_in = eval_w196(np.ones(n_orb), np.zeros(n_orb))
    rng = np.random.default_rng(7)
    best_w = adj_in
    for trial in range(10):
        cr = np.ones(n_orb) if trial == 0 else rng.normal(size=n_orb)
        ci = np.zeros(n_orb) if trial == 0 else rng.normal(size=n_orb)
        cur = eval_w196(cr, ci)
        for step in [0.5, 0.2, 0.05, 0.01]:
            for _ in range(400):
                nr = cr + step * rng.normal(size=n_orb)
                ni = ci + step * rng.normal(size=n_orb)
                val = eval_w196(nr, ni)
                if val <= cur:
                    cur = val; cr = nr; ci = ni
                    if val < best_w:
                        best_w = val
    print(f"  W_{{196}} (alpha=32, theta=36.517): adj inertia={adj_in}, best Hermitian-block inertia={best_w}")

    # H_{(1,1,2,2,3)} (2401v, pure abelian Cayley on Z_7^4, 17 antipodal pairs -> 34 Hermitian params!)
    a5 = (1, 1, 2, 2, 3)
    inv3 = pow(3, -1, 7)
    H4 = list(itertools.product(range(7), repeat=4))
    pairs5 = []
    seen5 = set()
    for dt in itertools.product((0, 1, 6), repeat=5):
        if dt == (0, 0, 0, 0, 0):
            continue
        if sum(a5[k] * dt[k] for k in range(5)) % 7 == 0:
            h = dt[:4]
            if h not in seen5:
                neg = tuple((-x) % 7 for x in h)
                seen5.add(h); seen5.add(neg)
                pairs5.append(h)
    assert len(pairs5) == 17
    X4 = np.array(H4, dtype=float)
    P4 = np.array(pairs5, dtype=float)
    ang4 = 2.0 * np.pi / 7.0 * (X4 @ P4.T)
    Phi4 = np.hstack([2.0 * np.cos(ang4), 2.0 * np.sin(ang4)])
    adj_h = Phi4 @ np.concatenate([np.ones(17), np.zeros(17)])
    adj_in_h = min(int(np.sum(adj_h >= -1e-8)), int(np.sum(adj_h <= 1e-8)))
    best_h = adj_in_h
    for trial in range(5):
        w = np.concatenate([np.ones(17), np.zeros(17)]) if trial == 0 else rng.normal(size=34)
        cur = min(int(np.sum(Phi4 @ w >= -1e-8)), int(np.sum(Phi4 @ w <= 1e-8)))
        for step in [0.4, 0.15, 0.04]:
            for _ in range(300):
                nw = w + step * rng.normal(size=34)
                ev = Phi4 @ nw
                val = min(int(np.sum(ev >= -1e-8)), int(np.sum(ev <= 1e-8)))
                if val <= cur:
                    cur = val; w = nw
                    if val < best_h:
                        best_h = val
    print(f"  H_{{2401}} (alpha in [308,378], theta=theta'=401.943): adj inertia={adj_in_h}, best Hermitian-circulant inertia={best_h}")


if __name__ == "__main__":
    test_c5sq_minrk_fields()
    test_weighted_inertia_exact()
