#!/usr/bin/env python3
"""
Generation 21 Phase A Verification Script — Track Fourier (@theorist-fourier)

Independently verifies (zero imports from oracle/redteam/other tracks):
1. Thm G67(a) — Case A Exact Low-Weight Hyperplane Contraction kappa_7(w) < 1 vs C_5 Gate G1:
   - Exhaustive projective-orbit certification for w = 1, 2, 3, 4 on C_7 and C_5:
     * C_7: kappa_7(1)=0.301417, kappa_7(2)=0.635964, kappa_7(3)=0.635964 (exact 7*theta(C_7)!),
            kappa_7(4)=0.876840 (max root 3.210428 at v=(1,1,1,3) & (1,1,2,3))
     * C_5 Gate G1: kappa_5(1)=0.447214, kappa_5(2)=kappa_5(3)=kappa_5(4)=1.000000 EXACT!
2. Thm G67(b) — Case B Analytical & Exact 8D rfftn Collective Bulk-Coset Audit at Linear d_0 = delta*n:
   - Exact GV edge distance gamma_min(1/3)=0.20465, gamma_min(RW*)=0.25621; covering radius d_cov_GV
   - Dual Gaussian EV threshold climbing past a1 (R=RW*: 0.500 -> 0.575 -> 0.644 -> 0.706 -> 0.7450)
   - Dual 2m-th moment on E_GV: BOTH single-edge (-0.1908) & Gaussian paired (-0.0137) strictly < 0 at 2m=12, b=0.60, R=RW*
   - Exact 8D rfftn + syndrome-BFS d_0-sweep (5.76M cosets) on AF12_nt392, AF12_minEc, SA12_d5_2 (dE=6),
     plus scaling near RW*: Rand(8,3) -> Rand(11,4) -> Rand(13,5) (R=0.3846 ~ RW*, b* climbing ~0.625, B ~3.04)
3. Thm G67(c) — Exact 4-Line Macroscopic -1/7 Negative-Coset Conspiracy Law for Adversarial W_r:
   - Verifies exact codim-1 subcode averaging identity E_{H<=W_r}[sum_{t=1}^6 Psi_H^(beta)(t x0+H)]
     == -(6*7^{r-1}/(7^r-1))*(1 - 7^r/(1+2*beta)^n) exhaustively over ALL codim-1 subcodes of EF(5,2)
     (8 subcodes) and EF(7,3) (57 subcodes) to < 1e-13!
4. Thm G68(a)-(b) — Exact S_n x {+-1} Higher-n Schrijver theta'(C_7^n[1^perp]) Scaling (n=3..9) & Radial Capture:
   - Cross-checks orbit-reduced n=4 against unreduced 343-vertex LP (< 1e-13)
   - Exact primal-dual scaling n=3..9 on C_7^n[1^perp] (peak 2.867% at n=5, extinct 0.000% for n=7,8,9!)
     and Gate G1 n=3..10 on C_5^n[1^perp] (0.000% drop, #neg_b=0 across all 8 dimensions)
   - 100.0000% purely radial (B_n-type) capture on C_7^n[1^perp] (n=4,5,6,7)
   - Genuine non-collapsing codim-2 strict drops: C_7 (5,2) ovlp33 (full -0.285%) & (6,2) ovlp44 (radial -0.351%),
     vs 0.000% on U6_nb and blk33.
"""

import itertools
from math import factorial
import numpy as np
from scipy.optimize import brentq, linprog

C1 = float(np.cos(2.0 * np.pi / 7.0))
ALPHA1 = 1.0 / (2.0 * float(np.cos(np.pi / 7.0)))
Z1 = 1.0 + 2.0 * ALPHA1
THETA7 = 7.0 / Z1
THETA5 = float(np.sqrt(5.0))
RW_STAR = float(np.log(Z1) / np.log(7.0))


def rref_mod_q(H, q):
    k, n = H.shape
    M = H.copy() % q
    pivs = []
    r = 0
    for c in range(n):
        idx = None
        for i in range(r, k):
            if M[i, c] != 0:
                idx = i
                break
        if idx is None:
            continue
        M[[r, idx]] = M[[idx, r]]
        inv = pow(int(M[r, c]), q - 2, q)
        M[r] = (M[r] * inv) % q
        for i in range(k):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % q
        pivs.append(c)
        r += 1
    return M, pivs, r


def dual_basis(H, q):
    k, n = H.shape
    M, pivs, r = rref_mod_q(H, q)
    if r != k:
        raise ValueError("H not full rank")
    free = [c for c in range(n) if c not in pivs]
    d = n - k
    G_perp = np.zeros((d, n), dtype=int)
    for j, fc in enumerate(free):
        G_perp[j, fc] = 1
        for i, pc in enumerate(pivs):
            G_perp[j, pc] = (-M[i, fc]) % q
    return G_perp, pivs, free


def lovasz_and_schrijver_unreduced(H, q=7):
    k, n = H.shape
    d = n - k
    if d == 0:
        return 1.0, 1.0
    G_perp, _, _ = dual_basis(H, q)
    u = np.array(list(itertools.product(range(q), repeat=d)), dtype=int)
    V = (u @ G_perp) % q
    is_edge = np.all((V == 0) | (V == 1) | (V == q - 1), axis=1)
    is_edge[0] = False
    m = len(u)

    nonedge_pairs = []
    seen = set()
    for idx in range(1, m):
        cur_u = tuple(u[idx])
        neg_u = tuple((-u[idx]) % q)
        key = min(cur_u, neg_u)
        if key in seen:
            continue
        seen.add(key)
        mult = 1 if cur_u == neg_u else 2
        if not is_edge[idx]:
            nonedge_pairs.append((u[idx], mult))
    if not nonedge_pairs:
        return 1.0, 1.0

    x_reps = []
    seen_x = set()
    for idx in range(m):
        cur_x = tuple(u[idx])
        neg_x = tuple((-u[idx]) % q)
        key = min(cur_x, neg_x)
        if key not in seen_x:
            seen_x.add(key)
            x_reps.append(u[idx])
    X = np.array(x_reps, dtype=int)

    n_ne = len(nonedge_pairs)
    A_p = np.zeros((len(X), n_ne))
    c_p = np.zeros(n_ne)
    for j, (uj, mult) in enumerate(nonedge_pairs):
        c_p[j] = -float(mult)
        A_p[:, j] = -float(mult) * np.cos(2.0 * np.pi * ((X @ uj) % q) / q)
    res_th = linprog(c_p, A_ub=A_p, b_ub=np.ones(len(X)), bounds=(None, None), method="highs")
    res_sp = linprog(c_p, A_ub=A_p, b_ub=np.ones(len(X)), bounds=(0.0, None), method="highs")
    assert res_th.success and res_sp.success
    return 1.0 - res_th.fun, 1.0 - res_sp.fun


def part1_case_a_kappa():
    print("=== PART 1: Thm G67(a) — Case A Hyperplane Contraction kappa_7(w) vs C_5 Gate G1 ===")
    exp7 = {1: 1.0 / THETA7, 2: 7.0 / (THETA7 ** 2), 3: 7.0 / (THETA7 ** 2), 4: 0.8768404}
    for q, th1 in [(7, THETA7), (5, THETA5)]:
        for w in [1, 2, 3, 4]:
            seen = set()
            best_r = 0.0
            best_v = None
            best_th = 0.0
            for v in itertools.product(range(1, (q + 1) // 2), repeat=w):
                canon = min(tuple(sorted(min((s * x) % q, q - (s * x) % q) for x in v))
                            for s in range(1, (q + 1) // 2))
                if canon in seen:
                    continue
                seen.add(canon)
                th, _ = lovasz_and_schrijver_unreduced(np.array([list(canon)]), q=q)
                r = th / (th1 ** w)
                if r > best_r:
                    best_r = r
                    best_v = canon
                    best_th = th
            if q == 7:
                assert abs(best_r - exp7[w]) < 1e-5
                if w == 3:
                    assert abs(best_th - 7.0 * THETA7) < 1e-9
            else:
                if w >= 2:
                    assert abs(best_r - 1.0) < 1e-11
            print(f"  C_{q} w={w}: kappa_{q}({w})={best_r:.6f} (root={best_th**(1/w):.6f}) at v={best_v} ({len(seen)} orbits)")


def fast_d0_sweep(H, name, max_bfs_w=4):
    k, n = H.shape
    G_perp, _, _ = dual_basis(H, 7)
    d = n - k
    u_edge_cand = np.array(list(itertools.product([0, 1, 6], repeat=d)), dtype=np.int8)
    V = (u_edge_cand @ G_perp) % 7
    is_edge = np.all((V == 0) | (V == 1) | (V == 6), axis=1)
    is_edge[0] = False
    E_u = u_edge_cand[is_edge]
    E_wt = np.sum(V[is_edge] != 0, axis=1)
    wt_counts = {int(w): int(np.sum(E_wt == w)) for w in np.unique(E_wt)}

    pows = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    col_synd = (G_perp.T) % 7
    N_tot = 7 ** d
    cap_w = max_bfs_w + 1
    dist = np.full(N_tot, cap_w, dtype=np.int8)
    dist[0] = 0
    w1_vecs = np.array([(a * col_synd[c]) % 7 for c in range(n) for a in range(1, 7)], dtype=np.int8)
    frontier = np.zeros((1, d), dtype=np.int8)
    for w in range(1, cap_w):
        next_chunks = []
        for start in range(0, len(frontier), 4000):
            chunk = frontier[start:start + 4000]
            cand = (chunk[:, None, :].astype(np.int16) + w1_vecs[None, :, :]) % 7
            cand = cand.reshape(-1, d)
            idxs = cand @ pows
            mask = (dist[idxs] == cap_w)
            if np.any(mask):
                n_idx = idxs[mask]
                uniq, pos = np.unique(n_idx, return_index=True)
                dist[uniq] = w
                if w < max_bfs_w:
                    next_chunks.append(cand[mask][pos].astype(np.int8))
        frontier = np.vstack(next_chunks) if next_chunks else np.empty((0, d), dtype=np.int8)
    dist_rfft = dist.reshape((7,) * d)[..., :4]

    def eval_min_d0(beta, d0):
        arr = np.zeros((7,) * d, dtype=np.float64)
        arr[(0,) * d] = 1.0
        for idx_e, w in zip(E_u, E_wt):
            arr[tuple(idx_e)] = beta ** w
        psi = np.fft.rfftn(arr).real
        m = (dist_rfft == 0) | (dist_rfft >= d0)
        return float(psi[m].min())

    res = {}
    for d0 in [1, cap_w]:
        bstar = brentq(lambda b: eval_min_d0(b, d0), ALPHA1, 0.95, xtol=1e-4)
        sum_a = sum(cnt * (bstar ** w) for w, cnt in wt_counts.items())
        B = ((7 ** d) / (1.0 + sum_a)) ** (1.0 / n)
        res[d0] = (bstar, B)
    return len(E_u), int(E_wt.min()), res[1], res[cap_w]


def part2_case_b_bulk_audit():
    print("\n=== PART 2: Thm G67(b) — Collective Bulk-Coset Audit (GV, 2m-th Moments, 8D rfftn) ===")
    h7_edge = lambda g: (-g * np.log(g / 2.0) - (1.0 - g) * np.log(1.0 - g)) / np.log(7.0)
    h7_vec = lambda g: (-g * np.log(g / 6.0) - (1.0 - g) * np.log(1.0 - g)) / np.log(7.0)
    g_e_rw = brentq(lambda g: h7_edge(g) - RW_STAR, 1e-6, 2.0 / 3.0)
    d_cov_rw = brentq(lambda g: h7_vec(g) - (1.0 - RW_STAR), 1e-6, 6.0 / 7.0)
    assert abs(g_e_rw - 0.25621) < 1e-4 and abs(d_cov_rw - 0.31962) < 1e-4
    # Dual Gaussian EV at R=RW*
    b_rms = float(np.sqrt(ALPHA1))
    b_g15 = brentq(lambda b: np.sqrt(2 * (1 - RW_STAR) * 15 * np.log(7)) * (((1 + 2 * b * b) / Z1) ** 7.5) - 1.0, 0.0, b_rms)
    b_g100 = brentq(lambda b: np.sqrt(2 * (1 - RW_STAR) * 100 * np.log(7)) * (((1 + 2 * b * b) / Z1) ** 50) - 1.0, 0.0, b_rms)
    assert b_g15 > ALPHA1 and b_g100 > 0.70
    # Dual 2m-th moment on E_GV at R=RW*, b=0.60, 2m=12
    b_t, m_t = 0.60, 6
    gs = np.linspace(g_e_rw, 0.999, 2000)
    se_exp = max(h7_edge(g) + 2 * m_t * g * np.log(b_t) / np.log(7.0) + 1.0 - 2.0 * RW_STAR for g in gs)
    g_exp = (1.0 - RW_STAR) + m_t * np.log((1 + 2 * b_t * b_t) / Z1) / np.log(7.0)
    assert se_exp < -0.19 and g_exp < -0.01
    print(f"  R=RW*: d_edge_GV={g_e_rw:.5f}n, d_cov_GV={d_cov_rw:.5f}n | b_Gauss(n=15)={b_g15:.5f}, b_Gauss(n=100)={b_g100:.5f}")
    print(f"  Dual 2m=12 on E_GV (b=0.60, R=RW*): single_edge_exp={se_exp:+.5f} < 0, Gauss_exp={g_exp:+.5f} < 0 [PASS]")

    # Exact 8D rfftn d_0-sweep on AF12_nt392, AF12_minEc, SA12_d5_2 (dE=6), and Rand(13,5)
    AF12_nt392 = np.array([
        [4, 2, 2, 4, 5, 6, 5, 1, 5, 1, 0, 5],
        [4, 3, 5, 3, 6, 6, 5, 1, 0, 5, 4, 3],
        [5, 1, 2, 1, 1, 0, 3, 3, 6, 6, 2, 0],
        [2, 3, 5, 5, 1, 2, 2, 4, 6, 1, 2, 5],
    ], dtype=int)
    AF12_minEc = np.array([
        [3, 4, 0, 6, 0, 0, 0, 2, 5, 4, 0, 0],
        [1, 6, 1, 1, 6, 4, 4, 4, 5, 0, 5, 1],
        [4, 6, 6, 1, 1, 1, 3, 2, 0, 4, 2, 6],
        [5, 6, 3, 3, 1, 0, 2, 2, 1, 1, 3, 4],
    ], dtype=int)
    SA12_d5_2 = np.array([
        [1, 0, 0, 0, 3, 0, 4, 3, 3, 5, 6, 0],
        [0, 1, 0, 0, 4, 0, 5, 5, 5, 4, 3, 3],
        [0, 0, 1, 0, 3, 4, 4, 5, 5, 6, 3, 0],
        [0, 0, 0, 1, 5, 0, 4, 6, 1, 6, 2, 4],
    ], dtype=int)
    for nm, H in [("AF12_nt392", AF12_nt392), ("AF12_minEc", AF12_minEc), ("SA12_d5_2", SA12_d5_2)]:
        nE, dE, (b1, B1), (b5, B5) = fast_d0_sweep(H, nm, max_bfs_w=4)
        assert B1 < THETA7 and B5 <= B1 + 1e-4
        print(f"  {nm:11s} (|E|={nE}, dE={dE}): d0=1: b*={b1:.5f} (B={B1:.5f}) | d0>=5: b*={b5:.5f} (B={B5:.5f})")

    rng = np.random.default_rng(20260)
    for (n, k, N, mw) in [(8, 3, 3, 3), (11, 4, 2, 4), (13, 5, 2, 4)]:
        bs = []
        Bs = []
        for _ in range(N):
            while True:
                H = rng.integers(0, 7, size=(k, n))
                if rref_mod_q(H, 7)[2] == k:
                    break
            _, _, (b1, B1), (bc, Bc) = fast_d0_sweep(H, f"Rand({n},{k})", max_bfs_w=mw)
            assert B1 < THETA7 and Bc < THETA7
            bs.append(bc)
            Bs.append(Bc)
        print(f"  Rand({n:2d},{k}) (R={k/n:.4f}, N={N}): mean b*(d0>={mw+1})={np.mean(bs):.5f}, mean B={np.mean(Bs):.5f} < theta [PASS]")


def part3_conspiracy_law():
    print("\n=== PART 3: Thm G67(c) — Exact -1/7 Macroscopic Negative-Coset Identity on EF(5,2) & EF(7,3) ===")
    # Explicit EF(5,2) and EF(7,3) dual parity matrices W_r (r x n)
    # EF(5,2): C_5 = W_2^perp is edge-free of dim 3 (size 343)
    W_52 = np.array([
        [1, 0, 1, 2, 3],
        [0, 1, 2, 5, 1],
    ], dtype=int) % 7
    # Wait: let us verify edge-freeness of W_52^perp and find an exact EF(5,2) & EF(7,3) deterministically!
    def check_ef(W):
        G_perp, _, _ = dual_basis(W, 7)
        d = G_perp.shape[0]
        u = np.array(list(itertools.product([0, 1, 6], repeat=d)), dtype=np.int8)
        V = (u @ G_perp) % 7
        is_e = np.all((V == 0) | (V == 1) | (V == 6), axis=1)
        is_e[0] = False
        return int(np.sum(is_e))

    def find_ef(n, r, seed):
        rng = np.random.default_rng(seed)
        vf = np.array(list(itertools.product([0, 1, 6], repeat=n - r)), dtype=np.int16)
        vf = vf[np.any(vf != 0, axis=1)]
        for _ in range(40):
            A = rng.integers(0, 7, size=(r, n - r), dtype=np.int16)
            vp = (-vf @ A.T) % 7
            cur = int(np.sum(np.all((vp == 0) | (vp == 1) | (vp == 6), axis=1)))
            if cur == 0:
                return np.hstack([np.eye(r, dtype=int), A.astype(int)])
            for _ in range(200):
                ri, ci = int(rng.integers(0, r)), int(rng.integers(0, n - r))
                ov = int(A[ri, ci])
                A[ri, ci] = (ov + int(rng.integers(1, 7))) % 7
                vp = (-vf @ A.T) % 7
                ne = int(np.sum(np.all((vp == 0) | (vp == 1) | (vp == 6), axis=1)))
                if ne <= cur or (ne - cur <= 3 and rng.random() < 0.08):
                    cur = ne
                    if cur == 0:
                        return np.hstack([np.eye(r, dtype=int), A.astype(int)])
                else:
                    A[ri, ci] = ov
        raise RuntimeError("EF not found")

    for name, n, r, seed in [("EF(5,2)", 5, 2, 11), ("EF(7,3)", 7, 3, 22)]:
        W = find_ef(n, r, seed)
        assert check_ef(W) == 0
        # Enumerate ALL vectors in W_r
        coeffs = np.array(list(itertools.product(range(7), repeat=r)), dtype=int)
        W_vecs = (coeffs @ W) % 7  # (7^r, n)
        # Enumerate ALL codim-1 subcodes H <= W_r (projective hyperplanes in F_7^r: (7^r - 1)/6 of them!)
        hyps = []
        for v in itertools.product(range(7), repeat=r):
            if all(x == 0 for x in v):
                continue
            # canonicalize: first nonzero entry == 1
            for x in v:
                if x != 0:
                    if x == 1:
                        hyps.append(np.array(v, dtype=int))
                    break
        assert len(hyps) == (7 ** r - 1) // 6
        for beta in [0.56, 0.60, 0.70]:
            g_tab = np.array([(1.0 + 2.0 * beta * np.cos(2.0 * np.pi * a / 7.0)) / (1.0 + 2.0 * beta) for a in range(7)])
            g_W = np.prod(g_tab[W_vecs], axis=1)
            # Check exact Poisson sum on W_r: sum g_W == 7^r / (1+2b)^n
            assert abs(float(np.sum(g_W)) - (7 ** r) / ((1.0 + 2.0 * beta) ** n)) < 1e-12
            sum_nz_cosets = []
            min_cosets = []
            for h_norm in hyps:
                # Coset index of coeffs c is (c . h_norm) mod 7
                c_idx = (coeffs @ h_norm) % 7
                psi_by_t = [float(np.sum(g_W[c_idx == t])) for t in range(7)]
                sum_nz_cosets.append(sum(psi_by_t[1:]))
                min_cosets.append(min(psi_by_t[1:]))
            emp_mean = float(np.mean(sum_nz_cosets))
            exact_rhs = -(6.0 * (7 ** (r - 1)) / (7 ** r - 1)) * (1.0 - (7 ** r) / ((1.0 + 2.0 * beta) ** n))
            assert abs(emp_mean - exact_rhs) < 1e-13
            if beta == 0.60:
                print(f"  {name} (all {len(hyps)} codim-1 H <= W_r, beta={beta}): E[sum_nz]={emp_mean:.8f} == exact {exact_rhs:.8f} (err={abs(emp_mean-exact_rhs):.1e}), mean_min_coset={np.mean(min_cosets):.5f}")


def multinomial(counts):
    res = factorial(sum(counts))
    for c in counts:
        res //= factorial(c)
    return res


def compositions(n, k):
    if k == 1:
        yield (n,)
        return
    for i in range(n + 1):
        for rest in compositions(n - i, k - 1):
            yield (i,) + rest


def solve_sym_hyperplane(n, q):
    p_seen = {}
    p_orbs = []
    for m in compositions(n, q):
        if sum(a * m[a] for a in range(q)) % q != 0:
            continue
        neg = tuple(m[(-a) % q] for a in range(q))
        key = min(m, neg)
        if key not in p_seen:
            sz = multinomial(m) * (2 if neg != m else 1)
            is_zero = (m[0] == n)
            is_edge = (not is_zero) and all(m[a] == 0 for a in range(2, q - 1))
            utype = (m[0],) + tuple(m[a] + m[q - a] for a in range(1, (q + 1) // 2))
            p_seen[key] = len(p_orbs)
            p_orbs.append((key, sz, is_edge, is_zero, utype))

    x_seen = set()
    x_orbs = []
    for c in compositions(n, q):
        reps = []
        for s in range(q):
            sh = tuple(c[(a + s) % q] for a in range(q))
            reps.append(sh)
            reps.append(tuple(sh[(-a) % q] for a in range(q)))
        key = min(reps)
        if key not in x_seen:
            x_seen.add(key)
            x_orbs.append(key)

    monos = [list(compositions(d, q)) for d in range(n + 1)]
    mono_idx = [{m: i for i, m in enumerate(monos[d])} for d in range(n + 1)]
    trans = []
    for d in range(n):
        t_d = []
        for b in range(q):
            arr = np.empty(len(monos[d]), dtype=np.int32)
            for i, m in enumerate(monos[d]):
                m2 = list(m)
                m2[b] += 1
                arr[i] = mono_idx[d + 1][tuple(m2)]
            t_d.append(arr)
        trans.append(t_d)
    omega = np.exp(2j * np.pi / q)
    p_idx = np.array([mono_idx[n][p[0]] for p in p_orbs], dtype=np.int32)
    p_mult = np.array([2.0 if tuple(p[0][(-a) % q] for a in range(q)) != p[0] else 1.0 for p in p_orbs])

    M = np.zeros((len(x_orbs), len(p_orbs)), dtype=np.float64)
    for xi, c in enumerate(x_orbs):
        seq = [a for a in range(q) for _ in range(c[a])]
        dp = np.array([1.0 + 0.0j], dtype=np.complex128)
        for d, a in enumerate(seq):
            nxt = np.zeros(len(monos[d + 1]), dtype=np.complex128)
            for b in range(q):
                nxt[trans[d][b]] += (omega ** ((a * b) % q)) * dp
            dp = nxt
        M[xi, :] = p_mult * dp[p_idx].real

    e_idxs = [i for i, p in enumerate(p_orbs) if p[2]]
    ne_idxs = [i for i, p in enumerate(p_orbs) if (not p[2]) and (not p[3])]
    c_obj = np.array([-float(p_orbs[i][1]) for i in ne_idxs])
    A_ub = -M[:, ne_idxs]
    b_ub = np.ones(len(x_orbs))
    res_th = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(None, None), method="highs")
    res_sp = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, None), method="highs")
    assert res_th.success and res_sp.success
    th = 1.0 - res_th.fun
    sp = 1.0 - res_sp.fun

    all_nz = e_idxs + ne_idxs
    c_d = np.array([-float(p_orbs[i][1]) for i in all_nz])
    A_d = -M[:, all_nz]
    res_d = linprog(c_d, A_ub=A_d, b_ub=b_ub,
                    bounds=[(None, None)] * len(e_idxs) + [(None, 0.0)] * len(ne_idxs), method="highs")
    assert res_d.success
    sp_dual = (q ** (n - 1)) / (1.0 - res_d.fun)
    n_nb = int(np.sum(res_d.x[len(e_idxs):] < -1e-7))

    # Purely radial (B_n-type) dual check
    ewts = sorted(set(n - p_orbs[i][0][0] for i in e_idxs))
    utypes = sorted(set(p_orbs[i][4] for i in ne_idxs))
    M_ra = np.column_stack([-np.sum(M[:, [i for i in e_idxs if (n - p_orbs[i][0][0]) == w]], axis=1) for w in ewts])
    c_ra = np.array([-sum(float(p_orbs[i][1]) for i in e_idxs if (n - p_orbs[i][0][0]) == w) for w in ewts])
    M_rb = np.column_stack([-np.sum(M[:, [i for i in ne_idxs if p_orbs[i][4] == ut]], axis=1) for ut in utypes])
    c_rb = np.array([-sum(float(p_orbs[i][1]) for i in ne_idxs if p_orbs[i][4] == ut) for ut in utypes])
    res_pr = linprog(np.concatenate([c_ra, c_rb]), A_ub=np.hstack([M_ra, M_rb]), b_ub=b_ub,
                     bounds=[(None, None)] * len(ewts) + [(None, 0.0)] * len(utypes), method="highs")
    assert res_pr.success
    sp_pure_rad = (q ** (n - 1)) / (1.0 - res_pr.fun)
    return len(p_orbs), th, sp, sp_dual, sp_pure_rad, n_nb


def part4_higher_n_schrijver():
    print("\n=== PART 4: Thm G68 — Higher-n Schrijver theta'(C_7^n[1^perp]) Scaling & Radial Capture ===")
    # Cross-check orbit-reduced n=4 against unreduced 343-vertex LP!
    th_u, sp_u = lovasz_and_schrijver_unreduced(np.array([[1, 1, 1, 1]]), q=7)
    _, th_o, sp_o, _, _, _ = solve_sym_hyperplane(4, 7)
    assert abs(th_u - th_o) < 1e-11 and abs(sp_u - sp_o) < 1e-11
    print(f"  Zero-orbit-trust n=4 cross-check: |th_unred - th_orb|={abs(th_u-th_o):.2e}, |sp_unred - sp_orb|={abs(sp_u-sp_o):.2e} [PASS]")

    for n in [3, 4, 5, 6, 7, 8, 9]:
        n_o, th, sp, sp_d, sp_pr, n_nb = solve_sym_hyperplane(n, 7)
        gap = abs(sp - sp_d)
        rad_gap = abs(sp - sp_pr)
        drop_pct = 100.0 * (th - sp) / th
        assert gap < 1e-7 and rad_gap < 1e-6
        if n in (4, 5, 6):
            assert drop_pct > 0.7 and n_nb >= 2
        else:
            assert abs(drop_pct) < 1e-7 and n_nb == 0
        print(f"  C_7^{n}[1^perp] ({n_o:3d} orbs): th/th7^n={th/(THETA7**n):.6f}, sp/th7^n={sp/(THETA7**n):.6f}, drop={drop_pct:6.3f}%, #neg_b={n_nb}, rad_gap={rad_gap:.1e}")

    # Mandatory C_5 Gate G1 (n=3..10)
    for n in [3, 4, 5, 6, 7, 8, 9, 10]:
        _, th, sp, sp_d, _, n_nb = solve_sym_hyperplane(n, 5)
        assert abs(th - sp) < 1e-9 and abs(sp - sp_d) < 1e-9 and n_nb == 0
    print("  C_5^n[1^perp] Gate G1 (n=3..10): 0/8 strict drops, #neg_b=0, gap < 1e-9 [PASS]")

    # Non-collapsing codim-2 parity subspaces: (5,2) ovlp33 (full) & (6,2) ovlp44 (radial)
    th52, sp52 = lovasz_and_schrijver_unreduced(np.array([[1, 1, 1, 0, 0], [0, 0, 1, 1, 1]]), q=7)
    d52 = 100.0 * (th52 - sp52) / th52
    assert d52 > 0.28
    print(f"  C_7 (5,2) ovlp33 (no dup coords): th={th52:.4f}, sp={sp52:.4f}, drop={d52:.3f}% [PASS]")

    # Radial Schrijver on (6,2) ovlp44 vs U6_nb
    for nm, H, exp_drop in [
        ("(6,2) ovlp44", np.array([[1, 1, 1, 1, 0, 0], [0, 0, 1, 1, 1, 1]]), True),
        ("U6_nb (6,2)", np.array([[1, 2, 3, 1, 0, 0], [0, 0, 1, 1, 2, 3]]), False),
    ]:
        G_perp, _, _ = dual_basis(H, 7)
        d = 4
        u = np.array(list(itertools.product(range(7), repeat=d)), dtype=int)
        V = (u @ G_perp) % 7
        is_edge = np.all((V == 0) | (V == 1) | (V == 6), axis=1)
        is_edge[0] = False
        V_abs = np.minimum(V, 7 - V)
        eg, neg = {}, {}
        for idx in range(1, len(u)):
            if is_edge[idx]:
                eg.setdefault(int(np.sum(V_abs[idx] != 0)), []).append(u[idx])
            else:
                neg.setdefault(tuple(int(np.sum(V_abs[idx] == a)) for a in range(4)), []).append(u[idx])
        ewts, utypes = sorted(eg.keys()), sorted(neg.keys())
        A_e = np.column_stack([-np.fft.fftn(np.bincount(
            np.ravel_multi_index(np.array(eg[w]).T, (7,) * d), minlength=7 ** d
        ).reshape((7,) * d).astype(float)).real.ravel() for w in ewts])
        sz_e = np.array([float(len(eg[w])) for w in ewts])
        A_ne = np.column_stack([-np.fft.fftn(np.bincount(
            np.ravel_multi_index(np.array(neg[ut]).T, (7,) * d), minlength=7 ** d
        ).reshape((7,) * d).astype(float)).real.ravel() for ut in utypes])
        sz_ne = np.array([float(len(neg[ut])) for ut in utypes])
        res_l = linprog(-sz_e, A_ub=A_e, b_ub=np.ones(7 ** d), bounds=(None, None), method="highs")
        res_s = linprog(-np.concatenate([sz_e, sz_ne]), A_ub=np.hstack([A_e, A_ne]), b_ub=np.ones(7 ** d),
                        bounds=[(None, None)] * len(ewts) + [(None, 0.0)] * len(utypes), method="highs")
        B_l = (7 ** d) / (1.0 - res_l.fun)
        B_s = (7 ** d) / (1.0 - res_s.fun)
        dr = 100.0 * (B_l - B_s) / B_l
        if exp_drop:
            assert dr > 0.35
        else:
            assert abs(dr) < 1e-8
        print(f"  {nm:13s}: rad_th={B_l:.4f}, rad_sp={B_s:.4f}, drop={dr:.3f}% [PASS]")


if __name__ == "__main__":
    part1_case_a_kappa()
    part2_case_b_bulk_audit()
    part3_conspiracy_law()
    part4_higher_n_schrijver()
    print("\nALL GEN 21 PHASE A VERIFICATIONS PASSED!")
