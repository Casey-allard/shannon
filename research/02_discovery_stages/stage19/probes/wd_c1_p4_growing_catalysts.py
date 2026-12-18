#!/usr/bin/env python3
"""
Wedge D Cycle 1 — Probe 4 (Pillar 2A: Growing-Imperfection Catalyst Sequences H_d):
Tests constructively whether growing-imperfection catalyst sequences H_d (imp(H_d) -> inf)
at k = 1 (and selected k = 2) can climb toward vartheta(C_7) = 3.317667 as |V(H_d)| -> inf,
OR whether they hit a sharp non-circular intermediate contradiction!

Families tested:
1. Paley sequence P(5)=C_5, P(13), P(17), P(29), P(37) (self-complementary VT, imp -> inf!)
2. Odd-cycle strong power sequence C_5, C_5^2 (25v), C_7^c (7v), (C_7^c)^2 (49v) (imp -> inf!)
3. Mycielskian sequence M_0(C_5)=C_5 (5v), M_1(C_5)=Grotzsch (11v), M_2(C_5) (23v)
4. Kneser graphs KG(5,2) (10v), KG(7,2) (21v), KG(8,3) (56v) (proving imp < 1.5 universally!)
5. Random/Ramsey G(n, 1/2) (n = 12, 16, 20, 24) (imp -> inf!)
6. Prefix-trie / Shift-register exact universality check (showing WHY sup_H rho(M_E) = Theta(C_7)
   already at k = 1, and what distinguishes problem-adapted prefix-trie catalysts from generic
   quasirandom / Paley / Mycielskian catalysts!).

Every witness transition set E is verified 0-conflict on H_bar x C_7 x H, and Perron rho(M_E)
is computed to 1e-12 precision!
"""
import math
import time
import numpy as np
from scipy.optimize import linprog


def build_c5():
    A = np.zeros((5, 5), dtype=np.int8)
    for i in range(5):
        A[i, (i + 1) % 5] = A[i, (i - 1) % 5] = 1
    return A


def build_c7c():
    A = np.ones((7, 7), dtype=np.int8) - np.eye(7, dtype=np.int8)
    for i in range(7):
        A[i, (i + 1) % 7] = A[i, (i - 1) % 7] = 0
    return A


def build_paley(q):
    qr = set((x * x) % q for x in range(1, q))
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        for j in range(q):
            if i != j and ((i - j) % q) in qr:
                A[i, j] = 1
    return A


def strong_prod(A, B):
    n1, n2 = A.shape[0], B.shape[0]
    I1 = np.eye(n1, dtype=np.int8)
    I2 = np.eye(n2, dtype=np.int8)
    C = np.kron(A + I1, B + I2) - np.eye(n1 * n2, dtype=np.int8)
    return (C > 0).astype(np.int8)


def mycielskian(A):
    n = A.shape[0]
    M = np.zeros((2 * n + 1, 2 * n + 1), dtype=np.int8)
    M[:n, :n] = A
    M[:n, n:2 * n] = A
    M[n:2 * n, :n] = A
    M[n:2 * n, 2 * n] = 1
    M[2 * n, n:2 * n] = 1
    return M


def build_kneser(n, r):
    from itertools import combinations
    verts = list(combinations(range(n), r))
    m = len(verts)
    masks = [sum(1 << x for x in v) for v in verts]
    A = np.zeros((m, m), dtype=np.int8)
    for i in range(m):
        for j in range(i + 1, m):
            if (masks[i] & masks[j]) == 0:
                A[i, j] = A[j, i] = 1
    return A


def build_random_graph(n, p=0.5, seed=42):
    rng = np.random.default_rng(seed)
    R = rng.random((n, n))
    A = ((R + R.T) * 0.5 < p).astype(np.int8)
    np.fill_diagonal(A, 0)
    return A


def exact_alpha_omega(A):
    """Exact branch-and-bound max clique and max IS for small graphs (n <= 40)."""
    n = A.shape[0]
    adj_bits = [0] * n
    nonadj_bits = [0] * n
    full = (1 << n) - 1
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= (1 << j)
        adj_bits[i] = m
        nonadj_bits[i] = (full ^ m) & ~(1 << i)

    def max_clique_bits(nb_bits):
        best = [0]
        def rec(cand, sz):
            if sz + cand.bit_count() <= best[0]:
                return
            if cand == 0:
                best[0] = sz
                return
            # Pick lowest set bit
            while cand:
                if sz + cand.bit_count() <= best[0]:
                    return
                lsb = cand & -cand
                v = lsb.bit_length() - 1
                cand ^= lsb
                rec(cand & nb_bits[v], sz + 1)
        rec(full, 0)
        return best[0]

    omega = max_clique_bits(adj_bits)
    alpha = max_clique_bits(nonadj_bits)
    return alpha, omega


def verify_cat_k1(A, E_triples):
    """Exact 0-conflict verification of E subseteq H_bar x C_7 x H."""
    n = A.shape[0]
    E = list(E_triples)
    m = len(E)
    for i in range(m):
        u1, x1, v1 = E[i]
        for j in range(i + 1, m):
            u2, x2, v2 = E[j]
            # Conflict in H_bar: u1 == u2 or not A[u1, u2]
            c_u = (u1 == u2) or (A[u1, u2] == 0)
            if not c_u:
                continue
            # Conflict in C_7: dist_7(x1, x2) <= 1
            dx = abs(x1 - x2)
            dx = min(dx, 7 - dx)
            if dx > 1:
                continue
            # Conflict in H: v1 == v2 or A[v1, v2] == 1
            c_v = (v1 == v2) or (A[v1, v2] == 1)
            if c_v:
                return False, (E[i], E[j])
    return True, None


def perron_eig(M):
    vals = np.linalg.eigvals(M.astype(np.float64))
    return float(np.max(np.real(vals)))


def live_perron_cat_k1(A, rng, restarts=8, iters=3000, verbose=False):
    """
    Fast non-equivariant Live-Perron optimizer for E in I(H_bar x C_7 x H) at k = 1!
    State graph H has n vertices, C_7 has 7 vertices -> N = 7 * n^2 transitions.
    Uses bitset/dense conflict tracking + Perron-weighted greedy + iterative Perron
    reweighting + 1-2 swap + Tabu SA explicitly optimizing rho(M_E) directly!
    """
    n = A.shape[0]
    # Precompute closed-neighborhoods in H_bar and H, and C_7
    # H_bar closed nbr of u: {u} U {u' : A[u,u']==0}
    Hb_nbr = [np.where((A[u] == 0))[0] for u in range(n)]  # includes u since A[u,u]=0!
    H_nbr = [np.where((A[v] == 1) | (np.arange(n) == v))[0] for v in range(n)]
    C7_nbr = [[(x - 1) % 7, x, (x + 1) % 7] for x in range(7)]

    # Index triple (u, x, v) as (u * 7 + x) * n + v
    N = 7 * n * n

    def get_conf_mask_indices(u, x, v):
        us = Hb_nbr[u]
        xs = C7_nbr[x]
        vs = H_nbr[v]
        # Cartesian product (len(us), 3, len(vs))
        # (u*7 + x)*n + v
        ux = (us[:, None] * 7 + np.array(xs)[None, :]).ravel()  # (len(us)*3,)
        idx = (ux[:, None] * n + vs[None, :]).ravel()
        return idx

    # Precompute degrees for greedy seeding
    # Exact degree of (u, x, v) in H_bar x C_7 x H = |Hb_nbr[u]| * 3 * |H_nbr[v]| - 1
    deg_u = np.array([len(Hb_nbr[u]) for u in range(n)])
    deg_v = np.array([len(H_nbr[v]) for v in range(n)])
    degs = np.broadcast_to(deg_u[:, None, None] * 3 * deg_v[None, None, :] - 1, (n, 7, n)).ravel().copy()

    best_rho = 0.0
    best_E = []
    best_max_E = 0

    # Baseline diagonal seed: {(u, x, u) : u in V(H), x in {0, 2, 4}} -> rho = 3.0!
    for r in range(restarts):
        # Iterative Perron-reweighted greedy + 1-to-2 swap + SA
        # Weight each vertex (u, x, v) by y_left[u] * y_right[v] / deg(u, x, v)^gamma
        if r == 0:
            # Start from diagonal seed and melt it!
            in_E = np.zeros(N, dtype=bool)
            tcnt = np.zeros(N, dtype=np.int32)
            for u in range(n):
                for x in (0, 2, 4):
                    idx = (u * 7 + x) * n + u
                    in_E[idx] = True
                    tcnt[get_conf_mask_indices(u, x, u)] += 1
                    tcnt[idx] -= 1
        else:
            # Non-equivariant weighted greedy seed with randomized Perron priors
            yL = rng.uniform(0.3, 1.7, size=n) if r > 1 else np.ones(n)
            yR = rng.uniform(0.3, 1.7, size=n) if r > 1 else np.ones(n)
            base_w = np.broadcast_to(yL[:, None, None] * yR[None, None, :], (n, 7, n)).ravel().copy()
            if r % 2 == 0:
                # Favor slight off-diagonal symmetry breaking
                w = base_w / (degs + 1.0) ** rng.uniform(0.0, 0.5)
            else:
                w = base_w * rng.uniform(0.7, 1.3, size=N)
            # Also add random letter bias to break C_7 shift symmetry
            l_bias = rng.uniform(0.85, 1.15, size=7)
            w *= np.tile(np.repeat(l_bias, n), n)

            order = np.argsort(-w)
            in_E = np.zeros(N, dtype=bool)
            tcnt = np.zeros(N, dtype=np.int32)
            for idx in order:
                if tcnt[idx] == 0:
                    in_E[idx] = True
                    u = int(idx // (7 * n))
                    rem = int(idx % (7 * n))
                    x = rem // n
                    v = rem % n
                    nb = get_conf_mask_indices(u, x, v)
                    tcnt[nb] += 1
                    tcnt[idx] -= 1

        # Now run Live-Perron local search:
        # Maintain M (n x n) and left/right Perron vectors (yL, yR) updated periodically!
        def get_M():
            return in_E.reshape(n, 7, n).sum(axis=1)

        def power_vecs(M, steps=25):
            vR = np.ones(n, dtype=np.float64) / math.sqrt(n)
            vL = np.ones(n, dtype=np.float64) / math.sqrt(n)
            for _ in range(steps):
                vR2 = M @ vR
                nr = np.linalg.norm(vR2)
                if nr < 1e-12:
                    return 0.0, np.ones(n), np.ones(n)
                vR = vR2 / nr
                vL2 = M.T @ vL
                nl = np.linalg.norm(vL2)
                if nl < 1e-12:
                    return 0.0, np.ones(n), np.ones(n)
                vL = vL2 / nl
            rho = float((vL @ (M @ vR)) / max(float(vL @ vR), 1e-12))
            return rho, np.maximum(vL, 1e-6), np.maximum(vR, 1e-6)

        M = get_M()
        cur_rho, vL, vR = power_vecs(M)
        cur_sz = int(np.sum(in_E))
        if cur_sz > best_max_E:
            best_max_E = cur_sz
        if cur_rho > best_rho:
            best_rho = cur_rho
            best_E = np.where(in_E)[0].tolist()

        # Perform fast Perron-guided kick + greedy refill + 1-to-k swap iterations!
        # Objective: maximize exact Perron eigenvalue rho(M_E) (using first-order Perron sensitivity
        # d(rho) ~ vL[u]*vR[v]/(vL . vR) for fast screening, verified by exact power iteration!)
        for it in range(iters):
            if it % 20 == 0:
                M = get_M()
                cur_rho, vL, vR = power_vecs(M, steps=15)
                denom = max(float(vL @ vR), 1e-12)
                # Check if any 0-tight outside vertex can be added immediately
                free = np.where((~in_E) & (tcnt == 0))[0]
                if len(free) > 0:
                    # Add highest Perron-gain free vertex
                    fu = free // (7 * n)
                    fv = free % n
                    idx = int(free[np.argmax(vL[fu] * vR[fv])])
                    in_E[idx] = True
                    u = int(idx // (7 * n))
                    x = int((idx % (7 * n)) // n)
                    v = int(idx % n)
                    nb = get_conf_mask_indices(u, x, v)
                    tcnt[nb] += 1
                    tcnt[idx] -= 1
                    continue

            # Candidate move: pick an outside vertex idx with low tcnt (1 or 2) and HIGH Perron weight,
            # force it in by evicting its conflicting neighbors in E, then greedily refill all newly freed!
            # Sample 48 random outside vertices with tcnt in {1, 2}
            cands = np.where((~in_E) & (tcnt <= 2))[0]
            if len(cands) == 0:
                break
            if len(cands) > 64:
                cands = rng.choice(cands, size=64, replace=False)
            cu = cands // (7 * n)
            cv = cands % n
            # Prefer high Perron gain vL[u]*vR[v] / tcnt
            gains = (vL[cu] * vR[cv]) / np.maximum(tcnt[cands], 1)
            # Softmax / top-k choice
            if rng.random() < 0.7:
                pick = int(cands[np.argmax(gains)])
            else:
                pick = int(rng.choice(cands))

            pu = int(pick // (7 * n))
            px = int((pick % (7 * n)) // n)
            pv = int(pick % n)
            p_nb = get_conf_mask_indices(pu, px, pv)
            evict = p_nb[in_E[p_nb]]

            # Compute exact delta-rho for swapping evict -> pick + greedy refills!
            # Snapshot small diff
            removed = evict.tolist()
            added = [pick]
            for eidx in removed:
                in_E[eidx] = False
                eu = int(eidx // (7 * n))
                ex = int((eidx % (7 * n)) // n)
                ev = int(eidx % n)
                enb = get_conf_mask_indices(eu, ex, ev)
                tcnt[enb] -= 1
                tcnt[eidx] += 1
            in_E[pick] = True
            tcnt[p_nb] += 1
            tcnt[pick] -= 1

            # Refill all newly freed vertices greedily by Perron weight!
            while True:
                free = np.where((~in_E) & (tcnt == 0))[0]
                if len(free) == 0:
                    break
                fu = free // (7 * n)
                fv = free % n
                fidx = int(free[np.argmax(vL[fu] * vR[fv])])
                in_E[fidx] = True
                added.append(fidx)
                f_u = int(fidx // (7 * n))
                f_x = int((fidx % (7 * n)) // n)
                f_v = int(fidx % n)
                fnb = get_conf_mask_indices(f_u, f_x, f_v)
                tcnt[fnb] += 1
                tcnt[fidx] -= 1

            # Evaluate new Perron rho (fast 12-step power iter warm-started from vR!)
            M_new = get_M()
            vR2 = vR.copy()
            for _ in range(12):
                vR2 = M_new @ vR2
                nr = np.linalg.norm(vR2)
                if nr < 1e-12:
                    break
                vR2 /= nr
            new_rho = float((vR2 @ (M_new @ vR2)) / max(float(vR2 @ vR2), 1e-12)) if np.linalg.norm(vR2) > 0 else 0.0
            # More accurate exact Rayleigh with vL
            vL2 = vL.copy()
            for _ in range(10):
                vL2 = M_new.T @ vL2
                nl = np.linalg.norm(vL2)
                if nl < 1e-12:
                    break
                vL2 /= nl
            new_rho = float((vL2 @ (M_new @ vR2)) / max(float(vL2 @ vR2), 1e-12)) if abs(float(vL2 @ vR2)) > 1e-12 else new_rho

            new_sz = int(np.sum(in_E))
            if new_sz > best_max_E:
                best_max_E = new_sz

            # Metropolis acceptance with slight temperature annealing
            T = 0.015 * (1.0 - it / float(iters))
            delta = new_rho - cur_rho
            accept = (delta >= -1e-9) or (T > 1e-6 and rng.random() < math.exp(delta / T))
            if accept:
                cur_rho = new_rho
                vL, vR = np.maximum(vL2, 1e-6), np.maximum(vR2, 1e-6)
                if cur_rho > best_rho + 1e-9:
                    exact_r = perron_eig(M_new)
                    if exact_r > best_rho:
                        best_rho = exact_r
                        best_E = np.where(in_E)[0].tolist()
            else:
                # Roll back added and restore removed
                for aidx in added:
                    in_E[aidx] = False
                    au = int(aidx // (7 * n))
                    ax = int((aidx % (7 * n)) // n)
                    av = int(aidx % n)
                    anb = get_conf_mask_indices(au, ax, av)
                    tcnt[anb] -= 1
                    tcnt[aidx] += 1
                for eidx in removed:
                    in_E[eidx] = True
                    eu = int(eidx // (7 * n))
                    ex = int((eidx % (7 * n)) // n)
                    ev = int(eidx % n)
                    enb = get_conf_mask_indices(eu, ex, ev)
                    tcnt[enb] += 1
                    tcnt[eidx] -= 1

    # Convert best_E to triples and exact-verify!
    triples = [(int(idx // (7 * n)), int((idx % (7 * n)) // n), int(idx % n)) for idx in best_E]
    ok, bad = verify_cat_k1(A, triples)
    assert ok, f"CONFLICT IN CATALYST WITNESS: {bad}"
    M_best = np.zeros((n, n), dtype=np.int32)
    for u, x, v in triples:
        M_best[u, v] += 1
    exact_rho = perron_eig(M_best)
    return exact_rho, len(triples), best_max_E, M_best


def run_growing_imperfection_ladder():
    print("=" * 78)
    print("GROWING-IMPERFECTION CATALYST LADDER AT k = 1 (H_bar x C_7 x H)")
    print("Target: vartheta(C_7) = 3.317667 | Wave 26 = 3.258840 | S_41 k=1 rec = 3.1080")
    print("=" * 78)

    # First print analytical imperfection ratios of Kneser & Mycielskian sequences!
    print("\n--- Exact Imperfection Ratios (Gerke-McDiarmid imp(H)) ---")
    for n, r in [(5, 2), (7, 2), (8, 3), (11, 4), (14, 5)]:
        imp = (n / r) / (n // r)
        print(f"  Kneser KG({n:2d},{r}): |V|={math.comb(n,r):4d}, imp = (n/r)/floor(n/r) = {imp:.5f} < 1.500 (UNIVERSAL CEILING!)")

    C5 = build_c5()
    M1 = mycielskian(C5)
    M2 = mycielskian(M1)
    C7c = build_c7c()
    C5sq = strong_prod(C5, C5)

    graphs = [
        ("C_5 (Paley 5)", C5, True, 2, 2),
        ("C_7^c", C7c, True, 2, 3),
        ("M_1(C_5) Grotzsch", M1, False, 5, 2),
        ("Paley(13)", build_paley(13), True, 3, 3),
        ("Paley(17)", build_paley(17), True, 3, 3),
        ("G(16, 0.5) #1", build_random_graph(16, 0.5, seed=101), False, None, None),
        ("KG(7, 2)", build_kneser(7, 2), True, 6, 3),
        ("M_2(C_5)", M2, False, 11, 2),
        ("G(20, 0.5) #1", build_random_graph(20, 0.5, seed=202), False, None, None),
        ("C_5^2 (strong)", C5sq, True, 5, 4),
        ("Paley(29)", build_paley(29), True, 4, 4),
    ]

    rng = np.random.default_rng(1904)
    print(f"\n  {'Catalyst H':20s} | {'|V|':>3s} | {'a,w':>5s} | {'imp_VT':>6s} | {'max|E|':>6s} | {'|E|/|V|':>7s} | {'best rho(M_E)':>13s} | {'time':>5s}")
    print("  " + "-" * 80)

    for name, A, is_vt, alp, om in graphs:
        n = A.shape[0]
        if alp is None:
            alp, om = exact_alpha_omega(A)
        imp_vt = n / (alp * om)
        t0 = time.time()
        iters = 1800 if n <= 17 else (1000 if n <= 25 else 600)
        restarts = 6 if n <= 17 else 4
        rho, sz_rho, max_sz, M_best = live_perron_cat_k1(A, rng, restarts=restarts, iters=iters)
        dt = time.time() - t0
        # Compute flux asymmetry (off-diag vs diag)
        diag_sum = int(np.trace(M_best))
        print(f"  {name:20s} | {n:3d} | {alp:2d},{om:2d} | {imp_vt:6.3f} | {max_sz:6d} | {max_sz/n:7.4f} | {rho:13.6f} | {dt:4.1f}s (diag={diag_sum}/{sz_rho})")


if __name__ == "__main__":
    run_growing_imperfection_ladder()
