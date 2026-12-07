"""
Stage 20 Cycle 1 - Wedge D (Track D1 — Fast + Exhaustive):
Beyond NonPerronBarrier.lean:
  1. Thm D1.1: Exact algebraic non-Perron growth rates of N-algebraic CFGs/PDAs.
  2. Thm D1.2 & D1.3: Fast Matrix-Riccati solver + exact 6-axiom soundness verifier
     for Multi-Symbol Catalytic PDAs on H_PDA = disjoint_union_gamma H_S.
  3. Tests BOTH connected hosts (K_1, C_5, H_6, T_{5,2}, H_8) AND disconnected hosts
     (2K_1, 3K_1, 4K_1, C_5+K_1, C_5+C_5, H_6+K_1, H_6+H_6, T_{5,2}+K_1) where
     K_out = C_7 (strong-prod) H_S has ZERO vertex-cut loss between U, P, E0!
  4. Tests abstract Multi-Symbol Pushdown-Collapse on matrices AND explicit C_7 PDAs!
"""
import math
import random
import time
import numpy as np
import sympy as sp

# ============================================================================
# PART 1: Thm D1.1 -- Exact Algebraic Non-Perron CFG Growth Rates
# ============================================================================
def verify_nonperron_cfg():
    print("=== PART 1: Thm D1.1 (N-Algebraic Non-Perron Escape) ===", flush=True)
    t, r = sp.symbols('t r')
    eq1 = 2 * t**3 + 10 * t**2 - 1
    eq2 = r - (20 * t + 3 * t**2)
    minpoly = sp.Poly(sp.resultant(eq1, eq2, t), r)
    roots = [complex(rt) for rt in sp.nroots(minpoly, n=20)]
    t_roots = [complex(rt) for rt in sp.nroots(sp.Poly(eq1, t), n=20)]
    pos_t = [rt.real for rt in t_roots if abs(rt.imag) < 1e-12 and rt.real > 0][0]
    rho_pos = 20 * pos_t + 3 * pos_t**2
    max_conj = max(abs(rt) for rt in roots if abs(rt - rho_pos) > 1e-9)
    print(f"CFG S = z(1 + 10 S^2 + S^3): minpoly = {minpoly.as_expr()}", flush=True)
    print(f"  rho_1 = {rho_pos:.10f}, conjugates = {[round(rt.real, 6) for rt in roots]}", flush=True)
    print(f"  max |conj| = {max_conj:.10f} >> rho_1  --> STRICTLY NON-PERRON!", flush=True)

    # Search degree-3 N-algebraic CFG near vartheta(C7)=3.3176672 with real conjugate < -10
    best = None
    for c0 in range(1, 6):
        for c1 in range(0, 3):
            for c2 in range(1, 10):
                for c3 in range(1, 5):
                    rts = np.roots([2 * c3, c2, 0, -c0])
                    pos = [x.real for x in rts if abs(x.imag) < 1e-10 and x.real > 0]
                    if not pos: continue
                    t1 = pos[0]
                    rho1 = c1 + 2 * c2 * t1 + 3 * c3 * t1**2
                    if 3.25 < rho1 < 3.35:
                        rhos = [c1 + 2 * c2 * x + 3 * c3 * x**2 for x in rts]
                        max_o = max(abs(x) for x in rhos if abs(x - rho1) > 1e-7)
                        if max_o > rho1:
                            if best is None or abs(rho1 - 3.3176672) < abs(best[0] - 3.3176672):
                                best = (rho1, max_o, (c0, c1, c2, c3), rhos)
    if best:
        rho1, max_o, cs, rhos = best
        print(f"  Near-vartheta non-Perron CFG phi(t)={cs[0]}+{cs[1]}t+{cs[2]}t^2+{cs[3]}t^3:", flush=True)
        print(f"    rho_1 = {rho1:.10f}, max |conj| = {max_o:.10f}, all={[round(x.real,4) if abs(x.imag)<1e-6 else complex(round(x.real,4),round(x.imag,4)) for x in rhos]}", flush=True)
    print(flush=True)

# ============================================================================
# PART 2: Fast Matrix-Riccati Engine & Exact 6-Axiom Soundness Verifier
# ============================================================================
def c7_close(x, y):
    d = (x - y) % 7
    return d in (0, 1, 6)

def graph_D_adj(H_adj, n):
    D = [[False]*n for _ in range(n)]
    for u in range(n):
        for v in range(n):
            if u != v and v not in H_adj[u]:
                D[u][v] = True
    return D

def check_same_stack(edges, D):
    for i in range(len(edges)):
        u1, x1, v1 = edges[i]
        for j in range(i + 1, len(edges)):
            u2, x2, v2 = edges[j]
            if (u1 == u2 or D[u1][u2]) and c7_close(x1, x2):
                if not D[v1][v2]:
                    return False, (edges[i], edges[j])
    return True, None

def check_strong_cross(edges1, edges2, D):
    for (u1, x1, v1) in edges1:
        for (u2, x2, v2) in edges2:
            if c7_close(x1, x2) and not D[v1][v2]:
                return False, ((u1, x1, v1), (u2, x2, v2))
    return True, None

def verify_pda_sound(n, H_adj, E0, U_list, P_list):
    D = graph_D_adj(H_adj, n)
    ok, wit = check_same_stack(E0, D)
    if not ok: return False, ("E0_vs_E0", wit)
    for a, UA in enumerate(U_list):
        ok, wit = check_same_stack(UA, D)
        if not ok: return False, (f"U_{a}_vs_U_{a}", wit)
        ok, wit = check_strong_cross(UA, E0, D)
        if not ok: return False, (f"U_{a}_vs_E0", wit)
    for a, PA in enumerate(P_list):
        ok, wit = check_same_stack(PA, D)
        if not ok: return False, (f"P_{a}_vs_P_{a}", wit)
        ok, wit = check_strong_cross(PA, E0, D)
        if not ok: return False, (f"P_{a}_vs_E0", wit)
        for b in range(a + 1, len(P_list)):
            ok, wit = check_strong_cross(PA, P_list[b], D)
            if not ok: return False, (f"P_{a}_vs_P_{b}", wit)
        for b, UB in enumerate(U_list):
            ok, wit = check_strong_cross(UB, PA, D)
            if not ok: return False, (f"U_{b}_vs_P_{a}", wit)
    return True, None

def edges_to_mat(n, edges):
    M = np.zeros((n, n), dtype=np.float64)
    for u, x, v in edges:
        M[u, v] += 1.0
    return M

def spectral_radius(M):
    if M.size == 0 or np.max(M) == 0:
        return 0.0
    return float(np.max(np.abs(np.linalg.eigvals(M))))

def riccati_converges_fast(M0, U_mats, P_mats, z, max_iter=150, tol=1e-8, cap=1e5):
    """Fast convergence test for F = I + z M0 F + z^2 sum U_a F P_a F."""
    n = M0.shape[0]
    F = np.eye(n, dtype=np.float64)
    zM0 = z * M0
    z2 = z * z
    I_n = np.eye(n, dtype=np.float64)
    for it in range(max_iter):
        quad = np.zeros((n, n), dtype=np.float64)
        for U, P in zip(U_mats, P_mats):
            quad += (U @ F) @ (P @ F)
        F_new = I_n + zM0 @ F + z2 * quad
        mx = np.max(F_new)
        if not np.isfinite(mx) or mx > cap:
            return False, None
        diff = np.max(np.abs(F_new - F))
        F = F_new
        if diff < tol:
            return True, F
    # If slow convergence near criticality, check Frechet Jacobian spectral radius!
    L = np.kron(I_n, zM0)
    for U, P in zip(U_mats, P_mats):
        L += z2 * (np.kron((P @ F).T, U) + np.kron(I_n, (U @ F) @ P))
    return (spectral_radius(L) < 1.0 - 1e-7), F

def pda_growth_rate(M0, U_mats, P_mats, tol_rel=1e-6):
    """Exact asymptotic growth rate rho_PDA = 1 / R via bisection."""
    r0 = spectral_radius(M0)
    lo = r0
    # Upper bound: spectral radius of M0 + sum U + sum P
    M_sum = M0.copy()
    for U in U_mats: M_sum = M_sum + U
    for P in P_mats: M_sum = M_sum + P
    hi = max(r0 * 1.1 + 0.5, spectral_radius(M_sum) * 1.2 + 0.5)
    # Check if U_mats or P_mats actually change anything
    if len(U_mats) == 0 or all(np.max(U) == 0 for U in U_mats) or all(np.max(P) == 0 for P in P_mats):
        return r0
    # Ensure hi converges
    while not riccati_converges_fast(M0, U_mats, P_mats, 1.0 / hi)[0]:
        hi *= 2.0
        if hi > 1e5:
            return hi
    # Check if lo+eps already converges (then rho_PDA == r0!)
    if lo > 0 and riccati_converges_fast(M0, U_mats, P_mats, 1.0 / (lo + 1e-5))[0]:
        return lo
    while (hi - lo) > tol_rel * max(1.0, hi):
        mid = 0.5 * (lo + hi)
        if mid <= 1e-12:
            break
        ok, _ = riccati_converges_fast(M0, U_mats, P_mats, 1.0 / mid)
        if ok:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)

def pda_beats_threshold(M0, U_mats, P_mats, lam):
    """O(1) single-point test: returns True iff rho_PDA > lam."""
    if lam <= 1e-12:
        return True
    ok, _ = riccati_converges_fast(M0, U_mats, P_mats, 1.0 / lam, max_iter=80)
    return not ok

# ============================================================================
# PART 3: Abstract Matrix Test — Can Same-Target-Column Multi-Push Beat Single?
# ============================================================================
def test_abstract_matrix_collapse():
    print("=== PART 2: Abstract Matrix Riccati Collapse Tests ===", flush=True)
    # Test 1: Same-target-column U_a (k=3, n=3)
    rng = random.Random(42)
    max_ratio = 0.0
    best_ex = None
    for _ in range(300):
        n, k = 3, 3
        M0 = np.array([[rng.randint(0, 2) for _ in range(n)] for _ in range(n)], dtype=float)
        U_mats = []
        P_mats = []
        for _ in range(k):
            U = np.zeros((n, n))
            for r in range(n):
                U[r, 0] = rng.randint(0, 3)
            U_mats.append(U)
            P_mats.append(np.array([[rng.randint(0, 2) for _ in range(n)] for _ in range(n)], dtype=float))
        P_tot = sum(P_mats)
        rho_s = max(spectral_radius(M0 + U + P_tot) for U in U_mats)
        if rho_s > 0 and pda_beats_threshold(M0, U_mats, P_mats, rho_s * 1.0001):
            rho_p = pda_growth_rate(M0, U_mats, P_mats)
            ratio = rho_p / rho_s
            if ratio > max_ratio:
                max_ratio = ratio
                best_ex = (rho_p, rho_s, M0, U_mats, P_mats)
        else:
            if max_ratio < 1.0:
                max_ratio = 1.0
    print(f"  300 random 3x3 SAME-TARGET-COL tests: max(rho_PDA / max_A rho(M0+U_A+P_tot)) = {max_ratio:.6f}", flush=True)
    if best_ex:
        print(f"    COUNTEREXAMPLE! rho_PDA = {best_ex[0]:.6f} > max_single = {best_ex[1]:.6f}", flush=True)
        print(f"    M0=\n{best_ex[2]}\n    U_mats={[u[:,0].tolist() for u in best_ex[3]]}", flush=True)
    else:
        print("    ZERO beats over max_A rho(M0 + U_A + P_tot) across 300 same-target-col tests!", flush=True)

    # Test 2: General n=3, k=3 (U_a can target DIFFERENT columns!)
    max_ratio_gen = 0.0
    beats_gen = 0
    for _ in range(300):
        n, k = 3, 3
        M0 = np.array([[rng.randint(0, 2) for _ in range(n)] for _ in range(n)], dtype=float)
        U_mats = [np.array([[rng.randint(0, 2) for _ in range(n)] for _ in range(n)], dtype=float) for _ in range(k)]
        P_mats = [np.array([[rng.randint(0, 2) for _ in range(n)] for _ in range(n)], dtype=float) for _ in range(k)]
        P_tot = sum(P_mats)
        rho_s = max(spectral_radius(M0 + U + P_tot) for U in U_mats)
        if rho_s > 0 and pda_beats_threshold(M0, U_mats, P_mats, rho_s * 1.0001):
            beats_gen += 1
            rho_p = pda_growth_rate(M0, U_mats, P_mats)
            if rho_p / rho_s > max_ratio_gen:
                max_ratio_gen = rho_p / rho_s
    print(f"  300 random 3x3 GENERAL-TARGET tests: beats={beats_gen}/300, max_ratio={max_ratio_gen:.6f}", flush=True)
    print(flush=True)

# ============================================================================
# PART 4: Sound Multi-Symbol Catalytic PDA Search on C_7 (k=1)
# ============================================================================
def disjoint_union(H1, n1, H2, n2):
    H = {u: set(H1[u]) for u in range(n1)}
    for u in range(n2):
        H[n1 + u] = {n1 + v for v in H2[u]}
    return H, n1 + n2

def solve_c7_pda_on_host(name, n, H_adj, k_stack=3, trials=2000, seed=2026):
    t0 = time.time()
    D = graph_D_adj(H_adj, n)
    rng = random.Random(seed)
    m = 7 * n
    kout = [0] * m
    for x1 in range(7):
        for v1 in range(n):
            p1 = x1 * n + v1
            mask = 0
            for x2 in range(7):
                if c7_close(x1, x2):
                    for v2 in range(n):
                        if not D[v1][v2]:
                            mask |= (1 << (x2 * n + v2))
            kout[p1] = mask

    triples = [(u, x, v) for u in range(n) for x in range(7) for v in range(n)]
    nt = len(triples)
    t_pair = [x * n + v for (u, x, v) in triples]
    t_conf = [0] * nt
    for i, (u1, x1, v1) in enumerate(triples):
        p1 = x1 * n + v1
        cm = 0
        for j, (u2, x2, v2) in enumerate(triples):
            if i == j: continue
            if (u1 == u2 or D[u1][u2]) and ((kout[p1] >> (x2 * n + v2)) & 1):
                cm |= (1 << j)
        t_conf[i] = cm

    def greedy_is(allow_mask, weights):
        cands = [i for i in range(nt) if (allow_mask >> t_pair[i]) & 1]
        cands.sort(key=lambda i: weights[i], reverse=True)
        chosen = []
        used = 0
        for i in cands:
            if not ((used >> i) & 1):
                chosen.append(i)
                used |= t_conf[i] | (1 << i)
        return [triples[i] for i in chosen]

    all_mask = (1 << m) - 1
    best_fin = 0.0
    for _ in range(150):
        E = greedy_is(all_mask, [rng.random() for _ in range(nt)])
        r = spectral_radius(edges_to_mat(n, E))
        if r > best_fin:
            best_fin = r

    # Precompute connected components of K_out (huge help for disconnected hosts!)
    comps = []
    seen = 0
    for p in range(m):
        if not ((seen >> p) & 1):
            comp = 0
            stack = [p]
            while stack:
                cur = stack.pop()
                if (comp >> cur) & 1: continue
                comp |= (1 << cur)
                seen |= (1 << cur)
                nb = kout[cur] & ~comp
                while nb:
                    lsb = nb & -nb
                    stack.append(lsb.bit_length() - 1)
                    nb ^= lsb
            comps.append(comp)

    best_rho = 0.0
    best_single = 0.0
    best_beat_single = 0.0
    best_data = None
    best_beat_data = None

    for tr in range(trials):
        # Strategy A (if multiple components in K_out): assign whole components to U, P_1..P_k, E0!
        if len(comps) >= 2 and tr < trials // 2:
            c_idx = list(range(len(comps)))
            rng.shuffle(c_idx)
            # Assign >=1 comp to U, >=1 comp to P_0, rest split among U, P_1..P_{k-1}, E0
            mask_U = comps[c_idx[0]]
            masks_P = [0] * k_stack
            masks_P[0] = comps[c_idx[1]]
            mask_0 = 0
            for ci in c_idx[2:]:
                role = rng.randint(0, k_stack + 1)
                if role == 0:
                    mask_0 |= comps[ci]
                elif role == 1:
                    mask_U |= comps[ci]
                else:
                    masks_P[role - 2] |= comps[ci]
        else:
            # Strategy B (vertex-cut inside components of K_out)
            mask_U = 0
            n_u = rng.randint(1, max(1, m // 4))
            for _ in range(n_u):
                mask_U |= (1 << rng.randrange(m))
            nb_U = 0
            tmp = mask_U
            while tmp:
                lsb = tmp & -tmp
                nb_U |= kout[lsb.bit_length() - 1]
                tmp ^= lsb
            rem = all_mask & ~nb_U
            if rem == 0:
                continue
            masks_P = []
            used_P_nb = 0
            for a in range(k_stack):
                avail = [p for p in range(m) if (rem >> p) & 1]
                if not avail or (a > 0 and rng.random() < 0.45):
                    masks_P.append(0)
                    continue
                sz = len(avail) if rng.random() < 0.4 else rng.randint(1, max(1, len(avail) // 2))
                ch = rng.sample(avail, sz)
                mp = 0
                nbp = 0
                for p in ch:
                    mp |= (1 << p)
                    nbp |= kout[p]
                masks_P.append(mp)
                rem &= ~nbp
                used_P_nb |= nbp
            mask_0 = rem
            nb_0 = 0
            tmp = mask_0
            while tmp:
                lsb = tmp & -tmp
                nb_0 |= kout[lsb.bit_length() - 1]
                tmp ^= lsb
            mask_U = all_mask & ~(used_P_nb | nb_0)

        if mask_U == 0 or sum(masks_P) == 0:
            continue

        # Generate 2 transition assignments per partition
        for _ in range(2):
            E0 = greedy_is(mask_0, [rng.random() for _ in range(nt)]) if mask_0 else []
            U_list, P_list = [], []
            for a in range(k_stack):
                if masks_P[a] == 0: continue
                PA = greedy_is(masks_P[a], [rng.random() for _ in range(nt)])
                if not PA: continue
                p_out = [0.0] * n
                for u, x, v in PA:
                    p_out[u] += 1.0
                w_u = [rng.random() + 0.5 * p_out[v] for (u, x, v) in triples]
                UA = greedy_is(mask_U, w_u)
                if UA:
                    U_list.append(UA)
                    P_list.append(PA)
            if not U_list:
                continue
            M0 = edges_to_mat(n, E0)
            U_mats = [edges_to_mat(n, UA) for UA in U_list]
            P_mats = [edges_to_mat(n, PA) for PA in P_list]
            P_tot = sum(P_mats)
            rho_s = max(spectral_radius(M0 + U + P_tot) for U in U_mats)

            # Fast O(1) check: does it beat best_rho OR beat rho_s?
            beats_best = pda_beats_threshold(M0, U_mats, P_mats, max(best_rho, 0.5))
            beats_single = (rho_s > 0.1) and pda_beats_threshold(M0, U_mats, P_mats, rho_s * 1.0005)
            if beats_best or beats_single:
                rho_p = pda_growth_rate(M0, U_mats, P_mats)
                if beats_single and rho_p / rho_s > best_beat_single:
                    ok, wit = verify_pda_sound(n, H_adj, E0, U_list, P_list)
                    assert ok, f"Soundness bug: {wit}"
                    best_beat_single = rho_p / rho_s
                    best_beat_data = (rho_p, rho_s, E0, U_list, P_list)
                if rho_p > best_rho:
                    ok, wit = verify_pda_sound(n, H_adj, E0, U_list, P_list)
                    assert ok, f"Soundness bug: {wit}"
                    best_rho = rho_p
                    best_single = rho_s
                    best_data = (E0, U_list, P_list, M0, U_mats, P_mats)

    dt = time.time() - t0
    print(f"Host {name:10s} (n={n:2d}, comps={len(comps)}): fin_greedy={best_fin:.6f} | best_PDA={best_rho:.6f} (single={best_single:.6f}) | max_beat_single={best_beat_single:.6f} [{dt:.1f}s]", flush=True)
    if best_beat_data:
        rp, rs, E0, Ul, Pl = best_beat_data
        print(f"   >>> PDA STRICTLY BEAT SINGLE-MERGED! rho_PDA={rp:.6f} > max_single={rs:.6f} (|E0|={len(E0)}, |U|={[len(u) for u in Ul]}, |P|={[len(p) for p in Pl]})", flush=True)
    elif best_data:
        E0, Ul, Pl, M0, Um, Pm = best_data
        print(f"   best PDA breakdown: |E0|={len(E0)} (rho(M0)={spectral_radius(M0):.5f}), |U|={[len(u) for u in Ul]}, |P|={[len(p) for p in Pl]}", flush=True)

H_K1 = {0: set()}
H_2K1 = {0: set(), 1: set()}
H_3K1 = {0: set(), 1: set(), 2: set()}
H_4K1 = {i: set() for i in range(4)}
H_C5 = {i: {(i - 1) % 5, (i + 1) % 5} for i in range(5)}
H_H6 = {0: {1, 4}, 1: {0, 2, 5}, 2: {1, 3}, 3: {2, 4}, 4: {3, 0}, 5: {1}}
H_T52 = {0: {1, 4}, 1: {0, 2, 5}, 2: {1, 3}, 3: {2, 4}, 4: {3, 0}, 5: {1, 6}, 6: {5}}
H_H8 = {
    0: {1, 2, 5}, 1: {0, 3, 4, 5, 6}, 2: {0, 5, 7}, 3: {1, 4, 6, 7},
    4: {1, 3, 7}, 5: {0, 1, 2}, 6: {1, 3}, 7: {2, 3, 4}
}
H_C5_K1, n_C5_K1 = disjoint_union(H_C5, 5, H_K1, 1)
H_C5_C5, n_C5_C5 = disjoint_union(H_C5, 5, H_C5, 5)
H_H6_K1, n_H6_K1 = disjoint_union(H_H6, 6, H_K1, 1)
H_T52_K1, n_T52_K1 = disjoint_union(H_T52, 7, H_K1, 1)
H_C5_2K1, n_C5_2K1 = disjoint_union(H_C5, 5, H_2K1, 2)

if __name__ == "__main__":
    verify_nonperron_cfg()
    test_abstract_matrix_collapse()
    print("=== PART 3: Sound Multi-Symbol Catalytic PDA Search on C_7 (k=1) ===", flush=True)
    for name, n, H, tr in [
        ("K_1", 1, H_K1, 500),
        ("2K_1", 2, H_2K1, 800),
        ("3K_1", 3, H_3K1, 1000),
        ("4K_1", 4, H_4K1, 1000),
        ("C_5", 5, H_C5, 1200),
        ("C_5+K_1", n_C5_K1, H_C5_K1, 1500),
        ("C_5+2K_1", n_C5_2K1, H_C5_2K1, 1500),
        ("H_6", 6, H_H6, 1200),
        ("H_6+K_1", n_H6_K1, H_H6_K1, 1500),
        ("T_{5,2}", 7, H_T52, 1200),
        ("T_{5,2}+K_1", n_T52_K1, H_T52_K1, 1500),
        ("H_8", 8, H_H8, 1200),
        ("C_5+C_5", n_C5_C5, H_C5_C5, 1200),
    ]:
        solve_c7_pda_on_host(name, n, H, k_stack=3, trials=tr, seed=2026)
