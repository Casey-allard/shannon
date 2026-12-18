#!/usr/bin/env python3
"""
Stage 18 Round 4B Probe 1 (Mind 4 @integral-geometer):
Exact algebraic anatomy of Viennot Pyramid Submultiplicativity at n=4
and exact verification of the K_{1,m} star counterexample to BOTH
P_4(G x H) <= P_4(G) P_4(H) AND Shearer p_1(G x H) >= p_1(G) p_1(H)!
"""
import itertools
from fractions import Fraction
import numpy as np
from scipy.optimize import brentq


def exact_star_Z_coeffs(m, max_n=10):
    """For G = K_{1,m}: Z_G(-p) = (1-p)^m - p."""
    # Exact polynomial coeffs of Z_G(-p) up to p^{max_n}
    from math import comb
    c = [0] * (max_n + 1)
    for k in range(min(m, max_n) + 1):
        c[k] = ((-1) ** k) * comb(m, k)
    if max_n >= 1:
        c[1] -= 1
    return c


def exact_star_sq_Z_coeffs(m, max_n=10):
    """
    Exact independence polynomial Z_{K_{1,m} x K_{1,m}}(-p)!!
    Vertices of K_{1,m} = {0 (center), 1..m (leaves)}.
    In K_{1,m} x K_{1,m}, partition vertices into 4 blocks:
      B_00 = {(0,0)} (size 1): adjacent to EVERYTHING!
      B_0L = {(0,j) : j=1..m} (size m): clique! (0,j)~(0,j') since 0=0 and j,j' wait:
             NO! j != j' are NON-ADJACENT leaves! So B_0L is an INDEPENDENT SET of size m!
             And (0,j) is adjacent to (i,0) for ALL i (since 0~i and j~0),
             and (0,j) is adjacent to (i,j) for ALL i (since 0~i and j=j)!
      B_L0 = {(i,0) : i=1..m} (size m): INDEPENDENT SET of size m!
             (i,0) is adjacent to (0,j) for ALL j, and to (i,j) for ALL j!
      B_LL = {(i,j) : 1<=i,j<=m} (size m^2): INDEPENDENT SET of size m^2!
             (i,j) is adjacent ONLY to (0,0), (0,j), (i,0)!

    OH!! THAT GIVES AN EXACT CLOSED-FORM FORMULA FOR Z_{K_{1,m} x K_{1,m}}(-p)!!
    An independent set I of K_{1,m} x K_{1,m} falls into 4 disjoint cases:
      Case 1: (0,0) in I -> I = {(0,0)}, contributes -p.
      Case 2: (0,0) not in I, I cap B_0L = nonempty (say size a >= 1),
              then I cap B_L0 = empty (since complete bipartite between B_0L and B_L0!),
              and for each j in I_0L, the column {(_, j)} in B_LL is forbidden,
              leaving m(m - a) free vertices in B_LL!
              Contributes: sum_{a=1}^m C(m, a) (-p)^a (1 - p)^{m(m - a)}
                         = ((1-p)^m - p)^m - (1-p)^{m^2}.
      Case 3: (0,0) not in I, I cap B_L0 = nonempty (size b >= 1), I cap B_0L = empty:
              Identical by symmetry!
              Contributes: ((1-p)^m - p)^m - (1-p)^{m^2}.
      Case 4: (0,0) not in I, I cap B_0L = empty, I cap B_L0 = empty:
              Any subset of B_LL! Contributes (1 - p)^{m^2}.

    SUMMING ALL 4 CASES:
      Z_{K_{1,m} x K_{1,m}}(-p) = -p + 2 ((1 - p)^m - p)^m - (1 - p)^{m^2} !!
    """
    from math import comb
    # Compute truncated polynomial multiplication up to degree max_n using exact ints
    def poly_mul(a, b):
        res = [0] * (max_n + 1)
        for i in range(max_n + 1):
            if a[i] == 0:
                continue
            for j in range(max_n + 1 - i):
                res[i + j] += a[i] * b[j]
        return res

    def poly_pow(a, e):
        res = [0] * (max_n + 1)
        res[0] = 1
        base = a[:]
        while e > 0:
            if e & 1:
                res = poly_mul(res, base)
            base = poly_mul(base, base)
            e >>= 1
        return res

    q = exact_star_Z_coeffs(m, max_n)  # (1-p)^m - p
    q_m = poly_pow(q, m)
    one_m_p = [0] * (max_n + 1)
    one_m_p[0] = 1
    if max_n >= 1:
        one_m_p[1] = -1
    term_m2 = poly_pow(one_m_p, m * m)
    res = [2 * q_m[k] - term_m2[k] for k in range(max_n + 1)]
    if max_n >= 1:
        res[1] -= 1
    return res


def viennot_P_from_Z(z_coeffs):
    """
    Given Z(-p) = sum_{k=0}^N c_k p^k with c_0 = 1,
    compute exact Fraction values of P_1..P_N where -p Z'(-p)/Z(-p) = sum_{n>=1} P_n p^n.
    Recurrence: Z(-p) * sum P_n p^n = -p Z'(-p) = sum_{n>=1} (-n c_n) p^n.
    So P_n + sum_{k=1}^{n-1} c_k P_{n-k} = -n c_n.
    """
    N = len(z_coeffs) - 1
    P = [0] * (N + 1)
    for n in range(1, N + 1):
        val = -n * z_coeffs[n]
        for k in range(1, n):
            val -= z_coeffs[k] * P[n - k]
        P[n] = val
    return P


def verify_closed_form_small_m():
    """Brute-force check closed-form Z_{K_{1,m} x K_{1,m}}(-p) for m=1,2,3!"""
    for m in [1, 2, 3]:
        # Build K_{1,m} x K_{1,m} adjacency explicitly
        n_v = (m + 1) ** 2
        adj = [0] * n_v
        def s_adj(u, v):
            return (u == 0 and v != 0) or (v == 0 and u != 0)
        for i1 in range(m + 1):
            for j1 in range(m + 1):
                u = i1 * (m + 1) + j1
                for i2 in range(m + 1):
                    for j2 in range(m + 1):
                        v = i2 * (m + 1) + j2
                        if u == v:
                            continue
                        c1 = (i1 == i2) or s_adj(i1, i2)
                        c2 = (j1 == j2) or s_adj(j1, j2)
                        if c1 and c2:
                            adj[u] |= (1 << v)
        # Count independent sets by exact branch & bound
        counts = [0] * (n_v + 1)
        def dfs(idx, mask, sz):
            if idx == n_v:
                counts[sz] += 1
                return
            dfs(idx + 1, mask, sz)
            if not (mask & (1 << idx)):
                dfs(idx + 1, mask | adj[idx], sz + 1)
        dfs(0, 0, 0)
        bf_z = [((-1) ** k) * counts[k] for k in range(min(9, n_v + 1))]
        cf_z = exact_star_sq_Z_coeffs(m, min(8, n_v))
        assert bf_z == cf_z, f"Mismatch at m={m}: {bf_z} vs {cf_z}"
    print("[VERIFIED] Closed-form Z_{K_{1,m} x K_{1,m}}(-p) = -p + 2((1-p)^m - p)^m - (1-p)^{m^2} exact on m=1,2,3!")


def probe_star_counterexamples():
    print("\n=== [1A] Exact P_4 and Shearer p_1 on K_{1,m} x K_{1,m} ===")
    print(f"{'m':>3} | {'P4(G)^2':>14} {'P4(G x G)':>14} {'ratio P4':>10} | {'p1(G)^2':>11} {'p1(G x G)':>11} {'p1_ratio':>9} | {'P5_ratio':>9}")
    first_p4_fail = None
    first_p1_fail = None
    for m in [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 18, 20, 25, 30, 50]:
        zg = exact_star_Z_coeffs(m, 6)
        zgg = exact_star_sq_Z_coeffs(m, 6)
        pg = viennot_P_from_Z(zg)
        pgg = viennot_P_from_Z(zgg)
        assert pgg[1] == pg[1] ** 2
        assert pgg[2] == pg[2] ** 2
        assert pgg[3] <= pg[3] ** 2
        r4 = pgg[4] / (pg[4] ** 2)
        r5 = pgg[5] / (pg[5] ** 2)

        # Exact p_1 roots via brentq on closed-form Z(-p)
        f_g = lambda p: (1.0 - p) ** m - p
        p1_g = brentq(f_g, 0.0, 1.0, xtol=1e-15, rtol=1e-15)
        f_gg = lambda p: -p + 2.0 * (((1.0 - p) ** m - p) ** m) - (1.0 - p) ** (m * m)
        # Note p1_gg is the smallest positive root of f_gg (certainly < p1_g)
        # Check sign on grid to bracket smallest root cleanly
        hi = p1_g
        # Since Z_{K_{1,m^2}}(-p) = (1-p)^{m^2} - p, root of K_{1,m^2} is upper bound
        p1_km2 = brentq(lambda p: (1.0 - p) ** (m * m) - p, 0.0, 1.0, xtol=1e-15, rtol=1e-15)
        p1_gg = brentq(f_gg, 0.0, p1_km2, xtol=1e-15, rtol=1e-15)
        p1_ratio = p1_gg / (p1_g ** 2)

        if first_p4_fail is None and pgg[4] > pg[4] ** 2:
            first_p4_fail = (m, pg[4], pgg[4], r4)
        if first_p1_fail is None and p1_gg < p1_g ** 2:
            first_p1_fail = (m, p1_g, p1_gg, p1_ratio)

        flag = ""
        if pgg[4] > pg[4] ** 2:
            flag += " [P4 FAIL!]"
        if p1_gg < p1_g ** 2:
            flag += " [p1 FAIL!]"
        print(f"{m:3d} | {pg[4]**2:14d} {pgg[4]:14d} {r4:10.6f} | {p1_g**2:11.7f} {p1_gg:11.7f} {p1_ratio:9.6f} | {r5:9.5f}{flag}")

    print(f"\nFirst P_4 counterexample: K_{{1,{first_p4_fail[0]}}} x K_{{1,{first_p4_fail[0]}}}: "
          f"P4(G)={first_p4_fail[1]}, P4(G)^2={first_p4_fail[1]**2} < P4(GxG)={first_p4_fail[2]} (ratio={first_p4_fail[3]:.6f})")
    print(f"First Shearer p_1 counterexample: K_{{1,{first_p1_fail[0]}}} x K_{{1,{first_p1_fail[0]}}}: "
          f"p1(G)^2={first_p1_fail[1]**2:.8f} > p1(GxG)={first_p1_fail[2]:.8f} (ratio={first_p1_fail[3]:.6f})")

    # Also check asymmetric K_{1,m1} x K_{1,m2} for even smaller total vertices?
    print("\nChecking minimal P_4 counterexample across K_{1,a} x K_{1,b} (a <= b <= 15):")
    for a in range(1, 15):
        for b in range(a, 15):
            # Exact closed form for K_{1,a} x K_{1,b}:
            # Z(-p) = -p + ((1-p)^a - p)^b + ((1-p)^b - p)^a - (1-p)^{ab}
            # Wait: verify Case 2: B_0L has size b, each j kills col of size a -> ((1-p)^a - p)^b - (1-p)^{ab}!
            # Case 3: B_L0 has size a, each i kills row of size b -> ((1-p)^b - p)^a - (1-p)^{ab}!
            # Total: -p + ((1-p)^a - p)^b + ((1-p)^b - p)^a - (1-p)^{ab}
            def poly_mul(p1, p2, max_n=4):
                r = [0] * (max_n + 1)
                for i in range(max_n + 1):
                    for j in range(max_n + 1 - i):
                        r[i + j] += p1[i] * p2[j]
                return r
            def poly_pow(p1, e, max_n=4):
                r = [0] * (max_n + 1); r[0] = 1
                base = p1[:]
                while e > 0:
                    if e & 1: r = poly_mul(r, base, max_n)
                    base = poly_mul(base, base, max_n)
                    e >>= 1
                return r
            za = exact_star_Z_coeffs(a, 4)
            zb = exact_star_Z_coeffs(b, 4)
            t1 = poly_pow(za, b, 4)
            t2 = poly_pow(zb, a, 4)
            t3 = poly_pow([1, -1, 0, 0, 0], a * b, 4)
            zab = [t1[k] + t2[k] - t3[k] for k in range(5)]
            zab[1] -= 1
            pa = viennot_P_from_Z(za)[4]
            pb = viennot_P_from_Z(zb)[4]
            pab = viennot_P_from_Z(zab)[4]
            if pab > pa * pb and a + b <= 18:
                print(f"  K_{{1,{a}}} x K_{{1,{b}}} ({(a+1)*(b+1)}v): P4(G)P4(H)={pa*pb} < P4(GxH)={pab} (diff={pab-pa*pb:+d}, ratio={pab/(pa*pb):.6f})")


def exact_P4_ursell_coupling_matrix():
    """
    Derive the EXACT 6x6 Ursell coupling matrix for P_4(G) P_4(H) - P_4(G x H)!!
    For any graph H on {0,1,2,3} (edge set E subset of 6 pairs):
      a(H) = (-1)^3 phi^T(H) = sum_{F subset E, connected} (-1)^{|F|-3}
           = T_H(1, 0) = # acyclic orientations of H with unique sink at 0.
    There are 6 isomorphism classes of connected graphs on 4 vertices:
      K4, K4-e (diamond), C4, paw, P4, K_{1,3} (claw).
    """
    print("\n=== [1B] Exact 6x6 Ursell Coupling Matrix for P_4(G) P_4(H) - P_4(G x H) ===")
    pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    pair_idx = {e: k for k, e in enumerate(pairs)}

    def is_connected(mask):
        # BFS from 0
        vis = 1
        q = [0]
        while q:
            u = q.pop()
            for v in range(4):
                if not (vis & (1 << v)):
                    e = (u, v) if u < v else (v, u)
                    if mask & (1 << pair_idx[e]):
                        vis |= (1 << v)
                        q.append(v)
        return vis == 15

    # Precompute a(mask) for all 64 labeled graphs on 4 vertices
    a_val = [0] * 64
    for mask in range(64):
        s = 0
        sub = mask
        while True:
            if is_connected(sub):
                bc = bin(sub).count("1")
                s += (-1) ** (bc - 3)
            if sub == 0:
                break
            sub = (sub - 1) & mask
        a_val[mask] = s

    # Canonical representatives of the 6 connected isomorphism classes on 4 vertices
    reps = {
        "K4":     [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)],
        "K4-e":   [(0,1),(0,2),(0,3),(1,2),(1,3)],
        "C4":     [(0,1),(1,2),(2,3),(0,3)],
        "paw":    [(0,1),(0,2),(1,2),(0,3)],
        "P4":     [(0,1),(1,2),(2,3)],
        "K_{1,3}": [(0,1),(0,2),(0,3)],
    }
    names = list(reps.keys())
    rep_masks = {}
    for nm, edges in reps.items():
        m = 0
        for e in edges:
            m |= (1 << pair_idx[e])
        rep_masks[nm] = m

    perms = list(itertools.permutations(range(4)))
    def permute_mask(mask, p):
        out = 0
        for k, (u, v) in enumerate(pairs):
            if mask & (1 << k):
                pu, pv = p[u], p[v]
                e = (pu, pv) if pu < pv else (pv, pu)
                out |= (1 << pair_idx[e])
        return out

    # Orbit size of each isomorphism class in labeled graphs on 4 vertices
    orb_size = {}
    for nm in names:
        orb = {permute_mask(rep_masks[nm], p) for p in perms}
        orb_size[nm] = len(orb)
        print(f"  {nm:8s}: |E|={len(reps[nm])}, a(H)={a_val[rep_masks[nm]]}, |orb|={len(orb)}, |Aut|={24//len(orb)}")

    # Compute exact rational matrix M[i,j] = (1/36)*a(H_i)*a(H_j) - (1/6) * (1/24)*sum_{p in S4} a(H_i cap p(H_j))
    # Recall:
    #   P_4(G) = (1/6) sum_{u in V^4} a(H_G(u)) = (1/6) sum_{C} N_C(G) * a(C)
    #   where N_C(G) = #{u in V(G)^4 : H_G(u) isomorphic to C}
    #   Wait: by S_4 symmetry of V(G)^4, each labeled graph in orbit(C) appears N_C(G)/|orb(C)| times!
    #   So:
    #     P_4(G) P_4(H) - P_4(G x H) = sum_{i,j} N_i(G) N_j(H) * M_{ij}
    #   where M_{ij} = (1/36) a_i a_j - (1/6) * (1/24) sum_{p in S4} a(rep_i cap p(rep_j))!
    M = [[Fraction(0) for _ in range(6)] for _ in range(6)]
    print("\nExact 6x6 Matrix 144 * M_{ij} in  P_4(G) P_4(H) - P_4(G x H) = sum_{i,j} N_i(G) N_j(H) M_{ij}:")
    header = "         " + "".join(f"{nm:>9s}" for nm in names)
    print(header)
    for i, ni in enumerate(names):
        row_str = f"{ni:8s} "
        for j, nj in enumerate(names):
            mi, mj = rep_masks[ni], rep_masks[nj]
            avg_inter = Fraction(sum(a_val[mi & permute_mask(mj, p)] for p in perms), 24)
            M[i][j] = Fraction(a_val[mi] * a_val[mj], 36) - Fraction(1, 6) * avg_inter
            val144 = M[i][j] * 144
            assert val144.denominator == 1
            row_str += f"{val144.numerator:9d}"
        print(row_str)

    # Check eigenvalues of M!
    M_np = np.array([[float(M[i][j]) for j in range(6)] for i in range(6)])
    evals, evecs = np.linalg.eigh(M_np)
    print("\nEigenvalues of 144 * M:", np.round(evals * 144, 6))
    for k in range(6):
        if evals[k] < -1e-12:
            print(f"  NEGATIVE eigenvalue {evals[k]*144:.6f}, eigenvector: {dict(zip(names, np.round(evecs[:, k], 4)))}")

    # Verify our EXACT 6x6 formula directly on several pairs of graphs (including K_{1,3}, K_{1,6}, C_5, C_7, P_3, K_{2,2})!
    def count_N_C(adj_mat):
        """Count N_C(G) for the 6 connected 4-vertex classes on concurrency graph B = I + A."""
        n = adj_mat.shape[0]
        B = adj_mat | np.eye(n, dtype=int)
        # Classify all 64 masks -> class index (or -1 if disconnected)
        mask_to_cls = [-1] * 64
        for idx, nm in enumerate(names):
            for p in perms:
                mask_to_cls[permute_mask(rep_masks[nm], p)] = idx
        counts = [0] * 6
        for u0 in range(n):
            for u1 in range(n):
                e0 = B[u0, u1]
                for u2 in range(n):
                    e1 = B[u0, u2]
                    e3 = B[u1, u2]
                    for u3 in range(n):
                        m = (e0 | (e1 << 1) | (B[u0, u3] << 2)
                             | (e3 << 3) | (B[u1, u3] << 4) | (B[u2, u3] << 5))
                        c = mask_to_cls[m]
                        if c >= 0:
                            counts[c] += 1
        return counts

    # Verify on K_{1,4} x K_{1,4} and C_5 x C_7!
    def star_adj(m):
        A = np.zeros((m + 1, m + 1), dtype=int)
        A[0, 1:] = 1; A[1:, 0] = 1
        return A
    def cycle_adj(n):
        A = np.zeros((n, n), dtype=int)
        for i in range(n):
            A[i, (i + 1) % n] = 1
            A[i, (i - 1) % n] = 1
        return A

    N_s4 = count_N_C(star_adj(4))
    pred_diff = sum(N_s4[i] * N_s4[j] * M[i][j] for i in range(6) for j in range(6))
    p4_s4 = viennot_P_from_Z(exact_star_Z_coeffs(4, 4))[4]
    p4_s4sq = viennot_P_from_Z(exact_star_sq_Z_coeffs(4, 4))[4]
    assert pred_diff == p4_s4 ** 2 - p4_s4sq, f"Mismatch: {pred_diff} vs {p4_s4**2 - p4_s4sq}"
    print(f"\n[VERIFIED] Exact 6x6 Ursell identity on K_{{1,4}} x K_{{1,4}}: "
          f"formula={pred_diff} == exact={p4_s4**2 - p4_s4sq} (err=0)!")

    # Also check K_{m,m} (regular bipartite!) and K_{1,m} asymptotically!
    print("\nChecking regular complete bipartite K_{m,m} x K_{m,m} for m=1..20:")
    def kmm_Z(m, max_n=5):
        # Z_{K_{m,m}}(-p) = 2(1-p)^m - 1
        from math import comb
        c = [0] * (max_n + 1)
        for k in range(min(m, max_n) + 1):
            c[k] = 2 * ((-1) ** k) * comb(m, k)
        c[0] -= 1
        return c

    # Wait: what is Z_{K_{m,m} x K_{m,m}}(-p)?
    # Let's check small m=2,3 directly by N_C formula for K_{m,m}!
    for m in [2, 3, 4]:
        A = np.zeros((2 * m, 2 * m), dtype=int)
        A[:m, m:] = 1; A[m:, :m] = 1
        N = count_N_C(A)
        diff = sum(N[i] * N[j] * M[i][j] for i in range(6) for j in range(6))
        p4_g = sum(N[i] * a_val[rep_masks[names[i]]] for i in range(6)) // 6
        print(f"  K_{{{m},{m}}} x K_{{{m},{m}}}: P4(G)={p4_g}, P4(G)^2 - P4(GxG) = {diff} (ratio={(p4_g**2 - float(diff))/(p4_g**2):.6f})")

    # Check regular triangle-free / girth>=5 graphs: C_5, C_7, Petersen!
    # Petersen graph (10v, 3-regular, girth 5 -> LOTS of claws K_{1,3}!)
    pet_edges = [(0,1),(1,2),(2,3),(3,4),(4,0),(5,7),(7,9),(9,6),(6,8),(8,5),(0,5),(1,6),(2,7),(3,8),(4,9)]
    A_pet = np.zeros((10, 10), dtype=int)
    for u, v in pet_edges:
        A_pet[u, v] = A_pet[v, u] = 1
    N_pet = count_N_C(A_pet)
    diff_pet = sum(N_pet[i] * N_pet[j] * M[i][j] for i in range(6) for j in range(6))
    p4_pet = sum(N_pet[i] * a_val[rep_masks[names[i]]] for i in range(6)) // 6
    print(f"  Petersen x Petersen: N_C={dict(zip(names, N_pet))}")
    print(f"    P4(Pet)={p4_pet}, P4(Pet)^2 - P4(Pet x Pet) = {diff_pet} (ratio={(p4_pet**2 - float(diff_pet))/(p4_pet**2):.6f})")

    # What about ANY d-regular girth >= 5 graph (NO triangles, NO C_4s!) as d -> infinity?!
    # Let's express N_C(G) EXACTLY as a function of (n, d) for ANY d-regular graph of girth >= 5!!
    #Wait: for a d-regular graph G of girth >= 5 (no C_3, no C_4):
    # What are the leading O(n d^3) terms of N_C(G) for the 6 connected 4-vertex concurrency graphs?!
    # A 4-tuple (u0,u1,u2,u3) has 4 distinct vertices ONLY for P_4 and K_{1,3} (since no C_3, no C_4!):
    #   - 4 distinct forming K_{1,3}: pick center (n), 3 distinct ordered leaves (d(d-1)(d-2)),
    #     times 4 positions for center = 4 n d(d-1)(d-2) ~ 4 n d^3!!
    #   - 4 distinct forming P_4: pick ordered path of 4 distinct vertices (n d (d-1)^2)
    #     times (4!/2 = 12 ways to assign 4 labels to P_4? Wait: each labeled P_4 is an ordered 4-tuple
    #     with specific adjacencies; there are 12 labeled P_4s on 4 slots, and each undirected P_4 has 2
    #     orientations -> 12 * (n d (d-1)^2 / 2)? Wait: NO! An ordered 4-tuple of vertices (u0,u1,u2,u3)
    #     forms a specific labeled P_4 with edge pattern a-b-c-d iff u_a-u_b-u_c-u_d is a path of 4 distinct
    #     vertices! There are 12 labeled P_4 graphs on {0,1,2,3}, and each has n d (d-1)^2 ordered realizations
    #     (wait: u_a-u_b-u_c-u_d and u_d-u_c-u_b-u_a give the SAME labeled graph, so divide by 1? Wait:
    #     for fixed labeled P_4: 0-1-2-3, the number of tuples (u0,u1,u2,u3) realizing 0-1-2-3 is
    #     n * d * (d-1) * (d-1)!! And there are 12 labeled P_4s, so N_{P4} = 12 n d (d-1)^2 ~ 12 n d^3!!)
    # CHECK THAT ON PETERSEN (n=10, d=3, girth=5)!
    #   4*10*3*2*1 = 240 for K_{1,3} (4 distinct)! Plus repeated vertices? Can repeated vertices give K_{1,3}?
    #   NO! Because equal vertices are adjacent, so any repeat creates a K_2 which if connected to rest creates a triangle (paw/K4-e/K4), NEVER K_{1,3} or P_4!
    #   Check P_4: 12 * 10 * 3 * 2 * 2 = 1440!!
    # Let's check N_pet['K_{1,3}'] and N_pet['P4'] above!
    # AND WHAT IS THE LEADING O(n^2 d^6) TERM OF P_4(G)^2 - P_4(G x G) FOR A d-REGULAR GIRTH>=5 GRAPH?!
    vec_reg_g5 = [0, 0, 0, 0, 12, 4]  # leading coefficients of n d^3 for [K4, K4-e, C4, paw, P4, K_{1,3}]
    lead = sum(vec_reg_g5[i] * vec_reg_g5[j] * M[i][j] for i in range(6) for j in range(6))
    print(f"\nAsymptotic d-regular girth>=5 leading term (n^2 d^6 coeff of P4(G)^2 - P4(GxG)): {lead} = {float(lead):.6f}!")
    print("  (Checking on (P4, K_{1,3}) block: 12*12*M[4,4] + 2*12*4*M[4,5] + 4*4*M[5,5] = "
          f"{144*M[4][4]} + {96*M[4][5]} + {16*M[5][5]} = {lead})")


if __name__ == "__main__":
    verify_closed_form_small_m()
    probe_star_counterexamples()
    exact_P4_ursell_coupling_matrix()
