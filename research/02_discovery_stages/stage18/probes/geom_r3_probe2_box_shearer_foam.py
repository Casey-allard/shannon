import math
import itertools
import sys
import numpy as np
from scipy.optimize import linprog, minimize

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage18/probes")


def mk_cycle(n):
    adj = [set() for _ in range(n)]
    for i in range(n):
        adj[i].add((i + 1) % n)
        adj[i].add((i - 1) % n)
    return n, adj


def mk_compl(n, adj):
    return n, [set(range(n)) - adj[i] - {i} for i in range(n)]


def strong_prod(n1, a1, n2, a2):
    n = n1 * n2
    adj = [set() for _ in range(n)]
    for u1 in range(n1):
        for u2 in range(n2):
            u = u1 * n2 + u2
            for v1 in ({u1} | a1[u1]):
                for v2 in ({u2} | a2[u2]):
                    v = v1 * n2 + v2
                    if v != u:
                        adj[u].add(v)
    return n, adj


def min_max_dot_svc(n, edges_bar, k, trials=10, seed=42):
    """Find V in R^{n x k} with unit rows minimizing max_{(i,j) in edges_bar} (v_i . v_j).
    If max dot < 0, proves d_svc(G^c) <= k => Phi_Box(G) <= k + 1 by Mind 5's Lemma!"""
    ei = np.array([e[0] for e in edges_bar], dtype=int)
    ej = np.array([e[1] for e in edges_bar], dtype=int)
    rng = np.random.default_rng(seed)
    best_max = 1e9
    best_V = None

    for tr in range(trials):
        X = rng.normal(0, 1.0, size=(n, k))
        for beta in [8.0, 30.0, 120.0, 500.0]:
            def fun_grad(x_flat):
                M = x_flat.reshape(n, k)
                norms = np.linalg.norm(M, axis=1, keepdims=True) + 1e-12
                U = M / norms
                dots = np.sum(U[ei] * U[ej], axis=1)
                dmax = float(np.max(dots))
                ex = np.exp(beta * (dots - dmax))
                Z = float(np.sum(ex))
                val = dmax + math.log(Z) / beta
                w = ex / Z  # shape (m,)
                # d(val)/dU_i = sum_{e=(i,j)} w_e U_j
                gU = np.zeros_like(U)
                np.add.at(gU, ei, w[:, None] * U[ej])
                np.add.at(gU, ej, w[:, None] * U[ei])
                # Project gU tangent to unit sphere: d/dM = (gU - (gU.U) U) / norm
                proj = gU - np.sum(gU * U, axis=1, keepdims=True) * U
                gM = proj / norms
                return val, gM.ravel()

            res = minimize(fun_grad, X.ravel(), method="L-BFGS-B", jac=True, options={"maxiter": 250})
            X = res.x.reshape(n, k)
        U = X / (np.linalg.norm(X, axis=1, keepdims=True) + 1e-12)
        m_dot = float(np.max(np.sum(U[ei] * U[ej], axis=1)))
        if m_dot < best_max:
            best_max = m_dot
            best_V = U
        if best_max < -0.05:
            break
    return best_max, best_V


def probe_2A_svc_and_phi_box():
    print("=" * 80)
    print("PROBE 2A: DECISIVE Phi_Box(C_5^2) & STRICT VECTOR-COLORING DIMENSION d_svc(G^c)")
    print("=" * 80)
    c5 = mk_cycle(5)
    c7 = mk_cycle(7)
    c7c = mk_compl(*c7)
    c5_2 = strong_prod(*c5, *c5)
    c5_3 = strong_prod(*c5_2, *c5)
    c5_c7c = strong_prod(*c5, *c7c)
    c5_c7 = strong_prod(*c5, *c7)
    c7_c7c = strong_prod(*c7, *c7c)
    c7_2 = strong_prod(*c7, *c7)

    tests = [
        ("C_5^2 (a=5, bcf=6.25)", c5_2, [4, 5, 6], 20),
        ("C_5 x C_7^c (a=4, bcf=5.83)", c5_c7c, [3, 4, 5], 12),
        ("C_5 x C_7 (a=7, bcf=8.75)", c5_c7, [6, 7, 8], 10),
        ("C_7 x C_7^c (a=7, bcf=8.17)", c7_c7c, [6, 7, 8], 8),
        ("C_7^2 (a=10, bcf=12.25)", c7_2, [9, 10, 11], 8),
        ("C_5^3 (a=10, th=11.18, bcf=15.63)", c5_3, [9, 10, 11, 12], 4),
    ]
    for name, (n, adj), ks, ntr in tests:
        _, adj_bar = mk_compl(n, adj)
        edges_bar = [(u, v) for u in range(n) for v in adj_bar[u] if u < v]
        print(f"\n  {name} [|V|={n}, |E(G^c)|={len(edges_bar)}]:")
        for k in ks:
            md, V = min_max_dot_svc(n, edges_bar, k, trials=ntr, seed=100 + k)
            verdict = f"PASS! => Phi_Box <= {k+1}" if md < -1e-6 else "FAIL (max dot >= 0)"
            print(f"    R^{k:2d}: min max(v_i . v_j) = {md:+.6f}  [{verdict}]")
            if md < -1e-6:
                # Double-check independently!
                G = V @ V.T
                chk = max(G[u, v] for u, v in edges_bar)
                assert chk < 0.0
                break


def probe_2B_SA3_d3_and_c7c():
    print("\n" + "=" * 80)
    print("PROBE 2B: EXACT SYMMETRY-REDUCED HANDELMAN-3 / SA-3 LP ON C_7^3 AND C_7^c (ISO V)")
    print("=" * 80)
    # 1. Exact SA-3 on C_7^c using Isomorphism V strictly positive triangle 3-tensor!
    theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    th_c = 7.0 / theta7
    w1 = 2.0 * math.cos(math.pi / 7.0) - 1.0
    w2 = 1.0 / (2.0 * math.cos(math.pi / 7.0) + 1.0)
    # Isomorphism V triangle weights
    w = np.exp(2j * math.pi / 7.0)
    a_tri = [w**3, -2.0 * math.cos(2.0 * math.pi / 7.0), w**(-3)]
    c3 = sum(x**3 for x in a_tri)
    tri_offsets = [0, 2, 4]
    # Build Z_7 x S_3 orbits of triples in Z_7
    orbs_1d = []
    oid_1d = {}
    omult_1d = []

    def canon_1d(a, b, c):
        cands = []
        for p0, p1, p2 in [(a, b, c), (b, a, c), (c, a, b)]:
            u = (p1 - p0) % 7
            v = (p2 - p0) % 7
            if u > v:
                u, v = v, u
            cands.append((0, u, v))
        return min(cands)

    for u in range(7):
        for v in range(7):
            r = canon_1d(0, u, v)
            if r not in oid_1d:
                oid_1d[r] = len(orbs_1d)
                orbs_1d.append(r)
                omult_1d.append(0)
            omult_1d[oid_1d[r]] += 1
    K1 = len(orbs_1d)
    c_T_c7c = np.zeros(K1)
    for i1, i2, i3 in itertools.product(range(3), repeat=3):
        wt = ((a_tri[i1] * a_tri[i2] * a_tri[i3]) / c3).real
        r = canon_1d(tri_offsets[i1], tri_offsets[i2], tri_offsets[i3])
        c_T_c7c[oid_1d[r]] += 7.0 * wt
    # L_{C_7^c}(0, x): 0->1, +-2->w1, +-3->w2
    L_c7c = [(0, 1.0), (2, w1), (5, w1), (3, w2), (4, w2)]
    eqs = [np.array(omult_1d, dtype=float)]
    rhs = [th_c**3 / 7.0]
    for u in range(7):
        for v in range(u, 7):
            row = np.zeros(K1)
            for x, wL in L_c7c:
                row[oid_1d[canon_1d(x, u, v)]] += wL
            for z in range(7):
                row[oid_1d[canon_1d(z, u, v)]] -= 1.0 / th_c
            eqs.append(row)
            rhs.append(0.0)
    res_c7c = linprog(c=c_T_c7c / th_c, A_eq=np.array(eqs), b_eq=np.array(rhs), bounds=(0, None), method="highs")
    print(f"  C_7^c (Iso V) SA-3 Exact LP (K={K1}): c_SA3(C_7^c) = {res_c7c.fun:.6f} (const = 1.080083)")

    # 2. Exact SA-3 on C_7^3 using FULL hyperoctahedral symmetry B_3 (48 signed perms) x Z_7^3 x S_3!
    # Check how many (B_3 x Z_7^3 x S_3) orbits of triples exist in Z_7^3 (343 verts)!
    # A triple (0, u, v) has 343*343 = 117,649 ordered pairs; divided by 48*6 = 288 -> ~450 orbits!!
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    beta7 = math.cos(math.pi / 14.0) / math.cos(3.0 * math.pi / 14.0)
    # Precompute all 48 signed permutations of Z_7^3!
    perms3 = list(itertools.permutations(range(3)))
    signs3 = list(itertools.product((-1, 1), repeat=3))
    B3_ops = [(p, s) for p in perms3 for s in signs3]

    # Map every u in Z_7^3 to canonical orbit rep under B_3, and build fast canonicalizer for (0, u, v)
    pts3 = list(itertools.product(range(7), repeat=3))
    idx3 = {p: i for i, p in enumerate(pts3)}
    # Precompute B3 action table: act[op_id, v_id]
    act = np.zeros((48, 343), dtype=np.int16)
    for op_i, (p, s) in enumerate(B3_ops):
        for vi, pt in enumerate(pts3):
            npt = tuple((s[k] * pt[p[k]]) % 7 for k in range(3))
            act[op_i, vi] = idx3[npt]

    # Precompute subtraction table sub[a, b] = a - b mod 7
    sub = np.zeros((343, 343), dtype=np.int16)
    for i, a in enumerate(pts3):
        for j, b in enumerate(pts3):
            sub[i, j] = idx3[((a[0] - b[0]) % 7, (a[1] - b[1]) % 7, (a[2] - b[2]) % 7)]

    # Build canonical orbit ID for every pair (u, v) in 0..342 x 0..342 (representing triple (0, u, v))
    pair_orb = np.full((343, 343), -1, dtype=np.int32)
    orb_mult = []
    K3 = 0
    for u in range(343):
        for v in range(u, 343):
            if pair_orb[u, v] != -1:
                continue
            oid = K3
            K3 += 1
            # Mark all (B_3 x S_3-shifts) images of (0, u, v)!
            # 3 shifts: (0, u, v), (0, -u, v-u), (0, -v, u-v)
            u_neg = sub[0, u]; v_neg = sub[0, v]
            v_mu = sub[v, u]; u_mv = sub[u, v]
            base_pairs = [(u, v), (v, u), (u_neg, v_mu), (v_mu, u_neg), (v_neg, u_mv), (u_mv, v_neg)]
            cnt = 0
            for a, b in base_pairs:
                aa = act[:, a]
                bb = act[:, b]
                for op_i in range(48):
                    x, y = int(aa[op_i]), int(bb[op_i])
                    if pair_orb[x, y] == -1:
                        pair_orb[x, y] = oid
                        cnt += 1
            orb_mult.append(cnt)

    print(f"  C_7^3 B_3-symmetric SA-3 orbit count: K = {K3} (total ordered pairs = {sum(orb_mult)} == 343^2={343**2}!)")
    assert sum(orb_mult) == 343 * 343

    # Build objective c_T for T_{beta_7} on C_7^3:
    # N * sum_{u,v,w in {0,1}^3} (1/8) beta7^spread M(u, v, w)
    # Note: M(u, v, w) = M(0, v-u, w-u) -> pair_orb[sub[v,u], sub[w,u]]!
    c_T3 = np.zeros(K3, dtype=float)
    box3 = list(itertools.product((0, 1), repeat=3))
    box3_idx = [idx3[p] for p in box3]
    for iu, u_b in enumerate(box3):
        ui = box3_idx[iu]
        for iv, v_b in enumerate(box3):
            vi = box3_idx[iv]
            for iw, w_b in enumerate(box3):
                wi = box3_idx[iw]
                sp = sum(int(not (u_b[k] == v_b[k] == w_b[k])) for k in range(3))
                oid = pair_orb[sub[vi, ui], sub[wi, ui]]
                c_T3[oid] += 343.0 * (0.125) * (beta7**sp)

    M_const3 = np.full(K3, (theta7**9) / (343.0**3))
    g_chk3 = (c_T3 @ M_const3) / (theta7**3)

    # Build B_3-unique (u, v) pair representatives for the L^(1) moment equations!
    # Two pairs (u, v) and (u', v') in the same B_3 x swap orbit give IDENTICAL equations!
    pair_seen = np.zeros((343, 343), dtype=bool)
    eq_pairs = []
    for u in range(343):
        for v in range(u, 343):
            if pair_seen[u, v]:
                continue
            eq_pairs.append((u, v))
            au = act[:, u]; av = act[:, v]
            for op_i in range(48):
                x, y = int(au[op_i]), int(av[op_i])
                pair_seen[x, y] = True
                pair_seen[y, x] = True

    print(f"  C_7^3 B_3-unique L^(1) moment equations: {len(eq_pairs)}")
    L3_nbrs = []
    for dpt in itertools.product((-1, 0, 1), repeat=3):
        h = sum(c != 0 for c in dpt)
        L3_nbrs.append((idx3[(dpt[0] % 7, dpt[1] % 7, dpt[2] % 7)], u1**h))

    inv_th3 = 1.0 / (theta7**3)
    eq_rows3 = [np.array(orb_mult, dtype=float)]
    eq_rhs3 = [(theta7**9) / 343.0]
    for u, v in eq_pairs:
        row = np.zeros(K3, dtype=float)
        # sum_x L(0, x) M(x, u, v) = sum_x L(0, x) M(0, u-x, v-x)
        for x, wL in L3_nbrs:
            row[pair_orb[sub[u, x], sub[v, x]]] += wL
        # - (1/theta^3) sum_w M(w, u, v)
        ux = sub[u, :]
        vx = sub[v, :]
        oids = pair_orb[ux, vx]
        np.add.at(row, oids, -inv_th3)
        eq_rows3.append(row)
        eq_rhs3.append(0.0)

    A_eq3 = np.array(eq_rows3)
    b_eq3 = np.array(eq_rhs3)
    assert np.max(np.abs(A_eq3 @ M_const3 - b_eq3)) < 1e-10
    res3 = linprog(c=c_T3 / (theta7**3), A_eq=A_eq3, b_eq=b_eq3, bounds=(0.0, None), method="highs")
    print(f"  C_7^3 SA-3 Exact LP: const={g_chk3:.6f}, EXACT c_SA3(C_7^3) = {res3.fun:.6f} "
          f"(per-dim = {res3.fun**(1/3):.6f}, status={res3.message})")
    if res3.success:
        m3_diag = 343.0 * res3.x[pair_orb[0, 0]] / (theta7**3)
        print(f"    at SA-3 opt: E[sum f^3]/th^3 = {m3_diag:.6f}")


def probe_2C_shearer_counterexample_hunt():
    print("\n" + "=" * 80)
    print("PROBE 2C: 300-PAIR ADVERSARIAL COUNTEREXAMPLE HUNT FOR SHEARER p_1(G x H) >= p_1(G) p_1(H)")
    print("=" * 80)

    def indep_poly(n, adj_m):
        memo = {}
        def rec(mask):
            if mask == 0:
                return [1]
            if mask in memo:
                return memo[mask]
            best_v = -1; best_d = -1
            tmp = mask
            while tmp:
                lsb = tmp & -tmp
                v = lsb.bit_length() - 1
                d = (adj_m[v] & mask).bit_count()
                if d > best_d:
                    best_d = d; best_v = v
                tmp ^= lsb
            if best_d == 0:
                k = mask.bit_count()
                res = [math.comb(k, j) for j in range(k + 1)]
                memo[mask] = res; return res
            p1 = rec(mask & ~(1 << best_v))
            p2 = rec(mask & ~(adj_m[best_v] | (1 << best_v)))
            res = [0] * max(len(p1), len(p2) + 1)
            for i, c in enumerate(p1): res[i] += c
            for i, c in enumerate(p2): res[i + 1] += c
            memo[mask] = res; return res
        return rec((1 << n) - 1)

    def get_p1(n, adj_m):
        poly = indep_poly(n, adj_m)
        # Binary search on [0, 1] for smallest positive root of Z(-p) = 0? No, use np.roots!
        roots = np.roots(poly[::-1])
        return min(abs(r) for r in roots)

    def sprod_m(n1, a1, n2, a2):
        n = n1 * n2; adj = [0] * n
        for u1 in range(n1):
            for u2 in range(n2):
                u = u1 * n2 + u2
                for v1 in range(n1):
                    if v1 == u1 or ((a1[u1] >> v1) & 1):
                        for v2 in range(n2):
                            if v2 == u2 or ((a2[u2] >> v2) & 1):
                                v = v1 * n2 + v2
                                if v != u:
                                    adj[u] |= 1 << v
        return n, adj

    def is_conn(n, a):
        seen = 1; q = [0]
        while q:
            u = q.pop()
            nb = a[u] & ~seen
            while nb:
                lsb = nb & -nb; v = lsb.bit_length() - 1
                seen |= lsb; q.append(v); nb ^= lsb
        return seen == (1 << n) - 1

    # Build extreme asymmetric graphs (n <= 7 so product <= 36..42 is fast!)
    graphs = []
    # Lollipops K_a + P_b, brooms, K_{a,b}, split graphs, wheels
    def mk_bip(a, b):
        n = a + b; m = [0] * n
        for i in range(a):
            for j in range(a, n):
                m[i] |= 1 << j; m[j] |= 1 << i
        return f"K_{a},{b}", n, m

    def mk_lollipop(k, tail):
        n = k + tail; m = [0] * n
        for i in range(k):
            for j in range(i + 1, k):
                m[i] |= 1 << j; m[j] |= 1 << i
        for i in range(k - 1, n - 1):
            m[i] |= 1 << (i + 1); m[i + 1] |= 1 << i
        return f"Lol({k},{tail})", n, m

    def mk_broom(k, leaves):
        # K_k with one vertex attached to `leaves` pendant vertices
        n = k + leaves; m = [0] * n
        for i in range(k):
            for j in range(i + 1, k):
                m[i] |= 1 << j; m[j] |= 1 << i
        for j in range(k, n):
            m[0] |= 1 << j; m[j] |= 1 << 0
        return f"Broom({k},{leaves})", n, m

    def mk_split(k, ind):
        # Clique K_k, indep set of size ind, each ind connected to half of K_k
        n = k + ind; m = [0] * n
        for i in range(k):
            for j in range(i + 1, k):
                m[i] |= 1 << j; m[j] |= 1 << i
        for j in range(k, n):
            for i in range(min(2, k)):
                m[i] |= 1 << j; m[j] |= 1 << i
        return f"Split({k},{ind})", n, m

    graphs += [
        mk_bip(1, 5), mk_bip(2, 4), mk_bip(2, 5), mk_bip(3, 3),
        mk_lollipop(3, 3), mk_lollipop(4, 2), mk_lollipop(4, 3),
        mk_broom(3, 3), mk_broom(4, 3), mk_broom(2, 4),
        mk_split(3, 3), mk_split(4, 2),
    ]
    # Add 25 random connected 5-vertex and 6-vertex graphs!
    rng = np.random.default_rng(777)
    for idx in range(25):
        n = 5 if idx < 15 else 6
        p_e = rng.uniform(0.25, 0.75)
        while True:
            m = [0] * n
            for i in range(n):
                for j in range(i + 1, n):
                    if rng.random() < p_e:
                        m[i] |= 1 << j; m[j] |= 1 << i
            if is_conn(n, m):
                graphs.append((f"R{n}_{idx}", n, m))
                break

    p1_vals = [(nm, n, m, get_p1(n, m)) for nm, n, m in graphs]
    min_ratio = 1e9
    min_pair = None
    tested = 0
    fails = []
    # Test all pairs with n1 * n2 <= 36 (fast!)
    for i in range(len(p1_vals)):
        nm1, n1, m1, p1 = p1_vals[i]
        for j in range(i, len(p1_vals)):
            nm2, n2, m2, p2 = p1_vals[j]
            if n1 * n2 > 36:
                continue
            tested += 1
            n12, m12 = sprod_m(n1, m1, n2, m2)
            p12 = get_p1(n12, m12)
            r = p12 / (p1 * p2)
            if r < min_ratio:
                min_ratio = r
                min_pair = (nm1, nm2, p1, p2, p12, r)
            if r < 1.0 - 1e-9:
                fails.append((nm1, nm2, r))
    print(f"  Tested {tested} extreme connected pairs (|V_1 x V_2| <= 36): FAILS = {len(fails)}")
    print(f"  Tightest ratio = {min_ratio:.8f} on {min_pair[0]} x {min_pair[1]} "
          f"(p1={min_pair[2]:.5f}, p2={min_pair[3]:.5f}, p12={min_pair[4]:.5f})")
    if fails:
        print("  COUNTEREXAMPLES FOUND:", fails[:5])


if __name__ == "__main__":
    probe_2A_svc_and_phi_box()
    probe_2B_SA3_d3_and_c7c()
    probe_2C_shearer_counterexample_hunt()
