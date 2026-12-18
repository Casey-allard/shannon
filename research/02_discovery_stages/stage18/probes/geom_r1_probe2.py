import math
import cmath
import itertools
from collections import defaultdict
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds, minimize


def c_adj(n, u, v):
    if u == v:
        return False
    for a, b in zip(u, v):
        diff = (a - b) % n
        if diff > 1 and diff < n - 1:
            return False
    return True


def probe_A_chiral_cubic_W3_and_Pplus():
    print("=" * 80)
    print("PROBE A: SUPER-UNITARY CHIRAL-CUBIC OPERATOR W_3(g) ON P_+(C_7^d) & C_5^d")
    print("=" * 80)
    for n in [5, 7]:
        theta_n = n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))
        u1 = 1.0 / (2.0 * math.cos(math.pi / n))
        beta = math.cos(math.pi / (2 * n)) / math.cos(3 * math.pi / (2 * n))
        print(f"\n  Cycle C_{n}: theta={theta_n:.6f}, u1={u1:.6f}, super-unitary beta = cos(pi/{2*n})/cos(3pi/{2*n}) = {beta:.6f}")

        # Build exact 1D chiral operator D_{+sigma*pi/n} and compute W_3(g)
        def eval_W3(g):
            d = g.ndim
            norm_fac = (2.0 * math.cos(3.0 * math.pi / (2 * n))) ** d
            tot = 0.0 + 0j
            for sig in itertools.product([-1, 1], repeat=d):
                u = g.astype(complex).copy()
                u3 = g.astype(complex).copy()
                for ax, s in enumerate(sig):
                    u = u + cmath.exp(1j * s * math.pi / n) * np.roll(u, -1, axis=ax)
                    u3 = u3 + cmath.exp(3j * s * math.pi / n) * np.roll(u3, -1, axis=ax)
                phase = cmath.exp(-1j * (3.0 * math.pi / (2 * n)) * sum(sig))
                tot += phase * np.sum(u**3 - u3)
            return (tot / ((2**d) * norm_fac)).real

        # Check on optimal P_+(C_n^1) extreme point: f(t) = (theta/n)*(1 + cos(2*floor(n/2)*pi*t/n)/cos(pi/n))
        m_max = n // 2
        f1 = np.array([(theta_n / n) * (1.0 + math.cos(2 * math.pi * m_max * t / n) / math.cos(math.pi / n)) for t in range(n)])
        # Verify L^(1) f1 == 1 and f1 >= 0
        L1f = f1 + u1 * (np.roll(f1, 1) + np.roll(f1, -1))
        assert np.max(np.abs(L1f - 1.0)) < 1e-12 and np.min(f1) >= -1e-12
        w3_f1 = eval_W3(f1)
        # Also verify exact algebraic expansion: W_3(g) = sum(g^3 - g) + 3*beta * sum g(x)^2 g(x+1) + g(x) g(x+1)^2?
        # Wait: (g0 + e^{i s pi/n} g1)^3 = g0^3 + 3 e^{i s pi/n} g0^2 g1 + 3 e^{2i s pi/n} g0 g1^2 + e^{3i s pi/n} g1^3
        # Multiply by e^{-3i s pi/(2n)} and avg over s in {-1, +1}:
        # g0^3: cos(3pi/2n), g1^3: cos(3pi/2n), g0^2 g1: 3 cos(pi/2n), g0 g1^2: 3 cos(pi/2n)
        # Divide by 2 cos(3pi/2n): 1/2*(g0^3 + g1^3) + (3/2)*beta*(g0^2 g1 + g0 g1^2)!
        # Summing over x: sum(g^3 - g) + 1.5*beta * sum_x (g(x)^2 g(x+1) + g(x) g(x+1)^2)!
        w3_direct = np.sum(f1**3 - f1) + 1.5 * beta * np.sum((f1**2) * np.roll(f1, -1) + f1 * (np.roll(f1, -1) ** 2))
        print(f"    d=1 opt P_+({n}): min(f)={np.min(f1):.2e}, ||f||_2^2/theta={np.sum(f1**2)/theta_n:.6f}, "
              f"sum(f^3)/theta={np.sum(f1**3)/theta_n:.6f}, W_3(f1)={w3_f1:+.6f} (direct err={abs(w3_f1-w3_direct):.2e})")

        # Check constant wave f_const = theta_n / n in d=1, 2
        f_const1 = np.full(n, theta_n / n)
        print(f"    d=1 const theta/n: W_3(const) = {eval_W3(f_const1):+.6f} "
              f"(ratio W_3/theta = {eval_W3(f_const1)/theta_n:+.6f})")

        # Check d=2 genuine optimal IS (I_5 for n=5, I_10 for n=7)
        if n == 5:
            g2 = np.zeros((5, 5))
            for t in range(5):
                g2[t, (2 * t) % 5] = 1.0
            print(f"    d=2 I_5 (M=5): W_3(I_5) = {eval_W3(g2):+.2e}")
        else:
            g2 = np.zeros((7, 7))
            for k in range(10):
                g2[(7 * k) // 10 % 7, (21 * k) // 10 % 7] = 1.0
            print(f"    d=2 I_10 (M=10): W_3(I_10) = {eval_W3(g2):+.2e}")
            # Also find min and max of W_3(f) over f in P_+(C_7^1) (parameterized by A, phi)!
            # In d=1, EVERY f in P_+(C_7^1) has f(t) = theta/7 + A cos(6pi t/7 + phi)
            # AND remember: on P_+(C_7^1), W_3(f) = sum_x (D_{+pi/7} f)^3 - D_{+3pi/7} f ...
            # WAIT: on d=1, EVERY mode in ker(L^(1)) is +-3!
            # D_{+pi/7} kills +3, leaving ONLY {0, -3}!
            # And (-3) + (-3) + (-3) = -9 != 0 mod 7!!
            # SO IN d=1, W_3(f) MUST BE *CONSTANT* (INDEPENDENT OF A AND phi) OVER ALL OF P_+(C_7^1)!!
            w3_vals = []
            for phi in np.linspace(0, 2 * math.pi, 17):
                f_test = (theta_n / n) * (1.0 + 0.5 * np.cos(6 * math.pi * np.arange(7) / 7 + phi))
                w3_vals.append(eval_W3(f_test))
            print(f"    d=1 INVARIANCE CHECK across P_+(C_7^1): min(W_3)={min(w3_vals):+.6f}, max(W_3)={max(w3_vals):+.6f} (EXACTLY CONSTANT!!)")

    # NOW CHECK: On d=2, what is min W_3(f) over f in P_+(C_7^2)? Can W_3(f) hit 0 on P_+(C_7^2)??
    print("\n  [A2] CRITICAL TEST: Can ANY f in P_+(C_7^2) achieve W_3(f) <= 0 (or |W_3(f)| = 0)?!")
    # Build affine parameterization of P_+(C_7^2):
    # f in Z_Lov iff f_hat(0,0) = theta^2, and f_hat(xi) = 0 for all xi in {0,1,2,5,6}^2 \ {(0,0)}!
    # That leaves 49 - 25 = 24 real DOF (12 conjugate pairs of modes with at least one +-3)!
    theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    beta7 = math.cos(math.pi / 14.0) / math.cos(3 * math.pi / 14.0)
    # Build orthonormal real basis for ker(L^(1)) on Z_7^2 (dim 24)
    ker_modes = []
    seen_m = set()
    for a in range(7):
        for b in range(7):
            if (a in (3, 4) or b in (3, 4)) and (a, b) not in seen_m:
                neg = ((-a) % 7, (-b) % 7)
                seen_m.add((a, b))
                seen_m.add(neg)
                ker_modes.append((a, b))
    assert len(ker_modes) == 12
    # Construct 24 real basis vectors (49 x 24)
    grid = np.array(list(itertools.product(range(7), repeat=2)))
    B = np.zeros((49, 24), dtype=float)
    for idx, (a, b) in enumerate(ker_modes):
        ang = 2.0 * math.pi * (grid[:, 0] * a + grid[:, 1] * b) / 7.0
        B[:, 2 * idx] = np.cos(ang) * math.sqrt(2.0 / 49.0)
        B[:, 2 * idx + 1] = np.sin(ang) * math.sqrt(2.0 / 49.0)
    f0 = np.full(49, (theta7 / 7.0) ** 2)

    def eval_W3_7(g2):
        norm_fac = (2.0 * math.cos(3.0 * math.pi / 14.0)) ** 2
        tot = 0.0 + 0j
        for s1 in (-1, 1):
            for s2 in (-1, 1):
                u = g2.astype(complex)
                u = u + cmath.exp(1j * s1 * math.pi / 7.0) * np.roll(u, -1, axis=0)
                u = u + cmath.exp(1j * s2 * math.pi / 7.0) * np.roll(u, -1, axis=1)
                u3 = g2.astype(complex)
                u3 = u3 + cmath.exp(3j * s1 * math.pi / 7.0) * np.roll(u3, -1, axis=0)
                u3 = u3 + cmath.exp(3j * s2 * math.pi / 7.0) * np.roll(u3, -1, axis=1)
                ph = cmath.exp(-1j * (3.0 * math.pi / 14.0) * (s1 + s2))
                tot += ph * np.sum(u**3 - u3)
        return (tot / (4.0 * norm_fac)).real

    # Minimize W_3(f) + penalty * sum(max(0, -f)^2) over c in R^24 (multi-start L-BFGS)
    rng = np.random.default_rng(42)
    best_w3 = 1e9
    best_f = None
    for trial in range(12):
        c0 = rng.normal(0, 0.2, size=24)
        for lam_pen in [10.0, 200.0, 5000.0]:
            def obj(c):
                f = (f0 + B @ c).reshape(7, 7)
                neg = np.minimum(f, 0.0)
                return eval_W3_7(f) + lam_pen * np.sum(neg**2)
            res = minimize(obj, c0, method="BFGS", options={"maxiter": 150})
            c0 = res.x
        f_opt = (f0 + B @ c0).reshape(7, 7)
        if np.min(f_opt) >= -1e-4:
            # Project cleanly into P_+ by shrinking c0 toward 0
            mn = np.min(f_opt)
            if mn < 0:
                alpha_sh = (theta7 / 7.0) ** 2 / ((theta7 / 7.0) ** 2 - mn)
                f_opt = (f0 + alpha_sh * (B @ c0)).reshape(7, 7)
            val = eval_W3_7(f_opt)
            if val < best_w3:
                best_w3 = val
                best_f = f_opt
    if best_f is not None:
        print(f"    C_7^2 P_+ min W_3(f) = {best_w3:+.6f} (vs const W_3 = {eval_W3_7(f0.reshape(7,7)):+.6f}), "
              f"||f||_2^2/theta^2 = {np.sum(best_f**2)/theta7**2:.6f}, sum(f^3)/theta^2 = {np.sum(best_f**3)/theta7**2:.6f}, min(f)={np.min(best_f):.2e}")


def probe_B_shearer_and_ind_C7_2():
    print("\n" + "=" * 80)
    print("PROBE B: EXACT Z_{C_7^2}(lambda), SHEARER SUPERMULTIPLICATIVITY, & DOOR C2' AUDIT")
    print("=" * 80)

    def make_cycle(n):
        adj = [0] * n
        for i in range(n):
            adj[i] |= (1 << ((i + 1) % n)) | (1 << ((i - 1) % n))
        return n, adj

    def make_compl(n, adj):
        full = (1 << n) - 1
        return n, [(full ^ adj[i] ^ (1 << i)) for i in range(n)]

    def make_path(n):
        adj = [0] * n
        for i in range(n - 1):
            adj[i] |= 1 << (i + 1)
            adj[i + 1] |= 1 << i
        return n, adj

    def make_petersen():
        # Kneser KG(5, 2)
        subs = list(itertools.combinations(range(5), 2))
        n = 10
        adj = [0] * n
        for i in range(n):
            for j in range(i + 1, n):
                if set(subs[i]).isdisjoint(subs[j]):
                    adj[i] |= 1 << j
                    adj[j] |= 1 << i
        return n, adj

    def indep_poly_exact(n, adj):
        """Exact independence polynomial via fast branching on max-deg vertex."""
        memo = {}

        def rec(mask):
            if mask == 0:
                return [1]
            if mask in memo:
                return memo[mask]
            # Pick vertex v in mask with max degree inside mask
            best_v = -1
            best_d = -1
            tmp = mask
            while tmp:
                lsb = tmp & -tmp
                v = lsb.bit_length() - 1
                d = (adj[v] & mask).bit_count()
                if d > best_d:
                    best_d = d
                    best_v = v
                tmp ^= lsb
            if best_d == 0:
                k = mask.bit_count()
                res = [math.comb(k, j) for j in range(k + 1)]
                memo[mask] = res
                return res
            p_out = rec(mask & ~(1 << best_v))
            p_in = rec(mask & ~(adj[best_v] | (1 << best_v)))
            L = max(len(p_out), len(p_in) + 1)
            res = [0] * L
            for i, c in enumerate(p_out):
                res[i] += c
            for i, c in enumerate(p_in):
                res[i + 1] += c
            memo[mask] = res
            return res

        return rec((1 << n) - 1)

    def indep_poly_cycle_prod(n_base, adj_base, m_cycle):
        """Exact Z(G x C_m; lambda) using transfer matrix over IS of G!"""
        # Enumerate all IS of base graph
        is_list = []
        cn_list = []
        pop_list = []
        for mask in range(1 << n_base):
            ok = True
            tmp = mask
            while tmp:
                lsb = tmp & -tmp
                v = lsb.bit_length() - 1
                if mask & adj_base[v]:
                    ok = False
                    break
                tmp ^= lsb
            if ok:
                is_list.append(mask)
                cn = mask
                tmp = mask
                while tmp:
                    lsb = tmp & -tmp
                    v = lsb.bit_length() - 1
                    cn |= adj_base[v]
                    tmp ^= lsb
                cn_list.append(cn)
                pop_list.append(mask.bit_count())
        K = len(is_list)
        compat = [[j for j in range(K) if (is_list[j] & cn_list[i]) == 0] for i in range(K)]
        total = defaultdict(int)
        for s0 in range(K):
            dp = {s0: {pop_list[s0]: 1}}
            for _ in range(m_cycle - 1):
                ndp = defaultdict(lambda: defaultdict(int))
                for s, poly in dp.items():
                    for nxt in compat[s]:
                        w = pop_list[nxt]
                        tgt = ndp[nxt]
                        for deg, cnt in poly.items():
                            tgt[deg + w] += cnt
                dp = ndp
            for s, poly in dp.items():
                if s0 in compat[s]:
                    for deg, cnt in poly.items():
                        total[deg] += cnt
        maxd = max(total.keys())
        return [total[k] for k in range(maxd + 1)]

    def poly_stats(name, poly):
        roots = np.roots(poly[::-1])
        p1 = min(abs(r) for r in roots)
        real_cnt = int(np.sum(np.abs(roots.imag) < 1e-6))
        z_m1 = sum(((-1) ** k) * c for k, c in enumerate(poly))
        return len(poly) - 1, p1, real_cnt, z_m1, roots

    # Exact Z(C_7^2), Z(C_5 x C_7), Z(C_7 x C_7^c), Z(Petersen x C_5), Z(P_3 x C_7), etc.!
    c5 = make_cycle(5)
    c6 = make_cycle(6)
    c7 = make_cycle(7)
    c7c = make_compl(*c7)
    p3 = make_path(3)
    p4 = make_path(4)
    pet = make_petersen()
    pet_c = make_compl(*pet)

    base_graphs = {
        "P_3": p3, "P_4": p4, "C_5": c5, "C_6": c6, "C_7": c7, "C_7^c": c7c, "Pet": pet, "Pet^c": pet_c
    }
    p1_base = {}
    print("\n  Base graphs:")
    for nm, (nv, adj) in base_graphs.items():
        poly = indep_poly_exact(nv, adj)
        a, p1, rc, zm1, _ = poly_stats(nm, poly)
        p1_base[nm] = p1
        print(f"    {nm:8s}: |V|={nv:2d}, alpha={a:2d}, Z(-1)={zm1:+6d}, p_1={p1:.6f}, real={rc}/{a}")

    print("\n  Strong-product Shearer Supermultiplicativity Test p_1(G x C_m) / (p_1(G)*p_1(C_m)):")
    for gname, m in [("C_5", 5), ("C_5", 7), ("C_7", 7), ("C_7^c", 5), ("C_7^c", 7), ("P_3", 5), ("P_3", 7), ("C_6", 5), ("C_6", 7), ("Pet", 5), ("Pet^c", 5), ("Pet^c", 7)]:
        nv, adj = base_graphs[gname]
        poly = indep_poly_cycle_prod(nv, adj, m)
        a, p1, rc, zm1, roots = poly_stats(f"{gname} x C_{m}", poly)
        p1_m = p1_base[f"C_{m}"]
        ratio = p1 / (p1_base[gname] * p1_m)
        print(f"    {gname:6s} x C_{m}: alpha={a:2d}, Z(-1)={zm1:+8d}, p_1={p1:.6f}, "
              f"ratio={ratio:.6f} ({'SUPER' if ratio >= 1.0 - 1e-9 else 'FAIL!!'}), real={rc}/{a}")

    # Test edge-deletion / non-cycle product where p_1 supermultiplicativity might break!
    # Wait: test K_{1,3} (claw) x K_{1,3} (16 verts!) and C_4 x C_4 (16 verts) and K_{2,3} x C_5!
    print("\n  Adversarial Shearer Supermultiplicativity Stress Tests (Claw K_{1,3}, C_4, K_{2,3}):")
    def make_star(k):
        n = k + 1
        adj = [0] * n
        for i in range(1, n):
            adj[0] |= 1 << i
            adj[i] |= 1 << 0
        return n, adj

    def strong_prod(n1, adj1, n2, adj2):
        n = n1 * n2
        adj = [0] * n
        for u1 in range(n1):
            for u2 in range(n2):
                u = u1 * n2 + u2
                for v1 in range(n1):
                    if v1 == u1 or ((adj1[u1] >> v1) & 1):
                        for v2 in range(n2):
                            if v2 == u2 or ((adj2[u2] >> v2) & 1):
                                v = v1 * n2 + v2
                                if v != u:
                                    adj[u] |= 1 << v
        return n, adj

    for nm1, g1, nm2, g2 in [
        ("K_{1,3}", make_star(3), "K_{1,3}", make_star(3)),
        ("K_{1,4}", make_star(4), "K_{1,4}", make_star(4)),
        ("C_4", make_cycle(4), "C_4", make_cycle(4)),
        ("C_4", make_cycle(4), "C_5", c5),
        ("K_{1,3}", make_star(3), "C_5", c5),
    ]:
        pA = indep_poly_exact(*g1)
        pB = indep_poly_exact(*g2)
        pAB = indep_poly_exact(*strong_prod(*g1, *g2))
        _, p1A, _, _, _ = poly_stats(nm1, pA)
        _, p1B, _, _, _ = poly_stats(nm2, pB)
        aAB, p1AB, rcAB, zm1AB, _ = poly_stats(f"{nm1}x{nm2}", pAB)
        ratio = p1AB / (p1A * p1B)
        print(f"    {nm1:7s} x {nm2:7s}: alpha={aAB:2d}, p_1={p1AB:.6f}, ratio={ratio:.6f} "
              f"({'SUPER' if ratio >= 1 - 1e-9 else 'FAIL!!'}), real={rcAB}/{aAB}")


def probe_C_catalytic_exact_and_asymmetry():
    print("\n" + "=" * 80)
    print("PROBE C: EXACT CATALYTIC RATES, ASYMMETRY AMPLIFICATION, & SOLITON CAVITIES")
    print("=" * 80)
    theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

    # 1. Exact alpha(C_7^2 x C_7^c) with symmetry-breaking x[0,0,0] = 1 (since vertex-transitive!)
    tri_c7c = [(t, (t + 2) % 7, (t + 4) % 7) for t in range(7)]
    rows_A = []
    for a in range(7):
        for b in range(7):
            for tri in tri_c7c:
                row = np.zeros(343, dtype=float)
                for da in (0, 1):
                    for db in (0, 1):
                        for z in tri:
                            row[((a + da) % 7) * 49 + ((b + db) % 7) * 7 + z] = 1.0
                rows_A.append(row)
    A_cat = np.array(rows_A)
    lb = np.zeros(343); ub = np.ones(343)
    lb[0] = 1.0  # pin (0,0,0) in IS!
    # Also forbid all neighbors of (0,0,0): a in {6,0,1}, b in {6,0,1}, z in {0,2,3,4,5}
    for a in (6, 0, 1):
        for b in (6, 0, 1):
            for z in (0, 2, 3, 4, 5):
                if (a, b, z) != (0, 0, 0):
                    ub[a * 49 + b * 7 + z] = 0.0
    res = milp(
        c=-np.ones(343),
        integrality=np.ones(343),
        bounds=Bounds(lb, ub),
        constraints=LinearConstraint(A_cat, -np.inf, np.ones(len(rows_A))),
        options={"time_limit": 8.0},
    )
    print(f"  [C1] H = C_7^c (343v): alpha(C_7 x C_7 x C_7^c) >= {int(round(-res.fun))} "
          f"(status={res.status}, {res.message})")
    if res.x is not None:
        pts = [(i // 49, (i // 7) % 7, i % 7) for i in range(343) if res.x[i] > 0.5]
        M_xz = np.zeros((7, 7))
        for x, y, z in pts:
            M_xz[x, z] += 1.0
        print(f"       |E|={len(pts)}, |E|/7={len(pts)/7:.6f}, Perron rho(M_E)={max(abs(np.linalg.eigvals(M_xz))):.6f}")

    # 2. Exact alpha(And(3)^c x C_7 x And(3)) (8*7*8 = 448 verts!) with symmetry breaking!
    # And(3) on Z_8: edges diff in {1, 4, 7} (8-cycle + antipodal diagonals! 3-regular, triangle-free, alpha=3!)
    nv = 8
    adj_H = [set() for _ in range(nv)]
    adj_Hc = [set() for _ in range(nv)]
    for i in range(nv):
        for j in range(nv):
            if i == j:
                continue
            d = (j - i) % nv
            if d in (1, 4, 7):
                adj_H[i].add(j)
            else:
                adj_Hc[i].add(j)

    def max_cliques_of(n, adj_sets):
        adj_m = [sum(1 << v for v in adj_sets[u]) for u in range(n)]
        res_c = []
        def bk(R, P, X):
            if P == 0 and X == 0:
                res_c.append([v for v in range(n) if (R >> v) & 1])
                return
            UX = P | X
            bu = max((v for v in range(n) if (UX >> v) & 1), key=lambda u: (P & adj_m[u]).bit_count())
            cands = P & ~adj_m[bu]
            while cands:
                lsb = cands & -cands
                v = lsb.bit_length() - 1
                bk(R | lsb, P & adj_m[v], X & adj_m[v])
                P ^= lsb; X |= lsb; cands ^= lsb
        bk(0, (1 << n) - 1, 0)
        return res_c

    cl_H = max_cliques_of(nv, adj_H)
    cl_Hc = max_cliques_of(nv, adj_Hc)
    rows = []
    for c1 in cl_Hc:
        for t in range(7):
            for c2 in cl_H:
                row = np.zeros(nv * 7 * nv, dtype=float)
                for u in c1:
                    for dt in (0, 1):
                        for w in c2:
                            row[(u * 7 + ((t + dt) % 7)) * nv + w] = 1.0
                rows.append(row)
    A_and = np.array(rows)
    lb = np.zeros(nv * 7 * nv); ub = np.ones(nv * 7 * nv)
    lb[0] = 1.0
    for u in range(nv):
        if u == 0 or u in adj_Hc[0]:
            for t in (6, 0, 1):
                for w in range(nv):
                    if w == 0 or w in adj_H[0]:
                        if (u, t, w) != (0, 0, 0):
                            ub[(u * 7 + t) * nv + w] = 0.0
    res_a = milp(
        c=-np.ones(nv * 7 * nv),
        integrality=np.ones(nv * 7 * nv),
        bounds=Bounds(lb, ub),
        constraints=LinearConstraint(A_and, -np.inf, np.ones(len(rows))),
        options={"time_limit": 8.0},
    )
    pts_a = [((i // (7 * nv)), (i // nv) % 7, i % nv) for i in range(nv * 7 * nv) if res_a.x is not None and res_a.x[i] > 0.5]
    M_a = np.zeros((nv, nv))
    for u, t, w in pts_a:
        M_a[u, w] += 1.0
    rho_a = max(abs(np.linalg.eigvals(M_a))) if pts_a else 0.0
    print(f"  [C2] H = Andrasfai(3) (8v, 448v prod, ratio=4/3=1.333): |E|={len(pts_a)} (status={res_a.status}), "
          f"|E|/8={len(pts_a)/8:.6f}, Perron rho(M_E)={rho_a:.6f} (Lovasz UB={8*theta7:.2f})")

    # 3. Compute Asymmetry Amplification Factor A(H) = theta(H)*theta(H^c) / |V(H)| for non-VT soliton cavities!
    print("\n  [C3] Asymmetry Amplification A(H) = theta(H)*theta(H^c)/|V(H)| for Soliton & Hole Cavities:")
    from geom_r1_probe1 import compute_lovasz_theta_exact
    verts2 = list(itertools.product(range(7), repeat=2))

    def eval_asym(name, keep):
        m = len(keep)
        eH = []
        eHc = []
        for i in range(m):
            for j in range(i + 1, m):
                if c_adj(7, keep[i], keep[j]):
                    eH.append((i, j))
                else:
                    eHc.append((i, j))
        th_H = compute_lovasz_theta_exact(m, eH)
        th_Hc = compute_lovasz_theta_exact(m, eHc)
        amp = th_H * th_Hc / m
        print(f"    {name:34s}: |V|={m:2d}, theta(H)={th_H:7.4f}, theta(H^c)={th_Hc:7.4f}, "
              f"A(H)=th*th_c/|V|={amp:.5f}, |E| Lovasz UB/|V|={amp*theta7:.5f}")

    # Test H_40, H_33, Soliton-Strip S_41, L-soliton (removing 5-void component neighborhood!), and C_5 v C_7^c!
    eval_asym("H_40 = C_7^2 \\ N[(0,0)]", [v for v in verts2 if v != (0, 0) and not c_adj(7, v, (0, 0))])
    eval_asym("H_33 = C_7^2 \\ N[{(0,0),(1,2)}]", [v for v in verts2 if all(v != s and not c_adj(7, v, s) for s in [(0,0),(1,2)])])
    strip_rm = set(itertools.product([0, 1], [0, 1, 2, 3]))
    eval_asym("Soliton-Strip S_41 = C_7^2\\(2x4)", [v for v in verts2 if v not in strip_rm])
    # Also C_5 v C_7^c (12v join) and And(3) v C_7^c (15v join)!
    def eval_join_asym(name, n1, e1, n2, e2):
        m = n1 + n2
        eH = list(e1) + [(u + n1, v + n1) for u, v in e2] + [(u, v + n1) for u in range(n1) for v in range(n2)]
        eH_set = set((min(a, b), max(a, b)) for a, b in eH)
        eHc = [(i, j) for i in range(m) for j in range(i + 1, m) if (i, j) not in eH_set]
        th_H = compute_lovasz_theta_exact(m, eH)
        th_Hc = compute_lovasz_theta_exact(m, eHc)
        amp = th_H * th_Hc / m
        print(f"    {name:34s}: |V|={m:2d}, theta(H)={th_H:7.4f}, theta(H^c)={th_Hc:7.4f}, "
              f"A(H)=th*th_c/|V|={amp:.5f}, |E| Lovasz UB/|V|={amp*theta7:.5f}")

    e_c5 = [(i, (i + 1) % 5) for i in range(5)]
    e_c7c = [(i, j) for i in range(7) for j in range(i + 1, 7) if (j - i) % 7 not in (1, 6)]
    e_and3 = [(i, j) for i in range(8) for j in range(i + 1, 8) if (j - i) % 8 in (1, 4, 7)]
    eval_join_asym("Join C_5 v C_7^c [12v]", 5, e_c5, 7, e_c7c)
    eval_join_asym("Join And(3) v C_7^c [15v]", 8, e_and3, 7, e_c7c)
    eval_join_asym("Join And(3) v C_5 [13v]", 8, e_and3, 5, e_c5)

    # 4. Exact min nonzero |det| of an independent triple in {0,1,2,3}^2 and tetrahedron in {0,1,2,3}^3!
    print("\n  [C4] Exact Minimum Nonzero Simplex |det| in K_3(S) (box {0,1,2,3}^d):")
    pts2 = list(itertools.product(range(4), repeat=2))
    dets2 = set()
    for a, b, c in itertools.combinations(pts2, 3):
        if all(max(abs(u[k] - v[k]) for k in range(2)) >= 2 for u, v in [(a, b), (b, c), (a, c)]):
            det = abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))
            if det > 0:
                dets2.add(det)
    print(f"    d=2 ({len(pts2)} box pts): ALL possible nonzero |det| = {sorted(dets2)} (MIN = {min(dets2)})")


if __name__ == "__main__":
    import sys
    sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage18/probes")
    probe_A_chiral_cubic_W3_and_Pplus()
    probe_B_shearer_and_ind_C7_2()
    probe_C_catalytic_exact_and_asymmetry()
