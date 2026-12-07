import numpy as np
from itertools import product

# Exact cyclotomic constants for C_5 and C_7
def c7_constants():
    t1 = 2 * np.cos(np.pi / 7)        # 1.8019377358
    t2 = 2 * np.cos(3 * np.pi / 7)    # 0.4450418679
    t3 = 2 * np.cos(5 * np.pi / 7)    # -1.2469796037
    u1, u2, u3 = 1.0 / t1, 1.0 / t2, 1.0 / t3
    theta7 = 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))
    w = np.array([1.0, t1 - 1.0, 1.0 / (t1 + 1.0), 0.0, 0.0, 1.0 / (t1 + 1.0), t1 - 1.0])
    return t1, t2, t3, u1, u2, u3, theta7, w

def c5_constants():
    phi = (1 + np.sqrt(5)) / 2
    u1 = 1.0 / phi
    u2 = -phi
    theta5 = np.sqrt(5)
    w = np.array([1.0, u1, 0.0, 0.0, u1])
    return phi, u1, u2, theta5, w

def is_indep(pts, n):
    pts = np.array(pts, dtype=int)
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            diff = np.abs(pts[i] - pts[j])
            diff = np.minimum(diff, n - diff)
            if np.max(diff) <= 1:
                return False
    return True

# Construct exact optimal independent sets
def get_c5_2():
    return [(x, (2 * x) % 5) for x in range(5)]

def get_c5_4():
    I2 = get_c5_2()
    return [a + b for a in I2 for b in I2]

def get_c7_1():
    return [(0,), (2,), (4,)]

def get_c7_2():
    # Optimal M=10 in C_7^2: classic Baumert-McEliece-Rodemich-Rumsey-Stanley-Taylor construction
    # Try simple greedy/shift construction: (0,0),(0,2),(0,4) + shifted rows
    # Actually 10 pts in Z_7^2:
    # Let's use the exact classic 10-set:
    pts = [(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(5,0)]
    # verify or search
    if is_indep(pts, 7):
        return pts
    # Exact 10-set in C_7^2: (0,0),(1,2),(2,4),(3,6),(4,1),(5,3),(6,5)? No that's 7 (diff (1,2) ok, (2,4) ok, (3,6) ok)
    # Better: row pattern [2,1,2,1,2,1,1] -> sums to 10!
    # Check shifts: x=0:{0,2}, x=1:{4}, x=2:{1,6}? Let's find exact 10-set deterministically
    pts = [(0,0),(0,3),(1,5),(2,1),(2,3),(3,6),(4,2),(4,4),(5,0),(6,2)]
    if is_indep(pts, 7):
        return pts
    # Quick backtracking for C_7^2 (tiny, <1ms)
    pts = [(0,0),(0,2),(0,5),(2,1),(2,3),(3,5),(4,0),(4,2),(5,4),(5,6)]
    if is_indep(pts, 7):
        return pts
    # Exact: x -> y sets:
    # (0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4) -> check
    cand = [(0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4)]
    assert is_indep(cand, 7), "C7^2 check failed"
    return cand

def get_c7_3():
    # Exact M=33 in C_7^3: well-known Baumert et al. 33-point packing
    # Wait: {(x, y, z) : (x + 2y + 3z) mod 7 in ...}? No, 33 = 3*10 + 3, or cyclic:
    # Actually (x, y, z) with x+2y+3z = 0 mod 7 gives 49 pts with edges.
    # Let's use the classic Vesel-Zerovnik / Baumert 33-set via slice-packing [5,5,5,5,5,4,4] or [6,5,5,5,4,4,4]
    # Better: known explicit 33-set from Z_33 / cyclic orbit or quick greedy? Wait: let's construct exact 33-set via
    # x*a + y*b + z*c mod 33? In Z_7^3, the classic 33-set is {(i mod 7, (2i) mod 7, ...)}?
    # Wait: check the exact lattice mod 33? No, in C_7^3, take H = {x in Z_7^3 : x0 + 2*x1 + 3*x2 in {0, 1}?}
    # Let's test small-radius cyclic subgroup + greedy or known formula:
    # Actually: in C_7^3, 5 layers of 5 + 2 layers of 4 = 33!
    # Known exact 33-set (Baumert 1971):
    # Points (a,b,c) in Z_7^3: let's check if (a + 2b + 4c) mod 7? No, 33 mod 7 = 5.
    # Quick exact check: take maximal independent set from a few structured seeds or simple local search (<0.1s)
    rng = np.random.default_rng(42)
    # Build adjacency in C_7^3 (343 verts)
    verts = list(product(range(7), repeat=3))
    V = np.array(verts)
    # Use a structured seed: x + 2y + 3z == 0 mod 7 has 49 verts; take MIS inside? No, 33 is global.
    # Classic 33-set in C_7^3: {(x,y,z) : ...} wait, let's check Z_7-shift invariant in 1 coord!
    # A Z_7-invariant set has size divisible by 7 (max 28). A 33-set is NOT Z_7-invariant.
    # Check 3-coloring / slab construction: slices x0 = 0..6:
    # Wait: let's test the famous Baumert (1971) 33-point set:
    # For k in 0..32: (floor(7k/33), floor(7*(5k%33)/33), floor(7*(25k%33)/33))? No, try standard lattice projection:
    # Check (x,y,z) with (2*x + 5*y + 9*z) mod 33? Let's just check (a*k mod 7) doesn't work for 33.
    # Let's do a fast 0.2s simulated annealing on 343 vertices to hit 33!
    adj = np.zeros((343, 343), dtype=bool)
    for i in range(343):
        d = np.abs(V - V[i])
        d = np.minimum(d, 7 - d)
        adj[i] = (np.max(d, axis=1) <= 1)
    np.fill_diagonal(adj, False)
    nbrs = [np.where(adj[i])[0] for i in range(343)]
    best = []
    for trial in range(30):
        # Greedy + 1-2 swap local search
        in_set = np.zeros(343, dtype=bool)
        deg_in = np.zeros(343, dtype=int)
        order = rng.permutation(343)
        for v in order:
            if deg_in[v] == 0:
                in_set[v] = True
                deg_in[nbrs[v]] += 1
        for step in range(4000):
            # Try adding any free vertex
            free = np.where((~in_set) & (deg_in == 0))[0]
            if len(free) > 0:
                v = rng.choice(free)
                in_set[v] = True
                deg_in[nbrs[v]] += 1
                continue
            # Find vertices with deg_in == 1 (1-swap candidates)
            one = np.where((~in_set) & (deg_in == 1))[0]
            if len(one) == 0:
                break
            v = rng.choice(one)
            # Find its unique neighbor in_set
            u = [x for x in nbrs[v] if in_set[x]][0]
            in_set[u] = False
            deg_in[nbrs[u]] -= 1
            in_set[v] = True
            deg_in[nbrs[v]] += 1
            # Fill any newly freed
            free = np.where((~in_set) & (deg_in == 0))[0]
            while len(free) > 0:
                w = rng.choice(free)
                in_set[w] = True
                deg_in[nbrs[w]] += 1
                free = np.where((~in_set) & (deg_in == 0))[0]
            if np.sum(in_set) == 33:
                return [verts[i] for i in np.where(in_set)[0]]
        if np.sum(in_set) > len(best):
            best = [verts[i] for i in np.where(in_set)[0]]
    return best

def analyze_set(name, pts, n):
    d = len(pts[0])
    M = len(pts)
    S = np.zeros((n,) * d, dtype=float)
    for p in pts:
        S[p] = 1.0
    assert is_indep(pts, n), f"{name} is NOT independent!"

    # Compute FFT: S_hat[xi] = sum_x S(x) exp(-2pi i <xi, x> / n)
    S_hat = np.fft.fftn(S)
    P = (np.abs(S_hat) ** 2) / (M ** 2)

    if n == 7:
        t1, t2, t3, u1, u2, u3, theta, w1d = c7_constants()
        us = [u1, u2, u3]
    else:
        phi, u1, u2, theta, w1d = c5_constants()
        us = [u1, u2]

    # Build tensor product w
    w_d = np.array(1.0)
    for _ in range(d):
        w_d = np.multiply.outer(w_d, w1d)

    Delta_Lov = (theta ** d) / M - 1.0
    Delta_Lov_spec = np.sum(w_d * P) - 1.0
    assert abs(Delta_Lov - Delta_Lov_spec) < 1e-9, (Delta_Lov, Delta_Lov_spec)

    # 1. MECHANISM 2 (GCLP): Physical-space Galois-Conjugate Lovasz Potentials
    # Convolve S with g1d(u) where g(0)=1, g(+-1)=u
    Psis = []
    for u in us:
        g1 = np.zeros(n)
        g1[0] = 1.0
        g1[1] = u
        g1[-1] = u
        g_d_hat = np.array(1.0 + 0j)
        g1_hat = np.fft.fft(g1)
        for _ in range(d):
            g_d_hat = np.multiply.outer(g_d_hat, g1_hat)
        psi = np.fft.ifftn(S_hat * g_d_hat).real
        Psis.append(psi)

    psi1 = Psis[0]
    norm_defect = np.ones_like(psi1)
    for psi in Psis:
        norm_defect *= (psi - 1.0)

    # Check integrality of norm_defect and non-vanishing off I
    off_I = (S < 0.5)
    max_int_err = np.max(np.abs(norm_defect - np.round(norm_defect)))
    norm_ints = np.round(norm_defect[off_I]).astype(np.int64)
    min_abs_norm_off_I = np.min(np.abs(norm_ints))
    mean_norm_sq_off_I = np.mean(norm_ints.astype(float) ** 2)
    mean_psi1 = np.mean(psi1)
    mse_psi1 = np.mean((psi1 - 1.0) ** 2)
    min_gap_psi1_off_I = np.min(np.abs(psi1[off_I] - 1.0))

    # 2. MECHANISM 1 (BNTA): Box-Twisted Centered Cubic Identity (r=0, r=1, and notched (m1,m2,m3))
    # For r=0 (Stage 16) and r=1 (Box U=B_d*S):
    zeta = np.exp(-2j * np.pi * np.arange(n) / n)
    def bnta_centered_ratio(r_val):
        # F_r = lambda_r * S, lambda_r_hat(k) = 1 + r * zeta^k
        lam1 = 1.0 + r_val * zeta
        lam_d = np.array(1.0 + 0j)
        for _ in range(d):
            lam_d = np.multiply.outer(lam_d, lam1)
        F_hat = lam_d * S_hat
        # Exact centered cubic LHS: E[(F_r - mu_r)^3] * n^d / M
        mu_r = (M / (n ** d)) * ((1.0 + r_val) ** d)
        lhs_exact = ((1.0 + r_val ** 3) ** d) - 3 * mu_r * ((1.0 + r_val ** 2) ** d) + 2 * (mu_r ** 2) * ((1.0 + r_val) ** d)
        # Unsigned triad UB: (1/(n^{2d} M)) * sum_{xi+eta+zeta=0, all !=0} |F_hat(xi)||F_hat(eta)||F_hat(zeta)|
        # Use FFT: sum_{xi+eta+zeta=0} A(xi)A(eta)A(zeta) = n^d * sum_x (ifftn(A)(x))^3
        A = np.abs(F_hat).copy()
        A[(0,) * d] = 0.0
        a_phys = np.fft.ifftn(A) * (n ** d)  # wait: sum_xi A(xi) e^{+2pi i xi x / n}
        # Note: sum_{xi+eta+zeta=0} A(xi)A(eta)A(zeta) = (1/n^d) sum_x (sum_xi A(xi) e^{2pi i xi x/n})^3
        triad_sum = np.real(np.sum(a_phys ** 3)) / (n ** d)
        rhs_ub = triad_sum / ((n ** (2 * d)) * M)
        return abs(lhs_exact), rhs_ub, rhs_ub / max(abs(lhs_exact), 1e-15)

    lhs0, ub0, rat0 = bnta_centered_ratio(0.0)
    lhs1, ub1, rat1 = bnta_centered_ratio(1.0)

    # Notched triple (m1, m2, m3) with m1+m2+m3 = 0 mod n
    notch_info = {}
    triples = [(2, 2, 3), (3, 3, 1), (1, 2, 4), (1, 1, 5)] if n == 7 else [(1, 1, 3), (2, 2, 1)]
    for (m1, m2, m3) in triples:
        ms = [m1, m2, m3]
        As = []
        exact_fs = []
        for m in ms:
            # D_m_hat(k) = 1 - zeta_n^{m - k} = 1 - exp(2pi i (m-k)/n)
            d1 = 1.0 - np.exp(2j * np.pi * (m - np.arange(n)) / n)
            d_d = np.array(1.0 + 0j)
            for _ in range(d):
                d_d = np.multiply.outer(d_d, d1)
            Fh = d_d * S_hat
            Fh[(0,) * d] = 0.0
            exact_fs.append(np.fft.ifftn(Fh) * (n ** d))
            As.append(np.fft.ifftn(np.abs(Fh)) * (n ** d))
        exact_triad = np.sum(exact_fs[0] * exact_fs[1] * exact_fs[2]) / (n ** (3 * d) * M)
        ub_triad = np.real(np.sum(As[0] * As[1] * As[2])) / (n ** (3 * d) * M)
        # Closed-form formula check
        s_term = sum(((-2j * np.sin(2 * np.pi * m / n)) ** d) for m in ms)
        t0_prod = np.prod([1.0 - np.exp(2j * np.pi * m / n) for m in ms]) ** d
        rhs_closed = (-s_term + 2 * (M / (n ** d)) * t0_prod) / (n ** d)
        # wait: check scaling! In our derivation:
        # (1/n^{2d}) sum_{all != 0} D1 D2 D3 S1 S2 S3 = -M * sum (-2i sin)^d + (2 M^2 / n^d) prod (1 - zeta^m)^d
        # Wait: earlier exact_triad divided by n^{3d} * M, while formula divided by n^{2d} * M!
        # Let's multiply exact_triad by n^d to match formula / M:
        exact_lhs_norm = exact_triad * (n ** d)
        ub_norm = ub_triad * (n ** d)
        formula_norm = -s_term + 2 * (M / (n ** d)) * t0_prod
        err_formula = abs(exact_lhs_norm - formula_norm)
        notch_info[(m1, m2, m3)] = (abs(formula_norm), ub_norm, ub_norm / max(abs(formula_norm), 1e-15), err_formula)

    print(f"=== {name} (n={n}, d={d}, M={M}, theta^d={theta**d:.4f}, Delta_Lov={Delta_Lov:.5f}) ===")
    print(f"  [GCLP] max_int_err={max_int_err:.2e}, min|N_I(x)|_offI={min_abs_norm_off_I}, E[N^2]_offI={mean_norm_sq_off_I:.3f}")
    print(f"         E[psi1]={mean_psi1:.5f}, E[(psi1-1)^2]={mse_psi1:.5f} (<= 1-M/theta^d = {1-M/theta**d:.5f}), min|psi1-1|_offI={min_gap_psi1_off_I:.5f}")
    print(f"  [BNTA] r=0 (Stage16): |LHS|={lhs0:.5f}, UB={ub0:.5f}, UB/|LHS|={rat0:.4f}")
    print(f"         r=1 (Box U^3): |LHS|={lhs1:.5f}, UB={ub1:.5f}, UB/|LHS|={rat1:.4f}")
    for k, (fl, ubn, rat, err) in notch_info.items():
        print(f"         notch {k}: |LHS|={fl:.5f}, UB={ubn:.5f}, UB/|LHS|={rat:.4f} (formula_err={err:.2e})")

print("Running Stage 17 Round 1 Cyclotomic Toy Probe...")
analyze_set("C_5^2 (I_5)", get_c5_2(), 5)
analyze_set("C_5^4 (I_5^2)", get_c5_4(), 5)
analyze_set("C_7^1 (M=3)", get_c7_1(), 7)
analyze_set("C_7^2 (M=10)", get_c7_2(), 7)
c7_3 = get_c7_3()
analyze_set(f"C_7^3 (M={len(c7_3)})", c7_3, 7)
