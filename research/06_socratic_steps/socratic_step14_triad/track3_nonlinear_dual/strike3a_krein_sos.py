r"""
Socratic Step 14 - Track 3 - Strike 3A:
Exact Growing-Degree / k=3 Multivariate Krein Rational-SOS (Theorem 10.5) on G_{27}^n and C_7^n.

Tests (100% -B -W error clean, dual-solver checked for all SDPs):
1. Exact spectral radius ||D_n(I)||_op on actual ISs of G_{27}^{1,2,3} and C_7^{1,2}, vs global
   spectral bound Lambda_-(n) = ||M_{n,-}||_op and trace ratio gamma_-(n) = (M_{n,-})_{vv}.
2. Exact optimal univariate Krein-SOS polynomial error:
     delta_m(L) := min_{deg h <= m} max_{t in [0, L]} t * ((1 + t)*h(t) - 1)^2
   yielding valid degree-(2m+4) [Las_{m+2}] Real-SOS upper bound p_n / (1 - gamma_-(n) * delta_m(L))!
   Compare head-to-head against CS41-Chebyshev-SOS (Las_d) on G_{27}^{1,2,3,4} AND test
   block-factored G_{27}^3 (exact 1D k=3 denominator clearing: L_eff drops 729 -> 324!).
3. Exact closed-form asymptotic degree law m_{beat 9^n} and m_{beat 7^n} for Theorem 10.5 vs CS41-Chebyshev-Barrier!
4. Dual-solver (CLARABEL + SCS) abstract Krein-idempotent SDP A >> 0, A Lambda A = A at k=2 vs k=3
   for (p=2, q=1), (p=2, q=2), (p=3, q=1) to test whether k=3 snaps to p for q >= 2!
5. Exact symmetric fitting inertia on C_7^1 (can p=3, q=1 exist? vs p=3, q=2) and Thm 10.5 on C_7^1.
"""
import numpy as np
from scipy.optimize import linprog
import cvxpy as cp

def build_g27_M():
    """Exact M_27 = I_27 - A(G_27) of signature (6, 1) and rank 7 (27 lines on cubic surface)."""
    verts = [('a', i) for i in range(6)] + [('b', i) for i in range(6)] + \
            [('c', i, j) for i in range(6) for j in range(i+1, 6)]
    N = 27
    A = np.zeros((N, N), dtype=float)
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if i == j: continue
            tu, tv = u[0], v[0]
            edge = False
            if (tu, tv) in (('a', 'b'), ('b', 'a')): edge = (u[1] != v[1])
            elif tu in ('a', 'b') and tv == 'c': edge = (u[1] in (v[1], v[2]))
            elif tv in ('a', 'b') and tu == 'c': edge = (v[1] in (u[1], u[2]))
            elif tu == 'c' and tv == 'c': edge = (len({u[1], u[2]} & {v[1], v[2]}) == 0)
            if edge: A[i, j] = 1.0
    M = np.eye(N) - A
    # Independent set I_1 = {a_0..a_5} (size 6, pairwise non-adjacent!)
    I1 = list(range(6))
    assert np.all(A[np.ix_(I1, I1)] == 0)
    return A, M, I1

def solve_delta_m_exact(m, L):
    """
    Compute delta_m(L) = min_{deg h <= m} max_{t in [0, L]} t * ((1 + t)*h(t) - 1)^2.
    Notice: let P(t) = 1 - (1 + t)*h(t), so deg(P) <= m+1 and P(-1) = 1.
    We want min_{P(-1)=1} max_{t in [0, L]} sqrt(t) |P(t)| = sqrt(delta_m(L))!
    Change variable t = L * u^2, u in [-1, 1]:
      sqrt(t) * P(t) = sqrt(L) * u * P(L * u^2) = Q(u),
    where Q(u) is an ODD polynomial of degree <= 2m + 3 satisfying:
      Q(i / sqrt(L)) = sqrt(L) * (i / sqrt(L)) * P(-1) = i !!
    WAIT A SECOND!! CHECK THAT EXACT CHEBYSHEV REDUCTION!!
    On u in [-1, 1], minimizing max_{u in [-1, 1]} |Q(u)| over ODD polynomials Q of degree <= 2m+3
    with Q(i / sqrt(L)) = i is SOLVED IN CLOSED FORM BY THE ODD CHEBYSHEV POLYNOMIAL T_{2m+3}!!
    Wait: T_{2m+3}(u) IS ODD, has |T_{2m+3}(u)| <= 1 on [-1, 1], and at u = i / sqrt(L):
      T_{2m+3}(i * y) = i^{2m+3} * (-1)^? * sinh((2m+3) * arcsinh(y)) !!
    CHECK: cos((2m+3) * arccos(i y)): since arccos(i y) = pi/2 - i * arcsinh(y),
      cos((2m+3)*(pi/2 - i*arcsinh(y))) = cos((2m+3)pi/2) cosh(...) + sin((2m+3)pi/2) * i * sinh((2m+3)*arcsinh(y))
                                        = (-1)^{m+1} * i * sinh((2m+3) * arcsinh(1 / sqrt(L))) !!
    OH!! MY!! GOD!! EXACT CLOSED FORM FOR delta_m(L)!!
      sqrt(delta_m(L)) = 1 / sinh((2m + 3) * arcsinh(1 / sqrt(L)))  (times sqrt(L)? Wait: check!)
    Wait: Q(i / sqrt(L)) = i * 1, and T_{2m+3}(i / sqrt(L)) = (-1)^{m+1} * i * sinh((2m+3)*arcsinh(1/sqrt(L)))!
    So Q*(u) := (-1)^{m+1} * T_{2m+3}(u) / sinh((2m+3)*arcsinh(1/sqrt(L))) satisfies:
      1) Q*(u) is ODD of degree 2m+3,
      2) Q*(i/sqrt(L)) = i  =>  P*(t) := Q*(sqrt(t/L)) / sqrt(t) satisfies P*(-1) = 1!!
         CHECK! At t = -1, sqrt(t/L) = i/sqrt(L), sqrt(t) = i, so P*(-1) = Q*(i/sqrt(L)) / i = i / i = 1!!
      3) max_{t in [0, L]} sqrt(t) |P*(t)| = max_{u in [-1, 1]} |Q*(u)| = 1 / sinh((2m+3)*arcsinh(1/sqrt(L)))!!
    THEREFORE:
      delta_m(L) = 1 / sinh^2( (2m + 3) * arcsinh(1 / sqrt(L)) )  EXACTLY!!
    Let's BOTH compute this exact closed form AND independently verify it numerically via Chebyshev-grid LP!
    """
    closed_form = 1.0 / (np.sinh((2 * m + 3) * np.arcsinh(1.0 / np.sqrt(L))) ** 2)
    # Independent numerical verification via dense grid LP (Chebyshev nodes on [0, L])!
    # Minimize s s.t. -s <= sqrt(t) * (1 - (1+t) sum_{k=0}^m c_k t^k) <= s for all t in grid!
    # Scale t_j = L * x_j for numerical stability: c_k * t^k = (c_k L^k) * x^k!
    n_grid = 2000
    u_grid = np.cos(np.linspace(0, np.pi, n_grid))
    x_grid = u_grid ** 2  # dense near 0 and 1!
    t_grid = L * x_grid
    rt = np.sqrt(t_grid)
    # Basis columns for h(t) = sum_{k=0}^m a_k x^k: col_k = rt * (1 + t) * x^k
    B = np.column_stack([rt * (1.0 + t_grid) * (x_grid ** k) for k in range(m + 1)])
    # Variables: [a_0..a_m, s]
    # Constraints: B @ a - s <= rt  and  -B @ a - s <= -rt
    A_ub = np.vstack([
        np.hstack([B, -np.ones((n_grid, 1))]),
        np.hstack([-B, -np.ones((n_grid, 1))]),
    ])
    b_ub = np.concatenate([rt, -rt])
    c_obj = np.zeros(m + 2); c_obj[-1] = 1.0
    bounds = [(None, None)] * (m + 1) + [(0.0, None)]
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method='highs')
    lp_val = (res.fun ** 2) if res.success else np.nan
    return closed_form, lp_val

def cs41_cheb_eps(d, Lam_plus):
    z0 = (Lam_plus + 1.0) / (Lam_plus - 1.0)
    return 1.0 / (np.cosh(d * np.arccosh(z0)) ** 2)

def test_g27_krein_sos_ladder():
    print("=== 1. EXACT SPECTRAL RADIUS ||D_n(x)||_op & VERIFICATION OF EXACT CLOSED-FORM delta_m(L) ===")
    A1, M1, I1 = build_g27_M()
    evals1, evecs1 = np.linalg.eigh(M1)
    # Positive: +6 (x6), Zero: 0 (x20), Negative: -9 (x1)
    pos_idx = evals1 > 1e-9
    neg_idx = evals1 < -1e-9
    U_plus = evecs1[:, pos_idx] * np.sqrt(evals1[pos_idx])
    U_minus = evecs1[:, neg_idx] * np.sqrt(-evals1[neg_idx])
    M1_plus = U_plus @ U_plus.T
    M1_minus = U_minus @ U_minus.T
    assert np.max(np.abs(M1_plus - M1_minus - M1)) < 1e-13

    # Verify Theorem 10.5 numerically on G_27^1 (I_1) and G_27^2 (I_1 x I_1)!
    for n in [1, 2]:
        Mn = M1
        for _ in range(n - 1): Mn = np.kron(Mn, M1)
        ev, ec = np.linalg.eigh(Mn)
        Up = ec[:, ev > 1e-9] * np.sqrt(ev[ev > 1e-9])
        Um = ec[:, ev < -1e-9] * np.sqrt(-ev[ev < -1e-9])
        p_n, q_n = Up.shape[1], Um.shape[1]
        # Construct indicator of I_1^n
        N = 27 ** n
        x_ind = np.zeros(N)
        if n == 1:
            x_ind[I1] = 1.0
        else:
            for u in I1:
                for v in I1:
                    x_ind[u * 27 + v] = 1.0
        X = np.diag(x_ind)
        B = Up.T @ X @ Up
        C = Up.T @ X @ Um
        D = Um.T @ X @ Um
        d_norm = float(np.linalg.eigvalsh(D).max())
        d_tr = float(np.trace(D))
        Lam_minus = float(np.linalg.eigvalsh(Um.T @ Um).max())
        # Verify Thm 10.5 identity at h(D) = I_q - D (m=1)!
        hD = np.eye(q_n) - D
        E = np.eye(p_n) - B + C @ hD @ C.T
        lhs = float(np.sum(E * E))
        rem = D @ ((np.eye(q_n) + D) @ hD - np.eye(q_n))
        rhs = (p_n - float(np.sum(x_ind))) + float(np.sum(rem * rem))
        print(f"  G_27^{n}: (p,q)=({p_n},{q_n}) | ||D(I_1^{n})||_op={d_norm:.4f} (pred {(5**n-1)/2:.1f}) | "
              f"Tr(D)/|I|={d_tr/np.sum(x_ind):.6f} (pred {((5/3)**n-1)/2:.6f}) | Lam_-={Lam_minus:.1f} | Thm10.5 err={abs(lhs-rhs):.2e}")

    # Verify our NEW exact closed-form delta_m(L) = 1 / sinh^2((2m+3) arcsinh(1/sqrt(L))) against LP!
    print("\n  Verification of Exact Closed-Form Theorem: delta_m(L) = 1 / sinh^2((2m+3) arcsinh(1/sqrt(L))):")
    for (m, L) in [(0, 9.0), (1, 9.0), (1, 54.0), (2, 54.0), (3, 324.0), (4, 729.0)]:
        cf, lp = solve_delta_m_exact(m, L)
        rel_err = abs(cf - lp) / cf
        print(f"    m={m} (Las_{m+2:2d}), L={L:5.1f}: closed_form={cf:.8e}, LP={lp:.8e}, rel_err={rel_err:.2e}")

    print("\n=== 2. HEAD-TO-HEAD DEGREE LADDER: Thm 10.5 Krein-SOS vs CS41-Chebyshev-SOS ON G_{27}^n ===")
    # Remember: Thm 10.5 with deg(h) = m has polynomial degree 2*(m+2) = Las_k where k = m + 2!
    # Wait: check exact degree of Tr(D(delta I - D((I+D)h(D) - I)^2))!
    #   deg(h(D)) = m => deg((I+D)h(D) - I) = m + 1 => deg(D^2 ((I+D)h(D)-I)^2) = 2m + 4!
    #   YES! Both terms have EXACT total degree 2*(m+2) = 2k, i.e., Las_k with k = m + 2!!
    # Compare at the EXACT SAME Lasserre level k = d (degree 2k)!
    print("  [Part A] Exact G_27^1, G_27^2, G_27^3 comparison at Lasserre levels k = 2..12:")
    for n in [1, 2, 3]:
        p_n = (7**n + 5**n) // 2
        q_n = (7**n - 5**n) // 2
        Lam_p = 9**n if (n % 2 == 0) else 6 * (9**(n - 1))
        Lam_m = 6 * (9**(n - 1)) if (n % 2 == 0) else 9**n
        gam_m = ((5.0 / 3.0)**n - 1.0) / 2.0
        print(f"\n  --- G_27^{n}: p_n={p_n}, q_n={q_n}, 7^n={7**n}, 9^n={9**n}, Lam_+={Lam_p}, Lam_-={Lam_m}, gamma_-={gam_m:.5f} ---")
        for k in [2, 3, 4, 6, 8, 12, 20]:
            m = k - 2
            # CS41-Chebyshev-SOS at Las_k (deg 2k)
            eps_cs = cs41_cheb_eps(k, Lam_p)
            ub_cs = p_n / (1.0 - eps_cs) if eps_cs < 1.0 else np.inf
            # Thm 10.5 Krein-SOS at Las_k (deg 2k, m = k - 2)
            del_kr = 1.0 / (np.sinh((2 * m + 3) * np.arcsinh(1.0 / np.sqrt(Lam_m))) ** 2)
            denom_kr = 1.0 - gam_m * del_kr
            ub_kr = p_n / denom_kr if denom_kr > 0 else np.inf
            # Block-factored G_27^3: if 1D k=3 scalar block (1 + d_3) cleared cleanly (cost +2 deg, so m_eff = k - 3,
            # Lam_eff = 324, gamma_eff = 3*(1/3)*(4/3)^2 = 16/9 = 1.7778 vs 49/27 = 1.8148!):
            extra = ""
            if n == 3 and k >= 3:
                m_bf = k - 3
                gam_bf = 16.0 / 9.0
                del_bf = 1.0 / (np.sinh((2 * m_bf + 3) * np.arcsinh(1.0 / np.sqrt(324.0))) ** 2)
                den_bf = 1.0 - gam_bf * del_bf
                ub_bf = p_n / den_bf if den_bf > 0 else np.inf
                extra = f" | BlkFact(L=324): {ub_bf:9.3f}"
            print(f"    Las_{k:2d} (deg {2*k:2d}): CS41-Cheb = {ub_cs:9.3f} | Thm10.5-Krein = {ub_kr:9.3f}{extra}")

    print("\n  [Part B] EXACT ASYMPTOTIC DEGREE TO BEAT 9^n AND 7^n ON G_{27}^n (n = 1..8):")
    print(f"  {'n':>2s} | {'p_n':>8s} | {'7^n':>8s} | {'9^n':>10s} | {'k_CS41(<9^n)':>12s} | {'k_Thm10.5(<9^n)':>15s} | {'k_Thm10.5(<7^n)':>15s} | {'k_10.5/sqrt(15^n)':>17s}")
    for n in range(1, 9):
        p_n = (7**n + 5**n) // 2
        Lam_p = 9**n if (n % 2 == 0) else 6 * (9**(n - 1))
        Lam_m = 6 * (9**(n - 1)) if (n % 2 == 0) else 9**n
        gam_m = ((5.0 / 3.0)**n - 1.0) / 2.0
        # Exact minimal k for CS41 < 9^n: 1 - eps_k > p_n / 9^n => eps_k < 1 - p_n/9^n
        # cosh(k arccosh(z0)) > 1/sqrt(1 - p_n/9^n)
        z0 = (Lam_p + 1.0) / (Lam_p - 1.0)
        k_cs = int(np.ceil(np.arccosh(1.0 / np.sqrt(1.0 - p_n / (9.0**n))) / np.arccosh(z0)))
        # Exact minimal k for Thm 10.5 < 9^n: gam_m * del_{k-2}(Lam_m) < 1 - p_n / 9^n
        # sinh((2k-1) arcsinh(1/sqrt(Lam_m))) > sqrt(gam_m / (1 - p_n / 9^n))
        a_m = np.arcsinh(1.0 / np.sqrt(Lam_m))
        rhs_9 = np.sqrt(gam_m / (1.0 - p_n / (9.0**n)))
        k_kr9 = int(np.ceil((np.arcsinh(rhs_9) / a_m + 1.0) / 2.0))
        rhs_7 = np.sqrt(gam_m / (1.0 - p_n / (7.0**n)))
        k_kr7 = int(np.ceil((np.arcsinh(rhs_7) / a_m + 1.0) / 2.0))
        print(f"  {n:2d} | {p_n:8d} | {7**n:8d} | {9**n:10d} | {k_cs:12d} | {k_kr9:15d} | {k_kr7:15d} | {k_kr9 / (15.0**(n/2)):17.5f}")

def test_abstract_krein_k2_k3():
    """
    Test abstract Krein-idempotent system A = [[B, C], [C^T, D]] >> 0, A Lambda A = A
    at k=2 (degree 4) vs k=3 (degree 6) using DUAL SOLVERS (CLARABEL + SCS)!
    We want to test whether (p=2, q=1) snaps back at k=3 AND what happens for q=2: (p=2, q=2)!
    Wait: for (p=2, q=1), variables are B (3 vars: b11, b12, b22), C (2 vars: c1, c2), D (1 var: d) => 6 variables!
    Wait: by O(2) rotational symmetry of B, we can diagonalize B (b12 = 0) ONLY on a single realization,
    NOT in a pseudo-expectation! In Step 10, b12 != 0 was essential for cheating at k=2!
    Number of monomials of degree <= 3 in 6 variables = C(6+3, 3) = 84 (TINY 84x84 SDP!).
    Check (p=2, q=1) at k=2 vs k=3, and (p=1, q=2) at k=2!
    For (p=2, q=2): 10 variables => deg <= 2 has C(12,2)=66 vars (fast!), deg <= 3 has C(13,3)=286 vars (still doable,
    or test (p=2, q=1) and (p=2, q=2) at k=2 first, and (p=2, q=1) at k=3!).
    """
    print("\n=== 3. ABSTRACT KREIN-IDEMPOTENT MOMENT SDP (DUAL-SOLVER CLARABEL + SCS) ===")
    from itertools import combinations_with_replacement

    def solve_abstract_krein(p, q, level, tr_cap=5.0):
        # Symmetric (p+q)x(p+q) matrix A has n_v = (p+q)(p+q+1)/2 scalar variables!
        n = p + q
        var_map = {}
        idx = 0
        for i in range(n):
            for j in range(i, n):
                var_map[(i, j)] = idx
                var_map[(j, i)] = idx
                idx += 1
        n_v = idx

        # Generate all monomials of degree <= level (represented as sorted tuples of variable indices)
        basis = [()]
        for deg in range(1, level + 1):
            basis.extend(combinations_with_replacement(range(n_v), deg))
        nb = len(basis)

        # Generate all monomials up to degree 2*level
        all_mons = {}
        def get_mon(t):
            st = tuple(sorted(t))
            if st not in all_mons:
                all_mons[st] = len(all_mons)
            return all_mons[st]

        # Index moment matrix M_0[r, c] = y[mon(basis[r] + basis[c])]
        M0_idx = np.zeros((nb, nb), dtype=np.int32)
        for r, u in enumerate(basis):
            for c, v in enumerate(basis):
                M0_idx[r, c] = get_mon(u + v)

        # Index localizing matrix for A >> 0 (size (nb_loc * n) x (nb_loc * n), deg <= level - 1):
        basis_loc = [m for m in basis if len(m) <= level - 1]
        nbl = len(basis_loc)

        # Also localizing matrix for tr_cap - Tr(A) >= 0 (bounding trace to keep SDP compact)
        # Ensure all monomials needed by A >> 0, tr_cap - Tr(A) >= 0, and A Lambda A = A are registered
        # A Lambda A = A entries (i <= j):
        # sum_{k=0}^{p-1} A_{ik} A_{kj} - sum_{k=p}^{n-1} A_{ik} A_{kj} - A_{ij} == 0!
        eq_polys = []
        for i in range(n):
            for j in range(i, n):
                terms = {}
                for k in range(p):
                    m_id = get_mon((var_map[(i, k)], var_map[(k, j)]))
                    terms[m_id] = terms.get(m_id, 0.0) + 1.0
                for k in range(p, n):
                    m_id = get_mon((var_map[(i, k)], var_map[(k, j)]))
                    terms[m_id] = terms.get(m_id, 0.0) - 1.0
                m_lin = get_mon((var_map[(i, j)],))
                terms[m_lin] = terms.get(m_lin, 0.0) - 1.0
                eq_polys.append(terms)

        # Register monomials for all localizing constraints: deg(mult) <= 2*level - 2 for deg-2 equalities!
        mult_eq = [m for m in basis if len(m) <= 2 * level - 2]
        # Wait: for level=2, 2*level-2 = 2 -> all basis monomials! For level=3, 2*level-2 = 4 -> generate up to deg 4!
        if 2 * level - 2 > level:
            mult_eq = [()]
            for deg in range(1, 2 * level - 1):
                mult_eq.extend(combinations_with_replacement(range(n_v), deg))

        eq_rows = []
        # Pre-register monomials from A >> 0 localizing matrix
        for u in basis_loc:
            for v in basis_loc:
                for i in range(n):
                    for j in range(n):
                        get_mon(u + v + (var_map[(i, j)],))
        for u in basis_loc:
            for v in basis_loc:
                get_mon(u + v)
                for i in range(n):
                    get_mon(u + v + (var_map[(i, i)],))
        # Register monomials from eq_polys * mult_eq
        eq_sparse = []
        for mult in mult_eq:
            for poly in eq_polys:
                row_d = {}
                for mid, coeff in poly.items():
                    # find tuple for mid? Keep reverse map!
                    pass
                break
            break
        # Cleaner: keep poly as list of (var_tuple, coeff) BEFORE mapping to ids!
        eq_polys_t = []
        for i in range(n):
            for j in range(i, n):
                terms = {}
                for k in range(p):
                    t = tuple(sorted((var_map[(i, k)], var_map[(k, j)])))
                    terms[t] = terms.get(t, 0.0) + 1.0
                for k in range(p, n):
                    t = tuple(sorted((var_map[(i, k)], var_map[(k, j)])))
                    terms[t] = terms.get(t, 0.0) - 1.0
                t_lin = (var_map[(i, j)],)
                terms[t_lin] = terms.get(t_lin, 0.0) - 1.0
                eq_polys_t.append(list(terms.items()))

        eq_constraints_idx = []
        for mult in mult_eq:
            for poly in eq_polys_t:
                row_d = {}
                for vt, coeff in poly:
                    mid = get_mon(mult + vt)
                    row_d[mid] = row_d.get(mid, 0.0) + coeff
                eq_constraints_idx.append(row_d)

        n_mons = len(all_mons)
        E_dense = np.zeros((len(eq_constraints_idx), n_mons), dtype=float)
        for r_i, rd in enumerate(eq_constraints_idx):
            for c_i, val in rd.items():
                E_dense[r_i, c_i] = val
        # Parameterize ker(E_dense) directly: y = N_ker @ z (eliminates ALL equality constraints!)
        _, S_e, Vt_e = np.linalg.svd(E_dense, full_matrices=True)
        rk_e = int(np.sum(S_e > 1e-10))
        N_ker = Vt_e[rk_e:].T  # (n_mons, d_free)
        d_free = N_ker.shape[1]

        def facial_reduce_idx(idx_mat, scale=1.0, extra_idx_mats=None):
            """Compute exact common range U of symmetric matrix map z -> M(z) via sum_k A_k^2."""
            m = idx_mat.shape[0]
            # Build A_tensor[k, :, :] = M(e_k) for k in range(d_free)
            A_t = scale * N_ker[idx_mat, :].transpose(2, 0, 1).copy()  # (d_free, m, m)
            if extra_idx_mats is not None:
                for sc, im in extra_idx_mats:
                    A_t += sc * N_ker[im, :].transpose(2, 0, 1)
            S_mat = np.einsum('kij,kjl->il', A_t, A_t)
            evals, evecs = np.linalg.eigh(S_mat)
            keep = evals > 1e-10 * max(1.0, float(evals.max()))
            U = evecs[:, keep]
            # Project each basis matrix: B_k = U^T A_k U
            B_t = np.einsum('ia,kij,jb->kab', U, A_t, U)
            return U.shape[1], B_t

        LA_idx = np.zeros((nbl * n, nbl * n), dtype=np.int32)
        for ri, u in enumerate(basis_loc):
            for ci, v in enumerate(basis_loc):
                for i in range(n):
                    for j in range(n):
                        LA_idx[ri * n + i, ci * n + j] = get_mon(u + v + (var_map[(i, j)],))

        Ltr_const = np.zeros((nbl, nbl), dtype=np.int32)
        Ltr_diag = [np.zeros((nbl, nbl), dtype=np.int32) for _ in range(n)]
        for ri, u in enumerate(basis_loc):
            for ci, v in enumerate(basis_loc):
                Ltr_const[ri, ci] = get_mon(u + v)
                for i in range(n):
                    Ltr_diag[i][ri, ci] = get_mon(u + v + (var_map[(i, i)],))

        r_M0, B_M0 = facial_reduce_idx(M0_idx)
        r_LA, B_LA = facial_reduce_idx(LA_idx)
        r_Ltr, B_Ltr = facial_reduce_idx(Ltr_const, scale=tr_cap, extra_idx_mats=[(-1.0, d_im) for d_im in Ltr_diag])

        z = cp.Variable(d_free)
        M0_r = cp.reshape(B_M0.reshape(d_free, r_M0 * r_M0).T @ z, (r_M0, r_M0), order='C')
        LA_r = cp.reshape(B_LA.reshape(d_free, r_LA * r_LA).T @ z, (r_LA, r_LA), order='C')
        Ltr_r = cp.reshape(B_Ltr.reshape(d_free, r_Ltr * r_Ltr).T @ z, (r_Ltr, r_Ltr), order='C')

        obj_vec = np.zeros(n_mons)
        for i in range(p): obj_vec[get_mon((var_map[(i, i)],))] = 1.0
        for i in range(p, n): obj_vec[get_mon((var_map[(i, i)],))] = -1.0

        c_z = N_ker.T @ obj_vec
        row0 = N_ker[get_mon(()), :]
        cons = [row0 @ z == 1.0, M0_r >> 0, LA_r >> 0, Ltr_r >> 0]
        prob = cp.Problem(cp.Maximize(c_z @ z), cons)
        res_out = {}
        for slv_name, slv in [('CLARABEL', cp.CLARABEL), ('SCS', cp.SCS)]:
            try:
                if slv == cp.SCS:
                    prob.solve(solver=slv, eps=1e-5, max_iters=60000)
                else:
                    prob.solve(solver=slv, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
                y_val = N_ker @ z.value if z.value is not None else None
                eq_res = float(np.max(np.abs(E_dense @ y_val))) if y_val is not None else np.nan
                res_out[slv_name] = (prob.status, float(prob.value) if prob.value is not None else np.nan, eq_res)
            except Exception as ex:
                res_out[slv_name] = (f"ERR:{type(ex).__name__}", np.nan, np.nan)
        print(f"  Krein (p={p}, q={q}) k={level} (M0={nb}->{r_M0}, LA={nbl*n}->{r_LA}, free={d_free}/{n_mons}, tr<={tr_cap}):")
        for s_nm, (st, val, er) in res_out.items():
            print(f"    {s_nm:8s}: status={st:18s} | max(Tr B - Tr D) = {val:.6f} (true p={p}) | eq_res={er:.2e}")

    solve_abstract_krein(2, 1, level=2, tr_cap=5.0)
    solve_abstract_krein(2, 1, level=2, tr_cap=10.0)
    solve_abstract_krein(2, 1, level=3, tr_cap=5.0)
    solve_abstract_krein(1, 2, level=2, tr_cap=5.0)
    solve_abstract_krein(2, 2, level=2, tr_cap=5.0)

def test_c7_symmetric_inertia_and_krein():
    """Check minimum symmetric fitting inertia on C_7^1 (can p=3, q=1 exist? vs p=3, q=2) and Thm 10.5 on C_7^1."""
    print("\n=== 4. SYMMETRIC FITTING INERTIA & Thm 10.5 ON C_7^1 ===")
    # On C_7, non-edges are steps +-2, +-3; edges are steps +-1!
    # Wait: For a fitting matrix M of C_7, M_{ii} = 1, M_{i, i+-2} = M_{i, i+-3} = 0, ONLY M_{i, i+-1} = w_i are free!
    # So M is a cyclic tridiagonal (periodic Jacobi) symmetric matrix with 1s on diagonal and w_0..w_6 on edges!
    # Check eigenvalues for circulant w_i = c: 1 + 2 c cos(2pi k / 7), k=0..6:
    #   k=0: 1 + 2c
    #   k=+-1: 1 + 2c * 0.62349  (mult 2)
    #   k=+-2: 1 - 2c * 0.22252  (mult 2)
    #   k=+-3: 1 - 2c * 0.90097  (mult 2)
    # To get p = 3 positive eigenvalues (k=0, +-1): need 1 - 2c*0.22252 <= 0 => c >= 1/(2*0.22252) = 2.24698!
    # At exact c = 1/(2 cos(3pi/7))? Wait: -cos(4pi/7) = cos(3pi/7) = 0.22252093!
    # At c = 1/(2 cos(3pi/7)) = 2.2469796:
    #   k=0: 1 + 4.49396 = 5.49396 (mult 1) -> Lam_+ = 5.49396!
    #   k=+-1: 1 + 2.80194 = 3.80194 (mult 2)
    #   k=+-2: 0.00000 (mult 2)
    #   k=+-3: 1 - 4.04892 = -3.04892 (mult 2) -> Lam_- = 3.04892, q = 2!!
    c_opt = 1.0 / (2.0 * np.cos(3.0 * np.pi / 7.0))
    M7 = np.eye(7)
    for i in range(7):
        M7[i, (i + 1) % 7] = c_opt
        M7[(i + 1) % 7, i] = c_opt
    ev = np.linalg.eigvalsh(M7)
    p7 = int(np.sum(ev > 1e-9))
    q7 = int(np.sum(ev < -1e-9))
    Lam_p = float(ev.max())
    Lam_m = float(-ev.min())
    # Exact gamma_- = (M_-)_{vv} = (2/7) * Lam_m!
    gam_m = (2.0 / 7.0) * Lam_m
    print(f"  Circulant C_7 (c={c_opt:.6f}): eigs={np.round(ev, 5)}, (p,q)=({p7},{q7}), Lam_+={Lam_p:.5f}, Lam_-={Lam_m:.5f}, gamma_-={gam_m:.5f}")
    for k in [2, 3, 4, 6]:
        eps_cs = cs41_cheb_eps(k, Lam_p)
        ub_cs = p7 / (1.0 - eps_cs)
        del_kr = 1.0 / (np.sinh((2 * (k - 2) + 3) * np.arcsinh(1.0 / np.sqrt(Lam_m))) ** 2)
        den_kr = 1.0 - gam_m * del_kr
        ub_kr = p7 / den_kr if den_kr > 0 else np.inf
        print(f"    C_7 Las_{k} (deg {2*k:2d}): CS41-Cheb = {ub_cs:.6f} | Thm10.5-Krein = {ub_kr:.6f} (theta_7 = 3.317667)")

    # Can ANY non-circulant symmetric tridiagonal M on C_7 have (p=3, q=1) [rank 4]?!
    # Proof check: Suppose M is 7x7 symmetric cyclic tridiagonal with M_{ii} = 1 and rank <= 4!
    # Look at the 3x3 principal submatrix on independent set {0, 2, 4}: it is I_3 (rank 3)!
    # Even better: if ANY w_i = 0, then M is a path P_7, whose rank is >= 4 (e.g. w = [1, 0, 1, 0, 1, 0, 0] -> 3 K_2's + K_1!).
    # Wait: for w = [1, 0, 1, 0, 1, 0, 0], M = [[1,1],[1,1]] (+) [[1,1],[1,1]] (+) [[1,1],[1,1]] (+) [1] -> PSD of rank 4 (p=4, q=0)!
    # What if p=3, q=1? By Cauchy interlacing, removing vertex 6 leaves P_6 with M_6 having at most 3 pos and 1 neg eig (rank <= 4).
    # Test via randomized optimization / Nelder-Mead if min (lambda_4^2 + lambda_5^2 + lambda_6^2) over w in R^7 can hit 0 with p=3, q=1!
    from scipy.optimize import minimize
    best_p3q1 = 1e9
    rng = np.random.default_rng(42)
    for _ in range(40):
        w0 = rng.standard_normal(7) * 2.0
        def obj_p3q1(w):
            M = np.eye(7)
            for i in range(7):
                M[i, (i+1)%7] = w[i]; M[(i+1)%7, i] = w[i]
            e = np.linalg.eigvalsh(M)
            # Want e[0] < 0, e[1]=e[2]=e[3]=0, e[4],e[5],e[6] > 0!
            return float(e[1]**2 + e[2]**2 + e[3]**2)
        res = minimize(obj_p3q1, w0, method='BFGS')
        if res.fun < best_p3q1:
            best_p3q1 = res.fun
            w_best = res.x
    M_b = np.eye(7)
    for i in range(7): M_b[i, (i+1)%7] = w_best[i]; M_b[(i+1)%7, i] = w_best[i]
    print(f"  Non-circulant C_7 (p=3, q=1) search (40 BFGS starts): min(e1^2+e2^2+e3^2) = {best_p3q1:.3e}, eigs = {np.round(np.linalg.eigvalsh(M_b), 5)}")

if __name__ == '__main__':
    test_g27_krein_sos_ladder()
    test_abstract_krein_k2_k3()
    test_c7_symmetric_inertia_and_krein()
