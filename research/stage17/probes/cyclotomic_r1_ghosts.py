import numpy as np
from itertools import product

t1 = 2 * np.cos(np.pi / 7)
t2 = 2 * np.cos(3 * np.pi / 7)
t3 = 2 * np.cos(5 * np.pi / 7)
u1, u2, u3 = 1.0 / t1, 1.0 / t2, 1.0 / t3
theta7 = 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))
w7 = np.array([1.0, t1 - 1.0, 1.0 / (t1 + 1.0), 0.0, 0.0, 1.0 / (t1 + 1.0), t1 - 1.0])
beta7_sq = np.array([4 * np.cos(np.pi * k / 7) ** 2 for k in range(7)])
# Note: for k=4,5,6, cos(pi*(7-k)/7)^2 = cos(pi*k/7)^2, same!
beta7 = np.sqrt(beta7_sq)

phi = (1 + np.sqrt(5)) / 2
theta5 = np.sqrt(5)

def verify_notch_formula():
    print("--- 1. Verifying exact BNTA Notched Formula (err should be ~1e-14) ---")
    def check(name, pts, n, triples):
        d = len(pts[0])
        M = len(pts)
        S = np.zeros((n,) * d)
        for p in pts:
            S[p] = 1.0
        S_hat = np.fft.fftn(S)
        for (m1, m2, m3) in triples:
            ms = [m1, m2, m3]
            exact_fs, abs_fs = [], []
            for m in ms:
                d1 = 1.0 - np.exp(2j * np.pi * (m - np.arange(n)) / n)
                dd = np.array(1.0 + 0j)
                for _ in range(d):
                    dd = np.multiply.outer(dd, d1)
                Fh = dd * S_hat
                Fh[(0,) * d] = 0.0
                exact_fs.append(np.fft.ifftn(Fh) * (n ** d))
                abs_fs.append(np.fft.ifftn(np.abs(Fh)) * (n ** d))
            # (1/n^{2d}) sum_{xi+eta+zeta=0, !=0} D1 D2 D3 S1 S2 S3
            exact_lhs = np.sum(exact_fs[0] * exact_fs[1] * exact_fs[2]) / (n ** (3 * d))
            ub_rhs = np.real(np.sum(abs_fs[0] * abs_fs[1] * abs_fs[2])) / (n ** (3 * d))
            # Closed form: -M^2 / n^d * sum_r (-2i sin(2pi m_r / n))^d + 2 M^3 / n^{2d} * prod (1 - zeta^{m_r})^d
            # Wait: check factor of M and n^d:
            # sum_x F1 F2 F3 = 0 => (1/n^{2d}) sum_{all} = 0
            # T0 / n^{2d} = M^3 / n^{2d} * prod (1 - zeta^{m_r})^d
            # T1 / n^{2d} = (M / n^{2d}) * D1(0) * (n^d M prod(1 + zeta^{-m1}) - M^2 D2(0) D3(0))
            #             = (M^2 / n^d) * prod(-2i sin(2pi m1 / n)) - T0 / n^{2d}
            # So (T0 + T1 + T2 + T3)/n^{2d} = (M^2 / n^d) sum_r prod(-2i sin) - 2 T0 / n^{2d}
            # And sum_{!=0} / n^{2d} = -(T0 + T1 + T2 + T3)/n^{2d}
            # Wait: exact_lhs = (1/n^{3d}) sum_x (sum_xi Fh e^{2pi i xi x/n})^3 = (1/n^{2d}) sum_{xi+eta+zeta=0} Fh1 Fh2 Fh3!
            s_term = sum(((-2j * np.sin(2 * np.pi * m / n)) ** d) for m in ms)
            t0_prod = np.prod([1.0 - np.exp(2j * np.pi * m / n) for m in ms]) ** d
            formula = -(M ** 2 / (n ** d)) * s_term + 2 * (M ** 3 / (n ** (2 * d))) * t0_prod
            err = abs(exact_lhs - formula)
            print(f"  {name} notch {ms}: |LHS|={abs(formula):.5f}, UB={ub_rhs:.5f}, ratio={ub_rhs/abs(formula):.5f}, err={err:.2e}")

    I5_2 = [(x, (2 * x) % 5) for x in range(5)]
    I5_4 = [a + b for a in I5_2 for b in I5_2]
    I7_2 = [(0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4)]
    check("C_5^2", I5_2, 5, [(1, 1, 3), (2, 2, 1)])
    check("C_5^4", I5_4, 5, [(1, 1, 3), (2, 2, 1)])
    check("C_7^2", I7_2, 7, [(2, 2, 3), (3, 3, 1), (1, 2, 4), (1, 1, 5)])

def test_analytical_product_ghosts():
    print("\n--- 2. Analytical 1D-Factorized Rate Test on Product/Symmetric Ghosts (d -> inf!) ---")
    # Consider ANY product spectrum P(xi) = prod_j q(xi_j) (or restricted to n_3 >= 1 by tiny subtraction)
    # Wait: if |S_hat(xi)|/M = prod_j a(xi_j) for xi != 0 (with a(0)=1, a(-k)=a(k)),
    # then:
    #   Parseval: sum_{k=0}^6 a(k)^2 = 7 / M^{1/d} = 7 / theta7 = 2.109916264
    #   Box Parseval: sum_{k=0}^6 beta_k^2 a(k)^2 = 2 * (7 / theta7) = 4.219832528
    #   Lovasz constraint (asymptotic rate <= 1):
    #     sum_{k in {0,+-1,+-2}} w7(k) a(k)^2 <= 1  (wait: if strictly <= 1, then Delta_Lov = sum w(xi) P(xi) - 1 <= 0 -> exponential decay!)
    #     Wait: if a(0)=1, then sum_{k in {0,+-1,+-2}} w(k) a(k)^2 = 1 + 2 w1 a1^2 + 2 w2 a2^2 > 1 ALWAYS if a1>0 or a2>0!
    #     So a PURE product spectrum MUST have a1 = a2 = 0 to keep Delta_Lov = O(1), OR we project to n_3 >= 1!
    #
    # Better: suppose P(xi) = C * prod_j p(xi_j) * 1_{xi in Z_3}  (ZERO on n_3=0, so Delta_Lov = 0 IDENTICALLY!)
    # Wait: let p = (p0, p1, p1, p2, p2, p3, p3) normalized so sum p_k = 1? No, let q_k = a_k^2 >= 0 (symmetric: q_1=q_6, q_2=q_5, q_3=q_4).
    # Then on Z_3 = {n_3 >= 1}:
    #   sum_{xi in Z_3} prod q(xi_j) = (sum q)^d - (q0 + 2q1 + 2q2)^d.
    # For M = theta7^d:
    #   Parseval requires: sum_{xi in Z_3} P(xi) = (7/theta7)^d - 1 => sum q_k = 7 / theta7 = 2.109916264!
    #   Box Parseval requires: sum_{xi in Z_3} beta(xi)^2 P(xi) = 2^d * (7/theta7)^d - 4^d => sum beta_k^2 q_k = 2 * 7/theta7 = 4.219832528!
    #   Note: also need q_k <= 1 (since P(xi) <= 1 for all xi) -> actually prod q <= 1 just requires max q_k <= 1!
    # Let's test BOTH Stage 16 r=0 AND our BNTA r-family AND Notched BNTA on ALL feasible (q0, q1, q2, q3) ghosts!

    target_P = 7.0 / theta7          # 2.109916264
    target_BP = 2.0 * target_P       # 4.219832528

    # Given (q0, q1, q2, q3) with q0 + 2q1 + 2q2 + 2q3 = target_P and 4q0 + 2*b1^2*q1 + 2*b2^2*q2 + 2*b3^2*q3 = target_BP:
    # Evaluate the 1D exponential rate of the UNSIGNED triad UB vs LHS for:
    # (a) Stage 16 r=0:  LHS rate = 1.0,  RHS rate = (theta7^2 / 49) * sum_{k1+k2+k3=0} sqrt(q_{k1} q_{k2} q_{k3})
    # (b) BNTA r (real): LHS rate = |1 + r^3|, RHS rate = (theta7^2 / 49) * sum_{k1+k2+k3=0} |1+r*z^{k1}||1+r*z^{k2}||1+r*z^{k3}| sqrt(q1 q2 q3)
    #     Wait: at M = theta7^d, mu_r = (theta7*(1+r)/7)^d!
    #     Check when mu_r < 1 vs > 1:
    #     For r=1: mu_1 = (2*theta7/7)^d = 0.9479^d -> 0! So centered LHS rate is 2.0 = 1 + 1^3!
    #     For general r in [-1, 1]: |1+r| <= 2 => mu_r <= 0.9479^d -> 0! So centered LHS rate is |1 + r^3|!
    # (c) Notched BNTA (m1, m2, m3) with m1+m2+m3=0:
    #     Formula LHS = -(M^2/7^d) sum_r (-2i sin(2pi m_r/7))^d + 2(M^3/7^{2d}) prod(1-z^{m_r})^d.
    #     Divide by M: leading rate is (theta7 / 7) * max_r (2|sin(2pi m_r / 7)|)!!
    #     WAIT A SECOND! Check max_r 2|sin(2pi m_r/7)|: at m=2 it is 1.949856!
    #     Times theta7/7 = 0.473952 * 1.949856 = 0.924139!
    #     And RHS UB divided by M has rate: (theta7^2 / 49) * sum_{k1+k2+k3=0} |D_{m1}(k1) D_{m2}(k2) D_{m3}(k3)| sqrt(q1 q2 q3)!

    zeta = np.exp(-2j * np.pi * np.arange(7) / 7)

    def eval_rates(q4, label):
        q = np.array([q4[0], q4[1], q4[2], q4[3], q4[3], q4[2], q4[1]])
        a = np.sqrt(np.maximum(q, 0.0))
        sum_q = np.sum(q)
        sum_bq = np.sum(beta7_sq * q)

        def bnta_rate(r_val):
            lam = np.abs(1.0 + r_val * zeta)
            # sum_{k1+k2+k3=0} lam[k1]*a[k1] * ...
            v = lam * a
            s = 0.0
            for k1 in range(7):
                for k2 in range(7):
                    k3 = (-k1 - k2) % 7
                    s += v[k1] * v[k2] * v[k3]
            rhs_r = (theta7 ** 2 / 49.0) * s
            lhs_r = abs(1.0 + r_val ** 3)
            # check if mu_r dominates
            mu_r_base = theta7 * abs(1.0 + r_val) / 7.0
            if mu_r_base > 1.0:
                lhs_r = max(lhs_r, mu_r_base ** 2 * abs(1.0 + r_val)) # rough
            return rhs_r / lhs_r

        def notch_rate(m1, m2, m3):
            ms = [m1, m2, m3]
            ds = [np.abs(1.0 - np.exp(2j * np.pi * (m - np.arange(7)) / 7)) for m in ms]
            s = 0.0
            for k1 in range(7):
                for k2 in range(7):
                    k3 = (-k1 - k2) % 7
                    s += ds[0][k1] * a[k1] * ds[1][k2] * a[k2] * ds[2][k3] * a[k3]
            rhs_r = (theta7 ** 2 / 49.0) * s
            lhs_r = (theta7 / 7.0) * max(2 * abs(np.sin(2 * np.pi * m / 7)) for m in ms)
            return rhs_r / lhs_r

        # Sweep r in [-0.95, 2.0] to find minimum ratio!
        rs = np.linspace(-0.95, 1.8, 276)
        best_r, best_rat = 0.0, 1e9
        for r in rs:
            if abs(1.0 + r ** 3) < 1e-3:
                continue
            if theta7 * abs(1.0 + r) / 7.0 >= 0.999:
                continue
            rat = bnta_rate(r)
            if rat < best_rat:
                best_rat = rat
                best_r = r

        r0 = bnta_rate(0.0)
        r1 = bnta_rate(1.0)
        n223 = notch_rate(2, 2, 3)
        n331 = notch_rate(3, 3, 1)
        n124 = notch_rate(1, 2, 4)
        print(f"  {label:28s} | q={np.round(q4,3)} | sumQ={sum_q:.3f} sumBQ={sum_bq:.3f} | r=0:{r0:.4f} r=1:{r1:.4f} best(r={best_r:+.2f}):{best_rat:.4f} | N223:{n223:.4f} N331:{n331:.4f} N124:{n124:.4f}")

    # Test 1: f_lov^d (q0=1, q3=0.555)
    eval_rates([1.0, 0.0, 0.0, 0.55495813], "f_lov^d (exact)")

    # Test 2: Pure {+-3}^d Ghost (all mass on +-3) - violates Box Parseval, matches Parseval
    eval_rates([0.0, 0.0, 0.0, target_P / 2], "Pure {+-3}^d")

    # Test 3: Flat on Z_7 (sigma_flat)
    eval_rates([target_P / 7] * 4, "sigma_flat (uniform)")

    # Test 4: Solve 2-parameter family matching BOTH Parseval (target_P) AND Box Parseval (target_BP)!
    # Sweep feasible vertices of the 4-var polytope (q0, q1, q2, q3 >= 0, q_k <= 1)
    # 1) q0=0, q1=0 -> 2*q2 + 2*q3 = 2.11, 2*1.555*q2 + 2*0.198*q3 = 4.22 -> impossible (max 1.555*2.11=3.28 < 4.22)
    # So EVERY Box-Parseval-feasible ghost MUST have q0 > 0 or q1 > 0!
    # Let's test extreme vertices matching BOTH Parseval and Box Parseval:
    # Vertex A: q0=0, q2=0 (only +-1 and +-3!)
    # 2 q1 + 2 q3 = target_P, 2 b1^2 q1 + 2 b3^2 q3 = target_BP
    A = np.array([[2, 2], [2 * beta7_sq[1], 2 * beta7_sq[3]]])
    b = np.array([target_P, target_BP])
    q1, q3 = np.linalg.solve(A, b)
    eval_rates([0.0, q1, 0.0, q3], "BP-match: {+-1, +-3}")

    # Vertex B: q0=0, q3=0 (only +-1 and +-2!)
    A = np.array([[2, 2], [2 * beta7_sq[1], 2 * beta7_sq[2]]])
    q1, q2 = np.linalg.solve(A, b)
    eval_rates([0.0, q1, q2, 0.0], "BP-match: {+-1, +-2}")

    # Vertex C: q1=0, q2=0 (only 0 and +-3 -> that's f_lov^d!)
    # Vertex D: q1=0, q3=0 (only 0 and +-2!)
    A = np.array([[1, 2], [4, 2 * beta7_sq[2]]])
    q0, q2 = np.linalg.solve(A, b)
    eval_rates([q0, 0.0, q2, 0.0], "BP-match: {0, +-2}")

    # Vertex E: q2=0, q3=0 (only 0 and +-1!) -> check feasibility
    # 4q0 + 2*3.247*q1 = 4.22 while q0 + 2q1 = 2.11 -> min BQ is 3.247*2.11 = 6.85 > 4.22 (INFEASIBLE!)

    # Interior balanced mix matching BP: e.g., q0=0.4, q2=0.3 -> solve for q1, q3
    for q0_t, q2_t in [(0.4, 0.3), (0.2, 0.4), (0.6, 0.2), (0.1, 0.5)]:
        A = np.array([[2, 2], [2 * beta7_sq[1], 2 * beta7_sq[3]]])
        rhs = np.array([target_P - q0_t - 2 * q2_t, target_BP - 4 * q0_t - 2 * beta7_sq[2] * q2_t])
        q1_t, q3_t = np.linalg.solve(A, rhs)
        if q1_t >= 0 and q3_t >= 0:
            eval_rates([q0_t, q1_t, q2_t, q3_t], f"BP-mix q0={q0_t},q2={q2_t}")

verify_notch_formula()
test_analytical_product_ghosts()
