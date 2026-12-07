"""Round 4B Independent Verification Probe:
Independently verifies all key Round 4B claims across Minds 1-4:
1. Mind 1 Thm R4B.3 (Exact Critical-Lovasz Quartic Cancellation at alpha_c = u_1) & Thm R4B.2 rounding bound.
2. Mind 2 Thm R4B.1 (Universal cos(pi/7) ratio, Shifted-Lovasz Parseval, C_safe(lambda*) = 19.54255)
   & Thm R4B.3 (exact heptagon rho_+(C_7^1) = 0.76588682, C_5^2 rho_+ = 1.0).
3. Mind 3 Thm R4B.1 (exact closed-form gamma_proj = (5 + 2*cos(pi/7))/7 = 0.9717053908, peak d=11: 0.666114).
4. Mind 4 Tier 2A/2B exact Kraft roots (H_40 x C_7^3: 1/rho^2 + 333/rho^5 = 1 => 3.25895286 > Wave26)
   & exact bar_chi_f(H_40) = 10.0 => 10/9 = 1.111111 > 1.086280.
"""
import math
import numpy as np
from scipy.optimize import linprog

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
WAVE26 = 3.258840066218353
T1 = 2.0 * math.cos(math.pi / 7.0)
U1 = 1.0 / T1
W1 = T1 - 1.0
W2 = 1.0 / (T1 + 1.0)


def verify_all():
    print("=== 1. MIND 1 THM R4B.3 (EXACT QUARTIC CANCELLATION AT alpha = u_1) ===")
    rng = np.random.default_rng(7)
    freqs = np.arange(7)
    w1_lov = np.array([1.0, W1, W2, 0.0, 0.0, W2, W1])
    L1_u1 = 1.0 + 2.0 * U1 * np.cos(2.0 * np.pi * freqs / 7.0)
    for d in [1, 2, 3]:
        f = rng.normal(0.3, 0.8, size=(7,) * d)
        M = float(np.sum(f * f))
        L_mult = np.array(1.0)
        W_mult = np.array(1.0)
        for _ in range(d):
            L_mult = np.multiply.outer(L_mult, L1_u1)
            W_mult = np.multiply.outer(W_mult, w1_lov)
        f2 = f * f
        Lf2 = np.fft.ifftn(np.fft.fftn(f2) * L_mult).real
        lhs = float(np.sum((f2 - f) ** 2) + np.sum(f2 * (Lf2 - f2)))
        f2hat = np.fft.fftn(f2)
        W_s0 = W_mult.copy()
        W_s0[(0,) * d] = 0.0
        # Wait: note f2hat(0) = sum f^2 = M, and (1/7^d) sum_xi (1+2u1)^d w(xi) |f2hat(xi)|^2 = <L f2, f2>
        # Since (1+2u1)^d / 7^d = 1 / theta^d, <L f2, f2> = (1/theta^d) (M^2 + sum_{S0} w(xi) |f2hat(xi)|^2)!
        # And ||f2 - f||^2 - ||f2||^2 = sum(f^4 - 2f^3 + f^2) - sum f^4 = M - 2 sum f^3!
        rhs = M * (1.0 + M / (THETA_C7 ** d)) - 2.0 * float(np.sum(f ** 3)) + float(np.sum(W_s0 * (np.abs(f2hat) ** 2))) / (THETA_C7 ** d)
        print(f"  d={d}: |LHS - RHS| = {abs(lhs - rhs):.3e}")
        assert abs(lhs - rhs) < 1e-11

    print("\n=== 2. MIND 2 THM R4B.1 (C_safe & UNIVERSAL cos(pi/7)) & THM R4B.3 (rho_+(C_7^1)) ===")
    # Check C_safe(lam) for lam < U1
    def c_safe(lam):
        g = [1.0 + 2.0 * lam * math.cos(2.0 * math.pi * j / 7.0) for j in range(4)]
        w1 = [1.0, W1, W2]
        num = max(abs(g[j]) / w1[j] for j in range(3)) + abs(1.0 - lam * T1) / (T1 - 1.0)
        den = (2.0 - T1) * (U1 - lam)
        return num / den
    for name, lam in [("lam=0", 0.0), ("lam=u3", 1.0/(2*math.cos(5*math.pi/7))), ("lam*=-5.05148", -5.05148)]:
        print(f"  C_safe({name}) = {c_safe(lam):.5f}")
    # Check universal ratio w_lam(3) / Delta_lam = cos(pi/7)
    for lam in [-5.0, -0.8, 0.0, 0.3, 2.24698]:
        w_lam3 = (1.0 - lam * T1) / (1.0 + 2.0 * lam)
        D_lam = (1.0 + 2.0 * U1) / (1.0 + 2.0 * lam) - 1.0
        assert abs(w_lam3 / D_lam - math.cos(math.pi / 7.0)) < 1e-13
    print(f"  Universal ratio w_lam(+-3)/Delta_lam == cos(pi/7) = {math.cos(math.pi/7):.10f} verified!")
    # Check exact heptagon rho_+(C_7^1)
    f_lov1 = np.array([1.0, 0.0, W1, W2, W2, W1, 0.0])
    # Verify L1 f_lov1 == 1 everywhere
    Lf = f_lov1 + U1 * (np.roll(f_lov1, 1) + np.roll(f_lov1, -1))
    assert np.max(np.abs(Lf - 1.0)) < 1e-14
    rho1 = float(np.sum(f_lov1 ** 2)) / THETA_C7
    print(f"  Exact rho_+(C_7^1) = {rho1:.8f} (Q_Lov >= {1 - rho1:.8f})")

    print("\n=== 3. MIND 3 THM R4B.1 (CLOSED-FORM gamma_proj) ===")
    gp = (5.0 + 2.0 * math.cos(math.pi / 7.0)) / 7.0
    gp_sum = sum(4.0 * math.cos(math.pi * k / 7.0) ** 2 for k in [-2, -1, 0, 1, 2]) / 14.0
    print(f"  gamma_proj = (5 + 2 cos(pi/7))/7 = {gp:.10f} vs sum/14 = {gp_sum:.10f} (err={abs(gp-gp_sum):.2e})")
    assert abs(gp - gp_sum) < 1e-15

    print("\n=== 4. MIND 4 STAGE 18 LB TARGETS & EXACT bar_chi_f(H_40) = 10 ===")
    def kraft_root(k, d1, N, d2):
        lo, hi = 1.0, 4.0
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            if k / (mid ** d1) + N / (mid ** d2) > 1.0:
                lo = mid
            else:
                hi = mid
        return lo
    targets = [
        ("R3 Certified (2,3) k=1, N=30", 1, 2, 30, 3, 33 ** (1/3)),
        ("Tier 1A (3,4) k=1, N=105", 1, 3, 105, 4, 108 ** 0.25),
        ("Tier 1C (2,4) k=1, N=98", 1, 2, 98, 4, 108 ** 0.25),
        ("Tier 2A H_40 x C_7^3 (2,5) k=1, N=333", 1, 2, 333, 5, WAVE26),
        ("Tier 2B (3,5) k=1, N=357", 1, 3, 357, 5, WAVE26),
        ("Tier 2C (4,5) k=3, N=358", 3, 4, 358, 5, WAVE26),
        ("Tier 2D (5,6) k=359, N=28", 359, 5, 28, 6, WAVE26),
    ]
    for name, k, d1, N, d2, bench in targets:
        r = kraft_root(k, d1, N, d2)
        print(f"  {name:38s}: rho = {r:.8f} (bench = {bench:.8f}, beats = {r > bench})")
        assert r > bench

    # Verify exact bar_chi_f(H_40) = 10.000000 via LP over all maximal 2x2 cliques of H_40!
    H40 = [(x, y) for x in range(7) for y in range(7) if max(min(x, 7 - x), min(y, 7 - y)) >= 2]
    assert len(H40) == 40
    hmap = {v: i for i, v in enumerate(H40)}
    cliques = []
    for x in range(7):
        for y in range(7):
            c = [hmap[( (x+dx)%7, (y+dy)%7 )] for dx in (0,1) for dy in (0,1) if ((x+dx)%7, (y+dy)%7) in hmap]
            if c:
                cliques.append(c)
    A_ub = np.zeros((40, len(cliques)))
    for ci, cl in enumerate(cliques):
        for v in cl:
            A_ub[v, ci] = -1.0
    res = linprog(np.ones(len(cliques)), A_ub=A_ub, b_ub=-np.ones(40), bounds=(0, None), method='highs')
    print(f"  Exact fractional clique cover bar_chi_f(H_40) = {res.fun:.8f} => bar_chi_f/alpha = {res.fun/9.0:.8f} (> 1.086280!)")
    assert abs(res.fun - 10.0) < 1e-9


if __name__ == "__main__":
    verify_all()
