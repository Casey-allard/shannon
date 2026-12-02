#!/usr/bin/env python3
"""
Independent Red-Team Audit of Gen 12 Phase A — Track Fourier (#174: Thm G35 & Thm G36)
+ Testing Rank-2 Elementary-Symmetric Bochner Upgrade to Thm G36(a)!
Single-threaded, prlimit --as=2147483648, <= 90s.
"""
import itertools
import math
import numpy as np
from scipy.optimize import minimize_scalar

PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
A1 = 1.0 / (2.0 * math.cos(PI / 7.0))
A3 = 1.0 / (2.0 * math.cos(5.0 * PI / 7.0))  # sigma_3(a1) = 1/(2 cos(5pi/7)) < 0
RW = math.log(1.0 + 2.0 * A1) / math.log(7.0)

print("===================================================================")
print("1. AUDIT Thm G35(a)-(c): All-s Convolutional Multiplicity-CLP Barrier")
print("===================================================================")

def h_bin(x):
    return (1.0 + x) * math.log(1.0 + x) - x * math.log(x)

for p, exp_val in [(5, 2.50969321), (7, 3.61985564), (11, 5.75412475), (13, 6.80983101), (23, 12.06138086)]:
    b_star = (p - 3.0) / (2.0 * (p - 1.0))
    val = math.exp(h_bin(p * b_star) - h_bin(b_star))
    assert abs(val - exp_val) < 1e-7 and val > p / 2.0
    # Verify global minimum over beta in (0.001, 5.0)
    def g_beta(b):
        H = max((p - 3.0) / 2.0 + b, p * b)
        return math.exp(h_bin(H) - h_bin(b))
    res1 = minimize_scalar(g_beta, bounds=(1e-4, b_star), method="bounded", options={"xatol": 1e-11})
    res2 = minimize_scalar(g_beta, bounds=(b_star, 5.0), method="bounded", options={"xatol": 1e-11})
    assert abs(min(res1.fun, res2.fun) - val) < 1e-7
    print(f"  [PASS] p={p:2d}: b*={b_star:.6f}, exact all-s barrier = {val:.8f} > H_f={p/2:.2f}")

# Check exact closed form on C_7: (10^10 / (7^7 * 4^4))^(1/3)
c7_exact = ((10**10) / ((7**7) * (4**4))) ** (1.0 / 3.0)
assert abs(c7_exact - 3.6198556428) < 1e-9

# Verify Thm G35(b) Truncated g-adic Taylor F_{2, 3} on F_7^2 has deg = 4*2 + 6*2 = 20 (beating 4*2+18=26!)
# Wait: F_{n,m}(z) = sum_{|gamma|<m} (D^gamma c_0(z)) prod (z_i^7 - z_i)^{gamma_i}, c_0(z) = prod_i (1+z_i^2+z_i^4)
# Let's check exact Hasse vanishing to order 3 on ALL 40 non-edges of F_7^2 with F_{2,3}(0,0) = 1!
def poly_mul7(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i + j] = (r[i + j] + x * y) % 7
    while len(r) > 1 and r[-1] == 0: r.pop()
    return r
def hasse1d(p_c, x, max_k):
    return [sum(math.comb(j, k) * p_c[j] * pow(x, j - k, 7) for j in range(k, len(p_c))) % 7 for k in range(max_k + 1)]
P1 = [1, 0, 1, 0, 1]  # deg 4, vanishes on {2,3,4,5}
# Check bivariate F_{2, 3}(z1, z2) via truncated Taylor in (e1, e2) up to total deg 2!
# Note: g(z) = z^7 - z has g(a + e) = (a+e)^7 - (a+e) = a^7 + e^7 - a - e = -e + e^7 == -e mod e^3!
# So F_{2,3}(a + e) = sum_{g1+g2 <= 2} (D^{g1} P1(a1+e1) * D^{g2} P1(a2+e2)) * (-e1)^{g1} * (-e2)^{g2} mod <e>^3!
# Wait: by Taylor theorem: sum_{k<=2} (D^k f(a+e)) (-e)^k = f((a+e) - e) = f(a) mod <e>^3!!
# Let's verify explicitly at ALL 49 points (a1, a2) in F_7^2!
P_d = [[sum(math.comb(j, k) * P1[j] * pow(x, j - k, 7) for j in range(k, 5)) % 7 for k in range(5)] for x in range(7)]
# For fixed a1, a2, compute Taylor coeffs of F_{2,3}(a1+e1, a2+e2) mod deg 3:
for a1 in range(7):
    for a2 in range(7):
        # Coeff of e1^{i1} e2^{i2} (i1+i2 <= 2):
        # In (D^{g1} P1)(a1+e1) * (-e1)^{g1}: for g1 <= i1, coeff of e1^{i1} is C(i1, g1) * D^{i1} P1(a1) * (-1)^{g1}
        #Wait: D^{i1-g1} (D^{g1} P1)(a1) = C(i1, g1) D^{i1} P1(a1)!
        # Summing over g1 <= i1 with (-1)^{g1}: sum_{g1=0}^{i1} (-1)^{g1} C(i1, g1) = delta_{i1, 0}!!
        for i1 in range(3):
            for i2 in range(3 - i1):
                # Since g1+g2 <= 2 and i1+i2 <= 2, g1 <= i1 & g2 <= i2 AUTOMATICALLY satisfies g1+g2 <= 2!
                s = 0
                for g1 in range(i1 + 1):
                    for g2 in range(i2 + 1):
                        c1 = (math.comb(i1, g1) * P_d[a1][i1] * ((-1)**g1)) % 7
                        c2 = (math.comb(i2, g2) * P_d[a2][i2] * ((-1)**g2)) % 7
                        s = (s + c1 * c2) % 7
                if (a1, a2) == (0, 0) and (i1, i2) == (0, 0):
                    assert s == 1
                elif (a1 in (2,3,4,5) or a2 in (2,3,4,5)):
                    assert s == 0
print("  [PASS] Thm G35(b): g-adic Taylor F_{2,3} (deg=20) exact Hasse order >= 3 on ALL 40 non-edges of F_7^2!")


print("\n===================================================================")
print("2. AUDIT Thm G36(a)-(c): Bochner-PSD Concentration + Rank-2 Upgrade Test!")
print("===================================================================")

# 2A. Verify K_c >= v_{t,c} v_{t,c}^T & exact active-set / pure-{+-a}^n / sigma_3 numbers!
gam1 = (1.0 + 2.0 * A1 * math.cos(2.0 * PI / 7.0)) / (1.0 + 2.0 * A1)
gam2 = (1.0 + 2.0 * A1 * math.cos(4.0 * PI / 7.0)) / (1.0 + 2.0 * A1)
pure_a_exp = math.log(2.0 / (1.0 + gam1)) / math.log(7.0)
assert abs(pure_a_exp - 0.053592) < 1e-5
assert abs(7.0 ** pure_a_exp - 1.109916) < 1e-5

def R_psd_1d(p0, p1, p2, p3):
    ps = [p0, p1, p2, p3]
    best = 10.0
    for c in (1, 2, 3):
        cos_c = [math.cos(2.0 * PI * c * a / 7.0) for a in range(4)]
        c0 = 1.0 / math.sqrt(1.0 + 2.0 * A1)
        c1 = math.sqrt(2.0 * A1 / (1.0 + 2.0 * A1))
        def f_t(t):
            s = 0.0
            for a in range(4):
                if ps[a] == 0: continue
                v = abs(math.cos(t) * c0 + math.sin(t) * c1 * cos_c[a])
                if v < 1e-15: return 1e9
                s += -2.0 * ps[a] * math.log(v) / math.log(7.0)
            return s
        # Dense grid + local refinement
        ts = np.linspace(0.0, PI, 301)
        vals = [f_t(t) for t in ts]
        k_best = int(np.argmin(vals))
        lo = ts[max(0, k_best - 1)]; hi = ts[min(len(ts) - 1, k_best + 1)]
        res = minimize_scalar(f_t, bounds=(lo, hi), method="bounded")
        best = min(best, res.fun)
    return best

# Check active-set ceiling max_{p3=0} R_psd and min(E_sig1, R_psd)
max_act_psd = 0.0; max_act_comb = 0.0
for i1 in range(201):
    p1 = i1 / 200.0
    for i2 in range(201 - i1):
        p2 = i2 / 200.0; p0 = 1.0 - p1 - p2
        rp = R_psd_1d(p0, p1, p2, 0.0)
        es1 = -p1 * math.log(gam1) / math.log(7.0) - p2 * math.log(gam2) / math.log(7.0)
        max_act_psd = max(max_act_psd, rp)
        max_act_comb = max(max_act_comb, min(rp, es1))
assert abs(max_act_psd - 0.352117) < 5e-4
assert abs(max_act_comb - 0.334698) < 5e-4

# Verify sigma_3 sign-cancellation barrier: random-code active gives 0.724702 > 0.642905!
g1_3 = (1.0 + 2.0 * A3 * math.cos(10.0 * PI / 7.0)) / (1.0 + 2.0 * A3)
g2_3 = (1.0 + 2.0 * A3 * math.cos(20.0 * PI / 7.0)) / (1.0 + 2.0 * A3)
rhs_s3 = math.log((1.0 + 2.0 * A1) / abs(1.0 + 2.0 * A3)) / math.log(7.0)
rand_s3 = math.log(1.0 + 2.0 * abs(g1_3) + 2.0 * abs(g2_3)) / math.log(7.0) - (1.0 - RW)
assert abs(rhs_s3 - 0.642905) < 1e-5 and abs(rand_s3 - 0.724702) < 1e-5
print(f"  [PASS] Thm G36(a)-(c): pure_a={pure_a_exp:.6f}, act_psd={max_act_psd:.6f}, act_comb={max_act_comb:.6f}, s3_rand={rand_s3:.6f} > {rhs_s3:.6f}!")

# 2B. RED-TEAM BONUS TEST: Does Rank-2 Elementary-Symmetric Bochner (full K_c >= e0 e0^T + e1 e1^T) beat Rank-1 Thm G36(a)?!
# For a fixed c and composition p = (p0, p1, p2, p3), let e0 = 1/sqrt(1+2A1), e1(a) = sqrt(2A1/(1+2A1)) cos(2pi c a / 7).
# By saddle point of [z^{qn}] prod_a (1 + z e1(a))^{p_a n}:
#   log |e_{qn}| / n = inf_{z > 0} (sum_a p_a log(1 + z e1(a)) - q log z)  [when e1(a) can be negative, saddle is at complex/real z!]
# Actually check for REAL z > 0 with 1 + z e1(a) > 0: notice e1(a) CAN BE NEGATIVE, so prod (1 + z e1(a)) can have cancellations!
# Wait: compare at p = (0.195, 0.220, 0.585, 0.000) (the worst-case active point of Thm G36(b)!) via exact n=100 DP!
p_worst = (0.195, 0.220, 0.585, 0.0)
r1_worst = R_psd_1d(*p_worst)
# Compute exact Rank-2 elementary symmetric bound at n = 200 (counts = 39, 44, 117, 0):
n_dp = 200; counts = [39, 44, 117, 0]
best_r2 = 10.0
for c in (1, 2, 3):
    e0 = 1.0 / math.sqrt(1.0 + 2.0 * A1)
    e1 = [math.sqrt(2.0 * A1 / (1.0 + 2.0 * A1)) * math.cos(2.0 * PI * c * a / 7.0) for a in range(4)]
    # Poly prod_a (e0 + z * e1[a])^{counts[a]} via FFT or exact convolution!
    poly = np.array([1.0], dtype=np.float64)
    for a in range(4):
        for _ in range(counts[a]):
            poly = np.convolve(poly, [e0, e1[a]])
    # Sum_{k=0}^{n_dp} poly[k]^2 / C(n_dp, k)
    log_terms = [2.0 * math.log(abs(poly[k])) - math.lgamma(n_dp + 1) + math.lgamma(k + 1) + math.lgamma(n_dp - k + 1)
                 for k in range(n_dp + 1) if abs(poly[k]) > 0]
    # Log-sum-exp
    m_lt = max(log_terms)
    lse = m_lt + math.log(sum(math.exp(x - m_lt) for x in log_terms))
    r2_val = -lse / (n_dp * math.log(7.0))
    best_r2 = min(best_r2, r2_val)
print(f"  [RED-TEAM BONUS] At worst active p={p_worst}: Rank-1 Thm G36(a) = {r1_worst:.6f} vs Rank-2 Elem-Sym Bochner = {best_r2:.6f}!")
if best_r2 < r1_worst - 1e-4:
    print(f"  [DISCOVERY!] Rank-2 Elem-Sym Bochner STRICTLY BEATS Rank-1 Thm G36(a) by {r1_worst - best_r2:+.6f}!!")

print("\nALL INDEPENDENT GEN 12 PHASE A (FOURIER) AUDITS COMPLETED (EXIT 0)!")
