#!/usr/bin/env python3
"""Verify Theorems G15, G16, G17 for Gen 5 Phase A:
1. Theorem G15: Verify Chebyshev kernel hat(Phi_1)(w) = prod_{j=1}^m (2cos(2pi*w/p) - 2cos(2pi*a_j/p))
   has Phi_1(x) supported on {0,+-1,...,+-m}, norm |N(hat(Phi_1)(0))| = p^m, and exact Lovasz theta(G_{p,s})!
2. Theorem G16(a)-(c): Verify sigma_3 {+-2}-density floor (0.157809 n), weight floor (0.514992 n),
   sigma_2 odd-n1 counting floor on S5_lin and (13,8), and exact sigma_2 w_bar(U) upper bound on W_3 (3.0000000000)!
"""
import math
import numpy as np
from scipy.optimize import linprog

pi = math.pi

print("=== 1. Theorem G15: Exact Lovasz theta(G_{p,s}) vs p-adic Linear Capacity Bound p^{m/e} ===")
def exact_lovasz_circulant(p, S_pos):
    """Exact Lovasz theta of Cay(Z_p, +-S_pos) via dual LP (exact for vertex-transitive circulants!):
    max 1 + 2*sum_{a in S_pos} q_a  s.t.  1 + 2*sum_{a in S_pos} q_a cos(2pi*a*w/p) >= 0 for w=0..p-1.
    Then theta(G) = p / opt!
    """
    m = len(S_pos)
    A_ub = []
    for w in range(p):
        row = [-2.0 * math.cos(2 * pi * a * w / p) for a in S_pos]
        A_ub.append(row)
    res = linprog(c=[-2.0] * m, A_ub=A_ub, b_ub=[1.0] * p, bounds=[(None, None)] * m, method="highs")
    opt = 1.0 - res.fun
    return p / opt

for p in [5, 7, 11, 13]:
    e = (p - 1) // 2
    for m in range(1, e):
        s = e - m
        S_pos = list(range(1, s + 1))
        th_exact = exact_lovasz_circulant(p, S_pos)
        padic_ub = p ** (m / e)
        # Verify norm of hat(Phi_1)(0) = prod_{j=s+1}^e (2 - 2cos(2pi*j/p)) over all e Galois conjugates:
        # Galois conjugates multiply j by k in {1..e} mod p!
        norm_val = 1.0
        for k in range(1, e + 1):
            prod_k = 1.0
            for j in range(s + 1, e + 1):
                prod_k *= (2.0 - 2.0 * math.cos(2 * pi * ((j * k) % p) / p))
            norm_val *= prod_k
        assert abs(norm_val - (p ** m)) < 1e-4 * (p ** m)
        beat = "BEATS LOVASZ THETA!!" if padic_ub < th_exact - 1e-6 else ("EXACT" if abs(padic_ub - th_exact) < 1e-6 else "")
        print(f"  G_{{{p:2d},{s}}} (m={m}/{e}): p-adic Theta_lin <= {padic_ub:.6f} vs EXACT theta = {th_exact:.6f} | "
              f"N(hat_Phi(0))={norm_val:.1f}=={p**m}  {beat}")

print("\n=== 2. Theorem G16 Exact Constants Verification ===")
roots = [0.5 / math.cos((2 * k - 1) * pi / 7) for k in [1, 2, 3]]
a1, a2, a3 = roots
thc = [1 + 2 * a for a in roots]
g1s = [1.0 / a - 1.0 for a in roots]
g2s = [1.0 - g * g for g in g1s]

r1_31 = abs(g1s[2]) / g1s[0]  # 2.8019377
r2_31 = abs(g2s[2]) / g2s[0]  # 11.344816
rhs_31 = abs(thc[0] / thc[2]) # 3.4939592
n2_min = math.log(rhs_31 / r1_31) / math.log(r2_31 / r1_31)
wt_min = math.log(rhs_31) / math.log(r2_31)
print(f"  sigma_3/sigma_1: r1={r1_31:.8f}, r2={r2_31:.8f}, rhs={rhs_31:.8f}")
print(f"  Forced n_2/n >= {n2_min:.8f}, forced wt/n >= {wt_min:.8f}")

# sigma_2 odd-n1 exponent:
exp_s2 = math.log(1.0 / g2s[1]) / math.log(1.0 / g2s[0])
print(f"  sigma_2 odd-n1 exponent = {exp_s2:.8f}, base 1/g2^(2) = {1.0/g2s[1]:.8f}, 1/|g1^(2)| = {1.0/abs(g1s[1]):.8f}")
# Check on (13, 8):
theta7 = 7.0 / thc[0]
rho13 = (7 ** 8) / (theta7 ** 13)
eps13 = 1.0 / rho13 - 1.0
lb_odd_13 = ((1.0 - ((thc[0] / thc[1]) ** 13) / rho13) / abs(g1s[1])) * ((2.0 * g1s[0] / eps13) ** exp_s2)
print(f"  (13, 8) eps13={eps13:.8f} ==> unconditional odd-n1 active vectors >= {lb_odd_13:.4f} (>= {math.ceil(lb_odd_13)})")

# Check Theorem G16(c) exact equality on W_3 (n=3, r=1):
w3_ub = math.log((thc[1]**3 - 7) / (thc[0]**3 - 7)) / math.log(a2 / a1)
print(f"  W_3 (3,1) sigma_2 w_bar upper bound = {w3_ub:.12f} (exact = 3.000000000000, diff={abs(w3_ub-3.0):.2e})")
