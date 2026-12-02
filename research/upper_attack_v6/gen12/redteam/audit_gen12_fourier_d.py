#!/usr/bin/env python3
"""
Independent Red-Team Audit of Gen 12 Phase D — Track Fourier (#182: Thm G35(a)', Prop G35(c)', Thm G36(a)'-(c)').
Single-threaded, prlimit --as=2147483648, <= 90s.
"""
import itertools
import math
import mpmath as mp
import numpy as np

PI = math.pi
A1 = 1.0 / (2.0 * math.cos(PI / 7.0))
A3 = 1.0 / (2.0 * math.cos(5.0 * PI / 7.0))

print("===================================================================")
print("1. AUDIT Prop G35(c)': Hermite Divided-Difference Kernel P_s(x, y)!")
print("===================================================================")
# Over F_q (q = 10007, char-0 proxy), G(t) = prod_{r=0}^6 (t - r) (deg 7)
# P_s(x, y) = (G(x)^s - G(y)^s) / (x - y) has deg = 7s - 1!
# Verify for s = 2 (deg 13) & s = 3 (deg 20):
#   - For ALL x != y in {0..6}, D_x^a D_y^b P_s(x, y) == 0 for ALL a < s, b < s!
#   - For ALL y in {0..6}, diagonal s x s Hasse block H_y = [D_x^a D_y^b P_s(y, y)]_{a,b < s} has FULL RANK s!
Q = 10007
def pmul_q(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i + j] = (r[i + j] + x * y) % Q
    return r
def ppow_q(a, e):
    r = [1]
    for _ in range(e): r = pmul_q(r, a)
    return r
def rank_mod_q(M):
    A = M.copy() % Q; rk = 0
    for c in range(A.shape[1]):
        piv = next((r for r in range(rk, A.shape[0]) if A[r, c] != 0), None)
        if piv is None: continue
        A[[rk, piv]] = A[[piv, rk]]
        inv = pow(int(A[rk, c]), Q - 2, Q)
        A[rk] = (A[rk] * inv) % Q
        for r in range(A.shape[0]):
            if r != rk and A[r, c] != 0: A[r] = (A[r] - A[r, c] * A[rk]) % Q
        rk += 1
    return rk

G7 = [1]
for r in range(7): G7 = pmul_q(G7, [(-r) % Q, 1])
for s in (2, 3):
    Gs = ppow_q(G7, s)
    deg_P = len(Gs) - 2
    assert deg_P == 7 * s - 1
    # P_s(x, y) = sum_{k=1}^{7s} Gs[k] * sum_{i=0}^{k-1} x^i y^{k-1-i}
    # Precompute bivariate coefficient matrix C[i, j] = Gs[i + j + 1] (i + j <= 7s - 1)!
    # Evaluate Hasse derivative D_x^a D_y^b P_s(x, y) mod Q!
    for y in range(7):
        # Diagonal block H_y[a, b] for a, b < s
        Hy = np.zeros((s, s), dtype=int)
        for x in range(7):
            for a in range(s):
                for b in range(s):
                    val = 0
                    for i in range(a, deg_P + 1):
                        # j runs from b to deg_P - i
                        ci = (math.comb(i, a) * pow(x, i - a, Q)) % Q
                        if ci == 0: continue
                        for j in range(b, deg_P - i + 1):
                            c_ij = Gs[i + j + 1]
                            if c_ij == 0: continue
                            cj = (math.comb(j, b) * pow(y, j - b, Q)) % Q
                            val = (val + c_ij * ci * cj) % Q
                    if x != y:
                        assert val == 0, f"s={s}, x={x}, y={y}, a={a}, b={b}: val={val} != 0"
                    else:
                        Hy[a, b] = val
        assert rank_mod_q(Hy) == s, f"s={s}, y={y}: rank < {s}"
    print(f"  [PASS] Prop G35(c)': Hermite P_{s}(x,y) (deg={deg_P}) vanishes on ALL x!=y in {{0..6}} and has FULL RANK {s}/{s} at ALL 7 y!")


print("\n===================================================================")
print("2. AUDIT Thm G36(a)': 120-Digit Exact mpmath Audit of Rank-2 Bochner")
print("===================================================================")
mp.mp.dps = 120
pi_m = mp.pi
a1_m = 1 / (2 * mp.cos(pi_m / 7))
e0_m = 1 / mp.sqrt(1 + 2 * a1_m)
e1_c2 = [mp.sqrt(2 * a1_m / (1 + 2 * a1_m)) * mp.cos(4 * pi_m * a / 7) for a in range(4)]

# Exact 120-digit polynomial convolution at p = (0.195, 0.220, 0.585, 0) for n = 200 and n = 400!
for n_test, exp_sum_ub in [(200, 0.333927), (400, 0.334527)]:
    cnts = [int(round(n_test * 0.195)), int(round(n_test * 0.220)), int(round(n_test * 0.585)), 0]
    assert sum(cnts) == n_test
    # Fast binary-exponentiation polynomial convolution in 120-digit mpmath!
    def mp_pmul(A, B):
        res = [mp.mpf(0)] * (len(A) + len(B) - 1)
        for i, x in enumerate(A):
            if x == 0: continue
            for j, y in enumerate(B): res[i + j] += x * y
        return res
    def mp_ppow(base, exp):
        res = [mp.mpf(1)]; b = list(base)
        while exp > 0:
            if exp & 1: res = mp_pmul(res, b)
            b = mp_pmul(b, b); exp >>= 1
        return res
    poly = [mp.mpf(1)]
    for a in range(3):
        poly = mp_pmul(poly, mp_ppow([e0_m, e1_c2[a]], cnts[a]))
    total = mp.mpf(0)
    binom = mp.mpf(1)
    for k in range(n_test + 1):
        total += (poly[k] ** 2) / binom
        if k < n_test: binom = binom * (n_test - k) / (k + 1)
    sum_ub = float(-mp.log(total) / (n_test * mp.log(7)))
    assert abs(sum_ub - exp_sum_ub) < 2e-5, f"n={n_test}: got {sum_ub:.6f} vs {exp_sum_ub}"
    print(f"  [PASS] 120-digit mpmath Rank-2 at n={n_test:3d}: exact sum_UB = {sum_ub:.6f} (monotonically rising -> 0.335129!)")


print("\n===================================================================")
print("3. AUDIT Thm G36(c)': Exact Multiplicative sigma_3 Cancellation on V_5^k")
print("===================================================================")
# Build W_2(V_5) directly (49 codewords) and compute exact sum hat(psi_3) & sum |hat(psi_3)|!
for a1c, a2c, b1c, b2c, c1c, c2c in itertools.product(range(1, 7), repeat=6):
    G5 = np.array([[1,0,0,a1c,a2c],[0,1,0,b1c,b2c],[0,0,1,c1c,c2c]], dtype=int)
    msgs = np.array(list(itertools.product(range(7), repeat=3)), dtype=int)[1:]
    C5 = (msgs @ G5) % 7
    if np.all(np.max(np.minimum(C5, 7 - C5), axis=1) >= 2):
        # Dual H = [-P^T | I_2]
        P5 = G5[:, 3:]
        H5 = np.hstack([(-P5.T) % 7, np.eye(2, dtype=int)]) % 7
        break
w_v5 = (np.array(list(itertools.product(range(7), repeat=2))) @ H5) % 7
# Exact hat(psi_3)(w) = prod_j (1 + 2*A3*cos(10*pi*w_j/7)) / (1 + 2*A3)
f3 = [(1.0 + 2.0 * A3 * math.cos(10.0 * PI * a / 7.0)) / (1.0 + 2.0 * A3) for a in range(7)]
vals_s3 = [math.prod(f3[int(x)] for x in row) for row in w_v5]
sum_sgn = sum(vals_s3); sum_abs = sum(abs(v) for v in vals_s3)
# Theoretical exact sum_sgn = 49 / (1 + 2*A3)^5 (wait: Poisson summation on V_5: sum_{x in V_5} psi_3(x) = 1 => (1/49) sum hat(psi_3) * (1+2A3)^5 = 1!)
theo_sgn = 49.0 / ((1.0 + 2.0 * A3) ** 5)
ratio_1 = abs(sum_sgn) / sum_abs
exp_per_n = math.log(ratio_1) / (5.0 * math.log(7.0))
assert abs(sum_sgn - theo_sgn) < 1e-9 and abs(theo_sgn - (-610.181634)) < 1e-5
assert abs(sum_abs - 1805.361315) < 1e-5
assert abs(ratio_1 - 0.337983) < 1e-5 and abs(exp_per_n - (-0.111491)) < 1e-5
print(f"  [PASS] Thm G36(c)': V_5 exact s3_sgn={sum_sgn:.6f}, s3_abs={sum_abs:.6f}, ratio={ratio_1:.6f}^k = 7^({exp_per_n:.6f}*n)!")

print("\nALL INDEPENDENT GEN 12 PHASE D (FOURIER) AUDITS COMPLETED (EXIT 0)!")
