#!/usr/bin/env python3
"""Gen 5 Phase A Exploration:
1. Exact Galois embeddings (sigma_1, sigma_2, sigma_3) and exact Z[alpha] p-adic valuations
   on S5_lin (5,2), W_3 (3,1), U_4 (4,1), U_5 (5,1), U_{8,2} (8,2), and random (8,3), (11,4).
2. Exact P_W'(alpha_1) = 0 single-{+-3} conservation law on S5_lin and general U = W^perp.
3. Exact Z[alpha] p-adic valuations of |hat(1_S)(omega)|^2 and active sum on NONLINEAR
   witnesses S_1..S_5 from witnesses.npz (checking the exact nonlinear identity
   |S|^2 + sum_{omega in A_n\{0}} g1^n1 g2^n2 |hat(1_S)(omega)|^2 = u^{-n} (1+2a)^{2n} |S|).
4. Exact Galois upper bound on mean Lovasz edge weight w_bar(U) via Q_U(alpha_2) / Q_U(alpha_1).
"""
import math, itertools
import numpy as np

pi = math.pi
roots = [0.5 / math.cos((2 * k - 1) * pi / 7) for k in [1, 2, 3]]
a1, a2, a3 = roots  # +0.554958, +2.246980, -0.801938
thc = [1 + 2 * a for a in roots]  # +2.109916, +5.493959, -0.603875
th = [7.0 / x for x in thc]       # +3.317667, +1.274127, -11.591795
g1s = [1.0 / a - 1.0 for a in roots]
g2s = [1.0 - g * g for g in g1s]

print("=== 0. Exact Three Galois Conjugates in Q(cos(pi/7)) ===")
for idx in range(3):
    print(f"  sigma_{idx+1}: alpha={roots[idx]:+.10f}, 1+2a=th^c={thc[idx]:+.10f}, "
          f"th={th[idx]:+.10f}, g1={g1s[idx]:+.10f}, g2={g2s[idx]:+.10f}")
print(f"  Check a2/a1 = {a2/a1:.10f}, (1+2a2)/(1+2a1) = {thc[1]/thc[0]:.10f}, "
      f"w_bar_max/n = log(thc2/thc1)/log(a2/a1) = {math.log(thc[1]/thc[0])/math.log(a2/a1):.10f}")

# Exact Z[alpha] bigint arithmetic
def mul_za(x, y):
    c = [0] * 5
    for i in range(3):
        for j in range(3):
            c[i + j] += x[i] * y[j]
    return (c[0] - c[3] - 2 * c[4], c[1] + c[3] + c[4], c[2] + 2 * c[3] + 5 * c[4])

def add_za(x, y):
    return (x[0] + y[0], x[1] + y[1], x[2] + y[2])

def pow_za(x, n):
    res = (1, 0, 0)
    for _ in range(n):
        res = mul_za(res, x)
    return res

pi_el = (1, 2, 0)
u_unit = (-1, 2, 4)
# u_inv: solve u * u_inv = 1 -> check (-1+2a+4a^2)*(-13+...): compute directly
M_u = np.column_stack([mul_za(u_unit, (1,0,0)), mul_za(u_unit, (0,1,0)), mul_za(u_unit, (0,0,1))])
u_inv = tuple(int(round(x)) for x in np.linalg.solve(M_u, [1, 0, 0]))
pi2_uinv = mul_za(pow_za(pi_el, 2), u_inv)
g1_za = (0, 2, -1)
g2_za = (-1, 3, -1)

def v_p_za(x):
    if x == (0, 0, 0):
        return 999
    v = 0
    cur = x
    while True:
        prod = mul_za(cur, pi2_uinv)
        if all(c % 7 == 0 for c in prod):
            cur = tuple(c // 7 for c in prod)
            v += 1
        else:
            break
    return v

print("\n=== 1. Exact S5_lin (n=5, r=2, k=3) Three Galois Embeddings & P_W'(alpha_1)=0 ===")
# Find S5_lin dual W (2x5): recall S5_lin has G = [[1,0,0,1,2],[0,1,0,2,5],[0,0,1,3,1]]? Let's verify or load!
# Check V = rowspace(G) has no edges in {0,1,6}^5:
def find_s5_lin():
    # Known linear independent set in C_7^5 of size 7^3=343: W is 2x5 parity check!
    # Try cyclic/Vandermonde: row0 = (1, 1, 1, 1, 1)? No, (1, -1, 0, 0, 0) would be orthogonal to (1,1,1,1,1).
    # Standard S5_lin from witnesses.npz or quick search:
    data = np.load("/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz", allow_pickle=True)
    print("  witnesses.npz keys:", list(data.keys()))
    return data

wdata = find_s5_lin()

# Find a genuine linear (5, 3) independent set in C_7^5 (takes 0.05s):
rng = np.random.default_rng(1)
xs3 = np.array(list(itertools.product([0, 1, 6], repeat=3)), dtype=int)
xs3_nz = xs3[np.any(xs3 != 0, axis=1)]
W_s5lin = None
for _ in range(5000):
    A = rng.integers(0, 7, size=(2, 3))
    # G = [-A^T | I_3] (3x5), check no nonzero x in {0,1,6}^3 gives A@x in {0,1,6}^2!
    y = (xs3_nz @ A.T) % 7
    if not np.any(np.all((y == 0) | (y == 1) | (y == 6), axis=1)):
        W_s5lin = np.hstack([np.eye(2, dtype=int), A])
        break

assert W_s5lin is not None
print("  Verified S5_lin dual W (2x5):\n", W_s5lin)
coeffs2 = np.array(list(itertools.product(range(7), repeat=2)), dtype=int)
W_all = (coeffs2 @ W_s5lin) % 7
# Check all 3 Galois embeddings + exact P_W'(alpha_1) = 0!
n3_counts = {}
for idx in range(3):
    s_act = 0.0
    for w in W_all:
        if np.any((w == 3) | (w == 4)): continue
        n1 = int(np.sum((w == 1) | (w == 6)))
        n2 = int(np.sum((w == 2) | (w == 5)))
        s_act += (g1s[idx] ** n1) * (g2s[idx] ** n2)
    rhs = (7 ** 2) / (thc[idx] ** 5)
    print(f"  S5_lin sigma_{idx+1}: 1+c(W) = {s_act:+.10f}, 7^2/(1+2a)^5 = {rhs:+.10f}, diff = {abs(s_act - rhs):.2e}")

# Check exact P_W'(alpha_1) = 0 on S5_lin:
lhs_n3_1 = 0.0
rhs_n3_0 = 0.0
n_act_nz = 0
n_m3_1 = 0
c2_1 = 2 * math.cos(2 * pi / 7) / g1s[0]
c4_2 = 2 * math.cos(4 * pi / 7) / g2s[0]
for w in W_all:
    n0 = int(np.sum(w == 0))
    n1 = int(np.sum((w == 1) | (w == 6)))
    n2 = int(np.sum((w == 2) | (w == 5)))
    n3 = int(np.sum((w == 3) | (w == 4)))
    if n3 == 0:
        if n0 < 5: n_act_nz += 1
        rhs_n3_0 += (g1s[0] ** n1) * (g2s[0] ** n2) * (2 * n0 + c2_1 * n1 + c4_2 * n2)
    elif n3 == 1:
        n_m3_1 += 1
        lhs_n3_1 += (1.0 / a1) * (g1s[0] ** n1) * (g2s[0] ** n2)
print(f"  S5_lin P_W'(a1)=0: n_act_nz={n_act_nz}, n_m3_1={n_m3_1} | LHS(n3=1)={lhs_n3_1:.10f} vs RHS(n3=0)={rhs_n3_0:.10f}, diff={abs(lhs_n3_1-rhs_n3_0):.2e}")

print("\n=== 2. Exact Z[alpha] p-adic Analysis of NONLINEAR Witnesses S_1..S_5 ===")
# Exact 2*cos(2pi*k/7) in Z[alpha]:
# Recall alpha = 1/(2cos(pi/7)), alpha^{-1} = 2cos(pi/7) = (1, 2, -1)!
# 2cos(6pi/7) = -2cos(pi/7) = (-1, -2, 1)
# 2cos(2pi/7) = (2cos(pi/7))^2 - 2 = (1, 2, -1)^2 - 2:
c6_za = (-1, -2, 1)
c2_za = add_za(mul_za((1, 2, -1), (1, 2, -1)), (-2, 0, 0))
# Sum of 2cos(2pi/7) + 2cos(4pi/7) + 2cos(6pi/7) = -1:
c4_za = add_za((-1, 0, 0), add_za((-c2_za[0], -c2_za[1], -c2_za[2]), (-c6_za[0], -c6_za[1], -c6_za[2])))
# Check numeric values!
for name, z, true_v in [("2cos(2pi/7)", c2_za, 2*math.cos(2*pi/7)),
                        ("2cos(4pi/7)", c4_za, 2*math.cos(4*pi/7)),
                        ("2cos(6pi/7)", c6_za, 2*math.cos(6*pi/7))]:
    val = z[0] + z[1]*a1 + z[2]*a1*a1
    assert abs(val - true_v) < 1e-12
cos_za = [(2, 0, 0), c2_za, c4_za, c6_za, c6_za, c4_za, c2_za]

for d in [1, 2, 3, 4]:
    key = f"S{d}"
    if key not in wdata:
        continue
    S = np.array(wdata[key], dtype=int)
    # Check shape of S
    if S.ndim == 1:
        S = S[:, None]
    sz = len(S)
    # Compute exact |hat(1_S)(omega)|^2 in Z[alpha] for ALL omega in A_d = {0,1,2,5,6}^d!
    # |hat(1_S)(w)|^2 = sz + sum_{i < j} 2*cos(2pi * <w, S[i]-S[j]> / 7) in Z[alpha]!
    # Precompute pairwise differences (i < j):
    diffs = []
    for i in range(sz):
        for j in range(i + 1, sz):
            diffs.append((S[i] - S[j]) % 7)
    diffs = np.array(diffs, dtype=int)  # (sz*(sz-1)//2, d)
    min_vp_hat = 999
    hist_vp = {}
    tot_lhs = (0, 0, 0)
    for w in itertools.product([0, 1, 2, 5, 6], repeat=d):
        w_arr = np.array(w, dtype=int)
        # dot products mod 7
        if len(diffs) > 0:
            dots = (diffs @ w_arr) % 7
            cnts = np.bincount(dots, minlength=7)
            hat2 = (sz, 0, 0)
            for k_r in range(7):
                if cnts[k_r] > 0:
                    c_k = int(cnts[k_r])
                    hat2 = add_za(hat2, (c_k * cos_za[k_r][0], c_k * cos_za[k_r][1], c_k * cos_za[k_r][2]))
        else:
            hat2 = (sz, 0, 0)
        vp = v_p_za(hat2)
        if any(x != 0 for x in w):
            min_vp_hat = min(min_vp_hat, vp)
            hist_vp[vp] = hist_vp.get(vp, 0) + 1
        n1 = sum(1 for x in w if x in (1, 6))
        n2 = sum(1 for x in w if x in (2, 5))
        wt_za = mul_za(pow_za(g1_za, n1), pow_za(g2_za, n2))
        tot_lhs = add_za(tot_lhs, mul_za(wt_za, hat2))
    # Exact RHS: u^{-d} * (1+2a)^{2d} * |S|
    rhs_za = mul_za(pow_za(u_inv, d), pow_za(pi_el, 2 * d))
    rhs_za = (sz * rhs_za[0], sz * rhs_za[1], sz * rhs_za[2])
    assert tot_lhs == rhs_za, f"Mismatch on S{d}: {tot_lhs} vs {rhs_za}"
    vp_rhs = v_p_za(rhs_za)
    print(f"  {key} (d={d}, |S|={sz:3d}): EXACT Z[alpha] match! v_p(RHS)={vp_rhs} (=2d+3v_7(|S|)={2*d}), "
          f"active |hat|^2 v_p hist={dict(sorted(hist_vp.items()))}")
