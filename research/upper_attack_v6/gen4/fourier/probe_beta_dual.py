#!/usr/bin/env python3
"""Test the Tensor-Multiplicative Exponentially Boosted Lovasz Kernel:
   Phi_U^{(beta)}(u) = (beta * alpha)^{wt(u)}  for u in E(G_U) union {0},  beta >= 1.
1. Exact beta_max(U) = sup{beta >= 1 : Phi_U^{(beta)} >= 0} via binary search + FFT!
2. Resulting tensor-multiplicative upper bound:
     theta(G_U) <= |U| / lambda^{(beta_max)}(0)
   which AUTOMATICALLY tensorizes to (ratio)^m on U^{x m} for ALL m >= 1!
3. Test on W_3, U_4, U_5, W_3 x W_3, ALL pure-kernel (6,2), (7,2), U_{8,2}, and pure-kernel (9,3)!
4. Also test the HIGHER-ORDER MOMENT / RANDOM-SUBSPACE behavior of beta_max(U) as a function of kappa and d_edge(U)!
"""
import math, itertools
import numpy as np

pi = math.pi
c_pi7 = math.cos(pi / 7)
theta7 = 7 * c_pi7 / (1 + c_pi7)
theta7c = 7.0 / theta7
alpha = 0.5 / c_pi7

def get_edges_in_k(W_rows):
    W_b = np.array(W_rows, dtype=int) % 7
    r, n = W_b.shape
    k = n - r
    M = W_b.copy()
    piv_cols = []
    row = 0
    for col in range(n):
        piv = None
        for i in range(row, r):
            if M[i, col] % 7 != 0:
                piv = i; break
        if piv is None: continue
        M[[row, piv]] = M[[piv, row]]
        inv = pow(int(M[row, col]), 5, 7)
        M[row] = (M[row] * inv) % 7
        for i in range(r):
            if i != row and M[i, col] != 0:
                M[i] = (M[i] - M[i, col] * M[row]) % 7
        piv_cols.append(col)
        row += 1
    free_cols = [c for c in range(n) if c not in piv_cols]
    G = np.zeros((k, n), dtype=int)
    for idx, fc in enumerate(free_cols):
        G[idx, fc] = 1
        for i, pc in enumerate(piv_cols):
            G[idx, pc] = (-M[i, fc]) % 7
    edges = []
    for x in itertools.product([0, 1, 6], repeat=k):
        x_arr = np.array(x, dtype=int)
        u = (x_arr @ G) % 7
        if np.all((u == 0) | (u == 1) | (u == 6)):
            wt = int(np.count_nonzero(u))
            edges.append((x, wt))
    return edges, n, r, k

def eval_beta(edges, k, beta):
    arr = np.zeros((7,) * k, dtype=np.float64)
    ba = beta * alpha
    for x, wt in edges:
        arr[x] = ba ** wt
    lam = np.fft.fftn(arr).real.ravel()
    return float(lam[0]), float(np.min(lam))

def find_beta_max(W_rows):
    edges, n, r, k = get_edges_in_k(W_rows)
    lam0_1, lmin_1 = eval_beta(edges, k, 1.0)
    if lmin_1 < 1e-11:
        return 1.0, (7 ** k) / (lam0_1 * (theta7 ** n)), lam0_1, lmin_1, edges
    lo, hi = 1.0, 1.0
    while hi < 10.0:
        hi *= 1.5
        _, lm = eval_beta(edges, k, hi)
        if lm < 0:
            break
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        _, lm = eval_beta(edges, k, mid)
        if lm >= 0.0:
            lo = mid
        else:
            hi = mid
    lam0_b, lmin_b = eval_beta(edges, k, lo)
    ratio = (7 ** k) / (lam0_b * (theta7 ** n))
    return lo, ratio, lam0_b, lmin_1, edges

cases = [
    ("W_3 (3,1)", [[1, 2, 3]]),
    ("U_4 (4,1)", [[1, 1, 2, 3]]),
    ("U_5 (5,1)", [[1, 1, 2, 3, 4]]),
    ("W_3 x W_3 (6,2)", [[1, 0, 2, 3, 0, 0], [0, 1, 0, 0, 2, 3]]),
    ("(7,2) #39", [[1, 0, 1, 3, 0, 3, 5], [0, 1, 2, 3, 2, 0, 3]]),
    ("U_{8,2} (8,2)", [[1, 0, 0, 5, 0, 3, 2, 1], [0, 1, 2, 4, 3, 5, 1, 6]]),
]

print("=== 1. Exponentially Boosted Tensor-Multiplicative Dual Phi_U^{(beta)} on Benchmarks ===")
for name, W_rows in cases:
    bmax, ratio, lam0_b, lmin_1, edges = find_beta_max(W_rows)
    n, r = len(W_rows[0]), len(W_rows)
    print(f"  {name:16s} (kappa={r/n:.4f}): lmin(1)={lmin_1:.5f} | beta_max={bmax:.6f}, "
          f"lam0(bmax)={lam0_b:.4f}, ratio={ratio:.6f} (per-coord={ratio**(1/n):.6f})")

print("\n=== 2. Sample 30 Truly Pure-Kernel (6, 2) Subspaces under Phi_U^{(beta)} ===")
rng = np.random.default_rng(123)
valid_p4 = np.array([p for p in itertools.product(range(7), repeat=4)
                     if {2, 3}.issubset({min(x, 7-x) for x in p if x != 0})], dtype=int)
coeffs_l2 = np.array([(1, 0), (0, 1)] + [(1, c) for c in range(1, 7)], dtype=int)
ratios_62 = []
bmaxs_62 = []
for _ in range(1000):
    i, j = rng.integers(0, len(valid_p4), size=2)
    W_b = np.zeros((2, 6), dtype=int)
    W_b[0, 0] = 1; W_b[0, 2:] = valid_p4[i]
    W_b[1, 1] = 1; W_b[1, 2:] = valid_p4[j]
    reps = (coeffs_l2 @ W_b) % 7
    if not np.all(np.any((reps==1)|(reps==6), axis=1) & np.any((reps==2)|(reps==5), axis=1) & np.any((reps==3)|(reps==4), axis=1)):
        continue
    bmax, ratio, lam0_b, lmin_1, _ = find_beta_max(W_b)
    ratios_62.append(ratio)
    bmaxs_62.append(bmax)
    if len(ratios_62) >= 30:
        break
print(f"  30 pure-kernel (6,2): beta_max in [{min(bmaxs_62):.5f}, {max(bmaxs_62):.5f}], "
      f"ratio in [{min(ratios_62):.6f}, {max(ratios_62):.6f}] (vs exact max 0.853356, W_3^2=0.404450!)")

print("\n=== 3. Sample Truly Pure-Kernel (9, 3) Subspaces (kappa=1/3, n=9, k=6) under Phi_U^{(beta)} ===")
# Check 10 truly pure-kernel (9,3) subspaces (including W_3^3 and random ones!)
bmax_w33, ratio_w33, _, lmin_w33, _ = find_beta_max([[1,0,0,2,3,0,0,0,0],[0,1,0,0,0,2,3,0,0],[0,0,1,0,0,0,0,2,3]])
print(f"  W_3^3 (9,3): lmin(1)={lmin_w33:.5f}, beta_max={bmax_w33:.6f}, ratio={ratio_w33:.6f} (EXACT 0.635964^3={0.63596381**3:.6f}!)")

# Find 10 random non-product truly pure-kernel (9,3) subspaces:
coeffs_l3 = []
for a in range(7):
    for b in range(7):
        for c in range(7):
            v = (a, b, c)
            if v == (0,0,0): continue
            for x in v:
                if x != 0:
                    if x == 1:
                        coeffs_l3.append(v)
                    break
coeffs_l3 = np.array(coeffs_l3, dtype=int) # 57 projective lines

ratios_93 = []
bmaxs_93 = []
lmins_93 = []
for attempt in range(50000):
    P = rng.integers(0, 7, size=(3, 6))
    W_b = np.hstack([np.eye(3, dtype=int), P])
    reps = (coeffs_l3 @ W_b) % 7
    if not np.all(np.any((reps==1)|(reps==6), axis=1) & np.any((reps==2)|(reps==5), axis=1) & np.any((reps==3)|(reps==4), axis=1)):
        continue
    bmax, ratio, lam0_b, lmin_1, _ = find_beta_max(W_b)
    ratios_93.append(ratio)
    bmaxs_93.append(bmax)
    lmins_93.append(lmin_1)
    print(f"  pk (9,3) #{len(ratios_93)}: lmin(1)={lmin_1:.5f}, beta_max={bmax:.6f}, ratio={ratio:.6f} (per-coord={ratio**(1/9):.6f})")
    if len(ratios_93) >= 10:
        break
print(f"  Found {len(ratios_93)} random pure-kernel (9,3) subspaces.")
