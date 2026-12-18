#!/usr/bin/env python3
"""Gen 4 Exploration:
1. Test Theorem G10 (Water-Filling Schrijver Spectral Bound) on W_3, U_4, U_5, (6,2), (7,2), U_{8,2}, (9,3), and U_{(6,4)}^m!
2. Compute exact tail distribution of lambda(xi) and check when 1 - bar_lambda_M decays exponentially!
3. Check the EXACT 2-line Schrijver water-filling bound vs exact theta(G_U) and vs Theorem S4!
"""
import math, itertools
import numpy as np

pi = math.pi
c_pi7 = math.cos(pi / 7)
theta7 = 7 * c_pi7 / (1 + c_pi7)
theta7c = 7.0 / theta7
gamma1 = 2 * c_pi7 - 1.0
gamma2 = 1.0 - gamma1 ** 2
tilde_phi1 = np.array([1.0, gamma1, gamma2, 0.0, 0.0, gamma2, gamma1])

def compute_spectrum(W_rows):
    """Exact eigenvalues lambda(xi) for all |U| = 7^{n-r} cosets of U = W^perp."""
    W_b = np.array(W_rows, dtype=int) % 7
    r, n = W_b.shape
    k = n - r
    # Compute U basis? Faster: compute Phi_n(u) for all u in U = {u in Z_7^n : W_b @ u = 0},
    # Wait: |U| = 7^k can be up to 7^6 = 117649. Using k-dim FFT on Z_7^k is INSTANT!
    # Put W_b in RREF mod 7 to get systematic U basis!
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
    # Build U generator matrix G (k x n): free_cols = I_k, piv_cols = -M[:, free_cols]^T
    G = np.zeros((k, n), dtype=int)
    for idx, fc in enumerate(free_cols):
        G[idx, fc] = 1
        for i, pc in enumerate(piv_cols):
            G[idx, pc] = (-M[i, fc]) % 7
    # Build Phi_U array on Z_7^k (shape (7,)*k) by enumerating only edges in {0, 1, 6}^k?
    # Wait: a vector x in Z_7^k maps to u = x @ G mod 7. Since free_cols = I_k, u in {0, 1, 6}^n
    # ONLY IF x in {0, 1, 6}^k! So ONLY 3^k points to check! (3^6 = 729 — INSTANT!!)
    alpha = 0.5 / c_pi7
    phi_arr = np.zeros((7,) * k, dtype=np.float64)
    for x in itertools.product([0, 1, 6], repeat=k):
        x_arr = np.array(x, dtype=int)
        u = (x_arr @ G) % 7
        if np.all((u == 0) | (u == 1) | (u == 6)):
            wt = int(np.count_nonzero(u))
            phi_arr[x] = alpha ** wt
    # k-dim DFT over Z_7^k gives ALL 7^k eigenvalues lambda(xi) EXACTLY!
    lam = np.fft.fftn(phi_arr).real.ravel()
    return lam, n, r, k

def water_filling_bound(lam, n, r, k):
    """Solve exact water-filling Schrijver bound:
    Find max th <= |U| such that p0 = th/|U| satisfies:
      p0 * lam0 + p0 * sum_{j=1}^{M} lam_sorted[j] + rem * lam_sorted[M+1] <= 1,
    where M = floor((1 - p0)/p0), rem = 1 - p0 - M*p0 = 1 - (M+1)*p0.
    Equivalently: f(p0) = p0 * lam0 + min_{0<=p<=p0, sum p = 1-p0} sum lam_i p_i <= 1.
    Notice f(p0) is strictly INCREASING in p0 (since lam0 >= lam_i for all i, wait: check!).
    Actually let's solve directly by binary search on p0 in (0, 1]!
    """
    U_sz = 7 ** k
    lam0 = lam[0]
    nz = np.sort(lam[1:])
    csum = np.concatenate([[0.0], np.cumsum(nz)])

    def f(p0):
        # put mass p0 on first M = floor((1-p0)/p0) entries of nz, and remainder on M-th (0-indexed)
        rem_mass = 1.0 - p0
        M = int(math.floor(rem_mass / p0))
        if M >= len(nz):
            return p0 * lam0 + p0 * csum[-1]
        rem = rem_mass - M * p0
        return p0 * lam0 + p0 * csum[M] + rem * nz[M]

    lo, hi = 1.0 / U_sz, 1.0
    # Check monotonicity: at p0 = 1/U_sz, M = U_sz - 1, f = mean(lam) = 1.0!
    # Wait: f(1/U_sz) = (1/U_sz) * sum(lam) = 1.0 EXACTLY!!
    # Wait: for p0 > 1/U_sz, we shift mass from the LARGEST eigenvalues to lam0 and SMALLEST eigenvalues!
    # So f(p0) CAN dip BELOW 1 and then rise ABOVE 1 as p0 -> 1 (since f(1) = lam0 > 1)!
    # We want the LARGEST p0 in [1/U_sz, 1] such that f(p0) <= 1!
    # Evaluate on breakpoints p0 = 1 / (m + 1) for m = 0, 1, ..., U_sz - 1!
    # At p0 = 1/(m+1), f(p0) = (lam0 + csum[m]) / (m + 1)!
    # WAIT A SECOND!! THAT IS CLOSED-FORM!!
    # Between 1/(m+2) and 1/(m+1), f(p0) is LINEAR in p0:
    # f(p0) = p0 * (lam0 + csum[m] - (m+1)*nz[m]) + nz[m]!
    # So f(p0) <= 1 on [1/(m+2), 1/(m+1)] is an EXACT closed-form check!
    best_p0 = 1.0 / U_sz
    m_vals = np.arange(len(nz))
    # f at p0 = 1/(m+1) is (lam0 + csum[m]) / (m + 1)
    # Wait: csum[m] = sum of first m entries of nz (0..m-1).
    f_bp = (lam0 + csum[:-1]) / (m_vals + 1.0)
    # Find largest p0 (i.e. SMALLEST m) where f(p0) <= 1!
    # Note: at m = 0 (p0 = 1), f = lam0 > 1 (if edges exist).
    # At m = U_sz - 1 (p0 = 1/U_sz), f = 1.0.
    # Let m* be the smallest m >= 1 such that f_bp[m] <= 1.0 (then crossing is in [1/(m*+1), 1/m*]!).
    idx = np.where(f_bp <= 1.0 + 1e-12)[0]
    if len(idx) == 0:
        return 1.0, 0.0, 0
    m_star = int(idx[0])
    if m_star == 0:
        return float(U_sz), float(U_sz) / (theta7 ** n), 0
    # Crossing is between p_lo = 1/(m_star+1) (where f <= 1) and p_hi = 1/m_star (where f > 1)
    # On [1/(m_star+1), 1/m_star], M = m_star - 1, rem = 1 - m_star * p0, using nz[m_star - 1]:
    # f(p0) = p0*(lam0 + csum[m_star-1] - m_star*nz[m_star-1]) + nz[m_star-1] = 1
    m = m_star - 1
    denom = lam0 + csum[m] - (m + 1) * nz[m]
    p0_star = (1.0 - nz[m]) / denom if denom > 1e-15 else 1.0 / (m + 1)
    th_ub = p0_star * U_sz
    ratio = th_ub / (theta7 ** n)
    return th_ub, ratio, m_star

cases = [
    ("W_3 (3,1)", [[1, 2, 3]]),
    ("U_4 (4,1)", [[1, 1, 2, 3]]),
    ("U_5 (5,1)", [[1, 1, 2, 3, 4]]),
    ("W_3 x W_3 (6,2)", [[1, 0, 2, 3, 0, 0], [0, 1, 0, 0, 2, 3]]),
    ("pk (6,2) hit", [[1, 0, 2, 3, 1, 2], [0, 1, 3, 2, 5, 4]]),
    ("(7,2) #39", [[1, 0, 1, 3, 0, 3, 5], [0, 1, 2, 3, 2, 0, 3]]),
    ("U_{8,2} (8,2)", [[1, 0, 0, 5, 0, 3, 2, 1], [0, 1, 2, 4, 3, 5, 1, 6]]),
]

print("=== 1. Exact Theorem G10 (Water-Filling Schrijver Bound) vs S4 on Benchmarks ===")
for name, W_rows in cases:
    lam, n, r, k = compute_spectrum(W_rows)
    th_ub, ratio, m_star = water_filling_bound(lam, n, r, k)
    lmin = float(np.min(lam[1:]))
    lam0 = float(lam[0])
    s4_ratio = ((1.0 - lmin) / (1.0 - lmin / lam0)) if (lmin > 0 and lam0 > 1) else 1.0
    n_zero = int(np.sum(lam[1:] < 1e-10))
    print(f"  {name:16s} (k/n={r/n:.3f}): lam0={lam0:6.3f}, lmin={lmin:.4f}, |Z|={n_zero:5d}, "
          f"m*={m_star:2d} | S4={s4_ratio:.6f} -> G10(WF)={ratio:.6f} (th_ub={th_ub:.3f})")

print("\n=== 2. Check U_{(6,4)}^m Tensorization under Theorem G10 (Water-Filling)! ===")
# Take W_3 x W_3 (6,2) and a non-product pk (6,2) with lmin=0.278767, and check its exact m-th tensor power!
lam_w3, _, _, _ = compute_spectrum([[1, 2, 3]])
# Check exact multiplicity of eigenvalues of W_3 (49 eigenvalues):
vals, cnts = np.unique(np.round(lam_w3, 10), return_counts=True)
print("  W_3 (3,1) eigenvalue multiplicities:", list(zip(vals.tolist(), cnts.tolist())))
# Wait: for W_3^m (3m, m, 2m), eigenvalues are products of {1.341830 (x1), 1.213128 (x12), 0.923936 (x18), 0.692021 (x18)}!
# Compute EXACT G10 water-filling bound on W_3^m for m = 1, 2, 3, 4, 5, 6, 8, 10!
# Since there are only 4 distinct eigenvalues, the m-th tensor power has at most C(m+3, 3) distinct eigenvalues!
for m_pow in [1, 2, 3, 4, 6, 8, 10, 15, 20]:
    # enumerate multinomial tuples (a0, a1, a2, a3) summing to m_pow
    eig_list = []
    for a0 in range(m_pow + 1):
        for a1 in range(m_pow - a0 + 1):
            for a2 in range(m_pow - a0 - a1 + 1):
                a3 = m_pow - a0 - a1 - a2
                val = (vals[0]**a0) * (vals[1]**a1) * (vals[2]**a2) * (vals[3]**a3)
                # wait: vals is sorted ascending, so vals[3] = lam0 = 1.341830!
                mult = (math.factorial(m_pow) // (math.factorial(a0)*math.factorial(a1)*math.factorial(a2)*math.factorial(a3))) \
                       * (cnts[0]**a0) * (cnts[1]**a1) * (cnts[2]**a2) * (cnts[3]**a3)
                if a3 == m_pow:
                    lam0_m = val
                else:
                    eig_list.append((val, mult))
    eig_list.sort(key=lambda x: x[0])
    # Exact water-filling on compressed (val, mult) list!
    # Find smallest M (count of smallest eigenvalues) such that (lam0_m + sum_{first M}) / (M + 1) <= 1!
    # Wait: equivalently, sum_{j=1}^M (1 - eig_j) >= lam0_m - 1!
    # OH!! MY!! GOD!! LOOK AT THAT FORMULA:
    # f(1/(M+1)) <= 1  <==>  lam0_m + sum_{j=1}^M eig_j <= M + 1  <==>  sum_{j=1}^M (1 - eig_j) >= lam0_m - 1!!
    target = lam0_m - 1.0
    acc = 0.0
    cnt_used = 0
    for val, mult in eig_list:
        gain = 1.0 - val
        if gain <= 0:
            break
        if acc + gain * mult >= target:
            need = (target - acc) / gain
            # exact p0* = 1 / (1 + cnt_used + need)!
            p0_star = 1.0 / (1.0 + cnt_used + need)
            break
        acc += gain * mult
        cnt_used += mult
    else:
        p0_star = 1.0 / (49 ** m_pow)
    th_ub = p0_star * (49 ** m_pow)
    ratio = th_ub / (theta7 ** (3 * m_pow))
    per_block = ratio ** (1.0 / m_pow)
    print(f"  W_3^{m_pow:2d} (n={3*m_pow:2d}, r={m_pow:2d}): lam0={lam0_m:10.3f}, ratio={ratio:.8f}, per-W_3-block={per_block:.8f} (true=0.923773)")
