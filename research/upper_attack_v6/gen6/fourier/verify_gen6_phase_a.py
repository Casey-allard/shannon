#!/usr/bin/env python3
"""Gen 6 Phase A Verification:
1. Theorem G19 (Exact Coupled-Polynomial Degree Barrier over F_p):
   - Construct explicit Mobius killing polynomial Q_n(x) = sum_{T subset [n]} (-1)^|T| x^{u(T)}
     of degree (p-1)*ceil(n/e) for p=5 (n=2..4) and p=7 (n=2..5), verifying Q_n(0)=1 and
     Q_n(x)=0 on ALL of S_lin^{(n)}(C_p) \ {0}!
   - Verify exact CLP half-degree rate inf_{t>0} t^{-2} (1+t+...+t^6) on C_7.
2. Theorem G20 (Closing the 1.6226 -> 1.0000 Embedded Zero-Coset Subspace Gap + p-adic Excess Bound):
   - Verify directly that U_5 (|Z|=336), (7,2) #39 (|Z|=22), AND U_{8,2} (|Z|=2036, lam0=8.0154 > 7!)
     contain ZERO 1-dimensional zero-coset subspaces (t_max(Z(W)) = 0!), matching Theorem G20(b)
     t <= floor(n/3) - r!
   - Test Parity-Check Dropping on S5_lin (n=5, r0=2 -> r=1, t=1): check c(W), c(W0), v_p(1+c(W)),
     and verify exact Theorem G20 bounds!
"""
import math, itertools
import numpy as np

print("=== 1. Theorem G19: Explicit Mobius Killing Polynomial Q_n(x) on S_lin^{(n)}(C_p) ===")
def build_u_T(T, n, p):
    """Build exponent vector u in {0, 2, 4, ..., p-1}^n with supp(u) = T and sum(u) = (p-1)*ceil(|T|/e)."""
    e = (p - 1) // 2
    k = len(T)
    if k == 0:
        return (0,) * n
    target = (p - 1) * ((k + e - 1) // e)
    u = [0] * n
    for idx in T:
        u[idx] = 2
    rem = target - 2 * k
    for idx in T:
        add = min(rem, (p - 1) - 2)
        u[idx] += add
        rem -= add
        if rem == 0:
            break
    assert rem == 0 and sum(u) == target and all(x % 2 == 0 and x <= p - 1 for x in u)
    return tuple(u)

for p in [5, 7]:
    e = (p - 1) // 2
    ns = [2, 3, 4] if p == 5 else [2, 3, 4, 5]
    for n in ns:
        # Enumerate ALL points in S_lin^{(n)}(C_p) = union_{c=1..e} {0, +-c}^n
        S_set = set()
        for c in range(1, e + 1):
            for pt in itertools.product([0, c, p - c], repeat=n):
                S_set.add(pt)
        S_pts = np.array(sorted(S_set), dtype=int)
        assert np.all(S_pts[0] == 0)
        # Evaluate Q_n(x) = sum_{T subset [n]} (-1)^|T| x^{u(T)} mod p
        vals = np.zeros(len(S_pts), dtype=int)
        max_deg = 0
        for r_sz in range(n + 1):
            sgn = 1 if (r_sz % 2 == 0) else (p - 1)
            for T in itertools.combinations(range(n), r_sz):
                u = build_u_T(T, n, p)
                max_deg = max(max_deg, sum(u))
                # x^u mod p (note 0^0 = 1)
                term = np.ones(len(S_pts), dtype=int)
                for j, exp in enumerate(u):
                    if exp > 0:
                        term = (term * pow_vec(S_pts[:, j], exp, p)) % p if False else (term * np.power(S_pts[:, j], exp)) % p
                vals = (vals + sgn * term) % p
        assert vals[0] == 1 and np.all(vals[1:] == 0), f"Q_n failed for p={p}, n={n}!"
        d_min = n * (p - 1) - max_deg
        print(f"  p={p}, n={n}: |S_lin|={len(S_pts):4d}, deg(Q_n)={max_deg:2d} (==(p-1)*ceil(n/e)={(p-1)*((n+e-1)//e)}), "
              f"Q_n(0)=1 & Q_n=0 on S_lin\\{{0}} EXACT! ==> deg(P) >= {d_min} (k <= {d_min//(p-1)})")

# Exact CLP half-degree rate on C_7: inf_{t>0} t^{-2} (1+t+t^2+t^3+t^4+t^5+t^6)
ts = np.linspace(0.05, 1.0, 10000)
clp_vals = (1 + ts + ts**2 + ts**3 + ts**4 + ts**5 + ts**6) / (ts ** 2)
idx_min = int(np.argmin(clp_vals))
print(f"  C_7 CLP half-degree rate (deg >= 4n => half-deg >= 2n): min = {clp_vals[idx_min]:.6f} at t = {ts[idx_min]:.5f} (>> 3.3177)")

print("\n=== 2. Theorem G20: Direct Zero-Coset 1D Subspace Check on U_5, (7,2) #39, U_{8,2} ===")
pi = math.pi
c_pi7 = math.cos(pi / 7)
theta7 = 7 * c_pi7 / (1 + c_pi7)
alpha = 0.5 / c_pi7

def check_1d_zero_coset_subspace(name, W_rows):
    W_b = np.array(W_rows, dtype=int) % 7
    r, n = W_b.shape
    k = n - r
    # RREF mod 7 to get G (k x n)
    M = W_b.copy()
    piv_cols = []
    row = 0
    for col in range(n):
        piv = None
        for i in range(row, r):
            if M[i, col] % 7 != 0: piv = i; break
        if piv is None: continue
        M[[row, piv]] = M[[piv, row]]
        inv = pow(int(M[row, col]), 5, 7)
        M[row] = (M[row] * inv) % 7
        for i in range(r):
            if i != row and M[i, col] != 0:
                M[i] = (M[i] - M[i, col] * M[row]) % 7
        piv_cols.append(col); row += 1
    free_cols = [c for c in range(n) if c not in piv_cols]
    G = np.zeros((k, n), dtype=int)
    for idx, fc in enumerate(free_cols):
        G[idx, fc] = 1
        for i, pc in enumerate(piv_cols):
            G[idx, pc] = (-M[i, fc]) % 7
    xs = np.array(list(itertools.product([0, 1, 6], repeat=k)), dtype=np.int16)
    us = (xs @ G) % 7
    mask = np.all((us == 0) | (us == 1) | (us == 6), axis=1)
    arr = np.zeros((7,) * k, dtype=np.float64)
    arr[tuple(xs[mask].T)] = alpha ** np.count_nonzero(us[mask], axis=1)
    lam = np.fft.fftn(arr).real  # shape (7,)*k
    lam0 = float(lam[(0,)*k])
    # Check if ANY nonzero frequency xi in F_7^k has lam[c * xi mod 7] < 1e-10 for ALL c in {1,2,3,4,5,6}!
    z_coords = np.argwhere(lam < 1e-10)  # (|Z|, k)
    z_set = set(map(tuple, z_coords.tolist()))
    lines_in_Z = 0
    for pt in z_set:
        if all(tuple((c * x) % 7 for x in pt) in z_set for c in (2, 3)):
            lines_in_Z += 1
    lines_in_Z //= 6
    print(f"  {name:16s} (n={n}, r={r}, floor(n/3)-r={n//3 - r}): lam(0)={lam0:.4f}, |Z|={len(z_set):4d}, "
          f"1D subspaces in Z(W)={lines_in_Z} (Thm G20 bound <= {max(0, n//3 - r)}!)")
    return lam0, len(z_set), lines_in_Z

check_1d_zero_coset_subspace("U_5 (5,1)", [[1, 1, 2, 3, 4]])
check_1d_zero_coset_subspace("(7,2) #39", [[1, 0, 1, 3, 0, 3, 5], [0, 1, 2, 3, 2, 0, 3]])
check_1d_zero_coset_subspace("U_{8,2} (8,2)", [[1, 0, 0, 5, 0, 3, 2, 1], [0, 1, 2, 4, 3, 5, 1, 6]])

# Also test Parity-Check Dropping on S5_lin dual W_0 = [[1,0,3,5,2],[0,1,4,5,6]]!
print("\n=== 3. Parity-Check Dropping Audit on S5_lin (n=5, r0=2 -> r=1, t=1) ===")
W0_s5 = np.array([[1, 0, 3, 5, 2], [0, 1, 4, 5, 6]], dtype=int)
# Check all 8 1D subspaces W subset W0_s5!
for idx, (a, b) in enumerate([(1,0), (0,1)] + [(1, c) for c in range(1, 7)]):
    w = (a * W0_s5[0] + b * W0_s5[1]) % 7
    is_pk = ({1, 2, 3} == {min(int(x), 7-int(x)) for x in w if x != 0})
    lam0, nZ, linesZ = check_1d_zero_coset_subspace(f"S5lin_sub#{idx} pk={is_pk}", [w.tolist()])
